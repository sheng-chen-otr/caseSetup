"""Unit and headless pytest-qt tests for Phase 1 Milestone 2."""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QCheckBox, QPushButton, QRadioButton

from src.core.models import ChannelSeries, TelemetryRun
from src.core.workspace import (
    AnnotationItem,
    CaseConfig,
    PlotPaneConfig,
    WorksheetConfig,
    WorkspaceState,
    compute_cursor_stats,
    extract_xy_segments,
    find_next_sample_x,
    interpolate_at_x,
)
from src.ui.main_window import MainWindow
from src.ui.theme import configure_pyqtgraph


def _write_dat(path: Path, header_cols: list[str], rows: np.ndarray) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = ["# OpenFOAM dat", "# " + "\t".join(header_cols)]
    for row in rows:
        lines.append("\t".join(f"{float(v):.12g}" for v in row))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _make_cyclic_case(root: Path, case_name: str, p_amp: float = 3e4) -> Path:
    case = root / "JOB_UI" / "CASES" / case_name
    (case / "constant").mkdir(parents=True)
    (case / "fullCaseSetupDict").write_text(
        f"""[TITLES]
CASENAME = {case_name}

[GLOBAL_CONTROL]
FREQ = 10
N_CYCLES = 2

[GLOBAL_SIM_CONTROL]
SOLVER = rhoPimpleFoam

[MESH_MOTION]
DRIVE = crank

[SETUP_INFO]
TOOL = internal
VERSION = 5.0.0-dev
FLOW = compressible
""",
        encoding="utf-8",
    )
    t = np.linspace(0.005, 0.2, 40)
    theta = 360.0 * 10.0 * t
    omega = np.full_like(t, 2.0 * math.pi * 10.0)
    post = case / "postProcessing"
    _write_dat(
        post / "crank" / "0" / "crank.dat",
        ["Time", "theta", "omega", "torqueGas", "torqueLoad", "powerElec"],
        np.column_stack([t, theta, omega, np.sin(np.radians(theta)), np.zeros_like(t), 100.0 * np.ones_like(t)]),
    )
    p = 1.5e5 + p_amp * np.cos(np.radians(theta))
    temp = 450.0 + 40.0 * np.sin(np.radians(theta))
    _write_dat(
        post / "gasAvg" / "0" / "volFieldValue.dat",
        ["Time", "volAverage(p)", "volAverage(T)"],
        np.column_stack([t, p, temp]),
    )
    return case


# ---------------------------------------------------------------------------
# Pure-Python workspace & math tests
# ---------------------------------------------------------------------------


def test_extract_xy_segments_all_modes():
    t = np.linspace(0.0, 0.2, 20)
    theta = np.linspace(0.0, 720.0, 20, endpoint=False)
    cycle = (theta // 360.0).astype(np.int64)
    iters = np.arange(1, 21, dtype=np.int64)
    vals = 1.0e5 + 1.0e4 * np.cos(np.radians(theta))

    ch = ChannelSeries(
        name="gasAvg/volAverage(p)",
        canonical_key="gas.pressure",
        dimension="pressure",
        source_unit="Pa",
        display_unit="Pa",
        time_s=t,
        theta_deg=theta,
        cycle_idx=cycle,
        iteration=iters,
        values_si=vals,
    )

    segs_time = extract_xy_segments(ch, "time")
    assert len(segs_time) == 1 and np.allclose(segs_time[0][1], t)

    segs_iter = extract_xy_segments(ch, "iteration")
    assert len(segs_iter) == 1 and np.allclose(segs_iter[0][1], iters.astype(float))

    segs_unwrapped = extract_xy_segments(ch, "unwrapped_theta")
    assert len(segs_unwrapped) == 1 and np.allclose(segs_unwrapped[0][1], theta)

    segs_crank = extract_xy_segments(ch, "crank_angle")
    assert len(segs_crank) == 1
    assert np.all((segs_crank[0][1] >= 0.0) & (segs_crank[0][1] < 360.0))

    segs_fold = extract_xy_segments(ch, "cycle_fold")
    assert len(segs_fold) == 2
    assert segs_fold[0][0] == "Cycle 0"
    assert segs_fold[1][0] == "Cycle 1"

    # Missing theta_deg degrades gracefully to empty list in angle modes
    ch_no_theta = ChannelSeries(
        name="steady/p",
        canonical_key="steady.p",
        dimension="pressure",
        source_unit="Pa",
        display_unit="Pa",
        time_s=t,
        theta_deg=None,
        cycle_idx=None,
        iteration=iters,
        values_si=vals,
    )
    assert extract_xy_segments(ch_no_theta, "crank_angle") == []
    assert extract_xy_segments(ch_no_theta, "cycle_fold") == []


def test_cursor_interpolation_stats_and_sample_nudge():
    x = np.array([0.0, 10.0, 20.0, 30.0, 40.0])
    y = np.array([100.0, 200.0, 300.0, 400.0, 500.0])

    assert interpolate_at_x(x, y, 15.0) == pytest.approx(250.0)
    assert interpolate_at_x(x, y, -1.0) is None
    assert interpolate_at_x(x, y, 41.0) is None

    stats = compute_cursor_stats(x, y, cursor_a_x=25.0, cursor_b_x=10.0)
    assert stats["cursor_a"] == pytest.approx(350.0)
    assert stats["ref_b"] == pytest.approx(200.0)
    assert stats["delta"] == pytest.approx(150.0)
    # Inclusive interval [10, 25] -> samples 10, 20 -> y=[200, 300]
    assert stats["min"] == pytest.approx(200.0)
    assert stats["max"] == pytest.approx(300.0)
    assert stats["mean"] == pytest.approx(250.0)

    assert find_next_sample_x(x, 15.0, 1) == pytest.approx(20.0)
    assert find_next_sample_x(x, 15.0, -1) == pytest.approx(10.0)


def test_workspace_json_roundtrip(tmp_path: Path):
    ws_path = tmp_path / "workspace.json"
    state = WorkspaceState(
        unit_preset="Engine Metric",
        baseline_run_id="run_a",
        active_worksheet_index=1,
        cases=[
            CaseConfig(
                run_id="run_a",
                name="Case A",
                source_path="/tmp/caseA",
                color="#00E5FF",
                visible=True,
                display_unit_overrides={"gasAvg/volAverage(p)": "bar"},
            )
        ],
        worksheets=[
            WorksheetConfig(
                name="Main",
                x_mode="crank_angle",
                panes=[PlotPaneConfig(channels=["gasAvg/volAverage(p)"])],
                annotations=[AnnotationItem(x_value=180.0, x_mode="crank_angle", text="BDC", pane_index=0)],
                cursor_a_x=90.0,
                cursor_b_x=180.0,
            ),
            WorksheetConfig(
                name="Time Trace",
                x_mode="time",
                panes=[PlotPaneConfig(channels=["gasAvg/volAverage(T)"]), PlotPaneConfig()],
            ),
        ],
    )
    state.save_json(ws_path)
    loaded = WorkspaceState.load_json(ws_path)
    assert loaded == state


# ---------------------------------------------------------------------------
# Headless pytest-qt UI smoke tests
# ---------------------------------------------------------------------------


@pytest.fixture
def motec_window(qtbot):
    configure_pyqtgraph()
    win = MainWindow()
    qtbot.addWidget(win)
    win.show()
    yield win
    win.close()


def test_async_multi_case_loading_and_tree_no_health_badges(motec_window: MainWindow, tmp_path: Path, qtbot):
    case_a = _make_cyclic_case(tmp_path, "caseA", p_amp=3e4)
    case_b = _make_cyclic_case(tmp_path, "caseB", p_amp=5e4)

    with qtbot.waitSignal(motec_window.case_loaded, timeout=5000):
        motec_window.load_case_async(case_a)
    with qtbot.waitSignal(motec_window.case_loaded, timeout=5000):
        motec_window.load_case_async(case_b)

    assert len(motec_window.runs) == 2
    assert motec_window.case_tree.topLevelItemCount() == 2

    # Verify visibility checkbox, color swatch button, baseline radio button, and NO health badges
    for row in range(2):
        item = motec_window.case_tree.topLevelItem(row)
        assert isinstance(motec_window.case_tree.itemWidget(item, 0), QCheckBox)
        assert isinstance(motec_window.case_tree.itemWidget(item, 1), QPushButton)
        assert isinstance(motec_window.case_tree.itemWidget(item, 2), QRadioButton)
        assert item.icon(3).isNull()


def test_stacked_panes_xlink_and_x_mode_switching(motec_window: MainWindow, tmp_path: Path):
    case_a = _make_cyclic_case(tmp_path, "caseA")
    from src.io.base_loader import default_registry

    motec_window.add_run(default_registry.load(case_a))
    motec_window.plot_stack.set_pane_count(6)
    assert len(motec_window.plot_stack.panes) == 6

    motec_window.plot_stack.assign_channel(0, "gasAvg/volAverage(p)")
    motec_window.plot_stack.assign_channel(1, "gasAvg/volAverage(T)")

    # Verify setXLink propagates X-range from pane 0 to pane 5
    motec_window.plot_stack.panes[0].plot_item.setXRange(45.0, 225.0, padding=0.0)
    r5_a = motec_window.plot_stack.panes[5].plot_item.viewRange()[0]
    assert r5_a[0] == pytest.approx(45.0, abs=2.0)
    assert r5_a[1] == pytest.approx(225.0, abs=2.0)

    motec_window.plot_stack.panes[0].plot_item.setXRange(90.0, 180.0, padding=0.0)
    r5_b = motec_window.plot_stack.panes[5].plot_item.viewRange()[0]
    assert r5_b[0] == pytest.approx(90.0, abs=2.0)
    assert r5_b[1] == pytest.approx(180.0, abs=2.0)

    # Switch through all 5 X-axis modes
    for mode in ("crank_angle", "unwrapped_theta", "time", "iteration", "cycle_fold"):
        motec_window.set_x_mode(mode)
        assert motec_window.plot_stack._x_mode == mode


def test_crosshair_hud_delta_and_cursor_table(motec_window: MainWindow):
    t = np.array([0.0, 0.1, 0.2, 0.3, 0.4])
    theta = np.array([0.0, 90.0, 180.0, 270.0, 360.0])
    cycle = np.zeros(5, dtype=np.int64)
    p1 = np.array([1.0e5, 2.0e5, 3.0e5, 2.0e5, 1.0e5])
    p2 = np.array([1.0e5, 2.5e5, 4.0e5, 2.5e5, 1.0e5])

    run1 = TelemetryRun(
        run_id="r1",
        name="BaseCase",
        source_path="/tmp/r1",
        run_mode="cyclic",
        channels={
            "p": ChannelSeries("p", "gas.pressure", "pressure", "Pa", "Pa", t, theta, cycle, None, p1)
        },
    )
    run2 = TelemetryRun(
        run_id="r2",
        name="ModCase",
        source_path="/tmp/r2",
        run_mode="cyclic",
        channels={
            "p": ChannelSeries("p", "gas.pressure", "pressure", "Pa", "Pa", t, theta, cycle, None, p2)
        },
    )
    motec_window.add_run(run1)
    motec_window.add_run(run2)
    motec_window.set_x_mode("unwrapped_theta")
    motec_window.plot_stack.assign_channel(0, "p")

    motec_window.plot_stack.set_cursor_a(180.0)
    motec_window.plot_stack.set_cursor_b(90.0)

    hud_text = motec_window.plot_stack.panes[0].hud_label.text()
    assert "BaseCase" in hud_text
    assert "ModCase" in hud_text
    assert "Δ" in hud_text

    # Cursor table should have 2 rows (BaseCase and ModCase)
    tbl = motec_window.cursor_table.table
    assert tbl.rowCount() == 2
    # ModCase at 180° is 4e5, at 90° is 2.5e5 -> Delta = +1.5e5
    assert tbl.item(1, 3).text() == "4.0000e+05"
    assert tbl.item(1, 4).text() == "2.5000e+05"
    assert tbl.item(1, 5).text() == "1.5000e+05"


def test_keyboard_navigation_annotations_and_worksheets(motec_window: MainWindow, qtbot):
    t = np.array([0.0, 0.1, 0.2, 0.3])
    theta = np.array([0.0, 10.0, 20.0, 30.0])
    vals = np.array([10.0, 20.0, 30.0, 40.0])
    run = TelemetryRun(
        run_id="r1",
        name="NavCase",
        source_path="/tmp/nav",
        run_mode="cyclic",
        channels={
            "T": ChannelSeries("T", "gas.temperature", "temperature", "K", "K", t, theta, np.zeros(4, dtype=np.int64), None, vals)
        },
    )
    motec_window.add_run(run)
    motec_window.set_x_mode("unwrapped_theta")
    motec_window.plot_stack.assign_channel(0, "T")
    motec_window.plot_stack.set_cursor_a(10.0)

    # Right arrow: 1-sample nudge (10 -> 20)
    qtbot.keyClick(motec_window, Qt.Key_Right)
    assert motec_window.plot_stack.cursor_a_x == pytest.approx(20.0)

    # Left arrow: 1-sample nudge (20 -> 10)
    qtbot.keyClick(motec_window, Qt.Key_Left)
    assert motec_window.plot_stack.cursor_a_x == pytest.approx(10.0)

    # Shift+Right: 1 degree step (10 -> 11)
    qtbot.keyClick(motec_window, Qt.Key_Right, modifier=Qt.ShiftModifier)
    assert motec_window.plot_stack.cursor_a_x == pytest.approx(11.0)

    # Spacebar: lock Reference Cursor B at Cursor A
    qtbot.keyClick(motec_window, Qt.Key_Space)
    assert motec_window.plot_stack.cursor_b_x == pytest.approx(11.0)

    # Pinned X-axis annotation
    motec_window.plot_stack.add_annotation(
        AnnotationItem(x_value=15.0, x_mode="unwrapped_theta", text="Peak", pane_index=0)
    )
    assert len(motec_window.plot_stack.panes[0]._annotation_items) == 1

    # Add second worksheet and switch via '1' / '2' keys
    motec_window.add_worksheet("Second")
    assert motec_window.worksheet_tabs.currentIndex() == 1
    qtbot.keyClick(motec_window, Qt.Key_1)
    assert motec_window.worksheet_tabs.currentIndex() == 0
    qtbot.keyClick(motec_window, Qt.Key_2)
    assert motec_window.worksheet_tabs.currentIndex() == 1


def test_unit_switching_and_workspace_roundtrip(motec_window: MainWindow, tmp_path: Path):
    case_a = _make_cyclic_case(tmp_path, "caseA")
    from src.io.base_loader import default_registry

    cfg = motec_window.add_run(default_registry.load(case_a))
    run_id = cfg.run_id
    motec_window.plot_stack.assign_channel(0, "gasAvg/volAverage(p)")
    motec_window.plot_stack.assign_channel(1, "gasAvg/volAverage(T)")

    # Global preset -> Engine Metric (Pa -> bar, K -> °C)
    motec_window.set_unit_preset("Engine Metric")
    assert motec_window.runs[run_id].channels["gasAvg/volAverage(p)"].display_unit == "bar"
    assert motec_window.runs[run_id].channels["gasAvg/volAverage(T)"].display_unit == "°C"

    # Per-pane display unit override (bar -> kPa)
    motec_window.plot_stack.set_pane_display_unit(0, "gasAvg/volAverage(p)", "kPa")
    assert motec_window.plot_stack.panes[0].config.display_units["gasAvg/volAverage(p)"] == "kPa"

    # Source unit override
    ch_p = motec_window.runs[run_id].channels["gasAvg/volAverage(p)"]
    raw_before = ch_p.values_si[0]
    motec_window.override_source_unit("gasAvg/volAverage(p)", "kPa")
    assert ch_p.source_unit == "kPa"
    assert ch_p.values_si[0] == pytest.approx(raw_before * 1000.0)

    # Save workspace and reload in a fresh MainWindow
    ws_file = tmp_path / "saved_ws.json"
    motec_window.plot_stack.set_cursor_a(90.0)
    motec_window.save_workspace(ws_file)

    reloaded = MainWindow()
    try:
        reloaded.load_workspace(ws_file, sync_load=True)
        assert reloaded.workspace.unit_preset == "Engine Metric"
        assert run_id in reloaded.runs
        assert reloaded.runs[run_id].channels["gasAvg/volAverage(p)"].source_unit == "kPa"
        assert reloaded.plot_stack.panes[0].config.display_units["gasAvg/volAverage(p)"] == "kPa"
        assert reloaded.plot_stack.cursor_a_x == pytest.approx(90.0)
    finally:
        reloaded.close()


def test_unverified_channel_flag_and_cross_dimension_source_override(motec_window: MainWindow):
    t = np.array([0.0, 0.1, 0.2])
    theta = np.array([0.0, 90.0, 180.0])
    run = TelemetryRun(
        run_id="r_unv",
        name="UnverifiedCase",
        source_path="/tmp/r_unv",
        run_mode="cyclic",
        channels={
            "custom/sensor": ChannelSeries(
                name="custom/sensor",
                canonical_key="custom/sensor",
                dimension="dimensionless",
                source_unit="-",
                display_unit="-",
                time_s=t,
                theta_deg=theta,
                cycle_idx=np.ones(3, dtype=np.int64),
                iteration=None,
                values_si=np.array([1.5, 2.0, 2.5]),
                unit_verified=False,
                group="custom",
            )
        },
    )
    motec_window.add_run(run)

    # Channel inspector flags unverified fallback unit
    grp_item = motec_window.channel_tree.topLevelItem(0)
    ch_item = grp_item.child(0)
    assert "(unverified)" in ch_item.text(1)

    # Assign to pane with an explicit dimensionless display override, then re-interpret as bar
    motec_window.plot_stack.assign_channel(0, "custom/sensor")
    motec_window.plot_stack.set_pane_display_unit(0, "custom/sensor", "-")
    motec_window.set_channel_display_unit("custom/sensor", "-")

    motec_window.override_source_unit("custom/sensor", "bar")

    ch = motec_window.runs["r_unv"].channels["custom/sensor"]
    assert ch.dimension == "pressure"
    assert ch.source_unit == "bar"
    assert ch.display_unit == "bar"
    assert ch.unit_verified is True
    assert ch.values_si == pytest.approx([1.5e5, 2.0e5, 2.5e5])
    assert "custom/sensor" not in motec_window.plot_stack.panes[0].config.display_units

    grp_item_after = motec_window.channel_tree.topLevelItem(0)
    ch_item_after = grp_item_after.child(0)
    assert ch_item_after.text(1) == "bar"
