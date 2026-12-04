"""Unit and headless pytest-qt tests for Phase 1 Milestone 3."""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest
from PySide6.QtCore import Qt

from src.core.models import ChannelSeries, RunEvent, TelemetryRun
from src.core.thermo_math import (
    MathChannelSpec,
    compute_setup_diff,
    compute_steady_balance,
    convert_delta_value,
    evaluate_math_channel,
    extract_expression_variables,
    extract_pv_loop,
    find_nearest_theta_on_pv,
    integrate_pv_work,
    interpolate_pv_state,
)
from src.ui.main_window import MainWindow
from src.ui.theme import configure_pyqtgraph


# ---------------------------------------------------------------------------
# Synthetic Run Builders
# ---------------------------------------------------------------------------


def _make_pv_cyclic_run(
    run_id: str = "cyc_1",
    name: str = "Stirling_1",
    *,
    v0: float = 1.0e-3,
    dv: float = 2.0e-4,
    p0: float = 2.0e5,
    dp: float = 5.0e4,
    freq: float = 10.0,
    n_pts: int = 360,
    with_events: bool = True,
) -> TelemetryRun:
    theta = np.linspace(0.0, 360.0, n_pts, endpoint=False)
    t = theta / (360.0 * freq)
    cyc = np.ones(n_pts, dtype=np.int64)
    rad = np.radians(theta)
    v = v0 - dv * np.cos(rad)
    p = p0 + dp * np.sin(rad)
    p_hot = p + 3000.0 * np.cos(rad)
    p_cold = p - 2000.0 * np.cos(rad)
    t_hot = np.full(n_pts, 900.0)
    t_cold = np.full(n_pts, 300.0)

    events = []
    if with_events:
        events = [
            RunEvent(
                event_type="courant_exceeded",
                time_s=0.02,
                theta_deg=72.0,
                cycle_idx=1,
                label="Co > 1",
                details={"t_end": 0.03},
            ),
            RunEvent(
                event_type="p_max_iter",
                time_s=0.04,
                theta_deg=144.0,
                cycle_idx=1,
                label="P_MAX_ITER",
                details={"t_end": 0.045},
            ),
            RunEvent(
                event_type="remesh_mass_fix",
                time_s=0.05,
                theta_deg=180.0,
                cycle_idx=1,
                label="Remesh -> seg02",
            ),
        ]

    return TelemetryRun(
        run_id=run_id,
        name=name,
        source_path=f"/tmp/{run_id}",
        run_mode="cyclic",
        metadata={
            "GLOBAL_CONTROL.FREQ": str(freq),
            "GLOBAL_SIM_CONTROL.SOLVER": "rhoPimpleFoam",
            "GLOBAL_MATERIAL.GAS": "helium",
        },
        channels={
            "gasAvg/volAverage(p)": ChannelSeries(
                "gasAvg/volAverage(p)", "gas.pressure", "pressure", "Pa", "Pa", t, theta, cyc, None, p
            ),
            "gasState/volume": ChannelSeries(
                "gasState/volume", "gas.volume", "volume", "m³", "m³", t, theta, cyc, None, v
            ),
            "SMP_hot/areaAverage(p)": ChannelSeries(
                "SMP_hot/areaAverage(p)", "SMP_hot/areaAverage(p)", "pressure", "Pa", "bar", t, theta, cyc, None, p_hot
            ),
            "SMP_cold/areaAverage(p)": ChannelSeries(
                "SMP_cold/areaAverage(p)", "SMP_cold/areaAverage(p)", "pressure", "Pa", "bar", t, theta, cyc, None, p_cold
            ),
            "SMP_hot/areaAverage(T)": ChannelSeries(
                "SMP_hot/areaAverage(T)", "SMP_hot/areaAverage(T)", "temperature", "K", "°C", t, theta, cyc, None, t_hot
            ),
            "SMP_cold/areaAverage(T)": ChannelSeries(
                "SMP_cold/areaAverage(T)", "SMP_cold/areaAverage(T)", "temperature", "K", "°C", t, theta, cyc, None, t_cold
            ),
        },
        events=events,
    )


def _make_steady_stack_run(
    run_id: str = "stk_1",
    name: str = "Stack_1",
    *,
    mdot: float = 0.1,
    cp: float = 1005.0,
    t_in: float = 300.0,
    t_out: float = 400.0,
    q_por: float = 2050.0,
) -> TelemetryRun:
    n = 100
    iters = np.arange(1, n + 1, dtype=np.int64)
    # Exact enthalpy rate = mdot * cp * (t_out - t_in) = 0.1 * 1005 * 100 = 10050 W
    q_wall = mdot * cp * (t_out - t_in) - q_por  # 8000 W -> total Q = 10050 W
    res_p = 10.0 ** (-iters / 25.0)

    # First 50 iters have transient startup, last 50 iters are converged
    t_out_arr = np.where(iters <= 50, t_out - 40.0, t_out)
    q_wall_arr = np.where(iters <= 50, q_wall * 0.5, q_wall)

    return TelemetryRun(
        run_id=run_id,
        name=name,
        source_path=f"/tmp/{run_id}",
        run_mode="steady",
        metadata={
            "GLOBAL_SIM_CONTROL.SOLVER": "buoyantSimpleFoam",
            "GLOBAL_MATERIAL.GAS": "air",
            "GLOBAL_MATERIAL.CP": str(cp),
            "BC_GROUP_KINDS.inlet": "inlet massFlow 0.1",
            "BC_GROUP_KINDS.outlet": "outlet staticPressure 101325",
        },
        channels={
            "residual/p_rgh_initial": ChannelSeries(
                "residual/p_rgh_initial", "residual/p_rgh_initial", "dimensionless", "-", "-", None, None, None, iters, res_p
            ),
            "flow/MDOT_inlet": ChannelSeries(
                "flow/MDOT_inlet", "flow/MDOT_inlet", "mass_flow", "kg/s", "kg/s", None, None, None, iters, np.full(n, mdot)
            ),
            "flow/MDOT_outlet": ChannelSeries(
                "flow/MDOT_outlet", "flow/MDOT_outlet", "mass_flow", "kg/s", "kg/s", None, None, None, iters, np.full(n, -mdot)
            ),
            "flow/MDOT_IMBALANCE": ChannelSeries(
                "flow/MDOT_IMBALANCE", "flow/MDOT_IMBALANCE", "dimensionless", "-", "-", None, None, None, iters, np.zeros(n)
            ),
            "flow/T_inlet": ChannelSeries(
                "flow/T_inlet", "flow/T_inlet", "temperature", "K", "°C", None, None, None, iters, np.full(n, t_in)
            ),
            "flow/T_outlet": ChannelSeries(
                "flow/T_outlet", "flow/T_outlet", "temperature", "K", "°C", None, None, None, iters, t_out_arr
            ),
            "flow/P_DROP": ChannelSeries(
                "flow/P_DROP", "flow/P_DROP", "pressure", "Pa", "Pa", None, None, None, iters, np.full(n, 250.0)
            ),
            "heat/heater": ChannelSeries(
                "heat/heater", "heat/heater", "power", "W", "W", None, None, None, iters, q_wall_arr
            ),
            "HEAT_POR-regen/volIntegrate(Qs)": ChannelSeries(
                "HEAT_POR-regen/volIntegrate(Qs)", "HEAT_POR-regen/volIntegrate(Qs)", "power", "W", "W", None, None, None, iters, np.full(n, q_por)
            ),
        },
    )


# ---------------------------------------------------------------------------
# Pure-Python Physics & Math Unit Tests
# ---------------------------------------------------------------------------


def test_pv_integration_accuracy_and_bidirectional_lookup():
    dv = 2.0e-4
    dp = 5.0e4
    freq = 10.0
    run = _make_pv_cyclic_run(dv=dv, dp=dp, freq=freq, n_pts=360)

    loop = extract_pv_loop(run)
    assert loop is not None
    assert loop.closed is True

    # Analytical ellipse integral: ∮ P dV = π * dP * dV
    expected_work = math.pi * dp * dv
    assert loop.work_j == pytest.approx(expected_work, rel=5e-4)
    assert loop.indicated_power_w == pytest.approx(expected_work * freq, rel=5e-4)
    assert loop.avg_power_w == pytest.approx(expected_work * freq, rel=5e-4)
    assert loop.mean_pressure_pa == pytest.approx(2.0e5, rel=1e-4)
    assert loop.pressure_ratio == pytest.approx(2.5e5 / 1.5e5, rel=1e-4)

    # Interpolate state at 90 deg -> V = V0, P = P0 + dP
    state_90 = interpolate_pv_state(loop, 90.0, "crank_angle")
    assert state_90 is not None
    assert state_90[0] == pytest.approx(1.0e-3, abs=1e-6)
    assert state_90[1] == pytest.approx(2.5e5, rel=1e-4)

    # Normalized nearest-theta lookup should not be skewed by 1e8 P/V scale ratio
    theta_hit = find_nearest_theta_on_pv(loop, 1.0e-3, 2.5e5, x_mode="crank_angle")
    assert theta_hit == pytest.approx(90.0, abs=0.5)

    # Raw integrate_pv_work edge case
    assert integrate_pv_work(np.array([1.0]), np.array([1.0])) == 0.0


def test_steady_enthalpy_balance_and_delta_t_units():
    run = _make_steady_stack_run(mdot=0.1, cp=1005.0, t_in=300.0, t_out=400.0, q_por=2050.0)

    # Converged window [51..100]: mdot*cp*dT = 10050 W, Q_wall = 8000 W, Q_por = 2050 W -> 0 W imbalance
    bal = compute_steady_balance(run, iter_start=51, iter_end=100)
    assert bal.window_start == 51
    assert bal.window_end == 100
    assert bal.delta_t_k == pytest.approx(100.0)
    assert bal.enthalpy_rate_w == pytest.approx(10050.0)
    assert bal.q_wall_total_w == pytest.approx(8000.0)
    assert bal.q_porous_total_w == pytest.approx(2050.0)
    assert bal.q_total_w == pytest.approx(10050.0)
    assert bal.energy_imbalance_w == pytest.approx(0.0, abs=1e-9)
    assert bal.energy_imbalance_pct == pytest.approx(0.0, abs=1e-9)

    # Window [1..100] includes startup transient (T_out = 360 for first 50 iters -> mean T_out = 380)
    bal_full = compute_steady_balance(run, iter_start=1, iter_end=100)
    assert bal_full.delta_t_k == pytest.approx(80.0)
    assert bal_full.t_groups["outlet"].std == pytest.approx(20.0)

    # Differential unit conversion (ΔT = 100 K -> 100 °C and 180 °F, no +273/+459 offset!)
    assert convert_delta_value(100.0, "°C", "temperature") == pytest.approx(100.0)
    assert convert_delta_value(100.0, "°F", "temperature") == pytest.approx(180.0)


def test_numexpr_math_channels_and_ast_safety():
    run = _make_pv_cyclic_run()

    # Pressure difference even though SMP_hot/cold display_unit is 'bar' (evaluates on SI Pa)
    spec_dp = MathChannelSpec(
        name="dP_regen",
        expression="P_hot - P_cold",
        variables={
            "P_hot": "SMP_hot/areaAverage(p)",
            "P_cold": "SMP_cold/areaAverage(p)",
        },
    )
    ch_dp = evaluate_math_channel(run, spec_dp)
    assert ch_dp.dimension == "pressure"
    assert ch_dp.source_unit == "Pa"
    assert ch_dp.values_si[0] == pytest.approx(5000.0)

    # Carnot efficiency: 1 - 300 / 900 = 2/3
    spec_eff = MathChannelSpec(
        name="Carnot_eff",
        expression="1.0 - T_cold / T_hot",
        variables={
            "T_cold": "SMP_cold/areaAverage(T)",
            "T_hot": "SMP_hot/areaAverage(T)",
        },
        dimension="dimensionless",
    )
    ch_eff = evaluate_math_channel(run, spec_eff)
    assert ch_eff.values_si == pytest.approx(2.0 / 3.0)

    # Unsafe expression rejected
    with pytest.raises(ValueError):
        extract_expression_variables("__import__('os').system('echo pwn')")


def test_setup_diff_engine():
    r1 = _make_pv_cyclic_run("r1", "Case1", freq=10.0)
    r2 = _make_pv_cyclic_run("r2", "Case2", freq=20.0)

    diffs_only = compute_setup_diff([r1, r2], only_diffs=True)
    assert [row.key for row in diffs_only] == ["GLOBAL_CONTROL.FREQ"]
    assert diffs_only[0].values == {"r1": "10.0", "r2": "20.0"}

    all_rows = compute_setup_diff([r1, r2], only_diffs=False)
    assert len(all_rows) == 3


# ---------------------------------------------------------------------------
# Headless pytest-qt UI Tests
# ---------------------------------------------------------------------------


@pytest.fixture
def motec_window(qtbot):
    configure_pyqtgraph()
    win = MainWindow()
    qtbot.addWidget(win)
    win.show()
    yield win
    win.close()


def test_bidirectional_pv_crosshair_sync(motec_window: MainWindow):
    run = _make_pv_cyclic_run()
    motec_window.add_run(run)
    motec_window.plot_stack.assign_channel(0, "gasAvg/volAverage(p)")

    # Crosshair -> P-V glowing marker
    motec_window.plot_stack.set_cursor_a(90.0)
    assert "V=" in motec_window.pv_widget.readout_label.text()
    assert motec_window.pv_widget.kpi_table.rowCount() == 1

    # P-V hover -> Crosshair (no recursion)
    motec_window.pv_widget.theta_hovered.emit(180.0)
    assert motec_window.plot_stack.cursor_a_x == pytest.approx(180.0)

    # P-V click -> Ref Cursor B
    motec_window.pv_widget.theta_clicked.emit(270.0)
    assert motec_window.plot_stack.cursor_b_x == pytest.approx(270.0)


def test_mixed_mode_protection_steady_panel_log_y_and_conv_window(motec_window: MainWindow):
    cyc_run = _make_pv_cyclic_run()
    stk_run = _make_steady_stack_run()

    motec_window.add_run(cyc_run)
    assert motec_window.worksheet_tabs.count() == 1
    assert motec_window.physics_stack.currentWidget() is motec_window.pv_widget
    assert motec_window.x_mode_combo.isEnabled() is True

    # Adding a steady run must auto-create a separate Steady tab and switch to it
    motec_window.add_run(stk_run)
    assert motec_window.worksheet_tabs.count() == 2
    assert motec_window.worksheet_tabs.currentIndex() == 1
    assert motec_window.physics_stack.currentWidget() is motec_window.steady_widget
    assert motec_window.x_mode_combo.isEnabled() is False
    assert motec_window.x_mode_combo.currentData() == "iteration"

    # Convergence window is visible and dragging/updating it updates steady balance
    assert motec_window.plot_stack.panes[0].conv_window_region.isVisible() is True
    motec_window.plot_stack.set_convergence_window((51.0, 100.0), visible=True)
    assert motec_window.steady_widget.results[0].enthalpy_rate_w == pytest.approx(10050.0)

    motec_window.plot_stack.set_convergence_window((1.0, 100.0), visible=True)
    assert motec_window.steady_widget.results[0].delta_t_k == pytest.approx(80.0)

    # Log-Y toggle on pane 0
    motec_window.plot_stack.assign_channel(0, "residual/p_rgh_initial")
    motec_window.plot_stack.set_pane_log_y(0, True)
    assert motec_window.plot_stack.panes[0].config.y_log is True
    assert motec_window.log_y_btn.isChecked() is True

    # Switching back to tab 0 restores Cyclic P-V panel and enables X-mode combo
    motec_window.worksheet_tabs.setCurrentIndex(0)
    assert motec_window.physics_stack.currentWidget() is motec_window.pv_widget
    assert motec_window.x_mode_combo.isEnabled() is True
    assert motec_window.plot_stack.panes[0].conv_window_region.isVisible() is False


def test_solver_overlays_setup_diff_and_math_roundtrip(motec_window: MainWindow, tmp_path: Path):
    r1 = _make_pv_cyclic_run("r1", "Base", freq=10.0, with_events=True)
    r2 = _make_pv_cyclic_run("r2", "Mod", freq=20.0, with_events=False)
    motec_window.add_run(r1)
    motec_window.add_run(r2)

    # Solver health & remesh overlays rendered on pane 0
    pane0 = motec_window.plot_stack.panes[0]
    assert len(pane0._overlay_items) >= 3

    # Toggle all 3 overlay types off -> 0 overlay items
    for key in ("courant_exceeded", "p_max_iter", "remesh_mass_fix"):
        motec_window.plot_stack.set_overlay_visibility(key, False)
    assert len(pane0._overlay_items) == 0

    # Setup Diff Widget highlights differing FREQ row
    diff_tbl = motec_window.setup_diff_widget.table
    assert diff_tbl.rowCount() == 1
    assert diff_tbl.item(0, 1).text() == "FREQ"

    # Math Channel creation + workspace JSON persistence
    spec = MathChannelSpec(
        name="dP_regen",
        expression="P_hot - P_cold",
        variables={
            "P_hot": "SMP_hot/areaAverage(p)",
            "P_cold": "SMP_cold/areaAverage(p)",
        },
        dimension="pressure",
        display_unit="kPa",
    )
    motec_window.add_math_channel(spec)
    assert "math/dP_regen" in motec_window.runs["r1"].channels
    assert motec_window.runs["r1"].channels["math/dP_regen"].display_unit == "kPa"

    ws_path = tmp_path / "m3_ws.json"
    motec_window.plot_stack.set_pane_log_y(0, True)
    motec_window.save_workspace(ws_path)

    from src.core.workspace import WorkspaceState

    loaded_state = WorkspaceState.load_json(ws_path)
    assert len(loaded_state.math_channels) == 1
    assert loaded_state.math_channels[0].name == "dP_regen"
    assert loaded_state.worksheets[0].panes[0].y_log is True


def test_steady_loaded_first_syncs_plot_stack_x_mode(motec_window: MainWindow):
    stk_run = _make_steady_stack_run()
    motec_window.add_run(stk_run)

    assert motec_window.workspace.worksheets[0].run_mode == "steady"
    assert motec_window.workspace.worksheets[0].x_mode == "iteration"
    assert motec_window.plot_stack._x_mode == "iteration"
    assert motec_window.x_mode_combo.isEnabled() is False
    assert motec_window.physics_stack.currentWidget() is motec_window.steady_widget

    motec_window.plot_stack.assign_channel(0, "residual/p_rgh_initial")
    assert len(motec_window.plot_stack.panes[0]._rendered) == 1
    assert len(motec_window.plot_stack.panes[0]._rendered[0].x_arr) == 100


def test_mixed_mode_workspace_restore_preserves_active_tab(motec_window: MainWindow, tmp_path: Path):
    # Create one cyclic and one steady case on disk
    cyc_dir = tmp_path / "cyc_case"
    (cyc_dir / "postProcessing" / "gasAvg" / "0").mkdir(parents=True)
    (cyc_dir / "fullCaseSetupDict").write_text(
        "[TITLES]\nCASENAME = cyc_case\n"
        "[GLOBAL_CONTROL]\nFREQ = 10\nN_CYCLES = 1\n"
        "[GLOBAL_SIM_CONTROL]\nSOLVER = rhoPimpleFoam\n"
        "[SETUP_INFO]\nTOOL = internal\nFLOW = compressible\n",
        encoding="utf-8",
    )
    (cyc_dir / "postProcessing" / "gasAvg" / "0" / "volFieldValue.dat").write_text(
        "# Time\tvolAverage(p)\n0.0\t1e5\n0.05\t1.5e5\n0.1\t1e5\n",
        encoding="utf-8",
    )

    stk_dir = tmp_path / "stk_case"
    (stk_dir / "postProcessing" / "residuals" / "0").mkdir(parents=True)
    (stk_dir / "fullCaseSetupDict").write_text(
        "[TITLES]\nCASENAME = stk_case\n"
        "[GLOBAL_CONTROL]\nN_ITER = 10\n"
        "[GLOBAL_SIM_CONTROL]\nSOLVER = buoyantSimpleFoam\n"
        "[SETUP_INFO]\nTOOL = internal\nFLOW = compressible\nSTEADY = yes\n",
        encoding="utf-8",
    )
    (stk_dir / "postProcessing" / "residuals" / "0" / "solverInfo.dat").write_text(
        "# Time\tp_rgh_solver\tp_rgh_initial\tp_rgh_final\tp_rgh_iters\tp_rgh_converged\n"
        "1\tGAMG\t0.1\t1e-6\t5\tfalse\n"
        "2\tGAMG\t0.01\t1e-6\t5\tfalse\n",
        encoding="utf-8",
    )

    from src.io.base_loader import default_registry

    motec_window.add_run(default_registry.load(cyc_dir))
    motec_window.add_run(default_registry.load(stk_dir))
    assert motec_window.worksheet_tabs.count() == 2

    # Switch back to tab 0 (Cyclic) before saving
    motec_window.worksheet_tabs.setCurrentIndex(0)
    ws_path = tmp_path / "mixed_ws.json"
    motec_window.save_workspace(ws_path)

    reloaded = MainWindow()
    try:
        reloaded.load_workspace(ws_path, sync_load=True)
        assert reloaded.worksheet_tabs.count() == 2
        assert reloaded.worksheet_tabs.currentIndex() == 0
        assert reloaded.workspace.active_worksheet_index == 0
        assert reloaded.physics_stack.currentWidget() is reloaded.pv_widget
    finally:
        reloaded.close()


def test_crank_theta_event_span_uses_degrees_not_radians():
    from src.core.workspace import event_x_span

    run = _make_pv_cyclic_run(freq=10.0, n_pts=360, with_events=True)
    # Add crank/theta stored in SI radians (matching InternalSetupLoader)
    theta_deg = np.linspace(0.0, 360.0, 360, endpoint=False)
    time_s = theta_deg / 3600.0
    run.channels["crank/theta"] = ChannelSeries(
        name="crank/theta",
        canonical_key="crank.theta",
        dimension="angle",
        source_unit="deg",
        display_unit="deg",
        time_s=time_s,
        theta_deg=theta_deg,
        cycle_idx=np.ones(360, dtype=np.int64),
        iteration=None,
        values_si=np.deg2rad(theta_deg),
    )

    co_ev = next(ev for ev in run.events if ev.event_type == "courant_exceeded")
    # time_s=0.02 -> 72 deg, t_end=0.03 -> 108 deg
    span = event_x_span(co_ev, run, "crank_angle", cycle_filter=1)
    assert span is not None
    assert span[0] == pytest.approx(72.0, abs=0.5)
    assert span[1] == pytest.approx(108.0, abs=0.5)


def test_porous_heat_multiple_columns_and_temp_diff_math():
    run = _make_steady_stack_run(q_por=1000.0)
    n = 100
    iters = np.arange(1, n + 1, dtype=np.int64)
    # Replace single HEAT_POR channel with two columns under shared `porHeat/` prefix
    del run.channels["HEAT_POR-regen/volIntegrate(Qs)"]
    run.channels["porHeat/Qs_regen1"] = ChannelSeries(
        "porHeat/Qs_regen1", "porHeat/Qs_regen1", "power", "W", "W", None, None, None, iters, np.full(n, 400.0)
    )
    run.channels["porHeat/Qs_regen2"] = ChannelSeries(
        "porHeat/Qs_regen2", "porHeat/Qs_regen2", "power", "W", "W", None, None, None, iters, np.full(n, 600.0)
    )

    bal = compute_steady_balance(run, iter_start=51, iter_end=100)
    assert len(bal.porous_heat_w) == 2
    assert bal.q_porous_total_w == pytest.approx(1000.0)

    # Temperature subtraction on °C-displayed channels must not subtract 273.15 offset
    cyc = _make_pv_cyclic_run()
    spec_dt = MathChannelSpec(
        name="dT_regen",
        expression="T_hot - T_cold",
        variables={
            "T_hot": "SMP_hot/areaAverage(T)",
            "T_cold": "SMP_cold/areaAverage(T)",
        },
    )
    ch_dt = evaluate_math_channel(cyc, spec_dt)
    assert ch_dt.display_unit == "K"
    assert ch_dt.values_display()[0] == pytest.approx(600.0)


def test_incompressible_cyclic_pv_and_focus_log_y_sync(motec_window: MainWindow):
    from src.ui.cursor_table import format_value
    from src.ui.export_utils import render_pv_image

    assert format_value(float("nan")) == "—"
    assert format_value(float("inf")) == "—"
    assert format_value(float("-inf")) == "—"

    # Incompressible cyclic case (kinematic_pressure in m²/s²)
    run = _make_pv_cyclic_run(run_id="incomp_cyc", name="IncompCyc")
    p_ch = run.channels["gasAvg/volAverage(p)"]
    run.channels["gasAvg/volAverage(p)"] = ChannelSeries(
        p_ch.name,
        p_ch.canonical_key,
        "kinematic_pressure",
        "m²/s²",
        "m²/s²",
        p_ch.time_s,
        p_ch.theta_deg,
        p_ch.cycle_idx,
        None,
        p_ch.values_si / 1000.0,
    )
    motec_window.add_run(run)
    assert len(motec_window.pv_widget.loops) == 1
    assert motec_window.pv_widget.loops[0].pressure_dimension == "kinematic_pressure"
    img = render_pv_image(motec_window.pv_widget, width=400, height=300, dpi_scale=1.0)
    assert not img.isNull()

    # Focusing a different pane syncs toolbar Log Y toggle
    motec_window.plot_stack.set_pane_log_y(0, True)
    assert motec_window.log_y_btn.isChecked() is True
    motec_window.plot_stack.panes[1].focused.emit(1)
    assert motec_window.log_y_btn.isChecked() is False
    motec_window.plot_stack.panes[0].focused.emit(0)
    assert motec_window.log_y_btn.isChecked() is True


