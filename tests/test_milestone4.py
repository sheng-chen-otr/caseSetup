"""Unit and headless pytest-qt tests for Phase 1 Milestone 4."""

from __future__ import annotations

import csv
import hashlib
import os
from pathlib import Path
from typing import Any, Dict, List, Optional

import numpy as np
import pytest
from PySide6.QtGui import QColor, QImage
from PySide6.QtWidgets import QApplication

from src.core.models import ChannelSeries, RunEvent, RunTransform, TelemetryRun
from src.core.workspace import CaseConfig
from src.io.cache_manager import ParquetCacheManager, compute_case_fingerprint
from src.io.drive_client import (
    FOLDER_MIME_TYPE,
    DriveConfigError,
    GoogleDriveClient,
    clean_folder_id,
    is_lightweight_case_file,
    load_drive_settings,
)
from src.io.internal_loader import InternalSetupLoader
from src.ui.doe_scatter import DOEDataset, DOEScatterWidget, scan_job_directory
from src.ui.drive_browser_dialog import DriveBrowserDialog
from src.ui.export_utils import (
    copy_image_to_clipboard,
    export_aligned_csv,
    export_plot_stack_png,
    export_plot_stack_svg,
    export_pv_png,
    export_pv_svg,
    remap_color_for_light_theme,
    render_plot_stack_image,
    render_pv_image,
    render_steady_summary_image,
)
from src.ui.main_window import MainWindow
from src.ui.theme import BG_DARK, configure_pyqtgraph


# ---------------------------------------------------------------------------
# Synthetic Case & Mock Google Drive Helpers
# ---------------------------------------------------------------------------


def _write_synthetic_case(
    case_dir: Path,
    *,
    freq: float = 10.0,
    p_init: float = 2.0e5,
    avg_power: float = 120.0,
    avg_energy: float = 12.0,
    include_summary: bool = True,
) -> Path:
    case_dir.mkdir(parents=True, exist_ok=True)
    (case_dir / "fullCaseSetupDict").write_text(
        "[TITLES]\n"
        f"NAME = {case_dir.name}\n\n"
        "[GLOBAL_CONTROL]\n"
        f"FREQ = {freq}\n"
        "N_CYCLES = 1\n\n"
        "[GLOBAL_SIM_CONTROL]\n"
        "SOLVER = rhoPimpleFoam\n\n"
        "[GLOBAL_MATERIAL]\n"
        f"P_INIT = {p_init}\n"
        "GAS = helium\n",
        encoding="utf-8",
    )
    if include_summary:
        (case_dir / "summary.csv").write_text(
            f"NAME,{case_dir.name}\n"
            f"AVG_POWER,{avg_power}\n"
            f"AVG_ENERGY,{avg_energy}\n"
            f"P_MEAN,{p_init}\n",
            encoding="utf-8",
        )

    gas_dir = case_dir / "postProcessing" / "gasAvg" / "0"
    gas_dir.mkdir(parents=True, exist_ok=True)
    n_pts = 36
    lines = ["# Time\tvolAverage(p)\tvolAverage(T)\n"]
    for i in range(n_pts):
        t = i / (36.0 * freq)
        p = p_init + 2.0e4 * np.sin(2.0 * np.pi * i / n_pts)
        temp = 350.0 + 50.0 * np.cos(2.0 * np.pi * i / n_pts)
        lines.append(f"{t:.6f}\t{p:.3f}\t{temp:.3f}\n")
    (gas_dir / "volFieldValue.dat").write_text("".join(lines), encoding="utf-8")
    return case_dir


class _FakeExecute:
    def __init__(self, payload: Any) -> None:
        self._payload = payload

    def execute(self) -> Any:
        return self._payload


class _FakeFilesResource:
    def __init__(
        self,
        folders: Dict[str, List[Dict[str, Any]]],
        contents: Dict[str, bytes],
        *,
        page_size_limit: int = 100,
    ) -> None:
        self._folders = folders
        self._contents = contents
        self._page_size_limit = page_size_limit
        self.listed_folder_ids: List[str] = []

    def list(
        self,
        q: str = "",
        pageToken: Optional[str] = None,
        **_kwargs: Any,
    ) -> _FakeExecute:
        # q looks like "'<folder_id>' in parents and trashed = false"
        parent_id = q.split("'")[1]
        self.listed_folder_ids.append(parent_id)
        items = self._folders.get(parent_id, [])
        offset = int(pageToken) if pageToken else 0
        chunk = items[offset : offset + self._page_size_limit]
        next_tok = (
            str(offset + self._page_size_limit)
            if offset + self._page_size_limit < len(items)
            else None
        )
        payload: Dict[str, Any] = {"files": chunk}
        if next_tok is not None:
            payload["nextPageToken"] = next_tok
        return _FakeExecute(payload)

    def get_media(self, fileId: str, **_kwargs: Any) -> _FakeExecute:
        return _FakeExecute(self._contents[fileId])


class _FakeDriveService:
    def __init__(
        self,
        folders: Dict[str, List[Dict[str, Any]]],
        contents: Dict[str, bytes],
        *,
        page_size_limit: int = 100,
    ) -> None:
        self._files = _FakeFilesResource(
            folders, contents, page_size_limit=page_size_limit
        )

    def files(self) -> _FakeFilesResource:
        return self._files


# ---------------------------------------------------------------------------
# 1. Parquet Cache Tests
# ---------------------------------------------------------------------------


def test_parquet_cache_hit_and_roundtrip(tmp_path: Path) -> None:
    case_dir = _write_synthetic_case(tmp_path / "case_001")
    cache = ParquetCacheManager(tmp_path / "cache")

    calls = 0
    loader = InternalSetupLoader()

    def _counting_loader(src: Path | str) -> TelemetryRun:
        nonlocal calls
        calls += 1
        return loader.load(src)

    run1, hit1 = cache.load_or_parse(case_dir, loader_fn=_counting_loader)
    assert hit1 is False
    assert calls == 1

    edir = cache.entry_dir(case_dir)
    assert (edir / "manifest.json").is_file()
    assert (edir / "channels.parquet").is_file()

    run2, hit2 = cache.load_or_parse(case_dir, loader_fn=_counting_loader)
    assert hit2 is True
    assert calls == 1

    assert run2.run_id == run1.run_id
    assert run2.run_mode == run1.run_mode
    assert run2.metadata == run1.metadata
    assert run2.summary_metrics == run1.summary_metrics
    assert set(run2.channels.keys()) == set(run1.channels.keys())
    for k, ch1 in run1.channels.items():
        ch2 = run2.channels[k]
        np.testing.assert_allclose(ch2.values_si, ch1.values_si)
        if ch1.theta_deg is not None:
            np.testing.assert_allclose(ch2.theta_deg, ch1.theta_deg)
        if ch1.iteration is None:
            assert ch2.iteration is None

    st = cache.stats()
    assert st["entries"] == 1
    assert st["total_bytes"] > 0


def test_parquet_cache_invalidation_and_corruption(tmp_path: Path) -> None:
    case_dir = _write_synthetic_case(tmp_path / "case_inv")
    cache = ParquetCacheManager(tmp_path / "cache", use_md5=True)
    loader = InternalSetupLoader()

    _, hit1 = cache.load_or_parse(case_dir, loader_fn=loader.load)
    assert hit1 is False
    _, hit2 = cache.load_or_parse(case_dir, loader_fn=loader.load)
    assert hit2 is True

    # Modify a .dat file -> MD5 fingerprint changes -> cache miss
    dat_file = case_dir / "postProcessing" / "gasAvg" / "0" / "volFieldValue.dat"
    dat_file.write_text(dat_file.read_text(encoding="utf-8") + "1.0\t210000\t360\n", encoding="utf-8")
    _, hit3 = cache.load_or_parse(case_dir, loader_fn=loader.load)
    assert hit3 is False

    # Corrupt parquet file -> graceful fallback (miss) instead of raising
    edir = cache.entry_dir(case_dir)
    (edir / "channels.parquet").write_bytes(b"NOT_A_PARQUET_FILE")
    assert cache.get(case_dir) is None

    # Invalidate & clear
    assert cache.invalidate(case_dir) is True
    assert cache.invalidate(case_dir) is False
    cache.load_or_parse(case_dir, loader_fn=loader.load)
    assert cache.clear() == 1
    assert cache.stats()["entries"] == 0


def test_parquet_cache_preserves_events_and_empty_channels(tmp_path: Path) -> None:
    case_dir = tmp_path / "empty_case"
    case_dir.mkdir()
    (case_dir / "internalSetup").write_text("[TITLES]\nNAME = Empty\n", encoding="utf-8")

    cache = ParquetCacheManager(tmp_path / "cache")
    run = TelemetryRun(
        run_id="empty_1",
        name="Empty",
        source_path=str(case_dir),
        run_mode="steady",
        events=[RunEvent(event_type="courant_exceeded", iteration=42, label="Co > 1")],
        transform=RunTransform(theta_offset_deg=5.0),
    )
    cache.put(run)
    loaded = cache.get(case_dir)
    assert loaded is not None
    assert loaded.channels == {}
    assert len(loaded.events) == 1
    assert loaded.events[0].iteration == 42
    assert loaded.transform.theta_offset_deg == pytest.approx(5.0)


# ---------------------------------------------------------------------------
# 2. Mocked Google Drive API Tests
# ---------------------------------------------------------------------------


def test_drive_settings_precedence_and_url_cleaning(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    assert clean_folder_id(" 'https://drive.google.com/drive/folders/ABC_123-xyz?usp=sharing' ") == "ABC_123-xyz"

    cfg_dir = tmp_path / "cfg"
    cfg_dir.mkdir()
    ini_path = cfg_dir / "drive.ini"
    ini_path.write_text(
        "[drive]\n"
        "folderID = https://drive.google.com/drive/folders/INI_FOLDER_1\n"
        f"credentials = {cfg_dir / 'creds.json'}\n",
        encoding="utf-8",
    )

    monkeypatch.delenv("INTERNAL_DRIVE_FOLDER", raising=False)
    monkeypatch.delenv("INTERNAL_DRIVE_CREDENTIALS", raising=False)
    s1 = load_drive_settings(config_file=ini_path)
    assert s1.folder_id == "INI_FOLDER_1"
    assert s1.credentials_path == str(cfg_dir / "creds.json")

    monkeypatch.setenv("INTERNAL_DRIVE_FOLDER", "ENV_FOLDER_2")
    s2 = load_drive_settings(config_file=ini_path)
    assert s2.folder_id == "ENV_FOLDER_2"

    s3 = load_drive_settings(folder_id="ARG_FOLDER_3", config_file=ini_path)
    assert s3.folder_id == "ARG_FOLDER_3"

    monkeypatch.delenv("INTERNAL_DRIVE_FOLDER", raising=False)
    empty_ini = cfg_dir / "empty.ini"
    empty_ini.write_text("[drive]\n", encoding="utf-8")
    with pytest.raises(DriveConfigError):
        load_drive_settings(config_file=empty_ini)


def test_drive_client_pagination_and_selective_sync(tmp_path: Path) -> None:
    setup_bytes = b"[TITLES]\nNAME = CaseA\n"
    dat_bytes = b"# Time\tvolAverage(p)\n0.0\t101325\n"
    setup_md5 = hashlib.md5(setup_bytes).hexdigest()
    dat_md5 = hashlib.md5(dat_bytes).hexdigest()

    folders = {
        "root": [
            {"id": "job_1", "name": "JOB_SWEEP", "mimeType": FOLDER_MIME_TYPE},
        ],
        "job_1": [
            {"id": "cases_dir", "name": "CASES", "mimeType": FOLDER_MIME_TYPE},
        ],
        "cases_dir": [
            {"id": "case_a", "name": "001_base", "mimeType": FOLDER_MIME_TYPE},
        ],
        "case_a": [
            {"id": "f_setup", "name": "fullCaseSetupDict", "mimeType": "text/plain", "md5Checksum": setup_md5},
            {"id": "d_post", "name": "postProcessing", "mimeType": FOLDER_MIME_TYPE},
            {"id": "d_proc0", "name": "processor0", "mimeType": FOLDER_MIME_TYPE},
        ],
        "d_post": [
            {"id": "d_gas", "name": "gasAvg", "mimeType": FOLDER_MIME_TYPE},
            {"id": "d_imgs", "name": "images", "mimeType": FOLDER_MIME_TYPE},
            {"id": "d_movs", "name": "movies", "mimeType": FOLDER_MIME_TYPE},
        ],
        "d_gas": [
            {"id": "d_gas0", "name": "0", "mimeType": FOLDER_MIME_TYPE},
        ],
        "d_gas0": [
            {"id": "f_dat", "name": "volFieldValue.dat", "mimeType": "text/plain", "md5Checksum": dat_md5},
        ],
        "d_imgs": [
            {"id": "f_png", "name": "frame_001.png", "mimeType": "image/png", "md5Checksum": "deadbeef"},
        ],
        "d_movs": [
            {"id": "f_mp4", "name": "anim.mp4", "mimeType": "video/mp4", "md5Checksum": "deadbeef"},
        ],
    }
    contents = {
        "f_setup": setup_bytes,
        "f_dat": dat_bytes,
        "f_png": b"PNGDATA",
        "f_mp4": b"MP4DATA",
    }

    service = _FakeDriveService(folders, contents, page_size_limit=2)
    client = GoogleDriveClient(service=service, mirror_root=tmp_path / "mirror")

    jobs = client.list_jobs()
    assert [j.name for j in jobs] == ["JOB_SWEEP"]

    cases = client.list_cases(jobs[0].id, jobs[0].name)
    assert len(cases) == 1
    assert cases[0].case_name == "001_base"

    summary1 = client.sync_case(cases[0].folder_id, cases[0].job_name, cases[0].case_name)
    assert sorted(summary1.downloaded) == [
        "fullCaseSetupDict",
        "postProcessing/gasAvg/0/volFieldValue.dat",
    ]
    assert "postProcessing/images/" in summary1.skipped_heavy
    assert "postProcessing/movies/" in summary1.skipped_heavy
    assert "processor0/" in summary1.skipped_heavy
    # Pruned heavy folders must never have their contents listed
    assert "d_imgs" not in service.files().listed_folder_ids
    assert "d_movs" not in service.files().listed_folder_ids
    assert "d_proc0" not in service.files().listed_folder_ids

    # Second sync skips unchanged files via MD5
    summary2 = client.sync_case(cases[0].folder_id, cases[0].job_name, cases[0].case_name)
    assert summary2.downloaded == []
    assert sorted(summary2.skipped_unchanged) == [
        "fullCaseSetupDict",
        "postProcessing/gasAvg/0/volFieldValue.dat",
    ]


def test_drive_browser_dialog_headless(qtbot, tmp_path: Path) -> None:
    setup_bytes = b"[TITLES]\nNAME = DriveCase\n"
    folders = {
        "root": [{"id": "j1", "name": "JOB_X", "mimeType": FOLDER_MIME_TYPE}],
        "j1": [{"id": "c1", "name": "case_01", "mimeType": FOLDER_MIME_TYPE}],
        "c1": [
            {
                "id": "f1",
                "name": "internalSetup",
                "mimeType": "text/plain",
                "md5Checksum": hashlib.md5(setup_bytes).hexdigest(),
            }
        ],
    }
    client = GoogleDriveClient(
        service=_FakeDriveService(folders, {"f1": setup_bytes}),
        mirror_root=tmp_path / "mirror",
    )
    dlg = DriveBrowserDialog(client=client)
    qtbot.addWidget(dlg)

    qtbot.waitUntil(lambda: dlg.tree.topLevelItemCount() == 1, timeout=3000)
    job_item = dlg.tree.topLevelItem(0)
    dlg.tree.expandItem(job_item)
    qtbot.waitUntil(
        lambda: job_item.childCount() == 1 and job_item.child(0).text(0) == "case_01",
        timeout=3000,
    )
    case_item = job_item.child(0)
    dlg.tree.setCurrentItem(case_item)

    with qtbot.waitSignal(dlg.case_synced, timeout=3000) as blocker:
        dlg.sync_selected_case()

    synced_dir = Path(blocker.args[0])
    assert (synced_dir / "internalSetup").is_file()


# ---------------------------------------------------------------------------
# 3. DOE Aggregation & Scatter Tests
# ---------------------------------------------------------------------------


def test_doe_scan_job_directory_and_scatter_widget(qtbot, tmp_path: Path) -> None:
    configure_pyqtgraph()
    job_dir = tmp_path / "JOB_DOE"
    cases_dir = job_dir / "CASES"
    _write_synthetic_case(cases_dir / "001", freq=10.0, p_init=2.0e5, avg_power=100.0, avg_energy=10.0)
    _write_synthetic_case(cases_dir / "002", freq=20.0, p_init=3.0e5, avg_power=240.0, avg_energy=12.0)
    _write_synthetic_case(cases_dir / "003", freq=30.0, p_init=4.0e5, avg_power=390.0, avg_energy=13.0, include_summary=False)

    dataset = scan_job_directory(job_dir)
    assert len(dataset.records) == 3
    assert "GLOBAL_CONTROL.FREQ" in dataset.varying_input_keys()
    assert "AVG_POWER" in dataset.numeric_output_keys()

    xs, ys, cs, recs = dataset.extract_xy(
        "GLOBAL_CONTROL.FREQ", "AVG_POWER", "GLOBAL_MATERIAL.P_INIT"
    )
    assert len(recs) == 2  # 003 has no summary.csv
    np.testing.assert_allclose(xs, [10.0, 20.0])
    np.testing.assert_allclose(ys, [100.0, 240.0])
    np.testing.assert_allclose(cs, [2.0e5, 3.0e5])

    widget = DOEScatterWidget()
    qtbot.addWidget(widget)
    widget.set_dataset(dataset)
    widget.set_axes("GLOBAL_CONTROL.FREQ", "AVG_POWER", "GLOBAL_MATERIAL.P_INIT")
    assert widget.case_table.rowCount() == 2

    with qtbot.waitSignal(widget.case_selected, timeout=2000) as blocker:
        widget._on_table_double_clicked(1, 0)
    assert Path(blocker.args[0]).name == "002"
    widget.close_cleanup()


# ---------------------------------------------------------------------------
# 4. Offscreen Light-Theme Export & Aligned CSV Tests
# ---------------------------------------------------------------------------


def _make_export_run(run_id: str, name: str, freq: float = 10.0, scale: float = 1.0) -> TelemetryRun:
    theta = np.linspace(0.0, 360.0, 72, endpoint=False)
    t = theta / (360.0 * freq)
    cyc = np.ones(len(theta), dtype=np.int64)
    rad = np.radians(theta)
    p = (2.0e5 + 5.0e4 * np.sin(rad)) * scale
    v = 1.0e-3 - 2.0e-4 * np.cos(rad)
    temp = np.full(len(theta), 300.0 + 20.0 * scale)
    return TelemetryRun(
        run_id=run_id,
        name=name,
        source_path=f"/tmp/{run_id}",
        run_mode="cyclic",
        channels={
            "gasAvg/volAverage(p)": ChannelSeries(
                "gasAvg/volAverage(p)", "gas.pressure", "pressure", "Pa", "bar", t, theta, cyc, None, p
            ),
            "gasState/volume": ChannelSeries(
                "gasState/volume", "gas.volume", "volume", "m³", "m³", t, theta, cyc, None, v
            ),
            "gasAvg/volAverage(T)": ChannelSeries(
                "gasAvg/volAverage(T)", "gas.temperature", "temperature", "K", "°C", t, theta, cyc, None, temp
            ),
        },
        summary_metrics={"AVG_POWER": 120.0 * scale},
    )


def test_offscreen_light_theme_exports_and_clipboard(qtbot, tmp_path: Path) -> None:
    configure_pyqtgraph()
    assert remap_color_for_light_theme("#00E5FF") == "#0077B6"

    win = MainWindow(cache_manager=ParquetCacheManager(tmp_path / "cache"))
    qtbot.addWidget(win)
    win.add_run(_make_export_run("r1", "Case_1", scale=1.0))
    win.add_run(_make_export_run("r2", "Case_2", scale=1.2))
    win.plot_stack.assign_channel(0, "gasAvg/volAverage(p)")
    win.plot_stack.assign_channel(1, "gasAvg/volAverage(T)")

    # Verify live dark theme is untouched
    assert win.plot_stack.panes[0].plot_widget.backgroundBrush().color().name().lower() == BG_DARK.lower()

    # PNG export + white background check
    png_path = tmp_path / "report_stack.png"
    export_plot_stack_png(win.plot_stack, png_path, width=800, pane_height=220, dpi_scale=1.5)
    assert png_path.is_file() and png_path.stat().st_size > 1000

    loaded_img = QImage(str(png_path))
    assert not loaded_img.isNull()
    corner = QColor(loaded_img.pixel(2, 2))
    assert (corner.red(), corner.green(), corner.blue()) == (255, 255, 255)

    # SVG export
    svg_path = tmp_path / "report_stack.svg"
    export_plot_stack_svg(win.plot_stack, svg_path, width=800, pane_height=220)
    assert svg_path.is_file()
    assert "<svg" in svg_path.read_text(encoding="utf-8")

    # P-V PNG & SVG export
    pv_png = tmp_path / "pv.png"
    pv_svg = tmp_path / "pv.svg"
    export_pv_png(win.pv_widget, pv_png, width=600, height=450, dpi_scale=1.0)
    export_pv_svg(win.pv_widget, pv_svg, width=600, height=450)
    assert pv_png.is_file() and pv_png.stat().st_size > 500
    assert "<svg" in pv_svg.read_text(encoding="utf-8")

    # Clipboard copy
    img = render_plot_stack_image(win.plot_stack, width=600, pane_height=180, dpi_scale=1.0)
    assert copy_image_to_clipboard(img) is True
    cb_img = QApplication.clipboard().image()
    assert not cb_img.isNull()

    # Live dark theme still untouched
    assert win.plot_stack.panes[0].plot_widget.backgroundBrush().color().name().lower() == BG_DARK.lower()


def test_export_aligned_csv_with_unit_conversion(tmp_path: Path) -> None:
    r1 = _make_export_run("r1", "Case_1", scale=1.0)
    r2 = _make_export_run("r2", "Case_2", scale=1.5)
    runs = {"r1": r1, "r2": r2}
    configs = [
        CaseConfig(run_id="r1", name="Case_1", source_path="/tmp/r1", color="#00E5FF", visible=True),
        CaseConfig(run_id="r2", name="Case_2", source_path="/tmp/r2", color="#FF5252", visible=True),
    ]

    csv_path = tmp_path / "aligned.csv"
    export_aligned_csv(
        csv_path,
        runs,
        configs,
        ["gasAvg/volAverage(p)", "gasAvg/volAverage(T)"],
        x_mode="crank_angle",
        display_units={"gasAvg/volAverage(p)": "bar", "gasAvg/volAverage(T)": "°C"},
    )
    assert csv_path.is_file()

    with open(csv_path, "r", encoding="utf-8", newline="") as fh:
        rows = list(csv.reader(fh))

    header = rows[0]
    assert header[0] == "Crank Angle (0°–360°)"
    assert "Case_1 :: gasAvg/volAverage(p) [bar]" in header
    assert "Case_2 :: gasAvg/volAverage(T) [°C]" in header
    assert len(rows) == 73  # 1 header + 72 theta samples

    # At theta = 0 deg: Case_1 p = 2e5 Pa = 2.0 bar; Case_2 T = 330 K = 56.85 C
    p_col = header.index("Case_1 :: gasAvg/volAverage(p) [bar]")
    t_col = header.index("Case_2 :: gasAvg/volAverage(T) [°C]")
    assert float(rows[1][0]) == pytest.approx(0.0)
    assert float(rows[1][p_col]) == pytest.approx(2.0, rel=1e-5)
    assert float(rows[1][t_col]) == pytest.approx(330.0 - 273.15, rel=1e-5)


def test_main_window_milestone4_integration(qtbot, tmp_path: Path) -> None:
    configure_pyqtgraph()
    job_dir = tmp_path / "JOB_INT"
    case1 = _write_synthetic_case(job_dir / "001", freq=10.0, avg_power=100.0)
    cache = ParquetCacheManager(tmp_path / "cache")

    win = MainWindow(cache_manager=cache)
    qtbot.addWidget(win)

    # First async load populates Parquet cache
    with qtbot.waitSignal(win.case_loaded, timeout=4000):
        win.load_case_async(case1)
    assert cache.stats()["entries"] == 1

    # Clicking a case in DOE Scatter loads it into MainWindow
    case2 = _write_synthetic_case(job_dir / "002", freq=20.0, avg_power=250.0)
    ds = scan_job_directory(job_dir)
    win.doe_widget.set_dataset(ds)
    with qtbot.waitSignal(win.case_loaded, timeout=4000):
        win.doe_widget.case_selected.emit(str(case2))
    assert len(win.runs) == 2


def test_render_steady_summary_image_with_active_steady_run(qtbot, tmp_path: Path) -> None:
    configure_pyqtgraph()
    from tests.test_milestone3 import _make_steady_stack_run

    win = MainWindow(cache_manager=ParquetCacheManager(tmp_path / "cache"))
    qtbot.addWidget(win)
    win.add_run(_make_steady_stack_run("stk_export", "StackExport"))

    img = render_steady_summary_image(win.steady_widget, width=800, height=400, dpi_scale=1.0)
    assert not img.isNull()
    corner = QColor(img.pixel(2, 2))
    assert (corner.red(), corner.green(), corner.blue()) == (255, 255, 255)
    assert win.copy_steady_for_report() is True
    assert not QApplication.clipboard().image().isNull()


def test_dynamic_mesh_dict_segment_cache_and_drive_support(tmp_path: Path) -> None:
    case_dir = _write_synthetic_case(tmp_path / "remesh_case")
    seg_dict = case_dir / "constant" / "dynamicMeshDict.seg01"
    seg_dict.parent.mkdir(parents=True, exist_ok=True)
    seg_dict.write_text("crank { theta0 30; }\n", encoding="utf-8")

    fp1 = compute_case_fingerprint(case_dir, use_md5=True)
    seg_dict.write_text("crank { theta0 45; }\n", encoding="utf-8")
    fp2 = compute_case_fingerprint(case_dir, use_md5=True)
    assert fp1 != fp2

    assert is_lightweight_case_file("constant/dynamicMeshDict.seg01") is True
    assert is_lightweight_case_file("constant/dynamicMeshDict") is True
