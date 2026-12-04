"""Milestone 5 verification tests: SSH/SFTP tailing, Slurm monitor, live refresh & media scrubber."""

from __future__ import annotations

from pathlib import Path
import stat
import subprocess
from types import SimpleNamespace
from typing import Any, Dict, List, Optional

import numpy as np
from PySide6.QtGui import QColor, QImage
import pytest

from src.core.models import ChannelSeries, TelemetryRun
from src.io.ssh_tailer import (
    BaseSSHTransport,
    ParamikoTransport,
    SSHControlMasterTransport,
    SSHHostEntry,
    SSHTailSource,
    SlurmJob,
    parse_squeue_output,
    parse_ssh_config,
    query_squeue,
)
from src.io.tail_source import (
    FileStat,
    IncrementalTailSession,
    LocalTailSource,
    is_tailable_relative_path,
)
from src.ui.cluster_monitor_dialog import ClusterMonitorDialog, ClusterTailRequest
from src.ui.main_window import MainWindow
from src.ui.media_scrubber import (
    MediaScrubberWidget,
    discover_media_panels,
    extract_frame_timestamp,
    match_nearest_frame,
)
from src.ui.theme import configure_pyqtgraph


def _write_dummy_png(path: Path, color: QColor) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    img = QImage(64, 48, QImage.Format_RGB32)
    img.fill(color)
    assert img.save(str(path), "PNG")


def _make_cyclic_run(
    run_id: str = "case_live",
    name: str = "live_case",
    *,
    source_path: str = "",
    n_points: int = 36,
    theta_max: float = 350.0,
) -> TelemetryRun:
    theta = np.linspace(0.0, theta_max, n_points)
    time_s = theta / 3600.0
    cycle_idx = np.zeros(n_points, dtype=np.int64)
    p_vals = 1.0e5 + 5.0e4 * np.sin(np.deg2rad(theta))
    t_vals = 300.0 + 40.0 * np.cos(np.deg2rad(theta))
    return TelemetryRun(
        run_id=run_id,
        name=name,
        source_path=source_path,
        run_mode="cyclic",
        channels={
            "gasAvg/p": ChannelSeries(
                name="gasAvg/p",
                canonical_key="gas.pressure",
                dimension="pressure",
                source_unit="Pa",
                display_unit="bar",
                time_s=time_s,
                theta_deg=theta,
                cycle_idx=cycle_idx,
                iteration=None,
                values_si=p_vals,
                group="gasAvg",
            ),
            "gasAvg/T": ChannelSeries(
                name="gasAvg/T",
                canonical_key="gas.temperature",
                dimension="temperature",
                source_unit="K",
                display_unit="K",
                time_s=time_s,
                theta_deg=theta,
                cycle_idx=cycle_idx,
                iteration=None,
                values_si=t_vals,
                group="gasAvg",
            ),
        },
    )


# ---------------------------------------------------------------------------
# 1. Incremental Byte-Range Tailing & Exclusion Rules
# ---------------------------------------------------------------------------


def test_tailable_path_filtering() -> None:
    assert is_tailable_relative_path("rhoPimpleFoam.log")
    assert is_tailable_relative_path("log.rhoPimpleFoam")
    assert is_tailable_relative_path("log.rhoPimpleFoam.1")
    assert is_tailable_relative_path("log.remeshMassFix.0.025")
    assert is_tailable_relative_path("slurm-12345.out")
    assert is_tailable_relative_path("job-999.out")
    assert is_tailable_relative_path("summary.csv")
    assert is_tailable_relative_path("fullCaseSetupDict")
    assert is_tailable_relative_path("constant/dynamicMeshDict")
    assert is_tailable_relative_path("constant/dynamicMeshDict.seg01")
    assert is_tailable_relative_path("postProcessing/crank/0/crank.dat")
    assert is_tailable_relative_path("postProcessing/SMP_hot/0.01/surfaceFieldValue.dat")

    # Heavy directories strictly excluded
    assert not is_tailable_relative_path("processor0/0.01/p")
    assert not is_tailable_relative_path("processor12/constant/polyMesh/points")
    assert not is_tailable_relative_path("meshes/seg01/polyMesh/faces")
    assert not is_tailable_relative_path("EnSight/case.encas")
    assert not is_tailable_relative_path("EnSight_001/data.0001")
    assert not is_tailable_relative_path("postProcessing/images/slice1/frame_00001.png")
    assert not is_tailable_relative_path("postProcessing/movies/case_slice1.mp4")


def test_local_tail_session_incremental_append_truncation_and_mirror(tmp_path: Path) -> None:
    case_dir = tmp_path / "remote_sim"
    mirror_dir = tmp_path / "local_mirror"
    case_dir.mkdir()
    (case_dir / "processor0" / "0").mkdir(parents=True)
    (case_dir / "processor0" / "0" / "p").write_text("heavy", encoding="utf-8")
    (case_dir / "meshes" / "seg01").mkdir(parents=True)
    (case_dir / "meshes" / "seg01" / "points").write_text("heavy", encoding="utf-8")
    (case_dir / "EnSight_run").mkdir()
    (case_dir / "EnSight_run" / "dump.dat").write_text("heavy", encoding="utf-8")

    log_file = case_dir / "rhoPimpleFoam.log"
    dat_file = case_dir / "postProcessing" / "crank" / "0" / "crank.dat"
    dat_file.parent.mkdir(parents=True)
    log_file.write_text("Time = 0.001\nCourant Number mean: 0.2 max: 0.4\n", encoding="utf-8")
    dat_file.write_text("# time theta\n0.001 10.0\n", encoding="utf-8")

    session = IncrementalTailSession(LocalTailSource(case_dir), local_mirror_dir=mirror_dir)

    # Initial poll reads full files, ignores processor0/meshes/EnSight_run
    res1 = session.poll()
    assert set(res1.updated_files) == {"rhoPimpleFoam.log", "postProcessing/crank/0/crank.dat"}
    assert res1.bytes_read > 0
    assert not (mirror_dir / "processor0").exists()
    assert not (mirror_dir / "meshes").exists()
    assert not (mirror_dir / "EnSight_run").exists()

    # Second poll with no changes reads 0 bytes
    res2 = session.poll()
    assert res2.updated_files == []
    assert res2.bytes_read == 0

    # Append new lines to log and dat
    extra_log = "Time = 0.002\nCourant Number mean: 0.3 max: 0.5\n"
    with open(log_file, "a", encoding="utf-8") as fh:
        fh.write(extra_log)
    with open(dat_file, "a", encoding="utf-8") as fh:
        fh.write("0.002 20.0\n")

    res3 = session.poll()
    assert set(res3.updated_files) == {"rhoPimpleFoam.log", "postProcessing/crank/0/crank.dat"}
    assert res3.bytes_read == len(extra_log.encode("utf-8")) + len(b"0.002 20.0\n")
    assert "Time = 0.002" in (mirror_dir / "rhoPimpleFoam.log").read_text(encoding="utf-8")

    # Truncation/restart: log shrinks below previous offset
    log_file.write_text("Time = 0.0\n", encoding="utf-8")
    res4 = session.poll()
    assert "rhoPimpleFoam.log" in res4.truncated_files
    assert (mirror_dir / "rhoPimpleFoam.log").read_text(encoding="utf-8") == "Time = 0.0\n"


# ---------------------------------------------------------------------------
# 2. SSH Config, ControlMaster, Paramiko & squeue Parsing
# ---------------------------------------------------------------------------


def test_parse_ssh_config_aliases(tmp_path: Path) -> None:
    cfg = tmp_path / "ssh_config"
    cfg.write_text(
        """
# Cluster aliases
Host hpc-login hpc
    HostName login.cluster.edu
    User jdoe
    Port 2222
    IdentityFile ~/.ssh/id_ed25519
    ControlPath ~/.ssh/cm-%r@%h:%p

Host *
    ServerAliveInterval 60
""",
        encoding="utf-8",
    )
    entries = parse_ssh_config(cfg)
    assert [e.alias for e in entries] == ["hpc-login", "hpc"]
    assert entries[0].hostname == "login.cluster.edu"
    assert entries[0].user == "jdoe"
    assert entries[0].port == 2222
    assert entries[0].control_path == "~/.ssh/cm-%r@%h:%p"


def test_parse_squeue_output_pipe_and_table() -> None:
    pipe_out = (
        "10421|stirling_009|R|1:23:45|/scratch/jdoe/run/case 009|compute|2|jdoe\n"
        "10422|exhaust_010|PD|0:00|/scratch/jdoe/run/case_010|gpu|1|jdoe\n"
        "10423|cleanup_011|CG|0:12|/scratch/jdoe/run/case_011|compute|1|jdoe\n"
    )
    jobs = parse_squeue_output(pipe_out)
    assert len(jobs) == 3
    assert jobs[0].job_id == "10421"
    assert jobs[0].state == "R"
    assert jobs[0].work_dir == "/scratch/jdoe/run/case 009"
    assert jobs[1].state == "PD"
    assert jobs[2].state == "CG"

    table_out = (
        "JOBID PARTITION NAME USER ST TIME NODES WORK_DIR\n"
        "5501 normal sim_a alice R 0:42:10 4 /work/alice/sim_a\n"
    )
    t_jobs = parse_squeue_output(table_out)
    assert len(t_jobs) == 1
    assert t_jobs[0].job_id == "5501"
    assert t_jobs[0].name == "sim_a"
    assert t_jobs[0].state == "R"
    assert t_jobs[0].work_dir == "/work/alice/sim_a"


def test_ssh_control_master_transport_and_tail_source() -> None:
    calls: List[List[str]] = []
    remote_log = b"line1\nline2\nline3\n"

    def fake_runner(cmd: List[str], **_kwargs: Any) -> subprocess.CompletedProcess[bytes]:
        calls.append(cmd)
        remote_cmd = cmd[-1]
        if "find ." in remote_cmd:
            stdout = (
                b"18\t1700000000.0\trhoPimpleFoam.log\n"
                b"9999\t1700000000.0\tprocessor0/0/p\n"
                b"500\t1700000000.0\tpostProcessing/crank/0/crank.dat\n"
            )
            return subprocess.CompletedProcess(cmd, 0, stdout=stdout, stderr=b"")
        if remote_cmd.startswith("wc -c"):
            return subprocess.CompletedProcess(cmd, 0, stdout=f"{len(remote_log)}\n".encode(), stderr=b"")
        if remote_cmd.startswith("tail -c +"):
            start_1 = int(remote_cmd.split("tail -c +", 1)[1].split(" ", 1)[0])
            return subprocess.CompletedProcess(cmd, 0, stdout=remote_log[start_1 - 1 :], stderr=b"")
        if "squeue" in remote_cmd:
            return subprocess.CompletedProcess(
                cmd, 0, stdout=b"9001|case_009|R|0:15:00|/scratch/case_009|main|1|jdoe\n", stderr=b""
            )
        return subprocess.CompletedProcess(cmd, 0, stdout=b"", stderr=b"")

    transport = SSHControlMasterTransport(
        "hpc-login",
        control_path="/tmp/cm_sock_%C",
        runner=fake_runner,
    )
    jobs = query_squeue(transport, user="jdoe")
    assert len(jobs) == 1
    assert jobs[0].job_id == "9001"
    assert "ControlMaster=auto" in calls[0]
    assert "ControlPath=/tmp/cm_sock_%C" in calls[0]

    src = SSHTailSource("hpc-login", "/scratch/case_009", transport=transport)
    files = src.list_tailable_files()
    assert [f.rel_path for f in files] == ["postProcessing/crank/0/crank.dat", "rhoPimpleFoam.log"]

    chunk1 = src.read_range("rhoPimpleFoam.log", 6)
    assert chunk1.data == b"line2\nline3\n"
    assert chunk1.new_offset == len(remote_log)


def test_paramiko_transport_fallback_with_mocked_sftp() -> None:
    class _FakeFile:
        def __init__(self, payload: bytes) -> None:
            self._payload = payload
            self._pos = 0

        def seek(self, pos: int) -> None:
            self._pos = pos

        def read(self, n: int = -1) -> bytes:
            if n is None or n < 0:
                return self._payload[self._pos :]
            return self._payload[self._pos : self._pos + n]

        def __enter__(self) -> "_FakeFile":
            return self

        def __exit__(self, *_args: Any) -> None:
            pass

    class _FakeSFTP:
        def __init__(self) -> None:
            self.dirs: Dict[str, List[SimpleNamespace]] = {
                "/sim": [
                    SimpleNamespace(filename="rhoPimpleFoam.log", st_mode=stat.S_IFREG | 0o644, st_size=12, st_mtime=1.0),
                    SimpleNamespace(filename="processor0", st_mode=stat.S_IFDIR | 0o755, st_size=0, st_mtime=1.0),
                    SimpleNamespace(filename="meshes", st_mode=stat.S_IFDIR | 0o755, st_size=0, st_mtime=1.0),
                    SimpleNamespace(filename="postProcessing", st_mode=stat.S_IFDIR | 0o755, st_size=0, st_mtime=1.0),
                ],
                "/sim/postProcessing": [
                    SimpleNamespace(filename="crank.dat", st_mode=stat.S_IFREG | 0o644, st_size=20, st_mtime=1.0),
                ],
            }
            self.files = {"/sim/rhoPimpleFoam.log": b"hello world\n"}

        def listdir_attr(self, path: str) -> List[SimpleNamespace]:
            return self.dirs[path]

        def stat(self, path: str) -> SimpleNamespace:
            return SimpleNamespace(st_size=len(self.files[path]))

        def open(self, path: str, _mode: str) -> _FakeFile:
            return _FakeFile(self.files[path])

        def close(self) -> None:
            pass

    transport = ParamikoTransport("hpc-key", client=object(), sftp=_FakeSFTP())
    files = transport.list_remote_files("/sim")
    assert [f.rel_path for f in files] == ["postProcessing/crank.dat", "rhoPimpleFoam.log"]
    assert transport.read_remote_range("/sim/rhoPimpleFoam.log", 6) == b"world\n"


# ---------------------------------------------------------------------------
# 3. Non-Disruptive Live Refresh (Zoom, Channels, Cursors Preserved)
# ---------------------------------------------------------------------------


def test_non_disruptive_live_plot_refresh(qtbot) -> None:
    configure_pyqtgraph()
    win = MainWindow()
    qtbot.addWidget(win)

    run1 = _make_cyclic_run(n_points=36, theta_max=350.0)
    win.add_run(run1)
    win.plot_stack.assign_channel(0, "gasAvg/p")
    win.plot_stack.assign_channel(1, "gasAvg/T")

    # Set custom X/Y zoom bounds and dual cursors
    vb0 = win.plot_stack.panes[0].plot_item.getViewBox()
    vb1 = win.plot_stack.panes[1].plot_item.getViewBox()
    vb0.setXRange(40.0, 200.0, padding=0.0)
    vb0.setYRange(0.7, 1.3, padding=0.0)
    vb1.setYRange(270.0, 330.0, padding=0.0)
    win.plot_stack.set_cursor_a(90.0)
    win.plot_stack.set_cursor_b(180.0)

    saved_x0 = vb0.viewRange()[0]
    saved_y0 = vb0.viewRange()[1]
    saved_y1 = vb1.viewRange()[1]

    # Live append: more points arrive
    run2 = _make_cyclic_run(n_points=72, theta_max=355.0)
    win.update_run_live(run2)

    # New data points are rendered
    assert len(win.plot_stack.panes[0]._rendered[0].x_arr) == 72
    # Channels, cursors, and zoom bounds remain untouched
    assert win.plot_stack.panes[0].config.channels == ["gasAvg/p"]
    assert win.plot_stack.panes[1].config.channels == ["gasAvg/T"]
    assert win.plot_stack.cursor_a_x == pytest.approx(90.0)
    assert win.plot_stack.cursor_b_x == pytest.approx(180.0)
    assert vb0.viewRange()[0] == pytest.approx(saved_x0, rel=1e-4)
    assert vb0.viewRange()[1] == pytest.approx(saved_y0, rel=1e-4)
    assert vb1.viewRange()[1] == pytest.approx(saved_y1, rel=1e-4)
    win.close()


# ---------------------------------------------------------------------------
# 4. Cluster Monitor Dialog (Slurm squeue -> Tail Request)
# ---------------------------------------------------------------------------


def test_cluster_monitor_dialog_populates_and_emits_tail_request(qtbot) -> None:
    class _FakeTransport(BaseSSHTransport):
        def run_command(self, _remote_cmd: str, timeout: float = 15.0) -> str:
            return (
                "7701|stirling_009|R|0:45:10|/scratch/sim/009|compute|2|jdoe\n"
                "7702|duct_010|PD|0:00|/scratch/sim/010|compute|1|jdoe\n"
            )

        def list_remote_files(self, _remote_case_dir: str) -> List[FileStat]:
            return []

        def read_remote_range(self, _remote_path: str, _offset: int, max_bytes: Optional[int] = None) -> bytes:
            return b""

        def file_size(self, _remote_path: str) -> int:
            return 0

    hosts = [SSHHostEntry(alias="cluster-a", user="jdoe", control_path="/tmp/cm_%C")]
    dlg = ClusterMonitorDialog(
        ssh_hosts=hosts,
        transport_factory=lambda *_args: _FakeTransport(),
    )
    qtbot.addWidget(dlg)

    dlg.refresh_jobs()
    qtbot.waitUntil(lambda: dlg.jobs_table.rowCount() == 2, timeout=3000)
    assert dlg.jobs_table.item(0, 0).text() == "7701"
    assert dlg.jobs_table.item(0, 2).text() == "R"
    assert dlg.jobs_table.item(0, 4).text() == "/scratch/sim/009"

    emitted: List[ClusterTailRequest] = []
    dlg.tail_requested.connect(emitted.append)
    dlg.jobs_table.selectRow(0)
    assert dlg.tail_btn.isEnabled()
    dlg.tail_btn.click()

    assert len(emitted) == 1
    assert emitted[0].host == "cluster-a"
    assert emitted[0].remote_case_dir == "/scratch/sim/009"
    assert emitted[0].job_id == "7701"


# ---------------------------------------------------------------------------
# 5. Synchronized Media Scrubber & Graceful Missing-Images Handling
# ---------------------------------------------------------------------------


def test_media_frame_timestamp_extraction_discovery_and_matching(tmp_path: Path) -> None:
    assert extract_frame_timestamp("slice_t_0.005s.png") == (0.005, None, None)
    assert extract_frame_timestamp("009_temp_theta_90.0.png") == (None, 90.0, 0)
    assert extract_frame_timestamp("009_temp_00002.png") == (None, None, 2)

    case_dir = tmp_path / "case_009"
    for wt in ("0.001", "0.002", "0.003"):
        (case_dir / wt).mkdir(parents=True)
    img_dir = case_dir / "postProcessing" / "images" / "temp_slice"
    _write_dummy_png(img_dir / "009_temp_slice_00000.png", QColor("#112233"))
    _write_dummy_png(img_dir / "009_temp_slice_00001.png", QColor("#445566"))
    _write_dummy_png(img_dir / "009_temp_slice_00002.png", QColor("#778899"))

    panels = discover_media_panels(case_dir, theta_range=(0.0, 180.0))
    assert "temp_slice" in panels
    frames = panels["temp_slice"]
    assert [f.timestamp_s for f in frames] == pytest.approx([0.001, 0.002, 0.003])
    assert [f.theta_deg for f in frames] == pytest.approx([0.0, 90.0, 180.0])

    idx_t, frame_t = match_nearest_frame(frames, 0.0019, mode="time")
    assert idx_t == 1
    assert frame_t.label == "009_temp_slice_00001.png"

    idx_th, frame_th = match_nearest_frame(frames, 175.0, mode="crank_angle")
    assert idx_th == 2
    assert frame_th.label == "009_temp_slice_00002.png"


def test_media_scrubber_widget_cursor_sync_and_missing_images(qtbot, tmp_path: Path) -> None:
    scrubber = MediaScrubberWidget()
    qtbot.addWidget(scrubber)

    # Graceful degradation when postProcessing/images/ does not exist
    empty_case = tmp_path / "no_images_case"
    empty_case.mkdir()
    run_empty = _make_cyclic_run(run_id="r_empty", name="empty", source_path=str(empty_case))
    scrubber.set_runs({"r_empty": run_empty})
    assert not scrubber.has_frames()
    assert scrubber.sync_to_cursor(90.0, "crank_angle", run_empty) is None

    # Populate frames and sync to cursor
    case_dir = tmp_path / "with_images_case"
    for wt in ("0.000", "0.050", "0.100"):
        (case_dir / wt).mkdir(parents=True)
    img_dir = case_dir / "postProcessing" / "images" / "velocity"
    _write_dummy_png(img_dir / "case_velocity_00000.png", QColor("#00E5FF"))
    _write_dummy_png(img_dir / "case_velocity_00001.png", QColor("#FFB300"))
    _write_dummy_png(img_dir / "case_velocity_00002.png", QColor("#FF5252"))

    run_media = _make_cyclic_run(run_id="r_media", name="media", source_path=str(case_dir))
    scrubber.set_runs({"r_media": run_media})
    assert scrubber.has_frames()

    matched = scrubber.sync_to_cursor(0.048, "time", run_media)
    assert matched is not None
    assert matched.label == "case_velocity_00001.png"
    assert scrubber.slider.value() == 1
    assert "0.05" in scrubber.info_label.text()


def test_media_temperature_panel_not_misparsed_and_async_scrub_sync(qtbot, tmp_path: Path) -> None:
    # pvPostInternal.py names temperature panel frames `<case>_T_NNNNN.png`
    assert extract_frame_timestamp("009_T_00005.png") == (None, None, 5)
    assert extract_frame_timestamp("009_t_00005.png") == (None, None, 5)
    assert extract_frame_timestamp("frame_t=0.05.png") == (0.05, None, 5)
    assert extract_frame_timestamp("frame_t0.025.png") == (0.025, None, 25)
    assert extract_frame_timestamp("frame_t5s.png") == (5.0, None, None)
    assert extract_frame_timestamp("0.0125.png") == (0.0125, None, 125)

    case_dir = tmp_path / "case_T_panel"
    for wt in ("0.000", "0.025", "0.050"):
        (case_dir / wt).mkdir(parents=True)
    img_dir = case_dir / "postProcessing" / "images" / "T"
    _write_dummy_png(img_dir / "009_T_00000.png", QColor("#112233"))
    _write_dummy_png(img_dir / "009_T_00001.png", QColor("#445566"))
    _write_dummy_png(img_dir / "009_T_00002.png", QColor("#778899"))

    panels = discover_media_panels(case_dir, theta_range=(0.0, 180.0))
    assert "T" in panels
    assert [f.timestamp_s for f in panels["T"]] == pytest.approx([0.0, 0.025, 0.050])
    assert [f.theta_deg for f in panels["T"]] == pytest.approx([0.0, 90.0, 180.0])

    # Verify non-blocking async scan in MainWindow and bidirectional slider scrub in crank_angle mode
    configure_pyqtgraph()
    win = MainWindow()
    qtbot.addWidget(win)
    try:
        run = _make_cyclic_run(run_id="r_T", name="case_T", source_path=str(case_dir), theta_max=180.0)
        win.add_run(run)
        qtbot.waitUntil(lambda: win.media_scrubber.has_frames(), timeout=3000)
        assert win.media_scrubber.panel_combo.currentText() == "T"
        win.media_scrubber.slider.setValue(1)
        assert win.plot_stack.cursor_a_x == pytest.approx(90.0, abs=1e-3)
    finally:
        win.close()

