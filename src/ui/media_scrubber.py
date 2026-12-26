# Copyright (c) 2026 Zhi Sheng Chen
#
# Licensed under the PolyForm Noncommercial License 1.0.0 (the "License").
# You may not use this file except in compliance with the License. Any
# commercial use requires a separate commercial license from the copyright
# holder.
#
# You may obtain a copy of the License at:
#     https://polyformproject.org/licenses/noncommercial/1.0.0
#
# Or see the LICENSE file in the root of this repository.
#
# This software is provided "as is", without warranty of any kind, express or
# implied. See the License for the specific language governing permissions
# and limitations.

"""Synchronized Media Scrubber for `postProcessing/images/<panel>/*.png`."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import re
import threading
from typing import Dict, List, Optional, Sequence, Tuple, Union

import numpy as np
from PySide6.QtCore import QObject, QRunnable, Qt, QThreadPool, Signal
from PySide6.QtGui import QPixmap
from PySide6.QtWidgets import (
    QComboBox,
    QHBoxLayout,
    QLabel,
    QPushButton,
    QSizePolicy,
    QSlider,
    QVBoxLayout,
    QWidget,
)

from ..core.models import TelemetryRun
from .theme import BG_PANEL, BORDER_SUBTLE, MONO_FONT_FAMILY, TEXT_SECONDARY

_IMAGE_EXTENSIONS = frozenset({".png", ".jpg", ".jpeg"})

_THETA_NAME_RE = re.compile(
    r"(?:theta|crank|deg)[_= -]?([-+]?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?)",
    re.IGNORECASE,
)
# Match explicit lowercase time tags (`t_0.005s`, `t=0.05`, `t0.025`, `t=5`, `t5s`, `t1e-3`)
# without misparsing capital-T temperature panel frames (`009_T_00005.png`) or
# zero-padded integer frame indices (`case_t_00005.png`).
_TIME_NAME_RE = re.compile(
    r"(?:^|[_\-/])t(?:"
    r"=(?P<eq>[-+]?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?)s?"
    r"|[_\-]?(?P<sec>[-+]?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?)s"
    r"|[_\-]?(?P<flt>[-+]?(?:\d+\.\d+(?:[eE][-+]?\d+)?|\d+[eE][-+]?\d+))"
    r")(?:$|[_\-.])"
)
_BARE_FLOAT_RE = re.compile(r"^([-+]?\d+\.\d+(?:[eE][-+]?\d+)?)$")
_INDEX_SUFFIX_RE = re.compile(r"(\d+)$")


@dataclass(frozen=True)
class MediaFrame:
    """Single rendered ParaView/post-processing frame and its associated coordinates."""

    path: Path
    timestamp_s: Optional[float]
    theta_deg: Optional[float]
    frame_index: int
    label: str = ""


def extract_frame_timestamp(filename: str) -> Tuple[Optional[float], Optional[float], Optional[int]]:
    """Extract `(timestamp_s, theta_deg, frame_index)` from an image filename."""
    stem = Path(filename).stem

    theta_match = _THETA_NAME_RE.search(stem)
    theta_deg = float(theta_match.group(1)) if theta_match else None

    time_match = _TIME_NAME_RE.search(stem)
    timestamp_s: Optional[float] = None
    if time_match:
        raw_t = time_match.group("eq") or time_match.group("sec") or time_match.group("flt")
        if raw_t is not None:
            timestamp_s = float(raw_t)
    else:
        bare = _BARE_FLOAT_RE.match(stem)
        if bare:
            timestamp_s = float(bare.group(1))

    idx_match = _INDEX_SUFFIX_RE.search(stem)
    frame_index = int(idx_match.group(1)) if idx_match else None
    return timestamp_s, theta_deg, frame_index


def discover_case_write_times(case_dir: Union[str, Path]) -> List[float]:
    """Return sorted numeric OpenFOAM write-time directories in `case_dir`."""
    root = Path(case_dir)
    if not root.is_dir():
        return []
    times: List[float] = []
    for child in root.iterdir():
        if not child.is_dir():
            continue
        try:
            t_val = float(child.name)
        except ValueError:
            continue
        times.append(t_val)
    times.sort()
    return times


def _run_time_and_theta_bounds(
    run: Optional[TelemetryRun],
) -> Tuple[Optional[Tuple[float, float]], Optional[Tuple[float, float]]]:
    if run is None:
        return None, None
    t_min: Optional[float] = None
    t_max: Optional[float] = None
    th_min: Optional[float] = None
    th_max: Optional[float] = None
    for ch in run.channels.values():
        if ch.time_s is not None and len(ch.time_s) > 0:
            lo = float(np.nanmin(ch.time_s))
            hi = float(np.nanmax(ch.time_s))
            t_min = lo if t_min is None else min(t_min, lo)
            t_max = hi if t_max is None else max(t_max, hi)
        if ch.theta_deg is not None and len(ch.theta_deg) > 0:
            lo = float(np.nanmin(ch.theta_deg))
            hi = float(np.nanmax(ch.theta_deg))
            th_min = lo if th_min is None else min(th_min, lo)
            th_max = hi if th_max is None else max(th_max, hi)
    time_range = (t_min, t_max) if (t_min is not None and t_max is not None) else None
    theta_range = (th_min, th_max) if (th_min is not None and th_max is not None) else None
    return time_range, theta_range


def discover_media_panels(
    case_dir: Union[str, Path],
    *,
    write_times: Optional[Sequence[float]] = None,
    time_range: Optional[Tuple[float, float]] = None,
    theta_range: Optional[Tuple[float, float]] = None,
) -> Dict[str, List[MediaFrame]]:
    """Discover `postProcessing/images/<panel>/*.png` and align frames to timestamps."""
    images_root = Path(case_dir) / "postProcessing" / "images"
    if not images_root.is_dir():
        return {}

    panel_dirs: Dict[str, List[Path]] = {}
    top_files = sorted(
        p for p in images_root.iterdir() if p.is_file() and p.suffix.lower() in _IMAGE_EXTENSIONS
    )
    if top_files:
        panel_dirs["default"] = top_files

    for sub in sorted(images_root.iterdir()):
        if not sub.is_dir():
            continue
        files = sorted(
            p for p in sub.iterdir() if p.is_file() and p.suffix.lower() in _IMAGE_EXTENSIONS
        )
        if files:
            panel_dirs[sub.name] = files

    if not panel_dirs:
        return {}

    resolved_write_times = (
        list(write_times) if write_times is not None else discover_case_write_times(case_dir)
    )

    panels: Dict[str, List[MediaFrame]] = {}
    for panel_name, paths in panel_dirs.items():
        parsed = [(p, *extract_frame_timestamp(p.name)) for p in paths]
        # Sort by explicit time, then theta, then frame index, then filename
        parsed.sort(
            key=lambda item: (
                item[1] if item[1] is not None else float("inf"),
                item[2] if item[2] is not None else float("inf"),
                item[3] if item[3] is not None else float("inf"),
                item[0].name,
            )
        )
        n = len(parsed)
        frames: List[MediaFrame] = []
        for seq_idx, (path, t_val, th_val, file_idx) in enumerate(parsed):
            idx = file_idx if file_idx is not None else seq_idx
            resolved_t = t_val
            resolved_th = th_val

            if resolved_t is None and len(resolved_write_times) == n:
                resolved_t = float(resolved_write_times[seq_idx])
            elif resolved_t is None and time_range is not None and n > 1:
                t0, t1 = time_range
                resolved_t = float(t0 + (seq_idx / (n - 1)) * (t1 - t0))
            elif resolved_t is None and time_range is not None and n == 1:
                resolved_t = float(time_range[0])

            if resolved_th is None and theta_range is not None and n > 1:
                a0, a1 = theta_range
                resolved_th = float(a0 + (seq_idx / (n - 1)) * (a1 - a0))
            elif resolved_th is None and theta_range is not None and n == 1:
                resolved_th = float(theta_range[0])

            frames.append(
                MediaFrame(
                    path=path,
                    timestamp_s=resolved_t,
                    theta_deg=resolved_th,
                    frame_index=idx,
                    label=path.name,
                )
            )
        panels[panel_name] = frames
    return panels


def match_nearest_frame(
    frames: Sequence[MediaFrame],
    target_value: float,
    *,
    mode: str = "time",
) -> Optional[Tuple[int, MediaFrame]]:
    """Return `(index, MediaFrame)` closest to `target_value` for the given coordinate mode."""
    if not frames:
        return None

    best_idx = 0
    best_dist = float("inf")
    norm_mode = mode.strip().lower()

    for idx, frame in enumerate(frames):
        if norm_mode in ("crank_angle", "cycle_fold") and frame.theta_deg is not None:
            diff = abs((frame.theta_deg - target_value + 180.0) % 360.0 - 180.0)
        elif norm_mode == "unwrapped_theta" and frame.theta_deg is not None:
            diff = abs(frame.theta_deg - target_value)
        elif norm_mode == "time" and frame.timestamp_s is not None:
            diff = abs(frame.timestamp_s - target_value)
        elif frame.timestamp_s is not None:
            diff = abs(frame.timestamp_s - target_value)
        elif frame.theta_deg is not None:
            diff = abs(frame.theta_deg - target_value)
        else:
            diff = abs(float(frame.frame_index) - target_value)

        if diff < best_dist:
            best_dist = diff
            best_idx = idx

    return best_idx, frames[best_idx]


def _cursor_x_to_time(run: Optional[TelemetryRun], cursor_x: float, x_mode: str) -> Optional[float]:
    if x_mode == "time":
        return float(cursor_x)
    if run is None:
        return None
    for ch in run.channels.values():
        if ch.time_s is None or len(ch.time_s) == 0:
            continue
        if x_mode in ("crank_angle", "cycle_fold") and ch.theta_deg is not None:
            wrapped = np.mod(ch.theta_deg, 360.0)
            dist = np.abs((wrapped - cursor_x + 180.0) % 360.0 - 180.0)
            return float(ch.time_s[int(np.argmin(dist))])
        if x_mode == "unwrapped_theta" and ch.theta_deg is not None:
            dist = np.abs(ch.theta_deg - cursor_x)
            return float(ch.time_s[int(np.argmin(dist))])
        if x_mode == "iteration" and ch.iteration is not None:
            dist = np.abs(ch.iteration.astype(np.float64) - cursor_x)
            return float(ch.time_s[int(np.argmin(dist))])
    return None


class _MediaScanSignals(QObject):
    """Qt signals emitted by `_MediaScanWorker`."""

    finished = Signal(int, object)


class _MediaScanWorker(QRunnable):
    """Background `QRunnable` that scans `postProcessing/images/` off the GUI thread."""

    def __init__(
        self,
        generation: int,
        specs: List[Tuple[str, str, Optional[Tuple[float, float]], Optional[Tuple[float, float]]]],
        cancel_event: threading.Event,
    ) -> None:
        super().__init__()
        self.generation = generation
        self.specs = specs
        self.cancel_event = cancel_event
        self.signals = _MediaScanSignals()

    def run(self) -> None:
        if self.cancel_event.is_set():
            return
        panels_by_run: Dict[str, Dict[str, List[MediaFrame]]] = {}
        for run_id, source_path, time_range, theta_range in self.specs:
            if self.cancel_event.is_set():
                return
            if not source_path:
                continue
            try:
                panels = discover_media_panels(
                    source_path,
                    time_range=time_range,
                    theta_range=theta_range,
                )
            except OSError:
                continue
            if panels:
                panels_by_run[run_id] = panels
        if not self.cancel_event.is_set():
            self.signals.finished.emit(self.generation, panels_by_run)


class MediaScrubberWidget(QWidget):
    """Optional dockable viewer scrubbing `postProcessing/images/<panel>/*.png`."""

    frame_scrubbed_time = Signal(float)
    frame_scrubbed = Signal(object)

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self._runs: Dict[str, TelemetryRun] = {}
        self._panels_by_run: Dict[str, Dict[str, List[MediaFrame]]] = {}
        self._pixmap_cache: Dict[str, QPixmap] = {}
        self._current_frames: List[MediaFrame] = []
        self._current_index: int = -1
        self._syncing_programmatically: bool = False
        self._scan_generation: int = 0
        self._cancel_event = threading.Event()
        self._active_workers: List[_MediaScanWorker] = []

        self._setup_ui()

    def _setup_ui(self) -> None:
        layout = QVBoxLayout(self)
        layout.setContentsMargins(6, 6, 6, 6)
        layout.setSpacing(6)

        top_row = QHBoxLayout()
        top_row.addWidget(QLabel("Case:", self))
        self.case_combo = QComboBox(self)
        self.case_combo.currentIndexChanged.connect(self._on_case_changed)
        top_row.addWidget(self.case_combo, 1)

        top_row.addWidget(QLabel("Panel:", self))
        self.panel_combo = QComboBox(self)
        self.panel_combo.currentIndexChanged.connect(self._on_panel_changed)
        top_row.addWidget(self.panel_combo, 1)
        layout.addLayout(top_row)

        self.image_label = QLabel("No ParaView frames found in postProcessing/images/.", self)
        self.image_label.setAlignment(Qt.AlignCenter)
        self.image_label.setMinimumHeight(180)
        self.image_label.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Expanding)
        self.image_label.setStyleSheet(
            f"background-color: {BG_PANEL}; border: 1px solid {BORDER_SUBTLE}; color: {TEXT_SECONDARY};"
        )
        layout.addWidget(self.image_label, 1)

        ctrl_row = QHBoxLayout()
        self.prev_btn = QPushButton("◀", self)
        self.prev_btn.setFixedWidth(30)
        self.prev_btn.clicked.connect(lambda: self._step_frame(-1))
        ctrl_row.addWidget(self.prev_btn)

        self.slider = QSlider(Qt.Horizontal, self)
        self.slider.setMinimum(0)
        self.slider.setMaximum(0)
        self.slider.setEnabled(False)
        self.slider.valueChanged.connect(self._on_slider_changed)
        ctrl_row.addWidget(self.slider, 1)

        self.next_btn = QPushButton("▶", self)
        self.next_btn.setFixedWidth(30)
        self.next_btn.clicked.connect(lambda: self._step_frame(1))
        ctrl_row.addWidget(self.next_btn)
        layout.addLayout(ctrl_row)

        self.info_label = QLabel("Frame —", self)
        self.info_label.setStyleSheet(
            f"font-family: {MONO_FONT_FAMILY}; font-size: 11px; color: {TEXT_SECONDARY};"
        )
        layout.addWidget(self.info_label)

    @property
    def current_frame(self) -> Optional[MediaFrame]:
        """Return the currently displayed `MediaFrame`, or None."""
        if 0 <= self._current_index < len(self._current_frames):
            return self._current_frames[self._current_index]
        return None

    def has_frames(self) -> bool:
        """Return True if the active panel has at least one frame."""
        return bool(self._current_frames)

    def _apply_scanned_panels(
        self,
        panels_by_run: Dict[str, Dict[str, List[MediaFrame]]],
    ) -> None:
        prev_run_id = self.case_combo.currentData()
        self._panels_by_run = panels_by_run
        self._pixmap_cache.clear()

        self.case_combo.blockSignals(True)
        self.case_combo.clear()
        for run_id, run in self._runs.items():
            if run_id in self._panels_by_run:
                self.case_combo.addItem(run.name, userData=run_id)
        if prev_run_id is not None:
            idx = self.case_combo.findData(prev_run_id)
            if idx >= 0:
                self.case_combo.setCurrentIndex(idx)
        self.case_combo.blockSignals(False)
        self._on_case_changed(self.case_combo.currentIndex())

    def set_runs(self, runs: Dict[str, TelemetryRun]) -> None:
        """Synchronously scan loaded runs for `postProcessing/images/<panel>/*.png` frames."""
        self._scan_generation += 1
        self._runs = dict(runs)
        panels_by_run: Dict[str, Dict[str, List[MediaFrame]]] = {}
        for run_id, run in self._runs.items():
            if not run.source_path:
                continue
            time_range, theta_range = _run_time_and_theta_bounds(run)
            panels = discover_media_panels(
                run.source_path,
                time_range=time_range,
                theta_range=theta_range,
            )
            if panels:
                panels_by_run[run_id] = panels
        self._apply_scanned_panels(panels_by_run)

    def set_runs_async(self, runs: Dict[str, TelemetryRun]) -> None:
        """Scan loaded runs for `postProcessing/images/<panel>/*.png` off the GUI thread."""
        self._scan_generation += 1
        gen = self._scan_generation
        self._runs = dict(runs)

        specs: List[Tuple[str, str, Optional[Tuple[float, float]], Optional[Tuple[float, float]]]] = []
        for run_id, run in self._runs.items():
            if not run.source_path:
                continue
            time_range, theta_range = _run_time_and_theta_bounds(run)
            specs.append((run_id, run.source_path, time_range, theta_range))

        if not specs:
            self._apply_scanned_panels({})
            return

        worker = _MediaScanWorker(gen, specs, self._cancel_event)
        self._active_workers.append(worker)
        worker.signals.finished.connect(
            lambda g, panels, w=worker: self._on_async_scan_finished(w, g, panels)
        )
        QThreadPool.globalInstance().start(worker)

    def _on_async_scan_finished(
        self,
        worker: _MediaScanWorker,
        generation: int,
        panels_by_run: Dict[str, Dict[str, List[MediaFrame]]],
    ) -> None:
        if worker in self._active_workers:
            self._active_workers.remove(worker)
        if generation != self._scan_generation or self._cancel_event.is_set():
            return
        self._apply_scanned_panels(panels_by_run)

    def close_cleanup(self) -> None:
        """Cancel any in-flight background media directory scans."""
        self._cancel_event.set()
        self._active_workers.clear()

    def _on_case_changed(self, _idx: int) -> None:
        prev_panel = self.panel_combo.currentData()
        self.panel_combo.blockSignals(True)
        self.panel_combo.clear()
        run_id = self.case_combo.currentData()
        panels = self._panels_by_run.get(run_id, {}) if run_id is not None else {}
        for panel_name in panels:
            self.panel_combo.addItem(panel_name, userData=panel_name)
        if prev_panel is not None:
            p_idx = self.panel_combo.findData(prev_panel)
            if p_idx >= 0:
                self.panel_combo.setCurrentIndex(p_idx)
        self.panel_combo.blockSignals(False)
        self._on_panel_changed(self.panel_combo.currentIndex())

    def _on_panel_changed(self, _idx: int) -> None:
        run_id = self.case_combo.currentData()
        panel_name = self.panel_combo.currentData()
        frames = (
            self._panels_by_run.get(run_id, {}).get(panel_name, [])
            if run_id is not None and panel_name is not None
            else []
        )
        self._current_frames = list(frames)
        self.slider.blockSignals(True)
        if self._current_frames:
            self.slider.setEnabled(True)
            self.slider.setMinimum(0)
            self.slider.setMaximum(len(self._current_frames) - 1)
            self.slider.setValue(0)
            self.slider.blockSignals(False)
            self._display_frame_index(0)
        else:
            self.slider.setEnabled(False)
            self.slider.setMaximum(0)
            self.slider.blockSignals(False)
            self._current_index = -1
            self.image_label.setPixmap(QPixmap())
            self.image_label.setText("No ParaView frames found in postProcessing/images/.")
            self.info_label.setText("Frame —")

    def _display_frame_index(self, idx: int) -> None:
        if not (0 <= idx < len(self._current_frames)):
            return
        self._current_index = idx
        frame = self._current_frames[idx]

        key = str(frame.path)
        pix = self._pixmap_cache.get(key)
        if pix is None:
            pix = QPixmap(key)
            if len(self._pixmap_cache) > 64:
                self._pixmap_cache.clear()
            self._pixmap_cache[key] = pix

        if not pix.isNull():
            target_size = self.image_label.size()
            if target_size.width() > 10 and target_size.height() > 10:
                scaled = pix.scaled(target_size, Qt.KeepAspectRatio, Qt.SmoothTransformation)
                self.image_label.setPixmap(scaled)
            else:
                self.image_label.setPixmap(pix)
            self.image_label.setText("")
        else:
            self.image_label.setPixmap(QPixmap())
            self.image_label.setText(f"Unable to load image:\n{frame.label}")

        coord_parts: List[str] = [f"Frame {idx + 1}/{len(self._current_frames)}"]
        if frame.timestamp_s is not None:
            coord_parts.append(f"t={frame.timestamp_s:.5g}s")
        if frame.theta_deg is not None:
            coord_parts.append(f"θ={frame.theta_deg:.1f}°")
        coord_parts.append(frame.label)
        self.info_label.setText(" | ".join(coord_parts))

    def _on_slider_changed(self, idx: int) -> None:
        self._display_frame_index(idx)
        if not self._syncing_programmatically:
            frame = self.current_frame
            if frame is not None:
                self.frame_scrubbed.emit(frame)
                if frame.timestamp_s is not None:
                    self.frame_scrubbed_time.emit(frame.timestamp_s)

    def _step_frame(self, delta: int) -> None:
        if not self._current_frames:
            return
        target = max(0, min(len(self._current_frames) - 1, self._current_index + delta))
        self.slider.setValue(target)

    def sync_to_cursor(
        self,
        cursor_x: Optional[float],
        x_mode: str,
        run: Optional[TelemetryRun] = None,
    ) -> Optional[MediaFrame]:
        """Jump to the frame nearest to `cursor_x` without emitting manual-scrub feedback."""
        if cursor_x is None or not self._current_frames:
            return None

        active_run = self._runs.get(self.case_combo.currentData()) or run
        sample = self._current_frames[0]

        if x_mode in ("crank_angle", "cycle_fold", "unwrapped_theta") and sample.theta_deg is not None:
            matched = match_nearest_frame(self._current_frames, cursor_x, mode=x_mode)
        else:
            target_t = _cursor_x_to_time(active_run, cursor_x, x_mode)
            if target_t is not None and sample.timestamp_s is not None:
                matched = match_nearest_frame(self._current_frames, target_t, mode="time")
            else:
                matched = match_nearest_frame(self._current_frames, cursor_x, mode=x_mode)

        if matched is None:
            return None
        idx, frame = matched
        if idx == self._current_index:
            return frame
        self._syncing_programmatically = True
        try:
            if self.slider.value() != idx:
                self.slider.setValue(idx)
            else:
                self._display_frame_index(idx)
        finally:
            self._syncing_programmatically = False
        return frame

    def resizeEvent(self, event) -> None:  # pragma: no cover - Qt resize hook
        super().resizeEvent(event)
        if 0 <= self._current_index < len(self._current_frames):
            self._display_frame_index(self._current_index)
