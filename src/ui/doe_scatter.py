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

"""Multi-case sweep / DOE job scanner and interactive scatter plot widget."""

from __future__ import annotations

import configparser
from dataclasses import dataclass, field
import math
from pathlib import Path
import threading
from typing import Any, Callable, Dict, List, Optional, Tuple, Union

import numpy as np
import pyqtgraph as pg
from PySide6.QtCore import QObject, QRunnable, Qt, QThreadPool, Signal
from PySide6.QtGui import QFont
from PySide6.QtWidgets import (
    QAbstractItemView,
    QComboBox,
    QFileDialog,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from ..io.internal_loader import parse_summary_csv
from .cursor_table import format_value
from .theme import (
    ACCENT_CYAN,
    BG_ELEVATED,
    BORDER_SUBTLE,
    MONO_FONT_FAMILY,
    TEXT_PRIMARY,
    TEXT_SECONDARY,
    TRACE_COLORS,
)


def _is_finite_number(val: Any) -> bool:
    if isinstance(val, bool):
        return False
    if isinstance(val, (int, float, np.number)):
        return math.isfinite(float(val))
    return False


def _coerce_ini_value(raw: str) -> Any:
    clean = " ".join(raw.split())
    try:
        val = float(clean)
        if math.isfinite(val):
            return val
    except ValueError:
        pass
    return clean


@dataclass
class DOECaseRecord:
    """Aggregated setup inputs and summary outputs for a single case."""

    case_name: str
    case_path: str
    inputs: Dict[str, Any] = field(default_factory=dict)
    outputs: Dict[str, Any] = field(default_factory=dict)


@dataclass
class DOEDataset:
    """Collection of `DOECaseRecord` entries scanned from a `<JOB>` directory."""

    job_dir: str
    records: List[DOECaseRecord] = field(default_factory=list)

    def numeric_input_keys(self) -> List[str]:
        """Return sorted input parameter keys that have at least one finite numeric value."""
        keys = set()
        for rec in self.records:
            for k, v in rec.inputs.items():
                if _is_finite_number(v):
                    keys.add(k)
        return sorted(keys)

    def varying_input_keys(self) -> List[str]:
        """Return sorted numeric input keys with more than one distinct value."""
        varying: List[str] = []
        for k in self.numeric_input_keys():
            vals = {
                float(rec.inputs[k])
                for rec in self.records
                if k in rec.inputs and _is_finite_number(rec.inputs[k])
            }
            if len(vals) > 1:
                varying.append(k)
        return varying

    def numeric_output_keys(self) -> List[str]:
        """Return sorted output metric keys that have at least one finite numeric value."""
        keys = set()
        for rec in self.records:
            for k, v in rec.outputs.items():
                if _is_finite_number(v):
                    keys.add(k)
        return sorted(keys)

    def all_numeric_keys(self) -> List[str]:
        """Return sorted union of numeric output and input keys."""
        return sorted(set(self.numeric_output_keys()) | set(self.numeric_input_keys()))

    @staticmethod
    def get_value(record: DOECaseRecord, key: str) -> Optional[float]:
        """Return finite float value for `key` from `outputs` or `inputs`, or None."""
        if key in record.outputs and _is_finite_number(record.outputs[key]):
            return float(record.outputs[key])
        if key in record.inputs and _is_finite_number(record.inputs[key]):
            return float(record.inputs[key])
        return None

    def extract_xy(
        self,
        x_key: str,
        y_key: str,
        color_key: Optional[str] = None,
    ) -> Tuple[np.ndarray, np.ndarray, Optional[np.ndarray], List[DOECaseRecord]]:
        """Extract aligned X, Y, optional color arrays, and matching case records."""
        xs: List[float] = []
        ys: List[float] = []
        cs: List[float] = []
        matched: List[DOECaseRecord] = []

        for rec in self.records:
            xv = self.get_value(rec, x_key)
            yv = self.get_value(rec, y_key)
            if xv is None or yv is None:
                continue
            xs.append(xv)
            ys.append(yv)
            matched.append(rec)
            if color_key:
                cv = self.get_value(rec, color_key)
                cs.append(cv if cv is not None else float("nan"))

        x_arr = np.asarray(xs, dtype=np.float64)
        y_arr = np.asarray(ys, dtype=np.float64)
        c_arr = np.asarray(cs, dtype=np.float64) if color_key else None
        return x_arr, y_arr, c_arr, matched


def _parse_case_inputs(case_dir: Path) -> Dict[str, Any]:
    cfg_path = case_dir / "fullCaseSetupDict"
    if not cfg_path.is_file():
        cfg_path = case_dir / "internalSetup"
    if not cfg_path.is_file():
        return {}

    parser = configparser.ConfigParser()
    parser.optionxform = str
    try:
        parser.read(cfg_path, encoding="utf-8")
    except Exception:
        return {}

    inputs: Dict[str, Any] = {}
    for section in parser.sections():
        for key, val in parser.items(section):
            inputs[f"{section}.{key}"] = _coerce_ini_value(val)
    return inputs


def scan_job_directory(
    job_dir: Union[str, Path],
    *,
    progress_cb: Optional[Callable[[str], None]] = None,
    cancel_event: Optional[threading.Event] = None,
) -> DOEDataset:
    """Scan `<job_dir>` (or `<job_dir>/CASES`) for cases and aggregate setup + summary metrics."""
    root = Path(job_dir).expanduser().resolve()
    scan_root = root / "CASES" if (root / "CASES").is_dir() else root

    records: List[DOECaseRecord] = []
    if not scan_root.is_dir():
        return DOEDataset(job_dir=str(root), records=records)

    subdirs = sorted([p for p in scan_root.iterdir() if p.is_dir()], key=lambda p: p.name.lower())
    for subdir in subdirs:
        if cancel_event is not None and cancel_event.is_set():
            break
        has_marker = any(
            (subdir / marker).is_file()
            for marker in ("summary.csv", "fullCaseSetupDict", "internalSetup")
        )
        if not has_marker:
            continue

        if progress_cb is not None:
            progress_cb(f"Scanning {subdir.name}...")

        inputs = _parse_case_inputs(subdir)
        outputs: Dict[str, Any] = {}
        summary_path = subdir / "summary.csv"
        if summary_path.is_file():
            try:
                outputs = parse_summary_csv(summary_path)
            except Exception:
                outputs = {}

        records.append(
            DOECaseRecord(
                case_name=subdir.name,
                case_path=str(subdir),
                inputs=inputs,
                outputs=outputs,
            )
        )

    return DOEDataset(job_dir=str(root), records=records)


class _DOEScanSignals(QObject):
    progress = Signal(str)
    finished = Signal(object)
    failed = Signal(str)


class DOEScanWorker(QRunnable):
    """Background `QRunnable` scanning a `<JOB>` directory for DOE metrics."""

    def __init__(self, job_dir: Union[str, Path]) -> None:
        super().__init__()
        self.job_dir = str(job_dir)
        self.signals = _DOEScanSignals()
        self._cancel_event = threading.Event()

    def cancel(self) -> None:
        self._cancel_event.set()

    def run(self) -> None:
        if self._cancel_event.is_set():
            return
        try:
            dataset = scan_job_directory(
                self.job_dir,
                progress_cb=lambda msg: self.signals.progress.emit(msg),
                cancel_event=self._cancel_event,
            )
        except Exception as exc:  # pragma: no cover - defensive
            if not self._cancel_event.is_set():
                self.signals.failed.emit(str(exc))
            return
        if not self._cancel_event.is_set():
            self.signals.finished.emit(dataset)


def _value_to_color(norm: float) -> str:
    """Map normalized `[0, 1]` value to a high-contrast dark-theme hex color."""
    if not math.isfinite(norm):
        return "#8B949E"
    t = max(0.0, min(1.0, norm))
    # Cyan (#00E5FF) -> Green (#00E676) -> Amber (#FFB300) -> Red (#FF5252)
    stops = [
        (0.0, (0, 229, 255)),
        (0.33, (0, 230, 118)),
        (0.67, (255, 179, 0)),
        (1.0, (255, 82, 82)),
    ]
    for i in range(len(stops) - 1):
        t0, c0 = stops[i]
        t1, c1 = stops[i + 1]
        if t <= t1:
            alpha = (t - t0) / max(1e-12, t1 - t0)
            r = int(round(c0[0] + alpha * (c1[0] - c0[0])))
            g = int(round(c0[1] + alpha * (c1[1] - c0[1])))
            b = int(round(c0[2] + alpha * (c1[2] - c0[2])))
            return f"#{r:02x}{g:02x}{b:02x}"
    return "#ff5252"


class DOEScatterWidget(QWidget):
    """Interactive DOE sweep scatter plot & case table; clicking a point loads the case."""

    case_selected = Signal(str)

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self._dataset: Optional[DOEDataset] = None
        self._plotted_records: List[DOECaseRecord] = []
        self._active_workers: List[DOEScanWorker] = []

        # Top controls
        top_row = QHBoxLayout()
        top_row.setContentsMargins(4, 4, 4, 0)
        top_row.setSpacing(6)

        self.scan_btn = QPushButton("Scan Job Folder…", self)
        self.scan_btn.clicked.connect(self._open_scan_dialog)
        top_row.addWidget(self.scan_btn)

        self.job_label = QLabel("No job scanned", self)
        self.job_label.setStyleSheet(f"color: {TEXT_SECONDARY};")
        top_row.addWidget(self.job_label, 1)

        self.count_label = QLabel("0 cases", self)
        self.count_label.setStyleSheet(
            f"font-family: {MONO_FONT_FAMILY}; font-size: 11px; color: {ACCENT_CYAN};"
        )
        top_row.addWidget(self.count_label)

        # Axis selectors
        axis_row = QHBoxLayout()
        axis_row.setContentsMargins(4, 0, 4, 0)
        axis_row.setSpacing(6)

        axis_row.addWidget(QLabel("X:", self))
        self.x_combo = QComboBox(self)
        self.x_combo.currentIndexChanged.connect(self._on_axis_changed)
        axis_row.addWidget(self.x_combo, 1)

        axis_row.addWidget(QLabel("Y:", self))
        self.y_combo = QComboBox(self)
        self.y_combo.currentIndexChanged.connect(self._on_axis_changed)
        axis_row.addWidget(self.y_combo, 1)

        axis_row.addWidget(QLabel("Color:", self))
        self.color_combo = QComboBox(self)
        self.color_combo.currentIndexChanged.connect(self._on_axis_changed)
        axis_row.addWidget(self.color_combo, 1)

        # Hover readout
        self.readout_label = QLabel("Click a point or double-click a row to load case.", self)
        self.readout_label.setStyleSheet(
            f"background-color: {BG_ELEVATED}; border-bottom: 1px solid {BORDER_SUBTLE}; "
            f"padding: 4px 8px; font-family: {MONO_FONT_FAMILY}; font-size: 11px; color: {TEXT_PRIMARY};"
        )

        # Scatter plot
        self.plot_widget = pg.PlotWidget(self)
        self.plot_item = self.plot_widget.getPlotItem()
        self.plot_item.showGrid(x=True, y=True, alpha=0.25)
        self.plot_item.setTitle("DOE Sweep Scatter", color=TEXT_PRIMARY, size="10pt")
        self.plot_item.getViewBox().setMenuEnabled(False)

        self.scatter_item = pg.ScatterPlotItem(size=10, hoverable=True)
        self.scatter_item.sigClicked.connect(self._on_points_clicked)
        self.scatter_item.sigHovered.connect(self._on_points_hovered)
        self.plot_item.addItem(self.scatter_item)

        # Table of plotted points
        self.case_table = QTableWidget(0, 4, self)
        self.case_table.setHorizontalHeaderLabels(["Case", "X", "Y", "Color"])
        self.case_table.setAlternatingRowColors(True)
        self.case_table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.case_table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.case_table.verticalHeader().setVisible(False)
        self.case_table.verticalHeader().setDefaultSectionSize(22)
        self.case_table.setMaximumHeight(160)
        self.case_table.cellDoubleClicked.connect(self._on_table_double_clicked)

        mono_font = QFont(MONO_FONT_FAMILY, 10)
        mono_font.setStyleHint(QFont.Monospace)
        self.case_table.setFont(mono_font)

        header = self.case_table.horizontalHeader()
        header.setSectionResizeMode(0, QHeaderView.Stretch)
        for idx in (1, 2, 3):
            header.setSectionResizeMode(idx, QHeaderView.ResizeToContents)

        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(4)
        layout.addLayout(top_row)
        layout.addLayout(axis_row)
        layout.addWidget(self.readout_label)
        layout.addWidget(self.plot_widget, 2)
        layout.addWidget(self.case_table, 1)

    def _open_scan_dialog(self) -> None:
        folder = QFileDialog.getExistingDirectory(self, "Select Job Directory for DOE Scan")
        if folder:
            self.scan_job_async(folder)

    def scan_job_async(self, job_dir: Union[str, Path]) -> DOEScanWorker:
        """Scan `job_dir` in `QThreadPool` without blocking the UI."""
        self.job_label.setText(f"Scanning {Path(job_dir).name}...")
        worker = DOEScanWorker(job_dir)
        self._active_workers.append(worker)
        worker.signals.progress.connect(self.job_label.setText)
        worker.signals.finished.connect(lambda ds, w=worker: self._on_scan_finished(w, ds))
        worker.signals.failed.connect(lambda msg, w=worker: self._on_scan_failed(w, msg))
        QThreadPool.globalInstance().start(worker)
        return worker

    def _on_scan_finished(self, worker: DOEScanWorker, dataset: DOEDataset) -> None:
        if worker in self._active_workers:
            self._active_workers.remove(worker)
        self.set_dataset(dataset)

    def _on_scan_failed(self, worker: DOEScanWorker, msg: str) -> None:
        if worker in self._active_workers:
            self._active_workers.remove(worker)
        self.job_label.setText(f"Scan failed: {msg}")

    def set_dataset(self, dataset: DOEDataset) -> None:
        """Populate axis selectors and scatter plot from `dataset`."""
        self._dataset = dataset
        self.job_label.setText(Path(dataset.job_dir).name or dataset.job_dir)
        self.count_label.setText(f"{len(dataset.records)} case(s)")

        all_keys = dataset.all_numeric_keys()
        in_keys = dataset.varying_input_keys() or dataset.numeric_input_keys()
        out_keys = dataset.numeric_output_keys()

        prev_x = self.x_combo.currentData()
        prev_y = self.y_combo.currentData()
        prev_c = self.color_combo.currentData()

        for combo in (self.x_combo, self.y_combo, self.color_combo):
            combo.blockSignals(True)
            combo.clear()

        self.color_combo.addItem("(None)", userData=None)
        for k in all_keys:
            self.x_combo.addItem(k, userData=k)
            self.y_combo.addItem(k, userData=k)
            self.color_combo.addItem(k, userData=k)

        default_x = prev_x if prev_x in all_keys else (in_keys[0] if in_keys else (all_keys[0] if all_keys else None))
        default_y = prev_y if prev_y in all_keys else (out_keys[0] if out_keys else (all_keys[-1] if all_keys else None))

        if default_x is not None:
            idx = self.x_combo.findData(default_x)
            if idx >= 0:
                self.x_combo.setCurrentIndex(idx)
        if default_y is not None:
            idx = self.y_combo.findData(default_y)
            if idx >= 0:
                self.y_combo.setCurrentIndex(idx)
        if prev_c is not None and prev_c in all_keys:
            idx = self.color_combo.findData(prev_c)
            if idx >= 0:
                self.color_combo.setCurrentIndex(idx)

        for combo in (self.x_combo, self.y_combo, self.color_combo):
            combo.blockSignals(False)

        self._refresh_scatter()

    def set_axes(
        self,
        x_key: str,
        y_key: str,
        color_key: Optional[str] = None,
    ) -> None:
        """Programmatically select X, Y, and optional Color parameter keys."""
        for combo, key in (
            (self.x_combo, x_key),
            (self.y_combo, y_key),
            (self.color_combo, color_key),
        ):
            idx = combo.findData(key)
            if idx >= 0:
                combo.blockSignals(True)
                combo.setCurrentIndex(idx)
                combo.blockSignals(False)
        self._refresh_scatter()

    def _on_axis_changed(self, _idx: int) -> None:
        self._refresh_scatter()

    def _refresh_scatter(self) -> None:
        self.scatter_item.clear()
        self._plotted_records = []
        self.case_table.setRowCount(0)

        if self._dataset is None:
            return
        x_key = self.x_combo.currentData()
        y_key = self.y_combo.currentData()
        color_key = self.color_combo.currentData()
        if not x_key or not y_key:
            return

        x_arr, y_arr, c_arr, records = self._dataset.extract_xy(x_key, y_key, color_key)
        self._plotted_records = records

        self.plot_item.setLabel("bottom", x_key)
        self.plot_item.setLabel("left", y_key)

        if len(records) == 0:
            self.readout_label.setText(f"No cases with finite {x_key} and {y_key}.")
            return

        norms: Optional[np.ndarray] = None
        if c_arr is not None:
            finite_c = c_arr[np.isfinite(c_arr)]
            if len(finite_c) > 0:
                c_min = float(np.min(finite_c))
                c_max = float(np.max(finite_c))
                span = c_max - c_min
                if span > 0:
                    norms = (c_arr - c_min) / span
                else:
                    norms = np.full_like(c_arr, 0.5)

        spots = []
        self.case_table.setRowCount(len(records))
        for idx, rec in enumerate(records):
            if norms is not None and math.isfinite(float(norms[idx])):
                col_hex = _value_to_color(float(norms[idx]))
            else:
                col_hex = TRACE_COLORS[0]

            spots.append(
                {
                    "pos": (float(x_arr[idx]), float(y_arr[idx])),
                    "brush": pg.mkBrush(col_hex),
                    "pen": pg.mkPen("#FFFFFF", width=0.8),
                    "size": 10,
                    "data": rec,
                }
            )

            self.case_table.setItem(idx, 0, QTableWidgetItem(rec.case_name))
            x_item = QTableWidgetItem(format_value(float(x_arr[idx])))
            x_item.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
            y_item = QTableWidgetItem(format_value(float(y_arr[idx])))
            y_item.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
            c_val = float(c_arr[idx]) if c_arr is not None else float("nan")
            c_item = QTableWidgetItem(format_value(c_val) if color_key else "—")
            c_item.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
            self.case_table.setItem(idx, 1, x_item)
            self.case_table.setItem(idx, 2, y_item)
            self.case_table.setItem(idx, 3, c_item)

        self.scatter_item.setData(spots)
        self.plot_item.enableAutoRange()
        self.readout_label.setText(f"Plotted {len(records)} case(s): {y_key} vs {x_key}")

    def _on_points_clicked(self, _plot, points) -> None:
        if not points:
            return
        rec = points[0].data()
        if isinstance(rec, DOECaseRecord):
            self.readout_label.setText(f"Selected: {rec.case_name}")
            self.case_selected.emit(rec.case_path)

    def _on_points_hovered(self, _plot, points) -> None:
        if not points:
            return
        pt = points[0]
        rec = pt.data()
        pos = pt.pos()
        if isinstance(rec, DOECaseRecord):
            self.readout_label.setText(
                f"{rec.case_name}  |  X={format_value(pos.x())}  Y={format_value(pos.y())}"
            )

    def _on_table_double_clicked(self, row: int, _col: int) -> None:
        if 0 <= row < len(self._plotted_records):
            self.case_selected.emit(self._plotted_records[row].case_path)

    def close_cleanup(self) -> None:
        """Cancel active scan workers on shutdown."""
        for worker in self._active_workers:
            worker.cancel()
        self._active_workers.clear()
