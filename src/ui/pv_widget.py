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

"""Bidirectional P–V diagram widget for cyclic simulations."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

import numpy as np
import pyqtgraph as pg
from PySide6.QtCore import QElapsedTimer, Qt, Signal
from PySide6.QtGui import QColor, QFont, QIcon, QPixmap
from PySide6.QtWidgets import (
    QAbstractItemView,
    QHeaderView,
    QLabel,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from ..core.models import TelemetryRun
from ..core.thermo_math import (
    PVLoopResult,
    extract_pv_loop,
    find_nearest_theta_on_pv,
    interpolate_pv_state,
)
from ..core.units import display_to_si, si_to_display
from ..core.workspace import CaseConfig
from .cursor_table import format_value
from .theme import (
    ACCENT_CYAN,
    BG_ELEVATED,
    BORDER_SUBTLE,
    MONO_FONT_FAMILY,
    TEXT_PRIMARY,
    TEXT_SECONDARY,
)


@dataclass
class _PlottedPVLoop:
    run_id: str
    case_name: str
    color: str
    loop: PVLoopResult
    v_unit: str
    p_unit: str
    p_dim: str
    halo_scatter: pg.ScatterPlotItem
    core_scatter: pg.ScatterPlotItem


def _make_swatch_icon(hex_color: str) -> QIcon:
    pix = QPixmap(10, 10)
    pix.fill(QColor(hex_color))
    return QIcon(pix)


class PVDiagramWidget(QWidget):
    """2D P–V loop plot bidirectionally linked to the stacked crosshair."""

    theta_hovered = Signal(float)
    theta_clicked = Signal(float)

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self._loops: List[_PlottedPVLoop] = []
        self._baseline_run_id: Optional[str] = None
        self._x_mode: str = "crank_angle"
        self._cursor_x: Optional[float] = None
        self._v_unit: str = "m³"
        self._p_unit: str = "Pa"
        self._p_dim: str = "pressure"

        self.readout_label = QLabel("P–V State: —")
        self.readout_label.setStyleSheet(
            f"background-color: {BG_ELEVATED}; "
            f"border-bottom: 1px solid {BORDER_SUBTLE}; "
            f"padding: 4px 8px; "
            f"font-family: {MONO_FONT_FAMILY}; font-size: 11px; color: {TEXT_PRIMARY};"
        )

        self.plot_widget = pg.PlotWidget(self)
        self.plot_item = self.plot_widget.getPlotItem()
        self.plot_item.showGrid(x=True, y=True, alpha=0.25)
        self.plot_item.setTitle("P–V Diagram", color=TEXT_PRIMARY, size="10pt")
        self.plot_item.getViewBox().setMenuEnabled(False)

        self._move_timer = QElapsedTimer()
        self._move_timer.start()

        scene = self.plot_widget.scene()
        scene.sigMouseMoved.connect(self._on_scene_mouse_moved)
        scene.sigMouseClicked.connect(self._on_scene_mouse_clicked)
        self._scene_connected: bool = True

        cols = ["Case", "∮ P dV (J)", "AVG_POWER (W)", "P_mean", "P_ratio"]
        self.kpi_table = QTableWidget(0, len(cols), self)
        self.kpi_table.setHorizontalHeaderLabels(cols)
        self.kpi_table.setAlternatingRowColors(True)
        self.kpi_table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.kpi_table.setSelectionMode(QAbstractItemView.NoSelection)
        self.kpi_table.verticalHeader().setVisible(False)
        self.kpi_table.verticalHeader().setDefaultSectionSize(22)
        self.kpi_table.setMaximumHeight(160)

        mono_font = QFont(MONO_FONT_FAMILY, 10)
        mono_font.setStyleHint(QFont.Monospace)
        self.kpi_table.setFont(mono_font)

        header = self.kpi_table.horizontalHeader()
        header.setSectionResizeMode(0, QHeaderView.Stretch)
        for idx in range(1, len(cols)):
            header.setSectionResizeMode(idx, QHeaderView.ResizeToContents)

        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(4)
        layout.addWidget(self.readout_label)
        layout.addWidget(self.plot_widget, 2)
        layout.addWidget(self.kpi_table, 1)

    @property
    def loops(self) -> List[PVLoopResult]:
        """Return currently plotted `PVLoopResult` objects."""
        return [item.loop for item in self._loops]

    def close_cleanup(self) -> None:
        """Disconnect scene signals before widget destruction."""
        if not self._scene_connected:
            return
        self._scene_connected = False
        scene = self.plot_widget.scene()
        if scene is not None:
            try:
                scene.sigMouseMoved.disconnect(self._on_scene_mouse_moved)
            except (RuntimeError, TypeError):
                pass
            try:
                scene.sigMouseClicked.disconnect(self._on_scene_mouse_clicked)
            except (RuntimeError, TypeError):
                pass

    def _resolve_units(
        self,
        runs: Dict[str, TelemetryRun],
        case_configs: List[CaseConfig],
    ) -> Tuple[str, str, str]:
        v_unit, p_unit, p_dim = "m³", "Pa", "pressure"
        for cfg in case_configs:
            if not cfg.visible:
                continue
            run = runs.get(cfg.run_id)
            if run is None:
                continue
            v_ch = run.get_channel("gas.volume") or run.get_channel("gasState/volume")
            p_ch = run.get_channel("gas.pressure") or run.get_channel("gasAvg/volAverage(p)")
            if v_ch is not None:
                v_unit = v_ch.display_unit
            if p_ch is not None:
                p_unit = p_ch.display_unit
                p_dim = p_ch.dimension
            if cfg.run_id == self._baseline_run_id:
                break
        return v_unit, p_unit, p_dim

    def set_data(
        self,
        runs: Dict[str, TelemetryRun],
        case_configs: List[CaseConfig],
        baseline_run_id: Optional[str],
        x_mode: str = "crank_angle",
        cycle_filter: Optional[int] = None,
    ) -> None:
        """Extract P–V loops for visible cyclic cases and render curves + KPI table."""
        self._baseline_run_id = baseline_run_id
        self._x_mode = x_mode
        self._loops.clear()
        self.plot_item.clear()

        self._v_unit, self._p_unit, self._p_dim = self._resolve_units(runs, case_configs)
        self.plot_item.setLabel("bottom", "Gas Volume", units=self._v_unit)
        self.plot_item.setLabel("left", "Pressure", units=self._p_unit)

        for cfg in case_configs:
            if not cfg.visible:
                continue
            run = runs.get(cfg.run_id)
            if run is None or run.run_mode != "cyclic":
                continue
            loop = extract_pv_loop(run, cycle_filter=cycle_filter)
            if loop is None:
                continue

            p_dim = loop.pressure_dimension or self._p_dim
            p_unit = self._p_unit if p_dim == self._p_dim else (
                "m²/s²" if p_dim == "kinematic_pressure" else "Pa"
            )
            v_disp = np.asarray(
                si_to_display(loop.volume_si, self._v_unit, dimension="volume"),
                dtype=np.float64,
            )
            p_disp = np.asarray(
                si_to_display(loop.pressure_si, p_unit, dimension=p_dim),
                dtype=np.float64,
            )
            if loop.closed and len(v_disp) >= 3:
                v_plot = np.append(v_disp, v_disp[0])
                p_plot = np.append(p_disp, p_disp[0])
            else:
                v_plot, p_plot = v_disp, p_disp

            pen_style = Qt.DashLine if run.source_type == "experimental" else Qt.SolidLine
            self.plot_item.plot(
                v_plot,
                p_plot,
                pen=pg.mkPen(cfg.color, width=1.8, style=pen_style),
            )

            qcol = QColor(cfg.color)
            halo_col = QColor(qcol)
            halo_col.setAlpha(95)
            halo = pg.ScatterPlotItem(
                size=16,
                brush=pg.mkBrush(halo_col),
                pen=pg.mkPen(cfg.color, width=1),
            )
            core = pg.ScatterPlotItem(
                size=7,
                brush=pg.mkBrush(cfg.color),
                pen=pg.mkPen("#FFFFFF", width=1.2),
            )
            halo.setZValue(90)
            core.setZValue(91)
            halo.hide()
            core.hide()
            self.plot_item.addItem(halo)
            self.plot_item.addItem(core)

            self._loops.append(
                _PlottedPVLoop(
                    run_id=run.run_id,
                    case_name=cfg.name,
                    color=cfg.color,
                    loop=loop,
                    v_unit=self._v_unit,
                    p_unit=p_unit,
                    p_dim=p_dim,
                    halo_scatter=halo,
                    core_scatter=core,
                )
            )

        self._refresh_kpi_table()
        self.set_cursor_x(self._cursor_x, x_mode)

    def _refresh_kpi_table(self) -> None:
        self.kpi_table.setHorizontalHeaderLabels(
            ["Case", "∮ P dV (J)", "AVG_POWER (W)", f"P_mean ({self._p_unit})", "P_ratio"]
        )
        self.kpi_table.setUpdatesEnabled(False)
        try:
            self.kpi_table.setRowCount(len(self._loops))
            for idx, entry in enumerate(self._loops):
                lp = entry.loop
                case_item = QTableWidgetItem(_make_swatch_icon(entry.color), entry.case_name)
                case_item.setForeground(QColor(TEXT_PRIMARY))
                self.kpi_table.setItem(idx, 0, case_item)

                p_mean_disp = float(
                    si_to_display(lp.mean_pressure_pa, entry.p_unit, dimension=entry.p_dim)
                )
                vals = [
                    format_value(lp.work_j),
                    format_value(lp.avg_power_w),
                    format_value(p_mean_disp),
                    format_value(lp.pressure_ratio),
                ]
                for col, txt in enumerate(vals, start=1):
                    item = QTableWidgetItem(txt)
                    item.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
                    item.setForeground(QColor(ACCENT_CYAN if col == 1 else TEXT_PRIMARY))
                    self.kpi_table.setItem(idx, col, item)
        finally:
            self.kpi_table.setUpdatesEnabled(True)

    def set_cursor_x(self, x_val: Optional[float], x_mode: str = "crank_angle") -> None:
        """Move glowing state markers along every visible P–V loop to match `x_val`."""
        self._cursor_x = float(x_val) if x_val is not None else None
        self._x_mode = x_mode

        if self._cursor_x is None or not self._loops:
            for entry in self._loops:
                entry.halo_scatter.hide()
                entry.core_scatter.hide()
            self.readout_label.setText("P–V State: —")
            return

        readout_parts: List[str] = []
        for entry in self._loops:
            state = interpolate_pv_state(entry.loop, self._cursor_x, x_mode)
            if state is None:
                entry.halo_scatter.hide()
                entry.core_scatter.hide()
                continue
            v_si, p_si = state
            v_disp = float(si_to_display(v_si, entry.v_unit, dimension="volume"))
            p_disp = float(si_to_display(p_si, entry.p_unit, dimension=entry.p_dim))
            entry.halo_scatter.setData([v_disp], [p_disp])
            entry.core_scatter.setData([v_disp], [p_disp])
            entry.halo_scatter.show()
            entry.core_scatter.show()
            if not readout_parts or entry.run_id == self._baseline_run_id:
                readout_parts = [
                    f"X={format_value(self._cursor_x)} | "
                    f"V={format_value(v_disp)} {entry.v_unit} | "
                    f"P={format_value(p_disp)} {entry.p_unit}"
                ]

        if readout_parts:
            self.readout_label.setText(readout_parts[0])
        else:
            self.readout_label.setText(f"P–V State (X={format_value(self._cursor_x)}): out of range")

    def _primary_loop(self) -> Optional[_PlottedPVLoop]:
        if not self._loops:
            return None
        for entry in self._loops:
            if entry.run_id == self._baseline_run_id:
                return entry
        return self._loops[0]

    def _map_scene_to_nearest_x(self, scene_pos) -> Optional[float]:
        primary = self._primary_loop()
        if primary is None or not self.plot_item.sceneBoundingRect().contains(scene_pos):
            return None
        view_pt = self.plot_item.getViewBox().mapSceneToView(scene_pos)
        v_si = float(display_to_si(float(view_pt.x()), primary.v_unit, dimension="volume"))
        p_si = float(display_to_si(float(view_pt.y()), primary.p_unit, dimension=primary.p_dim))
        target_mode = (
            self._x_mode
            if self._x_mode in ("crank_angle", "unwrapped_theta", "time", "cycle_fold")
            else "crank_angle"
        )
        return find_nearest_theta_on_pv(primary.loop, v_si, p_si, x_mode=target_mode)

    def _on_scene_mouse_moved(self, pos) -> None:
        if self._move_timer.isValid() and self._move_timer.elapsed() < 16:
            return
        self._move_timer.restart()
        x_hit = self._map_scene_to_nearest_x(pos)
        if x_hit is not None:
            self.theta_hovered.emit(x_hit)

    def _on_scene_mouse_clicked(self, event) -> None:
        if event.button() != Qt.LeftButton:
            return
        x_hit = self._map_scene_to_nearest_x(event.scenePos())
        if x_hit is not None:
            self.theta_clicked.emit(x_hit)
