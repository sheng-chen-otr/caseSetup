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

"""Stacked pyqtgraph plot engine with synchronized crosshair, HUD, and dual cursors."""

from __future__ import annotations

from dataclasses import dataclass
import html
from typing import Dict, List, Optional, Tuple

import numpy as np
import pyqtgraph as pg
from PySide6.QtCore import QElapsedTimer, Qt, Signal
from PySide6.QtGui import QAction, QColor
from PySide6.QtWidgets import (
    QColorDialog,
    QLabel,
    QMenu,
    QScrollArea,
    QSplitter,
    QVBoxLayout,
    QWidget,
)

from ..core.models import ChannelSeries, TelemetryRun
from ..core.units import compatible_units
from ..core.workspace import (
    AnnotationItem,
    CaseConfig,
    PlotPaneConfig,
    WorksheetConfig,
    X_MODE_LABELS,
    compute_cursor_stats,
    event_x_span,
    extract_xy_segments,
    find_next_sample_x,
    interpolate_at_x,
)
from .cursor_table import CursorStatRow, format_value
from .theme import (
    ACCENT_AMBER,
    ACCENT_CYAN,
    ACCENT_GREEN,
    ACCENT_RED,
    BG_ELEVATED,
    BORDER_SUBTLE,
    MONO_FONT_FAMILY,
    TEXT_PRIMARY,
    TEXT_SECONDARY,
)

_FALLBACK_OVERRIDE_DIMENSIONS: Tuple[str, ...] = (
    "pressure",
    "temperature",
    "power",
    "energy",
    "velocity",
    "mass_flow",
    "dimensionless",
)


@dataclass
class _RenderedSeries:
    """Cached XY data for one plotted case/channel in a pane."""

    run_id: str
    case_name: str
    color: str
    channel_key: str
    unit: str
    x_arr: np.ndarray
    y_arr: np.ndarray


class PlotPaneWidget(QWidget):
    """Single stacked telemetry plot pane with inline MoTeC HUD and dual cursors."""

    mouse_moved_x = Signal(float)
    mouse_clicked_x = Signal(float)
    focused = Signal(int)
    display_unit_requested = Signal(int, str, str)
    source_unit_requested = Signal(str, str)
    annotation_requested = Signal(float, object)
    clear_annotations_requested = Signal(int)
    clear_channels_requested = Signal(int)
    remove_channel_requested = Signal(int, str)
    channel_color_requested = Signal(int, str, str)
    log_y_requested = Signal(int, bool)
    convergence_window_changed = Signal(float, float)

    def __init__(self, pane_index: int, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self.pane_index = pane_index
        self.config = PlotPaneConfig()
        self._rendered: List[_RenderedSeries] = []
        self._annotation_items: List[Tuple[pg.InfiniteLine, pg.TextItem]] = []
        self._overlay_items: List[pg.GraphicsObject] = []
        self._runs: Dict[str, TelemetryRun] = {}
        self._x_mode: str = "crank_angle"
        self._baseline_run_id: Optional[str] = None
        self._cursor_a_x: Optional[float] = None
        self._cursor_b_x: Optional[float] = None
        self._updating_conv_window: bool = False

        self.setMinimumHeight(130)

        self.hud_label = QLabel("Empty Pane — double-click a channel to plot")
        self.hud_label.setTextFormat(Qt.RichText)
        self.hud_label.setWordWrap(True)
        self.hud_label.setStyleSheet(
            f"background-color: {BG_ELEVATED}; "
            f"border-bottom: 1px solid {BORDER_SUBTLE}; "
            f"padding: 3px 8px; "
            f"font-family: {MONO_FONT_FAMILY}; font-size: 11px; color: {TEXT_PRIMARY};"
        )

        self.plot_widget = pg.PlotWidget(self)
        self.plot_item = self.plot_widget.getPlotItem()
        self.plot_item.showGrid(x=True, y=True, alpha=0.25)
        self.plot_item.setClipToView(True)
        self.plot_item.setDownsampling(auto=True, mode="peak")
        self.plot_item.getViewBox().setMenuEnabled(False)
        self.plot_item.getViewBox().setDefaultPadding(0.0)
        self.plot_widget.setContextMenuPolicy(Qt.CustomContextMenu)
        self.plot_widget.customContextMenuRequested.connect(self._show_context_menu)

        self.cursor_a_line = pg.InfiniteLine(
            angle=90,
            movable=False,
            pen=pg.mkPen(ACCENT_CYAN, width=1),
        )
        self.cursor_b_line = pg.InfiniteLine(
            angle=90,
            movable=False,
            pen=pg.mkPen(ACCENT_AMBER, width=1, style=Qt.DashLine),
        )
        self.cursor_region = pg.LinearRegionItem(
            movable=False,
            brush=pg.mkBrush(0, 229, 255, 22),
            pen=pg.mkPen(None),
        )
        self.conv_window_region = pg.LinearRegionItem(
            movable=True,
            brush=pg.mkBrush(0, 230, 118, 28),
            pen=pg.mkPen(ACCENT_GREEN, width=1),
        )
        self.cursor_a_line.setZValue(100)
        self.cursor_b_line.setZValue(99)
        self.cursor_region.setZValue(50)
        self.conv_window_region.setZValue(40)
        self.cursor_a_line.hide()
        self.cursor_b_line.hide()
        self.cursor_region.hide()
        self.conv_window_region.hide()

        self.plot_item.addItem(self.conv_window_region, ignoreBounds=True)
        self.plot_item.addItem(self.cursor_region, ignoreBounds=True)
        self.plot_item.addItem(self.cursor_a_line, ignoreBounds=True)
        self.plot_item.addItem(self.cursor_b_line, ignoreBounds=True)
        self.conv_window_region.sigRegionChanged.connect(self._on_conv_region_changed)

        self._move_timer = QElapsedTimer()
        self._move_timer.start()

        scene = self.plot_widget.scene()
        scene.sigMouseMoved.connect(self._on_scene_mouse_moved)
        scene.sigMouseClicked.connect(self._on_scene_mouse_clicked)
        self._scene_connected: bool = True

        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)
        layout.addWidget(self.hud_label)
        layout.addWidget(self.plot_widget, 1)

    def disconnect_scene_signals(self) -> None:
        """Disconnect pyqtgraph scene signals before widget removal."""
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

    def _on_scene_mouse_moved(self, pos) -> None:
        if not self.plot_item.sceneBoundingRect().contains(pos):
            return
        if self._move_timer.isValid() and self._move_timer.elapsed() < 16:
            return
        self._move_timer.restart()
        view_pt = self.plot_item.getViewBox().mapSceneToView(pos)
        self.mouse_moved_x.emit(float(view_pt.x()))

    def _on_scene_mouse_clicked(self, event) -> None:
        self.focused.emit(self.pane_index)
        if event.button() != Qt.LeftButton:
            return
        pos = event.scenePos()
        if not self.plot_item.sceneBoundingRect().contains(pos):
            return
        view_pt = self.plot_item.getViewBox().mapSceneToView(pos)
        self.mouse_clicked_x.emit(float(view_pt.x()))

    def _on_conv_region_changed(self) -> None:
        if self._updating_conv_window:
            return
        lo, hi = self.conv_window_region.getRegion()
        if lo > hi:
            lo, hi = hi, lo
        self.convergence_window_changed.emit(float(lo), float(hi))

    def set_convergence_window(self, bounds: Optional[Tuple[float, float]], *, visible: bool) -> None:
        """Show or hide the draggable convergence averaging window."""
        self._updating_conv_window = True
        try:
            if visible and bounds is not None:
                lo, hi = min(bounds[0], bounds[1]), max(bounds[0], bounds[1])
                self.conv_window_region.setRegion((lo, hi))
                self.conv_window_region.show()
            else:
                self.conv_window_region.hide()
        finally:
            self._updating_conv_window = False

    def _clear_data_items(self) -> None:
        """Remove plotted curves while preserving cursors, overlays, and annotations."""
        keep = {
            self.cursor_a_line,
            self.cursor_b_line,
            self.cursor_region,
            self.conv_window_region,
            *self._overlay_items,
        }
        for line, txt in self._annotation_items:
            keep.add(line)
            keep.add(txt)
        for item in list(self.plot_item.items):
            if item not in keep:
                self.plot_item.removeItem(item)

    def _clear_overlay_items(self) -> None:
        for item in self._overlay_items:
            self.plot_item.removeItem(item)
        self._overlay_items.clear()

    def _resolve_display_unit(self, channel_key: str, ch: ChannelSeries, case_cfg: CaseConfig) -> str:
        if channel_key in self.config.display_units:
            return self.config.display_units[channel_key]
        if channel_key in case_cfg.display_unit_overrides:
            return case_cfg.display_unit_overrides[channel_key]
        return ch.display_unit

    def render(
        self,
        runs: Dict[str, TelemetryRun],
        case_configs: List[CaseConfig],
        baseline_run_id: Optional[str],
        x_mode: str,
        cycle_filter: Optional[int],
        show_x_axis_label: bool = False,
        preserve_view: bool = False,
    ) -> None:
        """Re-plot all channels assigned to this pane."""
        vb = self.plot_item.getViewBox()
        saved_x = saved_y = None
        auto_x = auto_y = True
        if preserve_view:
            saved_x, saved_y = vb.viewRange()
            auto_state = vb.autoRangeEnabled()
            auto_x = bool(auto_state[0])
            auto_y = bool(auto_state[1])

        self._runs = runs
        self._x_mode = x_mode
        self._baseline_run_id = baseline_run_id
        self._rendered.clear()
        self._clear_data_items()

        self.plot_item.setDownsampling(auto=(not self.config.y_log), mode="peak")
        self.plot_item.setLogMode(x=False, y=self.config.y_log)

        units_seen: List[str] = []
        for case_cfg in case_configs:
            if not case_cfg.visible:
                continue
            run = runs.get(case_cfg.run_id)
            if run is None:
                continue
            for ch_key in self.config.channels:
                ch = run.get_channel(ch_key)
                if ch is None:
                    continue
                unit = self._resolve_display_unit(ch_key, ch, case_cfg)
                if unit not in units_seen:
                    units_seen.append(unit)
                segments = extract_xy_segments(
                    ch,
                    x_mode=x_mode,
                    transform=run.transform,
                    cycle_filter=cycle_filter,
                    display_unit=unit,
                )
                if not segments:
                    continue
                _LINE_STYLE_MAP = {
                    "solid": Qt.SolidLine,
                    "dashed": Qt.DashLine,
                    "dotted": Qt.DotLine,
                    "dashdot": Qt.DashDotLine,
                }
                if case_cfg.line_style in _LINE_STYLE_MAP:
                    pen_style = _LINE_STYLE_MAP[case_cfg.line_style]
                else:
                    pen_style = Qt.DashLine if run.source_type == "experimental" else Qt.SolidLine
                marker_sym = (
                    case_cfg.marker
                    if (case_cfg.marker and case_cfg.marker != "none")
                    else None
                )
                for seg_idx, (_seg_label, x_arr, y_arr) in enumerate(segments):
                    is_last = seg_idx == len(segments) - 1
                    width = 1.6 if is_last else 1.0
                    alpha = 255 if is_last else 120
                    trace_color = self.config.channel_colors.get(ch_key, case_cfg.color)
                    qcolor = pg.mkColor(trace_color)
                    qcolor.setAlpha(alpha)
                    pen = pg.mkPen(qcolor, width=width, style=pen_style)
                    y_plot = np.where(y_arr > 0.0, y_arr, np.nan) if self.config.y_log else y_arr
                    if marker_sym and is_last:
                        self.plot_item.plot(
                            x_arr,
                            y_plot,
                            pen=pen,
                            symbol=marker_sym,
                            symbolSize=6,
                            symbolBrush=pg.mkBrush(qcolor),
                            symbolPen=pg.mkPen(qcolor),
                        )
                    else:
                        self.plot_item.plot(x_arr, y_plot, pen=pen)
                    if is_last:
                        self._rendered.append(
                            _RenderedSeries(
                                run_id=run.run_id,
                                case_name=case_cfg.name,
                                color=trace_color,
                                channel_key=ch_key,
                                unit=unit,
                                x_arr=x_arr,
                                y_arr=y_arr,
                            )
                        )

        y_label = ", ".join(self.config.channels) if self.config.channels else "—"
        y_units = units_seen[0] if len(units_seen) == 1 else ""
        self.plot_item.setLabel("left", y_label, units=y_units)
        if show_x_axis_label:
            self.plot_item.setLabel("bottom", X_MODE_LABELS.get(x_mode, x_mode))
        else:
            self.plot_item.setLabel("bottom", "")

        if preserve_view:
            if not auto_x and saved_x is not None:
                vb.setXRange(saved_x[0], saved_x[1], padding=0.0)
            if not auto_y and saved_y is not None:
                vb.setYRange(saved_y[0], saved_y[1], padding=0.0)
            elif self.config.y_auto:
                self.plot_item.enableAutoRange(axis="y", enable=True)
        elif not self.config.y_auto and self.config.y_range is not None:
            self.plot_item.setYRange(self.config.y_range[0], self.config.y_range[1], padding=0.0)
        else:
            self.plot_item.enableAutoRange(axis="y", enable=True)

        self.update_hud()

    def set_cursors(self, cursor_a_x: Optional[float], cursor_b_x: Optional[float]) -> None:
        """Update Cursor A, Ref Cursor B, and shaded region without re-plotting."""
        self._cursor_a_x = cursor_a_x
        self._cursor_b_x = cursor_b_x

        if cursor_a_x is not None:
            self.cursor_a_line.setPos(cursor_a_x)
            self.cursor_a_line.show()
        else:
            self.cursor_a_line.hide()

        if cursor_b_x is not None:
            self.cursor_b_line.setPos(cursor_b_x)
            self.cursor_b_line.show()
        else:
            self.cursor_b_line.hide()

        if cursor_a_x is not None and cursor_b_x is not None:
            lo, hi = min(cursor_a_x, cursor_b_x), max(cursor_a_x, cursor_b_x)
            self.cursor_region.setRegion((lo, hi))
            self.cursor_region.show()
        else:
            self.cursor_region.hide()

        self.update_hud()

    def update_hud(self) -> None:
        """Refresh inline MoTeC HUD readout at Cursor A with Δ vs. Baseline."""
        if not self.config.channels:
            self.hud_label.setText(
                f"<span style='color:{TEXT_SECONDARY};'>Pane {self.pane_index + 1}: Empty</span>"
            )
            return

        x_str = f"X={format_value(self._cursor_a_x)}" if self._cursor_a_x is not None else "X=—"
        parts: List[str] = [
            f"<span style='color:{TEXT_SECONDARY};'>[{html.escape(', '.join(self.config.channels))}] {x_str}</span>"
        ]

        baseline_vals: Dict[str, Optional[float]] = {}
        if self._baseline_run_id and self._cursor_a_x is not None:
            for item in self._rendered:
                if item.run_id == self._baseline_run_id:
                    baseline_vals[item.channel_key] = interpolate_at_x(
                        item.x_arr, item.y_arr, self._cursor_a_x
                    )

        for item in self._rendered:
            val = (
                interpolate_at_x(item.x_arr, item.y_arr, self._cursor_a_x)
                if self._cursor_a_x is not None
                else None
            )
            val_str = format_value(val)
            delta_html = ""
            base_val = baseline_vals.get(item.channel_key)
            if (
                self._baseline_run_id
                and item.run_id != self._baseline_run_id
                and val is not None
                and base_val is not None
            ):
                diff = val - base_val
                sign = "+" if diff >= 0 else ""
                delta_html = f" <span style='color:{TEXT_SECONDARY};'>(Δ {sign}{format_value(diff)})</span>"
            parts.append(
                f"<span style='color:{item.color};'>●</span> "
                f"<span>{html.escape(item.case_name)}: <b>{val_str}</b> {html.escape(item.unit)}</span>"
                f"{delta_html}"
            )

        self.hud_label.setText(" &nbsp;|&nbsp; ".join(parts))

    def render_overlays(
        self,
        runs: Dict[str, TelemetryRun],
        case_configs: List[CaseConfig],
        x_mode: str,
        cycle_filter: Optional[int],
        overlay_visibility: Dict[str, bool],
    ) -> None:
        """Render solver health (`Co > 1`, `P_MAX_ITER`) and `remeshMassFix` overlays."""
        self._clear_overlay_items()
        view_y = self.plot_item.viewRange()[1]
        y_top = view_y[1] if len(view_y) == 2 else 0.0

        for case_cfg in case_configs:
            if not case_cfg.visible:
                continue
            run = runs.get(case_cfg.run_id)
            if run is None:
                continue
            for ev in run.events:
                if not overlay_visibility.get(ev.event_type, True):
                    continue
                span = event_x_span(ev, run, x_mode, cycle_filter=cycle_filter)
                if span is None:
                    continue
                x0, x1 = span
                if ev.event_type == "courant_exceeded":
                    if x1 > x0:
                        reg = pg.LinearRegionItem(
                            values=(x0, x1),
                            movable=False,
                            brush=pg.mkBrush(255, 179, 0, 28),
                            pen=pg.mkPen(ACCENT_AMBER, width=1, style=Qt.DashLine),
                        )
                        reg.setZValue(25)
                        self.plot_item.addItem(reg, ignoreBounds=True)
                        self._overlay_items.append(reg)
                    else:
                        line = pg.InfiniteLine(
                            pos=x0,
                            angle=90,
                            movable=False,
                            pen=pg.mkPen(ACCENT_AMBER, width=1, style=Qt.DashLine),
                        )
                        line.setZValue(25)
                        self.plot_item.addItem(line, ignoreBounds=True)
                        self._overlay_items.append(line)
                elif ev.event_type == "p_max_iter":
                    if x1 > x0:
                        reg = pg.LinearRegionItem(
                            values=(x0, x1),
                            movable=False,
                            brush=pg.mkBrush(255, 82, 82, 28),
                            pen=pg.mkPen(ACCENT_RED, width=1, style=Qt.DashLine),
                        )
                        reg.setZValue(26)
                        self.plot_item.addItem(reg, ignoreBounds=True)
                        self._overlay_items.append(reg)
                    else:
                        line = pg.InfiniteLine(
                            pos=x0,
                            angle=90,
                            movable=False,
                            pen=pg.mkPen(ACCENT_RED, width=1, style=Qt.DashLine),
                        )
                        line.setZValue(26)
                        self.plot_item.addItem(line, ignoreBounds=True)
                        self._overlay_items.append(line)
                elif ev.event_type == "remesh_mass_fix":
                    line = pg.InfiniteLine(
                        pos=x0,
                        angle=90,
                        movable=False,
                        pen=pg.mkPen("#E040FB", width=1.2, style=Qt.DashLine),
                    )
                    line.setZValue(27)
                    self.plot_item.addItem(line, ignoreBounds=True)
                    self._overlay_items.append(line)
                    if self.pane_index == 0:
                        lbl = pg.TextItem(text=ev.label or "Remesh", color="#E040FB", anchor=(0, 0))
                        lbl.setPos(x0, y_top)
                        lbl.setZValue(28)
                        self.plot_item.addItem(lbl, ignoreBounds=True)
                        self._overlay_items.append(lbl)

    def set_annotations(self, annotations: List[AnnotationItem], x_mode: str) -> None:
        """Render pinned X-axis annotations matching `x_mode` and this pane."""
        for line, txt in self._annotation_items:
            self.plot_item.removeItem(line)
            self.plot_item.removeItem(txt)
        self._annotation_items.clear()

        view_y = self.plot_item.viewRange()[1]
        y_top = view_y[1] if len(view_y) == 2 else 0.0

        for ann in annotations:
            if ann.x_mode != x_mode:
                continue
            if ann.pane_index is not None and ann.pane_index != self.pane_index:
                continue
            line = pg.InfiniteLine(
                pos=ann.x_value,
                angle=90,
                movable=False,
                pen=pg.mkPen("#8B949E", width=1, style=Qt.DotLine),
            )
            txt = pg.TextItem(text=ann.text, color=TEXT_PRIMARY, anchor=(0, 0))
            txt.setPos(ann.x_value, y_top)
            self.plot_item.addItem(line, ignoreBounds=True)
            self.plot_item.addItem(txt, ignoreBounds=True)
            self._annotation_items.append((line, txt))

    def primary_x_array(self) -> Optional[np.ndarray]:
        """Return the X array of the first rendered series, if any."""
        if not self._rendered:
            return None
        return self._rendered[0].x_arr

    def cursor_stat_rows(self) -> List[CursorStatRow]:
        """Compute `CursorStatRow` entries for all rendered series in this pane."""
        rows: List[CursorStatRow] = []
        for item in self._rendered:
            stats = compute_cursor_stats(
                item.x_arr,
                item.y_arr,
                self._cursor_a_x,
                self._cursor_b_x,
            )
            rows.append(
                CursorStatRow(
                    case_name=item.case_name,
                    color=item.color,
                    channel_name=item.channel_key,
                    unit=item.unit,
                    cursor_a=stats["cursor_a"],
                    ref_b=stats["ref_b"],
                    delta=stats["delta"],
                    min_val=stats["min"],
                    max_val=stats["max"],
                    mean_val=stats["mean"],
                )
            )
        return rows

    def _find_channel_sample(self, channel_key: str) -> Optional[ChannelSeries]:
        for run in self._runs.values():
            ch = run.get_channel(channel_key)
            if ch is not None:
                return ch
        return None

    def _pick_channel_color(self, channel_key: str) -> None:
        current = self.config.channel_colors.get(channel_key, "#38BDF8")
        chosen = QColorDialog.getColor(QColor(current), self, f"Color for {channel_key}")
        if chosen.isValid():
            self.channel_color_requested.emit(self.pane_index, channel_key, chosen.name())

    def _show_context_menu(self, pos) -> None:
        menu = QMenu(self)
        for ch_key in self.config.channels:
            ch = self._find_channel_sample(ch_key)
            if ch is None:
                continue
            disp_menu = menu.addMenu(f"Display Unit ({ch_key})")
            for unit_sym in compatible_units(ch.dimension):
                act = QAction(unit_sym, disp_menu)
                act.setCheckable(True)
                current_u = self.config.display_units.get(ch_key, ch.display_unit)
                act.setChecked(unit_sym == current_u)
                act.triggered.connect(
                    lambda _checked=False, ck=ch_key, u=unit_sym: self.display_unit_requested.emit(
                        self.pane_index, ck, u
                    )
                )
                disp_menu.addAction(act)

            src_menu = menu.addMenu(f"Source Unit Override ({ch_key})")
            dims: List[str] = [ch.dimension]
            for extra_dim in _FALLBACK_OVERRIDE_DIMENSIONS:
                if extra_dim not in dims:
                    dims.append(extra_dim)
            for dim in dims:
                sub = src_menu.addMenu(dim)
                for unit_sym in compatible_units(dim):
                    act = QAction(unit_sym, sub)
                    act.triggered.connect(
                        lambda _checked=False, ck=ch_key, u=unit_sym: self.source_unit_requested.emit(
                            ck, u
                        )
                    )
                    sub.addAction(act)

            rm_act = QAction(f"Remove Channel ({ch_key})", menu)
            rm_act.triggered.connect(
                lambda _checked=False, ck=ch_key: self.remove_channel_requested.emit(
                    self.pane_index, ck
                )
            )
            menu.addAction(rm_act)

            col_act = QAction(f"Set Channel Color ({ch_key})…", menu)
            col_act.triggered.connect(
                lambda _checked=False, ck=ch_key: self._pick_channel_color(ck)
            )
            menu.addAction(col_act)

        if self.config.channels:
            menu.addSeparator()

        log_y_act = QAction("Log Y-Axis", menu)
        log_y_act.setCheckable(True)
        log_y_act.setChecked(self.config.y_log)
        log_y_act.triggered.connect(
            lambda checked: self.log_y_requested.emit(self.pane_index, bool(checked))
        )
        menu.addAction(log_y_act)

        add_ann_act = QAction("Add Annotation at Cursor…", menu)
        add_ann_act.triggered.connect(self._prompt_annotation)
        menu.addAction(add_ann_act)

        clear_ann_act = QAction("Clear Annotations", menu)
        clear_ann_act.triggered.connect(lambda: self.clear_annotations_requested.emit(self.pane_index))
        menu.addAction(clear_ann_act)

        clear_ch_act = QAction("Clear Pane Channels", menu)
        clear_ch_act.triggered.connect(lambda: self.clear_channels_requested.emit(self.pane_index))
        menu.addAction(clear_ch_act)

        menu.exec(self.plot_widget.mapToGlobal(pos))

    def _prompt_annotation(self) -> None:
        x_val = self._cursor_a_x if self._cursor_a_x is not None else 0.0
        self.annotation_requested.emit(float(x_val), self.pane_index)


class PlotStackWidget(QWidget):
    """Vertically stacked pyqtgraph plots with linked X-axes and shared cursors."""

    cursor_a_changed = Signal(object)
    cursor_b_changed = Signal(object)
    display_unit_changed = Signal(int, str, str)
    source_unit_overridden = Signal(str, str)
    annotation_requested = Signal(float, object)
    panes_changed = Signal()
    focused_pane_changed = Signal(int)
    log_y_changed = Signal(int, bool)
    convergence_window_changed = Signal(float, float)

    def __init__(self, initial_panes: int = 3, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self._panes: List[PlotPaneWidget] = []
        self._runs: Dict[str, TelemetryRun] = {}
        self._case_configs: List[CaseConfig] = []
        self._baseline_run_id: Optional[str] = None
        self._x_mode: str = "crank_angle"
        self._cycle_filter: Optional[int] = None
        self._cursor_a_x: Optional[float] = None
        self._cursor_b_x: Optional[float] = None
        self._annotations: List[AnnotationItem] = []
        self._focused_pane_index: int = 0
        self._overlay_visibility: Dict[str, bool] = {
            "courant_exceeded": False,
            "p_max_iter": False,
            "remesh_mass_fix": False,
        }
        self._conv_window_bounds: Optional[Tuple[float, float]] = None
        self._conv_window_visible: bool = False

        self.splitter = QSplitter(Qt.Vertical, self)
        self.splitter.setChildrenCollapsible(False)

        self.scroll_area = QScrollArea(self)
        self.scroll_area.setWidgetResizable(True)
        self.scroll_area.setWidget(self.splitter)

        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(self.scroll_area)

        self.set_pane_count(max(2, initial_panes))

    @property
    def panes(self) -> List[PlotPaneWidget]:
        """Return active `PlotPaneWidget` list."""
        return list(self._panes)

    @property
    def focused_pane_index(self) -> int:
        """Return index of the most recently focused pane."""
        return max(0, min(self._focused_pane_index, len(self._panes) - 1))

    @property
    def cursor_a_x(self) -> Optional[float]:
        return self._cursor_a_x

    @property
    def cursor_b_x(self) -> Optional[float]:
        return self._cursor_b_x

    @property
    def overlay_visibility(self) -> Dict[str, bool]:
        """Return copy of current overlay visibility flags."""
        return dict(self._overlay_visibility)

    def _relink_x_axes(self) -> None:
        if not self._panes:
            return
        anchor = self._panes[0].plot_item
        anchor.setXLink(None)
        for idx, pane in enumerate(self._panes):
            pane.pane_index = idx
            if idx > 0:
                pane.plot_item.setXLink(anchor)

    def _connect_pane(self, pane: PlotPaneWidget) -> None:
        pane.mouse_moved_x.connect(self.set_cursor_a)
        pane.mouse_clicked_x.connect(self.set_cursor_b)
        pane.focused.connect(self._on_pane_focused)
        pane.display_unit_requested.connect(self.set_pane_display_unit)
        pane.source_unit_requested.connect(self.source_unit_overridden.emit)
        pane.annotation_requested.connect(self.annotation_requested.emit)
        pane.clear_annotations_requested.connect(self._clear_pane_annotations)
        pane.clear_channels_requested.connect(self._clear_pane_channels)
        pane.remove_channel_requested.connect(self.remove_channel)
        pane.channel_color_requested.connect(self.set_pane_channel_color)
        pane.log_y_requested.connect(self.set_pane_log_y)
        pane.convergence_window_changed.connect(
            lambda lo, hi, src=pane: self._on_pane_conv_window_changed(src, lo, hi)
        )

    def _on_pane_focused(self, pane_index: int) -> None:
        self._focused_pane_index = pane_index
        self.focused_pane_changed.emit(pane_index)

    def _on_pane_conv_window_changed(self, source_pane: PlotPaneWidget, lo: float, hi: float) -> None:
        self._conv_window_bounds = (lo, hi)
        for pane in self._panes:
            if pane is not source_pane:
                pane.set_convergence_window((lo, hi), visible=self._conv_window_visible)
        self.convergence_window_changed.emit(lo, hi)

    def set_pane_log_y(self, pane_index: int, enabled: bool) -> None:
        """Toggle logarithmic Y-axis scaling on `pane_index`."""
        if 0 <= pane_index < len(self._panes):
            pane = self._panes[pane_index]
            if pane.config.y_log != bool(enabled):
                pane.config.y_log = bool(enabled)
                self.render_all()
                self.log_y_changed.emit(pane_index, bool(enabled))
                self.panes_changed.emit()

    def set_overlay_visibility(self, event_type: str, visible: bool) -> None:
        """Toggle visibility of a diagnostic/remesh overlay type across all panes."""
        self._overlay_visibility[event_type] = bool(visible)
        for pane in self._panes:
            pane.render_overlays(
                self._runs,
                self._case_configs,
                self._x_mode,
                self._cycle_filter,
                self._overlay_visibility,
            )

    def set_all_overlay_visibility(self, visibility: Dict[str, bool]) -> None:
        """Replace overlay visibility flags and refresh overlays."""
        self._overlay_visibility.update({str(k): bool(v) for k, v in visibility.items()})
        for pane in self._panes:
            pane.render_overlays(
                self._runs,
                self._case_configs,
                self._x_mode,
                self._cycle_filter,
                self._overlay_visibility,
            )

    def set_convergence_window(
        self,
        bounds: Optional[Tuple[float, float]],
        *,
        visible: bool = True,
    ) -> None:
        """Synchronize the shaded convergence averaging window across all panes."""
        self._conv_window_visible = bool(visible)
        if bounds is not None:
            lo, hi = min(float(bounds[0]), float(bounds[1])), max(float(bounds[0]), float(bounds[1]))
            self._conv_window_bounds = (lo, hi)
        else:
            self._conv_window_bounds = None
        for pane in self._panes:
            pane.set_convergence_window(self._conv_window_bounds, visible=self._conv_window_visible)
        if visible and self._conv_window_bounds is not None:
            self.convergence_window_changed.emit(
                self._conv_window_bounds[0], self._conv_window_bounds[1]
            )

    def add_pane(self, config: Optional[PlotPaneConfig] = None) -> PlotPaneWidget:
        """Append a new plot pane and link its X-axis to pane 0."""
        pane = PlotPaneWidget(len(self._panes), self.splitter)
        if config is not None:
            pane.config = PlotPaneConfig.from_dict(config.to_dict())
        self._connect_pane(pane)
        self._panes.append(pane)
        self.splitter.addWidget(pane)
        self._relink_x_axes()
        self.render_all()
        self.panes_changed.emit()
        return pane

    def remove_pane(self, index: Optional[int] = None) -> bool:
        """Remove pane at `index` (or last pane), enforcing minimum of 2 panes."""
        if len(self._panes) <= 2:
            return False
        target_idx = len(self._panes) - 1 if index is None else index
        if target_idx < 0 or target_idx >= len(self._panes):
            return False
        pane = self._panes.pop(target_idx)
        pane.disconnect_scene_signals()
        pane.setParent(None)
        pane.deleteLater()
        self._focused_pane_index = min(self._focused_pane_index, len(self._panes) - 1)
        self._relink_x_axes()
        self.render_all()
        self.panes_changed.emit()
        return True

    def set_pane_count(self, count: int) -> None:
        """Resize pane stack to `count` (minimum 2)."""
        target = max(2, int(count))
        while len(self._panes) < target:
            self.add_pane()
        while len(self._panes) > target:
            self.remove_pane()

    def set_data(
        self,
        runs: Dict[str, TelemetryRun],
        case_configs: List[CaseConfig],
        baseline_run_id: Optional[str],
        *,
        preserve_view: bool = False,
    ) -> None:
        """Update dataset references and re-render all panes."""
        self._runs = runs
        self._case_configs = case_configs
        self._baseline_run_id = baseline_run_id
        self.render_all(preserve_view=preserve_view)

    def update_runs_live(
        self,
        runs: Dict[str, TelemetryRun],
        case_configs: List[CaseConfig],
        baseline_run_id: Optional[str],
    ) -> None:
        """Non-disruptively refresh plots on live data append without resetting zoom or cursors."""
        anchor_x_range = None
        anchor_auto_x = True
        if self._panes:
            vb0 = self._panes[0].plot_item.getViewBox()
            anchor_x_range = vb0.viewRange()[0]
            anchor_auto_x = bool(vb0.autoRangeEnabled()[0])

        self._runs = runs
        self._case_configs = case_configs
        self._baseline_run_id = baseline_run_id
        self.render_all(preserve_view=True)

        if self._panes and not anchor_auto_x and anchor_x_range is not None:
            self._panes[0].plot_item.getViewBox().setXRange(
                anchor_x_range[0], anchor_x_range[1], padding=0.0
            )

    def set_x_mode(self, x_mode: str, cycle_filter: Optional[int] = None) -> None:
        """Switch X-axis mode and re-render all panes."""
        self._x_mode = x_mode
        self._cycle_filter = cycle_filter
        self.render_all()

    def assign_channel(self, pane_index: int, channel_key: str) -> None:
        """Add `channel_key` to `pane_index` if not already present."""
        if pane_index < 0 or pane_index >= len(self._panes):
            return
        pane = self._panes[pane_index]
        if channel_key not in pane.config.channels:
            pane.config.channels.append(channel_key)
            self.render_all()
            self.panes_changed.emit()

    def remove_channel(self, pane_index: int, channel_key: str) -> None:
        """Remove `channel_key` from `pane_index`."""
        if pane_index < 0 or pane_index >= len(self._panes):
            return
        pane = self._panes[pane_index]
        if channel_key in pane.config.channels:
            pane.config.channels.remove(channel_key)
            pane.config.display_units.pop(channel_key, None)
            self.render_all()
            self.panes_changed.emit()

    def _clear_pane_channels(self, pane_index: int) -> None:
        if 0 <= pane_index < len(self._panes):
            self._panes[pane_index].config.channels.clear()
            self._panes[pane_index].config.display_units.clear()
            self.render_all()
            self.panes_changed.emit()

    def set_pane_channel_color(self, pane_index: int, channel_key: str, color: str) -> None:
        if 0 <= pane_index < len(self.panes):
            self.panes[pane_index].config.channel_colors[channel_key] = color
            self.render_all()

    def set_pane_display_unit(self, pane_index: int, channel_key: str, unit: str) -> None:
        """Override display unit for `channel_key` in `pane_index`."""
        if 0 <= pane_index < len(self._panes):
            self._panes[pane_index].config.display_units[channel_key] = unit
            self.render_all()
            self.display_unit_changed.emit(pane_index, channel_key, unit)

    def render_all(self, *, preserve_view: bool = False) -> None:
        """Re-render every pane, cursors, and annotations."""
        last_idx = len(self._panes) - 1
        for idx, pane in enumerate(self._panes):
            pane.render(
                runs=self._runs,
                case_configs=self._case_configs,
                baseline_run_id=self._baseline_run_id,
                x_mode=self._x_mode,
                cycle_filter=self._cycle_filter,
                show_x_axis_label=(idx == last_idx),
                preserve_view=preserve_view,
            )
            pane.set_cursors(self._cursor_a_x, self._cursor_b_x)
            pane.set_annotations(self._annotations, self._x_mode)
            pane.render_overlays(
                runs=self._runs,
                case_configs=self._case_configs,
                x_mode=self._x_mode,
                cycle_filter=self._cycle_filter,
                overlay_visibility=self._overlay_visibility,
            )
            pane.set_convergence_window(
                self._conv_window_bounds,
                visible=self._conv_window_visible,
            )

    def set_cursor_a(self, x: Optional[float]) -> None:
        """Set synchronized Cursor A across all panes."""
        self._cursor_a_x = float(x) if x is not None else None
        for pane in self._panes:
            pane.set_cursors(self._cursor_a_x, self._cursor_b_x)
        self.cursor_a_changed.emit(self._cursor_a_x)

    def set_cursor_b(self, x: Optional[float]) -> None:
        """Set synchronized Reference Cursor B across all panes."""
        self._cursor_b_x = float(x) if x is not None else None
        for pane in self._panes:
            pane.set_cursors(self._cursor_a_x, self._cursor_b_x)
        self.cursor_b_changed.emit(self._cursor_b_x)

    def toggle_ref_cursor(self) -> None:
        """Lock Reference Cursor B at Cursor A's position (or clear if unset)."""
        if self._cursor_a_x is not None:
            self.set_cursor_b(self._cursor_a_x)

    def fit_all(self) -> None:
        """Fit X and Y ranges on all panes to all visible plotted data."""
        global_x_min: Optional[float] = None
        global_x_max: Optional[float] = None

        for pane in self.panes:
            y_min: Optional[float] = None
            y_max: Optional[float] = None
            for item in pane.plot_item.listDataItems():
                if not item.isVisible():
                    continue
                x_data, y_data = item.getData()
                if x_data is None or y_data is None or len(x_data) == 0:
                    continue
                finite_mask = np.isfinite(x_data) & np.isfinite(y_data)
                if not np.any(finite_mask):
                    continue
                xf = x_data[finite_mask]
                yf = y_data[finite_mask]
                x0, x1 = float(np.min(xf)), float(np.max(xf))
                y0, y1 = float(np.min(yf)), float(np.max(yf))
                global_x_min = x0 if global_x_min is None else min(global_x_min, x0)
                global_x_max = x1 if global_x_max is None else max(global_x_max, x1)
                y_min = y0 if y_min is None else min(y_min, y0)
                y_max = y1 if y_max is None else max(y_max, y1)

            vb = pane.plot_widget.getViewBox()
            x_range = (
                (global_x_min, global_x_max)
                if global_x_min is not None and global_x_max is not None
                else None
            )
            if y_min is not None and y_max is not None:
                if y_min == y_max:
                    pad = abs(y_min) * 0.1 or 1.0
                    y_min, y_max = y_min - pad, y_max + pad
                if x_range is not None:
                    if x_range[0] == x_range[1]:
                        xpad = abs(x_range[0]) * 0.1 or 1.0
                        x_range = (x_range[0] - xpad, x_range[1] + xpad)
                    vb.setRange(xRange=x_range, yRange=(y_min, y_max), padding=0.04)
                else:
                    vb.setYRange(y_min, y_max, padding=0.04)
            else:
                vb.enableAutoRange(axis=pg.ViewBox.XYAxes, enable=True)
                vb.autoRange()

    def clear_cursor_b(self) -> None:
        """Clear Reference Cursor B."""
        self.set_cursor_b(None)

    def _primary_x_array(self) -> Optional[np.ndarray]:
        for pane in self._panes:
            arr = pane.primary_x_array()
            if arr is not None and len(arr) > 0:
                return arr
        return None

    def nudge_cursor_sample(self, direction: int) -> None:
        """Move Cursor A by 1 sample left (`direction < 0`) or right (`direction > 0`)."""
        x_arr = self._primary_x_array()
        if x_arr is None or len(x_arr) == 0:
            return
        if self._cursor_a_x is None:
            self.set_cursor_a(float(x_arr[0]))
            return
        next_x = find_next_sample_x(x_arr, self._cursor_a_x, direction)
        if next_x is not None:
            self.set_cursor_a(next_x)

    def step_cursor(self, direction: int, large: bool = False) -> None:
        """Step Cursor A by 1°/5° in angle modes or 1%/5% of X-span in other modes."""
        x_arr = self._primary_x_array()
        if self._x_mode in ("crank_angle", "unwrapped_theta", "cycle_fold"):
            step = 5.0 if large else 1.0
        elif x_arr is not None and len(x_arr) > 0:
            span = float(np.max(x_arr) - np.min(x_arr))
            step = (0.05 if large else 0.01) * (span if span > 0 else 1.0)
        else:
            step = 5.0 if large else 1.0

        current = self._cursor_a_x
        if current is None:
            current = float(x_arr[0]) if x_arr is not None and len(x_arr) > 0 else 0.0
        target = current + (step if direction >= 0 else -step)
        if x_arr is not None and len(x_arr) > 0:
            target = min(max(target, float(np.min(x_arr))), float(np.max(x_arr)))
        self.set_cursor_a(target)

    def add_annotation(self, ann: AnnotationItem) -> None:
        """Add a pinned X-axis annotation and refresh panes."""
        self._annotations.append(ann)
        for pane in self._panes:
            pane.set_annotations(self._annotations, self._x_mode)

    def set_annotations(self, annotations: List[AnnotationItem]) -> None:
        """Replace annotations and refresh panes."""
        self._annotations = list(annotations)
        for pane in self._panes:
            pane.set_annotations(self._annotations, self._x_mode)

    def _clear_pane_annotations(self, pane_index: int) -> None:
        self._annotations = [
            a for a in self._annotations if a.pane_index not in (None, pane_index)
        ]
        for pane in self._panes:
            pane.set_annotations(self._annotations, self._x_mode)

    def compute_all_cursor_stats(self) -> List[CursorStatRow]:
        """Collect cursor statistics rows across all panes."""
        rows: List[CursorStatRow] = []
        for pane in self._panes:
            rows.extend(pane.cursor_stat_rows())
        return rows

    def export_pane_configs(self) -> List[PlotPaneConfig]:
        """Return a deep copy of current pane configurations."""
        return [PlotPaneConfig.from_dict(p.config.to_dict()) for p in self._panes]

    def export_annotations(self) -> List[AnnotationItem]:
        """Return a copy of current annotations."""
        return [AnnotationItem.from_dict(a.to_dict()) for a in self._annotations]

    def load_worksheet(self, ws: WorksheetConfig) -> None:
        """Apply `WorksheetConfig` panes, X-mode, cursors, and annotations."""
        self._x_mode = ws.x_mode
        self._cycle_filter = ws.cycle_filter
        self._cursor_a_x = ws.cursor_a_x
        self._cursor_b_x = ws.cursor_b_x
        self._annotations = [AnnotationItem.from_dict(a.to_dict()) for a in ws.annotations]

        target_panes = ws.panes if len(ws.panes) >= 2 else (ws.panes + [PlotPaneConfig(), PlotPaneConfig()])[:2]
        self.set_pane_count(len(target_panes))
        for pane, cfg in zip(self._panes, target_panes):
            pane.config = PlotPaneConfig.from_dict(cfg.to_dict())
        self.render_all()

    def close_cleanup(self) -> None:
        """Disconnect all pane scene signals cleanly."""
        for pane in self._panes:
            pane.disconnect_scene_signals()
