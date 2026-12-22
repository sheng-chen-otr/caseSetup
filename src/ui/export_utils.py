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

"""White-background light-theme report export (PNG/SVG/Clipboard) & aligned CSV export."""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple, Union

import numpy as np
import pyqtgraph as pg
from PySide6.QtCore import QPoint, QRectF, QSize, Qt
from PySide6.QtGui import QColor, QFont, QImage, QPainter
from PySide6.QtSvg import QSvgGenerator
from PySide6.QtWidgets import QApplication, QLabel, QVBoxLayout, QWidget

from ..core.models import TelemetryRun
from ..core.units import si_to_display
from ..core.workspace import CaseConfig, X_MODE_LABELS, extract_xy_segments
from .cursor_table import format_value
from .plot_stack import PlotStackWidget
from .pv_widget import PVDiagramWidget
from .steady_balance_widget import SteadyBalanceWidget

LIGHT_BG = "#FFFFFF"
LIGHT_FG = "#111827"
LIGHT_GRID = "#D1D5DB"
LIGHT_SUBTLE = "#4B5563"

_LIGHT_TRACE_REMAP: Dict[str, str] = {
    "#00E5FF": "#0077B6",
    "#FF5252": "#DC2626",
    "#00E676": "#15803D",
    "#FFD740": "#B45309",
    "#E040FB": "#7E22CE",
    "#FF6E40": "#C2410C",
    "#40C4FF": "#0369A1",
    "#B2FF59": "#4D7C0F",
    "#FF4081": "#BE185D",
    "#64FFDA": "#0F766E",
}


def remap_color_for_light_theme(hex_color: str) -> str:
    """Convert a dark-theme neon trace color into a print-friendly dark color."""
    norm = hex_color.strip().upper()
    if norm in _LIGHT_TRACE_REMAP:
        return _LIGHT_TRACE_REMAP[norm]
    qc = QColor(hex_color)
    if not qc.isValid():
        return LIGHT_FG
    # Relative sRGB luminance check
    r, g, b = qc.redF(), qc.greenF(), qc.blueF()
    lum = 0.2126 * r + 0.7152 * g + 0.0722 * b
    if lum > 0.65:
        return qc.darker(220).name()
    return qc.name()


def _style_light_plot_widget(pw: pg.PlotWidget) -> pg.PlotItem:
    pw.setBackground(LIGHT_BG)
    pi = pw.getPlotItem()
    pi.showGrid(x=True, y=True, alpha=0.35)
    pi.getViewBox().setMenuEnabled(False)
    for axis_name in ("bottom", "left"):
        ax = pi.getAxis(axis_name)
        ax.setPen(pg.mkPen(LIGHT_FG, width=1))
        ax.setTextPen(pg.mkPen(LIGHT_FG))
    return pi


def _build_light_plot_stack_widget(
    plot_stack: PlotStackWidget,
    width: int,
    pane_height: int,
) -> QWidget:
    container = QWidget()
    container.setStyleSheet(f"background-color: {LIGHT_BG}; color: {LIGHT_FG};")
    layout = QVBoxLayout(container)
    layout.setContentsMargins(12, 12, 12, 12)
    layout.setSpacing(10)

    panes = list(plot_stack.panes)
    total_height = max(240, len(panes) * pane_height)

    for idx, pane in enumerate(panes):
        pw = pg.PlotWidget(container)
        pi = _style_light_plot_widget(pw)
        pi.setLogMode(x=False, y=pane.config.y_log)

        x_label = X_MODE_LABELS.get(pane._x_mode, pane._x_mode)
        if idx == len(panes) - 1:
            pi.setLabel("bottom", x_label, color=LIGHT_FG)

        legend_parts: List[str] = []
        units_seen: List[str] = []
        for s in pane._rendered:
            color = remap_color_for_light_theme(s.color)
            pen = pg.mkPen(color, width=2.0)
            valid = np.isfinite(s.x_arr) & np.isfinite(s.y_arr)
            if pane.config.y_log:
                valid = valid & (s.y_arr > 0.0)
            if np.any(valid):
                pi.plot(s.x_arr[valid], s.y_arr[valid], pen=pen, name=f"{s.case_name}: {s.channel_key}")
            legend_parts.append(f"{s.case_name}: {s.channel_key} [{s.unit}]")
            if s.unit and s.unit not in units_seen:
                units_seen.append(s.unit)

        y_unit = units_seen[0] if len(units_seen) == 1 else ""
        y_title = ", ".join(dict.fromkeys(pane.config.channels)) or f"Pane {idx + 1}"
        if y_unit:
            y_title = f"{y_title} ({y_unit})"
        pi.setLabel("left", y_title, color=LIGHT_FG)

        if legend_parts:
            pi.setTitle("  |  ".join(legend_parts[:4]), color=LIGHT_SUBTLE, size="9pt")
        else:
            pi.setTitle(f"Pane {idx + 1} (empty)", color=LIGHT_SUBTLE, size="9pt")

        pi.enableAutoRange()
        layout.addWidget(pw, 1)

    container.resize(width, total_height)
    container.ensurePolished()
    layout.activate()
    return container


def _build_light_pv_widget(
    pv_widget: PVDiagramWidget,
    width: int,
    height: int,
) -> QWidget:
    container = QWidget()
    container.setStyleSheet(f"background-color: {LIGHT_BG}; color: {LIGHT_FG};")
    layout = QVBoxLayout(container)
    layout.setContentsMargins(12, 12, 12, 12)
    layout.setSpacing(8)

    pw = pg.PlotWidget(container)
    pi = _style_light_plot_widget(pw)
    pi.setTitle("P–V Diagram", color=LIGHT_FG, size="11pt")
    pi.setLabel("bottom", f"Volume ({pv_widget._v_unit})", color=LIGHT_FG)
    pi.setLabel("left", f"Pressure ({pv_widget._p_unit})", color=LIGHT_FG)
    legend = pi.addLegend(labelTextColor=LIGHT_FG)
    if legend is not None:
        legend.setBrush(pg.mkBrush(255, 255, 255, 220))

    summary_lines: List[str] = []
    for item in pv_widget._loops:
        v_disp = np.asarray(
            si_to_display(item.loop.volume_si, item.v_unit, dimension="volume"),
            dtype=np.float64,
        )
        p_disp = np.asarray(
            si_to_display(
                item.loop.pressure_si,
                item.p_unit,
                dimension=getattr(item, "p_dim", item.loop.pressure_dimension),
            ),
            dtype=np.float64,
        )
        if item.loop.closed and len(v_disp) >= 3:
            v_plot = np.append(v_disp, v_disp[0])
            p_plot = np.append(p_disp, p_disp[0])
        else:
            v_plot, p_plot = v_disp, p_disp
        color = remap_color_for_light_theme(item.color)
        pi.plot(v_plot, p_plot, pen=pg.mkPen(color, width=2.2), name=item.case_name)
        summary_lines.append(
            f"{item.case_name}: ∮P dV = {format_value(item.loop.work_j)} J, "
            f"AVG_POWER = {format_value(item.loop.avg_power_w)} W, "
            f"P_ratio = {format_value(item.loop.pressure_ratio)}"
        )

    pi.enableAutoRange()
    layout.addWidget(pw, 1)

    if summary_lines:
        lbl = QLabel("\n".join(summary_lines), container)
        lbl.setStyleSheet(
            f"color: {LIGHT_FG}; background-color: #F9FAFB; border: 1px solid {LIGHT_GRID}; "
            f"padding: 6px 10px; font-family: monospace; font-size: 11px;"
        )
        layout.addWidget(lbl)

    container.resize(width, height)
    container.ensurePolished()
    layout.activate()
    return container


def _render_widget_to_qimage(widget: QWidget, dpi_scale: float) -> QImage:
    scale = max(1.0, float(dpi_scale))
    w = max(1, widget.width())
    h = max(1, widget.height())
    img = QImage(int(round(w * scale)), int(round(h * scale)), QImage.Format_ARGB32)
    img.fill(QColor(LIGHT_BG))
    painter = QPainter(img)
    try:
        painter.setRenderHint(QPainter.Antialiasing, True)
        painter.scale(scale, scale)
        widget.render(painter, QPoint(0, 0))
    finally:
        painter.end()
    return img


def _render_widget_to_svg(widget: QWidget, path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    w = max(1, widget.width())
    h = max(1, widget.height())
    gen = QSvgGenerator()
    gen.setFileName(str(path))
    gen.setSize(QSize(w, h))
    gen.setViewBox(QRectF(0, 0, w, h))
    gen.setTitle("internalSetup Telemetry Report")

    painter = QPainter(gen)
    try:
        painter.fillRect(0, 0, w, h, QColor(LIGHT_BG))
        widget.render(painter, QPoint(0, 0))
    finally:
        painter.end()
    return path


def render_plot_stack_image(
    plot_stack: PlotStackWidget,
    *,
    width: int = 1200,
    pane_height: int = 320,
    dpi_scale: float = 2.0,
) -> QImage:
    """Render `plot_stack` offscreen in a white-background publication light theme."""
    container = _build_light_plot_stack_widget(plot_stack, width, pane_height)
    try:
        return _render_widget_to_qimage(container, dpi_scale)
    finally:
        container.deleteLater()


def render_pv_image(
    pv_widget: PVDiagramWidget,
    *,
    width: int = 900,
    height: int = 650,
    dpi_scale: float = 2.0,
) -> QImage:
    """Render `pv_widget` offscreen in a white-background publication light theme."""
    container = _build_light_pv_widget(pv_widget, width, height)
    try:
        return _render_widget_to_qimage(container, dpi_scale)
    finally:
        container.deleteLater()


def render_steady_summary_image(
    steady_widget: SteadyBalanceWidget,
    *,
    width: int = 900,
    height: int = 520,
    dpi_scale: float = 2.0,
) -> QImage:
    """Render `steady_widget` enthalpy & flow balance summary on a white background."""
    scale = max(1.0, float(dpi_scale))
    img = QImage(int(round(width * scale)), int(round(height * scale)), QImage.Format_ARGB32)
    img.fill(QColor(LIGHT_BG))
    painter = QPainter(img)
    try:
        painter.scale(scale, scale)

        painter.setPen(QColor(LIGHT_FG))
        title_font = QFont("Sans", 14, QFont.Bold)
        painter.setFont(title_font)
        painter.drawText(24, 38, "Steady-State First-Law Enthalpy & Flow Balance")

        body_font = QFont("Monospace", 10)
        painter.setFont(body_font)
        y = 74
        results = getattr(steady_widget, "_results", [])
        if not results:
            painter.setPen(QColor(LIGHT_SUBTLE))
            painter.drawText(24, y, "No steady-state cases active.")
        else:
            for res in results:
                mdot_imb_pct = (
                    res.mdot_imbalance.mean * 100.0 if res.mdot_imbalance is not None else None
                )
                p_drop_val = res.p_drop_pa.mean if res.p_drop_pa is not None else None
                imb_pct_str = (
                    f"{res.energy_imbalance_pct:+.2f}%"
                    if res.energy_imbalance_pct is not None
                    else "—"
                )

                painter.setPen(QColor(LIGHT_FG))
                line1 = (
                    f"{res.case_name} [{res.window_start}..{res.window_end}]:  "
                    f"mdot_in={format_value(res.mdot_in_kg_s)} kg/s  "
                    f"mdot_imb={format_value(mdot_imb_pct)}%  "
                    f"dP={format_value(p_drop_val)} Pa  dT={format_value(res.delta_t_k)} K"
                )
                line2 = (
                    f"   dH={format_value(res.enthalpy_rate_w)} W  "
                    f"Q_wall={format_value(res.q_wall_total_w)} W  "
                    f"Q_por={format_value(res.q_porous_total_w)} W  "
                    f"Q_tot={format_value(res.q_total_w)} W  "
                    f"imb={format_value(res.energy_imbalance_w)} W ({imb_pct_str})"
                )
                painter.drawText(24, y, line1)
                y += 22
                painter.setPen(QColor(LIGHT_SUBTLE))
                painter.drawText(24, y, line2)
                y += 32
    finally:
        painter.end()
    return img


def copy_image_to_clipboard(image: QImage) -> bool:
    """Copy `image` to the system clipboard. Returns True if clipboard is available."""
    cb = QApplication.clipboard()
    if cb is None or image.isNull():
        return False
    cb.setImage(image)
    return True


def export_plot_stack_png(
    plot_stack: PlotStackWidget,
    path: Union[str, Path],
    *,
    width: int = 1200,
    pane_height: int = 320,
    dpi_scale: float = 2.0,
) -> Path:
    """Export `plot_stack` in light theme to a high-DPI PNG file."""
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    img = render_plot_stack_image(
        plot_stack, width=width, pane_height=pane_height, dpi_scale=dpi_scale
    )
    img.save(str(out), "PNG")
    return out


def export_pv_png(
    pv_widget: PVDiagramWidget,
    path: Union[str, Path],
    *,
    width: int = 900,
    height: int = 650,
    dpi_scale: float = 2.0,
) -> Path:
    """Export `pv_widget` in light theme to a high-DPI PNG file."""
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    img = render_pv_image(pv_widget, width=width, height=height, dpi_scale=dpi_scale)
    img.save(str(out), "PNG")
    return out


def export_plot_stack_svg(
    plot_stack: PlotStackWidget,
    path: Union[str, Path],
    *,
    width: int = 1200,
    pane_height: int = 320,
) -> Path:
    """Export `plot_stack` in light theme to an SVG file."""
    container = _build_light_plot_stack_widget(plot_stack, width, pane_height)
    try:
        return _render_widget_to_svg(container, Path(path))
    finally:
        container.deleteLater()


def export_pv_svg(
    pv_widget: PVDiagramWidget,
    path: Union[str, Path],
    *,
    width: int = 900,
    height: int = 650,
) -> Path:
    """Export `pv_widget` in light theme to an SVG file."""
    container = _build_light_pv_widget(pv_widget, width, height)
    try:
        return _render_widget_to_svg(container, Path(path))
    finally:
        container.deleteLater()


def export_aligned_csv(
    path: Union[str, Path],
    runs: Dict[str, TelemetryRun],
    case_configs: Sequence[CaseConfig],
    channel_keys: Sequence[str],
    *,
    x_mode: str = "crank_angle",
    cycle_filter: Optional[int] = None,
    display_units: Optional[Dict[str, str]] = None,
) -> Path:
    """Export visible cases × `channel_keys` aligned onto a unified sorted X grid in display units."""
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)

    series_entries: List[Tuple[str, np.ndarray, np.ndarray]] = []
    all_x: List[np.ndarray] = []

    for cfg in case_configs:
        if not cfg.visible:
            continue
        run = runs.get(cfg.run_id)
        if run is None:
            continue
        for ch_key in channel_keys:
            ch = run.get_channel(ch_key)
            if ch is None:
                continue
            unit = (display_units or {}).get(ch_key) or ch.display_unit
            segs = extract_xy_segments(
                ch,
                x_mode,
                transform=run.transform,
                cycle_filter=cycle_filter,
                display_unit=unit,
            )
            if not segs:
                continue
            x_cat = np.concatenate([seg[1] for seg in segs])
            y_cat = np.concatenate([seg[2] for seg in segs])
            valid = np.isfinite(x_cat) & np.isfinite(y_cat)
            if not np.any(valid):
                continue
            x_v = x_cat[valid]
            y_v = y_cat[valid]
            order = np.argsort(x_v, kind="mergesort")
            x_sorted = x_v[order]
            y_sorted = y_v[order]
            # Deduplicate identical X timestamps by keeping the latest sample
            uniq_x, uniq_idx = np.unique(x_sorted[::-1], return_index=True)
            y_uniq = y_sorted[::-1][uniq_idx]
            col_header = f"{cfg.name} :: {ch_key} [{unit}]"
            series_entries.append((col_header, uniq_x, y_uniq))
            all_x.append(uniq_x)

    x_label = X_MODE_LABELS.get(x_mode, x_mode)
    if not all_x:
        with open(out, "w", encoding="utf-8", newline="") as fh:
            writer = csv.writer(fh)
            writer.writerow([x_label])
        return out

    x_grid = np.unique(np.concatenate(all_x))
    interp_cols: List[np.ndarray] = []
    for _, sx, sy in series_entries:
        interp_y = np.interp(x_grid, sx, sy, left=np.nan, right=np.nan)
        interp_cols.append(interp_y)

    with open(out, "w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow([x_label] + [hdr for hdr, _, _ in series_entries])
        for row_idx in range(len(x_grid)):
            row: List[str] = [f"{x_grid[row_idx]:.10g}"]
            for col in interp_cols:
                val = col[row_idx]
                row.append("" if not np.isfinite(val) else f"{val:.10g}")
            writer.writerow(row)

    return out
