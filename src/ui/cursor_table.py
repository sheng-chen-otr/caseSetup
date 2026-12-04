"""Docked dual-cursor statistics table widget."""

from __future__ import annotations

from dataclasses import dataclass
import math
from typing import List, Optional

from PySide6.QtCore import Qt
from PySide6.QtGui import QColor, QFont, QIcon, QPixmap
from PySide6.QtWidgets import (
    QAbstractItemView,
    QHeaderView,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from .theme import ACCENT_AMBER, ACCENT_CYAN, MONO_FONT_FAMILY, TEXT_PRIMARY, TEXT_SECONDARY

COLUMNS: List[str] = [
    "Case",
    "Channel",
    "Unit",
    "Cursor A",
    "Ref B",
    "Delta (A - B)",
    "Min",
    "Max",
    "Mean",
]


@dataclass
class CursorStatRow:
    """One row in the cursor statistics table."""

    case_name: str
    color: str
    channel_name: str
    unit: str
    cursor_a: Optional[float]
    ref_b: Optional[float]
    delta: Optional[float]
    min_val: Optional[float]
    max_val: Optional[float]
    mean_val: Optional[float]


def format_value(value: Optional[float]) -> str:
    """Format a numeric readout in compact tabular notation, or `'—'` if None/non-finite."""
    if value is None or not math.isfinite(value):
        return "—"
    abs_val = abs(value)
    if abs_val == 0.0:
        return "0.000"
    if abs_val >= 1e5 or abs_val < 1e-3:
        return f"{value:.4e}"
    if abs_val >= 100.0:
        return f"{value:.3f}"
    return f"{value:.4g}"


def _make_swatch_icon(hex_color: str) -> QIcon:
    pix = QPixmap(10, 10)
    pix.fill(QColor(hex_color))
    return QIcon(pix)


class CursorTableWidget(QWidget):
    """Docked monospace table displaying Cursor A, Ref B, Delta, Min, Max, and Mean."""

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self.table = QTableWidget(0, len(COLUMNS), self)
        self.table.setHorizontalHeaderLabels(COLUMNS)
        self.table.setAlternatingRowColors(True)
        self.table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.SingleSelection)
        self.table.verticalHeader().setVisible(False)
        self.table.verticalHeader().setDefaultSectionSize(22)

        mono_font = QFont(MONO_FONT_FAMILY, 10)
        mono_font.setStyleHint(QFont.Monospace)
        self.table.setFont(mono_font)

        header = self.table.horizontalHeader()
        header.setStretchLastSection(True)
        header.setSectionResizeMode(0, QHeaderView.ResizeToContents)
        header.setSectionResizeMode(1, QHeaderView.Stretch)
        for col in range(2, len(COLUMNS)):
            header.setSectionResizeMode(col, QHeaderView.ResizeToContents)

        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(self.table)

    def update_rows(self, rows: List[CursorStatRow]) -> None:
        """Replace table contents with `rows`."""
        self.table.setUpdatesEnabled(False)
        try:
            self.table.setRowCount(len(rows))
            for r_idx, row in enumerate(rows):
                case_item = QTableWidgetItem(_make_swatch_icon(row.color), row.case_name)
                case_item.setForeground(QColor(TEXT_PRIMARY))
                self.table.setItem(r_idx, 0, case_item)

                chan_item = QTableWidgetItem(row.channel_name)
                self.table.setItem(r_idx, 1, chan_item)

                unit_item = QTableWidgetItem(row.unit)
                unit_item.setTextAlignment(Qt.AlignCenter)
                unit_item.setForeground(QColor(TEXT_SECONDARY))
                self.table.setItem(r_idx, 2, unit_item)

                numeric_cols = [
                    (3, row.cursor_a, ACCENT_CYAN),
                    (4, row.ref_b, ACCENT_AMBER),
                    (5, row.delta, TEXT_PRIMARY),
                    (6, row.min_val, TEXT_PRIMARY),
                    (7, row.max_val, TEXT_PRIMARY),
                    (8, row.mean_val, TEXT_PRIMARY),
                ]
                for col, val, color_hex in numeric_cols:
                    item = QTableWidgetItem(format_value(val))
                    item.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
                    item.setForeground(QColor(color_hex if val is not None else TEXT_SECONDARY))
                    self.table.setItem(r_idx, col, item)
        finally:
            self.table.setUpdatesEnabled(True)
