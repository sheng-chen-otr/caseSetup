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

"""MoTeC i2 Pro dark theme palette, Qt stylesheet, and pyqtgraph configuration."""

from __future__ import annotations

from typing import Union

import pyqtgraph as pg
from PySide6.QtWidgets import QApplication, QWidget

BG_DARK = "#0D0F12"
BG_PANEL = "#12151A"
BG_ELEVATED = "#1A1F27"
BORDER_SUBTLE = "#262C36"
GRID_COLOR = "#252B34"
TEXT_PRIMARY = "#E6EDF3"
TEXT_SECONDARY = "#8B949E"
ACCENT_CYAN = "#00E5FF"
ACCENT_AMBER = "#FFB300"
ACCENT_GREEN = "#00E676"
ACCENT_RED = "#FF5252"

TRACE_COLORS: tuple[str, ...] = (
    "#00E5FF",
    "#FF5252",
    "#00E676",
    "#FFD740",
    "#E040FB",
    "#FF6E40",
    "#40C4FF",
    "#B2FF59",
    "#FF4081",
    "#64FFDA",
)

MONO_FONT_FAMILY = "JetBrains Mono, Consolas, DejaVu Sans Mono, monospace"


def get_motec_stylesheet() -> str:
    """Return the MoTeC i2 Pro dark Qt stylesheet."""
    return f"""
QMainWindow, QWidget {{
    background-color: {BG_DARK};
    color: {TEXT_PRIMARY};
    font-family: "Inter", "Segoe UI", "Ubuntu", sans-serif;
    font-size: 12px;
}}

QDockWidget {{
    background-color: {BG_PANEL};
    border: 1px solid {BORDER_SUBTLE};
    titlebar-close-icon: none;
    titlebar-normal-icon: none;
}}

QDockWidget::title {{
    background-color: {BG_ELEVATED};
    color: {TEXT_SECONDARY};
    padding: 5px 8px;
    font-weight: 600;
    letter-spacing: 0.4px;
    border-bottom: 1px solid {BORDER_SUBTLE};
}}

QMenuBar {{
    background-color: {BG_PANEL};
    color: {TEXT_PRIMARY};
    border-bottom: 1px solid {BORDER_SUBTLE};
}}

QMenuBar::item {{
    padding: 4px 10px;
    background: transparent;
}}

QMenuBar::item:selected {{
    background-color: {BG_ELEVATED};
    color: {ACCENT_CYAN};
}}

QMenu {{
    background-color: {BG_ELEVATED};
    color: {TEXT_PRIMARY};
    border: 1px solid {BORDER_SUBTLE};
}}

QMenu::item {{
    padding: 5px 22px 5px 12px;
}}

QMenu::item:selected {{
    background-color: #232A35;
    color: {ACCENT_CYAN};
}}

QToolBar {{
    background-color: {BG_PANEL};
    border-bottom: 1px solid {BORDER_SUBTLE};
    spacing: 6px;
    padding: 4px 6px;
}}

QPushButton {{
    background-color: {BG_ELEVATED};
    color: {TEXT_PRIMARY};
    border: 1px solid {BORDER_SUBTLE};
    border-radius: 3px;
    padding: 4px 10px;
}}

QPushButton:hover {{
    border-color: {ACCENT_CYAN};
    color: {ACCENT_CYAN};
}}

QPushButton:pressed {{
    background-color: #232A35;
}}

QComboBox, QLineEdit {{
    background-color: {BG_PANEL};
    color: {TEXT_PRIMARY};
    border: 1px solid {BORDER_SUBTLE};
    border-radius: 3px;
    padding: 3px 8px;
}}

QComboBox:focus, QLineEdit:focus {{
    border-color: {ACCENT_CYAN};
}}

QComboBox QAbstractItemView {{
    background-color: {BG_ELEVATED};
    color: {TEXT_PRIMARY};
    border: 1px solid {BORDER_SUBTLE};
    selection-background-color: #232A35;
    selection-color: {ACCENT_CYAN};
}}

QTabBar::tab {{
    background-color: {BG_PANEL};
    color: {TEXT_SECONDARY};
    border: 1px solid {BORDER_SUBTLE};
    border-bottom: none;
    padding: 5px 14px;
    margin-right: 2px;
}}

QTabBar::tab:selected {{
    background-color: {BG_ELEVATED};
    color: {ACCENT_CYAN};
    border-top: 2px solid {ACCENT_CYAN};
}}

QTreeWidget, QListWidget, QTableWidget {{
    background-color: {BG_PANEL};
    alternate-background-color: #151920;
    color: {TEXT_PRIMARY};
    border: 1px solid {BORDER_SUBTLE};
    gridline-color: {GRID_COLOR};
    selection-background-color: #1F2937;
    selection-color: {TEXT_PRIMARY};
}}

QHeaderView::section {{
    background-color: {BG_ELEVATED};
    color: {TEXT_SECONDARY};
    border: none;
    border-right: 1px solid {BORDER_SUBTLE};
    border-bottom: 1px solid {BORDER_SUBTLE};
    padding: 4px 6px;
    font-weight: 600;
}}

QSplitter::handle {{
    background-color: {BORDER_SUBTLE};
}}

QSplitter::handle:vertical {{
    height: 3px;
}}

QSplitter::handle:horizontal {{
    width: 3px;
}}

QScrollBar:vertical, QScrollBar:horizontal {{
    background-color: {BG_DARK};
    border: none;
    width: 10px;
    height: 10px;
}}

QScrollBar::handle:vertical, QScrollBar::handle:horizontal {{
    background-color: {BORDER_SUBTLE};
    border-radius: 4px;
    min-height: 20px;
    min-width: 20px;
}}

QScrollBar::add-line, QScrollBar::sub-line {{
    width: 0px;
    height: 0px;
}}

QStatusBar {{
    background-color: {BG_PANEL};
    color: {TEXT_SECONDARY};
    border-top: 1px solid {BORDER_SUBTLE};
}}

QCheckBox, QRadioButton {{
    spacing: 5px;
    color: {TEXT_PRIMARY};
}}
"""


def apply_motec_theme(target: Union[QApplication, QWidget]) -> None:
    """Apply the MoTeC i2 Pro dark stylesheet to a QApplication or QWidget."""
    target.setStyleSheet(get_motec_stylesheet())


def configure_pyqtgraph() -> None:
    """Configure pyqtgraph global options for 60 FPS dark telemetry rendering."""
    pg.setConfigOptions(
        background=BG_DARK,
        foreground=TEXT_PRIMARY,
        antialias=False,
        useOpenGL=False,
    )
