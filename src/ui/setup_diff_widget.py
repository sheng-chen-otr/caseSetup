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

"""Side-by-side `fullCaseSetupDict` metadata diff viewer."""

from __future__ import annotations

from typing import Dict, List, Optional

from PySide6.QtCore import Qt
from PySide6.QtGui import QBrush, QColor, QFont
from PySide6.QtWidgets import (
    QAbstractItemView,
    QCheckBox,
    QHBoxLayout,
    QHeaderView,
    QLineEdit,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from ..core.models import TelemetryRun
from ..core.thermo_math import SetupDiffRow, compute_setup_diff
from ..core.workspace import CaseConfig
from .theme import ACCENT_AMBER, MONO_FONT_FAMILY, TEXT_PRIMARY, TEXT_SECONDARY

_DIFF_BG = QColor("#2B2314")


class SetupDiffWidget(QWidget):
    """Side-by-side table comparing `fullCaseSetupDict` parameters across loaded cases."""

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self._runs: List[TelemetryRun] = []

        ctrl_row = QHBoxLayout()
        ctrl_row.setContentsMargins(4, 4, 4, 0)
        ctrl_row.setSpacing(6)

        self.filter_edit = QLineEdit(self)
        self.filter_edit.setPlaceholderText("Filter section or parameter…")
        self.filter_edit.textChanged.connect(self._rebuild_table)
        ctrl_row.addWidget(self.filter_edit, 1)

        self.only_diffs_cb = QCheckBox("Differences Only", self)
        self.only_diffs_cb.setChecked(True)
        self.only_diffs_cb.toggled.connect(self._rebuild_table)
        ctrl_row.addWidget(self.only_diffs_cb)

        self.table = QTableWidget(0, 2, self)
        self.table.setHorizontalHeaderLabels(["Section", "Parameter"])
        self.table.setAlternatingRowColors(True)
        self.table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.table.verticalHeader().setVisible(False)
        self.table.verticalHeader().setDefaultSectionSize(22)

        mono_font = QFont(MONO_FONT_FAMILY, 10)
        mono_font.setStyleHint(QFont.Monospace)
        self.table.setFont(mono_font)

        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(4)
        layout.addLayout(ctrl_row)
        layout.addWidget(self.table, 1)

    def set_data(
        self,
        runs: Dict[str, TelemetryRun],
        case_configs: List[CaseConfig],
    ) -> None:
        """Update the list of loaded runs to compare."""
        ordered: List[TelemetryRun] = []
        seen = set()
        for cfg in case_configs:
            run = runs.get(cfg.run_id)
            if run is not None and run.run_id not in seen:
                ordered.append(run)
                seen.add(run.run_id)
        for rid, run in runs.items():
            if rid not in seen:
                ordered.append(run)
                seen.add(rid)
        self._runs = ordered
        self._rebuild_table()

    def _rebuild_table(self) -> None:
        only_diffs = self.only_diffs_cb.isChecked()
        query = self.filter_edit.text().strip().lower()
        rows: List[SetupDiffRow] = compute_setup_diff(self._runs, only_diffs=only_diffs)
        if query:
            rows = [
                r
                for r in rows
                if query in r.section.lower() or query in r.param.lower() or query in r.key.lower()
            ]

        headers = ["Section", "Parameter"] + [r.name for r in self._runs]
        self.table.setUpdatesEnabled(False)
        try:
            self.table.setColumnCount(len(headers))
            self.table.setHorizontalHeaderLabels(headers)
            header = self.table.horizontalHeader()
            header.setSectionResizeMode(0, QHeaderView.ResizeToContents)
            header.setSectionResizeMode(1, QHeaderView.ResizeToContents)
            for col in range(2, len(headers)):
                header.setSectionResizeMode(col, QHeaderView.Stretch)

            self.table.setRowCount(len(rows))
            for r_idx, row in enumerate(rows):
                sec_item = QTableWidgetItem(row.section)
                sec_item.setForeground(QColor(TEXT_SECONDARY))
                param_item = QTableWidgetItem(row.param)
                param_item.setForeground(QColor(ACCENT_AMBER if row.differs else TEXT_PRIMARY))

                if row.differs:
                    sec_item.setBackground(QBrush(_DIFF_BG))
                    param_item.setBackground(QBrush(_DIFF_BG))

                self.table.setItem(r_idx, 0, sec_item)
                self.table.setItem(r_idx, 1, param_item)

                for c_idx, run in enumerate(self._runs, start=2):
                    raw_val = row.values.get(run.run_id)
                    txt = raw_val if raw_val is not None else "—"
                    val_item = QTableWidgetItem(txt)
                    if row.differs:
                        val_item.setBackground(QBrush(_DIFF_BG))
                        val_item.setForeground(
                            QColor(ACCENT_AMBER if raw_val is not None else TEXT_SECONDARY)
                        )
                    else:
                        val_item.setForeground(
                            QColor(TEXT_PRIMARY if raw_val is not None else TEXT_SECONDARY)
                        )
                    self.table.setItem(r_idx, c_idx, val_item)
        finally:
            self.table.setUpdatesEnabled(True)
