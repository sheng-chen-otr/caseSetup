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

"""Dialog for defining `numexpr`-backed derived math channels."""

from __future__ import annotations

from typing import Dict, List, Optional, Tuple

import numpy as np
from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QFormLayout,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QLineEdit,
    QMessageBox,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from ..core.models import TelemetryRun
from ..core.thermo_math import (
    MathChannelSpec,
    evaluate_math_channel,
    extract_expression_variables,
)
from ..core.units import UNIT_REGISTRY, compatible_units
from .cursor_table import format_value
from .theme import ACCENT_GREEN, ACCENT_RED, TEXT_SECONDARY

_TEMPLATES: List[Tuple[str, str, str, str]] = [
    ("Custom", "", "", "auto"),
    ("Regenerator ΔP (P_hot - P_cold)", "dP_regen", "P_hot - P_cold", "pressure"),
    ("Carnot Efficiency (1 - T_cold / T_hot)", "Carnot_eff", "1.0 - T_cold / T_hot", "dimensionless"),
    ("Pressure Ratio (P_hot / P_cold)", "P_ratio", "P_hot / P_cold", "dimensionless"),
    ("Thermal Power Sum (Q_hot + Q_cold)", "Q_net", "Q_hot + Q_cold", "power"),
]


class MathChannelDialog(QDialog):
    """Modal editor for creating `numexpr`-evaluated derived telemetry channels."""

    def __init__(
        self,
        runs: Dict[str, TelemetryRun],
        parent: Optional[QWidget] = None,
    ) -> None:
        super().__init__(parent)
        self.setWindowTitle("New Math Channel (numexpr)")
        self.resize(560, 460)
        self._runs = runs
        self._channel_names = sorted(
            {ch_name for run in runs.values() for ch_name in run.channels.keys()}
        )
        self._sample_run: Optional[TelemetryRun] = next(iter(runs.values()), None)

        form = QFormLayout()
        self.template_combo = QComboBox(self)
        for label, *_ in _TEMPLATES:
            self.template_combo.addItem(label)
        self.template_combo.currentIndexChanged.connect(self._on_template_changed)
        form.addRow("Template:", self.template_combo)

        self.name_edit = QLineEdit(self)
        self.name_edit.setPlaceholderText("e.g. dP_regen or Carnot_eff")
        form.addRow("Channel Name:", self.name_edit)

        self.expr_edit = QLineEdit(self)
        self.expr_edit.setPlaceholderText("e.g. P_hot - P_cold")
        self.expr_edit.textChanged.connect(self._sync_variables_from_expression)
        form.addRow("Expression (SI):", self.expr_edit)

        # Variable bindings
        var_header = QHBoxLayout()
        var_header.addWidget(QLabel("Variable Bindings:", self))
        var_header.addStretch(1)
        self.detect_btn = QPushButton("Auto-Detect", self)
        self.detect_btn.clicked.connect(self._sync_variables_from_expression)
        self.add_var_btn = QPushButton("+ Var", self)
        self.add_var_btn.clicked.connect(lambda: self._add_binding_row("", ""))
        self.rm_var_btn = QPushButton("- Var", self)
        self.rm_var_btn.clicked.connect(self._remove_selected_row)
        var_header.addWidget(self.detect_btn)
        var_header.addWidget(self.add_var_btn)
        var_header.addWidget(self.rm_var_btn)

        self.var_table = QTableWidget(0, 2, self)
        self.var_table.setHorizontalHeaderLabels(["Variable", "Source Channel"])
        self.var_table.verticalHeader().setVisible(False)
        self.var_table.horizontalHeader().setSectionResizeMode(0, QHeaderView.ResizeToContents)
        self.var_table.horizontalHeader().setSectionResizeMode(1, QHeaderView.Stretch)

        # Output dimension & display unit
        unit_row = QHBoxLayout()
        self.dim_combo = QComboBox(self)
        self.dim_combo.addItem("auto", userData="auto")
        for dim in sorted(UNIT_REGISTRY.keys()):
            self.dim_combo.addItem(dim, userData=dim)
        self.dim_combo.currentIndexChanged.connect(self._on_dim_changed)

        self.unit_combo = QComboBox(self)
        self._on_dim_changed()
        unit_row.addWidget(QLabel("Dimension:", self))
        unit_row.addWidget(self.dim_combo)
        unit_row.addWidget(QLabel("Display Unit:", self))
        unit_row.addWidget(self.unit_combo)

        self.preview_label = QLabel("Enter an expression to validate and preview.", self)
        self.preview_label.setWordWrap(True)
        self.preview_label.setStyleSheet(f"color: {TEXT_SECONDARY}; padding: 4px 0;")

        self.button_box = QDialogButtonBox(
            QDialogButtonBox.Ok | QDialogButtonBox.Cancel,
            Qt.Horizontal,
            self,
        )
        self.button_box.accepted.connect(self._on_accept)
        self.button_box.rejected.connect(self.reject)

        layout = QVBoxLayout(self)
        layout.addLayout(form)
        layout.addLayout(var_header)
        layout.addWidget(self.var_table, 1)
        layout.addLayout(unit_row)
        layout.addWidget(self.preview_label)
        layout.addWidget(self.button_box)

    def _on_template_changed(self, idx: int) -> None:
        if idx <= 0 or idx >= len(_TEMPLATES):
            return
        _, name, expr, dim = _TEMPLATES[idx]
        self.name_edit.setText(name)
        self.expr_edit.setText(expr)
        dim_idx = self.dim_combo.findData(dim)
        if dim_idx >= 0:
            self.dim_combo.setCurrentIndex(dim_idx)

    def _on_dim_changed(self) -> None:
        dim = self.dim_combo.currentData()
        self.unit_combo.clear()
        if not dim or dim == "auto":
            self.unit_combo.addItem("(auto)", userData="")
            return
        for sym in compatible_units(str(dim)):
            self.unit_combo.addItem(sym, userData=sym)

    def _guess_channel(self, var_name: str) -> str:
        low = var_name.lower()
        for ch_name in self._channel_names:
            if ch_name.lower() == low or ch_name.lower().endswith(f"/{low}"):
                return ch_name
        for ch_name in self._channel_names:
            if low in ch_name.lower():
                return ch_name
        return self._channel_names[0] if self._channel_names else ""

    def _add_binding_row(self, var_name: str, channel_key: str) -> None:
        r = self.var_table.rowCount()
        self.var_table.insertRow(r)
        self.var_table.setItem(r, 0, QTableWidgetItem(var_name))
        combo = QComboBox(self.var_table)
        combo.setEditable(True)
        for ch_name in self._channel_names:
            combo.addItem(ch_name)
        if channel_key:
            combo.setCurrentText(channel_key)
        combo.currentTextChanged.connect(self._update_preview)
        self.var_table.setCellWidget(r, 1, combo)

    def _remove_selected_row(self) -> None:
        row = self.var_table.currentRow()
        if row >= 0:
            self.var_table.removeRow(row)
            self._update_preview()

    def _sync_variables_from_expression(self) -> None:
        expr = self.expr_edit.text().strip()
        if not expr:
            self._update_preview()
            return
        try:
            detected = extract_expression_variables(expr)
        except ValueError as exc:
            self.preview_label.setStyleSheet(f"color: {ACCENT_RED};")
            self.preview_label.setText(str(exc))
            return

        existing: Dict[str, str] = {}
        for r in range(self.var_table.rowCount()):
            v_item = self.var_table.item(r, 0)
            combo = self.var_table.cellWidget(r, 1)
            if v_item is not None and isinstance(combo, QComboBox):
                existing[v_item.text().strip()] = combo.currentText().strip()

        self.var_table.setRowCount(0)
        for var in detected:
            self._add_binding_row(var, existing.get(var) or self._guess_channel(var))
        self._update_preview()

    def build_spec(self) -> MathChannelSpec:
        """Construct a `MathChannelSpec` from the current dialog fields."""
        name = self.name_edit.text().strip()
        if not name:
            raise ValueError("Channel Name is required")
        expr = self.expr_edit.text().strip()
        if not expr:
            raise ValueError("Expression is required")

        variables: Dict[str, str] = {}
        for r in range(self.var_table.rowCount()):
            v_item = self.var_table.item(r, 0)
            combo = self.var_table.cellWidget(r, 1)
            if v_item is not None and isinstance(combo, QComboBox):
                var = v_item.text().strip()
                ch = combo.currentText().strip()
                if var and ch:
                    variables[var] = ch

        dim = str(self.dim_combo.currentData() or "auto")
        disp_u = str(self.unit_combo.currentData() or "")
        return MathChannelSpec(
            name=name,
            expression=expr,
            variables=variables,
            dimension=dim,
            display_unit=disp_u,
        )

    def _update_preview(self) -> None:
        expr = self.expr_edit.text().strip()
        if not expr:
            self.preview_label.setStyleSheet(f"color: {TEXT_SECONDARY};")
            self.preview_label.setText("Enter an expression to validate and preview.")
            return
        if self._sample_run is None:
            self.preview_label.setStyleSheet(f"color: {TEXT_SECONDARY};")
            self.preview_label.setText("Expression syntax valid (load a case to preview values).")
            return
        try:
            spec = MathChannelSpec(
                name=self.name_edit.text().strip() or "preview",
                expression=expr,
                variables=self._current_variables(),
                dimension=str(self.dim_combo.currentData() or "auto"),
                display_unit=str(self.unit_combo.currentData() or ""),
            )
            ch = evaluate_math_channel(self._sample_run, spec)
            vals = ch.values_display()
            finite = vals[np.isfinite(vals)]
            min_v = float(np.min(finite)) if len(finite) > 0 else None
            max_v = float(np.max(finite)) if len(finite) > 0 else None
            self.preview_label.setStyleSheet(f"color: {ACCENT_GREEN};")
            self.preview_label.setText(
                f"Valid ({len(vals)} pts) — min: {format_value(min_v)}, "
                f"max: {format_value(max_v)} {ch.display_unit}"
            )
        except Exception as exc:
            self.preview_label.setStyleSheet(f"color: {ACCENT_RED};")
            self.preview_label.setText(str(exc))

    def _current_variables(self) -> Dict[str, str]:
        variables: Dict[str, str] = {}
        for r in range(self.var_table.rowCount()):
            v_item = self.var_table.item(r, 0)
            combo = self.var_table.cellWidget(r, 1)
            if v_item is not None and isinstance(combo, QComboBox):
                var = v_item.text().strip()
                ch = combo.currentText().strip()
                if var and ch:
                    variables[var] = ch
        return variables

    def _on_accept(self) -> None:
        try:
            spec = self.build_spec()
            extract_expression_variables(spec.expression)
            if self._sample_run is not None:
                evaluate_math_channel(self._sample_run, spec)
        except Exception as exc:
            QMessageBox.warning(self, "Invalid Math Channel", str(exc))
            return
        self.accept()
