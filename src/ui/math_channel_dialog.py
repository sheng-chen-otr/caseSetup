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
from PySide6.QtGui import QColor
from PySide6.QtWidgets import (
    QCheckBox,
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

# Source entry for variables typed in per case instead of read from a channel
PER_CASE_VALUE = "(value per case)"

_TEMPLATES: List[Tuple[str, str, str, str]] = [
    ("Custom", "", "", "auto"),
    ("Regenerator ΔP (P_hot - P_cold)", "dP_regen", "P_hot - P_cold", "pressure"),
    ("Carnot Efficiency (1 - T_cold / T_hot)", "Carnot_eff", "1.0 - T_cold / T_hot", "dimensionless"),
    ("Pressure Ratio (P_hot / P_cold)", "P_ratio", "P_hot / P_cold", "dimensionless"),
    ("Thermal Power Sum (Q_hot + Q_cold)", "Q_net", "Q_hot + Q_cold", "power"),
    ("Heat Flux (Q / A, area per case)", "q_flux", "Q / A", "heat_flux"),
]


class MathChannelDialog(QDialog):
    """Modal editor for creating `numexpr`-evaluated derived telemetry channels."""

    def __init__(
        self,
        runs: Dict[str, TelemetryRun],
        parent: Optional[QWidget] = None,
        spec: Optional[MathChannelSpec] = None,
    ) -> None:
        super().__init__(parent)
        self.setWindowTitle(
            "New Math Channel (numexpr)" if spec is None else "Edit Math Channel (numexpr)"
        )
        self.resize(680, 620)
        self._runs = dict(runs)
        scope = spec.run_ids if spec is not None else None
        self._initial_run_ids = set(self._runs if scope is None else scope)
        self._unloaded_run_ids = [r for r in scope or [] if r not in self._runs]
        self._case_vars: List[str] = []
        # {variable: {run_id: text}}, kept while the variable table is rebuilt
        self._case_texts: Dict[str, Dict[str, str]] = {}
        self._channel_names = sorted(
            {ch_name for run in runs.values() for ch_name in run.channels.keys()}
        )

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

        # Case selection & per-case values
        self.all_cases_check = QCheckBox("Apply to all cases (including ones loaded later)", self)
        self.all_cases_check.setChecked(scope is None)
        self.all_cases_check.toggled.connect(self._on_all_cases_toggled)
        self.case_table = QTableWidget(len(self._runs), 2, self)
        self.case_table.verticalHeader().setVisible(False)
        self._refresh_case_columns()
        self.case_table.itemChanged.connect(self._on_case_item_changed)

        # Output dimension & display unit
        unit_row = QHBoxLayout()
        self.dim_combo = QComboBox(self)
        self.dim_combo.addItem("auto", userData="auto")
        for dim in sorted(UNIT_REGISTRY.keys()):
            self.dim_combo.addItem(dim, userData=dim)
        self.dim_combo.currentIndexChanged.connect(self._on_dim_changed)

        self.unit_combo = QComboBox(self)
        self._on_dim_changed()
        self.unit_combo.currentIndexChanged.connect(self._update_preview)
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
        layout.addWidget(self.all_cases_check)
        layout.addWidget(self.case_table, 1)
        layout.addLayout(unit_row)
        layout.addWidget(self.preview_label)
        layout.addWidget(self.button_box)

        if spec is not None:
            self._load_spec(spec)

    def _load_spec(self, spec: MathChannelSpec) -> None:
        """Fill the dialog from an existing channel definition."""
        self._case_texts = {
            var: {run_id: f"{value!r}" for run_id, value in vals.items()}
            for var, vals in spec.case_values.items()
        }
        for var, ch_key in spec.variables.items():
            self._add_binding_row(var, ch_key)
        for var in spec.case_values:
            self._add_binding_row(var, PER_CASE_VALUE)
        self.name_edit.setText(spec.name)
        self.dim_combo.setCurrentIndex(max(0, self.dim_combo.findData(spec.dimension)))
        if spec.display_unit:
            self.unit_combo.setCurrentIndex(max(0, self.unit_combo.findData(spec.display_unit)))
        self.expr_edit.setText(spec.expression)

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
        # areas are not loaded as channels, so they are typed in per case
        if var_name == "A" or var_name.startswith("A_") or low.startswith("area"):
            return PER_CASE_VALUE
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
        combo.addItem(PER_CASE_VALUE)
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
            self._clear_results()
            self._set_status(str(exc), ACCENT_RED)
            return

        existing = self._current_bindings()
        self.var_table.setRowCount(0)
        for var in detected:
            self._add_binding_row(var, existing.get(var) or self._guess_channel(var))
        self._update_preview()

    def build_spec(self) -> MathChannelSpec:
        """Construct a `MathChannelSpec` from the current dialog fields."""
        name = self.name_edit.text().strip()
        if not name:
            raise ValueError("Channel Name is required")
        return self._spec_from_fields(name)

    def _spec_from_fields(self, name: str) -> MathChannelSpec:
        expr = self.expr_edit.text().strip()
        if not expr:
            raise ValueError("Expression is required")

        bindings = self._current_bindings()
        run_ids: Optional[List[str]] = None
        if not self.all_cases_check.isChecked():
            # keep cases of the edited channel that are not loaded right now
            run_ids = [r for r in self._checked_run_ids() if r in self._runs]
            run_ids += [r for r in self._unloaded_run_ids if r not in run_ids]
            if not run_ids:
                raise ValueError("Select at least one case")

        case_values: Dict[str, Dict[str, float]] = {}
        for var, source in bindings.items():
            if source != PER_CASE_VALUE:
                continue
            case_values[var] = {}
            for run_id, text in self._case_texts.get(var, {}).items():
                if not text:
                    continue
                try:
                    value = float(text)
                except ValueError:
                    value = float("nan")
                if not np.isfinite(value):
                    run = self._runs.get(run_id)
                    raise ValueError(
                        f"{var} for {run.name if run else run_id}: {text!r} is not a number"
                    )
                case_values[var][run_id] = value

        return MathChannelSpec(
            name=name,
            expression=expr,
            variables={v: ch for v, ch in bindings.items() if ch != PER_CASE_VALUE},
            dimension=str(self.dim_combo.currentData() or "auto"),
            display_unit=str(self.unit_combo.currentData() or ""),
            run_ids=run_ids,
            case_values=case_values,
        )

    def _current_bindings(self) -> Dict[str, str]:
        """Return `{variable: source channel or PER_CASE_VALUE}` from the variable table."""
        bindings: Dict[str, str] = {}
        for r in range(self.var_table.rowCount()):
            v_item = self.var_table.item(r, 0)
            combo = self.var_table.cellWidget(r, 1)
            if v_item is not None and isinstance(combo, QComboBox):
                var = v_item.text().strip()
                ch = combo.currentText().strip()
                if var and ch:
                    bindings[var] = ch
        return bindings

    def _checked_run_ids(self) -> List[str]:
        return [
            run_id
            for r, run_id in enumerate(self._runs)
            if self.case_table.item(r, 0).checkState() == Qt.Checked
        ]

    def _target_runs(self) -> List[TelemetryRun]:
        if self.all_cases_check.isChecked():
            return list(self._runs.values())
        return [self._runs[r] for r in self._checked_run_ids()]

    def _refresh_case_columns(self) -> None:
        """Rebuild the case table with one value column per per-case variable."""
        self._case_vars = [
            v for v, source in self._current_bindings().items() if source == PER_CASE_VALUE
        ]
        all_cases = self.all_cases_check.isChecked()
        self.case_table.blockSignals(True)
        self.case_table.setColumnCount(len(self._case_vars) + 2)
        self.case_table.setHorizontalHeaderLabels(
            ["Case", *(f"{v} (SI)" for v in self._case_vars), "Result"]
        )
        for r, (run_id, run) in enumerate(self._runs.items()):
            case_item = self.case_table.item(r, 0)
            if case_item is None:
                case_item = QTableWidgetItem(run.name)
                case_item.setToolTip(f"{run_id}\n{run.source_path}")
                case_item.setCheckState(
                    Qt.Checked if run_id in self._initial_run_ids else Qt.Unchecked
                )
                self.case_table.setItem(r, 0, case_item)
            case_item.setFlags(
                Qt.ItemIsSelectable
                | (Qt.NoItemFlags if all_cases else Qt.ItemIsEnabled | Qt.ItemIsUserCheckable)
            )
            for c, var in enumerate(self._case_vars, start=1):
                text = self._case_texts.get(var, {}).get(run_id, "")
                self.case_table.setItem(r, c, QTableWidgetItem(text))
            result_item = QTableWidgetItem("")
            result_item.setFlags(Qt.ItemIsEnabled | Qt.ItemIsSelectable)
            self.case_table.setItem(r, len(self._case_vars) + 1, result_item)
        header = self.case_table.horizontalHeader()
        for c in range(len(self._case_vars) + 1):
            header.setSectionResizeMode(c, QHeaderView.Interactive)
        header.setSectionResizeMode(len(self._case_vars) + 1, QHeaderView.Stretch)
        self.case_table.blockSignals(False)

    def _on_all_cases_toggled(self, _checked: bool) -> None:
        self._refresh_case_columns()
        self._update_preview()

    def _on_case_item_changed(self, item: QTableWidgetItem) -> None:
        col = item.column()
        if 1 <= col <= len(self._case_vars):
            run_id = list(self._runs)[item.row()]
            self._case_texts.setdefault(self._case_vars[col - 1], {})[run_id] = item.text().strip()
        self._update_preview()

    def _evaluate_targets(self, spec: MathChannelSpec) -> Dict[str, str]:
        """Evaluate `spec` on its cases, fill the Result column, return `{case: error}`."""
        targets = {run.run_id for run in self._target_runs()}
        errors: Dict[str, str] = {}
        result_col = self.case_table.columnCount() - 1
        self.case_table.blockSignals(True)
        for r, (run_id, run) in enumerate(self._runs.items()):
            item = self.case_table.item(r, result_col)
            if run_id not in targets:
                text, color = "not applied", TEXT_SECONDARY
            else:
                try:
                    ch = evaluate_math_channel(run, spec)
                    vals = ch.values_display()
                    finite = vals[np.isfinite(vals)]
                    min_v = float(np.min(finite)) if len(finite) > 0 else None
                    max_v = float(np.max(finite)) if len(finite) > 0 else None
                    text = f"{format_value(min_v)} to {format_value(max_v)} {ch.display_unit}"
                    color = ACCENT_GREEN
                except Exception as exc:
                    text = str(exc.args[0]) if exc.args else str(exc)
                    color = ACCENT_RED
                    errors[run_id] = text
            item.setText(text)
            item.setToolTip(text)
            item.setForeground(QColor(color))
        self.case_table.blockSignals(False)
        return errors

    def _set_status(self, text: str, color: str) -> None:
        self.preview_label.setStyleSheet(f"color: {color};")
        self.preview_label.setText(text)

    def _clear_results(self) -> None:
        result_col = self.case_table.columnCount() - 1
        self.case_table.blockSignals(True)
        for r in range(self.case_table.rowCount()):
            self.case_table.item(r, result_col).setText("")
        self.case_table.blockSignals(False)

    def _update_preview(self) -> None:
        case_vars = [v for v, s in self._current_bindings().items() if s == PER_CASE_VALUE]
        if case_vars != self._case_vars:
            self._refresh_case_columns()
        if not self.expr_edit.text().strip():
            self._clear_results()
            self._set_status("Enter an expression to validate and preview.", TEXT_SECONDARY)
            return
        try:
            spec = self._spec_from_fields(self.name_edit.text().strip() or "preview")
            extract_expression_variables(spec.expression)
        except ValueError as exc:
            self._clear_results()
            self._set_status(str(exc), ACCENT_RED)
            return
        if not self._runs:
            self._set_status(
                "Expression syntax valid (load a case to preview values).", TEXT_SECONDARY
            )
            return
        errors = self._evaluate_targets(spec)
        total = len(self._target_runs())
        if errors:
            self._set_status(
                f"Valid for {total - len(errors)} of {total} cases (min to max shown per case).",
                ACCENT_RED,
            )
        else:
            self._set_status(f"Valid for {total} case(s) (min to max shown per case).", ACCENT_GREEN)

    def _on_accept(self) -> None:
        try:
            spec = self.build_spec()
            extract_expression_variables(spec.expression)
            errors = self._evaluate_targets(spec)
            # an all-case channel may skip cases; explicitly selected cases must all work
            if errors and (spec.run_ids is not None or len(errors) == len(self._runs)):
                raise ValueError(
                    "\n".join(f"{self._runs[r].name}: {msg}" for r, msg in errors.items())
                )
        except Exception as exc:
            QMessageBox.warning(self, "Invalid Math Channel", str(exc))
            return
        self.accept()
