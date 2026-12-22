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

"""Interactive CSV/TSV import dialog with multi-line header preview and column/unit mapping."""

from __future__ import annotations

from pathlib import Path
from typing import List, Optional

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QFormLayout,
    QGroupBox,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QLineEdit,
    QSpinBox,
    QSplitter,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from ..core.models import VALID_RUN_MODES, VALID_SOURCE_TYPES, CanonicalAliasMap
from ..io.csv_loader import (
    VALID_LINE_STYLES,
    VALID_MARKERS,
    CsvColumnConfig,
    CsvImportConfig,
    CsvPreview,
    inspect_csv_preview,
)

_DELIMITER_CHOICES = [
    ("Auto", "auto"),
    ("Comma (,)", ","),
    ("Tab (\\t)", "\t"),
    ("Semicolon (;)", ";"),
    ("Whitespace", "whitespace"),
]

_X_KIND_CHOICES = [
    ("Time", "time"),
    ("Crank Angle (θ)", "theta_deg"),
    ("Iteration", "iteration"),
]

_LINE_STYLE_LABELS = {
    "dashed": "Dashed (---)",
    "solid": "Solid (───)",
    "dotted": "Dotted (···)",
    "dashdot": "Dash-Dot (-·-)",
}

_MARKER_LABELS = {
    "o": "Circle (●)",
    "s": "Square (■)",
    "t": "Triangle (▲)",
    "d": "Diamond (◆)",
    "+": "Plus (+)",
    "none": "None",
}


class CsvImportDialog(QDialog):
    """Dialog for configuring CSV/TSV parsing, X-axis, channel/unit mapping, and trace style."""

    def __init__(
        self,
        csv_path: str,
        parent: Optional[QWidget] = None,
        *,
        alias_map: Optional[CanonicalAliasMap] = None,
    ) -> None:
        super().__init__(parent)
        self.csv_path = str(csv_path)
        self.alias_map = alias_map or CanonicalAliasMap()
        self._preview: Optional[CsvPreview] = None
        self._updating_controls = False

        self.setWindowTitle(f"Import CSV — {Path(csv_path).name}")
        self.resize(960, 720)

        root = QVBoxLayout(self)

        # --- Top: Run metadata & visual style ---
        meta_group = QGroupBox("Run & Trace Options", self)
        meta_layout = QHBoxLayout(meta_group)

        left_form = QFormLayout()
        self.run_name_edit = QLineEdit(Path(csv_path).stem, self)
        left_form.addRow("Run Name:", self.run_name_edit)

        self.source_type_combo = QComboBox(self)
        for st in VALID_SOURCE_TYPES:
            self.source_type_combo.addItem(st, userData=st)
        self.source_type_combo.setCurrentText("experimental")
        left_form.addRow("Source Type:", self.source_type_combo)

        self.run_mode_combo = QComboBox(self)
        for rm in VALID_RUN_MODES:
            self.run_mode_combo.addItem(rm, userData=rm)
        self.run_mode_combo.setCurrentText("transient")
        left_form.addRow("Run Mode:", self.run_mode_combo)
        meta_layout.addLayout(left_form, 1)

        right_form = QFormLayout()
        self.x_col_combo = QComboBox(self)
        self.x_col_combo.currentIndexChanged.connect(self._on_x_column_changed)
        right_form.addRow("X-Axis Column:", self.x_col_combo)

        x_row = QHBoxLayout()
        self.x_kind_combo = QComboBox(self)
        for label, val in _X_KIND_CHOICES:
            self.x_kind_combo.addItem(label, userData=val)
        self.x_kind_combo.currentIndexChanged.connect(self._on_x_kind_changed)
        x_row.addWidget(self.x_kind_combo, 1)

        self.x_unit_combo = QComboBox(self)
        self.x_unit_combo.setEditable(True)
        self.x_unit_combo.addItems(["s", "ms", "us", "min", "deg", "rad", ""])
        x_row.addWidget(QLabel("Unit:", self))
        x_row.addWidget(self.x_unit_combo, 1)

        self.invert_x_check = QCheckBox("Reverse X", self)
        self.invert_x_check.setToolTip("Mirror X-axis direction (left ↔ right)")
        x_row.addWidget(self.invert_x_check)
        right_form.addRow("X-Axis Type:", x_row)

        style_row = QHBoxLayout()
        self.line_style_combo = QComboBox(self)
        for ls in VALID_LINE_STYLES:
            self.line_style_combo.addItem(_LINE_STYLE_LABELS.get(ls, ls), userData=ls)
        self.line_style_combo.setCurrentIndex(
            max(0, self.line_style_combo.findData("dashed"))
        )
        style_row.addWidget(self.line_style_combo, 1)

        self.marker_combo = QComboBox(self)
        for mk in VALID_MARKERS:
            self.marker_combo.addItem(_MARKER_LABELS.get(mk, mk), userData=mk)
        self.marker_combo.setCurrentIndex(
            max(0, self.marker_combo.findData("o"))
        )
        style_row.addWidget(QLabel("Marker:", self))
        style_row.addWidget(self.marker_combo, 1)
        right_form.addRow("Trace Style:", style_row)
        meta_layout.addLayout(right_form, 1)

        root.addWidget(meta_group)

        # --- Middle: Parsing options ---
        parse_group = QGroupBox("File Parsing (Multi-line Headers & Units)", self)
        parse_layout = QHBoxLayout(parse_group)

        parse_layout.addWidget(QLabel("Delimiter:", self))
        self.delim_combo = QComboBox(self)
        for label, val in _DELIMITER_CHOICES:
            self.delim_combo.addItem(label, userData=val)
        self.delim_combo.currentIndexChanged.connect(self._refresh_preview)
        parse_layout.addWidget(self.delim_combo)

        parse_layout.addWidget(QLabel("Header Row:", self))
        self.header_row_spin = QSpinBox(self)
        self.header_row_spin.setRange(-1, 50)
        self.header_row_spin.setSpecialValueText("None")
        self.header_row_spin.valueChanged.connect(self._refresh_preview)
        parse_layout.addWidget(self.header_row_spin)

        parse_layout.addWidget(QLabel("Units Row:", self))
        self.units_row_spin = QSpinBox(self)
        self.units_row_spin.setRange(-1, 50)
        self.units_row_spin.setSpecialValueText("None")
        self.units_row_spin.setValue(-1)
        self.units_row_spin.valueChanged.connect(self._refresh_preview)
        parse_layout.addWidget(self.units_row_spin)

        parse_layout.addWidget(QLabel("Data Start Row:", self))
        self.data_start_spin = QSpinBox(self)
        self.data_start_spin.setRange(-1, 100)
        self.data_start_spin.setSpecialValueText("Auto")
        self.data_start_spin.setValue(-1)
        parse_layout.addWidget(self.data_start_spin)

        parse_layout.addWidget(QLabel("Comment:", self))
        self.comment_edit = QLineEdit("#", self)
        self.comment_edit.setMaximumWidth(48)
        self.comment_edit.editingFinished.connect(self._refresh_preview)
        parse_layout.addWidget(self.comment_edit)

        parse_layout.addStretch(1)
        root.addWidget(parse_group)

        # --- Splitter: File Preview + Column Mapping ---
        splitter = QSplitter(Qt.Vertical, self)

        preview_box = QGroupBox("Raw Rows Preview (0-based row index)", self)
        preview_layout = QVBoxLayout(preview_box)
        self.preview_table = QTableWidget(self)
        self.preview_table.setEditTriggers(QTableWidget.NoEditTriggers)
        self.preview_table.setAlternatingRowColors(True)
        preview_layout.addWidget(self.preview_table)
        splitter.addWidget(preview_box)

        map_box = QGroupBox("Channel & Unit Mapping", self)
        map_layout = QVBoxLayout(map_box)
        self.mapping_table = QTableWidget(self)
        self.mapping_table.setColumnCount(6)
        self.mapping_table.setHorizontalHeaderLabels(
            ["Import", "Source Column", "Channel Name", "Canonical Key (Overlay)", "Source Unit", "Invert (-Y)"]
        )
        self.mapping_table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        self.mapping_table.horizontalHeader().setSectionResizeMode(0, QHeaderView.ResizeToContents)
        self.mapping_table.horizontalHeader().setSectionResizeMode(5, QHeaderView.ResizeToContents)
        map_layout.addWidget(self.mapping_table)
        splitter.addWidget(map_box)

        splitter.setSizes([240, 280])
        root.addWidget(splitter, 1)

        # --- Dialog buttons ---
        buttons = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel, self)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        root.addWidget(buttons)

        # Initial auto-detect pass
        self._initial_detect()

    def _initial_detect(self) -> None:
        self._updating_controls = True
        try:
            preview = inspect_csv_preview(self.csv_path, alias_map=self.alias_map)
            self._preview = preview
            self.header_row_spin.setValue(preview.suggested_header_row)
            self.units_row_spin.setValue(
                preview.suggested_units_row if preview.suggested_units_row is not None else -1
            )
            self.data_start_spin.setValue(preview.suggested_data_start_row)

            self._populate_tables(preview)
            self._set_x_controls(
                preview.suggested_x_column,
                preview.suggested_x_kind,
                preview.suggested_x_unit,
            )
            if preview.suggested_x_kind == "theta_deg":
                self.run_mode_combo.setCurrentText("cyclic")
        finally:
            self._updating_controls = False

    def _refresh_preview(self) -> None:
        if self._updating_controls:
            return
        self._updating_controls = True
        try:
            delim = self.delim_combo.currentData() or "auto"
            hdr_row = self.header_row_spin.value()
            units_row = self.units_row_spin.value()
            units_opt = units_row if units_row >= 0 else None
            comment = self.comment_edit.text()

            preview = inspect_csv_preview(
                self.csv_path,
                delimiter=delim,
                comment_prefix=comment,
                header_row=hdr_row,
                units_row=units_opt,
                alias_map=self.alias_map,
            )
            self._preview = preview
            self._populate_tables(preview)
            self._set_x_controls(
                preview.suggested_x_column,
                preview.suggested_x_kind,
                preview.suggested_x_unit,
            )
        finally:
            self._updating_controls = False

    def _set_x_controls(self, x_col: str, x_kind: str, x_unit: str) -> None:
        idx = self.x_col_combo.findText(x_col)
        if idx >= 0:
            self.x_col_combo.setCurrentIndex(idx)
        k_idx = self.x_kind_combo.findData(x_kind)
        if k_idx >= 0:
            self.x_kind_combo.setCurrentIndex(k_idx)
        self.x_unit_combo.setCurrentText(x_unit)

    def _on_x_kind_changed(self) -> None:
        if self._updating_controls:
            return
        kind = self.x_kind_combo.currentData()
        if kind == "theta_deg":
            self.x_unit_combo.setCurrentText("deg")
        elif kind == "time":
            self.x_unit_combo.setCurrentText("s")
        elif kind == "iteration":
            self.x_unit_combo.setCurrentText("")

    def _on_x_column_changed(self) -> None:
        if self._updating_controls or self._preview is None:
            return
        self._populate_mapping_table(self._preview)

    def _populate_tables(self, preview: CsvPreview) -> None:
        # Raw preview table
        rows = preview.rows[:15]
        ncols = max((len(r) for r in rows), default=0)
        self.preview_table.clear()
        self.preview_table.setRowCount(len(rows))
        self.preview_table.setColumnCount(ncols)
        self.preview_table.setVerticalHeaderLabels([str(i) for i in range(len(rows))])
        self.preview_table.setHorizontalHeaderLabels([f"Col {i}" for i in range(ncols)])
        for r_idx, row in enumerate(rows):
            for c_idx, val in enumerate(row):
                self.preview_table.setItem(r_idx, c_idx, QTableWidgetItem(val))

        # X column combo
        prev_x = self.x_col_combo.currentText()
        self.x_col_combo.clear()
        for col_cfg in preview.detected_columns:
            self.x_col_combo.addItem(col_cfg.channel_name, userData=col_cfg.source_column)
        if prev_x:
            idx = self.x_col_combo.findText(prev_x)
            if idx >= 0:
                self.x_col_combo.setCurrentIndex(idx)

        self._populate_mapping_table(preview)

    def _populate_mapping_table(self, preview: CsvPreview) -> None:
        x_src = self.x_col_combo.currentData()
        y_cols = [c for c in preview.detected_columns if c.source_column != x_src]
        canonical_choices = [""] + sorted(CanonicalAliasMap.DEFAULT_ALIASES.keys())

        self.mapping_table.setRowCount(len(y_cols))
        for r_idx, col_cfg in enumerate(y_cols):
            chk = QCheckBox(self)
            chk.setChecked(col_cfg.enabled)
            chk_wrap = QWidget(self)
            chk_lay = QHBoxLayout(chk_wrap)
            chk_lay.addWidget(chk)
            chk_lay.setAlignment(Qt.AlignCenter)
            chk_lay.setContentsMargins(0, 0, 0, 0)
            self.mapping_table.setCellWidget(r_idx, 0, chk_wrap)

            src_item = QTableWidgetItem(col_cfg.source_column)
            src_item.setFlags(src_item.flags() & ~Qt.ItemIsEditable)
            self.mapping_table.setItem(r_idx, 1, src_item)

            self.mapping_table.setItem(r_idx, 2, QTableWidgetItem(col_cfg.channel_name))

            canon_combo = QComboBox(self)
            canon_combo.setEditable(True)
            canon_combo.addItems(canonical_choices)
            canon_combo.setCurrentText(col_cfg.canonical_key)
            self.mapping_table.setCellWidget(r_idx, 3, canon_combo)

            self.mapping_table.setItem(r_idx, 4, QTableWidgetItem(col_cfg.source_unit))

            inv_chk = QCheckBox(self)
            inv_chk.setChecked(col_cfg.invert)
            inv_chk.setToolTip("Negate values (-Y) to invert sign/direction")
            inv_wrap = QWidget(self)
            inv_lay = QHBoxLayout(inv_wrap)
            inv_lay.addWidget(inv_chk)
            inv_lay.setAlignment(Qt.AlignCenter)
            inv_lay.setContentsMargins(0, 0, 0, 0)
            self.mapping_table.setCellWidget(r_idx, 5, inv_wrap)

    def get_import_config(self) -> CsvImportConfig:
        """Build a `CsvImportConfig` from the current dialog selections."""
        units_val = self.units_row_spin.value()
        data_start_val = self.data_start_spin.value()

        columns: List[CsvColumnConfig] = []
        for r_idx in range(self.mapping_table.rowCount()):
            chk_wrap = self.mapping_table.cellWidget(r_idx, 0)
            chk = chk_wrap.findChild(QCheckBox) if chk_wrap is not None else None
            enabled = chk.isChecked() if chk is not None else True

            src_item = self.mapping_table.item(r_idx, 1)
            name_item = self.mapping_table.item(r_idx, 2)
            canon_combo = self.mapping_table.cellWidget(r_idx, 3)
            unit_item = self.mapping_table.item(r_idx, 4)
            inv_wrap = self.mapping_table.cellWidget(r_idx, 5)
            inv_chk = inv_wrap.findChild(QCheckBox) if inv_wrap is not None else None
            invert = inv_chk.isChecked() if inv_chk is not None else False

            src_col = src_item.text() if src_item is not None else ""
            ch_name = name_item.text().strip() if name_item is not None else src_col
            canon_key = canon_combo.currentText().strip() if isinstance(canon_combo, QComboBox) else ""
            unit_str = unit_item.text().strip() if unit_item is not None else ""

            columns.append(
                CsvColumnConfig(
                    source_column=src_col,
                    channel_name=ch_name or src_col,
                    canonical_key=canon_key,
                    source_unit=unit_str,
                    enabled=enabled,
                    invert=invert,
                )
            )

        x_src = self.x_col_combo.currentData() or self.x_col_combo.currentText()
        return CsvImportConfig(
            delimiter=self.delim_combo.currentData() or "auto",
            header_row=self.header_row_spin.value(),
            units_row=units_val if units_val >= 0 else None,
            data_start_row=data_start_val if data_start_val >= 0 else None,
            comment_prefix=self.comment_edit.text(),
            x_column=str(x_src),
            x_kind=self.x_kind_combo.currentData() or "time",
            x_unit=self.x_unit_combo.currentText().strip(),
            invert_x=self.invert_x_check.isChecked(),
            run_name=self.run_name_edit.text().strip() or Path(self.csv_path).stem,
            source_type=self.source_type_combo.currentData() or "experimental",
            run_mode=self.run_mode_combo.currentData() or "transient",
            line_style=self.line_style_combo.currentData() or "dashed",
            marker=self.marker_combo.currentData() or "o",
            columns=columns,
        )
