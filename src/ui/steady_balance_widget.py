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

"""Steady-state exhaust stack convergence & first-law enthalpy balance widget."""

from __future__ import annotations

from typing import Dict, List, Optional, Tuple

from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QColor, QFont
from PySide6.QtWidgets import (
    QAbstractItemView,
    QFrame,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QLineEdit,
    QSpinBox,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from ..core.models import TelemetryRun
from ..core.thermo_math import (
    SteadyBalanceResult,
    WindowedStat,
    compute_steady_balance,
    convert_delta_value,
)
from ..core.units import si_to_display
from ..core.workspace import CaseConfig
from .cursor_table import format_value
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


class SteadyBalanceWidget(QWidget):
    """Right-hand physics panel for steady-state flow, heat, and enthalpy balance."""

    window_size_requested = Signal(int)
    cp_override_changed = Signal(object)

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self._runs: Dict[str, TelemetryRun] = {}
        self._case_configs: List[CaseConfig] = []
        self._baseline_run_id: Optional[str] = None
        self._window_bounds: Optional[Tuple[float, float]] = None
        self._cp_override: Optional[float] = None
        self._results: List[SteadyBalanceResult] = []

        # Top controls: Window (N iters) + active bounds + optional c_p override
        ctrl_row = QHBoxLayout()
        ctrl_row.setContentsMargins(4, 4, 4, 0)
        ctrl_row.setSpacing(6)

        ctrl_row.addWidget(QLabel("Window (N iters):", self))
        self.window_spin = QSpinBox(self)
        self.window_spin.setRange(2, 100000)
        self.window_spin.setValue(50)
        self.window_spin.valueChanged.connect(self._on_window_spin_changed)
        ctrl_row.addWidget(self.window_spin)

        self.window_range_label = QLabel("[— .. —]", self)
        self.window_range_label.setStyleSheet(
            f"font-family: {MONO_FONT_FAMILY}; font-size: 11px; color: {ACCENT_GREEN};"
        )
        ctrl_row.addWidget(self.window_range_label)
        ctrl_row.addStretch(1)

        ctrl_row.addWidget(QLabel("c_p (J/kg·K):", self))
        self.cp_edit = QLineEdit(self)
        self.cp_edit.setPlaceholderText("auto")
        self.cp_edit.setMaximumWidth(74)
        self.cp_edit.editingFinished.connect(self._on_cp_edited)
        ctrl_row.addWidget(self.cp_edit)

        # First-Law Enthalpy Balance card
        self.balance_card = QFrame(self)
        self.balance_card.setStyleSheet(
            f"QFrame {{ background-color: {BG_ELEVATED}; border: 1px solid {BORDER_SUBTLE}; border-radius: 3px; }}"
        )
        card_layout = QVBoxLayout(self.balance_card)
        card_layout.setContentsMargins(8, 6, 8, 6)
        card_layout.setSpacing(2)

        self.balance_title = QLabel("First-Law Enthalpy Balance (ṁ c_p ΔT vs. Σ Q)", self.balance_card)
        self.balance_title.setStyleSheet(f"font-weight: 600; color: {ACCENT_CYAN}; border: none;")
        self.balance_summary = QLabel("No steady-state case active.", self.balance_card)
        self.balance_summary.setWordWrap(True)
        self.balance_summary.setStyleSheet(
            f"font-family: {MONO_FONT_FAMILY}; font-size: 11px; color: {TEXT_PRIMARY}; border: none;"
        )
        card_layout.addWidget(self.balance_title)
        card_layout.addWidget(self.balance_summary)

        # Converged metrics table
        cols = ["Case", "Metric", "Mean", "± σ", "Unit"]
        self.metrics_table = QTableWidget(0, len(cols), self)
        self.metrics_table.setHorizontalHeaderLabels(cols)
        self.metrics_table.setAlternatingRowColors(True)
        self.metrics_table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.metrics_table.setSelectionMode(QAbstractItemView.NoSelection)
        self.metrics_table.verticalHeader().setVisible(False)
        self.metrics_table.verticalHeader().setDefaultSectionSize(22)

        mono_font = QFont(MONO_FONT_FAMILY, 10)
        mono_font.setStyleHint(QFont.Monospace)
        self.metrics_table.setFont(mono_font)

        header = self.metrics_table.horizontalHeader()
        header.setSectionResizeMode(0, QHeaderView.ResizeToContents)
        header.setSectionResizeMode(1, QHeaderView.Stretch)
        header.setSectionResizeMode(2, QHeaderView.ResizeToContents)
        header.setSectionResizeMode(3, QHeaderView.ResizeToContents)
        header.setSectionResizeMode(4, QHeaderView.ResizeToContents)

        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(6)
        layout.addLayout(ctrl_row)
        layout.addWidget(self.balance_card)
        layout.addWidget(self.metrics_table, 1)

    @property
    def results(self) -> List[SteadyBalanceResult]:
        """Return latest `SteadyBalanceResult` entries."""
        return list(self._results)

    def _on_window_spin_changed(self, value: int) -> None:
        self.window_size_requested.emit(int(value))

    def _on_cp_edited(self) -> None:
        text = self.cp_edit.text().strip()
        if not text:
            self._cp_override = None
        else:
            try:
                val = float(text)
                self._cp_override = val if val > 0.0 else None
            except ValueError:
                self._cp_override = None
        self.cp_override_changed.emit(self._cp_override)
        self._recompute()

    def set_data(
        self,
        runs: Dict[str, TelemetryRun],
        case_configs: List[CaseConfig],
        baseline_run_id: Optional[str],
        window_bounds: Optional[Tuple[float, float]] = None,
    ) -> None:
        """Update steady-state cases and convergence averaging window."""
        self._runs = runs
        self._case_configs = case_configs
        self._baseline_run_id = baseline_run_id
        self._window_bounds = window_bounds
        self._recompute()

    def _recompute(self) -> None:
        self._results.clear()
        iter_start = self._window_bounds[0] if self._window_bounds is not None else None
        iter_end = self._window_bounds[1] if self._window_bounds is not None else None

        rows: List[Tuple[str, str, Optional[float], Optional[float], str]] = []
        primary_res: Optional[SteadyBalanceResult] = None

        for cfg in self._case_configs:
            if not cfg.visible:
                continue
            run = self._runs.get(cfg.run_id)
            if run is None or run.run_mode != "steady":
                continue

            res = compute_steady_balance(
                run,
                iter_start=iter_start,
                iter_end=iter_end,
                default_window_n=self.window_spin.value(),
                cp_override=self._cp_override,
            )
            self._results.append(res)
            if primary_res is None or cfg.run_id == self._baseline_run_id:
                primary_res = res

            # Resolve preferred display units from run channels
            q_unit = self._preferred_unit(run, "heat/", "power", "W")
            m_unit = self._preferred_unit(run, "flow/MDOT_", "mass_flow", "kg/s")
            p_unit = self._preferred_unit(run, "flow/P_", "pressure", "Pa")
            t_unit = self._preferred_unit(run, "flow/T_", "temperature", "K")

            def _add_stat_row(label: str, st: Optional[WindowedStat], dim: str, unit: str, *, is_delta: bool = False) -> None:
                if st is None:
                    return
                if is_delta:
                    mean_d = convert_delta_value(st.mean, unit, dim)
                    std_d = convert_delta_value(st.std, unit, dim)
                else:
                    mean_d = float(si_to_display(st.mean, unit, dimension=dim))
                    std_d = convert_delta_value(st.std, unit, dim)
                rows.append((cfg.name, label, mean_d, std_d, unit))

            for grp, st in res.bc_heat_w.items():
                _add_stat_row(f"Q_{grp}", st, "power", q_unit)
            for zone, st in res.porous_heat_w.items():
                _add_stat_row(zone, st, "power", q_unit)
            for grp, st in res.mdot_groups.items():
                _add_stat_row(f"MDOT_{grp}", st, "mass_flow", m_unit)
            if res.mdot_imbalance is not None:
                rows.append((cfg.name, "MDOT_IMBALANCE", res.mdot_imbalance.mean * 100.0, res.mdot_imbalance.std * 100.0, "%"))
            if res.p_drop_pa is not None:
                p_drop_ch = run.channels.get("flow/P_DROP")
                if p_drop_ch is not None and p_drop_ch.dimension == "kinematic_pressure":
                    _add_stat_row("P_DROP", res.p_drop_pa, "kinematic_pressure", p_drop_ch.display_unit, is_delta=True)
                else:
                    _add_stat_row("P_DROP", res.p_drop_pa, "pressure", p_unit, is_delta=True)
            for grp, st in res.t_groups.items():
                _add_stat_row(f"T_{grp}", st, "temperature", t_unit)
            if res.delta_t_k is not None:
                dt_disp = convert_delta_value(res.delta_t_k, t_unit, "temperature")
                rows.append((cfg.name, "ΔT (out - in)", dt_disp, None, f"Δ{t_unit}"))

        if primary_res is not None:
            self.window_range_label.setText(f"[{primary_res.window_start} .. {primary_res.window_end}]")
            if primary_res.enthalpy_rate_w is not None and primary_res.energy_imbalance_w is not None:
                imb_pct = primary_res.energy_imbalance_pct
                pct_str = f"{imb_pct:+.2f}%" if imb_pct is not None else "—"
                color = ACCENT_GREEN if (imb_pct is not None and abs(imb_pct) <= 5.0) else ACCENT_AMBER
                if imb_pct is not None and abs(imb_pct) > 15.0:
                    color = ACCENT_RED
                self.balance_summary.setText(
                    f"<b>{primary_res.case_name}</b> (c_p = {primary_res.cp_used:.1f} J/kg·K)<br>"
                    f"ṁ c_p ΔT = <b>{format_value(primary_res.enthalpy_rate_w)} W</b> &nbsp;|&nbsp; "
                    f"Σ Q_wall = {format_value(primary_res.q_wall_total_w)} W &nbsp;|&nbsp; "
                    f"Σ Q_por = {format_value(primary_res.q_porous_total_w)} W<br>"
                    f"Σ Q_total = <b>{format_value(primary_res.q_total_w)} W</b> &nbsp;|&nbsp; "
                    f"<span style='color:{color};'>Imbalance = {format_value(primary_res.energy_imbalance_w)} W ({pct_str})</span>"
                )
            else:
                self.balance_summary.setText(
                    f"<b>{primary_res.case_name}</b> (c_p = {primary_res.cp_used:.1f} J/kg·K)<br>"
                    f"Σ Q_wall = {format_value(primary_res.q_wall_total_w)} W &nbsp;|&nbsp; "
                    f"Σ Q_por = {format_value(primary_res.q_porous_total_w)} W &nbsp;|&nbsp; "
                    f"ṁ c_p ΔT unavailable (missing inlet/outlet T or ṁ)"
                )
        else:
            self.window_range_label.setText("[— .. —]")
            self.balance_summary.setText("No steady-state case active.")

        self.metrics_table.setUpdatesEnabled(False)
        try:
            self.metrics_table.setRowCount(len(rows))
            for r_idx, (case_name, metric, mean_val, std_val, unit) in enumerate(rows):
                self.metrics_table.setItem(r_idx, 0, QTableWidgetItem(case_name))
                self.metrics_table.setItem(r_idx, 1, QTableWidgetItem(metric))

                m_item = QTableWidgetItem(format_value(mean_val))
                m_item.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
                m_item.setForeground(QColor(ACCENT_CYAN))
                self.metrics_table.setItem(r_idx, 2, m_item)

                s_item = QTableWidgetItem(format_value(std_val))
                s_item.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
                s_item.setForeground(QColor(TEXT_SECONDARY))
                self.metrics_table.setItem(r_idx, 3, s_item)

                u_item = QTableWidgetItem(unit)
                u_item.setTextAlignment(Qt.AlignCenter)
                u_item.setForeground(QColor(TEXT_SECONDARY))
                self.metrics_table.setItem(r_idx, 4, u_item)
        finally:
            self.metrics_table.setUpdatesEnabled(True)

    @staticmethod
    def _preferred_unit(run: TelemetryRun, prefix: str, dimension: str, fallback: str) -> str:
        for name, ch in run.channels.items():
            if name.startswith(prefix) and ch.dimension == dimension:
                return ch.display_unit
        return fallback
