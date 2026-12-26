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

"""Pure-Python thermodynamic, P–V loop, steady-state balance, diff, and math utilities.

Strictly free of Qt imports so domain/math logic stays decoupled from the UI.
"""

from __future__ import annotations

import ast
from dataclasses import dataclass, field, replace
import math
import re
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

import numexpr as ne
import numpy as np

from .models import ChannelSeries, TelemetryRun
from .units import SI_BASE_UNITS, get_unit_def

GAS_CP_PRESETS: Dict[str, float] = {
    "air": 1005.0,
    "nitrogen": 1040.0,
    "helium": 5193.0,
    "hydrogen": 14300.0,
}

_ALLOWED_MATH_FUNCS = frozenset(
    {
        "sin",
        "cos",
        "tan",
        "arcsin",
        "arccos",
        "arctan",
        "arctan2",
        "sinh",
        "cosh",
        "tanh",
        "exp",
        "expm1",
        "log",
        "log10",
        "log1p",
        "sqrt",
        "abs",
        "where",
        "minimum",
        "maximum",
    }
)

_MATH_CONSTANTS: Dict[str, float] = {
    "pi": math.pi,
    "e": math.e,
}

_ALLOWED_AST_NODES = (
    ast.Expression,
    ast.BinOp,
    ast.UnaryOp,
    ast.BoolOp,
    ast.Compare,
    ast.IfExp,
    ast.Call,
    ast.Name,
    ast.Constant,
    ast.Load,
    # Operators
    ast.Add,
    ast.Sub,
    ast.Mult,
    ast.Div,
    ast.FloorDiv,
    ast.Mod,
    ast.Pow,
    ast.UAdd,
    ast.USub,
    ast.Not,
    ast.And,
    ast.Or,
    ast.Eq,
    ast.NotEq,
    ast.Lt,
    ast.LtE,
    ast.Gt,
    ast.GtE,
)


def _safe_float(val: Any) -> Optional[float]:
    if val is None:
        return None
    if isinstance(val, (int, float)):
        f = float(val)
        return f if math.isfinite(f) else None
    text = str(val).strip()
    if not text or text.lower() == "default":
        return None
    try:
        f = float(text)
        return f if math.isfinite(f) else None
    except ValueError:
        return None


# ---------------------------------------------------------------------------
# Gas Properties, Frequency & Differential Unit Helpers
# ---------------------------------------------------------------------------


def resolve_gas_cp(run: TelemetryRun, cp_override: Optional[float] = None) -> float:
    """Resolve specific heat `c_p` (J/(kg·K)) from override, metadata, or gas preset."""
    if cp_override is not None and math.isfinite(cp_override) and cp_override > 0.0:
        return float(cp_override)
    cp_meta = _safe_float(run.metadata.get("GLOBAL_MATERIAL.CP"))
    if cp_meta is not None and cp_meta > 0.0:
        return cp_meta
    gas = str(run.metadata.get("GLOBAL_MATERIAL.GAS", "")).strip().lower()
    if gas in GAS_CP_PRESETS:
        return GAS_CP_PRESETS[gas]
    return GAS_CP_PRESETS["air"]


def resolve_cycle_frequency(
    run: TelemetryRun,
    time_s: Optional[np.ndarray] = None,
    theta_deg: Optional[np.ndarray] = None,
) -> Optional[float]:
    """Resolve cycle frequency in Hz from cycle span, summary, metadata, or crank omega."""
    if time_s is not None and theta_deg is not None and len(time_s) >= 2 and len(theta_deg) >= 2:
        dt = float(time_s[-1] - time_s[0])
        dtheta = float(theta_deg[-1] - theta_deg[0])
        if dt > 0.0 and dtheta > 180.0:
            return (dtheta / 360.0) / dt

    freq_sum = _safe_float(run.summary_metrics.get("FREQ"))
    if freq_sum is not None and freq_sum > 0.0:
        return freq_sum

    freq_meta = _safe_float(run.metadata.get("GLOBAL_CONTROL.FREQ"))
    if freq_meta is not None and freq_meta > 0.0:
        return freq_meta

    omega_ch = run.get_channel("crank.omega") or run.get_channel("crank/omega")
    if omega_ch is not None and len(omega_ch.values_si) > 0:
        finite = omega_ch.values_si[np.isfinite(omega_ch.values_si)]
        if len(finite) > 0:
            mean_omega = float(np.mean(finite))
            if mean_omega > 0.0:
                return mean_omega / (2.0 * math.pi)
    return None


def convert_delta_value(delta_si: float, display_unit: str, dimension: str) -> float:
    """Convert a differential SI quantity (`ΔT`, `Δp`, etc.) using scale only (no offset)."""
    udef = get_unit_def(display_unit, dimension=dimension)
    return float(delta_si) * udef.scale_from_si


# ---------------------------------------------------------------------------
# P–V Loop Integration & Bidirectional Lookup (Cyclic Mode)
# ---------------------------------------------------------------------------


@dataclass
class PVLoopResult:
    """Extracted single-cycle P–V loop and derived thermodynamic KPIs (in SI)."""

    run_id: str
    cycle_idx: Optional[int]
    theta_wrapped_deg: np.ndarray
    theta_unwrapped_deg: np.ndarray
    time_s: Optional[np.ndarray]
    volume_si: np.ndarray
    pressure_si: np.ndarray
    closed: bool
    work_j: float
    indicated_power_w: Optional[float]
    avg_power_w: Optional[float]
    mean_pressure_pa: float
    min_pressure_pa: float
    max_pressure_pa: float
    pressure_ratio: Optional[float]
    min_volume_m3: float
    max_volume_m3: float
    volume_ratio: Optional[float]
    freq_hz: Optional[float]
    pressure_dimension: str = "pressure"


def integrate_pv_work(
    volume_m3: np.ndarray,
    pressure_pa: np.ndarray,
    *,
    close_loop: bool = True,
) -> float:
    """Compute cyclic work `∮ P dV` in Joules via trapezoidal integration."""
    v = np.asarray(volume_m3, dtype=np.float64).reshape(-1)
    p = np.asarray(pressure_pa, dtype=np.float64).reshape(-1)
    if len(v) < 2 or len(p) < 2 or len(v) != len(p):
        return 0.0

    mask = np.isfinite(v) & np.isfinite(p)
    v = v[mask]
    p = p[mask]
    if len(v) < 2:
        return 0.0

    if close_loop and len(v) >= 3 and (v[-1] != v[0] or p[-1] != p[0]):
        v = np.append(v, v[0])
        p = np.append(p, p[0])

    return float(np.sum(0.5 * (p[1:] + p[:-1]) * np.diff(v)))


def _align_pressure_to_volume(
    p_ch: ChannelSeries,
    v_ch: ChannelSeries,
) -> np.ndarray:
    """Align pressure values onto `v_ch`'s X-grid (`time_s` or `theta_deg`)."""
    if len(p_ch.values_si) == len(v_ch.values_si):
        if v_ch.time_s is not None and p_ch.time_s is not None and np.allclose(v_ch.time_s, p_ch.time_s):
            return p_ch.values_si
        if v_ch.theta_deg is not None and p_ch.theta_deg is not None and np.allclose(v_ch.theta_deg, p_ch.theta_deg):
            return p_ch.values_si

    if v_ch.time_s is not None and p_ch.time_s is not None and len(p_ch.time_s) >= 2:
        order = np.argsort(p_ch.time_s, kind="mergesort")
        return np.interp(v_ch.time_s, p_ch.time_s[order], p_ch.values_si[order])

    if v_ch.theta_deg is not None and p_ch.theta_deg is not None and len(p_ch.theta_deg) >= 2:
        order = np.argsort(p_ch.theta_deg, kind="mergesort")
        return np.interp(v_ch.theta_deg, p_ch.theta_deg[order], p_ch.values_si[order])

    return p_ch.values_si[: len(v_ch.values_si)]


def _select_cycle_mask(
    v_ch: ChannelSeries,
    theta_unwrapped: Optional[np.ndarray],
    finite_mask: np.ndarray,
    cycle_filter: Optional[int],
) -> Tuple[Optional[int], np.ndarray]:
    """Select the target cycle mask, avoiding tiny partial tail cycles when unspecified."""
    if v_ch.cycle_idx is None:
        return None, finite_mask

    cyc_arr = v_ch.cycle_idx
    if cycle_filter is not None:
        cand = finite_mask & (cyc_arr == int(cycle_filter))
        if int(np.sum(cand)) >= 3:
            return int(cycle_filter), cand

    unique_cycles = [int(c) for c in np.unique(cyc_arr[finite_mask])]
    if not unique_cycles:
        return None, finite_mask

    # Prefer the last cycle with >= 3 points and >= 300 deg span
    if theta_unwrapped is not None:
        for cyc in reversed(unique_cycles):
            cand = finite_mask & (cyc_arr == cyc)
            if int(np.sum(cand)) >= 3:
                span = float(np.max(theta_unwrapped[cand]) - np.min(theta_unwrapped[cand]))
                if span >= 300.0:
                    return cyc, cand

    # Fallback: last cycle with >= 3 points
    for cyc in reversed(unique_cycles):
        cand = finite_mask & (cyc_arr == cyc)
        if int(np.sum(cand)) >= 3:
            return cyc, cand

    return unique_cycles[-1], finite_mask & (cyc_arr == unique_cycles[-1])


def extract_pv_loop(
    run: TelemetryRun,
    cycle_filter: Optional[int] = None,
    pressure_channel: Optional[str] = None,
    volume_channel: Optional[str] = None,
) -> Optional[PVLoopResult]:
    """Extract a cyclic P–V loop and compute work, power, mean pressure, and ratios."""
    p_ch = (
        run.get_channel(pressure_channel)
        if pressure_channel
        else (run.get_channel("gas.pressure") or run.get_channel("gasAvg/volAverage(p)"))
    )
    v_ch = (
        run.get_channel(volume_channel)
        if volume_channel
        else (run.get_channel("gas.volume") or run.get_channel("gasState/volume"))
    )
    if p_ch is None or v_ch is None:
        return None

    v_raw = v_ch.values_si
    p_raw = _align_pressure_to_volume(p_ch, v_ch)
    if len(v_raw) < 3 or len(p_raw) != len(v_raw):
        return None

    if not run.transform.is_identity():
        p_raw = run.transform.apply_y(p_raw)

    theta_unwrapped: Optional[np.ndarray] = None
    if v_ch.theta_deg is not None:
        theta_unwrapped = (
            run.transform.apply_theta(v_ch.theta_deg)
            if not run.transform.is_identity()
            else v_ch.theta_deg
        )

    finite_mask = np.isfinite(v_raw) & np.isfinite(p_raw)
    if theta_unwrapped is not None:
        finite_mask &= np.isfinite(theta_unwrapped)
    if int(np.sum(finite_mask)) < 3:
        return None

    selected_cycle, sel_mask = _select_cycle_mask(v_ch, theta_unwrapped, finite_mask, cycle_filter)
    if int(np.sum(sel_mask)) < 3:
        return None

    v_sel = np.asarray(v_raw[sel_mask], dtype=np.float64)
    p_sel = np.asarray(p_raw[sel_mask], dtype=np.float64)
    t_sel = np.asarray(v_ch.time_s[sel_mask], dtype=np.float64) if v_ch.time_s is not None else None

    if theta_unwrapped is not None:
        th_unw = np.asarray(theta_unwrapped[sel_mask], dtype=np.float64)
        th_wrap = np.mod(th_unw, 360.0)
        span = float(np.max(th_unw) - np.min(th_unw))
        closed = span >= 330.0
    else:
        n_pts = len(v_sel)
        th_unw = np.linspace(0.0, 360.0, n_pts, endpoint=False)
        th_wrap = th_unw.copy()
        closed = True

    work_j = integrate_pv_work(v_sel, p_sel, close_loop=closed)
    freq_hz = resolve_cycle_frequency(run, time_s=t_sel, theta_deg=th_unw)
    indicated_power_w = work_j * freq_hz if freq_hz is not None else None

    avg_power_summary = _safe_float(run.summary_metrics.get("AVG_POWER"))
    avg_power_w = avg_power_summary if avg_power_summary is not None else indicated_power_w

    mean_p = float(np.mean(p_sel))
    min_p = float(np.min(p_sel))
    max_p = float(np.max(p_sel))
    p_ratio = (max_p / min_p) if min_p > 0.0 else None

    min_v = float(np.min(v_sel))
    max_v = float(np.max(v_sel))
    v_ratio = (max_v / min_v) if min_v > 0.0 else None

    return PVLoopResult(
        run_id=run.run_id,
        cycle_idx=selected_cycle,
        theta_wrapped_deg=th_wrap,
        theta_unwrapped_deg=th_unw,
        time_s=t_sel,
        volume_si=v_sel,
        pressure_si=p_sel,
        closed=closed,
        work_j=work_j,
        indicated_power_w=indicated_power_w,
        avg_power_w=avg_power_w,
        mean_pressure_pa=mean_p,
        min_pressure_pa=min_p,
        max_pressure_pa=max_p,
        pressure_ratio=p_ratio,
        min_volume_m3=min_v,
        max_volume_m3=max_v,
        volume_ratio=v_ratio,
        freq_hz=freq_hz,
        pressure_dimension=p_ch.dimension,
    )


def interpolate_pv_state(
    loop: PVLoopResult,
    x_val: float,
    x_mode: str,
) -> Optional[Tuple[float, float]]:
    """Interpolate `(volume_si, pressure_si)` on `loop` at `x_val` in `x_mode`."""
    if len(loop.volume_si) == 0:
        return None

    if x_mode in ("crank_angle", "cycle_fold"):
        x_arr = loop.theta_wrapped_deg
        order = np.argsort(x_arr, kind="mergesort")
        xs = x_arr[order]
        vs = loop.volume_si[order]
        ps = loop.pressure_si[order]
        xq = float(x_val) % 360.0
        if loop.closed:
            v_out = float(np.interp(xq, xs, vs, period=360.0))
            p_out = float(np.interp(xq, xs, ps, period=360.0))
            return v_out, p_out
        if xq < float(xs[0]) - 1e-9 or xq > float(xs[-1]) + 1e-9:
            return None
        return float(np.interp(xq, xs, vs)), float(np.interp(xq, xs, ps))

    if x_mode == "unwrapped_theta":
        x_arr = loop.theta_unwrapped_deg
    elif x_mode == "time":
        if loop.time_s is None:
            return None
        x_arr = loop.time_s
    else:
        return None

    order = np.argsort(x_arr, kind="mergesort")
    xs = x_arr[order]
    if x_val < float(xs[0]) - 1e-9 or x_val > float(xs[-1]) + 1e-9:
        return None
    clamped = min(max(float(x_val), float(xs[0])), float(xs[-1]))
    return (
        float(np.interp(clamped, xs, loop.volume_si[order])),
        float(np.interp(clamped, xs, loop.pressure_si[order])),
    )


def find_nearest_theta_on_pv(
    loop: PVLoopResult,
    v_query_si: float,
    p_query_si: float,
    x_mode: str = "crank_angle",
) -> Optional[float]:
    """Snap a `(V, P)` query point onto the nearest segment of `loop` in normalized space."""
    n = len(loop.volume_si)
    if n == 0:
        return None

    if x_mode in ("crank_angle", "cycle_fold"):
        x_coords = loop.theta_wrapped_deg
    elif x_mode == "unwrapped_theta":
        x_coords = loop.theta_unwrapped_deg
    elif x_mode == "time":
        if loop.time_s is None:
            return None
        x_coords = loop.time_s
    else:
        x_coords = loop.theta_wrapped_deg

    v_span = max(float(loop.max_volume_m3 - loop.min_volume_m3), 1e-30)
    p_span = max(float(loop.max_pressure_pa - loop.min_pressure_pa), 1e-30)

    vn = (loop.volume_si - loop.min_volume_m3) / v_span
    pn = (loop.pressure_si - loop.min_pressure_pa) / p_span
    vqn = (float(v_query_si) - loop.min_volume_m3) / v_span
    pqn = (float(p_query_si) - loop.min_pressure_pa) / p_span

    if n == 1:
        return float(x_coords[0])

    # Project query onto each consecutive segment for smooth sub-sample snapping
    best_dist2 = float("inf")
    best_x = float(x_coords[0])
    seg_count = n if loop.closed else n - 1
    for i in range(seg_count):
        j = (i + 1) % n
        dv = vn[j] - vn[i]
        dp = pn[j] - pn[i]
        len2 = dv * dv + dp * dp
        if len2 <= 1e-24:
            t_seg = 0.0
        else:
            t_seg = ((vqn - vn[i]) * dv + (pqn - pn[i]) * dp) / len2
            t_seg = min(max(t_seg, 0.0), 1.0)
        proj_v = vn[i] + t_seg * dv
        proj_p = pn[i] + t_seg * dp
        dist2 = (vqn - proj_v) ** 2 + (pqn - proj_p) ** 2
        if dist2 < best_dist2:
            best_dist2 = dist2
            xi = float(x_coords[i])
            xj = float(x_coords[j])
            if x_mode in ("crank_angle", "cycle_fold") and abs(xj - xi) > 180.0:
                # Shortest angular interpolation across 360 -> 0 wrap
                diff = ((xj - xi + 180.0) % 360.0) - 180.0
                best_x = (xi + t_seg * diff) % 360.0
            else:
                best_x = xi + t_seg * (xj - xi)

    return float(best_x)


# ---------------------------------------------------------------------------
# Steady-State Exhaust Stack Balance & Convergence Window
# ---------------------------------------------------------------------------


@dataclass
class WindowedStat:
    """Mean, standard deviation, sample count, and final value over an iteration window."""

    mean: float
    std: float
    count: int
    last: float


@dataclass
class SteadyBalanceResult:
    """Converged steady-state flow, heat transfer, and first-law enthalpy balance."""

    run_id: str
    case_name: str
    iter_min: int
    iter_max: int
    window_start: int
    window_end: int
    cp_used: float
    bc_heat_w: Dict[str, WindowedStat] = field(default_factory=dict)
    porous_heat_w: Dict[str, WindowedStat] = field(default_factory=dict)
    mdot_groups: Dict[str, WindowedStat] = field(default_factory=dict)
    t_groups: Dict[str, WindowedStat] = field(default_factory=dict)
    p_groups: Dict[str, WindowedStat] = field(default_factory=dict)
    mdot_imbalance: Optional[WindowedStat] = None
    p_drop_pa: Optional[WindowedStat] = None
    t_in_k: Optional[float] = None
    t_out_k: Optional[float] = None
    delta_t_k: Optional[float] = None
    mdot_in_kg_s: Optional[float] = None
    enthalpy_rate_w: Optional[float] = None
    q_wall_total_w: float = 0.0
    q_porous_total_w: float = 0.0
    q_total_w: float = 0.0
    energy_imbalance_w: Optional[float] = None
    energy_imbalance_pct: Optional[float] = None


def _channel_iterations(channel: ChannelSeries) -> np.ndarray:
    if channel.iteration is not None:
        return channel.iteration.astype(np.float64)
    if channel.time_s is not None:
        return channel.time_s
    return np.arange(len(channel.values_si), dtype=np.float64)


def compute_windowed_stat(
    channel: ChannelSeries,
    iter_start: float,
    iter_end: float,
) -> Optional[WindowedStat]:
    """Compute `mean`, `std`, `count`, and `last` for `channel` within `[iter_start, iter_end]`."""
    if len(channel.values_si) == 0:
        return None
    x_arr = _channel_iterations(channel)
    lo = min(float(iter_start), float(iter_end))
    hi = max(float(iter_start), float(iter_end))
    mask = (x_arr >= lo - 1e-9) & (x_arr <= hi + 1e-9) & np.isfinite(channel.values_si)
    vals = channel.values_si[mask]
    if len(vals) == 0:
        finite = channel.values_si[np.isfinite(channel.values_si)]
        if len(finite) == 0:
            return None
        vals = finite[-1:]
    return WindowedStat(
        mean=float(np.mean(vals)),
        std=float(np.std(vals)),
        count=int(len(vals)),
        last=float(vals[-1]),
    )


def steady_iteration_bounds(run: TelemetryRun) -> Tuple[int, int]:
    """Return global `(iter_min, iter_max)` across all channels in `run`."""
    mins: List[float] = []
    maxs: List[float] = []
    for ch in run.channels.values():
        if len(ch.values_si) == 0:
            continue
        x_arr = _channel_iterations(ch)
        finite = x_arr[np.isfinite(x_arr)]
        if len(finite) > 0:
            mins.append(float(np.min(finite)))
            maxs.append(float(np.max(finite)))
    if not mins:
        return 0, 0
    return int(round(min(mins))), int(round(max(maxs)))


def compute_steady_balance(
    run: TelemetryRun,
    iter_start: Optional[float] = None,
    iter_end: Optional[float] = None,
    default_window_n: int = 50,
    cp_override: Optional[float] = None,
) -> SteadyBalanceResult:
    """Compute steady-state heat, flow, pressure drop, and first-law enthalpy balance."""
    iter_min, iter_max = steady_iteration_bounds(run)
    win_end = float(iter_end) if iter_end is not None else float(iter_max)
    win_start = (
        float(iter_start)
        if iter_start is not None
        else float(max(iter_min, iter_max - max(1, int(default_window_n))))
    )
    if win_start > win_end:
        win_start, win_end = win_end, win_start

    cp_used = resolve_gas_cp(run, cp_override=cp_override)

    bc_heat_w: Dict[str, WindowedStat] = {}
    for ch_name, ch in sorted(run.channels.items()):
        if ch_name.startswith("heat/"):
            grp = ch_name.split("/", 1)[1]
            st = compute_windowed_stat(ch, win_start, win_end)
            if st is not None:
                bc_heat_w[grp] = st

    if not bc_heat_w:
        for ch_name, ch in sorted(run.channels.items()):
            if ch_name.startswith("wallHeatFlux/"):
                patch = ch_name.split("/", 1)[1]
                st = compute_windowed_stat(ch, win_start, win_end)
                if st is not None:
                    bc_heat_w[patch] = st

    porous_heat_w: Dict[str, WindowedStat] = {}
    por_candidates = [
        (ch_name, ch)
        for ch_name, ch in sorted(run.channels.items())
        if ch_name.startswith(("HEAT_POR-", "porHeat")) and ch.dimension == "power"
    ]
    prefix_counts: Dict[str, int] = {}
    for ch_name, _ch in por_candidates:
        prefix = ch_name.split("/", 1)[0]
        prefix_counts[prefix] = prefix_counts.get(prefix, 0) + 1
    for ch_name, ch in por_candidates:
        prefix = ch_name.split("/", 1)[0]
        zone_key = prefix if prefix_counts.get(prefix, 0) == 1 else ch_name
        st = compute_windowed_stat(ch, win_start, win_end)
        if st is not None:
            porous_heat_w[zone_key] = st

    mdot_groups: Dict[str, WindowedStat] = {}
    t_groups: Dict[str, WindowedStat] = {}
    p_groups: Dict[str, WindowedStat] = {}
    mdot_imbalance: Optional[WindowedStat] = None
    p_drop_pa: Optional[WindowedStat] = None

    for ch_name, ch in sorted(run.channels.items()):
        if not ch_name.startswith("flow/"):
            continue
        leaf = ch_name.split("/", 1)[1]
        if leaf in ("MDOT_IMBALANCE", "VOLUME_FLOW_IMBALANCE"):
            mdot_imbalance = compute_windowed_stat(ch, win_start, win_end)
        elif leaf == "P_DROP":
            p_drop_pa = compute_windowed_stat(ch, win_start, win_end)
        elif leaf.startswith("MDOT_"):
            grp = leaf[len("MDOT_") :]
            st = compute_windowed_stat(ch, win_start, win_end)
            if st is not None:
                mdot_groups[grp] = st
        elif leaf.startswith("T_"):
            grp = leaf[len("T_") :]
            st = compute_windowed_stat(ch, win_start, win_end)
            if st is not None:
                t_groups[grp] = st
        elif leaf.startswith("P_"):
            grp = leaf[len("P_") :]
            st = compute_windowed_stat(ch, win_start, win_end)
            if st is not None:
                p_groups[grp] = st

    # Determine inlet vs outlet groups using BC_GROUP_KINDS metadata or MDOT sign (+ into domain)
    inlet_mdot_sum = 0.0
    inlet_t_weighted = 0.0
    outlet_mdot_sum = 0.0
    outlet_t_weighted = 0.0

    for grp, m_stat in mdot_groups.items():
        kind_raw = run.metadata.get(f"BC_GROUP_KINDS.{grp}", "").strip().lower()
        is_inlet = kind_raw.startswith("inlet") or (not kind_raw.startswith("outlet") and m_stat.mean >= 0.0)
        t_stat = t_groups.get(grp)
        if is_inlet:
            w = abs(m_stat.mean)
            inlet_mdot_sum += w
            if t_stat is not None:
                inlet_t_weighted += w * t_stat.mean
        else:
            w = abs(m_stat.mean)
            outlet_mdot_sum += w
            if t_stat is not None:
                outlet_t_weighted += w * t_stat.mean

    t_in_k = (inlet_t_weighted / inlet_mdot_sum) if inlet_mdot_sum > 0.0 and inlet_t_weighted > 0.0 else None
    t_out_k = (outlet_t_weighted / outlet_mdot_sum) if outlet_mdot_sum > 0.0 and outlet_t_weighted > 0.0 else None
    delta_t_k = (t_out_k - t_in_k) if (t_in_k is not None and t_out_k is not None) else None

    if inlet_mdot_sum > 0.0 and outlet_mdot_sum > 0.0:
        mdot_ref: Optional[float] = 0.5 * (inlet_mdot_sum + outlet_mdot_sum)
    elif inlet_mdot_sum > 0.0:
        mdot_ref = inlet_mdot_sum
    elif outlet_mdot_sum > 0.0:
        mdot_ref = outlet_mdot_sum
    else:
        mdot_ref = None

    enthalpy_rate_w = (
        mdot_ref * cp_used * delta_t_k
        if (mdot_ref is not None and delta_t_k is not None)
        else None
    )

    q_wall_total_w = float(sum(s.mean for s in bc_heat_w.values()))
    q_porous_total_w = float(sum(s.mean for s in porous_heat_w.values()))
    q_total_w = q_wall_total_w + q_porous_total_w

    energy_imbalance_w: Optional[float] = None
    energy_imbalance_pct: Optional[float] = None
    if enthalpy_rate_w is not None:
        energy_imbalance_w = enthalpy_rate_w - q_total_w
        denom = max(abs(enthalpy_rate_w), abs(q_total_w))
        if denom > 1e-12:
            energy_imbalance_pct = 100.0 * energy_imbalance_w / denom

    return SteadyBalanceResult(
        run_id=run.run_id,
        case_name=run.name,
        iter_min=iter_min,
        iter_max=iter_max,
        window_start=int(round(win_start)),
        window_end=int(round(win_end)),
        cp_used=cp_used,
        bc_heat_w=bc_heat_w,
        porous_heat_w=porous_heat_w,
        mdot_groups=mdot_groups,
        t_groups=t_groups,
        p_groups=p_groups,
        mdot_imbalance=mdot_imbalance,
        p_drop_pa=p_drop_pa,
        t_in_k=t_in_k,
        t_out_k=t_out_k,
        delta_t_k=delta_t_k,
        mdot_in_kg_s=inlet_mdot_sum if inlet_mdot_sum > 0.0 else None,
        enthalpy_rate_w=enthalpy_rate_w,
        q_wall_total_w=q_wall_total_w,
        q_porous_total_w=q_porous_total_w,
        q_total_w=q_total_w,
        energy_imbalance_w=energy_imbalance_w,
        energy_imbalance_pct=energy_imbalance_pct,
    )


# ---------------------------------------------------------------------------
# Setup Diff Engine
# ---------------------------------------------------------------------------


@dataclass
class SetupDiffRow:
    """Single `fullCaseSetupDict` metadata parameter compared across loaded runs."""

    key: str
    section: str
    param: str
    values: Dict[str, Optional[str]]
    differs: bool


def compute_setup_diff(
    runs: Sequence[TelemetryRun],
    *,
    only_diffs: bool = False,
) -> List[SetupDiffRow]:
    """Compare `fullCaseSetupDict` metadata across `runs`, flagging differences."""
    if not runs:
        return []

    all_keys = sorted({k for r in runs for k in r.metadata.keys()})
    rows: List[SetupDiffRow] = []
    for key in all_keys:
        if "." in key:
            section, param = key.split(".", 1)
        else:
            section, param = "", key
        vals: Dict[str, Optional[str]] = {r.run_id: r.metadata.get(key) for r in runs}
        distinct = set(vals.values())
        differs = len(distinct) > 1
        if only_diffs and not differs:
            continue
        rows.append(
            SetupDiffRow(
                key=key,
                section=section,
                param=param,
                values=vals,
                differs=differs,
            )
        )
    rows.sort(key=lambda r: (r.section, r.param))
    return rows


# ---------------------------------------------------------------------------
# numexpr-Backed On-Demand Math Channels
# ---------------------------------------------------------------------------


@dataclass
class MathChannelSpec:
    """Definition of a user-defined derived math channel.

    `run_ids` limits the channel to specific cases (None = every case).
    `case_values` holds scalar variables in SI as `{variable: {run_id: value}}`,
    e.g. a heat transfer area that differs between cases.
    """

    name: str
    expression: str
    variables: Dict[str, str]
    dimension: str = "auto"
    display_unit: str = ""
    run_ids: Optional[List[str]] = None
    case_values: Dict[str, Dict[str, float]] = field(default_factory=dict)

    @property
    def channel_name(self) -> str:
        """Name of the channel this spec creates on a run."""
        return self.name if self.name.startswith("math/") else f"math/{self.name}"

    def to_dict(self) -> Dict[str, Any]:
        """Serialize to a JSON-compatible dictionary."""
        return {
            "name": self.name,
            "expression": self.expression,
            "variables": dict(self.variables),
            "dimension": self.dimension,
            "display_unit": self.display_unit,
            "run_ids": list(self.run_ids) if self.run_ids is not None else None,
            "case_values": {var: dict(vals) for var, vals in self.case_values.items()},
        }

    @classmethod
    def from_dict(cls, data: Dict[str, Any]) -> "MathChannelSpec":
        """Deserialize from a dictionary."""
        run_ids = data.get("run_ids")
        return cls(
            name=str(data["name"]),
            expression=str(data["expression"]),
            variables={str(k): str(v) for k, v in data.get("variables", {}).items()},
            dimension=str(data.get("dimension", "auto")),
            display_unit=str(data.get("display_unit", "")),
            run_ids=[str(r) for r in run_ids] if run_ids is not None else None,
            case_values={
                str(var): {str(r): float(v) for r, v in vals.items()}
                for var, vals in (data.get("case_values") or {}).items()
            },
        )


def merge_math_channel(
    specs: Sequence[MathChannelSpec],
    spec: MathChannelSpec,
    replaces: Optional[MathChannelSpec] = None,
) -> List[MathChannelSpec]:
    """Return `specs` with `spec` added, or put in place of `replaces` when editing.

    A spec limited to some cases takes those cases over from other specs of the same
    name and leaves the rest alone. A new all-case spec replaces every spec of that name.
    """
    merged: List[MathChannelSpec] = []
    insert_at: Optional[int] = None
    for old in specs:
        if old is replaces:
            insert_at = len(merged)
            continue
        if old.channel_name == spec.channel_name:
            if spec.run_ids is None:
                if replaces is None or old.run_ids is None:
                    if insert_at is None:
                        insert_at = len(merged)
                    continue
            elif old.run_ids is not None:
                remaining = [r for r in old.run_ids if r not in spec.run_ids]
                if not remaining:
                    if insert_at is None:
                        insert_at = len(merged)
                    continue
                old = replace(old, run_ids=remaining)
        merged.append(old)
    # Keep the original position so channels built on this one still evaluate after it
    merged.insert(len(merged) if insert_at is None else insert_at, spec)
    return merged


def math_channels_for_run(
    specs: Sequence[MathChannelSpec],
    run_id: str,
) -> List[MathChannelSpec]:
    """Return the specs to evaluate on `run_id`, one per channel name, in order.

    A spec that lists the case explicitly wins over an all-case spec of the same name.
    """
    chosen: Dict[str, Optional[MathChannelSpec]] = {}
    for spec in specs:
        current = chosen.setdefault(spec.channel_name, None)
        if spec.run_ids is None:
            if current is None:
                chosen[spec.channel_name] = spec
        elif run_id in spec.run_ids:
            chosen[spec.channel_name] = spec
    return [spec for spec in chosen.values() if spec is not None]


def sanitize_identifier(channel_name: str) -> str:
    """Convert a raw channel path into a valid Python/numexpr identifier."""
    ident = re.sub(r"[^A-Za-z0-9_]", "_", channel_name.strip())
    ident = re.sub(r"_+", "_", ident).strip("_")
    if not ident or ident[0].isdigit():
        ident = f"ch_{ident}"
    return ident


def extract_expression_variables(expression: str) -> List[str]:
    """Parse `expression` safely via `ast` and return referenced variable names."""
    expr = expression.strip()
    if not expr:
        raise ValueError("Expression cannot be empty")
    try:
        tree = ast.parse(expr, mode="eval")
    except SyntaxError as exc:
        raise ValueError(f"Invalid syntax: {exc.msg}") from exc

    variables: List[str] = []
    seen = set()

    for node in ast.walk(tree):
        if not isinstance(node, _ALLOWED_AST_NODES):
            raise ValueError(f"Unsupported expression construct: {type(node).__name__}")
        if isinstance(node, ast.Call):
            if not isinstance(node.func, ast.Name) or node.func.id not in _ALLOWED_MATH_FUNCS:
                func_name = getattr(node.func, "id", type(node.func).__name__)
                raise ValueError(f"Unsupported function call: {func_name!r}")
            if node.keywords:
                raise ValueError("Keyword arguments are not supported in math expressions")

    for node in ast.walk(tree):
        if isinstance(node, ast.Name):
            ident = node.id
            if ident in _ALLOWED_MATH_FUNCS or ident in _MATH_CONSTANTS:
                continue
            if ident not in seen:
                seen.add(ident)
                variables.append(ident)
    return variables


def infer_math_dimension(
    spec: MathChannelSpec,
    resolved_channels: Dict[str, ChannelSeries],
) -> Tuple[str, str]:
    """Infer `(dimension, display_unit)` for a math channel."""
    if spec.dimension and spec.dimension != "auto":
        dim = spec.dimension
        default_u = SI_BASE_UNITS.get(dim, "-")
        disp_u = spec.display_unit or default_u
        get_unit_def(disp_u, dimension=dim)
        return dim, disp_u

    dims = {ch.dimension for ch in resolved_channels.values()}
    if len(dims) == 1:
        only_dim = next(iter(dims))
        try:
            tree = ast.parse(spec.expression.strip(), mode="eval")
            ops = {type(n.op) for n in ast.walk(tree) if isinstance(n, ast.BinOp)}
            if ops and ops.issubset({ast.Add, ast.Sub}):
                if only_dim == "temperature" and ast.Sub in ops:
                    disp_u = spec.display_unit or "K"
                else:
                    disp_u = spec.display_unit or next(iter(resolved_channels.values())).display_unit
                return only_dim, disp_u
        except SyntaxError:
            pass

    return "dimensionless", (spec.display_unit or "-")


def _align_channel_to_reference(ref_ch: ChannelSeries, other_ch: ChannelSeries) -> np.ndarray:
    """Align `other_ch.values_si` onto `ref_ch`'s primary X-axis."""
    if len(other_ch.values_si) == len(ref_ch.values_si):
        if ref_ch.time_s is not None and other_ch.time_s is not None and np.allclose(ref_ch.time_s, other_ch.time_s):
            return other_ch.values_si
        if ref_ch.iteration is not None and other_ch.iteration is not None and np.array_equal(ref_ch.iteration, other_ch.iteration):
            return other_ch.values_si
        if ref_ch.theta_deg is not None and other_ch.theta_deg is not None and np.allclose(ref_ch.theta_deg, other_ch.theta_deg):
            return other_ch.values_si

    if ref_ch.time_s is not None and other_ch.time_s is not None and len(other_ch.time_s) >= 2:
        order = np.argsort(other_ch.time_s, kind="mergesort")
        return np.interp(ref_ch.time_s, other_ch.time_s[order], other_ch.values_si[order])

    if ref_ch.iteration is not None and other_ch.iteration is not None and len(other_ch.iteration) >= 2:
        rx = ref_ch.iteration.astype(np.float64)
        ox = other_ch.iteration.astype(np.float64)
        order = np.argsort(ox, kind="mergesort")
        return np.interp(rx, ox[order], other_ch.values_si[order])

    if ref_ch.theta_deg is not None and other_ch.theta_deg is not None and len(other_ch.theta_deg) >= 2:
        order = np.argsort(other_ch.theta_deg, kind="mergesort")
        return np.interp(ref_ch.theta_deg, other_ch.theta_deg[order], other_ch.values_si[order])

    if len(other_ch.values_si) == len(ref_ch.values_si):
        return other_ch.values_si

    raise ValueError(
        f"Cannot align channel {other_ch.name!r} (len={len(other_ch.values_si)}) "
        f"to reference {ref_ch.name!r} (len={len(ref_ch.values_si)})"
    )


def evaluate_math_channel(run: TelemetryRun, spec: MathChannelSpec) -> ChannelSeries:
    """Evaluate `spec` on `run` using `numexpr` over internal SI arrays."""
    referenced = extract_expression_variables(spec.expression)
    if not referenced:
        raise ValueError("Expression must reference at least one channel variable")

    resolved: Dict[str, ChannelSeries] = {}
    scalars: Dict[str, float] = {}
    for var_name in referenced:
        if var_name in spec.case_values:
            value = spec.case_values[var_name].get(run.run_id)
            if value is None:
                raise ValueError(f"No value for {var_name!r} in case {run.name!r}")
            scalars[var_name] = float(value)
            continue
        ch_key = spec.variables.get(var_name)
        if not ch_key:
            raise ValueError(f"Variable {var_name!r} is not bound to a channel")
        if ch_key == spec.channel_name:
            raise ValueError(f"Channel {ch_key!r} cannot reference itself")
        ch = run.get_channel(ch_key)
        if ch is None:
            raise KeyError(f"Channel {ch_key!r} not found in run {run.name!r}")
        resolved[var_name] = ch

    if not resolved:
        raise ValueError("Expression must reference at least one channel variable")

    ref_ch = next(iter(resolved.values()))
    local_dict: Dict[str, Any] = dict(scalars)
    for var_name, ch in resolved.items():
        local_dict[var_name] = (
            ch.values_si if ch is ref_ch else _align_channel_to_reference(ref_ch, ch)
        )
    for const_name, const_val in _MATH_CONSTANTS.items():
        if const_name not in local_dict and const_name in spec.expression:
            local_dict[const_name] = const_val

    try:
        result = ne.evaluate(spec.expression, local_dict=local_dict)
    except Exception as exc:
        raise ValueError(f"Math evaluation failed: {exc}") from exc

    arr = np.asarray(result, dtype=np.float64)
    if arr.ndim == 0:
        arr = np.full(len(ref_ch.values_si), float(arr), dtype=np.float64)
    else:
        arr = arr.reshape(-1)

    dim, disp_u = infer_math_dimension(spec, resolved)
    src_u = SI_BASE_UNITS.get(dim, "-")

    ch_name = spec.channel_name
    return ChannelSeries(
        name=ch_name,
        canonical_key=ch_name,
        dimension=dim,
        source_unit=src_u,
        display_unit=disp_u,
        time_s=ref_ch.time_s.copy() if ref_ch.time_s is not None else None,
        theta_deg=ref_ch.theta_deg.copy() if ref_ch.theta_deg is not None else None,
        cycle_idx=ref_ch.cycle_idx.copy() if ref_ch.cycle_idx is not None else None,
        iteration=ref_ch.iteration.copy() if ref_ch.iteration is not None else None,
        values_si=arr,
        unit_verified=True,
        source_file=f"math:{spec.expression}",
        group="math",
    )
