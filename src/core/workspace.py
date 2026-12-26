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

"""Pure-Python workspace state, X-axis extraction, and cursor math helpers.

Strictly free of Qt imports so domain/math logic stays decoupled from the UI.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
import json
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple, Union

import numpy as np

from .models import ChannelSeries, RunEvent, RunTransform, TelemetryRun
from .thermo_math import MathChannelSpec, resolve_cycle_frequency

VALID_X_MODES: Tuple[str, ...] = (
    "crank_angle",
    "unwrapped_theta",
    "time",
    "iteration",
    "cycle_fold",
)

X_MODE_LABELS: Dict[str, str] = {
    "crank_angle": "Crank Angle (0°–360°)",
    "unwrapped_theta": "Unwrapped θ (deg)",
    "time": "Time (s)",
    "iteration": "Iteration",
    "cycle_fold": "Cycle-Over-Cycle (0°–360°)",
}


@dataclass
class AnnotationItem:
    """Pinned X-axis text annotation stored in workspace coordinates."""

    x_value: float
    x_mode: str
    text: str
    pane_index: Optional[int] = None

    def to_dict(self) -> Dict[str, Any]:
        """Serialize to a JSON-compatible dictionary."""
        return {
            "x_value": float(self.x_value),
            "x_mode": self.x_mode,
            "text": self.text,
            "pane_index": self.pane_index,
        }

    @classmethod
    def from_dict(cls, data: Dict[str, Any]) -> "AnnotationItem":
        """Deserialize from a dictionary."""
        pane_idx = data.get("pane_index")
        return cls(
            x_value=float(data["x_value"]),
            x_mode=str(data.get("x_mode", "crank_angle")),
            text=str(data.get("text", "")),
            pane_index=int(pane_idx) if pane_idx is not None else None,
        )


@dataclass
class PlotPaneConfig:
    """Configuration for a single stacked plot pane."""

    title: str = ""
    channels: List[str] = field(default_factory=list)
    display_units: Dict[str, str] = field(default_factory=dict)
    channel_colors: Dict[str, str] = field(default_factory=dict)
    y_auto: bool = True
    y_range: Optional[Tuple[float, float]] = None
    y_log: bool = False

    def to_dict(self) -> Dict[str, Any]:
        """Serialize to a JSON-compatible dictionary."""
        return {
            "title": self.title,
            "channels": list(self.channels),
            "display_units": dict(self.display_units),
            "channel_colors": dict(self.channel_colors),
            "y_auto": bool(self.y_auto),
            "y_range": list(self.y_range) if self.y_range is not None else None,
            "y_log": bool(self.y_log),
        }

    @classmethod
    def from_dict(cls, data: Dict[str, Any]) -> "PlotPaneConfig":
        """Deserialize from a dictionary."""
        raw_range = data.get("y_range")
        y_range: Optional[Tuple[float, float]] = None
        if isinstance(raw_range, (list, tuple)) and len(raw_range) == 2:
            y_range = (float(raw_range[0]), float(raw_range[1]))
        return cls(
            title=str(data.get("title", "")),
            channels=[str(c) for c in data.get("channels", [])],
            display_units={str(k): str(v) for k, v in data.get("display_units", {}).items()},
            channel_colors={str(k): str(v) for k, v in data.get("channel_colors", {}).items()},
            y_auto=bool(data.get("y_auto", True)),
            y_range=y_range,
            y_log=bool(data.get("y_log", False)),
        )


@dataclass
class WorksheetConfig:
    """Configuration for a single worksheet tab."""

    name: str = "Worksheet 1"
    x_mode: str = "crank_angle"
    panes: List[PlotPaneConfig] = field(default_factory=list)
    annotations: List[AnnotationItem] = field(default_factory=list)
    cursor_a_x: Optional[float] = None
    cursor_b_x: Optional[float] = None
    cycle_filter: Optional[int] = None
    run_mode: Optional[str] = None
    convergence_window: Optional[Tuple[float, float]] = None
    view_type: str = "plots"

    def __post_init__(self) -> None:
        if self.x_mode not in VALID_X_MODES:
            raise ValueError(f"Invalid x_mode {self.x_mode!r}; expected one of {VALID_X_MODES}")

    def to_dict(self) -> Dict[str, Any]:
        """Serialize to a JSON-compatible dictionary."""
        return {
            "name": self.name,
            "x_mode": self.x_mode,
            "panes": [p.to_dict() for p in self.panes],
            "annotations": [a.to_dict() for a in self.annotations],
            "cursor_a_x": float(self.cursor_a_x) if self.cursor_a_x is not None else None,
            "cursor_b_x": float(self.cursor_b_x) if self.cursor_b_x is not None else None,
            "cycle_filter": int(self.cycle_filter) if self.cycle_filter is not None else None,
            "run_mode": self.run_mode,
            "convergence_window": (
                [float(self.convergence_window[0]), float(self.convergence_window[1])]
                if self.convergence_window is not None
                else None
            ),
            "view_type": self.view_type,
        }

    @classmethod
    def from_dict(cls, data: Dict[str, Any]) -> "WorksheetConfig":
        """Deserialize from a dictionary."""
        x_mode = str(data.get("x_mode", "crank_angle"))
        if x_mode not in VALID_X_MODES:
            x_mode = "crank_angle"
        cursor_a = data.get("cursor_a_x")
        cursor_b = data.get("cursor_b_x")
        cycle_filter = data.get("cycle_filter")
        raw_cw = data.get("convergence_window")
        conv_win: Optional[Tuple[float, float]] = None
        if isinstance(raw_cw, (list, tuple)) and len(raw_cw) == 2:
            conv_win = (float(raw_cw[0]), float(raw_cw[1]))
        run_mode = data.get("run_mode")
        return cls(
            name=str(data.get("name", "Worksheet 1")),
            x_mode=x_mode,
            panes=[PlotPaneConfig.from_dict(p) for p in data.get("panes", [])],
            annotations=[AnnotationItem.from_dict(a) for a in data.get("annotations", [])],
            cursor_a_x=float(cursor_a) if cursor_a is not None else None,
            cursor_b_x=float(cursor_b) if cursor_b is not None else None,
            cycle_filter=int(cycle_filter) if cycle_filter is not None else None,
            run_mode=str(run_mode) if run_mode is not None else None,
            convergence_window=conv_win,
            view_type=str(data.get("view_type", "plots")),
        )


@dataclass
class CaseConfig:
    """Loaded case entry and its per-case UI/unit overrides."""

    run_id: str
    name: str
    source_path: str
    color: str
    visible: bool = True
    source_unit_overrides: Dict[str, str] = field(default_factory=dict)
    display_unit_overrides: Dict[str, str] = field(default_factory=dict)
    motion_file_override: Optional[str] = None
    line_style: Optional[str] = None
    marker: Optional[str] = None
    csv_import_config: Optional[Dict[str, Any]] = None
    transform: Optional[Dict[str, Any]] = None

    def to_dict(self) -> Dict[str, Any]:
        """Serialize to a JSON-compatible dictionary."""
        return asdict(self)

    @classmethod
    def from_dict(cls, data: Dict[str, Any]) -> "CaseConfig":
        """Deserialize from a dictionary."""
        raw_csv_cfg = data.get("csv_import_config")
        raw_transform = data.get("transform")
        return cls(
            run_id=str(data["run_id"]),
            name=str(data.get("name", data["run_id"])),
            source_path=str(data.get("source_path", "")),
            color=str(data.get("color", "#00E5FF")),
            visible=bool(data.get("visible", True)),
            source_unit_overrides={
                str(k): str(v) for k, v in data.get("source_unit_overrides", {}).items()
            },
            display_unit_overrides={
                str(k): str(v) for k, v in data.get("display_unit_overrides", {}).items()
            },
            motion_file_override=data.get("motion_file_override"),
            line_style=data.get("line_style"),
            marker=data.get("marker"),
            csv_import_config=dict(raw_csv_cfg) if isinstance(raw_csv_cfg, dict) else None,
            transform=dict(raw_transform) if isinstance(raw_transform, dict) else None,
        )


def _default_overlay_visibility() -> Dict[str, bool]:
    return {
        "courant_exceeded": False,
        "p_max_iter": False,
        "remesh_mass_fix": False,
    }


@dataclass
class WorkspaceState:
    """Complete serializable workspace state."""

    version: int = 1
    unit_preset: str = "SI Base"
    baseline_run_id: Optional[str] = None
    active_worksheet_index: int = 0
    cases: List[CaseConfig] = field(default_factory=list)
    worksheets: List[WorksheetConfig] = field(default_factory=list)
    math_channels: List[MathChannelSpec] = field(default_factory=list)
    overlay_visibility: Dict[str, bool] = field(default_factory=_default_overlay_visibility)

    def to_dict(self) -> Dict[str, Any]:
        """Serialize workspace to a JSON-compatible dictionary."""
        return {
            "version": int(self.version),
            "unit_preset": self.unit_preset,
            "baseline_run_id": self.baseline_run_id,
            "active_worksheet_index": int(self.active_worksheet_index),
            "cases": [c.to_dict() for c in self.cases],
            "worksheets": [w.to_dict() for w in self.worksheets],
            "math_channels": [m.to_dict() for m in self.math_channels],
            "overlay_visibility": {str(k): bool(v) for k, v in self.overlay_visibility.items()},
        }

    @classmethod
    def from_dict(cls, data: Dict[str, Any]) -> "WorkspaceState":
        """Deserialize workspace from a dictionary."""
        worksheets = [WorksheetConfig.from_dict(w) for w in data.get("worksheets", [])]
        if not worksheets:
            worksheets = [WorksheetConfig(name="Worksheet 1", panes=[PlotPaneConfig(), PlotPaneConfig(), PlotPaneConfig()])]
        active_idx = int(data.get("active_worksheet_index", 0))
        active_idx = max(0, min(active_idx, len(worksheets) - 1))
        overlays = _default_overlay_visibility()
        raw_ov = data.get("overlay_visibility")
        if isinstance(raw_ov, dict):
            for k, v in raw_ov.items():
                overlays[str(k)] = bool(v)
        return cls(
            version=int(data.get("version", 1)),
            unit_preset=str(data.get("unit_preset", "SI Base")),
            baseline_run_id=data.get("baseline_run_id"),
            active_worksheet_index=active_idx,
            cases=[CaseConfig.from_dict(c) for c in data.get("cases", [])],
            worksheets=worksheets,
            math_channels=[MathChannelSpec.from_dict(m) for m in data.get("math_channels", [])],
            overlay_visibility=overlays,
        )

    def save_json(self, path: Union[str, Path]) -> None:
        """Write workspace JSON to `path`."""
        target = Path(path)
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(json.dumps(self.to_dict(), indent=2), encoding="utf-8")

    @classmethod
    def load_json(cls, path: Union[str, Path]) -> "WorkspaceState":
        """Read workspace JSON from `path`."""
        data = json.loads(Path(path).read_text(encoding="utf-8"))
        if not isinstance(data, dict):
            raise ValueError("Workspace JSON must be an object")
        return cls.from_dict(data)

    @classmethod
    def default_workspace(cls) -> "WorkspaceState":
        """Return a fresh workspace with 1 worksheet and 3 empty stacked panes."""
        return cls(
            worksheets=[
                WorksheetConfig(
                    name="Worksheet 1",
                    panes=[PlotPaneConfig(), PlotPaneConfig(), PlotPaneConfig()],
                )
            ]
        )


def _split_wrap_segments(
    theta_wrapped: np.ndarray,
    y_vals: np.ndarray,
) -> List[Tuple[int, np.ndarray, np.ndarray]]:
    """Split wrapped `[0, 360)` theta array at wrap-around drops (`diff < -180`)."""
    if len(theta_wrapped) == 0:
        return []
    drops = np.where(np.diff(theta_wrapped) < -180.0)[0] + 1
    bounds = [0] + drops.tolist() + [len(theta_wrapped)]
    segments: List[Tuple[int, np.ndarray, np.ndarray]] = []
    for idx in range(len(bounds) - 1):
        start, end = bounds[idx], bounds[idx + 1]
        if end > start:
            segments.append((idx, theta_wrapped[start:end], y_vals[start:end]))
    return segments


def _sort_xy(x_arr: np.ndarray, y_arr: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Return `(x, y)` sorted by ascending `x` if not already monotonic."""
    if len(x_arr) <= 1 or np.all(np.diff(x_arr) >= 0.0):
        return x_arr, y_arr
    order = np.argsort(x_arr, kind="mergesort")
    return x_arr[order], y_arr[order]


def extract_xy_segments(
    channel: ChannelSeries,
    x_mode: str,
    transform: Optional[RunTransform] = None,
    cycle_filter: Optional[int] = None,
    display_unit: Optional[str] = None,
) -> List[Tuple[str, np.ndarray, np.ndarray]]:
    """Extract `(segment_label, x_array, y_display_array)` tuples for `x_mode`."""
    if x_mode not in VALID_X_MODES:
        raise ValueError(f"Unsupported x_mode {x_mode!r}; expected one of {VALID_X_MODES}")

    n = len(channel.values_si)
    if n == 0:
        return []

    y_vals = channel.values_display(unit=display_unit, transform=transform)
    invert_x = bool(transform is not None and transform.invert_x)

    if x_mode == "time":
        x_arr = channel.time_s if channel.time_s is not None else np.arange(n, dtype=np.float64)
        if invert_x and transform is not None:
            x_arr, y_vals = _sort_xy(transform.apply_x(x_arr), y_vals)
        return [("", x_arr, y_vals)]

    if x_mode == "iteration":
        if channel.iteration is not None:
            x_arr = channel.iteration.astype(np.float64)
        else:
            x_arr = np.arange(n, dtype=np.float64)
        if invert_x and transform is not None:
            x_arr, y_vals = _sort_xy(transform.apply_x(x_arr), y_vals)
        return [("", x_arr, y_vals)]

    if channel.theta_deg is None:
        return []

    if x_mode == "unwrapped_theta":
        x_arr = transform.apply_theta(channel.theta_deg) if transform is not None else channel.theta_deg
        if invert_x:
            x_arr, y_vals = _sort_xy(x_arr, y_vals)
        return [("", x_arr, y_vals)]

    theta_wrapped = channel.theta_wrapped_deg(transform=transform)
    if theta_wrapped is None or len(theta_wrapped) == 0:
        return []

    cycle_idx = channel.cycle_idx
    if invert_x:
        # Mirroring theta reverses sample order; reverse arrays so theta_wrapped increases monotonically
        theta_wrapped = theta_wrapped[::-1]
        y_vals = y_vals[::-1]
        if cycle_idx is not None:
            cycle_idx = cycle_idx[::-1]

    if x_mode == "crank_angle":
        if cycle_idx is not None:
            target_cycle = int(cycle_filter) if cycle_filter is not None else int(np.max(cycle_idx))
            mask = cycle_idx == target_cycle
            if not np.any(mask):
                target_cycle = int(np.max(cycle_idx))
                mask = cycle_idx == target_cycle
            x_seg, y_seg = _sort_xy(theta_wrapped[mask], y_vals[mask])
            return [(f"Cycle {target_cycle}", x_seg, y_seg)]
        segs = _split_wrap_segments(theta_wrapped, y_vals)
        if not segs:
            return []
        seg_idx, x_seg, y_seg = segs[-1]
        x_seg, y_seg = _sort_xy(x_seg, y_seg)
        return [(f"Cycle {seg_idx}", x_seg, y_seg)]

    # x_mode == "cycle_fold"
    if cycle_idx is not None:
        unique_cycles = np.unique(cycle_idx)
        out: List[Tuple[str, np.ndarray, np.ndarray]] = []
        for cyc in unique_cycles:
            mask = cycle_idx == cyc
            x_seg, y_seg = _sort_xy(theta_wrapped[mask], y_vals[mask])
            out.append((f"Cycle {int(cyc)}", x_seg, y_seg))
        return out

    segs = _split_wrap_segments(theta_wrapped, y_vals)
    out = []
    for seg_idx, x_seg, y_seg in segs:
        xs, ys = _sort_xy(x_seg, y_seg)
        out.append((f"Cycle {seg_idx}", xs, ys))
    return out


def interpolate_at_x(
    x_arr: np.ndarray,
    y_arr: np.ndarray,
    x_target: float,
) -> Optional[float]:
    """Linearly interpolate `y_arr` at `x_target`, returning None if out of bounds."""
    if len(x_arr) == 0 or len(y_arr) == 0:
        return None
    xs, ys = _sort_xy(np.asarray(x_arr, dtype=np.float64), np.asarray(y_arr, dtype=np.float64))
    x_min = float(xs[0])
    x_max = float(xs[-1])
    tol = 1e-9
    if x_target < x_min - tol or x_target > x_max + tol:
        return None
    clamped = min(max(float(x_target), x_min), x_max)
    val = float(np.interp(clamped, xs, ys))
    if np.isnan(val):
        return None
    return val


def compute_cursor_stats(
    x_arr: np.ndarray,
    y_arr: np.ndarray,
    cursor_a_x: Optional[float],
    cursor_b_x: Optional[float],
) -> Dict[str, Optional[float]]:
    """Compute Cursor A, Ref B, Delta (A - B), Min, Max, and Mean statistics."""
    x_np = np.asarray(x_arr, dtype=np.float64)
    y_np = np.asarray(y_arr, dtype=np.float64)
    if len(x_np) == 0 or len(y_np) == 0:
        return {
            "cursor_a": None,
            "ref_b": None,
            "delta": None,
            "min": None,
            "max": None,
            "mean": None,
        }

    val_a = interpolate_at_x(x_np, y_np, cursor_a_x) if cursor_a_x is not None else None
    val_b = interpolate_at_x(x_np, y_np, cursor_b_x) if cursor_b_x is not None else None
    delta = (val_a - val_b) if (val_a is not None and val_b is not None) else None

    region_y = y_np
    if cursor_a_x is not None and cursor_b_x is not None:
        lo = min(cursor_a_x, cursor_b_x)
        hi = max(cursor_a_x, cursor_b_x)
        mask = (x_np >= lo) & (x_np <= hi)
        if np.any(mask):
            region_y = y_np[mask]

    finite = region_y[np.isfinite(region_y)]
    if len(finite) == 0:
        min_val = max_val = mean_val = None
    else:
        min_val = float(np.min(finite))
        max_val = float(np.max(finite))
        mean_val = float(np.mean(finite))

    return {
        "cursor_a": val_a,
        "ref_b": val_b,
        "delta": delta,
        "min": min_val,
        "max": max_val,
        "mean": mean_val,
    }


def find_next_sample_x(
    x_arr: np.ndarray,
    current_x: float,
    direction: int,
) -> Optional[float]:
    """Return nearest unique sample strictly before (`direction < 0`) or after (`> 0`) `current_x`."""
    x_np = np.asarray(x_arr, dtype=np.float64)
    if len(x_np) == 0:
        return None
    unique_x = np.unique(x_np[np.isfinite(x_np)])
    if len(unique_x) == 0:
        return None

    eps = 1e-12
    if direction < 0:
        smaller = unique_x[unique_x < current_x - eps]
        if len(smaller) > 0:
            return float(smaller[-1])
        return float(unique_x[0])
    if direction > 0:
        larger = unique_x[unique_x > current_x + eps]
        if len(larger) > 0:
            return float(larger[0])
        return float(unique_x[-1])
    idx = int(np.argmin(np.abs(unique_x - current_x)))
    return float(unique_x[idx])


def map_time_to_theta(run: TelemetryRun, time_s: float) -> Optional[float]:
    """Interpolate unwrapped crank angle (deg) for `time_s` using `crank/theta` or `FREQ`."""
    theta_ch = run.get_channel("crank/theta") or run.get_channel("crank.theta")
    if theta_ch is not None and theta_ch.time_s is not None and len(theta_ch.time_s) >= 2:
        order = np.argsort(theta_ch.time_s, kind="mergesort")
        theta_deg = (
            theta_ch.theta_deg
            if theta_ch.theta_deg is not None
            else theta_ch.values_display("deg")
        )
        return float(np.interp(time_s, theta_ch.time_s[order], theta_deg[order]))
    freq = resolve_cycle_frequency(run)
    if freq is not None and freq > 0.0:
        try:
            theta0 = float(run.metadata.get("SETUP_INFO.START_ANGLE", "0") or 0.0)
        except ValueError:
            theta0 = 0.0
        return theta0 + 360.0 * freq * time_s
    return None


_map_time_to_theta = map_time_to_theta


def event_x_span(
    event: RunEvent,
    run: TelemetryRun,
    x_mode: str,
    cycle_filter: Optional[int] = None,
) -> Optional[Tuple[float, float]]:
    """Map a `RunEvent` onto `(x_start, x_end)` coordinates for `x_mode`."""
    if x_mode == "iteration":
        if event.iteration is None:
            return None
        x0 = float(event.iteration)
        x1 = float(event.details.get("iter_end", x0))
        return (min(x0, x1), max(x0, x1))

    if x_mode == "time":
        if event.time_s is None:
            return None
        t0 = float(event.time_s)
        t1 = float(event.details.get("t_end", t0))
        return (min(t0, t1), max(t0, t1))

    # Angle-based modes
    th0 = event.theta_deg
    if th0 is None and event.time_s is not None:
        th0 = _map_time_to_theta(run, float(event.time_s))
    if th0 is None:
        return None
    th0 = run.transform.theta_offset_deg + float(th0)

    t_end = event.details.get("t_end")
    th1 = th0
    if t_end is not None:
        mapped_end = _map_time_to_theta(run, float(t_end))
        if mapped_end is not None:
            th1 = run.transform.theta_offset_deg + float(mapped_end)

    if x_mode == "unwrapped_theta":
        return (min(th0, th1), max(th0, th1))

    if x_mode in ("crank_angle", "cycle_fold"):
        if x_mode == "crank_angle" and cycle_filter is not None and event.cycle_idx is not None:
            if int(event.cycle_idx) != int(cycle_filter):
                return None
        w0 = float(th0 % 360.0)
        w1 = float(th1 % 360.0)
        if abs(th1 - th0) < 1e-9 or abs(th1 - th0) >= 360.0 or w1 < w0:
            return (w0, w0)
        return (w0, w1)

    return None
