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

"""Fast streaming OpenFOAM solver, Slurm, and remeshMassFix log parser."""

from __future__ import annotations

from dataclasses import dataclass, field
import math
from pathlib import Path
import re
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

import numpy as np

from ..core.models import RunEvent

KNOWN_SOLVERS: Tuple[str, ...] = (
    "rhoPimpleFoam",
    "pimpleFoam",
    "rhoSimpleFoam",
    "buoyantSimpleFoam",
    "buoyantPimpleFoam",
    "simpleFoam",
    "icoFoam",
)

_NON_SOLVER_LOG_PREFIXES: Tuple[str, ...] = (
    "log.blockMesh",
    "log.snappyHexMesh",
    "log.checkMesh",
    "log.decomposePar",
    "log.reconstructPar",
    "log.topoSet",
    "log.surfaceFeatureExtract",
    "log.renumberMesh",
    "log.createZeroDirectory",
    "log.createPatch",
    "log.potentialFoam",
    "log.mapFieldsPar",
    "log.remeshCover",
    "log.remeshMassFix",
    "log.reorderFaceZones",
    "log.preDeform",
    "log.warmStart",
    "log.post",
    "log.pvPost",
    "log.copyBack",
    "log.gsheet",
    "log.imagesToMovies",
    "log.foamToEnsight",
    "log.wmake",
)

_COURANT_RE = re.compile(r"^Courant Number mean:\s*([-+0-9.eE]+)\s+max:\s*([-+0-9.eE]+)")
_SOLVE_RE = re.compile(
    r"Solving for ([^,\s]+),\s*Initial residual = ([-+0-9.eE]+),\s*Final residual = ([-+0-9.eE]+),\s*No Iterations (\d+)"
)
_REMESH_SLURM_RE = re.compile(
    r"^remeshing at t\s*=\s*([-+0-9.eE]+)\s*:\s*mapping onto\s+(\S+?)(?:\.\.\.)?\s*$"
)
_REMESH_SCALE_RE = re.compile(
    r"^scaled p and rho by\s+([-+0-9.eE]+)\s+\(gas mass\s+([-+0-9.eE]+)\s*->\s*([-+0-9.eE]+)\)"
)
_REMESH_COMBINE_RE = re.compile(
    r"^combined\s+(\d+)\s+fields,\s*(\d+)\s+cells without overlap"
)
_REMESH_COVERAGE_RE = re.compile(
    r"^coverage of the new cells by the old mesh:\s*min\s+([-+0-9.eE]+),\s*max\s+([-+0-9.eE]+)"
)
_SEG_NAME_RE = re.compile(r"\b(seg\d+)\b")


@dataclass
class LogParseResult:
    """Parsed per-step solver metrics, residuals, and diagnostic/remesh events."""

    times: np.ndarray = field(default_factory=lambda: np.empty(0, dtype=np.float64))
    delta_t: np.ndarray = field(default_factory=lambda: np.empty(0, dtype=np.float64))
    courant_mean: np.ndarray = field(default_factory=lambda: np.empty(0, dtype=np.float64))
    courant_max: np.ndarray = field(default_factory=lambda: np.empty(0, dtype=np.float64))
    p_final_iterations: np.ndarray = field(default_factory=lambda: np.empty(0, dtype=np.float64))
    residuals_initial: Dict[str, np.ndarray] = field(default_factory=dict)
    residuals_final: Dict[str, np.ndarray] = field(default_factory=dict)
    events: List[RunEvent] = field(default_factory=list)
    solver_logs: List[str] = field(default_factory=list)
    remesh_segments: List[str] = field(default_factory=list)
    warnings: List[str] = field(default_factory=list)


def _safe_float(text: str) -> Optional[float]:
    try:
        return float(text)
    except ValueError:
        return None


def find_solver_logs(case_dir: Path, solver: Optional[str] = None) -> List[Path]:
    """Locate solver logs in chronological restart order (`log.<solver>.1`, ..., `log.<solver>`)."""
    if not case_dir.is_dir():
        return []

    def _ordered_for_solver(solver_name: str) -> List[Path]:
        restarts: List[Tuple[int, Path]] = []
        for path in case_dir.glob(f"log.{solver_name}.*"):
            if not path.is_file():
                continue
            suffix = path.name.rsplit(".", 1)[-1]
            if suffix.isdigit():
                restarts.append((int(suffix), path))
        restarts.sort(key=lambda item: item[0])
        ordered = [p for _, p in restarts]
        current = case_dir / f"log.{solver_name}"
        if current.is_file():
            ordered.append(current)
        return ordered

    if solver:
        found = _ordered_for_solver(solver)
        if found:
            return found

    for known in KNOWN_SOLVERS:
        found = _ordered_for_solver(known)
        if found:
            return found

    # Fallback: generic *.log files excluding utility/mesh/post logs
    generic: List[Path] = []
    for path in sorted(case_dir.glob("*.log")):
        if not path.is_file():
            continue
        if any(path.name.startswith(prefix) for prefix in _NON_SOLVER_LOG_PREFIXES):
            continue
        generic.append(path)
    return generic


def find_slurm_logs(case_dir: Path) -> List[Path]:
    """Locate Slurm stdout/stderr logs (`slurm-*.out` and `*.out`)."""
    if not case_dir.is_dir():
        return []
    seen = set()
    logs: List[Path] = []
    for pattern in ("slurm-*.out", "*.out"):
        for path in sorted(case_dir.glob(pattern)):
            if path.is_file() and path not in seen:
                seen.add(path)
                logs.append(path)
    return logs


def find_remesh_logs(case_dir: Path) -> List[Path]:
    """Locate `log.remeshMassFix.*` and `log.mapFieldsPar.*` files."""
    if not case_dir.is_dir():
        return []
    logs: List[Path] = []
    for pattern in ("log.remeshMassFix.*", "log.mapFieldsPar.*"):
        for path in sorted(case_dir.glob(pattern)):
            if path.is_file():
                logs.append(path)
    return logs


def _coalesce_threshold_events(
    x_vals: np.ndarray,
    metric_vals: np.ndarray,
    mask: np.ndarray,
    *,
    event_type: str,
    steady: bool,
    label_fn,
    extra_details: Optional[Dict[str, Any]] = None,
) -> List[RunEvent]:
    """Coalesce contiguous True runs in `mask` into `RunEvent` markers."""
    events: List[RunEvent] = []
    n = len(mask)
    i = 0
    while i < n:
        if not mask[i]:
            i += 1
            continue
        j = i
        while j + 1 < n and mask[j + 1]:
            j += 1
        seg_slice = metric_vals[i : j + 1]
        peak = float(np.nanmax(seg_slice))
        count = j - i + 1
        start_x = float(x_vals[i])
        end_x = float(x_vals[j])
        details: Dict[str, Any] = {
            "step_count": count,
            "peak_value": peak,
        }
        if extra_details:
            details.update(extra_details)
        if steady:
            details["iter_end"] = int(round(end_x))
            ev = RunEvent(
                event_type=event_type,
                iteration=int(round(start_x)),
                label=label_fn(peak, count),
                severity="warning",
                details=details,
            )
        else:
            details["t_end"] = end_x
            ev = RunEvent(
                event_type=event_type,
                time_s=start_x,
                label=label_fn(peak, count),
                severity="warning",
                details=details,
            )
        events.append(ev)
        i = j + 1
    return events


def parse_solver_logs(
    log_paths: Sequence[Path],
    p_max_iter: int = 1000,
    courant_threshold: float = 1.0,
    steady: bool = False,
) -> LogParseResult:
    """Parse one or more OpenFOAM solver logs into per-step arrays and events."""
    result = LogParseResult(solver_logs=[str(p) for p in log_paths])
    if not log_paths:
        return result

    # Each step record: [t, dt, co_mean, co_max, p_iter, init_res_dict, final_res_dict]
    steps: List[List[Any]] = []
    all_fields: List[str] = []
    seen_fields = set()

    for path in log_paths:
        co_mean_pending: Optional[float] = None
        co_max_pending: Optional[float] = None
        dt_pending: Optional[float] = None
        trimmed_for_restart = False

        try:
            with open(path, "r", encoding="utf-8", errors="replace") as fh:
                for line in fh:
                    if line.startswith("Courant Number mean"):
                        m = _COURANT_RE.match(line)
                        if m:
                            co_mean_pending = _safe_float(m.group(1))
                            co_max_pending = _safe_float(m.group(2))
                    elif line.startswith("deltaT = "):
                        dt_pending = _safe_float(line.split("=", 1)[1].strip())
                    elif line.startswith("Time = "):
                        t_val = _safe_float(line.split("=", 1)[1].strip())
                        if t_val is None:
                            continue
                        if not trimmed_for_restart:
                            trimmed_for_restart = True
                            if steps and t_val <= steps[-1][0]:
                                while steps and steps[-1][0] >= t_val - 1e-15:
                                    steps.pop()
                        steps.append(
                            [
                                t_val,
                                dt_pending if dt_pending is not None else math.nan,
                                co_mean_pending if co_mean_pending is not None else math.nan,
                                co_max_pending if co_max_pending is not None else math.nan,
                                math.nan,
                                {},
                                {},
                            ]
                        )
                        co_mean_pending = None
                        co_max_pending = None
                        dt_pending = None
                    elif "Solving for " in line and steps:
                        m = _SOLVE_RE.search(line)
                        if not m:
                            continue
                        field_name = m.group(1)
                        init_res = _safe_float(m.group(2))
                        final_res = _safe_float(m.group(3))
                        n_iters = int(m.group(4))
                        step = steps[-1]
                        if field_name not in seen_fields:
                            seen_fields.add(field_name)
                            all_fields.append(field_name)
                        if init_res is not None and field_name not in step[5]:
                            step[5][field_name] = init_res
                        if final_res is not None:
                            step[6][field_name] = final_res
                        if field_name in ("p", "p_rgh"):
                            step[4] = float(n_iters)
        except OSError as exc:
            result.warnings.append(f"Could not read solver log {path}: {exc}")

    if not steps:
        return result

    n = len(steps)
    times = np.array([s[0] for s in steps], dtype=np.float64)
    delta_t = np.array([s[1] for s in steps], dtype=np.float64)
    co_mean = np.array([s[2] for s in steps], dtype=np.float64)
    co_max = np.array([s[3] for s in steps], dtype=np.float64)
    p_iters = np.array([s[4] for s in steps], dtype=np.float64)

    res_init: Dict[str, np.ndarray] = {}
    res_final: Dict[str, np.ndarray] = {}
    for field_name in all_fields:
        arr_i = np.full(n, np.nan, dtype=np.float64)
        arr_f = np.full(n, np.nan, dtype=np.float64)
        for idx, s in enumerate(steps):
            if field_name in s[5]:
                arr_i[idx] = s[5][field_name]
            if field_name in s[6]:
                arr_f[idx] = s[6][field_name]
        res_init[field_name] = arr_i
        res_final[field_name] = arr_f

    events: List[RunEvent] = []
    co_mask = np.isfinite(co_max) & (co_max > courant_threshold)
    if np.any(co_mask):
        events.extend(
            _coalesce_threshold_events(
                times,
                co_max,
                co_mask,
                event_type="courant_exceeded",
                steady=steady,
                label_fn=lambda peak, cnt: f"Co > {courant_threshold:g} (max {peak:.3g}, {cnt} steps)",
                extra_details={"threshold": courant_threshold},
            )
        )

    p_mask = np.isfinite(p_iters) & (p_iters >= float(p_max_iter))
    if np.any(p_mask):
        events.extend(
            _coalesce_threshold_events(
                times,
                p_iters,
                p_mask,
                event_type="p_max_iter",
                steady=steady,
                label_fn=lambda peak, cnt: f"P_MAX_ITER ({int(peak)} iters, {cnt} steps)",
                extra_details={"p_max_iter": p_max_iter},
            )
        )

    result.times = times
    result.delta_t = delta_t
    result.courant_mean = co_mean
    result.courant_max = co_max
    result.p_final_iterations = p_iters
    result.residuals_initial = res_init
    result.residuals_final = res_final
    result.events = events
    return result


def _merge_remesh_entry(
    by_time: List[Tuple[float, Dict[str, Any]]],
    t_val: float,
    updates: Dict[str, Any],
) -> None:
    """Merge remesh metadata into an existing entry near `t_val`, or append a new one."""
    for idx, (existing_t, existing_details) in enumerate(by_time):
        if abs(existing_t - t_val) <= 1e-12:
            existing_details.update({k: v for k, v in updates.items() if v is not None})
            return
    by_time.append((t_val, {k: v for k, v in updates.items() if v is not None}))


def parse_remesh_events(
    case_dir: Path,
    slurm_logs: Sequence[Path],
) -> Tuple[List[RunEvent], List[str], List[str]]:
    """Extract remesh & `remeshMassFix` events and segment names."""
    by_time: List[Tuple[float, Dict[str, Any]]] = []
    segments_set = set()
    warnings: List[str] = []

    meshes_dir = case_dir / "meshes"
    if meshes_dir.is_dir():
        for entry in sorted(meshes_dir.iterdir()):
            if entry.is_dir() and entry.name.startswith("seg"):
                segments_set.add(entry.name)

    # 1. log.remeshMassFix.<time>
    for path in sorted(case_dir.glob("log.remeshMassFix.*")):
        if not path.is_file():
            continue
        t_str = path.name[len("log.remeshMassFix.") :]
        t_val = _safe_float(t_str)
        if t_val is None:
            continue
        details: Dict[str, Any] = {"source": path.name}
        try:
            with open(path, "r", encoding="utf-8", errors="replace") as fh:
                for line in fh:
                    s = line.strip()
                    m_cov = _REMESH_COVERAGE_RE.match(s)
                    if m_cov:
                        details["coverage_min"] = _safe_float(m_cov.group(1))
                        details["coverage_max"] = _safe_float(m_cov.group(2))
                        continue
                    m_comb = _REMESH_COMBINE_RE.match(s)
                    if m_comb:
                        details["fields_combined"] = int(m_comb.group(1))
                        details["unfilled_cells"] = int(m_comb.group(2))
                        continue
                    m_scale = _REMESH_SCALE_RE.match(s)
                    if m_scale:
                        details["mass_scale"] = _safe_float(m_scale.group(1))
                        details["gas_mass_before"] = _safe_float(m_scale.group(2))
                        details["gas_mass_after"] = _safe_float(m_scale.group(3))
        except OSError as exc:
            warnings.append(f"Could not read {path.name}: {exc}")
        _merge_remesh_entry(by_time, t_val, details)

    # 2. Slurm *.out logs
    for path in slurm_logs:
        current_t: Optional[float] = None
        try:
            with open(path, "r", encoding="utf-8", errors="replace") as fh:
                for line in fh:
                    s = line.strip()
                    if "meshes/seg" in s or "seg" in s:
                        for seg in _SEG_NAME_RE.findall(s):
                            segments_set.add(seg)
                    m_remesh = _REMESH_SLURM_RE.match(s)
                    if m_remesh:
                        t_val = _safe_float(m_remesh.group(1))
                        seg_name = m_remesh.group(2).rstrip(".")
                        if t_val is not None:
                            current_t = t_val
                            segments_set.add(seg_name)
                            _merge_remesh_entry(
                                by_time,
                                t_val,
                                {"segment": seg_name, "slurm_log": path.name},
                            )
                        continue
                    if current_t is not None:
                        m_scale = _REMESH_SCALE_RE.match(s)
                        if m_scale:
                            _merge_remesh_entry(
                                by_time,
                                current_t,
                                {
                                    "mass_scale": _safe_float(m_scale.group(1)),
                                    "gas_mass_before": _safe_float(m_scale.group(2)),
                                    "gas_mass_after": _safe_float(m_scale.group(3)),
                                },
                            )
                            current_t = None
        except OSError as exc:
            warnings.append(f"Could not read Slurm log {path.name}: {exc}")

    events: List[RunEvent] = []
    for t_val, details in sorted(by_time, key=lambda item: item[0]):
        seg = details.get("segment")
        label = f"Remesh -> {seg}" if seg else f"Remesh (t={t_val:.6g} s)"
        events.append(
            RunEvent(
                event_type="remesh_mass_fix",
                time_s=t_val,
                label=label,
                severity="info",
                details=details,
            )
        )

    def _seg_sort_key(name: str) -> Tuple[int, str]:
        m = re.match(r"^seg(\d+)$", name)
        return (int(m.group(1)), name) if m else (10**9, name)

    return events, sorted(segments_set, key=_seg_sort_key), warnings


def parse_case_logs(
    case_dir: Union[str, Path],
    solver: Optional[str] = None,
    p_max_iter: int = 1000,
    courant_threshold: float = 1.0,
    steady: bool = False,
) -> LogParseResult:
    """Parse all solver, Slurm, and remesh logs in `case_dir`."""
    root = Path(case_dir)
    solver_logs = find_solver_logs(root, solver=solver)
    slurm_logs = find_slurm_logs(root)

    res = parse_solver_logs(
        solver_logs,
        p_max_iter=p_max_iter,
        courant_threshold=courant_threshold,
        steady=steady,
    )
    remesh_events, segments, remesh_warnings = parse_remesh_events(root, slurm_logs)
    res.remesh_segments = segments
    res.warnings.extend(remesh_warnings)
    res.events.extend(remesh_events)
    res.events.sort(
        key=lambda ev: (
            ev.time_s if ev.time_s is not None else float(ev.iteration or 0),
            ev.event_type,
        )
    )
    return res
