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

"""Local/mounted directory loader for `internalSetup` (caseSetup v5.0.0) cases."""

from __future__ import annotations

import configparser
import csv
import math
from pathlib import Path
import re
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

import numpy as np

from ..core.models import (
    CanonicalAliasMap,
    ChannelSeries,
    RunEvent,
    TelemetryRun,
)
from ..core.units import INCOMPRESSIBLE_SOLVERS, display_to_si, infer_unit
from .base_loader import BaseDataLoader, default_registry
from .log_parser import parse_case_logs

_STEADY_SOLVERS = frozenset(
    {
        "rhosimplefoam",
        "buoyantsimplefoam",
        "simplefoam",
        "buoyantboussinesqsimplefoam",
    }
)

_RECOGNIZED_POST_DIRS = (
    "gasAvg",
    "gasMass",
    "crank",
    "fieldMinMax",
    "wallHeatFlux",
    "residuals",
)

_TOKEN_OR_PAREN_RE = re.compile(r"\([^)]*\)|\S+")
_HEADER_UNIT_SUFFIX_RE = re.compile(r"(\s*\[[^\[\]]+\]\s*|\s+\([^()]+\)\s*)$")
_HEADER_COL_RE = re.compile(r"(?:\S+(?:\s*\[[^\[\]]+\]|\s+\([^()]+\))?)")
_THETA0_RE = re.compile(r"^\s*theta0\s+([-+0-9.eE]+)\s*;", re.M)
_SUMMARY_TEXT_KEYS = frozenset({"JOB", "NAME", "DESCRIPTION", "COMMENTS"})


def _get_setting(
    config: Optional[configparser.ConfigParser],
    section: str,
    key: str,
    default: str = "",
) -> str:
    if config is None:
        return default
    return " ".join(config.get(section, key, fallback=default).split())


def _safe_float(text: str) -> Optional[float]:
    try:
        return float(text)
    except (TypeError, ValueError):
        return None


def _parse_ini_file(path: Path) -> configparser.ConfigParser:
    cfg = configparser.ConfigParser()
    cfg.optionxform = str
    cfg.read(path, encoding="utf-8")
    return cfg


def _flatten_metadata(config: Optional[configparser.ConfigParser]) -> Dict[str, str]:
    if config is None:
        return {}
    meta: Dict[str, str] = {}
    for section in config.sections():
        for key, val in config.items(section):
            meta[f"{section}.{key}"] = " ".join(val.split())
    return meta


def parse_summary_csv(path: Path) -> Dict[str, Any]:
    """Read `summary.csv` key-value rows into a typed dictionary."""
    summary: Dict[str, Any] = {}
    with open(path, "r", encoding="utf-8", errors="replace", newline="") as fh:
        for row in csv.reader(fh):
            if not row:
                continue
            key = row[0].strip()
            if not key:
                continue
            val_str = row[1].strip() if len(row) > 1 else ""
            if key in _SUMMARY_TEXT_KEYS:
                summary[key] = val_str
                continue
            if re.match(r"^-?\d+$", val_str):
                summary[key] = int(val_str)
            else:
                try:
                    summary[key] = float(val_str)
                except ValueError:
                    summary[key] = val_str
    return summary


_parse_summary_csv = parse_summary_csv


def _classify_run_mode(
    config: Optional[configparser.ConfigParser],
    solver: Optional[str],
    has_crank: bool,
) -> str:
    """Classify a case as `cyclic`, `transient`, or `steady`."""
    steady_flag = _get_setting(config, "SETUP_INFO", "STEADY", "").lower()
    if steady_flag == "yes":
        return "steady"
    if solver and solver.strip().lower() in _STEADY_SOLVERS:
        return "steady"

    n_iter = _get_setting(config, "GLOBAL_CONTROL", "N_ITER", "")
    freq_str = _get_setting(config, "GLOBAL_CONTROL", "FREQ", "")
    end_time = _get_setting(config, "GLOBAL_CONTROL", "END_TIME", "")
    freq_val = _safe_float(freq_str) or 0.0

    if steady_flag != "no" and n_iter and not freq_str and not end_time and not has_crank:
        return "steady"

    cyclic_flag = _get_setting(config, "SETUP_INFO", "CYCLIC", "").lower()
    if cyclic_flag == "no":
        return "transient"
    if not has_crank and freq_val <= 0.0:
        return "transient"
    return "cyclic"


def _iter_dat_files(fo_dir: Path, patterns: Sequence[str]) -> List[Tuple[float, float, Path]]:
    """Find `<fo_dir>/<startTime>/<pattern>` files sorted chronologically."""
    if not fo_dir.is_dir():
        return []
    found: List[Tuple[float, float, Path]] = []
    seen = set()
    for entry in fo_dir.iterdir():
        if not entry.is_dir():
            continue
        start_val = _safe_float(entry.name)
        if start_val is None:
            continue
        for pat in patterns:
            for path in entry.glob(pat):
                if path.is_file() and path not in seen:
                    seen.add(path)
                    try:
                        mtime = path.stat().st_mtime
                    except OSError:
                        mtime = 0.0
                    found.append((start_val, mtime, path))

    if not found:
        for pat in patterns:
            for path in fo_dir.glob(pat):
                if path.is_file() and path not in seen:
                    seen.add(path)
                    try:
                        mtime = path.stat().st_mtime
                    except OSError:
                        mtime = 0.0
                    found.append((0.0, mtime, path))

    found.sort(key=lambda item: (item[0], item[1], item[2].name))
    return found


def _parse_header_columns(line: str) -> List[str]:
    """Parse `# Time ...` header preserving optional `[unit]` or `(unit)` suffixes."""
    content = line.lstrip("#").strip()
    if "\t" in content:
        cols = [part.strip() for part in content.split("\t") if part.strip()]
        if cols:
            return cols
    return _HEADER_COL_RE.findall(content)


def _strip_unit_suffix(col_name: str) -> str:
    return _HEADER_UNIT_SUFFIX_RE.sub("", col_name).strip()


def _merge_time_chunks(chunks: List[np.ndarray]) -> Optional[np.ndarray]:
    """Merge sorted time-series chunks, replacing overlapping earlier timestamps."""
    if not chunks:
        return None
    merged: List[np.ndarray] = []
    for arr in chunks:
        if len(arr) == 0:
            continue
        if merged:
            t0 = arr[0, 0]
            merged = [prev[prev[:, 0] < t0] for prev in merged]
            merged = [prev for prev in merged if len(prev) > 0]
        merged.append(arr)
    if not merged:
        return None
    return np.vstack(merged)


def _read_tabular_dat(
    fo_dir: Path,
    patterns: Sequence[str],
    text_columns: bool = False,
) -> Tuple[Optional[List[str]], Optional[np.ndarray]]:
    """Read wide-format OpenFOAM `.dat` files across restarts, expanding `(x y z)` vectors."""
    files = _iter_dat_files(fo_dir, patterns)
    if not files:
        return None, None

    columns: Optional[List[str]] = None
    chunks: List[np.ndarray] = []

    for _, _, path in files:
        raw_names: Optional[List[str]] = None
        exp_names: Optional[List[str]] = None
        rows: List[List[float]] = []

        try:
            with open(path, "r", encoding="utf-8", errors="replace") as fh:
                for line in fh:
                    if line.startswith("#"):
                        if re.match(r"^#\s*Time\b", line):
                            raw_names = _parse_header_columns(line)
                            exp_names = None
                        continue
                    tokens = _TOKEN_OR_PAREN_RE.findall(line)
                    if not tokens or raw_names is None or len(tokens) != len(raw_names):
                        continue
                    try:
                        row_vals: List[float] = []
                        cur_names: Optional[List[str]] = [] if exp_names is None else None
                        for col_name, tok in zip(raw_names, tokens):
                            if tok.startswith("(") and tok.endswith(")"):
                                parts = [float(v) for v in tok[1:-1].split()]
                                if not parts:
                                    raise ValueError("empty vector")
                                row_vals.extend(parts)
                                if cur_names is not None:
                                    base = _strip_unit_suffix(col_name)
                                    unit_m = _HEADER_UNIT_SUFFIX_RE.search(col_name)
                                    u_suf = unit_m.group(0).rstrip() if unit_m else ""
                                    if len(parts) == 3:
                                        for axis in ("X", "Y", "Z"):
                                            cur_names.append(f"{base}_{axis}{u_suf}")
                                    else:
                                        for idx in range(len(parts)):
                                            cur_names.append(f"{base}_{idx}{u_suf}")
                            else:
                                if text_columns:
                                    val = _safe_float(tok)
                                    row_vals.append(val if val is not None else math.nan)
                                else:
                                    row_vals.append(float(tok))
                                if cur_names is not None:
                                    cur_names.append(col_name)
                        if exp_names is None:
                            exp_names = cur_names
                        if exp_names is not None and len(row_vals) == len(exp_names):
                            rows.append(row_vals)
                    except ValueError:
                        # Gracefully skip malformed or partially flushed trailing lines
                        continue
        except OSError:
            continue

        if rows and exp_names is not None:
            columns = exp_names
            chunks.append(np.asarray(rows, dtype=np.float64))

    merged = _merge_time_chunks(chunks)
    if merged is None or columns is None:
        return None, None
    return columns, merged


def _read_wall_heat_flux(fo_dir: Path) -> Dict[str, Tuple[np.ndarray, np.ndarray]]:
    """Read long-format `wallHeatFlux*.dat` -> `{patch: (times, integrals)}`."""
    files = _iter_dat_files(fo_dir, ("wallHeatFlux*.dat",))
    if not files:
        return {}
    patch_chunks: Dict[str, List[np.ndarray]] = {}
    for _, _, path in files:
        per_patch: Dict[str, List[Tuple[float, float]]] = {}
        try:
            with open(path, "r", encoding="utf-8", errors="replace") as fh:
                for line in fh:
                    if line.startswith("#"):
                        continue
                    parts = line.split()
                    if len(parts) < 5:
                        continue
                    t_val = _safe_float(parts[0])
                    q_val = _safe_float(parts[4])
                    if t_val is None or q_val is None:
                        continue
                    per_patch.setdefault(parts[1], []).append((t_val, q_val))
        except OSError:
            continue
        for patch, rows in per_patch.items():
            patch_chunks.setdefault(patch, []).append(np.asarray(rows, dtype=np.float64))

    out: Dict[str, Tuple[np.ndarray, np.ndarray]] = {}
    for patch, chunks in patch_chunks.items():
        merged = _merge_time_chunks(chunks)
        if merged is not None and len(merged) > 0:
            out[patch] = (merged[:, 0], merged[:, 1])
    return out


def _parse_scalar_or_vec_mag(token: str) -> Optional[float]:
    """Parse a scalar float or compute the Euclidean magnitude of a `(x y z)` tuple."""
    if token.startswith("(") and token.endswith(")"):
        parts = token[1:-1].split()
        if not parts:
            return None
        vals: List[float] = []
        for p in parts:
            v = _safe_float(p)
            if v is None:
                return None
            vals.append(v)
        return math.sqrt(sum(v * v for v in vals))
    return _safe_float(token)


def _read_field_min_max(fo_dir: Path) -> Dict[str, Tuple[np.ndarray, np.ndarray, np.ndarray]]:
    """Read long-format `fieldMinMax*.dat` -> `{field: (times, mins, maxs)}`."""
    files = _iter_dat_files(fo_dir, ("fieldMinMax*.dat",))
    if not files:
        return {}
    field_chunks: Dict[str, List[np.ndarray]] = {}
    for _, _, path in files:
        per_field: Dict[str, List[Tuple[float, float, float]]] = {}
        try:
            with open(path, "r", encoding="utf-8", errors="replace") as fh:
                for line in fh:
                    if line.startswith("#"):
                        continue
                    tokens = _TOKEN_OR_PAREN_RE.findall(line)
                    # Expected: Time field min (x y z) proc max (x y z) proc
                    if len(tokens) < 4:
                        continue
                    t_val = _safe_float(tokens[0])
                    field_name = tokens[1]
                    min_val = _parse_scalar_or_vec_mag(tokens[2])
                    # max is at index 5 if location(min) & proc are present, else fallback to index 3
                    if len(tokens) >= 6:
                        max_val = _parse_scalar_or_vec_mag(tokens[5])
                        if max_val is None:
                            max_val = _parse_scalar_or_vec_mag(tokens[3])
                    else:
                        max_val = _parse_scalar_or_vec_mag(tokens[3])
                    if t_val is None or min_val is None or max_val is None:
                        continue
                    per_field.setdefault(field_name, []).append((t_val, min_val, max_val))
        except OSError:
            continue
        for field_name, rows in per_field.items():
            field_chunks.setdefault(field_name, []).append(np.asarray(rows, dtype=np.float64))

    out: Dict[str, Tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
    for field_name, chunks in field_chunks.items():
        merged = _merge_time_chunks(chunks)
        if merged is not None and len(merged) > 0:
            out[field_name] = (merged[:, 0], merged[:, 1], merged[:, 2])
    return out


def _read_crank(
    case_dir: Path,
    post_dir: Path,
    config: Optional[configparser.ConfigParser],
) -> Tuple[Optional[List[str]], Optional[np.ndarray], Optional[float]]:
    """Read `postProcessing/crank/*/crank*.dat` and resolve `theta0`."""
    names, crank = _read_tabular_dat(post_dir / "crank", ("crank*.dat",))
    if crank is None or names is None or len(crank) == 0:
        return None, None, None

    theta0: Optional[float] = None
    for rel in ("constant/dynamicMeshDict.seg01", "constant/dynamicMeshDict"):
        dmd = case_dir / rel
        if dmd.is_file():
            try:
                text = dmd.read_text(encoding="utf-8", errors="replace")
                m = _THETA0_RE.search(text)
                if m:
                    theta0 = float(m.group(1))
                    break
            except OSError:
                pass

    if theta0 is None:
        theta0 = _safe_float(_get_setting(config, "SETUP_INFO", "START_ANGLE", ""))
    if theta0 is None:
        theta0 = float(crank[0, 1])

    if crank[0, 1] > theta0:
        first_row = crank[0].copy()
        first_row[0] = 0.0
        first_row[1] = theta0
        crank = np.vstack([first_row, crank])

    # Remove single repeated-angle remesh-stop duplicates (matches postInternal.readCrank)
    if len(crank) > 2:
        d = np.diff(crank[:, 1])
        repeat = [
            i + 1
            for i in range(len(d))
            if d[i] == 0.0
            and (i == 0 or d[i - 1] > 0.0)
            and (i + 1 == len(d) or d[i + 1] > 0.0)
        ]
        if repeat:
            crank = np.delete(crank, repeat, axis=0)

    return names, crank, theta0


def _flow_groups(config: Optional[configparser.ConfigParser]) -> Dict[str, Tuple[str, List[str]]]:
    if config is None:
        return {}
    kinds = dict(config.items("BC_GROUP_KINDS")) if config.has_section("BC_GROUP_KINDS") else {}
    patches = dict(config.items("BC_GROUPS_RESOLVED")) if config.has_section("BC_GROUPS_RESOLVED") else {}
    out: Dict[str, Tuple[str, List[str]]] = {}
    for group, kind_val in kinds.items():
        tokens = kind_val.split()
        if tokens and tokens[0] in ("inlet", "outlet"):
            out[group] = (tokens[0], patches.get(group, "").split())
    return out


def _patch_area(fo_dir: Path) -> Optional[float]:
    for _, _, path in _iter_dat_files(fo_dir, ("*.dat",)):
        try:
            with open(path, "r", encoding="utf-8", errors="replace") as fh:
                for line in fh:
                    if not line.startswith("#"):
                        break
                    m = re.match(r"^#\s*Area\s*:\s*([-+0-9.eE]+)", line)
                    if m:
                        return float(m.group(1))
        except OSError:
            continue
    return None


class InternalSetupLoader(BaseDataLoader):
    """Loader for local or mounted `internalSetup` OpenFOAM case directories."""

    name: str = "internalSetup"
    priority: int = 10

    def can_load(self, source: Union[str, Path]) -> bool:
        root = Path(source)
        if not root.is_dir():
            return False

        full_dict = root / "fullCaseSetupDict"
        if full_dict.is_file():
            try:
                cfg = _parse_ini_file(full_dict)
                tool = _get_setting(cfg, "SETUP_INFO", "TOOL", "")
                if tool in ("", "internal"):
                    return True
            except Exception:
                return True

        if (root / "internalSetup").is_file():
            return True

        if (root / "summary.csv").is_file():
            return True

        post = root / "postProcessing"
        if post.is_dir():
            for name in _RECOGNIZED_POST_DIRS:
                if (post / name).is_dir():
                    return True
            for entry in post.iterdir():
                if entry.is_dir() and (
                    entry.name == "probes"
                    or entry.name.startswith((
                        "smp_",
                        "SMP_",
                        "por_",
                        "porFlow_",
                        "porFlowMag_",
                        "porGasMass_",
                        "HEAT_POR-",
                        "probes_",
                        "chamber_",
                    ))
                ):
                    return True

        return False

    def load(
        self,
        source: Union[str, Path],
        alias_map: Optional[CanonicalAliasMap] = None,
    ) -> TelemetryRun:
        root = Path(source).resolve()
        aliases = alias_map or CanonicalAliasMap()
        warnings: List[str] = []

        # 1. Load INI setup dictionary
        config: Optional[configparser.ConfigParser] = None
        full_dict = root / "fullCaseSetupDict"
        user_ini = root / "internalSetup"
        if full_dict.is_file():
            try:
                config = _parse_ini_file(full_dict)
            except Exception as exc:
                warnings.append(f"Failed to parse fullCaseSetupDict: {exc}")
        elif user_ini.is_file():
            warnings.append("fullCaseSetupDict missing; fell back to internalSetup")
            try:
                config = _parse_ini_file(user_ini)
            except Exception as exc:
                warnings.append(f"Failed to parse internalSetup: {exc}")
        else:
            warnings.append("Neither fullCaseSetupDict nor internalSetup found")

        metadata = _flatten_metadata(config)
        solver = _get_setting(config, "GLOBAL_SIM_CONTROL", "SOLVER", "") or None
        flow_type = _get_setting(config, "SETUP_INFO", "FLOW", "") or None
        freq = _safe_float(_get_setting(config, "GLOBAL_CONTROL", "FREQ", "")) or 0.0
        p_max_iter = int(float(_get_setting(config, "GLOBAL_SIM_CONTROL", "P_MAX_ITER", "1000") or 1000))
        rho_ref = _safe_float(_get_setting(config, "SETUP_INFO", "RHO_REF", ""))
        charge_p = _safe_float(_get_setting(config, "GLOBAL_MATERIAL", "CHARGE_PRESSURE", "0")) or 0.0

        # 2. Load summary.csv if present
        summary_metrics: Dict[str, Any] = {}
        summary_path = root / "summary.csv"
        if summary_path.is_file():
            try:
                summary_metrics = _parse_summary_csv(summary_path)
            except Exception as exc:
                warnings.append(f"Failed to parse summary.csv: {exc}")

        post_dir = root / "postProcessing"
        if not post_dir.is_dir():
            warnings.append("postProcessing directory missing")

        # 3. Read crank.dat early to inform run-mode classification & theta mapping
        crank_names, crank_arr, theta0 = _read_crank(root, post_dir, config)
        has_crank = crank_arr is not None
        run_mode = _classify_run_mode(config, solver, has_crank=has_crank)
        if theta0 is None:
            theta0 = _safe_float(_get_setting(config, "SETUP_INFO", "START_ANGLE", "0")) or 0.0

        def _make_axes(raw_x: np.ndarray) -> Tuple[Optional[np.ndarray], Optional[np.ndarray], Optional[np.ndarray], Optional[np.ndarray]]:
            if run_mode == "steady":
                return None, None, None, np.rint(raw_x).astype(np.int64)
            time_s = np.asarray(raw_x, dtype=np.float64)
            if run_mode == "transient":
                return time_s, None, None, None
            # cyclic
            if crank_arr is not None:
                theta_deg = np.interp(time_s, crank_arr[:, 0], crank_arr[:, 1])
            else:
                theta_deg = theta0 + 360.0 * freq * time_s
            phase = theta_deg - theta0
            cycle_idx = np.where(
                phase < -1e-9,
                0,
                np.where(
                    phase <= 1e-9,
                    1,
                    np.floor((phase - 1e-9) / 360.0).astype(np.int64) + 1,
                ),
            )
            return time_s, theta_deg, cycle_idx, None

        channels: Dict[str, ChannelSeries] = {}

        def _add_channel(
            name: str,
            raw_x: np.ndarray,
            raw_values: np.ndarray,
            *,
            raw_header: Optional[str] = None,
            context: Optional[str] = None,
            source_file: str = "",
            group: str = "",
            unit_override: Optional[Tuple[str, str]] = None,
        ) -> None:
            if len(raw_x) == 0 or len(raw_values) == 0:
                return
            if unit_override is not None:
                dim, src_u = unit_override
                disp_u = src_u
                verified = True
            else:
                inf = infer_unit(
                    name,
                    solver=solver,
                    flow_type=flow_type,
                    raw_header=raw_header,
                    context=context,
                )
                dim, src_u, disp_u, verified = (
                    inf.dimension,
                    inf.source_unit,
                    inf.display_unit,
                    inf.verified,
                )
            values_si = np.asarray(
                display_to_si(np.asarray(raw_values, dtype=np.float64), src_u, dimension=dim),
                dtype=np.float64,
            )
            t_arr, th_arr, cyc_arr, it_arr = _make_axes(raw_x)
            channels[name] = ChannelSeries(
                name=name,
                canonical_key=aliases.resolve(name),
                dimension=dim,
                source_unit=src_u,
                display_unit=disp_u,
                time_s=t_arr,
                theta_deg=th_arr,
                cycle_idx=cyc_arr,
                iteration=it_arr,
                values_si=values_si,
                unit_verified=verified,
                source_file=source_file,
                group=group or (name.split("/", 1)[0] if "/" in name else "general"),
            )

        # 4. Ingest crank.dat
        if crank_arr is not None and crank_names is not None:
            for idx, col in enumerate(crank_names[1:], start=1):
                clean_col = _strip_unit_suffix(col)
                _add_channel(
                    f"crank/{clean_col}",
                    crank_arr[:, 0],
                    crank_arr[:, idx],
                    raw_header=col,
                    context="crank",
                    source_file="postProcessing/crank",
                    group="crank",
                )

        # 5. Ingest gasAvg, gasMass, and derived gasState/volume
        gas_names, gas_arr = _read_tabular_dat(post_dir / "gasAvg", ("volFieldValue*.dat",))
        if gas_arr is not None and gas_names is not None:
            for idx, col in enumerate(gas_names[1:], start=1):
                clean_col = _strip_unit_suffix(col)
                _add_channel(
                    f"gasAvg/{clean_col}",
                    gas_arr[:, 0],
                    gas_arr[:, idx],
                    raw_header=col,
                    source_file="postProcessing/gasAvg",
                    group="gasAvg",
                )

        mass_names, mass_arr = _read_tabular_dat(post_dir / "gasMass", ("volFieldValue*.dat",))
        if mass_arr is not None and mass_names is not None:
            _add_channel(
                "gasMass/mass",
                mass_arr[:, 0],
                mass_arr[:, 1],
                raw_header=mass_names[1],
                source_file="postProcessing/gasMass",
                group="gasMass",
            )
            rho_ch = channels.get("gasAvg/volAverage(rho)")
            mass_ch = channels.get("gasMass/mass")
            if gas_arr is not None and rho_ch is not None and mass_ch is not None:
                rho_interp = np.interp(mass_arr[:, 0], gas_arr[:, 0], rho_ch.values_si)
                with np.errstate(divide="ignore", invalid="ignore"):
                    vol = np.where(rho_interp > 0.0, mass_ch.values_si / rho_interp, np.nan)
                _add_channel(
                    "gasState/volume",
                    mass_arr[:, 0],
                    vol,
                    source_file="derived:gasMass/gasAvg",
                    group="gasState",
                )

        # 6. Ingest wallHeatFlux (per patch and per BC group)
        whf = _read_wall_heat_flux(post_dir / "wallHeatFlux")
        for patch, (t_vals, q_vals) in whf.items():
            _add_channel(
                f"wallHeatFlux/{patch}",
                t_vals,
                q_vals,
                source_file="postProcessing/wallHeatFlux",
                group="wallHeatFlux",
            )
        if whf and config is not None and config.has_section("BC_GROUPS_RESOLVED"):
            for grp, patch_str in config.items("BC_GROUPS_RESOLVED"):
                grp_patches = [p for p in patch_str.split() if p in whf]
                if not grp_patches:
                    continue
                ref_t = whf[grp_patches[0]][0]
                q_sum = np.zeros_like(ref_t, dtype=np.float64)
                for p in grp_patches:
                    pt, pq = whf[p]
                    q_sum += pq if (len(pt) == len(ref_t) and np.allclose(pt, ref_t)) else np.interp(ref_t, pt, pq)
                _add_channel(
                    f"heat/{grp}",
                    ref_t,
                    q_sum,
                    unit_override=("power", "W"),
                    source_file="postProcessing/wallHeatFlux",
                    group="heat",
                )

        # 7. Ingest moving body forces & face pressures
        if post_dir.is_dir():
            for fo_dir in sorted(post_dir.iterdir()):
                if not fo_dir.is_dir():
                    continue
                fname = fo_dir.name
                if fname.startswith("force_"):
                    c_names, c_arr = _read_tabular_dat(fo_dir, ("force*.dat",))
                    if c_arr is not None and c_names is not None:
                        for idx, col in enumerate(c_names[1:], start=1):
                            clean_col = _strip_unit_suffix(col)
                            _add_channel(
                                f"{fname}/{clean_col}",
                                c_arr[:, 0],
                                c_arr[:, idx],
                                raw_header=col,
                                source_file=f"postProcessing/{fname}",
                                group=fname,
                            )
                elif fname.startswith("p_"):
                    c_names, c_arr = _read_tabular_dat(fo_dir, ("surfaceFieldValue*.dat",))
                    if c_arr is not None and c_names is not None:
                        for idx, col in enumerate(c_names[1:], start=1):
                            clean_col = _strip_unit_suffix(col)
                            _add_channel(
                                f"{fname}/{clean_col}",
                                c_arr[:, 0],
                                c_arr[:, idx],
                                raw_header=col,
                                source_file=f"postProcessing/{fname}",
                                group="patchPressure",
                            )
                elif fname.startswith(("flow_", "avg_")):
                    c_names, c_arr = _read_tabular_dat(fo_dir, ("surfaceFieldValue*.dat",))
                    if c_arr is not None and c_names is not None:
                        for idx, col in enumerate(c_names[1:], start=1):
                            clean_col = _strip_unit_suffix(col)
                            _add_channel(
                                f"{fname}/{clean_col}",
                                c_arr[:, 0],
                                c_arr[:, idx],
                                raw_header=col,
                                source_file=f"postProcessing/{fname}",
                                group="throughFlow",
                            )

        # 8. Aggregate through-flow BC groups (MDOT_<group>, P_<group>, T_<group>, MDOT_IMBALANCE, P_DROP)
        if flow_type:
            compressible = flow_type.strip().lower() != "incompressible"
        elif solver:
            compressible = solver.strip().lower() not in INCOMPRESSIBLE_SOLVERS
        else:
            compressible = True
        if compressible:
            flow_prefix, flux_scale, p_scale, p_offset = "MDOT", 1.0, 1.0, 0.0
            flow_dim, flow_unit = "mass_flow", "kg/s"
            p_dim, p_unit = "pressure", "Pa"
        elif rho_ref is not None:
            flow_prefix, flux_scale, p_scale, p_offset = "MDOT", rho_ref, rho_ref, charge_p
            flow_dim, flow_unit = "mass_flow", "kg/s"
            p_dim, p_unit = "pressure", "Pa"
        else:
            flow_prefix, flux_scale, p_scale, p_offset = "VOLUME_FLOW", 1.0, 1.0, 0.0
            flow_dim, flow_unit = "volume_flow", "m³/s"
            p_dim, p_unit = "kinematic_pressure", "m²/s²"

        grp_flows: Dict[str, Tuple[np.ndarray, np.ndarray]] = {}
        grp_pressures: Dict[str, Tuple[str, np.ndarray, np.ndarray]] = {}
        for grp, (kind, patches) in _flow_groups(config).items():
            ref_x: Optional[np.ndarray] = None
            flux_sum: Optional[np.ndarray] = None
            p_sum: Optional[np.ndarray] = None
            t_sum: Optional[np.ndarray] = None
            weight = 0.0
            for patch in patches:
                _, f_arr = _read_tabular_dat(post_dir / f"flow_{patch}", ("surfaceFieldValue*.dat",))
                a_names, a_arr = _read_tabular_dat(post_dir / f"avg_{patch}", ("surfaceFieldValue*.dat",))
                if f_arr is not None:
                    if ref_x is None:
                        ref_x = f_arr[:, 0]
                        flux_sum = np.zeros_like(ref_x, dtype=np.float64)
                    f_vals = f_arr[:, 1] if len(f_arr) == len(ref_x) and np.allclose(f_arr[:, 0], ref_x) else np.interp(ref_x, f_arr[:, 0], f_arr[:, 1])
                    flux_sum = flux_sum - flux_scale * f_vals
                if a_arr is not None and a_names is not None:
                    clean_a_names = [_strip_unit_suffix(c) for c in a_names]
                    if "areaAverage(p)" in clean_a_names:
                        if ref_x is None:
                            ref_x = a_arr[:, 0]
                        area = _patch_area(post_dir / f"avg_{patch}") or 1.0
                        p_idx = clean_a_names.index("areaAverage(p)")
                        p_vals = a_arr[:, p_idx] if len(a_arr) == len(ref_x) and np.allclose(a_arr[:, 0], ref_x) else np.interp(ref_x, a_arr[:, 0], a_arr[:, p_idx])
                        if p_sum is None:
                            p_sum = np.zeros_like(ref_x, dtype=np.float64)
                        p_sum = p_sum + area * (p_offset + p_scale * p_vals)
                        if "areaAverage(T)" in clean_a_names:
                            t_idx = clean_a_names.index("areaAverage(T)")
                            t_vals = a_arr[:, t_idx] if len(a_arr) == len(ref_x) and np.allclose(a_arr[:, 0], ref_x) else np.interp(ref_x, a_arr[:, 0], a_arr[:, t_idx])
                            if t_sum is None:
                                t_sum = np.zeros_like(ref_x, dtype=np.float64)
                            t_sum = t_sum + area * t_vals
                        weight += area
            if ref_x is None:
                continue
            if flux_sum is not None:
                ch_name = f"flow/{flow_prefix}_{grp}"
                _add_channel(
                    ch_name,
                    ref_x,
                    flux_sum,
                    unit_override=(flow_dim, flow_unit),
                    source_file="derived:flow_groups",
                    group="throughFlow",
                )
                grp_flows[grp] = (ref_x, flux_sum)
            if p_sum is not None and weight > 0.0:
                p_avg = p_sum / weight
                _add_channel(
                    f"flow/P_{grp}",
                    ref_x,
                    p_avg,
                    unit_override=(p_dim, p_unit),
                    source_file="derived:flow_groups",
                    group="throughFlow",
                )
                grp_pressures[grp] = (kind, ref_x, p_avg)
            if compressible and t_sum is not None and weight > 0.0:
                _add_channel(
                    f"flow/T_{grp}",
                    ref_x,
                    t_sum / weight,
                    unit_override=("temperature", "K"),
                    source_file="derived:flow_groups",
                    group="throughFlow",
                )

        if grp_flows:
            first_x = next(iter(grp_flows.values()))[0]
            total_flux = np.zeros_like(first_x, dtype=np.float64)
            inflow = np.zeros_like(first_x, dtype=np.float64)
            for gx, gf in grp_flows.values():
                vals = gf if (len(gx) == len(first_x) and np.allclose(gx, first_x)) else np.interp(first_x, gx, gf)
                total_flux += vals
                inflow += np.maximum(vals, 0.0)
            with np.errstate(divide="ignore", invalid="ignore"):
                imbalance = np.where(inflow > 0.0, total_flux / inflow, np.nan)
            _add_channel(
                f"flow/{flow_prefix}_IMBALANCE",
                first_x,
                imbalance,
                unit_override=("dimensionless", "-"),
                source_file="derived:flow_groups",
                group="throughFlow",
            )

        inlets = [(x, p) for kind, x, p in grp_pressures.values() if kind == "inlet"]
        outlets = [(x, p) for kind, x, p in grp_pressures.values() if kind == "outlet"]
        if inlets and outlets:
            ref_x = inlets[0][0]
            p_in_mean = np.mean(
                [p if (len(x) == len(ref_x) and np.allclose(x, ref_x)) else np.interp(ref_x, x, p) for x, p in inlets],
                axis=0,
            )
            p_out_mean = np.mean(
                [p if (len(x) == len(ref_x) and np.allclose(x, ref_x)) else np.interp(ref_x, x, p) for x, p in outlets],
                axis=0,
            )
            _add_channel(
                "flow/P_DROP",
                ref_x,
                p_in_mean - p_out_mean,
                unit_override=(p_dim, p_unit),
                source_file="derived:flow_groups",
                group="throughFlow",
            )

        # 9. Ingest porous zones (HEAT_POR-*, porHeat*, porDragHeat_*, porWallToFiber_*, porDrag_*, por_*,
        #    porFlow_*, porFlowMag_*, porGasMass_*)
        if post_dir.is_dir():
            por_flow_net: Dict[str, np.ndarray] = {}
            por_flow_mag: Dict[str, np.ndarray] = {}
            for fo_dir in sorted(post_dir.iterdir()):
                if not fo_dir.is_dir():
                    continue
                fname = fo_dir.name
                if fname.startswith(("HEAT_POR-", "porHeat", "porDragHeat_", "porWallToFiber_", "porDrag_", "por_", "porGasMass_")):
                    c_names, c_arr = _read_tabular_dat(fo_dir, ("volFieldValue*.dat", "*.dat"))
                    if c_arr is not None and c_names is not None:
                        for idx, col in enumerate(c_names[1:], start=1):
                            clean_col = _strip_unit_suffix(col)
                            _add_channel(
                                f"{fname}/{clean_col}",
                                c_arr[:, 0],
                                c_arr[:, idx],
                                raw_header=col,
                                source_file=f"postProcessing/{fname}",
                                group="porous",
                            )
                elif fname.startswith(("porFlow_", "porFlowMag_")):
                    c_names, c_arr = _read_tabular_dat(fo_dir, ("surfaceFieldValue*.dat", "*.dat"))
                    if c_arr is not None and c_names is not None and c_arr.shape[1] >= 2:
                        for idx, col in enumerate(c_names[1:], start=1):
                            clean_col = _strip_unit_suffix(col)
                            _add_channel(
                                f"{fname}/{clean_col}",
                                c_arr[:, 0],
                                c_arr[:, idx],
                                raw_header=col,
                                source_file=f"postProcessing/{fname}",
                                group="porous",
                            )
                        if fname.startswith("porFlowMag_"):
                            por_flow_mag[fname[len("porFlowMag_"):]] = c_arr[:, :2]
                        else:
                            por_flow_net[fname[len("porFlow_"):]] = c_arr[:, :2]
                elif fname.startswith("chamber_"):
                    c_names, c_arr = _read_tabular_dat(fo_dir, ("volFieldValue*.dat", "*.dat"))
                    if c_arr is not None and c_names is not None:
                        for idx, col in enumerate(c_names[1:], start=1):
                            clean_col = _strip_unit_suffix(col)
                            _add_channel(
                                f"{fname}/{clean_col}",
                                c_arr[:, 0],
                                c_arr[:, idx],
                                raw_header=col,
                                source_file=f"postProcessing/{fname}",
                                group="chambers",
                            )
            # Derive porous in/out/net (+ into the porous zone) from sum(phi) and sumMag(phi)
            por_flow_dim = "mass_flow" if compressible else "volume_flow"
            por_flow_unit = "kg/s" if compressible else "m³/s"
            for zone, net_arr in sorted(por_flow_net.items()):
                t_net = net_arr[:, 0]
                v_net = net_arr[:, 1]
                _add_channel(
                    f"porFlow_{zone}/net",
                    t_net,
                    v_net,
                    unit_override=(por_flow_dim, por_flow_unit),
                    source_file="derived:por_flow",
                    group="porous",
                )
                if zone in por_flow_mag:
                    mag_arr = por_flow_mag[zone]
                    v_mag = np.interp(t_net, mag_arr[:, 0], mag_arr[:, 1])
                    _add_channel(
                        f"porFlow_{zone}/in",
                        t_net,
                        0.5 * (v_mag + v_net),
                        unit_override=(por_flow_dim, por_flow_unit),
                        source_file="derived:por_flow",
                        group="porous",
                    )
                    _add_channel(
                        f"porFlow_{zone}/out",
                        t_net,
                        0.5 * (v_mag - v_net),
                        unit_override=(por_flow_dim, por_flow_unit),
                        source_file="derived:por_flow",
                        group="porous",
                    )

        # 10. Ingest samples (both SMP_* and smp_*) and point probes (probes, probes_*)
        probe_names_map: Dict[str, List[str]] = {}
        if config is not None and config.has_section("PROBES_RESOLVED"):
            for k, v in config.items("PROBES_RESOLVED"):
                probe_names_map[k] = v.split()

        if post_dir.is_dir():
            for fo_dir in sorted(post_dir.iterdir()):
                if not fo_dir.is_dir():
                    continue
                fname = fo_dir.name
                if fname.startswith(("smp_", "SMP_")):
                    c_names, c_arr = _read_tabular_dat(
                        fo_dir,
                        ("surfaceFieldValue*.dat", "volFieldValue*.dat", "*.dat"),
                    )
                    if c_arr is not None and c_names is not None:
                        for idx, col in enumerate(c_names[1:], start=1):
                            clean_col = _strip_unit_suffix(col)
                            _add_channel(
                                f"{fname}/{clean_col}",
                                c_arr[:, 0],
                                c_arr[:, idx],
                                raw_header=col,
                                source_file=f"postProcessing/{fname}",
                                group="samples",
                            )
                elif fname == "probes" or fname.startswith("probes_"):
                    field_files: List[str] = []
                    seen_fields = set()
                    for sub in sorted(fo_dir.iterdir()):
                        if sub.is_dir() and _safe_float(sub.name) is not None:
                            for fpath in sorted(sub.iterdir()):
                                if fpath.is_file() and fpath.name not in seen_fields:
                                    seen_fields.add(fpath.name)
                                    field_files.append(fpath.name)
                    resolved_names = probe_names_map.get(fname, [])
                    for field_name in field_files:
                        p_names, p_arr = _read_tabular_dat(fo_dir, (field_name,))
                        if p_arr is None or p_names is None:
                            continue
                        t_vals = p_arr[:, 0]
                        for idx, col in enumerate(p_names[1:], start=1):
                            clean_col = _strip_unit_suffix(col)
                            comp_suffix = ""
                            base_idx_str = clean_col
                            if "_" in clean_col:
                                head, tail = clean_col.rsplit("_", 1)
                                if head.isdigit() and tail.lower() in ("x", "y", "z"):
                                    base_idx_str = head
                                    comp_suffix = f"_{tail}"
                            if base_idx_str.isdigit():
                                p_idx = int(base_idx_str)
                                p_label = (
                                    resolved_names[p_idx]
                                    if p_idx < len(resolved_names)
                                    else f"p{p_idx}"
                                )
                            else:
                                p_label = base_idx_str
                            vals = p_arr[:, idx].copy()
                            # OpenFOAM writes -VGREAT / VGREAT (~1e300) when a probe is outside the moving mesh
                            vals[np.abs(vals) > 1e100] = np.nan
                            ch_field = f"{field_name}{comp_suffix}"
                            _add_channel(
                                f"{fname}/{p_label}/{ch_field}",
                                t_vals,
                                vals,
                                raw_header=ch_field,
                                source_file=f"postProcessing/{fname}",
                                group="probes",
                            )

        # 11. Ingest fieldMinMax (long-format)
        fmm = _read_field_min_max(post_dir / "fieldMinMax")
        for field_name, (t_vals, mins, maxs) in fmm.items():
            _add_channel(
                f"fieldMinMax/{field_name}_min",
                t_vals,
                mins,
                context="fieldMinMax",
                source_file="postProcessing/fieldMinMax",
                group="fieldMinMax",
            )
            _add_channel(
                f"fieldMinMax/{field_name}_max",
                t_vals,
                maxs,
                context="fieldMinMax",
                source_file="postProcessing/fieldMinMax",
                group="fieldMinMax",
            )

        # 12. Ingest residuals/solverInfo.dat (if present)
        r_names, r_arr = _read_tabular_dat(
            post_dir / "residuals",
            ("solverInfo*.dat",),
            text_columns=True,
        )
        if r_arr is not None and r_names is not None:
            for idx, col in enumerate(r_names[1:], start=1):
                clean_col = _strip_unit_suffix(col)
                if clean_col.endswith(("_initial", "_final")):
                    _add_channel(
                        f"residual/{clean_col}",
                        r_arr[:, 0],
                        r_arr[:, idx],
                        raw_header=col,
                        source_file="postProcessing/residuals",
                        group="residuals",
                    )

        # 13. Parse solver, Slurm, and remesh logs
        log_res = parse_case_logs(
            root,
            solver=solver,
            p_max_iter=p_max_iter,
            courant_threshold=1.0,
            steady=(run_mode == "steady"),
        )
        warnings.extend(log_res.warnings)

        if len(log_res.times) > 0:
            if np.any(np.isfinite(log_res.courant_max)):
                _add_channel(
                    "solver/courant_max",
                    log_res.times,
                    log_res.courant_max,
                    source_file="solver.log",
                    group="solver",
                )
            if np.any(np.isfinite(log_res.courant_mean)):
                _add_channel(
                    "solver/courant_mean",
                    log_res.times,
                    log_res.courant_mean,
                    source_file="solver.log",
                    group="solver",
                )
            if np.any(np.isfinite(log_res.delta_t)):
                _add_channel(
                    "solver/deltaT",
                    log_res.times,
                    log_res.delta_t,
                    source_file="solver.log",
                    group="solver",
                )
            if np.any(np.isfinite(log_res.p_final_iterations)):
                _add_channel(
                    "solver/p_iters",
                    log_res.times,
                    log_res.p_final_iterations,
                    source_file="solver.log",
                    group="solver",
                )
            for field_name, res_vals in log_res.residuals_initial.items():
                if np.any(np.isfinite(res_vals)):
                    _add_channel(
                        f"log_residual/{field_name}_initial",
                        log_res.times,
                        res_vals,
                        source_file="solver.log",
                        group="residuals",
                    )
                    if f"residual/{field_name}_initial" not in channels:
                        _add_channel(
                            f"residual/{field_name}_initial",
                            log_res.times,
                            res_vals,
                            source_file="solver.log",
                            group="residuals",
                        )

        # 9. Part positions from [MOVE-*] MOTION_FILE / MOTION_COLUMN
        if run_mode != "steady" and crank_arr is not None and len(crank_arr) > 0:
            raw_t = crank_arr[:, 0]
            raw_th = crank_arr[:, 1]
            for sec in config.sections():
                if not sec.upper().startswith("MOVE-"):
                    continue
                motion_file = _get_setting(config, sec, "MOTION_FILE")
                motion_col = _get_setting(config, sec, "MOTION_COLUMN")
                if not motion_file or not motion_col:
                    continue
                mpath = (root / motion_file).resolve()
                if not mpath.is_file():
                    continue
                try:
                    with mpath.open("r", encoding="utf-8", errors="replace", newline="") as fh:
                        reader = csv.DictReader(fh)
                        rows = list(reader)
                    if not rows or motion_col not in rows[0]:
                        continue
                    if "theta" in rows[0]:
                        m_x = np.array([float(r["theta"]) for r in rows], dtype=np.float64)
                        m_y = np.array([float(r[motion_col]) for r in rows], dtype=np.float64)
                        order = np.argsort(m_x)
                        m_x, m_y = m_x[order], m_y[order]
                        query_th = np.mod(raw_th, 360.0) if np.max(m_x) <= 360.0 + 1e-6 else raw_th
                        pos_vals = np.interp(query_th, m_x, m_y)
                    elif "time" in rows[0]:
                        m_x = np.array([float(r["time"]) for r in rows], dtype=np.float64)
                        m_y = np.array([float(r[motion_col]) for r in rows], dtype=np.float64)
                        order = np.argsort(m_x)
                        m_x, m_y = m_x[order], m_y[order]
                        pos_vals = np.interp(raw_t, m_x, m_y)
                    else:
                        continue
                    _add_channel(
                        f"position/{sec}",
                        raw_t,
                        pos_vals,
                        source_file=mpath.name,
                        group="position",
                        unit_override=("length", "m"),
                    )
                except Exception as exc:
                    warnings.append(f"Failed to load motion for {sec} from {mpath}: {exc}")

        # Map event timestamps to theta_deg and cycle_idx for cyclic runs
        events: List[RunEvent] = log_res.events
        if run_mode == "cyclic":
            for ev in events:
                if ev.time_s is not None:
                    if crank_arr is not None:
                        ev_theta = float(np.interp(ev.time_s, crank_arr[:, 0], crank_arr[:, 1]))
                    else:
                        ev_theta = float(theta0 + 360.0 * freq * ev.time_s)
                    ev.theta_deg = ev_theta
                    phase = ev_theta - theta0
                    ev.cycle_idx = 0 if phase < -1e-9 else int(math.floor(phase / 360.0 + 1e-9)) + 1

        if log_res.remesh_segments:
            metadata["REMESH.SEGMENTS"] = " ".join(log_res.remesh_segments)

        case_name = str(summary_metrics.get("NAME") or _get_setting(config, "TITLES", "CASENAME") or root.name)
        job_name = str(summary_metrics.get("JOB") or (root.parent.parent.name if root.parent.name == "CASES" else ""))
        run_id = f"{job_name}/{case_name}" if job_name else case_name

        return TelemetryRun(
            run_id=run_id,
            name=case_name,
            source_path=str(root),
            source_type="cfd",
            run_mode=run_mode,
            channels=channels,
            metadata=metadata,
            summary_metrics=summary_metrics,
            events=events,
            warnings=warnings,
        )


def apply_motion_file_to_run(run: TelemetryRun, motion_file: Optional[str]) -> None:
    """Apply or reset part-position channels on an already-loaded ``TelemetryRun``.

    When ``motion_file`` is ``None``, any overridden ``position/*`` channels are
    removed and the original ``[MOVE-*]`` ``MOTION_FILE`` entries from the case
    setup (if any) are restored.
    """
    for k in [k for k in run.channels if k.startswith("position/")]:
        del run.channels[k]

    if run.run_mode == "steady":
        return

    ref_ch = run.channels.get("crank/theta")
    if ref_ch is None:
        for ch in run.channels.values():
            if ch.time_s is not None or ch.theta_deg is not None:
                ref_ch = ch
                break
    if ref_ch is None or (ref_ch.time_s is None and ref_ch.theta_deg is None):
        return

    raw_t = ref_ch.time_s
    raw_th = ref_ch.theta_deg
    cycle_idx = ref_ch.cycle_idx

    root = Path(run.source_path) if run.source_path else None
    config = configparser.ConfigParser()
    if root is not None:
        for cfg_name in ("internalSetup", "fullCaseSetupDict", "caseSetup"):
            cfg_path = root / cfg_name
            if cfg_path.is_file():
                try:
                    config.read(cfg_path, encoding="utf-8")
                    break
                except Exception:
                    pass

    def _interp_col(rows: List[Dict[str, str]], col: str) -> Optional[np.ndarray]:
        if not rows or col not in rows[0]:
            return None
        if "theta" in rows[0] and raw_th is not None:
            m_x = np.array([float(r["theta"]) for r in rows], dtype=np.float64)
            m_y = np.array([float(r[col]) for r in rows], dtype=np.float64)
            order = np.argsort(m_x)
            m_x, m_y = m_x[order], m_y[order]
            query_th = np.mod(raw_th, 360.0) if np.max(m_x) <= 360.0 + 1e-6 else raw_th
            return np.interp(query_th, m_x, m_y)
        if "time" in rows[0] and raw_t is not None:
            m_x = np.array([float(r["time"]) for r in rows], dtype=np.float64)
            m_y = np.array([float(r[col]) for r in rows], dtype=np.float64)
            order = np.argsort(m_x)
            m_x, m_y = m_x[order], m_y[order]
            return np.interp(raw_t, m_x, m_y)
        return None

    def _register(name: str, vals: np.ndarray, src_name: str) -> None:
        run.channels[name] = ChannelSeries(
            name=name,
            canonical_key=name,
            values_si=vals,
            dimension="length",
            source_unit="m",
            display_unit="m",
            time_s=raw_t,
            theta_deg=raw_th,
            cycle_idx=cycle_idx,
            iteration=None,
            source_file=src_name,
            group="position",
        )

    if motion_file is None:
        if root is None:
            return
        for sec in config.sections():
            if not sec.upper().startswith("MOVE-"):
                continue
            mf = _get_setting(config, sec, "MOTION_FILE")
            mc = _get_setting(config, sec, "MOTION_COLUMN")
            if not mf or not mc:
                continue
            mpath = (root / mf).resolve()
            if not mpath.is_file():
                continue
            with mpath.open("r", encoding="utf-8", errors="replace", newline="") as fh:
                rows = list(csv.DictReader(fh))
            vals = _interp_col(rows, mc)
            if vals is not None:
                _register(f"position/{sec}", vals, mpath.name)
        return

    mpath = Path(motion_file)
    if not mpath.is_file():
        return
    with mpath.open("r", encoding="utf-8", errors="replace", newline="") as fh:
        rows = list(csv.DictReader(fh))
    if not rows:
        return

    matched = False
    for sec in config.sections():
        if not sec.upper().startswith("MOVE-"):
            continue
        mc = _get_setting(config, sec, "MOTION_COLUMN")
        if mc and mc in rows[0]:
            vals = _interp_col(rows, mc)
            if vals is not None:
                _register(f"position/{sec}", vals, mpath.name)
                matched = True

    if not matched:
        for col in rows[0].keys():
            if col.lower() in ("time", "theta", ""):
                continue
            try:
                vals = _interp_col(rows, col)
            except ValueError:
                continue
            if vals is not None:
                _register(f"position/{col}", vals, mpath.name)


default_registry.register(InternalSetupLoader())
