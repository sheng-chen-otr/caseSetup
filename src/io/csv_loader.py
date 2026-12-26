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

"""CSV/TSV telemetry loader with multi-line header, unit parsing, and user-configurable mapping."""

from __future__ import annotations

import csv
from dataclasses import dataclass, field
import hashlib
import json
from pathlib import Path
import re
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

import numpy as np

from ..core.models import (
    VALID_RUN_MODES,
    VALID_SOURCE_TYPES,
    CanonicalAliasMap,
    ChannelSeries,
    TelemetryRun,
)
from ..core.units import display_to_si, get_unit_def, normalize_unit_symbol
from .base_loader import BaseDataLoader, default_registry

CSV_EXTENSIONS = {".csv", ".tsv"}

VALID_X_KINDS: Tuple[str, ...] = ("auto", "time", "theta_deg", "iteration")
VALID_LINE_STYLES: Tuple[str, ...] = ("solid", "dashed", "dotted", "dashdot")
VALID_MARKERS: Tuple[str, ...] = ("none", "o", "s", "t", "d", "+")

_INLINE_UNIT_RE = re.compile(r"^(?P<name>.+?)\s*[\[\(](?P<unit>[^\]\)]+)[\]\)]\s*$")

_TIME_HINTS = ("time", "t_s", "t [s]", "t(s)", "sec", "seconds", "timestamp")
_THETA_HINTS = ("theta", "crank", "ca", "cad", "angle", "deg", "crank_angle", "crankangle")
_ITER_HINTS = ("iter", "iteration", "step", "index", "sample")


@dataclass
class CsvColumnConfig:
    """User-configurable mapping for a single CSV Y column."""

    source_column: str
    channel_name: str = ""
    canonical_key: str = ""
    source_unit: str = ""
    dimension: str = ""
    enabled: bool = True
    invert: bool = False

    def __post_init__(self) -> None:
        if not self.channel_name:
            self.channel_name = self.source_column

    def to_dict(self) -> Dict[str, Any]:
        return {
            "source_column": self.source_column,
            "channel_name": self.channel_name,
            "canonical_key": self.canonical_key,
            "source_unit": self.source_unit,
            "dimension": self.dimension,
            "enabled": bool(self.enabled),
            "invert": bool(self.invert),
        }

    @classmethod
    def from_dict(cls, data: Dict[str, Any]) -> "CsvColumnConfig":
        return cls(
            source_column=str(data["source_column"]),
            channel_name=str(data.get("channel_name", data["source_column"])),
            canonical_key=str(data.get("canonical_key", "")),
            source_unit=str(data.get("source_unit", "")),
            dimension=str(data.get("dimension", "")),
            enabled=bool(data.get("enabled", True)),
            invert=bool(data.get("invert", False)),
        )


@dataclass
class CsvImportConfig:
    """Complete import specification for a CSV/TSV telemetry file."""

    delimiter: str = "auto"
    header_row: int = 0
    units_row: Optional[int] = None
    data_start_row: Optional[int] = None
    comment_prefix: str = "#"
    x_column: str = ""
    x_kind: str = "auto"
    x_unit: str = ""
    invert_x: bool = False
    run_name: str = ""
    source_type: str = "experimental"
    run_mode: str = "transient"
    line_style: str = "dashed"
    marker: str = "o"
    columns: List[CsvColumnConfig] = field(default_factory=list)

    def __post_init__(self) -> None:
        if self.x_kind not in VALID_X_KINDS:
            self.x_kind = "auto"
        if self.source_type not in VALID_SOURCE_TYPES:
            self.source_type = "experimental"
        if self.run_mode not in VALID_RUN_MODES:
            self.run_mode = "transient"
        if self.line_style not in VALID_LINE_STYLES:
            self.line_style = "dashed"
        if self.marker not in VALID_MARKERS:
            self.marker = "o"

    def to_dict(self) -> Dict[str, Any]:
        return {
            "delimiter": self.delimiter,
            "header_row": int(self.header_row),
            "units_row": int(self.units_row) if self.units_row is not None else None,
            "data_start_row": int(self.data_start_row) if self.data_start_row is not None else None,
            "comment_prefix": self.comment_prefix,
            "x_column": self.x_column,
            "x_kind": self.x_kind,
            "x_unit": self.x_unit,
            "invert_x": bool(self.invert_x),
            "run_name": self.run_name,
            "source_type": self.source_type,
            "run_mode": self.run_mode,
            "line_style": self.line_style,
            "marker": self.marker,
            "columns": [c.to_dict() for c in self.columns],
        }

    @classmethod
    def from_dict(cls, data: Dict[str, Any]) -> "CsvImportConfig":
        units_row = data.get("units_row")
        data_start_row = data.get("data_start_row")
        return cls(
            delimiter=str(data.get("delimiter", "auto")),
            header_row=int(data.get("header_row", 0)),
            units_row=int(units_row) if units_row is not None else None,
            data_start_row=int(data_start_row) if data_start_row is not None else None,
            comment_prefix=str(data.get("comment_prefix", "#")),
            x_column=str(data.get("x_column", "")),
            x_kind=str(data.get("x_kind", "auto")),
            x_unit=str(data.get("x_unit", "")),
            invert_x=bool(data.get("invert_x", False)),
            run_name=str(data.get("run_name", "")),
            source_type=str(data.get("source_type", "experimental")),
            run_mode=str(data.get("run_mode", "transient")),
            line_style=str(data.get("line_style", "dashed")),
            marker=str(data.get("marker", "o")),
            columns=[CsvColumnConfig.from_dict(c) for c in data.get("columns", [])],
        )


@dataclass
class CsvPreview:
    """Preview and auto-detected structure of a CSV/TSV file."""

    path: str
    detected_delimiter: str
    raw_lines: List[str]
    rows: List[List[str]]
    suggested_header_row: int
    suggested_units_row: Optional[int]
    suggested_data_start_row: int
    suggested_x_column: str
    suggested_x_kind: str
    suggested_x_unit: str
    detected_columns: List[CsvColumnConfig]


def _is_float(val: str) -> bool:
    s = val.strip()
    if not s:
        return False
    try:
        float(s)
        return True
    except ValueError:
        return False


def _row_numeric_fraction(row: Sequence[str]) -> float:
    non_empty = [c.strip() for c in row if c.strip() != ""]
    if not non_empty:
        return 0.0
    num = sum(1 for c in non_empty if _is_float(c))
    return num / len(non_empty)


def _strip_unit_brackets(token: str) -> str:
    s = token.strip()
    if len(s) >= 2 and ((s[0] == "[" and s[-1] == "]") or (s[0] == "(" and s[-1] == ")")):
        return s[1:-1].strip()
    return s


def _split_inline_unit(header: str) -> Tuple[str, str]:
    """Extract `(clean_name, unit)` from headers like `'Pressure [bar]'` or `'T (K)'`."""
    m = _INLINE_UNIT_RE.match(header.strip())
    if not m:
        return header.strip(), ""
    return m.group("name").strip(), m.group("unit").strip()


def _try_resolve_unit(unit_str: str, dimension: str = "") -> Tuple[str, str, bool]:
    """Try to resolve a unit string against the unit registry.

    Returns `(normalized_symbol, dimension, verified)`.
    """
    clean = _strip_unit_brackets(unit_str)
    if not clean or clean in {"-", "—", "1", "none", "unitless", "dimensionless"}:
        return "", dimension or "dimensionless", False
    try:
        udef = get_unit_def(clean, dimension=dimension or None)
        return udef.symbol, udef.dimension, True
    except ValueError:
        return clean, dimension or "dimensionless", False


def _detect_delimiter(lines: Sequence[str], requested: str = "auto") -> str:
    if requested and requested != "auto":
        if requested == "whitespace":
            return "whitespace"
        if requested == "\\t":
            return "\t"
        return requested

    sample = [ln for ln in lines if ln.strip()][:20]
    if not sample:
        return ","

    candidates = [",", "\t", ";"]
    best_delim = ","
    best_score = -1.0
    for delim in candidates:
        counts = [ln.count(delim) for ln in sample]
        non_zero = [c for c in counts if c > 0]
        if not non_zero:
            continue
        # Favor delimiters with consistent positive counts across lines
        avg = sum(non_zero) / len(non_zero)
        consistency = len(non_zero) / len(sample)
        score = avg * consistency
        if score > best_score:
            best_score = score
            best_delim = delim

    if best_score <= 0:
        return "whitespace"
    return best_delim


def _split_row(line: str, delimiter: str) -> List[str]:
    if delimiter == "whitespace":
        return line.strip().split()
    return next(csv.reader([line], delimiter=delimiter))


def _guess_x_kind(col_name: str, unit_str: str) -> Tuple[str, str]:
    low = col_name.lower().strip()
    u_sym, u_dim, u_ok = _try_resolve_unit(unit_str)

    if u_ok and u_dim == "time":
        return "time", u_sym
    if u_ok and u_dim == "angle":
        return "theta_deg", u_sym

    if any(h in low for h in _THETA_HINTS):
        return "theta_deg", u_sym if (u_ok and u_dim == "angle") else "deg"
    if any(h in low for h in _ITER_HINTS):
        return "iteration", ""
    if any(h in low for h in _TIME_HINTS) or low == "t":
        return "time", u_sym if (u_ok and u_dim == "time") else "s"
    return "time", "s"


def _guess_canonical_key(col_name: str, alias_map: CanonicalAliasMap) -> str:
    resolved = alias_map.resolve(col_name)
    if resolved != col_name:
        return resolved
    low = col_name.lower().strip()
    heuristics = (
        (("pressure", "p_cyl", "p_gas", "pcyl"), "gas.pressure"),
        (("temperature", "temp", "t_cyl", "t_gas", "tcyl"), "gas.temperature"),
        (("density", "rho"), "gas.density"),
        (("mass",), "gas.mass"),
        (("volume", "vol"), "gas.volume"),
        (("torque",), "crank.torque_gas"),
        (("power",), "crank.power_elec"),
        (("omega", "rpm", "speed"), "crank.omega"),
    )
    for tokens, key in heuristics:
        if any(tok == low or tok in low for tok in tokens):
            return key
    return ""


def _read_non_comment_lines(
    path: Path,
    *,
    comment_prefix: str = "#",
    max_lines: Optional[int] = None,
) -> List[str]:
    lines: List[str] = []
    with path.open("r", encoding="utf-8-sig", errors="replace") as fh:
        for raw in fh:
            stripped = raw.strip()
            if not stripped:
                continue
            if comment_prefix and stripped.startswith(comment_prefix):
                continue
            lines.append(raw.rstrip("\r\n"))
            if max_lines is not None and len(lines) >= max_lines:
                break
    return lines


def inspect_csv_preview(
    source: Union[str, Path],
    *,
    max_rows: int = 25,
    delimiter: str = "auto",
    comment_prefix: str = "#",
    header_row: Optional[int] = None,
    units_row: Optional[int] = None,
    alias_map: Optional[CanonicalAliasMap] = None,
) -> CsvPreview:
    """Inspect a CSV/TSV file and auto-detect delimiter, multi-line headers, units, and X-axis."""
    path = Path(source)
    raw_lines = _read_non_comment_lines(path, comment_prefix=comment_prefix, max_lines=max_rows)
    delim = _detect_delimiter(raw_lines, requested=delimiter)
    rows = [_split_row(ln, delim) for ln in raw_lines]

    # Find first row that is predominantly numeric -> data_start_row
    data_start = len(rows)
    for idx, row in enumerate(rows):
        if len(row) >= 2 and _row_numeric_fraction(row) >= 0.7:
            data_start = idx
            break

    # Determine header_row and optional units_row
    if header_row is not None:
        hdr_idx = header_row
    elif data_start == 0:
        hdr_idx = -1
    elif data_start == 1:
        hdr_idx = 0
    else:
        # Multi-line header: check if row right before data looks like a units row
        cand_units = rows[data_start - 1]
        unit_hits = sum(1 for cell in cand_units if _try_resolve_unit(cell)[2])
        if unit_hits >= max(1, len(cand_units) // 3) and data_start >= 2:
            hdr_idx = data_start - 2
            if units_row is None:
                units_row = data_start - 1
        else:
            hdr_idx = data_start - 1

    # Extract column names and units
    ncols = max((len(r) for r in rows[data_start : data_start + 5]), default=0)
    if ncols == 0 and 0 <= hdr_idx < len(rows):
        ncols = len(rows[hdr_idx])

    raw_headers: List[str] = []
    if 0 <= hdr_idx < len(rows):
        raw_headers = [c.strip() for c in rows[hdr_idx]]
    while len(raw_headers) < ncols:
        raw_headers.append(f"col_{len(raw_headers)}")

    row_units: List[str] = []
    if units_row is not None and 0 <= units_row < len(rows):
        row_units = [c.strip() for c in rows[units_row]]
    while len(row_units) < len(raw_headers):
        row_units.append("")

    amap = alias_map or CanonicalAliasMap()
    col_configs: List[CsvColumnConfig] = []
    x_col = raw_headers[0] if raw_headers else ""
    x_kind = "time"
    x_unit = "s"

    # Find best X column candidate (default to column 0)
    for idx, raw_hdr in enumerate(raw_headers):
        clean_name, inline_unit = _split_inline_unit(raw_hdr)
        unit_tok = row_units[idx] or inline_unit
        if idx == 0:
            x_col = clean_name or raw_hdr
            x_kind, x_unit = _guess_x_kind(x_col, unit_tok)
        u_sym, u_dim, _ = _try_resolve_unit(unit_tok)
        canon = _guess_canonical_key(clean_name or raw_hdr, amap)
        col_configs.append(
            CsvColumnConfig(
                source_column=raw_hdr,
                channel_name=clean_name or raw_hdr,
                canonical_key=canon,
                source_unit=u_sym,
                dimension=u_dim if u_sym else "",
                enabled=True,
            )
        )

    return CsvPreview(
        path=str(path),
        detected_delimiter=delim,
        raw_lines=raw_lines,
        rows=rows,
        suggested_header_row=hdr_idx,
        suggested_units_row=units_row,
        suggested_data_start_row=data_start,
        suggested_x_column=x_col,
        suggested_x_kind=x_kind,
        suggested_x_unit=x_unit,
        detected_columns=col_configs,
    )


def _convert_x_axis(
    raw_x: np.ndarray,
    x_kind: str,
    x_unit: str,
) -> Tuple[Optional[np.ndarray], Optional[np.ndarray], Optional[np.ndarray]]:
    """Convert raw X array into `(time_s, theta_deg, iteration)` tuple."""
    if x_kind == "iteration":
        return None, None, np.rint(raw_x).astype(np.int64)

    if x_kind == "theta_deg":
        u_sym, u_dim, u_ok = _try_resolve_unit(x_unit or "deg", dimension="angle")
        if u_ok and u_dim == "angle":
            rad = np.asarray(display_to_si(raw_x, u_sym, dimension="angle"), dtype=np.float64)
            theta_deg = np.degrees(rad)
        else:
            theta_deg = raw_x.astype(np.float64)
        return None, theta_deg, None

    # Default: time
    u_sym, u_dim, u_ok = _try_resolve_unit(x_unit or "s", dimension="time")
    if u_ok and u_dim == "time":
        time_s = np.asarray(display_to_si(raw_x, u_sym, dimension="time"), dtype=np.float64)
    else:
        time_s = raw_x.astype(np.float64)
    return time_s, None, None


class CsvDataLoader(BaseDataLoader):
    """Data loader for external CSV/TSV simulation or experimental telemetry files."""

    name: str = "csv"
    priority: int = 50

    def can_load(self, source: Union[str, Path]) -> bool:
        path = Path(source)
        return path.is_file() and path.suffix.lower() in CSV_EXTENSIONS

    def load(
        self,
        source: Union[str, Path],
        alias_map: Optional[CanonicalAliasMap] = None,
        config: Optional[CsvImportConfig] = None,
    ) -> TelemetryRun:
        path = Path(source)
        if not path.is_file():
            raise FileNotFoundError(f"CSV file not found: {path}")

        amap = alias_map or CanonicalAliasMap()
        if config is None:
            preview = inspect_csv_preview(path, alias_map=amap)
            config = CsvImportConfig(
                delimiter=preview.detected_delimiter,
                header_row=preview.suggested_header_row,
                units_row=preview.suggested_units_row,
                data_start_row=preview.suggested_data_start_row,
                x_column=preview.suggested_x_column,
                x_kind=preview.suggested_x_kind,
                x_unit=preview.suggested_x_unit,
                run_name=path.stem,
                columns=preview.detected_columns,
            )

        raw_lines = _read_non_comment_lines(path, comment_prefix=config.comment_prefix)
        delim = _detect_delimiter(raw_lines, requested=config.delimiter)
        rows = [_split_row(ln, delim) for ln in raw_lines]

        if not rows:
            raise ValueError(f"CSV file is empty: {path}")

        hdr_idx = config.header_row
        units_idx = config.units_row
        if config.data_start_row is not None:
            data_start = config.data_start_row
        else:
            after_hdr = max(hdr_idx, units_idx if units_idx is not None else -1) + 1
            data_start = after_hdr
            while data_start < len(rows) and _row_numeric_fraction(rows[data_start]) < 0.7:
                data_start += 1

        if data_start >= len(rows):
            raise ValueError(f"No numeric data rows found in CSV file: {path}")

        ncols = max(len(rows[data_start]), len(rows[hdr_idx]) if 0 <= hdr_idx < len(rows) else 0)
        raw_headers: List[str] = []
        if 0 <= hdr_idx < len(rows):
            raw_headers = [c.strip() for c in rows[hdr_idx]]
        while len(raw_headers) < ncols:
            raw_headers.append(f"col_{len(raw_headers)}")

        row_units: List[str] = []
        if units_idx is not None and 0 <= units_idx < len(rows):
            row_units = [c.strip() for c in rows[units_idx]]
        while len(row_units) < len(raw_headers):
            row_units.append("")

        # Parse numeric data rows
        numeric_rows: List[List[float]] = []
        for row in rows[data_start:]:
            if len(row) < 2:
                continue
            vals: List[float] = []
            valid_count = 0
            for idx in range(len(raw_headers)):
                tok = row[idx].strip() if idx < len(row) else ""
                if _is_float(tok):
                    vals.append(float(tok))
                    valid_count += 1
                else:
                    vals.append(float("nan"))
            if valid_count > 0:
                numeric_rows.append(vals)

        if not numeric_rows:
            raise ValueError(f"Could not parse any numeric rows from CSV file: {path}")

        data = np.asarray(numeric_rows, dtype=np.float64)

        # Resolve X-axis column index
        clean_names = [_split_inline_unit(h)[0] or h for h in raw_headers]
        x_idx = 0
        if config.x_column:
            if config.x_column in raw_headers:
                x_idx = raw_headers.index(config.x_column)
            elif config.x_column in clean_names:
                x_idx = clean_names.index(config.x_column)

        x_kind = config.x_kind
        x_unit = config.x_unit
        if x_kind == "auto":
            _, inline_u = _split_inline_unit(raw_headers[x_idx])
            x_kind, detected_u = _guess_x_kind(clean_names[x_idx], row_units[x_idx] or inline_u)
            if not x_unit:
                x_unit = detected_u

        raw_x = data[:, x_idx]
        valid_x_mask = np.isfinite(raw_x)
        data = data[valid_x_mask]
        raw_x = data[:, x_idx]

        if config.invert_x and len(raw_x) > 0:
            x_min = float(np.min(raw_x))
            x_max = float(np.max(raw_x))
            raw_x = ((x_min + x_max) - raw_x)[::-1]
            data = data[::-1]

        time_s, theta_deg, iteration = _convert_x_axis(raw_x, x_kind, x_unit)

        # Build column config lookup
        col_map: Dict[str, CsvColumnConfig] = {}
        for cc in config.columns:
            col_map[cc.source_column] = cc
            col_map[cc.channel_name] = cc

        channels: Dict[str, ChannelSeries] = {}
        warnings: List[str] = []

        for idx, raw_hdr in enumerate(raw_headers):
            if idx == x_idx:
                continue
            clean_name, inline_unit = _split_inline_unit(raw_hdr)
            clean_name = clean_name or raw_hdr

            cc = col_map.get(raw_hdr) or col_map.get(clean_name)
            if cc is not None and not cc.enabled:
                continue

            ch_name = cc.channel_name if cc is not None else clean_name
            canon_key = (
                cc.canonical_key
                if (cc is not None and cc.canonical_key)
                else (_guess_canonical_key(ch_name, amap) or amap.resolve(ch_name))
            )
            unit_input = (cc.source_unit if (cc is not None and cc.source_unit) else (row_units[idx] or inline_unit))
            dim_input = cc.dimension if (cc is not None and cc.dimension) else ""

            u_sym, u_dim, u_verified = _try_resolve_unit(unit_input, dimension=dim_input)
            raw_y = data[:, idx]
            if cc is not None and cc.invert:
                raw_y = -raw_y

            if u_verified and u_sym:
                values_si = np.asarray(display_to_si(raw_y, u_sym, dimension=u_dim), dtype=np.float64)
                src_unit = u_sym
                disp_unit = u_sym
            else:
                values_si = raw_y.astype(np.float64)
                src_unit = "1"
                disp_unit = "1"
                u_dim = "dimensionless"
                u_verified = False

            # Avoid duplicate channel keys
            unique_name = ch_name
            suffix = 2
            while unique_name in channels:
                unique_name = f"{ch_name}_{suffix}"
                suffix += 1

            channels[unique_name] = ChannelSeries(
                name=unique_name,
                canonical_key=canon_key or unique_name,
                dimension=u_dim,
                source_unit=src_unit,
                display_unit=disp_unit,
                time_s=time_s.copy() if time_s is not None else None,
                theta_deg=theta_deg.copy() if theta_deg is not None else None,
                cycle_idx=None,
                iteration=iteration.copy() if iteration is not None else None,
                values_si=values_si,
                unit_verified=u_verified,
                source_file=str(path),
                group="csv",
            )

        digest = hashlib.sha1(str(path.resolve()).encode("utf-8")).hexdigest()[:10]
        run_id = f"csv_{path.stem}_{digest}"
        run_name = config.run_name.strip() or path.stem

        return TelemetryRun(
            run_id=run_id,
            name=run_name,
            source_path=str(path),
            source_type=config.source_type,
            run_mode=config.run_mode,
            channels=channels,
            metadata={
                "loader": self.name,
                "csv_import_config": json.dumps(config.to_dict()),
            },
            warnings=warnings,
        )


default_registry.register(CsvDataLoader())
