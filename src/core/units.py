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

"""Unit registry, affine SI conversions, presets, and automatic inference.

All internal numeric arrays are stored in SI base units (`float64` NumPy).
Display conversions use lightweight affine transforms (`y_disp = y_si * scale + offset`)
so render loops stay allocation-light and 60-FPS friendly.
"""

from __future__ import annotations

from dataclasses import dataclass
import math
import re
from typing import Dict, List, Optional, Tuple, Union

import numpy as np

NumericLike = Union[float, int, np.ndarray]


@dataclass(frozen=True)
class UnitDef:
    """Definition of a physical unit relative to its dimension's SI base unit.

    Conversion formulas:
        y_disp = y_si * scale_from_si + offset_from_si
        y_si   = (y_disp - offset_from_si) / scale_from_si
    """

    symbol: str
    dimension: str
    scale_from_si: float
    offset_from_si: float = 0.0
    aliases: Tuple[str, ...] = ()


@dataclass(frozen=True)
class InferredUnit:
    """Result of automatic unit inference for a telemetry channel."""

    dimension: str
    source_unit: str
    display_unit: str
    verified: bool
    reason: str


def _build_registry() -> Dict[str, Dict[str, UnitDef]]:
    """Construct the canonical unit registry grouped by dimension."""
    defs: List[UnitDef] = [
        # Pressure (SI: Pa)
        UnitDef("Pa", "pressure", 1.0, aliases=("pa",)),
        UnitDef("kPa", "pressure", 1e-3, aliases=("kpa",)),
        UnitDef("MPa", "pressure", 1e-6, aliases=("mpa",)),
        UnitDef("bar", "pressure", 1e-5, aliases=("bara",)),
        UnitDef("mbar", "pressure", 1e-2),
        UnitDef("psi", "pressure", 1.0 / 6894.757293168, aliases=("psia",)),
        UnitDef("atm", "pressure", 1.0 / 101325.0),
        # Kinematic pressure (SI: m²/s²)
        UnitDef("m²/s²", "kinematic_pressure", 1.0, aliases=("m2/s2", "m^2/s^2")),
        # Temperature (SI: K)
        UnitDef("K", "temperature", 1.0, aliases=("degK", "deg K")),
        UnitDef("°C", "temperature", 1.0, -273.15, aliases=("C", "degC", "deg C", "℃")),
        UnitDef("°F", "temperature", 1.8, -459.67, aliases=("F", "degF", "deg F", "℉")),
        UnitDef("°R", "temperature", 1.8, 0.0, aliases=("R", "degR", "deg R")),
        # Volume (SI: m³)
        UnitDef("m³", "volume", 1.0, aliases=("m3", "m^3")),
        UnitDef("cm³", "volume", 1e6, aliases=("cm3", "cm^3", "cc")),
        UnitDef("L", "volume", 1e3, aliases=("l",)),
        UnitDef("mL", "volume", 1e6, aliases=("ml",)),
        UnitDef("in³", "volume", 1.0 / 1.6387064e-5, aliases=("in3", "in^3")),
        # Length (SI: m)
        UnitDef("m", "length", 1.0),
        UnitDef("mm", "length", 1e3),
        UnitDef("cm", "length", 1e2),
        UnitDef("km", "length", 1e-3),
        UnitDef("in", "length", 1.0 / 0.0254, aliases=("inch", "inches")),
        UnitDef("ft", "length", 1.0 / 0.3048, aliases=("feet", "foot")),
        # Area (SI: m²)
        UnitDef("m²", "area", 1.0, aliases=("m2", "m^2")),
        UnitDef("cm²", "area", 1e4, aliases=("cm2", "cm^2")),
        UnitDef("mm²", "area", 1e6, aliases=("mm2", "mm^2")),
        UnitDef("in²", "area", 1.0 / 0.00064516, aliases=("in2", "in^2")),
        # Velocity (SI: m/s)
        UnitDef("m/s", "velocity", 1.0, aliases=("m s^-1",)),
        UnitDef("mm/s", "velocity", 1e3),
        UnitDef("km/h", "velocity", 3.6, aliases=("kph",)),
        UnitDef("ft/s", "velocity", 1.0 / 0.3048, aliases=("fps",)),
        # Angular velocity (SI: rad/s)
        UnitDef("rad/s", "angular_velocity", 1.0, aliases=("rad s^-1",)),
        UnitDef("RPM", "angular_velocity", 60.0 / (2.0 * math.pi), aliases=("rpm", "rev/min")),
        UnitDef("Hz", "angular_velocity", 1.0 / (2.0 * math.pi), aliases=("hz", "rev/s")),
        UnitDef("deg/s", "angular_velocity", 180.0 / math.pi, aliases=("°/s",)),
        # Frequency (SI: Hz)
        UnitDef("Hz", "frequency", 1.0, aliases=("hz", "s^-1")),
        UnitDef("RPM", "frequency", 60.0, aliases=("rpm",)),
        UnitDef("rad/s", "frequency", 2.0 * math.pi),
        # Angle (SI: rad)
        UnitDef("rad", "angle", 1.0),
        UnitDef("deg", "angle", 180.0 / math.pi, aliases=("°", "degree", "degrees")),
        # Time (SI: s)
        UnitDef("s", "time", 1.0, aliases=("sec",)),
        UnitDef("ms", "time", 1e3, aliases=("msec",)),
        UnitDef("us", "time", 1e6, aliases=("µs", "usec")),
        UnitDef("min", "time", 1.0 / 60.0),
        UnitDef("h", "time", 1.0 / 3600.0, aliases=("hr", "hrs", "hour", "hours")),
        # Mass (SI: kg)
        UnitDef("kg", "mass", 1.0),
        UnitDef("g", "mass", 1e3),
        UnitDef("mg", "mass", 1e6),
        UnitDef("lbm", "mass", 1.0 / 0.45359237, aliases=("lb",)),
        # Mass flow (SI: kg/s)
        UnitDef("kg/s", "mass_flow", 1.0),
        UnitDef("g/s", "mass_flow", 1e3),
        UnitDef("kg/h", "mass_flow", 3600.0, aliases=("kg/hr",)),
        UnitDef("lbm/s", "mass_flow", 1.0 / 0.45359237, aliases=("lb/s",)),
        # Volume flow (SI: m³/s)
        UnitDef("m³/s", "volume_flow", 1.0, aliases=("m3/s", "m^3/s")),
        UnitDef("L/s", "volume_flow", 1e3, aliases=("l/s",)),
        UnitDef("L/min", "volume_flow", 6e4, aliases=("LPM", "lpm", "l/min")),
        UnitDef("cm³/s", "volume_flow", 1e6, aliases=("cm3/s", "cc/s")),
        UnitDef("cfm", "volume_flow", 60.0 / 0.028316846592, aliases=("ft³/min", "ft3/min")),
        # Density (SI: kg/m³)
        UnitDef("kg/m³", "density", 1.0, aliases=("kg/m3", "kg/m^3")),
        UnitDef("g/cm³", "density", 1e-3, aliases=("g/cm3", "g/cc")),
        UnitDef("g/L", "density", 1.0, aliases=("g/l",)),
        UnitDef("lbm/ft³", "density", 0.06242796057614461, aliases=("lbm/ft3", "lb/ft3")),
        # Force (SI: N)
        UnitDef("N", "force", 1.0),
        UnitDef("kN", "force", 1e-3),
        UnitDef("mN", "force", 1e3),
        UnitDef("lbf", "force", 1.0 / 4.4482216152605),
        # Torque (SI: N·m)
        UnitDef("N·m", "torque", 1.0, aliases=("Nm", "N*m", "N m", "N-m")),
        UnitDef("kN·m", "torque", 1e-3, aliases=("kNm", "kN*m", "kN m")),
        UnitDef("mN·m", "torque", 1e3, aliases=("mNm", "mN*m", "mN m")),
        UnitDef("lbf·ft", "torque", 1.0 / 1.3558179483314004, aliases=("ft-lbf", "ft·lbf", "lb-ft", "lbf-ft")),
        # Power (SI: W)
        UnitDef("W", "power", 1.0),
        UnitDef("kW", "power", 1e-3),
        UnitDef("MW", "power", 1e-6),
        UnitDef("mW", "power", 1e3),
        UnitDef("hp", "power", 1.0 / 745.6998715822702),
        UnitDef("BTU/h", "power", 3.412141633127942, aliases=("BTU/hr",)),
        # Energy (SI: J)
        UnitDef("J", "energy", 1.0),
        UnitDef("kJ", "energy", 1e-3),
        UnitDef("MJ", "energy", 1e-6),
        UnitDef("mJ", "energy", 1e3),
        UnitDef("Wh", "energy", 1.0 / 3600.0),
        UnitDef("kWh", "energy", 1.0 / 3.6e6),
        UnitDef("BTU", "energy", 1.0 / 1055.05585262),
        # Heat flux (SI: W/m²)
        UnitDef("W/m²", "heat_flux", 1.0, aliases=("W/m2", "W/m^2")),
        UnitDef("kW/m²", "heat_flux", 1e-3, aliases=("kW/m2", "kW/m^2")),
        # Turbulence / transport quantities
        UnitDef("m²/s²", "turbulent_kinetic_energy", 1.0, aliases=("m2/s2", "m^2/s^2")),
        UnitDef("1/s", "specific_dissipation_rate", 1.0, aliases=("s^-1", "s-1")),
        UnitDef("m²/s³", "dissipation_rate", 1.0, aliases=("m2/s3", "m^2/s^3")),
        UnitDef("m²/s", "kinematic_viscosity", 1.0, aliases=("m2/s", "m^2/s")),
        UnitDef("Pa·s", "dynamic_viscosity", 1.0, aliases=("Pa*s", "Pa s")),
        UnitDef("mPa·s", "dynamic_viscosity", 1e3, aliases=("mPa*s", "cP")),
        UnitDef("kg/(m·s)", "thermal_diffusivity_mass", 1.0, aliases=("kg/(m*s)", "kg/m/s")),
        # Rotational inertia (SI: kg·m²)
        UnitDef("kg·m²", "inertia", 1.0, aliases=("kg*m2", "kg m2", "kg m^2")),
        # Dimensionless (SI: -)
        UnitDef("-", "dimensionless", 1.0, aliases=("dimensionless", "1", "")),
        UnitDef("%", "dimensionless", 100.0, aliases=("percent",)),
    ]
    registry: Dict[str, Dict[str, UnitDef]] = {}
    for unit_def in defs:
        registry.setdefault(unit_def.dimension, {})[unit_def.symbol] = unit_def
    return registry


UNIT_REGISTRY: Dict[str, Dict[str, UnitDef]] = _build_registry()

# Primary dimension when resolving an ambiguous symbol without an explicit dimension.
_PRIMARY_DIMENSION_FOR_SYMBOL: Dict[str, str] = {
    "RPM": "angular_velocity",
    "rpm": "angular_velocity",
    "rev/min": "angular_velocity",
    "Hz": "frequency",
    "hz": "frequency",
    "s^-1": "frequency",
    "rad/s": "angular_velocity",
    "m²/s²": "kinematic_pressure",
    "m2/s2": "kinematic_pressure",
    "m^2/s^2": "kinematic_pressure",
}


def _build_alias_index() -> Tuple[Dict[Tuple[str, str], UnitDef], Dict[str, List[UnitDef]]]:
    by_dim_and_key: Dict[Tuple[str, str], UnitDef] = {}
    by_key: Dict[str, List[UnitDef]] = {}
    for dim, units in UNIT_REGISTRY.items():
        for unit_def in units.values():
            keys = (unit_def.symbol,) + unit_def.aliases
            for key in keys:
                k_clean = key.strip()
                by_dim_and_key[(dim, k_clean)] = unit_def
                by_dim_and_key[(dim, k_clean.lower())] = unit_def
                by_key.setdefault(k_clean, [])
                if unit_def not in by_key[k_clean]:
                    by_key[k_clean].append(unit_def)
                k_low = k_clean.lower()
                by_key.setdefault(k_low, [])
                if unit_def not in by_key[k_low]:
                    by_key[k_low].append(unit_def)
    return by_dim_and_key, by_key


_BY_DIM_AND_KEY, _BY_KEY = _build_alias_index()

SI_BASE_UNITS: Dict[str, str] = {
    dim: next(iter(units.values())).symbol for dim, units in UNIT_REGISTRY.items()
}

UNIT_PRESETS: Dict[str, Dict[str, str]] = {
    "SI Base": dict(SI_BASE_UNITS),
    "Engine Metric": {
        "pressure": "bar",
        "kinematic_pressure": "m²/s²",
        "temperature": "°C",
        "volume": "cm³",
        "length": "mm",
        "area": "cm²",
        "velocity": "m/s",
        "angular_velocity": "RPM",
        "frequency": "Hz",
        "angle": "deg",
        "time": "s",
        "mass": "g",
        "mass_flow": "g/s",
        "volume_flow": "L/min",
        "density": "kg/m³",
        "force": "N",
        "torque": "N·m",
        "power": "W",
        "energy": "J",
        "heat_flux": "W/m²",
        "dimensionless": "-",
    },
    "Imperial": {
        "pressure": "psi",
        "kinematic_pressure": "m²/s²",
        "temperature": "°F",
        "volume": "in³",
        "length": "in",
        "area": "in²",
        "velocity": "ft/s",
        "angular_velocity": "RPM",
        "frequency": "Hz",
        "angle": "deg",
        "time": "s",
        "mass": "lbm",
        "mass_flow": "lbm/s",
        "volume_flow": "cfm",
        "density": "lbm/ft³",
        "force": "lbf",
        "torque": "lbf·ft",
        "power": "hp",
        "energy": "BTU",
        "heat_flux": "W/m²",
        "dimensionless": "-",
    },
}


def get_unit_def(symbol: str, dimension: Optional[str] = None) -> UnitDef:
    """Resolve a unit symbol or alias to its canonical `UnitDef`."""
    clean = symbol.strip()
    if dimension is not None:
        hit = _BY_DIM_AND_KEY.get((dimension, clean)) or _BY_DIM_AND_KEY.get((dimension, clean.lower()))
        if hit is not None:
            return hit
        raise ValueError(f"Unit {symbol!r} is not compatible with dimension {dimension!r}")

    candidates = _BY_KEY.get(clean) or _BY_KEY.get(clean.lower())
    if not candidates:
        raise ValueError(f"Unknown unit symbol: {symbol!r}")
    if len(candidates) == 1:
        return candidates[0]
    preferred_dim = _PRIMARY_DIMENSION_FOR_SYMBOL.get(clean) or _PRIMARY_DIMENSION_FOR_SYMBOL.get(clean.lower())
    if preferred_dim is not None:
        for cand in candidates:
            if cand.dimension == preferred_dim:
                return cand
    return candidates[0]


def is_known_unit(symbol: str) -> bool:
    """Return True if `symbol` matches any known unit or alias."""
    clean = symbol.strip()
    return clean in _BY_KEY or clean.lower() in _BY_KEY


def normalize_unit_symbol(symbol: str, dimension: Optional[str] = None) -> str:
    """Return the canonical symbol for `symbol`."""
    return get_unit_def(symbol, dimension=dimension).symbol


def compatible_units(dimension: str) -> List[str]:
    """Return all canonical unit symbols registered for `dimension`."""
    if dimension not in UNIT_REGISTRY:
        raise ValueError(f"Unknown dimension: {dimension!r}")
    return list(UNIT_REGISTRY[dimension].keys())


def preset_unit_for_dimension(preset_name: str, dimension: str) -> Optional[str]:
    """Return the target display unit for `dimension` in `preset_name`, or None."""
    preset = UNIT_PRESETS.get(preset_name)
    if preset is None:
        raise ValueError(f"Unknown unit preset: {preset_name!r}")
    return preset.get(dimension)


def si_to_display(
    values_si: NumericLike,
    display_unit: str,
    dimension: Optional[str] = None,
) -> Union[np.ndarray, float]:
    """Convert SI values to `display_unit` using `y_disp = y_si * scale + offset`."""
    udef = get_unit_def(display_unit, dimension=dimension)
    if isinstance(values_si, np.ndarray):
        if udef.scale_from_si == 1.0 and udef.offset_from_si == 0.0:
            return values_si.astype(np.float64, copy=False)
        return values_si.astype(np.float64, copy=False) * udef.scale_from_si + udef.offset_from_si
    return float(values_si) * udef.scale_from_si + udef.offset_from_si


def display_to_si(
    values_disp: NumericLike,
    source_unit: str,
    dimension: Optional[str] = None,
) -> Union[np.ndarray, float]:
    """Convert values from `source_unit` into SI base units."""
    udef = get_unit_def(source_unit, dimension=dimension)
    if isinstance(values_disp, np.ndarray):
        arr = values_disp.astype(np.float64, copy=False)
        if udef.scale_from_si == 1.0 and udef.offset_from_si == 0.0:
            return arr.copy()
        return (arr - udef.offset_from_si) / udef.scale_from_si
    return (float(values_disp) - udef.offset_from_si) / udef.scale_from_si


def convert(
    values: NumericLike,
    from_unit: str,
    to_unit: str,
    dimension: Optional[str] = None,
) -> Union[np.ndarray, float]:
    """Convert values between two compatible units."""
    src = get_unit_def(from_unit, dimension=dimension)
    dst = get_unit_def(to_unit, dimension=src.dimension)
    if src.dimension != dst.dimension:
        raise ValueError(
            f"Cannot convert from {src.symbol!r} ({src.dimension}) to {dst.symbol!r} ({dst.dimension})"
        )
    si_vals = display_to_si(values, src.symbol, dimension=src.dimension)
    return si_to_display(si_vals, dst.symbol, dimension=dst.dimension)


def renormalize_source_unit(
    values_si: np.ndarray,
    old_source_unit: str,
    new_source_unit: str,
    old_dimension: Optional[str] = None,
    new_dimension: Optional[str] = None,
) -> Tuple[np.ndarray, UnitDef]:
    """Re-interpret an array's original source unit and re-normalize to SI.

    Recovers the original raw numbers using `old_source_unit`, then converts
    those raw numbers to SI under `new_source_unit` (allowing both same-dimension
    fixes like `bar` -> `kPa` and cross-dimension re-interpretations).
    """
    old_def = get_unit_def(old_source_unit, dimension=old_dimension)
    new_def = get_unit_def(new_source_unit, dimension=new_dimension)
    raw = si_to_display(values_si, old_def.symbol, dimension=old_def.dimension)
    re_si = display_to_si(raw, new_def.symbol, dimension=new_def.dimension)
    return np.asarray(re_si, dtype=np.float64), new_def


# ---------------------------------------------------------------------------
# Automatic 4-Tier Unit Inference
# ---------------------------------------------------------------------------

COMPRESSIBLE_SOLVERS = frozenset(
    {
        "rhopimplefoam",
        "rhosimplefoam",
        "buoyantsimplefoam",
        "buoyantpimplefoam",
        "sonicfoam",
    }
)

INCOMPRESSIBLE_SOLVERS = frozenset(
    {
        "pimplefoam",
        "simplefoam",
        "icofoam",
        "buoyantboussinesqsimplefoam",
        "buoyantboussinesqpimplefoam",
    }
)

_OPENFOAM_OPS = frozenset(
    {
        "volaverage",
        "areaaverage",
        "volintegrate",
        "areaintegrate",
        "sum",
        "mag",
        "min",
        "max",
        "weightedaverage",
        "absweightedaverage",
        "weightedsum",
    }
)

# Priority 1 explicit header unit patterns:
# - `Name [bar]`
# - `Name (C)` (requires whitespace before `(` so `volAverage(p)` is NOT matched)
_BRACKET_UNIT_RE = re.compile(r"\[([^\[\]]+)\]\s*$")
_PAREN_UNIT_RE = re.compile(r"\s+\(([^()]+)\)\s*$")
_OF_OP_RE = re.compile(r"^([A-Za-z_][A-Za-z0-9_]*)\(([^()]+)\)(?:_([XYZ0-9]+))?$")


def _extract_explicit_unit(text: Optional[str]) -> Optional[UnitDef]:
    if not text:
        return None
    stripped = text.strip()
    m = _BRACKET_UNIT_RE.search(stripped)
    if m:
        candidate = m.group(1).strip()
        if is_known_unit(candidate):
            return get_unit_def(candidate)
    m = _PAREN_UNIT_RE.search(stripped)
    if m:
        candidate = m.group(1).strip()
        if is_known_unit(candidate):
            return get_unit_def(candidate)
    return None


def _is_incompressible(solver: Optional[str], flow_type: Optional[str]) -> bool:
    if flow_type:
        ft = flow_type.strip().lower()
        if ft == "incompressible":
            return True
        if ft == "compressible":
            return False
    if solver:
        return solver.strip().lower() in INCOMPRESSIBLE_SOLVERS
    return False


def _strip_of_operator(leaf: str) -> str:
    """Unwrap OpenFOAM function-object column expressions like `volAverage(p)`."""
    m = _OF_OP_RE.match(leaf)
    if m and m.group(1).lower() in _OPENFOAM_OPS:
        return m.group(2).strip()
    return leaf


def _strip_component_suffix(token: str) -> str:
    for suffix in ("_X", "_Y", "_Z", "_min", "_max"):
        if token.endswith(suffix) and len(token) > len(suffix):
            return token[: -len(suffix)]
    return token


def _result(dimension: str, source_unit: str, display_unit: Optional[str] = None, *, verified: bool = True, reason: str = "") -> InferredUnit:
    return InferredUnit(
        dimension=dimension,
        source_unit=source_unit,
        display_unit=display_unit or source_unit,
        verified=verified,
        reason=reason,
    )


def infer_unit(
    channel_name: str,
    solver: Optional[str] = None,
    flow_type: Optional[str] = None,
    raw_header: Optional[str] = None,
    context: Optional[str] = None,
) -> InferredUnit:
    """Infer physical dimension, source unit, and default display unit.

    Priority order:
      1. Explicit column header units (`P_hot [bar]`, `Temp (C)`).
      2. Solver / flow context (`rhoPimpleFoam` -> `Pa`, `simpleFoam` -> `m²/s²`).
      3. `internalSetup` naming and directory context heuristics.
      4. Fallback `dimensionless` with `verified=False`.
    """
    # Priority 1: explicit header units
    for candidate_text in (raw_header, channel_name):
        explicit = _extract_explicit_unit(candidate_text)
        if explicit is not None:
            return _result(
                explicit.dimension,
                explicit.symbol,
                explicit.symbol,
                verified=True,
                reason="explicit_header",
            )

    incompressible = _is_incompressible(solver, flow_type)
    clean_name = channel_name.strip()
    parts = clean_name.split("/")
    prefix = parts[0] if len(parts) > 1 else ""
    leaf = parts[-1]
    ctx = (context or "").strip().lower()

    # Context-sensitive disambiguation: crank.dat
    if ctx == "crank" or prefix == "crank":
        if leaf == "theta":
            return _result("angle", "deg", "deg", reason="crank_theta")
        if leaf == "omega":
            return _result("angular_velocity", "rad/s", "rad/s", reason="crank_omega")
        if leaf in ("torqueGas", "torqueLoad") or leaf.startswith("T_"):
            return _result("torque", "N·m", "N·m", reason="crank_torque")
        if leaf.startswith("F_"):
            return _result("force", "N", "N", reason="crank_force")
        if leaf == "powerElec":
            return _result("power", "W", "W", reason="crank_power")

    # Context-sensitive disambiguation: fieldMinMax / turbulence
    if ctx == "fieldminmax" or prefix == "fieldMinMax":
        base = _strip_component_suffix(leaf)
        base_low = base.lower()
        if base in ("p", "p_rgh"):
            if incompressible:
                return _result("kinematic_pressure", "m²/s²", reason="solver_incompressible_p")
            return _result("pressure", "Pa", reason="solver_compressible_p")
        if base == "T":
            return _result("temperature", "K", reason="fieldminmax_T")
        if base == "rho":
            return _result("density", "kg/m³", reason="fieldminmax_rho")
        if base in ("U", "mag(U)"):
            return _result("velocity", "m/s", reason="fieldminmax_U")
        if base_low == "omega":
            return _result("specific_dissipation_rate", "1/s", reason="turbulence_omega")
        if base_low == "k":
            return _result("turbulent_kinetic_energy", "m²/s²", reason="turbulence_k")
        if base_low == "epsilon":
            return _result("dissipation_rate", "m²/s³", reason="turbulence_epsilon")
        if base_low == "nut":
            return _result("kinematic_viscosity", "m²/s", reason="turbulence_nut")
        if base_low == "alphat":
            return _result("thermal_diffusivity_mass", "kg/(m·s)", reason="turbulence_alphat")

    # Solver logs & solverInfo residuals
    if prefix in ("residual", "log_residual") or leaf.endswith(("_initial", "_final", "_iters")):
        return _result("dimensionless", "-", reason="residual")
    if prefix == "solver":
        if leaf in ("courant_max", "courant_mean", "p_iters"):
            return _result("dimensionless", "-", reason="solver_quality")
        if leaf == "deltaT":
            return _result("time", "s", reason="solver_dt")

    # Dimensionless summary / diagnostics
    upper = leaf.upper()
    if (
        upper in {"COURANT_MAX", "COURANT_ABOVE_1", "P_CAP_FRACTION", "MASS_DRIFT", "POLY_N", "GAMMA", "PV_WORK_REL", "P_ISO_DEV_MAX", "CYCLES_DONE", "AVG_CYCLES", "N_CYCLES", "N_ITER", "END_ITER", "AVG_ITERS", "MESH_COUNT", "NUM_PROCS"}
        or upper.endswith("_IMBALANCE")
        or upper.startswith("MASS_BAL_REL_")
        or upper.startswith("CELL_COUNT")
        or leaf.startswith("solidFrac_")
    ):
        return _result("dimensionless", "-", reason="diagnostic_dimensionless")

    # Unwrap OpenFOAM operator & component suffix
    unwrapped = _strip_of_operator(leaf)
    base = _strip_component_suffix(unwrapped)

    # Priority 2: Solver context for pressure and phi flux
    if (
        base in ("p", "p_rgh")
        or prefix.startswith("p_")
        or upper in {"P_MEAN", "P_MAX", "P_MIN", "P_DROP", "CHARGE_PRESSURE"}
        or re.match(r"^P_[A-Za-z0-9_.-]+$", leaf)
        or (upper.startswith("SMP_") and ("_P_" in upper or upper.endswith("_P")))
    ):
        if incompressible and not upper.startswith("P_") and not prefix.startswith("flow"):
            return _result("kinematic_pressure", "m²/s²", reason="solver_incompressible_p")
        if incompressible and (
            prefix.startswith("avg_")
            or prefix.startswith("p_")
            or prefix.upper().startswith("SMP_")
            or upper.startswith("SMP_")
            or leaf in ("p", "p_rgh")
        ):
            return _result("kinematic_pressure", "m²/s²", reason="solver_incompressible_p")
        return _result("pressure", "Pa", reason="solver_compressible_p")

    if (
        base == "phi"
        or prefix.startswith(("flow_", "porFlow_", "porFlowMag_"))
        or upper.startswith(("FLOW_NET_", "FLOW_IN_", "FLOW_OUT_", "FLOW_MAG_"))
    ):
        if incompressible:
            return _result("volume_flow", "m³/s", reason="solver_incompressible_flux")
        return _result("mass_flow", "kg/s", reason="solver_compressible_flux")

    # Priority 3: internalSetup heuristics
    if (
        prefix == "gasMass"
        or prefix.startswith("porGasMass_")
        or (leaf.startswith("volIntegrate(rho)"))
        or upper.startswith(("GAS_MASS_MEAN_", "GAS_MASS_DRIFT_", "MASS_BAL_INT_NET_", "MASS_BAL_RESID_"))
    ):
        return _result("mass", "kg", reason="gas_mass")

    if prefix == "gasState" and base == "volume" or upper.startswith("GAS_VOLUME") or base == "volume":
        return _result("volume", "m³", reason="gas_volume")

    if (
        base == "T"
        or base.startswith("Ts_")
        or upper.startswith("TS_MEAN")
        or upper.startswith("T_MEAN")
        or upper in {"T_SWING", "INIT_T", "T_ISO_REF"}
        or (leaf.startswith("T_") and not upper.startswith(("TDC_", "TOPOSET_")))
        or (upper.startswith("SMP_") and ("_T_" in upper or upper.endswith("_T")))
    ):
        return _result("temperature", "K", reason="temperature_heuristic")

    if base == "rho" or upper in {"RHO_MEAN", "RHO_REF"} or (upper.startswith("SMP_") and "_RHO_" in upper):
        return _result("density", "kg/m³", reason="density_heuristic")

    if (
        base in ("U", "Ux", "Uy", "Uz")
        or (upper.startswith("SMP_") and "_U_" in upper)
        or upper.startswith(("U_MEAN", "U_X_MEAN_", "U_Y_MEAN_", "U_Z_MEAN_"))
    ):
        return _result("velocity", "m/s", reason="velocity_heuristic")

    if (
        prefix == "wallHeatFlux"
        or prefix.startswith(("porHeat", "porDragHeat", "porWallToFiber", "HEAT_POR-"))
        or upper.startswith(("HEAT_", "DRAG_HEAT_", "WALL_HEAT_", "POWER_"))
        or upper == "AVG_POWER"
        or base.startswith(("Qs_", "Qwall_"))
    ):
        return _result("power", "W", reason="power_heat_heuristic")

    if upper in {"AVG_ENERGY", "PV_WORK"} or upper.startswith("WORK_"):
        return _result("energy", "J", reason="energy_work_heuristic")

    if upper.startswith("MDOT_") and not upper.endswith("_IMBALANCE"):
        return _result("mass_flow", "kg/s", reason="mdot_heuristic")

    if upper.startswith("VOLUME_FLOW_") and not upper.endswith("_IMBALANCE"):
        return _result("volume_flow", "m³/s", reason="volume_flow_heuristic")

    if prefix.startswith(("force_", "porDrag_")) or upper.startswith("FORCE_"):
        return _result("force", "N", reason="force_heuristic")

    if upper.startswith("TORQUE_"):
        return _result("torque", "N·m", reason="torque_heuristic")

    if upper.startswith("FREQ"):
        return _result("frequency", "Hz", reason="frequency_heuristic")

    if upper in {"MESH_TIME", "SOLVE_TIME", "POST_TIME", "DECOMPOSE_TIME", "TOPOSET_TIME", "CHECKMESH_TIME", "MAPPING_TIME"} or upper.startswith(("MESH_TIME_", "SOLVE_TIME_")):
        return _result("time", "h", reason="summary_hours_heuristic")

    if upper in {"END_TIME", "END_TIME_SET", "AVG_TIME"}:
        return _result("time", "s", reason="time_seconds_heuristic")

    if upper == "BASE_CELL" or upper.startswith("TDC_CLEARANCE"):
        return _result("length", "m", reason="length_heuristic")

    if upper == "INERTIA":
        return _result("inertia", "kg·m²", reason="inertia_heuristic")

    if base == "k":
        return _result("turbulent_kinetic_energy", "m²/s²", reason="turbulence_k")
    if base == "omega":
        return _result("specific_dissipation_rate", "1/s", reason="turbulence_omega")
    if base == "epsilon":
        return _result("dissipation_rate", "m²/s³", reason="turbulence_epsilon")
    if base == "nut":
        return _result("kinematic_viscosity", "m²/s", reason="turbulence_nut")
    if base == "alphat":
        return _result("thermal_diffusivity_mass", "kg/(m·s)", reason="turbulence_alphat")

    # Priority 4: Fallback
    return _result("dimensionless", "-", "-", verified=False, reason="fallback")
