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

"""Source-agnostic domain models for telemetry runs, channels, events, and aliases.

UI and math layers consume only `TelemetryRun` and `ChannelSeries` (never raw
OpenFOAM files), enabling Phase 2 experimental/test-bench overlays alongside CFD.
"""

from __future__ import annotations

from dataclasses import dataclass, field
import json
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Tuple, Union

import numpy as np

from .units import (
    get_unit_def,
    normalize_unit_symbol,
    preset_unit_for_dimension,
    renormalize_source_unit,
    si_to_display,
)

VALID_SOURCE_TYPES: Tuple[str, ...] = ("cfd", "experimental")
VALID_RUN_MODES: Tuple[str, ...] = ("cyclic", "transient", "steady")


@dataclass
class RunTransform:
    """Phase 2 alignment/scaling transform for experimental or reference overlays.

    Identity by default in Phase 1.
    """

    theta_offset_deg: float = 0.0
    y_scale: float = 1.0
    y_offset: float = 0.0
    filter_spec: Optional[Dict[str, Any]] = None
    invert_x: bool = False

    def is_identity(self) -> bool:
        """Return True if this transform leaves all values and phases unchanged."""
        return (
            self.theta_offset_deg == 0.0
            and self.y_scale == 1.0
            and self.y_offset == 0.0
            and self.filter_spec is None
            and not self.invert_x
        )

    def apply_y(self, values: np.ndarray) -> np.ndarray:
        """Apply affine Y-axis transform (`values * y_scale + y_offset`)."""
        if self.y_scale == 1.0 and self.y_offset == 0.0:
            return values
        return values * self.y_scale + self.y_offset

    def apply_x(self, x_values: np.ndarray) -> np.ndarray:
        """Mirror X-axis values within `[x_min, x_max]` when `invert_x` is enabled."""
        if not self.invert_x or len(x_values) == 0:
            return x_values
        finite = x_values[np.isfinite(x_values)]
        if len(finite) == 0:
            return x_values
        x_min = float(np.min(finite))
        x_max = float(np.max(finite))
        return (x_min + x_max) - x_values

    def apply_theta(self, theta_deg: np.ndarray) -> np.ndarray:
        """Apply crank-angle direction inversion and phase offset."""
        out = self.apply_x(theta_deg) if self.invert_x else theta_deg
        if self.theta_offset_deg == 0.0:
            return out
        return out + self.theta_offset_deg

    def to_dict(self) -> Dict[str, Any]:
        """Serialize to a JSON-compatible dictionary."""
        return {
            "theta_offset_deg": float(self.theta_offset_deg),
            "y_scale": float(self.y_scale),
            "y_offset": float(self.y_offset),
            "filter_spec": self.filter_spec,
            "invert_x": bool(self.invert_x),
        }

    @classmethod
    def from_dict(cls, data: Dict[str, Any]) -> "RunTransform":
        """Deserialize from a dictionary."""
        return cls(
            theta_offset_deg=float(data.get("theta_offset_deg", 0.0)),
            y_scale=float(data.get("y_scale", 1.0)),
            y_offset=float(data.get("y_offset", 0.0)),
            filter_spec=data.get("filter_spec"),
            invert_x=bool(data.get("invert_x", False)),
        )


@dataclass
class RunEvent:
    """X-axis diagnostic or physical marker (remesh, Courant spike, p cap, etc.)."""

    event_type: str
    time_s: Optional[float] = None
    theta_deg: Optional[float] = None
    cycle_idx: Optional[int] = None
    iteration: Optional[int] = None
    label: str = ""
    severity: str = "info"
    details: Dict[str, Any] = field(default_factory=dict)


@dataclass
class ChannelSeries:
    """Single telemetry channel stored internally as `float64` SI arrays."""

    name: str
    canonical_key: str
    dimension: str
    source_unit: str
    display_unit: str
    time_s: Optional[np.ndarray]
    theta_deg: Optional[np.ndarray]
    cycle_idx: Optional[np.ndarray]
    iteration: Optional[np.ndarray]
    values_si: np.ndarray
    unit_verified: bool = True
    source_file: str = ""
    group: str = ""
    uncertainty_si: Optional[np.ndarray] = None

    def __post_init__(self) -> None:
        self.values_si = np.asarray(self.values_si, dtype=np.float64).reshape(-1)
        n = len(self.values_si)
        if self.time_s is not None:
            self.time_s = np.asarray(self.time_s, dtype=np.float64).reshape(-1)
            if len(self.time_s) != n:
                raise ValueError(f"Channel {self.name!r}: time_s length {len(self.time_s)} != {n}")
        if self.theta_deg is not None:
            self.theta_deg = np.asarray(self.theta_deg, dtype=np.float64).reshape(-1)
            if len(self.theta_deg) != n:
                raise ValueError(f"Channel {self.name!r}: theta_deg length {len(self.theta_deg)} != {n}")
        if self.cycle_idx is not None:
            self.cycle_idx = np.asarray(self.cycle_idx, dtype=np.int64).reshape(-1)
            if len(self.cycle_idx) != n:
                raise ValueError(f"Channel {self.name!r}: cycle_idx length {len(self.cycle_idx)} != {n}")
        if self.iteration is not None:
            self.iteration = np.asarray(self.iteration, dtype=np.int64).reshape(-1)
            if len(self.iteration) != n:
                raise ValueError(f"Channel {self.name!r}: iteration length {len(self.iteration)} != {n}")
        if self.uncertainty_si is not None:
            self.uncertainty_si = np.asarray(self.uncertainty_si, dtype=np.float64).reshape(-1)
            if len(self.uncertainty_si) != n:
                raise ValueError(
                    f"Channel {self.name!r}: uncertainty_si length {len(self.uncertainty_si)} != {n}"
                )

    def values_display(
        self,
        unit: Optional[str] = None,
        transform: Optional[RunTransform] = None,
    ) -> np.ndarray:
        """Return values converted to `unit` (or `self.display_unit`), applying `transform`."""
        target_unit = unit or self.display_unit
        vals = si_to_display(self.values_si, target_unit, dimension=self.dimension)
        arr = np.asarray(vals, dtype=np.float64)
        if transform is not None:
            arr = transform.apply_y(arr)
        return arr

    def set_display_unit(self, unit: str) -> None:
        """Change `display_unit` after validating compatibility with `self.dimension`."""
        self.display_unit = normalize_unit_symbol(unit, dimension=self.dimension)

    def override_source_unit(
        self,
        new_source_unit: str,
        new_display_unit: Optional[str] = None,
        new_dimension: Optional[str] = None,
    ) -> None:
        """Non-destructively re-interpret raw source values and re-normalize `values_si`."""
        re_si, new_def = renormalize_source_unit(
            self.values_si,
            old_source_unit=self.source_unit,
            new_source_unit=new_source_unit,
            old_dimension=self.dimension,
            new_dimension=new_dimension,
        )
        self.values_si = re_si
        self.source_unit = new_def.symbol
        self.dimension = new_def.dimension
        if new_display_unit is not None:
            self.display_unit = normalize_unit_symbol(new_display_unit, dimension=self.dimension)
        else:
            # Keep current display unit if still compatible, else reset to new source unit
            try:
                self.display_unit = normalize_unit_symbol(self.display_unit, dimension=self.dimension)
            except ValueError:
                self.display_unit = new_def.symbol
        self.unit_verified = True

    def theta_wrapped_deg(self, transform: Optional[RunTransform] = None) -> Optional[np.ndarray]:
        """Return crank angle wrapped to `[0, 360)` degrees, or None if unavailable."""
        if self.theta_deg is None:
            return None
        theta = transform.apply_theta(self.theta_deg) if transform is not None else self.theta_deg
        return np.mod(theta, 360.0)


class CanonicalAliasMap:
    """Bidirectional alias registry mapping raw channel names to canonical keys."""

    DEFAULT_ALIASES: Dict[str, List[str]] = {
        "gas.pressure": ["gasAvg/volAverage(p)", "gasAvg/p"],
        "gas.temperature": ["gasAvg/volAverage(T)", "gasAvg/T"],
        "gas.density": ["gasAvg/volAverage(rho)", "gasAvg/rho"],
        "gas.mass": ["gasMass/volIntegrate(rho)", "gasMass/mass"],
        "gas.volume": ["gasState/volume"],
        "crank.theta": ["crank/theta"],
        "crank.omega": ["crank/omega"],
        "crank.torque_gas": ["crank/torqueGas"],
        "crank.torque_load": ["crank/torqueLoad"],
        "crank.power_elec": ["crank/powerElec"],
        "solver.courant_max": ["solver/courant_max"],
        "solver.courant_mean": ["solver/courant_mean"],
        "solver.delta_t": ["solver/deltaT"],
        "solver.p_iters": ["solver/p_iters"],
    }

    def __init__(self, initial: Optional[Dict[str, Iterable[str]]] = None) -> None:
        self._canonical_to_aliases: Dict[str, List[str]] = {}
        self._alias_to_canonical: Dict[str, str] = {}
        for canonical, aliases in self.DEFAULT_ALIASES.items():
            self.register(canonical, aliases)
        if initial:
            for canonical, aliases in initial.items():
                self.register(canonical, aliases)

    def register(self, canonical_key: str, aliases: Iterable[str]) -> None:
        """Register one or more raw aliases for `canonical_key`."""
        bucket = self._canonical_to_aliases.setdefault(canonical_key, [])
        for alias in aliases:
            clean = alias.strip()
            if not clean:
                continue
            if clean not in bucket:
                bucket.append(clean)
            self._alias_to_canonical[clean] = canonical_key
            self._alias_to_canonical[clean.lower()] = canonical_key

    def resolve(self, name: str) -> str:
        """Return the canonical key for `name`, or `name` itself if unmapped."""
        clean = name.strip()
        return self._alias_to_canonical.get(clean) or self._alias_to_canonical.get(clean.lower()) or clean

    def aliases_for(self, canonical_key: str) -> List[str]:
        """Return registered aliases for `canonical_key`."""
        return list(self._canonical_to_aliases.get(canonical_key, ()))

    def to_dict(self) -> Dict[str, List[str]]:
        """Return a serializable `{canonical_key: [aliases...]}` copy."""
        return {k: list(v) for k, v in self._canonical_to_aliases.items()}

    def to_json(self, path: Union[str, Path]) -> None:
        """Write alias map to a JSON file."""
        Path(path).write_text(json.dumps(self.to_dict(), indent=2, sort_keys=True), encoding="utf-8")

    @classmethod
    def from_json(cls, path: Union[str, Path]) -> "CanonicalAliasMap":
        """Load alias overrides from a JSON file merged atop defaults."""
        data = json.loads(Path(path).read_text(encoding="utf-8"))
        if not isinstance(data, dict):
            raise ValueError("Alias map JSON must be an object mapping canonical_key -> [aliases]")
        return cls(initial=data)

    @classmethod
    def from_yaml(cls, path: Union[str, Path]) -> "CanonicalAliasMap":
        """Load alias overrides from a YAML file merged atop defaults."""
        try:
            import yaml  # type: ignore
        except ImportError as exc:
            raise ImportError("PyYAML is required to load YAML alias maps") from exc
        data = yaml.safe_load(Path(path).read_text(encoding="utf-8")) or {}
        if not isinstance(data, dict):
            raise ValueError("Alias map YAML must be a mapping of canonical_key -> [aliases]")
        return cls(initial=data)


@dataclass
class TelemetryRun:
    """Source-agnostic simulation or experimental run consumed by UI and math layers."""

    run_id: str
    name: str
    source_path: str
    source_type: str = "cfd"
    run_mode: str = "transient"
    channels: Dict[str, ChannelSeries] = field(default_factory=dict)
    metadata: Dict[str, str] = field(default_factory=dict)
    summary_metrics: Dict[str, Any] = field(default_factory=dict)
    events: List[RunEvent] = field(default_factory=list)
    transform: RunTransform = field(default_factory=RunTransform)
    warnings: List[str] = field(default_factory=list)

    def __post_init__(self) -> None:
        if self.source_type not in VALID_SOURCE_TYPES:
            raise ValueError(
                f"Invalid source_type {self.source_type!r}; expected one of {VALID_SOURCE_TYPES}"
            )
        if self.run_mode not in VALID_RUN_MODES:
            raise ValueError(
                f"Invalid run_mode {self.run_mode!r}; expected one of {VALID_RUN_MODES}"
            )

    def get_channel(self, key: str) -> Optional[ChannelSeries]:
        """Look up a channel by exact name first, then by `canonical_key`."""
        if key in self.channels:
            return self.channels[key]
        for ch in self.channels.values():
            if ch.canonical_key == key:
                return ch
        return None

    def apply_unit_preset(self, preset_name: str) -> None:
        """Apply a global display-unit preset across all compatible channels."""
        for ch in self.channels.values():
            target = preset_unit_for_dimension(preset_name, ch.dimension)
            if target is not None:
                ch.display_unit = get_unit_def(target, dimension=ch.dimension).symbol

    def channel_groups(self) -> Dict[str, List[str]]:
        """Group channel names by `ChannelSeries.group` (or prefix before `/`)."""
        groups: Dict[str, List[str]] = {}
        for name, ch in self.channels.items():
            grp = ch.group or (name.split("/", 1)[0] if "/" in name else "general")
            groups.setdefault(grp, []).append(name)
        return groups
