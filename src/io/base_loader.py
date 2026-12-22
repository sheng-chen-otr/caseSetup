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

"""Pluggable data loader interface and registry."""

from __future__ import annotations

from abc import ABC, abstractmethod
from pathlib import Path
from typing import List, Optional, Union

from ..core.models import CanonicalAliasMap, TelemetryRun


class BaseDataLoader(ABC):
    """Abstract base class for CFD and experimental telemetry loaders."""

    name: str = "base"
    priority: int = 100

    @abstractmethod
    def can_load(self, source: Union[str, Path]) -> bool:
        """Return True if this loader recognizes and can parse `source`."""

    @abstractmethod
    def load(
        self,
        source: Union[str, Path],
        alias_map: Optional[CanonicalAliasMap] = None,
    ) -> TelemetryRun:
        """Load `source` into a source-agnostic `TelemetryRun`."""


class LoaderRegistry:
    """Priority-ordered registry of `BaseDataLoader` implementations."""

    def __init__(self) -> None:
        self._loaders: List[BaseDataLoader] = []

    def register(self, loader: BaseDataLoader) -> None:
        """Register a loader (replacing any existing loader with the same `name`)."""
        self.unregister(loader.name)
        self._loaders.append(loader)
        self._loaders.sort(key=lambda item: item.priority)

    def unregister(self, name: str) -> bool:
        """Remove a loader by `name`. Returns True if removed."""
        before = len(self._loaders)
        self._loaders = [item for item in self._loaders if item.name != name]
        return len(self._loaders) < before

    @property
    def loaders(self) -> List[BaseDataLoader]:
        """Return registered loaders in priority order (lowest priority value first)."""
        return list(self._loaders)

    def find_loader(self, source: Union[str, Path]) -> Optional[BaseDataLoader]:
        """Return the highest-priority loader whose `can_load(source)` is True."""
        for loader in self._loaders:
            if loader.can_load(source):
                return loader
        return None

    def load(
        self,
        source: Union[str, Path],
        alias_map: Optional[CanonicalAliasMap] = None,
    ) -> TelemetryRun:
        """Dispatch `source` to the first matching loader and return a `TelemetryRun`."""
        loader = self.find_loader(source)
        if loader is None:
            raise ValueError(f"No registered data loader can handle source: {source!r}")
        return loader.load(source, alias_map=alias_map)


default_registry = LoaderRegistry()


def load_telemetry(
    source: Union[str, Path],
    alias_map: Optional[CanonicalAliasMap] = None,
) -> TelemetryRun:
    """Load a telemetry source using the module-level `default_registry`."""
    return default_registry.load(source, alias_map=alias_map)
