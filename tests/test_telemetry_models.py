"""Unit tests for src/core/models.py and src/io/base_loader.py."""

from __future__ import annotations

import subprocess
import sys

import numpy as np
import pytest

from src.core.models import (
    CanonicalAliasMap,
    ChannelSeries,
    RunEvent,
    RunTransform,
    TelemetryRun,
)
from src.io.base_loader import BaseDataLoader, LoaderRegistry


def test_strict_decoupling_no_qt_imported():
    # Importing core and io modules in a clean process must never pull in Qt / pyqtgraph
    code = (
        "import sys; "
        "import src.core.models, src.core.units, src.core.workspace, "
        "src.io.base_loader, src.io.internal_loader, src.io.log_parser; "
        "qt = [m for m in sys.modules if m.startswith(('PySide6', 'PyQt5', 'PyQt6', 'pyqtgraph'))]; "
        "assert not qt, f'Unexpected Qt imports: {qt}'"
    )
    proc = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=False)
    assert proc.returncode == 0, proc.stderr or proc.stdout


def test_channel_series_display_override_and_transform():
    t = np.array([0.0, 0.05, 0.10])
    theta = np.array([0.0, 180.0, 360.0])
    vals_pa = np.array([1.0e5, 2.0e5, 1.5e5])

    ch = ChannelSeries(
        name="gasAvg/volAverage(p)",
        canonical_key="gas.pressure",
        dimension="pressure",
        source_unit="Pa",
        display_unit="Pa",
        time_s=t,
        theta_deg=theta,
        cycle_idx=np.array([1, 1, 2]),
        iteration=None,
        values_si=vals_pa,
    )
    assert ch.values_display("bar") == pytest.approx([1.0, 2.0, 1.5])

    ch.set_display_unit("kPa")
    assert ch.display_unit == "kPa"
    assert ch.values_display() == pytest.approx([100.0, 200.0, 150.0])

    with pytest.raises(ValueError):
        ch.set_display_unit("K")

    # Source unit override: suppose values were actually bar, not Pa
    ch2 = ChannelSeries(
        name="custom_p",
        canonical_key="custom_p",
        dimension="pressure",
        source_unit="Pa",
        display_unit="Pa",
        time_s=t,
        theta_deg=None,
        cycle_idx=None,
        iteration=None,
        values_si=np.array([1.5, 2.5, 3.0]),
        unit_verified=False,
    )
    ch2.override_source_unit("bar", new_display_unit="kPa")
    assert ch2.unit_verified is True
    assert ch2.values_si == pytest.approx([1.5e5, 2.5e5, 3.0e5])
    assert ch2.values_display() == pytest.approx([150.0, 250.0, 300.0])

    # RunTransform
    tf = RunTransform(theta_offset_deg=30.0, y_scale=2.0, y_offset=10.0)
    assert not tf.is_identity()
    assert ch.theta_wrapped_deg(tf) == pytest.approx([30.0, 210.0, 30.0])
    assert ch.values_display("bar", transform=tf) == pytest.approx([12.0, 14.0, 13.0])


def test_channel_series_length_validation():
    with pytest.raises(ValueError):
        ChannelSeries(
            name="bad",
            canonical_key="bad",
            dimension="pressure",
            source_unit="Pa",
            display_unit="Pa",
            time_s=np.array([0.0, 1.0]),
            theta_deg=None,
            cycle_idx=None,
            iteration=None,
            values_si=np.array([1.0]),
        )


def test_canonical_alias_map_json_roundtrip(tmp_path):
    amap = CanonicalAliasMap()
    assert amap.resolve("gasAvg/volAverage(p)") == "gas.pressure"
    amap.register("gas.pressure", ["Bench_P_Main"])
    assert amap.resolve("Bench_P_Main") == "gas.pressure"

    json_path = tmp_path / "aliases.json"
    amap.to_json(json_path)
    loaded = CanonicalAliasMap.from_json(json_path)
    assert loaded.resolve("Bench_P_Main") == "gas.pressure"
    assert "Bench_P_Main" in loaded.aliases_for("gas.pressure")


def test_telemetry_run_presets_and_lookup():
    ch_p = ChannelSeries(
        name="gasAvg/volAverage(p)",
        canonical_key="gas.pressure",
        dimension="pressure",
        source_unit="Pa",
        display_unit="Pa",
        time_s=np.array([0.0, 0.1]),
        theta_deg=None,
        cycle_idx=None,
        iteration=None,
        values_si=np.array([1e5, 2e5]),
    )
    ch_t = ChannelSeries(
        name="gasAvg/volAverage(T)",
        canonical_key="gas.temperature",
        dimension="temperature",
        source_unit="K",
        display_unit="K",
        time_s=np.array([0.0, 0.1]),
        theta_deg=None,
        cycle_idx=None,
        iteration=None,
        values_si=np.array([300.0, 400.0]),
    )
    run = TelemetryRun(
        run_id="J1/r1",
        name="r1",
        source_path="/tmp/r1",
        source_type="cfd",
        run_mode="cyclic",
        channels={ch_p.name: ch_p, ch_t.name: ch_t},
        events=[RunEvent(event_type="remesh_mass_fix", time_s=0.05)],
    )
    assert run.get_channel("gas.pressure") is ch_p
    assert run.get_channel("gasAvg/volAverage(T)") is ch_t
    assert run.get_channel("missing") is None

    run.apply_unit_preset("Engine Metric")
    assert ch_p.display_unit == "bar"
    assert ch_t.display_unit == "°C"

    with pytest.raises(ValueError):
        TelemetryRun(run_id="x", name="x", source_path=".", run_mode="invalid_mode")


def test_loader_registry_priority_and_dispatch():
    class DummyLow(BaseDataLoader):
        name = "low"
        priority = 50

        def can_load(self, source):
            return str(source) == "match"

        def load(self, source, alias_map=None):
            return TelemetryRun(run_id="low", name="low", source_path=str(source))

    class DummyHigh(BaseDataLoader):
        name = "high"
        priority = 10

        def can_load(self, source):
            return str(source) == "match"

        def load(self, source, alias_map=None):
            return TelemetryRun(run_id="high", name="high", source_path=str(source))

    reg = LoaderRegistry()
    reg.register(DummyLow())
    reg.register(DummyHigh())
    assert [l.name for l in reg.loaders] == ["high", "low"]
    assert reg.load("match").run_id == "high"
    with pytest.raises(ValueError):
        reg.load("no_match")
