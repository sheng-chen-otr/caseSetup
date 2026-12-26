"""Unit tests for src/core/units.py."""

from __future__ import annotations

import math

import numpy as np
import pytest

from src.core.units import (
    compatible_units,
    convert,
    display_to_si,
    infer_unit,
    preset_unit_for_dimension,
    renormalize_source_unit,
    si_to_display,
)


def test_affine_conversions_and_presets():
    # Pressure: Pa <-> bar, kPa, psi
    assert si_to_display(1.5e5, "bar", "pressure") == pytest.approx(1.5)
    assert si_to_display(1.5e5, "kPa", "pressure") == pytest.approx(150.0)
    assert display_to_si(14.50377377, "psi", "pressure") == pytest.approx(1e5, rel=1e-6)

    # Temperature: K <-> °C, °F (affine with non-zero offset)
    temps_k = np.array([273.15, 373.15, 600.0])
    temps_c = si_to_display(temps_k, "°C", "temperature")
    assert temps_c == pytest.approx([0.0, 100.0, 326.85])
    assert display_to_si(np.array([32.0, 212.0]), "°F", "temperature") == pytest.approx([273.15, 373.15])

    # Volume: m³ <-> cm³, L
    assert si_to_display(1e-3, "cm³", "volume") == pytest.approx(1000.0)
    assert si_to_display(1e-3, "L", "volume") == pytest.approx(1.0)

    # Angular velocity: rad/s <-> RPM, Hz
    assert si_to_display(2.0 * math.pi * 10.0, "RPM", "angular_velocity") == pytest.approx(600.0)
    assert si_to_display(2.0 * math.pi * 10.0, "Hz", "angular_velocity") == pytest.approx(10.0)

    # Length, angle, power
    assert convert(2.5, "mm", "m", "length") == pytest.approx(0.0025)
    assert convert(math.pi, "rad", "deg", "angle") == pytest.approx(180.0)
    assert convert(1.0, "hp", "W", "power") == pytest.approx(745.6998715822702)

    # Dimension mismatch raises ValueError
    with pytest.raises(ValueError):
        convert(1.0, "bar", "K")

    # Presets
    assert preset_unit_for_dimension("SI Base", "pressure") == "Pa"
    assert preset_unit_for_dimension("Engine Metric", "pressure") == "bar"
    assert preset_unit_for_dimension("Engine Metric", "temperature") == "°C"
    assert preset_unit_for_dimension("Engine Metric", "volume") == "cm³"
    assert preset_unit_for_dimension("Imperial", "pressure") == "psi"
    assert "bar" in compatible_units("pressure")


def test_source_unit_renormalization():
    # Suppose raw values [1.0, 2.0] were misread as Pa instead of bar
    vals_si = np.array([1.0, 2.0], dtype=np.float64)
    re_si, new_def = renormalize_source_unit(vals_si, "Pa", "bar", "pressure", "pressure")
    assert new_def.symbol == "bar"
    assert re_si == pytest.approx([1e5, 2e5])

    # Cross-dimension re-interpretation: raw [100.0] misread as K, actually °C
    re_si_t, new_def_t = renormalize_source_unit(np.array([100.0]), "K", "°C")
    assert new_def_t.dimension == "temperature"
    assert re_si_t == pytest.approx([373.15])


def test_inference_priority_and_disambiguations():
    # Priority 1: explicit header units override heuristics
    inf1 = infer_unit("SMP_hot/P_hot", solver="simpleFoam", raw_header="P_hot [bar]")
    assert inf1.dimension == "pressure"
    assert inf1.source_unit == "bar"
    assert inf1.verified is True
    assert inf1.reason == "explicit_header"

    inf1b = infer_unit("Temp", raw_header="Temp (C)")
    assert inf1b.dimension == "temperature"
    assert inf1b.source_unit == "°C"

    # OpenFOAM operator syntax must NOT be mistaken for explicit units
    inf_of = infer_unit("gasAvg/volAverage(p)", solver="simpleFoam", flow_type="incompressible", raw_header="volAverage(p)")
    assert inf_of.dimension == "kinematic_pressure"
    assert inf_of.source_unit == "m²/s²"

    # Priority 2: compressible vs incompressible solver context
    inf_comp_p = infer_unit("gasAvg/volAverage(p)", solver="rhoPimpleFoam", flow_type="compressible")
    assert inf_comp_p.dimension == "pressure"
    assert inf_comp_p.source_unit == "Pa"

    inf_incomp_phi = infer_unit("flow_inlet/sum(phi)", solver="simpleFoam", flow_type="incompressible")
    assert inf_incomp_phi.dimension == "volume_flow"
    assert inf_incomp_phi.source_unit == "m³/s"

    inf_smp_p = infer_unit("SMP_mid/P_mid", solver="simpleFoam", flow_type="incompressible")
    assert inf_smp_p.dimension == "kinematic_pressure"
    assert inf_smp_p.source_unit == "m²/s²"

    # Priority 3: crank.dat T_<bodyName> is torque (N·m), NOT temperature!
    inf_crank_t = infer_unit("crank/T_piston", solver="rhoPimpleFoam", context="crank")
    assert inf_crank_t.dimension == "torque"
    assert inf_crank_t.source_unit == "N·m"

    inf_crank_theta = infer_unit("crank/theta", context="crank")
    assert inf_crank_theta.dimension == "angle"
    assert inf_crank_theta.source_unit == "deg"

    inf_crank_omega = infer_unit("crank/omega", context="crank")
    assert inf_crank_omega.dimension == "angular_velocity"
    assert inf_crank_omega.source_unit == "rad/s"

    # Priority 3: fieldMinMax omega is turbulence specific dissipation rate (1/s), NOT rad/s
    inf_turb_omega = infer_unit("fieldMinMax/omega_max", context="fieldMinMax")
    assert inf_turb_omega.dimension == "specific_dissipation_rate"
    assert inf_turb_omega.source_unit == "1/s"

    # Priority 3: HEAT_POR-* and TS_MEAN
    inf_heat = infer_unit("HEAT_POR-regen/volIntegrate(Qs_regen)")
    assert inf_heat.dimension == "power"
    assert inf_heat.source_unit == "W"

    inf_ts = infer_unit("por_regen/volAverage(Ts_regen)")
    assert inf_ts.dimension == "temperature"
    assert inf_ts.source_unit == "K"

    # Porous flow, gas mass, velocity, and mass-balance channels/summary keys
    assert infer_unit("porFlow_POR-regen/sum(phi)", solver="rhoPimpleFoam").dimension == "mass_flow"
    assert infer_unit("porFlow_POR-regen/sum(phi)", solver="pimpleFoam").dimension == "volume_flow"
    assert infer_unit("porFlowMag_POR-regen/sumMag(phi)", solver="rhoPimpleFoam").dimension == "mass_flow"
    assert infer_unit("porGasMass_POR-regen/volIntegrate(rho)").dimension == "mass"
    assert infer_unit("summary/FLOW_IN_POR-regen", solver="rhoPimpleFoam").dimension == "mass_flow"
    assert infer_unit("summary/FLOW_OUT_POR-regen", solver="pimpleFoam").dimension == "volume_flow"
    assert infer_unit("summary/GAS_MASS_MEAN_POR-regen").dimension == "mass"
    assert infer_unit("summary/MASS_BAL_RESID_POR-regen").dimension == "mass"
    assert infer_unit("summary/MASS_BAL_REL_POR-regen").dimension == "dimensionless"
    assert infer_unit("summary/MASS_BAL_REL_POR-regen").verified is True
    assert infer_unit("summary/U_Z_MEAN_POR-regen").dimension == "velocity"

    # Priority 4: unknown channel falls back to unverified dimensionless
    inf_unk = infer_unit("custom_mystery_sensor")
    assert inf_unk.dimension == "dimensionless"
    assert inf_unk.source_unit == "-"
    assert inf_unk.verified is False
