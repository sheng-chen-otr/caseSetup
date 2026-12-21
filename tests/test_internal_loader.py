"""Integration tests for src/io/internal_loader.py."""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest

from src.io import default_registry
from src.io.base_loader import load_telemetry
from src.io.internal_loader import InternalSetupLoader, _iter_dat_files


def _write_dat(path: Path, header_cols: list[str], rows: np.ndarray, extra_comments: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = list(extra_comments or ["# OpenFOAM dat"])
    lines.append("# " + "\t".join(header_cols))
    for row in rows:
        lines.append("\t".join(f"{float(v):.12g}" for v in row))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


CYCLIC_SETUP = """[TITLES]
CASENAME = stirling01
CASEDESCRP = synthetic stirling + remesh

[GLOBAL_CONTROL]
FREQ = 10
N_CYCLES = 2

[GLOBAL_SIM_CONTROL]
SOLVER = rhoPimpleFoam
TURB_MODEL = kOmegaSST
P_MAX_ITER = 100

[GLOBAL_MATERIAL]
GAS = air
CHARGE_PRESSURE = 1.5e5
INIT_T = 450

[MESH_MOTION]
DRIVE = crank
LOAD = generator
INERTIA = 0.02

[SETUP_INFO]
TOOL = internal
VERSION = 5.0.0-dev
FLOW = compressible
START_ANGLE = 0

[BC_GROUPS_RESOLVED]
hot = WALL-ch_hot
cold = WALL-ch_cold
"""


def _build_synthetic_cyclic_case(root: Path, *, with_crank: bool = True) -> Path:
    case = root / "JOB_CYC" / "CASES" / "stirling01"
    (case / "constant").mkdir(parents=True)
    (case / "fullCaseSetupDict").write_text(CYCLIC_SETUP, encoding="utf-8")
    (case / "summary.csv").write_text(
        "JOB,JOB_CYC\nNAME,stirling01\nAVG_POWER,125.5\nCELL_COUNT,50000\n",
        encoding="utf-8",
    )

    t = np.linspace(0.005, 0.2, 40)
    freq = 10.0
    theta0 = 30.0
    theta = theta0 + 360.0 * freq * t
    omega = np.full_like(t, 2.0 * math.pi * freq)
    post = case / "postProcessing"

    if with_crank:
        # Remeshing case: dynamicMeshDict.seg01 holds the true start angle 30 deg
        (case / "constant" / "dynamicMeshDict.seg01").write_text("crank\n{\n  theta0 30;\n}\n", encoding="utf-8")
        (case / "constant" / "dynamicMeshDict").write_text("crank\n{\n  theta0 210;\n}\n", encoding="utf-8")
        crank_rows = np.column_stack([t, theta, omega, 2.0 * np.sin(np.radians(theta)), 0.5 * np.ones_like(t), 10.0 * omega, 100.0 * np.cos(np.radians(theta)), 1.5 * np.ones_like(t)])
        _write_dat(
            post / "crank" / "0" / "crank.dat",
            ["Time", "theta", "omega", "torqueGas", "torqueLoad", "powerElec", "F_piston", "T_piston"],
            crank_rows,
        )

    p = 1.5e5 + 3e4 * np.cos(np.radians(theta))
    temp = 450.0 + 40.0 * np.sin(np.radians(theta))
    mass = np.full_like(t, 1.2e-3)
    vol = 1e-3 + 2e-4 * np.sin(np.radians(theta))
    rho = mass / vol
    _write_dat(post / "gasAvg" / "0" / "volFieldValue.dat", ["Time", "volAverage(p)", "volAverage(T)", "volAverage(rho)"], np.column_stack([t, p, temp, rho]))
    _write_dat(post / "gasMass" / "0" / "volFieldValue.dat", ["Time", "volIntegrate(rho)"], np.column_stack([t, mass]))

    # Porous heat & matrix T
    _write_dat(post / "HEAT_POR-regen" / "0" / "volFieldValue.dat", ["Time", "volIntegrate(Qs_regen)"], np.column_stack([t, np.full_like(t, 250.0)]))
    _write_dat(post / "por_regen" / "0" / "volFieldValue.dat", ["Time", "volAverage(p)", "volAverage(Ts_regen)"], np.column_stack([t, p, np.full_like(t, 520.0)]))

    # Sample surface with vector (x y z) and explicit [bar] unit
    smp_dir = post / "SMP_mid" / "0"
    smp_dir.mkdir(parents=True)
    smp_lines = ["# Time\tareaAverage(p) [bar]\tareaAverage(U)"]
    for ti in t[:5]:
        smp_lines.append(f"{ti:.6g}\t1.8\t(1.0 2.0 3.0)")
    (smp_dir / "surfaceFieldValue.dat").write_text("\n".join(smp_lines) + "\n", encoding="utf-8")

    # fieldMinMax (long-format)
    fmm_dir = post / "fieldMinMax" / "0"
    fmm_dir.mkdir(parents=True)
    fmm_lines = ["# Time\tfield\tmin\tlocation(min)\tprocessor\tmax\tlocation(max)\tprocessor"]
    for ti in t[:5]:
        fmm_lines.append(f"{ti:.6g}\tp\t1.2e5\t(0 0 0)\t0\t1.9e5\t(0 0 0.1)\t1")
        fmm_lines.append(f"{ti:.6g}\tomega\t1.0\t(0 0 0)\t0\t5000.0\t(0 0 0.1)\t1")
        fmm_lines.append(f"{ti:.6g}\tU\t(0 0 0)\t(0 0 0)\t0\t(3 4 0)\t(0 0 0.1)\t1")
    (fmm_dir / "fieldMinMax.dat").write_text("\n".join(fmm_lines) + "\n", encoding="utf-8")

    # wallHeatFlux (long-format)
    whf_dir = post / "wallHeatFlux" / "0"
    whf_dir.mkdir(parents=True)
    whf_lines = ["# Time\tpatch\tmin\tmax\tintegral"]
    for ti in t[:5]:
        whf_lines.append(f"{ti:.6g}\tWALL-ch_hot\t0\t10\t500.0")
        whf_lines.append(f"{ti:.6g}\tWALL-ch_cold\t-10\t0\t-350.0")
    (whf_dir / "wallHeatFlux.dat").write_text("\n".join(whf_lines) + "\n", encoding="utf-8")

    # Solver log + remesh log
    (case / "log.rhoPimpleFoam").write_text(
        "Courant Number mean: 0.2 max: 1.5\n"
        "deltaT = 1e-5\n"
        "Time = 0.05\n"
        "GAMG:  Solving for p, Initial residual = 0.01, Final residual = 1e-6, No Iterations 100\n",
        encoding="utf-8",
    )
    (case / "log.remeshMassFix.0.1").write_text(
        "scaled p and rho by 1.0001 (gas mass 0.0012 -> 0.00120012)\n",
        encoding="utf-8",
    )
    return case


def test_load_cyclic_stirling_case(tmp_path):
    case = _build_synthetic_cyclic_case(tmp_path, with_crank=True)
    run = load_telemetry(case)

    assert run.run_id == "JOB_CYC/stirling01"
    assert run.run_mode == "cyclic"
    assert run.source_type == "cfd"
    assert run.summary_metrics["AVG_POWER"] == pytest.approx(125.5)
    assert run.summary_metrics["CELL_COUNT"] == 50000
    assert run.metadata["GLOBAL_SIM_CONTROL.SOLVER"] == "rhoPimpleFoam"

    # Crank channels & theta0=30 deg mapping
    t_piston = run.get_channel("crank/T_piston")
    assert t_piston is not None
    assert t_piston.dimension == "torque"
    assert t_piston.source_unit == "N·m"
    assert t_piston.theta_deg[0] == pytest.approx(30.0)
    assert t_piston.theta_deg[-1] == pytest.approx(750.0)
    assert t_piston.cycle_idx[0] == 1
    assert t_piston.cycle_idx[-1] == 3

    # Derived gasState/volume
    vol_ch = run.get_channel("gas.volume")
    assert vol_ch is not None
    assert vol_ch.dimension == "volume"
    assert vol_ch.values_si[0] == pytest.approx(1e-3 + 2e-4 * math.sin(math.radians(30.0 + 360.0 * 10.0 * 0.005)))

    # Porous & sample channels
    assert run.get_channel("HEAT_POR-regen/volIntegrate(Qs_regen)").dimension == "power"
    assert run.get_channel("por_regen/volAverage(Ts_regen)").dimension == "temperature"

    smp_p = run.get_channel("SMP_mid/areaAverage(p)")
    assert smp_p is not None
    assert smp_p.source_unit == "bar"
    assert smp_p.values_si == pytest.approx(1.8e5)
    assert run.get_channel("SMP_mid/areaAverage(U)_Z").values_si == pytest.approx(3.0)

    # fieldMinMax omega is 1/s, not rad/s; vector U parses to Euclidean magnitude
    fmm_omega = run.get_channel("fieldMinMax/omega_max")
    assert fmm_omega is not None
    assert fmm_omega.dimension == "specific_dissipation_rate"
    assert fmm_omega.values_si[0] == pytest.approx(5000.0)

    fmm_u_max = run.get_channel("fieldMinMax/U_max")
    assert fmm_u_max is not None
    assert fmm_u_max.dimension == "velocity"
    assert fmm_u_max.source_unit == "m/s"
    assert fmm_u_max.values_si[0] == pytest.approx(5.0)

    # Aggregated BC group heat
    assert run.get_channel("heat/hot").values_si == pytest.approx(500.0)

    # Events have theta_deg and cycle_idx populated
    ev_types = {ev.event_type: ev for ev in run.events}
    assert "remesh_mass_fix" in ev_types
    assert ev_types["remesh_mass_fix"].theta_deg == pytest.approx(390.0)
    assert ev_types["remesh_mass_fix"].cycle_idx == 2
    assert "courant_exceeded" in ev_types
    assert "p_max_iter" in ev_types


def test_load_cyclic_prescribed_without_crank(tmp_path):
    case = _build_synthetic_cyclic_case(tmp_path, with_crank=False)
    run = load_telemetry(case)
    assert run.run_mode == "cyclic"
    p_ch = run.get_channel("gas.pressure")
    assert p_ch is not None
    # Prescribed: theta = 0 + 360 * 10 * t
    assert p_ch.theta_deg[0] == pytest.approx(360.0 * 10.0 * 0.005)


STEADY_STACK_SETUP = """[TITLES]
CASENAME = stack01
CASEDESCRP = buoyant exhaust stack

[GLOBAL_CONTROL]
N_ITER = 200

[GLOBAL_SIM_CONTROL]
SOLVER = buoyantSimpleFoam
TURB_MODEL = kOmegaSST

[GLOBAL_MATERIAL]
GAS = air
INIT_T = 300

[SETUP_INFO]
TOOL = internal
FLOW = compressible
STEADY = yes

[BC_GROUPS_RESOLVED]
inlet = WALL-stack_in
outlet = WALL-stack_out

[BC_GROUP_KINDS]
inlet = inlet massFlow 0.05
outlet = outlet staticPressure 101325
"""


def test_load_steady_buoyant_exhaust_stack(tmp_path):
    case = tmp_path / "JOB_STK" / "CASES" / "stack01"
    case.mkdir(parents=True)
    (case / "fullCaseSetupDict").write_text(STEADY_STACK_SETUP, encoding="utf-8")
    post = case / "postProcessing"
    it = np.arange(1, 51, dtype=float)

    _write_dat(post / "flow_WALL-stack_in" / "0" / "surfaceFieldValue.dat", ["Time", "sum(phi)"], np.column_stack([it, np.full_like(it, -0.05)]))
    _write_dat(post / "avg_WALL-stack_in" / "0" / "surfaceFieldValue.dat", ["Time", "areaAverage(p)", "areaAverage(T)"], np.column_stack([it, np.full_like(it, 101350.0), np.full_like(it, 600.0)]), extra_comments=["# Area : 0.2"])
    _write_dat(post / "flow_WALL-stack_out" / "0" / "surfaceFieldValue.dat", ["Time", "sum(phi)"], np.column_stack([it, np.full_like(it, 0.05)]))
    _write_dat(post / "avg_WALL-stack_out" / "0" / "surfaceFieldValue.dat", ["Time", "areaAverage(p)", "areaAverage(T)"], np.column_stack([it, np.full_like(it, 101325.0), np.full_like(it, 450.0)]), extra_comments=["# Area : 0.2"])

    res_dir = post / "residuals" / "0"
    res_dir.mkdir(parents=True)
    res_lines = ["# Time\tp_rgh_solver\tp_rgh_initial\tp_rgh_final\tp_rgh_iters\tp_rgh_converged"]
    for i in it:
        res_lines.append(f"{int(i)}\tGAMG\t{10.0**(-i/20.0):.6g}\t1e-8\t4\tfalse")
    (res_dir / "solverInfo.dat").write_text("\n".join(res_lines) + "\n", encoding="utf-8")

    run = load_telemetry(case)
    assert run.run_mode == "steady"
    p_drop = run.get_channel("flow/P_DROP")
    assert p_drop is not None
    assert p_drop.dimension == "pressure"
    assert p_drop.values_si == pytest.approx(25.0)
    assert p_drop.iteration is not None
    assert p_drop.time_s is None
    assert p_drop.theta_deg is None
    assert run.get_channel("flow/MDOT_inlet").values_si == pytest.approx(0.05)
    assert run.get_channel("flow/MDOT_IMBALANCE").values_si == pytest.approx(0.0, abs=1e-12)
    assert run.get_channel("residual/p_rgh_initial").iteration[0] == 1


def test_load_incompressible_transient_and_graceful_degradation(tmp_path):
    # Minimal incompressible transient case with missing summary.csv, crank.dat, and truncated dat line
    case = tmp_path / "inc01"
    case.mkdir()
    (case / "internalSetup").write_text(
        "[TITLES]\nCASENAME = inc01\n"
        "[GLOBAL_CONTROL]\nEND_TIME = 1.0\n"
        "[GLOBAL_SIM_CONTROL]\nSOLVER = pimpleFoam\n"
        "[SETUP_INFO]\nTOOL = internal\nFLOW = incompressible\nCYCLIC = no\n",
        encoding="utf-8",
    )
    gas_dir = case / "postProcessing" / "gasAvg" / "0"
    gas_dir.mkdir(parents=True)
    (gas_dir / "volFieldValue.dat").write_text(
        "# Time\tvolAverage(p)\n0.1\t12.5\n0.2\t15.0\n0.3\tTRUNCATED\n",
        encoding="utf-8",
    )

    loader = InternalSetupLoader()
    assert loader.can_load(case) is True
    run = loader.load(case)
    assert run.run_mode == "transient"
    assert any("fullCaseSetupDict missing" in w for w in run.warnings)
    p_ch = run.get_channel("gas.pressure")
    assert p_ch is not None
    assert p_ch.dimension == "kinematic_pressure"
    assert p_ch.source_unit == "m²/s²"
    assert p_ch.values_si == pytest.approx([12.5, 15.0])
    assert p_ch.time_s == pytest.approx([0.1, 0.2])

    # Empty case directory with only internalSetup still loads without crashing
    empty_case = tmp_path / "empty_case"
    empty_case.mkdir()
    (empty_case / "internalSetup").write_text("[TITLES]\nCASENAME = empty\n", encoding="utf-8")
    empty_run = loader.load(empty_case)
    assert empty_run.name == "empty"
    assert empty_run.channels == {}


def test_iter_dat_files_deduplicates_overlapping_patterns(tmp_path):
    fo_dir = tmp_path / "por_regen"
    (fo_dir / "0").mkdir(parents=True)
    dat_file = fo_dir / "0" / "volFieldValue.dat"
    dat_file.write_text("# Time\tvolAverage(p)\n0.0\t1e5\n", encoding="utf-8")

    files = _iter_dat_files(fo_dir, ("volFieldValue*.dat", "*.dat"))
    assert [p for _, _, p in files] == [dat_file]


def test_default_registry_includes_internal_loader():
    assert any(loader.name == "internalSetup" for loader in default_registry.loaders)


def test_incompressible_throughflow_inferred_from_solver_without_flow_flag(tmp_path):
    case = tmp_path / "incomp_duct"
    (case / "postProcessing" / "flow_inlet" / "0").mkdir(parents=True)
    (case / "postProcessing" / "avg_inlet" / "0").mkdir(parents=True)
    (case / "postProcessing" / "avg_outlet" / "0").mkdir(parents=True)
    (case / "internalSetup").write_text(
        "[TITLES]\nCASENAME = incomp_duct\n"
        "[GLOBAL_SIM_CONTROL]\nSOLVER = simpleFoam\n"
        "[GLOBAL_CONTROL]\nN_ITER = 10\n"
        "[BC_GROUP_KINDS]\ninlet = inlet\noutlet = outlet\n"
        "[BC_GROUPS_RESOLVED]\ninlet = inlet\noutlet = outlet\n",
        encoding="utf-8",
    )
    (case / "postProcessing" / "flow_inlet" / "0" / "surfaceFieldValue.dat").write_text(
        "# Time\tsum(phi)\n1\t-0.25\n2\t-0.25\n",
        encoding="utf-8",
    )
    (case / "postProcessing" / "avg_inlet" / "0" / "surfaceFieldValue.dat").write_text(
        "# Area : 1.0\n# Time\tareaAverage(p)\n1\t10.0\n2\t10.0\n",
        encoding="utf-8",
    )
    (case / "postProcessing" / "avg_outlet" / "0" / "surfaceFieldValue.dat").write_text(
        "# Area : 1.0\n# Time\tareaAverage(p)\n1\t2.0\n2\t2.0\n",
        encoding="utf-8",
    )
    run = InternalSetupLoader().load(case)
    assert run.run_mode == "steady"
    assert "flow/VOLUME_FLOW_inlet" in run.channels
    assert run.channels["flow/P_DROP"].dimension == "kinematic_pressure"
    assert run.channels["flow/P_DROP"].values_si == pytest.approx([8.0, 8.0])


def test_porous_flow_gas_mass_and_velocity_channels(tmp_path):
    case = tmp_path / "por_flow_case"
    post = case / "postProcessing"
    (post / "por_POR-regen" / "0").mkdir(parents=True)
    (post / "porFlow_POR-regen" / "0").mkdir(parents=True)
    (post / "porFlowMag_POR-regen" / "0").mkdir(parents=True)
    (post / "porGasMass_POR-regen" / "0").mkdir(parents=True)
    (case / "internalSetup").write_text(
        "[TITLES]\nCASENAME = por_flow_case\n"
        "[GLOBAL_SIM_CONTROL]\nSOLVER = rhoPimpleFoam\n"
        "[GLOBAL_CONTROL]\nEND_TIME = 0.1\n",
        encoding="utf-8",
    )
    (post / "por_POR-regen" / "0" / "volFieldValue.dat").write_text(
        "# Time\tvolAverage(p)\tvolAverage(T)\tvolAverage(U)\n"
        "0.0\t1e5\t400.0\t(1.0 2.0 3.0)\n"
        "0.1\t1.1e5\t420.0\t(2.0 4.0 6.0)\n",
        encoding="utf-8",
    )
    (post / "porFlow_POR-regen" / "0" / "surfaceFieldValue.dat").write_text(
        "# Time\tsum(phi)\n"
        "0.0\t0.02\n"
        "0.1\t-0.02\n",
        encoding="utf-8",
    )
    (post / "porFlowMag_POR-regen" / "0" / "surfaceFieldValue.dat").write_text(
        "# Time\tsumMag(phi)\n"
        "0.0\t0.10\n"
        "0.1\t0.10\n",
        encoding="utf-8",
    )
    (post / "porGasMass_POR-regen" / "0" / "volFieldValue.dat").write_text(
        "# Time\tvolIntegrate(rho)\n"
        "0.0\t0.010\n"
        "0.1\t0.012\n",
        encoding="utf-8",
    )

    loader = InternalSetupLoader()
    assert loader.can_load(case)
    run = loader.load(case)
    assert run.get_channel("porFlow_POR-regen/net").dimension == "mass_flow"
    assert run.get_channel("porFlow_POR-regen/net").values_si == pytest.approx([0.02, -0.02])
    assert run.get_channel("porFlow_POR-regen/in").values_si == pytest.approx([0.06, 0.04])
    assert run.get_channel("porFlow_POR-regen/out").values_si == pytest.approx([0.04, 0.06])
    assert run.get_channel("porGasMass_POR-regen/volIntegrate(rho)").dimension == "mass"
    assert run.get_channel("porGasMass_POR-regen/volIntegrate(rho)").values_si == pytest.approx([0.010, 0.012])
    assert run.get_channel("por_POR-regen/volAverage(U)_Z").dimension == "velocity"
    assert run.get_channel("por_POR-regen/volAverage(U)_Z").values_si == pytest.approx([3.0, 6.0])

