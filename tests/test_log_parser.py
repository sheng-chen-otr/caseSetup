"""Unit tests for src/io/log_parser.py."""

from __future__ import annotations

import pytest

from src.io.log_parser import parse_case_logs


def _make_step(t: float, dt: float, co_mean: float, co_max: float, p_iters: list[int], ux_init: float = 1e-3) -> list[str]:
    lines = [
        f"Courant Number mean: {co_mean} max: {co_max}",
        f"deltaT = {dt}",
        f"Time = {t}",
        "",
        "PIMPLE: iteration 1",
        f"smoothSolver:  Solving for Ux, Initial residual = {ux_init}, Final residual = 1e-09, No Iterations 3",
    ]
    for n in p_iters:
        lines.append(
            f"GAMG:  Solving for p, Initial residual = 0.01, Final residual = 1e-07, No Iterations {n}"
        )
    lines.append("ExecutionTime = 1.0 s  ClockTime = 1.0 s")
    return lines


def test_solver_log_restarts_residuals_and_events(tmp_path):
    case = tmp_path / "case01"
    case.mkdir()
    (case / "meshes" / "seg01").mkdir(parents=True)
    (case / "meshes" / "seg02").mkdir(parents=True)

    # Segment 1 log: steps at t=0.01, 0.02 (Co > 1), 0.03 (will be overwritten by restart)
    seg1_lines = (
        _make_step(0.01, 1e-5, 0.1, 0.5, [2, 10], ux_init=1e-2)
        + _make_step(0.02, 1e-5, 0.4, 2.5, [3, 100], ux_init=5e-3)
        + _make_step(0.03, 1e-5, 0.9, 9.9, [3, 100], ux_init=9e-3)
    )
    (case / "log.rhoPimpleFoam.1").write_text("\n".join(seg1_lines) + "\n", encoding="utf-8")

    # Segment 2 log restarts at t=0.03 (replacing old t=0.03) and adds t=0.04, plus a truncated trailing line
    seg2_lines = (
        _make_step(0.03, 2e-5, 0.2, 1.8, [2, 25], ux_init=2e-3)
        + _make_step(0.04, 2e-5, 0.1, 0.7, [1, 15], ux_init=1e-3)
        + ["Time = not_a_number", "GAMG: Solving for p, partial line"]
    )
    (case / "log.rhoPimpleFoam").write_text("\n".join(seg2_lines) + "\n", encoding="utf-8")

    # Remesh mass fix log + Slurm stdout log at t=0.025
    (case / "log.remeshMassFix.0.025").write_text(
        "coverage of the new cells by the old mesh: min 0, max 1\n"
        "combined 10 fields, 4 cells without overlap filled from their neighbours\n"
        "scaled p and rho by 0.9995 (gas mass 0.008004 -> 0.008000)\n",
        encoding="utf-8",
    )
    (case / "slurm-12345.out").write_text(
        "remeshing at t = 0.025: mapping onto seg02...\n"
        "scaled p and rho by 0.9995 (gas mass 0.008004 -> 0.008000)\n",
        encoding="utf-8",
    )

    res = parse_case_logs(case, solver="rhoPimpleFoam", p_max_iter=100, courant_threshold=1.0)
    assert res.times == pytest.approx([0.01, 0.02, 0.03, 0.04])
    assert res.courant_max == pytest.approx([0.5, 2.5, 1.8, 0.7])
    assert res.p_final_iterations == pytest.approx([10.0, 100.0, 25.0, 15.0])
    assert res.residuals_initial["Ux"] == pytest.approx([1e-2, 5e-3, 2e-3, 1e-3])
    assert res.remesh_segments == ["seg01", "seg02"]

    # Events: coalesced courant_exceeded (t=0.02..0.03), p_max_iter (t=0.02), and deduplicated remesh_mass_fix (t=0.025)
    by_type = {ev.event_type: ev for ev in res.events}
    assert set(by_type) == {"courant_exceeded", "p_max_iter", "remesh_mass_fix"}
    assert by_type["courant_exceeded"].time_s == pytest.approx(0.02)
    assert by_type["courant_exceeded"].details["step_count"] == 2
    assert by_type["courant_exceeded"].details["peak_value"] == pytest.approx(2.5)
    assert by_type["p_max_iter"].time_s == pytest.approx(0.02)
    assert by_type["remesh_mass_fix"].time_s == pytest.approx(0.025)
    assert by_type["remesh_mass_fix"].details["segment"] == "seg02"
    assert by_type["remesh_mass_fix"].details["unfilled_cells"] == 4
    assert by_type["remesh_mass_fix"].details["mass_scale"] == pytest.approx(0.9995)


def test_parse_case_logs_missing_dir(tmp_path):
    res = parse_case_logs(tmp_path / "does_not_exist")
    assert len(res.times) == 0
    assert res.events == []
    assert res.warnings == []
