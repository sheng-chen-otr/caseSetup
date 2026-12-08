"""Tests for [PROBES*] and [LINES*] sampling support in writeInternal, internalSetup, and InternalSetupLoader."""

from pathlib import Path
import numpy as np
import pytest

import internalSetup
import setupCore
import writeInternal


def _base_setup_dict(flow="compressible"):
    repo_root = Path(__file__).resolve().parents[1]
    cfg = setupCore.getGlobalDefaults(str(repo_root / "setupTemplates" / "internal"))
    cfg["GLOBAL_MATERIAL"]["FLOW"] = [flow]
    return cfg


def test_get_probes_point_csv_mm(tmp_path):
    csv_path = tmp_path / "probes.csv"
    csv_path.write_text(
        "name,x,y,z\n"
        "center_z0,0,0,0\n"
        "center_z20,0,0,20\n"
        "wall_z20,30,0,20\n",
        encoding="utf-8",
    )
    cfg = _base_setup_dict()
    cfg["PROBES-tempRakes"] = {
        "FILE": ["probes.csv"],
        "UNITS": ["mm"],
        "FIELDS": ["T", "p"],
        "FIXED_LOCATIONS": ["yes"],
        "WRITE_CONTROL": ["timeStep"],
        "WRITE_INTERVAL": ["2"],
    }
    probes = writeInternal.getProbes(cfg, str(tmp_path))
    assert len(probes) == 1
    p = probes[0]
    assert p["foName"] == "probes_tempRakes"
    assert p["fields"] == ["T", "p"]
    assert p["fixedLocations"] is True
    assert p["writeControl"] == "timeStep"
    assert p["writeInterval"] == 2
    assert [pt["name"] for pt in p["points"]] == ["center_z0", "center_z20", "wall_z20"]
    assert np.allclose(p["points"][1]["xyz"], (0.0, 0.0, 0.02))
    assert np.allclose(p["points"][2]["xyz"], (0.03, 0.0, 0.02))


def test_get_probes_line_rake_expansion(tmp_path):
    csv_path = tmp_path / "rakes.csv"
    csv_path.write_text(
        "name,x0,y0,z0,x1,y1,z1,nPoints\n"
        "center,0,0,0,0,0,100,3\n",
        encoding="utf-8",
    )
    cfg = _base_setup_dict()
    cfg["PROBES"] = {
        "FILE": ["rakes.csv"],
        "UNITS": ["mm"],
        "FIELDS": ["T"],
    }
    probes = writeInternal.getProbes(cfg, str(tmp_path))
    assert len(probes) == 1
    p = probes[0]
    assert p["foName"] == "probes"
    assert [pt["name"] for pt in p["points"]] == ["center_0", "center_1", "center_2"]
    assert np.allclose(p["points"][0]["xyz"], (0.0, 0.0, 0.0))
    assert np.allclose(p["points"][1]["xyz"], (0.0, 0.0, 0.05))
    assert np.allclose(p["points"][2]["xyz"], (0.0, 0.0, 0.10))


def test_get_lines_csv_and_auto_axis(tmp_path):
    csv_path = tmp_path / "lines.csv"
    csv_path.write_text(
        "name,x0,y0,z0,x1,y1,z1,nPoints\n"
        "vertical,10,0,0,10,0,100,25\n"
        "radial,0,0,50,30,0,50,\n"
        "diag,0,0,0,10,10,10,10\n",
        encoding="utf-8",
    )
    cfg = _base_setup_dict()
    cfg["LINES-tempProfiles"] = {
        "FILE": ["lines.csv"],
        "UNITS": ["mm"],
        "TYPE": ["lineUniform"],
        "FIELDS": ["T"],
        "N_POINTS": ["40"],
        "INTERPOLATION": ["cellPoint"],
        "WRITE_CONTROL": ["writeTime"],
    }
    lines = writeInternal.getLines(cfg, str(tmp_path))
    assert len(lines) == 1
    lg = lines[0]
    assert lg["foName"] == "lines_tempProfiles"
    assert lg["type"] == "lineUniform"
    assert lg["interpolation"] == "cellPoint"
    assert lg["writeControl"] == "writeTime"
    assert [ln["name"] for ln in lg["lines"]] == ["vertical", "radial", "diag"]
    assert [ln["axis"] for ln in lg["lines"]] == ["z", "x", "distance"]
    assert [ln["nPoints"] for ln in lg["lines"]] == [25, 40, 10]
    assert np.allclose(lg["lines"][0]["start"], (0.01, 0.0, 0.0))
    assert np.allclose(lg["lines"][0]["end"], (0.01, 0.0, 0.1))


def test_write_function_objects_and_setup_info(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    (tmp_path / "system").mkdir()
    (tmp_path / "probes.csv").write_text("name,x,y,z\npA,0,0,0.01\npB,0,0,0.05\n", encoding="utf-8")
    (tmp_path / "lines.csv").write_text("name,x0,y0,z0,x1,y1,z1,nPoints\nL1,0,0,0,0,0,0.1,20\n", encoding="utf-8")

    cfg = _base_setup_dict()
    cfg["PROBES-r1"] = {"FILE": ["probes.csv"], "FIELDS": ["T"]}
    cfg["LINES-l1"] = {"FILE": ["lines.csv"], "FIELDS": ["T"], "TYPE": ["lineUniform"]}

    probes = writeInternal.getProbes(cfg, str(tmp_path))
    lines = writeInternal.getLines(cfg, str(tmp_path))
    writeInternal.writeFunctionObjectsInternal({}, cfg, probes=probes, lines=lines)

    text = (tmp_path / "system" / "internalFunctionObjects").read_text(encoding="utf-8")
    assert "probes_r1" in text
    assert "type            probes;" in text
    assert "libs            (sampling);" in text
    assert "fixedLocations  true;" in text
    assert "(0 0 0.01)" in text
    assert "lines_l1" in text
    assert "type            sets;" in text
    assert "setFormat       csv;" in text
    assert "type    lineUniform;" in text
    assert "axis    z;" in text
    assert "nPoints 20;" in text

    updated = writeInternal.addSetupInfo(dict(cfg), {}, probes=probes, lines=lines)
    assert updated["PROBES_RESOLVED"] == {"probes_r1": ["pA", "pB"]}
    assert updated["LINES_RESOLVED"] == {"lines_l1": ["L1"]}


def test_cleanup_preserves_probes_and_lines():
    write_dict = {
        "WALL-cyl": {"U_DEFAULT": ["noSlip"]},
        "PROBES-r1": {"FILE": ["probes.csv"]},
        "LINES-l1": {"FILE": ["lines.csv"]},
        "SMP-stale": {"TYPE": ["surface"]},
    }
    full_dict = dict(write_dict)
    geom_dict = {"WALL-cyl.stl": {"scale": "1"}}
    keep = [s for s in write_dict if s in ("PROBES", "LINES") or s.startswith(("PROBES-", "LINES-"))]
    setupCore.cleanUpCaseSetup(geom_dict, write_dict, full_dict, internalSetup.addonKeyWords, keep)
    assert "PROBES-r1" in write_dict
    assert "LINES-l1" in write_dict
    assert "SMP-stale" not in write_dict


def test_empty_probes_and_lines_sections_auto_populate(tmp_path):
    (tmp_path / "internalSetup").write_text(
        "[PROBES-rakes]\n\n"
        "[LINES-profiles]\n"
        "FILE = lines.csv\n",
        encoding="utf-8",
    )
    write_dict = {"LINES-profiles": {"FILE": ["lines.csv"]}}
    full_dict = dict(write_dict)
    sections, updated = internalSetup.fillProbeLineSections(write_dict, full_dict, str(tmp_path))
    assert updated is True
    assert sections == ["PROBES-rakes", "LINES-profiles"]
    assert write_dict["PROBES-rakes"]["FILE"] == ["required"]
    assert write_dict["PROBES-rakes"]["UNITS"] == ["m"]
    assert write_dict["PROBES-rakes"]["FIXED_LOCATIONS"] == ["yes"]
    assert write_dict["LINES-profiles"]["FILE"] == ["lines.csv"]
    assert write_dict["LINES-profiles"]["TYPE"] == ["lineUniform"]
    assert write_dict["LINES-profiles"]["N_POINTS"] == ["50"]
    assert write_dict["LINES-profiles"]["WRITE_CONTROL"] == ["writeTime"]


def test_internal_loader_ingests_probes_and_masks_vgreat(tmp_path):
    try:
        from src.io.internal_loader import InternalSetupLoader
    except ModuleNotFoundError:
        import importlib.util
        import sys
        import types

        # src/io/__init__.py imports pyarrow via cache_manager; internal_loader itself does not need pyarrow
        if "src.io" not in sys.modules:
            pkg = types.ModuleType("src.io")
            pkg.__path__ = [str(Path(__file__).resolve().parents[1] / "src" / "io")]
            sys.modules["src.io"] = pkg
        spec = importlib.util.spec_from_file_location(
            "src.io.internal_loader",
            Path(__file__).resolve().parents[1] / "src" / "io" / "internal_loader.py",
        )
        mod = importlib.util.module_from_spec(spec)
        sys.modules["src.io.internal_loader"] = mod
        spec.loader.exec_module(mod)
        InternalSetupLoader = mod.InternalSetupLoader

    (tmp_path / "fullCaseSetupDict").write_text(
        "[SETUP_INFO]\n"
        "TOOL = internal\n"
        "FLOW = compressible\n"
        "STEADY = no\n"
        "\n"
        "[PROBES_RESOLVED]\n"
        "probes_r1 = center_z0 center_z20\n",
        encoding="utf-8",
    )
    pdir = tmp_path / "postProcessing" / "probes_r1" / "0"
    pdir.mkdir(parents=True)
    (pdir / "T").write_text(
        "# Probe 0 (0 0 0)\n"
        "# Probe 1 (0 0 0.02)\n"
        "#        Time             0             1\n"
        "       0.001        300.0        310.0\n"
        "       0.002        305.0      -1e+300\n"
        "       0.003        310.0        320.0\n",
        encoding="utf-8",
    )
    (pdir / "U").write_text(
        "# Probe 0 (0 0 0)\n"
        "# Probe 1 (0 0 0.02)\n"
        "#        Time             0             1\n"
        "       0.001  (1.0 2.0 3.0)  (4.0 5.0 6.0)\n"
        "       0.002  (1.5 2.5 3.5)  (-1e+300 -1e+300 -1e+300)\n",
        encoding="utf-8",
    )

    loader = InternalSetupLoader()
    assert loader.can_load(tmp_path)
    run = loader.load(tmp_path)

    ch0 = run.channels["probes_r1/center_z0/T"]
    ch1 = run.channels["probes_r1/center_z20/T"]
    assert ch0.group == "probes"
    assert ch0.dimension == "temperature"
    assert np.allclose(ch0.values_si, [300.0, 305.0, 310.0])
    assert ch1.values_si[0] == pytest.approx(310.0)
    assert np.isnan(ch1.values_si[1])
    assert ch1.values_si[2] == pytest.approx(320.0)

    u0z = run.channels["probes_r1/center_z0/U_Z"]
    u1z = run.channels["probes_r1/center_z20/U_Z"]
    assert np.allclose(u0z.values_si, [3.0, 3.5])
    assert u1z.values_si[0] == pytest.approx(6.0)
    assert np.isnan(u1z.values_si[1])
