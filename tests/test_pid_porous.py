"""Tests for auto-detecting and extracting POR-<name> PIDs inside WALL/MOVE STLs."""

from pathlib import Path
import numpy as np

import geometryIO
import internalSetup
import motionUtilities
import setupCore
import writeInternal


def _box_tris(x0, x1, y0, y1, z0, z1):
    # minimal 2-triangle placeholder per PID (valid ASCII STL triangles)
    return np.array([
        [[x0, y0, z0], [x1, y0, z0], [x1, y1, z1]],
        [[x0, y0, z0], [x1, y1, z1], [x0, y1, z1]],
    ], dtype=float)


def test_find_and_add_pid_porous(repo_root):
    pid_dict = {
        "WALL-chamber": ["hot", "cold", "POR-regen", "por-cooler"],
        "POR-existing": ["zone"],
    }
    found = internalSetup.findPidPorous(pid_dict)
    assert found == {
        "POR-regen": ("WALL-chamber", "POR-regen"),
        "POR-cooler": ("WALL-chamber", "por-cooler"),
    }

    template_loc = str(Path(repo_root) / "setupTemplates" / "internal")
    por_items = setupCore.readAddonTemplate(template_loc, "defaultPorous", "POR_SETUP")
    write_dict = {}
    full_dict = {}
    active, updated = internalSetup.addPidPorous(
        write_dict, full_dict, found, ["WALL-chamber", "POR-existing"], por_items
    )
    assert updated is True
    assert set(active.keys()) == {"POR-regen", "POR-cooler"}
    assert "POR-regen" in write_dict and "RESISTANCE" in write_dict["POR-regen"]
    assert "POR-cooler" in full_dict


def test_apply_and_extract_pid_porous_cfmesh(tmp_path, monkeypatch, repo_root):
    msh_dir = tmp_path / "02_reference" / "MSH"
    case_dir = tmp_path / "CASES" / "c01"
    tri_dir = case_dir / "constant" / "triSurface"
    msh_dir.mkdir(parents=True)
    tri_dir.mkdir(parents=True)

    wall_stl = msh_dir / "WALL-chamber.stl"
    motionUtilities.writeStlTriangles(
        str(wall_stl),
        {
            "hot": _box_tris(0, 10, 0, 10, 0, 100),
            "POR-regen": _box_tris(2, 8, 2, 8, 40, 60),
        },
    )

    geom_dict = {
        "WALL-chamber.stl": {
            "scale": "0.001",
            "refinement": "2",
            "layers": "2",
            "expansion": "1.2",
            "wallmodel": "high",
        }
    }
    pid_dict = writeInternal.readGeomPIDs(geom_dict, str(msh_dir))
    assert pid_dict == {"WALL-chamber": ["hot", "POR-regen"]}

    found = internalSetup.findPidPorous(pid_dict)
    real_geom_dict = internalSetup.applyPidPorous(geom_dict, pid_dict, found)

    # POR-regen removed from WALL-chamber PIDs and promoted into geom_dict
    assert pid_dict["WALL-chamber"] == ["hot"]
    assert pid_dict["POR-regen"] == ["POR-regen"]
    assert "POR-regen.stl" in geom_dict
    assert "POR-regen.stl" not in real_geom_dict
    assert geom_dict["POR-regen.stl"]["scale"] == "0.001"

    monkeypatch.chdir(case_dir)
    setupCore.linkGeomFiles(real_geom_dict, str(case_dir), str(tmp_path), clean=True)
    writeInternal.writePidPorousGeometry(found, real_geom_dict, str(msh_dir))

    # Standalone POR-regen.stl written; parent WALL-chamber.stl stripped (and no longer a symlink)
    por_out = tri_dir / "POR-regen.stl"
    wall_out = tri_dir / "WALL-chamber.stl"
    assert por_out.is_file() and not por_out.is_symlink()
    assert wall_out.is_file() and not wall_out.is_symlink()
    assert list(geometryIO.readSurfaceTriangles(str(por_out)).keys()) == ["POR-regen"]
    assert list(geometryIO.readSurfaceTriangles(str(wall_out)).keys()) == ["hot"]
    # Original MSH file untouched
    assert set(geometryIO.readSurfaceTriangles(str(wall_stl)).keys()) == {"hot", "POR-regen"}

    # cfMesh surface prep + topoSetDict pick up POR-regen cleanly and exclude it from combined.stl
    cfg = setupCore.getGlobalDefaults(str(Path(repo_root) / "setupTemplates" / "internal"))
    cfg["MESH"]["MESHER"] = ["cfmesh"]
    res = writeInternal.prepCfMeshSurface(geom_dict, cfg, motionInfo=None, mshDir=str(msh_dir))
    assert res["seg01"] == ["WALL-chamber_hot"]
    assert (tri_dir / "POR-regen_scaled.stl").is_file()

    writeInternal.writeTopoSetDict(None, None, geomDict=geom_dict, mesher="cfmesh")
    topo = (case_dir / "system" / "topoSetDict").read_text(encoding="utf-8")
    assert 'name POR-regenSet;' in topo
    assert 'surfaceName "POR-regen_scaled.stl";' in topo
    assert 'name POR-regen; type cellZoneSet;' in topo
