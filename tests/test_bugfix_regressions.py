"""Regression tests for bug fixes in writeConstant.py and utilities.py."""

import gzip
import os
import struct

import numpy as np
import pandas as pd
import pytest

import utilities
import writeConstant


def _make_box_mesh(origin=(0.0, 0.0, 0.0), size=(1.0, 1.0, 1.0)):
    """Return outward-wound (vertices, faces) for an axis-aligned box."""
    ox, oy, oz = origin
    dx, dy, dz = size
    vertices = np.array(
        [
            [ox, oy, oz],
            [ox + dx, oy, oz],
            [ox + dx, oy + dy, oz],
            [ox, oy + dy, oz],
            [ox, oy, oz + dz],
            [ox + dx, oy, oz + dz],
            [ox + dx, oy + dy, oz + dz],
            [ox, oy + dy, oz + dz],
        ],
        dtype=float,
    )
    faces = np.array(
        [
            [0, 2, 1], [0, 3, 2],  # -z
            [4, 5, 6], [4, 6, 7],  # +z
            [0, 1, 5], [0, 5, 4],  # -y
            [2, 3, 7], [2, 7, 6],  # +y
            [0, 4, 7], [0, 7, 3],  # -x
            [1, 2, 6], [1, 6, 5],  # +x
        ],
        dtype=int,
    )
    return vertices, faces


def _write_binary_stl_bytes(vertices, faces):
    header = b"binary stl test header" + b"\x00" * (80 - 22)
    chunks = [header, struct.pack("<I", len(faces))]
    for f in faces:
        chunks.append(struct.pack("<fff", 0.0, 0.0, 0.0))
        for idx in f:
            v = vertices[idx]
            chunks.append(struct.pack("<fff", float(v[0]), float(v[1]), float(v[2])))
        chunks.append(struct.pack("<H", 0))
    return b"".join(chunks)


def _write_ascii_stl_text(vertices, faces):
    lines = ["solid testbox"]
    for f in faces:
        lines.append("  facet normal 0 0 0")
        lines.append("    outer loop")
        for idx in f:
            v = vertices[idx]
            lines.append("      vertex %f %f %f" % (v[0], v[1], v[2]))
        lines.append("    endloop")
        lines.append("  endfacet")
    lines.append("endsolid testbox\n")
    return "\n".join(lines)


def _write_obj_text(vertices, faces):
    lines = ["v %f %f %f" % (v[0], v[1], v[2]) for v in vertices]
    lines += ["f %d %d %d" % (f[0] + 1, f[1] + 1, f[2] + 1) for f in faces]
    return "\n".join(lines) + "\n"


# ---------------------------------------------------------------------------
# writeConstant.writeTransportProperties
# ---------------------------------------------------------------------------
class TestWriteTransportProperties:
    def _setup_case(self, tmp_path, monkeypatch):
        tpl = tmp_path / "templates" / "defaultDicts" / "constant"
        tpl.mkdir(parents=True)
        (tpl / "transportProperties").write_text("nu [0 2 -1 0 0 0 0] <VISCOSITY>;\n")
        case_dir = tmp_path / "case"
        (case_dir / "constant").mkdir(parents=True)
        monkeypatch.chdir(case_dir)
        return str(tmp_path / "templates"), case_dir

    def test_default_viscosity_resolves_from_properties_dict(self, tmp_path, monkeypatch):
        tpl_loc, case_dir = self._setup_case(tmp_path, monkeypatch)
        cfg = {
            "GLOBAL_MATERIAL": {
                "MATERIAL_TYPES": ["air"],
                "VISCOSITY": ["default"],
            }
        }
        writeConstant.writeTransportProperties(tpl_loc, cfg)
        content = (case_dir / "constant" / "transportProperties").read_text()
        assert "default" not in content
        assert str(writeConstant.propertiesDict["air"]["nu"]) in content

    def test_explicit_viscosity_written_verbatim(self, tmp_path, monkeypatch):
        tpl_loc, case_dir = self._setup_case(tmp_path, monkeypatch)
        cfg = {
            "GLOBAL_MATERIAL": {
                "MATERIAL_TYPES": ["air"],
                "VISCOSITY": ["1.82e-5"],
            }
        }
        writeConstant.writeTransportProperties(tpl_loc, cfg)
        content = (case_dir / "constant" / "transportProperties").read_text()
        assert "1.82e-5" in content

    def test_default_viscosity_unknown_material_exits(self, tmp_path, monkeypatch):
        tpl_loc, _ = self._setup_case(tmp_path, monkeypatch)
        cfg = {
            "GLOBAL_MATERIAL": {
                "MATERIAL_TYPES": ["unobtainium"],
                "VISCOSITY": ["default"],
            }
        }
        with pytest.raises(SystemExit):
            writeConstant.writeTransportProperties(tpl_loc, cfg)


# ---------------------------------------------------------------------------
# writeConstant.writeMRFG
# ---------------------------------------------------------------------------
class TestWriteMRFG:
    def _setup_case(self, tmp_path, monkeypatch):
        tpl = tmp_path / "templates" / "defaultDicts" / "constant"
        tpl.mkdir(parents=True)
        (tpl / "MRFProperties").write_text("<MRF_ZONES>\n")
        case_dir = tmp_path / "case"
        (case_dir / "constant").mkdir(parents=True)
        monkeypatch.chdir(case_dir)
        return str(tmp_path / "templates"), case_dir

    def test_all_custom_mrf_values_no_unbound_and_uses_mrf_keys(self, tmp_path, monkeypatch):
        tpl_loc, case_dir = self._setup_case(tmp_path, monkeypatch)
        called = {"read": False}

        def fail_read(geom):
            called["read"] = True
            raise AssertionError("readGeomFile should not be called when all MRF values are custom")

        monkeypatch.setattr(writeConstant, "readGeomFile", fail_read)
        cfg = {
            "BC_SETUP": {"INLET_MAG": ["20.0"], "FRT_WH_CTR": ["0", "0", "0"]},
            "MRFG_FL": {
                "MRF_RAD": ["0.32"],
                "MRF_CENTER": ["1.1", "0.75", "0.32"],
                "MRF_AXIS": ["0", "-1", "0"],
                "ROT_MRF": ["true"],
            },
        }
        writeConstant.writeMRFG(tpl_loc, {"MRFG_FL.stl": {}}, cfg)
        assert not called["read"]
        content = (case_dir / "constant" / "MRFProperties").read_text()
        assert "origin (1.100000 0.750000 0.320000);" in content
        assert "axis (0.000000 -1.000000 0.000000);" in content
        assert "omega constant 62.5;" in content

    def test_partial_default_mixes_calculated_and_custom_mrf_keys(self, tmp_path, monkeypatch):
        tpl_loc, case_dir = self._setup_case(tmp_path, monkeypatch)
        monkeypatch.setattr(writeConstant, "readGeomFile", lambda g: (np.zeros((3, 3)), np.zeros((1, 3), dtype=int)))
        monkeypatch.setattr(writeConstant, "find_wheel_axis", lambda v, f: (1.0, 0.5, 0.35, 0.0, -1.0, 0.0))
        cfg = {
            "BC_SETUP": {"INLET_MAG": ["14.0"], "FRT_WH_CTR": ["0", "0", "0.0"]},
            "MRFG_FR": {
                "MRF_RAD": ["default"],
                "MRF_CENTER": ["2.0", "-0.6", "0.4"],
                "MRF_AXIS": ["0", "1", "0"],
                "ROT_MRF": ["true"],
            },
        }
        writeConstant.writeMRFG(tpl_loc, {"MRFG_FR.stl": {}}, cfg)
        content = (case_dir / "constant" / "MRFProperties").read_text()
        assert "origin (2.000000 -0.600000 0.400000);" in content
        assert "axis (0.000000 1.000000 0.000000);" in content
        assert "omega constant 40.0;" in content

    def test_invalid_custom_value_falls_back_to_calculated(self, tmp_path, monkeypatch):
        tpl_loc, case_dir = self._setup_case(tmp_path, monkeypatch)
        monkeypatch.setattr(writeConstant, "readGeomFile", lambda g: (np.zeros((3, 3)), np.zeros((1, 3), dtype=int)))
        monkeypatch.setattr(writeConstant, "find_wheel_axis", lambda v, f: (1.0, 0.5, 0.5, 0.0, -1.0, 0.0))
        cfg = {
            "BC_SETUP": {"INLET_MAG": ["10.0"], "FRT_WH_CTR": ["0", "0", "0.0"]},
            "MRFG_RL": {
                "MRF_RAD": ["not_a_number"],
                "MRF_CENTER": ["1.5", "0.5", "0.5"],
                "MRF_AXIS": ["0", "-1", "0"],
                "ROT_MRF": ["true"],
            },
        }
        writeConstant.writeMRFG(tpl_loc, {"MRFG_RL.stl": {}}, cfg)
        content = (case_dir / "constant" / "MRFProperties").read_text()
        assert "origin (1.500000 0.500000 0.500000);" in content
        assert "omega constant 20.0;" in content


# ---------------------------------------------------------------------------
# utilities.readGeomFile & is_ascii_stl
# ---------------------------------------------------------------------------
class TestReadGeomFile:
    def test_loads_obj_ascii_stl_binary_stl_and_gz(self, tmp_path, monkeypatch):
        tri_dir = tmp_path / "constant" / "triSurface"
        tri_dir.mkdir(parents=True)
        monkeypatch.chdir(tmp_path)

        verts, faces = _make_box_mesh()
        (tri_dir / "box.obj").write_text(_write_obj_text(verts, faces))
        with gzip.open(tri_dir / "box.obj.gz", "wt") as f:
            f.write(_write_obj_text(verts, faces))

        (tri_dir / "box_ascii.stl").write_text(_write_ascii_stl_text(verts, faces))
        with gzip.open(tri_dir / "box_ascii.stl.gz", "wt") as f:
            f.write(_write_ascii_stl_text(verts, faces))

        bin_bytes = _write_binary_stl_bytes(verts, faces)
        (tri_dir / "box_bin.stl").write_bytes(bin_bytes)
        with gzip.open(tri_dir / "box_bin.stl.gz", "wb") as f:
            f.write(bin_bytes)

        for fname in (
            "box.obj",
            "box.obj.gz",
            "box_ascii.stl",
            "box_ascii.stl.gz",
            "box_bin.stl",
            "box_bin.stl.gz",
        ):
            v, f_arr = utilities.readGeomFile(fname)
            assert f_arr.shape == (12, 3), f"Failed face count for {fname}"
            assert v.shape[1] == 3

    def test_is_ascii_stl_restores_file_position(self, tmp_path):
        verts, faces = _make_box_mesh()
        p = tmp_path / "ascii.stl"
        p.write_text(_write_ascii_stl_text(verts, faces))
        with open(p, "rt") as f:
            assert utilities.is_ascii_stl(f) is True
            assert f.tell() == 0


# ---------------------------------------------------------------------------
# utilities.calculate_moi_tensor
# ---------------------------------------------------------------------------
class TestCalculateMoiTensor:
    def test_unit_cube(self):
        verts, faces = _make_box_mesh((0.0, 0.0, 0.0), (1.0, 1.0, 1.0))
        moi = utilities.calculate_moi_tensor(verts, faces)
        expected = np.eye(3) / 6.0
        assert np.allclose(moi, expected, atol=1e-12)

    def test_translated_box_parallel_axis_invariance(self):
        a, b, c = 2.0, 3.0, 4.0
        vol = a * b * c
        verts, faces = _make_box_mesh((10.0, -5.0, 1.0), (a, b, c))
        moi = utilities.calculate_moi_tensor(verts, faces)
        expected = np.diag([
            vol * (b**2 + c**2) / 12.0,
            vol * (a**2 + c**2) / 12.0,
            vol * (a**2 + b**2) / 12.0,
        ])
        assert np.allclose(moi, expected, atol=1e-10)

    def test_reversed_winding_produces_positive_moi(self):
        verts, faces = _make_box_mesh((0.0, 0.0, 0.0), (1.0, 1.0, 1.0))
        moi = utilities.calculate_moi_tensor(verts, faces[:, ::-1])
        assert np.allclose(moi, np.eye(3) / 6.0, atol=1e-12)


# ---------------------------------------------------------------------------
# utilities.createRideHeightCases & getBoundingBox
# ---------------------------------------------------------------------------
class TestRideHeightAndBoundingBox:
    def test_create_ride_height_cases_stores_pitch_roll_as_str_lists(self, tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)
        captured = []

        def fake_write(cfg, path):
            captured.append(cfg)

        monkeypatch.setattr(utilities, "writeToRHCaseSetup", fake_write)
        rh = pd.DataFrame([
            {"point": 1, "tunnel_pitch": 1.25, "tunnel_roll": -0.5, "tunnel_heave": 0.01, "yaw": 0.0, "roll": 0.0}
        ])
        full_cfg = {
            "BC_SETUP": {
                "DOMAIN_PITCH": ["0.5"],
                "DOMAIN_ROLL": ["0.25"],
                "YAW": ["0.0"],
                "REFCOR": ["0.0", "0.0", "0.0"],
            },
            "GLOBAL_SIM_CONTROL": {"SIM_SYM": ["full"]},
            "RIDE_HEIGHT_SETUP": {"RUN_RH_POINTS": [""]},
        }
        utilities.createRideHeightCases(rh, full_cfg)
        assert len(captured) == 1
        assert captured[0]["BC_SETUP"]["DOMAIN_PITCH"] == ["1.75"]
        assert captured[0]["BC_SETUP"]["DOMAIN_ROLL"] == ["-0.25"]

    def test_get_bounding_box_error_formats_geom_name(self, monkeypatch):
        monkeypatch.setattr(utilities, "getBashOutput", lambda *a, **kw: ["Bounding Box : bad"])
        with pytest.raises(SystemExit) as excinfo:
            utilities.getBoundingBox("broken_part.stl")
        assert "broken_part.stl" in str(excinfo.value)
        assert "%s" not in str(excinfo.value)

    def test_get_bounding_box_empty_output_formats_geom_name(self, monkeypatch):
        monkeypatch.setattr(utilities, "getBashOutput", lambda *a, **kw: [])
        with pytest.raises(SystemExit) as excinfo:
            utilities.getBoundingBox("missing_part.stl")
        assert "missing_part.stl" in str(excinfo.value)
