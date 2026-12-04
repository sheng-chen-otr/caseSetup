"""
Copyright (c) 2026 Zhi Sheng Chen

Licensed under the PolyForm Noncommercial License 1.0.0 (the "License").
You may not use this file except in compliance with the License. Any
commercial use requires a separate commercial license from the copyright
holder.

You may obtain a copy of the License at:
    https://polyformproject.org/licenses/noncommercial/1.0.0

Or see the LICENSE file in the root of this repository.

This software is provided "as is", without warranty of any kind, express or
implied. See the License for the specific language governing permissions
and limitations.
"""

"""Unit tests for the centralized geometryIO surface reader.

These lock in the hardened parsing rules that replaced the previous ad-hoc
parsers, in particular:
  * OBJ ``v `` lines only (``vn``/``vt``/``vp`` excluded).
  * whitespace-robust token splitting (runs of multiple spaces).
  * gzip transparency.
"""
import gzip

import numpy as np
import pytest

import geometryIO


class TestReadObjVertices:
    def test_excludes_vn_vt_and_handles_multispace(self, sample_obj_file, sample_obj_vertices):
        verts = geometryIO.readObjVertices(sample_obj_file)
        assert verts.shape == (4, 3)
        assert np.allclose(verts, np.array(sample_obj_vertices))

    def test_empty_file_returns_empty(self, tmp_path):
        p = tmp_path / "empty.obj"
        p.write_text("# just a comment\n")
        verts = geometryIO.readObjVertices(str(p))
        assert verts.shape == (0, 3)

    def test_gzip_transparent(self, tmp_path, sample_obj_text, sample_obj_vertices):
        p = tmp_path / "sample.obj.gz"
        with gzip.open(p, "wt") as handle:
            handle.write(sample_obj_text)
        verts = geometryIO.readObjVertices(str(p))
        assert np.allclose(verts, np.array(sample_obj_vertices))


class TestReadStlVertices:
    def test_reads_vertices_multispace(self, sample_stl_file, sample_stl_vertices):
        verts = geometryIO.readStlVertices(sample_stl_file)
        assert verts.shape == (3, 3)
        assert np.allclose(verts, np.array(sample_stl_vertices))


class TestReadSurfaceVertices:
    def test_dispatches_obj(self, sample_obj_file, sample_obj_vertices):
        verts = geometryIO.readSurfaceVertices(sample_obj_file)
        assert np.allclose(verts, np.array(sample_obj_vertices))

    def test_dispatches_stl(self, sample_stl_file, sample_stl_vertices):
        verts = geometryIO.readSurfaceVertices(sample_stl_file)
        assert np.allclose(verts, np.array(sample_stl_vertices))


class TestSurfaceBoundingBox:
    def test_obj_bounds(self, sample_obj_file):
        bb = geometryIO.surfaceBoundingBox(sample_obj_file)
        # (minX, minY, minZ, maxX, maxY, maxZ)
        assert bb == pytest.approx((0.0, 0.0, 0.0, 1.0, 1.0, 2.0))

    def test_stl_bounds(self, sample_stl_file):
        bb = geometryIO.surfaceBoundingBox(sample_stl_file)
        assert bb == pytest.approx((0.0, 0.0, 0.0, 1.0, 1.0, 2.0))

    def test_empty_raises(self, tmp_path):
        p = tmp_path / "empty.obj"
        p.write_text("# nothing here\n")
        with pytest.raises(ValueError):
            geometryIO.surfaceBoundingBox(str(p))


class TestTranslateSurface:
    def test_stl_named_and_unnamed_and_gz(self, tmp_path):
        stl = (
            "solid\n"
            " facet normal 0 0 1\n  outer loop\n"
            "   vertex 0 0 0\n   vertex 1 0 0\n   vertex 0 1 0\n"
            "  endloop\n endfacet\nendsolid\n"
            "solid box\n"
            " facet normal 0 0 1\n  outer loop\n"
            "   vertex 0 0 1\n   vertex 1 0 1\n   vertex 0 1 1\n"
            "  endloop\n endfacet\nendsolid box\n"
        )
        src = tmp_path / "REF-unnamed.stl"
        src.write_text(stl)
        out = tmp_path / "out.stl"
        geometryIO.translateSurface(str(src), str(out), (0.0, 0.0, 0.25))
        verts = geometryIO.readStlVertices(str(out))
        assert np.allclose(verts[:, :2], [[0, 0], [1, 0], [0, 1], [0, 0], [1, 0], [0, 1]])
        assert np.allclose(verts[:, 2], [0.25, 0.25, 0.25, 1.25, 1.25, 1.25])
        assert np.allclose(geometryIO.readStlVertices(str(src))[:, 2], [0, 0, 0, 1, 1, 1])

        gzSrc = tmp_path / "REF-box.stl.gz"
        with gzip.open(gzSrc, "wt") as handle:
            handle.write(stl)
        gzOut = tmp_path / "gzOut.stl"
        geometryIO.translateSurface(str(gzSrc), str(gzOut), (1.0, -2.0, 0.5))
        gzVerts = geometryIO.readStlVertices(str(gzOut))
        assert np.allclose(gzVerts[0], [1.0, -2.0, 0.5])
        assert np.allclose(gzVerts[3], [1.0, -2.0, 1.5])

    def test_obj_shared_vertices_across_groups(self, tmp_path):
        obj = (
            "v 0 0 0\n"
            "v 1 0 0\n"
            "v 1 1 0\n"
            "v 0 1 0\n"
            "g a\nf 1 2 3\n"
            "g b\nf 1 3 4\n"
        )
        src = tmp_path / "REF-shared.obj"
        src.write_text(obj)
        out = tmp_path / "out.obj"
        geometryIO.translateSurface(str(src), str(out), (0.0, 0.0, -0.5))
        verts = geometryIO.readObjVertices(str(out))
        assert np.allclose(verts[:, 2], -0.5)
        assert np.allclose(verts[:, :2], [[0, 0], [1, 0], [1, 1], [0, 1]])


class TestDeformSurfaceZ:
    def test_stl_and_obj_gz(self, tmp_path):
        stl = (
            "solid\n"
            " facet normal 0 0 1\n  outer loop\n"
            "   vertex 0.1 0.2 0\n   vertex 0.3 0.4 0.5\n   vertex 0.5 0.6 1\n"
            "  endloop\n endfacet\nendsolid\n"
        )
        srcStl = tmp_path / "REF-deform.stl"
        srcStl.write_text(stl)
        outStl = tmp_path / "outStl.stl"
        geometryIO.deformSurfaceZ(str(srcStl), str(outStl), lambda z: 0.2 * z)
        vertsStl = geometryIO.readStlVertices(str(outStl))
        assert np.allclose(vertsStl[:, :2], [[0.1, 0.2], [0.3, 0.4], [0.5, 0.6]])
        assert np.allclose(vertsStl[:, 2], [0.0, 0.6, 1.2])

        obj = "v 1 2 0.2\nv 3 4 0.8\ng box\nf 1 2 1\n"
        srcObj = tmp_path / "REF-deform.obj.gz"
        with gzip.open(srcObj, "wt") as handle:
            handle.write(obj)
        outObj = tmp_path / "outObj.obj"
        geometryIO.deformSurfaceZ(str(srcObj), str(outObj), lambda z: z + 0.1)
        vertsObj = geometryIO.readObjVertices(str(outObj))
        assert np.allclose(vertsObj[:, :2], [[1.0, 2.0], [3.0, 4.0]])
        assert np.allclose(vertsObj[:, 2], [0.5, 1.7])
