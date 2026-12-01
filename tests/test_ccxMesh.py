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

#unit tests for meshUtilities/ccxMesh.py

import os
import json
import re
import numpy as np
import pytest

try:
    import gmsh
except ImportError:
    gmsh = None

from meshUtilities.ccxMesh import gmshToCcxC3d10, mapBoundaryTriToTetFace, meshParts

needsGmsh = pytest.mark.skipif(gmsh is None, reason='gmsh not installed')


#create a 20x20x20 mm OCC box STEP and matching _pids.json (centroids/areas in meters)
def _makeBoxStep(tmpDir, name='box', zOffsetMm=0.0, pidBottom='FIX-bottom', pidTop='PRES-top'):
    stepPath = os.path.join(str(tmpDir), '%s.step' % (name))
    pidsPath = os.path.join(str(tmpDir), '%s_pids.json' % (name))

    gmsh.initialize()
    gmsh.option.setNumber('General.Terminal', 0)
    try:
        gmsh.model.add(name)
        gmsh.model.occ.addBox(0.0, 0.0, zOffsetMm, 20.0, 20.0, 20.0)
        gmsh.model.occ.synchronize()
        gmsh.write(stepPath)
    finally:
        gmsh.finalize()

    z0 = zOffsetMm * 0.001
    z1 = (zOffsetMm + 20.0) * 0.001
    pids = {
        pidBottom: {'centroid': [0.01, 0.01, z0], 'area': 0.0004},
        pidTop: {'centroid': [0.01, 0.01, z1], 'area': 0.0004},
    }
    with open(pidsPath, 'w') as f:
        json.dump(pids, f)
    return stepPath


#create a small OCC cylinder (R=5 mm, H=10 mm) STEP
def _makeCylStep(tmpDir, name='cyl'):
    stepPath = os.path.join(str(tmpDir), '%s.step' % (name))
    gmsh.initialize()
    gmsh.option.setNumber('General.Terminal', 0)
    try:
        gmsh.model.add(name)
        gmsh.model.occ.addCylinder(0.0, 0.0, 0.0, 0.0, 0.0, 10.0, 5.0)
        gmsh.model.occ.synchronize()
        gmsh.write(stepPath)
    finally:
        gmsh.finalize()
    return stepPath


#parse nodes, elements, and surfaces from mesh.inp
def _parseMeshInp(inpPath):
    nodes = {}
    elements = {}
    surfaces = {}
    mode = None
    curSurf = None

    with open(inpPath, 'r') as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith('**'):
                continue
            if s.startswith('*'):
                u = s.upper()
                if u.startswith('*NODE'):
                    mode = 'NODE'
                elif u.startswith('*ELEMENT'):
                    mode = 'ELEMENT'
                elif u.startswith('*SURFACE'):
                    mode = 'SURFACE'
                    m = re.search(r'NAME=([^,\s]+)', s, re.IGNORECASE)
                    curSurf = m.group(1) if m else 'SURF'
                    surfaces.setdefault(curSurf, [])
                else:
                    mode = None
                continue

            parts = [p.strip() for p in s.split(',') if p.strip()]
            if mode == 'NODE':
                nodes[int(parts[0])] = np.array([float(parts[1]), float(parts[2]), float(parts[3])])
            elif mode == 'ELEMENT':
                elements[int(parts[0])] = [int(p) for p in parts[1:]]
            elif mode == 'SURFACE':
                surfaces[curSurf].append((int(parts[0]), parts[1].upper()))

    return nodes, elements, surfaces


def test_pureHelpers():
    raw = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10]
    swapped = gmshToCcxC3d10(raw)
    assert swapped == [1, 2, 3, 4, 5, 6, 7, 8, 10, 9]
    assert raw == [1, 2, 3, 4, 5, 6, 7, 8, 9, 10]

    tet = (10, 20, 30, 40)
    assert mapBoundaryTriToTetFace(tet, (20, 10, 30)) == 'S1'
    assert mapBoundaryTriToTetFace(tet, (10, 40, 20)) == 'S2'
    assert mapBoundaryTriToTetFace(tet, (30, 40, 20)) == 'S3'
    assert mapBoundaryTriToTetFace(tet, (40, 10, 30)) == 'S4'
    assert mapBoundaryTriToTetFace(tet, (10, 20, 99)) is None


@needsGmsh
def test_c3d10SwapScalingAndSurfaces(tmp_path):
    stepPath = _makeBoxStep(tmp_path, 'box1')
    outDir = os.path.join(str(tmp_path), 'out1')

    partsCfg = {
        'PART-box': {
            'GEOM': [stepPath],
            'MIN_SIZE': ['4.0'],
            'MAX_SIZE': ['8.0'],
            'CURVATURE_PTS': ['12'],
        }
    }
    generalCfg = {
        'GEOM_UNITS': ['mm'],
        'FINE_FACTOR': ['0.5'],
        'XFINE_FACTOR': ['0.25'],
    }

    info = meshParts(partsCfg, generalCfg, outDir=outDir)
    assert 'box' in info
    assert info['box']['elemCount'] > 0
    assert info['box']['nodeCount'] > 0
    assert info['box']['minSicn'] >= 0.05

    inpPath = os.path.join(outDir, 'mesh.inp')
    assert os.path.isfile(inpPath)
    nodes, elements, surfaces = _parseMeshInp(inpPath)

    #verify mm -> m scaling: all node coordinates in [0, 0.02]
    coords = np.array(list(nodes.values()))
    assert np.all(coords >= -1e-7)
    assert np.all(coords <= 0.02 + 1e-7)
    assert np.max(coords) > 0.015

    #verify C3D10 node 9 (0-idx 8) is midpoint of (1, 3) and node 10 (0-idx 9) is midpoint of (2, 3)
    for eid, conn in elements.items():
        assert len(conn) == 10
        c1 = nodes[conn[1]]
        c2 = nodes[conn[2]]
        c3 = nodes[conn[3]]
        mid13 = 0.5 * (c1 + c3)
        mid23 = 0.5 * (c2 + c3)
        assert np.allclose(nodes[conn[8]], mid13, atol=1e-6)
        assert np.allclose(nodes[conn[9]], mid23, atol=1e-6)

    #verify *SURFACE, TYPE=ELEMENT emits valid elemId, S1..S4 entries
    surfBottom = info['box']['surfaces']['FIX-bottom']
    surfTop = info['box']['surfaces']['PRES-top']
    assert len(surfaces[surfBottom]) > 0
    assert len(surfaces[surfTop]) > 0
    for eid, face in surfaces[surfBottom] + surfaces[surfTop]:
        assert eid in elements
        assert face in ('S1', 'S2', 'S3', 'S4')


@needsGmsh
def test_curvaturePtsCylinder(tmp_path):
    stepPath = _makeCylStep(tmp_path, 'cyl')
    outCoarse = os.path.join(str(tmp_path), 'cylCoarse')
    outCurved = os.path.join(str(tmp_path), 'cylCurved')

    generalCfg = {'GEOM_UNITS': 'mm'}
    infoCoarse = meshParts(
        {'cyl': {'GEOM': stepPath, 'MIN_SIZE': 0.5, 'MAX_SIZE': 8.0, 'CURVATURE_PTS': 6}},
        generalCfg,
        outDir=outCoarse,
    )
    infoCurved = meshParts(
        {'cyl': {'GEOM': stepPath, 'MIN_SIZE': 0.5, 'MAX_SIZE': 8.0, 'CURVATURE_PTS': 24}},
        generalCfg,
        outDir=outCurved,
    )
    assert infoCurved['cyl']['elemCount'] > infoCoarse['cyl']['elemCount']


@needsGmsh
def test_fineAndXfineRefinement(tmp_path):
    stepPlain = _makeBoxStep(tmp_path, 'plain', pidBottom='FIX-bot', pidTop='PRES-top')
    stepFine = _makeBoxStep(tmp_path, 'fine', pidBottom='FIX-bot', pidTop='XFINE-top')

    generalCfg = {'GEOM_UNITS': 'mm', 'FINE_FACTOR': 0.5, 'XFINE_FACTOR': 0.25}
    infoPlain = meshParts(
        {'box': {'GEOM': stepPlain, 'MIN_SIZE': 4.0, 'MAX_SIZE': 8.0, 'CURVATURE_PTS': 12}},
        generalCfg,
        outDir=os.path.join(str(tmp_path), 'outPlain'),
    )
    infoFine = meshParts(
        {'box': {'GEOM': stepFine, 'MIN_SIZE': 4.0, 'MAX_SIZE': 8.0, 'CURVATURE_PTS': 12}},
        generalCfg,
        outDir=os.path.join(str(tmp_path), 'outFine'),
    )
    assert infoFine['box']['elemCount'] > infoPlain['box']['elemCount']


@needsGmsh
def test_minSicnGateWritesBadTets(tmp_path):
    stepPath = _makeBoxStep(tmp_path, 'gateBox')
    outDir = os.path.join(str(tmp_path), 'outGate')

    with pytest.raises(RuntimeError):
        meshParts(
            {'box': {'GEOM': stepPath, 'MIN_SIZE': 5.0, 'MAX_SIZE': 10.0, 'CURVATURE_PTS': 8}},
            {'GEOM_UNITS': 'mm', 'MIN_SICN_GATE': 0.99},
            outDir=outDir,
        )
    assert os.path.isfile(os.path.join(outDir, 'badTets.vtk'))


@needsGmsh
def test_multiPartIdOffsets(tmp_path):
    step1 = _makeBoxStep(tmp_path, 'p1', zOffsetMm=0.0, pidBottom='FIX-p1', pidTop='TIE-if')
    step2 = _makeBoxStep(tmp_path, 'p2', zOffsetMm=25.0, pidBottom='TIE-if', pidTop='PRES-p2')
    outDir = os.path.join(str(tmp_path), 'outMulti')

    partsCfg = {
        'PART-p1': {'GEOM': step1, 'MIN_SIZE': 6.0, 'MAX_SIZE': 10.0, 'CURVATURE_PTS': 8},
        'PART-p2': {'GEOM': step2, 'MIN_SIZE': 6.0, 'MAX_SIZE': 10.0, 'CURVATURE_PTS': 8},
    }
    info = meshParts(partsCfg, {'GEOM_UNITS': 'mm'}, outDir=outDir)

    nodes, elements, surfaces = _parseMeshInp(os.path.join(outDir, 'mesh.inp'))
    totalNodes = info['p1']['nodeCount'] + info['p2']['nodeCount']
    totalElems = info['p1']['elemCount'] + info['p2']['elemCount']
    assert len(nodes) == totalNodes
    assert len(elements) == totalElems
    assert info['p1']['surfaces']['TIE-if'] != info['p2']['surfaces']['TIE-if']
    assert len(surfaces[info['p1']['surfaces']['TIE-if']]) > 0
    assert len(surfaces[info['p2']['surfaces']['TIE-if']]) > 0


@needsGmsh
def test_overlappingPidsOnSameFace(tmp_path):
    stepPath = os.path.join(str(tmp_path), 'overlap.step')
    pidsPath = os.path.join(str(tmp_path), 'overlap_pids.json')
    gmsh.initialize()
    gmsh.option.setNumber('General.Terminal', 0)
    try:
        gmsh.model.add('overlap')
        gmsh.model.occ.addBox(0.0, 0.0, 0.0, 20.0, 20.0, 20.0)
        gmsh.model.occ.synchronize()
        gmsh.write(stepPath)
    finally:
        gmsh.finalize()

    with open(pidsPath, 'w') as f:
        json.dump({
            'FIX-bottom': {'centroid': [0.01, 0.01, 0.0], 'area': 0.0004},
            'TEMP-bottom': {'centroid': [0.01, 0.01, 0.0], 'area': 0.0004},
            'PRES-top': {'centroid': [0.01, 0.01, 0.02], 'area': 0.0004},
            'FILM-top': {'centroid': [0.01, 0.01, 0.02], 'area': 0.0004},
        }, f)

    outDir = os.path.join(str(tmp_path), 'outOverlap')
    info = meshParts({'box': {'GEOM': stepPath, 'MIN_SIZE': 6.0, 'MAX_SIZE': 10.0}}, {'GEOM_UNITS': 'mm'}, outDir=outDir)
    _, _, surfaces = _parseMeshInp(os.path.join(outDir, 'mesh.inp'))
    for pid in ('FIX-bottom', 'TEMP-bottom', 'PRES-top', 'FILM-top'):
        assert pid in info['box']['surfaces']
        assert pid in info['box']['nsets']
        assert len(surfaces[info['box']['surfaces'][pid]]) > 0


@needsGmsh
def test_stlAndPreMeshedInpSupport(tmp_path):
    #generate an ASCII STL box via Gmsh (20 mm cube)
    stlPath = os.path.join(str(tmp_path), 'cube.stl')
    gmsh.initialize()
    gmsh.option.setNumber('General.Terminal', 0)
    try:
        gmsh.model.add('stlCube')
        gmsh.model.occ.addBox(0.0, 0.0, 0.0, 20.0, 20.0, 20.0)
        gmsh.model.occ.synchronize()
        gmsh.option.setNumber('Mesh.MeshSizeMin', 6.0)
        gmsh.option.setNumber('Mesh.MeshSizeMax', 10.0)
        gmsh.model.mesh.generate(2)
        gmsh.write(stlPath)
    finally:
        gmsh.finalize()

    outStl = os.path.join(str(tmp_path), 'outStl')
    infoStl = meshParts(
        {'cube': {'GEOM_FILE': stlPath, 'MIN_SIZE': 5.0, 'MAX_SIZE': 10.0, 'CURVATURE_PTS': 8}},
        {'GEOM_UNITS': 'mm'},
        outDir=outStl,
    )
    assert infoStl['cube']['elemCount'] > 0
    nodesStl, _, _ = _parseMeshInp(os.path.join(outStl, 'mesh.inp'))
    coords = np.array(list(nodesStl.values()))
    assert np.max(coords) <= 0.02 + 1e-6

    #passthrough of pre-meshed .inp with multi-part offset
    outInp = os.path.join(str(tmp_path), 'outInp')
    meshInp = os.path.join(outStl, 'mesh.inp')
    infoInp = meshParts(
        {'a': {'GEOM_FILE': meshInp}, 'b': {'GEOM_FILE': meshInp}},
        {'GEOM_UNITS': 'm'},
        outDir=outInp,
    )
    nodesComb, elemsComb, _ = _parseMeshInp(os.path.join(outInp, 'mesh.inp'))
    assert len(nodesComb) == infoInp['a']['nodeCount'] + infoInp['b']['nodeCount']
    assert len(elemsComb) == infoInp['a']['elemCount'] + infoInp['b']['elemCount']


def test_preMeshedInpMultilineGenerateAndNodeSurface(tmp_path):
    inpPath = tmp_path / 'part.inp'
    inpPath.write_text(
        '*NODE\n'
        '1, 0.0, 0.0, 0.0\n'
        '2, 1.0, 0.0, 0.0\n'
        '3, 0.0, 1.0, 0.0\n'
        '4, 0.0, 0.0, 1.0\n'
        '5, 0.5, 0.0, 0.0\n'
        '6, 0.5, 0.5, 0.0\n'
        '7, 0.0, 0.5, 0.0\n'
        '8, 0.0, 0.0, 0.5\n'
        '9, 0.5, 0.0, 0.5\n'
        '10, 0.0, 0.5, 0.5\n'
        '*ELEMENT, TYPE=C3D10, ELSET=EALL\n'
        '1, 1, 2, 3, 4, 5, 6,\n'
        '7, 8, 9, 10\n'
        '*NSET, NSET=FIX-BASE, GENERATE\n'
        '1, 3, 1\n'
        '*SURFACE, NAME=PRES-TOP, TYPE=ELEMENT\n'
        '1, S1\n'
        '*SURFACE, NAME=FORC-NODE, TYPE=NODE\n'
        'FIX-BASE\n'
    )
    outDir = tmp_path / 'out'
    info = meshParts({'p': {'GEOM_FILE': str(inpPath)}}, {'GEOM_UNITS': 'm'}, outDir=str(outDir))
    assert info['p']['elemCount'] == 1
    assert info['p']['nodeCount'] == 10
    assert 'FIX-BASE' in info['p']['nsets']
    assert 'PRES-TOP' in info['p']['surfaces']
    assert 'PRES-TOP' in info['p']['centroids']
    assert 'FORC-NODE' in info['p']['nsets']
    _, elems, _ = _parseMeshInp(str(outDir / 'mesh.inp'))
    assert len(elems[1]) == 10


def test_binaryStlRaisesClearValueError(tmp_path):
    from meshUtilities.ccxMesh import _prepareScaledStl
    binStl = tmp_path / 'bin.stl'
    binStl.write_bytes(b'\x80\x81\x82\xff\xfe' * 20)
    with pytest.raises(ValueError, match='Binary STL'):
        _prepareScaledStl(str(binStl), 0.001, str(tmp_path))
