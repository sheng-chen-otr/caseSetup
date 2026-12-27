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

import os
import re
import numpy as np
import pytest

import setupCore
import writeInternal
import motionUtilities
import geometryIO


REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), os.pardir))
TEMPLATE_LOC = os.path.join(REPO_ROOT, 'setupTemplates', 'internal')


def _writeSimpleStl(path, solids):
    #solids: dict {pid: list of (3, 3) triangles}
    tris = {}
    for pid, triList in solids.items():
        tris[pid] = np.array(triList, dtype=float)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    motionUtilities.writeStlTriangles(path, tris)


def _baseSetup(mesher='cfmesh', parallel='on', threads='8', featureAngle='35', allowDisc='1'):
    return {
        'GLOBAL_SIM_CONTROL': {'SOLVER': ['rhoPimpleFoam'], 'TURB_MODEL': ['laminar']},
        'GLOBAL_MATERIAL': {'GAS': ['air'], 'CHARGE_PRESSURE': ['1.5e5'], 'INIT_T': ['300'],
                            'INIT_T_FIELD': ['uniform'], 'TRANSPORT': ['sutherland'],
                            'MOL_WEIGHT': ['default'], 'CP': ['default'], 'MU': ['default'],
                            'NU': ['default'], 'PR': ['default'],
                            'SUTHERLAND_AS': ['default'], 'SUTHERLAND_TS': ['default']},
        'GLOBAL_CONTROL': {'STARTFROM': ['latestTime'], 'FREQ': ['10'], 'N_CYCLES': ['1'],
                           'MAX_CO': ['1'], 'MAX_DT': ['1e-4'], 'INIT_DT': ['1e-6'],
                           'WRITE_PER_CYCLE': ['20'], 'END_TIME': [''], 'WRITE_INTERVAL': [''],
                           'N_ITER': ['2000'], 'WRITE_ITER': ['500']},
        'GLOBAL_REFINEMENT': {'BASE_CELL': ['0.004'], 'LOC_IN_MESH': ['0.001', '0.001', '0.001'],
                              'RESOLVE_FEAT_ANGLE': ['30'], 'FEAT_EDGE_ANGLE': ['140'],
                              'FEATURE_LEVEL': ['surface'], 'FEATURE_SNAP': ['explicit'],
                              'N_CELLS_BETWEEN_LEVELS': ['2'], 'FINAL_LAYER_THICKNESS': ['0.4'],
                              'MIN_LAYER_THICKNESS': ['0.1'], 'ZERO_LAYERS': ['slip']},
        'GLOBAL_COMPUTE_SETUP': {'EXPORT': ['ensight'], 'DECOMP_METHOD': ['scotch'], 'NUM_PROCS': ['4']},
        'CLUSTER_ENVIRONMENT': {'ACCOUNT': [''], 'MODULES': [''], 'MPI_RUN': ['srun'],
                                'PARTITION': [''], 'NUM_PROCS': ['4'], 'LOCAL_PROCS': ['4'],
                                'NODES': ['1'], 'RUN_TIME': ['01:00:00'], 'JOB_NAME': ['auto'],
                                'POST_MODULES': [''], 'POST_MEM': [''], 'POST_ENV': [''],
                                'POST_CONFIG': [''], 'POST_CPUS': ['1'], 'POST_TIME': ['00:10:00'],
                                'PVBATCH': ['pvbatch'], 'GSHEET': ['False'], 'COPY_BACK': ['False'],
                                'MOTION_TIME': ['00:20:00']},
        'MESH': {'MESHER': [mesher], 'FEATURE_ANGLE': [featureAngle],
                 'ALLOW_DISCONTINUITY': [allowDisc], 'CFMESH_PARALLEL': [parallel],
                 'CFMESH_THREADS': [threads]},
        'WALL-ch': {'GAP_PIDS': ['gap']},
        'MOVE-pist': {},
    }


def test_get_mesher_config_validation():
    cfg = writeInternal.getMesherConfig(_baseSetup(mesher='CFMESH', parallel='yes', threads='12',
                                                   featureAngle='45', allowDisc='0'))
    assert cfg == {'mesher': 'cfmesh', 'featureAngle': 45.0, 'allowDiscontinuity': 0,
                   'parallel': True, 'threads': 12, 'stokesmeshBin': 'auto',
                   'surfaceCleanMerge': 0.0, 'stokesmeshImprove': True,
                   'stokesmeshNonOrtho': 65.0, 'stokesmeshSkewness': 3.5,
                   'volumeCheckTol': 0.02}

    defaultCfg = writeInternal.getMesherConfig({})
    assert defaultCfg == {'mesher': 'snappy', 'featureAngle': 30.0, 'allowDiscontinuity': 1,
                          'parallel': True, 'threads': 16, 'stokesmeshBin': 'auto',
                          'surfaceCleanMerge': 0.0, 'stokesmeshImprove': True,
                          'stokesmeshNonOrtho': 65.0, 'stokesmeshSkewness': 3.5,
                          'volumeCheckTol': 0.02}

    for bad in (
        {'MESH': {'MESHER': ['tetgen']}},
        {'MESH': {'FEATURE_ANGLE': ['0']}},
        {'MESH': {'FEATURE_ANGLE': ['185']}},
        {'MESH': {'ALLOW_DISCONTINUITY': ['2']}},
        {'MESH': {'CFMESH_PARALLEL': ['maybe']}},
        {'MESH': {'CFMESH_THREADS': ['0']}},
        {'MESH': {'CFMESH_THREADS': ['abc']}},
    ):
        with pytest.raises(SystemExit):
            writeInternal.getMesherConfig(bad)


def test_prep_cfmesh_surface_merges_and_skips(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    triDir = tmp_path / 'constant' / 'triSurface'
    seg2Dir = tmp_path / 'meshes' / 'seg02' / 'constant' / 'triSurface'

    triA = [[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]]
    triB = [[[0.0, 0.0, 2.0], [1.0, 0.0, 2.0], [0.0, 1.0, 2.0]]]
    _writeSimpleStl(str(triDir / 'WALL-ch.stl'), {'hot': triA, 'cold': triB})
    _writeSimpleStl(str(triDir / 'MOVE-pist.stl'), {'crown': triA})
    _writeSimpleStl(str(triDir / 'POR-reg.stl'), {'por': triA})
    _writeSimpleStl(str(triDir / 'FAN-baff.stl'), {'fan': triA})
    _writeSimpleStl(str(triDir / 'REF-box.stl'), {'ref': triA})
    _writeSimpleStl(str(triDir / 'SMP-plane.stl'), {'smp': triA})

    _writeSimpleStl(str(seg2Dir / 'WALL-ch.stl'), {'hot': triA, 'cold': triB})
    _writeSimpleStl(str(seg2Dir / 'MOVE-pist.stl'), {'crown': triB})

    geomDict = {
        'WALL-ch.stl': {'scale': '0.5', 'refinement': '1', 'layers': '2', 'expansion': '1.2', 'wallmodel': 'low'},
        'MOVE-pist.stl': {'scale': '1', 'refinement': '1', 'layers': '0', 'expansion': '1.2', 'wallmodel': 'low'},
        'POR-reg.stl': {'scale': '1', 'refinement': '2', 'layers': '0', 'expansion': '1.2', 'wallmodel': 'low'},
        'FAN-baff.stl': {'scale': '1', 'refinement': '1', 'layers': '0', 'expansion': '1.2', 'wallmodel': 'low'},
        'REF-box.stl': {'scale': '1', 'refinement': '2', 'layers': '0', 'expansion': '1.2', 'wallmodel': 'low'},
        'SMP-plane.stl': {'scale': '1', 'refinement': '0', 'layers': '0', 'expansion': '1.2', 'wallmodel': 'low'},
    }
    motionInfo = {'segments': [(0.0, 180.0), (180.0, 360.0)]}

    merged = writeInternal.prepCfMeshSurface(geomDict, _baseSetup(), motionInfo=motionInfo)
    assert set(merged.keys()) == {'seg01', 'seg02'}
    assert merged['seg01'] == ['WALL-ch_hot', 'WALL-ch_cold', 'MOVE-pist_crown']
    assert merged['seg02'] == ['WALL-ch_hot', 'WALL-ch_cold', 'MOVE-pist_crown']

    #verify scaling and that POR/FAN/REF/SMP were not merged into combined.stl
    readBack = geometryIO.readSurfaceTriangles(str(triDir / 'combined.stl'))
    assert set(readBack.keys()) == {'WALL-ch_hot', 'WALL-ch_cold', 'MOVE-pist_crown'}
    assert np.allclose(readBack['WALL-ch_cold'][0][0], [0.0, 0.0, 1.0])
    assert (triDir / 'POR-reg.stl').is_file()
    assert (triDir / 'FAN-baff.stl').is_file()


def test_write_mesh_dict_levels_boxes_layers_and_segments(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    triDir = tmp_path / 'constant' / 'triSurface'
    seg2Dir = tmp_path / 'meshes' / 'seg02' / 'constant' / 'triSurface'

    box1 = [[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 1.0]]]
    box2 = [[[2.0, 0.0, 0.0], [4.0, 0.0, 0.0], [2.0, 2.0, 2.0]]]
    _writeSimpleStl(str(triDir / 'POR-reg.stl'), {'por': box1})
    _writeSimpleStl(str(triDir / 'REF-box.stl'), {'ref': box1})
    _writeSimpleStl(str(seg2Dir / 'POR-reg.stl'), {'por': box2})
    _writeSimpleStl(str(seg2Dir / 'REF-box.stl'), {'ref': box2})

    geomDict = {
        'WALL-ch.stl': {'scale': '1', 'refinement': '1', 'layers': '3', 'expansion': '1.2', 'wallmodel': 'low'},
        'MOVE-pist.stl': {'scale': '1', 'refinement': '1', 'layers': '2', 'expansion': '1.2', 'wallmodel': 'low'},
        'POR-reg.stl': {'scale': '1', 'refinement': '2', 'layers': '0', 'expansion': '1.2', 'wallmodel': 'low'},
        'REF-box.stl': {'scale': '1', 'refinement': '3', 'layers': '0', 'expansion': '1.2', 'wallmodel': 'low'},
    }
    pidDict = {
        'WALL-ch': ['hot', 'side-fine', 'rim-extrafine', 'gapWall', 'movingPid', 'noLayerPid'],
        'MOVE-pist': ['crown', 'skirt'],
    }
    meshGroups = {
        'WALL-ch': [
            {'name': 'gHot', 'pids': ['hot'], 'level': (3, 3), 'layers': 4,
             'stack': (0.0001, 0.0003, 0.0008, 1.25)},
            {'name': 'gNone', 'pids': ['noLayerPid'], 'level': None, 'layers': 0, 'stack': None},
        ],
        'MOVE-pist': [
            {'name': 'gCrown', 'pids': ['crown'], 'level': None, 'layers': 2,
             'stack': (0.00005, 0.0001, 0.00015, 1.1)},
        ],
    }
    motionInfo = {
        'segments': [(0.0, 180.0), (180.0, 360.0)],
        'movingPids': {'WALL-ch': ['movingPid']},
        'gapRefs': [{'name': 'GAPREF-pist', 'file': 'GAPREF-pist.stl', 'distance': 0.002, 'level': 4}],
    }

    writeInternal.writeMeshDict(TEMPLATE_LOC, geomDict, _baseSetup(), pidDict, motionInfo, meshGroups)

    #must not write snappy/blockMesh dicts
    for forbidden in ('blockMeshDict', 'snappyHexMeshDict', 'surfaceFeatureExtractDict', 'snappyRefinementDict'):
        assert not (tmp_path / 'system' / forbidden).exists()

    meshDictText = (tmp_path / 'system' / 'meshDict').read_text()
    assert 'surfaceFile "constant/triSurface/combined.fms";' in meshDictText
    assert 'maxCellSize 0.004;' in meshDictText
    assert '"WALL-ch_hot" { additionalRefinementLevels 3; }' in meshDictText
    assert '"WALL-ch_side-fine" { additionalRefinementLevels 2; }' in meshDictText
    assert '"WALL-ch_rim-extrafine" { additionalRefinementLevels 3; }' in meshDictText
    assert '"WALL-ch_gapWall" { additionalRefinementLevels 4; refinementThickness 0.002; }' in meshDictText
    assert '"MOVE-pist_skirt" { additionalRefinementLevels 2; }' in meshDictText
    assert 'cellSize 0.001;' in meshDictText
    assert 'cellSize 0.0005;' in meshDictText
    assert 'centre (0.5 0.5 0.5);' in meshDictText
    assert 'allowDiscontinuity 1;' in meshDictText
    assert 'optimiseLayer 1;' in meshDictText
    assert '"WALL-ch_hot" { nLayers 4; thicknessRatio 1.25; maxFirstLayerThickness 0.0001; allowDiscontinuity 1; }' in meshDictText
    assert '"MOVE-pist_crown" { nLayers 2; thicknessRatio 1.1; maxFirstLayerThickness 5e-05; allowDiscontinuity 1; }' in meshDictText
    assert '"MOVE-pist_skirt"' not in meshDictText.split('boundaryLayers')[1].split('renameBoundary')[0]
    assert '"WALL-ch_gapWall"' not in meshDictText.split('boundaryLayers')[1].split('renameBoundary')[0]
    assert '"WALL-ch_movingPid"' not in meshDictText.split('boundaryLayers')[1].split('renameBoundary')[0]
    assert '"WALL-ch_noLayerPid"' not in meshDictText.split('boundaryLayers')[1].split('renameBoundary')[0]
    assert '"WALL-ch_hot" { newName WALL-ch_hot; type wall; }' in meshDictText

    seg2Text = (tmp_path / 'meshes' / 'seg02' / 'system' / 'meshDict').read_text()
    assert 'centre (3 1 1);' in seg2Text
    assert 'lengthX 2;' in seg2Text


def test_make_scripts_internal_cfmesh_parallel_vs_serial_and_snappy(tmp_path, monkeypatch):
    #parallel cfmesh with segments
    parDir = tmp_path / 'par'
    parDir.mkdir()
    monkeypatch.chdir(parDir)
    (parDir / 'system').mkdir()
    (parDir / 'system' / 'meshDict').write_text('FoamFile {}\n')
    motionInfo = {'segments': [(0.0, 180.0), (180.0, 360.0)], 'remeshAnchor': 'midpoint'}
    writeInternal.makeScriptsInternal(TEMPLATE_LOC, _baseSetup(mesher='cfmesh', parallel='on', threads='8',
                                                               featureAngle='35'),
                                      '/opt/caseSetup', ['zoneA'], motionInfo=motionInfo)
    runPar = (parDir / 'runScript').read_text()
    assert 'surfaceFeatureEdges -angle 35 constant/triSurface/combined.stl constant/triSurface/combined.fms' in runPar
    assert 'export OMP_NUM_THREADS=1; $RUN cartesianMesh -parallel > log.cartesianMesh 2>&1' in runPar
    assert 'reconstructParMesh -constant -mergeTol 1e-6 > log.reconstructParMesh 2>&1' in runPar
    assert 'rm -rf processor*;' in runPar
    assert 'improveMeshQuality -nLoops 10 -nIterations 30 -nSurfaceIterations 5 -qualityThreshold 0.1 > log.improveMeshQuality 2>&1' in runPar
    assert runPar.index('improveMeshQuality') < runPar.index('checkMesh > log.checkMesh')
    assert 'renumberMesh -overwrite > log.renumberMesh 2>&1' in runPar
    assert 'decomposePar -force -constant > log.decomposePar 2>&1' in runPar
    assert 'remeshRun.py\' build-cfmesh $s --run "$RUN" --angle 35 --parallel on --threads 8 --zones zoneA' in runPar
    assert 'blockMesh' not in runPar
    assert 'snappyHexMesh' not in runPar
    #no decomposePar before cartesianMesh
    assert runPar.index('cartesianMesh -parallel') < runPar.index('decomposePar -force -constant')
    sigPar = (parDir / 'system' / 'meshSignature').read_text()
    assert 'system/meshDict' in sigPar

    #serial cfmesh
    serDir = tmp_path / 'ser'
    serDir.mkdir()
    monkeypatch.chdir(serDir)
    writeInternal.makeScriptsInternal(TEMPLATE_LOC, _baseSetup(mesher='cfmesh', parallel='off', threads='12',
                                                               featureAngle='40'),
                                      '/opt/caseSetup', ['zoneA'])
    runSer = (serDir / 'runScript').read_text()
    assert 'export OMP_NUM_THREADS=12; cartesianMesh > log.cartesianMesh 2>&1' in runSer
    assert 'cartesianMesh -parallel' not in runSer
    assert 'reconstructParMesh' not in runSer
    assert 'decomposePar -force -constant > log.decomposePar 2>&1' in runSer

    #snappy unchanged
    snappyDir = tmp_path / 'snappy'
    snappyDir.mkdir()
    monkeypatch.chdir(snappyDir)
    writeInternal.makeScriptsInternal(TEMPLATE_LOC, _baseSetup(mesher='snappy'), '/opt/caseSetup', ['zoneA'])
    runSnappy = (snappyDir / 'runScript').read_text()
    assert 'blockMesh > log.blockMesh' in runSnappy
    assert 'snappyHexMesh -parallel' in runSnappy
    assert 'cartesianMesh' not in runSnappy

    #addSetupInfo MESHER marker
    cfSetup = _baseSetup(mesher='cfmesh')
    writeInternal.addSetupInfo(cfSetup, {})
    assert cfSetup['SETUP_INFO']['MESHER'] == ['cfmesh']
    snSetup = _baseSetup(mesher='snappy')
    writeInternal.addSetupInfo(snSetup, {})
    assert 'MESHER' not in snSetup['SETUP_INFO']


def test_write_toposet_dict_cfmesh_vs_snappy(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    geomDict = {
        'WALL-ch.stl': {'scale': '1', 'refinement': '1', 'layers': '1', 'expansion': '1.2', 'wallmodel': 'low'},
        'POR-matrix.stl': {'scale': '1', 'refinement': '2', 'layers': '0', 'expansion': '1.2', 'wallmodel': 'low'},
        'FAN-rotor.stl': {'scale': '1', 'refinement': '1', 'layers': '0', 'expansion': '1.2', 'wallmodel': 'low'},
    }
    writeInternal.writeTopoSetDict(None, samples=None, geomDict=geomDict, mesher='snappy')
    snappyText = (tmp_path / 'system' / 'topoSetDict').read_text()
    assert 'name POR-matrix_bnd; type faceZoneSet; action new; source setsToFaceZone; faceSet POR-matrix_bndFaces; cellSet POR-matrix_bndSet; flip true;' in snappyText
    assert 'searchableSurfaceToCell' not in snappyText

    writeInternal.writeTopoSetDict(None, samples=None, geomDict=geomDict, mesher='cfmesh')
    text = (tmp_path / 'system' / 'topoSetDict').read_text()
    assert 'source searchableSurfaceToCell; surfaceType triSurfaceMesh; surfaceName "POR-matrix.stl";' in text
    assert 'name POR-matrix; type cellZoneSet; action new; source setToCellZone; set POR-matrixSet;' in text
    assert 'name FAN-rotor; type faceZoneSet; action new; source searchableSurfaceToFaceZone; surfaceType triSurfaceMesh; surfaceName "FAN-rotor.stl";' in text
    assert 'name POR-matrix_bnd; type faceZoneSet; action new; source setsToFaceZone; faceSet POR-matrix_bndFaces; cellSet POR-matrix_bndSet; flip true;' in text


def test_cfmesh_porous_static_toposet_and_scaled_stl(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    triDir = tmp_path / 'constant' / 'triSurface'
    seg2Dir = tmp_path / 'meshes' / 'seg02' / 'constant' / 'triSurface'

    triWall = [[[0.0, 0.0, 0.0], [100.0, 0.0, 0.0], [0.0, 100.0, 100.0]]]
    triPor1 = [[[10.0, 0.0, 0.0], [30.0, 0.0, 0.0], [10.0, 20.0, 20.0]]]
    triPor2 = [[[50.0, 0.0, 0.0], [70.0, 0.0, 0.0], [50.0, 20.0, 20.0]]]
    _writeSimpleStl(str(triDir / 'WALL-ch.stl'), {'hot': triWall})
    _writeSimpleStl(str(triDir / 'POR-reg.stl'), {'por': triPor1})
    _writeSimpleStl(str(triDir / 'FAN-disk.stl'), {'fan': triPor1})
    _writeSimpleStl(str(seg2Dir / 'WALL-ch.stl'), {'hot': triWall})
    _writeSimpleStl(str(seg2Dir / 'POR-reg.stl'), {'por': triPor2})

    geomDict = {
        'WALL-ch.stl': {'scale': '0.001', 'refinement': '1', 'layers': '2', 'expansion': '1.2', 'wallmodel': 'low'},
        'POR-reg.stl': {'scale': '0.001', 'refinement': '2', 'layers': '0', 'expansion': '1.2', 'wallmodel': 'low'},
        'FAN-disk.stl': {'scale': '0.001', 'refinement': '1', 'layers': '0', 'expansion': '1.2', 'wallmodel': 'low'},
    }
    motionInfo = {'segments': [(0.0, 180.0), (180.0, 360.0)]}

    writeInternal.prepCfMeshSurface(geomDict, _baseSetup(), motionInfo=motionInfo)
    #scaled STLs written in seg01 and seg02 (FAN-disk falls back to seg01 triSurface)
    por1Scaled = geometryIO.readSurfaceTriangles(str(triDir / 'POR-reg_scaled.stl'))
    assert np.allclose(por1Scaled['por'][0][0], [0.01, 0.0, 0.0])
    assert np.allclose(por1Scaled['por'][0][1], [0.03, 0.0, 0.0])
    por2Scaled = geometryIO.readSurfaceTriangles(str(seg2Dir / 'POR-reg_scaled.stl'))
    assert np.allclose(por2Scaled['por'][0][0], [0.05, 0.0, 0.0])
    fan2Scaled = geometryIO.readSurfaceTriangles(str(seg2Dir / 'FAN-disk_scaled.stl'))
    assert np.allclose(fan2Scaled['fan'][0][0], [0.01, 0.0, 0.0])

    #writeMeshDict must not double-scale POR-reg objectRefinements box
    writeInternal.writeMeshDict(TEMPLATE_LOC, geomDict, _baseSetup(), {'WALL-ch': ['hot']}, motionInfo=motionInfo)
    meshDictText = (tmp_path / 'system' / 'meshDict').read_text()
    assert 'centre (0.02 0.01 0.01);' in meshDictText
    assert 'lengthX 0.02;' in meshDictText

    #topoSetDict uses scaled STL names and static runScript runs topoSet (without reorderFaceZones)
    writeInternal.writeTopoSetDict(None, samples=None, geomDict=geomDict, mesher='cfmesh')
    topoText = (tmp_path / 'system' / 'topoSetDict').read_text()
    assert 'surfaceName "POR-reg_scaled.stl";' in topoText
    assert 'surfaceName "FAN-disk_scaled.stl";' in topoText

    writeInternal.makeScriptsInternal(TEMPLATE_LOC, _baseSetup(mesher='cfmesh'), '/opt/caseSetup', motionZones=None)
    runText = (tmp_path / 'runScript').read_text()
    assert 'topoSet > log.topoSet 2>&1' in runText
    assert 'reorderFaceZones.py' not in runText


def test_cfmesh_edge_level_geometry_and_meshdict(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    mshDir = tmp_path / 'msh'
    triDir = tmp_path / 'constant' / 'triSurface'
    triTip = [[[0.0, 0.0, 100.0], [20.0, 0.0, 100.0], [0.0, 20.0, 100.0]]]
    triWall = [[[0.0, 0.0, 0.0], [20.0, 0.0, 0.0], [0.0, 0.0, 100.0]]]
    _writeSimpleStl(str(mshDir / 'WALL-ch.stl'), {'tip': triTip, 'wall': triWall})
    _writeSimpleStl(str(triDir / 'WALL-ch.stl'), {'tip': triTip, 'wall': triWall})

    geomDict = {
        'WALL-ch.stl': {'scale': '0.001', 'refinement': '1', 'layers': '2', 'expansion': '1.2', 'wallmodel': 'low'},
    }
    full = _baseSetup(mesher='cfmesh')
    full['GLOBAL_REFINEMENT']['FEAT_EDGE_ANGLE'] = ['140']
    full['WALL-ch'] = {
        'U_DEFAULT': ['noSlip'],
        'T_DEFAULT': ['adiabatic'],
        'BC_GROUPS': [''],
        'MESH_GROUPS': ['tip_edges'],
        'tip_edges': ['PIDS', 'tip', 'EDGE_LEVEL', '4'],
    }
    pidDict = {'WALL-ch': ['tip', 'wall']}
    wallGroups = writeInternal.getWallGroups(geomDict, full, pidDict)
    meshGroups = writeInternal.getMeshGroups(geomDict, full, pidDict, wallGroups)
    edgeRefs = writeInternal.getEdgeRefs(meshGroups, geomDict, str(mshDir))
    writeInternal.writeEdgeGeometry(edgeRefs, str(triDir), scales={'WALL-ch': 0.001})

    #EDGE-*.stl must be scaled to metres for cfMesh
    edgeTris = geometryIO.readSurfaceTriangles(str(triDir / 'EDGE-WALL-ch-tip_edges.stl'))
    assert np.allclose(edgeTris['tip'][0][0], [0.0, 0.0, 0.1])
    assert np.allclose(edgeTris['tip'][0][1], [0.02, 0.0, 0.1])

    writeInternal.prepCfMeshSurface(geomDict, full)
    writeInternal.writeMeshDict(TEMPLATE_LOC, geomDict, full, pidDict, meshGroups=meshGroups)

    meshDictText = (tmp_path / 'system' / 'meshDict').read_text()
    assert 'edgeMeshRefinement' in meshDictText
    assert 'edgeFile "constant/triSurface/EDGE-WALL-ch-tip_edges.eMesh";' in meshDictText
    assert 'additionalRefinementLevels 4;' in meshDictText

    sfeText = (tmp_path / 'system' / 'surfaceFeatureExtractDict').read_text()
    assert 'EDGE-WALL-ch-tip_edges.stl' in sfeText
    assert 'includedAngle 140;' in sfeText

    writeInternal.makeScriptsInternal(TEMPLATE_LOC, full, '/opt/caseSetup', motionZones=None)
    runText = (tmp_path / 'runScript').read_text()
    assert 'surfaceFeatureExtract > log.surfaceFeatureExtract 2>&1' in runText
    assert runText.index('surfaceFeatureEdges') < runText.index('surfaceFeatureExtract') < runText.index('cartesianMesh')


def _makeCylinderTris(r0, r1, z0, z1, n=24, cx=0.0, cy=0.0):
    th = np.linspace(0.0, 2.0 * np.pi, n, endpoint=False)
    tris = []
    for i in range(n):
        j = (i + 1) % n
        a0 = [cx + r0 * np.cos(th[i]), cy + r0 * np.sin(th[i]), z0]
        b0 = [cx + r0 * np.cos(th[j]), cy + r0 * np.sin(th[j]), z0]
        a1 = [cx + r1 * np.cos(th[i]), cy + r1 * np.sin(th[i]), z1]
        b1 = [cx + r1 * np.cos(th[j]), cy + r1 * np.sin(th[j]), z1]
        tris.append([a0, b0, b1])
        tris.append([a0, b1, a1])
    return tris


def _makeAnnulusTris(r0In, r0Out, r1In, r1Out, z0, z1, n=24, cx=0.0, cy=0.0):
    tris = _makeCylinderTris(r0Out, r1Out, z0, z1, n=n, cx=cx, cy=cy)
    tris += _makeCylinderTris(r0In, r1In, z0, z1, n=n, cx=cx, cy=cy)
    return tris


def _makeSphereTris(radius, center=(0.0, 0.0, 0.0), nPhi=12, nTheta=24):
    cx, cy, cz = center
    tris = []
    phis = np.linspace(0.0, np.pi, nPhi + 1)
    thetas = np.linspace(0.0, 2.0 * np.pi, nTheta, endpoint=False)
    def pt(phi, th):
        return [cx + radius * np.sin(phi) * np.cos(th),
                cy + radius * np.sin(phi) * np.sin(th),
                cz + radius * np.cos(phi)]
    for i in range(nPhi):
        for j in range(nTheta):
            jn = (j + 1) % nTheta
            p00, p01 = pt(phis[i], thetas[j]), pt(phis[i], thetas[jn])
            p10, p11 = pt(phis[i + 1], thetas[j]), pt(phis[i + 1], thetas[jn])
            tris.append([p00, p10, p11])
            tris.append([p00, p11, p01])
    return tris


def _makeBoxTris(x0, x1, y0, y1, z0, z1):
    v = [[x0, y0, z0], [x1, y0, z0], [x1, y1, z0], [x0, y1, z0],
         [x0, y0, z1], [x1, y0, z1], [x1, y1, z1], [x0, y1, z1]]
    faces = [[0, 2, 1], [0, 3, 2], [4, 5, 6], [4, 6, 7],
             [0, 1, 5], [0, 5, 4], [1, 2, 6], [1, 6, 5],
             [2, 3, 7], [2, 7, 6], [3, 0, 4], [3, 4, 7]]
    return [[v[i] for i in f] for f in faces]


def test_cfmesh_ref_shape_autodetect_and_surface_mode(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    triDir = tmp_path / 'constant' / 'triSurface'
    _writeSimpleStl(str(triDir / 'WALL-ch.stl'), {'wall': _makeBoxTris(-1, 1, -1, 1, -1, 1)})
    #scaled mm -> m annulus (hollowCone)
    _writeSimpleStl(str(triDir / 'REF-annulus.stl'),
                    {'ann': _makeAnnulusTris(100.0, 200.0, 120.0, 250.0, 0.0, 500.0)})
    #solid cone
    _writeSimpleStl(str(triDir / 'REF-cone.stl'),
                    {'cone': _makeCylinderTris(0.2, 0.1, 0.0, 0.5)})
    #sphere
    _writeSimpleStl(str(triDir / 'REF-sphere.stl'),
                    {'sph': _makeSphereTris(0.15, center=(0.1, -0.2, 0.3))})
    #box must remain box (not misclassified as cone)
    _writeSimpleStl(str(triDir / 'REF-cube.stl'),
                    {'cube': _makeBoxTris(0.0, 0.2, 0.0, 0.2, 0.0, 0.4)})
    #cylinder forced to box via MODE = box
    _writeSimpleStl(str(triDir / 'REF-forcebox.stl'),
                    {'cyl': _makeCylinderTris(0.1, 0.1, 0.0, 0.3)})
    #arbitrary surface with MODE = surface and scale = 0.001
    _writeSimpleStl(str(triDir / 'REF-sleeve.stl'),
                    {'slv': _makeCylinderTris(100.0, 100.0, 0.0, 300.0)})

    geomDict = {
        'WALL-ch.stl': {'scale': '1', 'refinement': '1', 'layers': '0', 'expansion': '1.2', 'wallmodel': 'low'},
        'REF-annulus.stl': {'scale': '0.001', 'refinement': '2', 'layers': '0', 'expansion': '1.2', 'wallmodel': 'low'},
        'REF-cone.stl': {'scale': '1', 'refinement': '2', 'layers': '0', 'expansion': '1.2', 'wallmodel': 'low'},
        'REF-sphere.stl': {'scale': '1', 'refinement': '2', 'layers': '0', 'expansion': '1.2', 'wallmodel': 'low'},
        'REF-cube.stl': {'scale': '1', 'refinement': '2', 'layers': '0', 'expansion': '1.2', 'wallmodel': 'low'},
        'REF-forcebox.stl': {'scale': '1', 'refinement': '2', 'layers': '0', 'expansion': '1.2', 'wallmodel': 'low'},
        'REF-sleeve.stl': {'scale': '0.001', 'refinement': '3', 'layers': '0', 'expansion': '1.2', 'wallmodel': 'low'},
    }
    full = _baseSetup(mesher='cfmesh')
    full['REF-forcebox'] = {'MOVES_WITH': ['none'], 'MODE': ['box']}
    full['REF-sleeve'] = {'MOVES_WITH': ['none'], 'MODE': ['surface'], 'THICKNESS': ['0.015']}

    writeInternal.writeMeshDict(TEMPLATE_LOC, geomDict, full, {'WALL-ch': ['wall']})
    text = (tmp_path / 'system' / 'meshDict').read_text()

    #hollowCone
    assert 'REF-annulus' in text and 'type hollowCone;' in text
    annBlock = text[text.index('REF-annulus'):text.index('REF-cone')]
    assert float(re.search(r'radius0_Inner ([0-9.e+-]+);', annBlock).group(1)) == pytest.approx(0.1, rel=1e-5)
    assert float(re.search(r'radius0_Outer ([0-9.e+-]+);', annBlock).group(1)) == pytest.approx(0.2, rel=1e-5)
    assert float(re.search(r'radius1_Inner ([0-9.e+-]+);', annBlock).group(1)) == pytest.approx(0.12, rel=1e-5)
    assert float(re.search(r'radius1_Outer ([0-9.e+-]+);', annBlock).group(1)) == pytest.approx(0.25, rel=1e-5)
    #cone
    assert 'REF-cone' in text and 'type cone;' in text
    coneBlock = text[text.index('REF-cone'):text.index('REF-sphere')]
    assert float(re.search(r'radius0 ([0-9.e+-]+);', coneBlock).group(1)) == pytest.approx(0.2, rel=1e-5)
    assert float(re.search(r'radius1 ([0-9.e+-]+);', coneBlock).group(1)) == pytest.approx(0.1, rel=1e-5)
    #sphere
    assert 'REF-sphere' in text and 'type sphere;' in text
    sphBlock = text[text.index('REF-sphere'):text.index('REF-cube')]
    assert float(re.search(r'radius ([0-9.e+-]+);', sphBlock).group(1)) == pytest.approx(0.15, rel=1e-5)
    #box & forced box
    cubeBlock = text[text.index('REF-cube'):text.index('REF-forcebox')]
    assert 'type box;' in cubeBlock
    forceBlock = text[text.index('REF-forcebox'):text.index('surfaceMeshRefinement')]
    assert 'type box;' in forceBlock
    #surfaceMeshRefinement with scaled STL
    assert 'surfaceMeshRefinement' in text
    assert 'surfaceFile "constant/triSurface/REF-sleeve_scaled.stl";' in text
    assert 'refinementThickness 0.015;' in text
    assert (triDir / 'REF-sleeve_scaled.stl').is_file()
