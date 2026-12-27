# Copyright 2026 caseSetup contributors
import os
import sys
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

import setupCore
import internalSetup
import writeInternal
from meshUtilities import remeshRun


def test_defaultMeshIncludesStokesMeshOptInKeys():
    defaults = setupCore.getGlobalDefaults(os.path.join(ROOT, 'setupTemplates', 'internal'))
    mesh = defaults['MESH']
    assert mesh['MESHER'][0] == 'snappy'
    assert 'STOKESMESH_BIN' not in mesh
    assert mesh['SURFACE_CLEAN_MERGE'][0] == '0'
    assert mesh['STOKESMESH_IMPROVE'][0] == 'on'
    assert mesh['STOKESMESH_NON_ORTHO'][0] == '65'
    assert mesh['STOKESMESH_SKEWNESS'][0] == '3.5'
    assert mesh['VOLUME_CHECK_TOL'][0] == '0.02'


def test_getMesherAndConfigAcceptStokesMesh():
    cfgDict = {
        'MESH': {
            'MESHER': ['stokesmesh'],
            'FEATURE_ANGLE': ['30'],
            'ALLOW_DISCONTINUITY': ['1'],
            'CFMESH_PARALLEL': ['on'],
            'CFMESH_THREADS': ['8'],
            'SURFACE_CLEAN_MERGE': ['1e-4'],
            'STOKESMESH_IMPROVE': ['on'],
            'STOKESMESH_NON_ORTHO': ['62'],
            'STOKESMESH_SKEWNESS': ['3.0'],
            'VOLUME_CHECK_TOL': ['0.02'],
        }
    }
    assert internalSetup.getMesher(cfgDict) == 'stokesmesh'
    cfg = writeInternal.getMesherConfig(cfgDict)
    assert cfg['mesher'] == 'stokesmesh'
    assert cfg['threads'] == 8
    assert cfg['surfaceCleanMerge'] == pytest.approx(1e-4)
    assert cfg['stokesmeshImprove'] is True
    assert cfg['stokesmeshNonOrtho'] == pytest.approx(62.0)
    assert cfg['stokesmeshSkewness'] == pytest.approx(3.0)
    assert cfg['volumeCheckTol'] == pytest.approx(0.02)


def test_stokesMeshCommandsPipeline():
    steps = remeshRun.cfMeshCommands(
        '/tmp/seg',
        featureAngle=30,
        parallel=True,  # StokesMesh must force single-process threaded mode
        threads=8,
        mesher='stokesmesh',
        stokesmeshBin='/opt/stokes/bin',
        surfaceCleanMerge=1e-4,
        stokesmeshImprove=True,
        stokesmeshNonOrtho=65,
        stokesmeshSkewness=3.5,
        volumeCheckTol=0.02,
    )
    names = [s['name'] for s in steps]
    assert names[0] == 'surfaceClean'
    assert steps[0]['cmd'][0] == '/opt/stokes/bin/stokesmesh'
    assert 'surfaceFeatureEdges' in names
    assert 'cartesianMesh' in names
    cm = next(s for s in steps if s['name'] == 'cartesianMesh')
    assert cm['cmd'] == ['/opt/stokes/bin/cartesianMesh']
    assert cm['env']['OMP_NUM_THREADS'] == '8'
    assert 'reconstructParMesh' not in names
    assert 'stokesmeshImprove' in names
    assert 'improveMeshQuality' not in names
    assert 'volumeCheck' in names


def test_cfMeshCommandsUnchangedByDefault():
    steps = remeshRun.cfMeshCommands('/tmp/seg', featureAngle=30, parallel=True, mpiRun='mpirun -np 4', threads=8)
    names = [s['name'] for s in steps]
    assert 'surfaceClean' not in names
    assert 'stokesmeshImprove' not in names
    assert 'volumeCheck' not in names
    assert 'reconstructParMesh' in names
    assert 'improveMeshQuality' in names


def test_filterMeshSectionHidesUnusedKeys():
    full = {
        'MESHER': ['snappy'], 'FEATURE_ANGLE': ['30'], 'ALLOW_DISCONTINUITY': ['1'],
        'CFMESH_PARALLEL': ['on'], 'CFMESH_THREADS': ['16'],
        'SURFACE_CLEAN_MERGE': ['0'], 'STOKESMESH_IMPROVE': ['on'],
        'STOKESMESH_NON_ORTHO': ['65'], 'STOKESMESH_SKEWNESS': ['3.5'],
        'VOLUME_CHECK_TOL': ['0.02'],
    }
    dSnappy = {'MESH': dict(full)}
    internalSetup.filterMeshSectionForWrite(dSnappy)
    assert list(dSnappy['MESH'].keys()) == ['MESHER']

    dCf = {'MESH': dict(full, MESHER=['cfmesh'])}
    internalSetup.filterMeshSectionForWrite(dCf)
    assert set(dCf['MESH'].keys()) == {'MESHER', 'FEATURE_ANGLE', 'ALLOW_DISCONTINUITY', 'CFMESH_PARALLEL', 'CFMESH_THREADS'}

    dSt = {'MESH': dict(full, MESHER=['stokesmesh'])}
    internalSetup.filterMeshSectionForWrite(dSt)
    assert 'CFMESH_PARALLEL' not in dSt['MESH']
    assert 'SURFACE_CLEAN_MERGE' in dSt['MESH']
    assert 'VOLUME_CHECK_TOL' in dSt['MESH']
