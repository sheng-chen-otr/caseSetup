# Copyright 2026 caseSetup contributors
import os
import sys
import tempfile
import shutil

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

import writeStokesMesh
import writeScripts


def _sample_setup(templateType='stokesmesh', simSym='half', layerType='absolute'):
    return {
        'TITLES': {'JOBCODE': ['TS']},
        'GLOBAL_SIM_CONTROL': {
            'SIM_SYM': [simSym],
            'SIM_TYPE': ['steady'],
            'SIM_INIT': ['potential'],
            'TURB_MODEL': ['kosst'],
        },
        'BC_SETUP': {
            'INLET_MAG': ['15'],
            'YAW': ['0'],
            'FRT_WH_CTR': ['0', '0', '0'],
            'REFCOR': ['0.72', '0', '0'],
            'DOMAIN_OFFSET': ['0.5'],
            'DOMAIN_SIZE': ['40', '20', '12'],
            'BASE_CELL_SIZE': ['0.8'],
            'DOMAIN_PITCH': ['0'],
            'DOMAIN_ROLL': ['0'],
        },
        'GLOBAL_REFINEMENT': {
            'TEMPLATE_TYPE': [templateType],
            'DEFAULT_WAKE_REF': ['false'],
            'LAYER_TYPE': [layerType],
            'FIRST_LAYER_HEIGHT': ['4.726e-5'],
        },
    }


def _sample_geom():
    return {
        'motorBike.obj.gz': {
            'scale': '1',
            'refinement': '5',
            'layers': '20',
            'expansion': '1.2',
            'wallmodel': 'low',
        },
        'REF-wake.obj': {
            'scale': '1',
            'refinement': '3',
            'layers': '0',
            'expansion': '1',
            'wallmodel': 'high',
        },
    }


def test_isStokesMesh():
    assert writeStokesMesh.isStokesMesh(_sample_setup('stokesmesh')) is True
    assert writeStokesMesh.isStokesMesh(_sample_setup('StokesMesh')) is True
    assert writeStokesMesh.isStokesMesh(_sample_setup('snappyTemplate1')) is False


def test_getStokesMeshConfigDefaults():
    cfg = writeStokesMesh.getStokesMeshConfig(_sample_setup())
    assert cfg['surfaceCleanMerge'] == 1e-4
    assert cfg['improve'] is True
    assert cfg['join'] is False
    assert cfg['nonOrtho'] == 65.0
    assert cfg['skewness'] == 3.5
    assert cfg['passes'] == 5
    assert cfg['threads'] == 16


def test_computeDomainBoundsHalfVsFull():
    half = writeStokesMesh.computeDomainBounds(_sample_setup(simSym='half'))
    assert half[:6] == (-20.0, -10.0, 0.0, 20.0, 0.0, 12.0)
    assert half[6] == 'half'

    full = writeStokesMesh.computeDomainBounds(_sample_setup(simSym='full'))
    assert full[:6] == (-20.0, -10.0, 0.0, 20.0, 10.0, 12.0)
    assert full[6] == 'full'


def test_writeStokesMeshDictAbsoluteAndRelative():
    tpl = os.path.join(ROOT, 'setupTemplates', 'default')
    tmp = tempfile.mkdtemp()
    try:
        out_abs = os.path.join(tmp, 'meshDict_abs')
        writeStokesMesh.writeStokesMeshDict(_sample_geom(), _sample_setup(layerType='absolute'), tpl, out_abs)
        with open(out_abs) as f:
            txt = f.read()
        assert 'surfaceFile "constant/triSurface/combined_clean.stl";' in txt
        assert 'cellSize 0.025;' in txt
        assert 'nLayers 20;' in txt
        assert 'thicknessRatio 1.2;' in txt
        assert 'maxFirstLayerThickness 4.726e-05;' in txt
        assert 'REF-wake' not in txt
        assert '"y-max" { type symmetryPlane; newName y-max; }' in txt

        out_rel = os.path.join(tmp, 'meshDict_rel')
        writeStokesMesh.writeStokesMeshDict(_sample_geom(), _sample_setup(layerType='relative'), tpl, out_rel)
        with open(out_rel) as f:
            txt_rel = f.read()
        assert 'maxFirstLayerThickness' not in txt_rel
    finally:
        shutil.rmtree(tmp)


def test_buildCombinedAeroStl():
    tmp = tempfile.mkdtemp()
    try:
        triDir = os.path.join(tmp, 'triSurface')
        os.makedirs(triDir, exist_ok=True)
        with open(os.path.join(triDir, 'body.obj'), 'w') as f:
            f.write('v 0 0 1\nv 1 0 1\nv 0 1 1\nf 1 2 3\n')
        geom = {
            'body.obj': {'scale': '2', 'refinement': '5', 'layers': '5', 'expansion': '1.2', 'wallmodel': 'low'},
            'REF-box.obj': {'scale': '1', 'refinement': '3', 'layers': '0', 'expansion': '1', 'wallmodel': 'high'},
        }
        outStl = os.path.join(triDir, 'combined.stl')
        included = writeStokesMesh.buildCombinedAeroStl(geom, _sample_setup(), triDir, outStl)
        assert included == ['body']
        with open(outStl) as f:
            stl = f.read()
        for patch in ('x-min', 'x-max', 'y-min', 'y-max', 'z-min', 'z-max', 'body'):
            assert 'solid %s\n' % patch in stl
        assert 'solid REF-box' not in stl
    finally:
        shutil.rmtree(tmp)


def test_makeScriptsWritesStokesMeshScript():
    tpl = os.path.join(ROOT, 'setupTemplates', 'default')
    tmp = tempfile.mkdtemp()
    orig = os.getcwd()
    try:
        os.chdir(tmp)
        writeScripts.makeScripts(tpl, _sample_setup())
        with open('meshingScript') as f:
            ms = f.read()
        assert 'surface-clean' in ms
        assert 'cartesianMesh' in ms
        assert 'stokesmesh" improve' in ms
        assert 'layers-seen' in ms
        assert 'decomposePar' in ms
        assert 'snappyHexMesh' not in ms
    finally:
        os.chdir(orig)
        shutil.rmtree(tmp)


def test_clip_tris_y_le():
    import numpy as np
    tris = np.array([
        # fully inside (y <= 0)
        [[0.0, -2.0, 0.0], [1.0, -1.0, 0.0], [0.0, -1.0, 1.0]],
        # fully outside (y > 0)
        [[0.0,  1.0, 0.0], [1.0,  2.0, 0.0], [0.0,  1.5, 1.0]],
        # 1 in, 2 out -> 1 tri
        [[0.0, -1.0, 0.0], [1.0,  1.0, 0.0], [0.0,  1.0, 1.0]],
        # 2 in, 1 out -> 2 tris
        [[0.0, -1.0, 0.0], [1.0, -1.0, 0.0], [0.0,  1.0, 1.0]],
    ], dtype=np.float64)
    clipped = writeStokesMesh._clip_tris_y_le(tris, 0.0)
    assert clipped.shape == (4, 3, 3)
    assert np.all(clipped[:, :, 1] <= 1e-12)
