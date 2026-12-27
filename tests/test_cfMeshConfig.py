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
import shutil
import pytest

import setupCore
import internalSetup


REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), os.pardir))
TEMPLATE_LOC = os.path.join(REPO_ROOT, 'setupTemplates', 'internal')
WALL_ENGINE_STL = os.path.join(REPO_ROOT, 'internalDemoCase', '02_reference', 'MSH', 'WALL-engine.stl')

MINIMAL_INTERNAL_SETUP = """[DEFAULTS]
DEFAULT_MODULES = defaultGlobalSimControl defaultGlobalMaterial defaultGlobalDecomposition defaultClusterEnvironment defaultMeshMotion
ADDON_MODULES = 

[TITLES]
CASENAME = cfMeshTest
CASEDESCRP = minimal snappy regression test
JOBCODE = CMT

[GEOMETRY]
GEOM = WALL-engine.stl,1,1,2,1.2,low

[GLOBAL_CONTROL]
STARTFROM = latestTime
FREQ = 10
N_CYCLES = 1
MAX_CO = 1
MAX_DT = 1e-4
INIT_DT = 1e-6
WRITE_PER_CYCLE = 20
PURGE_WRITE = auto
END_TIME = 
WRITE_INTERVAL = 
N_ITER = 2000
WRITE_ITER = 500
INIT_STEADY_ITER = 0

[GLOBAL_REFINEMENT]
BASE_CELL = 0.004
LOC_IN_MESH = 0.0031 0.0271 0.0605
RESOLVE_FEAT_ANGLE = 30
FEAT_EDGE_ANGLE = 140
FEATURE_LEVEL = surface
FEATURE_SNAP = explicit
N_CELLS_BETWEEN_LEVELS = 2
FINAL_LAYER_THICKNESS = 0.4
MIN_LAYER_THICKNESS = 0.1
ZERO_LAYERS = slip
GAP_REFINEMENT = snappy
GAP_LEVEL = 4 1 3
GAP_MODE = inside

[WALL-engine]
U_DEFAULT = noSlip
T_DEFAULT = adiabatic
BC_GROUPS = hotEnd coldEnd
MESH_GROUPS = 
ANCHOR_PIDS = hot cold
GAP_PIDS = side
GAP_LEVEL = 
GAP_MODE = 
hotEnd = PIDS hot T fixed 600
coldEnd = PIDS cold T fixed 300
"""

EXPLICIT_MESH_SECTION = """
[MESH]
MESHER = snappy
FEATURE_ANGLE = 30
ALLOW_DISCONTINUITY = 1
CFMESH_PARALLEL = on
CFMESH_THREADS = 16
STOKESMESH_BIN = auto
SURFACE_CLEAN_MERGE = 0
STOKESMESH_IMPROVE = on
STOKESMESH_NON_ORTHO = 65
STOKESMESH_SKEWNESS = 3.5
VOLUME_CHECK_TOL = 0.02
"""


def test_global_defaults_loads_mesh():
    defaultDict = setupCore.getGlobalDefaults(TEMPLATE_LOC)
    assert 'MESH' in defaultDict
    assert defaultDict['MESH']['MESHER'] == ['snappy']
    assert defaultDict['MESH']['FEATURE_ANGLE'] == ['30']
    assert defaultDict['MESH']['ALLOW_DISCONTINUITY'] == ['1']
    assert defaultDict['MESH']['CFMESH_PARALLEL'] == ['on']
    assert defaultDict['MESH']['CFMESH_THREADS'] == ['16']


def test_case_setup_loads_mesh_overrides(tmp_path):
    caseDir = tmp_path / 'case'
    caseDir.mkdir()
    setupText = MINIMAL_INTERNAL_SETUP + """
[MESH]
MESHER = cfmesh
FEATURE_ANGLE = 45
ALLOW_DISCONTINUITY = 0
"""
    (caseDir / 'internalSetup').write_text(setupText)
    defaultDict = setupCore.getGlobalDefaults(TEMPLATE_LOC)
    _, _, fullCaseSetupDict, _ = setupCore.getCaseSetup(
        defaultDict, str(caseDir), internalSetup.addonKeyWords, 'internalSetup')
    assert fullCaseSetupDict['MESH']['MESHER'] == ['cfmesh']
    assert fullCaseSetupDict['MESH']['FEATURE_ANGLE'] == ['45']
    assert fullCaseSetupDict['MESH']['ALLOW_DISCONTINUITY'] == ['0']
    assert fullCaseSetupDict['MESH']['CFMESH_PARALLEL'] == ['on']
    assert fullCaseSetupDict['MESH']['CFMESH_THREADS'] == ['16']


def test_get_mesher_validation():
    assert internalSetup.getMesher({'MESH': {'MESHER': ['snappy']}}) == 'snappy'
    assert internalSetup.getMesher({'MESH': {'MESHER': ['CFMESH']}}) == 'cfmesh'
    assert internalSetup.getMesher({}) == 'snappy'

    for badCfg in (
        {'MESH': {'MESHER': ['invalid']}},
        {'MESH': {'MESHER': ['snappy'], 'FEATURE_ANGLE': ['0']}},
        {'MESH': {'MESHER': ['snappy'], 'FEATURE_ANGLE': ['181']}},
        {'MESH': {'MESHER': ['snappy'], 'FEATURE_ANGLE': ['abc']}},
        {'MESH': {'MESHER': ['snappy'], 'ALLOW_DISCONTINUITY': ['2']}},
        {'MESH': {'MESHER': ['snappy'], 'ALLOW_DISCONTINUITY': ['yes']}},
    ):
        with pytest.raises(SystemExit):
            internalSetup.getMesher(badCfg)


def _setupTempCase(rootDir, setupContent):
    #build <job>/02_reference/MSH and <job>/CASES/testCase
    mshDir = rootDir / '02_reference' / 'MSH'
    caseDir = rootDir / 'CASES' / 'testCase'
    mshDir.mkdir(parents=True)
    caseDir.mkdir(parents=True)
    shutil.copyfile(WALL_ENGINE_STL, str(mshDir / 'WALL-engine.stl'))
    (caseDir / 'internalSetup').write_text(setupContent)
    return caseDir


def _collectCaseFiles(caseDir):
    files = {}
    for sub in ('constant', 'system'):
        subDir = os.path.join(caseDir, sub)
        for root, _, names in os.walk(subDir):
            for name in names:
                fullPath = os.path.join(root, name)
                relPath = os.path.relpath(fullPath, caseDir)
                with open(fullPath, 'rb') as f:
                    files[relPath] = f.read()
    for script in ('runScript', 'postScript', 'submitScript'):
        fullPath = os.path.join(caseDir, script)
        with open(fullPath, 'rb') as f:
            files[script] = f.read()
    return files


def test_snappy_byte_identical_regression(tmp_path, monkeypatch):
    legacyCase = _setupTempCase(tmp_path / 'legacy', MINIMAL_INTERNAL_SETUP)
    explicitCase = _setupTempCase(tmp_path / 'explicit', MINIMAL_INTERNAL_SETUP + EXPLICIT_MESH_SECTION)

    monkeypatch.chdir(legacyCase)
    with pytest.raises(SystemExit, match='updated with default values'):
        internalSetup.main([])
    updatedText = (legacyCase / 'internalSetup').read_text()
    assert '[MESH]' in updatedText
    assert 'MESHER = snappy' in updatedText
    internalSetup.main([])

    monkeypatch.chdir(explicitCase)
    internalSetup.main([])

    legacyFiles = _collectCaseFiles(str(legacyCase))
    explicitFiles = _collectCaseFiles(str(explicitCase))

    assert set(legacyFiles.keys()) == set(explicitFiles.keys())
    assert 'system/blockMeshDict' in legacyFiles
    assert 'system/snappyHexMeshDict' in legacyFiles
    assert 'system/meshDict' not in legacyFiles

    for relPath in sorted(legacyFiles):
        assert legacyFiles[relPath] == explicitFiles[relPath], 'Mismatch in %s' % (relPath,)
