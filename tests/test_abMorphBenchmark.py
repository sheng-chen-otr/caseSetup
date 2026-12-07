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

#unit tests for meshUtilities/abMorphBenchmark.py pure helpers

import os
import sys
import configparser

REPO_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if os.path.join(REPO_DIR, 'meshUtilities') not in sys.path:
    sys.path.insert(0, os.path.join(REPO_DIR, 'meshUtilities'))

import abMorphBenchmark


def test_cloneBenchmarkCase(tmp_path):
    #stage 02_reference/MSH, clone case into CASES/, create symlink, and patch internalSetup
    srcRoot = tmp_path / 'repo'
    srcMsh = srcRoot / '02_reference' / 'MSH'
    srcMsh.mkdir(parents=True)
    (srcMsh / 'WALL-engine.stl').write_text('solid wall\nendsolid wall\n')

    baseCase = srcRoot / 'CASES' / 'motionDemo'
    baseCase.mkdir(parents=True)
    (baseCase / 'internalSetup').write_text(
        '[DEFAULTS]\n'
        'DEFAULT_MODULES = defaultGlobalSimControl defaultGlobalMaterial\n\n'
        '[GLOBAL_COMPUTE_SETUP]\n'
        'LOCAL_PROCS = 2\n'
    )

    workDir = tmp_path / 'work'
    caseDir = abMorphBenchmark.cloneBenchmarkCase(
        str(baseCase), str(workDir), 'case_cfmesh', 'cfmesh', 4)

    assert os.path.isdir(caseDir)
    assert caseDir == str(workDir / 'CASES' / 'case_cfmesh')
    assert os.path.islink(str(workDir / 'case_cfmesh'))
    assert os.readlink(str(workDir / 'case_cfmesh')) == os.path.join('CASES', 'case_cfmesh')
    assert os.path.isdir(str(workDir / '02_reference' / 'MSH'))

    cfg = configparser.ConfigParser()
    cfg.optionxform = str
    cfg.read(os.path.join(caseDir, 'internalSetup'))
    mods = cfg.get('DEFAULTS', 'DEFAULT_MODULES').split()
    assert 'defaultClusterEnvironment' in mods
    assert cfg.get('MESH', 'MESHER') == 'cfmesh'
    assert cfg.get('MESH', 'FEATURE_ANGLE') == '30'
    assert cfg.get('MESH', 'ALLOW_DISCONTINUITY') == '1'
    assert cfg.get('MESH', 'CFMESH_PARALLEL') == 'on'
    assert cfg.get('MESH', 'CFMESH_THREADS') == '16'
    assert cfg.get('GLOBAL_COMPUTE_SETUP', 'LOCAL_PROCS') == '4'

    caseSerial = abMorphBenchmark.cloneBenchmarkCase(
        str(baseCase), str(workDir), 'case_snappy', 'snappy', 1)
    cfg2 = configparser.ConfigParser()
    cfg2.optionxform = str
    cfg2.read(os.path.join(caseSerial, 'internalSetup'))
    assert cfg2.get('MESH', 'MESHER') == 'snappy'
    assert cfg2.get('MESH', 'CFMESH_PARALLEL') == 'off'


def test_patchDynamicMeshForSpeed(tmp_path):
    #force crank -> load speed; in dynamicMeshDict
    src = tmp_path / 'dynamicMeshDict.seg01'
    dst = tmp_path / 'out' / 'dynamicMeshDict'
    src.write_text(
        'motionSolverLibs (fvMotionSolvers stirlingMotion);\n'
        'crankDisplacementInterpolationCoeffs\n'
        '{\n'
        '    crank\n'
        '    {\n'
        '        freq 10;\n'
        '        load torque;\n'
        '    }\n'
        '}\n'
    )
    abMorphBenchmark.patchDynamicMeshForSpeed(str(src), str(dst))
    out = dst.read_text()
    assert 'load speed;' in out
    assert 'load torque;' not in out


def test_writeBenchmarkControlDict(tmp_path):
    #set moveDynamicMesh, startTime 0, deltaT, endTime, writeInterval 1e6, strip functionObjects
    src = tmp_path / 'controlDict.orig'
    dst = tmp_path / 'controlDict.bench'
    src.write_text(
        'application     rhoPimpleFoam;\n'
        'startFrom       latestTime;\n'
        'startTime       0.01;\n'
        'endTime         0.1;\n'
        'deltaT          1e-5;\n'
        'writeControl    adjustableRunTime;\n'
        'writeInterval   0.005;\n'
        'adjustTimeStep  yes;\n'
        '#include "internalFunctionObjects"\n'
    )
    abMorphBenchmark.writeBenchmarkControlDict(str(src), str(dst), freq=10.0, spanDeg=90.0, stepDeg=2.0)
    out = dst.read_text()
    assert 'application     moveDynamicMesh;' in out
    assert 'startFrom       startTime;' in out
    assert 'startTime       0;' in out
    assert 'writeControl    runTime;' in out
    assert 'writeInterval   1e6;' in out
    assert 'adjustTimeStep  no;' in out
    assert '#include "internalFunctionObjects"' not in out

    #deltaT = 2 / (360 * 10) = 0.000555555556, endTime = 90 / 3600 + deltaT = 0.0255555556
    assert '0.000555555556' in out
    assert '0.025555556' in out or '0.0255555556' in out


def test_parseCheckMeshLog():
    #extract cells, hexahedra, hexFraction, maxSkewness, maxNonOrtho, failedChecks
    sample = (
        'Mesh stats\n'
        '    points:           12000\n'
        '    cells:            10000\n'
        '    hexahedra:        7500\n'
        'Checking geometry...\n'
        '    Mesh non-orthogonality Max: 54.321 average: 12.1\n'
        '    Max skewness = 2.345 OK.\n'
        '    Number of negative volume cells: 0\n'
        'Mesh OK.\n'
    )
    res = abMorphBenchmark.parseCheckMeshLog(sample)
    assert res['cells'] == 10000
    assert res['hexahedra'] == 7500
    assert abs(res['hexFraction'] - 0.75) < 1e-9
    assert abs(res['maxSkewness'] - 2.345) < 1e-9
    assert abs(res['maxNonOrtho'] - 54.321) < 1e-9
    assert res['failedChecks'] == 0

    badSample = (
        '    cells:            5000\n'
        '    hexahedra:        2500\n'
        '    Mesh non-orthogonality Max: 78.5 average: 20.0\n'
        '    Max skewness = 5.12 OK.\n'
        '    Zero or negative cell volume, min = -1e-12\n'
        'Failed 2 mesh checks.\n'
    )
    badRes = abMorphBenchmark.parseCheckMeshLog(badSample)
    assert badRes['failedChecks'] == 2


def test_parseMoveDynamicMeshLog():
    #extract peak skewness, non-orthogonality, failures, steps, and wallTime across timesteps
    sample = (
        'Time = 0.001\n'
        '    Mesh non-orthogonality Max: 50.1 average: 10.0\n'
        '    Max skewness = 2.1 OK.\n'
        'ExecutionTime = 1.25 s  ClockTime = 2 s\n'
        'Time = 0.002\n'
        '    Mesh non-orthogonality Max: 68.4 average: 12.0\n'
        '    Max skewness = 3.9 OK.\n'
        '    Number of negative volume cells: 2\n'
        'Failed 1 mesh checks.\n'
        'ExecutionTime = 2.75 s  ClockTime = 3 s\n'
    )
    res = abMorphBenchmark.parseMoveDynamicMeshLog(sample)
    assert abs(res['maxSkewness'] - 3.9) < 1e-9
    assert abs(res['maxNonOrtho'] - 68.4) < 1e-9
    assert res['failedChecks'] == 1
    assert res['negativeVolumes'] == 2
    assert res['nSteps'] == 2
    assert abs(res['wallTime'] - 2.75) < 1e-9


def test_formatAbReportAndFlags():
    #emit Markdown table with Overall row and quality warning flags
    snappy = [
        {'seg': 'seg01', 'cells': 10000, 'meshTime_s': 12.5, 'initSkew': 2.1,
         'morphMaxSkew': 4.8, 'initNonOrtho': 55.0, 'morphMaxNonOrtho': 65.0, 'failed': 0},
        {'seg': 'seg02', 'cells': 11000, 'meshTime_s': 10.0, 'initSkew': 2.0,
         'morphMaxSkew': 3.2, 'initNonOrtho': 50.0, 'morphMaxNonOrtho': 74.0, 'failed': 1},
    ]
    cfmesh = [
        {'seg': 'seg01', 'cells': 9500, 'meshTime_s': 5.0, 'initSkew': 1.8,
         'morphMaxSkew': 2.9, 'initNonOrtho': 45.0, 'morphMaxNonOrtho': 58.0, 'failed': 0},
        {'seg': 'seg02', 'cells': 9800, 'meshTime_s': 4.5, 'initSkew': 1.7,
         'morphMaxSkew': 2.8, 'initNonOrtho': 44.0, 'morphMaxNonOrtho': 56.0, 'failed': 0},
    ]
    md = abMorphBenchmark.formatAbReport(snappy, cfmesh)
    assert '| Seg | Cells (S / C) | MeshTime_s (S / C) |' in md
    assert '| seg01 | 10000 / 9500 |' in md
    assert '| seg02 | 11000 / 9800 |' in md
    assert '| Overall | 11000 / 9800 | 22.50 / 9.50 |' in md
    assert '[FLAG]' in md
    assert 'MorphMaxSkew=4.800 > 4.5' in md
    assert 'MorphMaxNonOrtho=74.00 > 72.0' in md
    assert 'Failed=1 > 0' in md
