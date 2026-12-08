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
import sys

repoRoot = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(repoRoot, 'meshUtilities'))

import remeshRun


def writeFile(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w') as f:
        f.write(text)


def testReadMesherSettingsFullDict(tmp_path):
    writeFile(str(tmp_path / 'fullCaseSetupDict'),
              '[MESH]\nMESHER = cfmesh\nFEATURE_ANGLE = 45\nCFMESH_PARALLEL = off\nCFMESH_THREADS = 8\n')
    writeFile(str(tmp_path / 'internalSetup'),
              '[MESH]\nMESHER = snappy\n')
    got = remeshRun.readMesherSettings(str(tmp_path))
    assert got == {'mesher': 'cfmesh', 'featureAngle': '45', 'parallel': False, 'threads': '8'}


def testReadMesherSettingsFallbackInternalSetup(tmp_path):
    writeFile(str(tmp_path / 'internalSetup'),
              '[MESH]\nMESHER = cfmesh\nFEATURE_ANGLE = 25\nCFMESH_PARALLEL = on\nCFMESH_THREADS = 12\n')
    got = remeshRun.readMesherSettings(str(tmp_path))
    assert got == {'mesher': 'cfmesh', 'featureAngle': '25', 'parallel': True, 'threads': '12'}


def testReadMesherSettingsMissingSection(tmp_path):
    writeFile(str(tmp_path / 'internalSetup'), '[GENERAL]\nEND_TIME = 1.0\n')
    got = remeshRun.readMesherSettings(str(tmp_path))
    assert got == {'mesher': 'snappy', 'featureAngle': '30', 'parallel': True, 'threads': '16'}


def testCfMeshCommandsParallel():
    plan = remeshRun.cfMeshCommands(
        '/tmp/seg02',
        featureAngle=30,
        parallel=True,
        mpiRun='mpirun -np 4',
        threads=16,
        motionZones=('pistonFaces', 'valveFaces'),
        execDir='/opt/caseSetup',
        hasTopoSet=True,
        decompose=True,
    )
    names = [s['name'] for s in plan]
    assert names == [
        'surfaceFeatureEdges',
        'cartesianMesh',
        'reconstructParMesh',
        'cleanupProcessors',
        'improveMeshQuality',
        'stripEmptyPatches',
        'checkMesh',
        'topoSet',
        'reorderFaceZones',
        'renumberMesh',
        'decomposePar',
    ]
    assert plan[0]['cmd'] == [
        'surfaceFeatureEdges', '-angle', '30',
        'constant/triSurface/combined.stl', 'constant/triSurface/combined.fms',
    ]
    assert plan[1]['cmd'] == ['mpirun', '-np', '4', 'cartesianMesh', '-parallel']
    assert plan[1]['env'] == {'OMP_NUM_THREADS': '1'}
    assert plan[2]['cmd'] == ['reconstructParMesh', '-constant', '-mergeTol', '1e-6']
    assert plan[3]['cleanup'] == 'processor*'
    assert plan[4]['cmd'] == [
        'improveMeshQuality', '-nLoops', '10', '-nIterations', '30',
        '-nSurfaceIterations', '5', '-qualityThreshold', '0.1',
    ]
    assert plan[4]['env'] == {'OMP_NUM_THREADS': '16'}
    assert plan[5]['stripEmptyPatches'] is True
    assert plan[8]['cmd'] == [
        'python3', '/opt/caseSetup/meshUtilities/reorderFaceZones.py', 'pistonFaces', 'valveFaces',
    ]
    assert plan[9]['cmd'] == ['renumberMesh', '-overwrite']
    assert plan[10]['cmd'] == ['decomposePar', '-force', '-constant']


def testCfMeshCommandsSerial():
    plan = remeshRun.cfMeshCommands(
        '/tmp/seg02',
        featureAngle=20,
        parallel=False,
        threads=12,
        motionZones=(),
        hasTopoSet=False,
        decompose=False,
    )
    names = [s['name'] for s in plan]
    assert names == [
        'surfaceFeatureEdges', 'cartesianMesh', 'improveMeshQuality',
        'stripEmptyPatches', 'checkMesh', 'renumberMesh',
    ]
    assert plan[1]['cmd'] == ['cartesianMesh']
    assert plan[1]['env'] == {'OMP_NUM_THREADS': '12'}
    assert plan[2]['env'] == {'OMP_NUM_THREADS': '12'}


def testBuildCfMeshSegmentDryRunPreservesMeshDict(tmp_path):
    caseDir = str(tmp_path)
    writeFile(str(tmp_path / 'internalSetup'), '[MESH]\nMESHER = cfmesh\nFEATURE_ANGLE = 35\n')
    writeFile(str(tmp_path / 'system' / 'controlDict'), 'endTime 10;\n')
    writeFile(str(tmp_path / 'system' / 'meshDict'), '/* root meshDict */\n')
    writeFile(str(tmp_path / 'system' / 'topoSetDict'), 'actions ();\n')
    segMeshDict = '// seg02 custom meshDict\nmaxCellSize 0.002;\n'
    writeFile(str(tmp_path / 'meshes' / 'seg02' / 'system' / 'meshDict'), segMeshDict)

    plan = remeshRun.buildCfMeshSegment('seg02', caseDir=caseDir, dryRun=True)
    assert [s['name'] for s in plan] == [
        'surfaceFeatureEdges', 'cartesianMesh', 'reconstructParMesh', 'cleanupProcessors',
        'improveMeshQuality', 'stripEmptyPatches', 'checkMesh', 'topoSet', 'renumberMesh', 'decomposePar',
    ]
    assert (tmp_path / 'meshes' / 'seg02' / 'system' / 'meshDict').read_text() == segMeshDict
    assert (tmp_path / 'meshes' / 'seg02' / 'system' / 'controlDict').read_text() == 'endTime 10;\n'


def testBuildCfMeshSegmentDryRunCopiesTopMeshDict(tmp_path):
    caseDir = str(tmp_path)
    writeFile(str(tmp_path / 'internalSetup'), '[MESH]\nMESHER = cfmesh\n')
    writeFile(str(tmp_path / 'system' / 'controlDict'), 'endTime 10;\n')
    segMeshDict = '// seg03 top-level meshDict\nmaxCellSize 0.003;\n'
    writeFile(str(tmp_path / 'meshes' / 'seg03' / 'meshDict'), segMeshDict)

    remeshRun.buildCfMeshSegment('seg03', caseDir=caseDir, dryRun=True)
    assert (tmp_path / 'meshes' / 'seg03' / 'system' / 'meshDict').read_text() == segMeshDict


def testEnsureSegmentMeshDispatchAndNoOp(tmp_path):
    caseDir = str(tmp_path)
    #no-op when mesher is snappy
    writeFile(str(tmp_path / 'internalSetup'), '[MESH]\nMESHER = snappy\n')
    assert remeshRun.ensureSegmentMesh('seg02', caseDir=caseDir, dryRun=True) is None

    #dispatches when mesher is cfmesh and processor0/constant/polyMesh is missing
    writeFile(str(tmp_path / 'internalSetup'), '[MESH]\nMESHER = cfmesh\n')
    writeFile(str(tmp_path / 'meshes' / 'seg02' / 'system' / 'meshDict'), 'maxCellSize 0.002;\n')
    plan = remeshRun.ensureSegmentMesh('seg02', caseDir=caseDir, dryRun=True)
    assert plan is not None
    assert plan[0]['name'] == 'surfaceFeatureEdges'

    #no-op when processor0/constant/polyMesh already exists
    os.makedirs(str(tmp_path / 'meshes' / 'seg02' / 'processor0' / 'constant' / 'polyMesh'))
    assert remeshRun.ensureSegmentMesh('seg02', caseDir=caseDir, dryRun=True) is None


def testRemeshRunNextPrepareGraftOnCfMeshSegment(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    writeFile(str(tmp_path / 'system' / 'remeshSegments'), 'seg01 0 180\nseg02 180 360\n')
    writeFile(str(tmp_path / 'system' / 'controlDict'), 'endTime 0.02;\ndeltaT 1e-5;\nadjustTimeStep no;\n')
    writeFile(str(tmp_path / 'system' / 'pointDisplacement'), 'internalField uniform (0 0 0);\n')
    writeFile(str(tmp_path / 'constant' / 'dynamicMeshDict.seg01'), 'seg01;\n')
    writeFile(str(tmp_path / 'constant' / 'dynamicMeshDict.seg02'), 'seg02;\n')

    #processor0 at time 0.01 with crank angle 180 -> should request map seg02 0.01
    writeFile(str(tmp_path / 'processor0' / '0.01' / 'uniform' / 'crankState'), 'theta 180;\n')
    writeFile(str(tmp_path / 'processor0' / '0.01' / 'p'), '101325;\n')
    assert remeshRun.nextStep() == 'map seg02 0.01'

    #prepare sets meshes/seg02/system/controlDict startTime 0.01
    writeFile(str(tmp_path / 'meshes' / 'seg02' / 'system' / 'controlDict'),
              'startFrom latestTime;\nstartTime 0;\n')
    remeshRun.prepare('seg02', '0.01')
    ctrl = (tmp_path / 'meshes' / 'seg02' / 'system' / 'controlDict').read_text()
    assert 'startFrom startTime;' in ctrl
    assert 'startTime 0.01;' in ctrl
    assert 'timePrecision 15;' in ctrl

    #cfMesh-built segment mesh + mapped field in meshes/seg02/processor0
    writeFile(str(tmp_path / 'meshes' / 'seg02' / 'processor0' / 'constant' / 'polyMesh' / 'points'),
              'object points;\n(0 0 0)\n')
    writeFile(str(tmp_path / 'meshes' / 'seg02' / 'processor0' / 'constant' / 'polyMesh' / 'faces'),
              'faces;\n')
    writeFile(str(tmp_path / 'meshes' / 'seg02' / 'processor0' / '0.01' / 'p'), 'mapped_p;\n')

    remeshRun.graft('seg02', '0.01')
    assert (tmp_path / 'processor0' / '0.01' / 'p').read_text() == 'mapped_p;\n'
    assert (tmp_path / 'processor0' / '0.01' / 'polyMesh' / 'remeshSegment').read_text().strip() == 'seg02'
    assert (tmp_path / 'processor0' / '0.01' / 'polyMesh' / 'points0').exists()
    assert (tmp_path / 'constant' / 'dynamicMeshDict').read_text() == 'seg02;\n'
    assert remeshRun.nextStep() == 'solve seg02 0.01'


def testStripEmptyPatchesRemovesZeroFaceWallsAndKeepsCoupled(tmp_path):
    boundary = '''FoamFile
{
    version     2.0;
    format      ascii;
    class       polyBoundaryMesh;
    location    "constant/polyMesh";
    object      boundary;
}
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

4
(
    WALL-ch_hot
    {
        type            wall;
        inGroups        1(wall);
        nFaces          120;
        startFace       1000;
    }
    MOVE-displacer-90_displacer-90-side
    {
        type            wall;
        inGroups        1(wall);
        nFaces          0;
        startFace       1120;
    }
    MOVE-displacer-90_displacer-90-hot
    {
        type            wall;
        inGroups        1(wall);
        nFaces          80;
        startFace       1120;
    }
    procBoundary0to1
    {
        type            processor;
        nFaces          0;
        startFace       1200;
        matchTolerance  0.0001;
        myProcNo        0;
        neighbProcNo    1;
    }
)
'''
    bPath = tmp_path / 'constant' / 'polyMesh' / 'boundary'
    writeFile(str(bPath), boundary)

    removed = remeshRun.stripEmptyPatches(str(tmp_path))
    assert removed == ['MOVE-displacer-90_displacer-90-side']

    updated = bPath.read_text()
    assert '\n3\n(' in updated
    assert 'MOVE-displacer-90_displacer-90-side' not in updated
    assert 'WALL-ch_hot' in updated
    assert 'MOVE-displacer-90_displacer-90-hot' in updated
    assert 'procBoundary0to1' in updated

    #second call is a no-op
    assert remeshRun.stripEmptyPatches(str(tmp_path)) == []

