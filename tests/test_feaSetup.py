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
import json
import configparser

import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.realpath(__file__))))

import setupCore
import feaSetup


def _readIni(path):
    cfg = configparser.ConfigParser()
    cfg.optionxform = str
    cfg.read_file(open(path))
    return cfg


def test_templateLoading():
    execDir = feaSetup.getExecDir()
    feaLoc = os.path.join(execDir, 'setupTemplates', 'fea')
    allianceLoc = os.path.join(execDir, 'setupTemplates', 'fea-alliance')

    feaDefaults = setupCore.getGlobalDefaults(feaLoc)
    allianceDefaults = setupCore.getGlobalDefaults(allianceLoc)

    for section in ('DEFAULTS', 'GENERAL', 'SOLVER', 'CLUSTER', 'KINEMATICS', 'LOAD_SELECTION'):
        assert section in feaDefaults
        assert section in allianceDefaults

    assert feaDefaults['CLUSTER']['RUN_MODE'] == ['local']
    assert allianceDefaults['CLUSTER']['RUN_MODE'] == ['slurm']
    assert allianceDefaults['CLUSTER']['CPUS_PER_TASK'] == ['16']


def test_materialLibraryCards():
    execDir = feaSetup.getExecDir()
    requiredCards = ('*MATERIAL, NAME=', '*ELASTIC', '*DENSITY', '*EXPANSION', '*CONDUCTIVITY', '*SPECIFIC HEAT')
    materials = ('SS316L', 'AL6061', 'STEEL4140', 'INCONEL718')

    for setupName in ('fea', 'fea-alliance'):
        matDir = os.path.join(execDir, 'setupTemplates', setupName, 'materialLibrary')
        for mat in materials:
            matPath = os.path.join(matDir, mat)
            assert os.path.isfile(matPath)
            text = open(matPath).read()
            for card in requiredCards:
                assert card in text
            assert ('*MATERIAL, NAME=%s' % (mat)) in text


def test_newCreation(tmp_path):
    feaSetup.main(['-c', str(tmp_path), '-s', 'fea', '--new'])
    cfgPath = tmp_path / 'feaSetup'
    assert cfgPath.is_file()
    cfg = _readIni(str(cfgPath))
    assert cfg.sections() == ['DEFAULTS', 'GENERAL', 'SOLVER', 'CLUSTER', 'KINEMATICS', 'LOAD_SELECTION']
    assert cfg.get('GENERAL', 'CASE_NAME') == 'feaCase'
    assert cfg.get('CLUSTER', 'RUN_MODE') == 'local'


def test_discoverGeometryFormats(tmp_path):
    geomDir = tmp_path / 'geometry'
    geomDir.mkdir()

    #step + dict _pids.json
    (geomDir / 'piston.step').write_text('ISO-10303-21;\nEND-ISO-10303-21;\n')
    (geomDir / 'piston_pids.json').write_text(json.dumps({
        'PRES-CROWN': [{'centroid': [0.0, 0.0, 0.01], 'area': 0.001}],
        'JOINT-PIN': [{'centroid': [0.0, 0.0, 0.0], 'area': 0.0002}],
        'FINE': [{'centroid': [0.0, 0.0, 0.005], 'area': 0.0001}],
    }))

    #stp + list _pids.json
    (geomDir / 'conrod.stp').write_text('ISO-10303-21;\nEND-ISO-10303-21;\n')
    (geomDir / 'conrod_pids.json').write_text(json.dumps([
        {'pid': 'JOINT-PIN', 'centroid': [0.0, 0.0, 0.0], 'area': 0.0002},
        {'pid': 'XFINE-FILLET', 'centroid': [0.0, 0.0, 0.01], 'area': 0.0001},
    ]))

    #ascii stl
    (geomDir / 'bracket.stl').write_text(
        'solid FIX-BASE\nendsolid FIX-BASE\nsolid FILM-WALL\nendsolid FILM-WALL\n'
    )

    #pre-meshed inp
    (geomDir / 'housing.inp').write_text(
        '*NODE\n1, 0.0, 0.0, 0.0\n*NSET, NSET=TEMP-BODY\n1\n*SURFACE, NAME=FLUX-OUT, TYPE=ELEMENT\n1, S1\n'
    )

    partsInfo = feaSetup.discoverGeometry(str(geomDir))
    assert set(partsInfo.keys()) == {'piston', 'conrod', 'bracket', 'housing'}
    assert partsInfo['piston']['geomType'] == 'step'
    assert partsInfo['piston']['pids'] == ['PRES-CROWN', 'JOINT-PIN', 'FINE']
    assert partsInfo['conrod']['geomType'] == 'step'
    assert partsInfo['conrod']['pids'] == ['JOINT-PIN', 'XFINE-FILLET']
    assert partsInfo['bracket']['geomType'] == 'stl'
    assert partsInfo['bracket']['pids'] == ['FIX-BASE', 'FILM-WALL']
    assert partsInfo['housing']['geomType'] == 'inp'
    assert partsInfo['housing']['pids'] == ['TEMP-BODY', 'FLUX-OUT']


def test_validatePairedPids():
    validParts = {
        'partA': {'pids': ['TIE-1', 'CONT-2', 'JOINT-PIN', 'PRES-TOP']},
        'partB': {'pids': ['TIE-1', 'CONT-2', 'JOINT-PIN', 'FIX-BASE']},
    }
    paired = feaSetup.validatePairedPids(validParts)
    assert paired == {
        'TIE-1': ('partA', 'partB'),
        'CONT-2': ('partA', 'partB'),
        'JOINT-PIN': ('partA', 'partB'),
    }

    onePart = {'partA': {'pids': ['TIE-1']}}
    with pytest.raises(ValueError):
        feaSetup.validatePairedPids(onePart)

    threeParts = {
        'partA': {'pids': ['JOINT-PIN']},
        'partB': {'pids': ['JOINT-PIN']},
        'partC': {'pids': ['JOINT-PIN']},
    }
    with pytest.raises(ValueError):
        feaSetup.validatePairedPids(threeParts)


def test_twoPassWorkflowFineAndStaleCleanup(tmp_path, monkeypatch):
    geomDir = tmp_path / 'geometry'
    geomDir.mkdir()
    (geomDir / 'piston.step').write_text('ISO-10303-21;\nEND-ISO-10303-21;\n')
    (geomDir / 'piston_pids.json').write_text(json.dumps({
        'PRES-CROWN': [{'centroid': [0.0, 0.0, 0.01], 'area': 0.001}],
        'JOINT-PIN': [{'centroid': [0.0, 0.0, 0.0], 'area': 0.0002}],
        'FINE': [{'centroid': [0.0, 0.0, 0.005], 'area': 0.0001}],
        'XFINE-EDGE': [{'centroid': [0.0, 0.0, 0.005], 'area': 0.0001}],
    }))
    (geomDir / 'conrod.step').write_text('ISO-10303-21;\nEND-ISO-10303-21;\n')
    (geomDir / 'conrod_pids.json').write_text(json.dumps({
        'JOINT-PIN': [{'centroid': [0.0, 0.0, 0.0], 'area': 0.0002}],
        'FIX-CRANK': [{'centroid': [0.0, 0.0, -0.05], 'area': 0.0002}],
    }))

    #create new feaSetup
    feaSetup.main(['-c', str(tmp_path), '-s', 'fea', '--new'])

    #inject stale sections to verify cleanup
    cfgPath = tmp_path / 'feaSetup'
    with open(str(cfgPath), 'a') as f:
        f.write('\n[PART-removed]\nGEOM_FILE = removed.step\n\n[PRES-STALE]\nVALUE = 100.0\n')

    #pass 1: populates sections and exits with SystemExit
    with pytest.raises(SystemExit):
        feaSetup.main(['-c', str(tmp_path), '-s', 'fea'])

    cfg = _readIni(str(cfgPath))
    assert cfg.has_section('PART-piston')
    assert cfg.has_section('PART-conrod')
    assert cfg.get('PART-piston', 'GEOM_FILE') == 'piston.step'
    assert cfg.get('PART-conrod', 'GEOM_FILE') == 'conrod.step'
    assert cfg.has_section('PRES-CROWN')
    assert cfg.has_section('FIX-CRANK')
    assert cfg.has_section('JOINT-PIN')
    assert cfg.get('JOINT-PIN', 'PART_A') == 'conrod'
    assert cfg.get('JOINT-PIN', 'PART_B') == 'piston'

    #FINE and XFINE PIDs must not create INI sections
    assert not cfg.has_section('FINE')
    assert not cfg.has_section('XFINE-EDGE')

    #stale sections must be removed
    assert not cfg.has_section('PART-removed')
    assert not cfg.has_section('PRES-STALE')

    #pass 2: completes cleanly
    monkeypatch.setattr(feaSetup, 'runPipeline', lambda *a, **kw: {'meshInfo': None, 'loadCases': [], 'writtenFiles': []})
    res = feaSetup.main(['-c', str(tmp_path), '-s', 'fea'])
    assert res == {'meshInfo': None, 'loadCases': [], 'writtenFiles': []}


def test_emptyGeometryExitsAndNewCreatesDir(tmp_path):
    newDir = tmp_path / 'nested' / 'case1'
    feaSetup.main(['-c', str(newDir), '-s', 'fea', '--new'])
    assert (newDir / 'feaSetup').is_file()
    with pytest.raises(SystemExit):
        feaSetup.main(['-c', str(newDir), '-s', 'fea'])


def test_meshCacheSkipRemeshAndClusterDeferral(tmp_path, monkeypatch, capsys):
    geomDir = tmp_path / 'geometry'
    geomDir.mkdir()
    (geomDir / 'part.inp').write_text(
        '*NODE\n'
        '1, 0.0, 0.0, 0.0\n2, 1.0, 0.0, 0.0\n3, 0.0, 1.0, 0.0\n4, 0.0, 0.0, 1.0\n'
        '*ELEMENT, TYPE=C3D4, ELSET=EALL\n'
        '1, 1, 2, 3, 4\n'
        '*NSET, NSET=FIX-BASE\n1, 2, 3\n'
        '*SURFACE, NAME=PRES-TOP, TYPE=ELEMENT\n1, S1\n'
    )

    feaSetup.main(['-c', str(tmp_path), '-s', 'fea', '--new'])
    with pytest.raises(SystemExit):
        feaSetup.main(['-c', str(tmp_path), '-s', 'fea'])

    meshCalls = []
    realMeshParts = feaSetup.ccxMesh.meshParts

    def _spyMeshParts(*a, **kw):
        meshCalls.append(1)
        return realMeshParts(*a, **kw)

    monkeypatch.setattr(feaSetup.ccxMesh, 'meshParts', _spyMeshParts)

    #first Pass 2 meshes and saves meshInfo.json
    feaSetup.main(['-c', str(tmp_path), '-s', 'fea'])
    assert len(meshCalls) == 1
    assert (tmp_path / 'mesh.inp').is_file()
    assert (tmp_path / 'meshInfo.json').is_file()

    #second Pass 2 after BC edit reuses mesh.inp without calling meshParts
    cfgPath = tmp_path / 'feaSetup'
    cfgPath.write_text(cfgPath.read_text().replace('VALUE = 0.0', 'VALUE = 5.0e5'))
    feaSetup.main(['-c', str(tmp_path), '-s', 'fea'])
    assert len(meshCalls) == 1
    assert '500000' in (tmp_path / 'steps.inp').read_text()

    #changing MIN_SIZE without --remesh warns and still skips remeshing
    cfgPath.write_text(cfgPath.read_text().replace('MIN_SIZE = 1.5', 'MIN_SIZE = 0.8'))
    capsys.readouterr()
    feaSetup.main(['-c', str(tmp_path), '-s', 'fea'])
    assert len(meshCalls) == 1
    assert 'WARNING: geometry or mesh sizing changed' in capsys.readouterr().out

    #passing --remesh forces remeshing
    feaSetup.main(['-c', str(tmp_path), '-s', 'fea', '--remesh'])
    assert len(meshCalls) == 2

    #MESH_ON_CLUSTER = true on slurm skips local meshing and writes submitCcx.sh
    clusterDir = tmp_path / 'clusterCase'
    (clusterDir / 'geometry').mkdir(parents=True)
    (clusterDir / 'geometry' / 'part.inp').write_text((geomDir / 'part.inp').read_text())
    feaSetup.main(['-c', str(clusterDir), '-s', 'fea-alliance', '--new'])
    with pytest.raises(SystemExit):
        feaSetup.main(['-c', str(clusterDir), '-s', 'fea-alliance'])
    cCfg = clusterDir / 'feaSetup'
    cCfg.write_text(cCfg.read_text().replace('MESH_ON_CLUSTER = false', 'MESH_ON_CLUSTER = true'))

    resLocal = feaSetup.main(['-c', str(clusterDir), '-s', 'fea-alliance'])
    assert len(meshCalls) == 2
    assert resLocal['meshInfo'] is None
    subText = (clusterDir / 'submitCcx.sh').read_text()
    assert '--onCluster' in subText
    assert subText.index('--onCluster') < subText.index('-i master')

    #--onCluster runs meshing and writes deck without overwriting submitCcx.sh
    resCluster = feaSetup.main(['-c', str(clusterDir), '-s', 'fea-alliance', '--onCluster'])
    assert len(meshCalls) == 3
    assert resCluster['meshInfo'] is not None
    assert (clusterDir / 'master.inp').is_file()
    assert all(os.path.basename(p) != 'submitCcx.sh' for p in resCluster['writtenFiles'])


def test_endToEndPass1Pass2(tmp_path):
    gmsh = pytest.importorskip('gmsh')
    geomDir = tmp_path / 'geometry'
    geomDir.mkdir()
    stepFile = geomDir / 'block.step'

    gmsh.initialize()
    try:
        gmsh.option.setNumber('General.Terminal', 0)
        gmsh.model.add('box')
        gmsh.model.occ.addBox(0.0, 0.0, 0.0, 20.0, 20.0, 20.0)
        gmsh.model.occ.synchronize()
        gmsh.write(str(stepFile))
    finally:
        gmsh.finalize()

    #centroids in meters matching 20mm box faces (z=0 and z=0.02) with overlapping PIDs
    (geomDir / 'block_pids.json').write_text(json.dumps({
        'FIX-BASE': [{'centroid': [0.01, 0.01, 0.0], 'area': 0.0004}],
        'TEMP-BASE': [{'centroid': [0.01, 0.01, 0.0], 'area': 0.0004}],
        'PRES-TOP': [{'centroid': [0.01, 0.01, 0.02], 'area': 0.0004}],
        'FILM-TOP': [{'centroid': [0.01, 0.01, 0.02], 'area': 0.0004}],
    }))

    feaSetup.main(['-c', str(tmp_path), '-s', 'fea', '--new'])
    #configure manual mode and coarser mesh size for fast test
    cfgPath = tmp_path / 'feaSetup'
    txt = cfgPath.read_text().replace('MODE = autoCritical', 'MODE = manual')
    cfgPath.write_text(txt)

    #pass 1: discovers PIDs and exits
    with pytest.raises(SystemExit):
        feaSetup.main(['-c', str(tmp_path), '-s', 'fea'])

    #use larger element size and 1 MPa top pressure so tiny box meshes & solves fast
    txt = cfgPath.read_text()
    txt = txt.replace('MIN_SIZE = 1.5', 'MIN_SIZE = 5.0').replace('MAX_SIZE = 5.0', 'MAX_SIZE = 10.0')
    txt = txt.replace('[PRES-TOP]\nSOURCE = manual\nVALUE = 0.0', '[PRES-TOP]\nSOURCE = manual\nVALUE = 1.0e6')
    cfgPath.write_text(txt)

    #pass 2: meshes and writes full CalculiX deck
    res = feaSetup.main(['-c', str(tmp_path), '-s', 'fea'])
    assert res['meshInfo']['block']['elemCount'] > 0
    for fname in ('mesh.inp', 'master.inp', 'materials.inp', 'bcs.inp', 'steps.inp', 'runCcx.sh'):
        assert (tmp_path / fname).is_file()

    ccxBin = '/home/openfoam/openFoam/CODEHOST/SOFTWARES/CALCULIX/Calculix-Builder/src/ccx_2.21_MT'
    if os.path.isfile(ccxBin):
        import subprocess
        import writeCcx
        proc = subprocess.run(['bash', str(tmp_path / 'runCcx.sh')], cwd=str(tmp_path), capture_output=True, text=True)
        assert proc.returncode == 0, proc.stdout[-1000:] + proc.stderr[-500:]
        vr = writeCcx.verifyReactions(str(tmp_path / 'master.dat'), expectedFz=-400.62784, tol=0.05)
        assert vr['passed'] is True


def test_boltDiscoveryValidationAndSync(tmp_path):
    execDir = feaSetup.getExecDir()
    for setupName in ('fea', 'fea-alliance'):
        tmplPath = os.path.join(execDir, 'setupTemplates', setupName, 'defaultBCTemplates', 'defaultBolt')
        assert os.path.isfile(tmplPath)

    #1-part BOLT- PID must fail paired validation
    onePart = {'topPlate': {'geomFile': '/tmp/topPlate.step', 'geomType': 'step', 'pids': ['BOLT-m8']}}
    with pytest.raises(ValueError, match='Paired PID BOLT-m8'):
        feaSetup.validatePairedPids(onePart)

    #3-part BOLT- PID must fail paired validation
    threeParts = {
        'topPlate': {'geomFile': '/tmp/topPlate.step', 'geomType': 'step', 'pids': ['BOLT-m8']},
        'spacer': {'geomFile': '/tmp/spacer.step', 'geomType': 'step', 'pids': ['BOLT-m8']},
        'bottomPlate': {'geomFile': '/tmp/bottomPlate.step', 'geomType': 'step', 'pids': ['BOLT-m8']},
    }
    with pytest.raises(ValueError, match='Paired PID BOLT-m8'):
        feaSetup.validatePairedPids(threeParts)

    #2-part BOLT- PID passes validation and populates [BOLT-m8] via syncFeaSetup
    geomDir = tmp_path / 'geometry'
    geomDir.mkdir()
    (geomDir / 'topPlate.stl').write_text('solid BOLT-m8\nendsolid BOLT-m8\n')
    (geomDir / 'bottomPlate.stl').write_text('solid BOLT-m8\nendsolid BOLT-m8\n')

    feaSetup.main(['-c', str(tmp_path), '-s', 'fea', '--new'])
    with pytest.raises(SystemExit):
        feaSetup.main(['-c', str(tmp_path), '-s', 'fea'])

    cfg = _readIni(str(tmp_path / 'feaSetup'))
    assert cfg.has_section('BOLT-m8')
    assert cfg.get('BOLT-m8', 'PART_A') == 'bottomPlate'
    assert cfg.get('BOLT-m8', 'PART_B') == 'topPlate'
    assert cfg.get('BOLT-m8', 'PRELOAD') == '5000.0'
    assert cfg.get('BOLT-m8', 'DIAMETER') == '0.008'
    assert cfg.get('BOLT-m8', 'MATERIAL') == 'STEEL4140'
    assert cfg.get('BOLT-m8', 'COUPLING') == 'DISTRIBUTING'
    assert cfg.get('BOLT-m8', 'LOCK') == 'true'
    assert cfg.get('BOLT-m8', 'BOLT_TEMP') == ''
    assert cfg.get('BOLT-m8', 'HEAD_POINT') == 'auto'
    assert cfg.get('BOLT-m8', 'NUT_POINT') == 'auto'
