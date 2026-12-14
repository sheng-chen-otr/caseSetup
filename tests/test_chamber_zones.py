import os
import sys
from pathlib import Path
import numpy as np
import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), os.pardir))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)
if os.path.join(ROOT, 'postUtilities') not in sys.path:
    sys.path.insert(0, os.path.join(ROOT, 'postUtilities'))
if os.path.join(ROOT, 'meshUtilities') not in sys.path:
    sys.path.insert(0, os.path.join(ROOT, 'meshUtilities'))

import motionUtilities as mu
import writeInternal
import postInternal
import remeshRun


def _body(name, amp, kind='sin'):
    theta = np.arange(0.0, 361.0, 10.0)
    pos = amp * (np.sin(np.radians(theta)) if kind == 'sin' else np.cos(np.radians(theta)))
    b = mu.Body(name, theta, pos, refAngle=0.0, clearance=0.002, mode='shift')
    b.source = 'MOVE-%s' % (name,)
    b.movedPids = ['bottom', 'top'] if name == 'displacer' else ['crown']
    return b


def _gamma_motion(startAngle=0.0, segments=None, meshAngles=None):
    # hot 0 < dBot 0.013 < dTop 0.047 < cold 0.06 < crown 0.07
    disp = _body('displacer', 0.006)
    piston = _body('piston', 0.008, kind='cos')
    piston.source = 'WALL-engine'
    zones = [
        mu.Zone('motion_WALL-engine_hot', 'WALL-engine_hot', 0.0, 0.01),
        mu.Zone('motion_WALL-engine_cold', 'WALL-engine_cold', 0.06, 0.01),
        mu.Zone('motion_MOVE-displacer_bottom', 'MOVE-displacer_bottom', 0.013, 0.008, disp),
        mu.Zone('motion_MOVE-displacer_top', 'MOVE-displacer_top', 0.047, 0.008, disp),
        mu.Zone('motion_WALL-engine_crown', 'WALL-engine_crown', 0.07, 4e-4, piston),
    ]
    info = {
        'zones': zones,
        'bodies': [disp, piston],
        'step': 1.0,
        'startAngle': startAngle,
        'freq': 10.0,
        'nCycles': 1.0,
    }
    if segments is not None:
        info['segments'] = segments
        info['meshAngles'] = meshAngles if meshAngles is not None else [a0 for a0, _ in segments]
    return info


def _gamma_wall_groups(hotT=600.0, coldT=300.0):
    return {
        'WALL-engine': [
            {'name': 'hotEnd', 'pids': ['hot'], 'T': ('fixed', hotT) if hotT is not None else ('adiabatic',)},
            {'name': 'coldEnd', 'pids': ['cold'], 'T': ('fixed', coldT) if coldT is not None else ('adiabatic',)},
            {'name': 'crown', 'pids': ['crown'], 'T': ('adiabatic',)},
        ],
        'MOVE-displacer': [
            {'name': 'default', 'pids': ['bottom', 'top'], 'T': ('adiabatic',)},
        ],
    }


def _full_setup(hotOverride='auto', coldOverride='auto', initT='300', flow='compressible'):
    return {
        'GLOBAL_MATERIAL': {
            'INIT_T': [initT], 'GAS': ['helium'], 'CHARGE_PRESSURE': ['101325'],
            'MOL_WEIGHT': ['default'], 'CP': ['default'], 'MU': ['default'], 'PR': ['default'],
            'SUTHERLAND_AS': ['default'], 'SUTHERLAND_TS': ['default'], 'TRANSPORT': ['sutherland'],
        },
        'GLOBAL_SIM_CONTROL': {'SOLVER': ['rhoPimpleFoam' if flow == 'compressible' else 'pimpleFoam'],
                               'TURB_MODEL': ['laminar']},
        'GLOBAL_CONTROL': {'FREQ': ['10'], 'N_CYCLES': ['1'], 'WRITE_PER_CYCLE': ['20']},
        'MESH_MOTION': {
            'HOT_CHAMBER_ZONES': hotOverride.split(),
            'COLD_CHAMBER_ZONES': coldOverride.split(),
        },
    }


def test_auto_detect_gamma_engine():
    motionInfo = _gamma_motion()
    chambers = writeInternal.getChamberZones(motionInfo, _gamma_wall_groups(), _full_setup())
    byLabel = {c['label']: c for c in chambers}
    assert set(byLabel) == {'hot', 'cold'}
    assert byLabel['hot']['name'] == 'hotChamber'
    assert byLabel['hot']['foName'] == 'chamber_hot'
    assert byLabel['hot']['lower'].patch == 'WALL-engine_hot'
    assert byLabel['hot']['upper'].patch == 'MOVE-displacer_bottom'
    assert byLabel['hot']['isBottomDomain'] is True
    assert byLabel['hot']['isTopDomain'] is False
    # Cold chamber covers entire cold side of displacer (dTop .. crown)
    assert byLabel['cold']['name'] == 'coldChamber'
    assert byLabel['cold']['foName'] == 'chamber_cold'
    assert byLabel['cold']['lower'].patch == 'MOVE-displacer_top'
    assert byLabel['cold']['upper'].patch == 'WALL-engine_crown'
    assert byLabel['cold']['isBottomDomain'] is False
    assert byLabel['cold']['isTopDomain'] is True


def test_auto_detect_flipped_orientation():
    # Hot end on top (+z), cold end on bottom (-z)
    motionInfo = _gamma_motion()
    wallGroups = _gamma_wall_groups(hotT=300.0, coldT=700.0)
    chambers = writeInternal.getChamberZones(motionInfo, wallGroups, _full_setup())
    byLabel = {c['label']: c for c in chambers}
    assert byLabel['hot']['lower'].patch == 'MOVE-displacer_top'
    assert byLabel['hot']['upper'].patch == 'WALL-engine_crown'
    assert byLabel['cold']['lower'].patch == 'WALL-engine_hot'
    assert byLabel['cold']['upper'].patch == 'MOVE-displacer_bottom'


def test_auto_detect_beta_engine_single_fixed_temp():
    # Beta engine: hot anchor at 0 (600 K), displacer (0.013..0.047), adiabatic piston crown at 0.06
    disp = _body('displacer', 0.006)
    piston = _body('piston', 0.008, kind='cos')
    piston.source = 'WALL-engine'
    motionInfo = {
        'zones': [
            mu.Zone('motion_WALL-engine_end', 'WALL-engine_end', 0.0, 0.01),
            mu.Zone('motion_MOVE-displacer_bottom', 'MOVE-displacer_bottom', 0.013, 0.008, disp),
            mu.Zone('motion_MOVE-displacer_top', 'MOVE-displacer_top', 0.047, 0.008, disp),
            mu.Zone('motion_WALL-engine_crown', 'WALL-engine_crown', 0.06, 0.01, piston),
        ],
        'bodies': [disp, piston],
        'step': 1.0,
        'startAngle': 0.0,
    }
    wallGroups = {
        'WALL-engine': [
            {'name': 'heater', 'pids': ['end'], 'T': ('fixed', 600.0)},
            {'name': 'crown', 'pids': ['crown'], 'T': ('adiabatic',)},
        ],
    }
    chambers = writeInternal.getChamberZones(motionInfo, wallGroups, _full_setup(initT='300'))
    byLabel = {c['label']: c for c in chambers}
    assert byLabel['hot']['lower'].patch == 'WALL-engine_end'
    assert byLabel['hot']['upper'].patch == 'MOVE-displacer_bottom'
    assert byLabel['cold']['lower'].patch == 'MOVE-displacer_top'
    assert byLabel['cold']['upper'].patch == 'WALL-engine_crown'


def test_auto_detect_adiabatic_name_fallback():
    motionInfo = _gamma_motion()
    wallGroups = _gamma_wall_groups(hotT=None, coldT=None)
    chambers = writeInternal.getChamberZones(motionInfo, wallGroups, _full_setup())
    byLabel = {c['label']: c for c in chambers}
    assert byLabel['hot']['lower'].patch == 'WALL-engine_hot'
    assert byLabel['cold']['upper'].patch == 'WALL-engine_crown'


def test_explicit_override_and_disable():
    motionInfo = _gamma_motion()
    chambers = writeInternal.getChamberZones(
        motionInfo,
        _gamma_wall_groups(),
        _full_setup(hotOverride='none', coldOverride='cold top'),
    )
    assert len(chambers) == 1
    assert chambers[0]['label'] == 'cold'
    # Reversed input order ('cold top') is normalized to z-order (dTop .. cold)
    assert chambers[0]['lower'].patch == 'MOVE-displacer_top'
    assert chambers[0]['upper'].patch == 'WALL-engine_cold'

    with pytest.raises(SystemExit):
        writeInternal.getChamberZones(motionInfo, _gamma_wall_groups(), _full_setup(hotOverride='hot hot'))

    with pytest.raises(SystemExit):
        writeInternal.getChamberZones(motionInfo, _gamma_wall_groups(), _full_setup(hotOverride='missing bottom'))


def test_toposet_chambers_porous_exclusion_and_remesh_segments(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    segments = [(0.0, 180.0), (180.0, 360.0)]
    meshAngles = [0.0, 90.0]
    motionInfo = _gamma_motion(startAngle=0.0, segments=segments, meshAngles=meshAngles)
    motionInfo['chambers'] = writeInternal.getChamberZones(motionInfo, _gamma_wall_groups(), _full_setup())
    geomDict = {
        'WALL-engine.stl': {'scale': '1'},
        'MOVE-displacer.stl': {'scale': '1'},
        'POR-regen.stl': {'scale': '1'},
    }
    writeInternal.writeTopoSetDict(motionInfo, geomDict=geomDict, mesher='cfmesh')

    seg1 = (tmp_path / 'system' / 'topoSetDict').read_text()
    seg2 = (tmp_path / 'meshes' / 'seg02' / 'topoSetDict').read_text()

    # POR-regen must be created BEFORE hotChamberSet subtracts it
    assert seg1.index('name POR-regen; type cellZoneSet;') < seg1.index('name hotChamberSet;')
    assert 'action subtract; source zoneToCell; zone POR-regen;' in seg1
    assert 'name hotChamber; type cellZoneSet; action new; source setToCellZone; set hotChamberSet;' in seg1
    assert 'name coldChamber; type cellZoneSet; action new; source setToCellZone; set coldChamberSet;' in seg1

    writeInternal.writeMeshSignature('snappy')
    sig = (tmp_path / 'system' / 'meshSignature').read_text()
    assert 'system/topoSetDict' in sig
    assert 'meshes/seg02/topoSetDict' in sig

    # At angle=0, dBot is at 0.013; at angle=90, displacer shifted by +0.006 -> dBot is at 0.019
    assert 'box (-1e3 -1e3 -0.001) (1e3 1e3 0.013);' in seg1
    assert 'box (-1e3 -1e3 -0.001) (1e3 1e3 0.019);' in seg2

    # syncSegmentSystem preserves per-segment topoSetDict over case system/topoSetDict
    remeshRun.syncSegmentSystem(str(tmp_path), str(tmp_path / 'meshes' / 'seg02'))
    synced = (tmp_path / 'meshes' / 'seg02' / 'system' / 'topoSetDict').read_text()
    assert '0.019' in synced and synced == seg2


def test_function_objects_and_setup_info(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    (tmp_path / 'system').mkdir()
    motionInfo = _gamma_motion()
    wallGroups = _gamma_wall_groups()
    full = _full_setup()
    motionInfo['chambers'] = writeInternal.getChamberZones(motionInfo, wallGroups, full)
    writeInternal.writeFunctionObjectsInternal(wallGroups, full, motionInfo=motionInfo)
    foText = (tmp_path / 'system' / 'internalFunctionObjects').read_text()
    assert 'chamber_hot' in foText
    assert 'name            hotChamber;' in foText
    assert 'chamber_cold' in foText
    assert 'name            coldChamber;' in foText
    assert 'fields          (p T rho);' in foText

    resolved = writeInternal.addSetupInfo(dict(full), wallGroups, motionInfo=motionInfo)
    assert resolved['CHAMBERS_RESOLVED']['hotChamber'] == ['chamber_hot', 'WALL-engine_hot', 'MOVE-displacer_bottom']
    assert resolved['CHAMBERS_RESOLVED']['coldChamber'] == ['chamber_cold', 'MOVE-displacer_top', 'WALL-engine_crown']


def test_postinternal_chamber_summary(tmp_path):
    post = tmp_path / 'postProcessing'
    for name, Tval, pval in (('chamber_hot', 580.0, 120000.0), ('chamber_cold', 315.0, 119500.0)):
        d = post / name / '0'
        d.mkdir(parents=True)
        (d / 'volFieldValue.dat').write_text(
            '# Time\tvolAverage(p)\tvolAverage(T)\tvolAverage(rho)\n'
            '0.0\t%g\t%g\t0.15\n'
            '0.1\t%g\t%g\t0.15\n'
            '0.2\t%g\t%g\t0.15\n' % (pval, Tval, pval, Tval, pval, Tval)
        )
    res = postInternal.chamberSummary(str(post), 0.1, 0.2)
    assert res['T_MEAN_HOT_CHAMBER'] == pytest.approx(580.0)
    assert res['T_MEAN_COLD_CHAMBER'] == pytest.approx(315.0)
    assert res['P_MEAN_HOT_CHAMBER'] == pytest.approx(120000.0)


def test_gui_loader_chamber_channels(tmp_path):
    pytest.importorskip('pyarrow')
    post = tmp_path / 'postProcessing'
    for name, Tval, pval in (('chamber_hot', 580.0, 120000.0), ('chamber_cold', 315.0, 119500.0)):
        d = post / name / '0'
        d.mkdir(parents=True)
        (d / 'volFieldValue.dat').write_text(
            '# Time\tvolAverage(p)\tvolAverage(T)\tvolAverage(rho)\n'
            '0.0\t%g\t%g\t0.15\n'
            '0.1\t%g\t%g\t0.15\n' % (pval, Tval, pval, Tval)
        )
    from src.io.internal_loader import InternalSetupLoader
    loader = InternalSetupLoader()
    assert loader.can_load(tmp_path)
    run = loader.load(tmp_path)
    assert 'chamber_hot/volAverage(T)' in run.channels
    assert 'chamber_cold/volAverage(T)' in run.channels
    assert run.channels['chamber_hot/volAverage(T)'].group == 'chambers'
    assert run.channels['chamber_hot/volAverage(T)'].values_si[-1] == pytest.approx(580.0)


def test_end_to_end_motion_demo(tmp_path, monkeypatch):
    import shutil
    import internalSetup
    demoJob = Path(ROOT) / 'internalDemoCase'
    job = tmp_path / 'demoJob'
    shutil.copytree(demoJob / '02_reference', job / '02_reference')
    caseDir = job / 'CASES' / 'motionDemo'
    shutil.copytree(demoJob / 'CASES' / 'motionDemo', caseDir)
    monkeypatch.chdir(caseDir)
    # First run populates missing default keys (incl. HOT_CHAMBER_ZONES / COLD_CHAMBER_ZONES)
    try:
        internalSetup.main([])
    except SystemExit as exc:
        assert 'has been updated with default values' in str(exc)
    updatedCfg = (caseDir / 'internalSetup').read_text()
    assert 'HOT_CHAMBER_ZONES = auto' in updatedCfg
    assert 'COLD_CHAMBER_ZONES = auto' in updatedCfg
    # Second run writes the full case
    internalSetup.main([])

    topo = (caseDir / 'system' / 'topoSetDict').read_text()
    assert 'name hotChamber; type cellZoneSet; action new; source setToCellZone; set hotChamberSet;' in topo
    assert 'name coldChamber; type cellZoneSet; action new; source setToCellZone; set coldChamberSet;' in topo

    fo = (caseDir / 'system' / 'internalFunctionObjects').read_text()
    assert 'chamber_hot' in fo and 'hotChamber;' in fo
    assert 'chamber_cold' in fo and 'coldChamber;' in fo
    assert 'fields          (p T rho);' in fo

    fullText = (caseDir / 'fullCaseSetupDict').read_text()
    assert '[CHAMBERS_RESOLVED]' in fullText
    assert 'hotChamber' in fullText and 'coldChamber' in fullText

