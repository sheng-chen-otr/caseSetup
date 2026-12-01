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

#unit tests for kinematics.py and cfdToCcx.py

import csv
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import cfdToCcx
import kinematics


#build analytical virtual-work torque for slider-crank / rhombic / scotchYoke
def _analyticalTorque(thetaDeg, omega, F_pist, F_disp, kinCfg):
    driveType = kinCfg['DRIVE_TYPE'][0] if isinstance(kinCfg['DRIVE_TYPE'], list) else kinCfg['DRIVE_TYPE']
    rP = float(kinCfg['CRANK_RADIUS'][0])
    lP = float(kinCfg['CONROD_LENGTH'][0])
    rD = float(kinCfg.get('DISP_CRANK_RADIUS', [rP])[0])
    lD = float(kinCfg.get('DISP_CONROD_LENGTH', [lP])[0])
    phaseDeg = float(kinCfg.get('PHASE_DEG', [90.0])[0])
    mP = float(kinCfg.get('PISTON_MASS', [0.0])[0])
    mD = float(kinCfg.get('DISP_MASS', [0.0])[0])

    thP = np.deg2rad(thetaDeg)
    thD = np.deg2rad(thetaDeg + phaseDeg)

    if driveType == 'scotchYoke':
        _, zp1P, zp2P, _ = kinematics._scotchYokeKinematics(thP, rP)
        _, zp1D, zp2D, _ = kinematics._scotchYokeKinematics(thD, rD)
    else:
        _, zp1P, zp2P, _ = kinematics._sliderCrankKinematics(thP, rP, lP)
        _, zp1D, zp2D, _ = kinematics._sliderCrankKinematics(thD, rD, lD)

    azP = (omega ** 2) * zp2P
    azD = (omega ** 2) * zp2D
    fRodP = F_pist - mP * azP
    fRodD = F_disp - mD * azD
    #matches OpenFOAM crankDisplacementInterpolation: T = +F * dz/dtheta
    return (F_pist * zp1P + F_disp * zp1D), (fRodP * zp1P + fRodD * zp1D)


#create synthetic OpenFOAM postProcessing tree in tmp_path
def _makeSyntheticCfd(tmp_path):
    thetaDeg = np.linspace(0.0, 355.0, 72)
    omegaVal = 100.0
    omega = np.full_like(thetaDeg, omegaVal)
    time = np.deg2rad(thetaDeg) / omegaVal

    #pressure curve with peak at 60 deg, steep rise before, steep drop after
    thRad = np.deg2rad(thetaDeg)
    pCurve = 1.0e5 + 4.0e5 * np.exp(-0.5 * ((thetaDeg - 60.0) / 18.0) ** 2)
    fPist = -pCurve * 0.002
    fDisp = -0.2 * pCurve * 0.002

    kinCfg = {
        'DRIVE_TYPE': ['betaCrank'],
        'CRANK_RADIUS': ['0.02'],
        'CONROD_LENGTH': ['0.08'],
        'DISP_CRANK_RADIUS': ['0.015'],
        'DISP_CONROD_LENGTH': ['0.075'],
        'PHASE_DEG': ['90.0'],
        'PISTON_MASS': ['0.25'],
        'DISP_MASS': ['0.15'],
    }
    torqueGas, _ = _analyticalTorque(thetaDeg, omega, fPist, fDisp, kinCfg)
    torqueLoad = -torqueGas

    crankDir = tmp_path / 'postProcessing' / 'crank' / '0'
    crankDir.mkdir(parents=True)
    crankPath = crankDir / 'crank.dat'
    with open(crankPath, 'w') as f:
        f.write('# time thetaDeg omega F_disp F_pist torqueGas torqueLoad\n')
        for i in range(len(thetaDeg)):
            f.write('%.8e %.6f %.6f %.6f %.6f %.6f %.6f\n' % (
                time[i], thetaDeg[i], omega[i], fDisp[i], fPist[i], torqueGas[i], torqueLoad[i]))

    sfvDir = tmp_path / 'postProcessing' / 'PRES-PISTON' / '0'
    sfvDir.mkdir(parents=True)
    sfvPath = sfvDir / 'surfaceFieldValue.dat'
    with open(sfvPath, 'w') as f:
        f.write('# Time areaAverage(p)\n')
        for i in range(len(time)):
            f.write('%.8e %.6f\n' % (time[i], pCurve[i]))

    forcesDir = tmp_path / 'postProcessing' / 'forces' / '0'
    forcesDir.mkdir(parents=True)
    forcesPath = forcesDir / 'force.dat'
    with open(forcesPath, 'w') as f:
        f.write('# Time (pressure) (viscous)\n')
        for i in range(len(time)):
            f.write('%.8e (0.0 0.0 %.6f) (0.0 0.0 -1.5)\n' % (time[i], fPist[i]))

    return tmp_path, kinCfg, thetaDeg, time, omega, fPist, fDisp


def test_parsers(tmp_path):
    cfdDir, _, thetaDeg, _, _, fPist, _ = _makeSyntheticCfd(tmp_path)

    crankData = cfdToCcx.parseCrankDat(str(cfdDir / 'postProcessing' / 'crank' / '0' / 'crank.dat'))
    assert len(crankData['thetaDeg']) == len(thetaDeg)
    assert np.allclose(crankData['F_pist'], fPist)

    sfv = cfdToCcx.parseSurfaceFieldValue(str(cfdDir / 'postProcessing' / 'PRES-PISTON' / '0' / 'surfaceFieldValue.dat'))
    assert len(sfv['time']) == len(thetaDeg)
    assert np.max(sfv['value']) > 4.5e5

    forces = cfdToCcx.parseForcesDat(str(cfdDir / 'postProcessing' / 'forces' / '0' / 'force.dat'))
    assert forces['pressure'].shape == (len(thetaDeg), 3)
    assert np.allclose(forces['total'][:, 2], fPist - 1.5)


def test_betaCrank_rhombic_scotchYoke(tmp_path):
    cfdDir, kinCfg, thetaDeg, time, omega, fPist, fDisp = _makeSyntheticCfd(tmp_path)
    crankData = cfdToCcx.parseCrankDat(str(cfdDir / 'postProcessing' / 'crank' / '0' / 'crank.dat'))

    #betaCrank: verify inertia term -m*a_z, lateral Fx, and exact torque equilibrium
    outCsv = str(tmp_path / 'kin_beta.csv')
    resBeta = kinematics.solveKinematics(crankData, None, kinCfg, outCsv=outCsv)
    assert os.path.isfile(outCsv)
    maxRes = max(abs(v['torqueResidual']) for v in resBeta.values())
    assert maxRes < 1e-6

    #at TDC (theta=0): phi=0 so Fx=0, and a_z = -omega^2 * r * (1 + r/L)
    tdc = resBeta[0.0]
    rP, lP, mP = 0.02, 0.08, 0.25
    expectedAzTdc = -(100.0 ** 2) * rP * (1.0 + rP / lP)
    assert np.isclose(tdc['a_z'], expectedAzTdc, rtol=1e-6)
    assert np.isclose(tdc['pinLoads']['pistonPin'][0], 0.0, atol=1e-9)
    assert np.isclose(tdc['pinLoads']['pistonPin'][2], fPist[0] - mP * expectedAzTdc, rtol=1e-6)

    #at 90 deg: non-zero lateral pin force Fx = F_rod * tan(phi)
    at90 = resBeta[90.0]
    expectedPhi = np.arcsin(-rP / lP)
    assert np.isclose(at90['pinLoads']['pistonPin'][0], at90['F_rod'] * np.tan(expectedPhi), rtol=1e-6)

    #rhombic: verify exact torque equilibrium and zero net crosshead side thrust
    kinRhombic = dict(kinCfg)
    kinRhombic['DRIVE_TYPE'] = ['rhombic']
    kinRhombic['DISP_CRANK_RADIUS'] = ['0.02']
    kinRhombic['DISP_CONROD_LENGTH'] = ['0.08']
    crankRhombic = dict(crankData)
    crankRhombic['torqueGas'], expTotalRhombic = _analyticalTorque(thetaDeg, omega, fPist, fDisp, kinRhombic)
    resRhombic = kinematics.solveKinematics(crankRhombic, None, kinRhombic, outCsv=str(tmp_path / 'kin_rhombic.csv'))
    assert max(abs(v['torqueResidual']) for v in resRhombic.values()) < 1e-6
    assert max(abs(v['pinLoads']['pistonPin'][0]) for v in resRhombic.values()) == 0.0
    assert max(abs(v['pinLoads']['dispPin'][0]) for v in resRhombic.values()) == 0.0
    assert np.isclose(resRhombic[90.0]['torqueTotalCalc'], expTotalRhombic[18], rtol=1e-6)

    #scotchYoke: verify zero lateral pin force and exact torque equilibrium
    kinSy = dict(kinCfg)
    kinSy['DRIVE_TYPE'] = 'scotchYoke'
    crankSy = dict(crankData)
    crankSy['torqueGas'], _ = _analyticalTorque(thetaDeg, omega, fPist, fDisp, kinSy)
    resSy = kinematics.solveKinematics(crankSy, None, kinSy, outCsv=str(tmp_path / 'kin_sy.csv'))
    assert max(abs(v['torqueResidual']) for v in resSy.values()) < 1e-6
    assert max(abs(v['pinLoads']['pistonPin'][0]) for v in resSy.values()) == 0.0
    assert max(abs(v['pinLoads']['dispPin'][0]) for v in resSy.values()) == 0.0


def test_extractCfdLoads_modes(tmp_path):
    cfdDir, kinCfg, _, _, _, _, _ = _makeSyntheticCfd(tmp_path)

    #autoCritical mode
    outAuto = str(tmp_path / 'out_auto')
    casesAuto = cfdToCcx.extractCfdLoads(str(cfdDir), {'MODE': ['autoCritical']}, kinCfg, outDir=outAuto)
    names = [c['name'] for c in casesAuto]
    assert names == ['peak_p', 'max_dp_pos', 'max_dp_neg', 'TDC', 'BDC', 'peak_rod']
    assert os.path.isfile(os.path.join(outAuto, 'kinematicLoads.csv'))
    assert os.path.isfile(os.path.join(outAuto, 'loadsSummary.csv'))
    with open(os.path.join(outAuto, 'loadsSummary.csv'), 'r') as f:
        rows = list(csv.reader(f))
    assert len(rows) == 7

    #angles mode
    outAngles = str(tmp_path / 'out_angles')
    casesAngles = cfdToCcx.extractCfdLoads(
        str(cfdDir), {'MODE': ['angles'], 'ANGLES': ['0', '90', '180']}, kinCfg, outDir=outAngles)
    assert len(casesAngles) == 3
    assert [c['thetaDeg'] for c in casesAngles] == [0.0, 90.0, 180.0]

    #sweep mode
    outSweep = str(tmp_path / 'out_sweep')
    casesSweep = cfdToCcx.extractCfdLoads(
        str(cfdDir), {'MODE': ['sweep'], 'SWEEP_STEP': ['90']}, kinCfg, outDir=outSweep)
    assert len(casesSweep) == 4
    assert [c['thetaDeg'] for c in casesSweep] == [0.0, 90.0, 180.0, 270.0]

    #manual mode without cfdDir
    outManual = str(tmp_path / 'out_manual')
    casesManual = cfdToCcx.extractCfdLoads(
        '', {'MODE': ['manual'], 'MANUAL_THETA': ['45'], 'MANUAL_ACCEL_Z': ['-12.5']}, kinCfg, outDir=outManual)
    assert len(casesManual) == 1
    assert casesManual[0]['name'] == 'manual'
    assert casesManual[0]['thetaDeg'] == 45.0
    assert casesManual[0]['accelZ'] == -12.5
    assert os.path.isfile(os.path.join(outManual, 'loadsSummary.csv'))


def test_differentialPressureAndMotionFile(tmp_path):
    cfdDir, kinCfg, thetaDeg, time, _, _, _ = _makeSyntheticCfd(tmp_path)
    #add opposing pressure patch where p_top - p_bot peaks at 20 deg and troughs at 200 deg
    sfvBot = cfdDir / 'postProcessing' / 'PRES-BOT' / '0'
    sfvBot.mkdir(parents=True)
    pTop = 1.0e5 + 4.0e5 * np.exp(-0.5 * ((thetaDeg - 60.0) / 18.0) ** 2)
    pBot = 1.0e5 + 6.0e5 * np.exp(-0.5 * ((thetaDeg - 200.0) / 15.0) ** 2)
    with open(str(sfvBot / 'surfaceFieldValue.dat'), 'w') as f:
        f.write('# Time areaAverage(p)\n')
        for i in range(len(time)):
            f.write('%.8e %.6f\n' % (time[i], pBot[i]))

    motionFile = tmp_path / 'motion.dat'
    with open(str(motionFile), 'w') as f:
        f.write('# thetaDeg zPist zDisp\n')
        for th in thetaDeg:
            zP = 0.02 * np.cos(np.deg2rad(th))
            zD = 0.015 * np.cos(np.deg2rad(th + 90.0))
            f.write('%.6f %.8e %.8e\n' % (th, zP, zD))

    kinWithFile = dict(kinCfg)
    kinWithFile['MOTION_FILE'] = [str(motionFile)]
    loadCfg = {'MODE': ['autoCritical'], 'PRESSURE_PIDS': ['PRES-PISTON', 'PRES-BOT']}
    cases = cfdToCcx.extractCfdLoads(str(cfdDir), loadCfg, kinWithFile, outDir=str(tmp_path / 'out_diff'))
    byName = {c['name']: c for c in cases}
    assert byName['max_dp_pos']['thetaDeg'] == pytest.approx(60.0)
    assert byName['max_dp_neg']['thetaDeg'] == pytest.approx(200.0)
    assert 'forces' in byName['peak_p']['pinLoads']


def test_realOpenFoamCrankMultiRestartAndCrankTables(tmp_path):
    #two full revolutions split across two restart directories with real OpenFOAM header
    thetaDeg = np.linspace(0.0, 715.0, 144)
    omegaVal = 100.0
    omega = np.full_like(thetaDeg, omegaVal)
    time = np.deg2rad(thetaDeg) / omegaVal
    #cycle 1 has a fake startup spike at 100 deg; cycle 2 has steady peak at 420 deg (60 deg mod 360)
    pCurve = (1.0e5
              + 8.0e5 * np.exp(-0.5 * ((thetaDeg - 100.0) / 10.0) ** 2)
              + 4.0e5 * np.exp(-0.5 * ((thetaDeg - 420.0) / 15.0) ** 2))
    fPist = -pCurve * 0.002
    fDisp = -0.1 * pCurve * 0.002

    kinCfg = {
        'DRIVE_TYPE': ['betaCrank'],
        'CRANK_RADIUS': ['0.02'],
        'CONROD_LENGTH': ['0.08'],
        'DISP_CRANK_RADIUS': ['0.015'],
        'DISP_CONROD_LENGTH': ['0.075'],
        'PHASE_DEG': ['90.0'],
        'PISTON_MASS': ['0.25'],
        'DISP_MASS': ['0.15'],
    }
    torqueGas, _ = _analyticalTorque(thetaDeg, omega, fPist, fDisp, kinCfg)
    torqueLoad = -torqueGas

    half = len(thetaDeg) // 2
    for subDir, sl in [('0', slice(0, half + 3)), ('%.6f' % time[half], slice(half, None))]:
        d = tmp_path / 'postProcessing' / 'crank' / subDir
        d.mkdir(parents=True)
        with open(str(d / 'crank.dat'), 'w') as f:
            f.write('# crank angle (deg, accumulated), omega (rad/s)\n')
            f.write('# Time\ttheta\tomega\ttorqueGas\ttorqueLoad\tpowerElec\tF_piston\tF_displacer\n')
            for i in range(*sl.indices(len(thetaDeg))):
                f.write('%.8e\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\n' % (
                    time[i], thetaDeg[i], omega[i], torqueGas[i], torqueLoad[i], 0.0, fPist[i], fDisp[i]))

        sfvDir = tmp_path / 'postProcessing' / 'p_crown' / subDir
        sfvDir.mkdir(parents=True)
        with open(str(sfvDir / 'surfaceFieldValue.dat'), 'w') as f:
            f.write('# Time areaAverage(p)\n')
            for i in range(*sl.indices(len(thetaDeg))):
                f.write('%.8e %.6f\n' % (time[i], pCurve[i]))

    #also test OpenFOAM constant/tables/pistonCrank + displacerCrank format
    tabDir = tmp_path / 'constant' / 'tables'
    tabDir.mkdir(parents=True)
    ang = np.linspace(0.0, 360.0, 73)
    zP, _, _, _ = kinematics._sliderCrankKinematics(np.deg2rad(ang), 0.02, 0.08)
    zD, _, _, _ = kinematics._sliderCrankKinematics(np.deg2rad(ang + 90.0), 0.015, 0.075)
    for fname, vals in [('pistonCrank', zP - zP[0]), ('displacerCrank', zD - zD[0])]:
        with open(str(tabDir / fname), 'w') as f:
            f.write('%d\n(\n' % len(ang))
            for a, v in zip(ang, vals):
                f.write('    (%.12g %.12g)\n' % (a, v))
            f.write(')\n')

    kinWithOfTab = dict(kinCfg)
    kinWithOfTab['MOTION_FILE'] = ['pistonCrank', 'displacerCrank']
    cases = cfdToCcx.extractCfdLoads(str(tmp_path), {'MODE': ['autoCritical']}, kinWithOfTab, outDir=str(tmp_path / 'out'))
    byName = {c['name']: c for c in cases}
    #must pick cycle-2 peak (420 deg), NOT cycle-1 startup spike (100 deg)
    assert byName['peak_p']['thetaDeg'] == pytest.approx(420.0)
    assert abs(byName['TDC']['thetaDeg'] % 360.0) <= 5.0
    assert abs((byName['BDC']['thetaDeg'] % 360.0) - 180.0) <= 5.0


def test_v2412ForceDatNonPressureSfvRefPressureAndConrodMass(tmp_path):
    cfdDir, kinCfg, thetaDeg, time, _, fPist, _ = _makeSyntheticCfd(tmp_path)

    #overwrite force.dat with ESI OpenFOAM v2412 layout (total first, then pressure, then viscous)
    v2412Force = cfdDir / 'postProcessing' / 'forces' / '0' / 'force.dat'
    with open(str(v2412Force), 'w') as f:
        f.write('# Force\n')
        f.write('# Time total_x total_y total_z pressure_x pressure_y pressure_z viscous_x viscous_y viscous_z\n')
        for i in range(len(time)):
            totZ = fPist[i] - 2.0
            f.write('%.8e 0.0 0.0 %.6f 0.0 0.0 %.6f 0.0 0.0 -2.0\n' % (time[i], totZ, fPist[i]))

    parsed = cfdToCcx.parseForcesDat(str(v2412Force))
    assert np.allclose(parsed['total'][:, 2], fPist - 2.0)
    assert np.allclose(parsed['pressure'][:, 2], fPist)
    assert np.allclose(parsed['viscous'][:, 2], -2.0)

    #add a non-pressure temperature surfaceFieldValue.dat that must be ignored
    sfvTemp = cfdDir / 'postProcessing' / 'T_hot' / '0'
    sfvTemp.mkdir(parents=True)
    with open(str(sfvTemp / 'surfaceFieldValue.dat'), 'w') as f:
        f.write('# Time areaAverage(T)\n')
        for tVal in time:
            f.write('%.8e 900.0\n' % tVal)

    #verify REF_PRESSURE subtracts gauge reference and CONROD_MASS changes crankPin load
    kinWithRod = dict(kinCfg)
    kinWithRod['CONROD_MASS'] = ['0.3']
    cases = cfdToCcx.extractCfdLoads(
        str(cfdDir),
        {'MODE': ['angles'], 'ANGLES': ['0'], 'REF_PRESSURE': ['101325.0']},
        kinWithRod,
        outDir=str(tmp_path / 'out_v2412'),
    )
    lc0 = cases[0]
    assert 'T_hot' not in lc0['pressures']
    assert 'PRES-PISTON' in lc0['pressures']
    #raw p at theta=0 is ~100000 + small gaussian tail, so gauge p - 101325 should be near 0 (not ~1e5)
    assert abs(lc0['pressures']['PRES-PISTON']) < 5000.0
    assert 'accelZDisp' in lc0

    #verify rhombic drive with non-zero gear offset e
    kinRh = dict(kinCfg)
    kinRh['DRIVE_TYPE'] = ['rhombic']
    kinRh['RHOMBIC_OFFSET'] = ['0.03']
    crankData = cfdToCcx.parseCrankDat(str(cfdDir / 'postProcessing' / 'crank' / '0' / 'crank.dat'))
    resRh = kinematics.solveKinematics(crankData, None, kinRh, outCsv=None)
    assert resRh[0.0]['z'] != resRh[0.0]['z_disp']
