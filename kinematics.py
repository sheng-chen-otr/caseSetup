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

#approach B linkage kinematics and pin-force solver for feaSetup
#sign convention matches the crank solver (crankDisplacementInterpolation): T_body = F_body*dz/dtheta,
#F_body = gas force on the body along the axis, torque + drives the crank

import csv
import os

import numpy as np


#extract scalar string from setupCore list-of-strings or scalar value
def _cfgStr(cfg, key, default=''):
    if cfg is None or key not in cfg:
        return default
    val = cfg[key]
    if isinstance(val, (list, tuple)):
        return str(val[0]) if len(val) > 0 else default
    return str(val)


#extract float from setupCore list-of-strings or scalar value
def _cfgFloat(cfg, key, default=0.0):
    raw = _cfgStr(cfg, key, '')
    if raw == '':
        return float(default)
    return float(raw)


#analytical slider-crank position, derivatives wrt theta, and conrod angle
def _sliderCrankKinematics(thetaRad, r, L):
    sinT = np.sin(thetaRad)
    cosT = np.cos(thetaRad)
    lam = r / L
    sinPhi = np.clip(-lam * sinT, -1.0, 1.0)
    phi = np.arcsin(sinPhi)
    s = np.sqrt(np.maximum(L * L - (r * sinT) ** 2, 1e-16))
    z = r * cosT + s
    zp1 = -r * sinT - (r * r * sinT * cosT) / s
    cos2T = np.cos(2.0 * thetaRad)
    zp2 = -r * cosT - (r * r * cos2T) / s - ((r ** 4) * (sinT ** 2) * (cosT ** 2)) / (s ** 3)
    return z, zp1, zp2, phi


#analytical scotch-yoke position, derivatives wrt theta, and zero conrod angle
def _scotchYokeKinematics(thetaRad, r):
    z = r * np.cos(thetaRad)
    zp1 = -r * np.sin(thetaRad)
    zp2 = -r * np.cos(thetaRad)
    phi = np.zeros_like(thetaRad)
    return z, zp1, zp2, phi


#analytical rhombic drive position, derivatives wrt theta, and rod angle (gear offset e)
def _rhombicKinematics(thetaRad, r, L, e, isDisplacer=False):
    sinT = np.sin(thetaRad)
    cosT = np.cos(thetaRad)
    u = e - r * cosT
    du = r * sinT
    d2u = r * cosT
    s = np.sqrt(np.maximum(L * L - u * u, 1e-16))
    sgn = -1.0 if isDisplacer else 1.0
    z = r * sinT + sgn * s
    zp1 = r * cosT - sgn * (u * du) / s
    zp2 = -r * sinT - sgn * ((du * du + u * d2u) / s + (u * u * du * du) / (s ** 3))
    sinPhi = np.clip(u / L, -1.0, 1.0)
    phi = np.arcsin(sinPhi)
    return z, zp1, zp2, phi


#conrod angle from the crank angle measured from the body's TDC
def _rodAngle(driveType, psiDeg, r, L):
    if driveType == 'scotchYoke' or L <= 0.0:
        return np.zeros_like(np.asarray(psiDeg, dtype=float))
    return np.arcsin(np.clip(-(r / L) * np.sin(np.deg2rad(psiDeg)), -1.0, 1.0))


#periodic (360 deg) z(theta) table: z, dz/dtheta, d2z/dtheta2 (per rad) at thetaDeg, and the TDC angle (max z)
def _periodicTable(tabTheta, tabZ, thetaDeg):
    t = np.mod(np.asarray(tabTheta, dtype=float), 360.0)
    z = np.asarray(tabZ, dtype=float)
    order = np.argsort(t)
    t = t[order]
    z = z[order]
    #drop near-duplicate angles (e.g. 0 and 359.99999999999994) so gradient never divides by ~0
    keep = np.ones(len(t), dtype=bool)
    if len(t) > 1:
        keep[1:] = np.diff(t) > 1e-9
    t = t[keep]
    z = z[keep]
    if len(t) > 1 and (360.0 - t[-1] + t[0]) <= 1e-9:
        t = t[:-1]
        z = z[:-1]
    if len(t) < 3:
        raise ValueError('motion table needs at least 3 distinct angles within 360 deg')
    #pad two points on each side so the derivatives are periodic
    tPad = np.r_[t[-2:] - 360.0, t, t[:2] + 360.0]
    zPad = np.r_[z[-2:], z, z[:2]]
    radPad = np.deg2rad(tPad)
    zp1Pad = np.gradient(zPad, radPad)
    zp2Pad = np.gradient(zp1Pad, radPad)
    inner = slice(2, 2 + len(t))
    th = np.mod(np.asarray(thetaDeg, dtype=float), 360.0)
    zi = np.interp(th, t, z, period=360.0)
    zp1i = np.interp(th, t, zp1Pad[inner], period=360.0)
    zp2i = np.interp(th, t, zp2Pad[inner], period=360.0)
    thetaTdc = float(t[int(np.argmax(z))])
    return zi, zp1i, zp2i, thetaTdc


#table (theta, z) for 'pist' or 'disp' from motionTables, None if not given
def _tableFor(motionTables, which):
    if not motionTables:
        return None
    if motionTables.get(which) is not None:
        return motionTables[which]
    key = 'zPist' if which == 'pist' else 'zDisp'
    if motionTables.get(key) is not None and motionTables.get('thetaDeg') is not None:
        return (motionTables['thetaDeg'], motionTables[key])
    return None


#compute linkage acceleration, rod forces, pin vectors, and torque equilibrium
def solveKinematics(crankData, motionTables, kinCfg, outCsv='kinematicLoads.csv'):
    print('\n\tSolving linkage kinematics...')

    time = np.asarray(crankData['time'], dtype=float)
    thetaDeg = np.asarray(crankData['thetaDeg'], dtype=float)
    omega = np.asarray(crankData['omega'], dtype=float)
    nPts = len(thetaDeg)

    fDisp = np.asarray(crankData.get('F_disp', np.zeros(nPts)), dtype=float)
    fPist = np.asarray(crankData.get('F_pist', np.zeros(nPts)), dtype=float)
    torqueGas = np.asarray(crankData.get('torqueGas', np.zeros(nPts)), dtype=float)

    driveType = _cfgStr(kinCfg, 'DRIVE_TYPE', 'betaCrank')
    rPist = _cfgFloat(kinCfg, 'CRANK_RADIUS', 0.02)
    lPist = _cfgFloat(kinCfg, 'CONROD_LENGTH', 0.08)
    rDisp = _cfgFloat(kinCfg, 'DISP_CRANK_RADIUS', rPist)
    lDisp = _cfgFloat(kinCfg, 'DISP_CONROD_LENGTH', lPist)
    phaseDeg = _cfgFloat(kinCfg, 'PHASE_DEG', 90.0)
    mPist = _cfgFloat(kinCfg, 'PISTON_MASS', 0.0)
    mDisp = _cfgFloat(kinCfg, 'DISP_MASS', 0.0)
    mConrod = _cfgFloat(kinCfg, 'CONROD_MASS', 0.0)
    rhombicOffset = _cfgFloat(kinCfg, 'RHOMBIC_OFFSET', 0.0)

    thetaRad = np.deg2rad(thetaDeg)
    thetaDispRad = np.deg2rad(thetaDeg + phaseDeg)

    if driveType == 'scotchYoke':
        zPist, zp1Pist, zp2Pist, phiPist = _scotchYokeKinematics(thetaRad, rPist)
        zDisp, zp1Disp, zp2Disp, phiDisp = _scotchYokeKinematics(thetaDispRad, rDisp)
    elif driveType == 'betaCrank':
        zPist, zp1Pist, zp2Pist, phiPist = _sliderCrankKinematics(thetaRad, rPist, lPist)
        zDisp, zp1Disp, zp2Disp, phiDisp = _sliderCrankKinematics(thetaDispRad, rDisp, lDisp)
    elif driveType == 'rhombic':
        if rhombicOffset > 0.0:
            zPist, zp1Pist, zp2Pist, phiPist = _rhombicKinematics(thetaRad, rPist, lPist, rhombicOffset, False)
            zDisp, zp1Disp, zp2Disp, phiDisp = _rhombicKinematics(thetaRad, rDisp, lDisp, rhombicOffset, True)
        else:
            zPist, zp1Pist, zp2Pist, phiPist = _sliderCrankKinematics(thetaRad, rPist, lPist)
            zDisp, zp1Disp, zp2Disp, phiDisp = _sliderCrankKinematics(thetaDispRad, rDisp, lDisp)
    else:
        raise ValueError('Unsupported DRIVE_TYPE: %s' % (driveType))

    #tabulated z(theta) (the CFD motion) replaces the analytical one, rod angle measured from the table's TDC
    pistTable = _tableFor(motionTables, 'pist')
    if pistTable is not None:
        zPist, zp1Pist, zp2Pist, tdcPist = _periodicTable(pistTable[0], pistTable[1], thetaDeg)
        phiPist = _rodAngle(driveType, thetaDeg - tdcPist, rPist, lPist)
    dispTable = _tableFor(motionTables, 'disp')
    if dispTable is not None:
        zDisp, zp1Disp, zp2Disp, tdcDisp = _periodicTable(dispTable[0], dispTable[1], thetaDeg)
        phiDisp = _rodAngle(driveType, thetaDeg - tdcDisp, rDisp, lDisp)

    if nPts >= 2:
        alpha = np.gradient(omega, time)
    else:
        alpha = np.zeros(nPts)

    azPist = (omega ** 2) * zp2Pist + alpha * zp1Pist
    azDisp = (omega ** 2) * zp2Disp + alpha * zp1Disp

    #force the body exerts on its rod: gas force minus the inertia force
    fRodPist = fPist - mPist * azPist
    fRodDisp = fDisp - mDisp * azDisp

    #conrod inertia (1/3 reciprocating at small end, 2/3 rotating centrifugal at crankpin)
    mRecip = mConrod / 3.0
    mRot = 2.0 * mConrod / 3.0
    fConrodPistZ = -mRecip * azPist + mRot * (omega ** 2) * rPist * np.cos(thetaRad)
    fConrodPistX = mRot * (omega ** 2) * rPist * np.sin(thetaRad)

    if driveType in ('scotchYoke', 'rhombic'):
        #scotchYoke has phi=0, rhombic twin rods cancel the net crosshead side thrust
        fxPist = np.zeros(nPts)
        fxDisp = np.zeros(nPts)
    else:
        fxPist = fRodPist * np.tan(phiPist)
        fxDisp = fRodDisp * np.tan(phiDisp)

    #crankPin: resultant of both rods plus conrod inertia on the crank
    fxCrank = fxPist + fxDisp + fConrodPistX
    fzCrank = fRodPist + fRodDisp + fConrodPistZ

    #gas torque from the gas forces (compared to the CFD torqueGas), total torque includes the inertia
    torqueGasCalc = fPist * zp1Pist + fDisp * zp1Disp
    torqueTotalCalc = fRodPist * zp1Pist + fRodDisp * zp1Disp
    torqueResidual = torqueGas - torqueGasCalc

    print('\t\tDrive: %s, points: %d, max |torqueResidual|: %.3e N*m' % (
        driveType, nPts, float(np.max(np.abs(torqueResidual))) if nPts > 0 else 0.0))

    if outCsv:
        csvDir = os.path.dirname(outCsv)
        if csvDir:
            os.makedirs(csvDir, exist_ok=True)
        with open(outCsv, 'w', newline='') as f:
            writer = csv.writer(f)
            writer.writerow([
                'thetaDeg', 'time', 'omega', 'z_pist', 'z_disp', 'a_z_pist', 'a_z_disp',
                'F_rod_pist', 'F_rod_disp',
                'pistonPin_Fx', 'pistonPin_Fy', 'pistonPin_Fz',
                'dispPin_Fx', 'dispPin_Fy', 'dispPin_Fz',
                'crankPin_Fx', 'crankPin_Fy', 'crankPin_Fz',
                'torqueGasCalc', 'torqueTotalCalc', 'torqueResidual'
            ])
            for i in range(nPts):
                writer.writerow([
                    float(thetaDeg[i]), float(time[i]), float(omega[i]),
                    float(zPist[i]), float(zDisp[i]), float(azPist[i]), float(azDisp[i]),
                    float(fRodPist[i]), float(fRodDisp[i]),
                    float(fxPist[i]), 0.0, float(fRodPist[i]),
                    float(fxDisp[i]), 0.0, float(fRodDisp[i]),
                    float(fxCrank[i]), 0.0, float(fzCrank[i]),
                    float(torqueGasCalc[i]), float(torqueTotalCalc[i]), float(torqueResidual[i])
                ])

    results = {}
    phiPistDeg = np.rad2deg(phiPist)
    phiDispDeg = np.rad2deg(phiDisp)
    for i in range(nPts):
        key = float(thetaDeg[i])
        results[key] = {
            'time': float(time[i]),
            'omega': float(omega[i]),
            'alpha': float(alpha[i]),
            'z': float(zPist[i]),
            'z_disp': float(zDisp[i]),
            'a_z': float(azPist[i]),
            'a_z_disp': float(azDisp[i]),
            'phiDeg': float(phiPistDeg[i]),
            'phiDispDeg': float(phiDispDeg[i]),
            'F_rod': float(fRodPist[i]),
            'F_rod_disp': float(fRodDisp[i]),
            'torqueGasCalc': float(torqueGasCalc[i]),
            'torqueTotalCalc': float(torqueTotalCalc[i]),
            'torqueResidual': float(torqueResidual[i]),
            'pinLoads': {
                'pistonPin': (float(fxPist[i]), 0.0, float(fRodPist[i])),
                'dispPin': (float(fxDisp[i]), 0.0, float(fRodDisp[i])),
                'crankPin': (float(fxCrank[i]), 0.0, float(fzCrank[i])),
            },
        }
    return results
