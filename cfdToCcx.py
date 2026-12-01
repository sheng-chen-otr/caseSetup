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

#openfoam postProcessing parser and load-case selector for feaSetup

import csv
import os
import re

import numpy as np

import kinematics


#extract scalar string from setupCore list-of-strings or scalar value
def _cfgStr(cfg, key, default=''):
    if cfg is None or key not in cfg:
        return default
    val = cfg[key]
    if isinstance(val, (list, tuple)):
        return ' '.join(str(v) for v in val).strip() or default
    return str(val).strip()


#extract float from setupCore list-of-strings or scalar value
def _cfgFloat(cfg, key, default=0.0):
    raw = _cfgStr(cfg, key, '')
    if raw == '':
        return float(default)
    return float(raw.split()[0])


#extract list of floats from setupCore list-of-strings, comma string, or scalar
def _cfgFloatList(cfg, key, default=None):
    if cfg is None or key not in cfg:
        return list(default) if default is not None else []
    val = cfg[key]
    if isinstance(val, (list, tuple)):
        tokens = []
        for item in val:
            tokens.extend(str(item).replace(',', ' ').split())
    else:
        tokens = str(val).replace(',', ' ').split()
    return [float(t) for t in tokens if t != '']


#strip openfoam parentheses and parse float tokens from a data line
def _parseNumericLine(line):
    clean = line.replace('(', ' ').replace(')', ' ')
    parts = clean.split()
    return [float(p) for p in parts]


#normalize real openfoam crank.dat column aliases (theta, F_piston, F_displacer)
def _aliasCrankColumns(out):
    if 'thetaDeg' not in out and 'theta' in out:
        out['thetaDeg'] = out['theta']
    if 'F_pist' not in out:
        for k in list(out.keys()):
            low = k.lower()
            if low.startswith('f_') and 'pist' in low:
                out['F_pist'] = out[k]
                break
    if 'F_disp' not in out:
        for k in list(out.keys()):
            low = k.lower()
            if low.startswith('f_') and 'disp' in low:
                out['F_disp'] = out[k]
                break
    return out


#parse openfoam crank.dat into dict of 1d numpy arrays
def parseCrankDat(crankPath):
    defaultCols = ['time', 'thetaDeg', 'omega', 'F_disp', 'F_pist', 'torqueGas', 'torqueLoad']
    headerCols = None
    rows = []

    with open(crankPath, 'r') as f:
        for raw in f:
            line = raw.strip()
            if not line:
                continue
            if line.startswith('#'):
                tokens = line.lstrip('#').strip().split()
                if len(tokens) >= 2 and tokens[0].lower() == 'time':
                    tokens[0] = 'time'
                    headerCols = tokens
                continue
            rows.append(_parseNumericLine(line))

    if len(rows) == 0:
        cols = headerCols if headerCols is not None else defaultCols
        return _aliasCrankColumns({c: np.zeros(0, dtype=float) for c in cols})

    data = np.asarray(rows, dtype=float)
    nCols = data.shape[1]
    if headerCols is not None and len(headerCols) == nCols:
        cols = headerCols
    elif nCols == len(defaultCols):
        cols = defaultCols
    else:
        cols = defaultCols[:nCols] + ['col_%d' % i for i in range(len(defaultCols), nCols)]

    return _aliasCrankColumns({cols[i]: data[:, i] for i in range(nCols)})


#parse openfoam surfaceFieldValue.dat (e.g. areaAverage(p)) and capture column headers
def parseSurfaceFieldValue(sfvPath):
    headerCols = None
    rows = []
    with open(sfvPath, 'r') as f:
        for raw in f:
            line = raw.strip()
            if not line:
                continue
            if line.startswith('#'):
                tokens = line.lstrip('#').strip().split()
                if len(tokens) >= 2 and tokens[0].lower() == 'time':
                    headerCols = tokens
                continue
            rows.append(_parseNumericLine(line))

    if len(rows) == 0:
        return {'time': np.zeros(0, dtype=float), 'value': np.zeros(0, dtype=float), 'columns': headerCols or []}

    data = np.asarray(rows, dtype=float)
    if data.shape[1] == 2:
        return {'time': data[:, 0], 'value': data[:, 1], 'columns': headerCols or []}
    return {'time': data[:, 0], 'value': data[:, 1:], 'columns': headerCols or []}


#select the pressure column index (0-based in value array) from surfaceFieldValue headers, or None if non-pressure
def _pressureColIndex(columns):
    if not columns or len(columns) < 2:
        return 0
    valCols = columns[1:]
    for idx, col in enumerate(valCols):
        low = col.lower()
        if '(p)' in low or low == 'p' or low.endswith('_p') or low.startswith('p_'):
            return idx
    return None


#parse openfoam forces force.dat (ESI v2412 total/pressure/viscous) or legacy forces.dat
def parseForcesDat(forcesPath):
    headerCols = None
    rows = []
    with open(forcesPath, 'r') as f:
        for raw in f:
            line = raw.strip()
            if not line:
                continue
            if line.startswith('#'):
                tokens = line.lstrip('#').strip().split()
                if len(tokens) >= 4 and tokens[0].lower() == 'time':
                    headerCols = [t.lower() for t in tokens]
                continue
            rows.append(_parseNumericLine(line))

    if len(rows) == 0:
        emptyVec = np.zeros((0, 3), dtype=float)
        return {
            'time': np.zeros(0, dtype=float),
            'pressure': emptyVec,
            'viscous': emptyVec,
            'total': emptyVec,
        }

    data = np.asarray(rows, dtype=float)
    time = data[:, 0]
    nCols = data.shape[1]

    #ESI OpenFOAM v2012+/v2412 force.dat: Time total_x total_y total_z pressure_x ... viscous_x ...
    hasTotalFirst = (
        headerCols is not None
        and len(headerCols) >= 4
        and ('total' in headerCols[1] or headerCols[1] == 'total_x')
    )
    if hasTotalFirst:
        total = data[:, 1:4] if nCols >= 4 else np.zeros((len(time), 3), dtype=float)
        pressure = data[:, 4:7] if nCols >= 7 else np.zeros((len(time), 3), dtype=float)
        viscous = data[:, 7:10] if nCols >= 10 else np.zeros((len(time), 3), dtype=float)
    else:
        pressure = data[:, 1:4] if nCols >= 4 else np.zeros((len(time), 3), dtype=float)
        viscous = data[:, 4:7] if nCols >= 7 else np.zeros((len(time), 3), dtype=float)
        porous = data[:, 7:10] if nCols >= 10 else np.zeros((len(time), 3), dtype=float)
        total = pressure + viscous + porous

    return {
        'time': time,
        'pressure': pressure,
        'viscous': viscous,
        'total': total,
    }


#sort key for openfoam restart directories (<startTime>/<file>.dat)
def _restartSortKey(path):
    parent = os.path.basename(os.path.dirname(path))
    try:
        tStart = float(parent)
    except ValueError:
        tStart = 0.0
    return (tStart, os.path.getmtime(path), path)


#merge multiple parsed dict-of-arrays time series in restart order, keeping strictly increasing times
def _mergeTimeSeries(seriesList):
    valid = [s for s in seriesList if len(s.get('time', [])) > 0]
    if not valid:
        return seriesList[0] if seriesList else {'time': np.zeros(0, dtype=float)}

    #clip overlapping times from earlier restarts before stacking
    clipped = []
    for s in valid:
        t0 = float(s['time'][0])
        newClipped = []
        for prev in clipped:
            mask = prev['time'] < t0 - 1e-12
            if np.any(mask):
                newClipped.append({
                    k: (np.asarray(v)[mask] if k != 'columns' else v)
                    for k, v in prev.items()
                })
        newClipped.append(s)
        clipped = newClipped

    keys = list(clipped[-1].keys())
    merged = {}
    for k in keys:
        if k == 'columns':
            merged[k] = clipped[-1][k]
        elif all(k in s for s in clipped):
            merged[k] = np.concatenate([np.asarray(s[k]) for s in clipped], axis=0)

    #drop duplicate or near-identical timestamps so np.gradient(omega, time) never spikes
    t = merged['time']
    if len(t) > 1:
        keep = np.ones(len(t), dtype=bool)
        keep[1:] = np.diff(t) > 1e-12
        if not np.all(keep):
            merged = {k: (v[keep] if k != 'columns' else v) for k, v in merged.items()}
    return merged


#discover postProcessing crank, surfaceFieldValue, and forces files across restarts
def _discoverPostFiles(cfdDir):
    searchRoot = os.path.join(cfdDir, 'postProcessing')
    if not os.path.isdir(searchRoot):
        searchRoot = cfdDir

    crankPaths = []
    sfvPaths = {}
    forcesPaths = {}

    for root, _, files in os.walk(searchRoot):
        for fname in sorted(files):
            fullPath = os.path.join(root, fname)
            if fname == 'crank.dat':
                crankPaths.append(fullPath)
            elif fname in ('surfaceFieldValue.dat', 'areaAverage(p).dat') or 'surfaceFieldValue' in fname:
                rel = os.path.relpath(root, searchRoot)
                parts = [p for p in rel.split(os.sep) if p not in ('.', '')]
                pid = parts[0] if len(parts) > 0 else 'p_mean'
                sfvPaths.setdefault(pid, []).append(fullPath)
            elif fname in ('force.dat', 'forces.dat'):
                rel = os.path.relpath(root, searchRoot)
                parts = [p for p in rel.split(os.sep) if p not in ('.', '')]
                name = parts[0] if len(parts) > 0 else 'forces'
                forcesPaths.setdefault(name, []).append(fullPath)

    crankPaths.sort(key=_restartSortKey)
    for k in sfvPaths:
        sfvPaths[k].sort(key=_restartSortKey)
    for k in forcesPaths:
        forcesPaths[k].sort(key=_restartSortKey)

    return crankPaths, sfvPaths, forcesPaths


#write loadsSummary.csv and print concise summary table
def _writeSummary(loadCases, outDir):
    os.makedirs(outDir, exist_ok=True)
    summaryPath = os.path.join(outDir, 'loadsSummary.csv')

    pidKeys = []
    for lc in loadCases:
        for pid in lc['pressures']:
            if pid not in pidKeys:
                pidKeys.append(pid)

    header = [
        'name', 'thetaDeg', 'accelZ',
        'pistonPin_Fx', 'pistonPin_Fy', 'pistonPin_Fz',
        'dispPin_Fx', 'dispPin_Fy', 'dispPin_Fz',
        'crankPin_Fx', 'crankPin_Fy', 'crankPin_Fz',
    ] + ['p_' + pid for pid in pidKeys]

    with open(summaryPath, 'w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(header)
        for lc in loadCases:
            pins = lc['pinLoads']
            pPin = pins.get('pistonPin', (0.0, 0.0, 0.0))
            dPin = pins.get('dispPin', (0.0, 0.0, 0.0))
            cPin = pins.get('crankPin', (0.0, 0.0, 0.0))
            row = [
                lc['name'], lc['thetaDeg'], lc['accelZ'],
                pPin[0], pPin[1], pPin[2],
                dPin[0], dPin[1], dPin[2],
                cPin[0], cPin[1], cPin[2],
            ] + [lc['pressures'].get(pid, 0.0) for pid in pidKeys]
            writer.writerow(row)

    print('\t\tLoad cases summary (%d cases):' % (len(loadCases)))
    print('\t\t%-14s %9s %11s %12s %12s' % ('Name', 'Theta[deg]', 'az[m/s2]', 'F_pistPin_z', 'MaxP[Pa]'))
    for lc in loadCases:
        pPin = lc['pinLoads'].get('pistonPin', (0.0, 0.0, 0.0))
        maxP = max(lc['pressures'].values()) if len(lc['pressures']) > 0 else 0.0
        print('\t\t%-14s %9.2f %11.2f %12.2f %12.1f' % (
            lc['name'], lc['thetaDeg'], lc['accelZ'], pPin[2], maxP))


#read an openfoam (theta dz) crank table file into (thetaArr, zArr)
def _readOpenFoamCrankTable(path):
    with open(path, 'r') as f:
        text = f.read()
    #strip C/C++ comments so header comments never match numeric pairs
    text = re.sub(r'/\*.*?\*/', '', text, flags=re.DOTALL)
    text = re.sub(r'//.*', '', text)
    pairs = re.findall(r'\(\s*([-0-9.eE+]+)\s+([-0-9.eE+]+)\s*\)', text)
    if not pairs:
        return None
    arr = np.asarray([[float(a), float(b)] for a, b in pairs], dtype=float)
    return (arr[:, 0], arr[:, 1])


#resolve a motion file token against cwd or cfdDir
def _resolveMotionPath(token, cfdDir):
    for cand in (token, os.path.join(cfdDir, token), os.path.join(cfdDir, 'constant', 'tables', token)):
        if cand and os.path.exists(cand):
            return cand
    raise FileNotFoundError('MOTION_FILE not found: %s' % (token))


#load optional motion table (3-column csv/dat or openfoam constant/tables/*Crank files)
def _loadMotionTable(motionFile, cfdDir):
    if not motionFile:
        return None

    tokens = [t for t in motionFile.replace(',', ' ').split() if t]
    if not tokens:
        return None

    #single directory containing OpenFOAM *Crank tables
    if len(tokens) == 1:
        resolved = _resolveMotionPath(tokens[0], cfdDir)
        if os.path.isdir(resolved):
            tables = {}
            for fname in sorted(os.listdir(resolved)):
                fpath = os.path.join(resolved, fname)
                if not os.path.isfile(fpath):
                    continue
                low = fname.lower()
                if 'pist' in low and 'crank' in low:
                    tables['pist'] = _readOpenFoamCrankTable(fpath)
                elif 'disp' in low and 'crank' in low:
                    tables['disp'] = _readOpenFoamCrankTable(fpath)
            return tables if tables else None

        #check OpenFOAM 2-column (theta dz) format first
        ofTab = _readOpenFoamCrankTable(resolved)
        if ofTab is not None:
            return {'pist': ofTab}

        #3-column whitespace/csv format: thetaDeg zPist zDisp
        rows = []
        with open(resolved, 'r') as f:
            for raw in f:
                line = raw.strip()
                if not line or line.startswith('#'):
                    continue
                try:
                    vals = [float(p) for p in line.replace(',', ' ').split()]
                except ValueError:
                    continue
                if len(vals) >= 3:
                    rows.append(vals[:3])
        if not rows:
            return None
        arr = np.asarray(rows, dtype=float)
        return {'thetaDeg': arr[:, 0], 'zPist': arr[:, 1], 'zDisp': arr[:, 2]}

    #two tokens: piston table and displacer table
    tables = {}
    for idx, tok in enumerate(tokens[:2]):
        resolved = _resolveMotionPath(tok, cfdDir)
        tab = _readOpenFoamCrankTable(resolved)
        if tab is None:
            raise ValueError('Could not parse OpenFOAM crank table: %s' % (resolved))
        low = os.path.basename(resolved).lower()
        if 'disp' in low and 'disp' not in tables:
            tables['disp'] = tab
        elif 'pist' in low and 'pist' not in tables:
            tables['pist'] = tab
        else:
            tables['pist' if idx == 0 else 'disp'] = tab
    return tables if tables else None


#build loadCase dict at sample index i
def _buildLoadCase(name, i, thetaDeg, pressuresInterp, kinByTheta, forcesInterp=None):
    th = float(thetaDeg[i])
    kin = kinByTheta[th]
    pressures = {pid: float(arr[i]) for pid, arr in pressuresInterp.items()}
    pinLoads = dict(kin['pinLoads'])
    if forcesInterp:
        for fName, fArr in forcesInterp.items():
            key = fName if fName not in pinLoads else ('cfd_' + fName)
            pinLoads[key] = (float(fArr[i, 0]), float(fArr[i, 1]), float(fArr[i, 2]))
    return {
        'name': name,
        'thetaDeg': th,
        'pressures': pressures,
        'accelZ': float(kin['a_z']),
        'accelZDisp': float(kin.get('a_z_disp', 0.0)),
        'pinLoads': pinLoads,
    }


#extract CFD and kinematic load cases according to loadCfg MODE
def extractCfdLoads(cfdDir, loadCfg, kinCfg, outDir='.'):
    print('\n\tExtracting CFD and kinematic loads...')
    mode = _cfgStr(loadCfg, 'MODE', 'autoCritical')
    refPressure = _cfgFloat(loadCfg, 'REF_PRESSURE', 0.0)

    if mode == 'manual':
        manualTheta = _cfgFloat(loadCfg, 'MANUAL_THETA', 0.0)
        manualAz = _cfgFloat(loadCfg, 'MANUAL_ACCEL_Z', 0.0)
        loadCases = [{
            'name': 'manual',
            'thetaDeg': manualTheta,
            'pressures': {},
            'accelZ': manualAz,
            'accelZDisp': manualAz,
            'pinLoads': {},
        }]
        _writeSummary(loadCases, outDir)
        return loadCases

    if not cfdDir or not os.path.isdir(cfdDir):
        raise FileNotFoundError('CFD directory not found: %s' % (str(cfdDir)))

    crankPaths, sfvPaths, forcesPaths = _discoverPostFiles(cfdDir)
    if not crankPaths:
        raise FileNotFoundError('crank.dat not found under %s' % (cfdDir))

    crankData = _aliasCrankColumns(_mergeTimeSeries([parseCrankDat(p) for p in crankPaths]))
    time = np.asarray(crankData['time'], dtype=float)
    thetaDeg = np.asarray(crankData['thetaDeg'], dtype=float)
    nPts = len(thetaDeg)
    if nPts == 0:
        raise ValueError('crank.dat contains no data rows under %s' % (cfdDir))

    #unwrap wrapped [0, 360) crank angles so multi-cycle keys stay unique
    if nPts > 1 and np.any(np.diff(thetaDeg) < -180.0):
        thetaDeg = np.rad2deg(np.unwrap(np.deg2rad(thetaDeg)))
        crankData['thetaDeg'] = thetaDeg

    forcesInterp = {}
    for fName, fPathList in forcesPaths.items():
        fData = _mergeTimeSeries([parseForcesDat(p) for p in fPathList])
        if len(fData['time']) > 0:
            tot = fData['total']
            interpVec = np.column_stack([
                np.interp(time, fData['time'], tot[:, c]) for c in range(3)
            ])
            forcesInterp[fName] = interpVec

    motionFile = _cfgStr(kinCfg, 'MOTION_FILE', '')
    motionTables = _loadMotionTable(motionFile, cfdDir)
    kinOutCsv = os.path.join(outDir, 'kinematicLoads.csv')
    kinByTheta = kinematics.solveKinematics(crankData, motionTables, kinCfg, outCsv=kinOutCsv)

    pressuresInterp = {}
    for pid, sfvPathList in sfvPaths.items():
        sfv = _mergeTimeSeries([parseSurfaceFieldValue(p) for p in sfvPathList])
        pCol = _pressureColIndex(sfv.get('columns', []))
        if pCol is None:
            continue
        if len(sfv['time']) > 0:
            val = np.asarray(sfv['value'], dtype=float)
            if val.ndim > 1:
                val = val[:, pCol]
            pressuresInterp[pid] = np.interp(time, sfv['time'], val) - refPressure
        else:
            pressuresInterp[pid] = np.zeros(nPts, dtype=float)

    #restrict selection window to the last 360 deg cycle when multi-cycle data is present
    if nPts > 1 and (thetaDeg[-1] - thetaDeg[0]) > 360.0 + 1e-6:
        winMask = thetaDeg >= (thetaDeg[-1] - 360.0 - 1e-9)
        winIdx = np.nonzero(winMask)[0]
    else:
        winIdx = np.arange(nPts)

    thetaWin = thetaDeg[winIdx]
    loadCases = []

    if mode == 'autoCritical':
        #order pressure PIDs using PRESSURE_PIDS if specified
        prefPids = []
        rawPref = loadCfg.get('PRESSURE_PIDS', [])
        if isinstance(rawPref, (list, tuple)):
            for item in rawPref:
                prefPids.extend(str(item).replace(',', ' ').split())
        else:
            prefPids = str(rawPref).replace(',', ' ').split()
        orderedPids = [p for p in prefPids if p in pressuresInterp]
        for p in pressuresInterp:
            if p not in orderedPids:
                orderedPids.append(p)

        if len(orderedPids) > 0:
            pStack = np.vstack([pressuresInterp[p][winIdx] for p in orderedPids])
            pPrimary = np.max(pStack, axis=0)
        else:
            pPrimary = np.abs(np.asarray(crankData.get('F_pist', np.zeros(nPts)), dtype=float)[winIdx])

        #use cross-face differential p1 - p2 when >= 2 pressure patches exist
        if len(orderedPids) >= 2:
            dp = pressuresInterp[orderedPids[0]][winIdx] - pressuresInterp[orderedPids[1]][winIdx]
        else:
            dp = np.gradient(pPrimary, thetaWin) if len(thetaWin) >= 2 else np.zeros(len(thetaWin))
        thetaMod = np.mod(thetaWin, 360.0)
        distTdc = np.minimum(thetaMod, 360.0 - thetaMod)
        distBdc = np.abs(thetaMod - 180.0)
        fRodMag = np.array([
            abs(kinByTheta[float(th)]['F_rod']) + abs(kinByTheta[float(th)]['F_rod_disp'])
            for th in thetaWin
        ])

        criticalIndices = [
            ('peak_p', int(winIdx[int(np.argmax(pPrimary))])),
            ('max_dp_pos', int(winIdx[int(np.argmax(dp))])),
            ('max_dp_neg', int(winIdx[int(np.argmin(dp))])),
            ('TDC', int(winIdx[int(np.argmin(distTdc))])),
            ('BDC', int(winIdx[int(np.argmin(distBdc))])),
            ('peak_rod', int(winIdx[int(np.argmax(fRodMag))])),
        ]
        for name, idx in criticalIndices:
            loadCases.append(_buildLoadCase(name, idx, thetaDeg, pressuresInterp, kinByTheta, forcesInterp))

    elif mode == 'angles':
        targets = _cfgFloatList(loadCfg, 'ANGLES', [0.0, 90.0, 180.0, 270.0])
        for target in targets:
            diff = np.abs(np.mod(thetaWin - target + 180.0, 360.0) - 180.0)
            idx = int(winIdx[int(np.argmin(diff))])
            name = 'angle_%g' % (target)
            loadCases.append(_buildLoadCase(name, idx, thetaDeg, pressuresInterp, kinByTheta, forcesInterp))

    elif mode == 'sweep':
        step = _cfgFloat(loadCfg, 'SWEEP_STEP', 30.0)
        if step <= 0.0:
            raise ValueError('SWEEP_STEP must be positive')
        targets = np.arange(0.0, 360.0, step)
        for target in targets:
            diff = np.abs(np.mod(thetaWin - target + 180.0, 360.0) - 180.0)
            idx = int(winIdx[int(np.argmin(diff))])
            name = 'sweep_%g' % (target)
            loadCases.append(_buildLoadCase(name, idx, thetaDeg, pressuresInterp, kinByTheta, forcesInterp))

    else:
        raise ValueError('Unsupported MODE: %s' % (mode))

    _writeSummary(loadCases, outDir)
    return loadCases
