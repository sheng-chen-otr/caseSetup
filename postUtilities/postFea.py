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

#post-processing of a CalculiX FEA case (feaSetup.py): parses master.dat (reaction forces),
#master.vtu / master.*.vtu (von Mises stress, displacement, temperature), meshInfo.json and
#feaSetup, writes summary.csv (key,value rows) for gsheetFea.py.
#usage (in the case directory): python3 postFea.py [case ...] [--gsheet]

import argparse
import configparser
import csv
import datetime
import glob
import json
import math
import os
import re
import sys
import time
import xml.etree.ElementTree as ET

import numpy as np

#standard column order for summary.csv and a fresh Google Sheet
FIXED_KEYS = [
    'JOB', 'NAME', 'DESCRIPTION', 'RUN_DATE', 'MESH_TIME', 'SOLVE_TIME', 'POST_TIME',
    'ANALYSIS_TYPE', 'NUM_NODES', 'NUM_ELEMENTS', 'NUM_STEPS',
    'MAX_MISES_MPA', 'MAX_DISP_MM', 'MIN_TEMP', 'MAX_TEMP',
    'RF_X', 'RF_Y', 'RF_Z', 'RF_MAG', 'COMMENTS',
]


def parseArgs(argv=None):
    parser = argparse.ArgumentParser(prog='postFea', description='Post-process CalculiX FEA case(s) and write summary.csv')
    parser.add_argument('cases', nargs='*', default=['.'], help='case directories (default: current directory)')
    parser.add_argument('--gsheet', action='store_true', help='push the summary to the database gsheet (gsheetFea.py)')
    return parser.parse_args(argv)


def jobAndCase(caseDir):
    #<job>/CASES/<case> -> (job, case); a case outside CASES goes under its own name
    caseDir = os.path.abspath(caseDir)
    case = os.path.basename(caseDir)
    if os.path.basename(os.path.dirname(caseDir)) == 'CASES':
        return os.path.basename(os.path.dirname(os.path.dirname(caseDir))), case
    return '', case


def readFeaSetup(caseDir):
    #reads feaSetup config if present
    path = os.path.join(caseDir, 'feaSetup')
    cfg = configparser.ConfigParser()
    cfg.optionxform = str
    if os.path.isfile(path):
        with open(path, 'r') as f:
            cfg.read_file(f)
    return cfg


def readMeshInfo(caseDir):
    #reads meshInfo.json sidecar if present
    path = os.path.join(caseDir, 'meshInfo.json')
    if not os.path.isfile(path):
        return {}
    try:
        with open(path, 'r') as f:
            payload = json.load(f)
        if isinstance(payload, dict) and 'meshInfo' in payload:
            info = dict(payload['meshInfo']) if isinstance(payload['meshInfo'], dict) else {}
            if 'meshTimeSec' in payload:
                info['meshTimeSec'] = payload['meshTimeSec']
            return info
        return payload if isinstance(payload, dict) else {}
    except (ValueError, OSError):
        return {}


def parseReactionForces(datPath):
    #parses *NODE PRINT RF TOTALS=YES blocks from master.dat (ignoring PT_BOLT_* pretension sets)
    #returns list of dicts: [{'step': int, 'time': float, 'fx': float, 'fy': float, 'fz': float}, ...]
    if not os.path.isfile(datPath):
        return []
    blocks = []
    inBlock = False
    curTime = 0.0
    curStep = 0
    with open(datPath, 'r', errors='replace') as f:
        for line in f:
            low = line.lower()
            if 'forces (fx,fy,fz)' in low:
                if 'for set pt_bolt_' in low:
                    inBlock = False
                    continue
                inBlock = True
                curStep += 1
                m = re.search(r'time\s+([0-9eE.+\-]+)', low)
                curTime = float(m.group(1)) if m else float(curStep)
                continue
            if inBlock and 'total force' in low:
                #next non-empty line has fx fy fz
                for nextLine in f:
                    parts = nextLine.strip().split()
                    if len(parts) >= 3:
                        try:
                            fx, fy, fz = float(parts[0]), float(parts[1]), float(parts[2])
                            blocks.append({'step': curStep, 'time': curTime, 'fx': fx, 'fy': fy, 'fz': fz})
                        except ValueError:
                            pass
                        break
                inBlock = False
    return blocks


def parseBoltForces(datPath):
    #parses *NODE PRINT U and RF blocks for PT_BOLT_<name> pretension nodes from master.dat
    #returns {boltName: [{'time': float, 'u1': float or None, 'rf1': float or None}, ...]}
    if not os.path.isfile(datPath):
        return {}
    hdrRe = re.compile(
        r'^\s*(displacements\s*\(vx,vy,vz\)|forces\s*\(fx,fy,fz\))\s+for\s+set\s+PT_BOLT_(\S+)\s+and\s+time\s+([0-9eE.+\-]+)',
        re.IGNORECASE,
    )
    bolts = {}
    with open(datPath, 'r', errors='replace') as f:
        for line in f:
            m = hdrRe.match(line)
            if not m:
                continue
            kind = 'u1' if m.group(1).lower().startswith('displacements') else 'rf1'
            boltName = m.group(2)
            tVal = float(m.group(3))
            val = None
            for nextLine in f:
                parts = nextLine.strip().split()
                if not parts:
                    continue
                if len(parts) >= 2:
                    try:
                        int(parts[0])
                        val = float(parts[1])
                    except ValueError:
                        val = None
                break
            if val is None:
                continue
            entries = bolts.setdefault(boltName, [])
            if entries and abs(entries[-1]['time'] - tVal) < 1e-12 and entries[-1][kind] is None:
                entries[-1][kind] = val
            else:
                rec = {'time': tVal, 'u1': None, 'rf1': None}
                rec[kind] = val
                entries.append(rec)
    return bolts


def findVtuFiles(caseDir):
    #finds .vtu files produced by ccx2paraview: master.vtu or master.<inc>.vtu
    pvdPath = os.path.join(caseDir, 'master.pvd')
    if os.path.isfile(pvdPath):
        vtuFiles = []
        try:
            tree = ET.parse(pvdPath)
            for ds in tree.findall('.//DataSet'):
                fname = ds.attrib.get('file', '')
                if fname:
                    full = fname if os.path.isabs(fname) else os.path.join(caseDir, fname)
                    if os.path.isfile(full):
                        vtuFiles.append(full)
        except ET.ParseError:
            vtuFiles = []
        if vtuFiles:
            return vtuFiles

    single = os.path.join(caseDir, 'master.vtu')
    if os.path.isfile(single):
        return [single]

    numbered = sorted(glob.glob(os.path.join(caseDir, 'master.*.vtu')), key=_vtuSortKey)
    if numbered:
        return numbered

    anyVtu = sorted(glob.glob(os.path.join(caseDir, '*.vtu')), key=_vtuSortKey)
    return anyVtu


def _vtuSortKey(path):
    base = os.path.basename(path)
    nums = re.findall(r'\d+', base)
    return (int(nums[-1]) if nums else 0, base)


def _parseAsciiDataArray(elem):
    #parses an ASCII VTU DataArray into a 1D or 2D numpy array
    text = (elem.text or '').strip()
    if not text:
        return None
    try:
        vals = np.fromstring(text, sep=' ', dtype=float)
    except ValueError:
        return None
    if vals.size == 0:
        return None
    nComp = int(elem.attrib.get('NumberOfComponents', '1'))
    if nComp > 1 and vals.size % nComp == 0:
        return vals.reshape((-1, nComp))
    return vals


def _computeVonMises(stress):
    #stress: (N, 6) array [sxx, syy, szz, sxy, syz, szx]
    if stress.ndim != 2 or stress.shape[1] < 6:
        return None
    sxx, syy, szz = stress[:, 0], stress[:, 1], stress[:, 2]
    sxy, syz, szx = stress[:, 3], stress[:, 4], stress[:, 5]
    return np.sqrt(0.5 * ((sxx - syy) ** 2 + (syy - szz) ** 2 + (szz - sxx) ** 2)
                   + 3.0 * (sxy ** 2 + syz ** 2 + szx ** 2))


def readVtuStats(vtuPath):
    #extracts basic field extrema from an ASCII VTU file (or via meshio/vtk if binary)
    stats = {}
    if not os.path.isfile(vtuPath):
        return stats
    try:
        tree = ET.parse(vtuPath)
        root = tree.getroot()
    except ET.ParseError:
        return _readVtuStatsMeshio(vtuPath)

    piece = root.find('.//Piece')
    if piece is not None:
        if 'NumberOfPoints' in piece.attrib:
            stats['numNodes'] = int(piece.attrib['NumberOfPoints'])
        if 'NumberOfCells' in piece.attrib:
            stats['numElements'] = int(piece.attrib['NumberOfCells'])

    pointData = root.find('.//PointData')
    if pointData is None:
        return stats

    hasBinary = any(da.attrib.get('format', 'ascii').lower() != 'ascii'
                    for da in pointData.findall('DataArray'))
    if hasBinary:
        meshioStats = _readVtuStatsMeshio(vtuPath)
        stats.update(meshioStats)
        #fallback: VTK XML writers (including ccx2paraview) store RangeMin/RangeMax on each DataArray
        for da in pointData.findall('DataArray'):
            name = da.attrib.get('Name', '')
            rMin = da.attrib.get('RangeMin')
            rMax = da.attrib.get('RangeMax')
            try:
                if name == 'U' and 'maxDisp' not in stats and rMax is not None:
                    stats['maxDisp'] = float(rMax)
                elif name in ('S_Mises', 'Mises', 'S_vonMises', 'vonMises') and 'maxMises' not in stats and rMax is not None:
                    stats['maxMises'] = float(rMax)
                elif name in ('T', 'NT', 'NDTEMP') and 'maxTemp' not in stats and rMin is not None and rMax is not None:
                    stats['minTemp'] = float(rMin)
                    stats['maxTemp'] = float(rMax)
            except ValueError:
                pass
        return stats

    arrays = {}
    for da in pointData.findall('DataArray'):
        name = da.attrib.get('Name', '')
        arr = _parseAsciiDataArray(da)
        if name and arr is not None:
            arrays[name] = arr

    return _extractStatsFromArrays(arrays, stats)


def _readVtuStatsMeshio(vtuPath):
    stats = {}
    try:
        import meshio
        mesh = meshio.read(vtuPath)
        stats['numNodes'] = len(mesh.points)
        stats['numElements'] = sum(len(cb.data) for cb in mesh.cells)
        arrays = {k: np.asarray(v, dtype=float) for k, v in mesh.point_data.items()}
        return _extractStatsFromArrays(arrays, stats)
    except Exception:
        return stats


def _extractStatsFromArrays(arrays, stats):
    #displacement magnitude
    if 'U' in arrays:
        u = arrays['U']
        if u.ndim == 2 and u.shape[1] >= 3:
            mag = np.linalg.norm(u[:, :3], axis=1)
        else:
            mag = np.abs(u)
        if mag.size:
            stats['maxDisp'] = float(np.nanmax(mag))

    #von Mises stress
    for misesKey in ('S_Mises', 'Mises', 'S_vonMises', 'vonMises'):
        if misesKey in arrays:
            m = arrays[misesKey]
            if m.size:
                stats['maxMises'] = float(np.nanmax(m))
                break
    if 'maxMises' not in stats and 'S' in arrays:
        vm = _computeVonMises(arrays['S'])
        if vm is not None and vm.size:
            stats['maxMises'] = float(np.nanmax(vm))

    #temperature
    for tempKey in ('T', 'NT', 'NDTEMP'):
        if tempKey in arrays:
            t = arrays[tempKey]
            if t.size:
                stats['minTemp'] = float(np.nanmin(t))
                stats['maxTemp'] = float(np.nanmax(t))
                break

    return stats


def _hours(seconds):
    return round(float(seconds) / 3600.0, 4) if seconds is not None else ''


def _runDate(caseDir):
    for fname in ('master.frd', 'master.dat', 'master.sta', 'mesh.inp'):
        p = os.path.join(caseDir, fname)
        if os.path.isfile(p):
            return datetime.datetime.fromtimestamp(os.path.getmtime(p)).strftime('%Y-%m-%d %H:%M')
    return ''


def _solveTimeSec(caseDir):
    #prefer .solveTimeSec written by submitCcx.sh / runCcx.sh; fallback to 'Total CalculiX Time:' in slurm-*.out
    sidecar = os.path.join(caseDir, '.solveTimeSec')
    if os.path.isfile(sidecar):
        try:
            return float(open(sidecar).read().strip())
        except (ValueError, OSError):
            pass
    logs = sorted(glob.glob(os.path.join(caseDir, 'slurm-*.out')), key=os.path.getmtime)
    for logPath in reversed(logs):
        try:
            text = open(logPath, 'r', errors='replace').read()
            m = re.findall(r'Total\s+CalculiX\s+Time:\s*([0-9.eE+-]+)', text)
            if m:
                return float(m[-1])
        except (ValueError, OSError):
            pass
    return None


def buildSummary(caseDir):
    #builds ordered summary dict for one FEA case
    tStart = time.time()
    caseDir = os.path.abspath(caseDir)
    job, name = jobAndCase(caseDir)
    cfg = readFeaSetup(caseDir)
    meshInfo = readMeshInfo(caseDir)

    description = ''
    if cfg.has_section('GENERAL'):
        description = (cfg['GENERAL'].get('CASEDESCRP', '') or cfg['GENERAL'].get('JOBDESCRP', '')).strip()
    if not description and cfg.has_section('TITLES'):
        description = cfg['TITLES'].get('CASEDESCRP', '').strip()

    analysisType = ''
    if cfg.has_section('SOLVER'):
        analysisType = cfg['SOLVER'].get('ANALYSIS_TYPE', '').strip()

    vtuFiles = findVtuFiles(caseDir)
    vtuStats = readVtuStats(vtuFiles[-1]) if vtuFiles else {}

    numNodes = vtuStats.get('numNodes', meshInfo.get('numNodes', ''))
    numElements = vtuStats.get('numElements', meshInfo.get('numElements', ''))

    rfBlocks = parseReactionForces(os.path.join(caseDir, 'master.dat'))
    rfX = rfY = rfZ = rfMag = ''
    if rfBlocks:
        last = rfBlocks[-1]
        rfX = round(last['fx'], 6)
        rfY = round(last['fy'], 6)
        rfZ = round(last['fz'], 6)
        rfMag = round(math.sqrt(last['fx'] ** 2 + last['fy'] ** 2 + last['fz'] ** 2), 6)

    #CalculiX solves in SI (Pa, m); convert to MPa and mm for the summary table
    maxMises = round(vtuStats['maxMises'] / 1e6, 6) if 'maxMises' in vtuStats else ''
    maxDisp = round(vtuStats['maxDisp'] * 1e3, 6) if 'maxDisp' in vtuStats else ''
    minTemp = round(vtuStats['minTemp'], 6) if 'minTemp' in vtuStats else ''
    maxTemp = round(vtuStats['maxTemp'], 6) if 'maxTemp' in vtuStats else ''

    meshTime = _hours(meshInfo.get('meshTimeSec')) if 'meshTimeSec' in meshInfo else ''
    solveTime = _hours(_solveTimeSec(caseDir))
    postTime = _hours(time.time() - tStart)

    summary = {
        'JOB': job,
        'NAME': name,
        'DESCRIPTION': description,
        'RUN_DATE': _runDate(caseDir),
        'MESH_TIME': meshTime,
        'SOLVE_TIME': solveTime,
        'POST_TIME': postTime,
        'ANALYSIS_TYPE': analysisType,
        'NUM_NODES': numNodes,
        'NUM_ELEMENTS': numElements,
        'NUM_STEPS': len(vtuFiles) if vtuFiles else len(rfBlocks),
        'MAX_MISES_MPA': maxMises,
        'MAX_DISP_MM': maxDisp,
        'MIN_TEMP': minTemp,
        'MAX_TEMP': maxTemp,
        'RF_X': rfX,
        'RF_Y': rfY,
        'RF_Z': rfZ,
        'RF_MAG': rfMag,
        'COMMENTS': '',
    }
    return summary


def writeSummary(caseDir, summary):
    path = os.path.join(caseDir, 'summary.csv')
    with open(path, 'w', newline='') as f:
        writer = csv.writer(f)
        for key, value in summary.items():
            writer.writerow([key, value])
    return path


def readSummary(caseDir):
    path = os.path.join(caseDir, 'summary.csv')
    if not os.path.isfile(path):
        sys.exit('ERROR! %s not found: run postFea.py in the case first' % (path))
    summary = {}
    with open(path, 'r', newline='') as f:
        for row in csv.reader(f):
            if len(row) >= 2 and row[0].strip():
                key = row[0].strip()
                val = row[1].strip()
                if key not in ('JOB', 'NAME', 'ANALYSIS_TYPE', 'COMMENTS') and val != '':
                    try:
                        val = int(val) if val.isdigit() else float(val)
                    except ValueError:
                        pass
                summary[key] = val
    return summary


def plotFeaHistory(caseDir):
    #writes force_vs_disp.png, force_vs_stress.png, and history.png into postProcessing/feaPlots/
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
    except Exception:
        return []

    vtuFiles = findVtuFiles(caseDir)
    rfBlocks = parseReactionForces(os.path.join(caseDir, 'master.dat'))
    if not vtuFiles and not rfBlocks:
        return []

    vtuSeries = [readVtuStats(p) for p in vtuFiles]
    rfMags = [math.sqrt(b['fx'] ** 2 + b['fy'] ** 2 + b['fz'] ** 2) for b in rfBlocks]
    rfTimes = [b['time'] for b in rfBlocks]
    misesMpa = [s['maxMises'] / 1e6 for s in vtuSeries if 'maxMises' in s]
    dispMm = [s['maxDisp'] * 1e3 for s in vtuSeries if 'maxDisp' in s]
    maxTemps = [s['maxTemp'] for s in vtuSeries if 'maxTemp' in s]

    outDir = os.path.join(caseDir, 'postProcessing', 'feaPlots')
    os.makedirs(outDir, exist_ok=True)
    written = []

    def _savePlot(x, y, xlabel, ylabel, title, fname, prependZero=False):
        n = min(len(x), len(y))
        if n == 0:
            return
        xs = ([0.0] + list(x[:n])) if prependZero else list(x[:n])
        ys = ([0.0] + list(y[:n])) if prependZero else list(y[:n])
        fig, ax = plt.subplots(figsize=(6.5, 4.5), dpi=150)
        ax.plot(xs, ys, '-o', linewidth=1.8, markersize=5)
        ax.set_xlabel(xlabel)
        ax.set_ylabel(ylabel)
        ax.set_title(title)
        ax.grid(True, linestyle='--', alpha=0.4)
        fig.tight_layout()
        outPath = os.path.join(outDir, fname)
        fig.savefig(outPath)
        plt.close(fig)
        written.append(outPath)

    _savePlot(dispMm, rfMags, 'Max Displacement (mm)', 'Reaction Force Magnitude (N)',
              'Force vs Displacement', 'force_vs_disp.png', prependZero=True)
    _savePlot(misesMpa, rfMags, 'Max von Mises Stress (MPa)', 'Reaction Force Magnitude (N)',
              'Force vs Max von Mises Stress', 'force_vs_stress.png', prependZero=True)

    #step/time history panel
    panels = []
    if rfMags:
        xRf = rfTimes if len(rfTimes) == len(rfMags) else list(range(1, len(rfMags) + 1))
        panels.append((xRf, rfMags, 'Reaction Force (N)'))
    if misesMpa:
        xM = rfTimes[:len(misesMpa)] if len(rfTimes) >= len(misesMpa) else list(range(1, len(misesMpa) + 1))
        panels.append((xM, misesMpa, 'Max von Mises (MPa)'))
    if dispMm:
        xD = rfTimes[:len(dispMm)] if len(rfTimes) >= len(dispMm) else list(range(1, len(dispMm) + 1))
        panels.append((xD, dispMm, 'Max Displacement (mm)'))
    if maxTemps:
        xT = rfTimes[:len(maxTemps)] if len(rfTimes) >= len(maxTemps) else list(range(1, len(maxTemps) + 1))
        panels.append((xT, maxTemps, 'Max Temperature (K)'))

    if panels:
        fig, axes = plt.subplots(len(panels), 1, figsize=(6.5, 2.5 * len(panels)), dpi=150, sharex=True)
        if len(panels) == 1:
            axes = [axes]
        for ax, (xs, ys, ylabel) in zip(axes, panels):
            ax.plot(xs, ys, '-o', linewidth=1.6, markersize=4)
            ax.set_ylabel(ylabel)
            ax.grid(True, linestyle='--', alpha=0.4)
        axes[-1].set_xlabel('Time / Step')
        axes[0].set_title('FEA Step History')
        fig.tight_layout()
        histPath = os.path.join(outDir, 'history.png')
        fig.savefig(histPath)
        plt.close(fig)
        written.append(histPath)

    return written


def postCase(caseDir):
    summary = buildSummary(caseDir)
    path = writeSummary(caseDir, summary)
    plots = plotFeaHistory(caseDir)
    boltForces = parseBoltForces(os.path.join(caseDir, 'master.dat'))
    print('\tWrote %s (MAX_MISES_MPA=%s, MAX_DISP_MM=%s, plots=%d)' % (
        path, summary.get('MAX_MISES_MPA', ''), summary.get('MAX_DISP_MM', ''), len(plots)))
    for boltName, entries in boltForces.items():
        if not entries:
            continue
        last = entries[-1]
        rfStr = '%.2f N' % last['rf1'] if last['rf1'] is not None else 'n/a'
        uStr = '%.4f mm' % (last['u1'] * 1e3) if last['u1'] is not None else 'n/a'
        print('\t\tBolt %s: final RF1=%s, U1=%s' % (boltName, rfStr, uStr))
    return summary


def main(argv=None):
    args = parseArgs(argv)
    for case in args.cases:
        postCase(case)
    if args.gsheet:
        import gsheetFea
        gsheetFea.main(args.cases)


if __name__ == '__main__':
    main()
