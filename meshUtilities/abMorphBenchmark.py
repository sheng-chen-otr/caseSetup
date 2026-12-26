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

#autonomous A/B mesh and morph benchmark comparing snappyHexMesh vs. cfMesh across all remeshSegments

import os
import re
import sys
import glob
import gzip
import time
import shutil
import argparse
import subprocess
import configparser

import numpy as np


def getOpenFoamEnv(ofBashrc=None):
    #return environment with OpenFOAM binaries available
    env = os.environ.copy()
    if shutil.which('cartesianMesh', path=env.get('PATH', '')):
        return env
    if ofBashrc is None:
        wmDir = env.get('WM_PROJECT_DIR', '')
        ofBashrc = env.get('OPENFOAM_BASHRC', os.path.join(wmDir, 'etc', 'bashrc') if wmDir else '')
    if ofBashrc and os.path.isfile(ofBashrc):
        cmd = 'source "%s" WM_PRECISION_OPTION=DP >/dev/null 2>&1 && env -0' % (ofBashrc,)
        res = subprocess.run(['bash', '-c', cmd], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        if res.returncode == 0:
            loaded = {}
            for item in res.stdout.split(b'\x00'):
                if b'=' in item:
                    k, v = item.split(b'=', 1)
                    loaded[k.decode('utf-8', 'replace')] = v.decode('utf-8', 'replace')
            return loaded
    return env


def cloneBenchmarkCase(baseCase, workDir, caseName, mesher, npCount):
    #stage 02_reference/MSH, clone baseCase into workDir/CASES/caseName, symlink, and patch internalSetup
    baseCaseAbs = os.path.abspath(baseCase)
    workDirAbs = os.path.abspath(workDir)
    srcMsh = os.path.abspath(os.path.join(baseCaseAbs, '..', '..', '02_reference', 'MSH'))
    dstRefDir = os.path.join(workDirAbs, '02_reference')
    dstMsh = os.path.join(dstRefDir, 'MSH')
    if os.path.isdir(srcMsh) and not os.path.exists(dstMsh):
        os.makedirs(dstRefDir, exist_ok=True)
        try:
            os.symlink(srcMsh, dstMsh)
        except OSError:
            shutil.copytree(srcMsh, dstMsh)

    casesDir = os.path.join(workDirAbs, 'CASES')
    os.makedirs(casesDir, exist_ok=True)
    caseDir = os.path.join(casesDir, caseName)
    if os.path.exists(caseDir) or os.path.islink(caseDir):
        if os.path.islink(caseDir):
            os.unlink(caseDir)
        else:
            shutil.rmtree(caseDir)
    shutil.copytree(baseCaseAbs, caseDir)

    linkPath = os.path.join(workDirAbs, caseName)
    if os.path.lexists(linkPath):
        if os.path.isdir(linkPath) and not os.path.islink(linkPath):
            shutil.rmtree(linkPath)
        else:
            os.unlink(linkPath)
    os.symlink(os.path.join('CASES', caseName), linkPath)

    setupPath = os.path.join(caseDir, 'internalSetup')
    config = configparser.ConfigParser()
    config.optionxform = str
    with open(setupPath) as f:
        config.read_file(f)

    if config.has_section('DEFAULTS'):
        mods = config.get('DEFAULTS', 'DEFAULT_MODULES', fallback='').split()
        if 'defaultClusterEnvironment' not in mods:
            mods.append('defaultClusterEnvironment')
        config.set('DEFAULTS', 'DEFAULT_MODULES', ' '.join(mods))

    if not config.has_section('MESH'):
        config.add_section('MESH')
    config.set('MESH', 'MESHER', mesher)
    config.set('MESH', 'FEATURE_ANGLE', '30')
    config.set('MESH', 'ALLOW_DISCONTINUITY', '1')
    config.set('MESH', 'CFMESH_PARALLEL', 'on' if npCount > 1 else 'off')
    config.set('MESH', 'CFMESH_THREADS', '16')

    if config.has_section('GLOBAL_COMPUTE_SETUP'):
        config.set('GLOBAL_COMPUTE_SETUP', 'LOCAL_PROCS', str(npCount))

    with open(setupPath, 'w') as f:
        config.write(f)
    return caseDir


def patchDynamicMeshForSpeed(srcDictPath, dstDictPath):
    #force crankDisplacementInterpolationCoeffs -> crank -> load speed;
    with open(srcDictPath) as f:
        text = f.read()
    patched = re.sub(r'(\bload\s+)\S+;', r'\1speed;', text)
    dstParent = os.path.dirname(os.path.abspath(dstDictPath))
    if dstParent:
        os.makedirs(dstParent, exist_ok=True)
    with open(dstDictPath, 'w') as f:
        f.write(patched)
    return dstDictPath


def setFoamDictEntry(text, key, value):
    #set or append a top-level "key value;" entry in an OpenFOAM dictionary
    pattern = r'^(\s*%s\s+)[^;]+;' % (re.escape(key),)
    if re.search(pattern, text, flags=re.MULTILINE):
        return re.sub(pattern, r'\g<1>%s;' % (value,), text, flags=re.MULTILINE)
    return text.rstrip() + '\n%s %s;\n' % (key, value)


def writeBenchmarkControlDict(srcControlDict, dstControlDict, freq, spanDeg, stepDeg=2.0):
    #write controlDict for moveDynamicMesh morph-only benchmark with minimal disk I/O
    with open(srcControlDict) as f:
        text = f.read()
    deltaT = float(stepDeg) / (360.0 * float(freq))
    endTime = float(spanDeg) / (360.0 * float(freq)) + deltaT
    text = re.sub(r'^\s*#include\s+"internalFunctionObjects"\s*\n?', '', text, flags=re.MULTILINE)
    entries = (
        ('application', 'moveDynamicMesh'),
        ('startFrom', 'startTime'),
        ('startTime', '0'),
        ('deltaT', '%.9g' % (deltaT,)),
        ('endTime', '%.9g' % (endTime,)),
        ('writeControl', 'runTime'),
        ('writeInterval', '1e6'),
        ('adjustTimeStep', 'no'),
    )
    for key, val in entries:
        text = setFoamDictEntry(text, key, val)
    dstParent = os.path.dirname(os.path.abspath(dstControlDict))
    if dstParent:
        os.makedirs(dstParent, exist_ok=True)
    with open(dstControlDict, 'w') as f:
        f.write(text)
    return dstControlDict


def parseCheckMeshLog(text):
    #extract mesh quality metrics and failure counts from a checkMesh log
    cellsMatch = re.search(r'cells:\s+(\d+)', text)
    hexMatch = re.search(r'hexahedra:\s+(\d+)', text)
    cells = int(cellsMatch.group(1)) if cellsMatch else 0
    hexahedra = int(hexMatch.group(1)) if hexMatch else 0
    hexFraction = float(hexahedra) / float(cells) if cells > 0 else 0.0

    skewMatches = [float(x) for x in re.findall(r'Max skewness\s*=\s*([0-9eE.+-]+)', text)]
    nonOrthoMatches = [float(x) for x in re.findall(r'Mesh non-orthogonality Max:\s*([0-9eE.+-]+)', text)]
    maxSkewness = max(skewMatches) if skewMatches else 0.0
    maxNonOrtho = max(nonOrthoMatches) if nonOrthoMatches else 0.0

    failedMatches = [int(x) for x in re.findall(r'Failed\s+(\d+)\s+mesh checks', text)]
    negMatches = [int(x) for x in re.findall(r'Number of negative volume cells[:\s]+(\d+)', text)]
    failedChecks = sum(failedMatches) + sum(negMatches)
    if not negMatches and 'Zero or negative cell volume' in text and failedChecks == 0:
        failedChecks += 1

    return {
        'cells': cells,
        'hexahedra': hexahedra,
        'hexFraction': hexFraction,
        'maxSkewness': maxSkewness,
        'maxNonOrtho': maxNonOrtho,
        'failedChecks': failedChecks,
    }


def parseMoveDynamicMeshLog(text):
    #extract peak skewness, non-orthogonality, failures, step count, and wall time from moveDynamicMesh log
    skewMatches = [float(x) for x in re.findall(r'Max skewness\s*=\s*([0-9eE.+-]+)', text)]
    nonOrthoMatches = [float(x) for x in re.findall(r'Mesh non-orthogonality Max:\s*([0-9eE.+-]+)', text)]
    failedMatches = [int(x) for x in re.findall(r'Failed\s+(\d+)\s+mesh checks', text)]
    negMatches = [int(x) for x in re.findall(r'Number of negative volume cells[:\s]+(\d+)', text)]
    timeMatches = re.findall(r'^Time\s*=\s*\S+', text, flags=re.MULTILINE)
    execMatches = [float(x) for x in re.findall(r'ExecutionTime\s*=\s*([0-9eE.+-]+)\s*s', text)]

    negativeVolumes = sum(negMatches)
    if not negMatches and 'Zero or negative cell volume' in text:
        negativeVolumes = len(re.findall(r'Zero or negative cell volume', text))
    failedChecks = sum(failedMatches)
    if failedChecks == 0 and negativeVolumes > 0:
        failedChecks = negativeVolumes

    return {
        'maxSkewness': max(skewMatches) if skewMatches else 0.0,
        'maxNonOrtho': max(nonOrthoMatches) if nonOrthoMatches else 0.0,
        'failedChecks': failedChecks,
        'negativeVolumes': negativeVolumes,
        'nSteps': len(timeMatches),
        'wallTime': execMatches[-1] if execMatches else 0.0,
    }


def pickWinner(sRow, cRow):
    #pick winner between snappy and cfmesh row (prefer zero failures, then lower morphMaxSkew)
    if sRow['failed'] == 0 and cRow['failed'] > 0:
        return 'Snappy'
    if cRow['failed'] == 0 and sRow['failed'] > 0:
        return 'cfMesh'
    if cRow['morphMaxSkew'] < sRow['morphMaxSkew']:
        return 'cfMesh'
    if sRow['morphMaxSkew'] < cRow['morphMaxSkew']:
        return 'Snappy'
    if cRow['morphMaxNonOrtho'] < sRow['morphMaxNonOrtho']:
        return 'cfMesh'
    if sRow['morphMaxNonOrtho'] < cRow['morphMaxNonOrtho']:
        return 'Snappy'
    return 'Tie'


def formatAbReport(snappyResults, cfmeshResults):
    #format side-by-side Markdown comparison table with Overall summary and quality flags
    headers = (
        '| Seg | Cells (S / C) | MeshTime_s (S / C) | InitSkew (S / C) | '
        'MorphMaxSkew (S / C) | InitNonOrtho (S / C) | MorphMaxNonOrtho (S / C) | Failed (S / C) | Winner |'
    )
    sep = '|---|---|---|---|---|---|---|---|---|'
    lines = [headers, sep]
    warnings = []

    cBySeg = {row['seg']: row for row in cfmeshResults}
    for sRow in snappyResults:
        seg = sRow['seg']
        cRow = cBySeg.get(seg, {
            'seg': seg, 'cells': 0, 'meshTime_s': 0.0, 'initSkew': 0.0,
            'morphMaxSkew': 0.0, 'initNonOrtho': 0.0, 'morphMaxNonOrtho': 0.0, 'failed': 0,
        })
        winner = pickWinner(sRow, cRow)
        segWarnings = []
        for label, row in (('Snappy', sRow), ('cfMesh', cRow)):
            if row['morphMaxSkew'] > 4.5:
                segWarnings.append('%s MorphMaxSkew=%.3f > 4.5' % (label, row['morphMaxSkew']))
            if row['morphMaxNonOrtho'] > 72.0:
                segWarnings.append('%s MorphMaxNonOrtho=%.2f > 72.0' % (label, row['morphMaxNonOrtho']))
            if row['failed'] > 0:
                segWarnings.append('%s Failed=%d > 0' % (label, row['failed']))
        if segWarnings:
            warnings.append('- **%s**: %s' % (seg, '; '.join(segWarnings)))
            winner = '%s [FLAG]' % (winner,)

        lines.append(
            '| %s | %d / %d | %.2f / %.2f | %.3f / %.3f | %.3f / %.3f | %.2f / %.2f | %.2f / %.2f | %d / %d | %s |'
            % (
                seg,
                sRow['cells'], cRow['cells'],
                sRow['meshTime_s'], cRow['meshTime_s'],
                sRow['initSkew'], cRow['initSkew'],
                sRow['morphMaxSkew'], cRow['morphMaxSkew'],
                sRow['initNonOrtho'], cRow['initNonOrtho'],
                sRow['morphMaxNonOrtho'], cRow['morphMaxNonOrtho'],
                sRow['failed'], cRow['failed'],
                winner,
            )
        )

    if snappyResults and cfmeshResults:
        sOverall = {
            'cells': max(r['cells'] for r in snappyResults),
            'meshTime_s': sum(r['meshTime_s'] for r in snappyResults),
            'initSkew': max(r['initSkew'] for r in snappyResults),
            'morphMaxSkew': max(r['morphMaxSkew'] for r in snappyResults),
            'initNonOrtho': max(r['initNonOrtho'] for r in snappyResults),
            'morphMaxNonOrtho': max(r['morphMaxNonOrtho'] for r in snappyResults),
            'failed': sum(r['failed'] for r in snappyResults),
        }
        cOverall = {
            'cells': max(r['cells'] for r in cfmeshResults),
            'meshTime_s': sum(r['meshTime_s'] for r in cfmeshResults),
            'initSkew': max(r['initSkew'] for r in cfmeshResults),
            'morphMaxSkew': max(r['morphMaxSkew'] for r in cfmeshResults),
            'initNonOrtho': max(r['initNonOrtho'] for r in cfmeshResults),
            'morphMaxNonOrtho': max(r['morphMaxNonOrtho'] for r in cfmeshResults),
            'failed': sum(r['failed'] for r in cfmeshResults),
        }
        overallWinner = pickWinner(sOverall, cOverall)
        lines.append(
            '| Overall | %d / %d | %.2f / %.2f | %.3f / %.3f | %.3f / %.3f | %.2f / %.2f | %.2f / %.2f | %d / %d | %s |'
            % (
                sOverall['cells'], cOverall['cells'],
                sOverall['meshTime_s'], cOverall['meshTime_s'],
                sOverall['initSkew'], cOverall['initSkew'],
                sOverall['morphMaxSkew'], cOverall['morphMaxSkew'],
                sOverall['initNonOrtho'], cOverall['initNonOrtho'],
                sOverall['morphMaxNonOrtho'], cOverall['morphMaxNonOrtho'],
                sOverall['failed'], cOverall['failed'],
                overallWinner,
            )
        )

    if warnings:
        lines.append('')
        lines.append('### Quality Flags')
        lines.extend(warnings)
    return '\n'.join(lines) + '\n'


def _readFoamBytes(path):
    #read plain or .gz OpenFOAM file as bytes
    if os.path.isfile(path):
        with open(path, 'rb') as f:
            return f.read()
    gzPath = path + '.gz'
    if os.path.isfile(gzPath):
        with gzip.open(gzPath, 'rb') as f:
            return f.read()
    return None


def _foamHeaderMeta(raw):
    #return (isBinary, labelDtype, scalarDtype, bodyBytes) from FoamFile header
    idx = raw.find(b'FoamFile')
    endHdr = raw.find(b'}', idx) if idx != -1 else -1
    hdr = raw[:endHdr + 1].decode('latin1', 'replace') if endHdr != -1 else ''
    body = raw[endHdr + 1:] if endHdr != -1 else raw
    isBinary = bool(re.search(r'\bformat\s+binary\s*;', hdr))
    labelBits = 64 if 'label=64' in hdr else 32
    scalarBits = 32 if 'scalar=32' in hdr else 64
    labelDtype = np.dtype('<i8' if labelBits == 64 else '<i4')
    scalarDtype = np.dtype('<f4' if scalarBits == 32 else '<f8')
    return isBinary, labelDtype, scalarDtype, body


def _readBinaryBlock(body, pos, dtype, elemsPerItem=1):
    #read "<count>\n(<raw bytes>)" starting at pos, return (array, nextPos)
    m = re.search(rb'(\d+)\s*\(', body[pos:])
    if not m:
        return np.zeros(0, dtype=dtype), len(body)
    count = int(m.group(1))
    start = pos + m.end()
    nBytes = count * elemsPerItem * dtype.itemsize
    arr = np.frombuffer(body, dtype=dtype, count=count * elemsPerItem, offset=start)
    end = start + nBytes
    if end < len(body) and body[end:end + 1] == b')':
        end += 1
    return arr, end


def _parseBoundaryPatches(raw):
    #parse constant/polyMesh/boundary -> list of (name, type, nFaces, startFace)
    text = raw.decode('latin1', 'replace')
    patches = []
    for m in re.finditer(r'([A-Za-z0-9_.\-]+)\s*\{([^{}]*)\}', text):
        name, body = m.group(1), m.group(2)
        if name == 'FoamFile':
            continue
        typeM = re.search(r'\btype\s+(\S+)\s*;', body)
        nfM = re.search(r'\bnFaces\s+(\d+)\s*;', body)
        sfM = re.search(r'\bstartFace\s+(\d+)\s*;', body)
        if nfM and sfM:
            pType = typeM.group(1) if typeM else 'patch'
            patches.append((name, pType, int(nfM.group(1)), int(sfM.group(1))))
    return patches


def _stripAsciiComments(bodyBytes):
    text = bodyBytes.decode('latin1', 'replace')
    text = re.sub(r'//[^\n]*', '', text)
    return re.sub(r'/\*.*?\*/', '', text, flags=re.DOTALL)


def _parsePointsArray(raw):
    #parse polyMesh/points (binary or ascii) -> (N, 3) float64 array
    isBinary, _, scalarDtype, body = _foamHeaderMeta(raw)
    if isBinary:
        arr, _ = _readBinaryBlock(body, 0, scalarDtype, elemsPerItem=3)
        return arr.astype(float, copy=False).reshape((-1, 3)) if arr.size >= 3 else np.zeros((0, 3), dtype=float)
    text = _stripAsciiComments(body)
    lpar, rpar = text.find('('), text.rfind(')')
    if lpar == -1 or rpar == -1:
        return np.zeros((0, 3), dtype=float)
    inner = text[lpar + 1:rpar].replace('(', ' ').replace(')', ' ')
    vals = np.fromstring(inner, sep=' ', dtype=float)
    return vals.reshape((-1, 3)) if vals.size >= 3 else np.zeros((0, 3), dtype=float)


def _parseIntList(raw):
    #parse polyMesh/owner or neighbour (binary or ascii) -> 1D int64 array
    isBinary, labelDtype, _, body = _foamHeaderMeta(raw)
    if isBinary:
        arr, _ = _readBinaryBlock(body, 0, labelDtype, elemsPerItem=1)
        return arr.astype(np.int64, copy=False)
    text = _stripAsciiComments(body)
    lpar, rpar = text.find('('), text.rfind(')')
    if lpar == -1 or rpar == -1:
        return np.zeros(0, dtype=np.int64)
    return np.fromstring(text[lpar + 1:rpar], sep=' ', dtype=np.int64)


def _parseFacesCompact(raw):
    #parse polyMesh/faces (binary faceCompactList or ascii) -> (offsets, verts)
    isBinary, labelDtype, _, body = _foamHeaderMeta(raw)
    if isBinary:
        offsets, nextPos = _readBinaryBlock(body, 0, labelDtype, elemsPerItem=1)
        verts, _ = _readBinaryBlock(body, nextPos, labelDtype, elemsPerItem=1)
        return offsets.astype(np.int64, copy=False), verts.astype(np.int64, copy=False)
    text = _stripAsciiComments(body)
    lpar, rpar = text.find('('), text.rfind(')')
    if lpar == -1 or rpar == -1:
        return np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int64)
    inner = text[lpar + 1:rpar]
    offsets = [0]
    verts = []
    for m in re.findall(r'\d+\(([^)]+)\)', inner):
        v = [int(tok) for tok in m.split()]
        verts.extend(v)
        offsets.append(len(verts))
    return np.array(offsets, dtype=np.int64), np.array(verts, dtype=np.int64)


def inspectPatchLayers(segDir, npCount=1):
    #measure per-patch first-layer wall-normal height (h1, y1 = h1/2) and layer coverage across polyMesh
    roots = sorted(glob.glob(os.path.join(segDir, 'processor[0-9]*'))) if npCount > 1 else [segDir]
    if not roots:
        roots = [segDir]
    stats = {}
    for root in roots:
        polyDir = os.path.join(root, 'constant', 'polyMesh')
        bRaw = _readFoamBytes(os.path.join(polyDir, 'boundary'))
        #prefer undeformed points0 (midpoint-meshed) when present so LayerCov% is not skewed by preDeform stretch
        pRaw = _readFoamBytes(os.path.join(polyDir, 'points0')) or _readFoamBytes(os.path.join(polyDir, 'points'))
        fRaw = _readFoamBytes(os.path.join(polyDir, 'faces'))
        oRaw = _readFoamBytes(os.path.join(polyDir, 'owner'))
        nRaw = _readFoamBytes(os.path.join(polyDir, 'neighbour'))
        if not (bRaw and pRaw and fRaw and oRaw and nRaw):
            continue
        patches = [(n, t, nf, sf) for n, t, nf, sf in _parseBoundaryPatches(bRaw)
                   if t != 'processor' and not n.startswith('procBoundary') and nf > 0]
        if not patches:
            continue
        pts = _parsePointsArray(pRaw)
        offsets, verts = _parseFacesCompact(fRaw)
        owner = _parseIntList(oRaw)
        neigh = _parseIntList(nRaw)
        nFacesTotal = max(len(offsets) - 1, 0)
        if pts.shape[0] == 0 or nFacesTotal == 0 or owner.size == 0:
            continue

        #collect only wall-adjacent cells so we do not scan unrelated interior cells
        wallCells = set()
        for _, _, nf, sf in patches:
            for fi in range(sf, min(sf + nf, owner.size)):
                wallCells.add(int(owner[fi]))

        cellVerts = {c: set() for c in wallCells}
        for fi in range(min(nFacesTotal, owner.size)):
            c = int(owner[fi])
            if c in cellVerts:
                cellVerts[c].update(verts[offsets[fi]:offsets[fi + 1]].tolist())
        for fi in range(min(nFacesTotal, neigh.size)):
            c = int(neigh[fi])
            if c in cellVerts:
                cellVerts[c].update(verts[offsets[fi]:offsets[fi + 1]].tolist())

        for pName, _, nf, sf in patches:
            rec = stats.setdefault(pName, {'h1': [], 'ar': []})
            for fi in range(sf, min(sf + nf, nFacesTotal, owner.size)):
                fIds = verts[offsets[fi]:offsets[fi + 1]]
                if fIds.size < 3:
                    continue
                fPts = pts[fIds]
                p0 = fPts[0]
                e1 = fPts[1:-1] - p0
                e2 = fPts[2:] - p0
                crosses = np.cross(e1, e2)
                areaVec = 0.5 * crosses.sum(axis=0)
                area = float(np.linalg.norm(areaVec))
                if area <= 1e-18:
                    continue
                normal = areaVec / area
                cVertIds = list(cellVerts.get(int(owner[fi]), ()))
                if not cVertIds:
                    continue
                proj = np.dot(pts[cVertIds] - p0, normal)
                h1 = float(proj.max() - proj.min())
                if h1 <= 1e-12:
                    continue
                rec['h1'].append(h1)
                rec['ar'].append(float(np.sqrt(area)) / h1)

    summary = {}
    for pName, rec in stats.items():
        hArr = np.array(rec['h1'], dtype=float)
        arArr = np.array(rec['ar'], dtype=float)
        if hArr.size == 0:
            continue
        hMm = 1e3 * hArr
        summary[pName] = {
            'faces': int(hArr.size),
            'h1AvgMm': float(hMm.mean()),
            'h1MinMm': float(hMm.min()),
            'h1MaxMm': float(hMm.max()),
            'y1AvgMm': 0.5 * float(hMm.mean()),
            'arAvg': float(arArr.mean()),
            'layerCovPct': 100.0 * float(np.mean(arArr >= 1.3)),
        }
    return summary


def formatLayerReport(snappyLayers, cfmeshLayers, segName='seg01'):
    #format per-patch near-wall first-layer height (y1/h1) and layer coverage table for heat-flux accuracy
    allPatches = sorted(set(snappyLayers.keys()) | set(cfmeshLayers.keys()))
    if not allPatches:
        return ''
    lines = [
        '',
        '### Near-Wall Layer & Heat-Flux Comparison (%s)' % (segName,),
        '| Patch | Faces (S / C) | y1_avg mm (S / C) | h1_avg mm (S / C) | h1_min..max mm (S) | h1_min..max mm (C) | LayerCov% (S / C) |',
        '|---|---|---|---|---|---|---|',
    ]
    for patch in allPatches:
        s = snappyLayers.get(patch)
        c = cfmeshLayers.get(patch)
        sFaces = str(s['faces']) if s else '-'
        cFaces = str(c['faces']) if c else '-'
        sY1 = '%.3f' % (s['y1AvgMm'],) if s else '-'
        cY1 = '%.3f' % (c['y1AvgMm'],) if c else '-'
        sH1 = '%.3f' % (s['h1AvgMm'],) if s else '-'
        cH1 = '%.3f' % (c['h1AvgMm'],) if c else '-'
        sRng = '%.3f..%.3f' % (s['h1MinMm'], s['h1MaxMm']) if s else '-'
        cRng = '%.3f..%.3f' % (c['h1MinMm'], c['h1MaxMm']) if c else '-'
        sCov = '%.0f%%' % (s['layerCovPct'],) if s else '-'
        cCov = '%.0f%%' % (c['layerCovPct'],) if c else '-'
        lines.append('| %s | %s / %s | %s / %s | %s / %s | %s | %s | %s / %s |'
                     % (patch, sFaces, cFaces, sY1, cY1, sH1, cH1, sRng, cRng, sCov, cCov))
    return '\n'.join(lines) + '\n'


def runLoggedCmd(cmd, cwd, logPath, env):
    #run command, write stdout+stderr to logPath, raise RuntimeError on non-zero exit
    res = subprocess.run(cmd, cwd=cwd, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if logPath:
        with open(logPath, 'w') as f:
            f.write(res.stdout or '')
    if res.returncode != 0:
        raise RuntimeError('Command %s failed in %s (exit %d), see %s' % (
            ' '.join(cmd), cwd, res.returncode, logPath or 'stdout'))
    return res.stdout or ''


def runInternalSetup(caseDir, repoDir, env):
    #run internalSetup.py in caseDir, auto-rerunning once if updated with default values
    script = os.path.join(repoDir, 'internalSetup.py')
    res = subprocess.run([sys.executable, script], cwd=caseDir, env=env,
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if res.returncode != 0 and 'updated with default values' in (res.stdout or ''):
        res = subprocess.run([sys.executable, script], cwd=caseDir, env=env,
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if res.returncode != 0:
        raise RuntimeError('internalSetup.py failed in %s:\n%s' % (caseDir, res.stdout or ''))


def overrideDecomposeParDict(caseDir, npCount):
    #override numberOfSubdomains in system/decomposeParDict and sync to meshes/segNN
    decompPath = os.path.join(caseDir, 'system', 'decomposeParDict')
    if os.path.isfile(decompPath):
        with open(decompPath) as f:
            text = f.read()
        text = re.sub(r'(numberOfSubdomains\s+)\d+;', r'\g<1>%d;' % (npCount,), text)
        with open(decompPath, 'w') as f:
            f.write(text)
    for segSys in glob.glob(os.path.join(caseDir, 'meshes', 'seg*', 'system')):
        dst = os.path.join(segSys, 'decomposeParDict')
        if os.path.isfile(decompPath):
            shutil.copy2(decompPath, dst)


def extractMotionZones(caseDir):
    #read motion zone names from runScript reorderFaceZones.py call or system/topoSetDict
    runScript = os.path.join(caseDir, 'runScript')
    if os.path.isfile(runScript):
        with open(runScript) as f:
            text = f.read()
        m = re.search(r"reorderFaceZones\.py'\s+([^>]+)>", text)
        if m:
            return m.group(1).strip().split()
    topoPath = os.path.join(caseDir, 'system', 'topoSetDict')
    if os.path.isfile(topoPath):
        with open(topoPath) as f:
            text = f.read()
        return re.findall(
            r'name\s+(\S+)\s*;\s*type\s+faceZoneSet\s*;\s*action\s+new\s*;\s*source\s+setToFaceZone\b',
            text,
        )
    return []


def readCaseFreq(caseDir):
    #read FREQ from internalSetup [GLOBAL_CONTROL]
    config = configparser.ConfigParser()
    config.optionxform = str
    with open(os.path.join(caseDir, 'internalSetup')) as f:
        config.read_file(f)
    return float(config.get('GLOBAL_CONTROL', 'FREQ', fallback='10'))


def maybeCompileStirlingMotion(caseDir, repoDir, env):
    #compile foamLibs/stirlingMotion if dynamicMeshDict references stirlingMotion
    dynFiles = [os.path.join(caseDir, 'constant', 'dynamicMeshDict')] + glob.glob(
        os.path.join(caseDir, 'constant', 'dynamicMeshDict.seg*'))
    needsLib = False
    for path in dynFiles:
        if os.path.isfile(path):
            with open(path) as f:
                if 'stirlingMotion' in f.read():
                    needsLib = True
                    break
    if needsLib:
        libDir = os.path.join(repoDir, 'foamLibs', 'stirlingMotion')
        print('\tCompiling libstirlingMotion.so...')
        runLoggedCmd(['wmake', 'libso'], libDir, os.path.join(caseDir, 'log.wmakeStirlingMotion'), env)


def runPreDeform(segDir, caseDir, segName, npCount, repoDir, env, remeshRunMod):
    #run midpoint preDeform if system/controlDictPreDeform exists
    preDeformSrc = os.path.join(caseDir, 'system', 'controlDictPreDeform')
    if not os.path.isfile(preDeformSrc):
        return
    ctrlPath = os.path.join(segDir, 'system', 'controlDict')
    ctrlBak = os.path.join(segDir, 'system', 'controlDict.solve')
    shutil.copy2(ctrlPath, ctrlBak)
    dynPath = os.path.join(segDir, 'constant', 'dynamicMeshDict')
    dynSrc = os.path.join(caseDir, 'constant', 'dynamicMeshDict.%s' % (segName,))
    tablesPath = os.path.join(segDir, 'constant', 'tables')
    isSegSubdir = (os.path.abspath(segDir) != os.path.abspath(caseDir))

    remeshRunMod.predeformPrep(segDir)
    shutil.copy2(preDeformSrc, ctrlPath)
    if isSegSubdir:
        shutil.copy2(dynSrc, dynPath)
        relTables = os.path.relpath(os.path.join(caseDir, 'constant', 'tables'), os.path.join(segDir, 'constant'))
        if os.path.lexists(tablesPath):
            os.remove(tablesPath)
        os.symlink(relTables, tablesPath)
    cmd = (['mpirun', '-np', str(npCount), 'moveDynamicMesh', '-parallel']
           if npCount > 1 else ['moveDynamicMesh'])
    try:
        runLoggedCmd(cmd, segDir, os.path.join(segDir, 'log.preDeform'), env)
    finally:
        shutil.copy2(ctrlBak, ctrlPath)
        if isSegSubdir:
            if os.path.isfile(dynPath):
                os.remove(dynPath)
            if os.path.islink(tablesPath):
                os.unlink(tablesPath)
    remeshRunMod.predeformApply(segDir)


def meshSnappySegment(segName, caseDir, npCount, motionZones, repoDir, env, remeshRunMod):
    #mesh a single segment with snappyHexMesh and return (meshTime_s, checkMetrics)
    segDir = caseDir if segName == 'seg01' else os.path.join(caseDir, 'meshes', segName)
    t0 = time.time()
    if segName != 'seg01':
        remeshRunMod.syncSegmentSystem(caseDir, segDir)
        segSnappy = os.path.join(segDir, 'snappyHexMeshDict')
        if os.path.isfile(segSnappy):
            shutil.copy2(segSnappy, os.path.join(segDir, 'system', 'snappyHexMeshDict'))
        for procDir in glob.glob(os.path.join(segDir, 'processor*')):
            shutil.rmtree(procDir)
        for sub in ('polyMesh', 'extendedFeatureEdgeMesh'):
            p = os.path.join(segDir, 'constant', sub)
            if os.path.isdir(p):
                shutil.rmtree(p)

    runLoggedCmd(['blockMesh'], segDir, os.path.join(segDir, 'log.blockMesh'), env)
    runLoggedCmd(['surfaceFeatureExtract'], segDir, os.path.join(segDir, 'log.surfaceFeatureExtract'), env)
    if npCount > 1:
        runLoggedCmd(['decomposePar', '-force', '-constant'], segDir, os.path.join(segDir, 'log.decomposePar'), env)
        runLoggedCmd(['mpirun', '-np', str(npCount), 'snappyHexMesh', '-parallel', '-overwrite'],
                     segDir, os.path.join(segDir, 'log.snappyHexMesh'), env)
        runLoggedCmd(['mpirun', '-np', str(npCount), 'topoSet', '-parallel'],
                     segDir, os.path.join(segDir, 'log.topoSet'), env)
    else:
        runLoggedCmd(['snappyHexMesh', '-overwrite'], segDir, os.path.join(segDir, 'log.snappyHexMesh'), env)
        runLoggedCmd(['topoSet'], segDir, os.path.join(segDir, 'log.topoSet'), env)

    if motionZones:
        reorderScript = os.path.join(repoDir, 'meshUtilities', 'reorderFaceZones.py')
        runLoggedCmd([sys.executable, reorderScript] + list(motionZones),
                     segDir, os.path.join(segDir, 'log.reorderFaceZones'), env)

    runPreDeform(segDir, caseDir, segName, npCount, repoDir, env, remeshRunMod)
    meshTime = time.time() - t0

    checkCmd = ['mpirun', '-np', str(npCount), 'checkMesh', '-parallel'] if npCount > 1 else ['checkMesh']
    checkOut = runLoggedCmd(checkCmd, segDir, os.path.join(segDir, 'log.checkMesh'), env)
    return meshTime, parseCheckMeshLog(checkOut)


def meshCfMeshSegment(segName, caseDir, npCount, motionZones, repoDir, env, remeshRunMod):
    #mesh a single segment with cfMesh and return (meshTime_s, checkMetrics)
    segDir = caseDir if segName == 'seg01' else os.path.join(caseDir, 'meshes', segName)
    oldEnv = os.environ.copy()
    os.environ.update(env)
    t0 = time.time()
    try:
        remeshRunMod.buildCfMeshSegment(
            '.' if segName == 'seg01' else segName,
            caseDir=caseDir,
            mpiRun='mpirun -np %d' % (npCount,),
            parallel=(npCount > 1),
            motionZones=motionZones,
            execDir=repoDir,
            decompose=(npCount > 1),
        )
    finally:
        os.environ.clear()
        os.environ.update(oldEnv)

    runPreDeform(segDir, caseDir, segName, npCount, repoDir, env, remeshRunMod)
    meshTime = time.time() - t0

    checkCmd = ['mpirun', '-np', str(npCount), 'checkMesh', '-parallel'] if npCount > 1 else ['checkMesh']
    checkOut = runLoggedCmd(checkCmd, segDir, os.path.join(segDir, 'log.checkMesh'), env)
    return meshTime, parseCheckMeshLog(checkOut)


def cleanMovedTimeDirs(segDir, npCount):
    #remove temporary numeric time directories > 0 and staged 0/pointDisplacement
    roots = sorted(glob.glob(os.path.join(segDir, 'processor[0-9]*'))) if npCount > 1 else [segDir]
    for root in roots:
        for entry in os.listdir(root):
            path = os.path.join(root, entry)
            if not os.path.isdir(path):
                continue
            try:
                val = float(entry)
            except ValueError:
                continue
            if val > 0:
                shutil.rmtree(path)
        pd = os.path.join(root, '0', 'pointDisplacement')
        if os.path.isfile(pd):
            os.remove(pd)
        zeroDir = os.path.join(root, '0')
        if os.path.isdir(zeroDir) and not os.listdir(zeroDir):
            os.rmdir(zeroDir)
    postDir = os.path.join(segDir, 'postProcessing')
    if os.path.isdir(postDir):
        shutil.rmtree(postDir)


def morphSegment(segName, a0, a1, caseDir, npCount, freq, stepDeg, env):
    #run moveDynamicMesh -noFunctionObjects for a segment and return combined morph metrics
    segDir = caseDir if segName == 'seg01' else os.path.join(caseDir, 'meshes', segName)
    isSegSubdir = (os.path.abspath(segDir) != os.path.abspath(caseDir))

    ctrlPath = os.path.join(segDir, 'system', 'controlDict')
    ctrlBak = os.path.join(segDir, 'system', 'controlDict.benchbak')
    shutil.copy2(ctrlPath, ctrlBak)

    dynPath = os.path.join(segDir, 'constant', 'dynamicMeshDict')
    dynBak = os.path.join(segDir, 'constant', 'dynamicMeshDict.benchbak')
    if os.path.isfile(dynPath):
        shutil.copy2(dynPath, dynBak)
    dynSrc = os.path.join(caseDir, 'constant', 'dynamicMeshDict.%s' % (segName,))
    if not os.path.isfile(dynSrc):
        dynSrc = dynPath
    patchDynamicMeshForSpeed(dynSrc, dynPath)

    tablesPath = os.path.join(segDir, 'constant', 'tables')
    if isSegSubdir:
        relTables = os.path.relpath(os.path.join(caseDir, 'constant', 'tables'), os.path.join(segDir, 'constant'))
        if os.path.lexists(tablesPath):
            os.remove(tablesPath)
        os.symlink(relTables, tablesPath)

    pdSrc = os.path.join(caseDir, 'system', 'pointDisplacement')
    roots = sorted(glob.glob(os.path.join(segDir, 'processor[0-9]*'))) if npCount > 1 else [segDir]
    for root in roots:
        zeroDir = os.path.join(root, '0')
        os.makedirs(zeroDir, exist_ok=True)
        shutil.copy2(pdSrc, os.path.join(zeroDir, 'pointDisplacement'))

    spanDeg = (a1 - a0) % 360.0 or 360.0
    writeBenchmarkControlDict(ctrlBak, ctrlPath, freq, spanDeg, stepDeg=stepDeg)

    moveCmd = (['mpirun', '-np', str(npCount), 'moveDynamicMesh', '-parallel', '-noFunctionObjects']
               if npCount > 1 else ['moveDynamicMesh', '-noFunctionObjects'])
    checkCmd = (['mpirun', '-np', str(npCount), 'checkMesh', '-parallel', '-noZero']
                if npCount > 1 else ['checkMesh', '-noZero'])

    try:
        t0 = time.time()
        moveOut = runLoggedCmd(moveCmd, segDir, os.path.join(segDir, 'log.moveDynamicMesh'), env)
        morphMetrics = parseMoveDynamicMeshLog(moveOut)
        morphMetrics['wallTime'] = time.time() - t0

        hasMovedTime = False
        for entry in os.listdir(roots[0]):
            try:
                if float(entry) > 0 and os.path.isdir(os.path.join(roots[0], entry)):
                    hasMovedTime = True
                    break
            except ValueError:
                continue

        if not hasMovedTime:
            overCmd = moveCmd + ['-overwrite']
            runLoggedCmd(overCmd, segDir, os.path.join(segDir, 'log.moveDynamicMeshOverwrite'), env)
            checkCmd = (['mpirun', '-np', str(npCount), 'checkMesh', '-parallel', '-latestTime']
                        if npCount > 1 else ['checkMesh', '-latestTime'])

        checkRes = subprocess.run(checkCmd, cwd=segDir, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        checkOut = checkRes.stdout or ''
        with open(os.path.join(segDir, 'log.checkMeshMotion'), 'w') as f:
            f.write(checkOut)
        checkMetrics = parseCheckMeshLog(checkOut)

        morphMetrics['maxSkewness'] = max(morphMetrics['maxSkewness'], checkMetrics['maxSkewness'])
        morphMetrics['maxNonOrtho'] = max(morphMetrics['maxNonOrtho'], checkMetrics['maxNonOrtho'])
        morphMetrics['failedChecks'] = max(morphMetrics['failedChecks'], checkMetrics['failedChecks'])
    finally:
        shutil.move(ctrlBak, ctrlPath)
        if os.path.isfile(dynBak):
            shutil.move(dynBak, dynPath)
        elif isSegSubdir and os.path.isfile(dynPath):
            os.remove(dynPath)
        if isSegSubdir and os.path.islink(tablesPath):
            os.unlink(tablesPath)
        cleanMovedTimeDirs(segDir, npCount)

    return morphMetrics


def runBenchmark(baseCase, workDir, npCount=4, stepDeg=2.0):
    #run full A/B mesh + morph benchmark and write workDir/abReport.md
    repoDir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    meshUtilDir = os.path.join(repoDir, 'meshUtilities')
    if meshUtilDir not in sys.path:
        sys.path.insert(0, meshUtilDir)
    import remeshRun

    env = getOpenFoamEnv()
    os.makedirs(workDir, exist_ok=True)
    resultsByMesher = {}
    layersByMesher = {}

    for mesher, caseName in (('snappy', 'case_snappy'), ('cfmesh', 'case_cfmesh')):
        print('\n\tCloning %s (%s)...' % (caseName, mesher))
        caseDir = cloneBenchmarkCase(baseCase, workDir, caseName, mesher, npCount)
        print('\tRunning internalSetup.py in %s...' % (caseName,))
        runInternalSetup(caseDir, repoDir, env)
        overrideDecomposeParDict(caseDir, npCount)
        maybeCompileStirlingMotion(caseDir, repoDir, env)

        segments = remeshRun.readSegments(caseDir)
        motionZones = extractMotionZones(caseDir)
        freq = readCaseFreq(caseDir)
        segRows = []

        for segName, a0, a1 in segments:
            print('\t[%s] Meshing %s (%.1f to %.1f deg)...' % (mesher, segName, a0, a1))
            if mesher == 'snappy':
                meshTime, initMetrics = meshSnappySegment(
                    segName, caseDir, npCount, motionZones, repoDir, env, remeshRun)
            else:
                meshTime, initMetrics = meshCfMeshSegment(
                    segName, caseDir, npCount, motionZones, repoDir, env, remeshRun)

            if segName == 'seg01':
                print('\t[%s] Inspecting near-wall boundary layers (%s)...' % (mesher, segName))
                layersByMesher[mesher] = inspectPatchLayers(caseDir, npCount)

            print('\t[%s] Morphing %s...' % (mesher, segName))
            morphMetrics = morphSegment(segName, a0, a1, caseDir, npCount, freq, stepDeg, env)

            segRows.append({
                'seg': segName,
                'cells': initMetrics['cells'],
                'meshTime_s': meshTime,
                'initSkew': initMetrics['maxSkewness'],
                'morphMaxSkew': morphMetrics['maxSkewness'],
                'initNonOrtho': initMetrics['maxNonOrtho'],
                'morphMaxNonOrtho': morphMetrics['maxNonOrtho'],
                'failed': max(initMetrics['failedChecks'], morphMetrics['failedChecks']),
            })
        resultsByMesher[mesher] = segRows

    report = formatAbReport(resultsByMesher['snappy'], resultsByMesher['cfmesh'])
    layerSection = formatLayerReport(layersByMesher.get('snappy', {}), layersByMesher.get('cfmesh', {}), 'seg01')
    if layerSection:
        report = report + layerSection
    reportPath = os.path.join(os.path.abspath(workDir), 'abReport.md')
    with open(reportPath, 'w') as f:
        f.write(report)
    print('\n' + report)
    return reportPath, report


def main(argv=None):
    parser = argparse.ArgumentParser(description='A/B mesh and morph benchmark (snappy vs cfmesh)')
    parser.add_argument('--baseCase', default='internalDemoCase/CASES/motionDemo')
    parser.add_argument('--workDir', default='/tmp/abMorphTest')
    parser.add_argument('--np', dest='npCount', type=int, default=4)
    parser.add_argument('--stepDeg', type=float, default=2.0)
    args = parser.parse_args(argv)
    runBenchmark(args.baseCase, args.workDir, npCount=args.npCount, stepDeg=args.stepDeg)


if __name__ == '__main__':
    main()
