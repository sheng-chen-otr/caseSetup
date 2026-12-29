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

"""External-aero StokesMesh (cartesianMesh + stokesmesh CLI) setup helpers.

Activated in external aero caseSetup when [GLOBAL_REFINEMENT] TEMPLATE_TYPE
contains 'stokesmesh' (case-insensitive), matching the existing ansaMesh and
fidelityMesh template hooks.

Optional [GLOBAL_REFINEMENT] keys (safe defaults used when omitted so existing
caseSetup files keep working without modification):
    SURFACE_CLEAN_MERGE      = 1e-4   (0 disables `stokesmesh surface-clean`)
    STOKESMESH_IMPROVE       = on
    STOKESMESH_NON_ORTHO     = 65
    STOKESMESH_SKEWNESS      = 3.5
    STOKESMESH_IMPROVE_PASSES = 5
    STOKESMESH_JOIN          = off
    STOKESMESH_THREADS       = 16
"""

import configparser
import hashlib
import json
import math
import os
import sys
import time

import numpy as np

import geometryIO
import pidRules
from setupCore import stripExt


_NON_WALL_PREFIXES = ('SMP', 'GRND', 'REF', 'REFX', 'IDOM', 'POR', 'MRFG', 'FAN')
_TRUTHY = ('on', 'true', 'yes', '1')
_FALSY = ('off', 'false', 'no', '0')


def isStokesMesh(fullCaseSetupDict):
    """Return True when TEMPLATE_TYPE selects the StokesMesh backend."""
    ref = fullCaseSetupDict.get('GLOBAL_REFINEMENT', {})
    tpl = ref.get('TEMPLATE_TYPE', [''])[0]
    return 'stokesmesh' in str(tpl).strip().lower()


def _parse_bool(raw, default, keyName):
    if raw is None:
        return default
    val = str(raw).strip().lower()
    if val in _TRUTHY:
        return True
    if val in _FALSY:
        return False
    sys.exit('ERROR! Invalid [GLOBAL_REFINEMENT] %s %r (expected on/off/true/false)' % (keyName, raw))


def getStokesMeshConfig(fullCaseSetupDict):
    """Read and validate optional StokesMesh settings from [GLOBAL_REFINEMENT]."""
    ref = fullCaseSetupDict.get('GLOBAL_REFINEMENT', {})

    cleanRaw = ref.get('SURFACE_CLEAN_MERGE', ['1e-4'])[0]
    try:
        surfaceCleanMerge = float(cleanRaw)
    except (ValueError, TypeError):
        sys.exit('ERROR! Invalid [GLOBAL_REFINEMENT] SURFACE_CLEAN_MERGE %r (expected >= 0)' % (cleanRaw,))
    if surfaceCleanMerge < 0.0:
        sys.exit('ERROR! Invalid [GLOBAL_REFINEMENT] SURFACE_CLEAN_MERGE %s (expected >= 0)' % (surfaceCleanMerge,))

    improve = _parse_bool(ref.get('STOKESMESH_IMPROVE', ['on'])[0], True, 'STOKESMESH_IMPROVE')
    join = _parse_bool(ref.get('STOKESMESH_JOIN', ['off'])[0], False, 'STOKESMESH_JOIN')

    noRaw = ref.get('STOKESMESH_NON_ORTHO', ['65'])[0]
    try:
        nonOrtho = float(noRaw)
    except (ValueError, TypeError):
        sys.exit('ERROR! Invalid [GLOBAL_REFINEMENT] STOKESMESH_NON_ORTHO %r (expected 0 < value < 90)' % (noRaw,))
    if not (0.0 < nonOrtho < 90.0):
        sys.exit('ERROR! Invalid [GLOBAL_REFINEMENT] STOKESMESH_NON_ORTHO %s (expected 0 < value < 90)' % (nonOrtho,))

    skRaw = ref.get('STOKESMESH_SKEWNESS', ['3.5'])[0]
    try:
        skewness = float(skRaw)
    except (ValueError, TypeError):
        sys.exit('ERROR! Invalid [GLOBAL_REFINEMENT] STOKESMESH_SKEWNESS %r (expected > 0)' % (skRaw,))
    if skewness <= 0.0:
        sys.exit('ERROR! Invalid [GLOBAL_REFINEMENT] STOKESMESH_SKEWNESS %s (expected > 0)' % (skewness,))

    passesRaw = ref.get('STOKESMESH_IMPROVE_PASSES', ['5'])[0]
    try:
        passes = int(passesRaw)
    except (ValueError, TypeError):
        sys.exit('ERROR! Invalid [GLOBAL_REFINEMENT] STOKESMESH_IMPROVE_PASSES %r (expected integer >= 1)' % (passesRaw,))
    if passes < 1:
        sys.exit('ERROR! Invalid [GLOBAL_REFINEMENT] STOKESMESH_IMPROVE_PASSES %s (expected >= 1)' % (passes,))

    threadsRaw = ref.get('STOKESMESH_THREADS', ['16'])[0]
    try:
        threads = int(threadsRaw)
    except (ValueError, TypeError):
        sys.exit('ERROR! Invalid [GLOBAL_REFINEMENT] STOKESMESH_THREADS %r (expected integer >= 1)' % (threadsRaw,))
    if threads < 1:
        sys.exit('ERROR! Invalid [GLOBAL_REFINEMENT] STOKESMESH_THREADS %s (expected >= 1)' % (threads,))

    return {
        'surfaceCleanMerge': surfaceCleanMerge,
        'improve': improve,
        'join': join,
        'nonOrtho': nonOrtho,
        'skewness': skewness,
        'passes': passes,
        'threads': threads,
    }


def _rot_x(theta):
    c, s = math.cos(theta), math.sin(theta)
    return np.array([[1.0, 0.0, 0.0], [0.0, c, -s], [0.0, s, c]])


def _rot_y(theta):
    c, s = math.cos(theta), math.sin(theta)
    return np.array([[c, 0.0, s], [0.0, 1.0, 0.0], [-s, 0.0, c]])


def computeDomainBounds(fullCaseSetupDict):
    """Compute wind-tunnel box bounds matching writeSystem.writeBlockMesh."""
    bc = fullCaseSetupDict['BC_SETUP']
    simSym = fullCaseSetupDict['GLOBAL_SIM_CONTROL']['SIM_SYM'][0].lower()

    whctx = float(bc['FRT_WH_CTR'][0])
    whcty = float(bc['REFCOR'][1])
    whctz = float(bc['REFCOR'][2])
    domOffset = float(bc['DOMAIN_OFFSET'][0])
    xdom = float(bc['DOMAIN_SIZE'][0])
    ydom = float(bc['DOMAIN_SIZE'][1])
    zdom = float(bc['DOMAIN_SIZE'][2])

    minX = -xdom + xdom * domOffset + whctx
    maxX = xdom * domOffset + whctx
    minY = -ydom / 2.0 + whcty
    maxY = whcty if simSym == 'half' else (ydom / 2.0 + whcty)
    minZ = whctz
    maxZ = zdom + whctz

    return minX, minY, minZ, maxX, maxY, maxZ, simSym


def _write_ascii_stl_solid(fh, name, tris):
    """Write a solid to an ASCII STL handle using vectorized normal computation."""
    fh.write('solid %s\n' % name)
    tris = np.asarray(tris, dtype=np.float64)
    nTris = len(tris)
    if nTris > 0:
        a = tris[:, 0, :]
        b = tris[:, 1, :]
        c = tris[:, 2, :]
        normals = np.cross(b - a, c - a)
        norms = np.linalg.norm(normals, axis=1, keepdims=True)
        np.divide(normals, norms, out=normals, where=norms > 0.0)
        # Format in chunks to keep memory modest while avoiding per-triangle Python/NumPy overhead
        chunk = 50000
        tmpl = (
            '  facet normal %.6e %.6e %.6e\n'
            '    outer loop\n'
            '      vertex %.6e %.6e %.6e\n'
            '      vertex %.6e %.6e %.6e\n'
            '      vertex %.6e %.6e %.6e\n'
            '    endloop\n'
            '  endfacet\n'
        )
        for start in range(0, nTris, chunk):
            end = min(start + chunk, nTris)
            flat = np.hstack((normals[start:end], tris[start:end].reshape(end - start, 9)))
            fh.write(''.join(tmpl % tuple(row) for row in flat.tolist()))
    fh.write('endsolid %s\n' % name)


def _clip_tris_y_le(tris, yMax, eps=1e-12):
    """Clip an (N, 3, 3) triangle array in-memory to the half-space y <= yMax."""
    tris = np.asarray(tris, dtype=np.float64)
    if len(tris) == 0:
        return tris
    d = tris[:, :, 1] - yMax
    inside = d <= eps
    count_in = inside.sum(axis=1)

    keep_all = count_in == 3
    kept_parts = []
    if np.any(keep_all):
        kept_parts.append(tris[keep_all])

    # Only iterate over triangles that actually cross y = yMax (typically a tiny fraction)
    cross_idx = np.nonzero((count_in == 1) | (count_in == 2))[0]
    new_tris = []
    for i in cross_idx:
        tri = tris[i]
        di = d[i]
        ins = inside[i]
        if count_in[i] == 1:
            k_in = int(np.nonzero(ins)[0][0])
            k_o1, k_o2 = (k_in + 1) % 3, (k_in + 2) % 3
            p_in, p_o1, p_o2 = tri[k_in], tri[k_o1], tri[k_o2]
            t1 = di[k_in] / (di[k_in] - di[k_o1])
            t2 = di[k_in] / (di[k_in] - di[k_o2])
            q1 = p_in + t1 * (p_o1 - p_in)
            q2 = p_in + t2 * (p_o2 - p_in)
            q1[1] = yMax
            q2[1] = yMax
            new_tris.append([p_in, q1, q2])
        else:
            k_out = int(np.nonzero(~ins)[0][0])
            k_i1, k_i2 = (k_out + 1) % 3, (k_out + 2) % 3
            p_out, p_i1, p_i2 = tri[k_out], tri[k_i1], tri[k_i2]
            t1 = di[k_i1] / (di[k_i1] - di[k_out])
            t2 = di[k_i2] / (di[k_i2] - di[k_out])
            q1 = p_i1 + t1 * (p_out - p_i1)
            q2 = p_i2 + t2 * (p_out - p_i2)
            q1[1] = yMax
            q2[1] = yMax
            new_tris.append([p_i1, p_i2, q2])
            new_tris.append([p_i1, q2, q1])

    if new_tris:
        kept_parts.append(np.asarray(new_tris, dtype=np.float64))
    if not kept_parts:
        return np.empty((0, 3, 3), dtype=np.float64)
    return np.concatenate(kept_parts, axis=0)


def computeCombinedStlStamp(geomDict, fullCaseSetupDict, triDir, pidSplitting=False):
    """Compute a deterministic stamp covering every input to combined.stl."""
    minX, minY, minZ, maxX, maxY, maxZ, simSym = computeDomainBounds(fullCaseSetupDict)
    bc = fullCaseSetupDict['BC_SETUP']
    geomInputs = []
    for geom, meta in geomDict.items():
        geomName = stripExt(geom)
        if geomName.split('-')[0] in _NON_WALL_PREFIXES:
            continue
        srcPath = os.path.join(triDir, geom)
        if os.path.isfile(srcPath):
            realPath = os.path.realpath(srcPath)
            st = os.stat(realPath)
            geomInputs.append([geom, realPath, st.st_size, st.st_mtime_ns, float(meta['scale'])])
        else:
            geomInputs.append([geom, '', -1, -1, float(meta['scale'])])

    payload = {
        'bounds': [minX, minY, minZ, maxX, maxY, maxZ],
        'simSym': simSym,
        'refCor': [float(v) for v in bc['REFCOR'][:3]],
        'roll': float(bc.get('DOMAIN_ROLL', ['0'])[0]),
        'pitch': float(bc.get('DOMAIN_PITCH', ['0'])[0]),
        'pidSplitting': bool(pidSplitting),
        'geoms': geomInputs,
    }
    raw = json.dumps(payload, sort_keys=True).encode('utf-8')
    return hashlib.sha256(raw).hexdigest()


def isCombinedStlUpToDate(geomDict, fullCaseSetupDict, triDir, outPath, pidSplitting=False):
    """Return True if outPath exists, is non-empty, and matches its sidecar stamp."""
    stampPath = outPath + '.stamp'
    if not (os.path.isfile(outPath) and os.path.getsize(outPath) > 0 and os.path.isfile(stampPath)):
        return False
    try:
        with open(stampPath, 'r') as sf:
            stored = json.load(sf)
        expected = computeCombinedStlStamp(geomDict, fullCaseSetupDict, triDir, pidSplitting=pidSplitting)
        return stored.get('hash') == expected
    except (OSError, ValueError, TypeError):
        return False


def buildCombinedAeroStl(geomDict, fullCaseSetupDict, triDir, outPath, pidSplitting=False, preloadedTris=None, verbose=False):
    """Build combined multi-solid ASCII STL (domain box + aero geometries).

    When ``pidSplitting=True``, emits one sanitized STL solid per PID (needed
    for per-PID layers/sizing/BCs from pidRules). ``preloadedTris`` optionally
    maps geometry filename -> ``{pid: ndarray}`` to avoid reading files twice.
    When ``SIM_SYM = half``, clips geometry triangles in-memory to ``y <= maxY``
    so source files stay untouched and ``y-max`` remains cleanly planar.
    """
    tStart = time.perf_counter()
    minX, minY, minZ, maxX, maxY, maxZ, simSym = computeDomainBounds(fullCaseSetupDict)
    clipHalf = (simSym == 'half')
    bc = fullCaseSetupDict['BC_SETUP']
    refCor = np.array([float(v) for v in bc['REFCOR'][:3]], dtype=np.float64)
    rollRad = math.radians(float(bc.get('DOMAIN_ROLL', ['0'])[0]))
    pitchRad = math.radians(float(bc.get('DOMAIN_PITCH', ['0'])[0]))
    R = _rot_y(pitchRad) @ _rot_x(rollRad)

    corners = np.array([
        [minX, minY, minZ],
        [maxX, minY, minZ],
        [maxX, maxY, minZ],
        [minX, maxY, minZ],
        [minX, minY, maxZ],
        [maxX, minY, maxZ],
        [maxX, maxY, maxZ],
        [minX, maxY, maxZ],
    ], dtype=np.float64)
    if abs(rollRad) > 1e-12 or abs(pitchRad) > 1e-12:
        corners = (R @ (corners - refCor).T).T + refCor

    boxPatches = {
        'x-min': np.array([[corners[0], corners[4], corners[7]], [corners[0], corners[7], corners[3]]]),
        'x-max': np.array([[corners[2], corners[6], corners[5]], [corners[2], corners[5], corners[1]]]),
        'y-min': np.array([[corners[1], corners[5], corners[4]], [corners[1], corners[4], corners[0]]]),
        'y-max': np.array([[corners[3], corners[7], corners[6]], [corners[3], corners[6], corners[2]]]),
        'z-min': np.array([[corners[0], corners[3], corners[2]], [corners[0], corners[2], corners[1]]]),
        'z-max': np.array([[corners[4], corners[5], corners[6]], [corners[4], corners[6], corners[7]]]),
    }

    os.makedirs(os.path.dirname(outPath) or '.', exist_ok=True)
    included = []
    with open(outPath, 'w') as fh:
        for pname, tris in boxPatches.items():
            _write_ascii_stl_solid(fh, pname, tris)

        for geom, meta in geomDict.items():
            geomName = stripExt(geom)
            prefix = geomName.split('-')[0]
            if prefix in _NON_WALL_PREFIXES:
                print('\t\tStokesMesh: skipping non-wall geometry %s' % geomName)
                continue
            srcPath = os.path.join(triDir, geom)
            if not os.path.isfile(srcPath):
                sys.exit('ERROR! TriSurface %s not found at %s!' % (geom, srcPath))
            scale = float(meta['scale'])
            if preloadedTris is not None and geom in preloadedTris:
                trisByPid = preloadedTris[geom]
            else:
                trisByPid = geometryIO.readSurfaceTriangles(srcPath)
            nonEmpty = {pid: t for pid, t in trisByPid.items() if len(t) > 0}
            if not nonEmpty:
                print('\t\tWARNING! No triangles found in %s, skipping.' % geom)
                continue
            if pidSplitting:
                for pid, tris in nonEmpty.items():
                    tSolid = time.perf_counter()
                    if abs(scale - 1.0) > 1e-12:
                        tris = tris * scale
                    if clipHalf:
                        tris = _clip_tris_y_le(tris, maxY)
                        if len(tris) == 0:
                            continue
                    solidName = pidRules.sanitize_pid_name(pid) if pid else pidRules.sanitize_pid_name(geomName)
                    _write_ascii_stl_solid(fh, solidName, tris)
                    included.append(solidName)
                    if verbose:
                        print('\t\t[verbose] Wrote PID solid %-35s (%d tris) in %.2f s'
                              % (solidName, len(tris), time.perf_counter() - tSolid), flush=True)
                    else:
                        print('\t\tStokesMesh: added PID solid %s (%d tris)' % (solidName, len(tris)))
            else:
                tSolid = time.perf_counter()
                tris = np.concatenate(list(nonEmpty.values()), axis=0)
                if abs(scale - 1.0) > 1e-12:
                    tris = tris * scale
                if clipHalf:
                    tris = _clip_tris_y_le(tris, maxY)
                    if len(tris) == 0:
                        continue
                _write_ascii_stl_solid(fh, geomName, tris)
                included.append(geomName)
                if verbose:
                    print('\t\t[verbose] Wrote solid %-35s (%d tris) in %.2f s'
                          % (geomName, len(tris), time.perf_counter() - tSolid), flush=True)
                else:
                    print('\t\tStokesMesh: added solid %s (%d tris)' % (geomName, len(tris)))

    if verbose:
        print('\t\t[verbose] Total combined STL build time: %.2f s' % (time.perf_counter() - tStart), flush=True)
    print('\t\tWrote combined STL: %s (%d aero solids)' % (outPath, len(included)))
    try:
        stampHash = computeCombinedStlStamp(geomDict, fullCaseSetupDict, triDir, pidSplitting=pidSplitting)
        with open(outPath + '.stamp', 'w') as sf:
            json.dump({'hash': stampHash, 'solids': len(included)}, sf)
    except OSError:
        pass
    return included


def _load_wake_boxes(templateLoc, fullCaseSetupDict, baseCellSize):
    ref = fullCaseSetupDict.get('GLOBAL_REFINEMENT', {})
    wakeRefType = ref.get('DEFAULT_WAKE_REF', ['default'])[0]
    if wakeRefType.lower() in ('default', 'true'):
        wakePath = os.path.join(templateLoc, 'defaultRefinements', 'defaultWake')
    elif wakeRefType.lower() == 'false':
        return []
    else:
        wakePath = os.path.join(templateLoc, 'defaultRefinements', wakeRefType)
    if not os.path.isfile(wakePath):
        return []

    cfg = configparser.ConfigParser()
    cfg.optionxform = str
    with open(wakePath, 'r') as f:
        cfg.read_file(f)

    boxes = []
    for section in cfg.sections():
        try:
            bmin = np.array([float(v) for v in cfg[section]['MIN'].split()], dtype=np.float64)
            bmax = np.array([float(v) for v in cfg[section]['MAX'].split()], dtype=np.float64)
            lvl = int(cfg[section]['REF_LEVEL'])
        except (KeyError, ValueError):
            continue
        centre = 0.5 * (bmin + bmax)
        length = np.abs(bmax - bmin)
        cellSize = baseCellSize / (2.0 ** lvl)
        boxes.append((section, centre, length, cellSize))
    return boxes


def writeStokesMeshDict(geomDict, fullCaseSetupDict, templateLoc, outputPath='system/meshDict', resolvedPids=None):
    """Write system/meshDict for StokesMesh cartesianMesh external aero runs.

    When ``resolvedPids`` (list of dicts from ``pidRules.resolve_pid``) is
    provided, emits per-PID ``localRefinement``, ``patchBoundaryLayers``, and
    ``renameBoundary`` entries; otherwise falls back to file-level ``geomDict``.
    """
    cfg = getStokesMeshConfig(fullCaseSetupDict)
    bc = fullCaseSetupDict['BC_SETUP']
    ref = fullCaseSetupDict['GLOBAL_REFINEMENT']
    simSym = fullCaseSetupDict['GLOBAL_SIM_CONTROL']['SIM_SYM'][0].lower()

    baseCellSize = float(bc['BASE_CELL_SIZE'][0])
    layerType = ref.get('LAYER_TYPE', ['relative'])[0].strip().lower()
    firstLayerHeight = float(ref.get('FIRST_LAYER_HEIGHT', ['0'])[0])
    surfaceFile = 'constant/triSurface/combined_clean.stl' if cfg['surfaceCleanMerge'] > 0.0 else 'constant/triSurface/combined.stl'

    localRefLines = []
    patchLayerLines = []
    patchRenameLines = []
    minCellSize = baseCellSize

    if resolvedPids:
        for row in resolvedPids:
            if row['bc_type'] == 'ignore':
                continue
            name = row['safe_name']
            cellSize = float(row['cell_size_m'])
            minCellSize = min(minCellSize, cellSize)
            localRefLines.append('    "%s"\n    {\n        cellSize %.6g;\n    }' % (name, cellSize))
            if row['layers'] > 0:
                block = [
                    '        "%s"' % name,
                    '        {',
                    '            nLayers %d;' % int(row['layers']),
                    '            thicknessRatio %.6g;' % float(row['expansion']),
                ]
                if row['layer_type'] == 'absolute' and row['first_layer_height']:
                    block.append('            maxFirstLayerThickness %.6g;' % float(row['first_layer_height']))
                block.append('        }')
                patchLayerLines.append('\n'.join(block))
            ofType = 'symmetryPlane' if row['bc_type'] == 'symmetry' else ('patch' if row['bc_type'] in ('fan', 'porous', 'mrf') else 'wall')
            patchRenameLines.append('        "%s" { type %s; newName %s; }' % (name, ofType, name))
    else:
        for geom, meta in geomDict.items():
            geomName = stripExt(geom)
            if geomName.split('-')[0] in _NON_WALL_PREFIXES:
                continue
            refLevel = int(meta['refinement'])
            cellSize = baseCellSize / (2.0 ** refLevel)
            minCellSize = min(minCellSize, cellSize)
            localRefLines.append('    "%s"\n    {\n        cellSize %.6g;\n    }' % (geomName, cellSize))

            nLayers = int(meta['layers'])
            if nLayers > 0:
                expRatio = float(meta['expansion'])
                block = [
                    '        "%s"' % geomName,
                    '        {',
                    '            nLayers %d;' % nLayers,
                    '            thicknessRatio %.6g;' % expRatio,
                ]
                if layerType == 'absolute' and firstLayerHeight > 0.0:
                    block.append('            maxFirstLayerThickness %.6g;' % firstLayerHeight)
                block.append('        }')
                patchLayerLines.append('\n'.join(block))

            patchRenameLines.append('        "%s" { type wall; newName %s; }' % (geomName, geomName))

    wakeLines = []
    for name, centre, length, cellSize in _load_wake_boxes(templateLoc, fullCaseSetupDict, baseCellSize):
        minCellSize = min(minCellSize, cellSize)
        wakeLines.append(
            '    %s\n    {\n'
            '        type     box;\n'
            '        centre   (%.6g %.6g %.6g);\n'
            '        lengthX  %.6g;\n'
            '        lengthY  %.6g;\n'
            '        lengthZ  %.6g;\n'
            '        cellSize %.6g;\n'
            '    }' % (name, centre[0], centre[1], centre[2], length[0], length[1], length[2], cellSize)
        )

    yMaxType = 'symmetryPlane' if simSym == 'half' else 'patch'
    yMinType = 'wall' if simSym == 'half' else 'patch'
    domainRenames = [
        '        "x-min" { type patch; newName x-min; }',
        '        "x-max" { type patch; newName x-max; }',
        '        "y-min" { type %s; newName y-min; }' % yMinType,
        '        "y-max" { type %s; newName y-max; }' % yMaxType,
        '        "z-min" { type wall; newName z-min; }',
        '        "z-max" { type wall; newName z-max; }',
    ]

    content = '''/*--------------------------------*- C++ -*----------------------------------*\\
| =========                 |                                                 |
| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\\\    /   O peration     | Version:  v2112                                 |
|   \\\\  /    A nd           | Website:  www.openfoam.com                      |
|    \\\\/     M anipulation  |                                                 |
\\*---------------------------------------------------------------------------*/
FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      meshDict;
}
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

surfaceFile "%s";

maxCellSize      %.6g;
minCellSize      %.6g;
boundaryCellSize %.6g;

keepCellsIntersectingBoundary 0;

localRefinement
{
%s
}

objectRefinements
{
%s
}

boundaryLayers
{
    patchBoundaryLayers
    {
%s
    }
    optimiseLayer 1;
}

renameBoundary
{
    newPatchNames
    {
%s
    }
}

// ************************************************************************* //
''' % (
        surfaceFile,
        baseCellSize,
        minCellSize,
        baseCellSize,
        '\n'.join(localRefLines),
        '\n'.join(wakeLines),
        '\n'.join(patchLayerLines),
        '\n'.join(domainRenames + patchRenameLines),
    )

    os.makedirs(os.path.dirname(outputPath) or '.', exist_ok=True)
    with open(outputPath, 'w') as f:
        f.write(content)
    print('\t\tWrote StokesMesh dictionary: %s' % outputPath)
    return outputPath


def buildStokesMeshScript(fullCaseSetupDict, execDir, clusterDict=None):
    """Build the shell script body for external-aero StokesMesh meshing.

    When ``clusterDict`` (loaded from the selected template's
    ``defaultCluster/slurm/clusterDict``) is provided, preserves the template's
    SLURM header (single-node, without ANSA license requests), OpenFOAM
    environment sourcing (``precision``), and post-mesh hooks
    (``decomposePar``, ``renumberMesh``, ``checkMesh``, ``exportEnsightMesh``,
    ``postProcessingMesh``).
    """
    cfg = getStokesMeshConfig(fullCaseSetupDict)
    defaultBin = os.path.join(execDir, 'thirdParty', 'stokesmesh', 'bin')

    tplSection = {}
    if isinstance(clusterDict, dict):
        if 'stokesmesh' in clusterDict:
            tplSection = clusterDict['stokesmesh']
        elif 'ansaMesh' in clusterDict:
            tplSection = clusterDict['ansaMesh']
        elif 'snappyHexMesh' in clusterDict:
            tplSection = clusterDict['snappyHexMesh']

    # Header: reuse template SLURM header, single-node (StokesMesh is threaded), strip ANSA license flag
    if 'header' in tplSection:
        headerLines = []
        for rawLine in str(tplSection['header']).splitlines():
            stripped = rawLine.strip()
            if stripped.startswith('#SBATCH -L ansa'):
                continue
            if stripped.startswith('#SBATCH --nodes='):
                headerLines.append('#SBATCH --nodes=1')
            else:
                headerLines.append(rawLine)
        headerBlock = '\n'.join(headerLines)
    else:
        headerBlock = '#!/bin/bash\n#SBATCH --job-name=JOB_CODE_CASENAME_SYMMETRY'

    lines = [headerBlock, '']

    if 'precision' in tplSection:
        lines.append(str(tplSection['precision']))
        lines.append('')

    lines.append(
        'rm -rf processor* log.cartesianMesh log.stokesmeshClean '
        'log.stokesmeshImprove log.stokesmeshCheck log.layersSeen '
        'log.topoSet log.decomposePar log.renumberMesh log.checkMesh'
    )

    if 'getControlDict' in tplSection:
        lines.append(str(tplSection['getControlDict']))
    else:
        lines.append(
            'if [ -f system/controlDictSimple ]; then cp system/controlDictSimple system/controlDict; '
            'elif [ -f system/controlDictPiso ]; then cp system/controlDictPiso system/controlDict; '
            'elif [ -f system/controlDictPotential ]; then cp system/controlDictPotential system/controlDict; fi'
        )

    if 'getFvDict' in tplSection:
        lines.append(str(tplSection['getFvDict']))

    lines.extend([
        'SMBIN=""',
        'for cand in "${STOKESMESH_BIN:-}" "%s" "${FOAM_USER_APPBIN:-}"; do' % defaultBin,
        '    if [ -n "$cand" ] && [ -x "$cand/cartesianMesh" ] && [ -x "$cand/stokesmesh" ]; then',
        '        SMBIN="$cand"; break',
        '    fi',
        'done',
        'if [ -z "$SMBIN" ]; then',
        '    FOUND_SM="$(command -v stokesmesh 2>/dev/null || true)"',
        '    if [ -n "$FOUND_SM" ]; then',
        '        cand="$(dirname "$FOUND_SM")"',
        '        if [ -x "$cand/cartesianMesh" ]; then SMBIN="$cand"; fi',
        '    fi',
        'fi',
        'if [ -z "$SMBIN" ]; then',
        '    echo "ERROR: StokesMesh binaries (cartesianMesh + stokesmesh) not found." >&2',
        '    echo "Build once for this OpenFOAM version with:" >&2',
        '    echo "  STOKESMESH_SRC=/path/to/StokesMesh %s/meshUtilities/buildStokesMesh.sh" >&2' % execDir,
        '    echo "Or set STOKESMESH_BIN=/path/to/stokesmesh/bin." >&2',
        '    exit 1',
        'fi',
        'echo "Using StokesMesh binaries from: $SMBIN"',
        'export OMP_NUM_THREADS=%d' % cfg['threads'],
    ])

    if cfg['surfaceCleanMerge'] > 0.0:
        lines.append(
            'echo "running stokesmesh surface-clean..."\n'
            '"$SMBIN/stokesmesh" surface-clean constant/triSurface/combined.stl '
            '-o constant/triSurface/combined_clean.stl --merge %.6g >> log.stokesmeshClean 2>&1 || exit 1'
            % cfg['surfaceCleanMerge']
        )

    lines.append(
        'echo "running cartesianMesh..."\n'
        '"$SMBIN/cartesianMesh" >> log.cartesianMesh 2>&1 || exit 1'
    )

    if cfg['improve']:
        joinFlag = ' --join' if cfg['join'] else ''
        lines.append(
            'echo "running stokesmesh improve..."\n'
            '"$SMBIN/stokesmesh" improve . --non-orthogonality %.6g --skewness %.6g --passes %d%s >> log.stokesmeshImprove 2>&1 || exit 1'
            % (cfg['nonOrtho'], cfg['skewness'], cfg['passes'], joinFlag)
        )

    lines.extend([
        'echo "running stokesmesh check..."',
        '"$SMBIN/stokesmesh" check . >> log.stokesmeshCheck 2>&1 || true',
        'echo "running stokesmesh layers-seen..."',
        '"$SMBIN/stokesmesh" layers-seen . >> log.layersSeen 2>&1 || true',
        'if [ -f system/topoSetDict ]; then echo "running topoSet for porous/MRF zones..."; topoSet >> log.topoSet 2>&1 || exit 1; fi',
    ])

    for hook in ('decomposePar', 'renumberMesh', 'checkMesh', 'exportEnsightMesh', 'postProcessingMesh'):
        if hook in tplSection:
            lines.append(str(tplSection[hook]))
    if 'decomposePar' not in tplSection:
        lines.append('echo "running decomposePar..."')
        lines.append('decomposePar -copyZero -constant >> log.decomposePar 2>&1 || exit 1')

    return '\n'.join(lines) + '\n'
