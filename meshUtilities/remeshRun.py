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

#remeshing steps for the runScript solve loop (internalSetup MESH_MOTION REMESH auto)
#the case mesh is seg01, the other meshes are full cases in meshes/<seg> made at their start angle
#(system/remeshSegments). a remeshed time directory holds the new mesh (polyMesh incl. points0 and a
#remeshSegment marker), the solver restarts from it and stops at the end angle of that mesh.
#usage, from the case directory:
#  python3 remeshRun.py next               prints "solve <seg> <time>", "map <seg> <time>", "combine <seg> <time>"
#                                          (a map whose fill / mass fix did not finish) or "done"
#  python3 remeshRun.py prepare <seg> <time> sets meshes/<seg>/system/controlDict to start at <time> (mapFieldsPar target)
#  python3 remeshRun.py graft <seg> <time> moves the fields mapped onto meshes/<seg> (mapFieldsPar) and the mesh
#                                          into processor*/<time>, ready for the restart
#stdlib only so it runs on cluster nodes

import os
import re
import sys
import glob
import gzip
import shlex
import shutil
import argparse
import subprocess
import configparser
from concurrent.futures import ThreadPoolExecutor


stateFile = '.remeshState'
markerName = 'remeshSegment'


def readSegments(caseDir='.'):
    #[(name, start angle, end angle)], angles in deg mod 360
    path = os.path.join(caseDir, 'system', 'remeshSegments')
    if not os.path.isfile(path):
        sys.exit('ERROR! %s not found: the case was not set up for remeshing' % (path))
    segments = []
    with open(path) as f:
        for line in f:
            words = line.split()
            if not words or words[0].startswith('#'):
                continue
            segments.append((words[0], float(words[1]), float(words[2])))
    if not segments:
        sys.exit('ERROR! %s lists no meshes' % (path))
    return segments


def readEntry(path, key):
    #value of a top-level "key value;" entry of an OpenFOAM dictionary, None if missing
    if not os.path.isfile(path):
        return None
    with open(path) as f:
        text = f.read()
    m = re.search(r'^\s*%s\s+([^;]+);' % (re.escape(key)), text, re.MULTILINE)
    return m.group(1).strip() if m else None


def timeDirs(procDir):
    #numeric time directories, sorted: [(value, name)]
    times = []
    for name in os.listdir(procDir):
        if not os.path.isdir(os.path.join(procDir, name)):
            continue
        try:
            times.append((float(name), name))
        except ValueError:
            continue
    return sorted(times)


def setAsideIncomplete(procDirs):
    #a time directory without p is from a step that did not finish: the crank motion solver writes uniform/crankState
    #at the start of a write step, the fields only come at its end, so a solver that crashed in that step left a time
    #with the stop angle and no fields (the loop then took it as a segment end, the map found no gas). Renamed to
    #<time>.incomplete in every processor (OpenFOAM and this loop skip it), nothing is deleted
    moved = []
    while True:
        times = timeDirs(procDirs[0])
        if not times:
            break
        tValue, tName = times[-1]
        timeDir = os.path.join(procDirs[0], tName)
        if not os.path.isfile(os.path.join(timeDir, 'uniform', 'crankState')) or \
           any(os.path.isfile(os.path.join(timeDir, name)) for name in ('p', 'p.gz', 'p_rgh', 'p_rgh.gz')):
            break
        for procDir in procDirs:
            src = os.path.join(procDir, tName)
            if os.path.isdir(src):
                dst = src + '.incomplete'
                n = 1
                while os.path.exists(dst):
                    n += 1
                    dst = '%s.incomplete%d' % (src, n)
                os.rename(src, dst)
        moved.append(tName)
    if moved:
        sys.stderr.write('time %s had no fields (a step that did not finish): renamed to <time>.incomplete in every '
                         'processor directory\n' % (', '.join(moved)))
    return moved


def findTime(procDir, value):
    #name of the time directory matching value (a name written with fewer digits still matches)
    for t, name in timeDirs(procDir):
        if abs(t - value) <= 1e-12 + 1e-6*abs(value):
            return name
    return None


def prepare(seg, timeName):
    #mapFieldsPar writes into the target's start time: the exact time name, with enough digits for the directory name
    #(foamDictionary -set rounds to 6 digits)
    path = os.path.join('meshes', seg, 'system', 'controlDict')
    with open(path) as f:
        text = f.read()
    for key, value in (('startFrom', 'startTime'), ('startTime', timeName), ('timePrecision', '15')):
        entry = r'^(\s*%s\s+)[^;]+;' % (key)
        if re.search(entry, text, flags=re.MULTILINE):
            text = re.sub(entry, r'\g<1>%s;' % (value), text, flags=re.MULTILINE)
        else:
            text = text.rstrip() + '\n%s %s;\n' % (key, value)
    with open(path, 'w') as f:
        f.write(text)


def segmentOf(theta, segments, tol=1e-6):
    #mesh whose crank angle range holds theta; a crank angle a hair before a segment start counts as that segment
    for name, a0, a1 in segments:
        span = (a1 - a0) % 360.0 or 360.0
        if (theta - a0 + tol) % 360.0 < span:
            return name
    sys.exit('ERROR! crank angle %.6g deg is in no remeshing segment' % (theta))


def meshSegment(procDir, timeValue):
    #mesh of a time: the latest remeshed time directory up to it (polyMesh/faces + marker), else the case mesh
    for t, name in reversed(timeDirs(procDir)):
        if t > timeValue + 1e-12 + 1e-9*abs(timeValue):
            continue
        meshDir = os.path.join(procDir, name, 'polyMesh')
        if os.path.isfile(os.path.join(meshDir, 'faces')) or os.path.isfile(os.path.join(meshDir, 'faces.gz')):
            marker = os.path.join(meshDir, markerName)
            if not os.path.isfile(marker):
                sys.exit('ERROR! %s has a mesh but no %s marker (not written by remeshRun.py)' % (meshDir, markerName))
            with open(marker) as f:
                return f.read().split()[0]
    return 'seg01'


def crankAngle(procDir, timeName):
    #accumulated crank angle (deg) written by the crank motion solver, None before the first write
    value = readEntry(os.path.join(procDir, timeName, 'uniform', 'crankState'), 'theta')
    return float(value) if value is not None else None


def _laplacianCycleParams(caseDir='.'):
    #for displacementLaplacian remeshing (detected by system/pointDisplacement.seg01):
    #return (freq, nCycles) from fullCaseSetupDict/internalSetup, else None (exact legacy crank path)
    if not os.path.isfile(os.path.join(caseDir, 'system', 'pointDisplacement.seg01')):
        return None
    for name in ('fullCaseSetupDict', 'internalSetup'):
        path = os.path.join(caseDir, name)
        if not os.path.isfile(path):
            continue
        cfg = configparser.ConfigParser()
        cfg.optionxform = str
        with open(path) as f:
            cfg.read_file(f)
        if cfg.has_section('GLOBAL_CONTROL'):
            freq = float(cfg.get('GLOBAL_CONTROL', 'FREQ', fallback='5').strip())
            nCycles = float(cfg.get('GLOBAL_CONTROL', 'N_CYCLES', fallback='1').strip())
            return freq, nCycles
    return None


def _shiftPointDisplacementTimes(srcPath, dstPath, dtShift):
    with open(srcPath) as f:
        text = f.read()
    if abs(dtShift) > 1e-12:
        #shift uniformValue table timestamps: (t (0 0 dz))
        text = re.sub(
            r'(\(\s*)([0-9eE.+-]+)(\s+\(0 0 )',
            lambda m: '%s%.10g%s' % (m.group(1), float(m.group(2)) + dtShift, m.group(3)),
            text,
        )
        #shift linearBarrelMotion codedFixedValue ts[] array
        def _shiftTs(m):
            vals = [float(x.strip()) + dtShift for x in m.group(2).split(',')]
            return m.group(1) + ', '.join('%.10g' % (v) for v in vals) + m.group(3)
        text = re.sub(r'(const scalar ts\[\]\s*=\s*\{)([^}]+)(\};)', _shiftTs, text)
    with open(dstPath, 'w') as f:
        f.write(text)


def _setControlDictEndTime(controlDict, endTimeVal, writeIntervalVal=None):
    with open(controlDict) as f:
        text = f.read()
    text = re.sub(
        r'^(\s*endTime\s+)[^;]+;',
        r'\g<1>%.10g;' % (endTimeVal),
        text,
        flags=re.MULTILINE,
    )
    if writeIntervalVal is not None:
        text = re.sub(
            r'^(\s*writeInterval\s+)[^;]+;',
            r'\g<1>%.10g;' % (writeIntervalVal),
            text,
            flags=re.MULTILINE,
        )
    with open(controlDict, 'w') as f:
        f.write(text)


def useDynamicMeshDict(seg, dtShift=0.0):
    shutil.copyfile(os.path.join('constant', 'dynamicMeshDict.%s' % (seg)), os.path.join('constant', 'dynamicMeshDict'))
    segPd = os.path.join('system', 'pointDisplacement.%s' % (seg))
    if os.path.isfile(segPd):
        _shiftPointDisplacementTimes(segPd, os.path.join('system', 'pointDisplacement'), dtShift)


def lastTimeStep(procDir, timeName, controlDict):
    #last actual time step from processor0/<time>/uniform/time, falling back to controlDict deltaT (never maxDeltaT)
    val = readEntry(os.path.join(procDir, timeName, 'uniform', 'time'), 'deltaT')
    if val is None:
        val = readEntry(controlDict, 'deltaT')
    return float(val) if val is not None else 0.0


def nextStep():
    segments = readSegments()
    procDirs = sorted(glob.glob('processor[0-9]*'))
    if not procDirs:
        sys.exit('ERROR! no processor directories: the case is not decomposed')
    procDir = procDirs[0]
    controlDict = os.path.join('system', 'controlDict')
    lapParams = _laplacianCycleParams('.')
    if lapParams is not None:
        freq, nCycles = lapParams
        period = 1.0/freq
        endTime = nCycles*period
    else:
        endTime = float(readEntry(controlDict, 'endTime'))
    setAsideIncomplete(procDirs)
    tValue, tName = timeDirs(procDir)[-1]
    #the solver writes its last step and stops within one step of endTime (crank solver, remeshing)
    lastStep = lastTimeStep(procDir, tName, controlDict)
    if tValue >= endTime - lastStep - 1e-12:
        return 'done'
    if lapParams is not None:
        freq, nCycles = lapParams
        period = 1.0/freq
        startAngle = segments[0][1]
        theta = (startAngle + tValue*360.0*freq) % 360.0
        cycle = int((tValue + 1e-9)//period)
        dtShift = cycle*period
    else:
        theta = crankAngle(procDir, tName)
        if theta is None:
            #no crank state yet (start of the run): the start angle of the case mesh
            theta = segments[0][1]
        dtShift = 0.0
    seg = segmentOf(theta, segments)
    mesh = meshSegment(procDir, tValue)
    if seg != mesh:
        return 'map %s %s' % (seg, tName)
    #a map that did not finish: remeshMassFix -combine removes remeshCover as its very last step, so a grafted time
    #that still has it ended between the graft and the mass fix (the solver would start on unfilled cells)
    if any(os.path.isfile(os.path.join(procDir, tName, name)) for name in ('remeshCover', 'remeshCover.gz')):
        return 'combine %s %s' % (seg, tName)
    #the solver has to get past this time, otherwise the loop would run it again forever
    last = open(stateFile).read().split() if os.path.isfile(stateFile) else []
    if last[:2] == ['solve', tName]:
        sys.exit('ERROR! the solver stopped at t = %s again without reaching the next mesh, see the solver log' % (tName))
    with open(stateFile, 'w') as f:
        f.write('solve %s %s\n' % (tName, seg))
    useDynamicMeshDict(seg, dtShift=dtShift)
    if lapParams is not None:
        freq, nCycles = lapParams
        period = 1.0/freq
        startAngle = segments[0][1]
        segTuple = next(s for s in segments if s[0] == seg)
        relEnd = (segTuple[2] - startAngle) % 360.0
        if relEnd <= 1e-9:
            relEnd = 360.0
        tSegEnd = min(endTime, dtShift + relEnd/(360.0*freq))
        #ensure OpenFOAM writes the exact segment handoff time even when the segment is shorter than writeInterval
        wInt = max(1e-9, tSegEnd - tValue)
        _setControlDictEndTime(controlDict, tSegEnd, writeIntervalVal=wInt)
    return 'solve %s %s' % (seg, tName)


def writePoints0(meshDir):
    #points0 of the new mesh = its points (the motion solver reads points0 from the latest time that has one)
    #midpoint remeshing already stores points0 (at the meshing angle) in constant/polyMesh: preserve it
    if any(os.path.isfile(os.path.join(meshDir, name)) for name in ('points0', 'points0.gz')):
        return
    for name, opener in (('points', open), ('points.gz', gzip.open)):
        src = os.path.join(meshDir, name)
        if not os.path.isfile(src):
            continue
        with opener(src, 'rb') as f:
            data = f.read()
        head = re.sub(rb'(object\s+)points;', rb'\1points0;', data[:2000], count=1)
        with opener(os.path.join(meshDir, name.replace('points', 'points0')), 'wb') as f:
            f.write(head + data[2000:])
        return
    sys.exit('ERROR! no points file in %s' % (meshDir))


def predeformPrep(caseDir='.'):
    #midpoint remeshing: save the undeformed points at the meshing angle as points0 and stage 0/pointDisplacement
    #before a 1-step moveDynamicMesh moves points to the segment start angle
    procDirs = sorted(glob.glob(os.path.join(caseDir, 'processor[0-9]*')))
    if not procDirs:
        sys.exit('ERROR! no processor directories in %s' % (caseDir))
    pdSrc = os.path.join(caseDir, 'system', 'pointDisplacement')
    segBase = os.path.basename(os.path.abspath(caseDir))
    if segBase.startswith('seg'):
        segPd = os.path.join(caseDir, 'system', 'pointDisplacement.%s' % (segBase))
        if os.path.isfile(segPd):
            pdSrc = segPd
    for procDir in procDirs:
        writePoints0(os.path.join(procDir, 'constant', 'polyMesh'))
        zeroDir = os.path.join(procDir, '0')
        os.makedirs(zeroDir, exist_ok=True)
        shutil.copyfile(pdSrc, os.path.join(zeroDir, 'pointDisplacement'))


def predeformApply(caseDir='.'):
    #midpoint remeshing: replace constant/polyMesh/points with the pre-deformed points at the start angle
    #(keeping constant/polyMesh/points0 at the meshing angle) and remove the temporary time directory
    procDirs = sorted(glob.glob(os.path.join(caseDir, 'processor[0-9]*')))
    if not procDirs:
        sys.exit('ERROR! no processor directories in %s' % (caseDir))
    movedTimes = [(t, n) for t, n in timeDirs(procDirs[0]) if t > 0]
    if not movedTimes:
        sys.exit('ERROR! no moved time directory found in %s after pre-deformation' % (procDirs[0]))
    tName = movedTimes[-1][1]
    for procDir in procDirs:
        movedDir = os.path.join(procDir, tName)
        movedMesh = os.path.join(movedDir, 'polyMesh')
        constMesh = os.path.join(procDir, 'constant', 'polyMesh')
        srcName = next((n for n in ('points', 'points.gz') if os.path.isfile(os.path.join(movedMesh, n))), None)
        if srcName is None:
            sys.exit('ERROR! no points file in %s' % (movedMesh))
        for old in ('points', 'points.gz'):
            oldPath = os.path.join(constMesh, old)
            if os.path.isfile(oldPath) or os.path.islink(oldPath):
                os.remove(oldPath)
        shutil.move(os.path.join(movedMesh, srcName), os.path.join(constMesh, srcName))
        for _, mt in movedTimes:
            p = os.path.join(procDir, mt)
            if os.path.isdir(p):
                shutil.rmtree(p)
        pd = os.path.join(procDir, '0', 'pointDisplacement')
        if os.path.isfile(pd):
            os.remove(pd)
        zeroDir = os.path.join(procDir, '0')
        if os.path.isdir(zeroDir) and not os.listdir(zeroDir):
            os.rmdir(zeroDir)
    postDir = os.path.join(caseDir, 'postProcessing')
    if os.path.isdir(postDir):
        shutil.rmtree(postDir)


def setDeltaT(timeDir, deltaT):
    #restart time step (uniform/time), the adjustable time step ramps it up again
    path = os.path.join(timeDir, 'uniform', 'time')
    if not os.path.isfile(path):
        return
    with open(path) as f:
        text = f.read()
    text = re.sub(r'^(\s*deltaT0?\s+)[^;]+;', r'\g<1>%s;' % (deltaT), text, flags=re.MULTILINE)
    with open(path, 'w') as f:
        f.write(text)


def linkTree(src, dst):
    #hard links of the segment mesh files (no copy: the case is on a busy disk, copying 36 processor meshes took
    #5 min per map), a copy where links are not possible. OpenFOAM never rewrites the files of its start time
    os.makedirs(dst)
    for entry in os.listdir(src):
        path = os.path.join(src, entry)
        if os.path.isdir(path):
            linkTree(path, os.path.join(dst, entry))
            continue
        try:
            os.link(path, os.path.join(dst, entry))
        except OSError:
            shutil.copy2(path, os.path.join(dst, entry))


def _hasPolyMeshFaces(procDir, timeName):
    meshDir = os.path.join(procDir, timeName, 'polyMesh')
    return (os.path.isfile(os.path.join(meshDir, 'faces'))
            or os.path.isfile(os.path.join(meshDir, 'faces.gz')))


def pruneOldTimes(procDirs=None, purgeWrite=None):
    #Enforce controlDict purgeWrite across remesh segment restarts: OpenFOAM only purges writes from
    #the current solver invocation, so earlier segments' time directories would otherwise accumulate.
    #Always keeps 0/, the latest purgeWrite non-zero times, and the most recent mesh-anchor time
    #(polyMesh/faces) at or before the oldest kept time so mesh topology stays valid for export/restart.
    if procDirs is None:
        procDirs = sorted(glob.glob('processor[0-9]*'))
    if not procDirs:
        return []
    if purgeWrite is None:
        raw = readEntry(os.path.join('system', 'controlDict'), 'purgeWrite')
        try:
            purgeWrite = int(raw) if raw is not None else 0
        except ValueError:
            purgeWrite = 0
    if purgeWrite <= 0:
        return []
    proc0 = procDirs[0]
    times = timeDirs(proc0)
    nonZero = [(t, name) for t, name in times if t > 0.0]
    if len(nonZero) <= purgeWrite:
        return []
    keepNames = {name for t, name in times if t == 0.0}
    recent = nonZero[-purgeWrite:]
    keepNames.update(name for _, name in recent)
    oldestKept = recent[0][0]
    #keep the latest remesh anchor at or before oldestKept so kept times still have their mesh topology
    for t, name in reversed(times):
        if t <= oldestKept + 1e-12 + 1e-9*abs(oldestKept) and _hasPolyMeshFaces(proc0, name):
            keepNames.add(name)
            break
    toRemove = [name for _, name in nonZero if name not in keepNames]
    if not toRemove:
        return []
    def _cleanProc(procDir):
        for name in toRemove:
            path = os.path.join(procDir, name)
            if os.path.isdir(path):
                shutil.rmtree(path, ignore_errors=True)
    with ThreadPoolExecutor(max_workers=16) as pool:
        list(pool.map(_cleanProc, procDirs))
    print('pruned %d old time director%s (purgeWrite %d): %s'
          % (len(toRemove), 'y' if len(toRemove) == 1 else 'ies', purgeWrite, ', '.join(toRemove)))
    return toRemove


def graft(seg, timeName, restartDt=None):
    segDir = os.path.join('meshes', seg)
    procDirs = sorted(glob.glob('processor[0-9]*'))
    #restart with a small time step after the map when the time step is adjustable: restartDt (REMESH_DT), else INIT_DT
    #(the controlDict deltaT). The fluxes are rebuilt from the mapped U: 1e-5 s diverged in the first step at one map
    #of an engine cycle (negative T), 1e-6 s went through it
    adjust = (readEntry(os.path.join('system', 'controlDict'), 'adjustTimeStep') or 'no').lower() in ('yes', 'on', 'true')
    initDt = (restartDt or readEntry(os.path.join('system', 'controlDict'), 'deltaT')) if adjust else None
    value = float(timeName)
    #processors in parallel (the time goes into waiting for the disk)
    with ThreadPoolExecutor(max_workers=16) as pool:
        list(pool.map(lambda procDir: graftProcessor(seg, segDir, procDir, timeName, value, initDt), procDirs))
    useDynamicMeshDict(seg)
    print('%s mesh and mapped fields in processor*/%s%s' % (seg, timeName,
                                                         ', restart time step %s' % (initDt) if initDt else ''))
    pruneOldTimes(procDirs)


def graftProcessor(seg, segDir, procDir, timeName, value, initDt):
    dst = os.path.join(procDir, timeName)
    srcName = findTime(os.path.join(segDir, procDir), value)
    if srcName is None:
        sys.exit('ERROR! %s has no mapped time %s (mapFieldsPar failed?)' % (os.path.join(segDir, procDir), timeName))
    src = os.path.join(segDir, procDir, srcName)
    #fields of the old mesh go (surface fluxes cannot be mapped), uniform/ (time, crank state) stays
    for entry in os.listdir(dst):
        if entry == 'uniform':
            continue
        path = os.path.join(dst, entry)
        if os.path.isdir(path) and not os.path.islink(path):
            shutil.rmtree(path)
        else:
            os.remove(path)
    for entry in os.listdir(src):
        if entry != 'uniform':
            shutil.move(os.path.join(src, entry), os.path.join(dst, entry))
    shutil.rmtree(src)
    #drop stale cellDisplacement mapped from the old mesh (cellMotion BC lives in libfvMotionSolvers.so, not linked by remeshMassFix)
    for stale in ('cellDisplacement', 'cellDisplacement.gz'):
        stalePath = os.path.join(dst, stale)
        if os.path.isfile(stalePath):
            os.remove(stalePath)
    meshDir = os.path.join(dst, 'polyMesh')
    linkTree(os.path.join(segDir, procDir, 'constant', 'polyMesh'), meshDir)
    writePoints0(meshDir)
    with open(os.path.join(meshDir, markerName), 'w') as f:
        f.write('%s\n' % (seg))
    segPd = os.path.join('system', 'pointDisplacement.%s' % (seg))
    pdSrc = segPd if os.path.isfile(segPd) else os.path.join('system', 'pointDisplacement')
    lapParams = _laplacianCycleParams('.')
    if lapParams is not None and os.path.isfile(segPd):
        period = 1.0/lapParams[0]
        dtShift = int((value + 1e-9)//period)*period
        _shiftPointDisplacementTimes(segPd, os.path.join(dst, 'pointDisplacement'), dtShift)
    else:
        shutil.copyfile(pdSrc, os.path.join(dst, 'pointDisplacement'))
    if initDt:
        setDeltaT(dst, initDt)


def readMesherSettings(caseDir='.'):
    #mesher settings from fullCaseSetupDict (falling back to internalSetup) [MESH]
    settings = {
        'mesher': 'snappy', 'featureAngle': '30', 'parallel': True, 'threads': '16',
        'stokesmeshBin': 'auto', 'surfaceCleanMerge': '0', 'stokesmeshImprove': True,
        'stokesmeshNonOrtho': '65', 'stokesmeshSkewness': '3.5', 'volumeCheckTol': '0.02',
    }
    for name in ('fullCaseSetupDict', 'internalSetup'):
        path = os.path.join(caseDir, name)
        if not os.path.isfile(path):
            continue
        config = configparser.ConfigParser()
        config.optionxform = str
        with open(path) as f:
            config.read_file(f)
        if not config.has_section('MESH'):
            continue
        settings['mesher'] = config.get('MESH', 'MESHER', fallback='snappy').strip().lower()
        settings['featureAngle'] = config.get('MESH', 'FEATURE_ANGLE', fallback='30').strip()
        parVal = config.get('MESH', 'CFMESH_PARALLEL', fallback='on').strip().lower()
        settings['parallel'] = parVal in ('on', 'yes', 'true', '1')
        settings['threads'] = config.get('MESH', 'CFMESH_THREADS', fallback='16').strip()
        settings['stokesmeshBin'] = config.get('MESH', 'STOKESMESH_BIN', fallback='auto').strip() or 'auto'
        settings['surfaceCleanMerge'] = config.get('MESH', 'SURFACE_CLEAN_MERGE', fallback='0').strip()
        impVal = config.get('MESH', 'STOKESMESH_IMPROVE', fallback='on').strip().lower()
        settings['stokesmeshImprove'] = impVal in ('on', 'yes', 'true', '1')
        settings['stokesmeshNonOrtho'] = config.get('MESH', 'STOKESMESH_NON_ORTHO', fallback='65').strip()
        settings['stokesmeshSkewness'] = config.get('MESH', 'STOKESMESH_SKEWNESS', fallback='3.5').strip()
        settings['volumeCheckTol'] = config.get('MESH', 'VOLUME_CHECK_TOL', fallback='0.02').strip()
        break
    return settings


def resolveStokesMeshBin(binSetting='auto', execDir=None):
    #resolve StokesMesh binary directory or return None when binaries are expected on PATH
    if binSetting and binSetting.strip().lower() != 'auto':
        return binSetting.strip()
    candidates = []
    if os.environ.get('STOKESMESH_BIN'):
        candidates.append(os.environ['STOKESMESH_BIN'])
    if execDir:
        candidates.append(os.path.join(execDir, 'thirdParty', 'stokesmesh', 'bin'))
    if os.environ.get('FOAM_USER_APPBIN'):
        candidates.append(os.environ['FOAM_USER_APPBIN'])
    for cand in candidates:
        if os.path.isfile(os.path.join(cand, 'cartesianMesh')) and os.path.isfile(os.path.join(cand, 'stokesmesh')):
            return cand
    return None


def _stokesTool(name, binDir):
    return os.path.join(binDir, name) if binDir else name


def _parseCheckMeshVolume(text):
    m = re.search(r'Total volume\s*=\s*([0-9eE+\-\.]+)', text or '')
    return float(m.group(1)) if m else None


def _runVolumeCheck(segDir, stokesExe, tol):
    #compare checkMesh Total volume against stokesmesh surface-check combined.stl volume
    import json
    checkLog = os.path.join(segDir, 'log.checkMesh')
    stlPath = os.path.join(segDir, 'constant', 'triSurface', 'combined.stl')
    if not (os.path.isfile(checkLog) and os.path.isfile(stlPath)):
        return None
    with open(checkLog) as f:
        meshVol = _parseCheckMeshVolume(f.read())
    if meshVol is None or meshVol <= 0.0:
        return None
    res = subprocess.run([stokesExe, 'surface-check', stlPath], cwd=segDir,
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if res.returncode != 0:
        return None
    try:
        surfVol = float(json.loads(res.stdout).get('volume', 0.0))
    except (ValueError, TypeError):
        return None
    if surfVol <= 0.0:
        return None
    relErr = abs(meshVol - surfVol) / surfVol
    msg = 'volume check: mesh=%.9g stl=%.9g relErr=%.4f tol=%.4f\n' % (meshVol, surfVol, relErr, tol)
    with open(os.path.join(segDir, 'log.volumeCheck'), 'w') as f:
        f.write(msg)
    if relErr > tol:
        sys.exit('ERROR! Volume sanity check failed in %s: %s' % (segDir, msg.strip()))
    return relErr


def stripEmptyPatches(caseDir='.'):
    #remove 0-face physical patches from constant/polyMesh/boundary so mapFieldsPar -consistent
    #never falls back to calculatedFvPatchField on empty cfMesh patches
    polyDir = os.path.join(caseDir, 'constant', 'polyMesh')
    path, opener = None, None
    for name, fn in (('boundary', open), ('boundary.gz', gzip.open)):
        cand = os.path.join(polyDir, name)
        if os.path.isfile(cand):
            path, opener = cand, fn
            break
    if path is None:
        return []
    with opener(path, 'rt', encoding='utf-8', errors='replace') as f:
        text = f.read()

    #skip comments and FoamFile header block to locate the top-level "<count> ("
    n = len(text)
    i = 0

    def skipWsComments(pos):
        while pos < n:
            if text[pos].isspace():
                pos += 1
            elif text.startswith('//', pos):
                nl = text.find('\n', pos)
                pos = n if nl == -1 else nl + 1
            elif text.startswith('/*', pos):
                end = text.find('*/', pos + 2)
                pos = n if end == -1 else end + 2
            else:
                break
        return pos

    def skipBlock(pos):
        #pos points at '{'
        depth = 0
        while pos < n:
            if text.startswith('//', pos):
                nl = text.find('\n', pos)
                pos = n if nl == -1 else nl + 1
            elif text.startswith('/*', pos):
                end = text.find('*/', pos + 2)
                pos = n if end == -1 else end + 2
            elif text[pos] == '{':
                depth += 1
                pos += 1
            elif text[pos] == '}':
                depth -= 1
                pos += 1
                if depth == 0:
                    return pos
            else:
                pos += 1
        return pos

    i = skipWsComments(i)
    if text.startswith('FoamFile', i):
        brace = text.find('{', i)
        if brace != -1:
            i = skipBlock(brace)
    i = skipWsComments(i)
    mCount = re.match(r'(\d+)', text[i:])
    if not mCount:
        return []
    countStart = i
    countEnd = i + mCount.end()
    j = skipWsComments(countEnd)
    if j >= n or text[j] != '(':
        return []
    listStart = j + 1

    #parse patch entries inside (...)
    entries = []
    pos = listStart
    while pos < n:
        pos = skipWsComments(pos)
        if pos >= n or text[pos] == ')':
            break
        entryStart = pos
        if text[pos] == '"':
            qEnd = text.find('"', pos + 1)
            if qEnd == -1:
                return []
            patchName = text[pos + 1:qEnd]
            pos = qEnd + 1
        else:
            mName = re.match(r'[^\s{}()]+', text[pos:])
            if not mName:
                return []
            patchName = mName.group(0)
            pos += mName.end()
        pos = skipWsComments(pos)
        if pos >= n or text[pos] != '{':
            return []
        bodyStart = pos
        pos = skipBlock(pos)
        body = text[bodyStart:pos]
        entries.append((patchName, body, text[entryStart:pos]))
    if pos >= n or text[pos] != ')':
        return []
    listEnd = pos

    keepTypes = ('processor', 'processorCyclic', 'cyclic', 'cyclicAMI')
    kept = []
    removed = []
    for patchName, body, raw in entries:
        mFaces = re.search(r'\bnFaces\s+(\d+)\s*;', body)
        mType = re.search(r'\btype\s+(\w+)\s*;', body)
        nFaces = int(mFaces.group(1)) if mFaces else -1
        pType = mType.group(1) if mType else ''
        if nFaces == 0 and pType not in keepTypes:
            removed.append(patchName)
        else:
            kept.append(raw)

    if not removed:
        return []

    inner = '\n' + '\n'.join('    ' + raw.lstrip() for raw in kept) + '\n' if kept else '\n'
    newText = text[:countStart] + str(len(kept)) + text[countEnd:listStart] + inner + text[listEnd:]
    with opener(path, 'wt', encoding='utf-8') as f:
        f.write(newText)
    print('stripped %d empty patch(es) from %s: %s' % (len(removed), path, ', '.join(removed)))
    return removed


def cfMeshCommands(segDir, featureAngle=30, parallel=True, mpiRun='mpirun -np 4', threads=16,
                   motionZones=(), execDir=None, hasTopoSet=True, decompose=True, improveQuality=True,
                   hasEdgeExtract=False, mesher='cfmesh', stokesmeshBin=None, surfaceCleanMerge=0,
                   stokesmeshImprove=True, stokesmeshNonOrtho=65, stokesmeshSkewness=3.5,
                   volumeCheckTol=0.02):
    #ordered cfMesh/StokesMesh meshing pipeline: no decomposePar before cartesianMesh, OMP_NUM_THREADS=1 in MPI
    isStokes = (mesher == 'stokesmesh')
    binDir = stokesmeshBin if isStokes else None
    sfeExe = _stokesTool('surfaceFeatureEdges', binDir) if isStokes else 'surfaceFeatureEdges'
    cmExe = _stokesTool('cartesianMesh', binDir) if isStokes else 'cartesianMesh'
    stokesExe = _stokesTool('stokesmesh', binDir) if isStokes else None
    steps = []
    if isStokes and float(surfaceCleanMerge or 0) > 0.0:
        steps.append({
            'name': 'surfaceClean',
            'cmd': [stokesExe, 'surface-clean', 'constant/triSurface/combined.stl',
                    '-o', 'constant/triSurface/combined.stl', '--merge', str(surfaceCleanMerge)],
            'env': {},
            'log': 'log.surfaceClean',
        })
    steps.append({
        'name': 'surfaceFeatureEdges',
        'cmd': [sfeExe, '-angle', str(featureAngle),
                'constant/triSurface/combined.stl', 'constant/triSurface/combined.fms'],
        'env': {},
        'log': 'log.surfaceFeatureEdges',
    })
    if hasEdgeExtract:
        steps.append({
            'name': 'surfaceFeatureExtract',
            'cmd': ['surfaceFeatureExtract'],
            'env': {},
            'log': 'log.surfaceFeatureExtract',
        })
    if parallel and not isStokes:
        runner = shlex.split(mpiRun or 'mpirun -np 4')
        steps.append({
            'name': 'cartesianMesh',
            'cmd': runner + [cmExe, '-parallel'],
            'env': {'OMP_NUM_THREADS': '1'},
            'log': 'log.cartesianMesh',
        })
        steps.append({
            'name': 'reconstructParMesh',
            'cmd': ['reconstructParMesh', '-constant', '-mergeTol', '1e-6'],
            'env': {},
            'log': 'log.reconstructParMesh',
        })
        steps.append({
            'name': 'cleanupProcessors',
            'cmd': [],
            'env': {},
            'log': None,
            'cleanup': 'processor*',
        })
    else:
        steps.append({
            'name': 'cartesianMesh',
            'cmd': [cmExe],
            'env': {'OMP_NUM_THREADS': str(threads)},
            'log': 'log.cartesianMesh',
        })
    if isStokes:
        if stokesmeshImprove:
            steps.append({
                'name': 'stokesmeshImprove',
                'cmd': [stokesExe, 'improve', '.', '--non-orthogonality', str(stokesmeshNonOrtho),
                        '--skewness', str(stokesmeshSkewness)],
                'env': {},
                'log': 'log.stokesmeshImprove',
            })
    elif improveQuality:
        steps.append({
            'name': 'improveMeshQuality',
            'cmd': ['improveMeshQuality', '-nLoops', '10', '-nIterations', '30',
                    '-nSurfaceIterations', '5', '-qualityThreshold', '0.1'],
            'env': {'OMP_NUM_THREADS': str(threads)},
            'log': 'log.improveMeshQuality',
        })
    steps.append({
        'name': 'stripEmptyPatches',
        'cmd': [],
        'env': {},
        'log': 'log.stripEmptyPatches',
        'stripEmptyPatches': True,
    })
    steps.append({'name': 'checkMesh', 'cmd': ['checkMesh'], 'env': {}, 'log': 'log.checkMesh'})
    if isStokes and float(volumeCheckTol or 0) > 0.0:
        steps.append({
            'name': 'volumeCheck',
            'cmd': [],
            'env': {},
            'log': 'log.volumeCheck',
            'volumeCheck': {'stokesExe': stokesExe, 'tol': float(volumeCheckTol)},
        })
    if hasTopoSet:
        steps.append({'name': 'topoSet', 'cmd': ['topoSet'], 'env': {}, 'log': 'log.topoSet'})
    if motionZones:
        baseDir = execDir if execDir is not None else os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        reorderScript = os.path.join(baseDir, 'meshUtilities', 'reorderFaceZones.py')
        steps.append({
            'name': 'reorderFaceZones',
            'cmd': ['python3', reorderScript] + list(motionZones),
            'env': {},
            'log': 'log.reorderFaceZones',
        })
    steps.append({'name': 'renumberMesh', 'cmd': ['renumberMesh', '-overwrite'], 'env': {}, 'log': 'log.renumberMesh'})
    if decompose:
        steps.append({
            'name': 'decomposePar',
            'cmd': ['decomposePar', '-force', '-constant'],
            'env': {},
            'log': 'log.decomposePar',
        })
    return steps


def syncSegmentSystem(caseDir, segDir):
    #sync caseDir/system into segDir/system while preserving segDir/system/meshDict and per-segment topoSetDict
    srcSystem = os.path.join(caseDir, 'system')
    dstSystem = os.path.join(segDir, 'system')
    dstMeshDict = os.path.join(dstSystem, 'meshDict')
    segMeshDict = os.path.join(segDir, 'meshDict')
    segTopoSetDict = os.path.join(segDir, 'topoSetDict')
    if os.path.isdir(srcSystem):
        os.makedirs(dstSystem, exist_ok=True)
        for entry in os.listdir(srcSystem):
            if entry == 'meshDict':
                continue
            srcPath = os.path.join(srcSystem, entry)
            dstPath = os.path.join(dstSystem, entry)
            if os.path.isdir(srcPath):
                shutil.copytree(srcPath, dstPath, dirs_exist_ok=True)
            else:
                shutil.copy2(srcPath, dstPath)
    if not os.path.isfile(dstMeshDict) and os.path.isfile(segMeshDict):
        os.makedirs(dstSystem, exist_ok=True)
        shutil.copy2(segMeshDict, dstMeshDict)
    if os.path.isfile(segTopoSetDict):
        os.makedirs(dstSystem, exist_ok=True)
        shutil.copy2(segTopoSetDict, os.path.join(dstSystem, 'topoSetDict'))


def buildCfMeshSegment(seg, caseDir='.', mpiRun=None, featureAngle=None, parallel=None,
                       threads=None, motionZones=None, execDir=None, decompose=True, dryRun=False,
                       mesher=None):
    #build a cfMesh or StokesMesh segment in caseDir or meshes/<seg>
    segDir = caseDir if seg == '.' else os.path.join(caseDir, 'meshes', seg)
    settings = readMesherSettings(caseDir)
    activeMesher = (mesher or settings['mesher'] or 'cfmesh').strip().lower()
    if activeMesher not in ('cfmesh', 'stokesmesh'):
        activeMesher = 'cfmesh'
    if featureAngle is None:
        featureAngle = settings['featureAngle']
    if parallel is None:
        parallel = settings['parallel']
    if activeMesher == 'stokesmesh':
        parallel = False
    if threads is None:
        threads = settings['threads']
    if mpiRun is None:
        mpiRun = 'mpirun -np 4'
    if motionZones is None:
        motionZones = ()
    if seg != '.':
        syncSegmentSystem(caseDir, segDir)
    if not dryRun:
        for procDir in glob.glob(os.path.join(segDir, 'processor*')):
            if os.path.isdir(procDir):
                shutil.rmtree(procDir)
        polyMesh = os.path.join(segDir, 'constant', 'polyMesh')
        if os.path.isdir(polyMesh):
            shutil.rmtree(polyMesh)
        if parallel:
            m = re.search(r'-np\s+(\d+)', mpiRun or '')
            npCount = int(m.group(1)) if m else int(readEntry(os.path.join(segDir, 'system', 'decomposeParDict'), 'numberOfSubdomains') or 4)
            for idx in range(npCount):
                os.makedirs(os.path.join(segDir, 'processor%d' % (idx,)), exist_ok=True)
    hasTopoSet = os.path.isfile(os.path.join(segDir, 'system', 'topoSetDict'))
    hasEdgeExtract = os.path.isfile(os.path.join(segDir, 'system', 'surfaceFeatureExtractDict'))
    baseDir = execDir if execDir is not None else os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    stokesBin = resolveStokesMeshBin(settings.get('stokesmeshBin', 'auto'), execDir=baseDir) if activeMesher == 'stokesmesh' else None
    plan = cfMeshCommands(segDir, featureAngle=featureAngle, parallel=parallel, mpiRun=mpiRun,
                          threads=threads, motionZones=motionZones, execDir=execDir,
                          hasTopoSet=hasTopoSet, decompose=decompose, hasEdgeExtract=hasEdgeExtract,
                          mesher=activeMesher, stokesmeshBin=stokesBin,
                          surfaceCleanMerge=settings.get('surfaceCleanMerge', '0'),
                          stokesmeshImprove=settings.get('stokesmeshImprove', True),
                          stokesmeshNonOrtho=settings.get('stokesmeshNonOrtho', '65'),
                          stokesmeshSkewness=settings.get('stokesmeshSkewness', '3.5'),
                          volumeCheckTol=settings.get('volumeCheckTol', '0.02'))
    if dryRun:
        return plan
    for step in plan:
        if 'cleanup' in step:
            for path in glob.glob(os.path.join(segDir, step['cleanup'])):
                if os.path.isdir(path):
                    shutil.rmtree(path)
            continue
        if step.get('stripEmptyPatches'):
            removed = stripEmptyPatches(segDir)
            if step.get('log'):
                with open(os.path.join(segDir, step['log']), 'w') as f:
                    if removed:
                        f.write('stripped %d empty patch(es): %s\n' % (len(removed), ', '.join(removed)))
                    else:
                        f.write('no empty patches found\n')
            continue
        if step.get('volumeCheck'):
            vc = step['volumeCheck']
            _runVolumeCheck(segDir, vc['stokesExe'], vc['tol'])
            continue
        runEnv = os.environ.copy()
        runEnv.update(step.get('env', {}))
        res = subprocess.run(step['cmd'], cwd=segDir, env=runEnv,
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        if step.get('log'):
            with open(os.path.join(segDir, step['log']), 'w') as f:
                f.write(res.stdout or '')
        if res.returncode != 0:
            sys.exit('ERROR! %s failed in %s (exit %d), see %s' % (
                step['name'], segDir, res.returncode, step.get('log') or 'output'))
        if step['name'] == 'checkMesh' and 'Zero or negative cell volume' in (res.stdout or ''):
            sys.exit('ERROR! checkMesh found zero or negative cell volume in %s, see %s' % (
                segDir, step['log']))
    return plan


def ensureSegmentMesh(seg, caseDir='.', mpiRun=None, motionZones=None, execDir=None, dryRun=False):
    #build meshes/<seg> on demand when processor0/constant/polyMesh is missing and MESHER is cfmesh or stokesmesh
    polyMesh = os.path.join(caseDir, 'meshes', seg, 'processor0', 'constant', 'polyMesh')
    if os.path.isdir(polyMesh):
        return None
    mesher = readMesherSettings(caseDir)['mesher']
    if mesher not in ('cfmesh', 'stokesmesh'):
        return None
    return buildCfMeshSegment(seg, caseDir=caseDir, mpiRun=mpiRun, motionZones=motionZones,
                              execDir=execDir, dryRun=dryRun, mesher=mesher)


def main(argv):
    if len(argv) == 1 and argv[0] == 'next':
        print(nextStep())
    elif len(argv) == 3 and argv[0] == 'prepare':
        prepare(argv[1], argv[2])
    elif len(argv) in (3, 4) and argv[0] == 'graft':
        graft(argv[1], argv[2], argv[3] if len(argv) == 4 else None)
    elif len(argv) == 1 and argv[0] == 'prune':
        pruneOldTimes()
    elif len(argv) in (1, 2) and argv[0] == 'predeform-prep':
        predeformPrep(argv[1] if len(argv) == 2 else '.')
    elif len(argv) in (1, 2) and argv[0] == 'predeform-apply':
        predeformApply(argv[1] if len(argv) == 2 else '.')
    elif len(argv) in (1, 2) and argv[0] == 'strip-empty-patches':
        stripEmptyPatches(argv[1] if len(argv) == 2 else '.')
    elif argv and argv[0] == 'build-cfmesh':
        parser = argparse.ArgumentParser(prog='remeshRun.py build-cfmesh')
        parser.add_argument('seg')
        parser.add_argument('--run', dest='mpiRun', default=None)
        parser.add_argument('--angle', dest='featureAngle', default=None)
        parser.add_argument('--parallel', choices=['on', 'off'], default=None)
        parser.add_argument('--threads', default=None)
        parser.add_argument('--mesher', choices=['cfmesh', 'stokesmesh'], default=None)
        parser.add_argument('--zones', nargs='*', default=None)
        parser.add_argument('--no-decompose', action='store_true')
        parser.add_argument('--dry-run', action='store_true')
        args = parser.parse_args(argv[1:])
        parFlag = None if args.parallel is None else (args.parallel == 'on')
        buildCfMeshSegment(args.seg, mpiRun=args.mpiRun, featureAngle=args.featureAngle,
                           parallel=parFlag, threads=args.threads, motionZones=args.zones,
                           decompose=not args.no_decompose, dryRun=args.dry_run, mesher=args.mesher)
    else:
        sys.exit('usage: remeshRun.py next | prepare <seg> <time> | graft <seg> <time> [restart deltaT] | prune | '
                 'predeform-prep [dir] | predeform-apply [dir] | strip-empty-patches [dir] | '
                 'build-cfmesh <seg> [options]')


if __name__ == '__main__':
    main(sys.argv[1:])
