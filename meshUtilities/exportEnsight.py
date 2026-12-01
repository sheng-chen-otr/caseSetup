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

#runs foamToEnsight -parallel, splitting across remesh boundaries when processor0/<t>/polyMesh/boundary
#exists (each remesh segment has its own parallel decomposition, so running foamToEnsight across a
#remesh boundary hits "Number of patches has changed" and crashes with heap corruption), then merges
#the per-segment EnSight Gold outputs into a single EnSight/<case>.case

import argparse
import glob
import os
import re
import shlex
import shutil
import subprocess
import sys


def listProcessorTimes(proc0Dir, noZero=True):
    """Sorted list of numeric time directory names in processor0."""
    if not os.path.isdir(proc0Dir):
        return []
    times = []
    for name in os.listdir(proc0Dir):
        path = os.path.join(proc0Dir, name)
        if not os.path.isdir(path):
            continue
        try:
            val = float(name)
        except ValueError:
            continue
        if noZero and val == 0.0:
            continue
        times.append((val, name))
    times.sort(key=lambda item: item[0])
    return [name for _, name in times]


def splitByRemesh(proc0Dir, times):
    """Split sorted time names into contiguous chunks, starting a new chunk at each remesh boundary
    (any time after the first that contains polyMesh/boundary)."""
    if not times:
        return []
    chunks = [[times[0]]]
    for t in times[1:]:
        if os.path.isfile(os.path.join(proc0Dir, t, 'polyMesh', 'boundary')):
            chunks.append([t])
        else:
            chunks[-1].append(t)
    return chunks


def timeRangeArg(chunk):
    """OpenFOAM -time selector for a contiguous list of time directory names."""
    if len(chunk) == 1:
        return chunk[0]
    return '%s:%s' % (chunk[0], chunk[-1])


def parseEnsightCase(casePath):
    """Parse an EnSight Gold .case file written by foamToEnsight."""
    with open(casePath) as f:
        lines = [line.rstrip('\r\n') for line in f]

    sections = {}
    current = None
    for line in lines:
        stripped = line.strip()
        if not stripped or stripped.startswith('#'):
            continue
        if stripped in ('FORMAT', 'GEOMETRY', 'VARIABLE', 'TIME'):
            current = stripped
            sections[current] = []
        elif current is not None:
            sections[current].append(stripped)

    #parse TIME section per time set (supports both 'filename numbers:' and 'filename start number:'/'filename increment:')
    timeLines = sections.get('TIME', [])
    timeSets = []
    curSet = None
    mode = None
    for line in timeLines:
        low = line.lower()
        if low.startswith('time set:'):
            mode = None
            tsId = int(line.split(':', 1)[1].strip().split()[0])
            curSet = {'id': tsId, 'steps': None, 'start': None, 'inc': 1, 'numbers': [], 'values': []}
            timeSets.append(curSet)
            continue
        if curSet is None:
            curSet = {'id': 1, 'steps': None, 'start': None, 'inc': 1, 'numbers': [], 'values': []}
            timeSets.append(curSet)
        if low.startswith('number of steps:'):
            mode = None
            curSet['steps'] = int(line.split(':', 1)[1].strip().split()[0])
        elif low.startswith('filename start number:'):
            mode = None
            curSet['start'] = int(line.split(':', 1)[1].strip().split()[0])
        elif low.startswith('filename increment:'):
            mode = None
            curSet['inc'] = int(line.split(':', 1)[1].strip().split()[0])
        elif low.startswith('filename numbers:'):
            mode = 'numbers'
            rest = line.split(':', 1)[1].strip()
            if rest:
                curSet['numbers'].extend(int(x) for x in rest.split())
        elif low.startswith('time values:'):
            mode = 'values'
            rest = line.split(':', 1)[1].strip()
            if rest:
                curSet['values'].extend(rest.split())
        elif ':' in line:
            mode = None
        elif mode == 'numbers':
            curSet['numbers'].extend(int(x) for x in line.split())
        elif mode == 'values':
            curSet['values'].extend(line.split())

    primary = next((ts for ts in timeSets if ts['id'] == 1), timeSets[0] if timeSets else None)
    filenameNumbers = []
    timeValues = []
    if primary is not None:
        timeValues = primary['values']
        if primary['numbers']:
            filenameNumbers = primary['numbers']
        elif primary['start'] is not None:
            nSteps = primary['steps'] if primary['steps'] is not None else len(timeValues)
            filenameNumbers = [primary['start'] + i * primary['inc'] for i in range(nSteps)]

    #detect zero-pad width from data/********/ mask (default 8)
    width = 8
    for line in sections.get('GEOMETRY', []) + sections.get('VARIABLE', []):
        m = re.search(r'data/(\*+)/', line)
        if m:
            width = len(m.group(1))
            break

    #detect static geometry path if GEOMETRY model line has no wildcard (e.g. data/constant/geometry)
    staticGeom = None
    for line in sections.get('GEOMETRY', []):
        if line.lower().startswith('model:') and '*' not in line:
            tokens = line.split(':', 1)[1].split()
            if tokens:
                staticGeom = tokens[-1]
                break

    return {
        'caseName': os.path.basename(casePath),
        'format': sections.get('FORMAT', ['type: ensight gold']),
        'geometry': sections.get('GEOMETRY', []),
        'variable': sections.get('VARIABLE', []),
        'filenameNumbers': filenameNumbers,
        'timeValues': timeValues,
        'width': width,
        'staticGeom': staticGeom,
    }


def _normalizeTimeVarying(line, width):
    """Ensure a GEOMETRY/VARIABLE line uses time set 1 and data/<stars>/<name>."""
    if ':' not in line:
        return line
    key, rest = line.split(':', 1)
    stars = '*' * width
    newRest, count = re.subn(r'data/(?:constant|\d+|\*+)/', 'data/%s/' % (stars), rest.strip())
    if not count:
        return line
    tokens = newRest.split()
    if tokens and tokens[0].isdigit():
        tokens[0] = '1'
    else:
        tokens.insert(0, '1')
    return '%s: %s' % (key.strip(), ' '.join(tokens))


def mergeEnsightParts(partDirs, outDir):
    """Merge per-segment EnSight Gold directories into outDir (instant rename of data/NNNNNNNN)."""
    if not partDirs:
        raise ValueError('No EnSight part directories to merge')

    parsed = []
    for pdir in partDirs:
        cases = sorted(glob.glob(os.path.join(pdir, '*.case')))
        if not cases:
            raise FileNotFoundError('No .case file found in %s' % (pdir))
        parsed.append((pdir, parseEnsightCase(cases[0])))

    width = parsed[0][1]['width']
    caseName = parsed[0][1]['caseName']
    outData = os.path.join(outDir, 'data')
    if os.path.exists(outDir):
        shutil.rmtree(outDir)
    os.makedirs(outData, exist_ok=True)

    allNumbers = []
    allTimes = []
    nextIdx = 0

    for pdir, info in parsed:
        pWidth = info['width']
        numbers = info['filenameNumbers']
        values = info['timeValues']
        if len(numbers) != len(values):
            raise RuntimeError('Mismatch between filename numbers (%d) and time values (%d) in %s'
                               % (len(numbers), len(values), pdir))
        #fallback geometry if a single-step or static-mesh part wrote constant geometry (e.g. data/constant/geometry)
        geomCandidates = []
        if info.get('staticGeom'):
            geomCandidates.append(os.path.join(pdir, info['staticGeom']))
        geomCandidates.extend([
            os.path.join(pdir, 'data', 'constant', 'geometry'),
            os.path.join(pdir, 'data', '0' * pWidth, 'geometry'),
            os.path.join(pdir, 'geometry'),
        ])
        constGeom = next((p for p in geomCandidates if os.path.isfile(p)), None)

        for origNum, tVal in zip(numbers, values):
            srcStep = os.path.join(pdir, 'data', '%0*d' % (pWidth, origNum))
            dstStep = os.path.join(outData, '%0*d' % (width, nextIdx))
            if not os.path.isdir(srcStep):
                raise FileNotFoundError('Expected step directory %s not found' % (srcStep))
            geomInSrc = (constGeom is not None
                         and os.path.dirname(os.path.abspath(constGeom)) == os.path.abspath(srcStep))
            shutil.move(srcStep, dstStep)
            if geomInSrc:
                constGeom = os.path.join(dstStep, os.path.basename(constGeom))
            #ensure geometry file exists in the step directory (time-varying geometry in merged .case)
            if not os.path.isfile(os.path.join(dstStep, 'geometry')) and constGeom and os.path.isfile(constGeom):
                shutil.copy2(constGeom, os.path.join(dstStep, 'geometry'))
            allNumbers.append(nextIdx)
            allTimes.append(tVal)
            nextIdx += 1

    #write merged .case
    geomLines = [_normalizeTimeVarying(line, width) for line in parsed[0][1]['geometry']]
    varLines = [_normalizeTimeVarying(line, width) for line in parsed[0][1]['variable']]
    lines = ['FORMAT'] + parsed[0][1]['format'] + ['']
    lines += ['GEOMETRY'] + geomLines + ['']
    if varLines:
        lines += ['VARIABLE'] + varLines + ['']
    lines += [
        'TIME',
        'time set:               1',
        'number of steps:        %d' % (len(allTimes)),
        'filename start number:  0',
        'filename increment:     1',
        'time values:',
    ] + [' %s' % (t) for t in allTimes] + ['']
    outCase = os.path.join(outDir, caseName)
    with open(outCase, 'w') as f:
        f.write('\n'.join(lines))

    for pdir in partDirs:
        shutil.rmtree(pdir, ignore_errors=True)
    return outCase


def rewriteCaseTime(casePath):
    """Rewrite a merged .case file using start/increment and one time value per line (VTK-safe)."""
    info = parseEnsightCase(casePath)
    geomLines = [_normalizeTimeVarying(line, info['width']) for line in info['geometry']]
    varLines = [_normalizeTimeVarying(line, info['width']) for line in info['variable']]
    lines = ['FORMAT'] + info['format'] + ['']
    lines += ['GEOMETRY'] + geomLines + ['']
    if varLines:
        lines += ['VARIABLE'] + varLines + ['']
    lines += [
        'TIME',
        'time set:               1',
        'number of steps:        %d' % (len(info['timeValues'])),
        'filename start number:  0',
        'filename increment:     1',
        'time values:',
    ] + [' %s' % (t) for t in info['timeValues']] + ['']
    with open(casePath, 'w') as f:
        f.write('\n'.join(lines))
    return casePath


def exportEnsight(caseDir, runCmd, noZero=True):
    """Run foamToEnsight -parallel, splitting and merging across remesh boundaries if needed."""
    proc0 = os.path.join(caseDir, 'processor0')
    times = listProcessorTimes(proc0, noZero=noZero)
    chunks = splitByRemesh(proc0, times)
    baseCmd = shlex.split(runCmd) + ['foamToEnsight', '-parallel']
    if noZero:
        baseCmd.append('-noZero')

    if len(chunks) <= 1:
        res = subprocess.run(baseCmd, cwd=caseDir)
        return res.returncode

    print('Remeshed case detected: %d segments across %d times, exporting per segment...'
          % (len(chunks), len(times)), flush=True)

    #clean any stale part directories from an earlier interrupted export
    for stale in glob.glob(os.path.join(caseDir, 'EnSight_part*')):
        if os.path.isdir(stale):
            shutil.rmtree(stale)

    partDirs = []
    for idx, chunk in enumerate(chunks, 1):
        partName = 'EnSight_part%02d' % (idx)
        tRange = timeRangeArg(chunk)
        print('  segment %d/%d (%d times: %s)...' % (idx, len(chunks), len(chunk), tRange), flush=True)
        cmd = baseCmd + ['-time', tRange, '-name', partName]
        res = subprocess.run(cmd, cwd=caseDir)
        if res.returncode != 0:
            return res.returncode
        partDirs.append(os.path.join(caseDir, partName))

    outCase = mergeEnsightParts(partDirs, os.path.join(caseDir, 'EnSight'))
    print('Merged %d segments into %s (%d times)' % (len(chunks), outCase, len(times)), flush=True)
    return 0


def main():
    parser = argparse.ArgumentParser(description='Run foamToEnsight -parallel across remesh segments')
    parser.add_argument('--run', required=True, help='MPI launch command prefix (e.g. "mpirun -np 40" or "srun")')
    parser.add_argument('--caseDir', default='.', help='OpenFOAM case directory (default: .)')
    parser.add_argument('--withZero', action='store_true', help='Include time 0 (default: -noZero)')
    args = parser.parse_args()
    sys.exit(exportEnsight(args.caseDir, args.run, noZero=not args.withZero))


if __name__ == '__main__':
    main()
