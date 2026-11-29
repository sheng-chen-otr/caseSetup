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

#short status of a running (or stopped) internalSetup case in about 20 lines: Slurm job, segment, crank angle,
#time step and Courant number, cost per step and outer iterations, p residuals over the outer loop of the last
#step, field extremes, gas mass drift, progress and the first error line.
#usage: python3 runStatus.py [caseDir ...] [--steps N] [--tailMB M]
#reads only the end of the solver log (logs grow to GB), stdlib only so it runs on login and cluster nodes

import glob
import os
import re
import subprocess
import sys

ERROR_PATTERNS = ('FOAM FATAL', 'Floating point exception', 'sigFpe', 'Segmentation fault', 'Negative initial temperature',
                  'Zero or negative cell volume', 'failed', 'ERROR', 'CANCELLED', 'DUE TO TIME LIMIT')


def readTail(path, nBytes):
    #last nBytes of a file as lines (the first, probably cut, line dropped)
    with open(path, 'rb') as f:
        f.seek(0, os.SEEK_END)
        size = f.tell()
        f.seek(max(0, size - nBytes))
        text = f.read().decode(errors='replace')
    lines = text.splitlines()
    return lines[1:] if size > nBytes else lines


def readEntry(path, key):
    #value of a 'key value;' entry in an OpenFOAM dictionary
    try:
        with open(path, errors='replace') as f:
            match = re.search(r'^\s*%s\s+([^;\s]+)\s*;' % (re.escape(key)), f.read(), re.M)
    except OSError:
        return None
    return match.group(1) if match else None


def readSetupValue(caseDir, key):
    #'KEY = value' from fullCaseSetupDict (or the case's internalSetup)
    for name in ('fullCaseSetupDict', 'internalSetup'):
        try:
            with open(os.path.join(caseDir, name), errors='replace') as f:
                match = re.search(r'^\s*%s\s*=\s*(\S+)' % (re.escape(key)), f.read(), re.M)
        except OSError:
            continue
        if match:
            return match.group(1)
    return None


def datRows(caseDir, foName):
    #first and last data row of a function-object .dat over all its start-time directories
    files = []
    for path in glob.glob(os.path.join(caseDir, 'postProcessing', foName, '*', '*.dat')):
        try:
            files.append((float(os.path.basename(os.path.dirname(path))), path))
        except ValueError:
            continue
    if not files:
        return None, None
    files.sort()
    def rows(path, last):
        lines = readTail(path, 4096) if last else open(path, errors='replace').read(65536).splitlines()
        data = [l for l in lines if l.strip() and not l.startswith('#')]
        if not data:
            return None
        values = data[-1 if last else 0].replace('(', ' ').replace(')', ' ').split()
        try:
            return [float(v) for v in values]
        except ValueError:
            return None
    return rows(files[0][1], False), rows(files[-1][1], True)


def slurmJob(caseDir):
    #running / pending jobs whose working directory is the case
    try:
        out = subprocess.run(['squeue', '-h', '-o', '%i|%j|%T|%M|%l|%N|%r|%Z'], capture_output=True, text=True,
                             timeout=20).stdout
    except (OSError, subprocess.SubprocessError):
        return None
    caseDir = os.path.realpath(caseDir)
    jobs = []
    for line in out.splitlines():
        parts = line.split('|')
        if len(parts) == 8 and os.path.realpath(parts[7]) == caseDir:
            jobs.append('%s %s %s %s/%s %s' % (parts[0], parts[1], parts[2], parts[3], parts[4],
                                                 parts[5] if parts[2] == 'RUNNING' else '(%s)' % (parts[6])))
    return jobs


def solverLog(caseDir):
    #the solver's current log: log.<application>, else the newest log.*Foam
    app = readEntry(os.path.join(caseDir, 'system', 'controlDict'), 'application')
    if app and os.path.isfile(os.path.join(caseDir, 'log.%s' % (app))):
        return os.path.join(caseDir, 'log.%s' % (app))
    logs = [p for p in glob.glob(os.path.join(caseDir, 'log.*Foam')) if os.path.isfile(p)]
    return max(logs, key=os.path.getmtime) if logs else None


def stepBlocks(lines):
    #log lines split into time steps at 'Time = ' (first, partial block dropped)
    blocks, current = [], None
    for line in lines:
        if line.startswith('Time = '):
            if current is not None:
                blocks.append(current)
            current = [line]
        elif current is not None:
            current.append(line)
    if current is not None:
        blocks.append(current)
    return blocks


def outerResiduals(block):
    #first p (p_rgh) solve of each outer iteration: [(iteration, initial residual, solver iterations)]
    out, iteration, seen = [], 0, set()
    for line in block:
        match = re.match(r'^(PIMPLE|SIMPLE): [Ii]teration\s+(\d+)', line)
        if match:
            iteration = int(match.group(2))
            continue
        match = re.search(r'Solving for (p|p_rgh), Initial residual = ([-0-9.eE+]+),.*No Iterations (\d+)', line)
        if match and iteration not in seen:
            seen.add(iteration)
            out.append((iteration, float(match.group(2)), int(match.group(3))))
    return out


def lastValue(lines, pattern):
    for line in reversed(lines):
        match = re.search(pattern, line)
        if match:
            return match
    return None


def minMaxLines(lines):
    #last fieldMinMax block: {(min|max, field): (value, location, processor)}
    out = {}
    for line in reversed(lines):
        match = re.search(r'(min|max)\((mag\(U\)|\w+)\) = ([-0-9.eE+]+) in cell \d+ at location \(([^)]*)\)'
                          r'(?: on processor (\d+))?', line)
        if match:
            key = (match.group(1), match.group(2))
            if key in out:
                break
            out[key] = (float(match.group(3)), match.group(4), match.group(5))
        elif out and 'fieldMinMax' in line:
            break
    return out


def segmentAt(caseDir, angle):
    #remesh segment whose crank-angle range holds angle (system/remeshSegments: name start end, deg mod 360)
    try:
        rows = [l.split() for l in open(os.path.join(caseDir, 'system', 'remeshSegments')) if l.strip() and not l.startswith('#')]
    except OSError:
        return None
    for row in rows:
        start, end = float(row[1]), float(row[2])
        span = (end - start) % 360.0 or 360.0
        if (angle - start) % 360.0 < span:
            return '%s (%g-%g deg)' % (row[0], start, end)
    return None


def latestTimes(caseDir):
    #latest written time and any .incomplete times in processor0 (or the case)
    base = os.path.join(caseDir, 'processor0') if os.path.isdir(os.path.join(caseDir, 'processor0')) else caseDir
    times, incomplete = [], []
    for name in os.listdir(base):
        if name.endswith('.incomplete'):
            incomplete.append(name)
            continue
        try:
            times.append((float(name), name))
        except ValueError:
            continue
    return (max(times)[1] if times else None), incomplete


def firstError(paths, tailBytes):
    for path in paths:
        if not path or not os.path.isfile(path):
            continue
        for line in readTail(path, tailBytes):
            #checkMesh quality failures of the segment meshes are reported by the meshing, not errors here
            if (any(p in line for p in ERROR_PATTERNS) and 'residual' not in line and 'mesh check' not in line
                    and 'trapFpe' not in line):
                return '%s: %s' % (os.path.basename(path), line.strip()[:160])
    return None


def caseStatus(caseDir, nSteps, tailBytes):
    print('== %s' % (os.path.abspath(caseDir)))
    jobs = slurmJob(caseDir)
    if jobs is not None:
        print('\tjob: %s' % ('; '.join(jobs) if jobs else 'none queued or running'))
    outs = sorted(glob.glob(os.path.join(caseDir, '*.out')), key=os.path.getmtime)
    if outs:
        lastLine = [l for l in readTail(outs[-1], 8192) if l.strip()]
        print('\t%s: %s' % (os.path.basename(outs[-1]), lastLine[-1].strip()[:150] if lastLine else '(empty)'))

    log = solverLog(caseDir)
    endTime = readEntry(os.path.join(caseDir, 'system', 'controlDict'), 'endTime')
    latest, incomplete = latestTimes(caseDir)
    print('\tlatest written time %s%s, endTime %s' % (latest, ' (incomplete: %s)' % (' '.join(incomplete)) if incomplete else '',
                                                      endTime))
    if log is None:
        print('\tno solver log yet')
        error = firstError([outs[-1] if outs else None], tailBytes)
        if error:
            print('\tERROR %s' % (error))
        return
    lines = readTail(log, tailBytes)
    blocks = stepBlocks(lines)
    complete = [b for b in blocks if any('ExecutionTime' in l for l in b)]
    timeNow = lastValue(lines, r'^Time = ([-0-9.eE+]+)')
    dt = lastValue(lines, r'^deltaT = ([-0-9.eE+]+)')
    courant = lastValue(lines, r'^Courant Number mean: ([-0-9.eE+]+) max: ([-0-9.eE+]+)')
    print('\t%s: t %s, dt %s, Courant mean %s max %s' % (os.path.basename(log), timeNow.group(1) if timeNow else '?',
          dt.group(1) if dt else '?', '%.3g' % (float(courant.group(1))) if courant else '?',
          '%.3g' % (float(courant.group(2))) if courant else '?'))

    #cost per step and outer iterations over the last nSteps complete steps
    recent = complete[-nSteps:]
    clocks = [float(m.group(1)) for b in recent for m in [lastValue(b, r'ClockTime = ([0-9.]+)')] if m]
    outer = [max([int(m.group(2)) for l in b for m in [re.match(r'^(PIMPLE|SIMPLE): [Ii]teration\s+(\d+)', l)] if m] or [0])
             for b in recent]
    if len(clocks) > 1:
        perStep = (clocks[-1] - clocks[0])/(len(clocks) - 1)
        counts = dict((n, outer.count(n)) for n in sorted(set(outer)))
        print('\tlast %d steps: %.1f s/step, outer iterations %s' % (len(recent), perStep,
              ' '.join('%dx%d' % (n, c) for n, c in counts.items())))
        if timeNow and dt and endTime:
            left = (float(endTime) - float(timeNow.group(1)))/float(dt.group(1))*perStep/3600.0
            print('\tat this rate: %.1f h to endTime (%.1f days)' % (left, left/24.0))
    if complete:
        res = outerResiduals(complete[-1])
        if res:
            print('\tlast step p over the outer loop: %s' % (' '.join('%.1e(%d)' % (r, n) for i, r, n in res)))
            if len(res) > 2 and res[-1][1] > res[1][1]:
                print('\tWARNING: p residual grew over the outer loop of the last step')

    #crank angle, segment
    crankFiles = sorted(glob.glob(os.path.join(caseDir, 'postProcessing', 'crank', '*', 'crank.dat')),
                        key=lambda p: float(os.path.basename(os.path.dirname(p))) if re.match(r'^[-0-9.eE+]+$',
                        os.path.basename(os.path.dirname(p))) else -1.0)
    if crankFiles:
        rows = [l.split() for l in readTail(crankFiles[-1], 4096) if l.strip() and not l.startswith('#')]
        if rows:
            theta, omega = float(rows[-1][1]), float(rows[-1][2])
            freq = readSetupValue(caseDir, 'FREQ')
            print('\tcrank %.2f deg (%.2f mod 360), omega %.4g rad/s (%.4g Hz%s), segment %s'
                  % (theta, theta % 360.0, omega, omega/6.283185307, ', FREQ %s' % (freq) if freq else '',
                     segmentAt(caseDir, theta % 360.0) or '-'))

    #field extremes
    mm = minMaxLines(lines)
    for field in ('T', 'p', 'p_rgh', 'mag(U)', 'rho'):
        lo, hi = mm.get(('min', field)), mm.get(('max', field))
        if lo or hi:
            print('\t%-6s min %s  max %s' % (field, '%.4g' % (lo[0]) if lo else '-',
                  '%.4g at (%s)%s' % (hi[0], hi[1], ' proc %s' % (hi[2]) if hi[2] else '') if hi else '-'))

    #gas state and mass drift from the function objects
    first, last = datRows(caseDir, 'gasAvg')
    if last:
        print('\tgasAvg (t %.6g): %s' % (last[0], ' '.join('%.6g' % (v) for v in last[1:])))
    first, last = datRows(caseDir, 'gasMass')
    if first and last and first[1] != 0:
        print('\tgas mass %.6g kg, drift %+.2e since t %.6g' % (last[1], last[1]/first[1] - 1.0, first[0]))

    error = firstError([log, outs[-1] if outs else None], tailBytes)
    if error:
        print('\tERROR %s' % (error))


def main():
    args = sys.argv[1:]
    nSteps, tailMB, cases = 50, 4.0, []
    i = 0
    while i < len(args):
        if args[i] == '--steps':
            nSteps = int(args[i + 1])
            i += 2
        elif args[i] == '--tailMB':
            tailMB = float(args[i + 1])
            i += 2
        else:
            cases.append(args[i])
            i += 1
    for caseDir in cases or ['.']:
        caseStatus(caseDir, nSteps, int(tailMB*1024*1024))


if __name__ == '__main__':
    main()
