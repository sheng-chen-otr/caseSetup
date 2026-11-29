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

#one-line summary of checkMesh over the moved meshes of a motion dry run (checkMesh -noZero, every written time):
#crank angles checked, how many failed, worst skewness / non-orthogonality and where, negative volumes and wrongly
#oriented faces. Used by motionCheckScript for every remeshing segment.
#usage: python3 motionReport.py <log.checkMeshMotion> [--name seg07] [--start <deg>] [--freq <Hz>] [--crank <crank.dat>]
#never fails the job (exit 0), stdlib only so it runs on cluster nodes

import re
import sys


def readChecks(path):
    #[{time, ok, failed checks, skewness, skew faces, non-orthogonality, negative cells, wrong faces}] per checked time
    checks, current = [], None
    with open(path, errors='replace') as f:
        for line in f:
            match = re.match(r'^Time = (\S+)', line)
            if match:
                current = {'time': float(match.group(1)), 'ok': None, 'failed': 0, 'skew': 0.0, 'skewFaces': 0,
                           'nonOrth': 0.0, 'negative': 0, 'wrongFaces': 0}
                checks.append(current)
                continue
            if current is None:
                continue
            match = re.search(r'Max skewness = ([0-9.eE+-]+)(?:, (\d+) highly skew faces)?', line)
            if match:
                current['skew'] = float(match.group(1))
                current['skewFaces'] = int(match.group(2) or 0)
            match = re.search(r'Mesh non-orthogonality Max: ([0-9.eE+-]+)', line)
            if match:
                current['nonOrth'] = float(match.group(1))
            match = re.search(r'Number of negative volume cells: (\d+)', line)
            if match:
                current['negative'] = int(match.group(1))
            match = re.search(r'Error in face pyramids: (\d+) faces', line)
            if match:
                current['wrongFaces'] = int(match.group(1))
            if 'Mesh OK' in line:
                current['ok'] = True
            match = re.search(r'Failed (\d+) mesh checks', line)
            if match:
                current['ok'] = False
                current['failed'] = int(match.group(1))
    return [c for c in checks if c['ok'] is not None]


def readCrank(path):
    #[(time, crank angle deg)] from the crank solver log (postProcessing/crank/<start>/crank.dat), [] if missing
    rows = []
    try:
        with open(path, errors='replace') as f:
            for line in f:
                parts = line.split()
                if parts and not line.startswith('#'):
                    try:
                        rows.append((float(parts[0]), float(parts[1])))
                    except (ValueError, IndexError):
                        continue
    except OSError:
        return []
    return sorted(rows)


def crankAngleAt(rows, time):
    #crank angle at a written time: the logged angle of that step (the crank can stand still at a stop angle, so
    #start + 360 f t is not exact there)
    best = min(rows, key=lambda row: abs(row[0] - time))
    return best[1] if abs(best[0] - time) <= 1e-9*max(1.0, abs(time)) else None


def main():
    args = sys.argv[1:]
    if not args:
        print('usage: python3 motionReport.py <log.checkMeshMotion> [--name seg07] [--start <deg>] [--freq <Hz>] [--crank <crank.dat>]')
        return
    path, name, start, freq, crank = args[0], None, None, None, []
    for key, value in zip(args[1::2], args[2::2]):
        if key == '--name':
            name = value
        elif key == '--start':
            start = float(value)
        elif key == '--freq':
            freq = float(value)
        elif key == '--crank':
            crank = readCrank(value)
    label = name or path
    try:
        checks = readChecks(path)
    except OSError:
        print('\t%s: no checkMesh log (%s)' % (label, path))
        return
    if not checks:
        print('\t%s: no moved mesh checked (see %s)' % (label, path))
        return
    def where(time):
        #crank angle of a dry-run time: from the crank log, else start + 360 f t, else the time
        angle = crankAngleAt(crank, time) if crank else None
        if angle is None and start is not None and freq:
            angle = start + 360.0*freq*time
        return '%.1f deg' % (angle % 360.0) if angle is not None else 't %g' % (time)
    failed = [c for c in checks if not c['ok']]
    worstSkew = max(checks, key=lambda c: c['skew'])
    worstOrth = max(checks, key=lambda c: c['nonOrth'])
    negative = [c for c in checks if c['negative'] or c['wrongFaces']]
    text = '\t%s: %d moved meshes checked (%s to %s), %s | max skewness %.3g%s at %s | max non-orth %.1f at %s' % (
        label, len(checks), where(checks[0]['time']), where(checks[-1]['time']),
        '%d failed' % (len(failed)) if failed else 'all OK', worstSkew['skew'],
        ' (%d highly skew faces)' % (worstSkew['skewFaces']) if worstSkew['skewFaces'] else '', where(worstSkew['time']),
        worstOrth['nonOrth'], where(worstOrth['time']))
    print(text)
    for c in negative:
        print('\t\tERROR at %s: %d negative volume cells, %d wrongly oriented faces' % (where(c['time']), c['negative'],
                                                                                      c['wrongFaces']))


if __name__ == '__main__':
    main()
