#!/bin/bash
# Copyright (c) 2026 Zhi Sheng Chen
#
# Licensed under the PolyForm Noncommercial License 1.0.0 (the "License").
# You may not use this file except in compliance with the License. Any
# commercial use requires a separate commercial license from the copyright
# holder.
#
# You may obtain a copy of the License at:
#     https://polyformproject.org/licenses/noncommercial/1.0.0
#
# Or see the LICENSE file in the root of this repository.
#
# This software is provided "as is", without warranty of any kind, express or
# implied. See the License for the specific language governing permissions
# and limitations.

#background divergence monitor: tails solver log every 5s, triggers stopAt writeNow + SNS + TERM fallback
set -uo pipefail

LOG_PATH=""
SOLVER_PID=""
MAX_CO="10"
POLL_SEC="5"
KILL_GRACE_SEC="180"
CONTROL_DICT="system/controlDict"
AWS_BIN="${AWS_BIN:-aws}"

while [ $# -gt 0 ]; do
    case "$1" in
        --log) LOG_PATH="$2"; shift 2 ;;
        --solverPid) SOLVER_PID="$2"; shift 2 ;;
        --maxCo) MAX_CO="$2"; shift 2 ;;
        --pollSec) POLL_SEC="$2"; shift 2 ;;
        --killGraceSec) KILL_GRACE_SEC="$2"; shift 2 ;;
        --controlDict) CONTROL_DICT="$2"; shift 2 ;;
        *) echo "unknown arg: $1" >&2; exit 2 ;;
    esac
done

if [ -z "$LOG_PATH" ] || [ -z "$SOLVER_PID" ]; then
    echo "usage: divergenceMonitor.sh --log <path> --solverPid <pid> --maxCo <val>" >&2
    exit 2
fi

_set_stop_now() {
    if command -v foamDictionary >/dev/null 2>&1; then
        foamDictionary "$CONTROL_DICT" -entry stopAt -set writeNow >/dev/null 2>&1 && return 0
    fi
    if [ -f "$CONTROL_DICT" ]; then
        sed -i 's/^\([[:space:]]*stopAt[[:space:]]*\)[^;]*;/\1writeNow;/' "$CONTROL_DICT"
    fi
}

_check_log() {
    python3 - "$LOG_PATH" "$MAX_CO" <<'PYEOF'
import os, re, sys

logPath, maxCo = sys.argv[1], float(sys.argv[2])
if not os.path.isfile(logPath):
    sys.exit(0)

coLimit = 5.0 * maxCo
stepCount = 0
stepsSinceReset = 0
highCoStreak = 0

reTime = re.compile(r'^\s*Time\s*=\s*')
reDt = re.compile(r'\bdeltaT\s*=\s*([0-9eE.+\-]+)')
reCo = re.compile(r'Courant Number\s+mean:\s*[0-9eE.+\-]+\s+max:\s*([0-9eE.+\-]+)')
reFatal = re.compile(r'FOAM FATAL')
reNanInf = re.compile(r'(?<![A-Za-z0-9_])(-?nan|-?inf)(?![A-Za-z0-9_])', re.IGNORECASE)
reNegT = re.compile(r'(?:bounding\s+T,\s*min:|min\(T\)\s*=)\s*(-[0-9eE.+\-]+)')

with open(logPath, errors='replace') as f:
    for line in f:
        if reFatal.search(line):
            print('FOAM FATAL detected: ' + line.strip())
            sys.exit(10)
        mNan = reNanInf.search(line)
        if mNan:
            print('NaN/Inf detected (%s): %s' % (mNan.group(1), line.strip()))
            sys.exit(10)
        mNeg = reNegT.search(line)
        if mNeg and float(mNeg.group(1)) < 0.0:
            print('Negative T detected (%s): %s' % (mNeg.group(1), line.strip()))
            sys.exit(10)
        if 'remeshMassFix' in line or 'grafted' in line:
            stepsSinceReset = 0
        if reTime.match(line):
            stepCount += 1
            stepsSinceReset += 1
        mDt = reDt.search(line)
        if mDt and stepsSinceReset > 30:
            dt = float(mDt.group(1))
            if dt < 1e-8:
                print('deltaT collapse (%g < 1e-8) at step %d' % (dt, stepCount))
                sys.exit(10)
        mCo = reCo.search(line)
        if mCo:
            co = float(mCo.group(1))
            if co > coLimit:
                highCoStreak += 1
                if highCoStreak >= 20:
                    print('Courant max %g > 5*MAX_CO (%g) for 20 consecutive steps' % (co, coLimit))
                    sys.exit(10)
            else:
                highCoStreak = 0
sys.exit(0)
PYEOF
}

while kill -0 "$SOLVER_PID" 2>/dev/null; do
    reason=$(_check_log)
    rc=$?
    if [ "$rc" -eq 10 ]; then
        echo "divergenceMonitor: triggering stopAt writeNow ($reason)"
        _set_stop_now
        if [ -n "${AWS_SNS_TOPIC:-}" ] && command -v "$AWS_BIN" >/dev/null 2>&1; then
            tailLines=$(tail -n 20 "$LOG_PATH" 2>/dev/null || true)
            "$AWS_BIN" sns publish --topic-arn "$AWS_SNS_TOPIC" \
                --subject "caseSetup Divergence Alert" \
                --message "$(printf 'Trigger: %s\nDir: %s\n\nLast 20 log lines:\n%s\n' "$reason" "$(pwd)" "$tailLines")" >/dev/null 2>&1 || true
        fi
        waited=0
        while kill -0 "$SOLVER_PID" 2>/dev/null && [ "$waited" -lt "$KILL_GRACE_SEC" ]; do
            sleep 1
            waited=$((waited + 1))
        done
        if kill -0 "$SOLVER_PID" 2>/dev/null; then
            echo "divergenceMonitor: solver still alive after ${KILL_GRACE_SEC}s, sending SIGTERM to $SOLVER_PID"
            kill -TERM "$SOLVER_PID" 2>/dev/null || true
        fi
        exit 0
    fi
    sleep "$POLL_SEC"
done
