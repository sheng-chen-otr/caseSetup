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

#head-node watchdog (systemd timer every 2 min): SNS failure alerts (once per job) + idle cluster reminder
set -euo pipefail
export PATH="$PATH:/opt/slurm/bin:/usr/local/bin"

STATE_DIR="${WATCHDOG_STATE_DIR:-/var/lib/caseSetup}"
SUBMIT_LOCK="${WATCHDOG_SUBMIT_LOCK:-/run/caseSetup/submit.lock}"
PROC_UPTIME="${WATCHDOG_PROC_UPTIME:-/proc/uptime}"
SACCT_BIN="${SACCT_BIN:-sacct}"
SCONTROL_BIN="${SCONTROL_BIN:-scontrol}"
SQUEUE_BIN="${SQUEUE_BIN:-squeue}"
AWS_BIN="${AWS_BIN:-aws}"
NOW_EPOCH="${WATCHDOG_NOW_EPOCH:-$(date +%s)}"
IDLE_GRACE_SEC="${WATCHDOG_IDLE_GRACE_SEC:-1800}"
IDLE_EMPTY_SEC="${WATCHDOG_IDLE_EMPTY_SEC:-1200}"
IDLE_REPEAT_SEC="${WATCHDOG_IDLE_REPEAT_SEC:-7200}"
LOCK_TTL_SEC="${WATCHDOG_LOCK_TTL_SEC:-1800}"

mkdir -p "$STATE_DIR"
ALERTED_FILE="${STATE_DIR}/alerted_jobs"
IDLE_SINCE_FILE="${STATE_DIR}/idle_since"
LAST_IDLE_ALERT_FILE="${STATE_DIR}/last_idle_alert"
touch "$ALERTED_FILE"

_publish_sns() {
    local subject="$1"
    local message="$2"
    if [ -n "${AWS_SNS_TOPIC:-}" ] && command -v "$AWS_BIN" >/dev/null 2>&1; then
        "$AWS_BIN" sns publish --topic-arn "$AWS_SNS_TOPIC" --subject "$subject" --message "$message" >/dev/null 2>&1 || true
    fi
}

#Part A: failed/cancelled/timed-out Slurm jobs (alert once per job ID)
jobRecords=""
if command -v "$SACCT_BIN" >/dev/null 2>&1; then
    jobRecords=$("$SACCT_BIN" -n -P -X -S now-1day --format=JobID,JobName,State,WorkDir 2>/dev/null || true)
fi
if [ -z "$(printf '%s' "$jobRecords" | tr -d '[:space:]')" ] && command -v "$SCONTROL_BIN" >/dev/null 2>&1; then
    jobRecords=$("$SCONTROL_BIN" show job -o 2>/dev/null | awk '{
        id=""; name=""; state=""; reason=""; workdir="";
        for (i=1; i<=NF; i++) {
            if ($i ~ /^JobId=/) { id=substr($i, 7); }
            else if ($i ~ /^JobName=/) { name=substr($i, 9); }
            else if ($i ~ /^JobState=/) { state=substr($i, 10); }
            else if ($i ~ /^Reason=/) { reason=substr($i, 8); }
            else if ($i ~ /^WorkDir=/) { workdir=substr($i, 9); }
        }
        if (id != "" && reason != "DependencyNeverSatisfied") {
            print id "|" name "|" state "|" workdir;
        }
    }' || true)
fi
if [ -n "$(printf '%s' "$jobRecords" | tr -d '[:space:]')" ]; then
    while IFS='|' read -r jobId jobName state workDir; do
        [ -n "$jobId" ] || continue
        case "$state" in
            FAILED*|CANCELLED*|TIMEOUT*|OUT_OF_MEMORY*|NODE_FAIL*) ;;
            *) continue ;;
        esac
        if grep -qxF "$jobId" "$ALERTED_FILE" 2>/dev/null; then
            continue
        fi
        tailText="(no log found)"
        if [ -n "$workDir" ] && [ -d "$workDir" ]; then
            latestLog=$(ls -1t "$workDir"/*.out "$workDir"/log.* 2>/dev/null | head -n 1 || true)
            if [ -n "$latestLog" ] && [ -f "$latestLog" ]; then
                tailText=$(tail -n 30 "$latestLog" 2>/dev/null || true)
            fi
        fi
        msg=$(printf 'Slurm job %s (%s) ended with state: %s\nWorkDir: %s\n\nLast 30 lines:\n%s\n' \
            "$jobId" "$jobName" "$state" "$workDir" "$tailText")
        _publish_sns "caseSetup Slurm Failure: ${jobName} (${jobId})" "$msg"
        echo "$jobId" >> "$ALERTED_FILE"
    done <<< "$jobRecords"
fi

#Part B: idle cluster protection (grace > 30m, no active submit.lock, squeue empty >= 20m, repeat every 2h)
uptimeSec=0
if [ -r "$PROC_UPTIME" ]; then
    uptimeSec=$(awk '{printf "%d", $1}' "$PROC_UPTIME" 2>/dev/null || echo 0)
fi
if [ "$uptimeSec" -lt "$IDLE_GRACE_SEC" ]; then
    rm -f "$IDLE_SINCE_FILE"
    exit 0
fi

if [ -f "$SUBMIT_LOCK" ]; then
    lockEpoch=$(head -n 1 "$SUBMIT_LOCK" 2>/dev/null | tr -dc '0-9' || echo 0)
    if [ -n "$lockEpoch" ] && [ $((NOW_EPOCH - lockEpoch)) -lt "$LOCK_TTL_SEC" ]; then
        rm -f "$IDLE_SINCE_FILE"
        exit 0
    fi
fi

queueOut=""
if command -v "$SQUEUE_BIN" >/dev/null 2>&1; then
    queueOut=$("$SQUEUE_BIN" -h 2>/dev/null || true)
fi
if [ -n "$(printf '%s' "$queueOut" | tr -d '[:space:]')" ]; then
    rm -f "$IDLE_SINCE_FILE"
    exit 0
fi

if [ ! -f "$IDLE_SINCE_FILE" ]; then
    echo "$NOW_EPOCH" > "$IDLE_SINCE_FILE"
    exit 0
fi

idleSince=$(cat "$IDLE_SINCE_FILE" 2>/dev/null | tr -dc '0-9' || echo "$NOW_EPOCH")
idleElapsed=$((NOW_EPOCH - idleSince))
if [ "$idleElapsed" -lt "$IDLE_EMPTY_SEC" ]; then
    exit 0
fi

lastAlert=0
if [ -f "$LAST_IDLE_ALERT_FILE" ]; then
    lastAlert=$(cat "$LAST_IDLE_ALERT_FILE" 2>/dev/null | tr -dc '0-9' || echo 0)
fi
if [ "$lastAlert" -eq 0 ] || [ $((NOW_EPOCH - lastAlert)) -ge "$IDLE_REPEAT_SEC" ]; then
    _publish_sns "Campaign Idle -- Ready for awsClusterDown.py" \
        "ParallelCluster head node has been idle (squeue empty) for $((idleElapsed / 60)) minutes. Run awsClusterDown.py --confirm to stop ~$0.57/hr HeadNode+FSx billing."
    echo "$NOW_EPOCH" > "$LAST_IDLE_ALERT_FILE"
fi
