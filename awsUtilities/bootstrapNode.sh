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

#ParallelCluster OnNodeConfigured script for head and compute nodes
set -euo pipefail

ROLE="${1:-compute}"
BUCKET="${2:-}"
SIF_KEY="${3:-infra/openfoam2412.sif}"
BUNDLE_KEY="${4:-infra/caseSetup.tar.gz}"
SNS_TOPIC="${5:-}"

#install Apptainer from official PPA if missing
if ! command -v apptainer >/dev/null 2>&1; then
    export DEBIAN_FRONTEND=noninteractive
    apt-get update
    apt-get install -y --no-install-recommends software-properties-common ca-certificates
    add-apt-repository -y ppa:apptainer/ppa
    apt-get update
    apt-get install -y --no-install-recommends apptainer
fi

mkdir -p /var/lib/caseSetup /run/caseSetup
chmod 0755 /var/lib/caseSetup /run/caseSetup

if [ "$ROLE" = "head" ]; then
    export DEBIAN_FRONTEND=noninteractive
    apt-get update
    apt-get install -y --no-install-recommends python3-numpy
    chown ubuntu:ubuntu /run/caseSetup
    chmod 0775 /run/caseSetup
    mkdir -p /fsx/of /fsx/of/bin /fsx/of/user-v2412 /fsx/of/caseSetup
    chown -R ubuntu:ubuntu /fsx/of
    chmod 0775 /fsx/of /fsx/of/bin /fsx/of/user-v2412

    if [ -n "$BUCKET" ]; then
        if aws s3api head-object --bucket "$BUCKET" --key "$SIF_KEY" >/dev/null 2>&1; then
            tmpSif="/fsx/of/.openfoam2412.sif.tmp.$$"
            aws s3 cp "s3://${BUCKET}/${SIF_KEY}" "$tmpSif" --only-show-errors
            chmod 0755 "$tmpSif"
            mv -f "$tmpSif" /fsx/of/openfoam2412.sif
        fi

        tmpBundle="/tmp/caseSetup.tar.gz.$$"
        aws s3 cp "s3://${BUCKET}/${BUNDLE_KEY}" "$tmpBundle" --only-show-errors
        rm -rf /fsx/of/caseSetup/*
        tar -xzf "$tmpBundle" -C /fsx/of/caseSetup
        rm -f "$tmpBundle"
        chown -R ubuntu:ubuntu /fsx/of/caseSetup
    fi

    if [ -f /fsx/of/caseSetup/awsUtilities/ofShims.sh ]; then
        bash /fsx/of/caseSetup/awsUtilities/ofShims.sh /fsx/of/bin
        chown -R ubuntu:ubuntu /fsx/of/bin
    fi

    if [ -f /fsx/of/caseSetup/awsUtilities/awsWatchdog.sh ]; then
        chmod 0755 /fsx/of/caseSetup/awsUtilities/awsWatchdog.sh
        cat > /etc/systemd/system/casesetup-watchdog.service <<UNIT_EOF
[Unit]
Description=caseSetup head-node Slurm failure and idle cluster watchdog
After=network-online.target

[Service]
Type=oneshot
Environment=PATH=/opt/slurm/bin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin
Environment=AWS_SNS_TOPIC=${SNS_TOPIC}
ExecStart=/fsx/of/caseSetup/awsUtilities/awsWatchdog.sh
UNIT_EOF

        cat > /etc/systemd/system/casesetup-watchdog.timer <<TIMER_EOF
[Unit]
Description=Run caseSetup watchdog every 2 minutes

[Timer]
OnBootSec=2min
OnUnitActiveSec=2min
Unit=casesetup-watchdog.service

[Install]
WantedBy=timers.target
TIMER_EOF

        systemctl daemon-reload
        systemctl enable --now casesetup-watchdog.timer
    fi
fi
