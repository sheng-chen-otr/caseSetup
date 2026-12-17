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

#verifies squeue empty and .s3Synced markers on /fsx, then deletes ParallelCluster + managed FSx ($0/hr)
import argparse
import json
import os
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
import awsConfig


def describeCluster(clusterName, region, runner=None):
    #return parsed pcluster describe-cluster dict, or None if the cluster does not exist
    runFn = runner or subprocess.run
    res = runFn([
        'pcluster', 'describe-cluster',
        '--cluster-name', clusterName,
        '--region', region,
    ], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if res.returncode != 0:
        out = (res.stdout or '').lower()
        if 'notfound' in out or 'does not exist' in out or 'not found' in out:
            return None
        sys.exit('ERROR! pcluster describe-cluster failed:\n%s' % (res.stdout or '',))
    return json.loads(res.stdout)


def checkHeadNodeReadyForTeardown(headIp, sshUser='ubuntu', runner=None, cfg=None):
    #check squeue is empty and every /fsx/<JOB>/CASES/<case> has .s3Synced
    runFn = runner or subprocess.run
    remoteCmd = (
        'export PATH="/opt/slurm/bin:$PATH"; '
        'echo "===SQUEUE==="; squeue -h -o "%i %T %j" 2>/dev/null || true; '
        'echo "===UNSYNCED==="; '
        'for d in /fsx/*/CASES/*; do '
        'if [ -d "$d" ] && [ ! -f "$d/.s3Synced" ]; then echo "$d"; fi; '
        'done'
    )
    sshCfg = dict(cfg or {})
    sshCfg.setdefault('sshUser', sshUser)
    res = runFn(
        awsConfig.sshBaseCmd(sshCfg, headIp, timeout=10) + [remoteCmd],
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
    )
    if res.returncode != 0:
        sys.exit('ERROR! SSH check to head node %s failed (pass --force to delete anyway):\n%s'
                 % (headIp, res.stdout or ''))

    jobs, unsynced = [], []
    section = None
    for line in (res.stdout or '').splitlines():
        s = line.strip()
        if s == '===SQUEUE===':
            section = 'squeue'
        elif s == '===UNSYNCED===':
            section = 'unsynced'
        elif s:
            if section == 'squeue':
                jobs.append(s)
            elif section == 'unsynced':
                unsynced.append(s)
    return (not jobs and not unsynced), jobs, unsynced


def clusterDown(cfg, force=False, dryRun=False, confirm=False, clients=None, runner=None):
    #verify campaign complete and delete ParallelCluster + managed FSx stack
    runFn = runner or subprocess.run
    info = describeCluster(cfg['cluster'], cfg['region'], runner=runFn)
    if info is None:
        print('\n\tCluster %s does not exist in %s ($0.00/hr).' % (cfg['cluster'], cfg['region']))
        return {'status': 'absent'}

    headIp = info.get('headNode', {}).get('publicIpAddress') or info.get('headNode', {}).get('privateIpAddress', '')
    if not force:
        if not headIp:
            sys.exit('ERROR! Cannot determine head node IP for %s to verify squeue/.s3Synced '
                     '(pass --force to delete anyway).' % (cfg['cluster'],))
        ok, jobs, unsynced = checkHeadNodeReadyForTeardown(
            headIp, sshUser=cfg.get('sshUser', 'ubuntu'), runner=runFn, cfg=cfg)
        if not ok:
            parts = []
            if jobs:
                parts.append('active Slurm job(s): %s' % ('; '.join(jobs),))
            if unsynced:
                parts.append('case(s) missing .s3Synced: %s' % (', '.join(unsynced),))
            sys.exit('ERROR! Refusing to delete %s (%s). Pass --force to override.' % (cfg['cluster'], '; '.join(parts)))

    if dryRun:
        print('\n\t[dryRun] Cluster %s in %s is ready for deletion (managed FSx will also be deleted).'
              % (cfg['cluster'], cfg['region']))
        return {'status': 'dryRun'}

    if not confirm:
        sys.exit('ERROR! Pass --confirm to delete cluster %s and its managed FSx.' % (cfg['cluster'],))

    print('\n\tDeleting ParallelCluster %s in %s (includes managed FSx)...' % (cfg['cluster'], cfg['region']))
    res = runFn([
        'pcluster', 'delete-cluster',
        '--cluster-name', cfg['cluster'],
        '--region', cfg['region'],
        '--wait',
    ], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if res.returncode != 0:
        sys.exit('ERROR! pcluster delete-cluster failed:\n%s' % (res.stdout or '',))
    if cfg.get('computeSubnetId') and cfg['computeSubnetId'] != cfg['subnetId']:
        if clients is None or 'ec2' in clients:
            awsConfig.cleanupPrivateNatGateway(cfg, clients=clients)
    print('\tCluster %s and managed FSx deleted ($0.00/hr).' % (cfg['cluster'],))
    return {'status': 'deleted'}


def parseArgs(argv=None):
    parser = argparse.ArgumentParser(description='Verify S3 sync and delete ephemeral ParallelCluster + FSx')
    parser.add_argument('--config', default=None, help='Path to aws.ini (default: ~/.config/caseSetup/aws.ini)')
    parser.add_argument('--cluster', default=None, help='Override cluster name from aws.ini')
    parser.add_argument('--force', action='store_true', help='Skip head-node squeue and .s3Synced checks')
    parser.add_argument('--dryRun', action='store_true', help='Check readiness without deleting the cluster')
    parser.add_argument('--confirm', action='store_true', help='Confirm deletion of cluster and managed FSx')
    return parser.parse_args(argv)


def main(argv=None):
    args = parseArgs(argv)
    cfg = awsConfig.loadConfig(args.config)
    if args.cluster:
        cfg['cluster'] = args.cluster
    clusterDown(cfg, force=args.force, dryRun=args.dryRun, confirm=args.confirm)


if __name__ == '__main__':
    main()
