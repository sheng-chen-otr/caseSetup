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

#emergency kill switch: scancel Slurm jobs, STOP_REQUESTED fleet, terminate compute EC2s, optional cluster delete
import argparse
import os
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
import awsConfig
import awsClusterDown


def killAll(cfg, confirm=False, deleteCluster=False, clients=None, runner=None):
    #stop all jobs and compute instances for cfg['cluster'], optionally delete cluster + FSx
    cluster = cfg['cluster']
    region = cfg['region']
    if not confirm:
        sys.exit('ERROR! Emergency kill for cluster %s (%s): pass --confirm to proceed.' % (cluster, region))

    runFn = runner or subprocess.run
    info = None
    try:
        info = awsClusterDown.describeCluster(cluster, region, runner=runFn)
    except SystemExit as exc:
        print('\tWARNING: describe-cluster failed (%s); continuing with EC2 termination' % (exc,))

    headIp = ''
    if info:
        headIp = info.get('headNode', {}).get('publicIpAddress') or info.get('headNode', {}).get('privateIpAddress', '')
    if headIp:
        sshUser = cfg.get('sshUser', 'ubuntu')
        resCancel = runFn(
            awsConfig.sshBaseCmd(cfg, headIp, timeout=8) + ['export PATH="/opt/slurm/bin:$PATH"; scancel -u %s || true' % (sshUser,)],
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
        )
        if resCancel.returncode == 0:
            print('\tscancel issued on head node %s' % (headIp,))
        else:
            print('\tWARNING: SSH scancel failed (%s); continuing' % ((resCancel.stdout or '').strip(),))

    resFleet = runFn([
        'pcluster', 'update-compute-fleet',
        '--cluster-name', cluster,
        '--region', region,
        '--status', 'STOP_REQUESTED',
    ], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if resFleet.returncode == 0:
        print('\tcompute fleet set to STOP_REQUESTED')
    else:
        print('\tWARNING: update-compute-fleet returned %d: %s' % (resFleet.returncode, (resFleet.stdout or '').strip()))

    ec2 = clients['ec2'] if (clients and 'ec2' in clients) else awsConfig.makeClient('ec2', region=region)
    resp = ec2.describe_instances(Filters=[
        {'Name': 'tag:parallelcluster:cluster-name', 'Values': [cluster]},
        {'Name': 'instance-state-name', 'Values': ['pending', 'running', 'stopping', 'stopped']},
    ])
    computeIds = []
    headIds = []
    for resv in resp.get('Reservations', []):
        for inst in resv.get('Instances', []):
            tags = {t['Key']: t['Value'] for t in inst.get('Tags', [])}
            if tags.get('parallelcluster:node-type') == 'HeadNode':
                headIds.append(inst['InstanceId'])
            else:
                computeIds.append(inst['InstanceId'])

    if computeIds:
        ec2.terminate_instances(InstanceIds=computeIds)
        print('\tterminated %d compute instance(s): %s' % (len(computeIds), ', '.join(computeIds)))
    else:
        print('\tno running/pending compute instances found')

    verify = ec2.describe_instances(Filters=[
        {'Name': 'tag:parallelcluster:cluster-name', 'Values': [cluster]},
        {'Name': 'instance-state-name', 'Values': ['pending', 'running']},
    ])
    remainingCompute = [
        inst['InstanceId']
        for resv in verify.get('Reservations', [])
        for inst in resv.get('Instances', [])
        if {t['Key']: t['Value'] for t in inst.get('Tags', [])}.get('parallelcluster:node-type') != 'HeadNode'
        and inst['InstanceId'] not in computeIds
    ]
    if remainingCompute:
        print('\tWARNING: %d compute instance(s) still active: %s' % (len(remainingCompute), ', '.join(remainingCompute)))
    else:
        print('\tverified: zero compute instances active')

    deleted = False
    if deleteCluster:
        resDel = runFn([
            'pcluster', 'delete-cluster',
            '--cluster-name', cluster,
            '--region', region,
            '--wait',
        ], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        if resDel.returncode != 0:
            sys.exit('ERROR! pcluster delete-cluster failed:\n%s' % (resDel.stdout or '',))
        deleted = True
        print('\tcluster %s and managed FSx deleted ($0.00/hr).' % (cluster,))
    else:
        print('\tNOTE: HeadNode (%s) and managed FSx remain active (~$0.57/hr) until awsClusterDown.py or --deleteCluster.'
              % (', '.join(headIds) if headIds else 'head',))

    return {
        'cluster': cluster,
        'terminatedCompute': computeIds,
        'remainingCompute': remainingCompute,
        'headInstances': headIds if not deleted else [],
        'deletedCluster': deleted,
    }


def parseArgs(argv=None):
    parser = argparse.ArgumentParser(description='Emergency stop for ParallelCluster jobs and compute EC2 instances')
    parser.add_argument('--config', default=None, help='Path to aws.ini (default: ~/.config/caseSetup/aws.ini)')
    parser.add_argument('--cluster', default=None, help='Override cluster name from aws.ini')
    parser.add_argument('--confirm', action='store_true', help='Confirm emergency job cancel and EC2 termination')
    parser.add_argument('--deleteCluster', action='store_true', help='Also delete cluster + managed FSx ($0/hr)')
    return parser.parse_args(argv)


def main(argv=None):
    args = parseArgs(argv)
    cfg = awsConfig.loadConfig(args.config)
    if args.cluster:
        cfg['cluster'] = args.cluster
    killAll(cfg, confirm=args.confirm, deleteCluster=args.deleteCluster)


if __name__ == '__main__':
    main()
