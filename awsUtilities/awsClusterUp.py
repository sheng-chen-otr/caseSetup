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

#renders pcluster.yaml in memory from aws.ini, uploads bootstrap/repo to S3, and creates ParallelCluster + FSx
import argparse
import json
import os
import subprocess
import sys
import tarfile
import tempfile

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
import awsConfig
import awsPreflight

BUNDLE_EXCLUDE_DIRS = {'.git', '.venv', '__pycache__', '.pytest_cache', 'internalDemoCase', 'motorbikeDemoCase'}


def packageRepoBundle(repoDir, outTarPath):
    #tar.gz caseSetup repository for /fsx/of/caseSetup (excluding git, venv, caches, .sif)
    repoDir = os.path.abspath(repoDir)

    def _filter(info):
        parts = info.name.split('/')
        if any(p in BUNDLE_EXCLUDE_DIRS or p.startswith('linux64Gcc') for p in parts):
            return None
        if info.name.endswith(('.pyc', '.pyo', '.sif')):
            return None
        return info

    with tarfile.open(outTarPath, 'w:gz') as tf:
        for entry in sorted(os.listdir(repoDir)):
            if entry in BUNDLE_EXCLUDE_DIRS:
                continue
            tf.add(os.path.join(repoDir, entry), arcname=entry, filter=_filter)
    return outTarPath


def clusterUp(cfg, repoDir=None, dryRun=False, confirm=False, skipPreflight=False, clients=None, runner=None):
    #create ParallelCluster + managed FSx SCRATCH_2 stack from aws.ini
    yamlText = awsConfig.renderPclusterYaml(cfg)
    if dryRun:
        print('\n\t[dryRun] Cluster create preview (zero AWS calls made):')
        print('\t\tcluster:  %s (%s, %s, subnet %s)' % (cfg['cluster'], cfg['region'], cfg['az'], cfg['subnetId']))
        print('\t\thead:     %s' % (cfg['headInstance'],))
        print('\t\tqueues:   solve-384 (%dx %s On-Demand), post-cpu (%dx %s Spot)' % (
            cfg['solveMaxCount'], cfg['solveInstance'], cfg['postMaxCount'], cfg['postInstance']))
        print('\t\tFSx:      %d GiB SCRATCH_2 (/fsx)' % (cfg['fsxCapacityGiB'],))
        print('\t\tS3:       s3://%s (sif=%s, bundle=%s)' % (cfg['bucket'], cfg['sifKey'], cfg['bundleKey']))
        return {'status': 'dryRun', 'yaml': yamlText}

    if not confirm:
        sys.exit('ERROR! Creating ParallelCluster + managed FSx incurs AWS charges (~$0.57/hr idle). '
                 'Pass --confirm to proceed (or --dryRun to preview).')

    if not skipPreflight:
        allOk, _ = awsPreflight.runPreflight(cfg, clients=clients)
        if not allOk:
            sys.exit('ERROR! Preflight checks failed; aborting cluster creation.')

    if cfg.get('computeSubnetId') and cfg['computeSubnetId'] != cfg['subnetId']:
        if clients is None or 'ec2' in clients:
            awsConfig.ensurePrivateNatGateway(cfg, clients=clients)

    repoRoot = os.path.abspath(repoDir or os.path.join(os.path.dirname(os.path.realpath(__file__)), os.pardir))
    s3 = clients['s3'] if (clients and 's3' in clients) else awsConfig.makeClient('s3', region=cfg['region'])

    bootstrapPath = os.path.join(repoRoot, 'awsUtilities', 'bootstrapNode.sh')
    print('\n\tUploading bootstrapNode.sh and caseSetup bundle to s3://%s...' % (cfg['bucket'],))
    s3.upload_file(bootstrapPath, cfg['bucket'], 'infra/bootstrapNode.sh')

    fdBundle, bundleTmp = tempfile.mkstemp(prefix='caseSetup-bundle-', suffix='.tar.gz')
    os.close(fdBundle)
    fdYaml, yamlTmp = tempfile.mkstemp(prefix='pcluster-', suffix='.yaml')
    os.close(fdYaml)
    os.chmod(yamlTmp, 0o600)
    runFn = runner or subprocess.run

    try:
        packageRepoBundle(repoRoot, bundleTmp)
        s3.upload_file(bundleTmp, cfg['bucket'], cfg['bundleKey'])
        with open(yamlTmp, 'w') as f:
            f.write(yamlText)

        print('\tCreating ParallelCluster %s in %s (%s)...' % (cfg['cluster'], cfg['region'], cfg['az']))
        cmd = [
            'pcluster', 'create-cluster',
            '--cluster-name', cfg['cluster'],
            '--cluster-configuration', yamlTmp,
            '--region', cfg['region'],
            '--wait',
        ]
        res = runFn(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        if res.returncode != 0:
            sys.exit('ERROR! pcluster create-cluster failed:\n%s' % (res.stdout or '',))

        desc = runFn([
            'pcluster', 'describe-cluster',
            '--cluster-name', cfg['cluster'],
            '--region', cfg['region'],
        ], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        info = {}
        if desc.returncode == 0 and desc.stdout:
            try:
                info = json.loads(desc.stdout)
            except ValueError:
                pass
        headIp = info.get('headNode', {}).get('publicIpAddress') or info.get('headNode', {}).get('privateIpAddress', '')
        print('\tCluster %s is %s%s' % (
            cfg['cluster'], info.get('clusterStatus', 'CREATE_COMPLETE'),
            ' (head IP %s)' % (headIp,) if headIp else ''))
        return {'status': info.get('clusterStatus', 'CREATE_COMPLETE'), 'headIp': headIp, 'cluster': info}
    finally:
        for p in (bundleTmp, yamlTmp):
            if os.path.isfile(p):
                os.remove(p)


def parseArgs(argv=None):
    parser = argparse.ArgumentParser(description='Create ephemeral ParallelCluster + managed FSx for caseSetup')
    parser.add_argument('--config', default=None, help='Path to aws.ini (default: ~/.config/caseSetup/aws.ini)')
    parser.add_argument('--cluster', default=None, help='Override cluster name from aws.ini')
    parser.add_argument('--solveInstance', default=None, help='Override solve-384 instance type (e.g. c8a.4xlarge)')
    parser.add_argument('--dryRun', action='store_true', help='Preview rendered configuration without AWS calls')
    parser.add_argument('--confirm', action='store_true', help='Confirm creation of billable AWS resources')
    parser.add_argument('--skipPreflight', action='store_true', help='Skip awsPreflight checks before create-cluster')
    return parser.parse_args(argv)


def main(argv=None):
    args = parseArgs(argv)
    cfg = awsConfig.loadConfig(args.config, requireSshKey=not args.dryRun)
    if args.cluster:
        cfg['cluster'] = args.cluster
    if args.solveInstance:
        cfg['solveInstance'] = args.solveInstance
    clusterUp(cfg, dryRun=args.dryRun, confirm=args.confirm, skipPreflight=args.skipPreflight)


if __name__ == '__main__':
    main()
