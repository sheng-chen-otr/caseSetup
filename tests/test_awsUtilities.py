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

import io
import json
import os
import signal
import stat
import subprocess
import sys
import tarfile
import time

import pytest
import yaml

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), os.pardir))
AWS_UTILS = os.path.join(REPO_ROOT, 'awsUtilities')
if AWS_UTILS not in sys.path:
    sys.path.insert(0, AWS_UTILS)

import awsConfig
import awsPreflight
import awsClusterUp
import awsClusterDown
import awsSecrets
import awsSubmit
import awsKillAll


def _sampleCfg(**overrides):
    cfg = {
        'region': 'us-east-2',
        'az': 'us-east-2b',
        'subnetId': 'subnet-00000000000000000',
        'cluster': 'example-cfd',
        'bucket': 'example-cfd-bucket',
        'snsTopic': 'arn:aws:sns:us-east-2:000000000000:example-alerts',
        'googleSecret': 'example/google-bundle',
        'pclusterVersion': '3.12.0',
        'headInstance': 'c8a.2xlarge',
        'solveInstance': 'hpc8a.96xlarge',
        'postInstance': 'r8a.2xlarge',
        'solveMaxCount': 2,
        'postMaxCount': 1,
        'fsxCapacityGiB': 1200,
        'sifKey': 'infra/openfoam2412.sif',
        'bundleKey': 'infra/caseSetup.tar.gz',
        'sshKey': 'example-keypair',
        'sshUser': 'ubuntu',
        'nodePolicyArn': '',
        'budgetName': '',
    }
    cfg.update(overrides)
    return cfg


def test_aws_config_load_and_validation(tmp_path):
    iniPath = tmp_path / 'aws.ini'
    iniPath.write_text(
        '[aws]\n'
        'region = us-east-2\n'
        'az = us-east-2b\n'
        'subnetId = subnet-00000000000000000\n'
        'cluster = example-cfd\n'
        'bucket = s3://example-cfd-bucket/\n'
        'snsTopic = arn:aws:sns:us-east-2:000000000000:example-alerts\n'
        'googleSecret = example/google-bundle\n'
        'sshKey = example-keypair\n'
    )
    cfg = awsConfig.loadConfig(str(iniPath), requireSshKey=True)
    assert cfg['bucket'] == 'example-cfd-bucket'
    assert cfg['solveMaxCount'] == 2
    assert cfg['fsxCapacityGiB'] == 1200

    with pytest.raises(SystemExit):
        awsConfig.loadConfig(str(tmp_path / 'missing.ini'))

    badIni = tmp_path / 'bad.ini'
    badIni.write_text('[aws]\nregion = us-east-2\nbucket = <bucket>\n')
    with pytest.raises(SystemExit):
        awsConfig.loadConfig(str(badIni))

    noSsh = tmp_path / 'nossh.ini'
    noSsh.write_text(iniPath.read_text().replace('sshKey = example-keypair\n', ''))
    assert awsConfig.loadConfig(str(noSsh), requireSshKey=False)['sshKey'] == ''
    with pytest.raises(SystemExit):
        awsConfig.loadConfig(str(noSsh), requireSshKey=True)


def test_render_pcluster_yaml_single_az_and_no_placeholders():
    cfg = _sampleCfg()
    yamlText = awsConfig.renderPclusterYaml(cfg)
    nonComment = '\n'.join(l for l in yamlText.splitlines() if not l.lstrip().startswith('#'))
    assert '<' not in nonComment and '>' not in nonComment
    assert 'Os: ubuntu2204' in yamlText
    parsedBase = yaml.safe_load(yamlText)
    assert parsedBase['Image']['Os'] == 'ubuntu2204'
    assert 'SubnetId: subnet-00000000000000000' in yamlText
    assert nonComment.count('subnet-00000000000000000') == 3
    assert 'DeploymentType: SCRATCH_2' in yamlText
    assert 'StorageCapacity: 1200' in yamlText
    assert 'MinCount: 0' in yamlText
    assert 'CapacityType: ONDEMAND' in yamlText
    assert 'CapacityType: SPOT' in yamlText
    assert 'Enabled: true' in yamlText
    assert 'AdditionalIamPolicies' not in yamlText

    cfgPolicy = _sampleCfg(nodePolicyArn='arn:aws:iam::000000000000:policy/example-node-policy')
    yamlPolicy = awsConfig.renderPclusterYaml(cfgPolicy)
    assert yamlPolicy.count('Policy: arn:aws:iam::000000000000:policy/example-node-policy') == 3
    parsedPolicy = yaml.safe_load(yamlPolicy)
    assert parsedPolicy['HeadNode']['Iam']['AdditionalIamPolicies'][0]['Policy'] == cfgPolicy['nodePolicyArn']
    for q in parsedPolicy['Scheduling']['SlurmQueues']:
        assert q['Iam']['AdditionalIamPolicies'][0]['Policy'] == cfgPolicy['nodePolicyArn']

    # Standard test instance (c8a.4xlarge) disables EFA and PlacementGroup automatically
    cfgStd = _sampleCfg(solveInstance='c8a.4xlarge')
    assert awsConfig.isEfaEnabled(cfg) is True
    assert awsConfig.isEfaEnabled(cfgStd) is False
    yamlStd = awsConfig.renderPclusterYaml(cfgStd)
    parsedStd = yaml.safe_load(yamlStd)
    assert parsedStd['Scheduling']['SlurmQueues'][0]['ComputeResources'][0]['InstanceType'] == 'c8a.4xlarge'
    assert 'c8a.4xlarge' in yamlStd
    assert 'Efa:' not in yamlStd
    assert 'PlacementGroup:' not in yamlStd

    cfgSplit = _sampleCfg(computeSubnetId='subnet-11111111111111111')
    parsedSplit = yaml.safe_load(awsConfig.renderPclusterYaml(cfgSplit))
    assert parsedSplit['HeadNode']['Networking']['SubnetId'] == cfg['subnetId']
    for q in parsedSplit['Scheduling']['SlurmQueues']:
        assert q['Networking']['SubnetIds'] == ['subnet-11111111111111111']


def test_ssh_base_cmd_auto_detects_key(tmp_path, monkeypatch):
    sshDir = tmp_path / '.ssh'
    sshDir.mkdir()
    pem = sshDir / 'example-keypair.pem'
    pem.write_text('KEY')
    monkeypatch.setenv('HOME', str(tmp_path))
    cmd = awsConfig.sshBaseCmd(_sampleCfg(), '198.51.100.10')
    assert '-i' in cmd and str(pem) in cmd
    assert 'StrictHostKeyChecking=accept-new' in cmd
    assert cmd[-1] == 'ubuntu@198.51.100.10'


def test_bootstrap_node_script_syntax_and_roles():
    script = os.path.join(AWS_UTILS, 'bootstrapNode.sh')
    res = subprocess.run(['bash', '-n', script], capture_output=True, text=True)
    assert res.returncode == 0, res.stderr
    txt = open(script).read()
    assert 'ppa:apptainer/ppa' in txt
    assert 'ofShims.sh /fsx/of/bin' in txt
    assert 'casesetup-watchdog.timer' in txt
    assert '/fsx/of/openfoam2412.sif' in txt


class _FakeSts:
    def get_caller_identity(self):
        return {'Account': '000000000000', 'Arn': 'arn:aws:iam::000000000000:user/example'}


class _FakeEc2:
    def __init__(self, az='us-east-2b', offered=None):
        self.az = az
        self.offered = offered if offered is not None else ['c8a.2xlarge', 'hpc8a.96xlarge', 'r8a.2xlarge']

    def describe_subnets(self, SubnetIds):
        return {'Subnets': [{'SubnetId': SubnetIds[0], 'AvailabilityZone': self.az}]}

    def describe_instance_type_offerings(self, LocationType, Filters):
        return {'InstanceTypeOfferings': [{'InstanceType': t} for t in self.offered]}


class _FakeQuotas:
    def __init__(self, values=None):
        self.values = values or {'L-F7858A77': 384.0, 'L-34B43A08': 32.0, 'L-1216C47A': 64.0}

    def get_service_quota(self, ServiceCode, QuotaCode):
        return {'Quota': {'QuotaCode': QuotaCode, 'QuotaName': QuotaCode, 'Value': self.values[QuotaCode]}}


class _FakeS3:
    def __init__(self, hasSif=True):
        self.objects = {}
        if hasSif:
            self.objects['infra/openfoam2412.sif'] = b'SIF'
        self.uploaded = []

    def put_object(self, Bucket, Key, Body):
        self.objects[Key] = Body

    def get_object(self, Bucket, Key):
        return {'Body': io.BytesIO(self.objects[Key])}

    def delete_object(self, Bucket, Key):
        self.objects.pop(Key, None)

    def head_object(self, Bucket, Key):
        if Key not in self.objects:
            raise KeyError(Key)
        return {'ContentLength': len(self.objects[Key])}

    def upload_file(self, Filename, Bucket, Key):
        self.uploaded.append((Filename, Bucket, Key))


class _FakeSecrets:
    def __init__(self, payload=None):
        if payload is None:
            payload = {
                'serviceAccountJson': {'client_email': 'sa@example.iam.gserviceaccount.com', 'private_key': 'KEY'},
                'gsheetIni': '[gsheet]\nsheetId = example-sheet-id\n',
                'driveIni': '[drive]\nfolderId = example-folder-id\n',
            }
        self.payload = payload

    def get_secret_value(self, SecretId):
        return {'SecretString': json.dumps(self.payload) if isinstance(self.payload, dict) else self.payload}


class _FakeSns:
    def __init__(self, arns=None):
        self.arns = arns if arns is not None else ['arn:aws:sns:us-east-2:000000000000:example-alerts:sub1']

    def list_subscriptions_by_topic(self, TopicArn):
        return {'Subscriptions': [{'SubscriptionArn': a} for a in self.arns]}


class _FakeBudgets:
    def __init__(self, names=None):
        self.names = names if names is not None else ['monthly-cfd-cap']

    def describe_budgets(self, AccountId):
        return {'Budgets': [{'BudgetName': n} for n in self.names]}


def _mockClients(**overrides):
    clients = {
        'sts': _FakeSts(),
        'ec2': _FakeEc2(),
        'service-quotas': _FakeQuotas(),
        's3': _FakeS3(),
        'secretsmanager': _FakeSecrets(),
        'sns': _FakeSns(),
        'budgets': _FakeBudgets(),
    }
    clients.update(overrides)
    return clients


def test_preflight_all_pass_and_ram_cleanup():
    cfg = _sampleCfg()
    seenDirs = []

    def _verifier(tmpDir):
        seenDirs.append(tmpDir)
        assert os.path.isfile(os.path.join(tmpDir, 'internal_cfd_credentials.json'))
        assert os.path.isfile(os.path.join(tmpDir, 'gsheet.ini'))
        assert os.path.isfile(os.path.join(tmpDir, 'drive.ini'))

    clients = _mockClients()
    allOk, results = awsPreflight.runPreflight(cfg, clients=clients, googleVerifier=_verifier)
    assert allOk is True
    assert len(results) == 7
    assert len(seenDirs) == 1
    assert not os.path.exists(seenDirs[0])
    assert not any(k.startswith('infra/.preflight-') for k in clients['s3'].objects)


def test_preflight_failure_modes():
    cfg = _sampleCfg()
    ok, _ = awsPreflight.runPreflight(cfg, clients=_mockClients(ec2=_FakeEc2(az='us-east-2a')), skipGoogleAuth=True)
    assert ok is False

    ok, _ = awsPreflight.runPreflight(
        cfg, clients=_mockClients(ec2=_FakeEc2(offered=['c8a.2xlarge', 'r8a.2xlarge'])), skipGoogleAuth=True)
    assert ok is False

    ok, _ = awsPreflight.runPreflight(
        cfg, clients=_mockClients(**{'service-quotas': _FakeQuotas({'L-F7858A77': 192.0, 'L-34B43A08': 32.0, 'L-1216C47A': 64.0})}),
        skipGoogleAuth=True)
    assert ok is False

    okMissing, _ = awsPreflight.runPreflight(cfg, clients=_mockClients(s3=_FakeS3(hasSif=False)), skipGoogleAuth=True)
    assert okMissing is False
    okAllowed, _ = awsPreflight.runPreflight(
        cfg, clients=_mockClients(s3=_FakeS3(hasSif=False)), allowMissingSif=True, skipGoogleAuth=True)
    assert okAllowed is True

    ok, _ = awsPreflight.runPreflight(
        cfg, clients=_mockClients(secretsmanager=_FakeSecrets({'serviceAccountJson': {}})), skipGoogleAuth=True)
    assert ok is False

    ok, _ = awsPreflight.runPreflight(
        cfg, clients=_mockClients(sns=_FakeSns(arns=['PendingConfirmation'])), skipGoogleAuth=True)
    assert ok is False

    ok, _ = awsPreflight.runPreflight(
        cfg, clients=_mockClients(budgets=_FakeBudgets(names=[])), skipGoogleAuth=True)
    assert ok is False


def test_cluster_up_dry_run_confirm_guard_and_create(tmp_path):
    cfg = _sampleCfg()
    calls = []

    def _runner(cmd, **kwargs):
        calls.append(cmd)
        if 'describe-cluster' in cmd:
            return subprocess.CompletedProcess(cmd, 0, stdout=json.dumps({
                'clusterStatus': 'CREATE_COMPLETE',
                'headNode': {'publicIpAddress': '198.51.100.10'},
            }))
        return subprocess.CompletedProcess(cmd, 0, stdout='ok')

    dry = awsClusterUp.clusterUp(cfg, dryRun=True, runner=_runner)
    assert dry['status'] == 'dryRun' and calls == []

    with pytest.raises(SystemExit, match='--confirm'):
        awsClusterUp.clusterUp(cfg, dryRun=False, confirm=False, runner=_runner)

    # Create a tiny dummy repo to bundle cleanly
    repo = tmp_path / 'repo'
    (repo / 'awsUtilities').mkdir(parents=True)
    (repo / 'awsUtilities' / 'bootstrapNode.sh').write_text('#!/bin/bash\n')
    (repo / 'internalSetup.py').write_text('#dummy\n')

    s3 = _FakeS3()
    res = awsClusterUp.clusterUp(cfg, repoDir=str(repo), confirm=True, skipPreflight=True,
                                 clients={'s3': s3}, runner=_runner)
    assert res['status'] == 'CREATE_COMPLETE'
    assert res['headIp'] == '198.51.100.10'
    assert [k for _, _, k in s3.uploaded] == ['infra/bootstrapNode.sh', 'infra/caseSetup.tar.gz']
    assert any(cmd[:2] == ['pcluster', 'create-cluster'] for cmd in calls)

    # Verify packageRepoBundle excludes .git and linux64Gcc*
    (repo / '.git').mkdir()
    (repo / '.git' / 'config').write_text('x')
    (repo / 'foamLibs' / 'lib1' / 'Make' / 'linux64GccDPInt32Opt').mkdir(parents=True)
    (repo / 'foamLibs' / 'lib1' / 'Make' / 'linux64GccDPInt32Opt' / 'x.dep').write_text('x')
    tarOut = tmp_path / 'out.tar.gz'
    awsClusterUp.packageRepoBundle(str(repo), str(tarOut))
    with tarfile.open(str(tarOut), 'r:gz') as tf:
        names = tf.getnames()
    assert 'internalSetup.py' in names
    assert not any('.git' in n for n in names)
    assert not any('linux64Gcc' in n for n in names)


def test_cluster_down_guards_and_delete():
    cfg = _sampleCfg()

    def _runnerFactory(squeueOut='', unsyncedOut='', exists=True):
        calls = []

        def _run(cmd, **kwargs):
            calls.append(cmd)
            if cmd[:2] == ['pcluster', 'describe-cluster']:
                if not exists:
                    return subprocess.CompletedProcess(cmd, 1, stdout='Cluster does not exist')
                return subprocess.CompletedProcess(cmd, 0, stdout=json.dumps({
                    'clusterStatus': 'CREATE_COMPLETE',
                    'headNode': {'publicIpAddress': '198.51.100.10'},
                }))
            if cmd[0] == 'ssh':
                out = '===SQUEUE===\n%s\n===UNSYNCED===\n%s\n' % (squeueOut, unsyncedOut)
                return subprocess.CompletedProcess(cmd, 0, stdout=out)
            if cmd[:2] == ['pcluster', 'delete-cluster']:
                return subprocess.CompletedProcess(cmd, 0, stdout='deleted')
            return subprocess.CompletedProcess(cmd, 0, stdout='')

        return _run, calls

    runAbsent, _ = _runnerFactory(exists=False)
    assert awsClusterDown.clusterDown(cfg, runner=runAbsent)['status'] == 'absent'

    runBusy, _ = _runnerFactory(squeueOut='123 R case01')
    with pytest.raises(SystemExit, match='active Slurm job'):
        awsClusterDown.clusterDown(cfg, confirm=True, runner=runBusy)

    runUnsynced, _ = _runnerFactory(unsyncedOut='/fsx/JOB1/CASES/c1')
    with pytest.raises(SystemExit, match='.s3Synced'):
        awsClusterDown.clusterDown(cfg, confirm=True, runner=runUnsynced)

    runForce, callsForce = _runnerFactory(squeueOut='123 R case01')
    assert awsClusterDown.clusterDown(cfg, force=True, confirm=True, runner=runForce)['status'] == 'deleted'
    assert any(c[:2] == ['pcluster', 'delete-cluster'] for c in callsForce)

    runOk, callsDry = _runnerFactory()
    assert awsClusterDown.clusterDown(cfg, dryRun=True, runner=runOk)['status'] == 'dryRun'
    assert not any(c[:2] == ['pcluster', 'delete-cluster'] for c in callsDry)

    with pytest.raises(SystemExit, match='--confirm'):
        awsClusterDown.clusterDown(cfg, confirm=False, runner=runOk)


def test_aws_secrets_unpack_permissions_and_cleanup(tmp_path):
    sm = _FakeSecrets()
    target = str(tmp_path / 'ram_secrets')
    out = awsSecrets.unpackSecrets('example/google-bundle', 'us-east-2', outDir=target, client=sm)
    assert out == target
    assert stat.S_IMODE(os.stat(out).st_mode) == 0o700
    for fn in ('internal_cfd_credentials.json', 'credentials.json', 'gsheet.ini', 'drive.ini'):
        p = os.path.join(out, fn)
        assert os.path.isfile(p)
        assert stat.S_IMODE(os.stat(p).st_mode) == 0o600
    awsSecrets.cleanupSecrets(out, allowAnyDir=True)
    assert not os.path.exists(out)


def test_aws_submit_dry_run_cost_guard_and_submit(tmp_path):
    cfg = _sampleCfg()
    job = tmp_path / 'JOB99'
    msh = job / '02_reference' / 'MSH'
    case = job / 'CASES' / 'case01'
    msh.mkdir(parents=True)
    case.mkdir(parents=True)
    (msh / 'WALL-ch.stl').write_text('solid\nendsolid\n')
    (job / '02_reference' / 'engineMotion.csv').write_text('theta,d\n0,0\n')
    (case / 'internalSetup').write_text(
        '[GLOBAL_CONTROL]\nFREQ = 4.167\nN_CYCLES = 1\nMAX_CO = 10\nMAX_DT = 1e-2\n'
        '[GLOBAL_COMPUTE_SETUP]\nRUN_TIME = 0-4:00\nPOST_TIME = 0-02:00\n'
    )
    # Symlink in 02_reference/MSH must be followed when collecting stage files
    realTable = tmp_path / 'external_motion.csv'
    realTable.write_text('theta,d\n0,0\n')
    os.symlink(str(realTable), str(case / 'motion.csv'))
    # Local runtime markers, Slurm outputs, and OpenFOAM logs must not be staged to AWS
    for stale in ('.meshDone', '.meshBuilt', '.steadyInitDone', '.remeshState',
                  '.cpuInfo', '.s3Synced', '.awsRunEnv', '00_case01_mesh_1.out', 'log.cartesianMesh'):
        (case / stale).write_text('stale\n')

    # 1. dryRun makes zero AWS or SSH calls
    calls = []

    def _failRunner(cmd, **kwargs):
        calls.append(cmd)
        raise AssertionError('dryRun should not invoke %s' % (cmd,))

    dry = awsSubmit.submitCase(cfg, caseDir=str(case), dryRun=True, maxCost=50.0, runner=_failRunner)
    assert dry['status'] == 'dryRun'
    assert dry['estCostUsd'] > 50.0
    assert calls == []

    # 2. Case over --maxCost is blocked without --confirm
    with pytest.raises(SystemExit, match='--maxCost'):
        awsSubmit.submitCase(cfg, caseDir=str(case), maxCost=50.0, confirm=False, runner=_failRunner)

    # 3. Benchmarked cost formula check (default PHASE7_BENCHMARK + explicit override + unbenchmarked fallback)
    defEst = awsSubmit.estimateCost(awsSubmit.readCaseRunConfig(str(case)))
    assert defEst['benchmarked'] is True
    assert defEst['estCostUsd'] > 50.0
    rawEst = awsSubmit.estimateCost(awsSubmit.readCaseRunConfig(str(case)), benchmark={})
    assert rawEst['benchmarked'] is False
    bench = {'meanDt': 1e-4, 'secondsPerStep': 3.0, 'meshSec': 600, 'predeformSec': 120,
             'remeshSec': 180, 'exportSec': 120, 'campaignFsxHeadHours': 3.0}
    est = awsSubmit.estimateCost(awsSubmit.readCaseRunConfig(str(case)), benchmark=bench)
    assert est['benchmarked'] is True
    assert est['stepsPerCycle'] == pytest.approx((1.0 / 4.167) / 1e-4)

    # 4. Live submit with --confirm (mocked pcluster, S3, SSH)
    s3 = _FakeS3()
    sshCalls = []

    def _runner(cmd, **kwargs):
        if cmd[:2] == ['pcluster', 'describe-cluster']:
            return subprocess.CompletedProcess(cmd, 0, stdout=json.dumps({
                'clusterStatus': 'UPDATE_COMPLETE',
                'computeFleetStatus': 'RUNNING',
                'headNode': {'publicIpAddress': '198.51.100.10'},
            }))
        if cmd[0] == 'ssh':
            sshCalls.append(cmd[-1])
            return subprocess.CompletedProcess(cmd, 0, stdout='runScript 101\npostScript 102\n')
        return subprocess.CompletedProcess(cmd, 0, stdout='')

    res = awsSubmit.submitCase(cfg, caseDir=str(case), maxCost=100.0, confirm=True,
                               clients={'s3': s3}, runner=_runner)
    assert res['status'] == 'submitted'
    uploadedKeys = [k for _, _, k in s3.uploaded]
    assert 'runs/JOB99/CASES/case01/internalSetup' in uploadedKeys
    assert 'runs/JOB99/CASES/case01/motion.csv' in uploadedKeys
    assert 'runs/JOB99/02_reference/MSH/WALL-ch.stl' in uploadedKeys
    assert 'runs/JOB99/02_reference/engineMotion.csv' in uploadedKeys
    for stale in ('.meshDone', '.meshBuilt', '.steadyInitDone', '.remeshState',
                  '.cpuInfo', '.s3Synced', '.awsRunEnv', '00_case01_mesh_1.out', 'log.cartesianMesh'):
        assert ('runs/JOB99/CASES/case01/' + stale) not in uploadedKeys
    assert any('--exclude .meshDone' in c and '--exclude .meshBuilt' in c for c in sshCalls)
    assert any('submit.lock' in c for c in sshCalls)
    assert any('/02_reference /fsx/JOB99/02_reference' in c for c in sshCalls)
    assert any('internalSetup.py -s internal-aws' in c and './submitScript' in c for c in sshCalls)
    assert sshCalls[-1].startswith('rm -f /run/caseSetup/submit.lock')

    st = awsSubmit.submitCase(cfg, caseDir=str(case), statusOnly=True, runner=_runner)
    assert st['status'] == 'ok'
    assert any('meshUtilities/runStatus.py' in c for c in sshCalls)


def test_private_nat_gateway_lifecycle():
    class _Waiter:
        def __init__(self):
            self.waits = []

        def wait(self, **kwargs):
            self.waits.append(kwargs)

    class _FakeNatEc2:
        def __init__(self):
            self.nats = []
            self.routes = []
            self.released = []
            self.waiter = _Waiter()

        def describe_nat_gateways(self, Filters):
            return {'NatGateways': list(self.nats)}

        def allocate_address(self, Domain, TagSpecifications):
            return {'AllocationId': 'eipalloc-12345'}

        def create_nat_gateway(self, SubnetId, AllocationId, TagSpecifications):
            nat = {
                'NatGatewayId': 'nat-12345',
                'State': 'available',
                'Tags': TagSpecifications[0]['Tags'],
                'NatGatewayAddresses': [{'AllocationId': AllocationId}],
            }
            self.nats.append(nat)
            return {'NatGateway': nat}

        def describe_route_tables(self, Filters):
            return {'RouteTables': [{'RouteTableId': 'rtb-12345'}]}

        def replace_route(self, **kwargs):
            raise RuntimeError('no existing route')

        def create_route(self, **kwargs):
            self.routes.append(kwargs)

        def delete_route(self, **kwargs):
            self.routes = [r for r in self.routes if r['DestinationCidrBlock'] != kwargs['DestinationCidrBlock']]

        def delete_nat_gateway(self, NatGatewayId):
            self.nats = [n for n in self.nats if n['NatGatewayId'] != NatGatewayId]

        def release_address(self, AllocationId):
            self.released.append(AllocationId)

        def get_waiter(self, name):
            return self.waiter

    ec2 = _FakeNatEc2()
    cfg = _sampleCfg(computeSubnetId='subnet-11111111111111111')
    natId = awsConfig.ensurePrivateNatGateway(cfg, clients={'ec2': ec2})
    assert natId == 'nat-12345'
    assert ec2.routes[0]['NatGatewayId'] == 'nat-12345'

    deleted = awsConfig.cleanupPrivateNatGateway(cfg, clients={'ec2': ec2})
    assert deleted == ['nat-12345']
    assert ec2.nats == []
    assert ec2.routes == []
    assert ec2.released == ['eipalloc-12345']


def test_aws_submit_show_queue():
    cfg = _sampleCfg()
    sshCalls = []

    def _runOk(cmd, **kwargs):
        if cmd[:2] == ['pcluster', 'describe-cluster']:
            return subprocess.CompletedProcess(cmd, 0, stdout=json.dumps({
                'clusterStatus': 'CREATE_COMPLETE',
                'headNode': {'publicIpAddress': '198.51.100.10'},
            }))
        if cmd[0] == 'ssh':
            sshCalls.append(cmd[-1])
            return subprocess.CompletedProcess(cmd, 0, stdout='JOBID PARTITION\n10 solve-384 R\n')
        return subprocess.CompletedProcess(cmd, 0, stdout='')

    res = awsSubmit.showQueue(cfg, runner=_runOk)
    assert res['status'] == 'ok'
    assert len(sshCalls) == 1
    assert 'squeue' in sshCalls[0] and 'sinfo -N -l' in sshCalls[0]

    def _runAbsent(cmd, **kwargs):
        return subprocess.CompletedProcess(cmd, 1, stdout='Cluster does not exist')

    with pytest.raises(SystemExit, match='does not exist'):
        awsSubmit.showQueue(cfg, runner=_runAbsent)


def test_aws_submit_cancel_jobs():
    cfg = _sampleCfg()
    calls = []

    def _runOk(cmd, **kwargs):
        calls.append(cmd)
        if cmd[:2] == ['pcluster', 'describe-cluster']:
            return subprocess.CompletedProcess(cmd, 0, stdout=json.dumps({
                'clusterStatus': 'CREATE_COMPLETE',
                'headNode': {'publicIpAddress': '198.51.100.10'},
            }))
        if cmd[0] == 'ssh':
            return subprocess.CompletedProcess(cmd, 0, stdout='JOBID PARTITION\n')
        return subprocess.CompletedProcess(cmd, 0, stdout='')

    # Specific job IDs (including comma-separated)
    resIds = awsSubmit.cancelJobs(cfg, jobIds=['12', '13,14'], runner=_runOk)
    assert resIds['status'] == 'ok'
    assert resIds['cancelled'] == ['12', '13', '14']
    sshCmdIds = [c[-1] for c in calls if c[0] == 'ssh'][-1]
    assert 'scancel 12 13 14' in sshCmdIds
    assert 'squeue' in sshCmdIds and 'sinfo -N -l' in sshCmdIds

    # Empty / "all" cancels all jobs for sshUser without touching compute fleet
    resAll = awsSubmit.cancelJobs(cfg, jobIds=[], runner=_runOk)
    assert resAll['cancelled'] == ['all']
    sshCmdAll = [c[-1] for c in calls if c[0] == 'ssh'][-1]
    assert 'scancel -u ubuntu' in sshCmdAll
    assert not any(c[:2] == ['pcluster', 'update-compute-fleet'] for c in calls)

    # CLI argument parsing: omitted -> None, bare --cancel -> [], --cancel 2 3 -> ['2', '3']
    assert awsSubmit.parseArgs([]).cancel is None
    assert awsSubmit.parseArgs(['--cancel']).cancel == []
    assert awsSubmit.parseArgs(['--cancel', '2', '3']).cancel == ['2', '3']

    # Invalid job IDs rejected before SSH
    with pytest.raises(SystemExit, match='Invalid Slurm job ID'):
        awsSubmit.cancelJobs(cfg, jobIds=['bad;id'], runner=_runOk)


def test_aws_kill_all_cancels_terminates_and_optional_delete():
    cfg = _sampleCfg()

    class _FakeKillEc2:
        def __init__(self):
            self.terminated = []

        def describe_instances(self, Filters):
            if self.terminated:
                return {'Reservations': [{'Instances': [
                    {'InstanceId': 'i-head', 'Tags': [{'Key': 'parallelcluster:node-type', 'Value': 'HeadNode'}]},
                ]}]}
            return {'Reservations': [{'Instances': [
                {'InstanceId': 'i-head', 'Tags': [{'Key': 'parallelcluster:node-type', 'Value': 'HeadNode'}]},
                {'InstanceId': 'i-comp1', 'Tags': [{'Key': 'parallelcluster:node-type', 'Value': 'Compute'}]},
                {'InstanceId': 'i-comp2', 'Tags': [{'Key': 'parallelcluster:node-type', 'Value': 'Compute'}]},
            ]}]}

        def terminate_instances(self, InstanceIds):
            self.terminated.extend(InstanceIds)

    calls = []

    def _runner(cmd, **kwargs):
        calls.append(cmd)
        if cmd[:2] == ['pcluster', 'describe-cluster']:
            return subprocess.CompletedProcess(cmd, 0, stdout=json.dumps({
                'headNode': {'publicIpAddress': '198.51.100.10'},
            }))
        return subprocess.CompletedProcess(cmd, 0, stdout='ok')

    with pytest.raises(SystemExit, match='--confirm'):
        awsKillAll.killAll(cfg, confirm=False, runner=_runner)

    ec2 = _FakeKillEc2()
    res = awsKillAll.killAll(cfg, confirm=True, deleteCluster=False, clients={'ec2': ec2}, runner=_runner)
    assert res['terminatedCompute'] == ['i-comp1', 'i-comp2']
    assert res['deletedCluster'] is False
    assert any(c[:2] == ['pcluster', 'update-compute-fleet'] for c in calls)
    assert not any(c[:2] == ['pcluster', 'delete-cluster'] for c in calls)

    resDel = awsKillAll.killAll(cfg, confirm=True, deleteCluster=True, clients={'ec2': _FakeKillEc2()}, runner=_runner)
    assert resDel['deletedCluster'] is True
    assert any(c[:2] == ['pcluster', 'delete-cluster'] for c in calls)


def test_aws_watchdog_failure_dedup_and_idle_guard(tmp_path):
    watchdog = os.path.join(AWS_UTILS, 'awsWatchdog.sh')
    assert subprocess.run(['bash', '-n', watchdog]).returncode == 0

    binDir = tmp_path / 'bin'
    binDir.mkdir()
    workDir = tmp_path / 'case_work'
    workDir.mkdir()
    (workDir / 'log.rhoPimpleFoam').write_text('line1\nFOAM FATAL ERROR\n')

    snsLog = tmp_path / 'sns.log'
    (binDir / 'aws').write_text('#!/bin/bash\necho "$*" >> "%s"\n' % (snsLog,))
    (binDir / 'sacct').write_text('#!/bin/bash\necho "501|case01|FAILED|%s"\n' % (workDir,))
    (binDir / 'squeue').write_text('#!/bin/bash\nexit 0\n')
    for n in ('aws', 'sacct', 'squeue'):
        (binDir / n).chmod(0o755)

    stateDir = tmp_path / 'state'
    lockFile = tmp_path / 'submit.lock'
    uptimeFile = tmp_path / 'uptime'

    env = os.environ.copy()
    env['PATH'] = str(binDir) + os.pathsep + env.get('PATH', '')
    env['AWS_SNS_TOPIC'] = 'arn:aws:sns:us-east-2:000000000000:example-alerts'
    env['WATCHDOG_STATE_DIR'] = str(stateDir)
    env['WATCHDOG_SUBMIT_LOCK'] = str(lockFile)
    env['WATCHDOG_PROC_UPTIME'] = str(uptimeFile)

    # 1. Uptime < 30m: failed job alerts ONCE, idle alert suppressed
    uptimeFile.write_text('600.00 100.00\n')
    env['WATCHDOG_NOW_EPOCH'] = '10000'
    assert subprocess.run(['bash', watchdog], env=env).returncode == 0
    assert snsLog.read_text().count('sns publish ') == 1
    assert '501' in snsLog.read_text()

    # Re-run: job 501 must NOT re-alert
    assert subprocess.run(['bash', watchdog], env=env).returncode == 0
    assert snsLog.read_text().count('sns publish ') == 1

    # 2. Uptime > 30m, but active submit.lock suppresses idle alert
    uptimeFile.write_text('2500.00 100.00\n')
    lockFile.write_text('9500\n')
    assert subprocess.run(['bash', watchdog], env=env).returncode == 0
    assert snsLog.read_text().count('sns publish ') == 1

    # 3. Lock expired/removed: first pass records idle_since, 21m later sends idle alert, 10m later suppressed
    lockFile.unlink()
    env['WATCHDOG_NOW_EPOCH'] = '10000'
    assert subprocess.run(['bash', watchdog], env=env).returncode == 0
    assert snsLog.read_text().count('sns publish ') == 1

    env['WATCHDOG_NOW_EPOCH'] = '11260'
    assert subprocess.run(['bash', watchdog], env=env).returncode == 0
    txt = snsLog.read_text()
    assert txt.count('sns publish ') == 2
    assert 'Campaign Idle -- Ready for awsClusterDown.py' in txt

    env['WATCHDOG_NOW_EPOCH'] = '12000'
    assert subprocess.run(['bash', watchdog], env=env).returncode == 0
    assert snsLog.read_text().count('sns publish ') == 2


def test_aws_watchdog_scontrol_fallback_and_dependency_filter(tmp_path):
    watchdog = os.path.join(AWS_UTILS, 'awsWatchdog.sh')
    binDir = tmp_path / 'bin'
    binDir.mkdir()
    workDir = tmp_path / 'case_work'
    workDir.mkdir()
    (workDir / 'log.rhoPimpleFoam').write_text('FOAM FATAL ERROR\n')

    snsLog = tmp_path / 'sns.log'
    (binDir / 'aws').write_text('#!/bin/bash\necho "$*" >> "%s"\n' % (snsLog,))
    # sacct returns empty (e.g. no slurmdbd); watchdog must fall back to scontrol
    (binDir / 'sacct').write_text('#!/bin/bash\nexit 0\n')
    (binDir / 'scontrol').write_text(
        '#!/bin/bash\n'
        'echo "JobId=601 JobName=case_run JobState=FAILED Reason=NonZeroExitCode WorkDir=%s"\n'
        'echo "JobId=602 JobName=case_post JobState=CANCELLED Reason=DependencyNeverSatisfied WorkDir=%s"\n'
        % (workDir, workDir)
    )
    (binDir / 'squeue').write_text('#!/bin/bash\nexit 0\n')
    for n in ('aws', 'sacct', 'scontrol', 'squeue'):
        (binDir / n).chmod(0o755)

    uptimeFile = tmp_path / 'uptime'
    uptimeFile.write_text('600.00 100.00\n')
    env = os.environ.copy()
    env['PATH'] = str(binDir) + os.pathsep + env.get('PATH', '')
    env['AWS_SNS_TOPIC'] = 'arn:aws:sns:us-east-2:000000000000:example-alerts'
    env['WATCHDOG_STATE_DIR'] = str(tmp_path / 'state')
    env['WATCHDOG_SUBMIT_LOCK'] = str(tmp_path / 'submit.lock')
    env['WATCHDOG_PROC_UPTIME'] = str(uptimeFile)
    env['WATCHDOG_NOW_EPOCH'] = '10000'

    assert subprocess.run(['bash', watchdog], env=env).returncode == 0
    txt = snsLog.read_text()
    assert txt.count('sns publish ') == 1
    assert '601' in txt
    assert '602' not in txt


def test_divergence_monitor_triggers_and_kills_hung_solver(tmp_path):
    monitor = os.path.join(AWS_UTILS, 'divergenceMonitor.sh')
    assert subprocess.run(['bash', '-n', monitor]).returncode == 0

    binDir = tmp_path / 'bin'
    binDir.mkdir()
    snsLog = tmp_path / 'sns.log'
    (binDir / 'aws').write_text('#!/bin/bash\necho "$*" >> "%s"\n' % (snsLog,))
    (binDir / 'aws').chmod(0o755)

    # Control case: words like 'info' and 'interface' must NOT trigger NaN/Inf
    ctrl = tmp_path / 'controlDict'
    ctrl.write_text('stopAt          endTime;\n')
    logBenign = tmp_path / 'log.benign'
    logBenign.write_text('Time = 0.001\ninfo: interface initialized\nCourant Number mean: 0.1 max: 1.0\n')
    hung = subprocess.Popen(['sleep', '30'])
    try:
        env = os.environ.copy()
        env['PATH'] = str(binDir) + os.pathsep + env.get('PATH', '')
        env['AWS_SNS_TOPIC'] = 'arn:aws:sns:us-east-2:000000000000:example-alerts'
        monProc = subprocess.Popen([
            'bash', monitor, '--log', str(logBenign), '--solverPid', str(hung.pid),
            '--maxCo', '10', '--pollSec', '0.2', '--killGraceSec', '1', '--controlDict', str(ctrl),
        ], env=env)
        time.sleep(0.6)
        assert 'endTime' in ctrl.read_text()
        # Now append 20 consecutive steps with Co > 5 * 10 = 50 -> triggers writeNow + SIGTERM
        with open(logBenign, 'a') as f:
            for k in range(20):
                f.write('Time = %.4f\nCourant Number mean: 10 max: 55.0\n' % (0.002 + k * 0.001,))
        monProc.wait(timeout=10)
        hung.wait(timeout=5)
        assert 'writeNow' in ctrl.read_text()
        assert 'Divergence Alert' in snsLog.read_text()
        assert hung.returncode == -signal.SIGTERM
    finally:
        if hung.poll() is None:
            hung.kill()
            hung.wait()

    # Also verify deltaT < 1e-8 after step 30 triggers
    ctrl2 = tmp_path / 'controlDict2'
    ctrl2.write_text('stopAt          endTime;\n')
    logDt = tmp_path / 'log.dt'
    with open(logDt, 'w') as f:
        for k in range(32):
            f.write('Time = %.4f\ndeltaT = %s\n' % (0.001 * (k + 1), '1e-6' if k < 31 else '5e-9'))
    hung2 = subprocess.Popen(['sleep', '30'])
    try:
        monProc2 = subprocess.Popen([
            'bash', monitor, '--log', str(logDt), '--solverPid', str(hung2.pid),
            '--maxCo', '10', '--pollSec', '0.2', '--killGraceSec', '1', '--controlDict', str(ctrl2),
        ], env=env)
        monProc2.wait(timeout=10)
        hung2.wait(timeout=5)
        assert 'writeNow' in ctrl2.read_text()
    finally:
        if hung2.poll() is None:
            hung2.kill()
            hung2.wait()

