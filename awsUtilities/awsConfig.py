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

#reads ~/.config/caseSetup/aws.ini, provides lazy boto3 client helper, and renders pcluster.yaml in memory
import configparser
import os
import re
import sys

DEFAULT_CONFIG_PATH = os.path.expanduser(os.path.join('~', '.config', 'caseSetup', 'aws.ini'))
REQUIRED_KEYS = ('region', 'az', 'subnetId', 'cluster', 'bucket', 'snsTopic', 'googleSecret')
DEFAULTS = {
    'pclusterVersion': '3.12.0',
    'imageOs': 'ubuntu2204',
    'headInstance': 'c8a.2xlarge',
    'solveInstance': 'hpc8a.96xlarge',
    'postInstance': 'r8a.2xlarge',
    'solveMaxCount': '2',
    'postMaxCount': '1',
    'fsxCapacityGiB': '1200',
    'sifKey': 'infra/openfoam2412.sif',
    'bundleKey': 'infra/caseSetup.tar.gz',
    'sshKey': '',
    'sshKeyFile': '',
    'sshUser': 'ubuntu',
    'solveEfa': 'auto',
    'computeSubnetId': '',
    'nodePolicyArn': '',
    'budgetName': '',
}
INT_KEYS = ('solveMaxCount', 'postMaxCount', 'fsxCapacityGiB')


def _isPlaceholder(val):
    return not val or (val.startswith('<') and val.endswith('>'))


def loadConfig(configPath=None, requireSshKey=False):
    #load [aws] section from aws.ini, validate required keys and integer counts
    path = os.path.expanduser(os.path.expandvars(
        configPath or os.getenv('CASESETUP_AWS_CONFIG') or DEFAULT_CONFIG_PATH))
    if not os.path.isfile(path):
        sys.exit('ERROR! AWS config not found at %s (create [aws] with region, az, subnetId, cluster, '
                 'bucket, snsTopic, googleSecret)' % (path,))
    parser = configparser.ConfigParser()
    parser.optionxform = str
    parser.read(path)
    if not parser.has_section('aws'):
        sys.exit('ERROR! Missing [aws] section in %s' % (path,))

    raw = dict(parser.items('aws'))
    lowerMap = {k.lower(): v for k, v in raw.items()}
    cfg = {'configPath': path}
    for key in list(REQUIRED_KEYS) + list(DEFAULTS.keys()):
        if key in raw:
            val = raw[key].strip()
        elif key.lower() in lowerMap:
            val = lowerMap[key.lower()].strip()
        else:
            val = DEFAULTS.get(key, '')
        cfg[key] = val

    bucket = cfg['bucket']
    if bucket.startswith('s3://'):
        bucket = bucket[len('s3://'):]
    cfg['bucket'] = bucket.strip('/')

    missing = [k for k in REQUIRED_KEYS if _isPlaceholder(cfg.get(k, ''))]
    if missing:
        sys.exit('ERROR! Missing or placeholder AWS config key(s) in %s: %s' % (path, ', '.join(missing)))
    if requireSshKey and _isPlaceholder(cfg.get('sshKey', '')):
        sys.exit('ERROR! Missing sshKey in %s (EC2 key pair name required for ParallelCluster)' % (path,))
    if cfg.get('sshKey', '').endswith('.pem'):
        cfg['sshKey'] = cfg['sshKey'][:-4]

    for key in INT_KEYS:
        try:
            ival = int(cfg[key])
        except (ValueError, TypeError):
            sys.exit('ERROR! AWS config %s must be a positive integer (got %r)' % (key, cfg[key]))
        if ival < 1:
            sys.exit('ERROR! AWS config %s must be >= 1 (got %d)' % (key, ival))
        cfg[key] = ival
    return cfg


def makeClient(service, region=None):
    #lazy import boto3 so unit tests and non-AWS workflows never require it
    try:
        import boto3
    except ImportError:
        sys.exit('ERROR! boto3 missing: pip install boto3')
    if region:
        return boto3.client(service, region_name=region)
    return boto3.client(service)


def isEfaEnabled(cfg):
    #auto enables EFA/placement group on hpc* instances and disables on Standard test instances
    val = str(cfg.get('solveEfa', 'auto')).strip().lower()
    if val in ('true', 'yes', '1'):
        return True
    if val in ('false', 'no', '0'):
        return False
    return str(cfg.get('solveInstance', '')).strip().lower().startswith('hpc')


def resolveSshKeyFile(cfg):
    #resolve sshKeyFile or ~/.ssh/<sshKey>.pem / ~/.ssh/<sshKey>
    explicit = str(cfg.get('sshKeyFile', '')).strip()
    if explicit:
        return os.path.expanduser(os.path.expandvars(explicit))
    keyName = str(cfg.get('sshKey', '')).strip()
    if not keyName:
        return ''
    sshDir = os.path.expanduser('~/.ssh')
    for candidate in (os.path.join(sshDir, keyName + '.pem'), os.path.join(sshDir, keyName)):
        if os.path.isfile(candidate):
            return candidate
    return ''


def sshBaseCmd(cfg, headIp, timeout=15):
    #build non-interactive ssh command prefix using resolved key file if present
    cmd = ['ssh', '-o', 'BatchMode=yes', '-o', 'ConnectTimeout=%d' % (int(timeout),),
           '-o', 'StrictHostKeyChecking=accept-new']
    keyFile = resolveSshKeyFile(cfg)
    if keyFile:
        cmd += ['-i', keyFile]
    cmd.append('%s@%s' % (cfg.get('sshUser', 'ubuntu'), headIp))
    return cmd


def renderPclusterYaml(cfg, templatePath=None):
    #substitute placeholders in pcluster.yaml.example in memory (no secrets written to disk)
    tplPath = templatePath or os.path.join(os.path.dirname(os.path.realpath(__file__)), 'pcluster.yaml.example')
    with open(tplPath, 'r') as f:
        text = f.read()

    nodePolicy = cfg.get('nodePolicyArn', '').strip()
    computeSubnet = str(cfg.get('computeSubnetId', '')).strip() or str(cfg['subnetId'])
    efaOn = isEfaEnabled(cfg)
    efaBlock = '          Efa:\n            Enabled: true\n            GdrSupport: false' if efaOn else ''
    placeBlock = '        PlacementGroup:\n          Enabled: true' if efaOn else ''
    replacements = {
        '<PCLUSTER_VERSION>': str(cfg['pclusterVersion']),
        '<IMAGE_OS>': str(cfg.get('imageOs', DEFAULTS['imageOs'])),
        '<REGION>': str(cfg['region']),
        '<AZ>': str(cfg['az']),
        '<SUBNET_ID>': str(cfg['subnetId']),
        '<COMPUTE_SUBNET_ID>': computeSubnet,
        '<SSH_KEY>': str(cfg.get('sshKey', '')),
        '<HEAD_INSTANCE>': str(cfg['headInstance']),
        '<SOLVE_INSTANCE>': str(cfg['solveInstance']),
        '<SOLVE_MAX_COUNT>': str(cfg['solveMaxCount']),
        '<POST_INSTANCE>': str(cfg['postInstance']),
        '<POST_MAX_COUNT>': str(cfg['postMaxCount']),
        '<FSX_CAPACITY_GIB>': str(cfg['fsxCapacityGiB']),
        '<BUCKET>': str(cfg['bucket']),
        '<SNS_TOPIC>': str(cfg['snsTopic']),
        '<SIF_KEY>': str(cfg['sifKey']),
        '<BUNDLE_KEY>': str(cfg['bundleKey']),
    }
    for key, val in replacements.items():
        text = text.replace(key, val)

    lines = []
    for line in text.splitlines():
        if '<NODE_POLICY_BLOCK>' in line:
            if nodePolicy:
                indent = line[:len(line) - len(line.lstrip(' '))]
                lines.append('%sAdditionalIamPolicies:\n%s  - Policy: %s' % (indent, indent, nodePolicy))
            continue
        if '<SOLVE_EFA_BLOCK>' in line:
            if efaBlock:
                lines.append(efaBlock)
            continue
        if '<SOLVE_PLACEMENT_BLOCK>' in line:
            if placeBlock:
                lines.append(placeBlock)
            continue
        lines.append(line)
    rendered = '\n'.join(lines) + '\n'

    leftover = re.findall(r'<[A-Z0-9_]+>', rendered)
    if leftover:
        raise ValueError('Unreplaced placeholder(s) in rendered pcluster YAML: %s' % (', '.join(sorted(set(leftover))),))
    return rendered


def _findPrivateRouteTable(ec2, computeSubnet):
    resp = ec2.describe_route_tables(Filters=[{'Name': 'association.subnet-id', 'Values': [computeSubnet]}])
    rtbs = resp.get('RouteTables', [])
    return rtbs[0]['RouteTableId'] if rtbs else None


def _matchesManagedNat(nat, cfg):
    tags = {t['Key']: t['Value'] for t in nat.get('Tags', [])}
    return tags.get('Name') == ('casesetup-nat-%s' % (cfg['az'],)) or tags.get('casesetup:cluster') == cfg['cluster']


def ensurePrivateNatGateway(cfg, clients=None):
    #ensure an available NAT Gateway and 0.0.0.0/0 route exist when computeSubnetId != subnetId
    computeSubnet = str(cfg.get('computeSubnetId', '')).strip()
    if not computeSubnet or computeSubnet == str(cfg['subnetId']):
        return None
    ec2 = clients['ec2'] if (clients and 'ec2' in clients) else makeClient('ec2', region=cfg['region'])

    resp = ec2.describe_nat_gateways(Filters=[
        {'Name': 'subnet-id', 'Values': [cfg['subnetId']]},
        {'Name': 'state', 'Values': ['available', 'pending']},
    ])
    natId = None
    for nat in resp.get('NatGateways', []):
        if _matchesManagedNat(nat, cfg):
            natId = nat['NatGatewayId']
            if nat.get('State') == 'pending':
                ec2.get_waiter('nat_gateway_available').wait(NatGatewayIds=[natId])
            break

    if not natId:
        eipName = 'casesetup-nat-eip-%s' % (cfg['az'],)
        natName = 'casesetup-nat-%s' % (cfg['az'],)
        eip = ec2.allocate_address(
            Domain='vpc',
            TagSpecifications=[{'ResourceType': 'elastic-ip', 'Tags': [
                {'Key': 'Name', 'Value': eipName},
                {'Key': 'casesetup:cluster', 'Value': cfg['cluster']},
            ]}],
        )
        allocId = eip['AllocationId']
        print('\tCreating NAT Gateway in %s for private compute subnet %s...' % (cfg['subnetId'], computeSubnet))
        nat = ec2.create_nat_gateway(
            SubnetId=cfg['subnetId'],
            AllocationId=allocId,
            TagSpecifications=[{'ResourceType': 'natgateway', 'Tags': [
                {'Key': 'Name', 'Value': natName},
                {'Key': 'casesetup:cluster', 'Value': cfg['cluster']},
            ]}],
        )
        natId = nat['NatGateway']['NatGatewayId']
        ec2.get_waiter('nat_gateway_available').wait(NatGatewayIds=[natId])

    rtbId = _findPrivateRouteTable(ec2, computeSubnet)
    if rtbId:
        try:
            ec2.replace_route(RouteTableId=rtbId, DestinationCidrBlock='0.0.0.0/0', NatGatewayId=natId)
        except Exception:
            ec2.create_route(RouteTableId=rtbId, DestinationCidrBlock='0.0.0.0/0', NatGatewayId=natId)
    return natId


def cleanupPrivateNatGateway(cfg, clients=None):
    #delete managed NAT Gateway, 0.0.0.0/0 route, and release its Elastic IP ($0.00/hr)
    computeSubnet = str(cfg.get('computeSubnetId', '')).strip()
    if not computeSubnet or computeSubnet == str(cfg['subnetId']):
        return []
    ec2 = clients['ec2'] if (clients and 'ec2' in clients) else makeClient('ec2', region=cfg['region'])

    resp = ec2.describe_nat_gateways(Filters=[
        {'Name': 'subnet-id', 'Values': [cfg['subnetId']]},
        {'Name': 'state', 'Values': ['available', 'pending']},
    ])
    targets = [nat for nat in resp.get('NatGateways', []) if _matchesManagedNat(nat, cfg)]
    if not targets:
        return []

    rtbId = _findPrivateRouteTable(ec2, computeSubnet)
    if rtbId:
        try:
            ec2.delete_route(RouteTableId=rtbId, DestinationCidrBlock='0.0.0.0/0')
        except Exception:
            pass

    deleted = []
    for nat in targets:
        natId = nat['NatGatewayId']
        allocIds = [addr['AllocationId'] for addr in nat.get('NatGatewayAddresses', []) if addr.get('AllocationId')]
        print('\tDeleting NAT Gateway %s...' % (natId,))
        ec2.delete_nat_gateway(NatGatewayId=natId)
        ec2.get_waiter('nat_gateway_deleted').wait(NatGatewayIds=[natId])
        for allocId in allocIds:
            ec2.release_address(AllocationId=allocId)
        deleted.append(natId)
    return deleted
