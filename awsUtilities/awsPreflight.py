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

#read-only AWS + AZ + EC2 quota + S3 + Secrets Manager + Google dry-run + SNS + Budgets preflight
import argparse
import configparser
import json
import os
import random
import re
import shutil
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
import awsConfig

QUOTA_SPECS = [
    ('hpcOnDemand', 'L-F7858A77', 'Running On-Demand HPC', 'solveVcpus'),
    ('standardSpot', 'L-34B43A08', 'All Standard (A, C, D, H, I, M, R, T, Z) Spot', 16),
    ('standardOnDemand', 'L-1216C47A', 'Running On-Demand Standard', 16),
]


def _client(clients, service, region):
    if clients and service in clients:
        return clients[service]
    return awsConfig.makeClient(service, region=region)


def checkSts(cfg, clients=None):
    #verify AWS caller identity
    try:
        sts = _client(clients, 'sts', cfg['region'])
        ident = sts.get_caller_identity()
        accountId = ident.get('Account', '')
        arn = ident.get('Arn', '')
        if not accountId:
            return False, 'STS identity returned empty Account', ''
        return True, 'account %s (%s) in %s' % (accountId, arn, cfg['region']), accountId
    except Exception as exc:
        return False, 'STS error: %s' % (exc,), ''


def checkSingleAz(cfg, clients=None):
    #verify subnetId is in configured az and head, solve, and post instance types are offered in that az
    try:
        ec2 = _client(clients, 'ec2', cfg['region'])
        resp = ec2.describe_subnets(SubnetIds=[cfg['subnetId']])
        subnets = resp.get('Subnets', [])
        if not subnets:
            return False, 'subnet %s not found in %s' % (cfg['subnetId'], cfg['region'])
        subAz = subnets[0].get('AvailabilityZone', '')
        if subAz != cfg['az']:
            return False, 'subnet %s is in %s, expected %s' % (cfg['subnetId'], subAz, cfg['az'])

        needed = sorted({cfg['headInstance'], cfg['solveInstance'], cfg['postInstance']})
        off = ec2.describe_instance_type_offerings(
            LocationType='availability-zone',
            Filters=[
                {'Name': 'location', 'Values': [cfg['az']]},
                {'Name': 'instance-type', 'Values': needed},
            ],
        )
        offered = {item.get('InstanceType') for item in off.get('InstanceTypeOfferings', [])}
        missing = [t for t in needed if t not in offered]
        if missing:
            return False, 'instance type(s) not offered in %s: %s' % (cfg['az'], ', '.join(missing))
        return True, '%s in %s offers %s' % (cfg['subnetId'], cfg['az'], ', '.join(needed))
    except Exception as exc:
        return False, 'single-AZ check error: %s' % (exc,)


def _lookupQuota(sq, code, namePrefix):
    try:
        resp = sq.get_service_quota(ServiceCode='ec2', QuotaCode=code)
        q = resp.get('Quota', {})
        if 'Value' in q:
            return float(q['Value']), q.get('QuotaName', namePrefix)
    except Exception:
        pass
    token = None
    while True:
        kwargs = {'ServiceCode': 'ec2', 'MaxResults': 100}
        if token:
            kwargs['NextToken'] = token
        resp = sq.list_service_quotas(**kwargs)
        for q in resp.get('Quotas', []):
            qname = q.get('QuotaName', '')
            if q.get('QuotaCode') == code or namePrefix.lower() in qname.lower():
                return float(q.get('Value', 0.0)), qname
        token = resp.get('NextToken')
        if not token:
            break
    return None, namePrefix


def checkQuotas(cfg, clients=None):
    #verify EC2 vCPU quotas for HPC On-Demand, Standard Spot, and Standard On-Demand
    try:
        sq = _client(clients, 'service-quotas', cfg['region'])
        solveVcpus = int(cfg['solveMaxCount']) * 192
        details = []
        failures = []
        for _, code, prefix, req in QUOTA_SPECS:
            minVcpu = solveVcpus if req == 'solveVcpus' else int(req)
            val, qname = _lookupQuota(sq, code, prefix)
            if val is None:
                failures.append('%s quota not found' % (prefix,))
            elif val < minVcpu:
                failures.append('%s: %.0f < %d vCPUs' % (qname, val, minVcpu))
            else:
                details.append('%s=%.0f>=%d' % (code, val, minVcpu))
        if failures:
            return False, '; '.join(failures)
        return True, ', '.join(details)
    except Exception as exc:
        return False, 'quota check error: %s' % (exc,)


def checkS3(cfg, clients=None, allowMissingSif=False):
    #verify S3 put/get/delete on a test key and check presence of openfoam2412.sif
    try:
        s3 = _client(clients, 's3', cfg['region'])
        bucket = cfg['bucket']
        testKey = 'infra/.preflight-%d-%06d.tmp' % (os.getpid(), random.randint(0, 999999))
        payload = b'caseSetup-preflight'
        s3.put_object(Bucket=bucket, Key=testKey, Body=payload)
        got = s3.get_object(Bucket=bucket, Key=testKey)['Body'].read()
        s3.delete_object(Bucket=bucket, Key=testKey)
        if got != payload:
            return False, 'S3 round-trip mismatch on s3://%s/%s' % (bucket, testKey)

        sifKey = cfg['sifKey']
        try:
            s3.head_object(Bucket=bucket, Key=sifKey)
            return True, 's3://%s rw ok, %s present' % (bucket, sifKey)
        except Exception as exc:
            if allowMissingSif:
                return True, 's3://%s rw ok (%s not yet uploaded)' % (bucket, sifKey)
            return False, 's3://%s rw ok, but missing %s (%s)' % (bucket, sifKey, exc)
    except Exception as exc:
        return False, 'S3 check error: %s' % (exc,)


def _cleanSheetId(value):
    value = str(value).strip().strip('\'"').strip()
    match = re.search(r'/spreadsheets/d/([A-Za-z0-9_-]+)', value)
    return match.group(1) if match else value


def _cleanFolderId(value):
    value = str(value).strip().strip('\'"').strip()
    match = re.search(r'/folders/([A-Za-z0-9_-]+)', value)
    return match.group(1) if match else value


def _defaultGoogleVerifier(tmpDir):
    #lightweight read-only Sheets and Drive API auth dry run using unpacked RAM files
    try:
        from google.oauth2.service_account import Credentials
        from googleapiclient.discovery import build
    except ImportError as exc:
        raise RuntimeError('Google API packages missing: %s' % (exc,))

    credPath = os.path.join(tmpDir, 'internal_cfd_credentials.json')
    gsCfg = configparser.ConfigParser()
    gsCfg.read(os.path.join(tmpDir, 'gsheet.ini'))
    sheetId = _cleanSheetId(gsCfg.get('gsheet', 'sheetId', fallback='') or gsCfg.get('gsheet', 'sheetID', fallback=''))
    credsSheet = Credentials.from_service_account_file(
        credPath, scopes=['https://www.googleapis.com/auth/spreadsheets.readonly'])
    sheets = build('sheets', 'v4', credentials=credsSheet, cache_discovery=False)
    sheets.spreadsheets().get(spreadsheetId=sheetId, fields='spreadsheetId,properties.title').execute()

    drCfg = configparser.ConfigParser()
    drCfg.read(os.path.join(tmpDir, 'drive.ini'))
    folderId = _cleanFolderId(drCfg.get('drive', 'folderId', fallback='') or drCfg.get('drive', 'folderID', fallback=''))
    credsDrive = Credentials.from_service_account_file(
        credPath, scopes=['https://www.googleapis.com/auth/drive.metadata.readonly'])
    drive = build('drive', 'v3', credentials=credsDrive, cache_discovery=False)
    drive.files().get(fileId=folderId, fields='id,name', supportsAllDrives=True).execute()


def checkGoogleSecret(cfg, clients=None, googleVerifier=None, skipGoogleAuth=False):
    #fetch Secrets Manager bundle, validate keys, unpack to temp RAM dir, dry-run Google auth, clean up
    tmpDir = None
    try:
        sm = _client(clients, 'secretsmanager', cfg['region'])
        resp = sm.get_secret_value(SecretId=cfg['googleSecret'])
        raw = resp.get('SecretString', '')
        data = json.loads(raw)
        for reqKey in ('serviceAccountJson', 'gsheetIni', 'driveIni'):
            if reqKey not in data or not data[reqKey]:
                return False, 'secret %s missing key %s' % (cfg['googleSecret'], reqKey)
        sa = data['serviceAccountJson']
        if isinstance(sa, str):
            sa = json.loads(sa)
        if not isinstance(sa, dict) or not sa.get('client_email') or not sa.get('private_key'):
            return False, 'secret %s serviceAccountJson invalid' % (cfg['googleSecret'],)

        gsParser = configparser.ConfigParser()
        gsParser.read_string(data['gsheetIni'])
        if not gsParser.has_section('gsheet') or not (
            gsParser.get('gsheet', 'sheetId', fallback='') or gsParser.get('gsheet', 'sheetID', fallback='')
        ):
            return False, 'secret %s gsheetIni missing [gsheet] sheetId' % (cfg['googleSecret'],)

        drParser = configparser.ConfigParser()
        drParser.read_string(data['driveIni'])
        if not drParser.has_section('drive') or not (
            drParser.get('drive', 'folderId', fallback='') or drParser.get('drive', 'folderID', fallback='')
        ):
            return False, 'secret %s driveIni missing [drive] folderId' % (cfg['googleSecret'],)

        ramRoot = '/dev/shm' if os.path.isdir('/dev/shm') and os.access('/dev/shm', os.W_OK) else None
        tmpDir = tempfile.mkdtemp(prefix='caseSetup-preflight-', dir=ramRoot)
        os.chmod(tmpDir, 0o700)
        credPath = os.path.join(tmpDir, 'internal_cfd_credentials.json')
        with open(credPath, 'w') as f:
            json.dump(sa, f)
        os.chmod(credPath, 0o600)
        with open(os.path.join(tmpDir, 'gsheet.ini'), 'w') as f:
            f.write(data['gsheetIni'])
        with open(os.path.join(tmpDir, 'drive.ini'), 'w') as f:
            f.write(data['driveIni'])

        if not skipGoogleAuth:
            verifier = googleVerifier or _defaultGoogleVerifier
            verifier(tmpDir)
        return True, 'secret valid%s' % (' (auth skipped)' if skipGoogleAuth else ', Sheets + Drive auth ok')
    except Exception as exc:
        return False, 'Secrets/Google check error: %s' % (exc,)
    finally:
        if tmpDir and os.path.isdir(tmpDir):
            shutil.rmtree(tmpDir, ignore_errors=True)


def checkSns(cfg, clients=None):
    #verify SNS topic has at least one confirmed subscription
    try:
        sns = _client(clients, 'sns', cfg['region'])
        resp = sns.list_subscriptions_by_topic(TopicArn=cfg['snsTopic'])
        subs = resp.get('Subscriptions', [])
        confirmed = [
            s for s in subs
            if s.get('SubscriptionArn', '') not in ('', 'PendingConfirmation', 'Deleted')
        ]
        if not confirmed:
            return False, 'no confirmed SNS subscription on %s' % (cfg['snsTopic'],)
        return True, '%d confirmed subscription(s)' % (len(confirmed),)
    except Exception as exc:
        return False, 'SNS check error: %s' % (exc,)


def checkBudgets(cfg, clients=None, accountId=''):
    #verify at least one AWS Budget is configured (Budgets API lives in us-east-1)
    try:
        if not accountId:
            return False, 'cannot check AWS Budgets without STS accountId'
        budgets = _client(clients, 'budgets', 'us-east-1')
        resp = budgets.describe_budgets(AccountId=accountId)
        items = resp.get('Budgets', [])
        if not items:
            return False, 'no AWS Budgets found for account %s' % (accountId,)
        target = cfg.get('budgetName', '').strip()
        if target:
            names = [b.get('BudgetName', '') for b in items]
            if target not in names:
                return False, 'configured budgetName %r not found (have: %s)' % (target, ', '.join(names))
            return True, 'budget %s active' % (target,)
        return True, '%d AWS Budget(s) active' % (len(items),)
    except Exception as exc:
        return False, 'Budgets check error: %s' % (exc,)


def runPreflight(cfg, clients=None, googleVerifier=None, allowMissingSif=False, skipGoogleAuth=False):
    #run all read-only preflight checks and return (allOk, results)
    results = []
    okSts, msgSts, accountId = checkSts(cfg, clients)
    results.append(('STS identity', okSts, msgSts))

    for name, fn in (
        ('Single-AZ subnet & instances', lambda: checkSingleAz(cfg, clients)),
        ('EC2 vCPU quotas', lambda: checkQuotas(cfg, clients)),
        ('S3 bucket & .sif', lambda: checkS3(cfg, clients, allowMissingSif=allowMissingSif)),
        ('Secrets Manager & Google', lambda: checkGoogleSecret(
            cfg, clients, googleVerifier=googleVerifier, skipGoogleAuth=skipGoogleAuth)),
        ('SNS alert topic', lambda: checkSns(cfg, clients)),
        ('AWS Budgets', lambda: checkBudgets(cfg, clients, accountId=accountId)),
    ):
        ok, msg = fn()
        results.append((name, ok, msg))

    print('\n\tAWS Preflight (%s / %s):' % (cfg['cluster'], cfg['az']))
    for name, ok, msg in results:
        print('\t\t[%s] %-28s %s' % ('PASS' if ok else 'FAIL', name, msg))
    allOk = all(ok for _, ok, _ in results)
    return allOk, results


def parseArgs(argv=None):
    parser = argparse.ArgumentParser(description='Read-only AWS preflight checks for caseSetup internal-aws')
    parser.add_argument('--config', default=None, help='Path to aws.ini (default: ~/.config/caseSetup/aws.ini)')
    parser.add_argument('--allowMissingSif', action='store_true',
                        help='Allow missing openfoam2412.sif in S3 (before initial image upload)')
    parser.add_argument('--skipGoogleAuth', action='store_true',
                        help='Validate Secrets Manager JSON only, skip live Google Sheets/Drive API calls')
    return parser.parse_args(argv)


def main(argv=None):
    args = parseArgs(argv)
    cfg = awsConfig.loadConfig(args.config)
    allOk, _ = runPreflight(cfg, allowMissingSif=args.allowMissingSif, skipGoogleAuth=args.skipGoogleAuth)
    sys.exit(0 if allOk else 1)


if __name__ == '__main__':
    main()
