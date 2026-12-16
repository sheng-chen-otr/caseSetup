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

#fetches Secrets Manager googleSecret JSON bundle and unpacks credentials/inis into /dev/shm (mode 0700)
import argparse
import json
import os
import shutil
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
import awsConfig


def defaultSecretsDir():
    #prefer /dev/shm so credentials never touch disk or /fsx
    jobId = os.getenv('SLURM_JOB_ID', '').strip()
    name = 'caseSetup-%s' % (jobId if jobId else str(os.getpid()),)
    if os.path.isdir('/dev/shm') and os.access('/dev/shm', os.W_OK):
        return os.path.join('/dev/shm', name)
    return os.path.join(tempfile.gettempdir(), name)


def unpackSecrets(secretId, region, outDir=None, client=None):
    #fetch Secrets Manager JSON bundle and write 0600 files into a 0700 RAM directory
    if not secretId:
        sys.exit('ERROR! secretId is required for awsSecrets unpack')
    sm = client or awsConfig.makeClient('secretsmanager', region=region)
    resp = sm.get_secret_value(SecretId=secretId)
    raw = resp.get('SecretString', '')
    data = json.loads(raw)
    for reqKey in ('serviceAccountJson', 'gsheetIni', 'driveIni'):
        if reqKey not in data or not data[reqKey]:
            sys.exit('ERROR! Secret %s missing required key %s' % (secretId, reqKey))

    sa = data['serviceAccountJson']
    if isinstance(sa, str):
        sa = json.loads(sa)
    if not isinstance(sa, dict) or not sa.get('client_email') or not sa.get('private_key'):
        sys.exit('ERROR! Secret %s serviceAccountJson is invalid' % (secretId,))

    target = outDir or defaultSecretsDir()
    os.makedirs(target, mode=0o700, exist_ok=True)
    os.chmod(target, 0o700)

    for fname in ('internal_cfd_credentials.json', 'credentials.json'):
        fpath = os.path.join(target, fname)
        with open(fpath, 'w') as f:
            json.dump(sa, f)
        os.chmod(fpath, 0o600)

    for fname, content in (('gsheet.ini', data['gsheetIni']), ('drive.ini', data['driveIni'])):
        fpath = os.path.join(target, fname)
        with open(fpath, 'w') as f:
            f.write(content)
        os.chmod(fpath, 0o600)

    return target


def cleanupSecrets(outDir, allowAnyDir=False):
    #remove unpacked secrets directory safely
    if not outDir:
        return
    absTarget = os.path.abspath(outDir)
    if not allowAnyDir:
        shmPrefix = os.path.abspath('/dev/shm') + os.sep
        tmpPrefix = os.path.abspath(tempfile.gettempdir()) + os.sep
        if not (absTarget.startswith(shmPrefix) or absTarget.startswith(tmpPrefix)):
            sys.exit('ERROR! Refusing to delete %s outside /dev/shm or temp dir without --allowAnyDir' % (absTarget,))
    if os.path.isdir(absTarget):
        shutil.rmtree(absTarget, ignore_errors=True)


def parseArgs(argv=None):
    parser = argparse.ArgumentParser(description='Unpack and clean up Google Secrets Manager bundle in RAM')
    sub = parser.add_subparsers(dest='cmd', required=True)

    pUnpack = sub.add_parser('unpack', help='Fetch secret and write to /dev/shm')
    pUnpack.add_argument('--secret', required=True, help='AWS Secrets Manager secret ID or ARN')
    pUnpack.add_argument('--region', default='us-east-2', help='AWS region')
    pUnpack.add_argument('--outDir', default=None, help='Target RAM directory')

    pClean = sub.add_parser('cleanup', help='Remove unpacked secrets directory')
    pClean.add_argument('--dir', required=True, help='Directory to remove')
    pClean.add_argument('--allowAnyDir', action='store_true', help='Allow cleanup outside /dev/shm or temp dir')
    return parser.parse_args(argv)


def main(argv=None):
    args = parseArgs(argv)
    if args.cmd == 'unpack':
        path = unpackSecrets(args.secret, args.region, outDir=args.outDir)
        print(path)
    elif args.cmd == 'cleanup':
        cleanupSecrets(args.dir, allowAnyDir=args.allowAnyDir)


if __name__ == '__main__':
    main()
