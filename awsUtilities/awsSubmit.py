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

#submits an internal-aws case from the workstation: submit lease, S3 stage, cost guard, remote internalSetup + sbatch
import argparse
import configparser
import os
import re
import shlex
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
import awsConfig
import awsClusterDown
import awsClusterUp

SOLVE_RATE_USD_HR = 15.84
POST_RATE_USD_HR = 0.22
HEAD_FSX_RATE_USD_HR = 0.57
SIGUSR1_BUFFER_MIN = 10
SUBMIT_LOCK_PATH = '/run/caseSetup/submit.lock'
SUBMIT_LOCK_TTL = 1800
#Phase 7 measured timings (6.79M-cell finned/regenerator case, 384 ranks + GAMG 1000, 1-node OpenMP meshing)
PHASE7_BENCHMARK = {
    'meshSec': 3300.0,
    'meshSingleNode': True,
    'predeformSec': 220.0,
    'meanDt': 1.1e-5,
    'secondsPerStep': 1.262,
    'remeshSec': 3300.0,
    'exportSec': 600.0,
}


def parseSlurmTimeHours(text):
    #parse Slurm time (D-HH:MM[:SS], HH:MM[:SS], or minutes) to hours
    val = str(text or '').strip()
    if not val:
        return 4.0
    days = 0
    if '-' in val:
        dStr, val = val.split('-', 1)
        days = int(dStr)
    parts = [int(p) for p in val.split(':')]
    if len(parts) == 1:
        mins = parts[0]
        return days * 24.0 + mins / 60.0
    if len(parts) == 2:
        hrs, mins = parts
        return days * 24.0 + hrs + mins / 60.0
    hrs, mins, secs = parts[0], parts[1], parts[2]
    return days * 24.0 + hrs + mins / 60.0 + secs / 3600.0


def formatSlurmTime(hours):
    #format hours (minimum 15 minutes) as Slurm D-HH:MM
    totalMin = max(15, int(round(float(hours) * 60.0)))
    days, remMin = divmod(totalMin, 24 * 60)
    hrs, mins = divmod(remMin, 60)
    return '%d-%02d:%02d' % (days, hrs, mins)


def readCaseRunConfig(caseDir):
    #read run settings from internalSetup (or fullCaseSetupDict), falling back to internal-aws defaults
    cfg = {
        'freq': 4.167,
        'nCycles': 1.0,
        'runTime': '0-4:00',
        'postTime': '0-02:00',
        'maxCo': 10.0,
        'maxDt': 1e-2,
    }
    for fname in ('fullCaseSetupDict', 'internalSetup'):
        path = os.path.join(caseDir, fname)
        if not os.path.isfile(path):
            continue
        parser = configparser.ConfigParser()
        parser.optionxform = str
        parser.read(path)
        if parser.has_section('GLOBAL_CONTROL'):
            gc = parser['GLOBAL_CONTROL']
            if gc.get('FREQ', '').strip():
                cfg['freq'] = float(gc['FREQ'].split()[0])
            if gc.get('N_CYCLES', '').strip():
                cfg['nCycles'] = float(gc['N_CYCLES'].split()[0])
            if gc.get('MAX_CO', '').strip():
                cfg['maxCo'] = float(gc['MAX_CO'].split()[0])
            if gc.get('MAX_DT', '').strip():
                cfg['maxDt'] = float(gc['MAX_DT'].split()[0])
        if parser.has_section('GLOBAL_COMPUTE_SETUP'):
            comp = parser['GLOBAL_COMPUTE_SETUP']
            if comp.get('RUN_TIME', '').strip():
                cfg['runTime'] = comp['RUN_TIME'].strip()
            if comp.get('POST_TIME', '').strip():
                cfg['postTime'] = comp['POST_TIME'].strip()
        break
    return cfg


def estimateCost(caseCfg, benchmark=None):
    #estimate total USD cost; defaults to PHASE7_BENCHMARK when benchmark is None (pass {} for --time fallback)
    bench = PHASE7_BENCHMARK if benchmark is None else benchmark
    postHours = parseSlurmTimeHours(caseCfg['postTime'])
    if bench.get('meanDt') and bench.get('secondsPerStep'):
        stepsPerCycle = (1.0 / caseCfg['freq']) / float(bench['meanDt'])
        meshHours = float(bench.get('meshSec', 0.0)) / 3600.0
        meshRate = SOLVE_RATE_USD_HR / 2.0 if bench.get('meshSingleNode', True) else SOLVE_RATE_USD_HR
        solveOnlySec = (
            float(bench.get('predeformSec', 0.0))
            + stepsPerCycle * caseCfg['nCycles'] * float(bench['secondsPerStep'])
            + float(bench.get('remeshSec', 0.0))
            + float(bench.get('exportSec', 0.0))
        )
        solveOnlyHours = solveOnlySec / 3600.0
        solveHours = meshHours + solveOnlyHours
        solveCostUsd = meshHours * meshRate + solveOnlyHours * SOLVE_RATE_USD_HR
        benchmarked = True
    else:
        stepsPerCycle = None
        solveHours = parseSlurmTimeHours(caseCfg['runTime'])
        solveCostUsd = solveHours * SOLVE_RATE_USD_HR
        benchmarked = False

    campaignHours = float(bench.get('campaignFsxHeadHours', solveHours + postHours))
    estCostUsd = (
        solveCostUsd
        + postHours * POST_RATE_USD_HR
        + campaignHours * HEAD_FSX_RATE_USD_HR
    )
    return {
        'solveHours': solveHours,
        'postHours': postHours,
        'campaignHours': campaignHours,
        'estCostUsd': estCostUsd,
        'benchmarked': benchmarked,
        'stepsPerCycle': stepsPerCycle,
    }


def wallTimeFromMaxCost(maxCost, postHours=0.5, headFsxOverhead=0.5):
    #compute Slurm --time cap from approved --maxCost including 10-min SIGUSR1 clean-write buffer
    budget = float(maxCost)
    fixedCost = postHours * POST_RATE_USD_HR + headFsxOverhead * HEAD_FSX_RATE_USD_HR
    avail = max(0.25 * SOLVE_RATE_USD_HR, budget - fixedCost)
    solveHours = avail / (SOLVE_RATE_USD_HR + HEAD_FSX_RATE_USD_HR)
    capHours = max(0.25, solveHours)
    return capHours, formatSlurmTime(capHours)


def inferJobAndCase(caseDir):
    #enforce <JOB>/CASES/<case> layout so gsheetInternal.py and copyBackInternal.py infer JOB and NAME unchanged
    absCase = os.path.abspath(caseDir)
    caseName = os.path.basename(absCase)
    parent = os.path.dirname(absCase)
    if os.path.basename(parent) != 'CASES':
        sys.exit('ERROR! Case directory %s must live under <JOB>/CASES/<case>!' % (absCase,))
    jobDir = os.path.dirname(parent)
    jobName = os.path.basename(jobDir)
    return jobDir, jobName, caseName


STAGE_SKIP_FILES = {
    '.meshDone', '.meshBuilt', '.steadyInitDone', '.remeshState',
    '.cpuInfo', '.s3Synced', '.awsRunEnv',
}
STAGE_SKIP_PREFIXES = ('00_', '01_', '02_', '03_', 'log.')


def collectStageFiles(caseDir, jobDir):
    #collect case files, motion tables, and 02_reference files (including MSH/), resolving symlinks
    absCase = os.path.abspath(caseDir)
    absJob = os.path.abspath(jobDir)
    uploads = []

    for root, dirs, files in os.walk(absCase, followlinks=True):
        dirs[:] = [d for d in sorted(dirs) if d not in ('processor0', 'EnSight', 'EnSightMotion', 'meshes')
                   and not d.startswith('processor')]
        for fn in sorted(files):
            if fn in STAGE_SKIP_FILES or fn.endswith(('.pyc', '.pyo')) or fn.startswith(STAGE_SKIP_PREFIXES):
                continue
            fullPath = os.path.realpath(os.path.join(root, fn))
            if os.path.isfile(fullPath):
                rel = os.path.relpath(os.path.join(root, fn), absJob).replace('\\', '/')
                uploads.append((fullPath, rel))

    refDir = os.path.join(absJob, '02_reference')
    if os.path.isdir(refDir):
        for root, dirs, files in os.walk(refDir, followlinks=True):
            dirs[:] = [d for d in sorted(dirs) if not d.startswith('.')]
            for fn in sorted(files):
                if fn.startswith('.') or fn.endswith(('.pyc', '.pyo')):
                    continue
                fullPath = os.path.realpath(os.path.join(root, fn))
                if os.path.isfile(fullPath):
                    rel = os.path.relpath(os.path.join(root, fn), absJob).replace('\\', '/')
                    uploads.append((fullPath, rel))
    return uploads


def _sshRun(headIp, sshUser, remoteCmd, runner, cfg=None):
    sshCfg = dict(cfg or {})
    sshCfg.setdefault('sshUser', sshUser)
    return runner(
        awsConfig.sshBaseCmd(sshCfg, headIp, timeout=15) + [remoteCmd],
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
    )


def _resolveHeadIp(cfg, runFn):
    info = awsClusterDown.describeCluster(cfg['cluster'], cfg['region'], runner=runFn)
    if info is None:
        sys.exit('ERROR! Cluster %s does not exist in %s ($0.00/hr).' % (cfg['cluster'], cfg['region']))
    headIp = info.get('headNode', {}).get('publicIpAddress') or info.get('headNode', {}).get('privateIpAddress', '')
    if not headIp:
        sys.exit('ERROR! Could not determine head node IP for %s (status: %s)'
                 % (cfg['cluster'], info.get('clusterStatus', 'unknown')))
    return headIp


def showQueue(cfg, runner=None):
    #print Slurm queue and node status from the head node without requiring a case directory
    runFn = runner or subprocess.run
    headIp = _resolveHeadIp(cfg, runFn)
    res = _sshRun(
        headIp,
        cfg.get('sshUser', 'ubuntu'),
        'export PATH="/opt/slurm/bin:$PATH"; squeue; echo ""; sinfo -N -l',
        runFn,
        cfg=cfg,
    )
    print(res.stdout or '')
    if res.returncode != 0:
        sys.exit(res.returncode)
    return {'status': 'ok', 'output': res.stdout}


def cancelJobs(cfg, jobIds=None, runner=None):
    #cancel Slurm job(s) on the head node via scancel without stopping the compute fleet or terminating nodes
    runFn = runner or subprocess.run
    headIp = _resolveHeadIp(cfg, runFn)
    sshUser = cfg.get('sshUser', 'ubuntu')

    tokens = []
    for raw in (jobIds or []):
        for part in str(raw).split(','):
            p = part.strip()
            if p:
                tokens.append(p)

    if not tokens or (len(tokens) == 1 and tokens[0].lower() == 'all'):
        cancelCmd = 'scancel -u %s' % (shlex.quote(sshUser),)
        targetLabel = 'all jobs for %s' % (sshUser,)
        cancelled = ['all']
    else:
        bad = [t for t in tokens if not re.match(r'^[0-9]+(_[0-9]+)?$', t)]
        if bad:
            sys.exit('ERROR! Invalid Slurm job ID(s) for --cancel: %s' % (', '.join(bad),))
        cancelCmd = 'scancel ' + ' '.join(shlex.quote(t) for t in tokens)
        targetLabel = 'job(s) %s' % (' '.join(tokens),)
        cancelled = tokens

    remoteCmd = 'export PATH="/opt/slurm/bin:$PATH"; %s && echo "" && squeue && echo "" && sinfo -N -l' % (cancelCmd,)
    print('\tCancelling %s on %s (compute nodes kept alive)...' % (targetLabel, cfg['cluster']))
    res = _sshRun(headIp, sshUser, remoteCmd, runFn, cfg=cfg)
    print(res.stdout or '')
    if res.returncode != 0:
        sys.exit(res.returncode)
    return {'status': 'ok', 'cancelled': cancelled, 'output': res.stdout}


def submitCase(cfg, caseDir='.', dryRun=False, maxCost=50.0, confirm=False, statusOnly=False,
               checkOnly=False, createCluster=False, benchmark=None, clients=None, runner=None):
    #stage case via S3, run internalSetup.py -s internal-aws on head node, enforce cost guard, and sbatch
    runFn = runner or subprocess.run
    jobDir, jobName, caseName = inferJobAndCase(caseDir)
    caseCfg = readCaseRunConfig(caseDir)
    est = estimateCost(caseCfg, benchmark=benchmark)
    capHours, slurmCap = wallTimeFromMaxCost(maxCost, postHours=est['postHours'])

    if not est['benchmarked']:
        print('\tWARNING: No Phase 7 benchmark data recorded; pricing run at requested Slurm --time limit (%s -> %.2f h).'
              % (caseCfg['runTime'], est['solveHours']))

    s3Prefix = 'runs/%s' % (jobName,)
    s3CaseUri = 's3://%s/%s/CASES/%s' % (cfg['bucket'], s3Prefix, caseName)
    remoteCaseDir = '/fsx/%s/CASES/%s' % (jobName, caseName)
    submitFlag = ' --check' if checkOnly else ''

    if dryRun:
        print('\n\t[dryRun] AWS Submit preview (zero AWS/SSH calls):')
        print('\t\tcase:          %s/%s' % (jobName, caseName))
        print('\t\tremote path:   %s' % (remoteCaseDir,))
        print('\t\tS3 URI:        %s' % (s3CaseUri,))
        print('\t\testimated USD: $%.2f (maxCost=$%.2f, cap=%s incl %dm USR1 buffer)' % (
            est['estCostUsd'], maxCost, slurmCap, SIGUSR1_BUFFER_MIN))
        print('\t\tremote setup:  cd %s && python3 /fsx/of/caseSetup/internalSetup.py -s internal-aws' % (remoteCaseDir,))
        print('\t\tremote submit: cd %s && ./submitScript%s' % (remoteCaseDir, submitFlag))
        return {
            'status': 'dryRun',
            'estCostUsd': est['estCostUsd'],
            'slurmCap': slurmCap,
            's3CaseUri': s3CaseUri,
            'remoteCaseDir': remoteCaseDir,
        }

    if statusOnly:
        info = awsClusterDown.describeCluster(cfg['cluster'], cfg['region'], runner=runFn)
        if info is None:
            sys.exit('ERROR! Cluster %s does not exist in %s' % (cfg['cluster'], cfg['region']))
        headIp = info.get('headNode', {}).get('publicIpAddress') or info.get('headNode', {}).get('privateIpAddress', '')
        res = _sshRun(headIp, cfg.get('sshUser', 'ubuntu'),
                      'cd %s && python3 /fsx/of/caseSetup/meshUtilities/runStatus.py' % (shlex.quote(remoteCaseDir),),
                      runFn, cfg=cfg)
        print(res.stdout or '')
        if res.returncode != 0:
            sys.exit(res.returncode)
        return {'status': 'ok', 'output': res.stdout}

    if est['estCostUsd'] > float(maxCost) and not confirm:
        sys.exit('ERROR! Estimated cost $%.2f exceeds --maxCost $%.2f. '
                 'Pass --confirm to override or raise --maxCost.' % (est['estCostUsd'], float(maxCost)))

    info = awsClusterDown.describeCluster(cfg['cluster'], cfg['region'], runner=runFn)
    if info is None:
        if createCluster:
            upRes = awsClusterUp.clusterUp(cfg, confirm=confirm, clients=clients, runner=runFn)
            headIp = upRes.get('headIp', '')
        else:
            sys.exit('ERROR! Cluster %s is not running in %s. Run awsClusterUp.py --confirm first (or pass --createCluster).'
                     % (cfg['cluster'], cfg['region']))
    else:
        if info.get('clusterStatus') not in ('CREATE_COMPLETE', 'UPDATE_COMPLETE'):
            sys.exit('ERROR! Cluster %s status is %s (expected CREATE_COMPLETE or UPDATE_COMPLETE)'
                     % (cfg['cluster'], info.get('clusterStatus')))
        fleet = info.get('computeFleetStatus', 'RUNNING')
        if fleet != 'RUNNING':
            sys.exit('ERROR! Cluster %s compute fleet is %s (expected RUNNING)' % (cfg['cluster'], fleet))
        headIp = info.get('headNode', {}).get('publicIpAddress') or info.get('headNode', {}).get('privateIpAddress', '')

    if not headIp:
        sys.exit('ERROR! Could not determine head node IP for %s' % (cfg['cluster'],))

    sshUser = cfg.get('sshUser', 'ubuntu')
    s3 = clients['s3'] if (clients and 's3' in clients) else awsConfig.makeClient('s3', region=cfg['region'])

    #acquire submit lease on head node (TTL 30m) so idle watchdog does not alert mid-submission
    lockCmd = 'mkdir -p %s && date +%%s > %s' % (shlex.quote(os.path.dirname(SUBMIT_LOCK_PATH)), shlex.quote(SUBMIT_LOCK_PATH))
    resLock = _sshRun(headIp, sshUser, lockCmd, runFn, cfg=cfg)
    if resLock.returncode != 0:
        sys.exit('ERROR! Failed to acquire submit.lock on %s:\n%s' % (headIp, resLock.stdout or ''))

    try:
        uploads = collectStageFiles(caseDir, jobDir)
        print('\n\tUploading %d file(s) to s3://%s/%s/...' % (len(uploads), cfg['bucket'], s3Prefix))
        for localPath, relPath in uploads:
            s3.upload_file(localPath, cfg['bucket'], '%s/%s' % (s3Prefix, relPath))

        envLines = (
            'AWS_S3_CASE_URI=%s\n'
            'AWS_SNS_TOPIC=%s\n'
            'AWS_GOOGLE_SECRET=%s\n'
            'AWS_REGION=%s\n'
            'AWS_EST_COST_USD=%.2f\n'
        ) % (s3CaseUri, cfg['snsTopic'], cfg['googleSecret'], cfg['region'], est['estCostUsd'])

        syncExcludes = ' '.join(
            '--exclude %s' % (shlex.quote(pat),)
            for pat in (sorted(STAGE_SKIP_FILES) + [pref + '*' for pref in STAGE_SKIP_PREFIXES])
        )
        remoteScript = (
            'set -e; '
            'export PATH="/opt/slurm/bin:$PATH"; '
            'mkdir -p /fsx/{job}/CASES/{case} /fsx/{job}/02_reference; '
            'aws s3 sync s3://{bucket}/{prefix}/CASES/{case} {rcase} {syncExcludes} --only-show-errors; '
            'aws s3 sync s3://{bucket}/{prefix}/02_reference /fsx/{job}/02_reference --only-show-errors; '
            'cd {rcase}; '
            'cat > .awsRunEnv <<\'ENVEOF\'\n{env}ENVEOF\n'
            'chmod 600 .awsRunEnv; '
            'python3 /fsx/of/caseSetup/internalSetup.py -s internal-aws || '
            'python3 /fsx/of/caseSetup/internalSetup.py -s internal-aws; '
            'sed -i "s/^#SBATCH --time=.*/#SBATCH --time={cap}/" runScript; '
            './submitScript{flag}'
        ).format(
            job=shlex.quote(jobName),
            case=shlex.quote(caseName),
            bucket=shlex.quote(cfg['bucket']),
            prefix=shlex.quote(s3Prefix),
            rcase=shlex.quote(remoteCaseDir),
            syncExcludes=syncExcludes,
            env=envLines,
            cap=slurmCap,
            flag=submitFlag,
        )
        resSub = _sshRun(headIp, sshUser, remoteScript, runFn, cfg=cfg)
        if resSub.returncode != 0:
            sys.exit('ERROR! Remote setup/submit failed:\n%s' % (resSub.stdout or '',))
        print(resSub.stdout or '')
        return {
            'status': 'submitted',
            'estCostUsd': est['estCostUsd'],
            'slurmCap': slurmCap,
            's3CaseUri': s3CaseUri,
            'remoteCaseDir': remoteCaseDir,
        }
    finally:
        _sshRun(headIp, sshUser, 'rm -f %s' % (shlex.quote(SUBMIT_LOCK_PATH),), runFn, cfg=cfg)


def parseArgs(argv=None):
    parser = argparse.ArgumentParser(description='Stage and submit an internal-aws case to AWS ParallelCluster')
    parser.add_argument('--config', default=None, help='Path to aws.ini (default: ~/.config/caseSetup/aws.ini)')
    parser.add_argument('--cluster', default=None, help='Override cluster name from aws.ini')
    parser.add_argument('--caseDir', default='.', help='Case directory under <JOB>/CASES/<case>')
    parser.add_argument('--dryRun', action='store_true', help='Print cost, wall-time cap, and commands (zero AWS calls)')
    parser.add_argument('--maxCost', type=float, default=50.0, help='Maximum approved USD cost (default: 50)')
    parser.add_argument('--confirm', action='store_true', help='Confirm submission when estimated cost exceeds --maxCost')
    parser.add_argument('--status', action='store_true', help='Check remote runStatus.py on head node')
    parser.add_argument('--queue', action='store_true', help='Print Slurm squeue and sinfo from head node')
    parser.add_argument('--cancel', nargs='*', default=None, metavar='JOB_ID',
                        help='Cancel Slurm job(s) without stopping compute nodes (omit IDs or pass "all" for all jobs)')
    parser.add_argument('--check', action='store_true', help='Run ./submitScript --check (mesh + motion dry run)')
    parser.add_argument('--createCluster', action='store_true', help='Create cluster if missing before submitting')
    return parser.parse_args(argv)


def main(argv=None):
    args = parseArgs(argv)
    cfg = awsConfig.loadConfig(args.config)
    if args.cluster:
        cfg['cluster'] = args.cluster
    if args.cancel is not None:
        cancelJobs(cfg, jobIds=args.cancel)
        return
    if args.queue:
        showQueue(cfg)
        return
    submitCase(
        cfg,
        caseDir=args.caseDir,
        dryRun=args.dryRun,
        maxCost=args.maxCost,
        confirm=args.confirm,
        statusOnly=args.status,
        checkOnly=args.check,
        createCluster=args.createCluster,
    )


if __name__ == '__main__':
    main()
