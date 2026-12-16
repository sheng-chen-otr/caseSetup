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

import importlib.util
import os
import re
import shutil
import signal
import subprocess
import time

import pytest

import internalSetup
import setupCore
import writeInternal


def _remeshRun(repo_root):
    spec = importlib.util.spec_from_file_location(
        'remeshRun', os.path.join(repo_root, 'meshUtilities', 'remeshRun.py'))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_post_partition_submit_and_post_headers(tmp_path, monkeypatch, repo_root):
    templateLoc = os.path.join(repo_root, 'setupTemplates', 'internal')
    full = setupCore.getGlobalDefaults(templateLoc)
    full['CLUSTER_ENVIRONMENT']['PARTITION'] = ['solve-384']
    full['CLUSTER_ENVIRONMENT']['POST_PARTITION'] = ['post-cpu']
    full['CLUSTER_ENVIRONMENT']['LOCAL_SCRATCH'] = ['False']
    full['MESH']['MESHER'] = ['cfmesh']
    full['MESH']['CFMESH_PARALLEL'] = ['on']

    case = tmp_path / 'awsCase'
    case.mkdir()
    monkeypatch.chdir(case)
    motionInfo = {'segments': [(0.0, 180.0), (180.0, 360.0)], 'remeshAnchor': 'midpoint'}
    writeInternal.makeScriptsInternal(templateLoc, full, '/opt/caseSetup', ['motion_a'], motionInfo=motionInfo)

    for name in ('runScript', 'motionCheckScript', 'postScript', 'submitScript'):
        res = subprocess.run(['bash', '-n', str(case / name)], capture_output=True, text=True)
        assert res.returncode == 0, '%s syntax error: %s' % (name, res.stderr)

    submit = (case / 'submitScript').read_text()
    assert 'jid=$(sbatch --parsable --signal=B:USR1@600 runScript) || exit 1;' in submit
    assert 'jid=$(sbatch --parsable --kill-on-invalid-dep=yes --dependency=afterok:$jid motionCheckScript) || exit 1;' in submit
    assert 'jid=$(sbatch --parsable --requeue --partition=post-cpu --kill-on-invalid-dep=yes --dependency=afterok:$jid postScript --mesh) || exit 1;' in submit
    assert 'jid=$(sbatch --parsable --requeue --partition=post-cpu postScript) || exit 1;' in submit
    assert 'jid=$(sbatch --parsable --requeue --partition=post-cpu --kill-on-invalid-dep=yes --dependency=afterok:$jid postScript) || exit 1;' in submit

    post = (case / 'postScript').read_text()
    assert '#SBATCH --partition=post-cpu' in post
    assert '#SBATCH --requeue' in post
    assert '#SBATCH --partition=solve-384' not in post

    run = (case / 'runScript').read_text()
    assert '#SBATCH --partition=solve-384' in run
    assert '#SBATCH --signal=B:USR1@600' in run
    assert '#SBATCH --signal=TERM@300' not in run
    assert 'trap onTimeout USR1;' in run
    assert 'SOLVER_PID=$!; wait "$SOLVER_PID";' in run
    assert 'export OMP_NUM_THREADS=1; $RUN cartesianMesh -parallel' in run

    rr = _remeshRun(repo_root)
    plan = rr.cfMeshCommands(str(case), parallel=True, mpiRun='mpirun -np 384')
    cart = [s for s in plan if s['name'] == 'cartesianMesh'][0]
    assert cart['env'].get('OMP_NUM_THREADS') == '1'


def test_blank_post_partition_keeps_old_scripts(tmp_path, monkeypatch, repo_root):
    templateLoc = os.path.join(repo_root, 'setupTemplates', 'internal')
    full = setupCore.getGlobalDefaults(templateLoc)
    case = tmp_path / 'stdCase'
    case.mkdir()
    monkeypatch.chdir(case)
    writeInternal.makeScriptsInternal(templateLoc, full, '/opt/caseSetup', ['motion_a'])

    for name in ('runScript', 'postScript', 'submitScript'):
        text = (case / name).read_text()
        assert 'onTimeout' not in text
        assert 'B:USR1@600' not in text
        assert '--kill-on-invalid-dep=yes' not in text
        assert '--requeue' not in text


@pytest.mark.parametrize('remesh', [False, True])
def test_sigusr1_trap_triggers_write_now_and_exits_cleanly(tmp_path, monkeypatch, repo_root, remesh):
    templateLoc = os.path.join(repo_root, 'setupTemplates', 'internal')
    full = setupCore.getGlobalDefaults(templateLoc)
    full['CLUSTER_ENVIRONMENT']['POST_PARTITION'] = ['post-cpu']
    full['CLUSTER_ENVIRONMENT']['LOCAL_SCRATCH'] = ['False']
    full['CLUSTER_ENVIRONMENT']['GSHEET'] = ['False']
    full['GLOBAL_COMPUTE_SETUP']['EXPORT'] = ['none']
    full['GLOBAL_COMPUTE_SETUP']['LOCAL_PROCS'] = ['1']

    case = tmp_path / 'case'
    case.mkdir()
    (case / 'system').mkdir()
    (case / 'constant').mkdir()
    (case / 'processor0' / '0').mkdir(parents=True)
    (case / 'processor0' / '0' / 'p').write_text('p0\n')
    (case / 'postProcessing' / 'gasAvg' / '0').mkdir(parents=True)
    (case / 'postProcessing' / 'gasAvg' / '0' / 'volFieldValue.dat').write_text('# Time\tvolAverage(p)\n0\t1e5\n')
    (case / 'summary.csv').write_text('JOB,NAME\nJ1,case\n')
    (case / 'system' / 'controlDict').write_text(
        'FoamFile {}\nstopAt          endTime;\nendTime         0.24;\ndeltaT          1e-6;\n'
        'maxDeltaT       1e-2;\nadjustTimeStep  yes;\n')
    (case / 'system' / 'pointDisplacement').write_text('pd\n')
    if remesh:
        (case / 'system' / 'remeshSegments').write_text('seg01 0 180\nseg02 180 360\n')
        (case / 'constant' / 'dynamicMeshDict.seg01').write_text('seg01\n')
        motionInfo = {'segments': [(0.0, 180.0), (180.0, 360.0)]}
    else:
        motionInfo = None

    monkeypatch.chdir(case)
    writeInternal.makeScriptsInternal(templateLoc, full, repo_root, ['motion_a'] if remesh else None,
                                      motionInfo=motionInfo)
    (case / '.meshDone').write_bytes((case / 'system' / 'meshSignature').read_bytes())

    binDir = tmp_path / 'bin'
    binDir.mkdir()
    awsLog = tmp_path / 'aws.log'
    s5Log = tmp_path / 's5cmd.log'

    mpirun = binDir / 'mpirun'
    mpirun.write_text('#!/bin/bash\nshift 2\nexec "$@"\n')
    mpirun.chmod(0o755)

    solver = binDir / 'rhoPimpleFoam'
    solver.write_text(
        '#!/usr/bin/env python3\n'
        'import os, time\n'
        'open(".solver_started", "w").write("1")\n'
        'deadline = time.time() + 10.0\n'
        'while time.time() < deadline:\n'
        '    txt = open("system/controlDict").read()\n'
        '    if "writeNow" in txt:\n'
        '        os.makedirs("processor0/0.012", exist_ok=True)\n'
        '        open("processor0/0.012/p", "w").write("p_ckpt\\n")\n'
        '        raise SystemExit(0)\n'
        '    time.sleep(0.05)\n'
        'raise SystemExit(2)\n'
    )
    solver.chmod(0o755)

    awsBin = binDir / 'aws'
    awsBin.write_text('#!/bin/bash\necho "$*" >> "%s"\n' % (awsLog,))
    awsBin.chmod(0o755)

    s5Bin = binDir / 's5cmd'
    s5Bin.write_text('#!/bin/bash\necho "$*" >> "%s"\n' % (s5Log,))
    s5Bin.chmod(0o755)

    wmakeBin = binDir / 'wmake'
    wmakeBin.write_text('#!/bin/bash\nexit 0\n')
    wmakeBin.chmod(0o755)

    env = os.environ.copy()
    env['PATH'] = str(binDir) + os.pathsep + env.get('PATH', '')
    env['AWS_S3_CASE_URI'] = 's3://test-bucket/JOB/case'
    env['AWS_SNS_TOPIC'] = 'arn:aws:sns:us-east-2:000000000000:test-topic'

    proc = subprocess.Popen(['bash', str(case / 'runScript')], cwd=str(case), env=env,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    try:
        started = case / '.solver_started'
        deadline = time.time() + 10.0
        while not started.exists() and time.time() < deadline:
            assert proc.poll() is None, 'runScript exited early: %s' % (proc.stdout.read(),)
            time.sleep(0.05)
        assert started.exists(), 'solver never started'
        proc.send_signal(signal.SIGUSR1)
        out, _ = proc.communicate(timeout=15)
    finally:
        if proc.poll() is None:
            proc.kill()
            proc.wait()

    assert proc.returncode == 124, 'expected exit 124, got %d:\n%s' % (proc.returncode, out)
    assert (case / 'processor0' / '0.012' / 'p').read_text() == 'p_ckpt\n'
    ctrl = (case / 'system' / 'controlDict').read_text()
    assert 'stopAt          endTime;' in ctrl and 'writeNow' not in ctrl

    awsCalls = awsLog.read_text()
    assert 's3 cp summary.csv s3://test-bucket/JOB/case/summary.csv' in awsCalls
    assert 's3 cp log.rhoPimpleFoam s3://test-bucket/JOB/case/log.rhoPimpleFoam' in awsCalls
    assert 's3 sync postProcessing s3://test-bucket/JOB/case/postProcessing' in awsCalls
    assert 'sns publish --topic-arn arn:aws:sns:us-east-2:000000000000:test-topic' in awsCalls

    s5Calls = s5Log.read_text()
    assert 'cp processor0/0.012/* s3://test-bucket/JOB/case/processor0/0.012/' in s5Calls


def _copyDemoCase(tmp_path, demoName, overrides=None):
    repoRoot = os.path.abspath(os.path.join(os.path.dirname(__file__), os.pardir))
    demoRef = os.path.join(repoRoot, 'internalDemoCase', '02_reference')
    demoCase = os.path.join(repoRoot, 'internalDemoCase', 'CASES', demoName)
    root = tmp_path / ('job_' + demoName)
    shutil.copytree(demoRef, root / '02_reference')
    caseDir = root / 'CASES' / demoName
    shutil.copytree(demoCase, caseDir)
    if overrides:
        iniPath = caseDir / 'internalSetup'
        txt = iniPath.read_text()
        for sec, mod in (('GLOBAL_COMPUTE_SETUP', 'defaultGlobalDecomposition'),
                         ('CLUSTER_ENVIRONMENT', 'defaultClusterEnvironment')):
            if sec in overrides:
                txt = txt.replace(' ' + mod, '')
        for sec, kv in overrides.items():
            hdr = '[%s]' % (sec,)
            lines = ['%s = %s' % (k, v) for k, v in kv.items()]
            if hdr in txt:
                txt = txt.replace(hdr + '\n', hdr + '\n' + '\n'.join(lines) + '\n', 1)
            else:
                txt += '\n' + hdr + '\n' + '\n'.join(lines) + '\n'
        iniPath.write_text(txt)
    return repoRoot, caseDir


def _runInternalSetup(caseDir, setup='internal-aws'):
    try:
        internalSetup.main(['-s', setup])
    except SystemExit as exc:
        if 'updated with default values' not in str(exc):
            raise
        internalSetup.main(['-s', setup])


def test_internal_aws_template_defaults_and_generation(tmp_path, monkeypatch):
    repoRoot = os.path.abspath(os.path.join(os.path.dirname(__file__), os.pardir))
    awsTemplate = os.path.join(repoRoot, 'setupTemplates', 'internal-aws')
    defaults = setupCore.getGlobalDefaults(awsTemplate)
    assert defaults['GLOBAL_COMPUTE_SETUP']['NUM_PROCS'] == ['384']
    assert defaults['GLOBAL_COMPUTE_SETUP']['NODES'] == ['2']
    assert defaults['MESH']['MESHER'] == ['cfmesh']
    assert defaults['MESH']['CFMESH_PARALLEL'] == ['off']
    assert defaults['MESH']['CFMESH_THREADS'] == ['192']
    assert defaults['GLOBAL_CONTROL']['MAX_CO'] == ['10']
    assert defaults['GLOBAL_CONTROL']['MAX_DT'] == ['1e-2']
    assert defaults['GLOBAL_CONTROL']['PURGE_WRITE'] == ['auto']
    assert defaults['CLUSTER_ENVIRONMENT']['PARTITION'] == ['solve-384']
    assert defaults['CLUSTER_ENVIRONMENT']['POST_PARTITION'] == ['post-cpu']
    assert defaults['CLUSTER_ENVIRONMENT']['LOCAL_SCRATCH'] == ['False']
    assert defaults['CLUSTER_ENVIRONMENT']['ACCOUNT'] == ['']
    assert defaults['CLUSTER_ENVIRONMENT']['MODULES'] == ['']
    assert defaults['CLUSTER_ENVIRONMENT']['POST_MODULES'] == ['']
    assert defaults['CLUSTER_ENVIRONMENT']['POST_CONFIG'] == ['/dev/shm/caseSetup-$SLURM_JOB_ID']
    assert defaults['CLUSTER_ENVIRONMENT']['PVBATCH'] == ['/fsx/of/bin/pvbatch']
    assert defaults['MESH_MOTION']['CHAMBER_WEIGHT_FIELD'] == ['rho']

    for demo in ('staticDemo', 'motionDemo'):
        _, caseDir = _copyDemoCase(tmp_path, demo)
        monkeypatch.chdir(caseDir)
        _runInternalSetup(caseDir, 'internal-aws')
        assert (caseDir / 'system' / 'meshDict').is_file()
        scripts = ['meshScript', 'runScript', 'postScript', 'submitScript'] + (['motionCheckScript'] if demo == 'motionDemo' else [])
        for sname in scripts:
            txt = (caseDir / sname).read_text()
            assert 'I_MPI_' not in txt
            res = subprocess.run(['bash', '-n', str(caseDir / sname)], capture_output=True, text=True)
            assert res.returncode == 0, '%s/%s: %s' % (demo, sname, res.stderr)
        meshTxt = (caseDir / 'meshScript').read_text()
        assert '#SBATCH --nodes=1' in meshTxt
        assert '#SBATCH --ntasks=192' in meshTxt
        assert '.meshBuilt' in meshTxt
        runTxt = (caseDir / 'runScript').read_text()
        assert 'FI_PROVIDER=efa' in runTxt
        assert 'FI_EFA_USE_HUGE_PAGE=1' in runTxt
        assert '/opt/amazon/openmpi/bin/mpirun' in runTxt
        assert 'ofStageSif' in runTxt
        assert '.meshBuilt' in runTxt
        subTxt = (caseDir / 'submitScript').read_text()
        assert 'sbatch --parsable meshScript' in subTxt
        assert '--kill-on-invalid-dep=yes --dependency=afterok:$jm runScript' in subTxt
        fvSol = (caseDir / 'system' / 'fvSolution').read_text()
        assert 'nCellsInCoarsestLevel 1000;' in fvSol
        if demo == 'motionDemo':
            fos = (caseDir / 'system' / 'internalFunctionObjects').read_text()
            assert 'chamberMass_hot' in fos and 'chamberMass_cold' in fos
            assert 'operation       weightedVolAverage;' in fos
            assert 'weightField     rho;' in fos
            assert 'fields          (p T);' in fos


def test_of_shims_generation_staging_and_tool_resolution(tmp_path, monkeypatch):
    repoRoot = os.path.abspath(os.path.join(os.path.dirname(__file__), os.pardir))
    shimsScript = os.path.join(repoRoot, 'awsUtilities', 'ofShims.sh')
    assert subprocess.run(['bash', '-n', shimsScript], capture_output=True, text=True).returncode == 0

    shimDir = tmp_path / 'shims'
    res = subprocess.run(['bash', shimsScript, str(shimDir)], capture_output=True, text=True)
    assert res.returncode == 0, res.stderr

    for entry in os.listdir(shimDir):
        path = shimDir / entry
        assert os.access(str(path), os.X_OK)
        assert subprocess.run(['bash', '-n', str(path)], capture_output=True, text=True).returncode == 0
        txt = path.read_text()
        assert 'bashrc' not in txt and 'source ' not in txt

    # Every OpenFOAM/post tool referenced in internal-aws scripts must resolve in shimDir
    _, caseDir = _copyDemoCase(tmp_path, 'motionDemo')
    monkeypatch.chdir(caseDir)
    _runInternalSetup(caseDir, 'internal-aws')
    expectedTools = [
        'surfaceFeatureEdges', 'cartesianMesh', 'reconstructParMesh', 'improveMeshQuality',
        'checkMesh', 'topoSet', 'renumberMesh', 'decomposePar', 'wmake', 'moveDynamicMesh',
        'createZeroDirectory', 'rhoPimpleFoam', 'mapFieldsPar', 'remeshMassFix',
        'foamToEnsight', 'foamDictionary', 'pvbatch', 'ffmpeg', 's5cmd', 'osu_bw',
    ]
    for tool in expectedTools:
        assert (shimDir / tool).is_file() and os.access(str(shimDir / tool), os.X_OK), 'missing shim: ' + tool

    # Test ofStageSif atomic copy, idempotent skip, and update on source change
    srcSif = tmp_path / 'fsx_openfoam2412.sif'
    dstSif = tmp_path / 'local_openfoam2412.sif'
    srcSif.write_bytes(b'SIF-V1')
    env = os.environ.copy()
    env['OF_SIF_SRC'] = str(srcSif)
    env['OF_SIF_LOCAL'] = str(dstSif)
    assert subprocess.run([str(shimDir / 'ofStageSif')], env=env).returncode == 0
    assert dstSif.read_bytes() == b'SIF-V1'
    mtime1 = dstSif.stat().st_mtime_ns
    assert subprocess.run([str(shimDir / 'ofStageSif')], env=env).returncode == 0
    assert dstSif.stat().st_mtime_ns == mtime1
    srcSif.write_bytes(b'SIF-V2-UPDATED')
    assert subprocess.run([str(shimDir / 'ofStageSif')], env=env).returncode == 0
    assert dstSif.read_bytes() == b'SIF-V2-UPDATED'

    # Test shim wrapper passes exec, WM_PROJECT_USER_DIR, sif, tool and args to apptainer
    fakeApp = tmp_path / 'fake_apptainer'
    appLog = tmp_path / 'apptainer.log'
    fakeApp.write_text('#!/bin/bash\necho "$*" > "%s"\n' % (appLog,))
    fakeApp.chmod(0o755)
    env['APPTAINER_BIN'] = str(fakeApp)
    env['WM_PROJECT_USER_DIR'] = str(tmp_path / 'user-v2412')
    assert subprocess.run([str(shimDir / 'rhoPimpleFoam'), '-parallel'], env=env).returncode == 0
    logged = appLog.read_text()
    assert logged.startswith('exec ')
    assert 'WM_PROJECT_USER_DIR=' + str(tmp_path / 'user-v2412') in logged
    assert str(dstSif) + ' rhoPimpleFoam -parallel' in logged


def test_openfoam2412_def_structure():
    repoRoot = os.path.abspath(os.path.join(os.path.dirname(__file__), os.pardir))
    defPath = os.path.join(repoRoot, 'awsUtilities', 'openfoam2412.def')
    txt = open(defPath).read()
    for token in ('From: ubuntu:24.04', '%post', '%environment', '%test', '91-openfoam.sh',
                  'openfoam2412', 's5cmd', 'pvbatch', 'ffmpeg', 'osu_bw', 'boto3', 'gspread'):
        assert token in txt, 'missing %s in openfoam2412.def' % (token,)
    assert 'I_MPI_' not in txt
    envBlock = txt.split('%environment', 1)[1].split('%test', 1)[0]
    assert 'bashrc' not in envBlock and 'source ' not in envBlock


@pytest.mark.parametrize('demoName', ['staticDemo', 'motionDemo'])
def test_shim_end_to_end_static_and_motion_mock_container(tmp_path, monkeypatch, demoName):
    repoRoot = os.path.abspath(os.path.join(os.path.dirname(__file__), os.pardir))
    shimDir = tmp_path / 'shims'
    assert subprocess.run(['bash', os.path.join(repoRoot, 'awsUtilities', 'ofShims.sh'), str(shimDir)]).returncode == 0

    _, caseDir = _copyDemoCase(tmp_path, demoName, overrides={
        'GLOBAL_COMPUTE_SETUP': {'NUM_PROCS': '4', 'LOCAL_PROCS': '4', 'EXPORT': 'none'},
        'CLUSTER_ENVIRONMENT': {'GSHEET': 'False', 'COPY_BACK': 'False', 'PVBATCH': str(shimDir / 'pvbatch')},
    })
    monkeypatch.chdir(caseDir)
    _runInternalSetup(caseDir, 'internal-aws')

    srcSif = tmp_path / 'fsx.sif'
    dstSif = tmp_path / 'local.sif'
    srcSif.write_bytes(b'FAKE_SIF')

    callLog = tmp_path / 'calls.log'
    fakeApp = tmp_path / 'fake_apptainer'
    fakeApp.write_text(
        '#!/usr/bin/env python3\n'
        'import glob, os, re, sys\n'
        'args = sys.argv[1:]\n'
        'sif_idx = next(i for i, a in enumerate(args) if a.endswith(".sif"))\n'
        'tool, targs = args[sif_idx + 1], args[sif_idx + 2:]\n'
        'with open("%s", "a") as f:\n'
        '    f.write("%%s %%s (cwd=%%s)\\n" %% (tool, " ".join(targs), os.getcwd()))\n'
        'def _np():\n'
        '    txt = open("system/decomposeParDict").read() if os.path.isfile("system/decomposeParDict") else ""\n'
        '    m = re.search(r"numberOfSubdomains\\s+(\\d+)\\s*;", txt)\n'
        '    return int(m.group(1)) if m else 4\n'
        'def _procs():\n'
        '    ps = sorted(glob.glob("processor[0-9]*"))\n'
        '    return ps if ps else ["processor%%d" %% i for i in range(_np())]\n'
        'if tool == "cartesianMesh":\n'
        '    for p in _procs():\n'
        '        os.makedirs(p + "/constant/polyMesh", exist_ok=True)\n'
        '        open(p + "/constant/polyMesh/faces", "w").write("faces\\n")\n'
        'elif tool == "reconstructParMesh":\n'
        '    os.makedirs("constant/polyMesh", exist_ok=True)\n'
        '    open("constant/polyMesh/boundary", "w").write("FoamFile {}\\n0\\n(\\n)\\n")\n'
        'elif tool == "topoSet":\n'
        '    os.makedirs("constant/polyMesh", exist_ok=True)\n'
        '    txt = open("system/topoSetDict").read() if os.path.isfile("system/topoSetDict") else ""\n'
        '    zones = re.findall(r"name\\s+(\\S+)\\s*;\\s*type\\s+faceZoneSet", txt)\n'
        '    body = "\\n".join("%%s { type faceZone; faceLabels List<label> 0(); flipMap List<bool> 0(); }" %% z for z in zones)\n'
        '    open("constant/polyMesh/faceZones", "w").write(\n'
        '        "FoamFile { version 2.0; format ascii; class regIOobject; object faceZones; }\\n%%d\\n(\\n%%s\\n)\\n" %% (len(zones), body))\n'
        'elif tool == "decomposePar":\n'
        '    for i in range(_np()):\n'
        '        pm = "processor%%d/constant/polyMesh" %% i\n'
        '        os.makedirs(pm, exist_ok=True)\n'
        '        open(pm + "/points", "w").write("FoamFile { object points; }\\n(pts)\\n")\n'
        '        open(pm + "/faces", "w").write("faces\\n")\n'
        'elif tool == "moveDynamicMesh":\n'
        '    for p in _procs():\n'
        '        os.makedirs(p + "/0.001/polyMesh", exist_ok=True)\n'
        '        open(p + "/0.001/polyMesh/points", "w").write("FoamFile { object points; }\\n(moved)\\n")\n'
        'elif tool == "createZeroDirectory":\n'
        '    for p in _procs():\n'
        '        os.makedirs(p + "/0", exist_ok=True)\n'
        '        open(p + "/0/p", "w").write("p0\\n")\n'
        'elif tool == "rhoPimpleFoam":\n'
        '    for p in _procs():\n'
        '        os.makedirs(p + "/0.1/uniform/functionObjects", exist_ok=True)\n'
        '        open(p + "/0.1/p", "w").write("p1\\n")\n'
        '        open(p + "/0.1/uniform/time", "w").write("value 0.1;\\ndeltaT 1e-4;\\n")\n'
        '        open(p + "/0.1/uniform/crankState", "w").write("theta 360;\\nomega 26.18;\\n")\n'
        '    print("ExecutionTime = 1 s  ClockTime = 1 s\\nEnd")\n'
        'elif tool == "mapFieldsPar":\n'
        '    for p in _procs():\n'
        '        os.makedirs(p + "/0.1", exist_ok=True)\n'
        '        open(p + "/0.1/p", "w").write("mapped\\n")\n'
        'elif tool == "checkMesh":\n'
        '    print("    cells:            1000\\nMesh OK.")\n'
        % (str(callLog),)
    )
    fakeApp.chmod(0o755)

    binDir = tmp_path / 'host_bin'
    binDir.mkdir()
    mpirun = binDir / 'mpirun'
    mpirun.write_text('#!/bin/bash\nshift 2\nexec "$@"\n')
    mpirun.chmod(0o755)

    env = os.environ.copy()
    env['OF_SHIM_DIR'] = str(shimDir)
    env['OF_SIF_SRC'] = str(srcSif)
    env['OF_SIF_LOCAL'] = str(dstSif)
    env['APPTAINER_BIN'] = str(fakeApp)
    env['PATH'] = str(binDir) + os.pathsep + env.get('PATH', '')

    resRun = subprocess.run(['bash', str(caseDir / 'runScript')], cwd=str(caseDir), env=env,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    assert resRun.returncode == 0, 'runScript failed:\n%s' % (resRun.stdout,)
    assert (caseDir / '.meshDone').is_file()
    assert dstSif.is_file()

    # Create synthetic postProcessing so postScript summary succeeds cleanly
    gasAvg = caseDir / 'postProcessing' / 'gasAvg' / '0'
    gasAvg.mkdir(parents=True, exist_ok=True)
    (gasAvg / 'volFieldValue.dat').write_text('# Time\tvolAverage(p)\tvolAverage(T)\tvolAverage(rho)\n0.01\t1.5e5\t450\t1.16\n')
    resPost = subprocess.run(['bash', str(caseDir / 'postScript')], cwd=str(caseDir), env=env,
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    assert resPost.returncode == 0, 'postScript failed:\n%s' % (resPost.stdout,)

    calls = callLog.read_text()
    assert 'cartesianMesh' in calls
    assert 'rhoPimpleFoam -parallel' in calls
    if demoName == 'motionDemo':
        assert 'wmake libso' in calls
        assert 'wmake ' in calls

