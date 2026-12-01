import os
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'meshUtilities'))
import exportEnsight


def _make_part(base, name, case_name, times, fields=('p', 'U')):
    pdir = base / name
    data = pdir / 'data'
    data.mkdir(parents=True)
    nums = []
    for idx, t in enumerate(times):
        step = data / ('%08d' % idx)
        step.mkdir()
        (step / 'geometry').write_text('geom-%s-%s' % (name, t))
        for fld in fields:
            (step / fld).write_text('%s-%s-%s' % (fld, name, t))
        nums.append(str(idx))
    case_text = '\n'.join([
        'FORMAT',
        'type: ensight gold',
        '',
        'GEOMETRY',
        'model: 1 data/********/geometry',
        '',
        'VARIABLE',
        'scalar per element: 1 p data/********/p',
        'vector per element: 1 U data/********/U',
        '',
        'TIME',
        'time set: 1',
        'number of steps: %d' % len(times),
        'filename numbers:',
        ' '.join(nums),
        'time values:',
        ' '.join(times),
        '',
    ])
    (pdir / case_name).write_text(case_text)
    return str(pdir)


def test_split_by_remesh(tmp_path):
    proc0 = tmp_path / 'processor0'
    for t in ['0', '0.001', '0.002', '0.003', '0.004', '0.005']:
        (proc0 / t).mkdir(parents=True)
    #remesh boundary at 0.003 and 0.005
    for t in ['0.003', '0.005']:
        pm = proc0 / t / 'polyMesh'
        pm.mkdir()
        (pm / 'boundary').write_text('0()')

    times = exportEnsight.listProcessorTimes(str(proc0), noZero=True)
    assert times == ['0.001', '0.002', '0.003', '0.004', '0.005']
    chunks = exportEnsight.splitByRemesh(str(proc0), times)
    assert chunks == [['0.001', '0.002'], ['0.003', '0.004'], ['0.005']]
    assert [exportEnsight.timeRangeArg(c) for c in chunks] == ['0.001:0.002', '0.003:0.004', '0.005']


def test_merge_ensight_parts(tmp_path):
    p1 = _make_part(tmp_path, 'EnSight_part01', 'myCase.case', ['0.001', '0.002'])
    p2 = _make_part(tmp_path, 'EnSight_part02', 'myCase.case', ['0.003', '0.004'])
    out_dir = tmp_path / 'EnSight'

    out_case = exportEnsight.mergeEnsightParts([p1, p2], str(out_dir))
    assert out_case == str(out_dir / 'myCase.case')
    assert not os.path.exists(p1) and not os.path.exists(p2)

    parsed = exportEnsight.parseEnsightCase(out_case)
    assert parsed['filenameNumbers'] == [0, 1, 2, 3]
    assert parsed['timeValues'] == ['0.001', '0.002', '0.003', '0.004']
    assert (out_dir / 'data' / '00000000' / 'geometry').read_text() == 'geom-EnSight_part01-0.001'
    assert (out_dir / 'data' / '00000002' / 'geometry').read_text() == 'geom-EnSight_part02-0.003'
    assert (out_dir / 'data' / '00000003' / 'p').read_text() == 'p-EnSight_part02-0.004'


def test_export_ensight_single_and_multi_segment(tmp_path, monkeypatch):
    proc0 = tmp_path / 'processor0'
    for t in ['0', '0.001', '0.002']:
        (proc0 / t).mkdir(parents=True)

    calls = []

    def fake_run(cmd, cwd=None):
        calls.append(cmd)
        if '-name' in cmd:
            part = cmd[cmd.index('-name') + 1]
            t_arg = cmd[cmd.index('-time') + 1]
            t_list = t_arg.split(':') if ':' in t_arg else [t_arg]
            _make_part(tmp_path, part, 'case.case', t_list)
        class Res:
            returncode = 0
        return Res()

    monkeypatch.setattr(exportEnsight.subprocess, 'run', fake_run)

    #single segment: one direct foamToEnsight call
    assert exportEnsight.exportEnsight(str(tmp_path), 'mpirun -np 4') == 0
    assert calls == [['mpirun', '-np', '4', 'foamToEnsight', '-parallel', '-noZero']]

    #add remesh boundary at 0.002 -> two calls + merged EnSight/case.case
    calls.clear()
    (proc0 / '0.002' / 'polyMesh').mkdir()
    (proc0 / '0.002' / 'polyMesh' / 'boundary').write_text('0()')
    assert exportEnsight.exportEnsight(str(tmp_path), 'mpirun -np 4') == 0
    assert len(calls) == 2
    assert '-time' in calls[0] and calls[0][calls[0].index('-time') + 1] == '0.001'
    assert '-time' in calls[1] and calls[1][calls[1].index('-time') + 1] == '0.002'
    assert (tmp_path / 'EnSight' / 'case.case').is_file()
