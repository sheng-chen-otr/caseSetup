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

#tests for the internal post (summary) and the database gsheet push logic (no OpenFOAM, no Google API)
import math
import os
import re
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'postUtilities'))
import postInternal
import gsheetInternal

FREQ = 10.0
AMP = 0.01          #piston amplitude (m)
DAMP = 50.0         #F_z = -DAMP*v (N s/m): the gas takes work from the piston
P_AMP, V_AMP = 2000.0, 1e-4


SETUP = """[TITLES]
CASENAME = run01
CASEDESCRP = synthetic test

[GLOBAL_CONTROL]
FREQ = 10
N_CYCLES = 2

[GLOBAL_SIM_CONTROL]
SOLVER = rhoPimpleFoam
TURB_MODEL = laminar

[GLOBAL_MATERIAL]
GAS = air
CHARGE_PRESSURE = 1e5
INIT_T = 300

[GLOBAL_REFINEMENT]
BASE_CELL = 0.004

[GLOBAL_COMPUTE_SETUP]
NUM_PROCS = 4

[WALL-chamber]
T_DEFAULT = adiabatic
BC_GROUPS = hotEnd
hotEnd = PIDS hot T fixed 600

[MOVE-piston]
FROM = WALL-chamber
TDC_CLEARANCE = 0.002

[SETUP_INFO]
TOOL = internal
VERSION = 5.0.0-dev
FLOW = compressible

[BC_GROUPS_RESOLVED]
hotEnd = WALL-chamber_hot
WALL-chamber_default = WALL-chamber_side
"""


def _log(path, date, clock, clockTimes, end=True):
    lines = ['Date   : %s' % (date), 'Time   : %s' % (clock), '']
    lines += ['ExecutionTime = %g s  ClockTime = %g s' % (c, c) for c in clockTimes]
    lines += ['', 'End', ''] if end else []
    path.write_text('\n'.join(lines))


def _dat(path, header, rows, comment='# Region : all'):
    path.parent.mkdir(parents=True, exist_ok=True)
    text = [comment, '# %s' % ('\t'.join(header))]
    text += ['\t'.join('%.12g' % v for v in row) for row in rows]
    path.write_text('\n'.join(text) + '\n')


def makeCase(root, cycles=2.0):
    case = root / 'JOB01' / 'CASES' / 'run01'
    case.mkdir(parents=True)
    (case / 'fullCaseSetupDict').write_text(SETUP)
    (case / 'log.checkMesh').write_text('    cells:            123456\n')
    _log(case / 'log.snappyHexMesh', 'Nov 18 2026', '10:00:00', [1800])
    _log(case / 'log.blockMesh', 'Nov 18 2026', '09:59:00', [60])
    #two solver segments (restart), 1 h each
    _log(case / 'log.rhoPimpleFoam.1', 'Nov 18 2026', '11:00:00', [100, 3600], end=False)
    _log(case / 'log.rhoPimpleFoam', 'Nov 18 2026', '13:00:00', [3600])

    w = 2*math.pi*FREQ
    t = np.linspace(0.0, cycles/FREQ, 4001)[1:]
    #motion table: z = AMP sin(wt), fine enough that the piecewise-linear velocity is close to the analytic one
    tt = np.linspace(0.0, cycles/FREQ, 20001)
    tables = case / 'constant' / 'tables'
    tables.mkdir(parents=True)
    body = '\n'.join('(%.12g (0 0 %.12g))' % (a, AMP*math.sin(w*a)) for a in tt)
    (tables / 'pistonTable').write_text('FoamFile { class scalarVectorTable; }\n%d\n(\n%s\n)\n' % (len(tt), body))

    v = AMP*w*np.cos(w*t)
    fz = -DAMP*v
    forceRows = np.column_stack([t, 0*t, 0*t, fz, 0*t, 0*t, fz, 0*t, 0*t, 0*t])
    header = ['Time', 'total_x', 'total_y', 'total_z', 'pressure_x', 'pressure_y', 'pressure_z',
              'viscous_x', 'viscous_y', 'viscous_z']
    #restart at the half-way time: second directory starts there and overlaps one sample
    half = len(t)//2
    post = case / 'postProcessing'
    _dat(post / 'force_piston' / '0' / 'force.dat', header, forceRows[:half + 5], '# Force')
    _dat(post / 'force_piston' / ('%.12g' % t[half]) / 'force.dat', header, forceRows[half:], '# Force')

    #gas: V = V0 + V_AMP sin, p = p0 + P_AMP cos -> closed p-V loop of area pi*P_AMP*V_AMP
    volume = 1e-3 + V_AMP*np.sin(w*t)
    p = 1e5 + P_AMP*np.cos(w*t)
    mass = np.full_like(t, 1.2e-3)
    rho = mass/volume
    _dat(post / 'gasAvg' / '0' / 'volFieldValue.dat', ['Time', 'volAverage(p)', 'volAverage(T)', 'volAverage(rho)'],
         np.column_stack([t, p, 0*t + 300, rho]))
    _dat(post / 'gasMass' / '0' / 'volFieldValue.dat', ['Time', 'volIntegrate(rho)'], np.column_stack([t, mass]))
    _dat(post / 'p_WALL-chamber_crown' / '0' / 'surfaceFieldValue.dat', ['Time', 'areaAverage(p)'],
         np.column_stack([t, p]))
    heat = post / 'wallHeatFlux' / '0' / 'wallHeatFlux.dat'
    heat.parent.mkdir(parents=True)
    lines = ['# Wall heat-flux', '# Time  patch  min  max  integral']
    for a in t:
        lines.append('%.12g\tWALL-chamber_hot\t1\t2\t150' % (a))
        lines.append('%.12g\tWALL-chamber_side\t1\t2\t-20' % (a))
    heat.write_text('\n'.join(lines) + '\n')
    return case


#----- summary

def test_summary_values(tmp_path):
    case = makeCase(tmp_path)
    s = postInternal.buildSummary(str(case), avgCycles=1)
    assert s['JOB'] == 'JOB01' and s['NAME'] == 'run01' and s['DESCRIPTION'] == 'synthetic test'
    assert s['CELL_COUNT'] == 123456
    assert s['MESH_TIME'] == pytest.approx(1800/3600.0, abs=1e-4)
    #both solver segments count, the start date is the earliest one
    assert s['SOLVE_TIME'] == pytest.approx(2.0, abs=1e-4)
    assert s['RUN_DATE'] == '2026-11-18 11:00'
    assert s['COMPLETION_DATE'] != '' and s['FINISHED'] == 'yes'
    assert s['CYCLES_DONE'] == 2 and s['AVG_CYCLES'] == 1
    #damper: work by the gas on the piston per cycle = -DAMP*AMP^2*w^2*T/2
    w = 2*math.pi*FREQ
    work = -DAMP*AMP**2*w**2/(2*FREQ)
    assert s['WORK_piston'] == pytest.approx(work, rel=2e-3)
    assert s['AVG_ENERGY'] == pytest.approx(work, rel=2e-3)
    assert s['AVG_POWER'] == pytest.approx(work*FREQ, rel=2e-3)
    assert s['PV_WORK'] == pytest.approx(math.pi*P_AMP*V_AMP, rel=2e-3)
    assert s['MASS_DRIFT'] == pytest.approx(0.0, abs=1e-12)
    assert s['P_MEAN'] == pytest.approx(1e5, rel=1e-4)
    assert s['P_WALL-chamber_crown_AMP'] == pytest.approx(P_AMP, rel=1e-3)
    assert s['HEAT_hotEnd'] == pytest.approx(150.0)
    assert s['HEAT_WALL-chamber_default'] == pytest.approx(-20.0)
    assert s['BC_hotEnd'] == 'fixed 600' and s['TDC_CLEARANCE_piston'] == '0.002'


def test_summary_no_complete_cycle(tmp_path):
    #partial cycle (< 1 complete cycle): still calculates results over the available time span
    case = makeCase(tmp_path, cycles=0.5)
    s = postInternal.buildSummary(str(case))
    w = 2*math.pi*FREQ
    halfWork = -DAMP*AMP**2*w**2/(4*FREQ)
    assert s['CYCLES_DONE'] == 0 and s['AVG_CYCLES'] == pytest.approx(0.5, rel=1e-2)
    assert s['AVG_ENERGY'] == pytest.approx(halfWork, rel=2e-3)
    assert s['AVG_POWER'] == pytest.approx(halfWork/(0.5/FREQ), rel=2e-3)
    assert s['T_MEAN'] == pytest.approx(300.0, rel=1e-3)
    assert s['HEAT_hotEnd'] == pytest.approx(150.0, rel=1e-3)

    #truly empty run (no gasAvg data): results remain empty without crashing
    emptyCase = tmp_path / 'JOB01' / 'CASES' / 'empty01'
    emptyCase.mkdir(parents=True)
    (emptyCase / 'fullCaseSetupDict').write_text(SETUP)
    se = postInternal.buildSummary(str(emptyCase))
    assert se['CYCLES_DONE'] == 0 and se['AVG_CYCLES'] == 0 and se['AVG_ENERGY'] == '' and se['AVG_POWER'] == ''


def test_summary_partial_cycle_crank_drive(tmp_path):
    #crank drive stopped before 1 full turn still reports energy, power, and mean speed
    case = tmp_path / 'JOB01' / 'CASES' / 'crankPartial'
    (case / 'constant').mkdir(parents=True)
    (case / 'fullCaseSetupDict').write_text(SETUP + '\n[MESH_MOTION]\nDRIVE = crank\nLOAD = generator\nINERTIA = 0.02\n')
    (case / 'constant' / 'dynamicMeshDict').write_text('crank\n{\n        theta0          0;   //deg\n}\n')
    t = np.linspace(0.0, 0.05, 1001)[1:]
    w = 2*math.pi*FREQ
    theta = np.degrees(w*t)
    omega = np.full_like(t, w)
    B = 0.5
    torque = np.full_like(t, B)
    rows = np.column_stack([t, theta, omega, torque, 0.01*omega, 0.009*omega**2, 10*torque, torque])
    header = ['Time', 'theta', 'omega', 'torqueGas', 'torqueLoad', 'powerElec', 'F_piston', 'T_piston']
    _dat(case / 'postProcessing' / 'crank' / '0' / 'crank.dat', header, rows, '# crank')
    s = postInternal.buildSummary(str(case), avgCycles=1)
    assert s['CYCLES_DONE'] == 0 and s['AVG_CYCLES'] == pytest.approx(0.5, rel=2e-2)
    assert s['AVG_ENERGY'] == pytest.approx(B*math.pi, rel=2e-2)
    assert s['AVG_POWER'] == pytest.approx(B*w, rel=2e-2)
    assert s['FREQ_MEAN'] == pytest.approx(FREQ, rel=1e-2)


def test_summary_cycle_ends_half_step_early(tmp_path):
    #OpenFOAM's Time::end() stops up to 0.5*deltaT before endTime (e.g. 0.239969 s at 4.167 Hz)
    dt = (1.0/FREQ)/4000.0
    case = makeCase(tmp_path, cycles=1.0 - 0.5*dt*FREQ)
    s = postInternal.buildSummary(str(case), avgCycles=1)
    assert s['CYCLES_DONE'] == 1 and s['AVG_CYCLES'] == 1
    w = 2*math.pi*FREQ
    work = -DAMP*AMP**2*w**2/(2*FREQ)
    assert s['AVG_ENERGY'] == pytest.approx(work, rel=2e-3)
    series = postInternal.cycleSeries(str(case))
    assert list(series['cycle']) == [1]
    assert len(postInternal.pvLoops(str(case))) == 1


def test_completed_cycles_tolerance():
    #reproduce 0.239969129492384 s at 4.167 Hz even when the last steps are tiny (1e-6 s < 1.17e-5 s gap)
    t = np.array([0.239965, 0.239966, 0.239967, 0.239968, 0.239969129492384])
    gasAvg = np.column_stack([t, np.ones_like(t)])
    assert postInternal.completedCycles(4.167, gasAvg) == 1
    #genuinely incomplete cycle (0.99 cycles) is not rounded up
    tShort = np.linspace(0.0, 0.99/4.167, 4001)[1:]
    assert postInternal.completedCycles(4.167, np.column_stack([tShort, np.ones_like(tShort)])) == 0
    #crank drive slightly short of 360 deg
    theta = np.arange(0.2, 359.9 + 1e-12, 0.2)
    crank = np.column_stack([np.linspace(0.0, 0.1, len(theta)), theta])
    assert postInternal.completedCycles(10.0, None, crank, 0.0) == 1


def test_summary_csv_round_trip(tmp_path):
    case = makeCase(tmp_path)
    s = postInternal.buildSummary(str(case))
    postInternal.writeSummary(s, str(case))
    back = postInternal.readSummary(str(case))
    assert back['CELL_COUNT'] == 123456 and isinstance(back['AVG_POWER'], float)
    assert back['NAME'] == 'run01' and list(back)[:3] == ['JOB', 'NAME', 'DESCRIPTION']


#crank drive: speeding up from 10 Hz, piston torque B + A sin(theta), generator c*omega
CRANK = {'theta0': 30.0, 'w0': 2*math.pi*FREQ, 'alpha': 2*math.pi*5.0, 'A': 3.0, 'B': 0.5, 'c': 0.01}


def makeCrankCase(tmp_path):
    case = tmp_path / 'JOB01' / 'CASES' / 'crank01'
    (case / 'constant').mkdir(parents=True)
    (case / 'fullCaseSetupDict').write_text(SETUP + '\n[MESH_MOTION]\nDRIVE = crank\nLOAD = generator\nINERTIA = 0.02\n')
    (case / 'constant' / 'dynamicMeshDict').write_text('crank\n{\n        theta0          30;   //deg\n}\n')
    theta0, w0, alpha, A, B, c = (CRANK[k] for k in ['theta0', 'w0', 'alpha', 'A', 'B', 'c'])
    t = np.linspace(0.0, 0.33, 20001)[1:]
    theta = theta0 + np.degrees(w0*t + 0.5*alpha*t**2)
    omega = w0 + alpha*t
    torque = B + A*np.sin(np.radians(theta))
    rows = np.column_stack([t, theta, omega, torque, c*omega, 0.9*c*omega**2, 10*torque, torque])
    header = ['Time', 'theta', 'omega', 'torqueGas', 'torqueLoad', 'powerElec', 'F_piston', 'T_piston']
    half = len(t)//2
    post = case / 'postProcessing' / 'crank'
    _dat(post / '0' / 'crank.dat', header, rows[:half + 3], '# crank')
    _dat(post / ('%.12g' % t[half]) / 'crank.dat', header, rows[half:], '# crank')
    return case


def test_summary_crank_drive(tmp_path):
    case = makeCrankCase(tmp_path)
    w0, alpha, A, B, c = CRANK['w0'], CRANK['alpha'], CRANK['A'], CRANK['B'], CRANK['c']
    s = postInternal.buildSummary(str(case), avgCycles=1)
    #revolutions in 0.33 s: (w0 t + alpha t^2/2)/(2 pi) = 3.57
    assert s['DRIVE'] == 'crank' and s['LOAD'] == 'generator' and s['CYCLES_DONE'] == 3
    assert s['WORK_piston'] == pytest.approx(2*math.pi*B, rel=1e-4)
    assert s['AVG_ENERGY'] == pytest.approx(2*math.pi*B, rel=1e-4)
    assert s['FORCE_Z_AMP_piston'] == pytest.approx(10*A, rel=1e-3)
    #third cycle: phase 4 pi .. 6 pi
    tc = [(-w0 + math.sqrt(w0**2 + 2*alpha*a))/alpha for a in (4*math.pi, 6*math.pi)]
    assert s['FREQ_MEAN'] == pytest.approx(1/(tc[1] - tc[0]), rel=1e-4)
    assert s['AVG_POWER'] == pytest.approx(2*math.pi*B/(tc[1] - tc[0]), rel=1e-4)
    assert s['FREQ_MIN'] == pytest.approx((w0 + alpha*tc[0])/(2*math.pi), rel=1e-3)
    assert s['FREQ_MAX'] == pytest.approx((w0 + alpha*tc[1])/(2*math.pi), rel=1e-3)
    assert s['FREQ_CHANGE'] > 0
    assert s['TORQUE_GAS_MEAN'] == pytest.approx(B, rel=1e-3)
    wMeanSq = (((w0 + alpha*tc[1])**3 - (w0 + alpha*tc[0])**3)/(3*alpha))/(tc[1] - tc[0])
    assert s['POWER_ELEC'] == pytest.approx(0.9*c*wMeanSq, rel=1e-4)
    assert s['POWER_LOAD'] == pytest.approx(c*wMeanSq, rel=1e-4)


def test_crank_theta0_remeshing(tmp_path):
    #remeshing: constant/dynamicMeshDict is the last segment's (its own theta0), the run's start angle is in seg01's
    case = makeCrankCase(tmp_path)
    (case / 'constant' / 'dynamicMeshDict.seg01').write_text('crank\n{\n        theta0          30;   //deg\n}\n')
    (case / 'constant' / 'dynamicMeshDict').write_text('crank\n{\n        theta0          300;   //deg\n}\n')
    names, crank, theta0 = postInternal.readCrank(str(case), str(case / 'postProcessing'))
    assert theta0 == 30.0
    s = postInternal.buildSummary(str(case), avgCycles=1)
    assert s['CYCLES_DONE'] == 3 and s['WORK_piston'] == pytest.approx(2*math.pi*CRANK['B'], rel=1e-4)


#----- plots

def test_cycle_series_and_plots(tmp_path):
    case = makeCase(tmp_path)
    series = postInternal.cycleSeries(str(case))
    #every cycle of the damper does the same work, as WORK_piston in the summary
    w = 2*math.pi*FREQ
    work = -DAMP*AMP**2*w**2/(2*FREQ)
    assert list(series['cycle']) == [1, 2]
    assert series['work']['piston'] == pytest.approx([work, work], rel=2e-3)
    assert series['T'] == pytest.approx([300.0, 300.0])
    assert series['massDrift'] == pytest.approx([0.0, 0.0], abs=1e-12)
    #heat per cycle = mean heat rate / FREQ
    assert series['heat']['hotEnd'] == pytest.approx([15.0, 15.0], rel=1e-3)
    assert series['heat']['WALL-chamber_default'] == pytest.approx([-2.0, -2.0], rel=1e-3)
    assert 'freq' not in series
    #p-V: one closed loop per cycle, area pi*P_AMP*V_AMP
    loops = postInternal.pvLoops(str(case), nLoops=3)
    assert [loop[0] for loop in loops] == [1, 2]
    assert postInternal.integrate(loops[-1][1], loops[-1][2]) == pytest.approx(math.pi*P_AMP*V_AMP, rel=2e-3)
    written = postInternal.writePlots(str(case))
    assert sorted(os.path.basename(p) for p in written) == ['cycleConvergence.png', 'pV.png']
    assert (case / 'pV.png').stat().st_size > 1000 and (case / 'cycleConvergence.png').stat().st_size > 1000


def test_pv_data_crown(tmp_path):
    #the piston table follows the gas volume: its crown p_ function object is used, loop area pi*P_AMP*V_AMP
    case = makeCase(tmp_path, cycles=2.5)
    data = postInternal.pvData(str(case), nLoops=3)
    assert data['theta0'] == 0.0 and 'piston' in data['crown'] and 'crown' in data['crown']
    assert [c['cycle'] for c in data['cycles']] == [1, 2, 3]
    assert [c['closed'] for c in data['cycles']] == [True, True, False]
    full = data['cycles'][1]
    assert postInternal.integrate(full['volume'], full['pCrown']) == pytest.approx(math.pi*P_AMP*V_AMP, rel=2e-3)
    assert full['angle'][0] == pytest.approx(0.0, abs=0.5) and full['angle'][-1] == pytest.approx(360.0, abs=0.5)
    #a body that does not change the gas volume: no crown, volume-averaged p only
    (case / 'constant' / 'tables' / 'pistonTable').write_text('FoamFile { class scalarVectorTable; }\n2\n(\n(0 (0 0 0))\n(1 (0 0 0))\n)\n')
    assert postInternal.pvData(str(case))['crown'] is None


def test_cycle_series_crank_drive(tmp_path):
    case = makeCrankCase(tmp_path)
    series = postInternal.cycleSeries(str(case))
    w0, alpha = CRANK['w0'], CRANK['alpha']
    #work per cycle = integral of the torque over one turn = 2 pi B, speed per cycle from the cycle times
    assert series['work']['piston'] == pytest.approx([2*math.pi*CRANK['B']]*3, rel=1e-4)
    tc = [(-w0 + math.sqrt(w0**2 + 2*alpha*a))/alpha for a in (0.0, 2*math.pi, 4*math.pi, 6*math.pi)]
    assert series['freq'] == pytest.approx(1/np.diff(tc), rel=1e-4)
    #no gas output in this log: only the convergence plot, with work and speed
    assert postInternal.pvLoops(str(case)) == []
    written = postInternal.writePlots(str(case))
    assert [os.path.basename(p) for p in written] == ['cycleConvergence.png']


def test_not_internal_case(tmp_path):
    (tmp_path / 'fullCaseSetupDict').write_text('[TITLES]\nCASENAME = x\n')
    with pytest.raises(SystemExit):
        postInternal.readCaseSetup(str(tmp_path))


#----- gsheet update logic

def test_plan_empty_sheet_writes_fixed_header():
    headers, row, updates, added = gsheetInternal.planUpdate([], [], {'JOB': 'J', 'NAME': 'a', 'AVG_POWER': 5.0, 'X_NEW': 1})
    assert headers[:len(postInternal.FIXED_KEYS)] == postInternal.FIXED_KEYS and headers[-1] == 'X_NEW'
    assert 'STATUS' in postInternal.FIXED_KEYS
    assert row is None and updates[headers.index('AVG_POWER')] == 5.0


def test_plan_existing_row_new_column_and_blanks():
    headers = ['JOB', 'NAME', 'DESCRIPTION', 'COMMENTS', 'SOLVE_TIME ', 'AVG_POWER', '']
    rows = [['J', 'a', 'old', 'my note', '1', '2'], ['J', 'b', '', '', '', '']]
    summary = {'JOB': 'J', 'NAME': 'b', 'DESCRIPTION': '', 'SOLVE_TIME': 3.5, 'AVG_POWER': float('nan'),
               'P_crown_AMP': 1200.0, 'COMMENTS': 'ignored'}
    new, row, updates, added = gsheetInternal.planUpdate(headers, rows, summary)
    assert row == 3 and added == ['P_crown_AMP']
    #existing run overwritten: trailing-space header still matches, empty and nan clear the old cells, COMMENTS untouched
    assert updates == {1: 'b', 0: 'J', 2: '', 4: 3.5, 5: '', 6: 1200.0}
    #--keepEmpty: old values stay where the new one is empty
    new, row, updates, added = gsheetInternal.planUpdate(headers, rows, summary, keepEmpty=True)
    assert updates == {1: 'b', 0: 'J', 4: 3.5, 6: 1200.0}
    new, row, updates, added = gsheetInternal.planUpdate(headers, rows, summary, comment='rerun')
    assert updates[3] == 'rerun'


class FakeWorksheet:
    #enough of a gspread worksheet for pushSummary
    def __init__(self, values):
        self.values = [list(r) for r in values]
        self.title = 'runs'
        self.col_count, self.row_count = 26, 100

    def get_all_values(self):
        return [list(r) for r in self.values]

    def add_cols(self, n):
        self.col_count += n

    def add_rows(self, n):
        self.row_count += n

    def batch_update(self, batch, value_input_option='RAW'):
        import re
        for item in batch:
            m = re.match(r'([A-Z]+)(\d+)', item['range'])
            col = 0
            for ch in m.group(1):
                col = col*26 + ord(ch) - 64
            row = int(m.group(2))
            for k, value in enumerate(item['values'][0]):
                while len(self.values) < row:
                    self.values.append([])
                line = self.values[row - 1]
                while len(line) < col + k:
                    line.append('')
                line[col - 1 + k] = value


def test_push_appends_then_updates():
    ws = FakeWorksheet([['JOB', 'NAME', 'AVG_POWER'], ['J', 'a', 1.0]])
    gsheetInternal.pushSummary(ws, {'JOB': 'J', 'NAME': 'b', 'AVG_POWER': 2.0, 'CYCLES_DONE': 3})
    assert ws.values[0] == ['JOB', 'NAME', 'AVG_POWER', 'CYCLES_DONE']
    assert ws.values[2] == ['J', 'b', 2.0, 3]
    gsheetInternal.pushSummary(ws, {'JOB': 'J', 'NAME': 'a', 'AVG_POWER': 9.0})
    assert ws.values[1][:3] == ['J', 'a', 9.0] and len(ws.values) == 3


def test_status_push_without_summary_and_preserves_columns(tmp_path, monkeypatch):
    case = tmp_path / 'JOB02' / 'CASES' / 'run03'
    case.mkdir(parents=True)
    (case / 'fullCaseSetupDict').write_text('[TITLES]\nCASEDESCRP = stage test\n')
    ws = FakeWorksheet([])
    monkeypatch.setattr(gsheetInternal, 'getSettings', lambda *a, **kw: {'sheetID': 'x', 'worksheet': '', 'credentials': 'k'})
    monkeypatch.setattr(gsheetInternal, 'openWorksheet', lambda s: ws)
    #meshing stage before summary.csv exists creates the row with STATUS
    gsheetInternal.main([str(case), '--status', 'Meshing'])
    headers = ws.values[0]
    row = ws.values[1]
    assert row[headers.index('JOB')] == 'JOB02'
    assert row[headers.index('NAME')] == 'run03'
    assert row[headers.index('DESCRIPTION')] == 'stage test'
    assert row[headers.index('STATUS')] == 'Meshing'
    #existing metrics and comments are preserved when status updates
    row.extend([''] * (len(headers) - len(row)))
    row[headers.index('COMMENTS')] = 'keep me'
    row[headers.index('AVG_POWER')] = 42.5
    gsheetInternal.main([str(case), '--status', 'Solving'])
    assert ws.values[1][headers.index('STATUS')] == 'Solving'
    assert ws.values[1][headers.index('COMMENTS')] == 'keep me'
    assert ws.values[1][headers.index('AVG_POWER')] == 42.5
    gsheetInternal.main([str(case), '--status', 'Post-processing'])
    assert ws.values[1][headers.index('STATUS')] == 'Post-processing'
    assert len(ws.values) == 2


#----- steady through-flow

STEADY_SETUP = """[TITLES]
CASENAME = pipe01
CASEDESCRP = steady pipe

[GLOBAL_CONTROL]
N_ITER = 300

[GLOBAL_SIM_CONTROL]
SOLVER = rhoSimpleFoam
TURB_MODEL = kOmegaSST

[GLOBAL_MATERIAL]
GAS = air
CHARGE_PRESSURE = 1e5
INIT_T = 300

[SETUP_INFO]
TOOL = internal
VERSION = 5.0.0-dev
FLOW = compressible
STEADY = yes
RHO_REF = 1.161

[BC_GROUPS_RESOLVED]
pIn = WALL-pipe_inletA WALL-pipe_inletB
pOut = WALL-pipe_outlet
pWall = WALL-pipe_wall

[BC_GROUP_KINDS]
pIn = inlet massFlow 0.03
pOut = outlet staticPressure 100000
pWall = wall
"""


def makeSteadyCase(root):
    case = root / 'JOB02' / 'CASES' / 'pipe01'
    case.mkdir(parents=True)
    (case / 'fullCaseSetupDict').write_text(STEADY_SETUP)
    post = case / 'postProcessing'
    it = np.arange(1, 301, dtype=float)
    _dat(post / 'gasAvg' / '0' / 'volFieldValue.dat', ['Time', 'volAverage(p)', 'volAverage(T)', 'volAverage(rho)'],
         np.column_stack([it, 0*it + 1.0001e5, 0*it + 450, 0*it + 0.8]))
    #two inlet patches (0.02 and 0.01 kg/s in, phi < 0), areas 1 and 3, p 100010 and 100006, T 600 and 500
    for patch, flux, area, p, T in [('inletA', -0.02, 1.0, 100010.0, 600.0), ('inletB', -0.01, 3.0, 100006.0, 500.0),
                                    ('outlet', 0.03, 2.0, 100000.0, 400.0)]:
        _dat(post / ('flow_WALL-pipe_%s' % (patch)) / '0' / 'surfaceFieldValue.dat', ['Time', 'sum(phi)'],
             np.column_stack([it, 0*it + flux]), '# Region type : patch\n# Area        : %g' % (area))
        _dat(post / ('avg_WALL-pipe_%s' % (patch)) / '0' / 'surfaceFieldValue.dat',
             ['Time', 'areaAverage(p)', 'areaAverage(T)'], np.column_stack([it, 0*it + p, 0*it + T]),
             '# Region type : patch\n# Area        : %g' % (area))
    heat = post / 'wallHeatFlux' / '0' / 'wallHeatFlux.dat'
    heat.parent.mkdir(parents=True)
    heat.write_text('# Wall heat-flux\n# Time  patch  min  max  integral\n'
                    + ''.join('%g\tWALL-pipe_wall\t1\t2\t-300\n' % (a) for a in it))
    #solverInfo has text columns (solver names, converged flags)
    res = post / 'residuals' / '0' / 'solverInfo.dat'
    res.parent.mkdir(parents=True)
    res.write_text('# Solver information\n# Time\tp_solver\tp_initial\tp_final\tp_iters\tp_converged\n'
                   + ''.join('%g\tGAMG\t%g\t1e-9\t3\tfalse\n' % (a, 10.0**(-a/60.0)) for a in it))
    return case


def test_summary_steady_flow(tmp_path):
    case = makeSteadyCase(tmp_path)
    s = postInternal.buildSummary(str(case), avgIters=50)
    assert s['END_ITER'] == 300 and s['AVG_ITERS'] == 50 and 'CYCLES_DONE' not in s
    assert s['MDOT_pIn'] == pytest.approx(0.03) and s['MDOT_pOut'] == pytest.approx(-0.03)
    assert s['MDOT_IMBALANCE'] == pytest.approx(0.0, abs=1e-12)
    #area-weighted over the inlet patches: (1*100010 + 3*100006)/4, (1*600 + 3*500)/4
    assert s['P_pIn'] == pytest.approx(100007.0) and s['T_pIn'] == pytest.approx(525.0)
    assert s['P_DROP'] == pytest.approx(7.0) and s['T_pOut'] == pytest.approx(400.0)
    assert s['HEAT_pWall'] == pytest.approx(-300.0) and s['T_MEAN'] == pytest.approx(450.0)
    series = postInternal.flowSeries(str(case))
    assert series['residuals']['p'][0] == pytest.approx(10.0**(-1/60.0))
    assert [os.path.basename(p) for p in postInternal.writePlots(str(case))] == ['flowConvergence.png']


def test_summary_transient_not_cyclic(tmp_path):
    #END_TIME run (transient through-flow, CYCLIC no): averages over the last 10 % of the run (or --avgTime), no cycles
    case = makeSteadyCase(tmp_path)
    setup = (case / 'fullCaseSetupDict').read_text().replace('STEADY = yes', 'STEADY = no\nCYCLIC = no')
    (case / 'fullCaseSetupDict').write_text(setup.replace('[GLOBAL_CONTROL]', '[GLOBAL_CONTROL]\nEND_TIME = 300'))
    s = postInternal.buildSummary(str(case))
    assert 'CYCLES_DONE' not in s and 'END_ITER' not in s
    assert s['END_TIME'] == 300 and s['END_TIME_SET'] == '300' and s['AVG_TIME'] == pytest.approx(30.0)
    assert s['MDOT_pIn'] == pytest.approx(0.03) and s['P_DROP'] == pytest.approx(7.0)
    assert postInternal.buildSummary(str(case), avgTime=100.0)['AVG_TIME'] == pytest.approx(100.0)
    assert [os.path.basename(p) for p in postInternal.writePlots(str(case))] == ['flowConvergence.png']


def test_flow_units_incompressible():
    import configparser
    config = configparser.ConfigParser()
    config.optionxform = str
    config.read_string('[SETUP_INFO]\nRHO_REF = 1.2\n[GLOBAL_MATERIAL]\nCHARGE_PRESSURE = 1e5\n')
    assert postInternal.flowUnits(config, False) == ('MDOT', 1.2, 1.2, 1e5)
    assert postInternal.flowUnits(config, True) == ('MDOT', 1.0, 1.0, 0.0)
    config.remove_option('SETUP_INFO', 'RHO_REF')
    assert postInternal.flowUnits(config, False)[0] == 'VOLUME_FLOW'


def test_gsheet_settings_order(tmp_path, monkeypatch):
    #arguments > environment > config file, --config must exist
    for key in ['INTERNAL_GSHEET_ID', 'INTERNAL_GSHEET_WORKSHEET', 'INTERNAL_GSHEET_CREDENTIALS']:
        monkeypatch.delenv(key, raising=False)
    config = tmp_path / 'my.ini'
    config.write_text('[gsheet]\nsheetID = fromFile\nworksheet = runs\ncredentials = %s\n' % (tmp_path / 'key.json'))
    s = gsheetInternal.getSettings(configFile=str(config))
    assert s['sheetID'] == 'fromFile' and s['worksheet'] == 'runs' and s['credentials'] == str(tmp_path / 'key.json')
    monkeypatch.setenv('INTERNAL_GSHEET_ID', 'fromEnv')
    assert gsheetInternal.getSettings(configFile=str(config))['sheetID'] == 'fromEnv'
    assert gsheetInternal.getSettings('fromArg', configFile=str(config))['sheetID'] == 'fromArg'
    with pytest.raises(SystemExit):
        gsheetInternal.getSettings(configFile=str(tmp_path / 'missing.ini'))
    monkeypatch.delenv('INTERNAL_GSHEET_ID')
    monkeypatch.setenv('HOME', str(tmp_path))
    monkeypatch.setenv('USERPROFILE', str(tmp_path))
    with pytest.raises(SystemExit):
        gsheetInternal.getSettings()


def test_gsheet_id_cleanup(tmp_path, monkeypatch):
    #quotes, spaces and a pasted full URL all give the bare id
    sheet = '1AbC-dEf_123'
    for value in [sheet, '"%s"' % (sheet), " '%s' " % (sheet),
                  'https://docs.google.com/spreadsheets/d/%s/edit#gid=0' % (sheet)]:
        assert gsheetInternal.cleanSheetId(value) == sheet
    for key in ['INTERNAL_GSHEET_ID', 'INTERNAL_GSHEET_WORKSHEET', 'INTERNAL_GSHEET_CREDENTIALS']:
        monkeypatch.delenv(key, raising=False)
    config = tmp_path / 'g.ini'
    config.write_text('[gsheet]\nSheetId = "https://docs.google.com/spreadsheets/d/%s/edit"\nworksheet = "runs"\n' % (sheet))
    s = gsheetInternal.getSettings(configFile=str(config))
    assert s['sheetID'] == sheet and s['worksheet'] == 'runs'


#----- copy back to Drive (in-memory fake of the Drive API)

import copyBackInternal


class FakeRequest:
    def __init__(self, result):
        self.result = result

    def execute(self):
        return self.result


class FakeFiles:
    #folders and files by id: {id: {name, parent, mimeType, md5Checksum}}
    def __init__(self, root):
        self.items = {root: {'name': 'root', 'parent': None, 'mimeType': copyBackInternal.FOLDER_TYPE}}
        self.uploads = []
        self.count = 0

    def list(self, q, fields, pageSize, pageToken, includeItemsFromAllDrives, supportsAllDrives):
        parent = re.match(r"'([^']+)' in parents", q).group(1)
        files = [dict(item, id=i) for i, item in self.items.items() if item['parent'] == parent]
        return FakeRequest({'files': files})

    def create(self, body, fields, supportsAllDrives, media_body=None):
        self.count += 1
        newId = 'id%d' % (self.count)
        item = {'name': body['name'], 'parent': body['parents'][0], 'mimeType': body.get('mimeType', 'file')}
        if media_body is not None:
            item['md5Checksum'] = copyBackInternal.md5(media_body.path)
            self.uploads.append(('create', body['name']))
        self.items[newId] = item
        return FakeRequest({'id': newId})

    def update(self, fileId, media_body, supportsAllDrives):
        self.items[fileId]['md5Checksum'] = copyBackInternal.md5(media_body.path)
        self.uploads.append(('update', self.items[fileId]['name']))
        return FakeRequest({'id': fileId})


class FakeMedia:
    def __init__(self, path, resumable=False):
        self.path = path


def _fakeDrive(monkeypatch, root='ROOT'):
    import types
    drive = copyBackInternal.Drive.__new__(copyBackInternal.Drive)
    files = FakeFiles(root)
    drive.service = types.SimpleNamespace(files=lambda: files)
    drive.root, drive.listings, drive.email = root, {}, 'sa@example.iam.gserviceaccount.com'
    fakeHttp = types.ModuleType('googleapiclient.http')
    fakeHttp.MediaFileUpload = FakeMedia
    monkeypatch.setitem(sys.modules, 'googleapiclient', types.ModuleType('googleapiclient'))
    monkeypatch.setitem(sys.modules, 'googleapiclient.http', fakeHttp)
    return drive, files


def test_copy_back_files_and_ids(tmp_path):
    case = tmp_path / 'JOB9' / 'CASES' / '007'
    (case / 'postProcessing' / 'gasAvg' / '0').mkdir(parents=True)
    (case / 'postProcessing' / 'images' / 'yMid_U').mkdir(parents=True)
    (case / 'postProcessing' / 'movies').mkdir(parents=True)
    (case / 'processor0').mkdir()
    for path in ['log.rhoPimpleFoam', '01_007_12.out', 'internalSetup', 'summary.csv', 'pV.png',
                 'postProcessing/gasAvg/0/volFieldValue.dat', 'postProcessing/images/yMid_U/007_yMid_U_00000.png',
                 'postProcessing/movies/007_yMid_U.mp4', 'processor0/big', 'constant_note.txt']:
        (case / path).write_text(path)
    files = copyBackInternal.collectFiles(str(case))
    assert 'postProcessing/gasAvg/0/volFieldValue.dat' in files and 'log.rhoPimpleFoam' in files
    assert 'postProcessing/images/yMid_U/007_yMid_U_00000.png' in files and '01_007_12.out' in files
    assert 'processor0/big' not in files and 'constant_note.txt' not in files
    assert 'postProcessing/images/yMid_U/007_yMid_U_00000.png' not in copyBackInternal.collectFiles(str(case), images=False)
    assert copyBackInternal.jobAndCase(str(case)) == ('JOB9', '007')
    assert copyBackInternal.cleanFolderId('"https://drive.google.com/drive/folders/1qX-y_z?usp=sharing"') == '1qX-y_z'
    assert copyBackInternal.planUploads({'a': '1', 'b': '2', 'c': '3'}, {'b': '2', 'c': 'x'}) == (['a'], ['c'], ['b'])


def test_copy_back_uploads_only_changes(tmp_path, monkeypatch):
    case = tmp_path / 'JOB9' / 'CASES' / '007'
    (case / 'postProcessing' / 'gasAvg' / '0').mkdir(parents=True)
    (case / 'log.rhoPimpleFoam').write_text('run 1')
    (case / 'postProcessing' / 'gasAvg' / '0' / 'volFieldValue.dat').write_text('1 2 3')
    #the system folder goes too, sub-folders included
    (case / 'system' / 'include').mkdir(parents=True)
    (case / 'system' / 'controlDict').write_text('endTime 1;')
    (case / 'system' / 'include' / 'functions').write_text('{}')
    assert copyBackInternal.collectFiles(str(case)) == ['log.rhoPimpleFoam', 'postProcessing/gasAvg/0/volFieldValue.dat',
                                                        'system/controlDict', 'system/include/functions']
    (case / 'system' / 'controlDict').unlink()
    (case / 'system' / 'include' / 'functions').unlink()
    (case / 'system' / 'include').rmdir()
    (case / 'system').rmdir()
    drive, files = _fakeDrive(monkeypatch)
    #dry run: nothing made on Drive
    assert copyBackInternal.copyCase(drive, str(case), dryRun=True) == 0 and len(files.items) == 1
    #first copy: folders JOB9/007/postProcessing/gasAvg/0 and both files
    assert copyBackInternal.copyCase(drive, str(case)) == 2
    names = sorted(item['name'] for item in files.items.values())
    assert names == sorted(['root', 'JOB9', '007', 'postProcessing', 'gasAvg', '0', 'log.rhoPimpleFoam', 'volFieldValue.dat'])
    #nothing changed: nothing uploaded; a changed log is updated in place, a new file created
    drive.listings = {}
    assert copyBackInternal.copyCase(drive, str(case)) == 0
    (case / 'log.rhoPimpleFoam').write_text('run 2')
    (case / 'summary.csv').write_text('NAME,007')
    drive.listings = {}
    files.uploads = []
    assert copyBackInternal.copyCase(drive, str(case)) == 2
    assert sorted(files.uploads) == [('create', 'summary.csv'), ('update', 'log.rhoPimpleFoam')]


def test_copy_back_parallel_uploads_and_no_duplicate_folders(tmp_path, monkeypatch):
    import threading
    import types
    case = tmp_path / 'JOB9' / 'CASES' / '008'
    imgDir = case / 'postProcessing' / 'images' / 'yMid_U'
    imgDir.mkdir(parents=True)
    for i in range(12):
        (imgDir / ('frame_%03d.png' % i)).write_text('img-%d' % i)
    (case / 'summary.csv').write_text('NAME,008')

    drive, files = _fakeDrive(monkeypatch)
    lock = threading.Lock()
    origCreate, origUpdate, origList = files.create, files.update, files.list
    threadIds = set()

    class ThreadSafeFiles:
        def list(self, *a, **kw):
            with lock:
                return origList(*a, **kw)
        def create(self, *a, **kw):
            with lock:
                threadIds.add(threading.get_ident())
                return origCreate(*a, **kw)
        def update(self, *a, **kw):
            with lock:
                threadIds.add(threading.get_ident())
                return origUpdate(*a, **kw)

    tsFiles = ThreadSafeFiles()
    servicesBuilt = []
    def _factory():
        svc = types.SimpleNamespace(files=lambda: tsFiles)
        servicesBuilt.append(svc)
        return svc

    drive.service = types.SimpleNamespace(files=lambda: tsFiles)
    drive._serviceFactory = _factory
    drive._local = threading.local()

    assert copyBackInternal.copyCase(drive, str(case), workers=4) == 13
    assert len(files.uploads) == 13
    #folders pre-created sequentially -> exactly one folder per path segment, no duplicates
    folderNames = [item['name'] for item in files.items.values() if item['mimeType'] == copyBackInternal.FOLDER_TYPE]
    assert sorted(folderNames) == sorted(['root', 'JOB9', '008', 'postProcessing', 'images', 'yMid_U'])
    assert len(servicesBuilt) >= 1
    #re-run with fresh listings sees 0 uploads needed
    drive.listings = {}
    files.uploads = []
    assert copyBackInternal.copyCase(drive, str(case), workers=4) == 0


def test_copy_back_retry_rate_limit_and_fatal_errors(monkeypatch):
    import types
    sleeps = []
    monkeypatch.setattr(copyBackInternal.time, 'sleep', lambda s: sleeps.append(s))

    class FakeHttpError(Exception):
        def __init__(self, status, message):
            super().__init__(message)
            self.resp = types.SimpleNamespace(status=status)

    #retries 429 and 403 userRateLimitExceeded, then succeeds
    attempts = {'n': 0}
    def flaky():
        attempts['n'] += 1
        if attempts['n'] == 1:
            raise FakeHttpError(429, 'Too Many Requests')
        if attempts['n'] == 2:
            raise FakeHttpError(403, 'userRateLimitExceeded')
        if attempts['n'] == 3:
            raise FakeHttpError(503, 'Backend Error')
        return 'ok'

    assert copyBackInternal._executeWithRetry(flaky, maxRetries=4, baseDelay=0.5) == 'ok'
    assert attempts['n'] == 4 and len(sleeps) == 3

    #does NOT retry fatal 403 storageQuotaExceeded or 404
    sleeps.clear()
    with pytest.raises(FakeHttpError):
        copyBackInternal._executeWithRetry(
            lambda: (_ for _ in ()).throw(FakeHttpError(403, 'storageQuotaExceeded')), maxRetries=3)
    assert sleeps == []
    with pytest.raises(FakeHttpError):
        copyBackInternal._executeWithRetry(
            lambda: (_ for _ in ()).throw(FakeHttpError(404, 'Not Found')), maxRetries=3)
    assert sleeps == []


def test_copy_back_workers_cli_arg():
    assert copyBackInternal.parseArgs([]).workers == copyBackInternal.DEFAULT_WORKERS
    assert copyBackInternal.parseArgs(['--workers', '6']).workers == 6
    import copyBackFea
    assert copyBackFea.parseArgs([]).workers == copyBackInternal.DEFAULT_WORKERS
    assert copyBackFea.parseArgs(['--workers', '2']).workers == 2


def test_settings_folder_from_environment(tmp_path, monkeypatch):
    #compute nodes without the head node's home: postScript points CASESETUP_CONFIG at a shared settings folder
    import importlib
    import copyBackInternal
    (tmp_path / 'gsheet.ini').write_text('[gsheet]\nsheetID = shared1\n')
    (tmp_path / 'drive.ini').write_text('[drive]\nfolderID = shared2\n')
    for key in ('INTERNAL_GSHEET_ID', 'INTERNAL_GSHEET_CREDENTIALS', 'INTERNAL_DRIVE_FOLDER', 'INTERNAL_DRIVE_CREDENTIALS'):
        monkeypatch.delenv(key, raising=False)
    monkeypatch.setenv('CASESETUP_CONFIG', str(tmp_path))
    try:
        g = importlib.reload(gsheetInternal).getSettings()
        d = importlib.reload(copyBackInternal).getSettings()
        assert g['sheetID'] == 'shared1' and g['credentials'] == str(tmp_path / 'internal_cfd_credentials.json')
        assert d['folderID'] == 'shared2' and d['credentials'] == str(tmp_path / 'internal_cfd_credentials.json')
    finally:
        monkeypatch.delenv('CASESETUP_CONFIG')
        importlib.reload(gsheetInternal)
        importlib.reload(copyBackInternal)


def test_copy_back_settings(tmp_path, monkeypatch):
    for key in ['INTERNAL_DRIVE_FOLDER', 'INTERNAL_DRIVE_CREDENTIALS']:
        monkeypatch.delenv(key, raising=False)
    config = tmp_path / 'drive.ini'
    config.write_text('[drive]\nfolderID = https://drive.google.com/drive/folders/ABC123\ncredentials = %s\n'
                      % (tmp_path / 'k.json'))
    s = copyBackInternal.getSettings(configFile=str(config))
    assert s['folderID'] == 'ABC123' and s['credentials'] == str(tmp_path / 'k.json')
    monkeypatch.setenv('INTERNAL_DRIVE_FOLDER', 'ENV1')
    assert copyBackInternal.getSettings(configFile=str(config))['folderID'] == 'ENV1'
    assert copyBackInternal.getSettings('ARG1', str(config))['folderID'] == 'ARG1'
    with pytest.raises(SystemExit):
        copyBackInternal.getSettings(configFile=str(tmp_path / 'missing.ini'))


def test_plan_matches_run_written_as_number():
    #the sheet stored case 003 as 3 (or with spaces / other case): still the same run, names written as text
    headers = ['JOB', 'NAME', 'AVG_POWER']
    rows = [['jobA ', '3', '1.0'], ['JobA', '004', '2.0']]
    new, row, updates, added = gsheetInternal.planUpdate(headers, rows, {'JOB': 'JobA', 'NAME': '003', 'AVG_POWER': 5.0})
    assert row == 2 and updates == {0: 'JobA', 1: '003', 2: 5.0}
    new, row, updates, added = gsheetInternal.planUpdate(headers, rows, {'JOB': 'JobA', 'NAME': '005', 'AVG_POWER': 5.0})
    assert row is None


def test_read_summary_keeps_names_as_text(tmp_path):
    (tmp_path / 'summary.csv').write_text('JOB,0042\nNAME,003\nCELL_COUNT,123\nAVG_POWER,1.5\n')
    s = postInternal.readSummary(str(tmp_path))
    assert s['JOB'] == '0042' and s['NAME'] == '003' and s['CELL_COUNT'] == 123 and s['AVG_POWER'] == 1.5


def test_solver_quality_from_logs(tmp_path):
    #Courant number per step (printed before "Time = ") and the final p solve per step hitting the iteration cap,
    #over the averaging window only, across restarted logs
    def step(t, co, pIters):
        lines = ['Courant Number mean: 0.01 max: %g' % (co), 'deltaT = 1e-05', 'Time = %g' % (t), '',
                 'PIMPLE: iteration 1']
        lines += ['GAMG:  Solving for p, Initial residual = 0.1, Final residual = 1e-09, No Iterations %d' % (n)
                  for n in pIters]
        return lines + ['ExecutionTime = 1 s  ClockTime = 1 s', '']
    (tmp_path / 'log.rhoPimpleFoam.1').write_text('\n'.join(step(0.1, 5.0, [3, 100]) + step(0.2, 0.5, [2, 20])))
    (tmp_path / 'log.rhoPimpleFoam').write_text('\n'.join(step(0.3, 2.0, [4, 100]) + step(0.4, 0.8, [1, 30])))
    logs = postInternal.solverLogs(str(tmp_path), 'rhoPimpleFoam')
    coMax, above, capped, n = postInternal.solverQuality(logs, 0.15, 0.4, 100)
    #steps 0.2, 0.3, 0.4: Co 0.5, 2, 0.8 and final p iterations 20, 100, 30
    assert n == 3 and coMax == 2.0
    assert above == pytest.approx(1/3) and capped == pytest.approx(1/3)
    assert postInternal.solverQuality(logs, 1.0, 2.0, 100) == (None, None, None, 0)


def gasSpring(case, exponent):
    #helium gas spring p V^n = const through V0 = 1 L at 300 K: n = 1 isothermal at the fixed wall T (600 K here)
    R, cp = 8314.46/4.003, 5193.0
    (case / 'constant' / 'thermophysicalProperties').write_text(
        'mixture { specie { molWeight 4.003; } thermodynamics { Cp 5193; Hf 0; } }\n')
    w = 2*math.pi*FREQ
    t = np.linspace(0.0, 2.0/FREQ, 4001)[1:]
    volume = 1e-3*(1.0 + 0.3*np.sin(w*t))
    mass = np.full_like(t, 1e-3)
    p = mass[0]*R*600.0/1e-3*(1e-3/volume)**exponent
    rho = mass/volume
    post = case / 'postProcessing'
    _dat(post / 'gasAvg' / '0' / 'volFieldValue.dat', ['Time', 'volAverage(p)', 'volAverage(T)', 'volAverage(rho)'],
         np.column_stack([t, p, p/(rho*R), rho]))
    _dat(post / 'gasMass' / '0' / 'volFieldValue.dat', ['Time', 'volIntegrate(rho)'], np.column_stack([t, mass]))
    return cp/(cp - R)


def test_ideal_gas_limits(tmp_path):
    #isothermal spring: n = 1, p on the isothermal curve, no loop work, no T swing
    case = makeCase(tmp_path)
    gamma = gasSpring(case, 1.0)
    s = postInternal.buildSummary(str(case), avgCycles=1)
    assert s['GAMMA'] == pytest.approx(gamma) and gamma == pytest.approx(5.0/3.0, rel=1e-3)
    assert s['T_ISO_REF'] == 600.0
    assert s['POLY_N'] == pytest.approx(1.0, abs=1e-6)
    assert s['P_ISO_DEV_MAX'] == pytest.approx(0.0, abs=1e-9)
    assert s['PV_WORK_REL'] == pytest.approx(0.0, abs=1e-6) and s['T_SWING'] == pytest.approx(0.0, abs=1e-6)
    #adiabatic spring: n = gamma, p off the isothermal curve, T swings
    gasSpring(case, gamma)
    s = postInternal.buildSummary(str(case), avgCycles=1)
    assert s['POLY_N'] == pytest.approx(gamma, abs=1e-6)
    assert abs(s['P_ISO_DEV_MAX']) > 0.1 and s['T_SWING'] > 100.0
    assert 'pV.png' in [os.path.basename(path) for path in postInternal.writePlots(str(case))]


def test_smp_sample_summary(tmp_path):
    case = makeCase(tmp_path)
    post = case / 'postProcessing'
    #surfaceFieldValue with scalar and vector (ux uy uz), plus a restart directory
    s0 = post / 'smp_mid_areaAverage' / '0'
    s0.mkdir(parents=True)
    (s0 / 'surfaceFieldValue.dat').write_text(
        '# Time areaAverage(p) areaAverage(U)\n'
        '0.0   100.0  (1.0 2.0 3.0)\n'
        '0.05  200.0  (3.0 4.0 5.0)\n'
    )
    s1 = post / 'smp_mid_areaAverage' / '0.05'
    s1.mkdir(parents=True)
    (s1 / 'surfaceFieldValue.dat').write_text(
        '# Time areaAverage(p) areaAverage(U)\n'
        '0.05  200.0  (3.0 4.0 5.0)\n'
        '0.10  400.0  (5.0 6.0 7.0)\n'
    )
    #volFieldValue on cellZone
    v0 = post / 'smp_box_volAverage' / '0'
    v0.mkdir(parents=True)
    (v0 / 'volFieldValue.dat').write_text(
        '# Time volAverage(T)\n'
        '0.0  300.0\n'
        '0.1  500.0\n'
    )
    names, rows = postInternal.readSampleDat(str(post / 'smp_mid_areaAverage'))
    assert names == ['Time', 'areaAverage(p)', 'areaAverage(U)_X', 'areaAverage(U)_Y', 'areaAverage(U)_Z']
    assert rows.shape == (3, 5)

    res = postInternal.sampleSummary(str(post), 0.0, 0.1)
    assert res['SMP_mid_P_AREAAVERAGE'] == pytest.approx(225.0)
    assert res['SMP_mid_U_X_AREAAVERAGE'] == pytest.approx(3.0)
    assert res['SMP_mid_U_Y_AREAAVERAGE'] == pytest.approx(4.0)
    assert res['SMP_mid_U_Z_AREAAVERAGE'] == pytest.approx(5.0)
    assert res['SMP_box_T_VOLAVERAGE'] == pytest.approx(400.0)

    #integrated into buildSummary
    _dat(post / 'gasAvg' / '0' / 'volFieldValue.dat', ['Time', 'volAverage(p)', 'volAverage(T)', 'volAverage(rho)'],
         [[0.0, 1e5, 300.0, 1.0], [0.1, 1e5, 300.0, 1.0]])
    s = postInternal.buildSummary(str(case), avgCycles=1)
    assert s['SMP_mid_P_AREAAVERAGE'] == pytest.approx(225.0)
    assert s['SMP_box_T_VOLAVERAGE'] == pytest.approx(400.0)


def test_summary_extra_backend_and_dwell_metrics(tmp_path):
    case = makeCase(tmp_path)
    with open(case / 'fullCaseSetupDict', 'a') as f:
        f.write(
            '\n[CLUSTER_ENVIRONMENT]\nPOST_PARTITION = post-cpu\n'
            '\n[SUMMARY_EXTRA]\nFIN_COUNT = 24\nFIN_TYPE = pin\n'
            '\n[DWELL_POST]\n'
            'HOT_PATCHES = WALL-chamber_hot\n'
            'HOT_TB = 600\n'
            'HOT_AWET = 0.05\n'
            'HOT_SPACING = 0.002\n'
            'HOT_DWELL_WINDOW = 0 180\n'
        )
    (case / '.awsRunEnv').write_text('AWS_EST_COST_USD=42.50\n')

    t = np.linspace(0.0, 2.0 / FREQ, 4001)[1:]
    _dat(case / 'postProcessing' / 'chamberMass_hot' / '0' / 'volFieldValue.dat',
         ['Time', 'weightedVolAverage(p)', 'weightedVolAverage(T)'],
         np.column_stack([t, np.full_like(t, 1.5e5), np.full_like(t, 500.0)]))

    s = postInternal.buildSummary(str(case), avgCycles=1)
    assert s['BACKEND'] == 'aws'
    assert s['CORES'] == 4
    assert isinstance(s['EST_COST_USD'], float) and s['EST_COST_USD'] > 0
    assert s['FIN_COUNT'] == '24' and s['FIN_TYPE'] == 'pin'

    assert s['TG_DWELL_HOT'] == pytest.approx(500.0, abs=1e-6)
    assert s['P_DWELL_HOT'] == pytest.approx(1.5e5, rel=1e-6)
    assert s['T_FILM_HOT'] == pytest.approx(550.0, abs=1e-6)
    assert s['H_CFD_HOT'] == pytest.approx(30.0, rel=1e-3)
    assert s['Q_DWELL_HOT'] == pytest.approx(150.0 * (0.5 / FREQ), rel=1e-2)
    kExpected = postInternal.sutherlandConductivity(550.0, postInternal.readCaseSetup(str(case)))
    assert s['K_GAS_HOT'] == pytest.approx(kExpected, rel=1e-9)
    assert s['NU_S_HOT'] == pytest.approx(30.0 * 0.002 / kExpected, rel=1e-3)


def test_porous_flow_mass_and_velocity_summary(tmp_path):
    case = makeCase(tmp_path)
    post = case / 'postProcessing'
    t = np.array([0.0, 0.05, 0.10])
    #por_<zone> with vector U (expanded cleanly by readSampleDat)
    p0 = post / 'por_POR-regen' / '0'
    p0.mkdir(parents=True)
    (p0 / 'volFieldValue.dat').write_text(
        '# Time volAverage(p) volAverage(T) volAverage(U) volAverage(Ts_POR-regen)\n'
        '0.0   100000.0  400.0  (1.0 0.0 2.0)  500.0\n'
        '0.05  101000.0  420.0  (2.0 0.0 4.0)  510.0\n'
        '0.10  102000.0  440.0  (3.0 0.0 6.0)  520.0\n'
    )
    #net = sum(phi) (+ into zone): constant +0.02; mag = sumMag(phi): 0.10 -> in = 0.06, out = 0.04
    _dat(post / 'porFlow_POR-regen' / '0' / 'surfaceFieldValue.dat',
         ['Time', 'sum(phi)'], np.column_stack([t, [0.02, 0.02, 0.02]]))
    _dat(post / 'porFlowMag_POR-regen' / '0' / 'surfaceFieldValue.dat',
         ['Time', 'sumMag(phi)'], np.column_stack([t, [0.10, 0.10, 0.10]]))
    _dat(post / 'porGasMass_POR-regen' / '0' / 'volFieldValue.dat',
         ['Time', 'volIntegrate(rho)'], np.column_stack([t, [0.010, 0.011, 0.012]]))

    res = postInternal.porousSummary(str(post), 0.0, 0.10)
    assert res['P_MEAN_POR-regen'] == pytest.approx(101000.0)
    assert res['T_MEAN_POR-regen'] == pytest.approx(420.0)
    assert res['TS_MEAN_POR-regen'] == pytest.approx(510.0)
    assert res['U_X_MEAN_POR-regen'] == pytest.approx(2.0)
    assert res['U_Y_MEAN_POR-regen'] == pytest.approx(0.0)
    assert res['U_Z_MEAN_POR-regen'] == pytest.approx(4.0)
    assert res['FLOW_NET_POR-regen'] == pytest.approx(0.02)
    assert res['FLOW_MAG_POR-regen'] == pytest.approx(0.10)
    assert res['FLOW_IN_POR-regen'] == pytest.approx(0.06)
    assert res['FLOW_OUT_POR-regen'] == pytest.approx(0.04)
    assert res['GAS_MASS_MEAN_POR-regen'] == pytest.approx(0.011)
    assert res['GAS_MASS_DRIFT_POR-regen'] == pytest.approx(0.002)
    #dM = 0.002, int(net dt) = 0.02 * 0.10 = 0.002 -> zero mass-balance residual
    assert res['MASS_BAL_INT_NET_POR-regen'] == pytest.approx(0.002)
    assert res['MASS_BAL_RESID_POR-regen'] == pytest.approx(0.0, abs=1e-12)
    assert res['MASS_BAL_REL_POR-regen'] == pytest.approx(0.0, abs=1e-10)

    #porousFlow.png generated for porous cases
    written = postInternal.writePlots(str(case), nLoops=1)
    assert str(case / 'porousFlow.png') in written
    assert (case / 'porousFlow.png').is_file()
