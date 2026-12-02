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

#unit tests for writeCcx.py

import os
import stat
import pytest

import writeCcx


def _baseMeshInfo():
    #minimal two-part meshInfo fixture matching ccxMesh contract
    return {
        'piston': {
            'nset': 'N_piston',
            'elset': 'E_piston',
            'surfaces': {
                'PRES-top': 'S_piston_PRES_top',
                'PRES-side': 'S_piston_PRES_side',
                'FILM-skirt': 'S_piston_FILM_skirt',
                'FILM-crown': 'S_piston_FILM_crown',
                'FLUX-crown': 'S_piston_FLUX_crown',
                'FLUX-wall': 'S_piston_FLUX_wall',
                'FORC-pin': 'S_piston_FORC_pin',
                'CONT-ring': 'S_piston_CONT_ring',
                'TIE-cap': 'S_piston_TIE_cap',
                'JOINT-wrist': 'S_piston_JOINT_wrist',
                'REM-cg': 'S_piston_REM_cg',
            },
            'nsets': {
                'FIX-base': 'N_piston_FIX_base',
                'SYM-x': 'N_piston_SYM_x',
                'TEMP-cool': 'N_piston_TEMP_cool',
            },
            'nodeCount': 500,
            'elemCount': 300,
            'minSicn': 0.45,
        },
        'conrod': {
            'nset': 'N_conrod',
            'elset': 'E_conrod',
            'surfaces': {
                'CONT-ring': 'S_conrod_CONT_ring',
                'TIE-cap': 'S_conrod_TIE_cap',
                'JOINT-wrist': 'S_conrod_JOINT_wrist',
                'FIX-base': 'S_conrod_FIX_base',
            },
            'nsets': {
                'FIX-base': 'N_conrod_FIX_base',
            },
            'nodeCount': 400,
            'elemCount': 250,
            'minSicn': 0.50,
        },
    }


def _baseCfg():
    #minimal setupCore-style config dict (list-of-strings values)
    return {
        'GENERAL': {'T_REF': ['293.15']},
        'SOLVER': {
            'ANALYSIS_TYPE': ['thermomechanical'],
            'SOLVER_NAME': ['PARDISO'],
            'NLGEOM': ['true'],
            'MODAL_CHECK': ['false'],
            'MODAL_MODES': ['5'],
            'T_INITIAL': ['293.15'],
            'GRAVITY': ['0.0', '0.0', '-9.81'],
        },
        'CLUSTER': {
            'RUN_MODE': ['local'],
            'CCX_BIN': ['/usr/local/bin/ccx_2.21_MT'],
            'ENV_SETUP': ['source /opt/intel/oneapi/setvars.sh >/dev/null 2>&1'],
            'THREADS': ['16'],
        },
        'PART-piston': {'MATERIAL': ['AL6061']},
        'PART-conrod': {'MATERIAL': ['STEEL4140']},
        'FIX-base': {'TYPE': ['DISTRIBUTING'], 'DOFS': ['1', '2', '3'], 'REF_POINT': ['auto']},
        'SYM-x': {'NORMAL': ['X']},
        'FORC-pin': {
            'SOURCE': ['kinematic'],
            'COUPLING': ['DISTRIBUTING'],
            'LOAD_NAME': ['wristPin'],
            'REF_POINT': ['0.0', '0.0', '0.02'],
        },
        'PRES-top': {'SOURCE': ['cfd'], 'VALUE': ['1.0e5']},
        'PRES-side': {'SOURCE': ['manual'], 'VALUE': ['2.5e5']},
        'FILM-skirt': {'T_SINK': ['350.0'], 'H_COEFF': ['80.0']},
        'FILM-crown': {'T_SINK': ['400.0'], 'H_COEFF': ['120.0']},
        'FLUX-crown': {'VALUE': ['5000.0']},
        'FLUX-wall': {'VALUE': ['1500.0']},
        'CONT-ring': {
            'MASTER_PART': ['conrod'],
            'SLAVE_PART': ['piston'],
            'FRICTION': ['0.15'],
            'K_NORMAL': ['1.0e11'],
            'ADJUST': ['0.0005'],
        },
        'TIE-cap': {
            'MASTER_PART': ['conrod'],
            'SLAVE_PART': ['piston'],
            'POSITION_TOL': ['0.001'],
        },
        'JOINT-wrist': {
            'PART_A': ['piston'],
            'PART_B': ['conrod'],
            'JOINT_TYPE': ['REVOLUTE'],
            'AXIS': ['0.0', '1.0', '0.0'],
            'CENTER': ['0.0', '0.0', '0.02'],
            'COUPLING': ['DISTRIBUTING'],
        },
        'REM-cg': {
            'POINT': ['0.0', '0.0', '0.05'],
            'COUPLING': ['DISTRIBUTING'],
            'MASS': ['0.45'],
            'DOFS': ['1', '2'],
            'FX': ['0.0'],
            'FY': ['0.0'],
            'FZ': ['0.0'],
        },
    }


def _assertSingleDataLinePerHeader(text, keyword):
    #verifies guardrail 1: each occurrence of keyword has exactly 1 data line
    lines = [ln.strip() for ln in text.splitlines() if ln.strip() and not ln.strip().startswith('**')]
    count = 0
    for idx, ln in enumerate(lines):
        if ln.upper() == keyword.upper() or ln.upper().startswith(keyword.upper() + ','):
            count += 1
            assert idx + 1 < len(lines)
            assert not lines[idx + 1].startswith('*')
            if idx + 2 < len(lines):
                assert lines[idx + 2].startswith('*'), (
                    '%s block has >1 data line: %s' % (keyword, lines[idx + 2])
                )
    return count


def test_guardrail1_separateBlocksAndGuardrail5(tmp_path):
    cfg = _baseCfg()
    meshInfo = _baseMeshInfo()
    loadCases = [
        {
            'name': 'peakP',
            'thetaDeg': 10.0,
            'pressures': {'PRES-top': 3.2e6},
            'accelZ': 150.0,
            'pinLoads': {'wristPin': (10.0, 0.0, -2500.0)},
        }
    ]
    written = writeCcx.writeDeck(cfg, meshInfo, loadCases, outDir=str(tmp_path))
    assert len(written) == 5

    masterText = (tmp_path / 'master.inp').read_text()
    assert '*INCLUDE, INPUT=mesh.inp' in masterText
    assert '*INCLUDE, INPUT=materials.inp' in masterText
    assert '*INCLUDE, INPUT=bcs.inp' in masterText
    assert '*INCLUDE, INPUT=steps.inp' in masterText
    assert masterText.index('*INITIAL CONDITIONS, TYPE=TEMPERATURE') < masterText.index('*INCLUDE, INPUT=steps.inp')

    stepsText = (tmp_path / 'steps.inp').read_text()
    assert _assertSingleDataLinePerHeader(stepsText, '*FILM') == 2
    assert _assertSingleDataLinePerHeader(stepsText, '*DFLUX') == 2
    assert _assertSingleDataLinePerHeader(stepsText, '*DSLOAD') == 2
    assert _assertSingleDataLinePerHeader(stepsText, '*DLOAD') == 2

    assert '*HEAT TRANSFER, STEADY STATE' in stepsText
    assert ', F, ' in stepsText
    assert '*STEP, NLGEOM' in stepsText
    assert '*STATIC, SOLVER=PARDISO' in stepsText
    assert '*DLOAD, OP=NEW' in stepsText
    assert '*DSLOAD, OP=NEW' in stepsText
    assert '*CLOAD, OP=NEW' in stepsText
    assert 'GRAV,' in stepsText
    assert '-2500' in stepsText
    assert '*NODE PRINT, NSET=REF_FIX_base, TOTALS=YES' in stepsText
    assert 'RF' in stepsText


def test_guardrail2_fluxOnlyRaisesValueError(tmp_path):
    cfg = _baseCfg()
    cfg.pop('FILM-skirt')
    cfg.pop('FILM-crown')
    with pytest.raises(ValueError, match='Guardrail 2'):
        writeCcx.writeDeck(cfg, _baseMeshInfo(), [], outDir=str(tmp_path))


def test_guardrail2_mechanicalOnlySkipsThermalStep(tmp_path):
    cfg = _baseCfg()
    cfg['SOLVER']['ANALYSIS_TYPE'] = ['mechanical']
    for key in ('FILM-skirt', 'FILM-crown', 'FLUX-crown', 'FLUX-wall'):
        cfg.pop(key)
    writeCcx.writeDeck(cfg, _baseMeshInfo(), [], outDir=str(tmp_path))
    masterText = (tmp_path / 'master.inp').read_text()
    assert '*INITIAL CONDITIONS' not in masterText
    stepsText = (tmp_path / 'steps.inp').read_text()
    assert '*HEAT TRANSFER' not in stepsText
    assert '*STATIC, SOLVER=PARDISO' in stepsText


def test_guardrail3_incompleteMaterialRaisesValueError(tmp_path):
    matDir = tmp_path / 'tpl' / 'materialLibrary'
    matDir.mkdir(parents=True)
    (matDir / 'AL6061').write_text(
        '*MATERIAL, NAME=AL6061\n'
        '*ELASTIC\n68.9e9, 0.33\n'
        '*DENSITY\n2700.0\n'
        '*EXPANSION, ZERO=293.15\n2.36e-5\n'
        '*SPECIFIC HEAT\n896.0\n'
    )
    cfg = _baseCfg()
    with pytest.raises(ValueError, match='*CONDUCTIVITY'.replace('*', '\\*')):
        writeCcx.writeDeck(
            cfg, _baseMeshInfo(), [], outDir=str(tmp_path / 'out'),
            templateLoc=str(tmp_path / 'tpl')
        )


def test_guardrail4_modalCheckEmitsFrequency(tmp_path):
    cfg = _baseCfg()
    cfg['SOLVER']['MODAL_CHECK'] = ['true']
    cfg['SOLVER']['MODAL_MODES'] = ['5']
    writeCcx.writeDeck(cfg, _baseMeshInfo(), [], outDir=str(tmp_path))
    stepsText = (tmp_path / 'steps.inp').read_text()
    assert '*FREQUENCY\n5\n*NODE FILE\nU\n' in stepsText


def test_bcs_contTieJointRemGeneration(tmp_path):
    cfg = _baseCfg()
    writeCcx.writeDeck(cfg, _baseMeshInfo(), [], outDir=str(tmp_path))
    bcsText = (tmp_path / 'bcs.inp').read_text()

    assert '*CONTACT PAIR, INTERACTION=INT_CONT_ring, TYPE=SURFACE TO SURFACE' in bcsText
    assert '*SURFACE BEHAVIOR, PRESSURE-OVERCLOSURE=LINEAR' in bcsText
    assert '*FRICTION' in bcsText
    assert '*TIE, NAME=TIE_cap, POSITION TOLERANCE=0.001' in bcsText
    assert '*TRANSFORM, NSET=REF_JNT_wrist_A, TYPE=R' in bcsText
    assert '*TRANSFORM, NSET=REF_JNT_wrist_B, TYPE=R' in bcsText
    assert '*EQUATION' in bcsText
    assert '*ELEMENT, TYPE=MASS, ELSET=EL_MASS_cg' in bcsText
    assert '*MASS, ELSET=EL_MASS_cg' in bcsText
    assert 'S_piston_CONT_ring, S_conrod_CONT_ring' in bcsText


def test_runScriptsLocalAndSlurm(tmp_path):
    cfgLocal = _baseCfg()
    localDir = tmp_path / 'local'
    writeCcx.writeDeck(cfgLocal, _baseMeshInfo(), [], outDir=str(localDir))
    localSh = localDir / 'runCcx.sh'
    assert localSh.is_file()
    assert bool(localSh.stat().st_mode & stat.S_IXUSR)
    localText = localSh.read_text()
    assert localText.index('setvars.sh') < localText.index('set -e')
    assert 'export OMP_NUM_THREADS=16' in localText
    assert 'export OMP_PROC_BIND=close' in localText
    assert '/usr/local/bin/ccx_2.21_MT -i master' in localText

    cfgSlurm = _baseCfg()
    cfgSlurm['CLUSTER'] = {
        'RUN_MODE': ['slurm'],
        'CCX_BIN': ['$HOME/local/bin/ccx'],
        'ENV_SETUP': ['module purge && module load StdEnv/2023 gcc/12.3 imkl'],
        'CPUS_PER_TASK': ['16'],
        'MEM': ['64G'],
        'TIME': ['02:00:00'],
        'ACCOUNT': ['def-prof'],
        'JOB_NAME': ['stirling_fea'],
    }
    slurmDir = tmp_path / 'slurm'
    writeCcx.writeDeck(cfgSlurm, _baseMeshInfo(), [], outDir=str(slurmDir))
    slurmSh = slurmDir / 'submitCcx.sh'
    assert slurmSh.is_file()
    assert bool(slurmSh.stat().st_mode & stat.S_IXUSR)
    slurmText = slurmSh.read_text()
    assert '#SBATCH --nodes=1' in slurmText
    assert '#SBATCH --ntasks=1' in slurmText
    assert '#SBATCH --cpus-per-task=16' in slurmText
    assert '#SBATCH --mem=64G' in slurmText
    assert '#SBATCH --time=02:00:00' in slurmText
    assert '#SBATCH --account=def-prof' in slurmText
    assert '#SBATCH --job-name=stirling_fea' in slurmText
    assert 'export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK' in slurmText
    assert 'export OMP_PROC_BIND=close' in slurmText
    assert '$HOME/local/bin/ccx -i master' in slurmText


def test_guardrail6_verifyReactionsPassAndFail(tmp_path):
    datPass = tmp_path / 'pass.dat'
    datPass.write_text(
        ' total force (fx,fy,fz) for set REF_FIX_BASE and time  0.1000000E+01\n\n'
        '        1.200000E+01 -3.000000E+00  9.850000E+02\n'
    )
    resPass = writeCcx.verifyReactions(str(datPass), expectedFz=-1000.0, tol=0.05)
    assert resPass['passed'] is True
    assert resPass['relError'] < 0.05

    datFail = tmp_path / 'fail.dat'
    datFail.write_text(
        ' forces (fx,fy,fz) for set REF_FIX_BASE and time  0.1000000E+01\n\n'
        '     100001   0.000000E+00  0.000000E+00  5.000000E+02\n'
        '     100002   0.000000E+00  0.000000E+00  2.000000E+02\n'
    )
    resFail = writeCcx.verifyReactions(str(datFail), expectedFz=-1000.0, tol=0.05)
    assert resFail['rf3'] == pytest.approx(700.0)
    assert resFail['passed'] is False
    assert resFail['relError'] == pytest.approx(0.30)


def test_autoCentroidRigidBodyAndCfdPatch(tmp_path):
    cfg = _baseCfg()
    cfg['FIX-base'] = {'TYPE': ['RIGID BODY'], 'DOFS': ['1', '2', '3', '4', '5', '6'], 'REF_POINT': ['auto']}
    cfg['PRES-top'] = {'SOURCE': ['cfd'], 'VALUE': ['0.0'], 'CFD_PATCH': ['crownPatch']}
    meshInfo = _baseMeshInfo()
    meshInfo['piston']['centroids'] = {'FIX-base': (0.01, 0.02, 0.03)}
    loadCases = [
        {'name': 'lc1', 'thetaDeg': 0.0, 'pressures': {'crownPatch': 4.5e5, 'unmapped_cfd_patch': 9.9e5}, 'accelZ': 0.0, 'pinLoads': {}},
        {'name': 'lc2', 'thetaDeg': 180.0, 'pressures': {'crownPatch': 1.2e5, 'unmapped_cfd_patch': 8.8e5}, 'accelZ': 0.0, 'pinLoads': {}},
    ]
    writeCcx.writeDeck(cfg, meshInfo, loadCases, outDir=str(tmp_path))
    bcsText = (tmp_path / 'bcs.inp').read_text()
    assert '0.01, 0.02, 0.03' in bcsText
    assert '*RIGID BODY, NSET=N_piston_FIX_base, REF NODE=' in bcsText
    assert 'ROT NODE=' in bcsText
    stepsText = (tmp_path / 'steps.inp').read_text()
    assert '450000' in stepsText
    assert '120000' in stepsText
    assert 'unmapped_cfd_patch' not in stepsText
    assert stepsText.count('*DSLOAD, OP=NEW') == 2


def test_fixes_kinematicDofsManualOverrideUnitsAndMultiStepRf(tmp_path):
    cfg = _baseCfg()
    cfg['GENERAL'] = {'T_REF': ['310.0'], 'GEOM_UNITS': ['mm']}
    cfg['PART-piston'] = {'MATERIAL': ['AL6061'], 'BODY': ['piston']}
    cfg['PART-conrod'] = {'MATERIAL': ['STEEL4140'], 'BODY': ['static']}
    #comma-separated DOFS and DIRECT mode must clamp to 1..3
    cfg['FIX-base'] = {'TYPE': ['DIRECT'], 'DOFS': ['1, 2, 3, 4, 5, 6'], 'REF_POINT': ['auto']}
    #JOINT with KINEMATIC must emit 1, 3 (not 1, 6) and scale CENTER from mm to m
    cfg['JOINT-wrist']['COUPLING'] = ['KINEMATIC']
    cfg['JOINT-wrist']['CENTER'] = ['10.0, 20.0, 30.0']
    cfg['JOINT-wrist']['AXIS'] = ['0.0, 1.0, 0.0']
    #manual PRES and FORC must NOT be overridden by matching CFD/kinematic keys
    cfg['PRES-side'] = {'SOURCE': ['manual'], 'VALUE': ['123456.0']}
    cfg['FORC-pin'] = {'SOURCE': ['manual'], 'COUPLING': ['DISTRIBUTING'], 'FX': ['11.0'], 'FY': ['22.0'], 'FZ': ['33.0'], 'REF_POINT': ['0, 0, 50']}

    loadCases = [
        {'name': 'lc1', 'thetaDeg': 0.0, 'pressures': {'PRES-side': 9.9e6}, 'accelZ': 100.0, 'pinLoads': {'FORC-pin': (999.0, 999.0, 999.0)}},
        {'name': 'lc2', 'thetaDeg': 180.0, 'pressures': {'PRES-side': 8.8e6}, 'accelZ': -9.81, 'pinLoads': {'FORC-pin': (888.0, 888.0, 888.0)}},
    ]
    writeCcx.writeDeck(cfg, _baseMeshInfo(), loadCases, outDir=str(tmp_path))

    matText = (tmp_path / 'materials.inp').read_text()
    assert 'ZERO=310.0' in matText

    bcsText = (tmp_path / 'bcs.inp').read_text()
    assert 'N_piston_FIX_base, 4, 4' not in bcsText
    assert '*ORIENTATION, NAME=ORI_JNT_wrist, SYSTEM=RECTANGULAR' in bcsText
    assert '*KINEMATIC\n1, 3\n' in bcsText
    assert '*KINEMATIC\n1, 6\n' not in bcsText
    assert '0.01, 0.02, 0.03' in bcsText
    assert '0, 0, 0.05' in bcsText

    stepsText = (tmp_path / 'steps.inp').read_text()
    assert '123456' in stepsText
    assert '9.9e+06' not in stepsText
    assert '11' in stepsText and '33' in stepsText
    assert '999' not in stepsText
    #conrod (static) gets only gravity 9.81, while piston gets gz - accelZ = -109.81 in lc1
    assert 'E_conrod, GRAV, 9.81,' in stepsText
    assert 'E_piston, GRAV, 109.81,' in stepsText

    #verifyReactions must isolate steps even when every step ends at time 1.0
    datMulti = tmp_path / 'multi.dat'
    datMulti.write_text(
        ' total force (fx,fy,fz) for set REF_FIX_BASE and time  0.1000000E+01\n\n'
        '        0.000000E+00  0.000000E+00  1.000000E+03\n'
        ' total force (fx,fy,fz) for set REF_FIX_BASE and time  0.1000000E+01\n\n'
        '        0.000000E+00  0.000000E+00  2.000000E+03\n'
    )
    res0 = writeCcx.verifyReactions(str(datMulti), expectedFz=-1000.0, stepIndex=0)
    res1 = writeCcx.verifyReactions(str(datMulti), expectedFz=-2000.0, stepIndex=-1)
    assert res0['passed'] is True and res0['rf3'] == pytest.approx(1000.0)
    assert res1['passed'] is True and res1['rf3'] == pytest.approx(2000.0)
    assert res1['stepCount'] == 2


def _boltMeshInfo():
    return {
        'topPlate': {
            'nset': 'N_topPlate',
            'elset': 'E_topPlate',
            'surfaces': {
                'BOLT-m8': 'S_topPlate_BOLT_m8',
                'BOLT-m6': 'S_topPlate_BOLT_m6',
                'PRES-top': 'S_topPlate_PRES_top',
                'FILM-top': 'S_topPlate_FILM_top',
            },
            'nsets': {},
            'centroids': {
                'BOLT-m8': (0.01, 0.0, 0.02),
                'BOLT-m6': (-0.01, 0.0, 0.02),
            },
            'nodeCount': 200,
            'elemCount': 100,
            'minSicn': 0.5,
        },
        'bottomPlate': {
            'nset': 'N_bottomPlate',
            'elset': 'E_bottomPlate',
            'surfaces': {
                'BOLT-m8': 'S_bottomPlate_BOLT_m8',
                'BOLT-m6': 'S_bottomPlate_BOLT_m6',
                'FIX-base': 'S_bottomPlate_FIX_base',
            },
            'nsets': {'FIX-base': 'N_bottomPlate_FIX_base'},
            'centroids': {
                'BOLT-m8': (0.01, 0.0, 0.0),
                'BOLT-m6': (-0.01, 0.0, 0.0),
            },
            'nodeCount': 200,
            'elemCount': 100,
            'minSicn': 0.5,
        },
    }


def test_boltPreloadMechanicalDeck(tmp_path):
    cfg = {
        'GENERAL': {'T_REF': ['293.15'], 'GEOM_UNITS': ['mm']},
        'SOLVER': {
            'ANALYSIS_TYPE': ['mechanical'],
            'SOLVER_NAME': ['PARDISO'],
            'NLGEOM': ['true'],
            'GRAVITY': ['0.0', '0.0', '-9.81'],
        },
        'CLUSTER': {'RUN_MODE': ['local'], 'CCX_BIN': ['ccx'], 'THREADS': ['4']},
        'PART-topPlate': {'MATERIAL': ['AL6061'], 'BODY': ['static']},
        'PART-bottomPlate': {'MATERIAL': ['AL6061'], 'BODY': ['static']},
        'FIX-base': {'TYPE': ['DIRECT'], 'DOFS': ['1', '2', '3']},
        'PRES-top': {'SOURCE': ['manual'], 'VALUE': ['1.0e5']},
        'BOLT-m8': {
            'PART_A': ['topPlate'],
            'PART_B': ['bottomPlate'],
            'PRELOAD': ['8000.0'],
            'DIAMETER': ['0.008'],
            'MATERIAL': ['STEEL4140'],
            'COUPLING': ['DISTRIBUTING'],
            'LOCK': ['true'],
            'BOLT_TEMP': [''],
            'HEAD_POINT': ['auto'],
            'NUT_POINT': ['auto'],
        },
    }
    loadCases = [
        {'name': 'lc1', 'pressures': {}, 'accelZ': 0.0, 'pinLoads': {}},
        {'name': 'lc2', 'pressures': {}, 'accelZ': 0.0, 'pinLoads': {}},
    ]
    writeCcx.writeDeck(cfg, _boltMeshInfo(), loadCases, outDir=str(tmp_path))

    #bolt material must be emitted even though both solid parts are AL6061
    matText = (tmp_path / 'materials.inp').read_text()
    assert '*MATERIAL, NAME=AL6061' in matText
    assert '*MATERIAL, NAME=STEEL4140' in matText

    #bcs.inp must define B32 circular shank (full diameter D, D), dummy B31 RECT link, couplings, and *PRE-TENSION SECTION
    bcsText = (tmp_path / 'bcs.inp').read_text()
    assert '*NODE, NSET=REF_BOLT_m8_A' in bcsText
    assert '*NODE, NSET=REF_BOLT_m8_B' in bcsText
    assert '*NSET, NSET=N_BOLT_m8' in bcsText
    assert '*NODE, NSET=PT_BOLT_m8' in bcsText
    assert '*COUPLING, CONSTRAINT NAME=COUP_BOLT_m8_A, REF NODE=' in bcsText
    assert 'SURFACE=S_topPlate_BOLT_m8' in bcsText
    assert 'SURFACE=S_bottomPlate_BOLT_m8' in bcsText
    assert '*ELEMENT, TYPE=B32, ELSET=EL_BOLT_m8' in bcsText
    assert '*BEAM SECTION, ELSET=EL_BOLT_m8, MATERIAL=STEEL4140, SECTION=CIRC\n0.008, 0.008\n' in bcsText
    assert '*ELEMENT, TYPE=B31, ELSET=EL_BOLT_PT_m8' in bcsText
    assert '*BEAM SECTION, ELSET=EL_BOLT_PT_m8, MATERIAL=STEEL4140, SECTION=RECT' in bcsText
    assert '*PRE-TENSION SECTION, ELEMENT=' in bcsText
    assert '0, 0, -1' in bcsText

    #steps.inp must have 3 static steps: Step 1 preload -> Step 2 lock + clear CLOAD -> Step 3 operating
    stepsText = (tmp_path / 'steps.inp').read_text()
    assert stepsText.count('*STEP, NLGEOM') == 3
    steps = stepsText.split('*END STEP')
    #Step 1: preload only
    assert '*CLOAD, OP=NEW' in steps[0]
    assert ', 1, 8000' in steps[0]
    assert '*DSLOAD' not in steps[0]
    assert '*NODE PRINT, NSET=PT_BOLT_m8\nU\n' in steps[0]
    assert '*NODE PRINT, NSET=PT_BOLT_m8\nRF\n' in steps[0]
    assert 'NSET=PT_BOLT_m8, TOTALS=YES' not in steps[0]
    #Step 2: clear preload *CLOAD and lock pretension DOF with *BOUNDARY, FIXED
    assert '*CLOAD, OP=NEW\n*BOUNDARY, FIXED\n' in steps[1]
    assert ', 1, 1\n' in steps[1]
    assert '*DSLOAD, OP=NEW' in steps[1]
    #Step 3: does not re-emit *BOUNDARY, FIXED
    assert '*BOUNDARY, FIXED' not in steps[2]


def test_boltPreloadThermomechanicalUnlockedAndValidation(tmp_path):
    cfg = {
        'GENERAL': {'T_REF': ['293.15'], 'GEOM_UNITS': ['m']},
        'SOLVER': {
            'ANALYSIS_TYPE': ['thermomechanical'],
            'SOLVER_NAME': ['PARDISO'],
            'NLGEOM': ['true'],
            'MODAL_CHECK': ['true'],
            'MODAL_MODES': ['4'],
            'T_INITIAL': ['293.15'],
            'GRAVITY': ['0.0', '0.0', '-9.81'],
        },
        'CLUSTER': {'RUN_MODE': ['local'], 'CCX_BIN': ['ccx'], 'THREADS': ['4']},
        'PART-topPlate': {'MATERIAL': ['AL6061'], 'BODY': ['static']},
        'PART-bottomPlate': {'MATERIAL': ['AL6061'], 'BODY': ['static']},
        'FIX-base': {'TYPE': ['DIRECT'], 'DOFS': ['1', '2', '3']},
        'FILM-top': {'T_SINK': ['420.0'], 'H_COEFF': ['50.0']},
        'BOLT-m8': {
            'PART_A': ['topPlate'],
            'PART_B': ['bottomPlate'],
            'PRELOAD': ['6000.0'],
            'DIAMETER': ['0.008'],
            'MATERIAL': ['STEEL4140'],
            'COUPLING': ['DISTRIBUTING'],
            'LOCK': ['true'],
            'BOLT_TEMP': ['350.0'],
            'HEAD_POINT': ['auto'],
            'NUT_POINT': ['auto'],
        },
        'BOLT-m6': {
            'PART_A': ['topPlate'],
            'PART_B': ['bottomPlate'],
            'PRELOAD': ['3000.0'],
            'DIAMETER': ['0.006'],
            'MATERIAL': ['SS316L'],
            'COUPLING': ['KINEMATIC'],
            'LOCK': ['false'],
            'BOLT_TEMP': [''],
            'HEAD_POINT': ['auto'],
            'NUT_POINT': ['auto'],
        },
    }
    loadCases = [{'name': 'lc1', 'pressures': {}, 'accelZ': 0.0, 'pinLoads': {}}]
    writeCcx.writeDeck(cfg, _boltMeshInfo(), loadCases, outDir=str(tmp_path))

    masterText = (tmp_path / 'master.inp').read_text()
    assert 'N_BOLT_m8, 293.15' in masterText
    assert 'N_BOLT_m6, 293.15' in masterText

    stepsText = (tmp_path / 'steps.inp').read_text()
    #step ordering: preload -> thermal -> prestressed frequency -> operating static
    idxPreload = stepsText.index(', 1, 6000')
    idxThermal = stepsText.index('*HEAT TRANSFER, STEADY STATE')
    idxModal = stepsText.index('*FREQUENCY, PERTURBATION')
    idxLock = stepsText.index('*BOUNDARY, FIXED')
    assert idxPreload < idxThermal < idxModal < idxLock

    #thermal step anchors both bolts (explicit 350 K for m8, fallback 293.15 K for m6)
    assert 'N_BOLT_m8, 11, 11, 350' in stepsText
    assert 'N_BOLT_m6, 11, 11, 293.15' in stepsText

    #operating step locks m8 and re-applies unlocked m6 force under *CLOAD, OP=NEW
    opStep = stepsText.split('*END STEP')[3]
    assert '*CLOAD, OP=NEW' in opStep
    assert ', 1, 3000' in opStep
    assert ', 1, 6000' not in opStep
    assert opStep.count(', 1, 1\n') == 1

    #validation checks
    badDia = dict(cfg)
    badDia['BOLT-m8'] = dict(cfg['BOLT-m8'], DIAMETER=['0.0'])
    with pytest.raises(ValueError, match='DIAMETER'):
        writeCcx.writeDeck(badDia, _boltMeshInfo(), loadCases, outDir=str(tmp_path / 'bad1'))

    badPreload = dict(cfg)
    badPreload['BOLT-m8'] = dict(cfg['BOLT-m8'], PRELOAD=['-100.0'])
    with pytest.raises(ValueError, match='PRELOAD'):
        writeCcx.writeDeck(badPreload, _boltMeshInfo(), loadCases, outDir=str(tmp_path / 'bad2'))

    badPts = dict(cfg)
    badPts['BOLT-m8'] = dict(cfg['BOLT-m8'], HEAD_POINT=['0 0 0'], NUT_POINT=['0 0 0'])
    with pytest.raises(ValueError, match='coincide'):
        writeCcx.writeDeck(badPts, _boltMeshInfo(), loadCases, outDir=str(tmp_path / 'bad3'))
