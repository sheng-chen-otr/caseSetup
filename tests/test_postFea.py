"""Unit tests for FEA post-processing, ParaView config, Google Sheets, and Google Drive workflows."""

import os
import sys
import pytest

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.realpath(__file__)))
sys.path.insert(0, REPO_ROOT)
sys.path.insert(0, os.path.join(REPO_ROOT, 'postUtilities'))

import postFea
import pvPostFea
import gsheetFea
import copyBackFea
import writeCcx


SAMPLE_VTU = """<?xml version="1.0"?>
<VTKFile type="UnstructuredGrid" version="0.1" byte_order="LittleEndian">
  <UnstructuredGrid>
    <Piece NumberOfPoints="2" NumberOfCells="1">
      <PointData>
        <DataArray type="Float64" Name="U" NumberOfComponents="3" format="ascii">
          0.0 0.0 0.0  3.0e-3 4.0e-3 0.0
        </DataArray>
        <DataArray type="Float64" Name="S" NumberOfComponents="6" format="ascii">
          100.0e6 0.0 0.0 0.0 0.0 0.0  200.0e6 0.0 0.0 0.0 0.0 0.0
        </DataArray>
        <DataArray type="Float64" Name="T" NumberOfComponents="1" format="ascii">
          300.0 450.0
        </DataArray>
      </PointData>
    </Piece>
  </UnstructuredGrid>
</VTKFile>
"""

SAMPLE_DAT = """
 forces (fx,fy,fz) for set REF_FIX and time  0.1000000E+01

        1  1.000000E+01 -2.000000E+01  3.000000E+01

 total force (fx,fy,fz) for set REF_FIX and time  0.1000000E+01

        1.000000E+01 -2.000000E+01  3.000000E+01
"""


def test_postFea_summary_roundtrip(tmp_path):
    caseDir = tmp_path / 'JOB01' / 'CASES' / 'caseA'
    caseDir.mkdir(parents=True)
    (caseDir / 'feaSetup').write_text('[SOLVER]\nANALYSIS_TYPE = thermomechanical\n')
    (caseDir / 'master.vtu').write_text(SAMPLE_VTU)
    (caseDir / 'master.dat').write_text(SAMPLE_DAT)

    summary = postFea.postCase(str(caseDir))
    assert summary['JOB'] == 'JOB01'
    assert summary['NAME'] == 'caseA'
    assert summary['ANALYSIS_TYPE'] == 'thermomechanical'
    assert summary['NUM_NODES'] == 2
    assert summary['NUM_ELEMENTS'] == 1
    assert summary['NUM_STEPS'] == 1
    assert summary['MAX_MISES_MPA'] == pytest.approx(200.0)
    assert summary['MAX_DISP_MM'] == pytest.approx(5.0)
    assert summary['MIN_TEMP'] == pytest.approx(300.0)
    assert summary['MAX_TEMP'] == pytest.approx(450.0)
    assert summary['RF_X'] == pytest.approx(10.0)
    assert summary['RF_Y'] == pytest.approx(-20.0)
    assert summary['RF_Z'] == pytest.approx(30.0)

    loaded = postFea.readSummary(str(caseDir))
    assert loaded['JOB'] == 'JOB01'
    assert loaded['MAX_MISES_MPA'] == pytest.approx(200.0)


def test_pvPostFea_config_and_cameras(tmp_path):
    (tmp_path / 'pvPostFeaSetup').write_text('[SURFACE]\nVIEWS = Iso Top\n')
    setup = pvPostFea.getPVSetup(str(tmp_path))
    assert setup['SURFACE']['VIEWS'] == 'Iso Top'
    assert pvPostFea.getPanelTypes(setup['PV_POST_MAIN']) == ['surface', 'slice', 'clip']
    assert pvPostFea.getPanelTypes(setup['PV_POST_MAIN'], 'surface,clip') == ['surface', 'clip']

    varDict = pvPostFea.getVariableDict(setup)['variables']
    assert 'Mises' in varDict
    assert pvPostFea.resolveEquation(varDict['Mises'], ['S_Mises', 'U']) == 'S_Mises/1000000.0'
    assert 'S_XX' in pvPostFea.resolveEquation(varDict['Mises'], ['S', 'U'])

    slices = pvPostFea.getSlices({'NAMES': 'yMid xMid', 'NORMALS': 'Y x', 'ORIGINS': 'center 0,0,1'})
    assert len(slices) == 2
    assert slices[1]['origin'] == [0.0, 0.0, 1.0]

    clips = pvPostFea.getClips({'NAMES': 'yClip', 'NORMALS': '-Y', 'ORIGINS': 'center'})
    assert clips[0]['normal'] == [0.0, -1.0, 0.0]

    bounds = [0.0, 10.0, 0.0, 20.0, 0.0, 5.0]
    cam = pvPostFea.surfaceCamera('Iso', bounds, [1920, 1080])
    assert cam['scale'] > 0
    assert pvPostFea.selectSteps(['a', 'b', 'c', 'd'], every=2) == ['b', 'd']


def test_gsheetFea_settings_and_plan(tmp_path):
    cfg = tmp_path / 'gsheet_fea.ini'
    cfg.write_text('[gsheet_fea]\nsheetID = https://docs.google.com/spreadsheets/d/abc123XYZ/edit\nworksheet = FEA\n')
    settings = gsheetFea.getSettings(configFile=str(cfg))
    assert settings['sheetID'] == 'abc123XYZ'
    assert settings['worksheet'] == 'FEA'

    summary = {'JOB': 'J1', 'NAME': 'C1', 'MAX_MISES_MPA': 123.4, 'MAX_DISP_MM': 0.5}
    headers, rowNum, updates, added = gsheetFea.planUpdate([], [], summary)
    assert 'MAX_MISES_MPA' in headers
    assert rowNum is None
    assert updates[headers.index('MAX_MISES_MPA')] == 123.4


def test_copyBackFea_collect_files(tmp_path):
    (tmp_path / 'feaSetup').write_text('')
    (tmp_path / 'summary.csv').write_text('JOB,J1\n')
    (tmp_path / 'master.vtu').write_text('<VTKFile/>')
    imgDir = tmp_path / 'postProcessing' / 'images' / 'surface_Iso_Mises'
    imgDir.mkdir(parents=True)
    (imgDir / 'step_0001.png').write_bytes(b'PNG')

    allFiles = copyBackFea.collectFiles(str(tmp_path), images=True, vtu=True)
    assert 'feaSetup' in allFiles
    assert 'summary.csv' in allFiles
    assert 'master.vtu' in allFiles
    assert 'postProcessing/images/surface_Iso_Mises/step_0001.png' in allFiles

    noVtuNoImg = copyBackFea.collectFiles(str(tmp_path), images=False, vtu=False)
    assert 'master.vtu' not in noVtuNoImg
    assert 'postProcessing/images/surface_Iso_Mises/step_0001.png' not in noVtuNoImg


def test_writeCcx_run_script_post_hooks(tmp_path):
    caseCfg = {
        'CLUSTER': {
            'RUN_MODE': ['slurm'],
            'CONVERT_VTU': ['true'],
            'POST_PROCESS': ['true'],
            'PV_POST': ['true'],
            'PVBATCH': ['~/openFoam/CODEHOST/SOFTWARES/PV5111HLOS/bin/pvbatch'],
            'POST_ENV': ['~/venvs/fea'],
            'POST_MODULES': ['StdEnv/2023 python/3.11 paraview/5.13.1'],
            'GSHEET': ['true'],
            'COPY_BACK': ['true'],
            'POST_CONFIG': ['/shared/config'],
        }
    }
    scriptPath = writeCcx._writeRunScript(str(tmp_path), caseCfg)
    text = open(scriptPath).read()
    assert 'module load StdEnv/2023 python/3.11 paraview/5.13.1' in text
    assert 'source ~/venvs/fea/bin/activate' in text
    assert '~/openFoam/CODEHOST/SOFTWARES/PV5111HLOS/bin/pvbatch' in text
    assert 'postFea.py' in text
    assert 'pvPostFea.py' in text
    assert 'gsheetFea.py' in text
    assert 'copyBackFea.py' in text
    assert 'CASESETUP_CONFIG="/shared/config"' in text


def test_postFea_boltForcesAndReactionIsolation(tmp_path):
    datText = """
 forces (fx,fy,fz) for set REF_FIX and time  0.1000000E+01

        1  0.000000E+00  0.000000E+00  0.000000E+00

 total force (fx,fy,fz) for set REF_FIX and time  0.1000000E+01

        0.000000E+00  0.000000E+00  0.000000E+00

 displacements (vx,vy,vz) for set PT_BOLT_m8 and time  0.1000000E+01

   100007  1.200000E-04  0.000000E+00  0.000000E+00

 forces (fx,fy,fz) for set PT_BOLT_m8 and time  0.1000000E+01

   100007  0.000000E+00  0.000000E+00  0.000000E+00

 forces (fx,fy,fz) for set REF_FIX and time  0.2000000E+01

        1  1.000000E+01 -2.000000E+01  5.000000E+02

 total force (fx,fy,fz) for set REF_FIX and time  0.2000000E+01

        1.000000E+01 -2.000000E+01  5.000000E+02

 displacements (vx,vy,vz) for set PT_BOLT_m8 and time  0.2000000E+01

   100007  1.200000E-04  0.000000E+00  0.000000E+00

 forces (fx,fy,fz) for set PT_BOLT_m8 and time  0.2000000E+01

   100007  5.320000E+03  0.000000E+00  0.000000E+00
"""
    datPath = tmp_path / 'master.dat'
    datPath.write_text(datText)

    rfBlocks = postFea.parseReactionForces(str(datPath))
    assert len(rfBlocks) == 2
    assert rfBlocks[0]['step'] == 1 and rfBlocks[0]['fz'] == pytest.approx(0.0)
    assert rfBlocks[1]['step'] == 2 and rfBlocks[1]['fz'] == pytest.approx(500.0)

    bolts = postFea.parseBoltForces(str(datPath))
    assert 'm8' in bolts
    assert len(bolts['m8']) == 2
    assert bolts['m8'][0]['u1'] == pytest.approx(1.2e-4)
    assert bolts['m8'][0]['rf1'] == pytest.approx(0.0)
    assert bolts['m8'][1]['u1'] == pytest.approx(1.2e-4)
    assert bolts['m8'][1]['rf1'] == pytest.approx(5320.0)
