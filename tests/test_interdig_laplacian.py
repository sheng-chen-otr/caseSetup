import os
import sys
import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)
MESH_UTILS = os.path.join(ROOT, 'meshUtilities')
if MESH_UTILS not in sys.path:
    sys.path.insert(0, MESH_UTILS)

import motionUtilities
import writeInternal
import remeshRun


def _vert_quad(x0, y0, x1, y1, z0, z1):
    return np.array([
        [[x0, y0, z0], [x1, y1, z0], [x1, y1, z1]],
        [[x0, y0, z0], [x1, y1, z1], [x0, y0, z1]],
    ], dtype=float)


def test_detect_fin_side_gap_interdigitized_and_non_interdigitized():
    # Two vertical parallel fin faces separated by 1.50 mm in X, overlapping in Z [-0.04, -0.02]
    wall_tris = {'WALL-hot-fins': _vert_quad(0.0, 0.0, 0.0, 0.05, -0.05, -0.02)}
    move_tris = {'displacer-hot-fins': _vert_quad(0.0015, 0.0, 0.0015, 0.05, -0.04, -0.01)}
    gap = motionUtilities.detectFinSideGap(wall_tris, move_tris)
    assert gap is not None
    assert abs(gap - 0.0015) < 1e-6

    # Non-overlapping Z -> returns None (non-interdigitized fins)
    move_no_overlap = {'displacer-hot-fins': _vert_quad(0.0015, 0.0, 0.0015, 0.05, 0.01, 0.04)}
    assert motionUtilities.detectFinSideGap(wall_tris, move_no_overlap) is None


def test_remesh_angles_legacy_unchanged_and_shear_limited():
    theta = np.linspace(0.0, 360.0, 361)
    disp_pos = 0.012 * np.sin(np.deg2rad(theta))
    pist_pos = -0.070 * (1.0 - np.cos(np.deg2rad(theta)))
    disp = motionUtilities.Body('displacer', theta, disp_pos, 0.0, 0.003, mode='shift')
    pist = motionUtilities.Body('piston', theta, pist_pos, 0.0, 0.003, mode='shift')

    zones = [
        motionUtilities.Zone('hot', 'WALL_hot', -0.055, 0.1, None),
        motionUtilities.Zone('disp_hot', 'MOVE_disp_hot', -0.039, 0.1, disp),
        motionUtilities.Zone('disp_cold', 'MOVE_disp_cold', 0.039, 0.1, disp),
        motionUtilities.Zone('cold', 'WALL_cold', 0.055, 0.1, None),
        motionUtilities.Zone('pist', 'WALL_pist', 0.207, 0.02, pist),
    ]

    # Legacy call without shear args
    segs_legacy = motionUtilities.remeshAngles(zones, 0.0, 1.0, 2.0, anchor='midpoint')
    segs_explicit_none = motionUtilities.remeshAngles(
        zones, 0.0, 1.0, 2.0, anchor='midpoint',
        bodies=None, finSideGap=None, maxShear=None, thinBarrelHeight=None,
    )
    assert segs_legacy == segs_explicit_none

    # With interdigitized shear limit (g_side = 1.5 mm, MAX_SHEAR = 0.50)
    segs_shear = motionUtilities.remeshAngles(
        zones, 0.0, 1.0, 2.0, anchor='midpoint',
        bodies=[disp], finSideGap=0.0015, maxShear=0.50, thinBarrelHeight=0.010,
    )
    assert len(segs_shear) > len(segs_legacy)
    for a0, a1 in segs_shear:
        m = motionUtilities.segmentMeshAngle(
            zones, a0, a1, 1.0, 'midpoint',
            bodies=[disp], finSideGap=0.0015, maxShear=0.50, axialLimit=2.0,
        )
        assert motionUtilities.segmentShear([disp], a0, a1, 1.0, m, 0.0015) <= 0.50 + 1e-6


def test_write_internal_getters_defaults_and_opt_in():
    # Legacy setup dict without new keys -> exact old defaults
    legacy = {'MESH_MOTION': {'METHOD': ['displacementInterpolation']}}
    assert writeInternal.getMotionMethod(legacy) == 'displacementInterpolation'
    assert writeInternal.getMaxShear(legacy) is None
    assert writeInternal.getLaplacianDiffusivity(legacy) == 'auto'
    assert writeInternal.getThinBarrelHeight(legacy) is None

    # Opt-in laplacian setup
    lap = {
        'MESH_MOTION': {
            'METHOD': ['displacementLaplacian'],
            'MAX_SHEAR': ['0.50'],
            'DIFFUSIVITY': ['auto'],
            'THIN_BARREL_HEIGHT': ['0.010'],
        }
    }
    assert writeInternal.getMotionMethod(lap) == 'displacementLaplacian'
    assert writeInternal.getMaxShear(lap) == pytest.approx(0.50)
    assert writeInternal.getLaplacianDiffusivity(lap) == 'auto'
    assert writeInternal.getThinBarrelHeight(lap) == pytest.approx(0.010)


def test_laplacian_diffusivity_and_point_displacement(tmp_path):
    theta = np.linspace(0.0, 360.0, 361)
    # Displacer moves 0..30 deg, dwells 30..150 deg; piston moves 30..150 deg
    disp_pos = np.where(theta < 30.0, -0.012 * theta / 30.0, -0.012)
    pist_pos = np.where(theta < 30.0, 0.0, -0.100 * (theta - 30.0) / 120.0)
    disp = motionUtilities.Body('displacer', theta, disp_pos, 0.0, 0.003, mode='shift')
    disp.source = 'MOVE-displacer'
    disp.movedPids = ['hot-fins', 'cold-fins']
    pist = motionUtilities.Body('piston', theta, pist_pos, 0.0, 0.003, mode='shift')
    pist.source = 'WALL-chamber'
    pist.movedPids = ['piston']

    motionInfo = {
        'bodies': [disp, pist],
        'finBodies': [disp],
        'diffusivity': 'auto',
        'freq': 5.0,
        'startAngle': 0.0,
        'step': 1.0,
        'nCycles': 1.0,
        'staticWallPatches': ['WALL-chamber_hot', 'WALL-chamber_chamber-wall'],
        'barrelLiners': {
            'WALL-chamber_piston-wall': {'body': pist, 'zMin': 0.05499, 'zMaxRef': 0.20739},
        },
    }

    # Shear-dominated segment (0..10 deg) -> directional (1 1 5)
    assert writeInternal._selectSegmentDiffusivity(motionInfo, 0.0, 10.0) == 'directional (1 1 5)'
    # Piston-dominated segment (40..100 deg) -> uniform
    assert writeInternal._selectSegmentDiffusivity(motionInfo, 40.0, 100.0) == 'uniform'

    dmd = tmp_path / 'dynamicMeshDict.seg01'
    writeInternal.writeLaplacianDynamicMeshDict(str(dmd), 'directional (1 1 5)')
    dmd_txt = dmd.read_text()
    assert 'motionSolver    displacementLaplacian;' in dmd_txt
    assert 'diffusivity     directional (1 1 5);' in dmd_txt

    pd = tmp_path / 'pointDisplacement.seg01'
    writeInternal.writeLaplacianPointDisplacement(str(pd), motionInfo, 'seg01', 0.0, 10.0, 5.0)
    pd_txt = pd.read_text()
    assert '#includeEtc "caseDicts/setConstraintTypes"' in pd_txt
    assert '"WALL-chamber_chamber-wall" { type slip; }' in pd_txt
    assert '"WALL-chamber_hot" { type fixedValue; value uniform (0 0 0); }' in pd_txt
    assert '"MOVE-displacer_hot-fins"' in pd_txt
    assert 'linearBarrelMotion_seg01_0' in pd_txt
    assert 'codedFixedValue;' in pd_txt


def test_remesh_run_per_segment_point_displacement(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    (tmp_path / 'constant').mkdir()
    (tmp_path / 'system').mkdir()
    (tmp_path / 'constant' / 'dynamicMeshDict.seg02').write_text('dmd_seg02\n')
    (tmp_path / 'system' / 'pointDisplacement').write_text('pd_default\n')

    # Legacy case (no pointDisplacement.seg02): system/pointDisplacement untouched
    remeshRun.useDynamicMeshDict('seg02')
    assert (tmp_path / 'constant' / 'dynamicMeshDict').read_text() == 'dmd_seg02\n'
    assert (tmp_path / 'system' / 'pointDisplacement').read_text() == 'pd_default\n'

    # Laplacian case (with pointDisplacement.seg02): copied into system/pointDisplacement
    (tmp_path / 'system' / 'pointDisplacement.seg02').write_text('pd_seg02\n')
    remeshRun.useDynamicMeshDict('seg02')
    assert (tmp_path / 'system' / 'pointDisplacement').read_text() == 'pd_seg02\n'
