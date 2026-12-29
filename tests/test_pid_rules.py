# Copyright 2026 caseSetup contributors
import os
import sys
import tempfile
import shutil

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

import pidRules
import writeStokesMesh


def _base_meta():
    return {
        'scale': '1',
        'refinement': '7',
        'layers': '10',
        'expansion': '1.2',
        'wallmodel': 'high',
    }


def _global_ref():
    return {
        'LAYER_TYPE': ['absolute'],
        'FIRST_LAYER_HEIGHT': ['4.726e-5'],
        'FINAL_LAYER_RATIO': ['0.3'],
        'FEAT_EDGE_LEVEL_INC': ['1'],
    }


def test_sanitize_pid_name():
    assert pidRules.sanitize_pid_name('frt-fairing:001%1') == 'frt-fairing_001_1'
    assert pidRules.sanitize_pid_name('GEOMA-fw-main') == 'GEOMA-fw-main'
    assert pidRules.sanitize_pid_name('   ') == 'patch'


def test_first_match_prefix_and_delta_vs_absolute():
    tpl = os.path.join(ROOT, 'setupTemplates', 'default')
    tmp = tempfile.mkdtemp()
    try:
        # Case-local rule overrides GEOMA and uses ABSOLUTE level + custom layer settings
        with open(os.path.join(tmp, 'pidRules'), 'w') as f:
            f.write(
                '[GEOMA_CUSTOM]\n'
                'prefix = GEOMA\n'
                'ref_level = ABSOLUTE 9\n'
                'dist_ref = ABSOLUTE (0.02 9) (0.08 8)\n'
                'layer_type = absolute\n'
                'layers = 18\n'
                'expansion = 1.18\n'
                'first_layer_height = 3.5e-5\n'
                'min_layer_thickness = 1e-6\n'
                'wall_model = low\n'
                'bc_type = wall\n'
            )
        rules = pidRules.load_pid_rules(templateLoc=tpl, caseDir=tmp)

        r_a = pidRules.resolve_pid('GEOMA-front-wing', _base_meta(), rules, 0.8, _global_ref())
        assert r_a['matched_rule'] == 'GEOMA_CUSTOM'  # first match wins over template [GEOMA]
        assert r_a['ref_level'] == 9
        assert r_a['dist_ref'] == [(0.02, 9), (0.08, 8)]
        assert r_a['layer_type'] == 'absolute'
        assert r_a['layers'] == 18
        assert r_a['expansion'] == 1.18
        assert r_a['first_layer_height'] == 3.5e-5
        assert r_a['wall_model'] == 'low'
        assert r_a['bc_type'] == 'wall'

        # Default template GEOMB rule (delta 0, relative layers=5)
        r_b = pidRules.resolve_pid('GEOMB-floor', _base_meta(), rules, 0.8, _global_ref())
        assert r_b['matched_rule'] == 'GEOMB'
        assert r_b['ref_level'] == 7
        assert r_b['layer_type'] == 'relative'
        assert r_b['layers'] == 5
        assert r_b['final_layer_ratio'] == 0.3

        # Unmatched PID falls through to [RULE_DEFAULT] and inherits GEOM row
        r_d = pidRules.resolve_pid('chassis_main', _base_meta(), rules, 0.8, _global_ref())
        assert r_d['matched_rule'] == 'RULE_DEFAULT'
        assert r_d['ref_level'] == 7
        assert r_d['layers'] == 10
        assert r_d['layer_type'] == 'absolute'
        assert r_d['first_layer_height'] == 4.726e-5

        # POR / FAN / MRFG / ROTA prefixes
        assert pidRules.resolve_pid('POR-radiator', _base_meta(), rules, 0.8, _global_ref())['bc_type'] == 'porous'
        assert pidRules.resolve_pid('FAN-cooling', _base_meta(), rules, 0.8, _global_ref())['bc_type'] == 'fan'
        assert pidRules.resolve_pid('MRFG-fl', _base_meta(), rules, 0.8, _global_ref())['bc_type'] == 'mrf'
        assert pidRules.resolve_pid('ROTA-fl', _base_meta(), rules, 0.8, _global_ref())['bc_type'] == 'rotating'

        report = pidRules.format_pid_report([r_a, r_b, r_d])
        assert 'GEOMA_CUSTOM' in report and 'GEOMB' in report and 'RULE_DEFAULT' in report
    finally:
        shutil.rmtree(tmp)


def test_stokesmesh_per_pid_solids_and_meshdict():
    tpl = os.path.join(ROOT, 'setupTemplates', 'default')
    tmp = tempfile.mkdtemp()
    try:
        triDir = os.path.join(tmp, 'triSurface')
        os.makedirs(triDir, exist_ok=True)
        with open(os.path.join(triDir, 'car.obj'), 'w') as f:
            f.write(
                'g GEOMA-fw:001%1\n'
                'v 0 0 1\nv 1 0 1\nv 0 1 1\nf 1 2 3\n'
                'g GEOMB-body\n'
                'v 2 0 1\nv 3 0 1\nv 2 1 1\nf 4 5 6\n'
            )
        geom = {'car.obj': _base_meta()}
        full = {
            'GLOBAL_SIM_CONTROL': {'SIM_SYM': ['half'], 'SIM_TYPE': ['steady'], 'SIM_INIT': ['potential'], 'TURB_MODEL': ['kosst']},
            'BC_SETUP': {
                'INLET_MAG': ['15'], 'YAW': ['0'], 'FRT_WH_CTR': ['0', '0', '0'],
                'REFCOR': ['0', '0', '0'], 'DOMAIN_OFFSET': ['0.5'],
                'DOMAIN_SIZE': ['40', '20', '12'], 'BASE_CELL_SIZE': ['0.8'],
                'DOMAIN_PITCH': ['0'], 'DOMAIN_ROLL': ['0'],
            },
            'GLOBAL_REFINEMENT': {
                'TEMPLATE_TYPE': ['stokesmesh'], 'DEFAULT_WAKE_REF': ['false'],
                'LAYER_TYPE': ['absolute'], 'FIRST_LAYER_HEIGHT': ['4.726e-5'],
                'FINAL_LAYER_RATIO': ['0.3'], 'FEAT_EDGE_LEVEL_INC': ['1'],
            },
        }
        outStl = os.path.join(triDir, 'combined.stl')
        included = writeStokesMesh.buildCombinedAeroStl(geom, full, triDir, outStl, pidSplitting=True)
        assert 'GEOMA-fw_001_1' in included
        assert 'GEOMB-body' in included

        rules = pidRules.load_pid_rules(templateLoc=tpl)
        resolved = [
            pidRules.resolve_pid('GEOMA-fw:001%1', _base_meta(), rules, 0.8, full['GLOBAL_REFINEMENT']),
            pidRules.resolve_pid('GEOMB-body', _base_meta(), rules, 0.8, full['GLOBAL_REFINEMENT']),
        ]
        outMd = os.path.join(tmp, 'meshDict')
        writeStokesMesh.writeStokesMeshDict(geom, full, tpl, outMd, resolvedPids=resolved)
        with open(outMd) as f:
            md = f.read()
        assert '"GEOMA-fw_001_1"' in md
        assert 'nLayers 20;' in md
        assert 'maxFirstLayerThickness 4.726e-05;' in md
        assert '"GEOMB-body"' in md
        assert 'nLayers 5;' in md
    finally:
        shutil.rmtree(tmp)


def test_snappy_per_pid_overrides():
    import caseSetup
    tpl = os.path.join(ROOT, 'setupTemplates', 'default')
    tmp = tempfile.mkdtemp()
    try:
        refPath = os.path.join(tmp, 'snappyRefinementDict')
        with open(refPath, 'w') as f:
            f.write('// base template\n')
        rules = pidRules.load_pid_rules(templateLoc=tpl)
        resolved = [
            pidRules.resolve_pid('GEOMA-fw', _base_meta(), rules, 0.8, _global_ref()),
            pidRules.resolve_pid('GEOMB-floor', _base_meta(), rules, 0.8, _global_ref()),
            pidRules.resolve_pid('POR-rad', _base_meta(), rules, 0.8, _global_ref()),
            pidRules.resolve_pid('unmatched_part', _base_meta(), rules, 0.8, _global_ref()),
        ]
        snappyDict = {'LAYERS': [], 'REFINEMENT_REGIONS': []}
        caseSetup._apply_pid_rules_to_snappy(resolved, refPath, snappyDict)
        with open(refPath) as f:
            refTxt = f.read()
        assert '".*GEOMA\\-fw.*"' in refTxt
        assert 'level (8 8);' in refTxt
        assert '".*POR\\-rad.*"' in refTxt
        assert 'type patch;' in refTxt
        assert 'unmatched_part' not in refTxt

        layersTxt = ''.join(snappyDict['LAYERS'])
        assert 'nSurfaceLayers 20;' in layersTxt
        assert 'nSurfaceLayers 5;' in layersTxt
        assert 'nSurfaceLayers -1;' in layersTxt  # POR-rad has layers=0 -> -1 in snappy
        assert 'unmatched_part' not in layersTxt

        regionsTxt = ''.join(snappyDict['REFINEMENT_REGIONS'])
        assert 'levels ((0.03 8) (0.1 7));' in regionsTxt
    finally:
        shutil.rmtree(tmp)


def test_wildcard_matching():
    rules = [
        {'name': 'TYRE', 'prefix': '*tyre*'},
        {'name': 'TE', 'prefix': '*-te'},
        {'name': 'FW_SINGLE', 'prefix': 'GEOMA-fw?'},
        {'name': 'GEOMA', 'prefix': 'GEOMA'},
        {'name': 'RULE_DEFAULT', 'prefix': ''},
    ]
    assert pidRules.match_rule('fr-wh-tyre%37', rules)['name'] == 'TYRE'
    assert pidRules.match_rule('rear-wing-te', rules)['name'] == 'TE'
    assert pidRules.match_rule('GEOMA-fw1', rules)['name'] == 'FW_SINGLE'
    assert pidRules.match_rule('GEOMA-fw12', rules)['name'] == 'GEOMA'  # ? matches 1 char only
    assert pidRules.match_rule('GEOMA-sidepod', rules)['name'] == 'GEOMA'
    assert pidRules.match_rule('body-GEOMA', rules)['name'] == 'RULE_DEFAULT'  # plain prefix stays startswith
    assert pidRules.match_rule('random_part', rules)['name'] == 'RULE_DEFAULT'
