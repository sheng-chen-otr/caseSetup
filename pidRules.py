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

"""Pure-stdlib PID keyword/prefix rule table resolver.

Shared across snappyHexMesh, StokesMesh, ansaMesh, and caseProperties
(no OpenFOAM, numpy, or ANSA imports so it runs anywhere including ANSA's
embedded Python).

Rule files are INI format:
  - Template defaults: <templateLoc>/defaultPidRules
  - Optional case override: <caseDir>/pidRules (prepended so case rules win)

Matching semantics:
  - Evaluated top-to-bottom, FIRST MATCH WINS.
  - Each rule matches by `prefix` (empty prefix matches everything; use it
    only on the final fallback section).
  - `ref_level` defaults to a DELTA relative to the parent GEOM row's level
    (e.g. `1`, `+1`, `-1`, `0`). Prefix with `ABSOLUTE` (e.g. `ABSOLUTE 9`)
    for an absolute refinement level. `inherit` keeps the parent GEOM level.
  - `dist_ref` takes `(dist level)` pairs, e.g. `(0.03 +1) (0.10 0)` (deltas)
    or `ABSOLUTE (0.03 9) (0.10 8)`.
  - Layer controls support both `relative` and `absolute` sizing:
      layer_type          = inherit | relative | absolute
      layers              = inherit | <int>   (0 disables layers)
      expansion           = inherit | <float>
      first_layer_height  = inherit | <float m>   (absolute mode)
      final_layer_ratio   = inherit | <float>     (relative mode)
      min_layer_thickness = inherit | <float m>
  - Feature / boundary-condition controls:
      edge_level_inc      = inherit | <int>
      cell_size           = inherit | <float m>   (direct override for StokesMesh/ANSA)
      wall_model          = inherit | high | low | ally
      bc_type             = wall | slip | symmetry | rotating | porous | fan | mrf | ignore
"""

import configparser
import fnmatch
import os
import re


VALID_BC_TYPES = (
    'wall', 'slip', 'symmetry', 'rotating', 'porous', 'fan', 'mrf', 'ignore',
)
VALID_WALL_MODELS = ('high', 'low', 'ally')
VALID_LAYER_TYPES = ('relative', 'absolute')


def sanitize_pid_name(name):
    """Sanitize an OBJ/STL PID name so it is a safe OpenFOAM patch/solid name."""
    cleaned = re.sub(r'[^A-Za-z0-9_-]+', '_', str(name).strip())
    cleaned = cleaned.strip('_')
    return cleaned or 'patch'


def _parse_ini_rules(path):
    cfg = configparser.ConfigParser()
    cfg.optionxform = str
    with open(path, 'r') as f:
        cfg.read_file(f)

    rules = []
    for section in cfg.sections():
        items = dict(cfg.items(section))
        entry = {
            'name': section,
            'source': path,
            'prefix': items.get('prefix', '').strip(),
        }
        for key, val in items.items():
            if key == 'prefix':
                continue
            entry[key] = str(val).strip()
        rules.append(entry)
    return rules


def load_pid_rules(templateLoc=None, caseDir=None):
    """Load PID rules: case-local `pidRules` first, then template `defaultPidRules`."""
    rules = []
    if caseDir:
        localPath = os.path.join(caseDir, 'pidRules')
        if os.path.isfile(localPath):
            rules.extend(_parse_ini_rules(localPath))
    if templateLoc:
        tplPath = os.path.join(templateLoc, 'defaultPidRules')
        if os.path.isfile(tplPath):
            rules.extend(_parse_ini_rules(tplPath))
    return rules


def _is_inherit(raw):
    return raw is None or str(raw).strip() == '' or str(raw).strip().lower() == 'inherit'


def _parse_level(raw, baseLevel):
    """Parse delta (default) or `ABSOLUTE <int>` refinement level."""
    if _is_inherit(raw):
        return int(baseLevel)
    tokens = str(raw).strip().split()
    if tokens[0].upper() == 'ABSOLUTE':
        if len(tokens) < 2:
            raise ValueError('ABSOLUTE requires an integer level: %r' % (raw,))
        return int(tokens[1])
    return int(baseLevel) + int(tokens[0])


def _parse_dist_ref(raw, baseLevel):
    """Parse `(dist level) ...` pairs (deltas by default, or `ABSOLUTE (...)`)."""
    if _is_inherit(raw):
        return []
    text = str(raw).strip()
    if text.lower() in ('none', 'off', 'false'):
        return []
    isAbs = False
    if text.upper().startswith('ABSOLUTE'):
        isAbs = True
        text = text[len('ABSOLUTE'):].strip()
    pairs = re.findall(r'\(\s*([+-]?[\d.eE+-]+)\s+([+-]?\d+)\s*\)', text)
    out = []
    for distStr, lvlStr in pairs:
        dist = float(distStr)
        lvl = int(lvlStr) if isAbs else (int(baseLevel) + int(lvlStr))
        out.append((dist, lvl))
    return out


def _parse_int_or_default(raw, default):
    if _is_inherit(raw):
        return default
    return int(str(raw).strip())


def _parse_float_or_default(raw, default):
    if _is_inherit(raw):
        return default
    val = str(raw).strip()
    if val.lower() in ('none', 'off'):
        return None
    return float(val)


def match_rule(pidName, rules):
    """Return the first rule matching `pidName` (or None).

    - Empty `prefix` matches everything (use on `[RULE_DEFAULT]`).
    - If `prefix` contains glob wildcards (`*`, `?`, `[`), matches the full
      PID name with `fnmatch.fnmatchcase`.
    - Otherwise, matches by case-sensitive prefix (`startswith`).
    """
    target = str(pidName)
    for rule in rules:
        prefix = rule.get('prefix', '')
        if prefix == '':
            return rule
        if any(ch in prefix for ch in ('*', '?', '[')):
            if fnmatch.fnmatchcase(target, prefix):
                return rule
        elif target.startswith(prefix):
            return rule
    return None


def resolve_pid(pidName, baseMeta, rules, baseCellSize, globalRef=None):
    """Resolve meshing and BC parameters for a single PID name.

    baseMeta keys (from GEOM row): scale, refinement, layers, expansion, wallmodel.
    globalRef (optional dict from [GLOBAL_REFINEMENT]) provides default
    LAYER_TYPE, FIRST_LAYER_HEIGHT, FINAL_LAYER_RATIO, FEAT_EDGE_LEVEL_INC.
    """
    gRef = globalRef or {}
    rule = match_rule(pidName, rules) or {'name': 'NONE', 'prefix': ''}

    baseLevel = int(baseMeta.get('refinement', 0))
    baseLayers = int(baseMeta.get('layers', 0))
    baseExpansion = float(baseMeta.get('expansion', 1.2))
    baseWallModel = str(baseMeta.get('wallmodel', 'high')).strip().lower()

    gLayerType = str(gRef.get('LAYER_TYPE', ['relative'])[0]).strip().lower()
    gFirstLayer = float(gRef.get('FIRST_LAYER_HEIGHT', ['0'])[0])
    gFinalRatio = float(gRef.get('FINAL_LAYER_RATIO', ['0.3'])[0])
    gEdgeInc = int(gRef.get('FEAT_EDGE_LEVEL_INC', ['1'])[0])

    refLevel = max(0, _parse_level(rule.get('ref_level'), baseLevel))
    cellSizeOverride = _parse_float_or_default(rule.get('cell_size'), None)
    cellSizeM = cellSizeOverride if cellSizeOverride is not None else (float(baseCellSize) / (2.0 ** refLevel))

    distRef = _parse_dist_ref(rule.get('dist_ref'), baseLevel)
    layers = max(0, _parse_int_or_default(rule.get('layers'), baseLayers))
    expansion = _parse_float_or_default(rule.get('expansion'), baseExpansion)
    edgeLevelInc = _parse_int_or_default(rule.get('edge_level_inc'), gEdgeInc)

    layerTypeRaw = rule.get('layer_type')
    if _is_inherit(layerTypeRaw):
        layerType = gLayerType if gLayerType in VALID_LAYER_TYPES else 'relative'
    else:
        layerType = str(layerTypeRaw).strip().lower()
        if layerType not in VALID_LAYER_TYPES:
            raise ValueError('Invalid layer_type %r in rule %s (expected relative or absolute)' % (layerType, rule['name']))

    firstLayerHeight = _parse_float_or_default(rule.get('first_layer_height'), gFirstLayer if gFirstLayer > 0.0 else None)
    finalLayerRatio = _parse_float_or_default(rule.get('final_layer_ratio'), gFinalRatio)
    minLayerThickness = _parse_float_or_default(rule.get('min_layer_thickness'), None)

    wallModelRaw = rule.get('wall_model')
    if _is_inherit(wallModelRaw):
        wallModel = baseWallModel if baseWallModel in VALID_WALL_MODELS else 'high'
    else:
        wallModel = str(wallModelRaw).strip().lower()
        if wallModel not in VALID_WALL_MODELS:
            raise ValueError('Invalid wall_model %r in rule %s (expected high/low/ally)' % (wallModel, rule['name']))

    bcType = str(rule.get('bc_type', 'wall')).strip().lower()
    if bcType not in VALID_BC_TYPES:
        raise ValueError('Invalid bc_type %r in rule %s (expected one of %s)' % (bcType, rule['name'], VALID_BC_TYPES))

    return {
        'pid': pidName,
        'safe_name': sanitize_pid_name(pidName),
        'matched_rule': rule['name'],
        'ref_level': refLevel,
        'cell_size_m': cellSizeM,
        'dist_ref': distRef,
        'edge_level_inc': edgeLevelInc,
        'layer_type': layerType,
        'layers': layers,
        'expansion': expansion,
        'first_layer_height': firstLayerHeight,
        'final_layer_ratio': finalLayerRatio,
        'min_layer_thickness': minLayerThickness,
        'wall_model': wallModel,
        'bc_type': bcType,
    }


def format_pid_report(resolvedRows):
    """Return a compact human-readable table summarizing PID rule matches."""
    if not resolvedRows:
        return 'No PIDs resolved.\n'
    header = '%-32s %-14s %4s %10s %6s %-9s %9s %6s %-10s' % (
        'PID', 'RULE', 'LVL', 'SIZE[m]', 'NLAY', 'LAY_TYPE', 'FLH/RATIO', 'WMOD', 'BC',
    )
    sep = '-' * len(header)
    lines = [header, sep]
    for r in resolvedRows:
        if r['layer_type'] == 'absolute' and r['first_layer_height'] is not None:
            sizeSpec = '%.3e' % r['first_layer_height']
        else:
            sizeSpec = '%.3g' % (r['final_layer_ratio'] if r['final_layer_ratio'] is not None else 0.0)
        lines.append('%-32s %-14s %4d %10.4g %6d %-9s %9s %6s %-10s' % (
            r['pid'][:32],
            r['matched_rule'][:14],
            r['ref_level'],
            r['cell_size_m'],
            r['layers'],
            r['layer_type'],
            sizeSpec,
            r['wall_model'],
            r['bc_type'],
        ))
    return '\n'.join(lines) + '\n'
