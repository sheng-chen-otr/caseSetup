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

#writes CalculiX 2.21 *INCLUDE-split FEA deck and local/Slurm run scripts

import os
import re
import math


def _cfgList(sectionCfg, key, default=None):
    #normalizes setupCore list-of-strings or scalar values into a list of strings (comma/space tolerant)
    if key not in sectionCfg:
        return list(default) if default is not None else []
    val = sectionCfg[key]
    if isinstance(val, (list, tuple)):
        tokens = []
        for v in val:
            tokens.extend(str(v).replace(',', ' ').split())
        return tokens
    s = str(val).replace(',', ' ').strip()
    return s.split() if s else []


def _cfgStr(sectionCfg, key, default=''):
    #returns a single string from a setupCore list or scalar config value
    if key not in sectionCfg:
        return str(default)
    val = sectionCfg[key]
    if isinstance(val, (list, tuple)):
        return ' '.join(str(v) for v in val).strip()
    return str(val).strip()


def _cfgFloat(sectionCfg, key, default=0.0):
    #returns a float from a setupCore list or scalar config value
    s = _cfgStr(sectionCfg, key, '')
    if not s:
        return float(default)
    return float(s.split()[0])


def _cfgInt(sectionCfg, key, default=0):
    #returns an int from a setupCore list or scalar config value
    s = _cfgStr(sectionCfg, key, '')
    if not s:
        return int(default)
    return int(float(s.split()[0]))


def _cfgBool(sectionCfg, key, default=False):
    #returns a bool from a setupCore list or scalar config value
    s = _cfgStr(sectionCfg, key, '').lower()
    if not s:
        return bool(default)
    return s in ('true', '1', 'yes', 'on')


def _builtinMaterials():
    #fallback SI material cards when templateLoc is not provided
    return {
        'SS316L': (
            '*MATERIAL, NAME=SS316L\n'
            '*ELASTIC\n193.0e9, 0.30\n'
            '*DENSITY\n8000.0\n'
            '*EXPANSION, ZERO=293.15\n1.60e-5\n'
            '*CONDUCTIVITY\n16.3\n'
            '*SPECIFIC HEAT\n500.0\n'
        ),
        'AL6061': (
            '*MATERIAL, NAME=AL6061\n'
            '*ELASTIC\n68.9e9, 0.33\n'
            '*DENSITY\n2700.0\n'
            '*EXPANSION, ZERO=293.15\n2.36e-5\n'
            '*CONDUCTIVITY\n167.0\n'
            '*SPECIFIC HEAT\n896.0\n'
        ),
        'STEEL4140': (
            '*MATERIAL, NAME=STEEL4140\n'
            '*ELASTIC\n205.0e9, 0.29\n'
            '*DENSITY\n7850.0\n'
            '*EXPANSION, ZERO=293.15\n1.23e-5\n'
            '*CONDUCTIVITY\n42.6\n'
            '*SPECIFIC HEAT\n473.0\n'
        ),
        'INCONEL718': (
            '*MATERIAL, NAME=INCONEL718\n'
            '*ELASTIC\n200.0e9, 0.29\n'
            '*DENSITY\n8190.0\n'
            '*EXPANSION, ZERO=293.15\n1.30e-5\n'
            '*CONDUCTIVITY\n11.4\n'
            '*SPECIFIC HEAT\n435.0\n'
        ),
    }


def _loadAndValidateMaterial(matName, templateLoc):
    #loads material card text and enforces guardrail 3 required keywords
    matText = None
    if templateLoc is not None:
        matPath = os.path.join(templateLoc, 'materialLibrary', matName)
        if os.path.isfile(matPath):
            with open(matPath, 'r') as f:
                matText = f.read()
    if matText is None:
        defaultLoc = os.path.join(
            os.path.dirname(os.path.abspath(__file__)),
            'setupTemplates', 'fea', 'materialLibrary', matName
        )
        if os.path.isfile(defaultLoc):
            with open(defaultLoc, 'r') as f:
                matText = f.read()
    if matText is None:
        builtins = _builtinMaterials()
        if matName in builtins:
            matText = builtins[matName]
    if matText is None:
        raise ValueError('Material %s not found in materialLibrary' % matName)

    requiredCards = ['*ELASTIC', '*DENSITY', '*EXPANSION', '*CONDUCTIVITY', '*SPECIFIC HEAT']
    upperLines = [ln.strip().upper() for ln in matText.splitlines() if ln.strip()]
    missing = []
    for card in requiredCards:
        if not any(ln.startswith(card) for ln in upperLines):
            missing.append(card)
    if missing:
        raise ValueError(
            'Guardrail 3: material %s missing required card(s): %s'
            % (matName, ', '.join(missing))
        )
    if not matText.endswith('\n'):
        matText += '\n'
    return matText


def _findSurface(meshInfo, pid, partName=None):
    #resolves a CalculiX surface name for a PID from meshInfo
    if partName and partName in meshInfo:
        surfs = meshInfo[partName].get('surfaces', {})
        if pid in surfs:
            return surfs[pid]
    for pData in meshInfo.values():
        surfs = pData.get('surfaces', {})
        if pid in surfs:
            return surfs[pid]
    return pid


def _hasSurface(meshInfo, pid):
    #checks whether pid maps to an actual surface in meshInfo
    for pData in meshInfo.values():
        if pid in pData.get('surfaces', {}):
            return True
    return False


def _findNset(meshInfo, pid, partName=None):
    #resolves a CalculiX nset name for a PID from meshInfo
    if partName and partName in meshInfo:
        nsets = meshInfo[partName].get('nsets', {})
        if pid in nsets:
            return nsets[pid]
    for pData in meshInfo.values():
        nsets = pData.get('nsets', {})
        if pid in nsets:
            return nsets[pid]
    return pid


def _findCentroid(meshInfo, pid, partName=None):
    #resolves a PID centroid from meshInfo or returns origin
    if partName and partName in meshInfo:
        cents = meshInfo[partName].get('centroids', {})
        if pid in cents:
            c = cents[pid]
            return (float(c[0]), float(c[1]), float(c[2]))
    for pData in meshInfo.values():
        cents = pData.get('centroids', {})
        if pid in cents:
            c = cents[pid]
            return (float(c[0]), float(c[1]), float(c[2]))
    return (0.0, 0.0, 0.0)


def _orthonormalBasis(axisVec):
    #builds two unit vectors perpendicular to axisVec for *TRANSFORM TYPE=R
    ax = [float(x) for x in axisVec]
    mag = math.sqrt(sum(v * v for v in ax))
    if mag <= 0.0:
        ax = [0.0, 0.0, 1.0]
    else:
        ax = [v / mag for v in ax]
    ref = [1.0, 0.0, 0.0] if abs(ax[0]) < 0.9 else [0.0, 1.0, 0.0]
    e1 = [
        ref[1] * ax[2] - ref[2] * ax[1],
        ref[2] * ax[0] - ref[0] * ax[2],
        ref[0] * ax[1] - ref[1] * ax[0],
    ]
    e1Mag = math.sqrt(sum(v * v for v in e1))
    e1 = [v / e1Mag for v in e1]
    e2 = [
        ax[1] * e1[2] - ax[2] * e1[1],
        ax[2] * e1[0] - ax[0] * e1[2],
        ax[0] * e1[1] - ax[1] * e1[0],
    ]
    return e1, e2


def _parsePoint(sectionCfg, key, default=(0.0, 0.0, 0.0), scale=1.0):
    #parses a 3D coordinate or 'auto' into (x, y, z) in meters (scales explicit coords by scale)
    s = _cfgStr(sectionCfg, key, 'auto')
    if not s or s.lower() == 'auto':
        return default
    parts = s.replace(',', ' ').split()
    if len(parts) >= 3:
        return (float(parts[0]) * scale, float(parts[1]) * scale, float(parts[2]) * scale)
    return default


def _writeMaster(outDir, caseCfg, meshInfo):
    #writes master.inp with *INCLUDE statements and initial temperature before steps
    solverCfg = caseCfg.get('SOLVER', {})
    generalCfg = caseCfg.get('GENERAL', {})
    analysisType = _cfgStr(solverCfg, 'ANALYSIS_TYPE', 'thermomechanical').lower()
    hasAnyThermal = any(
        k.startswith(('FILM-', 'TEMP-', 'FLUX-')) for k in caseCfg
    )
    tInit = _cfgStr(solverCfg, 'T_INITIAL', _cfgStr(generalCfg, 'T_REF', '293.15'))

    lines = [
        '*INCLUDE, INPUT=mesh.inp',
        '*INCLUDE, INPUT=materials.inp',
        '*INCLUDE, INPUT=bcs.inp',
    ]
    if tInit and (analysisType != 'mechanical' or hasAnyThermal):
        nsets = [pData['nset'] for pData in meshInfo.values() if 'nset' in pData]
        if not nsets:
            nsets = ['NALL']
        lines.append('*INITIAL CONDITIONS, TYPE=TEMPERATURE')
        for ns in nsets:
            lines.append('%s, %s' % (ns, tInit))
    lines.append('*INCLUDE, INPUT=steps.inp')

    masterPath = os.path.join(outDir, 'master.inp')
    with open(masterPath, 'w') as f:
        f.write('\n'.join(lines) + '\n')
    return masterPath


def _writeMaterials(outDir, caseCfg, meshInfo, templateLoc):
    #writes materials.inp with validated material cards and *SOLID SECTIONs
    partSections = {k: v for k, v in caseCfg.items() if k.startswith('PART-')}
    generalCfg = caseCfg.get('GENERAL', {})
    tRef = _cfgStr(generalCfg, 'T_REF', '')
    writtenMats = {}
    matBlocks = []
    solidBlocks = []

    for secName, secCfg in partSections.items():
        partName = secName[len('PART-'):]
        matName = _cfgStr(secCfg, 'MATERIAL', 'SS316L')
        if matName not in writtenMats:
            matText = _loadAndValidateMaterial(matName, templateLoc)
            if tRef:
                matText = re.sub(
                    r'(?i)(\*EXPANSION\s*,\s*ZERO\s*=\s*)[^\s,]+',
                    r'\g<1>%s' % tRef,
                    matText,
                )
            writtenMats[matName] = matText
            matBlocks.append(writtenMats[matName].rstrip('\n'))

        elset = partName
        if partName in meshInfo and 'elset' in meshInfo[partName]:
            elset = meshInfo[partName]['elset']
        solidBlocks.append('*SOLID SECTION, ELSET=%s, MATERIAL=%s' % (elset, matName))

    matPath = os.path.join(outDir, 'materials.inp')
    with open(matPath, 'w') as f:
        content = '\n'.join(matBlocks + solidBlocks)
        f.write((content + '\n') if content else '')
    return matPath


def _writeBcs(outDir, caseCfg, meshInfo):
    #writes bcs.inp for FIX, SYM, FORC, TIE, CONT, JOINT, and REM sections
    totalNodes = sum(int(p.get('nodeCount', 0)) for p in meshInfo.values())
    totalElems = sum(int(p.get('elemCount', 0)) for p in meshInfo.values())
    nextNodeId = max(totalNodes + 1000, 100001)
    nextElemId = max(totalElems + 1000, 100001)

    generalCfg = caseCfg.get('GENERAL', {})
    geomUnits = _cfgStr(generalCfg, 'GEOM_UNITS', 'm').lower()
    coordScale = 0.001 if geomUnits == 'mm' else 1.0

    lines = []
    forcRefNodes = {}
    remLoadNodes = {}
    constraintRefNsets = []
    dofMap = {'X': 1, 'Y': 2, 'Z': 3, '1': 1, '2': 2, '3': 3}

    for secName, secCfg in caseCfg.items():
        if secName.startswith('FIX-'):
            name = secName[len('FIX-'):]
            fixType = _cfgStr(secCfg, 'TYPE', 'DISTRIBUTING').upper()
            dofs = [int(d) for d in _cfgList(secCfg, 'DOFS', ['1', '2', '3', '4', '5', '6'])]
            if fixType == 'DIRECT':
                nset = _findNset(meshInfo, secName)
                #C3D10 solid nodes only have translational DOFs 1-3
                solidDofs = [d for d in dofs if d in (1, 2, 3)]
                if not solidDofs:
                    solidDofs = [1, 2, 3]
                lines.append('*BOUNDARY')
                for d in solidDofs:
                    lines.append('%s, %d, %d' % (nset, d, d))
                constraintRefNsets.append(nset)
            elif fixType == 'RIGID BODY':
                refId = nextNodeId
                rotId = nextNodeId + 1
                nextNodeId += 2
                refNset = 'REF_FIX_%s' % name
                rotNset = 'ROT_FIX_%s' % name
                px, py, pz = _parsePoint(secCfg, 'REF_POINT', _findCentroid(meshInfo, secName), scale=coordScale)
                nset = _findNset(meshInfo, secName)
                lines.append('*NODE, NSET=%s' % refNset)
                lines.append('%d, %.6g, %.6g, %.6g' % (refId, px, py, pz))
                lines.append('*NODE, NSET=%s' % rotNset)
                lines.append('%d, %.6g, %.6g, %.6g' % (rotId, px, py, pz))
                lines.append('*RIGID BODY, NSET=%s, REF NODE=%d, ROT NODE=%d' % (nset, refId, rotId))
                transDofs = [d for d in dofs if d <= 3]
                rotDofs = [d - 3 for d in dofs if d > 3]
                if transDofs or rotDofs:
                    lines.append('*BOUNDARY')
                    for d in transDofs:
                        lines.append('%s, %d, %d' % (refNset, d, d))
                    for d in rotDofs:
                        lines.append('%s, %d, %d' % (rotNset, d, d))
                constraintRefNsets.append(refNset)
            else:
                refId = nextNodeId
                nextNodeId += 1
                refNset = 'REF_FIX_%s' % name
                px, py, pz = _parsePoint(secCfg, 'REF_POINT', _findCentroid(meshInfo, secName), scale=coordScale)
                surf = _findSurface(meshInfo, secName)
                lines.append('*NODE, NSET=%s' % refNset)
                lines.append('%d, %.6g, %.6g, %.6g' % (refId, px, py, pz))
                lines.append(
                    '*COUPLING, CONSTRAINT NAME=COUP_FIX_%s, REF NODE=%d, SURFACE=%s'
                    % (name, refId, surf)
                )
                if fixType == 'DISTRIBUTING':
                    lines.append('*DISTRIBUTING')
                    lines.append('1, 6' if any(d > 3 for d in dofs) else '1, 3')
                else:
                    lines.append('*KINEMATIC')
                    lines.append('1, 3')
                lines.append('*BOUNDARY')
                for d in dofs:
                    lines.append('%s, %d, %d' % (refNset, d, d))
                constraintRefNsets.append(refNset)

        elif secName.startswith('SYM-'):
            normal = _cfgStr(secCfg, 'NORMAL', 'X').upper()
            dof = dofMap.get(normal, 1)
            nset = _findNset(meshInfo, secName)
            lines.append('*BOUNDARY')
            lines.append('%s, %d, %d' % (nset, dof, dof))

        elif secName.startswith('FORC-'):
            name = secName[len('FORC-'):]
            coupType = _cfgStr(secCfg, 'COUPLING', 'DISTRIBUTING').upper()
            coupKw = '*KINEMATIC' if coupType == 'KINEMATIC' else '*DISTRIBUTING'
            refId = nextNodeId
            nextNodeId += 1
            refNset = 'REF_FORC_%s' % name
            px, py, pz = _parsePoint(secCfg, 'REF_POINT', _findCentroid(meshInfo, secName), scale=coordScale)
            surf = _findSurface(meshInfo, secName)
            lines.append('*NODE, NSET=%s' % refNset)
            lines.append('%d, %.6g, %.6g, %.6g' % (refId, px, py, pz))
            lines.append(
                '*COUPLING, CONSTRAINT NAME=COUP_FORC_%s, REF NODE=%d, SURFACE=%s'
                % (name, refId, surf)
            )
            lines.append(coupKw)
            lines.append('1, 3')
            forcRefNodes[secName] = {'nodeId': refId, 'nset': refNset, 'cfg': secCfg}

        elif secName.startswith('TIE-'):
            name = secName[len('TIE-'):]
            masterPart = _cfgStr(secCfg, 'MASTER_PART', '')
            slavePart = _cfgStr(secCfg, 'SLAVE_PART', '')
            tol = _cfgFloat(secCfg, 'POSITION_TOL', 0.001)
            slaveSurf = _findSurface(meshInfo, secName, slavePart or None)
            masterSurf = _findSurface(meshInfo, secName, masterPart or None)
            lines.append('*TIE, NAME=TIE_%s, POSITION TOLERANCE=%.6g' % (name, tol))
            lines.append('%s, %s' % (slaveSurf, masterSurf))

        elif secName.startswith('CONT-'):
            name = secName[len('CONT-'):]
            masterPart = _cfgStr(secCfg, 'MASTER_PART', '')
            slavePart = _cfgStr(secCfg, 'SLAVE_PART', '')
            friction = _cfgFloat(secCfg, 'FRICTION', 0.15)
            kNormal = _cfgFloat(secCfg, 'K_NORMAL', 1.0e11)
            adjust = _cfgFloat(secCfg, 'ADJUST', 0.0005)
            intName = 'INT_CONT_%s' % name
            slaveSurf = _findSurface(meshInfo, secName, slavePart or None)
            masterSurf = _findSurface(meshInfo, secName, masterPart or None)
            lines.append('*SURFACE INTERACTION, NAME=%s' % intName)
            lines.append('*SURFACE BEHAVIOR, PRESSURE-OVERCLOSURE=LINEAR')
            lines.append('%.6g' % kNormal)
            if friction > 0.0:
                lines.append('*FRICTION')
                lines.append('%.6g, 1.0e7' % friction)
            adjStr = (', ADJUST=%.6g' % adjust) if adjust > 0.0 else ''
            lines.append(
                '*CONTACT PAIR, INTERACTION=%s, TYPE=SURFACE TO SURFACE%s'
                % (intName, adjStr)
            )
            lines.append('%s, %s' % (slaveSurf, masterSurf))

        elif secName.startswith('JOINT-'):
            name = secName[len('JOINT-'):]
            partA = _cfgStr(secCfg, 'PART_A', '')
            partB = _cfgStr(secCfg, 'PART_B', '')
            jointType = _cfgStr(secCfg, 'JOINT_TYPE', 'REVOLUTE').upper()
            axisList = _cfgList(secCfg, 'AXIS', ['0.0', '1.0', '0.0'])
            cx, cy, cz = _parsePoint(
                secCfg, 'CENTER', _findCentroid(meshInfo, secName, partA or None), scale=coordScale
            )
            coupType = _cfgStr(secCfg, 'COUPLING', 'DISTRIBUTING').upper()
            coupKw = '*KINEMATIC' if coupType == 'KINEMATIC' else '*DISTRIBUTING'
            #*KINEMATIC under *COUPLING only accepts DOFs 1..3 in CalculiX 2.21
            coupDofLine = '1, 3' if coupType == 'KINEMATIC' else '1, 6'

            refA = nextNodeId
            refB = nextNodeId + 1
            nextNodeId += 2
            nsetA = 'REF_JNT_%s_A' % name
            nsetB = 'REF_JNT_%s_B' % name
            oriName = 'ORI_JNT_%s' % name
            surfA = _findSurface(meshInfo, secName, partA or None)
            surfB = _findSurface(meshInfo, secName, partB or None)

            e1, e2 = _orthonormalBasis(axisList)
            tStr = '%.6g, %.6g, %.6g, %.6g, %.6g, %.6g' % (
                e1[0], e1[1], e1[2], e2[0], e2[1], e2[2]
            )
            lines.append('*ORIENTATION, NAME=%s, SYSTEM=RECTANGULAR' % oriName)
            lines.append(tStr)

            lines.append('*NODE, NSET=%s' % nsetA)
            lines.append('%d, %.6g, %.6g, %.6g' % (refA, cx, cy, cz))
            lines.append('*NODE, NSET=%s' % nsetB)
            lines.append('%d, %.6g, %.6g, %.6g' % (refB, cx, cy, cz))
            lines.append(
                '*COUPLING, CONSTRAINT NAME=COUP_JNT_%s_A, REF NODE=%d, SURFACE=%s, ORIENTATION=%s'
                % (name, refA, surfA, oriName)
            )
            lines.append(coupKw)
            lines.append(coupDofLine)
            lines.append(
                '*COUPLING, CONSTRAINT NAME=COUP_JNT_%s_B, REF NODE=%d, SURFACE=%s, ORIENTATION=%s'
                % (name, refB, surfB, oriName)
            )
            lines.append(coupKw)
            lines.append(coupDofLine)

            lines.append('*TRANSFORM, NSET=%s, TYPE=R' % nsetA)
            lines.append(tStr)
            lines.append('*TRANSFORM, NSET=%s, TYPE=R' % nsetB)
            lines.append(tStr)

            if jointType == 'CYLINDRICAL':
                tiedDofs = [1, 2, 4, 5]
            elif jointType == 'TRANSLATIONAL':
                tiedDofs = [1, 2, 4, 5, 6]
            else:
                tiedDofs = [1, 2, 3, 4, 5]

            for d in tiedDofs:
                lines.append('*EQUATION')
                lines.append('2')
                lines.append('%d, %d, 1.0, %d, %d, -1.0' % (refA, d, refB, d))

        elif secName.startswith('REM-'):
            name = secName[len('REM-'):]
            px, py, pz = _parsePoint(secCfg, 'POINT', _findCentroid(meshInfo, secName), scale=coordScale)
            coupType = _cfgStr(secCfg, 'COUPLING', 'DISTRIBUTING').upper()
            coupKw = '*KINEMATIC' if coupType == 'KINEMATIC' else '*DISTRIBUTING'
            mass = _cfgFloat(secCfg, 'MASS', 0.0)
            dofs = [int(d) for d in _cfgList(secCfg, 'DOFS', [])]
            fx = _cfgFloat(secCfg, 'FX', 0.0)
            fy = _cfgFloat(secCfg, 'FY', 0.0)
            fz = _cfgFloat(secCfg, 'FZ', 0.0)

            refId = nextNodeId
            nextNodeId += 1
            refNset = 'REF_REM_%s' % name
            surf = _findSurface(meshInfo, secName)
            lines.append('*NODE, NSET=%s' % refNset)
            lines.append('%d, %.6g, %.6g, %.6g' % (refId, px, py, pz))
            lines.append(
                '*COUPLING, CONSTRAINT NAME=COUP_REM_%s, REF NODE=%d, SURFACE=%s'
                % (name, refId, surf)
            )
            lines.append(coupKw)
            if coupType == 'KINEMATIC':
                lines.append('1, 3')
            else:
                lines.append('1, 6' if any(d > 3 for d in dofs) else '1, 3')

            if mass > 0.0:
                elemId = nextElemId
                nextElemId += 1
                elsetMass = 'EL_MASS_%s' % name
                lines.append('*ELEMENT, TYPE=MASS, ELSET=%s' % elsetMass)
                lines.append('%d, %d' % (elemId, refId))
                lines.append('*MASS, ELSET=%s' % elsetMass)
                lines.append('%.6g' % mass)

            if dofs:
                lines.append('*BOUNDARY')
                for d in dofs:
                    lines.append('%s, %d, %d' % (refNset, d, d))
                constraintRefNsets.append(refNset)

            if fx != 0.0 or fy != 0.0 or fz != 0.0:
                remLoadNodes[secName] = {'nodeId': refId, 'fx': fx, 'fy': fy, 'fz': fz}

    bcsPath = os.path.join(outDir, 'bcs.inp')
    with open(bcsPath, 'w') as f:
        f.write(('\n'.join(lines) + '\n') if lines else '')
    return bcsPath, forcRefNodes, remLoadNodes, constraintRefNsets


def _writeSteps(outDir, caseCfg, meshInfo, loadCases, forcRefNodes, remLoadNodes, constraintRefNsets):
    #writes steps.inp enforcing guardrails 1, 2, 4, and 5
    solverCfg = caseCfg.get('SOLVER', {})
    analysisType = _cfgStr(solverCfg, 'ANALYSIS_TYPE', 'thermomechanical').lower()

    filmSecs = {k: v for k, v in caseCfg.items() if k.startswith('FILM-')}
    tempSecs = {k: v for k, v in caseCfg.items() if k.startswith('TEMP-')}
    fluxSecs = {k: v for k, v in caseCfg.items() if k.startswith('FLUX-')}
    presSecs = {k: v for k, v in caseCfg.items() if k.startswith('PRES-')}

    hasAnchor = bool(filmSecs or tempSecs)
    hasAnyThermal = bool(filmSecs or tempSecs or fluxSecs)
    lines = []

    #guardrail 2: steady-state thermal step requires at least one FILM- or TEMP- anchor
    if analysisType == 'thermomechanical' or hasAnyThermal:
        if not hasAnchor:
            raise ValueError(
                'Guardrail 2: thermal step requires at least one FILM- or TEMP- anchor'
            )
        lines.append('*STEP')
        lines.append('*HEAT TRANSFER, STEADY STATE')
        lines.append('1.0, 1.0')
        if tempSecs:
            lines.append('*BOUNDARY')
            for secName, secCfg in tempSecs.items():
                nset = _findNset(meshInfo, secName)
                tVal = _cfgFloat(secCfg, 'VALUE', 300.0)
                lines.append('%s, 11, 11, %.6g' % (nset, tVal))
        #guardrail 1: separate *FILM and *DFLUX keyword block per entry
        for secName, secCfg in filmSecs.items():
            surf = _findSurface(meshInfo, secName)
            tSink = _cfgFloat(secCfg, 'T_SINK', 300.0)
            hCoeff = _cfgFloat(secCfg, 'H_COEFF', 50.0)
            lines.append('*FILM')
            lines.append('%s, F, %.6g, %.6g' % (surf, tSink, hCoeff))
        for secName, secCfg in fluxSecs.items():
            surf = _findSurface(meshInfo, secName)
            qVal = _cfgFloat(secCfg, 'VALUE', 0.0)
            lines.append('*DFLUX')
            lines.append('%s, S, %.6g' % (surf, qVal))
        lines.append('*NODE FILE')
        lines.append('NT')
        lines.append('*END STEP')

    #guardrail 4: optional modal frequency check
    if _cfgBool(solverCfg, 'MODAL_CHECK', False):
        nModes = _cfgInt(solverCfg, 'MODAL_MODES', 5)
        lines.append('*STEP')
        lines.append('*FREQUENCY')
        lines.append('%d' % nModes)
        lines.append('*NODE FILE')
        lines.append('U')
        lines.append('*END STEP')

    #guardrail 5: one static step per loadCase with -accelZ gravity and RF output
    solverName = _cfgStr(solverCfg, 'SOLVER_NAME', 'PARDISO')
    nlgeom = _cfgBool(solverCfg, 'NLGEOM', True)
    gravStr = _cfgList(solverCfg, 'GRAVITY', ['0.0', '0.0', '-9.81'])
    gx = float(gravStr[0]) if len(gravStr) > 0 else 0.0
    gy = float(gravStr[1]) if len(gravStr) > 1 else 0.0
    gz = float(gravStr[2]) if len(gravStr) > 2 else -9.81

    elsetBodies = []
    for partName, pData in meshInfo.items():
        if 'elset' not in pData:
            continue
        partCfg = caseCfg.get('PART-' + partName, {})
        bodyType = _cfgStr(partCfg, 'BODY', 'piston').lower()
        elsetBodies.append((pData['elset'], bodyType))
    if not elsetBodies:
        elsetBodies = [('EALL', 'piston')]

    casesToWrite = loadCases if loadCases else [{'name': 'default', 'pressures': {}, 'accelZ': 0.0, 'pinLoads': {}}]
    for lcIdx, lc in enumerate(casesToWrite):
        lines.append('*STEP, NLGEOM' if nlgeom else '*STEP')
        lines.append('*STATIC, SOLVER=%s' % solverName if solverName else '*STATIC')

        accelZPist = float(lc.get('accelZ', 0.0))
        accelZDisp = float(lc.get('accelZDisp', accelZPist))
        dloadCount = 0
        for elset, bodyType in elsetBodies:
            if bodyType == 'static':
                aPart = 0.0
            elif bodyType == 'displacer':
                aPart = accelZDisp
            else:
                aPart = accelZPist
            gzEff = gz - aPart
            gMag = math.sqrt(gx * gx + gy * gy + gzEff * gzEff)
            if gMag > 0.0:
                nx, ny, nz = gx / gMag, gy / gMag, gzEff / gMag
                #guardrail 1: separate *DLOAD block per elset, OP=NEW on first block
                lines.append('*DLOAD, OP=NEW' if dloadCount == 0 else '*DLOAD')
                lines.append(
                    '%s, GRAV, %.6g, %.6g, %.6g, %.6g'
                    % (elset, gMag, nx, ny, nz)
                )
                dloadCount += 1
        if dloadCount == 0 and lcIdx > 0:
            #clear body forces from earlier step when net gravity + inertia is zero
            lines.append('*DLOAD, OP=NEW')
            lines.append('%s, GRAV, 0.0, 0.0, 0.0, -1.0' % elsetBodies[0][0])

        pressures = lc.get('pressures', {})
        writtenPres = set()
        dsloadCount = 0
        for secName, secCfg in presSecs.items():
            source = _cfgStr(secCfg, 'SOURCE', 'manual').lower()
            cfdPatch = _cfgStr(secCfg, 'CFD_PATCH', '')
            if source == 'cfd':
                if cfdPatch and cfdPatch in pressures:
                    pVal = pressures[cfdPatch]
                elif secName in pressures:
                    pVal = pressures[secName]
                elif secName[len('PRES-'):] in pressures:
                    pVal = pressures[secName[len('PRES-'):]]
                else:
                    print('\t\tWARNING: CFD pressure patch not found for %s, using VALUE' % secName)
                    pVal = _cfgFloat(secCfg, 'VALUE', 0.0)
            else:
                pVal = _cfgFloat(secCfg, 'VALUE', 0.0)
            surf = _findSurface(meshInfo, secName)
            #guardrail 1: separate *DSLOAD block per pressure entry, OP=NEW on first block
            lines.append('*DSLOAD, OP=NEW' if dsloadCount == 0 else '*DSLOAD')
            lines.append('%s, P, %.6g' % (surf, float(pVal)))
            dsloadCount += 1
            writtenPres.add(secName)
            if cfdPatch:
                writtenPres.add(cfdPatch)

        for pKey, pVal in pressures.items():
            if pKey not in writtenPres and ('PRES-' + pKey) not in writtenPres:
                if not _hasSurface(meshInfo, pKey):
                    continue
                surf = _findSurface(meshInfo, pKey)
                lines.append('*DSLOAD, OP=NEW' if dsloadCount == 0 else '*DSLOAD')
                lines.append('%s, P, %.6g' % (surf, float(pVal)))
                dsloadCount += 1

        pinLoads = lc.get('pinLoads', {})
        cloadLines = []
        for secName, refInfo in forcRefNodes.items():
            secCfg = refInfo['cfg']
            source = _cfgStr(secCfg, 'SOURCE', 'manual').lower()
            loadName = _cfgStr(secCfg, 'LOAD_NAME', '')
            if source == 'kinematic':
                if loadName and loadName in pinLoads:
                    fx, fy, fz = pinLoads[loadName]
                elif secName in pinLoads:
                    fx, fy, fz = pinLoads[secName]
                elif secName[len('FORC-'):] in pinLoads:
                    fx, fy, fz = pinLoads[secName[len('FORC-'):]]
                else:
                    print('\t\tWARNING: kinematic load %r not found for %s, using FX/FY/FZ' % (loadName, secName))
                    fx = _cfgFloat(secCfg, 'FX', 0.0)
                    fy = _cfgFloat(secCfg, 'FY', 0.0)
                    fz = _cfgFloat(secCfg, 'FZ', 0.0)
            else:
                fx = _cfgFloat(secCfg, 'FX', 0.0)
                fy = _cfgFloat(secCfg, 'FY', 0.0)
                fz = _cfgFloat(secCfg, 'FZ', 0.0)
            refId = refInfo['nodeId']
            cloadLines.append('%d, 1, %.6g' % (refId, float(fx)))
            cloadLines.append('%d, 2, %.6g' % (refId, float(fy)))
            cloadLines.append('%d, 3, %.6g' % (refId, float(fz)))

        for remInfo in remLoadNodes.values():
            refId = remInfo['nodeId']
            cloadLines.append('%d, 1, %.6g' % (refId, remInfo['fx']))
            cloadLines.append('%d, 2, %.6g' % (refId, remInfo['fy']))
            cloadLines.append('%d, 3, %.6g' % (refId, remInfo['fz']))

        if cloadLines:
            lines.append('*CLOAD, OP=NEW')
            lines.extend(cloadLines)

        lines.append('*NODE FILE')
        lines.append('U, NT')
        lines.append('*EL FILE')
        lines.append('S, E')
        for refNset in constraintRefNsets:
            lines.append('*NODE PRINT, NSET=%s, TOTALS=YES' % refNset)
            lines.append('RF')
        lines.append('*END STEP')

    stepsPath = os.path.join(outDir, 'steps.inp')
    with open(stepsPath, 'w') as f:
        f.write(('\n'.join(lines) + '\n') if lines else '')
    return stepsPath


def _writeRunScript(outDir, caseCfg, meshOnCluster=False, setupName='fea-alliance', remesh=False):
    #writes local runCcx.sh or slurm submitCcx.sh and marks executable
    clusterCfg = caseCfg.get('CLUSTER', {})
    runMode = _cfgStr(clusterCfg, 'RUN_MODE', 'local').lower()
    ccxBin = _cfgStr(clusterCfg, 'CCX_BIN', 'ccx')
    envSetup = _cfgStr(clusterCfg, 'ENV_SETUP', '')
    convertVtu = _cfgBool(clusterCfg, 'CONVERT_VTU', True)

    if runMode == 'slurm':
        cpus = _cfgInt(clusterCfg, 'CPUS_PER_TASK', _cfgInt(clusterCfg, 'THREADS', 16))
        mem = _cfgStr(clusterCfg, 'MEM', '64G')
        wallTime = _cfgStr(clusterCfg, 'TIME', '02:00:00')
        account = _cfgStr(clusterCfg, 'ACCOUNT', 'def-account')
        jobName = _cfgStr(clusterCfg, 'JOB_NAME', 'ccx_job')
        scriptPath = os.path.join(outDir, 'submitCcx.sh')
        lines = [
            '#!/bin/bash',
            '#SBATCH --nodes=1',
            '#SBATCH --ntasks=1',
            '#SBATCH --cpus-per-task=%d' % cpus,
            '#SBATCH --mem=%s' % mem,
            '#SBATCH --time=%s' % wallTime,
            '#SBATCH --account=%s' % account,
            '#SBATCH --job-name=%s' % jobName,
            '',
        ]
        if envSetup:
            lines.append(envSetup)
        lines.append('set -e')
        lines.append('export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK')
        lines.append('export OMP_PROC_BIND=close')
        if meshOnCluster:
            clusterPy = _cfgStr(clusterCfg, 'CLUSTER_PYTHON', 'python3')
            clusterFea = _cfgStr(clusterCfg, 'CLUSTER_FEASETUP', '$HOME/caseSetup/feaSetup.py')
            remeshFlag = ' --remesh' if remesh else ''
            lines.append('%s %s -c . -s %s --onCluster%s' % (clusterPy, clusterFea, setupName, remeshFlag))
        lines.append('%s -i master' % ccxBin)
    else:
        threads = _cfgInt(clusterCfg, 'THREADS', 16)
        scriptPath = os.path.join(outDir, 'runCcx.sh')
        lines = ['#!/bin/bash']
        if envSetup:
            lines.append(envSetup)
        lines.append('set -e')
        lines.append('export OMP_NUM_THREADS=%d' % threads)
        lines.append('export OMP_PROC_BIND=close')
        lines.append('%s -i master' % ccxBin)

    if convertVtu:
        lines.extend([
            'if [ -s master.frd ] && python3 -c "import ccx2paraview" 2>/dev/null; then',
            '    python3 -c "import ccx2paraview; ccx2paraview.Converter(\'master.frd\', [\'vtu\']).run()"',
            'fi',
        ])

    with open(scriptPath, 'w') as f:
        f.write('\n'.join(lines) + '\n')
    os.chmod(scriptPath, 0o755)
    return scriptPath


def writeClusterSubmitScript(outDir, caseCfg, setupName='fea-alliance', remesh=False):
    #writes submitCcx.sh configured to mesh and build the deck on the Slurm compute node
    os.makedirs(outDir, exist_ok=True)
    return _writeRunScript(outDir, caseCfg, meshOnCluster=True, setupName=setupName, remesh=remesh)


def writeDeck(caseCfg, meshInfo, loadCases, outDir='.', templateLoc=None, writeRunScript=True):
    #writes *INCLUDE-split CalculiX deck and run script into outDir
    os.makedirs(outDir, exist_ok=True)
    print('\n\tWriting CalculiX deck to %s...' % outDir)

    masterPath = _writeMaster(outDir, caseCfg, meshInfo)
    materialsPath = _writeMaterials(outDir, caseCfg, meshInfo, templateLoc)
    bcsPath, forcRefNodes, remLoadNodes, constraintRefNsets = _writeBcs(outDir, caseCfg, meshInfo)
    stepsPath = _writeSteps(
        outDir, caseCfg, meshInfo, loadCases,
        forcRefNodes, remLoadNodes, constraintRefNsets
    )
    written = [masterPath, materialsPath, bcsPath, stepsPath]
    if writeRunScript:
        scriptPath = _writeRunScript(outDir, caseCfg)
        written.append(scriptPath)

    for p in written:
        print('\t\twrote %s' % os.path.basename(p))
    return written


def verifyReactions(datFile, expectedFz, tol=0.05, stepIndex=-1):
    #parses CalculiX .dat forces/total force blocks grouped by step and checks RF3 equilibrium
    with open(datFile, 'r') as f:
        lines = f.readlines()

    totalBlocks = []
    nodeBlocks = []
    mode = None
    currentSet = ''
    currentTime = 0.0
    currentSum = 0.0
    timeRe = re.compile(r'time\s+([+-]?\d+(?:\.\d*)?(?:[eE][+-]?\d+)?)')
    setRe = re.compile(r'for\s+set\s+(\S+)')

    def _flushBlock():
        if mode == 'total':
            totalBlocks.append((currentSet, currentTime, currentSum))
        elif mode == 'forces':
            nodeBlocks.append((currentSet, currentTime, currentSum))

    for ln in lines:
        low = ln.strip().lower()
        if low.startswith('total force'):
            _flushBlock()
            mode = 'total'
            m = timeRe.search(low)
            s = setRe.search(low)
            currentTime = float(m.group(1)) if m else 0.0
            currentSet = s.group(1) if s else ''
            currentSum = 0.0
            continue
        if low.startswith('forces (fx,fy,fz)'):
            _flushBlock()
            mode = 'forces'
            m = timeRe.search(low)
            s = setRe.search(low)
            currentTime = float(m.group(1)) if m else 0.0
            currentSet = s.group(1) if s else ''
            currentSum = 0.0
            continue
        if mode is not None:
            tokens = ln.strip().split()
            if not tokens:
                continue
            try:
                if mode == 'total' and len(tokens) >= 3:
                    currentSum += float(tokens[2])
                elif mode == 'forces' and len(tokens) >= 4:
                    currentSum += float(tokens[3])
                else:
                    _flushBlock()
                    mode = None
            except ValueError:
                _flushBlock()
                mode = None

    _flushBlock()
    blocks = totalBlocks if totalBlocks else nodeBlocks
    if not blocks:
        raise ValueError('No reaction force block found in %s' % datFile)

    #group blocks by step: a repeated set name or a time change starts a new step/increment
    stepGroups = []
    seenSets = set()
    prevTime = None
    for setName, tVal, fz in blocks:
        isNewGroup = (
            not stepGroups
            or (setName and setName in seenSets)
            or (prevTime is not None and abs(tVal - prevTime) > 1e-12)
        )
        if isNewGroup:
            stepGroups.append([fz])
            seenSets = {setName} if setName else set()
        else:
            stepGroups[-1].append(fz)
            if setName:
                seenSets.add(setName)
        prevTime = tVal

    rf3 = sum(stepGroups[stepIndex])
    relError = abs(rf3 + expectedFz) / max(abs(expectedFz), 1.0)
    passed = relError <= tol
    return {
        'rf3': rf3,
        'expectedFz': expectedFz,
        'relError': relError,
        'passed': passed,
        'stepCount': len(stepGroups),
    }
