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

#automated 3D thermo-mechanical FEA case setup for CalculiX (ccx)

import os
import sys
import time
import json
import shutil
import argparse

import setupCore
from setupCore import __version__
from meshUtilities import ccxMesh
import cfdToCcx
import writeCcx


def getExecDir():
    #directory of the tool (or of the executable when built with PyInstaller)
    if getattr(sys, 'frozen', False):
        return os.path.dirname(sys.executable)
    return os.path.dirname(os.path.realpath(__file__))


def getAddonKeyWords():
    #supported addon section prefixes for feaSetup
    return ('PART-', 'PRES-', 'FORC-', 'FIX-', 'SYM-', 'FILM-', 'TEMP-', 'FLUX-', 'TIE-', 'CONT-', 'JOINT-', 'REM-', 'BOLT-')


def getBcTemplateMap():
    #mapping from PID prefix token to (defaultBCTemplate, sectionHeader)
    return {
        'PRES': ('defaultPres', 'PRES_SETUP'),
        'FORC': ('defaultForc', 'FORC_SETUP'),
        'FIX': ('defaultFix', 'FIX_SETUP'),
        'SYM': ('defaultSym', 'SYM_SETUP'),
        'FILM': ('defaultFilm', 'FILM_SETUP'),
        'TEMP': ('defaultTemp', 'TEMP_SETUP'),
        'FLUX': ('defaultFlux', 'FLUX_SETUP'),
        'TIE': ('defaultTie', 'TIE_SETUP'),
        'CONT': ('defaultCont', 'CONT_SETUP'),
        'JOINT': ('defaultJoint', 'JOINT_SETUP'),
        'REM': ('defaultRem', 'REM_SETUP'),
        'BOLT': ('defaultBolt', 'BOLT_SETUP'),
    }


def parseArgs(argv=None):
    parser = argparse.ArgumentParser(prog='feaSetup-v%s' % __version__,
                                     description='Sets up a CalculiX FEA case from the feaSetup file')
    parser.add_argument('-c', '--case', default='.',
                        help='Path to the FEA case directory (default: current directory)')
    parser.add_argument('-s', '--setup', default='fea',
                        help='Identifies which setup templates to use (default: fea, or fea-alliance)')
    parser.add_argument('-m', '--meshOnly', action='store_true',
                        help='Run meshing only and skip load extraction / deck writing')
    parser.add_argument('-r', '--remesh', action='store_true',
                        help='Force remeshing even if mesh.inp and meshInfo.json already exist')
    parser.add_argument('--onCluster', action='store_true',
                        help='Internal flag used by submitCcx.sh when MESH_ON_CLUSTER = true')
    parser.add_argument('--new', action='store_true',
                        help='Writes a new feaSetup, will overwrite what is currently there if it exists!')
    parser.add_argument('--modules', action='store_true',
                        help='Shows all possible modules.')
    return parser.parse_args(argv)


def _readStepPidsJson(jsonPath):
    #reads <stem>_pids.json in either {pid: [...]} or [{pid, ...}, ...] format
    with open(jsonPath, 'r') as f:
        data = json.load(f)
    pids = []
    if isinstance(data, dict):
        for pid in data.keys():
            if pid not in pids:
                pids.append(pid)
    elif isinstance(data, list):
        for item in data:
            if isinstance(item, dict) and 'pid' in item:
                pid = item['pid']
                if pid not in pids:
                    pids.append(pid)
    return pids


def _readStlPids(stlPath):
    #reads solid <PID> names from an ASCII STL file
    pids = []
    try:
        with open(stlPath, 'r') as f:
            for line in f:
                stripped = line.strip()
                parts = stripped.split(None, 1)
                if len(parts) == 2 and parts[0].lower() == 'solid':
                    pid = parts[1].strip()
                    if pid and pid not in pids:
                        pids.append(pid)
    except UnicodeDecodeError:
        return []
    return pids


def _readInpPids(inpPath):
    #reads *SURFACE NAME= and *NSET NSET= names from a pre-meshed .inp file
    pids = []
    with open(inpPath, 'r') as f:
        for line in f:
            stripped = line.strip()
            if not stripped.startswith('*') or stripped.startswith('**'):
                continue
            upper = stripped.upper()
            if upper.startswith('*SURFACE'):
                key = 'NAME='
            elif upper.startswith('*NSET'):
                key = 'NSET='
            else:
                continue
            for token in stripped.split(',')[1:]:
                tok = token.strip()
                if tok.upper().startswith(key):
                    pid = tok.split('=', 1)[1].strip()
                    if pid and pid not in pids:
                        pids.append(pid)
    return pids


def discoverGeometry(geomDir):
    #discovers STEP/STP (+ _pids.json), ASCII STL, and pre-meshed INP files in geomDir
    partsInfo = {}
    if not os.path.isdir(geomDir):
        print('\tWARNING: geometry directory not found: %s' % (geomDir))
        return partsInfo

    entries = sorted(os.listdir(geomDir))
    stepFiles = [f for f in entries if os.path.splitext(f)[1].lower() in ('.step', '.stp')]
    stlFiles = [f for f in entries if os.path.splitext(f)[1].lower() == '.stl']
    inpFiles = [f for f in entries if os.path.splitext(f)[1].lower() == '.inp']

    for fname in stepFiles:
        stem = os.path.splitext(fname)[0]
        if stem in partsInfo:
            continue
        absPath = os.path.abspath(os.path.join(geomDir, fname))
        jsonPath = os.path.join(geomDir, '%s_pids.json' % (stem))
        pids = _readStepPidsJson(jsonPath) if os.path.isfile(jsonPath) else []
        partsInfo[stem] = {'geomFile': absPath, 'geomType': 'step', 'pids': pids}

    for fname in stlFiles:
        stem = os.path.splitext(fname)[0]
        if stem in partsInfo:
            continue
        absPath = os.path.abspath(os.path.join(geomDir, fname))
        pids = _readStlPids(absPath)
        partsInfo[stem] = {'geomFile': absPath, 'geomType': 'stl', 'pids': pids}

    for fname in inpFiles:
        stem = os.path.splitext(fname)[0]
        if stem in partsInfo:
            continue
        absPath = os.path.abspath(os.path.join(geomDir, fname))
        pids = _readInpPids(absPath)
        partsInfo[stem] = {'geomFile': absPath, 'geomType': 'inp', 'pids': pids}

    return partsInfo


def validatePairedPids(partsInfo):
    #verifies every TIE-, CONT-, JOINT-, BOLT- PID appears on exactly 2 distinct parts
    pairedPrefixes = ('TIE-', 'CONT-', 'JOINT-', 'BOLT-')
    pidParts = {}
    for partName, info in partsInfo.items():
        for pid in info.get('pids', []):
            if any(pid.startswith(pref) for pref in pairedPrefixes):
                if pid not in pidParts:
                    pidParts[pid] = []
                if partName not in pidParts[pid]:
                    pidParts[pid].append(partName)

    pairedMap = {}
    for pid, partList in pidParts.items():
        if len(partList) != 2:
            raise ValueError('Paired PID %s must appear on exactly 2 parts, found on %d: %s'
                             % (pid, len(partList), ', '.join(partList)))
        pairedMap[pid] = (partList[0], partList[1])
    return pairedMap


def _matchBcToken(pid, bcTemplateMap):
    #returns matching BC token if pid starts with '<TOKEN>-', else None
    for token in bcTemplateMap:
        if pid.startswith('%s-' % (token)):
            return token
    return None


def syncFeaSetup(partsInfo, pairedMap, writeCaseSetupDict, fullCaseSetupDict, templateLoc, addonKeyWords):
    #populates [PART-<name>] and BC/load/joint sections, cleans up stale addon sections
    updateFlag = False
    partItems = setupCore.readAddonTemplate(templateLoc, 'defaultPart', 'PART_SETUP')
    bcTemplateMap = getBcTemplateMap()
    bcItemsCache = {}
    activeSections = {}

    for partName, info in partsInfo.items():
        partSection = 'PART-%s' % (partName)
        activeSections[partSection] = True
        if setupCore.fillAddonSection(writeCaseSetupDict, partSection, partItems):
            updateFlag = True
        geomBase = os.path.basename(info['geomFile'])
        if writeCaseSetupDict[partSection].get('GEOM_FILE', ['']) == ['']:
            writeCaseSetupDict[partSection]['GEOM_FILE'] = [geomBase]
            updateFlag = True
        fullCaseSetupDict[partSection] = writeCaseSetupDict[partSection]

        for pid in info.get('pids', []):
            token = _matchBcToken(pid, bcTemplateMap)
            if token is None:
                continue
            activeSections[pid] = True
            if token not in bcItemsCache:
                tmplName, header = bcTemplateMap[token]
                bcItemsCache[token] = setupCore.readAddonTemplate(templateLoc, tmplName, header)
            if setupCore.fillAddonSection(writeCaseSetupDict, pid, bcItemsCache[token]):
                updateFlag = True
            if pid in pairedMap:
                partA, partB = pairedMap[pid]
                if token in ('TIE', 'CONT'):
                    keyA, keyB = 'MASTER_PART', 'SLAVE_PART'
                else:
                    keyA, keyB = 'PART_A', 'PART_B'
                if writeCaseSetupDict[pid].get(keyA, ['']) == ['']:
                    writeCaseSetupDict[pid][keyA] = [partA]
                    updateFlag = True
                if writeCaseSetupDict[pid].get(keyB, ['']) == ['']:
                    writeCaseSetupDict[pid][keyB] = [partB]
                    updateFlag = True
            fullCaseSetupDict[pid] = writeCaseSetupDict[pid]

    setupCore.cleanUpCaseSetup(
        activeSections, writeCaseSetupDict, fullCaseSetupDict, addonKeyWords,
        keepSections=tuple(activeSections.keys()),
    )
    return writeCaseSetupDict, fullCaseSetupDict, updateFlag


def _meshFingerprint(partsCfg, generalCfg):
    #builds a JSON-serializable fingerprint of mesh sizing and geometry file stats
    fp = {
        'general': {
            'GEOM_UNITS': generalCfg.get('GEOM_UNITS', ['mm']),
            'FINE_FACTOR': generalCfg.get('FINE_FACTOR', ['0.5']),
            'XFINE_FACTOR': generalCfg.get('XFINE_FACTOR', ['0.25']),
            'MIN_SICN_GATE': generalCfg.get('MIN_SICN_GATE', ['0.05']),
        },
        'parts': {},
    }
    for partName in sorted(partsCfg.keys()):
        pCfg = partsCfg[partName]
        geomPath = pCfg.get('GEOM_FILE', [''])[0]
        gStat = None
        if geomPath and os.path.isfile(geomPath):
            st = os.stat(geomPath)
            gStat = [os.path.basename(geomPath), int(st.st_size), round(st.st_mtime, 3)]
        pidsStat = None
        if geomPath:
            pidsPath = os.path.splitext(geomPath)[0] + '_pids.json'
            if os.path.isfile(pidsPath):
                pst = os.stat(pidsPath)
                pidsStat = [int(pst.st_size), round(pst.st_mtime, 3)]
        fp['parts'][partName] = {
            'geom': gStat,
            'pids': pidsStat,
            'MIN_SIZE': pCfg.get('MIN_SIZE', ['1.5']),
            'MAX_SIZE': pCfg.get('MAX_SIZE', ['5.0']),
            'CURVATURE_PTS': pCfg.get('CURVATURE_PTS', ['16']),
        }
    return fp


def _loadCachedMeshInfo(caseDir):
    #loads meshInfo.json sidecar if both mesh.inp and meshInfo.json exist
    meshInp = os.path.join(caseDir, 'mesh.inp')
    cachePath = os.path.join(caseDir, 'meshInfo.json')
    if not (os.path.isfile(meshInp) and os.path.isfile(cachePath)):
        return None, None
    try:
        with open(cachePath, 'r') as f:
            payload = json.load(f)
        if isinstance(payload, dict) and 'meshInfo' in payload:
            return payload['meshInfo'], payload.get('fingerprint')
    except (ValueError, OSError):
        return None, None
    return None, None


def _saveMeshInfoCache(caseDir, meshInfo, fingerprint, meshTimeSec=None):
    #saves meshInfo.json sidecar so BC/load edits can skip remeshing
    cachePath = os.path.join(caseDir, 'meshInfo.json')
    payload = {'meshInfo': meshInfo, 'fingerprint': fingerprint}
    if meshTimeSec is not None:
        payload['meshTimeSec'] = meshTimeSec
    with open(cachePath, 'w') as f:
        json.dump(payload, f, indent=2)


def runPipeline(fullCaseSetupDict, partsInfo, templateLoc, caseDir,
                meshOnly=False, remesh=False, onCluster=False, setupName='fea'):
    #executes meshing (or reuses cached mesh.inp), load extraction, and CalculiX deck writing
    print('\n\tRunning FEA pipeline...')
    generalCfg = fullCaseSetupDict['GENERAL']
    clusterCfg = fullCaseSetupDict.get('CLUSTER', {})
    runMode = ' '.join(clusterCfg.get('RUN_MODE', ['local'])).strip().lower()
    meshOnCluster = ' '.join(clusterCfg.get('MESH_ON_CLUSTER', ['false'])).strip().lower() in ('true', '1', 'yes', 'on')

    if runMode == 'slurm' and meshOnCluster and not onCluster and not meshOnly:
        scriptPath = writeCcx.writeClusterSubmitScript(
            caseDir, fullCaseSetupDict, setupName=setupName, remesh=remesh
        )
        print('\n\tMESH_ON_CLUSTER = true: skipped local meshing and wrote %s' % (scriptPath))
        print('\tUpload the case directory (feaSetup + geometry/) and submit with: sbatch submitCcx.sh')
        return {'meshInfo': None, 'loadCases': [], 'writtenFiles': [scriptPath]}

    geomRel = generalCfg.get('GEOM_DIR', ['geometry'])[0]
    geomDir = geomRel if os.path.isabs(geomRel) else os.path.join(caseDir, geomRel)

    #build partsCfg with resolved GEOM_FILE paths
    partsCfg = {}
    for secName, secDict in fullCaseSetupDict.items():
        if not secName.startswith('PART-'):
            continue
        partName = secName[len('PART-'):]
        partEntry = dict(secDict)
        geomFile = partEntry.get('GEOM_FILE', [''])[0]
        if geomFile and not os.path.isabs(geomFile):
            partEntry['GEOM_FILE'] = [os.path.join(geomDir, geomFile)]
        elif not geomFile and partName in partsInfo:
            partEntry['GEOM_FILE'] = [partsInfo[partName]['geomFile']]
        partsCfg[partName] = partEntry

    currentFp = _meshFingerprint(partsCfg, generalCfg)
    cachedInfo, cachedFp = _loadCachedMeshInfo(caseDir)
    if not remesh and cachedInfo is not None:
        print('\tReusing existing mesh.inp and meshInfo.json (pass --remesh / -r to remesh).')
        if cachedFp != currentFp:
            print('\tWARNING: geometry or mesh sizing changed since mesh.inp was generated; rerun with --remesh (-r) to update mesh.')
        meshInfo = cachedInfo
    else:
        tMesh = time.time()
        meshInfo = ccxMesh.meshParts(partsCfg, generalCfg, outDir=caseDir)
        _saveMeshInfoCache(caseDir, meshInfo, currentFp, meshTimeSec=round(time.time() - tMesh, 3))

    if meshOnly:
        print('\n\tMesh-only run completed: %s' % (os.path.join(caseDir, 'mesh.inp')))
        return {'meshInfo': meshInfo, 'loadCases': [], 'writtenFiles': [os.path.join(caseDir, 'mesh.inp')]}

    cfdRel = generalCfg.get('CFD_DIR', [''])[0]
    cfdDir = ''
    if cfdRel:
        cfdDir = cfdRel if os.path.isabs(cfdRel) else os.path.join(caseDir, cfdRel)

    loadCases = cfdToCcx.extractCfdLoads(
        cfdDir, fullCaseSetupDict['LOAD_SELECTION'], fullCaseSetupDict['KINEMATICS'], outDir=caseDir)
    writtenFiles = writeCcx.writeDeck(
        fullCaseSetupDict, meshInfo, loadCases, outDir=caseDir,
        templateLoc=templateLoc, writeRunScript=(not onCluster))
    print('\n\tFEA deck written successfully (%d files).' % (len(writtenFiles)))
    return {'meshInfo': meshInfo, 'loadCases': loadCases, 'writtenFiles': writtenFiles}


def copyPvPostFeaSetup(execDir, caseDir):
    #copying pvPostFeaSetup into the case, an existing copy is kept
    dest = os.path.join(caseDir, 'pvPostFeaSetup')
    if os.path.isfile(dest):
        print('\n\tpvPostFeaSetup exists in the case, kept')
        return
    src = os.path.join(execDir, 'postUtilities', 'default', 'pvPostFeaSetup')
    if os.path.isfile(src):
        shutil.copyfile(src, dest)
        print('\n\tCopied pvPostFeaSetup into the case')


def main(argv=None):
    args = parseArgs(argv)
    titleText = '''\t##############################\n\t\tfeaSetup-v%s\t\n\t##############################''' % __version__
    print(titleText)

    execDir = getExecDir()
    templateLoc = os.path.join(execDir, 'setupTemplates', args.setup)
    if not os.path.isdir(templateLoc):
        sys.exit('ERROR! %s is not a valid setup template location!' % (templateLoc))
    print('\n\tUsing %s setup template in path: %s' % (args.setup, templateLoc))

    caseDir = os.path.abspath(args.case)
    configName = 'feaSetup'
    addonKeyWords = getAddonKeyWords()
    defaultDict = setupCore.getGlobalDefaults(templateLoc, args.modules)

    if args.new:
        os.makedirs(caseDir, exist_ok=True)
        toWriteNew = ('DEFAULTS', 'GENERAL', 'SOLVER', 'CLUSTER', 'KINEMATICS', 'LOAD_SELECTION')
        setupCore.writeNewCaseSetup(defaultDict, caseDir, configName, toWriteNew=toWriteNew)
        return None

    caseSetupDict, writeCaseSetupDict, fullCaseSetupDict, updateFlag = setupCore.getCaseSetup(
        defaultDict, caseDir, addonKeyWords, configName)

    geomRel = fullCaseSetupDict['GENERAL']['GEOM_DIR'][0]
    geomDir = geomRel if os.path.isabs(geomRel) else os.path.join(caseDir, geomRel)
    partsInfo = discoverGeometry(geomDir)
    if not partsInfo:
        sys.exit('ERROR! No geometry files (.step/.stp/.stl/.inp) found in %s' % (geomDir))
    pairedMap = validatePairedPids(partsInfo)

    writeCaseSetupDict, fullCaseSetupDict, syncFlag = syncFeaSetup(
        partsInfo, pairedMap, writeCaseSetupDict, fullCaseSetupDict, templateLoc, addonKeyWords)
    updateFlag = updateFlag or syncFlag
    setupCore.writeToCaseSetup(writeCaseSetupDict, caseDir, configName, updateFlag)
    copyPvPostFeaSetup(execDir, caseDir)

    return runPipeline(
        fullCaseSetupDict, partsInfo, templateLoc, caseDir,
        meshOnly=args.meshOnly, remesh=args.remesh,
        onCluster=args.onCluster, setupName=args.setup,
    )


if __name__ == '__main__':
    main()
