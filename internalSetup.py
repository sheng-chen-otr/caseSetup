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

#internal flow / Stirling engine case setup, reads the internalSetup file in the case directory
#phase 3: closed volume with WALL geometry and MOVE bodies (displacementInterpolation), rhoPimpleFoam

import os
import sys
import shutil
import argparse
import configparser

import setupCore
from setupCore import __version__
import writeInternal

#available addon keywords (REGN comes in a later phase; PROBES/LINES are non-geometry sampling sections)
addonKeyWords = ['WALL', 'MOVE', 'FAN', 'POR', 'REGN', 'SMP', 'REF', 'PROBES', 'LINES', 'SUMMARY_EXTRA', 'DWELL_POST']
supportedPrefixes = ['WALL', 'MOVE', 'FAN', 'POR', 'REF', 'SMP']
geomColumnNames = ['scale', 'refinement', 'layers', 'expansion', 'wallmodel']
configName = 'internalSetup'


def getExecDir():
    #directory of the tool (or of the executable when built with PyInstaller)
    if getattr(sys, 'frozen', False):
        return os.path.dirname(sys.executable)
    return os.path.dirname(os.path.realpath(__file__))


def parseArgs(argv=None):
    parser = argparse.ArgumentParser(prog='internalSetup-v%s' % __version__,
                                     description='Sets up an internal flow (Stirling engine) case from the internalSetup file')
    parser.add_argument('-s', '--setup', default='internal',
                        help='Identifies which setup templates to use. Available setups are: internal, internal-relaxed, internal-otr, internal-aws')
    parser.add_argument('-d', '--controlDict', action='store_true',
                        help='Writes only controlDict for the solver.')
    parser.add_argument('--new', action='store_true',
                        help='Writes a new internalSetup, will overwrite what is currently there if it exists!')
    parser.add_argument('--modules', action='store_true',
                        help='Shows all possible modules.')
    return parser.parse_args(argv)


def findFromSections(writeCaseSetupDict, geomNames, pidDict=None):
    #MOVE sections without their own file (FROM = <geometry>, like a piston crown in the chamber)
    #FROM has to point at a geometry still in GEOM, otherwise it's left over from a removed part
    #with pidDict: ZONE_PIDS also has to match a PID of that geometry, otherwise the PID was removed
    sections = []
    for s in writeCaseSetupDict:
        source = writeCaseSetupDict[s].get('FROM', ['self'])[0]
        if not s.startswith('MOVE') or s in geomNames or source not in geomNames:
            continue
        keywords = [k for k in writeCaseSetupDict[s].get('ZONE_PIDS', ['']) if k != '']
        if pidDict is not None and keywords and source in pidDict:
            if not any(kw.lower() in pid.lower() for kw in keywords for pid in pidDict[source]):
                print('\t\t[%s] ZONE_PIDS %s matches no PID of %s any more, section removed' % (s, ' '.join(keywords), source))
                continue
        sections.append(s)
    return sections


def findPidBodies(pidDict):
    #MOVE-<name> PIDs in files that are not MOVE files: one body per PID, {section: (geometry, pid)}
    bodies = {}
    for geomName, pids in pidDict.items():
        if geomName.startswith('MOVE'):
            continue
        for pid in pids:
            if not pid.upper().startswith('MOVE-') or len(pid) <= len('MOVE-'):
                continue
            section = 'MOVE-%s' % (pid[len('MOVE-'):])
            if section in bodies:
                sys.exit('ERROR! PID %s is in %s and %s: MOVE- PIDs need unique names'
                         % (pid, bodies[section][0], geomName))
            bodies[section] = (geomName, pid)
    return bodies


def findPidPorous(pidDict):
    #POR-<name> PIDs in files that are not POR files: one porous zone per PID, {section: (geometry, pid)}
    zones = {}
    for geomName, pids in pidDict.items():
        if geomName.startswith('POR'):
            continue
        for pid in pids:
            if not pid.upper().startswith('POR-') or len(pid) <= len('POR-'):
                continue
            section = 'POR-%s' % (pid[len('POR-'):])
            if section in zones:
                sys.exit('ERROR! PID %s is in %s and %s: POR- PIDs need unique names'
                         % (pid, zones[section][0], geomName))
            zones[section] = (geomName, pid)
    return zones


def addPidPorous(writeCaseSetupDict, fullCaseSetupDict, pidPorous, geomNames, porItems):
    #new [POR-<name>] section for each POR- PID in another geometry file, filled from defaultPorous
    updateFlag = False
    active = {}
    for section, (geomName, pid) in pidPorous.items():
        if section in geomNames:
            print('\t\tWARNING: PID %s in %s has the same name as the geometry %s, no section added for it'
                  % (pid, geomName, section))
            continue
        existed = section in writeCaseSetupDict
        if setupCore.fillAddonSection(writeCaseSetupDict, section, porItems, keepExtra=True):
            updateFlag = True
            if not existed:
                print('\n\tAdded [%s] for the PID %s in %s, please check it' % (section, pid, geomName))
        fullCaseSetupDict[section] = writeCaseSetupDict[section]
        active[section] = (geomName, pid)
    return active, updateFlag


def applyPidPorous(geomDict, pidDict, activePidPorous):
    #promote extracted POR- PIDs into virtual POR-<name>.stl entries in geomDict and strip them from parent pidDict
    realGeomDict = dict(geomDict)
    if not activePidPorous:
        return realGeomDict
    nameToFile = {setupCore.stripExt(g): g for g in realGeomDict}
    for section, (parentName, pid) in activePidPorous.items():
        parentFile = nameToFile[parentName]
        if parentName in pidDict and pid in pidDict[parentName]:
            pidDict[parentName] = [p for p in pidDict[parentName] if p != pid]
        geomDict['%s.stl' % (section,)] = dict(realGeomDict[parentFile])
        pidDict[section] = [pid]
    return realGeomDict


#FROM bodies: no BC_GROUPS (their faces are one group) and no MESH_GROUPS (set in the file's section),
#U_DEFAULT / T_DEFAULT blank = the file's defaults
FROM_UNUSED = ('BC_GROUPS', 'MESH_GROUPS')
FROM_BLANK = ('U_DEFAULT', 'T_DEFAULT')

#default keys for non-geometry sampling sections ([PROBES] / [PROBES-<name>] and [LINES] / [LINES-<name>])
PROBES_DEFAULTS = [
    ('FILE', 'required'),
    ('UNITS', 'm'),
    ('FIELDS', 'auto'),
    ('FIXED_LOCATIONS', 'yes'),
    ('N_POINTS', '20'),
    ('WRITE_CONTROL', 'timeStep'),
    ('WRITE_INTERVAL', '1'),
]
LINES_DEFAULTS = [
    ('FILE', 'required'),
    ('UNITS', 'm'),
    ('TYPE', 'lineUniform'),
    ('FIELDS', 'auto'),
    ('N_POINTS', '50'),
    ('INTERPOLATION', 'cellPoint'),
    ('AXIS', 'auto'),
    ('WRITE_CONTROL', 'writeTime'),
    ('WRITE_INTERVAL', '1'),
]


def isProbeSection(section):
    return section == 'PROBES' or section.startswith('PROBES-')


def isLineSection(section):
    return section == 'LINES' or section.startswith('LINES-')


def fillProbeLineSections(writeCaseSetupDict, fullCaseSetupDict, caseDir, configName='internalSetup'):
    #pick up even empty [PROBES*] / [LINES*] sections from the file and populate missing defaults
    rawSections = []
    cfgPath = os.path.join(caseDir, configName)
    if os.path.isfile(cfgPath):
        cfg = configparser.ConfigParser()
        cfg.optionxform = str
        with open(cfgPath) as fh:
            cfg.read_file(fh)
        rawSections = [s for s in cfg.sections() if isProbeSection(s) or isLineSection(s)]
    sections = list(rawSections)
    for s in writeCaseSetupDict:
        if (isProbeSection(s) or isLineSection(s)) and s not in sections:
            sections.append(s)
    updateFlag = False
    for section in sections:
        defaults = PROBES_DEFAULTS if isProbeSection(section) else LINES_DEFAULTS
        if setupCore.fillAddonSection(writeCaseSetupDict, section, defaults, keepExtra=True):
            updateFlag = True
        fullCaseSetupDict[section] = writeCaseSetupDict[section]
    return sections, updateFlag


def fromItems(moveItems):
    #defaultMove keys for a FROM section
    return [(key, '' if key in FROM_BLANK else val) for key, val in moveItems if key not in FROM_UNUSED]


def addPidBodies(writeCaseSetupDict, pidBodies, geomNames, moveItems):
    #new [MOVE-<name>] section for each MOVE- PID: FROM, ZONE_PIDS and MOTION_COLUMN filled, the rest from defaultMove
    #an existing section is kept as it is (only missing keys are added later)
    updateFlag = False
    for section, (geomName, pid) in pidBodies.items():
        if section in geomNames:
            print('\t\tWARNING: PID %s in %s has the same name as the geometry %s, no section added for it'
                  % (pid, geomName, section))
            continue
        if section in writeCaseSetupDict:
            continue
        values = {'FROM': [geomName], 'ZONE_PIDS': [pid], 'MOTION_COLUMN': [section[len('MOVE-'):]]}
        writeCaseSetupDict[section] = dict((key, values.get(key, [val])) for key, val in fromItems(moveItems))
        print('\n\tAdded [%s] for the PID %s in %s (FROM, ZONE_PIDS, MOTION_COLUMN set), please check it'
              % (section, pid, geomName))
        updateFlag = True
    return updateFlag


def copyPostSetup(execDir, caseDir):
    #copying pvPostInternalSetup into the case, an existing copy is kept
    dest = os.path.join(caseDir, 'pvPostInternalSetup')
    if os.path.isfile(dest):
        print('\n\tpvPostInternalSetup exists in the case, kept')
        return
    shutil.copyfile(os.path.join(execDir, 'postUtilities', 'default', 'pvPostInternalSetup'), dest)
    print('\n\tCopied pvPostInternalSetup (image panels and videos for postScript) into the case')


def checkGeomPrefixes(geomDict):
    for geom in geomDict:
        prefix = geom.split('-')[0]
        if prefix not in addonKeyWords:
            sys.exit('ERROR! %s has no internal prefix, name geometry files %s-<name>.stl'
                     % (geom, '/'.join(addonKeyWords)))
        if prefix not in supportedPrefixes:
            sys.exit('ERROR! %s: %s geometry is not supported yet (available: %s)'
                     % (geom, prefix, '/'.join(supportedPrefixes)))


MESH_KEYS_BY_MESHER = {
    'snappy': ('MESHER',),
    'cfmesh': ('MESHER', 'FEATURE_ANGLE', 'ALLOW_DISCONTINUITY', 'CFMESH_PARALLEL', 'CFMESH_THREADS'),
    'stokesmesh': (
        'MESHER', 'FEATURE_ANGLE', 'ALLOW_DISCONTINUITY', 'CFMESH_THREADS',
        'SURFACE_CLEAN_MERGE', 'STOKESMESH_IMPROVE', 'STOKESMESH_NON_ORTHO',
        'STOKESMESH_SKEWNESS', 'VOLUME_CHECK_TOL',
    ),
}


def peekMesher(caseDir, configName, defaultMesher='snappy'):
    #read [MESH] MESHER before loading defaults so unused mesher keys are never injected into internalSetup
    path = os.path.join(caseDir, configName)
    if not os.path.isfile(path):
        return defaultMesher
    cfg = configparser.ConfigParser()
    cfg.optionxform = str
    cfg.read(path)
    if not cfg.has_section('MESH'):
        return defaultMesher
    return cfg.get('MESH', 'MESHER', fallback=defaultMesher).strip().lower()


def filterMeshSectionForWrite(writeCaseSetupDict):
    #keep only [MESH] keys used by the active mesher in the written internalSetup file
    if 'MESH' not in writeCaseSetupDict:
        return
    mesher = writeCaseSetupDict['MESH'].get('MESHER', ['snappy'])[0].strip().lower()
    allowed = MESH_KEYS_BY_MESHER.get(mesher, ('MESHER',))
    writeCaseSetupDict['MESH'] = {k: v for k, v in writeCaseSetupDict['MESH'].items() if k in allowed}


def getMesher(fullCaseSetupDict):
    #validate [MESH] options and return active mesher ('snappy', 'cfmesh' or 'stokesmesh')
    meshCfg = fullCaseSetupDict.get('MESH', {})
    mesher = meshCfg.get('MESHER', ['snappy'])[0].strip().lower()
    if mesher not in ('snappy', 'cfmesh', 'stokesmesh'):
        sys.exit('ERROR! Invalid [MESH] MESHER %r (expected snappy, cfmesh or stokesmesh)' % (mesher,))
    try:
        featureAngle = float(meshCfg.get('FEATURE_ANGLE', ['30'])[0])
    except (ValueError, TypeError):
        sys.exit('ERROR! Invalid [MESH] FEATURE_ANGLE %r (expected 0 < angle <= 180)'
                 % (meshCfg.get('FEATURE_ANGLE', ['30'])[0],))
    if not (0.0 < featureAngle <= 180.0):
        sys.exit('ERROR! Invalid [MESH] FEATURE_ANGLE %s (expected 0 < angle <= 180)' % (featureAngle,))
    try:
        allowDiscontinuity = int(meshCfg.get('ALLOW_DISCONTINUITY', ['1'])[0])
    except (ValueError, TypeError):
        sys.exit('ERROR! Invalid [MESH] ALLOW_DISCONTINUITY %r (expected 0 or 1)'
                 % (meshCfg.get('ALLOW_DISCONTINUITY', ['1'])[0],))
    if allowDiscontinuity not in (0, 1):
        sys.exit('ERROR! Invalid [MESH] ALLOW_DISCONTINUITY %s (expected 0 or 1)' % (allowDiscontinuity,))
    return mesher


def main(argv=None):
    args = parseArgs(argv)
    titleText = '''\t##############################\n\t\tinternalSetup-v%s\t\n\t##############################''' % __version__
    print(titleText)

    execDir = getExecDir()
    templateLoc = os.path.join(execDir, 'setupTemplates', args.setup)
    if not os.path.isdir(templateLoc):
        sys.exit('ERROR! %s is not a valid setup template location!' % (templateLoc))
    print('\n\tUsing %s setup template in path: %s' % (args.setup, templateLoc))

    #the tool runs from inside the case: <job>/CASES/<case>, geometry in <job>/02_reference/MSH
    caseDir = os.getcwd()
    jobPath = os.path.abspath(os.path.join(caseDir, os.pardir, os.pardir))
    mshDir = os.path.join(jobPath, '02_reference', 'MSH')

    defaultDict = setupCore.getGlobalDefaults(templateLoc, args.modules)
    if args.new:
        setupCore.writeNewCaseSetup(defaultDict, caseDir, configName)
        return

    templateMesher = defaultDict.get('MESH', {}).get('MESHER', ['snappy'])[0].strip().lower()
    activeMesher = peekMesher(caseDir, configName, templateMesher)
    if 'MESH' in defaultDict and activeMesher in MESH_KEYS_BY_MESHER:
        allowed = MESH_KEYS_BY_MESHER[activeMesher]
        defaultDict = dict(defaultDict)
        defaultDict['MESH'] = {k: v for k, v in defaultDict['MESH'].items() if k in allowed}

    caseSetupDict, writeCaseSetupDict, fullCaseSetupDict, updateFlag = setupCore.getCaseSetup(
        defaultDict, caseDir, addonKeyWords, configName)

    if args.controlDict:
        writeInternal.writeControlDictInternal(templateLoc, fullCaseSetupDict)
        return

    #geometry: GEOM line -> geomDict, WALL sections filled from defaultWall (group lines kept)
    try:
        geometryList = fullCaseSetupDict['GEOMETRY']['GEOM']
    except KeyError:
        sys.exit('ERROR! [GEOMETRY] section invalid!')
    geomDict = setupCore.geomToDict({}, geometryList, geomColumnNames)
    checkGeomPrefixes(geomDict)
    for prefix, template, header in (('WALL', 'defaultWall', 'WALL_SETUP'), ('MOVE', 'defaultMove', 'MOVE_SETUP'),
                                     ('FAN', 'defaultFan', 'FAN_SETUP'), ('POR', 'defaultPorous', 'POR_SETUP'),
                                     ('SMP', 'defaultSmp', 'SMP_SETUP'), ('REF', 'defaultRef', 'REF_SETUP')):
        writeCaseSetupDict, flag = setupCore.checkAddonDefaults(
            geomDict, writeCaseSetupDict, templateLoc, prefix, template, header, keepExtra=True)
        updateFlag = updateFlag or flag
    geomNames = [setupCore.stripExt(geom) for geom in geomDict]
    #MOVE- PIDs in WALL files become their own MOVE sections (FROM = that file)
    pidDict = writeInternal.readGeomPIDs(geomDict, mshDir)
    moveItems = setupCore.readAddonTemplate(templateLoc, 'defaultMove', 'MOVE_SETUP')
    if addPidBodies(writeCaseSetupDict, findPidBodies(pidDict), geomNames, moveItems):
        updateFlag = True
    fromSections = findFromSections(writeCaseSetupDict, geomNames, pidDict)
    for section in fromSections:
        if setupCore.fillAddonSection(writeCaseSetupDict, section, fromItems(moveItems), keepExtra=True):
            updateFlag = True
    #POR- PIDs in WALL/MOVE files become their own POR sections
    porItems = setupCore.readAddonTemplate(templateLoc, 'defaultPorous', 'POR_SETUP')
    activePidPorous, porUpdated = addPidPorous(writeCaseSetupDict, fullCaseSetupDict,
                                               findPidPorous(pidDict), geomNames, porItems)
    if porUpdated:
        updateFlag = True
    probeLineSections, plUpdated = fillProbeLineSections(writeCaseSetupDict, fullCaseSetupDict, caseDir, configName)
    if plUpdated:
        updateFlag = True
    extraSections = [s for s in ('SUMMARY_EXTRA', 'DWELL_POST') if s in writeCaseSetupDict or s in fullCaseSetupDict]
    setupCore.cleanUpCaseSetup(geomDict, writeCaseSetupDict, fullCaseSetupDict, addonKeyWords,
                               fromSections + list(activePidPorous.keys()) + probeLineSections + extraSections)
    filterMeshSectionForWrite(writeCaseSetupDict)
    setupCore.writeToCaseSetup(writeCaseSetupDict, caseDir, configName, updateFlag)

    realGeomDict = applyPidPorous(geomDict, pidDict, activePidPorous)

    #PIDs, mesh motion and BC groups, checked before anything is written to the case
    writeInternal.getFlow(fullCaseSetupDict)
    mesher = getMesher(fullCaseSetupDict)
    motionInfo = writeInternal.buildMotion(geomDict, fullCaseSetupDict, pidDict, mshDir, caseDir,
                                           pidPorous=activePidPorous)
    if motionInfo and writeInternal.isSteady(fullCaseSetupDict):
        sys.exit('ERROR! %s is a steady solver: MOVE bodies need rhoPimpleFoam, buoyantPimpleFoam, or pimpleFoam'
                 % (fullCaseSetupDict['GLOBAL_SIM_CONTROL']['SOLVER'][0]))
    movingPids = motionInfo['movingPids'] if motionInfo else {}
    wallGroups = writeInternal.getWallGroups(geomDict, fullCaseSetupDict, pidDict, movingPids)
    if motionInfo:
        motionInfo['chambers'] = writeInternal.getChamberZones(motionInfo, wallGroups, fullCaseSetupDict)
    meshGroups = writeInternal.getMeshGroups(geomDict, fullCaseSetupDict, pidDict, wallGroups, motionInfo)
    edgeRefs = writeInternal.getEdgeRefs(meshGroups, geomDict, mshDir)
    samples = writeInternal.getSamples(geomDict, fullCaseSetupDict)
    probes = writeInternal.getProbes(fullCaseSetupDict, caseDir)
    lines = writeInternal.getLines(fullCaseSetupDict, caseDir)

    setupCore.linkGeomFiles(realGeomDict, caseDir, jobPath, clean=True)
    writeInternal.writePidPorousGeometry(activePidPorous, realGeomDict, mshDir)
    writeInternal.writeSampleGeometry(samples, mshDir)
    edgeScales = ({setupCore.stripExt(g): float(geomDict[g]['scale']) for g in geomDict}
                  if mesher in ('cfmesh', 'stokesmesh') else None)
    if motionInfo:
        motionInfo['edgeRefs'] = edgeRefs
        motionInfo['edgeScales'] = edgeScales
        writeInternal.writeMotionGeometry(motionInfo, mshDir)
        writeInternal.writeRemeshMeshes(motionInfo, mshDir)
    else:
        writeInternal.writeEdgeGeometry(edgeRefs, scales=edgeScales)
    if mesher in ('cfmesh', 'stokesmesh'):
        writeInternal.prepCfMeshSurface(geomDict, fullCaseSetupDict, motionInfo, mshDir)
        writeInternal.writeMeshDict(templateLoc, geomDict, fullCaseSetupDict, pidDict, motionInfo, meshGroups)
    else:
        writeInternal.writeBlockMeshInternal(templateLoc, geomDict, fullCaseSetupDict)
        writeInternal.writeSnappyInternal(templateLoc, geomDict, fullCaseSetupDict, motionInfo, meshGroups)
    writeInternal.writeCasePropertiesInternal(templateLoc, geomDict, fullCaseSetupDict, wallGroups)
    writeInternal.writeThermoInternal(templateLoc, fullCaseSetupDict)
    fanNames = writeInternal.writeFanBaffles(geomDict, fullCaseSetupDict)
    porous = writeInternal.getPorous(geomDict, fullCaseSetupDict)
    porOwners = motionInfo['porOwners'] if motionInfo else {}
    writeInternal.writeFvOptionsInternal(porous, fullCaseSetupDict, porOwners)
    warmStart = writeInternal.getWarmStart(fullCaseSetupDict, porous)
    writeInternal.writeTurbulenceInternal(templateLoc, fullCaseSetupDict)
    writeInternal.writeControlDictInternal(templateLoc, fullCaseSetupDict)
    pressureBC = writeInternal.hasPressureBC(wallGroups)
    writeInternal.writeNumericsInternal(templateLoc, fullCaseSetupDict, pressureBC)
    writeInternal.writeSteadyInitInternal(templateLoc, fullCaseSetupDict, pressureBC)
    writeInternal.writeFunctionObjectsInternal(wallGroups, fullCaseSetupDict, motionInfo, porous, samples,
                                               probes, lines)
    if motionInfo:
        motionZones = writeInternal.writeMotionDicts(templateLoc, motionInfo, fullCaseSetupDict, samples,
                                                     geomDict=geomDict, mesher=mesher)
    else:
        motionZones = None
        writeInternal.writeTopoSetDict(None, samples, geomDict=geomDict, mesher=mesher)
    writeInternal.makeScriptsInternal(templateLoc, fullCaseSetupDict, execDir, motionZones, fanNames, motionInfo,
                                      warmStart, samples)

    copyPostSetup(execDir, caseDir)
    fullCaseSetupDict = writeInternal.addSetupInfo(fullCaseSetupDict, wallGroups, motionInfo, samples, probes, lines)
    setupCore.writeToCaseSetup(fullCaseSetupDict, caseDir, 'fullCaseSetupDict')
    print('\nCase setup completed successfully! runScript does mesh + solve + export in one job')
    if motionInfo:
        print('Mesh motion dry run first: ./runScript --meshOnly then ./motionCheckScript (cluster: ./submitScript --check)')
        if motionInfo.get('segments'):
            print('Remeshing: runScript also makes the meshes in meshes/seg*, the solve maps onto the next one at each '
                  'segment end (system/remeshSegments)')
    print('Run: ./runScript then ./postScript locally, or ./submitScript on the cluster (from the case directory in $SCRATCH, chains postScript)')


if __name__ == '__main__':
    main()
