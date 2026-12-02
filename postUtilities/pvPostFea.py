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

#makes images of an feaSetup CalculiX case from the ccx2paraview VTU/PVD output, one image per step per panel
#panels are surface views x variables, slices x variables, and clipped half volumes (clips x variables),
#set up like pvPostInternal with pvPostFeaSetup.
#images go to postProcessing/images/<panel>, imagesToMovies.py makes the videos when multiple steps exist.
#usage (in the case directory): pvbatch --force-offscreen-rendering pvPostFea.py [--every N] [--panels surface,slice,clip]

import argparse
import configparser
import json
import os
import re
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
import postFea

templateLoc = os.path.dirname(os.path.realpath(__file__))
normalVectors = {'X': [1, 0, 0], 'Y': [0, 1, 0], 'Z': [0, 0, 1]}
panelTypes = ('surface', 'slice', 'clip')


def parseArgs(argv=None):
    parser = argparse.ArgumentParser(prog='pvPostFea', description='Images of an feaSetup CalculiX case (pvbatch)')
    parser.add_argument('--case', default='.', help='path to the FEA case directory (default: current directory)')
    parser.add_argument('--every', type=int, default=None, help='use every N-th step (overrides EVERY)')
    parser.add_argument('--panels', default=None,
                        help='panel types to make, e.g. surface,slice,clip (overrides SURFACE_IMG SLICE_IMG CLIP_IMG)')
    parser.add_argument('--warp', type=float, default=None,
                        help='displacement warp scale factor (overrides WARP_SCALE)')
    return parser.parse_args(argv)


def getPanelTypes(mainSetup, panels=None):
    #panel types switched on in PV_POST_MAIN (<TYPE>_IMG), or the --panels list
    if panels:
        chosen = [p.strip().lower() for p in panels.split(',') if p.strip()]
        for p in chosen:
            if p not in panelTypes:
                sys.exit('ERROR! --panels %s unknown, use %s' % (p, ','.join(panelTypes)))
        return chosen
    return [p for p in panelTypes if mainSetup.get('%s_IMG' % (p.upper()), 'False').lower() == 'true']


#----- settings

def readConfig(path):
    config = configparser.ConfigParser()
    config.optionxform = str
    with open(path) as f:
        config.read_file(f)
    return config


def getPVSetup(caseDir):
    #getting pvPostFeaSetup from the case, missing keys from the default file
    defaultPath = os.path.join(templateLoc, 'default', 'pvPostFeaSetup')
    setup = readConfig(defaultPath)
    casePath = os.path.join(caseDir, 'pvPostFeaSetup')
    if os.path.isfile(casePath):
        print('\t\tFound pvPostFeaSetup in the case directory')
        caseSetup = readConfig(casePath)
        for section in caseSetup.sections():
            if not setup.has_section(section):
                setup.add_section(section)
            for key, value in caseSetup[section].items():
                setup[section][key] = value
    else:
        print('\t\tNo pvPostFeaSetup in the case directory, using the default settings')
    return setup


def getVariableDict(setup):
    path = setup['PV_POST_MAIN']['VARIABLE_DICT']
    if path.lower() == 'default':
        path = os.path.join(templateLoc, 'default', 'defaultFeaVariables')
    with open(path) as f:
        return json.load(f)


def getSlices(sliceSetup):
    #reading the slice lists (NAMES NORMALS ORIGINS)
    names = sliceSetup['NAMES'].split()
    normals = [n.upper() for n in sliceSetup['NORMALS'].split()]
    origins = sliceSetup['ORIGINS'].split()
    if not len(names) == len(normals) == len(origins):
        sys.exit('ERROR! pvPostFeaSetup [SLICE]: NAMES, NORMALS and ORIGINS need the same number of entries!')
    slices = []
    for name, normal, origin in zip(names, normals, origins):
        if normal not in normalVectors:
            sys.exit('ERROR! pvPostFeaSetup [SLICE] %s: NORMAL must be X, Y or Z!' % (name))
        if origin.lower() != 'center':
            try:
                origin = [float(v) for v in origin.split(',')]
            except ValueError:
                origin = []
            if len(origin) != 3:
                sys.exit('ERROR! pvPostFeaSetup [SLICE] %s: ORIGIN must be center or x,y,z!' % (name))
        slices.append({'name': name, 'normal': normal, 'origin': origin})
    return slices


def getClips(clipSetup):
    #reading the clip lists (NAMES NORMALS ORIGINS), the normal points to the removed half (the camera side)
    names = clipSetup['NAMES'].split()
    normals = [n.upper() for n in clipSetup['NORMALS'].split()]
    origins = clipSetup['ORIGINS'].split()
    if not len(names) == len(normals) == len(origins):
        sys.exit('ERROR! pvPostFeaSetup [CLIP]: NAMES, NORMALS and ORIGINS need the same number of entries!')
    clips = []
    for name, normal, origin in zip(names, normals, origins):
        sign = -1.0 if normal.startswith('-') else 1.0
        axis = normal.lstrip('+-')
        if axis not in normalVectors:
            sys.exit('ERROR! pvPostFeaSetup [CLIP] %s: NORMAL must be X, Y, Z, -X, -Y or -Z!' % (name))
        if origin.lower() != 'center':
            try:
                origin = [float(v) for v in origin.split(',')]
            except ValueError:
                origin = []
            if len(origin) != 3:
                sys.exit('ERROR! pvPostFeaSetup [CLIP] %s: ORIGIN must be center or x,y,z!' % (name))
        clips.append({'name': name, 'normal': [sign * v for v in normalVectors[axis]], 'origin': origin})
    return clips


def resolveOrigin(origin, bounds):
    if isinstance(origin, list):
        return list(origin)
    return [0.5 * (bounds[0] + bounds[1]), 0.5 * (bounds[2] + bounds[3]), 0.5 * (bounds[4] + bounds[5])]


def selectSteps(steps, every=1):
    if not steps:
        return []
    return steps[::-1][::max(int(every), 1)][::-1]


def resolveEquation(varEntry, availableFields):
    #picks equation or fallbackEquation if the primary field is not present
    avail = set(availableFields)
    compSuffixes = {'X', 'Y', 'Z', 'XX', 'YY', 'ZZ', 'XY', 'YZ', 'XZ'}
    mathFuncs = {'mag', 'sqrt', 'abs', 'sin', 'cos', 'tan', 'min', 'max', 'ln', 'log', 'exp'}

    def _supported(expr):
        if not expr:
            return False
        if expr in avail:
            return True
        tokens = [t for t in re.findall(r'[A-Za-z_][A-Za-z0-9_]*', expr) if t not in mathFuncs]
        if not tokens:
            return False
        for tok in tokens:
            if tok in avail:
                continue
            parts = tok.rsplit('_', 1)
            if len(parts) == 2 and parts[1] in compSuffixes and parts[0] in avail:
                continue
            return False
        return True

    eq = varEntry.get('equation', '')
    if _supported(eq):
        return eq
    fallback = varEntry.get('fallbackEquation', '')
    if _supported(fallback):
        return fallback
    return None


#----- camera

def fittedCamera(direction, up, bounds, resolution, barSpace=0.14, margin=1.15):
    #parallel camera looking along -direction, fitted to the bounding box
    center = np.array([0.5 * (bounds[0] + bounds[1]), 0.5 * (bounds[2] + bounds[3]), 0.5 * (bounds[4] + bounds[5])])
    d = np.array(direction, dtype=float)
    d = d / np.linalg.norm(d)
    u = np.array(up, dtype=float)
    u = u - np.dot(u, d) * d
    u = u / np.linalg.norm(u)
    r = np.cross(u, d)
    corners = np.array([[x, y, z] for x in bounds[0:2] for y in bounds[2:4] for z in bounds[4:6]]) - center
    halfW = max(float(np.max(np.abs(corners @ r))), 1e-6)
    halfH = max(float(np.max(np.abs(corners @ u))), 1e-6)
    aspect = float(resolution[0]) / float(resolution[1])
    scale = margin * max(halfH, halfW / aspect) / max(1.0 - barSpace, 0.5)
    focal = center - (0.5 * barSpace * scale) * u
    diag = max(float(np.linalg.norm([bounds[1] - bounds[0], bounds[3] - bounds[2], bounds[5] - bounds[4]])), 1e-3)
    return {
        'position': (focal + 2.5 * diag * d).tolist(),
        'focalPoint': focal.tolist(),
        'up': u.tolist(),
        'scale': float(scale),
    }


def surfaceCamera(view, bounds, resolution):
    directions = {
        'Iso': ([1.0, -1.0, 0.7], [0.0, 0.0, 1.0]),
        'IsoBack': ([-1.0, 1.0, 0.7], [0.0, 0.0, 1.0]),
        'Front': ([1.0, 0.0, 0.0], [0.0, 0.0, 1.0]),
        'Back': ([-1.0, 0.0, 0.0], [0.0, 0.0, 1.0]),
        'Side': ([0.0, -1.0, 0.0], [0.0, 0.0, 1.0]),
        'Left': ([0.0, -1.0, 0.0], [0.0, 0.0, 1.0]),
        'Right': ([0.0, 1.0, 0.0], [0.0, 0.0, 1.0]),
        'Top': ([0.0, 0.0, 1.0], [0.0, 1.0, 0.0]),
        'Bottom': ([0.0, 0.0, -1.0], [0.0, 1.0, 0.0]),
    }
    if view not in directions:
        sys.exit('ERROR! pvPostFeaSetup [SURFACE] VIEWS: %s unknown, use %s' % (view, list(directions.keys())))
    direction, up = directions[view]
    return fittedCamera(direction, up, bounds, resolution)


def sliceCamera(normalAxis, origin, bounds, resolution):
    if normalAxis == 'X':
        direction, up = [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]
    elif normalAxis == 'Y':
        direction, up = [0.0, -1.0, 0.0], [0.0, 0.0, 1.0]
    else:
        direction, up = [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]
    return fittedCamera(direction, up, bounds, resolution)


def clipCamera(normalVec, bounds, resolution):
    n = np.array(normalVec, dtype=float)
    up = [0.0, 1.0, 0.0] if abs(n[2]) > 0.9 else [0.0, 0.0, 1.0]
    return fittedCamera(n.tolist(), up, bounds, resolution)


def barLabels(vmin, vmax, n=5):
    return [float(vmin + k * (vmax - vmin) / (n - 1)) for k in range(n)]


#----- ParaView rendering

def applyCamera(view, cam):
    view.CameraParallelProjection = 1
    view.CameraPosition = cam['position']
    view.CameraFocalPoint = cam['focalPoint']
    view.CameraViewUp = cam['up']
    view.CameraParallelScale = cam['scale']


def configureColorBar(pv, display, view, lut, varInfo, vmin, vmax, showBar=True):
    lut.ApplyPreset(varInfo.get('color', 'Viridis (matplotlib)'), True)
    lut.RescaleTransferFunction(vmin, vmax)
    display.SetScalarBarVisibility(view, bool(showBar))
    if showBar:
        bar = pv.GetScalarBar(lut, view)
        bar.Title = varInfo.get('label', '')
        bar.ComponentTitle = ''
        bar.Orientation = 'Horizontal'
        bar.WindowLocation = 'Lower Center'
        bar.ScalarBarLength = 0.5
        bar.UseCustomLabels = 1
        bar.CustomLabels = barLabels(vmin, vmax)
        bar.TitleColor = [0.0, 0.0, 0.0]
        bar.LabelColor = [0.0, 0.0, 0.0]


def computeRange(source, arrayName, rangeSpec):
    if isinstance(rangeSpec, (list, tuple)) and len(rangeSpec) == 2:
        return float(rangeSpec[0]), float(rangeSpec[1])
    info = source.GetDataInformation().GetPointDataInformation().GetArrayInformation(arrayName)
    if info is None:
        return 0.0, 1.0
    lo, hi = info.GetComponentRange(0)
    if str(rangeSpec).lower() == 'symmetric':
        m = max(abs(lo), abs(hi), 1e-12)
        return -m, m
    if abs(hi - lo) < 1e-12:
        return lo, lo + 1e-6
    return float(lo), float(hi)


def runPvPost(caseDir, args):
    import paraview.simple as pv

    print('\n\t####\t\tpvPostFea\t\t####\n')
    t0 = time.time()
    caseDir = os.path.abspath(caseDir)
    print('\tGetting pvPostFeaSetup...')
    setup = getPVSetup(caseDir)
    mainSetup = setup['PV_POST_MAIN']
    varDict = getVariableDict(setup).get('variables', {})

    res = [int(v) for v in mainSetup.get('RESOLUTION', '1920 1080').split()]
    every = args.every if args.every is not None else int(mainSetup.get('EVERY', '1'))
    warpScale = args.warp if args.warp is not None else float(mainSetup.get('WARP_SCALE', '10.0'))
    showBar = mainSetup.get('CREATE_SCALAR_BAR', 'True').lower() == 'true'
    showEdges = mainSetup.get('SHOW_EDGES', 'False').lower() == 'true'
    panels = getPanelTypes(mainSetup, args.panels)

    vtuFiles = postFea.findVtuFiles(caseDir)
    if not vtuFiles:
        sys.exit('ERROR! No .vtu files found in %s (run ccx2paraview first)' % (caseDir))
    selectedFiles = selectSteps(vtuFiles, every=every)
    print('\tFound %d VTU step(s), rendering %d step(s), panels: %s' % (
        len(vtuFiles), len(selectedFiles), ', '.join(panels)))

    imgRoot = os.path.join(caseDir, 'postProcessing', 'images')
    os.makedirs(imgRoot, exist_ok=True)

    view = pv.CreateRenderView()
    view.ViewSize = res
    view.Background = [1.0, 1.0, 1.0]
    view.OrientationAxesVisibility = 0

    #compute a single fixed bounding box (union of undeformed + max-deformed final step) so the camera never moves
    refReader = pv.XMLUnstructuredGridReader(FileName=[selectedFiles[-1]])
    refReader.UpdatePipeline()
    refBounds = list(refReader.GetDataInformation().GetBounds())
    refFields = [refReader.PointData.GetArray(i).Name for i in range(refReader.PointData.GetNumberOfArrays())]
    if warpScale > 0.0 and 'U' in refFields:
        refWarp = pv.WarpByVector(Input=refReader)
        refWarp.Vectors = ['POINTS', 'U']
        refWarp.ScaleFactor = warpScale
        refWarp.UpdatePipeline()
        wb = refWarp.GetDataInformation().GetBounds()
        refBounds = [min(refBounds[0], wb[0]), max(refBounds[1], wb[1]),
                     min(refBounds[2], wb[2]), max(refBounds[3], wb[3]),
                     min(refBounds[4], wb[4]), max(refBounds[5], wb[5])]
        pv.Delete(refWarp)

    #compute fixed scalar bar ranges from the final step so the color scale stays static across all frames
    allVars = set()
    for sec in ('SURFACE', 'SLICE', 'CLIP'):
        if setup.has_section(sec):
            allVars.update(setup[sec].get('VARIABLES', 'Mises').split())
    fixedRanges = {}
    for varName in allVars:
        if varName not in varDict:
            continue
        eq = resolveEquation(varDict[varName], refFields)
        if not eq:
            continue
        refCalc = pv.Calculator(Input=refReader)
        refCalc.ResultArrayName = varName
        refCalc.Function = eq
        refCalc.UpdatePipeline()
        fixedRanges[varName] = computeRange(refCalc, varName, varDict[varName].get('range', 'auto'))
        pv.Delete(refCalc)

    pv.Delete(refReader)
    bounds = tuple(refBounds)

    for stepIdx, vtuPath in enumerate(selectedFiles, start=1):
        reader = pv.XMLUnstructuredGridReader(FileName=[vtuPath])
        reader.UpdatePipeline()
        availFields = [reader.PointData.GetArray(i).Name for i in range(reader.PointData.GetNumberOfArrays())]

        src = reader
        if warpScale > 0.0 and 'U' in availFields:
            warp = pv.WarpByVector(Input=reader)
            warp.Vectors = ['POINTS', 'U']
            warp.ScaleFactor = warpScale
            warp.UpdatePipeline()
            src = warp

        #surface panels
        if 'surface' in panels and setup.has_section('SURFACE'):
            sCfg = setup['SURFACE']
            views = sCfg.get('VIEWS', 'Iso').split()
            variables = sCfg.get('VARIABLES', 'Mises').split()
            for varName in variables:
                if varName not in varDict:
                    continue
                eq = resolveEquation(varDict[varName], availFields)
                if not eq:
                    continue
                calc = pv.Calculator(Input=src)
                calc.ResultArrayName = varName
                calc.Function = eq
                calc.UpdatePipeline()
                vmin, vmax = fixedRanges.get(varName) or computeRange(calc, varName, varDict[varName].get('range', 'auto'))
                disp = pv.Show(calc, view)
                disp.Representation = 'Surface With Edges' if showEdges else 'Surface'
                pv.ColorBy(disp, ('POINTS', varName))
                lut = pv.GetColorTransferFunction(varName)
                configureColorBar(pv, disp, view, lut, varDict[varName], vmin, vmax, showBar)
                for vName in views:
                    cam = surfaceCamera(vName, bounds, res)
                    applyCamera(view, cam)
                    outDir = os.path.join(imgRoot, 'surface_%s_%s' % (vName, varName))
                    os.makedirs(outDir, exist_ok=True)
                    pv.SaveScreenshot(os.path.join(outDir, 'step_%04d.png' % stepIdx), view, ImageResolution=res)
                pv.Hide(calc, view)
                pv.Delete(calc)

        #slice panels
        if 'slice' in panels and setup.has_section('SLICE'):
            slCfg = setup['SLICE']
            slices = getSlices(slCfg)
            variables = slCfg.get('VARIABLES', 'Mises').split()
            for varName in variables:
                if varName not in varDict:
                    continue
                eq = resolveEquation(varDict[varName], availFields)
                if not eq:
                    continue
                calc = pv.Calculator(Input=src)
                calc.ResultArrayName = varName
                calc.Function = eq
                calc.UpdatePipeline()
                vmin, vmax = fixedRanges.get(varName) or computeRange(calc, varName, varDict[varName].get('range', 'auto'))
                for sl in slices:
                    slFilter = pv.Slice(Input=calc)
                    slFilter.SliceType = 'Plane'
                    slFilter.SliceType.Origin = resolveOrigin(sl['origin'], bounds)
                    slFilter.SliceType.Normal = normalVectors[sl['normal']]
                    slFilter.UpdatePipeline()
                    disp = pv.Show(slFilter, view)
                    disp.Representation = 'Surface'
                    pv.ColorBy(disp, ('POINTS', varName))
                    lut = pv.GetColorTransferFunction(varName)
                    configureColorBar(pv, disp, view, lut, varDict[varName], vmin, vmax, showBar)
                    cam = sliceCamera(sl['normal'], slFilter.SliceType.Origin, bounds, res)
                    applyCamera(view, cam)
                    outDir = os.path.join(imgRoot, 'slice_%s_%s' % (sl['name'], varName))
                    os.makedirs(outDir, exist_ok=True)
                    pv.SaveScreenshot(os.path.join(outDir, 'step_%04d.png' % stepIdx), view, ImageResolution=res)
                    pv.Hide(slFilter, view)
                    pv.Delete(slFilter)
                pv.Delete(calc)

        #clip panels
        if 'clip' in panels and setup.has_section('CLIP'):
            clCfg = setup['CLIP']
            clips = getClips(clCfg)
            variables = clCfg.get('VARIABLES', 'Mises').split()
            for varName in variables:
                if varName not in varDict:
                    continue
                eq = resolveEquation(varDict[varName], availFields)
                if not eq:
                    continue
                calc = pv.Calculator(Input=src)
                calc.ResultArrayName = varName
                calc.Function = eq
                calc.UpdatePipeline()
                vmin, vmax = fixedRanges.get(varName) or computeRange(calc, varName, varDict[varName].get('range', 'auto'))
                for cl in clips:
                    clFilter = pv.Clip(Input=calc)
                    clFilter.ClipType = 'Plane'
                    clFilter.ClipType.Origin = resolveOrigin(cl['origin'], bounds)
                    clFilter.ClipType.Normal = cl['normal']
                    clFilter.UpdatePipeline()
                    disp = pv.Show(clFilter, view)
                    disp.Representation = 'Surface With Edges' if showEdges else 'Surface'
                    pv.ColorBy(disp, ('POINTS', varName))
                    lut = pv.GetColorTransferFunction(varName)
                    configureColorBar(pv, disp, view, lut, varDict[varName], vmin, vmax, showBar)
                    cam = clipCamera(cl['normal'], bounds, res)
                    applyCamera(view, cam)
                    outDir = os.path.join(imgRoot, 'clip_%s_%s' % (cl['name'], varName))
                    os.makedirs(outDir, exist_ok=True)
                    pv.SaveScreenshot(os.path.join(outDir, 'step_%04d.png' % stepIdx), view, ImageResolution=res)
                    pv.Hide(clFilter, view)
                    pv.Delete(clFilter)
                pv.Delete(calc)

        if src is not reader:
            pv.Delete(src)
        pv.Delete(reader)

    #optional movies when multiple steps exist
    if len(selectedFiles) > 1 and setup.has_section('MOVIES') and setup['MOVIES'].get('ENABLE', 'False').lower() == 'true':
        try:
            import imagesToMovies
            fps = int(setup['MOVIES'].get('FPS', '10'))
            imagesToMovies.main([
                '--imageDir', os.path.join(caseDir, 'postProcessing', 'images'),
                '--movieDir', os.path.join(caseDir, 'postProcessing', 'movies'),
                '--fps', str(fps),
            ])
        except Exception as exc:
            print('\tWARNING: movie generation skipped (%s)' % (exc))

    print('\tDone in %.1fs' % (time.time() - t0))


def main(argv=None):
    args = parseArgs(argv)
    runPvPost(args.case, args)


if __name__ == '__main__':
    main()
