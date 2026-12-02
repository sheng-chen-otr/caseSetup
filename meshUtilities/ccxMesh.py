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

#gmsh C3D10 mesher, node 9/10 swap, surface/nset extraction, and mesh.inp writer

import os
import json
import math
import tempfile

import numpy as np


#lazy-import gmsh so CLI setup, pass 1, and pre-meshed .inp runs do not require gmsh
def _getGmsh():
    import gmsh
    return gmsh


#swap 0-indexed positions 8 and 9 (gmsh nodes 9 & 10 -> calculix C3D10 ordering)
def gmshToCcxC3d10(nodes):
    reordered = list(nodes)
    reordered[8], reordered[9] = reordered[9], reordered[8]
    return reordered


#map 3 corner node ids of a boundary triangle to calculix tet face S1-S4
def mapBoundaryTriToTetFace(tetCorners, triCorners):
    if len(tetCorners) != 4 or len(triCorners) != 3:
        return None
    triSet = set(triCorners)
    if len(triSet) != 3:
        return None
    n0, n1, n2, n3 = tetCorners
    if triSet == {n0, n1, n2}:
        return 'S1'
    if triSet == {n0, n1, n3}:
        return 'S2'
    if triSet == {n1, n2, n3}:
        return 'S3'
    if triSet == {n2, n0, n3}:
        return 'S4'
    return None


#extract scalar string/value from setupCore list-of-strings or scalar config value
def _cfgVal(cfg, key, default=None):
    if cfg is None or key not in cfg:
        return default
    val = cfg[key]
    if isinstance(val, (list, tuple)):
        return val[0] if len(val) > 0 else default
    return val


#resolve geometry file path from part config dict
def _resolveGeomPath(partCfg):
    for key in ('GEOM', 'FILE', 'GEOM_FILE', 'CAD', 'PATH', 'MESH'):
        val = _cfgVal(partCfg, key)
        if val is not None and str(val).strip() != '':
            return str(val).strip()
    raise KeyError('Part config missing geometry file key (GEOM/FILE/PATH)')


#load <stem>_pids.json into {pid: [(centroidArr, area), ...]}
def _loadPidsJson(jsonPath):
    if not os.path.isfile(jsonPath):
        return {}
    with open(jsonPath, 'r') as f:
        raw = json.load(f)

    pidsData = {}
    if isinstance(raw, dict):
        for pid, entry in raw.items():
            items = []
            if isinstance(entry, dict) and 'faces' in entry:
                faceList = entry['faces']
            elif isinstance(entry, list):
                faceList = entry
            else:
                faceList = [entry]
            for item in faceList:
                if isinstance(item, dict) and 'centroid' in item:
                    c = np.array(item['centroid'], dtype=float)
                    a = float(item.get('area', 0.0))
                    items.append((c, a))
            if items:
                pidsData[str(pid)] = items
    elif isinstance(raw, list):
        for item in raw:
            if isinstance(item, dict) and 'pid' in item and 'centroid' in item:
                pid = str(item['pid'])
                c = np.array(item['centroid'], dtype=float)
                a = float(item.get('area', 0.0))
                pidsData.setdefault(pid, []).append((c, a))
    return pidsData


#match OCC 2D faces to _pids.json centroids/areas (already in meters)
def _matchOccFacesToPids(pidsData, scaleFactor=1.0):
    gmsh = _getGmsh()
    pidSurfaces = {}
    pidCentroids = {}
    if not pidsData:
        return pidSurfaces, pidCentroids

    areaScale = scaleFactor * scaleFactor
    occFaces = []
    for dim, tag in gmsh.model.getEntities(2):
        area = float(gmsh.model.occ.getMass(dim, tag)) * areaScale
        com = np.array(gmsh.model.occ.getCenterOfMass(dim, tag), dtype=float) * scaleFactor
        occFaces.append((tag, com, area))

    pidAreaSum = {}
    pidWeightedCom = {}
    for pid, entries in pidsData.items():
        for refCom, refArea in entries:
            bestTag = None
            bestCom = None
            bestArea = 0.0
            bestScore = float('inf')
            scaleRef = math.sqrt(refArea) if refArea > 0.0 else 1.0
            distTol = max(1e-4, 0.1 * scaleRef)
            for tag, com, area in occFaces:
                dist = float(np.linalg.norm(com - refCom))
                if refArea > 0.0:
                    areaRel = abs(area - refArea) / max(refArea, 1e-18)
                    if areaRel > 0.25:
                        continue
                else:
                    areaRel = 0.0
                if dist <= distTol:
                    score = dist / distTol + areaRel
                    if score < bestScore:
                        bestScore = score
                        bestTag = tag
                        bestCom = com
                        bestArea = area
            if bestTag is not None:
                tagsForPid = pidSurfaces.setdefault(pid, [])
                if bestTag not in tagsForPid:
                    tagsForPid.append(bestTag)
                    pidAreaSum[pid] = pidAreaSum.get(pid, 0.0) + bestArea
                    if pid not in pidWeightedCom:
                        pidWeightedCom[pid] = bestCom * bestArea
                    else:
                        pidWeightedCom[pid] = pidWeightedCom[pid] + bestCom * bestArea

    for pid, tags in pidSurfaces.items():
        totArea = pidAreaSum.get(pid, 0.0)
        if totArea > 0.0:
            c = pidWeightedCom[pid] / totArea
        else:
            c = pidsData[pid][0][0]
        pidCentroids[pid] = (float(c[0]), float(c[1]), float(c[2]))

    return pidSurfaces, pidCentroids


#parse ASCII STL solids, optionally scale vertices, and return area-weighted solid stats
def _prepareScaledStl(stlPath, scaleFactor, tmpDir):
    solidStats = {}
    outLines = []
    currentSolid = None
    triVerts = []
    needWrite = (scaleFactor != 1.0)

    try:
        with open(stlPath, 'r') as f:
            for line in f:
                stripped = line.strip()
                low = stripped.lower()
                if low.startswith('solid ') or low == 'solid':
                    currentSolid = stripped[5:].strip() or 'SOLID'
                    solidStats.setdefault(currentSolid, {
                        'area': 0.0, 'wCom': np.zeros(3, dtype=float),
                        'vSum': np.zeros(3, dtype=float), 'vCnt': 0,
                        'bmin': np.full(3, np.inf), 'bmax': np.full(3, -np.inf),
                    })
                    triVerts = []
                    outLines.append(line)
                elif low.startswith('endsolid'):
                    currentSolid = None
                    triVerts = []
                    outLines.append(line)
                elif low.startswith('vertex '):
                    parts = stripped.split()
                    coords = np.array([float(parts[1]), float(parts[2]), float(parts[3])], dtype=float)
                    coords = coords * scaleFactor
                    if currentSolid is not None:
                        st = solidStats[currentSolid]
                        st['vSum'] += coords
                        st['vCnt'] += 1
                        st['bmin'] = np.minimum(st['bmin'], coords)
                        st['bmax'] = np.maximum(st['bmax'], coords)
                        triVerts.append(coords)
                        if len(triVerts) == 3:
                            a = 0.5 * float(np.linalg.norm(np.cross(triVerts[1] - triVerts[0], triVerts[2] - triVerts[0])))
                            c = (triVerts[0] + triVerts[1] + triVerts[2]) / 3.0
                            st['area'] += a
                            st['wCom'] += a * c
                            triVerts = []
                    if needWrite:
                        outLines.append('      vertex %.10g %.10g %.10g\n' % (coords[0], coords[1], coords[2]))
                else:
                    if needWrite:
                        outLines.append(line)
    except UnicodeDecodeError:
        raise ValueError('Binary STL is not supported; export ASCII STL or STEP: %s' % stlPath)

    solidCentroids = {}
    solidMeta = {}
    for pid, st in solidStats.items():
        if st['area'] > 0.0:
            c = st['wCom'] / st['area']
        elif st['vCnt'] > 0:
            c = st['vSum'] / float(st['vCnt'])
        else:
            continue
        solidCentroids[pid] = (float(c[0]), float(c[1]), float(c[2]))
        solidMeta[pid] = {
            'com': c,
            'area': st['area'],
            'bmin': st['bmin'],
            'bmax': st['bmax'],
            'diag': float(np.linalg.norm(st['bmax'] - st['bmin'])),
        }

    if needWrite:
        scaledPath = os.path.join(tmpDir, os.path.basename(stlPath))
        with open(scaledPath, 'w') as out:
            out.writelines(outLines)
        return scaledPath, solidCentroids, solidMeta
    return stlPath, solidCentroids, solidMeta


#import STL, classify surfaces, create geometry/volume, and map surfaces to solid PIDs
def _importStlAndClassify(stlPath, scaleFactor, tmpDir):
    gmsh = _getGmsh()
    gmsh.option.setNumber('Mesh.MeshSizeFromPoints', 0)
    usePath, solidCentroids, solidMeta = _prepareScaledStl(stlPath, scaleFactor, tmpDir)
    gmsh.merge(usePath)
    gmsh.model.mesh.classifySurfaces(math.radians(40.0), True, False, math.radians(180.0))
    gmsh.model.mesh.createGeometry()

    surfTags = [tag for _, tag in gmsh.model.getEntities(2)]
    if surfTags:
        sl = gmsh.model.geo.addSurfaceLoop(surfTags)
        gmsh.model.geo.addVolume([sl])
        gmsh.model.geo.synchronize()

    #match classified 2D surfaces back to STL solids using bbox + centroid + area score
    pidSurfaces = {}
    pidCentroids = {}
    if solidMeta:
        for _, tag in gmsh.model.getEntities(2):
            _, coords, _ = gmsh.model.mesh.getNodes(2, tag, includeBoundary=True)
            if len(coords) < 3:
                continue
            pts = np.asarray(coords, dtype=float).reshape(-1, 3)
            surfCom = pts.mean(axis=0)
            sMin = pts.min(axis=0)
            sMax = pts.max(axis=0)
            sDiag = max(float(np.linalg.norm(sMax - sMin)), 1e-6)
            bestPid = None
            bestScore = float('inf')
            for pid, meta in solidMeta.items():
                tol = max(1e-4, 0.05 * max(meta['diag'], sDiag))
                #skip solids whose bounding box does not overlap this classified surface
                if np.any(sMin > meta['bmax'] + tol) or np.any(sMax < meta['bmin'] - tol):
                    continue
                dCom = float(np.linalg.norm(surfCom - meta['com']))
                dBox = float(np.linalg.norm(sMin - meta['bmin']) + np.linalg.norm(sMax - meta['bmax']))
                score = dCom + 0.5 * dBox
                if score < bestScore:
                    bestScore = score
                    bestPid = pid
            if bestPid is not None:
                pidSurfaces.setdefault(bestPid, []).append(tag)
        pidCentroids = solidCentroids

    return pidSurfaces, pidCentroids


#apply Distance + Threshold refinement fields for FINE and XFINE PIDs
def _applyRefinementFields(pidSurfaces, minSize, maxSize, fineFactor, xfineFactor):
    gmsh = _getGmsh()
    threshFields = []
    smallestTarget = minSize

    for pid, surfTags in pidSurfaces.items():
        if not surfTags:
            continue
        #check XFINE before FINE since FINE is a substring of XFINE
        if 'XFINE' in pid:
            targetSize = xfineFactor * minSize
        elif 'FINE' in pid:
            targetSize = fineFactor * minSize
        else:
            continue

        if targetSize < smallestTarget:
            smallestTarget = targetSize

        distField = gmsh.model.mesh.field.add('Distance')
        gmsh.model.mesh.field.setNumbers(distField, 'SurfacesList', surfTags)
        gmsh.model.mesh.field.setNumber(distField, 'Sampling', 100)

        threshField = gmsh.model.mesh.field.add('Threshold')
        gmsh.model.mesh.field.setNumber(threshField, 'InField', distField)
        gmsh.model.mesh.field.setNumber(threshField, 'SizeMin', targetSize)
        gmsh.model.mesh.field.setNumber(threshField, 'SizeMax', maxSize)
        gmsh.model.mesh.field.setNumber(threshField, 'DistMin', targetSize)
        gmsh.model.mesh.field.setNumber(threshField, 'DistMax', 3.0 * maxSize)
        threshFields.append(threshField)

    if threshFields:
        minField = gmsh.model.mesh.field.add('Min')
        gmsh.model.mesh.field.setNumbers(minField, 'FieldsList', threshFields)
        gmsh.model.mesh.field.setAsBackgroundMesh(minField)

    #set MeshSizeMin to smallest local targetSize so gmsh does not clamp refinement
    gmsh.option.setNumber('Mesh.MeshSizeMin', smallestTarget)


#extract nodes, C3D10 elements (with node 9/10 swap), nsets, and S1-S4 surfaces
def _extractGmshPart(partName, pidSurfaces, pidCentroids, nodeOffset, elemOffset, coordScale=1.0):
    gmsh = _getGmsh()
    nodeTags, coords, _ = gmsh.model.mesh.getNodes()
    coordsArr = np.asarray(coords, dtype=float).reshape(-1, 3) * coordScale

    nodes = {}
    nodeMap = {}
    nextNodeId = nodeOffset
    for idx, gmshTag in enumerate(nodeTags):
        nextNodeId += 1
        gid = int(nextNodeId)
        tagInt = int(gmshTag)
        nodeMap[tagInt] = gid
        nodes[gid] = (float(coordsArr[idx, 0]), float(coordsArr[idx, 1]), float(coordsArr[idx, 2]))

    elemTypes, elemTagsList, elemNodeTagsList = gmsh.model.mesh.getElements(3)
    elements = []
    faceLookup = {}
    nextElemId = elemOffset
    for eType, eTags, eNodes in zip(elemTypes, elemTagsList, elemNodeTagsList):
        if int(eType) != 11:
            continue
        nodesPerElem = 10
        nElems = len(eTags)
        for i in range(nElems):
            nextElemId += 1
            gid = int(nextElemId)
            rawNodes = [nodeMap[int(t)] for t in eNodes[i * nodesPerElem:(i + 1) * nodesPerElem]]
            ccxNodes = gmshToCcxC3d10(rawNodes)
            elements.append((gid, ccxNodes))

            corners = (ccxNodes[0], ccxNodes[1], ccxNodes[2], ccxNodes[3])
            c0, c1, c2, c3 = corners
            for faceCorners, faceLabel in (
                ((c0, c1, c2), 'S1'),
                ((c0, c1, c3), 'S2'),
                ((c1, c2, c3), 'S3'),
                ((c2, c0, c3), 'S4'),
            ):
                key = tuple(sorted(faceCorners))
                faceLookup[key] = (gid, corners, faceLabel)

    partNsets = {}
    partSurfaces = {}
    surfacesInfo = {}
    nsetsInfo = {}

    for pid, surfTags in pidSurfaces.items():
        nsetName = 'N_%s_%s' % (partName, pid)
        surfName = 'S_%s_%s' % (partName, pid)
        pidNodeIds = set()
        pidSurfFaces = []
        seenFaces = set()

        for sTag in surfTags:
            sNodeTags, _, _ = gmsh.model.mesh.getNodes(2, sTag, includeBoundary=True)
            for nt in sNodeTags:
                if int(nt) in nodeMap:
                    pidNodeIds.add(nodeMap[int(nt)])

            sTypes, sETags, sENodes = gmsh.model.mesh.getElements(2, sTag)
            for sType, sTags2, sNodes2 in zip(sTypes, sETags, sENodes):
                if int(sType) == 2:
                    stride = 3
                elif int(sType) == 9:
                    stride = 6
                else:
                    continue
                for j in range(len(sTags2)):
                    triCorners = tuple(nodeMap[int(t)] for t in sNodes2[j * stride:j * stride + 3])
                    key = tuple(sorted(triCorners))
                    match = faceLookup.get(key)
                    if match is None:
                        continue
                    tetId, tetCorners, _ = match
                    faceLabel = mapBoundaryTriToTetFace(tetCorners, triCorners)
                    if faceLabel is not None and (tetId, faceLabel) not in seenFaces:
                        seenFaces.add((tetId, faceLabel))
                        pidSurfFaces.append((tetId, faceLabel))

        partNsets[nsetName] = sorted(pidNodeIds)
        partSurfaces[surfName] = pidSurfFaces
        nsetsInfo[pid] = nsetName
        surfacesInfo[pid] = surfName

    partData = {
        'partName': partName,
        'nsetName': 'N_%s' % (partName),
        'elsetName': 'E_%s' % (partName),
        'elemType': 'C3D10',
        'nodes': nodes,
        'elements': elements,
        'nsets': partNsets,
        'surfaces': partSurfaces,
    }
    partInfo = {
        'nset': partData['nsetName'],
        'elset': partData['elsetName'],
        'surfaces': surfacesInfo,
        'nsets': nsetsInfo,
        'centroids': dict(pidCentroids),
        'nodeCount': len(nodes),
        'elemCount': len(elements),
        'minSicn': 1.0,
    }
    return partData, nextNodeId, nextElemId, partInfo


#parse pre-meshed calculix .inp and offset node/element IDs cleanly
def _parsePreMeshedInp(inpPath, partName, nodeOffset, elemOffset):
    nodes = {}
    nodeMap = {}
    elemBlocks = []
    curElemBlock = None
    elemMap = {}
    elemConnByNewId = {}
    rawNsets = {}
    rawSurfaces = {}
    rawNodeSurfaces = {}
    elemType = 'C3D10'

    mode = None
    curName = None
    curGenerate = False
    curSurfType = 'ELEMENT'
    pendingElem = None
    nextNodeId = nodeOffset
    nextElemId = elemOffset

    def _flushPendingElem():
        nonlocal pendingElem, nextElemId
        if pendingElem is None or curElemBlock is None:
            return
        oldEid, conn = pendingElem
        nextElemId += 1
        newEid = nextElemId
        elemMap[oldEid] = newEid
        curElemBlock[1].append((newEid, conn))
        elemConnByNewId[newEid] = conn
        pendingElem = None

    with open(inpPath, 'r') as f:
        for line in f:
            stripped = line.strip()
            if not stripped or stripped.startswith('**'):
                continue
            if stripped.startswith('*'):
                _flushPendingElem()
                upper = stripped.upper()
                curGenerate = False
                curSurfType = 'ELEMENT'
                if upper.startswith('*NODE'):
                    mode = 'NODE'
                    curName = None
                elif upper.startswith('*ELEMENT'):
                    mode = 'ELEMENT'
                    curName = None
                    blockType = elemType
                    for tok in stripped.split(',')[1:]:
                        k, _, v = tok.strip().partition('=')
                        if k.strip().upper() == 'TYPE':
                            blockType = v.strip().upper()
                    elemType = blockType
                    curElemBlock = (blockType, [])
                    elemBlocks.append(curElemBlock)
                elif upper.startswith('*NSET'):
                    mode = 'NSET'
                    curName = None
                    for tok in stripped.split(',')[1:]:
                        tUp = tok.strip().upper()
                        if tUp == 'GENERATE':
                            curGenerate = True
                            continue
                        k, _, v = tok.strip().partition('=')
                        if k.strip().upper() == 'NSET':
                            curName = v.strip()
                    if curName:
                        rawNsets.setdefault(curName, [])
                elif upper.startswith('*SURFACE'):
                    mode = 'SURFACE'
                    curName = None
                    for tok in stripped.split(',')[1:]:
                        k, _, v = tok.strip().partition('=')
                        kUp = k.strip().upper()
                        if kUp == 'NAME':
                            curName = v.strip()
                        elif kUp == 'TYPE':
                            curSurfType = v.strip().upper()
                    if curName:
                        if curSurfType == 'NODE':
                            rawNodeSurfaces.setdefault(curName, [])
                        else:
                            rawSurfaces.setdefault(curName, [])
                else:
                    mode = None
                    curName = None
                continue

            parts = [p.strip() for p in stripped.split(',') if p.strip() != '']
            if mode == 'NODE' and len(parts) >= 4:
                oldId = int(parts[0])
                nextNodeId += 1
                newId = nextNodeId
                nodeMap[oldId] = newId
                nodes[newId] = (float(parts[1]), float(parts[2]), float(parts[3]))
            elif mode == 'ELEMENT' and len(parts) >= 1:
                if pendingElem is None:
                    if len(parts) < 2:
                        continue
                    oldEid = int(parts[0])
                    conn = [nodeMap[int(n)] for n in parts[1:]]
                    pendingElem = (oldEid, conn)
                else:
                    pendingElem[1].extend(nodeMap[int(n)] for n in parts)
                if not stripped.endswith(','):
                    _flushPendingElem()
            elif mode == 'NSET' and curName:
                if curGenerate and len(parts) >= 2:
                    startId = int(parts[0])
                    endId = int(parts[1])
                    stepId = int(parts[2]) if len(parts) >= 3 else 1
                    for oldId in range(startId, endId + 1, stepId):
                        if oldId in nodeMap:
                            rawNsets[curName].append(nodeMap[oldId])
                else:
                    for p in parts:
                        oldId = int(p)
                        if oldId in nodeMap:
                            rawNsets[curName].append(nodeMap[oldId])
            elif mode == 'SURFACE' and curName:
                if curSurfType == 'NODE':
                    for p in parts:
                        if p in rawNsets:
                            rawNodeSurfaces[curName].extend(rawNsets[p])
                        elif p.isdigit() and int(p) in nodeMap:
                            rawNodeSurfaces[curName].append(nodeMap[int(p)])
                elif len(parts) >= 2:
                    oldEid = int(parts[0])
                    faceLabel = parts[1].upper()
                    if oldEid in elemMap:
                        rawSurfaces[curName].append((elemMap[oldEid], faceLabel))

    _flushPendingElem()
    elements = []
    for _, blkElems in elemBlocks:
        elements.extend(blkElems)

    partNsets = {}
    nsetsInfo = {}
    centroids = {}
    for pid, nids in rawNsets.items():
        nsetName = 'N_%s_%s' % (partName, pid)
        partNsets[nsetName] = nids
        nsetsInfo[pid] = nsetName
        if nids:
            arr = np.array([nodes[nid] for nid in nids], dtype=float)
            c = arr.mean(axis=0)
            centroids[pid] = (float(c[0]), float(c[1]), float(c[2]))

    partSurfaces = {}
    surfacesInfo = {}
    for pid, faces in rawSurfaces.items():
        surfName = 'S_%s_%s' % (partName, pid)
        partSurfaces[surfName] = faces
        surfacesInfo[pid] = surfName
        if pid not in centroids and faces:
            sNodes = set()
            for eid, _ in faces:
                sNodes.update(elemConnByNewId.get(eid, []))
            if sNodes:
                arr = np.array([nodes[nid] for nid in sNodes if nid in nodes], dtype=float)
                if len(arr) > 0:
                    c = arr.mean(axis=0)
                    centroids[pid] = (float(c[0]), float(c[1]), float(c[2]))

    for pid, nids in rawNodeSurfaces.items():
        if pid not in nsetsInfo and nids:
            nsetName = 'N_%s_%s' % (partName, pid)
            partNsets[nsetName] = sorted(set(nids))
            nsetsInfo[pid] = nsetName
            arr = np.array([nodes[nid] for nid in partNsets[nsetName]], dtype=float)
            c = arr.mean(axis=0)
            centroids[pid] = (float(c[0]), float(c[1]), float(c[2]))

    partData = {
        'partName': partName,
        'nsetName': 'N_%s' % (partName),
        'elsetName': 'E_%s' % (partName),
        'elemType': elemType,
        'elemBlocks': [(bt, be) for bt, be in elemBlocks if be],
        'nodes': nodes,
        'elements': elements,
        'nsets': partNsets,
        'surfaces': partSurfaces,
    }
    partInfo = {
        'nset': partData['nsetName'],
        'elset': partData['elsetName'],
        'surfaces': surfacesInfo,
        'nsets': nsetsInfo,
        'centroids': centroids,
        'nodeCount': len(nodes),
        'elemCount': len(elements),
        'minSicn': 1.0,
    }
    return partData, nextNodeId, nextElemId, partInfo


#write combined mesh.inp for all parts with clean node/element IDs, nsets, and surfaces
def _writeMeshInp(partsData, outPath):
    with open(outPath, 'w') as f:
        f.write('** CalculiX mesh generated by ccxMesh.py\n')
        f.write('*NODE, NSET=NALL\n')
        for pdata in partsData:
            for nid in sorted(pdata['nodes'].keys()):
                x, y, z = pdata['nodes'][nid]
                f.write('%d, %.10g, %.10g, %.10g\n' % (nid, x, y, z))

        for pdata in partsData:
            blocks = pdata.get('elemBlocks') or [(pdata['elemType'], pdata['elements'])]
            for eType, blkElems in blocks:
                if not blkElems:
                    continue
                f.write('*ELEMENT, TYPE=%s, ELSET=%s\n' % (eType, pdata['elsetName']))
                for eid, conn in blkElems:
                    connStr = ', '.join(str(n) for n in conn)
                    f.write('%d, %s\n' % (eid, connStr))

        for pdata in partsData:
            allNids = sorted(pdata['nodes'].keys())
            f.write('*NSET, NSET=%s\n' % (pdata['nsetName']))
            for i in range(0, len(allNids), 16):
                f.write(', '.join(str(n) for n in allNids[i:i + 16]) + '\n')

            for nsetName, nids in pdata['nsets'].items():
                if not nids:
                    continue
                f.write('*NSET, NSET=%s\n' % (nsetName))
                for i in range(0, len(nids), 16):
                    f.write(', '.join(str(n) for n in nids[i:i + 16]) + '\n')

            for surfName, faces in pdata['surfaces'].items():
                if not faces:
                    continue
                f.write('*SURFACE, NAME=%s, TYPE=ELEMENT\n' % (surfName))
                for eid, faceLabel in faces:
                    f.write('%d, %s\n' % (eid, faceLabel))


#mesh all parts and write outDir/mesh.inp
def meshParts(partsCfg, generalCfg, outDir='.'):
    os.makedirs(outDir, exist_ok=True)
    geomUnits = str(_cfgVal(generalCfg, 'GEOM_UNITS', 'mm')).strip().lower()
    scaleFactor = 0.001 if geomUnits == 'mm' else 1.0
    fineFactor = float(_cfgVal(generalCfg, 'FINE_FACTOR', 0.5))
    xfineFactor = float(_cfgVal(generalCfg, 'XFINE_FACTOR', 0.25))
    minSicnGate = float(_cfgVal(generalCfg, 'MIN_SICN_GATE', 0.05))

    print('\n\tMeshing parts (units=%s, scale=%g)...' % (geomUnits, scaleFactor))

    nodeOffset = 0
    elemOffset = 0
    partsData = []
    meshInfo = {}

    for rawKey, partCfg in partsCfg.items():
        partName = rawKey[5:] if rawKey.startswith('PART-') else rawKey
        geomPath = _resolveGeomPath(partCfg)
        ext = os.path.splitext(geomPath)[1].lower()
        print('\t\tPart %s (%s)' % (partName, geomPath))

        if ext == '.inp':
            pdata, nodeOffset, elemOffset, pinfo = _parsePreMeshedInp(
                geomPath, partName, nodeOffset, elemOffset
            )
            partsData.append(pdata)
            meshInfo[partName] = pinfo
            continue

        rawMinSize = float(_cfgVal(partCfg, 'MIN_SIZE', 1.5))
        rawMaxSize = float(_cfgVal(partCfg, 'MAX_SIZE', 5.0))
        curvPts = float(_cfgVal(partCfg, 'CURVATURE_PTS', 16))
        isStep = ext in ('.step', '.stp')
        #mesh STEP in native units (e.g. mm) to avoid OCC tolerance issues, then scale nodes to meters
        minSize = rawMinSize if isStep else rawMinSize * scaleFactor
        maxSize = rawMaxSize if isStep else rawMaxSize * scaleFactor
        extractScale = scaleFactor if isStep else 1.0

        gmsh = _getGmsh()
        didInit = not gmsh.isInitialized()
        if didInit:
            gmsh.initialize()
        gmsh.option.setNumber('General.Terminal', 0)

        try:
            gmsh.model.add(partName)
            gmsh.option.setNumber('Mesh.MeshSizeMin', minSize)
            gmsh.option.setNumber('Mesh.MeshSizeMax', maxSize)
            gmsh.option.setNumber('Mesh.MeshSizeFromCurvature', curvPts)

            with tempfile.TemporaryDirectory() as tmpDir:
                if isStep:
                    gmsh.option.setString('Geometry.OCCTargetUnit', 'MM' if geomUnits == 'mm' else 'M')
                    gmsh.model.occ.importShapes(geomPath)
                    gmsh.model.occ.synchronize()
                    pidsJsonPath = os.path.splitext(geomPath)[0] + '_pids.json'
                    pidsData = _loadPidsJson(pidsJsonPath)
                    pidSurfaces, pidCentroids = _matchOccFacesToPids(pidsData, scaleFactor=scaleFactor)
                elif ext == '.stl':
                    pidSurfaces, pidCentroids = _importStlAndClassify(
                        geomPath, scaleFactor, tmpDir
                    )
                else:
                    raise ValueError('Unsupported geometry extension: %s' % (ext))

                _applyRefinementFields(
                    pidSurfaces, minSize, maxSize, fineFactor, xfineFactor
                )

                try:
                    gmsh.model.mesh.generate(3)
                except Exception as meshErr:
                    errLow = str(meshErr).lower()
                    if 'closed loop' in errLow or 'plc error' in errLow or 'intersect' in errLow:
                        print('\t\t\tWARNING: 2D/3D mesh failed (%s); retrying with MeshAdapt + HXT and finer curvature/min size...' % (meshErr))
                        gmsh.model.mesh.clear()
                        gmsh.option.setNumber('Mesh.Algorithm', 1)
                        gmsh.option.setNumber('Mesh.Algorithm3D', 10)
                        gmsh.option.setNumber('Mesh.MeshSizeMin', minSize * 0.25)
                        gmsh.option.setNumber('Mesh.MeshSizeFromCurvature', max(curvPts, 24))
                        gmsh.model.mesh.generate(3)
                    else:
                        raise
                gmsh.model.mesh.optimize('Netgen')
                gmsh.model.mesh.optimize('Relocate3D')
                gmsh.model.mesh.setOrder(2)
                gmsh.model.mesh.optimize('HighOrder')

                elemTypes, elemTagsList, _ = gmsh.model.mesh.getElements(3)
                tetTags = []
                for eType, eTags in zip(elemTypes, elemTagsList):
                    if int(eType) == 11:
                        tetTags.extend(eTags)
                if not tetTags:
                    raise RuntimeError('No C3D10 tetrahedra generated for part %s' % (partName))

                qualities = gmsh.model.mesh.getElementQualities(tetTags, 'minSICN')
                minSicn = float(min(qualities))
                print('\t\t\tElements: %d, minSICN: %.4f' % (len(tetTags), minSicn))

                if minSicn <= 0.0 or minSicn < minSicnGate:
                    badVtk = os.path.join(outDir, 'badTets.vtk')
                    gmsh.write(badVtk)
                    raise RuntimeError(
                        'Quality gate failed for %s: minSICN=%.4f < %.4f (wrote %s)'
                        % (partName, minSicn, minSicnGate, badVtk)
                    )

                pdata, nodeOffset, elemOffset, pinfo = _extractGmshPart(
                    partName, pidSurfaces, pidCentroids, nodeOffset, elemOffset, coordScale=extractScale
                )
                pinfo['minSicn'] = minSicn
                partsData.append(pdata)
                meshInfo[partName] = pinfo
        finally:
            if didInit:
                gmsh.finalize()
            else:
                gmsh.clear()

    meshInpPath = os.path.join(outDir, 'mesh.inp')
    _writeMeshInp(partsData, meshInpPath)
    print('\t\tWrote %s' % (meshInpPath))
    return meshInfo
