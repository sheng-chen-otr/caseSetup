/*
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
*/

// remeshing helper: map fix and mass fix after mapping onto a new mesh
//   remeshMassFix -time <t>                prints "gasMass <m>" (when rho exists)
//   remeshMassFix -time <t> -writeCover    writes remeshCover = 1 on the old mesh before mapping, fills the
//                                          matrix temperature Ts_<zone> of each porous zone outside the zone with
//                                          the zone values (a few cell layers), and writes thermal remapping helpers
//                                          (remeshSrcC, remeshGradT, remeshWallGradT, remeshWallDist, remeshWallAlpha)
//                                          so -combine can do 2nd-order thermal reconstruction and wall-flux-consistent
//                                          near-wall reconstruction on the new mesh
//   remeshMassFix -time <t> -combine       after the volume-weighted map (mapFieldsPar, cellVolumeWeight, weights
//                                          normalised over the overlap): new cells with no overlap at all are left
//                                          at zero (snapped walls never match exactly, T = 0 crashes the thermo).
//                                          They are found from remeshCover (< -minCover, default 0.05) and filled
//                                          from their covered neighbours (and fixed-value boundary faces), layer by
//                                          layer (across processor patches); matrix fields (Ts_<zone>, solidFrac_<zone>)
//                                          are only filled within their cellZone; processor patch values are then
//                                          evaluated from the cells. For compressible cases with thermal helpers:
//                                          applies bounded 2nd-order gradient reconstruction to T, refreshes near-wall
//                                          turbulence (k, omega, nut, alphat) and wall-flux-consistent layer-1 T, and
//                                          recomputes rho = thermo.rho() so step 1 has no EOS density mismatch pulse.
//                                          The fill replaces a second, nearest-cell map: v2412 mapNearest crashes
//                                          in parallel (cell walk over a disconnected piece of the old mesh)
//   remeshMassFix -time <t> -mass <m>      scales p and rho by m/gasMass (T kept, rho ~ p for a perfect gas)
//   remeshMassFix -time 0 -warmStart <zone> -warmStartT '(Tlow Thigh)'
//                                          warm start: gas T along z from Tlow at the -z end of the cellZone to Thigh
//                                          at its +z end (cell centres, as the matrix start), constant beyond the
//                                          ends; p uniform so the gas mass (sum p V/T, R cancels) is kept. Running it
//                                          again gives the same fields
// setExprFields would do the scaling, but v2412 aborts on any expression that reads a field

#include "argList.H"
#include "timeSelector.H"
#include "Time.H"
#include "fvMesh.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "IOobjectList.H"
#include "calculatedFvPatchFields.H"
#include "wallPolyPatch.H"
#include "gradScheme.H"
#include "surfaceInterpolate.H"
#include "fluidThermo.H"
#include "turbulentFluidThermoModel.H"
#include "IStringStream.H"
#include "OSspecific.H"
#include "IOmanip.H"
#include "syncTools.H"
#include "Pair.H"

using namespace Foam;

static const word coverName("remeshCover");
static const word srcCName("remeshSrcC");
static const word gradTName("remeshGradT");
static const word wallGradTName("remeshWallGradT");
static const word wallDistName("remeshWallDist");
static const word wallAlphaName("remeshWallAlpha");
static const word matSrcZPrefix("remeshMatSrcZ_");
static const word matGradZPrefix("remeshMatGradZ_");
static const word matMetaName("remeshMatrixMeta");


bool isRemeshHelper(const word& name)
{
    return name == coverName
        || name == srcCName
        || name == gradTName
        || name == wallGradTName
        || name == wallDistName
        || name == wallAlphaName
        || (name.size() > matSrcZPrefix.size() && name.substr(0, matSrcZPrefix.size()) == matSrcZPrefix)
        || (name.size() > matGradZPrefix.size() && name.substr(0, matGradZPrefix.size()) == matGradZPrefix);
}


// evaluate coupled (processor/cyclic) patch fields in a way that works across OpenFOAM v2112..v2606
template<class Type>
void evaluateCoupled(GeometricField<Type, fvPatchField, volMesh>& fld)
{
    auto& bf = fld.boundaryFieldRef();
    const label nReq = Pstream::nRequests();
    forAll(bf, patchi)
    {
        if (bf[patchi].coupled())
        {
            bf[patchi].initEvaluate(Pstream::defaultCommsType);
        }
    }
    if (Pstream::parRun() && Pstream::defaultCommsType == Pstream::commsTypes::nonBlocking)
    {
        Pstream::waitRequests(nReq);
    }
    forAll(bf, patchi)
    {
        if (bf[patchi].coupled())
        {
            bf[patchi].evaluate(Pstream::defaultCommsType);
        }
    }
}


// cells not set yet = inverse-distance weighted average of their set neighbours (and fixed-value boundary faces
// when fldPtr is given), one layer per pass (across processor patches too), until every cell is set or maxLayers
// passes are done. when allowed is non-null, only cells with (*allowed)[c] > 0.5 are filled.
// returns the number of cells filled
template<class Type>
label fillFromNeighbours
(
    const fvMesh& mesh,
    Field<Type>& values,
    scalarField& isSet,
    const label maxLayers,
    const scalarField* allowed = nullptr,
    const GeometricField<Type, fvPatchField, volMesh>* fldPtr = nullptr
)
{
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    const label nInternal = mesh.nInternalFaces();
    const vectorField& C = mesh.C().primitiveField();
    label nFilled = 0;

    // precompute processor neighbour cell centres for inverse-distance weights
    vectorField nbrC(mesh.nBoundaryFaces(), Zero);
    syncTools::swapBoundaryCellPositions(mesh, C, nbrC);

    for (label layer = 0; layer < maxLayers; ++layer)
    {
        Field<Type> sum(mesh.nCells(), Zero);
        scalarField wSum(mesh.nCells(), 0);
        boolList hasCellNbr(mesh.nCells(), false);

        for (label facei = 0; facei < nInternal; ++facei)
        {
            const label o = own[facei];
            const label n = nei[facei];
            if (isSet[n] > 0.5 && isSet[o] < 0.5 && (!allowed || (*allowed)[o] > 0.5))
            {
                const scalar w = 1.0/max(mag(C[n] - C[o]), scalar(VSMALL));
                sum[o] += w*values[n];
                wSum[o] += w;
                hasCellNbr[o] = true;
            }
            if (isSet[o] > 0.5 && isSet[n] < 0.5 && (!allowed || (*allowed)[n] > 0.5))
            {
                const scalar w = 1.0/max(mag(C[o] - C[n]), scalar(VSMALL));
                sum[n] += w*values[o];
                wSum[n] += w;
                hasCellNbr[n] = true;
            }
        }
        // neighbours on the other side of processor/coupled patches
        scalarField nbrSet(mesh.nBoundaryFaces());
        Field<Type> nbrValue(mesh.nBoundaryFaces());
        syncTools::swapBoundaryCellList(mesh, isSet, nbrSet);
        syncTools::swapBoundaryCellList(mesh, values, nbrValue);
        for (const polyPatch& pp : mesh.boundaryMesh())
        {
            if (!pp.coupled())
            {
                continue;
            }
            forAll(pp, i)
            {
                const label bFacei = pp.start() + i - nInternal;
                const label o = own[pp.start() + i];
                if (nbrSet[bFacei] > 0.5 && isSet[o] < 0.5 && (!allowed || (*allowed)[o] > 0.5))
                {
                    const scalar w = 1.0/max(mag(nbrC[bFacei] - C[o]), scalar(VSMALL));
                    sum[o] += w*nbrValue[bFacei];
                    wSum[o] += w;
                    hasCellNbr[o] = true;
                }
            }
        }
        // include fixed-value boundary faces (e.g. hot wall T_w, no-slip U_w, low-Re k_w) once an interior
        // neighbour is available (or on the last pass as a fallback), giving linear wall-to-interior interpolation
        if (fldPtr)
        {
            const auto& bf = fldPtr->boundaryField();
            const auto& Cf = mesh.Cf().boundaryField();
            forAll(bf, patchi)
            {
                const fvPatchField<Type>& pf = bf[patchi];
                if (pf.coupled() || !pf.fixesValue())
                {
                    continue;
                }
                const labelUList& fc = pf.patch().faceCells();
                forAll(pf, i)
                {
                    const label o = fc[i];
                    if (isSet[o] < 0.5 && (!allowed || (*allowed)[o] > 0.5)
                        && (hasCellNbr[o] || layer == maxLayers - 1))
                    {
                        const scalar w = 1.0/max(mag(Cf[patchi][i] - C[o]), scalar(VSMALL));
                        sum[o] += w*pf[i];
                        wSum[o] += w;
                    }
                }
            }
        }
        label nLayer = 0;
        forAll(values, celli)
        {
            if (wSum[celli] > 0)
            {
                values[celli] = sum[celli]/wSum[celli];
                isSet[celli] = 1;
                ++nLayer;
            }
        }
        nFilled += nLayer;
        if (returnReduce(nLayer, sumOp<label>()) == 0)
        {
            break;
        }
    }
    return nFilled;
}


word matrixZone(const word& name);


template<class Type>
label combineFields
(
    const fvMesh& mesh,
    const IOobjectList& objects,
    const volScalarField& cover,
    const scalar minCover,
    label& nUncovered,
    label& nUnfilled
)
{
    typedef GeometricField<Type, fvPatchField, volMesh> fieldType;
    label nFields = 0;

    for (const word& name : objects.sortedNames(fieldType::typeName))
    {
        if (isRemeshHelper(name))
        {
            continue;
        }
        fieldType fld
        (
            IOobject(name, mesh.time().timeName(), mesh, IOobject::MUST_READ, IOobject::NO_WRITE, false),
            mesh
        );

        // matrix fields (Ts_<zone>, solidFrac_<zone>) only fill uncovered cells inside their cellZone
        const word zone(matrixZone(name));
        const label zoneID = zone.empty() ? -1 : mesh.cellZones().findZoneID(zone);
        scalarField inZone;
        const scalarField* allowed = nullptr;
        if (zoneID != -1)
        {
            inZone.setSize(mesh.nCells(), 0);
            for (const label celli : mesh.cellZones()[zoneID])
            {
                inZone[celli] = 1;
            }
            allowed = &inZone;
        }

        // covered cells: volume-weighted average over the overlap, the others from their neighbours
        Field<Type>& values = fld.primitiveFieldRef();
        scalarField isSet(mesh.nCells(), 0);
        label nLocal = 0;
        forAll(values, celli)
        {
            if (cover[celli] >= minCover)
            {
                values[celli] /= cover[celli];
                isSet[celli] = allowed ? (*allowed)[celli] : 1;
            }
            else if (!allowed || (*allowed)[celli] > 0.5)
            {
                ++nLocal;
            }
        }
        // pass fld for boundary-aware wall interpolation on non-matrix fields
        fillFromNeighbours(mesh, values, isSet, 20, allowed, allowed ? nullptr : &fld);
        label nLeft = 0;
        forAll(isSet, celli)
        {
            if (isSet[celli] < 0.5 && (!allowed || (*allowed)[celli] > 0.5))
            {
                ++nLeft;
            }
        }
        nUncovered = returnReduce(nLocal, sumOp<label>());
        nUnfilled = returnReduce(nLeft, sumOp<label>());

        // processor (coupled) patches from the filled cells: the mapped values next to uncovered cells are zero,
        // and the thermo is built from them before the solver updates anything (T = 0 -> FPE). Wall values come
        // from the patch map (nearest face)
        evaluateCoupled(fld);

        fld.write();
        ++nFields;
    }
    return nFields;
}


// zone of a matrix field: Ts_<zone> (matrix temperature) or solidFrac_<zone> (fibre fraction of a random-fibre zone)
word matrixZone(const word& name)
{
    for (const word& prefix : {word("Ts_"), word("solidFrac_")})
    {
        if (name.size() > prefix.size() && name.substr(0, prefix.size()) == prefix)
        {
            return name.substr(prefix.size());
        }
    }
    return word::null;
}


// porous zones with matrix fields whose cellZone exists
wordList matrixFields(const fvMesh& mesh, const IOobjectList& objects)
{
    wordList names;
    for (const word& name : objects.sortedNames(volScalarField::typeName))
    {
        const word zone(matrixZone(name));
        if (!zone.empty() && mesh.cellZones().findZoneID(zone) != -1)
        {
            names.append(name);
        }
    }
    return names;
}


// zone volume and volume average (matrix temperature) or integral (fibre volume)
void matrixReport(const fvMesh& mesh, const volScalarField& Ts, const word& when)
{
    const labelList& cells = mesh.cellZones()[mesh.cellZones().findZoneID(matrixZone(Ts.name()))];
    scalar vol = 0;
    scalar sumTV = 0;
    for (const label celli : cells)
    {
        vol += mesh.V()[celli];
        sumTV += Ts[celli]*mesh.V()[celli];
    }
    reduce(vol, sumOp<scalar>());
    reduce(sumTV, sumOp<scalar>());
    if (Ts.name().substr(0, 3) == "Ts_")
    {
        Info<< "matrix " << Ts.name() << " " << when << ": zone volume " << setprecision(10) << vol
            << " m3, mean Ts " << sumTV/max(vol, VSMALL) << " K" << endl;
    }
    else
    {
        Info<< "matrix " << Ts.name() << " " << when << ": zone volume " << setprecision(10) << vol
            << " m3, fibre volume " << sumTV << " m3 (the solver scales it back to SOLID_MASS)" << endl;
    }
}


// Ts outside its zone from the zone values, nLayers cell layers deep
void extendMatrixField(const fvMesh& mesh, volScalarField& Ts, const label nLayers)
{
    scalarField isSet(mesh.nCells(), 0);
    for (const label celli : mesh.cellZones()[mesh.cellZones().findZoneID(matrixZone(Ts.name()))])
    {
        isSet[celli] = 1;
    }
    const label nFilled = returnReduce(fillFromNeighbours(mesh, Ts.primitiveFieldRef(), isSet, nLayers), sumOp<label>());
    Info<< "matrix " << Ts.name() << ": " << nFilled << " cells around the zone set from the zone (" << nLayers
        << " layers)" << endl;
}


// write per-zone axial source-z, interior dTs/dz, and zone metadata (mean/min/max Ts, z bounds) on the old mesh
// before extending Ts and running mapFieldsPar, so -combine can undo octree-snapping end-layer shifts and conserve
// matrix thermal energy
void writeMatrixHelpers(const fvMesh& mesh, const IOobjectList& objects)
{
    const word tName(mesh.time().timeName());
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    const label nInternal = mesh.nInternalFaces();
    const vectorField& C = mesh.C().primitiveField();
    const scalarField& V = mesh.V();

    vectorField nbrC(mesh.nBoundaryFaces(), Zero);
    syncTools::swapBoundaryCellPositions(mesh, C, nbrC);

    IOdictionary meta
    (
        IOobject(matMetaName, tName, "uniform", mesh.time(), IOobject::NO_READ, IOobject::NO_WRITE, false)
    );
    bool anyTs = false;

    for (const word& name : matrixFields(mesh, objects))
    {
        volScalarField Ts
        (
            IOobject(name, tName, mesh, IOobject::MUST_READ, IOobject::NO_WRITE, false),
            mesh
        );
        matrixReport(mesh, Ts, "before the map");

        if (name.substr(0, 3) == "Ts_")
        {
            const word zone(matrixZone(name));
            const labelList& zoneCells = mesh.cellZones()[mesh.cellZones().findZoneID(zone)];

            scalarField inZone(mesh.nCells(), 0);
            scalar volOld = 0;
            scalar sumTV = 0;
            scalar TsMinOld = GREAT;
            scalar TsMaxOld = -GREAT;
            scalar zMinOld = GREAT;
            scalar zMaxOld = -GREAT;
            for (const label celli : zoneCells)
            {
                inZone[celli] = 1;
                volOld += V[celli];
                sumTV += Ts[celli]*V[celli];
                TsMinOld = min(TsMinOld, Ts[celli]);
                TsMaxOld = max(TsMaxOld, Ts[celli]);
                zMinOld = min(zMinOld, C[celli].z());
                zMaxOld = max(zMaxOld, C[celli].z());
            }
            reduce(volOld, sumOp<scalar>());
            reduce(sumTV, sumOp<scalar>());
            reduce(TsMinOld, minOp<scalar>());
            reduce(TsMaxOld, maxOp<scalar>());
            reduce(zMinOld, minOp<scalar>());
            reduce(zMaxOld, maxOp<scalar>());

            if (volOld > VSMALL)
            {
                dictionary zDict;
                zDict.add("vol", volOld);
                zDict.add("meanTs", sumTV/volOld);
                zDict.add("TsMin", TsMinOld);
                zDict.add("TsMax", TsMaxOld);
                zDict.add("zMin", zMinOld);
                zDict.add("zMax", zMaxOld);
                meta.add(zone, zDict);
                anyTs = true;

                // interior-only weighted least-squares dTs/dz within zoneCells (no cliff from outside-zone Ts)
                scalarField num(mesh.nCells(), 0);
                scalarField den(mesh.nCells(), 0);
                for (label facei = 0; facei < nInternal; ++facei)
                {
                    const label o = own[facei];
                    const label n = nei[facei];
                    if (inZone[o] > 0.5 && inZone[n] > 0.5)
                    {
                        const vector d = C[n] - C[o];
                        const scalar dz = d.z();
                        const scalar dT = Ts[n] - Ts[o];
                        const scalar w = 1.0/max(magSqr(d), scalar(VSMALL));
                        const scalar wNum = w*dz*dT;
                        const scalar wDen = w*dz*dz;
                        num[o] += wNum;
                        den[o] += wDen;
                        num[n] += wNum;
                        den[n] += wDen;
                    }
                }
                scalarField nbrInZone(mesh.nBoundaryFaces(), 0);
                scalarField nbrTs(mesh.nBoundaryFaces(), 0);
                syncTools::swapBoundaryCellList(mesh, inZone, nbrInZone);
                syncTools::swapBoundaryCellList(mesh, Ts.primitiveField(), nbrTs);
                for (const polyPatch& pp : mesh.boundaryMesh())
                {
                    if (!pp.coupled())
                    {
                        continue;
                    }
                    forAll(pp, i)
                    {
                        const label bFacei = pp.start() + i - nInternal;
                        const label o = own[pp.start() + i];
                        if (inZone[o] > 0.5 && nbrInZone[bFacei] > 0.5)
                        {
                            const vector d = nbrC[bFacei] - C[o];
                            const scalar dz = d.z();
                            const scalar dT = nbrTs[bFacei] - Ts[o];
                            const scalar w = 1.0/max(magSqr(d), scalar(VSMALL));
                            num[o] += w*dz*dT;
                            den[o] += w*dz*dz;
                        }
                    }
                }

                // source-z and dTs/dz fields extended 4 layers outward in the same way as Ts
                volScalarField matSrcZ
                (
                    IOobject(matSrcZPrefix + zone, tName, mesh, IOobject::NO_READ, IOobject::NO_WRITE, false),
                    mesh,
                    dimensionedScalar(dimLength, Zero),
                    calculatedFvPatchScalarField::typeName
                );
                volScalarField matGradZ
                (
                    IOobject(matGradZPrefix + zone, tName, mesh, IOobject::NO_READ, IOobject::NO_WRITE, false),
                    mesh,
                    dimensionedScalar(dimTemperature/dimLength, Zero),
                    calculatedFvPatchScalarField::typeName
                );
                for (const label celli : zoneCells)
                {
                    matSrcZ[celli] = C[celli].z();
                    matGradZ[celli] = (den[celli] > VSMALL ? num[celli]/den[celli] : 0.0);
                }
                scalarField isSetZ(inZone);
                scalarField isSetG(inZone);
                fillFromNeighbours(mesh, matSrcZ.primitiveFieldRef(), isSetZ, 4);
                fillFromNeighbours(mesh, matGradZ.primitiveFieldRef(), isSetG, 4);
                evaluateCoupled(matSrcZ);
                evaluateCoupled(matGradZ);
                matSrcZ.write();
                matGradZ.write();
            }
        }

        extendMatrixField(mesh, Ts, 4);
        Ts.write();
    }

    if (anyTs)
    {
        meta.regIOobject::write();
    }
}


// after combineFields on the new mesh: compensate axial octree-snapping shift of each porous matrix zone using
// normalized z coordinates (z_equiv - srcZ) and bounded exact mean-Ts conservation
void reconstructMatrixFields
(
    const fvMesh& mesh,
    const volScalarField& cover,
    const scalar minCover,
    const IOobjectList& objects
)
{
    const word tName(mesh.time().timeName());
    IOobject metaIO
    (
        matMetaName,
        tName,
        "uniform",
        mesh.time(),
        IOobject::MUST_READ,
        IOobject::NO_WRITE,
        false
    );
    if (!metaIO.typeHeaderOk<IOdictionary>(false))
    {
        return;
    }
    const IOdictionary meta(metaIO);
    const vectorField& C = mesh.C().primitiveField();
    const scalarField& V = mesh.V();

    for (const word& name : matrixFields(mesh, objects))
    {
        if (name.substr(0, 3) != "Ts_")
        {
            continue;
        }
        const word zone(matrixZone(name));
        if (!meta.found(zone))
        {
            continue;
        }
        const dictionary& zDict = meta.subDict(zone);
        const scalar meanOld = zDict.get<scalar>("meanTs");
        const scalar TsMinOld = zDict.get<scalar>("TsMin");
        const scalar TsMaxOld = zDict.get<scalar>("TsMax");
        const scalar zMinOld = zDict.get<scalar>("zMin");
        const scalar zMaxOld = zDict.get<scalar>("zMax");
        const scalar spanOld = zMaxOld - zMinOld;

        volScalarField Ts
        (
            IOobject(name, tName, mesh, IOobject::MUST_READ, IOobject::NO_WRITE, false),
            mesh
        );
        const labelList& zoneCells = mesh.cellZones()[mesh.cellZones().findZoneID(zone)];

        scalar volNew = 0;
        scalar sumBefore = 0;
        scalar zMinNew = GREAT;
        scalar zMaxNew = -GREAT;
        for (const label celli : zoneCells)
        {
            volNew += V[celli];
            sumBefore += Ts[celli]*V[celli];
            zMinNew = min(zMinNew, C[celli].z());
            zMaxNew = max(zMaxNew, C[celli].z());
        }
        reduce(volNew, sumOp<scalar>());
        reduce(sumBefore, sumOp<scalar>());
        reduce(zMinNew, minOp<scalar>());
        reduce(zMaxNew, maxOp<scalar>());
        if (volNew <= VSMALL)
        {
            continue;
        }
        const scalar meanBefore = sumBefore/volNew;
        const scalar spanNew = zMaxNew - zMinNew;

        // Stage A: normalized-z Taylor shift Ts(z_equiv) = Ts_mapped + dTs/dz * (z_equiv - srcZ)
        const word srcZName(matSrcZPrefix + zone);
        const word gradZName(matGradZPrefix + zone);
        if (spanOld > SMALL && spanNew > SMALL && objects.found(srcZName) && objects.found(gradZName))
        {
            const volScalarField srcZRaw
            (
                IOobject(srcZName, tName, mesh, IOobject::MUST_READ, IOobject::NO_WRITE, false),
                mesh
            );
            const volScalarField gradZRaw
            (
                IOobject(gradZName, tName, mesh, IOobject::MUST_READ, IOobject::NO_WRITE, false),
                mesh
            );
            const scalar maxShift = max(0.25*spanOld, 2.0*max(mag(zMinNew - zMinOld), mag(zMaxNew - zMaxOld)));
            for (const label celli : zoneCells)
            {
                if (cover[celli] >= minCover)
                {
                    const scalar s = (C[celli].z() - zMinNew)/spanNew;
                    const scalar zEquiv = zMinOld + s*spanOld;
                    const scalar srcZ = srcZRaw[celli]/cover[celli];
                    const scalar gZ = gradZRaw[celli]/cover[celli];
                    const scalar dz = min(max(zEquiv - srcZ, -maxShift), maxShift);
                    Ts[celli] = min(max(Ts[celli] + gZ*dz, TsMinOld), TsMaxOld);
                }
            }
        }

        scalar sumAfterShift = 0;
        for (const label celli : zoneCells)
        {
            sumAfterShift += Ts[celli]*V[celli];
        }
        reduce(sumAfterShift, sumOp<scalar>());
        const scalar meanAfterShift = sumAfterShift/volNew;

        // Stage B: bounded exact mean-Ts conservation (keeps every cell within [TsMinOld, TsMaxOld])
        scalar meanCur = meanAfterShift;
        for (label iter = 0; iter < 8; ++iter)
        {
            const scalar deltaT = meanOld - meanCur;
            if (mag(deltaT) <= 1e-10)
            {
                break;
            }
            scalar freeVol = 0;
            for (const label celli : zoneCells)
            {
                if ((deltaT > 0 && Ts[celli] < TsMaxOld - SMALL)
                    || (deltaT < 0 && Ts[celli] > TsMinOld + SMALL))
                {
                    freeVol += V[celli];
                }
            }
            reduce(freeVol, sumOp<scalar>());
            if (freeVol <= VSMALL)
            {
                break;
            }
            const scalar step = deltaT*(volNew/freeVol);
            scalar sumNew = 0;
            for (const label celli : zoneCells)
            {
                if ((deltaT > 0 && Ts[celli] < TsMaxOld - SMALL)
                    || (deltaT < 0 && Ts[celli] > TsMinOld + SMALL))
                {
                    Ts[celli] = min(max(Ts[celli] + step, TsMinOld), TsMaxOld);
                }
                sumNew += Ts[celli]*V[celli];
            }
            reduce(sumNew, sumOp<scalar>());
            meanCur = sumNew/volNew;
        }

        evaluateCoupled(Ts);
        Ts.write();

        Info<< "matrix " << name << " shift fix: z [" << setprecision(10) << zMinOld << ", " << zMaxOld
            << "] -> [" << zMinNew << ", " << zMaxNew << "], mean Ts " << meanBefore
            << " -> " << meanAfterShift << " -> " << meanCur << " K (target " << meanOld << " K)" << endl;
    }
}


bool hasThermoDict(const fvMesh& mesh)
{
    IOobject dictIO
    (
        "thermophysicalProperties",
        mesh.time().constant(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE,
        false
    );
    return dictIO.typeHeaderOk<IOdictionary>(false);
}


bool hasTurbulenceDict(const fvMesh& mesh)
{
    IOobject dictIO
    (
        "turbulenceProperties",
        mesh.time().constant(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE,
        false
    );
    return dictIO.typeHeaderOk<IOdictionary>(false);
}


// write thermal remapping helpers on the old mesh before mapFieldsPar:
//   remeshSrcC      = old cell centres (for 2nd-order Taylor shift C_new - C_old)
//   remeshGradT     = bounded cellLimited Gauss linear 1 gradient of T on the old mesh
//   remeshWallGradT = old wall-normal T gradient snGrad(T) on wall patches
//   remeshWallDist  = old first-cell wall distance 1/deltaCoeffs on wall patches
//   remeshWallAlpha = old effective wall thermal diffusivity alpha_lam + alphat on wall patches
void writeThermalHelpers(const fvMesh& mesh, const IOobjectList& objects)
{
    if (!objects.found("T"))
    {
        return;
    }
    const word tName(mesh.time().timeName());

    // cell centres of the old mesh
    volVectorField srcC
    (
        IOobject(srcCName, tName, mesh, IOobject::NO_READ, IOobject::NO_WRITE, false),
        mesh,
        dimensionedVector(dimLength, Zero),
        calculatedFvPatchVectorField::typeName
    );
    srcC.primitiveFieldRef() = mesh.C().primitiveField();
    forAll(srcC.boundaryField(), patchi)
    {
        if (!srcC.boundaryField()[patchi].coupled())
        {
            srcC.boundaryFieldRef()[patchi] == mesh.Cf().boundaryField()[patchi];
        }
    }
    evaluateCoupled(srcC);
    srcC.write();

    // bounded gradient of T (independent of system/fvSchemes gradSchemes)
    volScalarField T
    (
        IOobject("T", tName, mesh, IOobject::MUST_READ, IOobject::NO_WRITE, false),
        mesh
    );
    IStringStream gradSpec("cellLimited Gauss linear 1");
    tmp<volVectorField> tgradT = fv::gradScheme<scalar>::New(mesh, gradSpec)().grad(T, "grad(T)");
    volVectorField gradT
    (
        IOobject(gradTName, tName, mesh, IOobject::NO_READ, IOobject::NO_WRITE, false),
        mesh,
        dimensionedVector(dimTemperature/dimLength, Zero),
        calculatedFvPatchVectorField::typeName
    );
    gradT.primitiveFieldRef() = tgradT().primitiveField();
    forAll(gradT.boundaryField(), patchi)
    {
        if (!gradT.boundaryField()[patchi].coupled())
        {
            gradT.boundaryFieldRef()[patchi] == tgradT().boundaryField()[patchi];
        }
    }
    evaluateCoupled(gradT);
    gradT.write();

    // wall-normal gradient, wall distance, and effective wall thermal diffusivity on wall patches
    volScalarField wallGradT
    (
        IOobject(wallGradTName, tName, mesh, IOobject::NO_READ, IOobject::NO_WRITE, false),
        mesh,
        dimensionedScalar(dimTemperature/dimLength, Zero),
        calculatedFvPatchScalarField::typeName
    );
    volScalarField wallDist
    (
        IOobject(wallDistName, tName, mesh, IOobject::NO_READ, IOobject::NO_WRITE, false),
        mesh,
        dimensionedScalar(dimLength, Zero),
        calculatedFvPatchScalarField::typeName
    );
    volScalarField wallAlpha
    (
        IOobject(wallAlphaName, tName, mesh, IOobject::NO_READ, IOobject::NO_WRITE, false),
        mesh,
        dimensionedScalar(dimMass/dimLength/dimTime, 1),
        calculatedFvPatchScalarField::typeName
    );

    const auto& deltaCoeffs = mesh.deltaCoeffs().boundaryField();
    forAll(mesh.boundaryMesh(), patchi)
    {
        if (!isA<wallPolyPatch>(mesh.boundaryMesh()[patchi]))
        {
            continue;
        }
        wallGradT.boundaryFieldRef()[patchi] == T.boundaryField()[patchi].snGrad();
        wallDist.boundaryFieldRef()[patchi] == 1.0/max(deltaCoeffs[patchi], scalar(VSMALL));
    }

    // effective wall diffusivity = thermo.alphaEff(alphat) (or thermo.alphahe() when laminar),
    // matching turb->alphaEff() and wallHeatFlux for both sensibleInternalEnergy (e) and sensibleEnthalpy (h)
    if (hasThermoDict(mesh) && objects.found("p"))
    {
        autoPtr<fluidThermo> pThermo(fluidThermo::New(mesh));
        autoPtr<volScalarField> alphatPtr;
        if (objects.found("alphat"))
        {
            alphatPtr.reset
            (
                new volScalarField
                (
                    IOobject("alphat", tName, mesh, IOobject::MUST_READ, IOobject::NO_WRITE, false),
                    mesh
                )
            );
        }
        forAll(mesh.boundaryMesh(), patchi)
        {
            if (!isA<wallPolyPatch>(mesh.boundaryMesh()[patchi]))
            {
                continue;
            }
            if (alphatPtr.valid())
            {
                wallAlpha.boundaryFieldRef()[patchi] ==
                    pThermo->alphaEff(alphatPtr().boundaryField()[patchi], patchi);
            }
            else
            {
                wallAlpha.boundaryFieldRef()[patchi] ==
                    pThermo->alphahe(patchi);
            }
        }
    }

    wallGradT.write();
    wallDist.write();
    wallAlpha.write();
    Info<< "wrote thermal remapping helpers (" << srcCName << ", " << gradTName << ", "
        << wallGradTName << ", " << wallDistName << ", " << wallAlphaName << ")" << endl;
}


// after combineFields on the new mesh:
//   1. 2nd-order Taylor reconstruction of T in covered cells using remeshSrcC & remeshGradT
//   2. wall-normal rescaling of near-wall k and omega for refined wall cells
//   3. EOS density consistency (rho = thermo.rho()) and turbulence wall-function refresh (nut, alphat)
//   4. wall-flux-consistent layer-1 T reconstruction on fixed-value / mixed walls when refined or partially covered
void reconstructThermalAndWallFields
(
    const fvMesh& mesh,
    const volScalarField& cover,
    const scalar minCover,
    const IOobjectList& objects
)
{
    if (!objects.found("T"))
    {
        return;
    }
    const word tName(mesh.time().timeName());

    // read combined T (0th-order volume-weighted + boundary-aware fill) and save 0th-order baseline + bounds
    scalarField T0th;
    scalar Tmin = VGREAT;
    scalar Tmax = -VGREAT;
    label nGradCorr = 0;
    {
        volScalarField T
        (
            IOobject("T", tName, mesh, IOobject::MUST_READ, IOobject::NO_WRITE, false),
            mesh
        );
        T0th = T.primitiveField();
        Tmin = gMin(T.primitiveField());
        Tmax = gMax(T.primitiveField());
        forAll(T.boundaryField(), patchi)
        {
            if (!T.boundaryField()[patchi].coupled() && T.boundaryField()[patchi].size())
            {
                Tmin = min(Tmin, min(T.boundaryField()[patchi]));
                Tmax = max(Tmax, max(T.boundaryField()[patchi]));
            }
        }
        reduce(Tmin, minOp<scalar>());
        reduce(Tmax, maxOp<scalar>());
        Tmin = max(Tmin, scalar(1.0));

        // Stage 1: bounded 2nd-order gradient reconstruction T(C_new) = T_avg + gradT & (C_new - C_old)
        if (objects.found(srcCName) && objects.found(gradTName))
        {
            const volVectorField srcCRaw
            (
                IOobject(srcCName, tName, mesh, IOobject::MUST_READ, IOobject::NO_WRITE, false),
                mesh
            );
            const volVectorField gradTRaw
            (
                IOobject(gradTName, tName, mesh, IOobject::MUST_READ, IOobject::NO_WRITE, false),
                mesh
            );
            const vectorField& C = mesh.C().primitiveField();
            scalarField& Tf = T.primitiveFieldRef();
            forAll(Tf, celli)
            {
                if (cover[celli] >= minCover)
                {
                    const vector cOld = srcCRaw[celli]/cover[celli];
                    const vector gOld = gradTRaw[celli]/cover[celli];
                    const scalar tNew = min(max(Tf[celli] + (gOld & (C[celli] - cOld)), Tmin), Tmax);
                    Tf[celli] = tNew;
                    ++nGradCorr;
                }
            }
            evaluateCoupled(T);
            T.write();
        }
    }
    nGradCorr = returnReduce(nGradCorr, sumOp<label>());

    // read wall helpers if present
    autoPtr<volScalarField> wallGradTPtr;
    autoPtr<volScalarField> wallDistPtr;
    autoPtr<volScalarField> wallAlphaPtr;
    if (objects.found(wallGradTName) && objects.found(wallDistName))
    {
        wallGradTPtr.reset
        (
            new volScalarField
            (
                IOobject(wallGradTName, tName, mesh, IOobject::MUST_READ, IOobject::NO_WRITE, false),
                mesh
            )
        );
        wallDistPtr.reset
        (
            new volScalarField
            (
                IOobject(wallDistName, tName, mesh, IOobject::MUST_READ, IOobject::NO_WRITE, false),
                mesh
            )
        );
    }
    if (objects.found(wallAlphaName))
    {
        wallAlphaPtr.reset
        (
            new volScalarField
            (
                IOobject(wallAlphaName, tName, mesh, IOobject::MUST_READ, IOobject::NO_WRITE, false),
                mesh
            )
        );
    }

    // Stage 2: scale near-wall k (low-Re fixedValue k ~ y^2) on refined wall cells before turbulence refresh
    if (wallDistPtr.valid() && objects.found("k"))
    {
        volScalarField kFld
        (
            IOobject("k", tName, mesh, IOobject::MUST_READ, IOobject::NO_WRITE, false),
            mesh
        );
        const auto& deltaCoeffs = mesh.deltaCoeffs().boundaryField();
        scalarField minRatio(mesh.nCells(), 1.0);
        scalarField kWall(mesh.nCells(), 0.0);
        boolList scaleK(mesh.nCells(), false);
        forAll(mesh.boundaryMesh(), patchi)
        {
            if (!isA<wallPolyPatch>(mesh.boundaryMesh()[patchi]))
            {
                continue;
            }
            const fvPatchScalarField& kp = kFld.boundaryField()[patchi];
            if (!kp.fixesValue())
            {
                continue;
            }
            const scalarField& yOldP = wallDistPtr().boundaryField()[patchi];
            const labelUList& fc = kp.patch().faceCells();
            forAll(kp, i)
            {
                const scalar yNew = 1.0/max(deltaCoeffs[patchi][i], scalar(VSMALL));
                const scalar yOld = yOldP[i];
                if (yOld > SMALL && yNew < 0.999*yOld)
                {
                    const label celli = fc[i];
                    const scalar r = yNew/yOld;
                    if (!scaleK[celli] || r < minRatio[celli])
                    {
                        minRatio[celli] = r;
                        kWall[celli] = kp[i];
                        scaleK[celli] = true;
                    }
                }
            }
        }
        bool anyK = false;
        forAll(kFld, celli)
        {
            if (scaleK[celli])
            {
                kFld[celli] = max(kWall[celli] + (kFld[celli] - kWall[celli])*sqr(minRatio[celli]), scalar(SMALL));
                anyK = true;
            }
        }
        if (returnReduce(anyK, orOp<bool>()))
        {
            evaluateCoupled(kFld);
            kFld.write();
        }
    }

    // Stage 3 & 4: build thermo (+ turbulence when present) to:
    //   - sync omega in omegaWallFunction cells to y_new
    //   - refresh nut & alphat wall functions on the new mesh
    //   - apply wall-flux-consistent layer-1 T reconstruction using alphaEff_old / alphaEff_new
    //   - write EOS-consistent rho = thermo.rho()
    if (!hasThermoDict(mesh) || !objects.found("p"))
    {
        return;
    }

    autoPtr<fluidThermo> pThermo(fluidThermo::New(mesh));
    fluidThermo& thermo = pThermo();
    volScalarField rho
    (
        IOobject("rho", tName, mesh, IOobject::NO_READ, IOobject::NO_WRITE, false),
        thermo.rho()
    );

    // update omega in omegaWallFunction cells to match the new mesh's y_1 before turbulence->validate()
    if (wallDistPtr.valid() && objects.found("omega") && objects.found("k"))
    {
        volScalarField omegaFld
        (
            IOobject("omega", tName, mesh, IOobject::MUST_READ, IOobject::NO_WRITE, false),
            mesh
        );
        const volScalarField kFld
        (
            IOobject("k", tName, mesh, IOobject::MUST_READ, IOobject::NO_WRITE, false),
            mesh
        );
        const auto& deltaCoeffs = mesh.deltaCoeffs().boundaryField();
        const auto& muBf = thermo.mu()().boundaryField();
        const auto& rhoBf = rho.boundaryField();
        scalarField sumOmega(mesh.nCells(), 0);
        scalarField sumCnt(mesh.nCells(), 0);
        const scalar beta1 = 0.075;
        const scalar Cmu25 = Foam::pow025(scalar(0.09));
        const scalar kappa = 0.41;

        forAll(mesh.boundaryMesh(), patchi)
        {
            if (!isA<wallPolyPatch>(mesh.boundaryMesh()[patchi]))
            {
                continue;
            }
            const fvPatchScalarField& omP = omegaFld.boundaryField()[patchi];
            if (omP.type() != "omegaWallFunction")
            {
                continue;
            }
            const labelUList& fc = omP.patch().faceCells();
            forAll(omP, i)
            {
                const label celli = fc[i];
                const scalar yNew = 1.0/max(deltaCoeffs[patchi][i], scalar(VSMALL));
                const scalar nuw = muBf[patchi][i]/max(rhoBf[patchi][i], scalar(VSMALL));
                const scalar omVis = 6.0*nuw/(beta1*sqr(yNew));
                const scalar omLog = Foam::sqrt(max(kFld[celli], scalar(SMALL)))/(Cmu25*kappa*yNew);
                sumOmega[celli] += Foam::sqrt(sqr(omVis) + sqr(omLog));
                sumCnt[celli] += 1.0;
            }
        }
        bool anyOm = false;
        forAll(omegaFld, celli)
        {
            if (sumCnt[celli] > 0)
            {
                omegaFld[celli] = sumOmega[celli]/sumCnt[celli];
                anyOm = true;
            }
        }
        if (returnReduce(anyOm, orOp<bool>()))
        {
            evaluateCoupled(omegaFld);
            omegaFld.write();
        }
    }

    // refresh nut and alphat via turbulenceModel::validate() when turbulent
    autoPtr<volVectorField> UPtr;
    autoPtr<surfaceScalarField> phiPtr;
    autoPtr<compressible::turbulenceModel> turbPtr;
    if (hasTurbulenceDict(mesh) && objects.found("U") && objects.found("alphat"))
    {
        UPtr.reset
        (
            new volVectorField
            (
                IOobject("U", tName, mesh, IOobject::MUST_READ, IOobject::NO_WRITE),
                mesh
            )
        );
        phiPtr.reset
        (
            new surfaceScalarField
            (
                IOobject("phiRemeshTmp", tName, mesh, IOobject::NO_READ, IOobject::NO_WRITE, false),
                fvc::interpolate(rho*UPtr()) & mesh.Sf()
            )
        );
        turbPtr = compressible::turbulenceModel::New(rho, UPtr(), phiPtr(), thermo);
        if (mesh.foundObject<volScalarField>("nut"))
        {
            mesh.lookupObjectRef<volScalarField>("nut").correctBoundaryConditions();
        }
        if (mesh.foundObject<volScalarField>("alphat"))
        {
            mesh.lookupObjectRef<volScalarField>("alphat").correctBoundaryConditions();
        }
    }

    tmp<volScalarField> tAlphaEffNew
    (
        turbPtr.valid() ? turbPtr->alphaEff() : tmp<volScalarField>(thermo.alphahe())
    );
    const volScalarField& alphaEffNew = tAlphaEffNew();

    // Stage 4: wall-flux-consistent thermal sub-cell reconstruction on fixed-value / mixed walls.
    // Reconstructs ALL new cells whose wall-normal distance y_w lies strictly inside the old first cell
    // (0 < y_w < y_1^old), plus partially covered layer-1 cells (cover < 0.95), walking outward from wall
    // faces layer by layer (across processor patches too) so there is no cliff between layer 1 and layer 2.
    label nWallCorr = 0;
    if (wallGradTPtr.valid() && wallDistPtr.valid())
    {
        volScalarField& T = thermo.T();
        const vectorField& C = mesh.C().primitiveField();
        const auto& deltaCoeffs = mesh.deltaCoeffs().boundaryField();
        const auto& magSf = mesh.magSf().boundaryField();
        const auto& Sf = mesh.Sf().boundaryField();
        const auto& Cf = mesh.Cf().boundaryField();

        scalarField tag(mesh.nCells(), 0);
        scalarField cellTw(mesh.nCells(), 0);
        scalarField cellSlope(mesh.nCells(), 0);
        scalarField cellYOld(mesh.nCells(), 0);
        vectorField cellWallPt(mesh.nCells(), Zero);
        vectorField cellInNorm(mesh.nCells(), Zero);

        scalarField sumT(mesh.nCells(), 0);
        scalarField sumW(mesh.nCells(), 0);
        scalarField sumTw(mesh.nCells(), 0);
        scalarField sumSlope(mesh.nCells(), 0);
        scalarField sumYOld(mesh.nCells(), 0);
        vectorField sumWallPt(mesh.nCells(), Zero);
        vectorField sumInNorm(mesh.nCells(), Zero);

        // Layer 0: wall-adjacent cells
        forAll(mesh.boundaryMesh(), patchi)
        {
            if (!isA<wallPolyPatch>(mesh.boundaryMesh()[patchi]))
            {
                continue;
            }
            const fvPatchScalarField& Tp = T.boundaryField()[patchi];
            if (!Tp.fixesValue())
            {
                continue;
            }
            const scalarField& gOldP = wallGradTPtr().boundaryField()[patchi];
            const scalarField& yOldP = wallDistPtr().boundaryField()[patchi];
            const scalarField& aNewP = alphaEffNew.boundaryField()[patchi];
            const scalarField* aOldP = wallAlphaPtr.valid() ? &wallAlphaPtr().boundaryField()[patchi] : nullptr;
            const labelUList& fc = Tp.patch().faceCells();

            forAll(Tp, i)
            {
                const label celli = fc[i];
                const scalar yNew = 1.0/max(deltaCoeffs[patchi][i], scalar(VSMALL));
                const scalar yOld = yOldP[i];
                if (yOld > SMALL && (yNew < 0.999*yOld || cover[celli] < 0.95))
                {
                    scalar alphaRatio = 1.0;
                    if (aOldP && aNewP[i] > VSMALL && (*aOldP)[i] > VSMALL)
                    {
                        alphaRatio = (*aOldP)[i]/aNewP[i];
                    }
                    const scalar Tw = Tp[i];
                    const scalar slope = gOldP[i]*alphaRatio;
                    const scalar tLo = min(Tw, T0th[celli]);
                    const scalar tHi = max(Tw, T0th[celli]);
                    const scalar tFlux = min(max(Tw - slope*yNew, tLo), tHi);
                    const scalar w = magSf[patchi][i]*deltaCoeffs[patchi][i];
                    const vector inNorm = -Sf[patchi][i]/max(magSf[patchi][i], scalar(VSMALL));
                    sumT[celli] += w*tFlux;
                    sumW[celli] += w;
                    sumTw[celli] += w*Tw;
                    sumSlope[celli] += w*slope;
                    sumYOld[celli] += w*yOld;
                    sumWallPt[celli] += w*Cf[patchi][i];
                    sumInNorm[celli] += w*inNorm;
                }
            }
        }
        forAll(T, celli)
        {
            if (sumW[celli] > 0)
            {
                const scalar invW = 1.0/sumW[celli];
                T[celli] = sumT[celli]*invW;
                cellTw[celli] = sumTw[celli]*invW;
                cellSlope[celli] = sumSlope[celli]*invW;
                cellYOld[celli] = sumYOld[celli]*invW;
                cellWallPt[celli] = sumWallPt[celli]*invW;
                const vector nAvg = sumInNorm[celli]*invW;
                cellInNorm[celli] = nAvg/max(mag(nAvg), scalar(VSMALL));
                tag[celli] = 1;
                ++nWallCorr;
            }
        }

        // Layers 1..7: sub-cells strictly inside 0 < y_w < y_1^old
        const labelUList& own = mesh.owner();
        const labelUList& nei = mesh.neighbour();
        const label nInternal = mesh.nInternalFaces();
        for (label layer = 1; layer < 8; ++layer)
        {
            scalarField nextT(mesh.nCells(), 0);
            scalarField nextW(mesh.nCells(), 0);
            scalarField nextTw(mesh.nCells(), 0);
            scalarField nextSlope(mesh.nCells(), 0);
            scalarField nextYOld(mesh.nCells(), 0);
            vectorField nextWallPt(mesh.nCells(), Zero);
            vectorField nextInNorm(mesh.nCells(), Zero);

            auto tryPropagate = [&](const label dst, const scalar tw, const scalar slope,
                                    const scalar yOld, const vector& wPt, const vector& inN)
            {
                const scalar yw = (C[dst] - wPt) & inN;
                if (yw > SMALL && yw < 0.999*yOld)
                {
                    const scalar tLo = min(tw, T0th[dst]);
                    const scalar tHi = max(tw, T0th[dst]);
                    const scalar tSub = min(max(tw - slope*yw, tLo), tHi);
                    nextT[dst] += tSub;
                    nextTw[dst] += tw;
                    nextSlope[dst] += slope;
                    nextYOld[dst] += yOld;
                    nextWallPt[dst] += wPt;
                    nextInNorm[dst] += inN;
                    nextW[dst] += 1.0;
                }
            };

            for (label facei = 0; facei < nInternal; ++facei)
            {
                const label o = own[facei];
                const label n = nei[facei];
                if (tag[o] > 0.5 && tag[n] < 0.5)
                {
                    tryPropagate(n, cellTw[o], cellSlope[o], cellYOld[o], cellWallPt[o], cellInNorm[o]);
                }
                else if (tag[n] > 0.5 && tag[o] < 0.5)
                {
                    tryPropagate(o, cellTw[n], cellSlope[n], cellYOld[n], cellWallPt[n], cellInNorm[n]);
                }
            }

            // across processor/coupled patches
            scalarField nbrTag(mesh.nBoundaryFaces());
            scalarField nbrTw(mesh.nBoundaryFaces());
            scalarField nbrSlope(mesh.nBoundaryFaces());
            scalarField nbrYOld(mesh.nBoundaryFaces());
            vectorField nbrWallPt(mesh.nBoundaryFaces());
            vectorField nbrInNorm(mesh.nBoundaryFaces());
            syncTools::swapBoundaryCellList(mesh, tag, nbrTag);
            syncTools::swapBoundaryCellList(mesh, cellTw, nbrTw);
            syncTools::swapBoundaryCellList(mesh, cellSlope, nbrSlope);
            syncTools::swapBoundaryCellList(mesh, cellYOld, nbrYOld);
            syncTools::swapBoundaryCellList(mesh, cellWallPt, nbrWallPt);
            syncTools::swapBoundaryCellList(mesh, cellInNorm, nbrInNorm);
            for (const polyPatch& pp : mesh.boundaryMesh())
            {
                if (!pp.coupled())
                {
                    continue;
                }
                forAll(pp, i)
                {
                    const label bFacei = pp.start() + i - nInternal;
                    const label o = own[pp.start() + i];
                    if (nbrTag[bFacei] > 0.5 && tag[o] < 0.5)
                    {
                        tryPropagate(o, nbrTw[bFacei], nbrSlope[bFacei], nbrYOld[bFacei],
                                     nbrWallPt[bFacei], nbrInNorm[bFacei]);
                    }
                }
            }

            label nLayer = 0;
            forAll(T, celli)
            {
                if (nextW[celli] > 0)
                {
                    const scalar invW = 1.0/nextW[celli];
                    T[celli] = nextT[celli]*invW;
                    cellTw[celli] = nextTw[celli]*invW;
                    cellSlope[celli] = nextSlope[celli]*invW;
                    cellYOld[celli] = nextYOld[celli]*invW;
                    cellWallPt[celli] = nextWallPt[celli]*invW;
                    const vector nAvg = nextInNorm[celli]*invW;
                    cellInNorm[celli] = nAvg/max(mag(nAvg), scalar(VSMALL));
                    tag[celli] = 1;
                    ++nLayer;
                }
            }
            nWallCorr += nLayer;
            if (returnReduce(nLayer, sumOp<label>()) == 0)
            {
                break;
            }
        }

        nWallCorr = returnReduce(nWallCorr, sumOp<label>());
        if (nWallCorr > 0)
        {
            evaluateCoupled(T);
            T.write();
        }
    }

    // update he from the reconstructed T BEFORE thermo.correct(): heThermo::correct() recalculates T from he
    // if he is not updated first, which would leave rho at the pre-Stage-4 temperature (creating a huge
    // (thermo.rho() - rho_disk)/dt expansion pulse right at the hot wall on step 1)
    thermo.he() == thermo.he(thermo.p(), thermo.T());
    thermo.correct();
    rho = thermo.rho();
    rho.write();

    // linearly scale near-wall U toward fixed-value wall velocity U_w inside 0 < y_w < y_1^old
    // (eliminates 4x shear/turbulence-production and wall-normal flux divergence spikes on step 1)
    if (wallDistPtr.valid() && objects.found("U"))
    {
        volVectorField& U = UPtr.valid() ? UPtr() : *(new volVectorField
        (
            IOobject("U", tName, mesh, IOobject::MUST_READ, IOobject::NO_WRITE, false),
            mesh
        ));
        autoPtr<volVectorField> localU(UPtr.valid() ? nullptr : &U);
        const vectorField U0th(U.primitiveField());
        const vectorField& C = mesh.C().primitiveField();
        const auto& deltaCoeffs = mesh.deltaCoeffs().boundaryField();
        const auto& magSf = mesh.magSf().boundaryField();
        const auto& Sf = mesh.Sf().boundaryField();
        const auto& Cf = mesh.Cf().boundaryField();

        scalarField uTag(mesh.nCells(), 0);
        vectorField cellUw(mesh.nCells(), Zero);
        scalarField cellYOldU(mesh.nCells(), 0);
        vectorField cellWPtU(mesh.nCells(), Zero);
        vectorField cellInNU(mesh.nCells(), Zero);

        vectorField sumU(mesh.nCells(), Zero);
        scalarField sumWU(mesh.nCells(), 0);
        vectorField sumUw(mesh.nCells(), Zero);
        scalarField sumYOldU(mesh.nCells(), 0);
        vectorField sumWPtU(mesh.nCells(), Zero);
        vectorField sumInNU(mesh.nCells(), Zero);

        forAll(mesh.boundaryMesh(), patchi)
        {
            if (!isA<wallPolyPatch>(mesh.boundaryMesh()[patchi]))
            {
                continue;
            }
            const fvPatchVectorField& Up = U.boundaryField()[patchi];
            if (!Up.fixesValue())
            {
                continue;
            }
            const scalarField& yOldP = wallDistPtr().boundaryField()[patchi];
            const labelUList& fc = Up.patch().faceCells();
            forAll(Up, i)
            {
                const label celli = fc[i];
                const scalar yNew = 1.0/max(deltaCoeffs[patchi][i], scalar(VSMALL));
                const scalar yOld = yOldP[i];
                if (yOld > SMALL && yNew < 0.999*yOld)
                {
                    const scalar frac = yNew/yOld;
                    const vector uNew = Up[i] + frac*(U0th[celli] - Up[i]);
                    const scalar w = magSf[patchi][i]*deltaCoeffs[patchi][i];
                    const vector inNorm = -Sf[patchi][i]/max(magSf[patchi][i], scalar(VSMALL));
                    sumU[celli] += w*uNew;
                    sumWU[celli] += w;
                    sumUw[celli] += w*Up[i];
                    sumYOldU[celli] += w*yOld;
                    sumWPtU[celli] += w*Cf[patchi][i];
                    sumInNU[celli] += w*inNorm;
                }
            }
        }
        bool anyU = false;
        forAll(U, celli)
        {
            if (sumWU[celli] > 0)
            {
                const scalar invW = 1.0/sumWU[celli];
                U[celli] = sumU[celli]*invW;
                cellUw[celli] = sumUw[celli]*invW;
                cellYOldU[celli] = sumYOldU[celli]*invW;
                cellWPtU[celli] = sumWPtU[celli]*invW;
                const vector nAvg = sumInNU[celli]*invW;
                cellInNU[celli] = nAvg/max(mag(nAvg), scalar(VSMALL));
                uTag[celli] = 1;
                anyU = true;
            }
        }
        const labelUList& own = mesh.owner();
        const labelUList& nei = mesh.neighbour();
        const label nInternal = mesh.nInternalFaces();
        for (label layer = 1; layer < 8; ++layer)
        {
            vectorField nextU(mesh.nCells(), Zero);
            scalarField nextW(mesh.nCells(), 0);
            vectorField nextUw(mesh.nCells(), Zero);
            scalarField nextYOld(mesh.nCells(), 0);
            vectorField nextWPt(mesh.nCells(), Zero);
            vectorField nextInN(mesh.nCells(), Zero);

            auto propU = [&](const label dst, const vector& uw, const scalar yOld,
                             const vector& wPt, const vector& inN)
            {
                const scalar yw = (C[dst] - wPt) & inN;
                if (yw > SMALL && yw < 0.999*yOld)
                {
                    const scalar frac = yw/yOld;
                    nextU[dst] += uw + frac*(U0th[dst] - uw);
                    nextUw[dst] += uw;
                    nextYOld[dst] += yOld;
                    nextWPt[dst] += wPt;
                    nextInN[dst] += inN;
                    nextW[dst] += 1.0;
                }
            };
            for (label facei = 0; facei < nInternal; ++facei)
            {
                const label o = own[facei];
                const label n = nei[facei];
                if (uTag[o] > 0.5 && uTag[n] < 0.5)
                {
                    propU(n, cellUw[o], cellYOldU[o], cellWPtU[o], cellInNU[o]);
                }
                else if (uTag[n] > 0.5 && uTag[o] < 0.5)
                {
                    propU(o, cellUw[n], cellYOldU[n], cellWPtU[n], cellInNU[n]);
                }
            }
            scalarField nbrTag(mesh.nBoundaryFaces());
            vectorField nbrUw(mesh.nBoundaryFaces());
            scalarField nbrYOld(mesh.nBoundaryFaces());
            vectorField nbrWPt(mesh.nBoundaryFaces());
            vectorField nbrInN(mesh.nBoundaryFaces());
            syncTools::swapBoundaryCellList(mesh, uTag, nbrTag);
            syncTools::swapBoundaryCellList(mesh, cellUw, nbrUw);
            syncTools::swapBoundaryCellList(mesh, cellYOldU, nbrYOld);
            syncTools::swapBoundaryCellList(mesh, cellWPtU, nbrWPt);
            syncTools::swapBoundaryCellList(mesh, cellInNU, nbrInN);
            for (const polyPatch& pp : mesh.boundaryMesh())
            {
                if (!pp.coupled())
                {
                    continue;
                }
                forAll(pp, i)
                {
                    const label bFacei = pp.start() + i - nInternal;
                    const label o = own[pp.start() + i];
                    if (nbrTag[bFacei] > 0.5 && uTag[o] < 0.5)
                    {
                        propU(o, nbrUw[bFacei], nbrYOld[bFacei], nbrWPt[bFacei], nbrInN[bFacei]);
                    }
                }
            }
            label nLayer = 0;
            forAll(U, celli)
            {
                if (nextW[celli] > 0)
                {
                    const scalar invW = 1.0/nextW[celli];
                    U[celli] = nextU[celli]*invW;
                    cellUw[celli] = nextUw[celli]*invW;
                    cellYOldU[celli] = nextYOld[celli]*invW;
                    cellWPtU[celli] = nextWPt[celli]*invW;
                    const vector nAvg = nextInN[celli]*invW;
                    cellInNU[celli] = nAvg/max(mag(nAvg), scalar(VSMALL));
                    uTag[celli] = 1;
                    ++nLayer;
                }
            }
            if (nLayer > 0)
            {
                anyU = true;
            }
            if (returnReduce(nLayer, sumOp<label>()) == 0)
            {
                break;
            }
        }
        if (returnReduce(anyU, orOp<bool>()))
        {
            evaluateCoupled(U);
            U.write();
        }
    }

    if (turbPtr.valid())
    {
        if (mesh.foundObject<volScalarField>("nut"))
        {
            volScalarField& nutFld = mesh.lookupObjectRef<volScalarField>("nut");
            nutFld.correctBoundaryConditions();
            nutFld.write();
        }
        if (mesh.foundObject<volScalarField>("alphat"))
        {
            volScalarField& alphatFld = mesh.lookupObjectRef<volScalarField>("alphat");
            alphatFld.correctBoundaryConditions();
            alphatFld.write();
        }
    }

    Info<< "thermal reconstruction: 2nd-order gradient applied to " << nGradCorr
        << " cells, wall-flux layer-1 adjusted on " << nWallCorr << " cells, rho synced to thermo EOS" << endl;
}


void removeIfExists(const fvMesh& mesh, const word& fieldName)
{
    const IOobject io(fieldName, mesh.time().timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE, false);
    const fileName path(io.objectPath());
    if (isFile(path))
    {
        rm(path);
    }
    const fileName gzPath(path + ".gz");
    if (isFile(gzPath))
    {
        rm(gzPath);
    }
}


void cleanupRemeshHelpers(const fvMesh& mesh, const fileName& coverPath)
{
    if (coverPath.empty())
    {
        return;
    }
    for (const word& helper : {srcCName, gradTName, wallGradTName, wallDistName, wallAlphaName})
    {
        removeIfExists(mesh, helper);
    }
    const IOobjectList objects(mesh, mesh.time().timeName());
    for (const word& name : objects.sortedNames(volScalarField::typeName))
    {
        if ((name.size() > matSrcZPrefix.size() && name.substr(0, matSrcZPrefix.size()) == matSrcZPrefix)
            || (name.size() > matGradZPrefix.size() && name.substr(0, matGradZPrefix.size()) == matGradZPrefix))
        {
            removeIfExists(mesh, name);
        }
    }
    const IOobject metaIO(matMetaName, mesh.time().timeName(), "uniform", mesh.time(), IOobject::NO_READ, IOobject::NO_WRITE, false);
    const fileName metaPath(metaIO.objectPath());
    if (isFile(metaPath))
    {
        rm(metaPath);
    }
    const fileName metaGzPath(metaPath + ".gz");
    if (isFile(metaGzPath))
    {
        rm(metaGzPath);
    }
    rm(coverPath);
}


int main(int argc, char *argv[])
{
    argList::addNote("remeshing: gas mass, coverage field, combined map, mass fix");
    argList::addOption("mass", "kg", "gas mass to restore: p and rho are scaled by mass/gasMass");
    argList::addBoolOption("writeCover", "write remeshCover = 1 and thermal helpers (old mesh, before mapping)");
    argList::addBoolOption("combine", "fill uncovered cells, reconstruct near-wall thermal profile, sync EOS rho");
    argList::addOption("minCover", "frac", "below this covered fraction a cell is filled from its neighbours (0.05)");
    argList::addOption("warmStart", "zone", "gas T along z from the cellZone's ends (-warmStartT), p for the same mass");
    argList::addOption("warmStartT", "(Tlow Thigh)", "warm start T at the -z and +z ends of the zone");
    timeSelector::addOptions(false, false);

    #include "setRootCase.H"
    #include "createTime.H"

    const instantList times = timeSelector::select0(runTime, args);
    if (times.size() != 1)
    {
        FatalErrorInFunction
            << "select one time (-time <t> or -latestTime)" << exit(FatalError);
    }
    runTime.setTime(times[0], 0);

    // mesh of that time (a remeshed time directory holds its own polyMesh)
    fvMesh mesh
    (
        IOobject
        (
            polyMesh::defaultRegion,
            runTime.timeName(),
            runTime,
            IOobject::MUST_READ
        )
    );

    // remeshCover is removed only when every step of -combine (and -mass) is done: remeshRun.py takes a remeshed
    // time that still has it as an unfinished map and runs -combine again (a job that died in between started
    // the solver on unfilled cells without the mass fix)
    fileName coverPath;

    if (args.found("writeCover"))
    {
        volScalarField cover
        (
            IOobject(coverName, runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE, false),
            mesh,
            dimensionedScalar(dimless, 1),
            calculatedFvPatchScalarField::typeName
        );
        cover.write();
        Info<< "wrote " << coverName << endl;

        const IOobjectList objects(mesh, runTime.timeName());
        writeThermalHelpers(mesh, objects);
        writeMatrixHelpers(mesh, objects);
    }

    if (args.found("combine"))
    {
        const scalar minCover = args.getOrDefault<scalar>("minCover", 0.05);
        const IOobjectList objects(mesh, runTime.timeName());
        label nFields = 0;
        label nUncovered = 0;
        label nUnfilled = 0;
        {
            const volScalarField cover
            (
                IOobject(coverName, runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::NO_WRITE, false),
                mesh
            );
            nFields += combineFields<scalar>(mesh, objects, cover, minCover, nUncovered, nUnfilled);
            nFields += combineFields<vector>(mesh, objects, cover, minCover, nUncovered, nUnfilled);
            Info<< "coverage of the new cells by the old mesh: min " << gMin(cover.primitiveField())
                << ", max " << gMax(cover.primitiveField()) << endl;
            if (nUnfilled)
            {
                FatalErrorInFunction
                    << nUnfilled << " cells without overlap have no filled neighbour within 20 layers" << exit(FatalError);
            }
            reconstructThermalAndWallFields(mesh, cover, minCover, objects);
            reconstructMatrixFields(mesh, cover, minCover, objects);
            coverPath = cover.objectPath();
        }
        for (const word& name : matrixFields(mesh, IOobjectList(mesh, runTime.timeName())))
        {
            const volScalarField Ts
            (
                IOobject(name, runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::NO_WRITE, false),
                mesh
            );
            matrixReport(mesh, Ts, "after the map");
        }
        Info<< "combined " << nFields << " fields, " << nUncovered << " cells without overlap filled from their "
            << "neighbours (covered below " << minCover << ")" << endl;
    }

    if (args.found("warmStart"))
    {
        const word zoneName(args.get<word>("warmStart"));
        const Pair<scalar> Tends(args.get<Pair<scalar>>("warmStartT"));
        const label zoneID = mesh.cellZones().findZoneID(zoneName);
        if (zoneID == -1)
        {
            FatalErrorInFunction
                << "no cellZone " << zoneName << ", zones: " << mesh.cellZones().names() << exit(FatalError);
        }
        // zone extent along z (cell centres), as the matrix start profile of the porous heat source
        const volVectorField& C = mesh.C();
        scalar zLow = GREAT;
        scalar zHigh = -GREAT;
        for (const label celli : mesh.cellZones()[zoneID])
        {
            zLow = min(zLow, C[celli].z());
            zHigh = max(zHigh, C[celli].z());
        }
        reduce(zLow, minOp<scalar>());
        reduce(zHigh, maxOp<scalar>());

        volScalarField T(IOobject("T", runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::NO_WRITE, false), mesh);
        volScalarField p(IOobject("p", runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::NO_WRITE, false), mesh);
        const scalarField& V = mesh.V();
        const scalarField T0(T.primitiveField());
        const scalarField p0(p.primitiveField());
        const scalar mass0 = gSum(p0*V/T0);
        const scalar vol = gSum(V);

        // T along z, constant beyond the zone ends
        forAll(T, celli)
        {
            const scalar s = min(max((C[celli].z() - zLow)/max(zHigh - zLow, SMALL), 0.0), 1.0);
            T[celli] = Tends.first() + s*(Tends.second() - Tends.first());
        }
        // uniform p with the same mass
        const scalar pNew = mass0/gSum(V/T.primitiveField());
        p.primitiveFieldRef() = pNew;

        // calculated patches from the cells, the others evaluate (fixed wall T stays)
        for (volScalarField* fld : {&T, &p})
        {
            fld->correctBoundaryConditions();
            forAll(fld->boundaryField(), patchi)
            {
                if (isA<calculatedFvPatchScalarField>(fld->boundaryField()[patchi]))
                {
                    fld->boundaryFieldRef()[patchi] == fld->boundaryField()[patchi].patchInternalField();
                }
            }
        }
        T.write();
        p.write();

        // a rho of that time (if any) follows p/T
        IOobject rhoIO("rho", runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::NO_WRITE, false);
        if (rhoIO.typeHeaderOk<volScalarField>(true))
        {
            volScalarField rho(rhoIO, mesh);
            rho.primitiveFieldRef() *= (pNew/p0)*(T0/T.primitiveField());
            rho.correctBoundaryConditions();
            rho.write();
        }
        Info<< "warm start: gas T " << Tends.first() << " K below z " << zLow << " to " << Tends.second()
            << " K above z " << zHigh << " (" << zoneName << "), mean T " << gSum(T0*V)/vol << " -> "
            << gSum(T.primitiveField()*V)/vol << " K" << nl
            << "warm start: p " << gSum(p0*V)/vol << " -> " << pNew << " Pa, same gas mass (sum p V/T "
            << setprecision(10) << mass0 << " -> " << pNew*gSum(V/T.primitiveField()) << ")" << endl;
    }

    // gas mass (compressible only)
    IOobject rhoIO("rho", runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::NO_WRITE, false);
    if (!rhoIO.typeHeaderOk<volScalarField>(true))
    {
        if (args.found("mass"))
        {
            FatalErrorInFunction << "no rho in " << runTime.timeName() << exit(FatalError);
        }
        cleanupRemeshHelpers(mesh, coverPath);
        Info<< "End" << endl;
        return 0;
    }
    volScalarField rho(rhoIO, mesh);
    const scalar mass0 = gSum(rho.primitiveField()*mesh.V().field());
    Info<< "gasMass " << setprecision(15) << mass0 << endl;

    if (args.found("mass"))
    {
        const scalar mass = args.get<scalar>("mass");
        const dimensionedScalar factor(dimless, mass/mass0);
        volScalarField p
        (
            IOobject("p", runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::NO_WRITE, false),
            mesh
        );
        rho *= factor;
        p *= factor;
        rho.write();
        p.write();
        Info<< "scaled p and rho by " << setprecision(15) << factor.value()
            << " (gas mass " << mass0 << " -> " << mass << ")" << endl;
    }

    // the map is finished: remove thermal and matrix helpers first, and remeshCover very last
    cleanupRemeshHelpers(mesh, coverPath);
    Info<< "End" << endl;
    return 0;
}
