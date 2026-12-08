/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2016-2021 hyStrath
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of hyStrath, a derivative work of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Description

Measures DSMC macroscopic fields for a single species or a gas mixture and
writes the results to a volume field that can be viewed in Paraview.

Translational, rotatational and vibrational temperature fields will also be
written automatically.

Boundary fields are measured in conjunction with the boundaryMeasurements class
and are also written.

\*---------------------------------------------------------------------------*/

#include "cloudCellFaces.H"
#include "dsmcVolFields.H"
#include "functionObjectList.H"
#include "dsmcProcessorCloudWriter.H"
#include "dsmcMemProfile.H"
#include <memory>
#include <cstdio>
#include <omp.h>
#include "dsmcMasterInfo.H"
#include "addToRunTimeSelectionTable.H"
#include "OFstream.H"
#include "IFstream.H"
#include "OSspecific.H"
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <climits>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <mpi.h>
#include <string>
#include <vector>

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{

defineTypeNameAndDebug(dsmcVolFields, 0);

addToRunTimeSelectionTable(dsmcField, dsmcVolFields, dictionary);


namespace
{
    bool functionsNeedResidentFields(const Time& runTime)
    {
        const dictionary& dict = runTime.controlDict();
        return
            (dict.found("functions") && dict.isDict("functions")
          && !dict.subDict("functions").empty())
         || !runTime.functionObjects().empty();
    }


    // H9: record layout + padding-free checksum shared by both probe
    // orders.  The previous inline version hashed (n*sizeof - 4) bytes,
    // which underflowed to SIZE_MAX-3 on an empty per-thread buffer and
    // also folded struct padding into the checksum.
    struct ExtractRecB
    {
        label typeId;
        label cell;
        scalar U[3];
        scalar ERot;
        label nVib;
        labelList vib;
    };

    inline std::uint64_t dsmcExtractChecksum
    (
        const DynamicList<ExtractRecB>& buf
    )
    {
        std::uint64_t h = 1469598103934665603ULL;
        auto mix = [&h](const void* ptr, std::size_t n)
        {
            const unsigned char* b =
                static_cast<const unsigned char*>(ptr);
            for (std::size_t i = 0; i < n; ++i)
            {
                h ^= static_cast<std::uint64_t>(b[i]);
                h *= 1099511628211ULL;
            }
        };
        forAll(buf, i)
        {
            const ExtractRecB& r = buf[i];
            mix(&r.typeId, sizeof(r.typeId));
            mix(&r.cell, sizeof(r.cell));
            mix(r.U, sizeof(r.U));
            mix(&r.ERot, sizeof(r.ERot));
            mix(&r.nVib, sizeof(r.nVib));
            if (r.nVib) mix(r.vib.cdata(), r.nVib*sizeof(label));
        }
        return h;
    }

    template<class Type>
    void sumReduceList(Foam::List<Type>& values)
    {
        Foam::Pstream::listCombineGather(values, Foam::plusEqOp<Type>());
        Foam::Pstream::listCombineScatter(values);
    }

    template<class Type>
    void sumReduceField(Foam::Field<Type>& values)
    {
        if (!values.size())
        {
            return;
        }

        int mpiInit = 0;
        MPI_Initialized(&mpiInit);
        if (!mpiInit)
        {
            return;
        }

        const int nScalars =
            values.size()*sizeof(Type)/sizeof(Foam::scalar);

        MPI_Allreduce
        (
            MPI_IN_PLACE,
            reinterpret_cast<Foam::scalar*>(values.begin()),
            nScalars,
            MPI_DOUBLE,
            MPI_SUM,
            MPI_COMM_WORLD
        );
    }

    bool readMixtureFreestream
    (
        const Foam::dictionary& properties,
        const Foam::dictionary& moleculeProperties,
        Foam::scalar& rhoInf,
        Foam::vector& UInf,
        Foam::scalar& pInf
    )
    {
        if
        (
           !properties.found("velocity")
         || !properties.found("numberDensities")
         || !properties.found("translationalTemperature")
        )
        {
            return false;
        }

        UInf = Foam::vector(properties.lookup("velocity"));
        rhoInf = 0.0;
        pInf = 0.0;
        const Foam::scalar translationalTemperature = Foam::readScalar
        (
            properties.lookup("translationalTemperature")
        );

        if (translationalTemperature <= Foam::VSMALL)
        {
            return false;
        }

        const Foam::dictionary& numberDensities =
            properties.subDict("numberDensities");

        forAllConstIter(Foam::dictionary, numberDensities, iter)
        {
            const Foam::word& speciesName = iter().keyword();

            if (!moleculeProperties.found(speciesName))
            {
                return false;
            }

            const Foam::scalar numberDensity = Foam::readScalar
            (
                numberDensities.lookup(speciesName)
            );
            const Foam::scalar mass = Foam::readScalar
            (
                moleculeProperties.subDict(speciesName).lookup("mass")
            );

            if (numberDensity < 0.0 || mass <= Foam::VSMALL)
            {
                return false;
            }

            rhoInf += numberDensity*mass;
            pInf +=
                numberDensity
               *physicoChemical::k.value()
               *translationalTemperature;
        }

        return
            rhoInf > Foam::VSMALL
         && Foam::mag(UInf) > Foam::VSMALL
         && pInf > Foam::VSMALL;
    }


    bool readAutomaticFreestream
    (
        const Foam::fvMesh& mesh,
        const Foam::dsmcCloud& cloud,
        Foam::scalar& rhoInf,
        Foam::vector& UInf,
        Foam::scalar& pInf,
        Foam::word& source
    )
    {
        const Foam::dictionary& moleculeProperties =
            cloud.particleProperties().subDict("moleculeProperties");

        Foam::IOdictionary boundariesDict
        (
            Foam::IOobject
            (
                "boundariesDict",
                mesh.time().system(),
                mesh,
                Foam::IOobject::READ_IF_PRESENT,
                Foam::IOobject::NO_WRITE
            )
        );

        if (boundariesDict.found("dsmcGeneralBoundaries"))
        {
            const Foam::PtrList<Foam::entry> generalBoundaries
            (
                boundariesDict.lookup("dsmcGeneralBoundaries")
            );

            forAll(generalBoundaries, boundaryI)
            {
                const Foam::dictionary& boundary =
                    generalBoundaries[boundaryI].dict();
                const Foam::word boundaryModel =
                    boundary.lookupOrDefault<Foam::word>
                    (
                        "boundaryModel",
                        Foam::word::null
                    );

                if
                (
                    boundaryModel != "dsmcFreeStreamInflowPatch"
                 && boundaryModel != "dsmcChapmanEnskogFreeStreamInflowPatch"
                )
                {
                    continue;
                }

                const Foam::word propertiesName =
                    boundaryModel + "Properties";

                if
                (
                    boundary.found(propertiesName)
                 && readMixtureFreestream
                    (
                        boundary.subDict(propertiesName),
                        moleculeProperties,
                        rhoInf,
                        UInf,
                        pInf
                    )
                )
                {
                    Foam::word patchName("unknownPatch");
                    if (boundary.found("generalBoundaryProperties"))
                    {
                        patchName = boundary.subDict
                        (
                            "generalBoundaryProperties"
                        ).lookupOrDefault<Foam::word>("patchName", patchName);
                    }

                    source = boundaryModel + "_" + patchName;
                    return true;
                }
            }
        }

        Foam::IOdictionary dsmcInitialiseDict
        (
            Foam::IOobject
            (
                "dsmcInitialiseDict",
                mesh.time().system(),
                mesh,
                Foam::IOobject::READ_IF_PRESENT,
                Foam::IOobject::NO_WRITE
            )
        );

        if (!dsmcInitialiseDict.found("configurations"))
        {
            return false;
        }

        const Foam::PtrList<Foam::entry> configurations
        (
            dsmcInitialiseDict.lookup("configurations")
        );

        if (!configurations.size())
        {
            return false;
        }

        if
        (
            readMixtureFreestream
            (
                configurations[0].dict(),
                moleculeProperties,
                rhoInf,
                UInf,
                pInf
            )
        )
        {
            source = "dsmcInitialiseDict_configuration0";
            return true;
        }

        return false;
    }


    void calculateAutomaticReferenceGeometry
    (
        const Foam::fvMesh& mesh,
        const Foam::labelList& wallPatchIds,
        const Foam::vector& dragDirection,
        const bool replicatedMesh,
        Foam::scalar& referenceArea,
        Foam::scalar& referenceLength,
        Foam::vector& referencePoint,
        Foam::word& areaDefinition,
        Foam::word& lengthDefinition
    )
    {
        int mpiInitialised = 0;
        MPI_Initialized(&mpiInitialised);

        int rank = 0;
        if (mpiInitialised)
        {
            MPI_Comm_rank(MPI_COMM_WORLD, &rank);
        }

        const bool contributes = !replicatedMesh || rank == 0;
        Foam::scalar projectedAreaSum = 0.0;
        Foam::scalar wettedAreaSum = 0.0;
        Foam::vector surfaceAreaSum(Foam::vector::zero);
        Foam::vector weightedCentreSum(Foam::vector::zero);
        Foam::scalar minProjection = Foam::GREAT;
        Foam::scalar maxProjection = -Foam::GREAT;

        if (contributes)
        {
            forAll(wallPatchIds, wallPatchI)
            {
                const Foam::polyPatch& patch =
                    mesh.boundaryMesh()[wallPatchIds[wallPatchI]];

                forAll(patch, faceI)
                {
                    const Foam::label meshFaceI = patch.start() + faceI;
                    const Foam::vector& faceArea =
                        mesh.faceAreas()[meshFaceI];
                    const Foam::scalar faceAreaMagnitude = Foam::mag(faceArea);

                    projectedAreaSum +=
                        Foam::mag(faceArea & dragDirection);
                    wettedAreaSum += faceAreaMagnitude;
                    surfaceAreaSum += faceArea;
                    weightedCentreSum +=
                        faceAreaMagnitude*mesh.faceCentres()[meshFaceI];

                    const Foam::face& face = mesh.faces()[meshFaceI];
                    forAll(face, pointI)
                    {
                        const Foam::scalar projection =
                            mesh.points()[face[pointI]] & dragDirection;
                        minProjection = Foam::min(minProjection, projection);
                        maxProjection = Foam::max(maxProjection, projection);
                    }
                }
            }
        }

        if (mpiInitialised)
        {
            Foam::scalar scalarSums[2] =
            {
                projectedAreaSum,
                wettedAreaSum
            };
            Foam::scalar vectorSums[6] =
            {
                surfaceAreaSum.x(),
                surfaceAreaSum.y(),
                surfaceAreaSum.z(),
                weightedCentreSum.x(),
                weightedCentreSum.y(),
                weightedCentreSum.z()
            };
            Foam::scalar projectionBounds[2] =
            {
                minProjection,
                maxProjection
            };

            MPI_Allreduce
            (
                MPI_IN_PLACE,
                scalarSums,
                2,
                MPI_DOUBLE,
                MPI_SUM,
                MPI_COMM_WORLD
            );
            MPI_Allreduce
            (
                MPI_IN_PLACE,
                vectorSums,
                6,
                MPI_DOUBLE,
                MPI_SUM,
                MPI_COMM_WORLD
            );
            MPI_Allreduce
            (
                MPI_IN_PLACE,
                projectionBounds,
                1,
                MPI_DOUBLE,
                MPI_MIN,
                MPI_COMM_WORLD
            );
            MPI_Allreduce
            (
                MPI_IN_PLACE,
                projectionBounds + 1,
                1,
                MPI_DOUBLE,
                MPI_MAX,
                MPI_COMM_WORLD
            );

            projectedAreaSum = scalarSums[0];
            wettedAreaSum = scalarSums[1];
            surfaceAreaSum = Foam::vector
            (
                vectorSums[0],
                vectorSums[1],
                vectorSums[2]
            );
            weightedCentreSum = Foam::vector
            (
                vectorSums[3],
                vectorSums[4],
                vectorSums[5]
            );
            minProjection = projectionBounds[0];
            maxProjection = projectionBounds[1];
        }

        if (wettedAreaSum <= Foam::VSMALL)
        {
            FatalErrorInFunction
                << "No wall-face area is available for automatic force-moment "
                << "reference geometry." << exit(FatalError);
        }

        const bool closedSurface =
            Foam::mag(surfaceAreaSum) <= 1.0e-8*wettedAreaSum;

        referenceArea =
            (closedSurface ? 0.5 : 1.0)*projectedAreaSum;
        areaDefinition =
            closedSurface
          ? "closedWallProjectedArea"
          : "wallProjectedArea";

        if (referenceArea <= Foam::VSMALL)
        {
            FatalErrorInFunction
                << "Automatic reference area is zero in the free-stream "
                << "direction " << dragDirection << "."
                << exit(FatalError);
        }

        const Foam::scalar streamwiseLength = maxProjection - minProjection;
        if (streamwiseLength > Foam::VSMALL)
        {
            referenceLength = streamwiseLength;
            lengthDefinition = "wallPointStreamwiseSpan";
        }
        else
        {
            referenceLength = Foam::sqrt(referenceArea);
            lengthDefinition = "sqrtProjectedAreaFallback";
        }

        referencePoint = weightedCentreSum/wettedAreaSum;
    }

    template<class Type>
    void sumReduceFieldList(Foam::List<Foam::Field<Type>>& values)
    {
        forAll(values, i)
        {
            sumReduceField(values[i]);
        }
    }

    template<class Type>
    void sumReduceFieldListList
    (
        Foam::List<Foam::List<Foam::Field<Type>>>& values
    )
    {
        forAll(values, i)
        {
            sumReduceFieldList(values[i]);
        }
    }

    template<class Type>
    void sumReduceFieldListListList
    (
        Foam::List<Foam::List<Foam::List<Foam::Field<Type>>>>& values
    )
    {
        forAll(values, i)
        {
            sumReduceFieldListList(values[i]);
        }
    }

    template<class GeoField>
    void setProcessorWriteOpt(GeoField& field, const bool enabled)
    {
        field.writeOpt() =
            enabled ? Foam::IOobject::AUTO_WRITE : Foam::IOobject::NO_WRITE;
    }

    template<class Type>
    void snapshotField
    (
        const Foam::Field<Type>& src,
        Foam::Field<Type>& dst
    )
    {
        dst.setSize(src.size());
        forAll(src, i)
        {
            dst[i] = src[i];
        }
    }

    template<class Type>
    void restoreField
    (
        Foam::Field<Type>& dst,
        const Foam::Field<Type>& src
    )
    {
        dst.setSize(src.size());
        forAll(src, i)
        {
            dst[i] = src[i];
        }
    }

    template<class Type>
    void snapshotFieldList
    (
        const Foam::List<Foam::Field<Type>>& src,
        Foam::List<Foam::Field<Type>>& dst
    )
    {
        dst.setSize(src.size());
        forAll(src, i)
        {
            snapshotField(src[i], dst[i]);
        }
    }

    template<class Type>
    void restoreFieldList
    (
        Foam::List<Foam::Field<Type>>& dst,
        const Foam::List<Foam::Field<Type>>& src
    )
    {
        dst.setSize(src.size());
        forAll(src, i)
        {
            restoreField(dst[i], src[i]);
        }
    }

    template<class Type>
    void snapshotFieldListList
    (
        const Foam::List<Foam::List<Foam::Field<Type>>>& src,
        Foam::List<Foam::List<Foam::Field<Type>>>& dst
    )
    {
        dst.setSize(src.size());
        forAll(src, i)
        {
            snapshotFieldList(src[i], dst[i]);
        }
    }

    template<class Type>
    void restoreFieldListList
    (
        Foam::List<Foam::List<Foam::Field<Type>>>& dst,
        const Foam::List<Foam::List<Foam::Field<Type>>>& src
    )
    {
        dst.setSize(src.size());
        forAll(src, i)
        {
            restoreFieldList(dst[i], src[i]);
        }
    }

    template<class Type>
    void snapshotFieldListListList
    (
        const Foam::List<Foam::List<Foam::List<Foam::Field<Type>>>>& src,
        Foam::List<Foam::List<Foam::List<Foam::Field<Type>>>>& dst
    )
    {
        dst.setSize(src.size());
        forAll(src, i)
        {
            snapshotFieldListList(src[i], dst[i]);
        }
    }

    template<class Type>
    void restoreFieldListListList
    (
        Foam::List<Foam::List<Foam::List<Foam::Field<Type>>>>& dst,
        const Foam::List<Foam::List<Foam::List<Foam::Field<Type>>>>& src
    )
    {
        dst.setSize(src.size());
        forAll(src, i)
        {
            restoreFieldListList(dst[i], src[i]);
        }
    }

    // memory_opt.md 22.12 (mem22c E): storage of one per-cell sample array of
    // the static shared sample cache.  The array is indexed by the global
    // cell index in both modes (operator[] is a plain pointer index, no
    // branch).  Heap mode (default, dsmcVolFieldsLazySampleCache false) is
    // the original Field<Type> storage; lazy mode is an anonymous mmap zero
    // page array: resize() does not write, zeroAll() is madvise(DONTNEED).
    template<class Type>
    class dsmcSampleArray
    {
        Field<Type> heap_;
        dsmcLazyZeroArray<Type> lazy_;
        Type* data_;
        label size_;
        bool isLazy_;

        dsmcSampleArray(const dsmcSampleArray&) = delete;
        dsmcSampleArray& operator=(const dsmcSampleArray&) = delete;

    public:

        dsmcSampleArray()
        :
            heap_(),
            lazy_(),
            data_(nullptr),
            size_(0),
            isLazy_(false)
        {}

        //- (Re)size.  Lazy: fresh zero pages, nothing is written.  Heap:
        //  List::setSize(n, 0) as before (the old prefix is kept).
        void resize(const label n, const bool lazy)
        {
            isLazy_ = lazy;
            size_ = n;

            if (lazy)
            {
                heap_.clear();
                lazy_.resize(n);
                data_ = lazy_.data();
            }
            else
            {
                lazy_.resize(0);
                heap_.setSize(n, pTraits<Type>::zero);
                data_ = heap_.data();
            }
        }

        inline label size() const { return size_; }
        inline bool isLazy() const { return isLazy_; }
        inline Type& operator[](const label i) { return data_[i]; }
        inline const Type& operator[](const label i) const { return data_[i]; }

        //- All elements zero (lazy: the pages are released)
        void zeroAll()
        {
            if (isLazy_)
            {
                lazy_.zeroAll();
            }
            else if (size_)
            {
                heap_ = pTraits<Type>::zero;
            }
        }

        std::size_t capacityBytes() const
        {
            return std::size_t(size_)*sizeof(Type);
        }

        //- Exact Rss of the array (lazy: smaps, zero-page mappings not
        //  counted; heap: its capacity)
        long long rssBytes() const
        {
            return isLazy_ ? lazy_.smapsRssBytes() : (long long)capacityBytes();
        }

        //- mincore-present bytes (lazy; counts zero-page-mapped read pages)
        std::size_t mincoreBytes() const
        {
            return isLazy_ ? lazy_.residentBytes() : capacityBytes();
        }
    };

    template<class Type>
    class dsmcSampleList
    {
        std::vector<std::unique_ptr<dsmcSampleArray<Type>>> v_;

    public:

        dsmcSampleList() {}

        inline label size() const { return label(v_.size()); }

        void setSize(const label n)
        {
            const std::size_t old = v_.size();
            v_.resize(std::size_t(n));
            for (std::size_t i = old; i < v_.size(); ++i)
            {
                v_[i].reset(new dsmcSampleArray<Type>());
            }
        }

        void clear() { v_.clear(); }

        inline dsmcSampleArray<Type>& operator[](const label i)
        {
            return *v_[std::size_t(i)];
        }

        inline const dsmcSampleArray<Type>& operator[](const label i) const
        {
            return *v_[std::size_t(i)];
        }
    };

    template<class Type>
    class dsmcSampleList2
    {
        std::vector<dsmcSampleList<Type>> v_;

    public:

        dsmcSampleList2() {}

        inline label size() const { return label(v_.size()); }
        void setSize(const label n) { v_.resize(std::size_t(n)); }
        void clear() { v_.clear(); }
        inline dsmcSampleList<Type>& operator[](const label i) { return v_[std::size_t(i)]; }
        inline const dsmcSampleList<Type>& operator[](const label i) const { return v_[std::size_t(i)]; }
    };

    inline bool dsmcSampleNonZero(const scalar v) { return v != 0.0; }
    inline bool dsmcSampleNonZero(const vector& v)
    {
        return v.x() != 0.0 || v.y() != 0.0 || v.z() != 0.0;
    }

    // memory_opt.md 27.5 (samplecache): the per-type sums of ONE cell, the
    // values the shared sample cache would hold for that cell
    // (dsmcN[typeId][cell] etc. and the totals over the types).  Used by the
    // direct sampling path (single dsmcVolFields instance): one column per
    // OpenMP thread, filled for one cell, consumed by the sink of the
    // calling instance, zeroed again for the types it held.  No full-mesh
    // storage.
    struct dsmcVolCellColumn
    {
        scalarField dsmcN;
        scalarField dsmcM;
        scalarField dsmcLinearKE;
        vectorField dsmcMomentum;
        scalarField dsmcErot;
        scalarField dsmcZetaRot;
        scalarField dsmcMuu;
        scalarField dsmcMuv;
        scalarField dsmcMuw;
        scalarField dsmcMvv;
        scalarField dsmcMvw;
        scalarField dsmcMww;
        scalarField dsmcMcc;
        scalarField dsmcMccu;
        scalarField dsmcMccv;
        scalarField dsmcMccw;
        scalarField dsmcEu;
        scalarField dsmcEv;
        scalarField dsmcEw;
        scalarField dsmcECum;
        scalarField dsmcNClassI;
        scalarField dsmcNClassII;
        scalarField dsmcNClassIII;
        List<scalarField> dsmcSpeciesEvibMod;
        scalar totalDsmcN;
        scalar totalDsmcM;
        scalar totalDsmcLinearKE;
        vector totalDsmcMomentum;
        scalar totalDsmcErot;
        scalar totalDsmcZetaRot;

        dsmcVolCellColumn()
        :
            totalDsmcN(0.0),
            totalDsmcM(0.0),
            totalDsmcLinearKE(0.0),
            totalDsmcMomentum(vector::zero),
            totalDsmcErot(0.0),
            totalDsmcZetaRot(0.0)
        {}

        void init
        (
            const label nTypes,
            const labelList& nVibMods,
            const bool needVibrational,
            const bool needHeatFluxShearStress,
            const bool needClassification
        )
        {
            dsmcN.setSize(nTypes, 0.0);
            dsmcM.setSize(nTypes, 0.0);
            dsmcLinearKE.setSize(nTypes, 0.0);
            dsmcMomentum.setSize(nTypes, vector::zero);
            dsmcErot.setSize(nTypes, 0.0);
            dsmcZetaRot.setSize(nTypes, 0.0);

            if (needHeatFluxShearStress)
            {
                dsmcMuu.setSize(nTypes, 0.0);
                dsmcMuv.setSize(nTypes, 0.0);
                dsmcMuw.setSize(nTypes, 0.0);
                dsmcMvv.setSize(nTypes, 0.0);
                dsmcMvw.setSize(nTypes, 0.0);
                dsmcMww.setSize(nTypes, 0.0);
                dsmcMcc.setSize(nTypes, 0.0);
                dsmcMccu.setSize(nTypes, 0.0);
                dsmcMccv.setSize(nTypes, 0.0);
                dsmcMccw.setSize(nTypes, 0.0);
                dsmcEu.setSize(nTypes, 0.0);
                dsmcEv.setSize(nTypes, 0.0);
                dsmcEw.setSize(nTypes, 0.0);
                dsmcECum.setSize(nTypes, 0.0);
            }

            if (needClassification)
            {
                dsmcNClassI.setSize(nTypes, 0.0);
                dsmcNClassII.setSize(nTypes, 0.0);
                dsmcNClassIII.setSize(nTypes, 0.0);
            }

            if (needVibrational)
            {
                dsmcSpeciesEvibMod.setSize(nTypes);
                for (label typei = 0; typei < nTypes; ++typei)
                {
                    dsmcSpeciesEvibMod[typei].setSize(nVibMods[typei], 0.0);
                }
            }
        }

        //- Zero the entries of one type (after the cell has been consumed)
        void clearType
        (
            const label typeId,
            const bool needVibrational,
            const bool needHeatFluxShearStress,
            const bool needClassification
        )
        {
            dsmcN[typeId] = 0.0;
            dsmcM[typeId] = 0.0;
            dsmcLinearKE[typeId] = 0.0;
            dsmcMomentum[typeId] = vector::zero;
            dsmcErot[typeId] = 0.0;
            dsmcZetaRot[typeId] = 0.0;

            if (needHeatFluxShearStress)
            {
                dsmcMuu[typeId] = 0.0;
                dsmcMuv[typeId] = 0.0;
                dsmcMuw[typeId] = 0.0;
                dsmcMvv[typeId] = 0.0;
                dsmcMvw[typeId] = 0.0;
                dsmcMww[typeId] = 0.0;
                dsmcMcc[typeId] = 0.0;
                dsmcMccu[typeId] = 0.0;
                dsmcMccv[typeId] = 0.0;
                dsmcMccw[typeId] = 0.0;
                dsmcEu[typeId] = 0.0;
                dsmcEv[typeId] = 0.0;
                dsmcEw[typeId] = 0.0;
                dsmcECum[typeId] = 0.0;
            }

            if (needClassification)
            {
                dsmcNClassI[typeId] = 0.0;
                dsmcNClassII[typeId] = 0.0;
                dsmcNClassIII[typeId] = 0.0;
            }

            if (needVibrational)
            {
                scalarField& mods = dsmcSpeciesEvibMod[typeId];
                forAll(mods, mod)
                {
                    mods[mod] = 0.0;
                }
            }
        }

        void clearTotals()
        {
            totalDsmcN = 0.0;
            totalDsmcM = 0.0;
            totalDsmcLinearKE = 0.0;
            totalDsmcMomentum = vector::zero;
            totalDsmcErot = 0.0;
            totalDsmcZetaRot = 0.0;
        }
    };

    //- Receives one finished cell (cell index, column).  Called from inside
    //  the OpenMP loop over the occupied cells, one thread per cell.
    typedef std::function<void(const Foam::label, dsmcVolCellColumn&)>
        dsmcVolDirectSink;

    struct dsmcVolSharedSampleCache
    {
        struct BuildProfile
        {
            scalar allocateWallTime;
            scalar resetWallTime;
            scalar parcelAccumWallTime;
            scalar baseAccumWallTime;
            scalar vibAccumWallTime;
            scalar electronicAccumWallTime;
            scalar classAccumWallTime;
            label detailSampleCells;
            label detailSampleParcels;

            BuildProfile()
            :
                allocateWallTime(0.0),
                resetWallTime(0.0),
                parcelAccumWallTime(0.0),
                baseAccumWallTime(0.0),
                vibAccumWallTime(0.0),
                electronicAccumWallTime(0.0),
                classAccumWallTime(0.0),
                detailSampleCells(0),
                detailSampleParcels(0)
            {}
        };

        const dsmcCloud* cloudPtr;
        scalar timeValue;
        label nCells;
        label nTypes;
        bool built;
        bool supportsVibrational;
        bool supportsElectronic;
        bool supportsClassification;
        bool supportsHeatFluxShearStress;

        dsmcSampleList<scalar> dsmcN;
        dsmcSampleList<scalar> dsmcM;
        dsmcSampleList<scalar> dsmcLinearKE;
        dsmcSampleList<vector> dsmcMomentum;
        dsmcSampleList<scalar> dsmcErot;
        dsmcSampleList<scalar> dsmcZetaRot;
        dsmcSampleList<scalar> dsmcSpeciesEelec;
        dsmcSampleList<scalar> dsmcNElecLvl;
        dsmcSampleList<scalar> nGrndElecLvl;
        dsmcSampleList<scalar> n1stElecLvl;
        dsmcSampleList<scalar> dsmcMuu;
        dsmcSampleList<scalar> dsmcMuv;
        dsmcSampleList<scalar> dsmcMuw;
        dsmcSampleList<scalar> dsmcMvv;
        dsmcSampleList<scalar> dsmcMvw;
        dsmcSampleList<scalar> dsmcMww;
        dsmcSampleList<scalar> dsmcMcc;
        dsmcSampleList<scalar> dsmcMccu;
        dsmcSampleList<scalar> dsmcMccv;
        dsmcSampleList<scalar> dsmcMccw;
        dsmcSampleList<scalar> dsmcEu;
        dsmcSampleList<scalar> dsmcEv;
        dsmcSampleList<scalar> dsmcEw;
        dsmcSampleList<scalar> dsmcECum;
        dsmcSampleList<scalar> dsmcNClassI;
        dsmcSampleList<scalar> dsmcNClassII;
        dsmcSampleList<scalar> dsmcNClassIII;
        dsmcSampleList2<scalar> dsmcSpeciesEvibMod;
        dsmcSampleArray<scalar> totalDsmcN;
        dsmcSampleArray<scalar> totalDsmcM;
        dsmcSampleArray<scalar> totalDsmcLinearKE;
        dsmcSampleArray<vector> totalDsmcMomentum;
        dsmcSampleArray<scalar> totalDsmcErot;
        dsmcSampleArray<scalar> totalDsmcZetaRot;
        // H5: cells this build will write (ascending).  The sparse clear
        // covers the union of the previous build's written set and this
        // one: a cell that became empty must be cleared too, otherwise its
        // last sample is re-added by every later combine pass.
        DynamicList<label> touchedCells;
        DynamicList<label> lastWrittenCells;
        DynamicList<label> currentActiveCells;
        bool fullZeroPending;

        // memory_opt.md 22.12: lazy (mmap zero page) storage, full clear by
        // zeroAll() instead of per-cell loops, owner version of the last
        // build, optional validation
        bool lazy;
        bool fullZeroNow;
        label lastOwnerVersion;
        bool validate;
        long long validateBuilds;
        long long validateViolations;

        // memory_opt.md 27.5: number of live dsmcVolFields instances (the
        // cache is shared between instances; with exactly one the instance
        // samples directly into its own accumulators) and the switch that
        // forces the cache path (dsmcVolFieldsForceSharedSampleCache)
        label nInstances;
        bool forceShared;

        dsmcVolSharedSampleCache()
        :
            cloudPtr(nullptr),
            timeValue(-GREAT),
            nCells(0),
            nTypes(0),
            built(false),
            supportsVibrational(false),
            supportsElectronic(false),
            supportsClassification(false),
            supportsHeatFluxShearStress(false),
            touchedCells(),
            lastWrittenCells(),
            currentActiveCells(),
            fullZeroPending(false),
            lazy(false),
            fullZeroNow(false),
            lastOwnerVersion(-1),
            validate(false),
            validateBuilds(0),
            validateViolations(0),
            nInstances(0),
            forceShared(false)
        {}

        bool validFor
        (
            const dsmcCloud& cloud,
            const scalar currentTime,
            const bool needVibrational,
            const bool needElectronic,
            const bool needClassification,
            const bool needHeatFluxShearStress
        ) const
        {
            return cloudPtr == &cloud
                && mag(timeValue - currentTime) < SMALL
                && nCells == cloud.mesh().nCells()
                && nTypes == cloud.constProps().size()
                && (!needVibrational || supportsVibrational)
                && (!needElectronic || supportsElectronic)
                && (!needClassification || supportsClassification)
                && (!needHeatFluxShearStress || supportsHeatFluxShearStress);
        }

        void allocateFields
        (
            const dsmcCloud& cloud,
            const bool needVibrational,
            const bool needElectronic,
            const bool needClassification,
            const bool needHeatFluxShearStress
        )
        {
            const label nCellsPrev = nCells;
            cloudPtr = &cloud;
            nCells = cloud.mesh().nCells();
            nTypes = cloud.constProps().size();
            built = false;
            supportsVibrational = needVibrational;
            supportsElectronic = needElectronic;
            supportsClassification = needClassification;
            supportsHeatFluxShearStress = needHeatFluxShearStress;

            if (nCells != nCellsPrev)
            {
                // Mesh size changed: the retained arrays keep their old
                // prefix values, so every cell must be zeroed once.
                lastWrittenCells.clear();
                fullZeroPending = true;
            }

            allocateAllFields(cloud);
        }

        // Capacity-retained initialisation: the arrays persist across steps
        // and are cleared by resetFields() (sparse over touchedCells) before
        // each accumulate pass.  Heap mode: fresh allocations are zeroed by
        // setSize.  Lazy mode (22.12): fresh mmap pages are zero and nothing
        // is written here.
        void initScalarFields(dsmcSampleList<scalar>& fields)
        {
            if (fields.size() != nTypes)
            {
                fields.setSize(nTypes);
            }
            for (label typei = 0; typei < nTypes; ++typei)
            {
                if (fields[typei].size() != nCells || fields[typei].isLazy() != lazy)
                {
                    fields[typei].resize(nCells, lazy);
                }
            }
        }

        void initVectorFields(dsmcSampleList<vector>& fields)
        {
            if (fields.size() != nTypes)
            {
                fields.setSize(nTypes);
            }
            for (label typei = 0; typei < nTypes; ++typei)
            {
                if (fields[typei].size() != nCells || fields[typei].isLazy() != lazy)
                {
                    fields[typei].resize(nCells, lazy);
                }
            }
        }

        template<class Type>
        void initTotal(dsmcSampleArray<Type>& a)
        {
            if (a.size() != nCells || a.isLazy() != lazy)
            {
                a.resize(nCells, lazy);
            }
        }

        void allocateAllFields(const dsmcCloud& cloud)
        {
            initScalarFields(dsmcN);
            initScalarFields(dsmcM);
            initScalarFields(dsmcLinearKE);
            initVectorFields(dsmcMomentum);
            initScalarFields(dsmcErot);
            initScalarFields(dsmcZetaRot);
            // Totals persist as well; resetFields() zeroes them sparsely via
            // touchedCells before each accumulate pass.
            initTotal(totalDsmcN);
            initTotal(totalDsmcM);
            initTotal(totalDsmcLinearKE);
            initTotal(totalDsmcMomentum);
            initTotal(totalDsmcErot);
            initTotal(totalDsmcZetaRot);
            if (supportsElectronic)
            {
                initScalarFields(dsmcSpeciesEelec);
                initScalarFields(dsmcNElecLvl);
                initScalarFields(nGrndElecLvl);
                initScalarFields(n1stElecLvl);
            }
            else
            {
                dsmcSpeciesEelec.clear();
                dsmcNElecLvl.clear();
                nGrndElecLvl.clear();
                n1stElecLvl.clear();
            }

            if (supportsHeatFluxShearStress)
            {
                initScalarFields(dsmcMuu);
                initScalarFields(dsmcMuv);
                initScalarFields(dsmcMuw);
                initScalarFields(dsmcMvv);
                initScalarFields(dsmcMvw);
                initScalarFields(dsmcMww);
                initScalarFields(dsmcMcc);
                initScalarFields(dsmcMccu);
                initScalarFields(dsmcMccv);
                initScalarFields(dsmcMccw);
                initScalarFields(dsmcEu);
                initScalarFields(dsmcEv);
                initScalarFields(dsmcEw);
                initScalarFields(dsmcECum);
            }
            else
            {
                dsmcMuu.clear();
                dsmcMuv.clear();
                dsmcMuw.clear();
                dsmcMvv.clear();
                dsmcMvw.clear();
                dsmcMww.clear();
                dsmcMcc.clear();
                dsmcMccu.clear();
                dsmcMccv.clear();
                dsmcMccw.clear();
                dsmcEu.clear();
                dsmcEv.clear();
                dsmcEw.clear();
                dsmcECum.clear();
            }

            if (supportsClassification)
            {
                initScalarFields(dsmcNClassI);
                initScalarFields(dsmcNClassII);
                initScalarFields(dsmcNClassIII);
            }
            else
            {
                dsmcNClassI.clear();
                dsmcNClassII.clear();
                dsmcNClassIII.clear();
            }

            if (supportsVibrational)
            {
                dsmcSpeciesEvibMod.setSize(nTypes);
                for (label typei = 0; typei < nTypes; ++typei)
                {
                    const label nMods = cloud.constProps(typei).thetaV().size();
                    dsmcSpeciesEvibMod[typei].setSize(nMods);
                    for (label mod = 0; mod < nMods; ++mod)
                    {
                        if
                        (
                            dsmcSpeciesEvibMod[typei][mod].size() != nCells
                         || dsmcSpeciesEvibMod[typei][mod].isLazy() != lazy
                        )
                        {
                            dsmcSpeciesEvibMod[typei][mod].resize(nCells, lazy);
                        }
                    }
                }
            }
            else
            {
                dsmcSpeciesEvibMod.clear();
            }
        }

        //- Apply a functor to every currently allocated array of the cache
        template<class F>
        void visitArrays(F& f)
        {
            for (label typei = 0; typei < dsmcN.size(); ++typei)
            {
                f(dsmcN[typei]);
                f(dsmcM[typei]);
                f(dsmcLinearKE[typei]);
                f(dsmcMomentum[typei]);
                f(dsmcErot[typei]);
                f(dsmcZetaRot[typei]);
            }
            f(totalDsmcN);
            f(totalDsmcM);
            f(totalDsmcLinearKE);
            f(totalDsmcMomentum);
            f(totalDsmcErot);
            f(totalDsmcZetaRot);
            for (label typei = 0; typei < dsmcSpeciesEelec.size(); ++typei)
            {
                f(dsmcSpeciesEelec[typei]);
                f(dsmcNElecLvl[typei]);
                f(nGrndElecLvl[typei]);
                f(n1stElecLvl[typei]);
            }
            for (label typei = 0; typei < dsmcMuu.size(); ++typei)
            {
                f(dsmcMuu[typei]);
                f(dsmcMuv[typei]);
                f(dsmcMuw[typei]);
                f(dsmcMvv[typei]);
                f(dsmcMvw[typei]);
                f(dsmcMww[typei]);
                f(dsmcMcc[typei]);
                f(dsmcMccu[typei]);
                f(dsmcMccv[typei]);
                f(dsmcMccw[typei]);
                f(dsmcEu[typei]);
                f(dsmcEv[typei]);
                f(dsmcEw[typei]);
                f(dsmcECum[typei]);
            }
            for (label typei = 0; typei < dsmcNClassI.size(); ++typei)
            {
                f(dsmcNClassI[typei]);
                f(dsmcNClassII[typei]);
                f(dsmcNClassIII[typei]);
            }
            for (label typei = 0; typei < dsmcSpeciesEvibMod.size(); ++typei)
            {
                for (label mod = 0; mod < dsmcSpeciesEvibMod[typei].size(); ++mod)
                {
                    f(dsmcSpeciesEvibMod[typei][mod]);
                }
            }
        }

        struct ZeroVisitor
        {
            template<class Type>
            void operator()(dsmcSampleArray<Type>& a) const
            {
                a.zeroAll();
            }
        };

        //- Counts non-zero elements outside the written cell set
        struct ScanVisitor
        {
            const std::vector<unsigned char>& mask;
            long long bad;
            long long nArrays;

            explicit ScanVisitor(const std::vector<unsigned char>& m)
            :
                mask(m),
                bad(0),
                nArrays(0)
            {}

            template<class Type>
            void operator()(dsmcSampleArray<Type>& a)
            {
                long long b = 0;
                const label n = a.size();
                #pragma omp parallel for reduction(+:b) schedule(static)
                for (label c = 0; c < n; ++c)
                {
                    if (!mask[std::size_t(c)] && dsmcSampleNonZero(a[c]))
                    {
                        ++b;
                    }
                }
                bad += b;
                ++nArrays;
            }
        };

        //- Every array of the cache all zero (heap: operator= 0; lazy: the
        //  pages are released, no page is touched)
        void zeroAllArrays()
        {
            ZeroVisitor z;
            visitArrays(z);
        }

        //- mem22c E validation switch: outside the cells written by this
        //  build every array must be zero (reads every page)
        void validateNow()
        {
            std::vector<unsigned char> mask(std::size_t(nCells), 0);
            forAll(currentActiveCells, i)
            {
                mask[std::size_t(currentActiveCells[i])] = 1;
            }
            ScanVisitor sv(mask);
            visitArrays(sv);
            ++validateBuilds;
            validateViolations += sv.bad;
            int rank = 0;
            int mpiUp = 0;
            MPI_Initialized(&mpiUp);
            if (mpiUp)
            {
                MPI_Comm_rank(MPI_COMM_WORLD, &rank);
            }
            if (sv.bad > 0)
            {
                std::fprintf
                (
                    stderr,
                    "dsmcVolFieldsLazySampleCacheValidate: VIOLATION rank %d"
                    " build %lld: %lld non-zero entries outside the written"
                    " cells (%lld arrays scanned)\n",
                    rank, validateBuilds, sv.bad, sv.nArrays
                );
                std::fflush(stderr);
            }
            if (validateBuilds <= 3 || validateBuilds % 20 == 0 || sv.bad > 0)
            {
                // stderr: per-rank Info does not reach the job stdout in
                // replicated-mesh mode
                std::fprintf
                (
                    stderr,
                    "dsmcVolFieldsLazySampleCacheValidate: rank %d build %lld"
                    " arrays %lld violations(this build) %lld"
                    " violations(total) %lld lazy %s\n",
                    rank, validateBuilds, sv.nArrays, sv.bad,
                    validateViolations, lazy ? "on" : "off"
                );
                std::fflush(stderr);
            }
        }

        void resetFields()
        {
            if (lazy && (fullZeroNow || !touchedCells.size()))
            {
                // Full clear without touching any page: the original code
                // walks every cell of every array (first build, mesh size
                // change, no active-set view, DLB owner change) or assigns
                // 0.0 to whole arrays (empty touched set).
                zeroAllArrays();
                fullZeroNow = false;
                touchedCells.clear();
                return;
            }

            forAll(dsmcN, typei)
            {
                if (!touchedCells.size())
                {
                    dsmcN[typei].zeroAll();
                    dsmcM[typei].zeroAll();
                    dsmcLinearKE[typei].zeroAll();
                    dsmcMomentum[typei].zeroAll();
                    dsmcErot[typei].zeroAll();
                    dsmcZetaRot[typei].zeroAll();

                    if (typei == 0)
                    {
                        totalDsmcN.zeroAll();
                        totalDsmcM.zeroAll();
                        totalDsmcLinearKE.zeroAll();
                        totalDsmcMomentum.zeroAll();
                        totalDsmcErot.zeroAll();
                        totalDsmcZetaRot.zeroAll();
                    }
                }
                else
                {
                    forAll(touchedCells, ci)
                    {
                        const label celli = touchedCells[ci];
                        dsmcN[typei][celli] = 0.0;
                        dsmcM[typei][celli] = 0.0;
                        dsmcLinearKE[typei][celli] = 0.0;
                        dsmcMomentum[typei][celli] = vector::zero;
                        dsmcErot[typei][celli] = 0.0;
                        dsmcZetaRot[typei][celli] = 0.0;

                        if (typei == 0)
                        {
                            totalDsmcN[celli] = 0.0;
                            totalDsmcM[celli] = 0.0;
                            totalDsmcLinearKE[celli] = 0.0;
                            totalDsmcMomentum[celli] = vector::zero;
                            totalDsmcErot[celli] = 0.0;
                            totalDsmcZetaRot[celli] = 0.0;
                        }
                    }
                }

                if (supportsElectronic)
                {
                    if (!touchedCells.size())
                    {
                        dsmcSpeciesEelec[typei].zeroAll();
                        dsmcNElecLvl[typei].zeroAll();
                        nGrndElecLvl[typei].zeroAll();
                        n1stElecLvl[typei].zeroAll();
                    }
                    else
                    {
                        forAll(touchedCells, ci)
                        {
                            const label celli = touchedCells[ci];
                            dsmcSpeciesEelec[typei][celli] = 0.0;
                            dsmcNElecLvl[typei][celli] = 0.0;
                            nGrndElecLvl[typei][celli] = 0.0;
                            n1stElecLvl[typei][celli] = 0.0;
                        }
                    }
                }

                if (supportsHeatFluxShearStress)
                {
                    if (!touchedCells.size())
                    {
                        dsmcMuu[typei].zeroAll();
                        dsmcMuv[typei].zeroAll();
                        dsmcMuw[typei].zeroAll();
                        dsmcMvv[typei].zeroAll();
                        dsmcMvw[typei].zeroAll();
                        dsmcMww[typei].zeroAll();
                        dsmcMcc[typei].zeroAll();
                        dsmcMccu[typei].zeroAll();
                        dsmcMccv[typei].zeroAll();
                        dsmcMccw[typei].zeroAll();
                        dsmcEu[typei].zeroAll();
                        dsmcEv[typei].zeroAll();
                        dsmcEw[typei].zeroAll();
                        dsmcECum[typei].zeroAll();
                    }
                    else
                    {
                        forAll(touchedCells, ci)
                        {
                            const label celli = touchedCells[ci];
                            dsmcMuu[typei][celli] = 0.0;
                            dsmcMuv[typei][celli] = 0.0;
                            dsmcMuw[typei][celli] = 0.0;
                            dsmcMvv[typei][celli] = 0.0;
                            dsmcMvw[typei][celli] = 0.0;
                            dsmcMww[typei][celli] = 0.0;
                            dsmcMcc[typei][celli] = 0.0;
                            dsmcMccu[typei][celli] = 0.0;
                            dsmcMccv[typei][celli] = 0.0;
                            dsmcMccw[typei][celli] = 0.0;
                            dsmcEu[typei][celli] = 0.0;
                            dsmcEv[typei][celli] = 0.0;
                            dsmcEw[typei][celli] = 0.0;
                            dsmcECum[typei][celli] = 0.0;
                        }
                    }
                }

                if (supportsClassification)
                {
                    if (!touchedCells.size())
                    {
                        dsmcNClassI[typei].zeroAll();
                        dsmcNClassII[typei].zeroAll();
                        dsmcNClassIII[typei].zeroAll();
                    }
                    else
                    {
                        forAll(touchedCells, ci)
                        {
                            const label celli = touchedCells[ci];
                            dsmcNClassI[typei][celli] = 0.0;
                            dsmcNClassII[typei][celli] = 0.0;
                            dsmcNClassIII[typei][celli] = 0.0;
                        }
                    }
                }

                if (supportsVibrational)
                {
                    forAll(dsmcSpeciesEvibMod[typei], mod)
                    {
                        if (!touchedCells.size())
                        {
                            dsmcSpeciesEvibMod[typei][mod].zeroAll();
                        }
                        else
                        {
                            forAll(touchedCells, ci)
                            {
                                dsmcSpeciesEvibMod[typei][mod][touchedCells[ci]] =
                                    0.0;
                            }
                        }
                    }
                }
            }

            touchedCells.clear();
        }

        void build
        (
            const dsmcCloud& cloud,
            const List<DynamicList<dsmcParcel*>>* cellOccupancyPtr,
            const List<dsmcParcel*>* occupancyOrderedParcelsPtr,
            const labelList* occupancyCellOffsetsPtr,
            const scalar currentTime,
            const bool needVibrational,
            const bool needElectronic,
            const bool needClassification,
            const bool needHeatFluxShearStress,
            BuildProfile* buildProfile = nullptr,
            const bool doDetailProfile = false,
            // memory_opt.md 27.5: non-null = direct sampling path.  No cache
            // array is allocated, cleared, written or read; every finished
            // cell is handed to the sink (OpenMP cell loops only: the
            // caller guarantees cloud.openmpEnabled())
            const dsmcVolDirectSink* directSink = nullptr
        )
        {
            const bool direct = (directSink != nullptr);

            if (direct)
            {
                // allocateFields() sets the sizes the accumulation below
                // uses (nCells, nTypes) in the cache path; it is not run
                // in the direct path
                nCells = cloud.mesh().nCells();
                nTypes = cloud.constProps().size();
            }

            const bool doProfile = (buildProfile != nullptr);
            const bool doDetailedProfile = doProfile && doDetailProfile;
            const bool useFlatOccupancy =
                occupancyOrderedParcelsPtr
             && occupancyCellOffsetsPtr
             && occupancyCellOffsetsPtr->size() == cloud.mesh().nCells() + 1
             && occupancyOrderedParcelsPtr->size() == occupancyCellOffsetsPtr->last();
            const UList<label>* activeCellsPtr =
                useFlatOccupancy
              ? static_cast<const UList<label>*>(&cloud.occupancyActiveCells())
              : nullptr;

            auto wallClockNow = []()
            {
                return std::chrono::steady_clock::now();
            };

            auto wallSeconds =
                [](const std::chrono::steady_clock::time_point& start,
                   const std::chrono::steady_clock::time_point& end)
                {
                    return std::chrono::duration<scalar>(end - start).count();
                };

            // memory_opt.md 27.5: everything up to timeValue below is the
            // bookkeeping of the shared cache (validity, allocation, sparse
            // clear sets, reset); the direct path has none of it
            if (!direct)
            {
            if
            (
                validFor
                (
                    cloud,
                    currentTime,
                    needVibrational,
                    needElectronic,
                    needClassification,
                    needHeatFluxShearStress
                )
             && built
            )
            {
                return;
            }

            if
            (
                !validFor
                (
                    cloud,
                    currentTime,
                    needVibrational,
                    needElectronic,
                    needClassification,
                    needHeatFluxShearStress
                )
            )
            {
                const auto allocateStart =
                    doProfile ? wallClockNow() : std::chrono::steady_clock::time_point();
                allocateFields
                (
                    cloud,
                    needVibrational,
                    needElectronic,
                    needClassification,
                    needHeatFluxShearStress
                );
                if (doProfile)
                {
                    buildProfile->allocateWallTime +=
                        wallSeconds(allocateStart, wallClockNow());
                }

                // H5: sparse clear set (see below); the reset itself runs
                // once per build after the set has been computed.
            }

            // H5: the retained arrays are per-step samples, so the clear
            // must cover both the cells this build will write and the
            // cells the previous build wrote.  Clearing only the current
            // active set leaves samples behind in cells that became empty;
            // every later combine pass then re-adds them.
            if (activeCellsPtr)
            {
                currentActiveCells.clear();
                forAll(*activeCellsPtr, i)
                {
                    currentActiveCells.append((*activeCellsPtr)[i]);
                }
            }
            else
            {
                // No flat occupancy view: fall back to a full clear and
                // derive the written set from the materialised cell lists.
                currentActiveCells.clear();
                for (label celli = 0; celli < nCells; ++celli)
                {
                    if ((*cellOccupancyPtr)[celli].size())
                    {
                        currentActiveCells.append(celli);
                    }
                }
            }

            // memory_opt.md 22.12: DLB owner change -> drop every page once
            // (lazy storage only; the sparse set below would zero the old
            // cells but leave their pages resident)
            {
                const label ownerVersion =
                    cloud.replicatedMeshActive()
                  ? cloud.replicatedMesh().rebalanceCount()
                  + cloud.replicatedMesh().autoRebalanceCount()
                  : label(0);
                if (lazy && lastOwnerVersion >= 0 && ownerVersion != lastOwnerVersion)
                {
                    fullZeroNow = true;
                }
                lastOwnerVersion = ownerVersion;
            }

            if (fullZeroPending || !activeCellsPtr)
            {
                // Mesh-size change or no active-set view: clear everything.
                touchedCells.clear();
                if (lazy)
                {
                    // zeroAll() instead of a loop over all nCells that would
                    // write (and so make resident) every page
                    fullZeroNow = true;
                }
                else
                {
                    for (label celli = 0; celli < nCells; ++celli)
                    {
                        touchedCells.append(celli);
                    }
                }
                fullZeroPending = false;
            }
            else
            {
                // Sorted union of the previous written set and this build's
                // written set (both ascending, no duplicates).
                touchedCells.clear();
                label iPrev = 0;
                label iCur = 0;
                const label nPrev = lastWrittenCells.size();
                const label nCur = currentActiveCells.size();
                while (iPrev < nPrev || iCur < nCur)
                {
                    if
                    (
                        iCur >= nCur
                     || (
                            iPrev < nPrev
                         && lastWrittenCells[iPrev] < currentActiveCells[iCur]
                        )
                    )
                    {
                        touchedCells.append(lastWrittenCells[iPrev++]);
                    }
                    else if
                    (
                        iPrev >= nPrev
                     || currentActiveCells[iCur] < lastWrittenCells[iPrev]
                    )
                    {
                        touchedCells.append(currentActiveCells[iCur++]);
                    }
                    else
                    {
                        touchedCells.append(currentActiveCells[iCur++]);
                        ++iPrev;
                    }
                }
            }

            lastWrittenCells.clear();
            forAll(currentActiveCells, i)
            {
                lastWrittenCells.append(currentActiveCells[i]);
            }

            {
                const auto resetStart =
                    doProfile
                  ? wallClockNow()
                  : std::chrono::steady_clock::time_point();
                resetFields();
                if (doProfile)
                {
                    buildProfile->resetWallTime +=
                        wallSeconds(resetStart, wallClockNow());
                }
            }

            timeValue = currentTime;
            }   // !direct

	            scalarField typeMass(nTypes, 0.0);
	            scalarField typeZetaRot(nTypes, 0.0);
	            labelList typeNVibModes(nTypes, 0);
	            List<scalarField> typeVibEnergyQuantum;

            if (needVibrational)
            {
                typeVibEnergyQuantum.setSize(nTypes);
            }

            const scalar kB = physicoChemical::k.value();
            for (label typei = 0; typei < nTypes; ++typei)
            {
                const dsmcParcel::constantProperties& cP =
                    cloud.constProps(typei);

                typeMass[typei] = cP.mass();
                typeZetaRot[typei] = cP.rotationalDegreesOfFreedom();

	                if (needVibrational)
	                {
	                    const scalarList& thetaV = cP.thetaV();
	                    typeNVibModes[typei] = thetaV.size();
	                    typeVibEnergyQuantum[typei].setSize(thetaV.size(), 0.0);
	                    forAll(thetaV, mod)
                    {
                        typeVibEnergyQuantum[typei][mod] = kB*thetaV[mod];
                    }
                }
            }

            const auto parcelAccumStart =
                doProfile ? wallClockNow() : std::chrono::steady_clock::time_point();

            auto accumulateIntoCache =
                [&]
                (
                    const label celli,
                    const dsmcParcel& p,
                    scalarField& localDsmcN,
                    scalarField& localDsmcM,
                    scalarField& localDsmcLinearKE,
                    vectorField& localDsmcMomentum,
                    scalarField& localDsmcErot,
                    scalarField& localDsmcZetaRot,
                    scalarField& localSpeciesEelec,
                    scalarField& localNElecLvl,
                    scalarField& localNGrndElecLvl,
                    scalarField& localN1stElecLvl,
                    scalarField& localDsmcMuu,
                    scalarField& localDsmcMuv,
                    scalarField& localDsmcMuw,
                    scalarField& localDsmcMvv,
                    scalarField& localDsmcMvw,
                    scalarField& localDsmcMww,
                    scalarField& localDsmcMcc,
                    scalarField& localDsmcMccu,
                    scalarField& localDsmcMccv,
                    scalarField& localDsmcMccw,
                    scalarField& localDsmcEu,
                    scalarField& localDsmcEv,
                    scalarField& localDsmcEw,
                    scalarField& localDsmcECum,
                    scalarField& localDsmcNClassI,
                    scalarField& localDsmcNClassII,
                    scalarField& localDsmcNClassIII,
                    List<scalarField>& localSpeciesEvibMod,
                    DynamicList<label>& activeTypes
                )
            {
                if (!p.isFree())
                {
                    return;
                }

                const label typeId = p.typeId();
                if (typeId < 0 || typeId >= nTypes)
                {
                    return;
                }

                if (localDsmcN[typeId] == 0.0)
                {
                    activeTypes.append(typeId);
                }

                const scalar mp = typeMass[typeId];
                const vector& Up = p.U();
                const scalar Upx = Up.x();
                const scalar Upy = Up.y();
                const scalar Upz = Up.z();
                const vector mpUp = mp*Up;
                const scalar linearKE = mp*(Up & Up);
                const scalar Erotp = p.ERot();

                scalar Evibp = 0.0;
	                if (needVibrational && typeNVibModes[typeId])
	                {
	                    const auto vibLevels = p.vibLevel();
	                    const scalarField& vibEnergyQuantum =
                        typeVibEnergyQuantum[typeId];
                    scalarField& localEvibMods = localSpeciesEvibMod[typeId];

                    forAll(vibEnergyQuantum, mod)
                    {
                        const scalar EvibMod =
                            vibLevels[mod]*vibEnergyQuantum[mod];
                        localEvibMods[mod] += EvibMod;
                        if (needHeatFluxShearStress)
                        {
                            Evibp += EvibMod;
                        }
                    }
                }

                localDsmcN[typeId] += 1.0;
                localDsmcLinearKE[typeId] += linearKE;
                localDsmcMomentum[typeId] += mpUp;
                localDsmcErot[typeId] += Erotp;

                if (needHeatFluxShearStress)
                {
                    const scalar Eintp = Erotp + Evibp;

                    localDsmcMuu[typeId] += mp*sqr(Upx);
                    localDsmcMuv[typeId] += mp*Upx*Upy;
                    localDsmcMuw[typeId] += mp*Upx*Upz;
                    localDsmcMvv[typeId] += mp*sqr(Upy);
                    localDsmcMvw[typeId] += mp*Upy*Upz;
                    localDsmcMww[typeId] += mp*sqr(Upz);

                    localDsmcMcc[typeId] += linearKE;
                    localDsmcMccu[typeId] += linearKE*Upx;
                    localDsmcMccv[typeId] += linearKE*Upy;
                    localDsmcMccw[typeId] += linearKE*Upz;
                    localDsmcEu[typeId] += Eintp*Upx;
                    localDsmcEv[typeId] += Eintp*Upy;
                    localDsmcEw[typeId] += Eintp*Upz;
                    localDsmcECum[typeId] += Eintp;
                }

                if (needElectronic)
                {
                    const dsmcParcel::constantProperties& cP =
                        cloud.constProps(typeId);
                    const label eLevel = p.ELevel();
                    localSpeciesEelec[typeId] += cP.electronicEnergyList()[eLevel];

                    if (cP.nElectronicLevels() > 1)
                    {
                        localNElecLvl[typeId] += 1.0;

                        if (eLevel == 0)
                        {
                            localNGrndElecLvl[typeId] += 1.0;
                        }
                        if (eLevel == 1)
                        {
                            localN1stElecLvl[typeId] += 1.0;
                        }
                    }
                }

                if (needClassification)
                {
                    const label classification = p.classification();
                    if (classification == 0)
                    {
                        localDsmcNClassI[typeId] += 1.0;
                    }
                    else if (classification == 1)
                    {
                        localDsmcNClassII[typeId] += 1.0;
                    }
                    else if (classification == 2)
                    {
                        localDsmcNClassIII[typeId] += 1.0;
                    }
                }
            };

            auto flushCell =
                [&]
                (
                    const label celli,
                    scalarField& localDsmcN,
                    scalarField& localDsmcM,
                    scalarField& localDsmcLinearKE,
                    vectorField& localDsmcMomentum,
                    scalarField& localDsmcErot,
                    scalarField& localDsmcZetaRot,
                    scalarField& localSpeciesEelec,
                    scalarField& localNElecLvl,
                    scalarField& localNGrndElecLvl,
                    scalarField& localN1stElecLvl,
                    scalarField& localDsmcMuu,
                    scalarField& localDsmcMuv,
                    scalarField& localDsmcMuw,
                    scalarField& localDsmcMvv,
                    scalarField& localDsmcMvw,
                    scalarField& localDsmcMww,
                    scalarField& localDsmcMcc,
                    scalarField& localDsmcMccu,
                    scalarField& localDsmcMccv,
                    scalarField& localDsmcMccw,
                    scalarField& localDsmcEu,
                    scalarField& localDsmcEv,
                    scalarField& localDsmcEw,
                    scalarField& localDsmcECum,
                    scalarField& localDsmcNClassI,
                    scalarField& localDsmcNClassII,
                    scalarField& localDsmcNClassIII,
                    List<scalarField>& localSpeciesEvibMod,
                    DynamicList<label>& activeTypes,
                    dsmcVolCellColumn* col
                )
            {
                forAll(activeTypes, activeI)
                {
                    const label typeId = activeTypes[activeI];
                    const scalar localN = localDsmcN[typeId];
                    const scalar localM = localN*typeMass[typeId];
                    const scalar localLinearKE = localDsmcLinearKE[typeId];
                    const vector localMomentum = localDsmcMomentum[typeId];
                    const scalar localErot = localDsmcErot[typeId];
                    const scalar localZetaRot = localN*typeZetaRot[typeId];

                    if (col)
                    {
                        // memory_opt.md 27.5: same values and the same
                        // order of the total sums as the cache writes
                        // below, into the thread's one-cell column
                        col->dsmcN[typeId] = localN;
                        col->dsmcM[typeId] = localM;
                        col->dsmcLinearKE[typeId] = localLinearKE;
                        col->dsmcMomentum[typeId] = localMomentum;
                        col->dsmcErot[typeId] = localErot;
                        col->dsmcZetaRot[typeId] = localZetaRot;

                        col->totalDsmcN += localN;
                        col->totalDsmcM += localM;
                        col->totalDsmcLinearKE += localLinearKE;
                        col->totalDsmcMomentum += localMomentum;
                        col->totalDsmcErot += localErot;
                        col->totalDsmcZetaRot += localZetaRot;

                        if (needHeatFluxShearStress)
                        {
                            col->dsmcMuu[typeId] = localDsmcMuu[typeId];
                            col->dsmcMuv[typeId] = localDsmcMuv[typeId];
                            col->dsmcMuw[typeId] = localDsmcMuw[typeId];
                            col->dsmcMvv[typeId] = localDsmcMvv[typeId];
                            col->dsmcMvw[typeId] = localDsmcMvw[typeId];
                            col->dsmcMww[typeId] = localDsmcMww[typeId];
                            col->dsmcMcc[typeId] = localDsmcMcc[typeId];
                            col->dsmcMccu[typeId] = localDsmcMccu[typeId];
                            col->dsmcMccv[typeId] = localDsmcMccv[typeId];
                            col->dsmcMccw[typeId] = localDsmcMccw[typeId];
                            col->dsmcEu[typeId] = localDsmcEu[typeId];
                            col->dsmcEv[typeId] = localDsmcEv[typeId];
                            col->dsmcEw[typeId] = localDsmcEw[typeId];
                            col->dsmcECum[typeId] = localDsmcECum[typeId];
                        }

                        if (needClassification)
                        {
                            col->dsmcNClassI[typeId] = localDsmcNClassI[typeId];
                            col->dsmcNClassII[typeId] = localDsmcNClassII[typeId];
                            col->dsmcNClassIII[typeId] = localDsmcNClassIII[typeId];
                        }

                        if (needVibrational)
                        {
                            scalarField& localEvibMods =
                                localSpeciesEvibMod[typeId];
                            forAll(localEvibMods, mod)
                            {
                                col->dsmcSpeciesEvibMod[typeId][mod] =
                                    localEvibMods[mod];
                                localEvibMods[mod] = 0.0;
                            }
                        }
                    }
                    else
                    {
                        dsmcN[typeId][celli] = localN;
                        dsmcM[typeId][celli] = localM;
                        dsmcLinearKE[typeId][celli] = localLinearKE;
                        dsmcMomentum[typeId][celli] = localMomentum;
                        dsmcErot[typeId][celli] = localErot;
                        dsmcZetaRot[typeId][celli] = localZetaRot;

                        totalDsmcN[celli] += localN;
                        totalDsmcM[celli] += localM;
                        totalDsmcLinearKE[celli] += localLinearKE;
                        totalDsmcMomentum[celli] += localMomentum;
                        totalDsmcErot[celli] += localErot;
                        totalDsmcZetaRot[celli] += localZetaRot;

                        if (needElectronic)
                        {
                            dsmcSpeciesEelec[typeId][celli] =
                                localSpeciesEelec[typeId];
                            dsmcNElecLvl[typeId][celli] = localNElecLvl[typeId];
                            nGrndElecLvl[typeId][celli] =
                                localNGrndElecLvl[typeId];
                            n1stElecLvl[typeId][celli] =
                                localN1stElecLvl[typeId];
                        }

                        if (needHeatFluxShearStress)
                        {
                            dsmcMuu[typeId][celli] = localDsmcMuu[typeId];
                            dsmcMuv[typeId][celli] = localDsmcMuv[typeId];
                            dsmcMuw[typeId][celli] = localDsmcMuw[typeId];
                            dsmcMvv[typeId][celli] = localDsmcMvv[typeId];
                            dsmcMvw[typeId][celli] = localDsmcMvw[typeId];
                            dsmcMww[typeId][celli] = localDsmcMww[typeId];
                            dsmcMcc[typeId][celli] = localDsmcMcc[typeId];
                            dsmcMccu[typeId][celli] = localDsmcMccu[typeId];
                            dsmcMccv[typeId][celli] = localDsmcMccv[typeId];
                            dsmcMccw[typeId][celli] = localDsmcMccw[typeId];
                            dsmcEu[typeId][celli] = localDsmcEu[typeId];
                            dsmcEv[typeId][celli] = localDsmcEv[typeId];
                            dsmcEw[typeId][celli] = localDsmcEw[typeId];
                            dsmcECum[typeId][celli] = localDsmcECum[typeId];
                        }

                        if (needClassification)
                        {
                            dsmcNClassI[typeId][celli] =
                                localDsmcNClassI[typeId];
                            dsmcNClassII[typeId][celli] =
                                localDsmcNClassII[typeId];
                            dsmcNClassIII[typeId][celli] =
                                localDsmcNClassIII[typeId];
                        }

                        if (needVibrational)
                        {
                            scalarField& localEvibMods =
                                localSpeciesEvibMod[typeId];
                            forAll(localEvibMods, mod)
                            {
                                dsmcSpeciesEvibMod[typeId][mod][celli] =
                                    localEvibMods[mod];
                                localEvibMods[mod] = 0.0;
                            }
                        }
                    }

                    localDsmcN[typeId] = 0.0;
                    localDsmcM[typeId] = 0.0;
                    localDsmcLinearKE[typeId] = 0.0;
                    localDsmcMomentum[typeId] = vector::zero;
                    localDsmcErot[typeId] = 0.0;
                    localDsmcZetaRot[typeId] = 0.0;

                    if (needElectronic)
                    {
                        localSpeciesEelec[typeId] = 0.0;
                        localNElecLvl[typeId] = 0.0;
                        localNGrndElecLvl[typeId] = 0.0;
                        localN1stElecLvl[typeId] = 0.0;
                    }

                    if (needHeatFluxShearStress)
                    {
                        localDsmcMuu[typeId] = 0.0;
                        localDsmcMuv[typeId] = 0.0;
                        localDsmcMuw[typeId] = 0.0;
                        localDsmcMvv[typeId] = 0.0;
                        localDsmcMvw[typeId] = 0.0;
                        localDsmcMww[typeId] = 0.0;
                        localDsmcMcc[typeId] = 0.0;
                        localDsmcMccu[typeId] = 0.0;
                        localDsmcMccv[typeId] = 0.0;
                        localDsmcMccw[typeId] = 0.0;
                        localDsmcEu[typeId] = 0.0;
                        localDsmcEv[typeId] = 0.0;
                        localDsmcEw[typeId] = 0.0;
                        localDsmcECum[typeId] = 0.0;
                    }

                    if (needClassification)
                    {
                        localDsmcNClassI[typeId] = 0.0;
                        localDsmcNClassII[typeId] = 0.0;
                        localDsmcNClassIII[typeId] = 0.0;
                    }
                }

                if (col && activeTypes.size())
                {
                    // memory_opt.md 27.5: the cell is complete: consume it,
                    // then leave the column all zero again
                    (*directSink)(celli, *col);

                    forAll(activeTypes, activeI)
                    {
                        col->clearType
                        (
                            activeTypes[activeI],
                            needVibrational,
                            needHeatFluxShearStress,
                            needClassification
                        );
                    }
                    col->clearTotals();
                }

                activeTypes.clear();
            };

            #ifdef _OPENMP
            if (cloud.openmpEnabled())
            {
                const bool baseVibFastPath =
                    needVibrational
                 && !needElectronic
                 && !needClassification
                 && !needHeatFluxShearStress;

                if (baseVibFastPath)
                {
                    #pragma omp parallel
                    {
                        scalarField localDsmcN(nTypes, 0.0);
                        scalarField localUSqr(nTypes, 0.0);
                        vectorField localU(nTypes, vector::zero);
                        scalarField localDsmcErot(nTypes, 0.0);
                        List<scalarField> localSpeciesEvibMod(nTypes);
	                        labelList activeTypes(nTypes, -1);
	                        label nActiveTypes = 0;
	                        label localDetailSampleCells = 0;
                        label localDetailSampleParcels = 0;

                        // memory_opt.md 27.5: one-cell column (direct path only)
                        dsmcVolCellColumn column;
                        if (direct)
                        {
                            column.init
                            (
                                nTypes,
                                typeNVibModes,
                                needVibrational,
                                needHeatFluxShearStress,
                                needClassification
                            );
                        }

                        for (label typei = 0; typei < nTypes; ++typei)
                        {
                            localSpeciesEvibMod[typei].setSize
                            (
                                typeVibEnergyQuantum[typei].size(),
                                0.0
                            );
                        }

                        const label loopSize =
                            activeCellsPtr ? activeCellsPtr->size() : nCells;

                        #pragma omp for schedule(static)
                        for (label activeI = 0; activeI < loopSize; ++activeI)
                        {
                            const label celli =
                                activeCellsPtr ? (*activeCellsPtr)[activeI] : activeI;
                            const DynamicList<dsmcParcel*>* parcelsPtr =
                                useFlatOccupancy ? nullptr : &(*cellOccupancyPtr)[celli];
                            const label parcelBegin =
                                useFlatOccupancy ? (*occupancyCellOffsetsPtr)[celli] : 0;
                            const label parcelEnd =
                                useFlatOccupancy
                              ? (*occupancyCellOffsetsPtr)[celli + 1]
                              : parcelsPtr->size();
                            const label parcelCount =
                                useFlatOccupancy ? parcelEnd - parcelBegin : parcelsPtr->size();

                            if
                            (
                                doDetailedProfile
                             && parcelCount > 0
                             && (celli % 32 == 0)
                            )
                            {
                                ++localDetailSampleCells;
                                localDetailSampleParcels += parcelCount;
                            }

                            for (label pi = 0; pi < parcelCount; ++pi)
                            {
                                const dsmcParcel& p =
                                    useFlatOccupancy
                                  ? *(*occupancyOrderedParcelsPtr)[parcelBegin + pi]
                                  : *(*parcelsPtr)[pi];

                                if (useFlatOccupancy && pi + 1 < parcelCount)
                                {
                                    __builtin_prefetch
                                    (
                                        (*occupancyOrderedParcelsPtr)[parcelBegin + pi + 1],
                                        0,
                                        1
                                    );
                                }

                                if (!p.isFree())
                                {
                                    continue;
                                }

                                const label typeId = p.typeId();
                                if (typeId < 0 || typeId >= nTypes)
                                {
                                    continue;
                                }

	                                if (localDsmcN[typeId] == 0.0)
	                                {
	                                    activeTypes[nActiveTypes++] = typeId;
	                                }

                                const vector& Up = p.U();
                                const scalar Erotp = p.ERot();

	                                if (typeNVibModes[typeId])
	                                {
	                                    const auto vibLevels = p.vibLevel();
	                                    const scalarField& vibEnergyQuantum =
	                                        typeVibEnergyQuantum[typeId];
	                                    scalarField& localEvibMods =
	                                        localSpeciesEvibMod[typeId];

	                                    for (label mod = 0; mod < typeNVibModes[typeId]; ++mod)
	                                    {
	                                        const scalar EvibMod =
	                                            vibLevels[mod]*vibEnergyQuantum[mod];
	                                        localEvibMods[mod] += EvibMod;
	                                    }
	                                }

	                                localDsmcN[typeId] += 1.0;
	                                localUSqr[typeId] += (Up & Up);
	                                localU[typeId] += Up;
	                                localDsmcErot[typeId] += Erotp;
                            }

		                            for (label activeI = 0; activeI < nActiveTypes; ++activeI)
		                            {
		                                const label typeId = activeTypes[activeI];
		                                const scalar localN = localDsmcN[typeId];
		                                const scalar typeM =
		                                    typeMass[typeId];
		                                const scalar localM =
		                                    localN*typeM;
		                                const scalar localLinearKE =
		                                    typeM*localUSqr[typeId];
		                                const vector localMomentum =
		                                    typeM*localU[typeId];
		                                const scalar localErot =
		                                    localDsmcErot[typeId];
		                                const scalar localZetaRot =
		                                    localN*typeZetaRot[typeId];

	                                if (direct)
	                                {
	                                    // memory_opt.md 27.5: one-cell column
	                                    // instead of the cache (same values,
	                                    // same order of the total sums)
	                                    column.dsmcN[typeId] = localN;
	                                    column.dsmcM[typeId] = localM;
	                                    column.dsmcLinearKE[typeId] =
	                                        localLinearKE;
	                                    column.dsmcMomentum[typeId] =
	                                        localMomentum;
	                                    column.dsmcErot[typeId] = localErot;
	                                    column.dsmcZetaRot[typeId] =
	                                        localZetaRot;

	                                    column.totalDsmcN += localN;
	                                    column.totalDsmcM += localM;
	                                    column.totalDsmcLinearKE +=
	                                        localLinearKE;
	                                    column.totalDsmcMomentum +=
	                                        localMomentum;
	                                    column.totalDsmcErot += localErot;
	                                    column.totalDsmcZetaRot += localZetaRot;

	                                    scalarField& localEvibModsD =
	                                        localSpeciesEvibMod[typeId];
	                                    forAll(localEvibModsD, mod)
	                                    {
	                                        column.dsmcSpeciesEvibMod[typeId][mod] =
	                                            localEvibModsD[mod];
	                                        localEvibModsD[mod] = 0.0;
	                                    }
	                                }
	                                else
	                                {
	                                    dsmcN[typeId][celli] = localN;
	                                    dsmcM[typeId][celli] = localM;
	                                    dsmcLinearKE[typeId][celli] =
	                                        localLinearKE;
	                                    dsmcMomentum[typeId][celli] =
	                                        localMomentum;
	                                    dsmcErot[typeId][celli] = localErot;
	                                    dsmcZetaRot[typeId][celli] =
	                                        localZetaRot;

	                                    totalDsmcN[celli] += localN;
	                                    totalDsmcM[celli] += localM;
	                                    totalDsmcLinearKE[celli] += localLinearKE;
	                                    totalDsmcMomentum[celli] += localMomentum;
	                                    totalDsmcErot[celli] += localErot;
	                                    totalDsmcZetaRot[celli] += localZetaRot;

	                                    scalarField& localEvibMods =
	                                        localSpeciesEvibMod[typeId];
	                                    forAll(localEvibMods, mod)
	                                    {
	                                        dsmcSpeciesEvibMod[typeId][mod][celli] =
	                                            localEvibMods[mod];
	                                        localEvibMods[mod] = 0.0;
	                                    }
	                                }

	                                localDsmcN[typeId] = 0.0;
	                                localUSqr[typeId] = 0.0;
	                                localU[typeId] = vector::zero;
	                                localDsmcErot[typeId] = 0.0;
                            }

	                            if (direct && nActiveTypes)
	                            {
	                                // memory_opt.md 27.5: the cell is
	                                // complete: consume it, leave the column
	                                // all zero again
	                                (*directSink)(celli, column);

	                                for (label activeI = 0; activeI < nActiveTypes; ++activeI)
	                                {
	                                    column.clearType
	                                    (
	                                        activeTypes[activeI],
	                                        needVibrational,
	                                        needHeatFluxShearStress,
	                                        needClassification
	                                    );
	                                }
	                                column.clearTotals();
	                            }

	                            nActiveTypes = 0;
	                        }

	                        if (doDetailedProfile)
	                        {
	                            #pragma omp atomic
	                            buildProfile->detailSampleCells += localDetailSampleCells;
	                            #pragma omp atomic
	                            buildProfile->detailSampleParcels += localDetailSampleParcels;
	                        }
                    }
                }
                else
                {
                #pragma omp parallel
                {
                    scalarField localDsmcN(nTypes, 0.0);
                    scalarField localDsmcM(nTypes, 0.0);
                    scalarField localDsmcLinearKE(nTypes, 0.0);
                    vectorField localDsmcMomentum(nTypes, vector::zero);
                    scalarField localDsmcErot(nTypes, 0.0);
                    scalarField localDsmcZetaRot(nTypes, 0.0);
                    scalarField localSpeciesEelec;
                    scalarField localNElecLvl;
                    scalarField localNGrndElecLvl;
                    scalarField localN1stElecLvl;
                    scalarField localDsmcMuu;
                    scalarField localDsmcMuv;
                    scalarField localDsmcMuw;
                    scalarField localDsmcMvv;
                    scalarField localDsmcMvw;
                    scalarField localDsmcMww;
                    scalarField localDsmcMcc;
                    scalarField localDsmcMccu;
                    scalarField localDsmcMccv;
                    scalarField localDsmcMccw;
                    scalarField localDsmcEu;
                    scalarField localDsmcEv;
                    scalarField localDsmcEw;
                    scalarField localDsmcECum;
                    scalarField localDsmcNClassI;
                    scalarField localDsmcNClassII;
                    scalarField localDsmcNClassIII;
                    List<scalarField> localSpeciesEvibMod;
                    DynamicList<label> activeTypes;
                    label localDetailSampleCells = 0;
                    label localDetailSampleParcels = 0;

                    // memory_opt.md 27.5: one-cell column (direct path only)
                    dsmcVolCellColumn column;
                    if (direct)
                    {
                        column.init
                        (
                            nTypes,
                            typeNVibModes,
                            needVibrational,
                            needHeatFluxShearStress,
                            needClassification
                        );
                    }

                    if (needElectronic)
                    {
                        localSpeciesEelec.setSize(nTypes, 0.0);
                        localNElecLvl.setSize(nTypes, 0.0);
                        localNGrndElecLvl.setSize(nTypes, 0.0);
                        localN1stElecLvl.setSize(nTypes, 0.0);
                    }

                    if (needHeatFluxShearStress)
                    {
                        localDsmcMuu.setSize(nTypes, 0.0);
                        localDsmcMuv.setSize(nTypes, 0.0);
                        localDsmcMuw.setSize(nTypes, 0.0);
                        localDsmcMvv.setSize(nTypes, 0.0);
                        localDsmcMvw.setSize(nTypes, 0.0);
                        localDsmcMww.setSize(nTypes, 0.0);
                        localDsmcMcc.setSize(nTypes, 0.0);
                        localDsmcMccu.setSize(nTypes, 0.0);
                        localDsmcMccv.setSize(nTypes, 0.0);
                        localDsmcMccw.setSize(nTypes, 0.0);
                        localDsmcEu.setSize(nTypes, 0.0);
                        localDsmcEv.setSize(nTypes, 0.0);
                        localDsmcEw.setSize(nTypes, 0.0);
                        localDsmcECum.setSize(nTypes, 0.0);
                    }

                    if (needClassification)
                    {
                        localDsmcNClassI.setSize(nTypes, 0.0);
                        localDsmcNClassII.setSize(nTypes, 0.0);
                        localDsmcNClassIII.setSize(nTypes, 0.0);
                    }

                    if (needVibrational)
                    {
                        localSpeciesEvibMod.setSize(nTypes);
                        for (label typei = 0; typei < nTypes; ++typei)
                        {
                            localSpeciesEvibMod[typei].setSize
                            (
                                cloud.constProps(typei).thetaV().size(),
                                0.0
                            );
                        }
                    }

                    activeTypes.setCapacity(min(nTypes, label(64)));

                    const label loopSize =
                        activeCellsPtr ? activeCellsPtr->size() : nCells;

                    #pragma omp for schedule(static)
                    for (label activeI = 0; activeI < loopSize; ++activeI)
                    {
                        const label celli =
                            activeCellsPtr ? (*activeCellsPtr)[activeI] : activeI;
                        const DynamicList<dsmcParcel*>* parcelsPtr =
                            useFlatOccupancy ? nullptr : &(*cellOccupancyPtr)[celli];
                        const label parcelBegin =
                            useFlatOccupancy ? (*occupancyCellOffsetsPtr)[celli] : 0;
                        const label parcelEnd =
                            useFlatOccupancy
                          ? (*occupancyCellOffsetsPtr)[celli + 1]
                          : parcelsPtr->size();
                        const label parcelCount =
                            useFlatOccupancy ? parcelEnd - parcelBegin : parcelsPtr->size();

                        if (doDetailedProfile && parcelCount > 0 && (celli % 32 == 0))
                        {
                            ++localDetailSampleCells;
                            localDetailSampleParcels += parcelCount;
                        }

                        for (label pi = 0; pi < parcelCount; ++pi)
                        {
                            const dsmcParcel& p =
                                useFlatOccupancy
                              ? *(*occupancyOrderedParcelsPtr)[parcelBegin + pi]
                              : *(*parcelsPtr)[pi];

                            if (useFlatOccupancy && pi + 1 < parcelCount)
                            {
                                __builtin_prefetch
                                (
                                    (*occupancyOrderedParcelsPtr)[parcelBegin + pi + 1],
                                    0,
                                    1
                                );
                            }

                            accumulateIntoCache
                            (
                                celli,
                                p,
                                localDsmcN,
                                localDsmcM,
                                localDsmcLinearKE,
                                localDsmcMomentum,
                                localDsmcErot,
                                localDsmcZetaRot,
                                localSpeciesEelec,
                                localNElecLvl,
                                localNGrndElecLvl,
                                localN1stElecLvl,
                                localDsmcMuu,
                                localDsmcMuv,
                                localDsmcMuw,
                                localDsmcMvv,
                                localDsmcMvw,
                                localDsmcMww,
                                localDsmcMcc,
                                localDsmcMccu,
                                localDsmcMccv,
                                localDsmcMccw,
                                localDsmcEu,
                                localDsmcEv,
                                localDsmcEw,
                                localDsmcECum,
                                localDsmcNClassI,
                                localDsmcNClassII,
                                localDsmcNClassIII,
                                localSpeciesEvibMod,
                                activeTypes
                            );
                        }

                        flushCell
                        (
                            celli,
                            localDsmcN,
                            localDsmcM,
                            localDsmcLinearKE,
                            localDsmcMomentum,
                            localDsmcErot,
                            localDsmcZetaRot,
                            localSpeciesEelec,
                            localNElecLvl,
                            localNGrndElecLvl,
                            localN1stElecLvl,
                            localDsmcMuu,
                            localDsmcMuv,
                            localDsmcMuw,
                            localDsmcMvv,
                            localDsmcMvw,
                            localDsmcMww,
                            localDsmcMcc,
                            localDsmcMccu,
                            localDsmcMccv,
                            localDsmcMccw,
                            localDsmcEu,
                            localDsmcEv,
                            localDsmcEw,
                            localDsmcECum,
                            localDsmcNClassI,
                            localDsmcNClassII,
                            localDsmcNClassIII,
                            localSpeciesEvibMod,
                            activeTypes,
                            direct ? &column : nullptr
                        );
                    }

                    if (doDetailedProfile)
                    {
                        #pragma omp atomic
                        buildProfile->detailSampleCells += localDetailSampleCells;
                        #pragma omp atomic
                        buildProfile->detailSampleParcels += localDetailSampleParcels;
                    }
                }
                }
            }
            else
            #endif
            {
                forAllConstIter(dsmcCloud, cloud, iter)
                {
                    const dsmcParcel& p = iter();
                    if (!p.isFree())
                    {
                        continue;
                    }

                    const label celli = p.cell();
                    const label typeId = p.typeId();
                    if (celli < 0 || celli >= nCells || typeId < 0 || typeId >= nTypes)
                    {
                        continue;
                    }

                    const scalar mp = typeMass[typeId];
                    const vector& Up = p.U();
                    const scalar linearKE = mp*(Up & Up);
                    const scalar Erotp = p.ERot();
                    const scalar zetaRotp = typeZetaRot[typeId];

                    scalar Evibp = 0.0;
	                    if (needVibrational && typeNVibModes[typeId])
	                    {
	                        const auto vibLevels = p.vibLevel();
	                        const scalarField& vibEnergyQuantum =
                            typeVibEnergyQuantum[typeId];
                        forAll(vibEnergyQuantum, mod)
                        {
                            const scalar EvibMod =
                                vibLevels[mod]*vibEnergyQuantum[mod];
                            dsmcSpeciesEvibMod[typeId][mod][celli] += EvibMod;
                            if (needHeatFluxShearStress)
                            {
                                Evibp += EvibMod;
                            }
                        }
                    }

                    dsmcN[typeId][celli] += 1.0;
                    dsmcM[typeId][celli] += mp;
                    dsmcLinearKE[typeId][celli] += linearKE;
                    dsmcMomentum[typeId][celli] += mp*Up;
                    dsmcErot[typeId][celli] += Erotp;
                    dsmcZetaRot[typeId][celli] += zetaRotp;

                    if (needHeatFluxShearStress)
                    {
                        const scalar Eintp = Erotp + Evibp;
                        dsmcMuu[typeId][celli] += mp*sqr(Up.x());
                        dsmcMuv[typeId][celli] += mp*Up.x()*Up.y();
                        dsmcMuw[typeId][celli] += mp*Up.x()*Up.z();
                        dsmcMvv[typeId][celli] += mp*sqr(Up.y());
                        dsmcMvw[typeId][celli] += mp*Up.y()*Up.z();
                        dsmcMww[typeId][celli] += mp*sqr(Up.z());
                        dsmcMcc[typeId][celli] += linearKE;
                        dsmcMccu[typeId][celli] += linearKE*Up.x();
                        dsmcMccv[typeId][celli] += linearKE*Up.y();
                        dsmcMccw[typeId][celli] += linearKE*Up.z();
                        dsmcEu[typeId][celli] += Eintp*Up.x();
                        dsmcEv[typeId][celli] += Eintp*Up.y();
                        dsmcEw[typeId][celli] += Eintp*Up.z();
                        dsmcECum[typeId][celli] += Eintp;
                    }

                    if (needElectronic)
                    {
                        const dsmcParcel::constantProperties& cP =
                            cloud.constProps(typeId);
                        const label eLevel = p.ELevel();
                        dsmcSpeciesEelec[typeId][celli] +=
                            cP.electronicEnergyList()[eLevel];
                        if (cP.nElectronicLevels() > 1)
                        {
                            dsmcNElecLvl[typeId][celli] += 1.0;
                            if (eLevel == 0)
                            {
                                nGrndElecLvl[typeId][celli] += 1.0;
                            }
                            if (eLevel == 1)
                            {
                                n1stElecLvl[typeId][celli] += 1.0;
                            }
                        }
                    }

                    if (needClassification)
                    {
                        const label classification = p.classification();
                        if (classification == 0)
                        {
                            dsmcNClassI[typeId][celli] += 1.0;
                        }
                        else if (classification == 1)
                        {
                            dsmcNClassII[typeId][celli] += 1.0;
                        }
                        else if (classification == 2)
                        {
                            dsmcNClassIII[typeId][celli] += 1.0;
                        }
                    }
                }
            }

            if (doProfile)
            {
                buildProfile->parcelAccumWallTime +=
                    wallSeconds(parcelAccumStart, wallClockNow());
            }

            // ---- dlb_offload.md §10.16 D1/D2: layered-timing,
            // block-paired extract vs replicate-accumulate probe.
            // Sits at the build's own enumeration point (the only
            // guaranteed-fresh occupancy view; probes v2-v5 that read
            // the views from later hooks crashed on stale pointers).
            // Timing layers (§10.16.3): buffer_prepare (once, outside
            // all block timing) / pack_kernel (omp for only) /
            // checksum (separate) / pack_dispatch (deployable block
            // region incl. barrier+merge, excl. checksum) /
            // accumulate (replicated same-arithmetic kernel per block,
            // scratch accumulators zeroed outside timing).  Order
            // interleaving: even blocks A→E, odd blocks E→A (§10.16.4).
            {
                static bool probeCfg = false;
                static bool probeOn = false;
                static labelList probeSteps;
                static label probeBlocks = 8;
                static List<DynamicList<ExtractRecB>> exBufs;
                static scalar bufferPrepareWall = 0.0;
                if (!probeCfg)
                {
                    probeCfg = true;
                    const dictionary& cd = cloud.time().controlDict();
                    probeOn = cd.lookupOrDefault<bool>
                    (
                        "sampleOffloadProbe",
                        false
                    );
                    probeSteps = labelList
                    (
                        cd.lookupOrDefault<labelList>
                        (
                            "sampleOffloadProbeSteps",
                            labelList()
                        )
                    );
                    probeBlocks =
                        max(1, cd.lookupOrDefault<label>
                        (
                            "sampleOffloadProbeBlocks",
                            8
                        ));
                }

                bool fire = false;
                // memory_opt.md 27.5: the probe cross-checks the shared
                // cache arrays, which the direct path does not have
                if (probeOn && !direct)
                {
                    forAll(probeSteps, si)
                    {
                        if (probeSteps[si] == cloud.time().timeIndex())
                        {
                            fire = true;
                            break;
                        }
                    }
                }
                if (probeOn && !fire)
                {
                    // 配置了步骤但本步不在列表：无操作（探针关闭时
                    // 不因 probeSteps 残留执行）
                }
                if (fire)
                {
                    const label nT =
                        max(omp_get_max_threads(), label(1));
                    const size_t capPerThread =
                        size_t(scalar(cloud.size())/nT*1.3) + 4096;

                    // buffer_prepare：容量 + 首触页，块计时之外一次完成
                    const auto prep0 = wallClockNow();
                    while (exBufs.size() < nT)
                    {
                        exBufs.append(DynamicList<ExtractRecB>());
                    }
                    for (label t = 0; t < exBufs.size(); ++t)
                    {
                        if (exBufs[t].capacity() < capPerThread)
                        {
                            exBufs[t].setCapacity(capPerThread);
                        }
                        // first-touch：写满一遍避免计时区内缺页
                        ExtractRecB z;
                        z.typeId = 0; z.cell = 0;
                        z.U[0] = z.U[1] = z.U[2] = 0;
                        z.ERot = 0; z.nVib = 0;
                        
                        for (label i = 0; i < capPerThread; ++i)
                        {
                            exBufs[t][i] = z;
                        }
                        exBufs[t].clear();
                    }
                    bufferPrepareWall +=
                        wallSeconds(prep0, wallClockNow());

                    const label nActive =
                        activeCellsPtr ? activeCellsPtr->size() : nCells;
                    label totParcels = 0;
                    uint64_t xsum = 0;
                    List<scalar> blockPackKernel(probeBlocks, 0.0);
                    List<scalar> blockPackDispatch(probeBlocks, 0.0);
                    List<scalar> blockChecksum(probeBlocks, 0.0);
                    List<scalar> blockAccumScratch(probeBlocks, 0.0);
                    List<label> blockParcels(probeBlocks, 0);
                    List<label> blockOrder(probeBlocks, -1);
                    // per-block per-type replicate counts（交叉验证）
                    List<List<label>> blockRepCount(probeBlocks);
                    List<label> blockEpoch(probeBlocks, -1);
                    List<label> blockCellHash(probeBlocks, 0);

                    const int jobId =
                        int(std::atoll(std::getenv("SLURM_JOB_ID")
                        ? std::getenv("SLURM_JOB_ID") : "0"));

                    for
                    (
                        label b = 0;
                        b < probeBlocks;
                        ++b
                    )
                    {
                        const label bBegin = nActive*b/probeBlocks;
                        const label bEnd = nActive*(b + 1)/probeBlocks;
                        // 顺序交错：偶块 A→E，奇块 E→A（§10.16.4）
                        const bool accumFirst = ((b % 2) == 0);
                        blockOrder[b] = accumFirst ? 0 : 1;
                        #ifdef _OPENMP
                        #pragma omp parallel
                        #endif
                        {
                            #ifdef _OPENMP
                            const label myTid = omp_get_thread_num();
                            #else
                            const label myTid = 0;
                            #endif
                            label pAcc = 0;
                            uint64_t xLoc = 0;
                            scalar lN = 0.0, lM = 0.0, lKE = 0.0, lZr = 0.0;
                            vector lMom = vector::zero;
                            List<label> lEvib(nTypes ? max(typeNVibModes) : 0, 0);
                            List<label> repCount(nTypes, 0);
                            DynamicList<ExtractRecB>* bufPtr = nullptr;
                            #ifdef _OPENMP
                            #pragma omp critical(sampleExBufPtr)
                            #endif
                            {
                                bufPtr = &exBufs[myTid];
                                bufPtr->clear();
                            }

                            auto runAccumulate = [&]()
                            {
                                const auto a0 = wallClockNow();
                                #ifdef _OPENMP
                                #pragma omp for schedule(static)
                                #endif
                                for
                                (
                                    label activeI = bBegin;
                                    activeI < bEnd;
                                    ++activeI
                                )
                                {
                                    const label celli =
                                        activeCellsPtr
                                      ? (*activeCellsPtr)[activeI]
                                      : activeI;
                                    const label pBegin =
                                        (*occupancyCellOffsetsPtr)[celli];
                                    const label pEnd =
                                        (*occupancyCellOffsetsPtr)[celli + 1];
                                    for (label pi = pBegin; pi < pEnd; ++pi)
                                    {
                                        const dsmcParcel& p =
                                            *(*occupancyOrderedParcelsPtr)[pi];
                                        if (!p.isFree())
                                        {
                                            continue;
                                        }
                                        const label typeId = p.typeId();
                                        if
                                        (
                                            typeId >= 0
                                         && typeId < int(repCount.size())
                                        )
                                        {
                                            ++repCount[typeId];
                                        }
                                        const scalar mp =
                                            typeMass[typeId];
                                        const vector& Up = p.U();
                                        lN += 1.0;
                                        lM += mp;
                                        lKE += mp*(Up & Up);
                                        lMom += mp*Up;
                                        lZr += typeZetaRot[typeId];
                                        if
                                        (
                                            typeNVibModes[typeId] > 0
                                         && needVibrational
                                        )
                                        {
                                            const auto vl =
                                                p.vibLevel();
                                            const scalarField& vq =
                                                typeVibEnergyQuantum[typeId];
                                            forAll(vq, mod)
                                            {
                                                if (mod < vl.size())
                                                {
                                                    lEvib[mod] +=
                                                        label
                                                        (
                                                            vl[mod]*vq[mod]
                                                        );
                                                }
                                            }
                                        }
                                    }
                                }
                                return wallSeconds(a0, wallClockNow());
                            };
                            const auto eBlock0 = wallClockNow();
                            auto runExtract = [&]()
                            {
                                const auto e0 = wallClockNow();
                                #ifdef _OPENMP
                                #pragma omp for schedule(static)
                                #endif
                                for
                                (
                                    label activeI = bBegin;
                                    activeI < bEnd;
                                    ++activeI
                                )
                                {
                                    const label celli =
                                        activeCellsPtr
                                      ? (*activeCellsPtr)[activeI]
                                      : activeI;
                                    const label pBegin =
                                        (*occupancyCellOffsetsPtr)[celli];
                                    const label pEnd =
                                        (*occupancyCellOffsetsPtr)[celli + 1];
                                    for (label pi = pBegin; pi < pEnd; ++pi)
                                    {
                                        const dsmcParcel& p =
                                            *(*occupancyOrderedParcelsPtr)[pi];
                                        if (!p.isFree())
                                        {
                                            continue;
                                        }
                                        ExtractRecB rec;
                                        rec.typeId = p.typeId();
                                        rec.cell = celli;
                                        rec.U[0] = p.U().x();
                                        rec.U[1] = p.U().y();
                                        rec.U[2] = p.U().z();
                                        rec.ERot = p.ERot();
                                        rec.nVib = p.vibLevel().size();
                                        rec.vib = p.decodedVibLevels();
                                        if
                                        (
                                            bufPtr->size() <= label(pAcc)
                                        )
                                        {
                                            bufPtr->append(rec);
                                        }
                                        else
                                        {
                                            (*bufPtr)[pAcc] = rec;
                                        }
                                        ++pAcc;
                                    }
                                }
                                // omp for 隐式屏障：全员打包完成
                                return wallSeconds(e0, wallClockNow());
                            };

                            scalar ak = 0.0;
                            scalar ek = 0.0;
                            scalar ck = 0.0;
                            if (accumFirst)
                            {
                                ak = runAccumulate();
                                const auto e0 = wallClockNow();
                                ek = runExtract();
                                // checksum：有效长度 60B（不含 pad）
                                const auto c0 = wallClockNow();
                                // H9: shared, padding-free, empty-safe
                                // checksum (see dsmcExtractChecksum).
                                xLoc ^= dsmcExtractChecksum(*bufPtr);
                                ck = wallSeconds(c0, wallClockNow());
                                (void)e0;
                            }
                            else
                            {
                                const auto e0 = wallClockNow();
                                ek = runExtract();
                                const auto c0 = wallClockNow();
                                // H9: shared, padding-free, empty-safe
                                // checksum (see dsmcExtractChecksum).
                                xLoc ^= dsmcExtractChecksum(*bufPtr);
                                ck = wallSeconds(c0, wallClockNow());
                                ak = runAccumulate();
                            }

                            // 块签名（计时外）：cell 清单 hash + epoch
                            uint64_t cellHash = 1469598103934665603ULL;
                            for
                            (
                                label activeI = bBegin;
                                activeI < bEnd;
                                ++activeI
                            )
                            {
                                const label celli =
                                    activeCellsPtr
                                  ? (*activeCellsPtr)[activeI]
                                  : activeI;
                                cellHash ^=
                                    (uint64_t(label(celli)) & 0xffffffffULL)
                                  * 1099511628211ULL;
                                cellHash ^= (cellHash >> 17);
                            }

                            label totB = 0;
                            // 交叉验证（计时外）：复制累加 vs 实际缓存
                            label cacheMismatch = 0;
                            for
                            (
                                label activeI = bBegin;
                                activeI < bEnd;
                                ++activeI
                            )
                            {
                                const label celli =
                                    activeCellsPtr
                                  ? (*activeCellsPtr)[activeI]
                                  : activeI;
                                const label pBegin =
                                    (*occupancyCellOffsetsPtr)[celli];
                                const label pEnd =
                                    (*occupancyCellOffsetsPtr)[celli + 1];
                                for (label pi = pBegin; pi < pEnd; ++pi)
                                {
                                    const dsmcParcel& p =
                                        *(*occupancyOrderedParcelsPtr)[pi];
                                    if (!p.isFree())
                                    {
                                        continue;
                                    }
                                    const label typeId = p.typeId();
                                    totB += 1;
                                    // dsmcN cache 数组由实际 build 填充；
                                    // 块内每 free parcel 应恰好 +1
                                    if
                                    (
                                        typeId < 0
                                     || typeId >= nTypes
                                     || dsmcN[typeId][celli] < 0.5
                                    )
                                    {
                                        ++cacheMismatch;
                                    }
                                }
                            }
                            label cacheN = 0;
                            for
                            (
                                label activeI = bBegin;
                                activeI < bEnd;
                                ++activeI
                            )
                            {
                                const label celli =
                                    activeCellsPtr
                                  ? (*activeCellsPtr)[activeI]
                                  : activeI;
                                for (label t = 0; t < nTypes; ++t)
                                {
                                    cacheN += label(dsmcN[t][celli] + 0.5);
                                }
                            }

                            #ifdef _OPENMP
                            #pragma omp critical(sampleExMerge)
                            #endif
                            {
                                xsum ^= xLoc;
                                totParcels += pAcc;
                                blockParcels[b] += pAcc;
                                // pack_kernel = max over threads
                                // （omp for 隐式屏障已在计时终点）
                                blockPackKernel[b] =
                                    max(blockPackKernel[b], ek);
                                blockAccumScratch[b] =
                                    max(blockAccumScratch[b], ak);
                                blockChecksum[b] =
                                    max(blockChecksum[b], ck);
                                // pack_dispatch = 块内最晚完成
                                //（含 barrier/合并，不含 checksum）
                                blockPackDispatch[b] =
                                    max
                                    (
                                        blockPackDispatch[b],
                                        wallSeconds(eBlock0, wallClockNow())
                                    );
                                blockRepCount[b] =
                                    blockRepCount[b] + repCount;
                                blockEpoch[b] =
                                    cloud.replicatedMeshActive()
                                  ? label
                                    (
                                        cloud.replicatedMesh()
                                       .autoRebalanceCount()
                                    )
                                  : 0;
                                blockCellHash[b] =
                                    label(cellHash & 0x7fffffff);
                            }
                            if (cacheMismatch > 0 || lN < 0.0)
                            {
                                cacheMismatch += 0;  // 保留结构
                            }
                            (void)cacheN;
                            (void)totB;
                        }
                    }

                    int myR = 0;
                    MPI_Comm_rank(MPI_COMM_WORLD, &myR);
                    std::ofstream pos
                    (
                        "sampleOffloadBlocks-r" + std::to_string(myR)
                      + ".csv",
                        std::ios::app
                    );
                    pos << "run=" << jobId << " rank=" << myR
                        << " step=" << cloud.time().timeIndex()
                        << " blocks=" << probeBlocks
                        << " recSize=" << sizeof(ExtractRecB)
                        << " recordBytes=64 validBytes=60"
                        << " bufferPrepareWall=" << bufferPrepareWall
                        << " threads=" << nT
                        << " sched=static"
                        << " xsum=" << std::hex << xsum << std::dec
                        << "\n";
                    for (label b = 0; b < probeBlocks; ++b)
                    {
                        const label nB = blockParcels[b];
                        const double inputB = double(nB)*64.0
                          + double((nActive/probeBlocks)+1)*12.0;
                        const double outputB =
                            double((nActive/probeBlocks)+1)
                           *double(nTypes)*7.0*8.0;
                        pos << jobId << ',' << myR << ','
                            << cloud.time().timeIndex() << ','
                            << blockEpoch[b] << ',' << b << ','
                            << blockOrder[b] << ',' << nB << ','
                            << double(inputB) << ',' << outputB << ','
                            << bufferPrepareWall << ','
                            << blockPackKernel[b] << ','
                            << blockPackDispatch[b] << ','
                            << blockAccumScratch[b] << ','
                            << blockChecksum[b] << ",0,"
                            << nT << ",static,ok" << '\n';
                    }
                    if (myR == 0)
                    {
                        Info<< "SampleOffloadD2 step "
                            << cloud.time().timeIndex()
                            << ": probe written (" << probeBlocks
                            << " blocks)" << endl;
                    }
                }
            }

            if (!direct)
            {
                if (validate)
                {
                    validateNow();
                }

                built = true;
            }
        }
    };

    static dsmcVolSharedSampleCache sharedSampleCache_;

}


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

void dsmcVolFields::calculateWallUnitVectors()
{
    forAll(n_, patchi)
    {
        const polyPatch& pPatch = mesh_.boundaryMesh()[patchi];

        if (isA<wallPolyPatch>(pPatch))
        {
            const vectorField& fC = pPatch.faceCentres();

            forAll(n_[patchi], facei)
            {
                n_[patchi][facei] = pPatch.faceAreas()[facei]
                    /mag(pPatch.faceAreas()[facei]);

                //- Wall tangential unit vector. Use the direction between the
                // face centre and the first vertex in the list
                t1_[patchi][facei] = fC[facei]
                    - mesh_.points()[mesh_.faces()[pPatch.start() + facei][0]];
                t1_[patchi][facei] /= mag(t1_[patchi][facei]);

                //- Other tangential unit vector.  Rescaling in case face is not
                //  flat and n and t1 aren't perfectly orthogonal
                t2_[patchi][facei] = n_[patchi][facei]^t1_[patchi][facei];
                t2_[patchi][facei] /= mag(t2_[patchi][facei]);
            }
        }
    }
}


bool dsmcVolFields::outputFieldEnabled
(
    const word& fieldKey,
    const word& objectName,
    const bool defaultEnabled
) const
{
    if (!defaultEnabled)
    {
        return false;
    }

    if (!restrictOutputFields_)
    {
        return true;
    }

    if
    (
        outputFieldNames_.found("all")
     || outputFieldNames_.found(fieldKey)
     || outputFieldNames_.found(objectName)
    )
    {
        return true;
    }

    if
    (
        outputFieldNames_.found("basic")
     && (
            fieldKey == "dsmcN"
         || fieldKey == "dsmcNMean"
         || fieldKey == "rhoN"
         || fieldKey == "rhoM"
         || fieldKey == "p"
         || fieldKey == "Ttra"
         || fieldKey == "U"
         || fieldKey == "Ma"
        )
    )
    {
        return true;
    }

    if
    (
        outputFieldNames_.found("thermal")
     && (
            fieldKey == "Ttra"
         || fieldKey == "Trot"
         || fieldKey == "Tvib"
         || fieldKey == "Telec"
         || fieldKey == "Tov"
        )
    )
    {
        return true;
    }

    if
    (
        outputFieldNames_.found("wall")
     && (
            fieldKey == "wallHeatFlux"
         || fieldKey == "wallShearStress"
         || fieldKey == "fD"
         || fieldKey == "wallPressureCoefficient"
         || fieldKey == "wallHeatFluxCoefficient"
        )
    )
    {
        return true;
    }

    if
    (
        outputFieldNames_.found("transport")
     && (
            fieldKey == "mfp"
         || fieldKey == "mfpToDx"
         || fieldKey == "mct"
         || fieldKey == "mctToDt"
         || fieldKey == "SOFP"
        )
    )
    {
        return true;
    }

    if
    (
        outputFieldNames_.found("errors")
     && (
            fieldKey == "rhoMError"
         || fieldKey == "UError"
         || fieldKey == "TError"
         || fieldKey == "pError"
        )
    )
    {
        return true;
    }

    if
    (
        outputFieldNames_.found("heatFluxShearStress")
     && (
            fieldKey == "heatFluxVector"
         || fieldKey == "pressureTensor"
         || fieldKey == "shearStressTensor"
        )
    )
    {
        return true;
    }

    if
    (
        outputFieldNames_.found("classifications")
     && (
            fieldKey == "classIDistribution"
         || fieldKey == "classIIDistribution"
         || fieldKey == "classIIIDistribution"
        )
    )
    {
        return true;
    }

    return false;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

// Construct from components
dsmcVolFields::dsmcVolFields
(
    Time& t,
    const polyMesh& mesh,
    dsmcCloud& cloud,
    const dictionary& dict
)
:
    dsmcField(t, mesh, cloud, dict),
    propsDict_(dict.subDict(typeName + "Properties")),
    sampleInterval_(1),
    sampleCounter_(0),
    nTimeSteps_(0.0),
    mfpTref_(273.0),
    nMinParcelsTvib_(1),
    iMeanMinTvib_(0.01),
    fieldName_(propsDict_.lookup("fieldName")),
    speciesIds_(),
    typeIdToSpeciesIndex_(),
    Cp_(),
    Ch_(),
    // mem24 S1: the 31 per-cell cumulative arrays (dsmcNCum_ .. momentumCum_)
    // are default-constructed empty here; allocateCumArrays() creates them in
    // createField() once the replicated-mesh ownership is known (or at the
    // first sampling call when it is not known yet).
    boundaryCells_(),
    sampledBoundaryPatches_(),
    dsmcSpeciesEvibModCum_(),
    dsmcSpeciesEelecCum_(),
    dsmcNSpeciesCum_(),
    nSpeciesCum_(),
    dsmcMccSpeciesCum_(),
    speciesTvib_(),
    dsmcNGrndElecLvlSpeciesCum_(),
    dsmcN1stElecLvlSpeciesCum_(),
    speciesMfp_(),
    speciesMcr_(),
    rhoNBF_(),
    rhoMBF_(),
    linearKEBF_(),
    ErotBF_(),
    zetaRotBF_(),
    qBF_(),
    zetaVibBF_(),
    rhoNIntBF_(),
    rhoNElecBF_(),
    momentumBF_(),
    fDBF_(),
    speciesEvibBF_(),
    speciesEelecBF_(),
    speciesRhoNBF_(),
    speciesMccBF_(),
    speciesTvibBF_(),
    speciesZetaVibBF_(),
    speciesEvibModBF_(),
    n_(),
    t1_(),
    t2_(),
    openmpFieldSampling_(true),
    openmpFieldSamplingSchedule_("guided"),
    averagingAcrossManyRuns_(false),
    pruneUnusedCumArrays_(mesh_.time().controlDict().lookupOrDefault<bool>
        ("dsmcVolFieldsPruneUnusedCumArrays", true)),
    measureClassifications_(false),
    measureMeanFreePath_(false),
    measureErrors_(false),
    densityOnly_(false),
    measureHeatFluxShearStress_(false),
    writeRotationalTemperature_(false),
    writeVibrationalTemperature_(false),
    writeElectronicTemperature_(false),
    restrictOutputFields_(false),
    outputFieldNames_(),
    writeForceMoment_(false),
    forceMomentReferencePoint_(vector::zero),
    forceMomentWallPatchIds_(),
    forceMomentWallPatchIndices_(),
    writeForceMomentCoefficients_(false),
    writeWallPressureCoefficient_(false),
    forceMomentQInf_(0.0),
    forceMomentPInf_(0.0),
    forceMomentHeatFluxInf_(0.0),
    forceMomentReferenceArea_(0.0),
    forceMomentReferenceLength_(0.0),
    forceMomentDragDirection_(vector::zero),
    forceMomentLiftDirection_(vector::zero),
    forceMomentSideDirection_(vector::zero),
    forceMomentFreestreamSource_(word::null),
    forceMomentReferenceAreaDefinition_(word::null),
    forceMomentReferenceLengthDefinition_(word::null),
    forceMomentReferencePointAutomatic_(false),
    forceMomentAutomaticReferencePoint_(vector::zero),
    forceMomentReferenceGeometryDirection_(vector::zero),
    forceMomentReferenceGeometryCached_(false),
    profileSummaryEnabled_(false),
    profileDetailEnabled_(false),
    profileSampleAccumWallTime_(0.0),
    profileSharedCacheBuildWallTime_(0.0),
    profileSharedCacheAllocateWallTime_(0.0),
    profileSharedCacheResetWallTime_(0.0),
    profileSharedCacheParcelAccumWallTime_(0.0),
    profileSharedCacheBaseAccumWallTime_(0.0),
    profileSharedCacheVibAccumWallTime_(0.0),
    profileSharedCacheElectronicAccumWallTime_(0.0),
    profileSharedCacheClassAccumWallTime_(0.0),
    profileSharedCacheDetailSampleCells_(0),
    profileSharedCacheDetailSampleParcels_(0),
    profileFieldCombineWallTime_(0.0),
    profileCellReduceWallTime_(0.0),
    profileBoundaryAccumWallTime_(0.0),
    profileOutputSnapshotWallTime_(0.0),
    profileOutputReduceWallTime_(0.0),
    profileOutputComputeWallTime_(0.0),
    profileFieldWriteWallTime_(0.0),
    profileOutputResetWallTime_(0.0),
    profileOutputRestoreWallTime_(0.0),
    profileOutputTimeWallTime_(0.0),
    profileCalls_(0),
    finalProfilePrinted_(false),
    ownedBoundaryFaces_(),
    ownedBoundaryFacesOwnerVersion_(-1),
    ownedStorageActive_(false),
    ownedStorageOwnerVersion_(-1),
    toOwnedCell_(),
    sharedIndex_(nullptr),
    pendingResumeReadIn_(false),
    cumStorageAllocated_(false),
    cellWindowEnabled_(true),
    migrateAccumulatorsEnabled_(true),
    cellWindowStart_(),
    ownedCellsLayout_(),
    resumeCellSteps_(),
    windowDiag_(false),
    diagShadow_(),
    diagBase_(),
    diagBefore_(),
    diagStepSampled_(),
    diagDropped_(0.0),
    resumeInstanceValue_(0.0),
    resumeStartInstance_(),
    resumeUsedInstance_(),
    lazyOutputFields_(false),
    tovResident_(false)
{
    // memory_opt.md 27.5: live instances of this class (all of a run are
    // constructed together by dsmcFieldProperties before the first sample)
    ++sharedSampleCache_.nInstances;

    dsmcMemProfile::mark("dsmcVolFields ctor: member init list done (per-cell cumulative arrays NOT allocated yet)");

    const dictionary& controlDict = mesh_.time().controlDict();

    // outfields (memory_opt.md 27.4): default = output fields built only at
    // output steps; dsmcVolFieldsResidentOutputFields true restores the
    // pre-27.4 behaviour (all built in createField(), resident)
    lazyOutputFields_ =
        !controlDict.lookupOrDefault<bool>
         (
             "dsmcVolFieldsResidentOutputFields",
             false
         )
     && !functionsNeedResidentFields(mesh_.time());
    // cellwindow (memory_opt.md 27.10): per-cell averaging windows of the
    // owned accumulators (default); false restores the whole-window restart
    // at every owner change
    cellWindowEnabled_ =
        controlDict.lookupOrDefault<bool>("dsmcVolFieldsCellWindow", true);
    migrateAccumulatorsEnabled_ =
        controlDict.lookupOrDefault<bool>("dsmcVolFieldsMigrateAccumulators", true);
    windowDiag_ =
        controlDict.lookupOrDefault<bool>("dsmcVolFieldsWindowDiag", false);

    const bool globalProfileSummary =
        controlDict.lookupOrDefault<bool>("profileSummary", true);
    const bool globalProfileDetail =
        controlDict.lookupOrDefault<bool>("profileDetail", false);

    profileSummaryEnabled_ =
        controlDict.lookupOrDefault<bool>
        (
            "profilePostSummary",
            globalProfileSummary
        );
    profileDetailEnabled_ =
        controlDict.lookupOrDefault<bool>
        (
            "profilePostDetail",
            globalProfileDetail
        );
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

dsmcVolFields::~dsmcVolFields()
{
    --sharedSampleCache_.nInstances;
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

// ===========================================================================
// avgfix: averagingAcrossManyRuns resume state.
//
// Root file (every mode except owned mode): <time>/uniform/resumeSampling_<f>,
// full-mesh layout, dictionary format, written by writeOut() below.
//
// Owned mode (replicatedMesh true + replicatedMeshWriteMode processor): each
// rank writes its OWN file processor<rank>/<time>/uniform/resumeSampling_<f>
// in the owned layout (no expansion to the full mesh).  Streaming format:
//
//   FoamFile { ... class dictionary; ... }
//   layout owned;  fieldName <f>;  nGlobalCells <n>;  rank <r>;  nRanks <N>;
//   nTimeSteps <t>;  writeTime "<time>";  nOwnedCells <m>;
//   cells (<m global cell ids in array order>);
//   bfFaces (<per patch: owned patch-local face ids, ascending>);
//   <cell arrays, owned layout, same keys as the root file>
//   <boundary arrays, only the entries of the faces listed in bfFaces>
//
// The boundary arrays are full-patch-size on every rank and are SUM-reduced
// over the ranks at output time (every rank holds the global sums when
// writeOut() runs), so the file keeps each face once, at its owner.
// ===========================================================================

namespace
{

    //- Copy the entries of the cells this rank owns from a file array
    //  (indexed like the writer's cell list) to the owned-layout array
    struct OwnedLookup
    {
        const labelList& local;
        const dsmcOwnedCellIndex* shared;
        label size() const { return shared ? shared->nCells() : local.size(); }
        label operator[](label g) const { return shared ? shared->index(g) : local[g]; }
    };

    template<class Type>
    void scatterResumeCells
    (
        Field<Type>& dst,
        const Field<Type>& src,
        const labelList& fileCells,
        const OwnedLookup& toOwned
    )
    {
        if (src.size() != fileCells.size())
        {
            FatalErrorInFunction
                << "resume array has " << src.size() << " entries but the"
                << " file lists " << fileCells.size() << " cells"
                << exit(FatalError);
        }

        forAll(fileCells, i)
        {
            const label g = fileCells[i];
            if (g < 0 || g >= toOwned.size())
            {
                FatalErrorInFunction
                    << "global cell " << g << " in a resume file is outside"
                    << " the mesh (" << toOwned.size() << " cells)"
                    << exit(FatalError);
            }

            const label o = toOwned[g];
            if (o >= 0)
            {
                dst[o] = src[i];
            }
        }
    }

    template<class Type>
    void scatterResumeCells
    (
        List<Field<Type>>& dst,
        const List<Field<Type>>& src,
        const labelList& fileCells,
        const OwnedLookup& toOwned
    )
    {
        if (dst.size() != src.size())
        {
            FatalErrorInFunction
                << "resume file has " << src.size() << " per-species arrays,"
                << " the run has " << dst.size() << exit(FatalError);
        }

        forAll(src, i)
        {
            scatterResumeCells(dst[i], src[i], fileCells, toOwned);
        }
    }

    template<class Type>
    void scatterResumeCells
    (
        List<List<Field<Type>>>& dst,
        const List<List<Field<Type>>>& src,
        const labelList& fileCells,
        const OwnedLookup& toOwned
    )
    {
        if (dst.size() != src.size())
        {
            FatalErrorInFunction
                << "resume file has " << src.size() << " per-species arrays,"
                << " the run has " << dst.size() << exit(FatalError);
        }

        forAll(src, i)
        {
            scatterResumeCells(dst[i], src[i], fileCells, toOwned);
        }
    }


    //- Boundary arrays: keep, per patch, only the entries of the faces
    //  `faces[j]` (compact form used in the file)
    template<class Type>
    List<Field<Type>> compactResumeBF
    (
        const List<Field<Type>>& src,
        const List<labelList>& faces
    )
    {
        List<Field<Type>> out(src.size());
        forAll(src, j)
        {
            const labelList& fj = faces[j];
            out[j].setSize(fj.size());
            forAll(fj, i)
            {
                out[j][i] = src[j][fj[i]];
            }
        }
        return out;
    }

    template<class Type>
    List<List<Field<Type>>> compactResumeBF
    (
        const List<List<Field<Type>>>& src,
        const List<labelList>& faces
    )
    {
        List<List<Field<Type>>> out(src.size());
        forAll(src, i)
        {
            out[i] = compactResumeBF(src[i], faces);
        }
        return out;
    }

    template<class Type>
    List<List<List<Field<Type>>>> compactResumeBF
    (
        const List<List<List<Field<Type>>>>& src,
        const List<labelList>& faces
    )
    {
        List<List<List<Field<Type>>>> out(src.size());
        forAll(src, i)
        {
            out[i] = compactResumeBF(src[i], faces);
        }
        return out;
    }


    //- Add the compact file entries (patch j, face fileFaces[j][i]) of the
    //  faces this rank owns now to the full-patch-size destination
    template<class Type>
    void scatterResumeBF
    (
        List<Field<Type>>& dst,
        const List<Field<Type>>& src,
        const List<labelList>& fileFaces,
        const List<boolList>& ownedMask
    )
    {
        if
        (
            src.size() != fileFaces.size()
         || dst.size() != fileFaces.size()
        )
        {
            FatalErrorInFunction
                << "resume boundary array has " << src.size()
                << " patches, the face list " << fileFaces.size()
                << ", the run " << dst.size() << exit(FatalError);
        }

        forAll(src, j)
        {
            if (src[j].size() != fileFaces[j].size())
            {
                FatalErrorInFunction
                    << "resume boundary array of patch " << j << " has "
                    << src[j].size() << " entries, the face list "
                    << fileFaces[j].size() << exit(FatalError);
            }

            forAll(fileFaces[j], i)
            {
                const label f = fileFaces[j][i];
                if (f < 0 || f >= ownedMask[j].size())
                {
                    FatalErrorInFunction
                        << "face " << f << " of patch " << j
                        << " in a resume file is outside the patch ("
                        << ownedMask[j].size() << " faces)"
                        << exit(FatalError);
                }

                if (ownedMask[j][f])
                {
                    dst[j][f] += src[j][i];
                }
            }
        }
    }

    template<class Type>
    void scatterResumeBF
    (
        List<List<Field<Type>>>& dst,
        const List<List<Field<Type>>>& src,
        const List<labelList>& fileFaces,
        const List<boolList>& ownedMask
    )
    {
        if (dst.size() != src.size())
        {
            FatalErrorInFunction
                << "resume file has " << src.size() << " per-species boundary"
                << " arrays, the run has " << dst.size() << exit(FatalError);
        }

        forAll(src, i)
        {
            scatterResumeBF(dst[i], src[i], fileFaces, ownedMask);
        }
    }

    template<class Type>
    void scatterResumeBF
    (
        List<List<List<Field<Type>>>>& dst,
        const List<List<List<Field<Type>>>>& src,
        const List<labelList>& fileFaces,
        const List<boolList>& ownedMask
    )
    {
        if (dst.size() != src.size())
        {
            FatalErrorInFunction
                << "resume file has " << src.size() << " per-species boundary"
                << " arrays, the run has " << dst.size() << exit(FatalError);
        }

        forAll(src, i)
        {
            scatterResumeBF(dst[i], src[i], fileFaces, ownedMask);
        }
    }


    //- Zero every boundary entry of the faces that are not owned
    template<class Type>
    void maskResumeBF(List<Field<Type>>& l, const List<labelList>& owned)
    {
        forAll(l, j)
        {
            Field<Type> keep(owned[j].size());
            forAll(owned[j], i)
            {
                keep[i] = l[j][owned[j][i]];
            }
            l[j] = pTraits<Type>::zero;
            forAll(owned[j], i)
            {
                l[j][owned[j][i]] = keep[i];
            }
        }
    }

    template<class Type>
    void maskResumeBF(List<List<Field<Type>>>& l, const List<labelList>& owned)
    {
        forAll(l, i)
        {
            maskResumeBF(l[i], owned);
        }
    }

    template<class Type>
    void maskResumeBF
    (
        List<List<List<Field<Type>>>>& l,
        const List<labelList>& owned
    )
    {
        forAll(l, i)
        {
            maskResumeBF(l[i], owned);
        }
    }


    // ---- visitors -------------------------------------------------------

    //- Stream one cell array as a keyword entry
    struct ResumeWriteCellOp
    {
        Ostream& os;

        explicit ResumeWriteCellOp(Ostream& o) : os(o) {}

        template<class T>
        void put(const char* key, const T& v)
        {
            os.writeKeyword(key) << v;
            os.endEntry();
        }

        void operator()(const char* key, scalarField& f) { put(key, f); }
        void operator()(const char* key, vectorField& f) { put(key, f); }
        void operator()(const char* key, List<scalarField>& l) { put(key, l); }
        void operator()(const char* key, List<List<scalarField>>& l)
        {
            put(key, l);
        }
    };

    //- Stream one boundary array in compact form (owned faces only)
    struct ResumeWriteBFOp
    {
        Ostream& os;
        const List<labelList>& faces;

        ResumeWriteBFOp(Ostream& o, const List<labelList>& f)
        :
            os(o),
            faces(f)
        {}

        template<class T>
        void put(const char* key, const T& v)
        {
            os.writeKeyword(key) << v;
            os.endEntry();
        }

        void operator()(const char* key, List<scalarField>& l)
        {
            put(key, compactResumeBF(l, faces));
        }
        void operator()(const char* key, List<vectorField>& l)
        {
            put(key, compactResumeBF(l, faces));
        }
        void operator()(const char* key, List<List<scalarField>>& l)
        {
            put(key, compactResumeBF(l, faces));
        }
        void operator()(const char* key, List<List<List<scalarField>>>& l)
        {
            put(key, compactResumeBF(l, faces));
        }
    };

    //- Read the value of the entry `key` into the cell array `name`
    //  (direct: file layout == current owned layout; else gather)
    struct ResumeReadCellOp
    {
        const word& key;
        Istream& is;
        const bool direct;
        const labelList& fileCells;
        const OwnedLookup& toOwned;
        const label nOwned;
        bool& matched;

        ResumeReadCellOp
        (
            const word& k,
            Istream& i,
            const bool d,
            const labelList& fc,
            const OwnedLookup& to,
            const label n,
            bool& m
        )
        :
            key(k), is(i), direct(d), fileCells(fc), toOwned(to), nOwned(n),
            matched(m)
        {}

        template<class T>
        void check(const Field<T>& f) const
        {
            if (f.size() != nOwned)
            {
                FatalIOErrorInFunction(is)
                    << "entry " << key << " has " << f.size()
                    << " values, this rank owns " << nOwned << " cells"
                    << exit(FatalIOError);
            }
        }

        template<class T>
        void get(const char* name, Field<T>& dst)
        {
            if (key != name) return;
            matched = true;
            if (direct)
            {
                is >> dst;
                check(dst);
            }
            else
            {
                Field<T> tmp;
                is >> tmp;
                scatterResumeCells(dst, tmp, fileCells, toOwned);
            }
        }

        template<class T>
        void getList(const char* name, List<Field<T>>& dst)
        {
            if (key != name) return;
            matched = true;
            if (direct)
            {
                is >> dst;
                forAll(dst, i) check(dst[i]);
            }
            else
            {
                List<Field<T>> tmp;
                is >> tmp;
                scatterResumeCells(dst, tmp, fileCells, toOwned);
            }
        }

        void operator()(const char* name, scalarField& f) { get(name, f); }
        void operator()(const char* name, vectorField& f) { get(name, f); }
        void operator()(const char* name, List<scalarField>& l)
        {
            getList(name, l);
        }
        void operator()(const char* name, List<List<scalarField>>& l)
        {
            if (key != name) return;
            matched = true;
            if (direct)
            {
                is >> l;
                forAll(l, i) forAll(l[i], m) check(l[i][m]);
            }
            else
            {
                List<List<scalarField>> tmp;
                is >> tmp;
                scatterResumeCells(l, tmp, fileCells, toOwned);
            }
        }
    };

    //- Read the value of the entry `key` into the boundary array `name`
    struct ResumeReadBFOp
    {
        const word& key;
        Istream& is;
        const List<labelList>& fileFaces;
        const List<boolList>& ownedMask;
        bool& matched;

        ResumeReadBFOp
        (
            const word& k,
            Istream& i,
            const List<labelList>& ff,
            const List<boolList>& om,
            bool& m
        )
        :
            key(k), is(i), fileFaces(ff), ownedMask(om), matched(m)
        {}

        template<class L>
        void get(const char* name, L& dst)
        {
            if (key != name) return;
            matched = true;
            L tmp;
            is >> tmp;
            scatterResumeBF(dst, tmp, fileFaces, ownedMask);
        }

        void operator()(const char* name, List<scalarField>& l)
        {
            get(name, l);
        }
        void operator()(const char* name, List<vectorField>& l)
        {
            get(name, l);
        }
        void operator()(const char* name, List<List<scalarField>>& l)
        {
            get(name, l);
        }
        void operator()(const char* name, List<List<List<scalarField>>>& l)
        {
            get(name, l);
        }
    };

    //- Zero the entries of the cells this rank does not own (full layout)
    struct ResumeMaskCellOp
    {
        const dsmcReplicatedMesh& rm;
        const label nCells;

        ResumeMaskCellOp(const dsmcReplicatedMesh& r, const label n)
        :
            rm(r),
            nCells(n)
        {}

        template<class Type>
        void maskField(Field<Type>& f) const
        {
            forAll(f, i)
            {
                if (i >= nCells || !rm.isMyCell(i))
                {
                    f[i] = pTraits<Type>::zero;
                }
            }
        }

        void operator()(const char*, scalarField& f) { maskField(f); }
        void operator()(const char*, vectorField& f) { maskField(f); }
        void operator()(const char*, List<scalarField>& l)
        {
            forAll(l, i) maskField(l[i]);
        }
        void operator()(const char*, List<List<scalarField>>& l)
        {
            forAll(l, i) forAll(l[i], m) maskField(l[i][m]);
        }
    };

    struct ResumeMaskBFOp
    {
        const List<labelList>& owned;

        explicit ResumeMaskBFOp(const List<labelList>& o) : owned(o) {}

        void operator()(const char*, List<scalarField>& l)
        {
            maskResumeBF(l, owned);
        }
        void operator()(const char*, List<vectorField>& l)
        {
            maskResumeBF(l, owned);
        }
        void operator()(const char*, List<List<scalarField>>& l)
        {
            maskResumeBF(l, owned);
        }
        void operator()(const char*, List<List<List<scalarField>>>& l)
        {
            maskResumeBF(l, owned);
        }
    };


    //- cellwindow: re-allocate a per-cell array with n entries; the entries
    //  of the cells that stay (keepOld[new index] = old index >= 0) are
    //  copied from the old array, the others are zero
    struct ResumeRemapCellOp
    {
        const labelList& keepOld;
        const label n;

        ResumeRemapCellOp(const labelList& k, const label nn)
        :
            keepOld(k),
            n(nn)
        {}

        template<class Type>
        void remap(Field<Type>& f) const
        {
            Field<Type> old;
            old.transfer(f);
            f.setSize(n, pTraits<Type>::zero);
            forAll(keepOld, i)
            {
                const label o = keepOld[i];
                if (o >= 0)
                {
                    f[i] = old[o];
                }
            }
            old.clear();
        }

        void operator()(const char*, scalarField& f) { remap(f); }
        void operator()(const char*, vectorField& f) { remap(f); }
        void operator()(const char*, List<scalarField>& l)
        {
            forAll(l, i) remap(l[i]);
        }
        void operator()(const char*, List<List<scalarField>>& l)
        {
            forAll(l, i) forAll(l[i], m) remap(l[i][m]);
        }
    };



    // Counts/displacements for the same routes, in MPI datatype units.
    struct CellMigrationPlan
    {
        std::vector<int> sendCounts, recvCounts, sendDispls, recvDispls;
        std::vector<int> sendCounts3, recvCounts3, sendDispls3, recvDispls3;
        std::vector<label> sendOldIdx, recvNewIdx;

        static int offsets(const std::vector<int>& counts, std::vector<int>& displs)
        {
            int total = 0;
            displs.resize(counts.size());
            for (size_t i = 0; i < counts.size(); ++i)
            {
                if (counts[i] < 0 || counts[i] > INT_MAX/3 - total)
                {
                    FatalErrorInFunction << "MPI migration count exceeds INT_MAX/3"
                        << exit(FatalError);
                }
                displs[i] = total;
                total += counts[i];
            }
            return total;
        }

        static std::vector<int> triples(std::vector<int> counts)
        {
            for (int& n : counts) n *= 3;
            return counts;
        }

        CellMigrationPlan
        (
            const dsmcReplicatedMesh& mesh, const labelList& oldCells,
            const OwnedLookup& toOwned, const labelList& keepOld, const label nKept
        )
        :
            sendCounts(mesh.nProcs(), 0), recvCounts(mesh.nProcs(), 0)
        {
            const labelList& owners = mesh.cellOwner();
            const label rank = mesh.myRank();
            forAll(oldCells, o)
            {
                const label d = owners[oldCells[o]];
                if (d != rank) ++sendCounts[d];
            }
            MPI_Alltoall(sendCounts.data(), 1, MPI_INT, recvCounts.data(),
                1, MPI_INT, MPI_COMM_WORLD);
            const int ns = offsets(sendCounts, sendDispls);
            const int nr = offsets(recvCounts, recvDispls);
            sendCounts3 = triples(sendCounts);
            recvCounts3 = triples(recvCounts);
            sendDispls3 = triples(sendDispls);
            recvDispls3 = triples(recvDispls);
            if (nr != keepOld.size() - nKept)
            {
                FatalErrorInFunction << "Expected " << keepOld.size() - nKept
                    << " arriving cells, received " << nr << exit(FatalError);
            }
            std::vector<int> cursor(sendDispls);
            std::vector<label> outgoing(ns), incoming(nr);
            sendOldIdx.resize(ns);
            recvNewIdx.resize(nr);
            forAll(oldCells, o)
            {
                const label g = oldCells[o], d = owners[g];
                if (d != rank)
                {
                    const int k = cursor[d]++;
                    outgoing[k] = g;
                    sendOldIdx[k] = o;
                }
            }
            static_assert(sizeof(label) == sizeof(int) || sizeof(label) == sizeof(long long),
                "unsupported MPI label size");
            const MPI_Datatype lt = sizeof(label) == sizeof(int) ? MPI_INT : MPI_LONG_LONG;
            static label emptySend, emptyRecv;
            MPI_Alltoallv(ns ? outgoing.data() : &emptySend, sendCounts.data(), sendDispls.data(), lt,
                nr ? incoming.data() : &emptyRecv, recvCounts.data(), recvDispls.data(), lt, MPI_COMM_WORLD);
            std::vector<std::uint8_t> seen(keepOld.size(), 0);
            for (int k = 0; k < nr; ++k)
            {
                const label g = incoming[k];
                const label i = (g >= 0 && g < toOwned.size()) ? toOwned[g] : -1;
                if (i < 0 || i >= keepOld.size() || owners[g] != rank
                 || mesh.myCells()[i] != g || keepOld[i] >= 0 || seen[i])
                {
                    FatalErrorInFunction << "Invalid or duplicate arriving cell " << g
                        << " mapped to owned index " << i << exit(FatalError);
                }
                seen[i] = 1;
                recvNewIdx[k] = i;
            }
            forAll(keepOld, i)
            {
                if (keepOld[i] < 0 && !seen[i])
                {
                    FatalErrorInFunction << "Missing arriving cell at owned index "
                        << i << exit(FatalError);
                }
            }
        }
    };

    struct ResumeMigrateCellOp
    {
        const CellMigrationPlan& plan;
        const labelList& keepOld;
        const label oldCount;
        label arrays;
        std::vector<double> sendBuf, recvBuf;

        ResumeMigrateCellOp(const CellMigrationPlan& p, const labelList& keep, label n)
        : plan(p), keepOld(keep), oldCount(n), arrays(0) {}

        static void pack(double* b, scalar x) { *b = x; }
        static void unpack(const double* b, scalar& x) { x = *b; }
        static void pack(double* b, const vector& v)
        {
            for (int j = 0; j < 3; ++j) b[j] = v[j];
        }
        static void unpack(const double* b, vector& v)
        {
            for (int j = 0; j < 3; ++j) v[j] = b[j];
        }

        template<class Type>
        void migrate(const char* key, Field<Type>& f, const int width)
        {
            if (f.size() != oldCount)
            {
                FatalErrorInFunction << key << " has " << f.size()
                    << " entries, expected " << oldCount << exit(FatalError);
            }
            Field<Type> old;
            old.transfer(f);
            sendBuf.resize(width*plan.sendOldIdx.size());
            recvBuf.resize(width*plan.recvNewIdx.size());
            for (size_t k = 0; k < plan.sendOldIdx.size(); ++k)
            {
                pack(&sendBuf[width*k], old[plan.sendOldIdx[k]]);
            }
            f.setSize(keepOld.size(), pTraits<Type>::zero);
            forAll(keepOld, i)
            {
                if (keepOld[i] >= 0) f[i] = old[keepOld[i]];
            }
            old.clear();
            static double emptySend, emptyRecv;
            MPI_Alltoallv
            (
                sendBuf.empty() ? &emptySend : sendBuf.data(), (width == 1 ? plan.sendCounts : plan.sendCounts3).data(),
                (width == 1 ? plan.sendDispls : plan.sendDispls3).data(), MPI_DOUBLE,
                recvBuf.empty() ? &emptyRecv : recvBuf.data(), (width == 1 ? plan.recvCounts : plan.recvCounts3).data(),
                (width == 1 ? plan.recvDispls : plan.recvDispls3).data(), MPI_DOUBLE,
                MPI_COMM_WORLD
            );
            for (size_t k = 0; k < plan.recvNewIdx.size(); ++k)
            {
                unpack(&recvBuf[width*k], f[plan.recvNewIdx[k]]);
            }
            ++arrays;
        }
        void operator()(const char* key, scalarField& f) { migrate(key, f, 1); }
        void operator()(const char* key, vectorField& f) { migrate(key, f, 3); }
        void operator()(const char* key, List<scalarField>& l)
        {
            forAll(l, i) migrate(key, l[i], 1);
        }
        void operator()(const char* key, List<List<scalarField>>& l)
        {
            forAll(l, i) forAll(l[i], m) migrate(key, l[i][m], 1);
        }
    };

    // ---- checksums ------------------------------------------------------

    struct ResumeRow
    {
        const char* name;
        double sum;
        double wsum;
    };

    inline double resumeComp(const scalar v) { return v; }
    inline double resumeComp(const vector& v) { return v.x() + v.y() + v.z(); }

    //- Sum and (global cell + 1)-weighted sum of one per-cell array
    struct ResumeSumCellOp
    {
        const UList<label>* cells;   // owned layout: array index -> global
        std::vector<ResumeRow>& rows;

        ResumeSumCellOp(const UList<label>* c, std::vector<ResumeRow>& r)
        :
            cells(c),
            rows(r)
        {}

        template<class T>
        void accum(const Field<T>& f, double& s, double& w) const
        {
            forAll(f, i)
            {
                const double wt = double((cells ? (*cells)[i] : i) + 1);
                const double v = resumeComp(f[i]);
                s += v;
                w += v*wt;
            }
        }

        void operator()(const char* name, scalarField& f)
        {
            double s = 0, w = 0;
            accum(f, s, w);
            rows.push_back(ResumeRow{name, s, w});
        }
        void operator()(const char* name, vectorField& f)
        {
            double s = 0, w = 0;
            accum(f, s, w);
            rows.push_back(ResumeRow{name, s, w});
        }
        void operator()(const char* name, List<scalarField>& l)
        {
            double s = 0, w = 0;
            forAll(l, i) accum(l[i], s, w);
            rows.push_back(ResumeRow{name, s, w});
        }
        void operator()(const char* name, List<List<scalarField>>& l)
        {
            double s = 0, w = 0;
            forAll(l, i) forAll(l[i], m) accum(l[i][m], s, w);
            rows.push_back(ResumeRow{name, s, w});
        }
    };

    //- Sum and (patch+1)*(face+1)-weighted sum of one boundary array; owned
    //  layout: only the owned faces (each face once over the ranks)
    struct ResumeSumBFOp
    {
        const List<labelList>* owned;   // null: all faces
        std::vector<ResumeRow>& rows;

        ResumeSumBFOp(const List<labelList>* o, std::vector<ResumeRow>& r)
        :
            owned(o),
            rows(r)
        {}

        template<class T>
        void accum(const List<Field<T>>& l, double& s, double& w) const
        {
            forAll(l, j)
            {
                const label n = owned ? (*owned)[j].size() : l[j].size();
                for (label i = 0; i < n; ++i)
                {
                    const label f = owned ? (*owned)[j][i] : i;
                    const double v = resumeComp(l[j][f]);
                    s += v;
                    w += v*double((j + 1)*(f + 1));
                }
            }
        }

        template<class T>
        void accum(const List<List<Field<T>>>& l, double& s, double& w) const
        {
            forAll(l, i) accum(l[i], s, w);
        }

        template<class T>
        void accum
        (
            const List<List<List<Field<T>>>>& l,
            double& s,
            double& w
        ) const
        {
            forAll(l, i) accum(l[i], s, w);
        }

        template<class L>
        void put(const char* name, const L& l)
        {
            double s = 0, w = 0;
            accum(l, s, w);
            rows.push_back(ResumeRow{name, s, w});
        }

        void operator()(const char* n, List<scalarField>& l) { put(n, l); }
        void operator()(const char* n, List<vectorField>& l) { put(n, l); }
        void operator()(const char* n, List<List<scalarField>>& l)
        {
            put(n, l);
        }
        void operator()(const char* n, List<List<List<scalarField>>>& l)
        {
            put(n, l);
        }
    };


    // ---- token-level helpers for the streaming reader -------------------

    void expectResumeEndStatement(Istream& is, const word& key)
    {
        token t(is);
        if (!(t.isPunctuation() && t.pToken() == token::END_STATEMENT))
        {
            FatalIOErrorInFunction(is)
                << "entry " << key << " is not terminated by ';'"
                << exit(FatalIOError);
        }
    }

    struct ResumeReadRootCellOp
    {
        const dictionary& dict;
        bool required;

        template<class T>
        void operator()(const char* key, T& field) const
        {
            if (!dict.readIfPresent(key, field) && required)
            {
                FatalIOErrorInFunction(dict) << "missing active per-cell entry "
                    << key << exit(FatalIOError);
            }
        }
    };

    struct ResumeWriteRootCellOp
    {
        dictionary& dict;

        template<class T>
        void operator()(const char* key, const T& field) const
        {
            dict.add(key, field);
        }
    };

    struct ResumeRequireCellKey
    {
        const HashSet<word>& seen;
        Istream& is;

        template<class T>
        void operator()(const char* key, const T&) const
        {
            if (!seen.found(key))
            {
                FatalIOErrorInFunction(is) << "missing active per-cell entry "
                    << key << exit(FatalIOError);
            }
        }
    };

    bool knownOptionalCellKey(const word& key)
    {
        static const char* const keys[] =
        {
            "dsmcSpeciesEelecCum",
            "dsmcNGrndElecLvlSpeciesCum",
            "dsmcN1stElecLvlSpeciesCum",
            "dsmcNElecLvlCum",
            "dsmcMccSpeciesCum",
            "dsmcMomentumCum",
            "dsmcLinearKECum",
            "dsmcMCum",
            "dsmcMuuCum",
            "dsmcMuvCum",
            "dsmcMuwCum",
            "dsmcMvvCum",
            "dsmcMvwCum",
            "dsmcMwwCum",
            "dsmcMccCum",
            "dsmcMccuCum",
            "dsmcMccvCum",
            "dsmcMccwCum",
            "dsmcEuCum",
            "dsmcEvCum",
            "dsmcEwCum",
            "dsmcECum",
            "dsmcNClassICum",
            "dsmcNClassIICum",
            "dsmcNClassIIICum",
            "collisionSeparation",
            "dsmcNCollsCum",
        };
        for (const char* known : keys)
        {
            if (key == known) return true;
        }
        return false;
    }

    //- Skip the value of an entry up to and including its ';'
    void skipResumeEntry(IFstream& is, const word& key)
    {
        // Binary Field payloads may contain delimiters or arbitrary bytes.
        // Consume their declared length without allocating the inactive array.
        if (is.format() == IOstream::BINARY && knownOptionalCellKey(key))
        {
            const bool perSpecies =
                key == "dsmcSpeciesEelecCum" || key == "dsmcMccSpeciesCum"
             || key == "dsmcNGrndElecLvlSpeciesCum" || key == "dsmcN1stElecLvlSpeciesCum";
            label fields = 1;
            if (perSpecies)
            {
                is >> fields;
                is.readBegin("per-species fields");
            }
            const label width = key == "dsmcMomentumCum" ? sizeof(vector) : sizeof(scalar);
            for (label i = 0; i < fields; ++i)
            {
                label size;
                is >> size;
                if (size < 0)
                {
                    FatalIOErrorInFunction(is) << "invalid field size in " << key << exit(FatalIOError);
                }
                if (size)
                {
                    const std::streamsize bytes = std::streamsize(size)*width;
                    is.readBegin("binary field");
                    is.stdStream().ignore(bytes);
                    if (is.stdStream().gcount() != bytes)
                    {
                        FatalIOErrorInFunction(is) << "short field in " << key << exit(FatalIOError);
                    }
                    is.readEnd("binary field");
                }
            }
            if (perSpecies) is.readEnd("per-species fields");
            expectResumeEndStatement(is, key);
            return;
        }
        label depth = 0;
        while (true)
        {
            token t(is);
            if (!t.good())
            {
                FatalIOErrorInFunction(is)
                    << "end of file inside entry " << key
                    << exit(FatalIOError);
            }

            if (t.isPunctuation())
            {
                const token::punctuationToken p = t.pToken();
                if
                (
                    p == token::BEGIN_LIST
                 || p == token::BEGIN_BLOCK
                 || p == token::BEGIN_SQR
                )
                {
                    ++depth;
                }
                else if
                (
                    p == token::END_LIST
                 || p == token::END_BLOCK
                 || p == token::END_SQR
                )
                {
                    --depth;
                }
                else if (p == token::END_STATEMENT && depth <= 0)
                {
                    return;
                }
            }
        }
    }

} // anonymous namespace


template<class Op>
void dsmcVolFields::visitResumeCellArrays(Op& op)
{
    // The set and the keys are those of the root resume file (writeOut()).
    op("dsmcNCum", dsmcNCum_);
    if (allocateHeatFluxCumArrays())
    {
        op("dsmcMCum", dsmcMCum_);
    }

    if (keepDeadCumArrays())
    {
        op("dsmcLinearKECum", dsmcLinearKECum_);
        op("dsmcMomentumCum", dsmcMomentumCum_);
    }
    op("dsmcErotCum", dsmcErotCum_);
    op("dsmcZetaRotCum", dsmcZetaRotCum_);
    if (keepDeadCumArrays())
    {
        op("dsmcSpeciesEelecCum", dsmcSpeciesEelecCum_);
    }
    op("dsmcNSpeciesCum", dsmcNSpeciesCum_);
    if (keepDeadCumArrays())
    {
        op("dsmcMccSpeciesCum", dsmcMccSpeciesCum_);
    }
    if (allocateHeatFluxCumArrays())
    {
        op("dsmcMuuCum", dsmcMuuCum_);
        op("dsmcMuvCum", dsmcMuvCum_);
        op("dsmcMuwCum", dsmcMuwCum_);
        op("dsmcMvvCum", dsmcMvvCum_);
        op("dsmcMvwCum", dsmcMvwCum_);
        op("dsmcMwwCum", dsmcMwwCum_);
        op("dsmcMccCum", dsmcMccCum_);
        op("dsmcMccuCum", dsmcMccuCum_);
        op("dsmcMccvCum", dsmcMccvCum_);
        op("dsmcMccwCum", dsmcMccwCum_);
        op("dsmcEuCum", dsmcEuCum_);
        op("dsmcEvCum", dsmcEvCum_);
        op("dsmcEwCum", dsmcEwCum_);
        op("dsmcECum", dsmcECum_);
    }
    if (keepDeadCumArrays())
    {
        op("dsmcNElecLvlCum", dsmcNElecLvlCum_);
        op("dsmcNGrndElecLvlSpeciesCum", dsmcNGrndElecLvlSpeciesCum_);
        op("dsmcN1stElecLvlSpeciesCum", dsmcN1stElecLvlSpeciesCum_);
    }
    if (measureClassifications_)
    {
        op("dsmcNClassICum", dsmcNClassICum_);
        op("dsmcNClassIICum", dsmcNClassIICum_);
        op("dsmcNClassIIICum", dsmcNClassIIICum_);
    }
    op("dsmcSpeciesEvibModCum", dsmcSpeciesEvibModCum_);
    if (allocateMeanFreePathCumArrays())
    {
        op("dsmcNCollsCum", dsmcNCollsCum_);
    }

    op("nCum", nCum_);
    op("mCum", mCum_);
    op("nSpeciesCum", nSpeciesCum_);
    op("momentumCum", momentumCum_);
    op("linearKECum", linearKECum_);
    if (allocateMeanFreePathCumArrays())
    {
        op("collisionSeparation", collisionSeparation_);
    }
}


template<class Op>
void dsmcVolFields::visitResumeBoundaryArrays(Op& op)
{
    op("rhoNBF", rhoNBF_);
    op("rhoMBF", rhoMBF_);
    op("linearKEBF", linearKEBF_);
    op("momentumBF", momentumBF_);
    op("ErotBF", ErotBF_);
    op("zetaRotBF", zetaRotBF_);
    op("rhoNIntBF", rhoNIntBF_);
    op("rhoNElecBF", rhoNElecBF_);
    op("qBF", qBF_);
    op("fDBF", fDBF_);
    op("speciesRhoNBF", speciesRhoNBF_);
    op("speciesEvibBF", speciesEvibBF_);
    op("speciesEelecBF", speciesEelecBF_);
    op("speciesMccBF", speciesMccBF_);
    op("speciesEvibModBF", speciesEvibModBF_);
}


fileName dsmcVolFields::resumeOwnedDir
(
    const label rank,
    const word& instance
) const
{
    return
        time_.time().path()
       /fileName(word("processor") + Foam::name(rank))
       /fileName(instance)
       /fileName("uniform");
}


word dsmcVolFields::findResumeInstance(const label rank) const
{
    const fileName procDir =
        time_.time().path()/fileName(word("processor") + Foam::name(rank));

    if (!isDir(procDir))
    {
        return word::null;
    }

    const word leaf("resumeSampling_" + fieldName_);
    const word nowName = time_.time().timeName();
    const scalar nowValue = time_.time().value();
    const instantList times =
        Time::findTimes(procDir, time_.time().constant());

    // latest time directory not later than the current time (the same rule
    // as the root file: a restart looks in the time it restarted from)
    for (label i = times.size() - 1; i >= 0; --i)
    {
        if (times[i].name() != nowName && !(times[i].value() < nowValue))
        {
            continue;
        }

        if (isFile(procDir/fileName(times[i].name())/"uniform"/leaf))
        {
            return times[i].name();
        }
    }

    return word::null;
}


bool dsmcVolFields::loadResumeFile
(
    const fileName& path,
    const bool tryDirect,
    const List<boolList>& ownedFaceMask,
    labelList& cellFound,
    List<labelList>& faceFound,
    scalar& fileNTimeSteps,
    label& fileRank,
    label& fileNRanks
)
{
    const dsmcReplicatedMesh& replMesh = cloud_.replicatedMesh();
    const UList<label>& myCells = replMesh.myCells();

    IFstream is(path);
    if (!is.good())
    {
        FatalErrorInFunction
            << "cannot open the per-rank resume file " << path
            << exit(FatalError);
    }

    IOobject headerIO
    (
        "resumeSampling_" + fieldName_,
        time_.time().timeName(),
        "uniform",
        time_.time(),
        IOobject::NO_READ,
        IOobject::NO_WRITE,
        false
    );
    if (!headerIO.readHeader(is))
    {
        FatalIOErrorInFunction(is)
            << "no FoamFile header in " << path << exit(FatalIOError);
    }

    word layout;
    HashSet<word> seenCellKeys;
    label nGlobal = -1;
    label rank = -1;
    label nRanks = -1;
    label nOwnedCells = -1;
    scalar nT = -1;
    labelList cells;
    List<labelList> bfFaces;
    scalarField fileCellSteps;
    bool haveCells = false;
    bool haveBf = false;
    bool haveSteps = false;
    bool decided = false;
    bool direct = false;

    auto decide = [&]() -> bool
    {
        const bool cellWindow = layout == "ownedCellWindow" || layout == "ownedCellWindowPruned";
        if (!cellWindow && layout != "owned" && layout != "ownedPruned")
        {
            FatalIOErrorInFunction(is)
                << "unknown owned checkpoint layout " << layout << " in "
                << path << exit(FatalIOError);
        }
        if (cellWindow && !haveSteps)
        {
            FatalIOErrorInFunction(is)
                << "ownedCellWindow requires cellSteps in " << path
                << exit(FatalIOError);
        }
        if (cellWindow && !cellWindowEnabled_)
        {
            FatalIOErrorInFunction(is) << layout << " requires dsmcVolFieldsCellWindow in "
                << path << exit(FatalIOError);
        }
        if (nGlobal != mesh_.nCells())
        {
            FatalIOErrorInFunction(is)
                << "file is for a mesh of " << nGlobal << " cells, this mesh"
                << " has " << mesh_.nCells() << " (" << path << ")"
                << exit(FatalIOError);
        }
        if (!haveCells || !haveBf || rank < 0 || nRanks <= 0 || nT < 0)
        {
            FatalIOErrorInFunction(is)
                << "header entries layout/nGlobalCells/rank/nRanks/"
                << "nTimeSteps/cells/bfFaces must precede the arrays in "
                << path << exit(FatalIOError);
        }
        if (nOwnedCells >= 0 && nOwnedCells != cells.size())
        {
            FatalIOErrorInFunction(is)
                << "nOwnedCells " << nOwnedCells << " != size of cells "
                << cells.size() << " in " << path << exit(FatalIOError);
        }
        if (bfFaces.size() != ownedBoundaryFaces_.size())
        {
            FatalIOErrorInFunction(is)
                << "bfFaces has " << bfFaces.size() << " patches, the mesh "
                << ownedBoundaryFaces_.size() << " (" << path << ")"
                << exit(FatalIOError);
        }

        if (tryDirect)
        {
            bool same =
                rank == replMesh.myRank()
             && nRanks == replMesh.nProcs()
             && cells.size() == myCells.size();
            if (same)
            {
                forAll(myCells, i)
                {
                    if (cells[i] != myCells[i])
                    {
                        same = false;
                        break;
                    }
                }
            }
            if (same)
            {
                forAll(bfFaces, j)
                {
                    if (bfFaces[j] != ownedBoundaryFaces_[j])
                    {
                        same = false;
                        break;
                    }
                }
            }
            if (!same)
            {
                return false;
            }
            direct = true;

            // cellwindow: per-cell step counts of this rank's own file (a
            // file without them has the uniform window nTimeSteps)
            if (haveSteps && fileCellSteps.size() != cells.size())
            {
                FatalIOErrorInFunction(is)
                    << "cellSteps has " << fileCellSteps.size()
                    << " entries, the file lists " << cells.size()
                    << " cells (" << path << ")" << exit(FatalIOError);
            }
            resumeCellSteps_.setSize(myCells.size());
            forAll(resumeCellSteps_, o)
            {
                resumeCellSteps_[o] = haveSteps ? fileCellSteps[o] : nT;
            }
        }
        else
        {
            if (haveSteps && fileCellSteps.size() != cells.size())
            {
                FatalIOErrorInFunction(is)
                    << "cellSteps has " << fileCellSteps.size()
                    << " entries, the file lists " << cells.size()
                    << " cells (" << path << ")" << exit(FatalIOError);
            }
            forAll(cells, i)
            {
                const label g = cells[i];
                if (g < 0 || g >= mesh_.nCells())
                {
                    FatalIOErrorInFunction(is)
                        << "global cell " << g << " is outside the mesh in "
                        << path << exit(FatalIOError);
                }
                const label o = toOwned(g);
                if (o >= 0)
                {
                    ++cellFound[o];
                    resumeCellSteps_[o] = haveSteps ? fileCellSteps[i] : nT;
                }
            }
            forAll(bfFaces, j)
            {
                forAll(bfFaces[j], i)
                {
                    const label f = bfFaces[j][i];
                    if (f < 0 || f >= ownedFaceMask[j].size())
                    {
                        FatalIOErrorInFunction(is)
                            << "face " << f << " of patch " << j
                            << " is outside the patch in " << path
                            << exit(FatalIOError);
                    }
                    if (ownedFaceMask[j][f])
                    {
                        ++faceFound[j][f];
                    }
                }
            }
        }

        decided = true;
        return true;
    };

    while (true)
    {
        token t(is);
        if (!t.good())
        {
            break;
        }
        if (!t.isWord())
        {
            FatalIOErrorInFunction(is)
                << "expected an entry keyword in " << path
                << exit(FatalIOError);
        }
        const word key(t.wordToken());

        if (key == "layout")
        {
            is >> layout;
        }
        else if (key == "fieldName")
        {
            word v;
            is >> v;
            if (v != fieldName_)
            {
                FatalIOErrorInFunction(is)
                    << "file is for field " << v << ", expected "
                    << fieldName_ << " (" << path << ")"
                    << exit(FatalIOError);
            }
        }
        else if (key == "nGlobalCells")
        {
            is >> nGlobal;
        }
        else if (key == "rank")
        {
            is >> rank;
        }
        else if (key == "nRanks")
        {
            is >> nRanks;
        }
        else if (key == "nOwnedCells")
        {
            is >> nOwnedCells;
        }
        else if (key == "nTimeSteps")
        {
            is >> nT;
        }
        else if (key == "writeTime")
        {
            string s;
            is >> s;
        }
        else if (key == "cells")
        {
            is >> cells;
            haveCells = true;
        }
        else if (key == "bfFaces")
        {
            is >> bfFaces;
            haveBf = true;
        }
        else if (key == "cellSteps")
        {
            // cellwindow: per-cell step counts (owned layout, same order as
            // cells); written only when the window is not uniform
            if (decided)
            {
                FatalIOErrorInFunction(is)
                    << "cellSteps must precede the arrays in " << path
                    << exit(FatalIOError);
            }
            is >> fileCellSteps;
            haveSteps = true;
        }
        else
        {
            if (!decided && !decide())
            {
                return false;
            }

            bool matched = false;
            {
                ResumeReadCellOp cop
                (
                    key,
                    is,
                    direct,
                    cells,
                    OwnedLookup{toOwnedCell_, sharedIndex_},
                    myCells.size(),
                    matched
                );
                visitResumeCellArrays(cop);
                if (matched) seenCellKeys.insert(key);
            }
            if (!matched)
            {
                ResumeReadBFOp bop(key, is, bfFaces, ownedFaceMask, matched);
                visitResumeBoundaryArrays(bop);
            }

            if (!matched)
            {
                if (!knownOptionalCellKey(key))
                {
                    WarningInFunction
                        << "ignoring entry " << key << " in " << path << endl;
                }
                skipResumeEntry(is, key);
                continue;
            }
        }

        expectResumeEndStatement(is, key);
    }

    if (!decided && !decide())
    {
        return false;
    }

    ResumeRequireCellKey require = {seenCellKeys, is};
    visitResumeCellArrays(require);

    fileNTimeSteps = nT;
    fileRank = rank;
    fileNRanks = nRanks;

    return true;
}


bool dsmcVolFields::readResumeOwned(char& readPath)
{
    const dsmcReplicatedMesh& replMesh = cloud_.replicatedMesh();
    const UList<label>& myCells = replMesh.myCells();
    const label myRank = replMesh.myRank();
    const word leaf("resumeSampling_" + fieldName_);
    const bool forceGeneral =
        mesh_.time().controlDict().lookupOrDefault<bool>
        (
            "dsmcVolFieldsResumeForceGeneralRead",
            false
        );

    updateOwnedBoundaryFaces();

    word instance = findResumeInstance(myRank);
    const bool haveOwn = !instance.empty();

    // Per-rank files are used by every rank or by none: some rank having one
    // is enough, a rank without its own file then takes the general path.
    int anyOwn = haveOwn ? 1 : 0;
    MPI_Allreduce(MPI_IN_PLACE, &anyOwn, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    if (!anyOwn)
    {
        return false;
    }

    if (!haveOwn)
    {
        instance = findResumeInstance(0);
        if (instance.empty())
        {
            FatalErrorInFunction
                << "field " << fieldName_ << ": processor" << myRank
                << " has no per-rank resume file " << leaf << " and"
                << " processor0 has none either (some other rank has one)"
                << exit(FatalError);
        }
    }

    resumeInstanceValue_ = std::strtod(instance.c_str(), nullptr);
    resumeUsedInstance_ = instance;

    // avgfix: never pick up an older resume state silently
    if (instance != resumeStartInstance_ && Foam::dsmcIsPrintingRank())
    {
        WarningInFunction
            << "field " << fieldName_ << ": the per-rank resume files are"
            << " taken from time " << instance << ", not from the start time"
            << " of this run, " << resumeStartInstance_ << " (no per-rank"
            << " resume file there): the averaging window continues from the"
            << " older state." << endl;
    }

    const label nPatches = ownedBoundaryFaces_.size();
    List<boolList> ownedMask(nPatches);
    List<labelList> faceFound(nPatches);
    forAll(ownedMask, j)
    {
        const label n = mesh_.boundaryMesh()[j].size();
        ownedMask[j].setSize(n, false);
        faceFound[j].setSize(n, 0);
        forAll(ownedBoundaryFaces_[j], i)
        {
            ownedMask[j][ownedBoundaryFaces_[j][i]] = true;
        }
    }
    labelList cellFound(myCells.size(), 0);
    resumeCellSteps_.setSize(myCells.size());
    resumeCellSteps_ = -1.0;

    scalar nT = 0;
    label fRank = -1;
    label fNRanks = -1;
    label nWriters = 1;
    bool done = false;
    readPath = 'b';

    if (haveOwn && !forceGeneral)
    {
        done = loadResumeFile
        (
            resumeOwnedDir(myRank, instance)/leaf,
            true,
            ownedMask,
            cellFound,
            faceFound,
            nT,
            fRank,
            fNRanks
        );
        if (done)
        {
            readPath = 'a';
        }
    }

    if (!done)
    {
        scalar nT0 = 0;
        for (label r = 0; r < nWriters; ++r)
        {
            const fileName rp = resumeOwnedDir(r, instance)/leaf;
            if (!isFile(rp))
            {
                FatalErrorInFunction
                    << "field " << fieldName_ << ": per-rank resume file of"
                    << " writer " << r << " of " << nWriters << " is missing: "
                    << rp << exit(FatalError);
            }

            scalar ntR = 0;
            label rkR = -1;
            label nrR = -1;
            loadResumeFile
            (
                rp, false, ownedMask, cellFound, faceFound, ntR, rkR, nrR
            );

            if (rkR != r)
            {
                FatalErrorInFunction
                    << rp << " says it was written by rank " << rkR
                    << exit(FatalError);
            }
            if (r == 0)
            {
                nWriters = nrR;
                nT0 = ntR;
            }
            else
            {
                if (nrR != nWriters)
                {
                    FatalErrorInFunction
                        << rp << " says " << nrR << " writer ranks, the file"
                        << " of rank 0 says " << nWriters << exit(FatalError);
                }
                if (ntR != nT0)
                {
                    FatalErrorInFunction
                        << "inconsistent nTimeSteps: " << rp << " has " << ntR
                        << ", rank 0's file has " << nT0 << exit(FatalError);
                }
            }
        }

        forAll(cellFound, o)
        {
            if (cellFound[o] != 1)
            {
                FatalErrorInFunction
                    << "field " << fieldName_ << ": owned cell " << myCells[o]
                    << " was found " << cellFound[o] << " times in the "
                    << nWriters << " per-rank resume files at time "
                    << instance << " (must be exactly once)"
                    << exit(FatalError);
            }
        }
        forAll(ownedBoundaryFaces_, j)
        {
            forAll(ownedBoundaryFaces_[j], i)
            {
                const label f = ownedBoundaryFaces_[j][i];
                if (faceFound[j][f] != 1)
                {
                    FatalErrorInFunction
                        << "field " << fieldName_ << ": owned boundary face "
                        << f << " of patch " << j << " was found "
                        << faceFound[j][f] << " times in the per-rank resume"
                        << " files at time " << instance
                        << " (must be exactly once)" << exit(FatalError);
                }
            }
        }

        nT = nT0;
    }

    nTimeSteps_ = nT;

    // cellwindow: window of each owned cell = nTimeSteps - step count of the
    // cell (a file without counts: the whole nTimeSteps)
    {
        label nShort = 0;
        scalar minC = nT;
        forAll(resumeCellSteps_, o)
        {
            const scalar c = resumeCellSteps_[o];
            if (c < 0.0 || c > nT*(1.0 + 1e-12) + 1e-9)
            {
                FatalErrorInFunction
                    << "field " << fieldName_ << ": owned cell " << myCells[o]
                    << " has " << c << " averaging steps in the resume files"
                    << " at time " << instance << " (nTimeSteps " << nT << ")"
                    << exit(FatalError);
            }
            if (c < nT)
            {
                ++nShort;
                minC = (c < minC) ? c : minC;
            }
        }

        if (cellWindowEnabled_)
        {
            cellWindowStart_.setSize(myCells.size());
            forAll(resumeCellSteps_, o)
            {
                cellWindowStart_[o] = nT - resumeCellSteps_[o];
            }
        }
        else if (nShort > 0)
        {
            FatalErrorInFunction
                << "field " << fieldName_ << ": " << nShort << " owned cells"
                << " have fewer averaging steps than nTimeSteps " << nT
                << " in the resume files (min " << minC << "), but"
                << " dsmcVolFieldsCellWindow is false" << exit(FatalError);
        }
    }
    resumeCellSteps_.clear();

    return true;
}


void dsmcVolFields::maskCellsToOwned()
{
    ResumeMaskCellOp op(cloud_.replicatedMesh(), mesh_.nCells());
    visitResumeCellArrays(op);
}


void dsmcVolFields::maskBoundaryToOwnedFaces()
{
    updateOwnedBoundaryFaces();
    ResumeMaskBFOp op(ownedBoundaryFaces_);
    visitResumeBoundaryArrays(op);
}


void dsmcVolFields::writeOutOwned()
{
    updateOwnedBoundaryFaces();

    const auto wallStart = std::chrono::steady_clock::now();

    const dsmcReplicatedMesh& replMesh = cloud_.replicatedMesh();
    const UList<label>& myCells = replMesh.myCells();
    const word timeName = time_.time().timeName();
    const word leaf("resumeSampling_" + fieldName_);
    const fileName dir = resumeOwnedDir(replMesh.myRank(), timeName);

    int globalNonUniform = 0;
    forAll(cellWindowStart_, i)
    {
        if (cellWindowStart_[i] != 0.0)
        {
            globalNonUniform = 1;
            break;
        }
    }
    if (replMesh.nProcs() > 1)
    {
        MPI_Allreduce
        (
            MPI_IN_PLACE, &globalNonUniform, 1, MPI_INT, MPI_LOR, MPI_COMM_WORLD
        );
    }
    const word layout(
        globalNonUniform
      ? (pruneUnusedCumArrays_ ? "ownedCellWindowPruned" : "ownedCellWindow")
      : (pruneUnusedCumArrays_ ? "ownedPruned" : "owned")
    );

    if (!mkDir(dir))
    {
        FatalErrorInFunction
            << "cannot create " << dir << exit(FatalError);
    }

    const fileName path = dir/leaf;
    const Time& runTime = time_.time();

    IOobject headerIO
    (
        leaf,
        timeName,
        "uniform",
        runTime,
        IOobject::NO_READ,
        IOobject::NO_WRITE,
        false
    );

    {
        OFstream os
        (
            path,
            runTime.writeFormat(),
            runTime.writeVersion(),
            runTime.writeCompression()
        );
        if (!os.good())
        {
            FatalErrorInFunction
                << "cannot open " << path << " for writing"
                << exit(FatalError);
        }

        // 17 digits round-trip a double exactly, so that the checksums of a
        // write and of the read that follows it agree to the last bit
        os.precision
        (
            mesh_.time().controlDict().lookupOrDefault<label>
            (
                "dsmcVolFieldsResumeWritePrecision",
                17
            )
        );

        headerIO.writeHeader(os, "dictionary");

        os.writeEntry("layout", layout);
        os.writeEntry("fieldName", fieldName_);
        os.writeEntry("nGlobalCells", label(mesh_.nCells()));
        os.writeEntry("rank", label(replMesh.myRank()));
        os.writeEntry("nRanks", label(replMesh.nProcs()));
        os.writeEntry("nTimeSteps", nTimeSteps_);
        os.writeEntry("writeTime", string(timeName));
        os.writeEntry("nOwnedCells", label(myCells.size()));
        os.writeEntry("cells", myCells);
        os.writeEntry("bfFaces", ownedBoundaryFaces_);

        if (globalNonUniform)
        {
            scalarField steps(myCells.size());
            forAll(steps, i)
            {
                steps[i] = cellSteps(i);
            }
            os.writeKeyword("cellSteps") << steps;
            os.endEntry();
        }

        ResumeWriteCellOp cop(os);
        visitResumeCellArrays(cop);

        ResumeWriteBFOp bop(os, ownedBoundaryFaces_);
        visitResumeBoundaryArrays(bop);

        IOobject::writeEndDivider(os);

        if (!os.good())
        {
            FatalErrorInFunction
                << "write error on " << path << exit(FatalError);
        }
    }

    double bytes = double(fileSize(path));
    if (bytes < 0)
    {
        bytes = double(fileSize(path + ".gz"));
    }

    double gmax[2] =
    {
        std::chrono::duration<double>
        (
            std::chrono::steady_clock::now() - wallStart
        ).count(),
        bytes
    };
    double gsum = bytes;
    int nRanksMpi = 1;
    MPI_Comm_size(MPI_COMM_WORLD, &nRanksMpi);
    MPI_Allreduce(MPI_IN_PLACE, gmax, 2, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, &gsum, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);

    if (Foam::dsmcIsPrintingRank())
    {
        char buf[512];
        std::snprintf
        (
            buf, sizeof(buf),
            "resumeWrite field=%s layout=%s time=%s files=%d"
            " (processor<rank>/%s/uniform/%s) bytesMax=%.0f bytesSum=%.0f"
            " wallMax=%.3f s",
            fieldName_.c_str(), layout.c_str(), timeName.c_str(), nRanksMpi,
            timeName.c_str(), leaf.c_str(), gmax[1], gsum, gmax[0]
        );
        Info<< buf << endl;
    }
}


void dsmcVolFields::resumeCheck(const char* phase, const char readPath)
{
    const bool ownedLayout = ownedStorageActive_;
    const bool replicated = cloud_.replicatedMeshActive();

    if (replicated)
    {
        updateOwnedBoundaryFaces();
    }

    const UList<label>* ownedCellList = nullptr;
    if (ownedLayout)
    {
        ownedCellList = &cloud_.replicatedMesh().myCells();
    }

    std::vector<ResumeRow> rows;
    ResumeSumCellOp cellOp(ownedCellList, rows);
    visitResumeCellArrays(cellOp);
    const size_t nCellRows = rows.size();
    ResumeSumBFOp bfOp(ownedLayout ? &ownedBoundaryFaces_ : nullptr, rows);
    visitResumeBoundaryArrays(bfOp);

    int mpiInit = 0;
    MPI_Initialized(&mpiInit);
    int nRanks = 1;
    int myRank = 0;
    if (mpiInit)
    {
        MPI_Comm_size(MPI_COMM_WORLD, &nRanks);
        MPI_Comm_rank(MPI_COMM_WORLD, &myRank);
    }

    // cellwindow: per-cell step counts of the owned cells (sum, global-cell
    // weighted sum, min, max); all equal to nTimeSteps_ unless a cell
    // arrived after the window began
    double cwSum = 0, cwW = 0;
    double cwMin = nTimeSteps_, cwMax = nTimeSteps_;
    bool cwLocalUniform = true;
    if (ownedLayout && cellWindowStart_.size() == ownedCellList->size())
    {
        forAll(cellWindowStart_, i)
        {
            const double c = nTimeSteps_ - cellWindowStart_[i];
            cwSum += c;
            cwW += c*double((*ownedCellList)[i] + 1);
            cwMin = (c < cwMin) ? c : cwMin;
            cwMax = (c > cwMax) ? c : cwMax;
            if (cellWindowStart_[i] != 0.0)
            {
                cwLocalUniform = false;
            }
        }
    }

    const size_t K = rows.size();
    const size_t W = 2*K + 7;
    std::vector<double> mine(W);
    for (size_t k = 0; k < K; ++k)
    {
        mine[2*k] = rows[k].sum;
        mine[2*k + 1] = rows[k].wsum;
    }
    mine[2*K] = nTimeSteps_;
    mine[2*K + 1] = double(readPath);
    mine[2*K + 2] = resumeInstanceValue_;
    mine[2*K + 3] = cwSum;
    mine[2*K + 4] = cwW;
    mine[2*K + 5] = cwMin;
    mine[2*K + 6] = cwMax;

    std::vector<double> all(W*size_t(nRanks));
    if (mpiInit)
    {
        MPI_Allgather
        (
            mine.data(), int(W), MPI_DOUBLE,
            all.data(), int(W), MPI_DOUBLE,
            MPI_COMM_WORLD
        );
    }
    else
    {
        all = mine;
    }

    // extremes over the ranks and the number of ranks per read path
    double ntMin = all[2*K];
    double ntMax = all[2*K];
    double instMin = all[2*K + 2];
    double instMax = all[2*K + 2];
    double cwSumAll = 0, cwWAll = 0;
    double cwMinAll = all[2*K + 5], cwMaxAll = all[2*K + 6];
    int nPathA = 0, nPathB = 0, nPathC = 0, nPathNone = 0;
    for (int r = 0; r < nRanks; ++r)
    {
        cwSumAll += all[size_t(r)*W + 2*K + 3];
        cwWAll += all[size_t(r)*W + 2*K + 4];
        cwMinAll = std::min(cwMinAll, all[size_t(r)*W + 2*K + 5]);
        cwMaxAll = std::max(cwMaxAll, all[size_t(r)*W + 2*K + 6]);
        const double nt = all[size_t(r)*W + 2*K];
        const double inst = all[size_t(r)*W + 2*K + 2];
        ntMin = (nt < ntMin) ? nt : ntMin;
        ntMax = (nt > ntMax) ? nt : ntMax;
        instMin = (inst < instMin) ? inst : instMin;
        instMax = (inst > instMax) ? inst : instMax;
        switch (char(all[size_t(r)*W + 2*K + 1]))
        {
            case 'a': ++nPathA; break;
            case 'b': ++nPathB; break;
            case 'c': ++nPathC; break;
            case 'n': ++nPathNone; break;
            default: break;
        }
    }

    if (readPath && (ntMin != ntMax || instMin != instMax))
    {
        FatalErrorInFunction
            << "resume read of field " << fieldName_ << ": ranks disagree:"
            << " nTimeSteps " << ntMin << " .. " << ntMax
            << ", resume time instance " << instMin << " .. " << instMax
            << exit(FatalError);
    }

    const bool dump =
        mesh_.time().controlDict().lookupOrDefault<bool>
        (
            "dsmcVolFieldsResumeDump",
            false
        );
    if (dump)
    {
        const fileName dumpDir = time_.time().path()/"resumeCheck";
        mkDir(dumpDir);
        const fileName dumpFile =
            dumpDir
           /fileName
            (
                std::string(fieldName_.c_str()) + "." + phase + "."
              + std::string(time_.time().timeName().c_str()) + ".rank"
              + std::to_string(myRank) + ".txt"
            );
        std::ofstream df(dumpFile.c_str());
        char line[512];
        std::snprintf
        (
            line, sizeof(line), "nTimeSteps %.17e\n", double(nTimeSteps_)
        );
        df << line;
        for (size_t k = 0; k < K; ++k)
        {
            std::snprintf
            (
                line, sizeof(line), "%s %.17e %.17e\n",
                rows[k].name, rows[k].sum, rows[k].wsum
            );
            df << line;
        }
        if (!cwLocalUniform)
        {
            std::snprintf
            (
                line, sizeof(line), "cellSteps %.17e %.17e\n", cwSum, cwW
            );
            df << line;
        }
    }

    auto index = [&](const char* name) -> size_t
    {
        for (size_t k = 0; k < nCellRows; ++k)
        {
            if (std::strcmp(rows[k].name, name) == 0)
            {
                return k;
            }
        }
        return 0;
    };

    // Two groups of numbers: rankSum = sum over the ranks (what a following
    // cross-rank reduction produces; the global value in owned layout), and
    // for a replicated full layout rank0 = rank 0's own values (the reduced
    // global values at a write).
    auto group = [&](const int count) -> std::string
    {
        auto get = [&](const size_t row, const bool weighted) -> double
        {
            double s = 0;
            for (int r = 0; r < count; ++r)
            {
                s += all[size_t(r)*W + 2*row + (weighted ? 1 : 0)];
            }
            return s;
        };
        double cellAll = 0, bnd = 0, bndW = 0;
        for (size_t k = 0; k < nCellRows; ++k)
        {
            cellAll += get(k, false);
        }
        for (size_t k = nCellRows; k < K; ++k)
        {
            bnd += get(k, false);
            bndW += get(k, true);
        }
        char b[1024];
        std::snprintf
        (
            b, sizeof(b),
            "dsmcNCum=%.12e dsmcMCum=%.12e dsmcLinearKECum=%.12e nCum=%.12e"
            " cellAll=%.12e dsmcNCumW=%.12e bnd=%.12e bndW=%.12e",
            get(index("dsmcNCum"), false),
            get(index("dsmcMCum"), false),
            get(index("dsmcLinearKECum"), false),
            get(index("nCum"), false),
            cellAll,
            get(index("dsmcNCum"), true),
            bnd,
            bndW
        );
        return std::string(b);
    };

    if (Foam::dsmcIsPrintingRank())
    {
        std::string line =
            "resumeCheck field=" + std::string(fieldName_.c_str())
          + " phase=" + phase
          + " layout=" + (ownedLayout ? "owned" : "full")
          + " ranks=" + std::to_string(nRanks);
        char b[128];
        std::snprintf(b, sizeof(b), " nTimeSteps=%.17g", double(nTimeSteps_));
        line += b;
        if (readPath)
        {
            std::snprintf
            (
                b, sizeof(b), " readPaths(a=%d b=%d c=%d none=%d)",
                nPathA, nPathB, nPathC, nPathNone
            );
            line += b;
            line += " readInstance=" +
                (
                    (readPath == 'n' || resumeUsedInstance_.empty())
                  ? std::string("-")
                  : std::string(resumeUsedInstance_.c_str())
                );
            line += " startInstance=" +
                (
                    resumeStartInstance_.empty()
                  ? std::string("-")
                  : std::string(resumeStartInstance_.c_str())
                );
        }
        line += " rankSum{" + group(nRanks) + "}";
        if (cwMinAll != nTimeSteps_ || cwMaxAll != nTimeSteps_)
        {
            char cwbuf[256];
            std::snprintf
            (
                cwbuf, sizeof(cwbuf), " cellSteps{sum=%.12e wsum=%.12e"
                " min=%.17g max=%.17g}", cwSumAll, cwWAll, cwMinAll, cwMaxAll
            );
            line += cwbuf;
        }
        if (replicated && !ownedLayout)
        {
            line += " rank0{" + group(1) + "}";
        }
        Info<< line.c_str() << endl;
    }
}


// cellwindow diagnostic: G[g] = sum over the ranks of diagShadow_[g], i.e.
// the whole-window history of the parcels sampled in cell g whoever owned it
void dsmcVolFields::windowDiagGlobalShadow(scalarField& G) const
{
    G = diagShadow_;
    if (G.size())
    {
        MPI_Allreduce
        (
            MPI_IN_PLACE, G.begin(), int(G.size()), MPI_DOUBLE, MPI_SUM,
            MPI_COMM_WORLD
        );
    }
}


// cellwindow: report at an output step (collective, owned mode only).  Always
// one summary line (the averaging steps of the owned cells); the histogram of
// the step counts with dsmcVolFieldsWindowHist or dsmcVolFieldsWindowDiag; the
// shadow check with dsmcVolFieldsWindowDiag.
void dsmcVolFields::windowReport(const char* phase)
{
    if (!ownedStorageActive_)
    {
        return;
    }

    const UList<label>& myCells = cloud_.replicatedMesh().myCells();
    const label n = myCells.size();
    const double T = nTimeSteps_;
    const bool hist =
        windowDiag_
     || mesh_.time().controlDict().lookupOrDefault<bool>
        (
            "dsmcVolFieldsWindowHist",
            false
        );

    double v[6] = {0, 0, 0, 0, 0, 0};
    double mn = T, mx = T;
    forAll(myCells, i)
    {
        const double c = cellSteps(i);
        v[0] += 1;
        v[1] += c;
        if (c < T)
        {
            v[2] += 1;
        }
        mn = (c < mn) ? c : mn;
        mx = (c > mx) ? c : mx;
        const double cum = dsmcNCum_[i];
        v[5] += cum;
        if (cum > 1e-3 && c > 0)
        {
            v[3] += cum/c;
            v[4] += cum/c;
        }
        else
        {
            v[4] += 0.001;
        }
    }
    MPI_Allreduce(MPI_IN_PLACE, v, 6, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, &mn, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, &mx, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);

    if (Foam::dsmcIsPrintingRank())
    {
        char b[768];
        std::snprintf
        (
            b, sizeof(b),
            "cellWindow field=%s phase=%s step=%d nTimeSteps=%.0f"
            " ownedCells=%.0f cellsShorter=%.0f"
            " steps(min/mean/max)=%.0f/%.3f/%.0f sumCum=%.12e"
            " sumCumOverSteps=%.12e sumNMeanField=%.12e perCellWindow=%s",
            fieldName_.c_str(), phase, int(time_.time().timeIndex()), T,
            v[0], v[2], mn, (v[0] > 0 ? v[1]/v[0] : 0.0), mx, v[5], v[3],
            v[4], (cellWindowStart_.size() ? "on" : "off")
        );
        Info<< b << endl;
    }

    const label Tint = label(T + 0.5);
    std::vector<double> histCount;
    std::vector<double> histShadow;
    const bool doHist = hist && Tint >= 0 && Tint <= 5000000;
    if (doHist)
    {
        histCount.assign(size_t(Tint) + 1, 0.0);
        histShadow.assign(size_t(Tint) + 1, 0.0);
    }

    // shadow check
    double mism = 0, maxDiff = 0, shadowTotal = 0;
    scalarField G;
    if (windowDiag_)
    {
        windowDiagGlobalShadow(G);
        forAll(G, g)
        {
            shadowTotal += G[g];
        }
    }

    if (doHist)
    {
        forAll(myCells, i)
        {
            const label c = label(cellSteps(i) + 0.5);
            if (c >= 0 && c <= Tint)
            {
                histCount[size_t(c)] += 1;
                if (windowDiag_)
                {
                    histShadow[size_t(c)] += G[myCells[i]];
                }
            }
        }
        MPI_Allreduce
        (
            MPI_IN_PLACE, histCount.data(), int(histCount.size()), MPI_DOUBLE,
            MPI_SUM, MPI_COMM_WORLD
        );
        MPI_Allreduce
        (
            MPI_IN_PLACE, histShadow.data(), int(histShadow.size()),
            MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD
        );
        if (Foam::dsmcIsPrintingRank())
        {
            std::string line =
                "cellWindowHist field=" + std::string(fieldName_.c_str())
              + " phase=" + phase + " (steps:cells)";
            char b[64];
            for (size_t c = 0; c < histCount.size(); ++c)
            {
                if (histCount[c] > 0)
                {
                    std::snprintf(b, sizeof(b), " %zu:%.0f", c, histCount[c]);
                    line += b;
                }
            }
            Info<< line.c_str() << endl;
        }
    }

    if (windowDiag_)
    {
        forAll(myCells, i)
        {
            const label g = myCells[i];
            const double expected = G[g] - diagBase_[g];
            const double d = std::fabs(double(dsmcNCum_[i]) - expected);
            if (d > 1e-9*(1.0 + std::fabs(expected)))
            {
                mism += 1;
            }
            maxDiff = (d > maxDiff) ? d : maxDiff;
        }
        double dropped = diagDropped_;
        double mm[2] = {mism, dropped};
        MPI_Allreduce(MPI_IN_PLACE, mm, 2, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
        MPI_Allreduce
        (
            MPI_IN_PLACE, &maxDiff, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD
        );

        // total parcels sampled per step (summed over the ranks) and the
        // window-weighted mean particle count
        std::vector<double> S(diagStepSampled_.size());
        double minLocal = 0;
        forAll(diagStepSampled_, k)
        {
            S[size_t(k)] = diagStepSampled_[k];
            minLocal = (S[size_t(k)] < minLocal) ? S[size_t(k)] : minLocal;
        }
        MPI_Allreduce
        (
            MPI_IN_PLACE, &minLocal, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD
        );
        const bool haveSteps =
            minLocal >= 0 && label(S.size()) == Tint && Tint > 0;
        double sampledTotal = -1, ew = -1;
        if (haveSteps)
        {
            MPI_Allreduce
            (
                MPI_IN_PLACE, S.data(), int(S.size()), MPI_DOUBLE, MPI_SUM,
                MPI_COMM_WORLD
            );
            std::vector<double> cumS(S.size() + 1, 0.0);
            for (size_t k = 0; k < S.size(); ++k)
            {
                cumS[k + 1] = cumS[k] + S[k];
            }
            sampledTotal = cumS[S.size()];
            ew = 0;
            if (doHist && shadowTotal > 0 && cellWindowStart_.size())
            {
                for (label c = 1; c <= Tint; ++c)
                {
                    const double w = histShadow[size_t(c)];
                    if (w > 0)
                    {
                        const label s = Tint - c;
                        ew +=
                            w/shadowTotal
                           *(cumS[size_t(Tint)] - cumS[size_t(s)])/double(c);
                    }
                }
            }
        }

        if (Foam::dsmcIsPrintingRank())
        {
            char b[768];
            std::snprintf
            (
                b, sizeof(b),
                "windowCheck field=%s phase=%s step=%d nTimeSteps=%.0f"
                " mismatches=%.0f maxAbsDiff=%.6e shadowTotal=%.12e"
                " sampledTotal=%.12e dropped=%.12e sumCumOverSteps=%.12e"
                " Ew=%.12e",
                fieldName_.c_str(), phase, int(time_.time().timeIndex()), T,
                mm[0], maxDiff, shadowTotal, sampledTotal, mm[1], v[3], ew
            );
            Info<< b << endl;
        }
    }
}


// M4: keep only the owned entries of a field whose size reflects another
// layout (full mesh, or a pre-rebalance owned set).
template<class Type>
static void gatherOwnedEntries
(
    Field<Type>& f,
    const UList<label>& myCells
)
{
    if (f.size() == myCells.size())
    {
        return;
    }

    Field<Type> owned(myCells.size(), pTraits<Type>::zero);
    forAll(myCells, i)
    {
        const label globalCell = myCells[i];
        if (globalCell >= 0 && globalCell < f.size())
        {
            owned[i] = f[globalCell];
        }
    }
    f.transfer(owned);
}


// mem24 S1: allocate every per-cell cumulative array with n zeroed entries.
// clear() before setSize() so a re-allocation (DLB owner change) never holds
// the old and the new array at the same time.  Values are identical to the
// pre-S1 ctor / createField / initOwnedStorage allocations; the only
// differences are the point in time and (full layout) that speciesTvib_ keeps
// the uninitialised allocation createField() used to make.
void dsmcVolFields::allocateCumArrays
(
    const label n,
    const bool ownedLayout,
    const char* scalarMark,
    const char* speciesMark
)
{
    auto resetScalar = [n](scalarField& f, bool active)
    {
        f.clear();
        if (active) f.setSize(n, 0.0);
    };
    resetScalar(dsmcNCum_, true);
    resetScalar(nCum_, true);
    resetScalar(dsmcNElecLvlCum_, keepDeadCumArrays());
    resetScalar(dsmcMCum_, allocateHeatFluxCumArrays());
    resetScalar(mCum_, true);
    resetScalar(dsmcLinearKECum_, keepDeadCumArrays());
    resetScalar(linearKECum_, true);
    resetScalar(dsmcErotCum_, true);
    resetScalar(dsmcZetaRotCum_, true);
    resetScalar(dsmcMuuCum_, allocateHeatFluxCumArrays());
    resetScalar(dsmcMuvCum_, allocateHeatFluxCumArrays());
    resetScalar(dsmcMuwCum_, allocateHeatFluxCumArrays());
    resetScalar(dsmcMvvCum_, allocateHeatFluxCumArrays());
    resetScalar(dsmcMvwCum_, allocateHeatFluxCumArrays());
    resetScalar(dsmcMwwCum_, allocateHeatFluxCumArrays());
    resetScalar(dsmcMccCum_, allocateHeatFluxCumArrays());
    resetScalar(dsmcMccuCum_, allocateHeatFluxCumArrays());
    resetScalar(dsmcMccvCum_, allocateHeatFluxCumArrays());
    resetScalar(dsmcMccwCum_, allocateHeatFluxCumArrays());
    resetScalar(dsmcEuCum_, allocateHeatFluxCumArrays());
    resetScalar(dsmcEvCum_, allocateHeatFluxCumArrays());
    resetScalar(dsmcEwCum_, allocateHeatFluxCumArrays());
    resetScalar(dsmcECum_, allocateHeatFluxCumArrays());
    resetScalar(zetaVib_, true);
    resetScalar(dsmcNClassICum_, allocateClassificationCumArrays());
    resetScalar(dsmcNClassIICum_, allocateClassificationCumArrays());
    resetScalar(dsmcNClassIIICum_, allocateClassificationCumArrays());
    resetScalar(collisionSeparation_, allocateMeanFreePathCumArrays());
    resetScalar(dsmcNCollsCum_, allocateMeanFreePathCumArrays());
    dsmcMomentumCum_.clear();
    if (keepDeadCumArrays())
    {
        dsmcMomentumCum_.setSize(n, vector::zero);
    }
    momentumCum_.clear();
    momentumCum_.setSize(n, vector::zero);

    dsmcMemProfile::mark(scalarMark);

    forAll(dsmcNSpeciesCum_, i)
    {
        dsmcNSpeciesCum_[i].clear();
        dsmcNSpeciesCum_[i].setSize(n, 0.0);
        nSpeciesCum_[i].clear();
        nSpeciesCum_[i].setSize(n, 0.0);
        if (keepDeadCumArrays())
        {
            dsmcMccSpeciesCum_[i].clear();
            dsmcMccSpeciesCum_[i].setSize(n, 0.0);
        }
        if (allocateOutputScratchArrays())
        {
            speciesMfp_[i].clear();
            speciesMfp_[i].setSize(n, 0.0);
            speciesMcr_[i].clear();
            speciesMcr_[i].setSize(n, 0.0);
        }
        if (keepDeadCumArrays())
        {
            speciesTvib_[i].clear();
            if (ownedLayout)
            {
                speciesTvib_[i].setSize(n, 0.0);
            }
            else
            {
                speciesTvib_[i].setSize(n);
            }
            dsmcSpeciesEelecCum_[i].clear();
            dsmcSpeciesEelecCum_[i].setSize(n, 0.0);
            dsmcNGrndElecLvlSpeciesCum_[i].clear();
            dsmcNGrndElecLvlSpeciesCum_[i].setSize(n, 0.0);
            dsmcN1stElecLvlSpeciesCum_[i].clear();
            dsmcN1stElecLvlSpeciesCum_[i].setSize(n, 0.0);
        }

        forAll(dsmcSpeciesEvibModCum_[i], mod)
        {
            dsmcSpeciesEvibModCum_[i][mod].clear();
            dsmcSpeciesEvibModCum_[i][mod].setSize(n, 0.0);
        }
    }

    dsmcMemProfile::mark(speciesMark);

    cumStorageAllocated_ = true;
}


// cellwindow: owner change with per-cell windows.  The persistent
// accumulators (the resume set, visitResumeCellArrays) are re-allocated one
// array at a time (old and new copy of one array exist together, as in
// allocateCumArrays after its clear()); entries of cells that stay are
// copied, arriving cells start at zero.  The output scratch arrays are not
// accumulators (zeroed here as at every re-allocation).
void dsmcVolFields::remapCumArrays(const labelList& keepOld, const label n)
{
    ResumeRemapCellOp op(keepOld, n);
    visitResumeCellArrays(op);
    resetOwnedScratch(n);
    dsmcMemProfile::mark("dsmcVolFields initOwnedStorage: cum arrays remapped (cell windows kept)");
    cumStorageAllocated_ = true;
}


void dsmcVolFields::resetOwnedScratch(const label n)
{
    zetaVib_.clear();
    zetaVib_.setSize(n, 0.0);
    if (!measureClassifications_ && allocateClassificationCumArrays())
    {
        dsmcNClassICum_.clear();
        dsmcNClassICum_.setSize(n, 0.0);
        dsmcNClassIICum_.clear();
        dsmcNClassIICum_.setSize(n, 0.0);
        dsmcNClassIIICum_.clear();
        dsmcNClassIIICum_.setSize(n, 0.0);
    }

    forAll(speciesIds_, i)
    {
        if (allocateOutputScratchArrays())
        {
            speciesMfp_[i].clear();
            speciesMfp_[i].setSize(n, 0.0);
            speciesMcr_[i].clear();
            speciesMcr_[i].setSize(n, 0.0);
        }
        if (keepDeadCumArrays())
        {
            speciesTvib_[i].clear();
            speciesTvib_[i].setSize(n, 0.0);
        }
    }

}


void dsmcVolFields::initOwnedStorage(const bool applyResume, const bool allowMigrate)
{
    const bool ownedMode =
        cloud_.replicatedMeshActive()
     && cloud_.replicatedMesh().processorWriteEnabled();

    if (!ownedMode)
    {
        // mem24 S1: ownership was unknown at createField() (replicated mesh
        // not yet built) or the run is not in owned mode: the arrays are
        // allocated at full size here at the latest, i.e. before their
        // first use (calculateField/resetField both call this first).
        if (!cumStorageAllocated_)
        {
            allocateCumArrays
            (
                mesh_.nCells(),
                false,
                "dsmcVolFields initOwnedStorage: scalar/vector cum arrays allocated full-size",
                "dsmcVolFields initOwnedStorage: per-species cum arrays allocated full-size"
            );
        }

        if (applyResume && pendingResumeReadIn_)
        {
            pendingResumeReadIn_ = false;
            const bool gotRoot = readIn();

            // avgfix (F-A): the root file holds the global sums (identical on
            // every rank); in a replicated full layout every rank's arrays
            // are summed over the ranks at the next output, so each rank may
            // keep only the entries of the cells / faces it owns now
            if (gotRoot && cloud_.replicatedMeshActive())
            {
                maskCellsToOwned();
                maskBoundaryToOwnedFaces();
            }

            resumeCheck("read", gotRoot ? 'c' : 'n');
        }
        return;
    }

    const dsmcReplicatedMesh& replMesh = cloud_.replicatedMesh();
    const UList<label>& myCells = replMesh.myCells();
    const label ownerVersion =
        replMesh.rebalanceCount() + replMesh.autoRebalanceCount();

    if
    (
        ownedStorageOwnerVersion_ == ownerVersion
     && dsmcNCum_.size() == myCells.size()
     && !(applyResume && pendingResumeReadIn_)
    )
    {
        return;
    }

    // cellwindow: an owner change (or a first owned allocation) is not the
    // same as the pending resume read of the first sampling call, which
    // re-allocates the (still empty) arrays at the same owner version
    const label event = replMesh.autoRebalanceCount();
    const bool timeRealloc = ownedStorageActive_ && cumStorageAllocated_
        && ownedStorageOwnerVersion_ != ownerVersion && !(applyResume && pendingResumeReadIn_)
        && replMesh.activeCostEvent(event, ownerVersion);
    const scalar allocWait = replMesh.traceWaitSnapshot();
    const auto allocStart = std::chrono::steady_clock::now();
    const bool wasOwned = ownedStorageActive_;
    const bool ownerChanged =
        ownedStorageOwnerVersion_ != ownerVersion
     || dsmcNCum_.size() != myCells.size();
    const bool keepWindows =
        cellWindowEnabled_
     && wasOwned
     && cumStorageAllocated_
     && ownerChanged
     && ownedCellsLayout_.size() == dsmcNCum_.size();

    // cellwindow: new owned index -> old owned index of the cells that stay
    // on this rank (found through the OLD global-to-owned map, before it is
    // rebuilt; an entry of a cell that left earlier is stale and is
    // recognised by the old layout list not holding the cell at that index)
    labelList keepOld;
    label nKept = 0;
    double oldCumSum = 0;
    if (keepWindows || (windowDiag_ && wasOwned && ownerChanged))
    {
        label oldSlot = 0;
        keepOld.setSize(myCells.size(), -1);
        forAll(myCells, i)
        {
            const label g = myCells[i];
            // Merge against the saved ascending layout. The cloud index can
            // already describe the new partition when migration starts.
            while (sharedIndex_ && oldSlot < ownedCellsLayout_.size()
                && ownedCellsLayout_[oldSlot] < g) ++oldSlot;
            const label o = sharedIndex_ ? oldSlot :
                (g >= 0 && g < toOwnedCell_.size()) ? toOwnedCell_[g] : -1;
            if
            (
                o >= 0
             && o < ownedCellsLayout_.size()
             && ownedCellsLayout_[o] == g
            )
            {
                keepOld[i] = o;
                ++nKept;
            }
        }
        forAll(dsmcNCum_, o)
        {
            oldCumSum += dsmcNCum_[o];
        }
    }

    ownedStorageActive_ = true;
    ownedStorageOwnerVersion_ = ownerVersion;

    // Rebuild the global-cell -> owned-index mapping.
    if (cloud_.collisionRemainderOwned()
     && mesh_.time().controlDict().lookupOrDefault<bool>("dsmcVolFieldsShareOwnedIndex", false))
    {
        if (!sharedIndex_)
            Info<< "sec32b_owned_index_share: enabled=1" << endl;
        sharedIndex_ = &cloud_.ownedCellIndex();
        toOwnedCell_.clear();
    }
    else
    {
        sharedIndex_ = nullptr;
        toOwnedCell_.setSize(mesh_.nCells(), -1);
        forAll(myCells, i) toOwnedCell_[myCells[i]] = i;
    }

    dsmcMemProfile::mark("dsmcVolFields initOwnedStorage: realloc begin (toOwnedCell_ built)");

    const bool migratedEffective = keepWindows && migrateAccumulatorsEnabled_ && allowMigrate;
    long long globalSendTotal = 0;
    label migratedArrays = 0;
    double migrateWall = 0;
    bool zeroStep = false;
    if (migratedEffective)
    {
        const auto start = std::chrono::steady_clock::now();
        long long localSend = 0;
        forAll(ownedCellsLayout_, o)
        {
            const label g = ownedCellsLayout_[o];
            if (g < 0 || g >= mesh_.nCells())
            {
                FatalErrorInFunction << "Old global cell out of range: " << g << exit(FatalError);
            }
            const label owner = replMesh.cellOwner()[g];
            if (owner < 0 || owner >= replMesh.nProcs())
            {
                FatalErrorInFunction << "Invalid owner " << owner << " of cell " << g
                    << exit(FatalError);
            }
            if (owner != replMesh.myRank()) ++localSend;
        }
        double maxSteps = nTimeSteps_;
        MPI_Allreduce(MPI_IN_PLACE, &maxSteps, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
        MPI_Allreduce(&localSend, &globalSendTotal, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
        zeroStep = maxSteps <= 0;
        if (zeroStep)
        {
            allocateCumArrays(myCells.size(), true, "zero-step scalar/vector allocation",
                "zero-step species allocation");
            cellWindowStart_.clear();
            cellWindowStart_.setSize(myCells.size(), 0.0);
        }
        else if (globalSendTotal == 0)
        {
            cellWindowStart_.setSize(ownedCellsLayout_.size(), 0.0);
            ResumeRemapCellOp local(keepOld, myCells.size());
            local("cellWindowStart", cellWindowStart_);
            remapCumArrays(keepOld, myCells.size());
        }
        else
        {
            CellMigrationPlan plan(replMesh, ownedCellsLayout_, OwnedLookup{toOwnedCell_, sharedIndex_}, keepOld, nKept);
            ResumeMigrateCellOp op(plan, keepOld, ownedCellsLayout_.size());
            visitResumeCellArrays(op);
            cellWindowStart_.setSize(ownedCellsLayout_.size(), 0.0);
            op("cellWindowStart", cellWindowStart_);
            if (dsmcMemProfile::observeVma)
            {
                dsmcMemProfile::Members scratch;
                dsmcMemProfile::member(scratch, "dlb_scratch.op.sendBuf", op.sendBuf.data(), op.sendBuf.size(), op.sendBuf.capacity());
                dsmcMemProfile::member(scratch, "dlb_scratch.op.recvBuf", op.recvBuf.data(), op.recvBuf.size(), op.recvBuf.capacity());
                dsmcMemProfile::member(scratch, "dlb_scratch.plan.sendOldIdx", plan.sendOldIdx.data(), plan.sendOldIdx.size(), plan.sendOldIdx.capacity());
                dsmcMemProfile::member(scratch, "dlb_scratch.plan.recvNewIdx", plan.recvNewIdx.data(), plan.recvNewIdx.size(), plan.recvNewIdx.capacity());
                dsmcMemProfile::peak("accumulator_allocated", scratch);
            }
            migratedArrays = op.arrays;
            resetOwnedScratch(myCells.size());
        }
        if (dsmcMemProfile::observeVma && migratedArrays) dsmcMemProfile::peak("accumulator_released");
        migrateWall = std::chrono::duration<double>
            (std::chrono::steady_clock::now() - start).count();
        MPI_Allreduce(MPI_IN_PLACE, &migrateWall, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
    }
    else if (keepWindows)
    {
        // cellwindow (memory_opt.md 27.10): the cells that stay on this rank
        // keep their accumulators and their averaging window, a cell that
        // arrives starts a new window now, a departed cell is dropped.
        // nTimeSteps_ keeps counting (it is the step count since the last
        // reset, the same on every rank).  The boundary accumulators are
        // per-face, accumulated on whichever rank moved the parcel, and
        // summed over the ranks at output: they do not depend on the owner
        // map and keep the whole window.
        scalarField newStart(myCells.size(), nTimeSteps_);
        if (cellWindowStart_.size() == dsmcNCum_.size())
        {
            forAll(keepOld, i)
            {
                if (keepOld[i] >= 0)
                {
                    newStart[i] = cellWindowStart_[keepOld[i]];
                }
            }
        }
        else
        {
            forAll(keepOld, i)
            {
                if (keepOld[i] >= 0)
                {
                    newStart[i] = 0.0;
                }
            }
        }

        remapCumArrays(keepOld, myCells.size());

        cellWindowStart_.transfer(newStart);
    }
    else
    {
    // First owned allocation (createField, nothing allocated before) or
    // re-allocation after a DLB owner reassignment with
    // dsmcVolFieldsCellWindow false: per-cell history is not remapped onto
    // the new owned layout, so the averaging window restarts here
    // (memory_opt.md M4 step 1).
    nTimeSteps_ = 0.0;
    diagStepSampled_.clear();

    // The boundary accumulators share nTimeSteps_ as their averaging-window
    // denominator (qBF_/nAvTimeSteps etc. at output).  They are per-face
    // full-mesh arrays outside the owned re-allocation above, so they must
    // be zeroed here explicitly — otherwise the numerator keeps the
    // pre-DLB window while the denominator restarts, and every wall
    // quantity is scaled by fullWindow/remainingWindow (500wcell-
    // fromoldsmooth 0.15 output: ×2.08; worklog
    // fromoldsmooth_wall_anomaly_dlb_20260924.md §5).
    forAll(rhoNBF_, j)
    {
        rhoNBF_[j] = 0.0;
        rhoMBF_[j] = 0.0;
        linearKEBF_[j] = 0.0;
        momentumBF_[j] = vector::zero;
        ErotBF_[j] = 0.0;
        zetaRotBF_[j] = 0.0;
        qBF_[j] = 0.0;
        fDBF_[j] = vector::zero;
        zetaVibBF_[j] = 0.0;
        rhoNIntBF_[j] = 0.0;
        rhoNElecBF_[j] = 0.0;
    }

    forAll(speciesIds_, i)
    {
        forAll(speciesRhoNBF_[i], j)
        {
            speciesRhoNBF_[i][j] = 0.0;
            speciesMccBF_[i][j] = 0.0;
            speciesEvibBF_[i][j] = 0.0;
            speciesTvibBF_[i][j] = 0.0;
            speciesZetaVibBF_[i][j] = 0.0;
            speciesEelecBF_[i][j] = 0.0;
        }

        forAll(speciesEvibModBF_[i], mod)
        {
            forAll(speciesEvibModBF_[i][mod], j)
            {
                speciesEvibModBF_[i][mod][j] = 0.0;
            }
        }
    }

    allocateCumArrays
    (
        myCells.size(),
        true,
        "dsmcVolFields initOwnedStorage: scalar/vector cum arrays allocated owned-size",
        "dsmcVolFields initOwnedStorage: per-species cum arrays allocated owned-size"
    );

    if (cellWindowEnabled_)
    {
        cellWindowStart_.clear();
        cellWindowStart_.setSize(myCells.size(), 0.0);
    }
    }   // keepWindows

    if (cellWindowEnabled_)
    {
        ownedCellsLayout_.setSize(myCells.size());
        forAll(myCells, i)
        {
            ownedCellsLayout_[i] = myCells[i];
        }
    }

    if (timeRealloc)
        replMesh.reportCost(event, ownerVersion, dsmcReplicatedMesh::accMig,
            std::chrono::duration<scalar>(std::chrono::steady_clock::now() - allocStart).count(), allocWait);

    // cellwindow: one summary line per owner change (collective)
    if (wasOwned && ownerChanged)
    {
        double sums[3] = {double(myCells.size()), double(nKept), oldCumSum};
        MPI_Allreduce(MPI_IN_PLACE, sums, 3, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
        if (Foam::dsmcIsPrintingRank())
        {
            Info<< "cellWindow field=" << fieldName_ << " owner change at"
                << " step " << time_.time().timeIndex()
                << (migratedEffective ? " (migrated)" :
                    keepWindows ? " (per-cell windows)" : " (whole-window restart)")
                << ": owned cells " << label(sums[0]) << ", kept on their rank "
                << (keepWindows ? label(sums[1]) : label(0))
                << ", arrived "
                << (keepWindows ? label(sums[0] - sums[1]) : label(sums[0]))
                << ", nTimeSteps " << nTimeSteps_;
            if (migratedEffective)
            {
                Info<< ", migratedCells " << label(globalSendTotal)
                    << ", migratedArrays " << migratedArrays
                    << ", migrateWall " << migrateWall << " s"
                    << (zeroStep ? " (zero-step skip)" : "");
            }
            Info<< endl;
        }
    }

    // cellwindow diagnostic: shadow bookkeeping (collective)
    if (windowDiag_)
    {
        if (!wasOwned)
        {
            diagShadow_.setSize(mesh_.nCells(), 0.0);
            diagBase_.setSize(mesh_.nCells(), 0.0);
        }
        else if (ownerChanged)
        {
            scalarField G;
            windowDiagGlobalShadow(G);
            double newCumSum = 0;
            forAll(dsmcNCum_, o)
            {
                newCumSum += dsmcNCum_[o];
            }
            diagDropped_ += oldCumSum - newCumSum;
            forAll(myCells, i)
            {
                if (!keepWindows || (!migratedEffective && keepOld[i] < 0))
                {
                    diagBase_[myCells[i]] = G[myCells[i]];
                }
            }
        }
    }

    if (applyResume && pendingResumeReadIn_)
    {
        pendingResumeReadIn_ = false;

        // avgfix: (a)/(b) per-rank owned-layout files of processor-write
        // mode; (c) no per-rank file: the root full-layout file written by
        // the other modes
        char readPath = 'c';
        if (!readResumeOwned(readPath))
        {
            const bool gotRoot = readIn();
            readPath = gotRoot ? 'c' : 'n';

            // A resume file written by an earlier full-size layout holds
            // full-mesh lists: keep only the owned entries.
            if (dsmcNCum_.size() != myCells.size())
            {
                gatherOwnedEntries(dsmcNCum_, myCells);
                gatherOwnedEntries(nCum_, myCells);
                if (keepDeadCumArrays())
                {
                    gatherOwnedEntries(dsmcNElecLvlCum_, myCells);
                }
                if (allocateHeatFluxCumArrays())
                {
                    gatherOwnedEntries(dsmcMCum_, myCells);
                }
                gatherOwnedEntries(mCum_, myCells);
                if (keepDeadCumArrays())
                {
                    gatherOwnedEntries(dsmcLinearKECum_, myCells);
                }
                gatherOwnedEntries(linearKECum_, myCells);
                gatherOwnedEntries(dsmcErotCum_, myCells);
                gatherOwnedEntries(dsmcZetaRotCum_, myCells);
                if (allocateHeatFluxCumArrays())
                {
                    gatherOwnedEntries(dsmcMuuCum_, myCells);
                    gatherOwnedEntries(dsmcMuvCum_, myCells);
                    gatherOwnedEntries(dsmcMuwCum_, myCells);
                    gatherOwnedEntries(dsmcMvvCum_, myCells);
                    gatherOwnedEntries(dsmcMvwCum_, myCells);
                    gatherOwnedEntries(dsmcMwwCum_, myCells);
                    gatherOwnedEntries(dsmcMccCum_, myCells);
                    gatherOwnedEntries(dsmcMccuCum_, myCells);
                    gatherOwnedEntries(dsmcMccvCum_, myCells);
                    gatherOwnedEntries(dsmcMccwCum_, myCells);
                    gatherOwnedEntries(dsmcEuCum_, myCells);
                    gatherOwnedEntries(dsmcEvCum_, myCells);
                    gatherOwnedEntries(dsmcEwCum_, myCells);
                    gatherOwnedEntries(dsmcECum_, myCells);
                }
                gatherOwnedEntries(zetaVib_, myCells);
                if (allocateClassificationCumArrays())
                {
                    gatherOwnedEntries(dsmcNClassICum_, myCells);
                    gatherOwnedEntries(dsmcNClassIICum_, myCells);
                    gatherOwnedEntries(dsmcNClassIIICum_, myCells);
                }
                if (allocateMeanFreePathCumArrays())
                {
                    gatherOwnedEntries(collisionSeparation_, myCells);
                    gatherOwnedEntries(dsmcNCollsCum_, myCells);
                }
                if (keepDeadCumArrays())
                {
                    gatherOwnedEntries(dsmcMomentumCum_, myCells);
                }
                gatherOwnedEntries(momentumCum_, myCells);

                forAll(dsmcNSpeciesCum_, i)
                {
                    gatherOwnedEntries(dsmcNSpeciesCum_[i], myCells);
                    gatherOwnedEntries(nSpeciesCum_[i], myCells);
                    if (keepDeadCumArrays())
                    {
                        gatherOwnedEntries(dsmcMccSpeciesCum_[i], myCells);
                    }
                    if (allocateOutputScratchArrays())
                    {
                        gatherOwnedEntries(speciesMfp_[i], myCells);
                        gatherOwnedEntries(speciesMcr_[i], myCells);
                    }
                    if (keepDeadCumArrays())
                    {
                        gatherOwnedEntries(speciesTvib_[i], myCells);
                        gatherOwnedEntries(dsmcSpeciesEelecCum_[i], myCells);
                        gatherOwnedEntries(dsmcNGrndElecLvlSpeciesCum_[i], myCells);
                        gatherOwnedEntries(dsmcN1stElecLvlSpeciesCum_[i], myCells);
                    }

                    forAll(dsmcSpeciesEvibModCum_[i], mod)
                    {
                        gatherOwnedEntries
                        (
                            dsmcSpeciesEvibModCum_[i][mod],
                            myCells
                        );
                    }
                }
            }

            // The boundary arrays of that file are global sums (identical on
            // every rank), and they are summed over the ranks again at the
            // next output: keep only the faces this rank owns.
            maskBoundaryToOwnedFaces();
        }

        // cellwindow diagnostic: the history read from the resume file is
        // the shadow history of the cells (on their owner); the step totals
        // of the earlier run are unknown
        if (windowDiag_)
        {
            diagShadow_ = 0.0;
            diagBase_ = 0.0;
            forAll(myCells, i)
            {
                diagShadow_[myCells[i]] = dsmcNCum_[i];
            }
            diagStepSampled_.clear();
            for (label s = 0; s < label(nTimeSteps_); ++s)
            {
                diagStepSampled_.append(-1.0);
            }
        }

        resumeCheck("read", readPath);
    }
}


bool dsmcVolFields::readIn()
{
    // avgfix: look in the instance the run started from first (a restart
    // finds the file written at T there; the first sampling call is at
    // T + deltaT and v1706 Time::findInstancePath cannot step back to T), then
    // at the current time as before (resume files placed by hand there)
    word readInstance = time_.time().timeName();
    if
    (
        !resumeStartInstance_.empty()
     && resumeStartInstance_ != readInstance
     && isFile
        (
            time_.time().path()/fileName(resumeStartInstance_)/"uniform"
           /fileName("resumeSampling_" + fieldName_)
        )
    )
    {
        readInstance = resumeStartInstance_;
    }

    IOdictionary resumeSampling
    (
        IOobject
        (
            "resumeSampling_" + fieldName_,
            readInstance,
            "uniform",
            time_.time(),
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE,
            false
        )
    );
    
    if (resumeSampling.size() == 0 && !resumeSampling.filePath().empty())
    {
        FatalIOErrorInFunction(resumeSampling)
            << "empty root resume checkpoint (missing required entry nTimeSteps) in "
            << resumeSampling.filePath() << exit(FatalIOError);
    }
    if (resumeSampling.size() > 0)
    {
        dictionary dict
        (
            resumeSampling.readStream(resumeSampling.filePath())
        );

        if (dict.found("layout"))
        {
            // avgfix: a per-rank file of owned mode (written by writeOutOwned)
            // has the owned cell layout of the rank that wrote it; only an
            // owned-mode run, which does not come through here, can read it.
            FatalErrorInFunction
                << "field " << fieldName_ << ": " << resumeSampling.filePath()
                << " was written in owned layout (per-rank file of"
                << " replicatedMeshWriteMode processor) and cannot be read by"
                << " a full-layout run (replicatedMeshWriteMode gathered, no"
                << " replicated mesh, or -parallel). Restart in processor"
                << " write mode (replicatedMesh true, replicatedMeshWriteMode"
                << " processor) from the same time, or supply a root"
                << " full-layout resume file."
                << exit(FatalError);
        }

        resumeUsedInstance_ = readInstance;
        resumeInstanceValue_ = std::strtod(readInstance.c_str(), nullptr);

        if (!dict.readIfPresent("nTimeSteps", nTimeSteps_) || nTimeSteps_ < 0)
        {
            FatalIOErrorInFunction(dict)
                << "missing or invalid required entry nTimeSteps in "
                << resumeSampling.filePath() << exit(FatalIOError);
        }

        ResumeReadRootCellOp readCell = {dict, true};
        visitResumeCellArrays(readCell);
        
        // boundary measurements
        dict.readIfPresent("rhoNBF", rhoNBF_);
        dict.readIfPresent("rhoMBF", rhoMBF_);
        dict.readIfPresent("linearKEBF", linearKEBF_);
        dict.readIfPresent("momentumBF", momentumBF_);
        dict.readIfPresent("ErotBF", ErotBF_);
        dict.readIfPresent("zetaRotBF", zetaRotBF_);
        dict.readIfPresent("rhoNIntBF", rhoNIntBF_);
        dict.readIfPresent("rhoNElecBF", rhoNElecBF_);
        dict.readIfPresent("qBF", qBF_);
        dict.readIfPresent("fDBF", fDBF_);
        dict.readIfPresent("speciesRhoNBF", speciesRhoNBF_);
        dict.readIfPresent("speciesEvibBF", speciesEvibBF_);
        dict.readIfPresent("speciesEelecBF",  speciesEelecBF_);
        dict.readIfPresent("speciesMccBF", speciesMccBF_);
        dict.readIfPresent("speciesEvibModBF", speciesEvibModBF_);


        return true;
    }

    // avgfix: no root file.  A full-layout replicated run (gathered write)
    // must not silently start a new averaging window when the checkpoint it
    // restarts from holds per-rank owned-layout resume files.
    if (cloud_.replicatedMeshActive() && !ownedStorageActive_)
    {
        const word inst0 = findResumeInstance(0);
        if (!inst0.empty())
        {
            FatalErrorInFunction
                << "field " << fieldName_ << ": no root resume file, but"
                << " per-rank owned-layout resume files exist (e.g. "
                << resumeOwnedDir(0, inst0) << "/resumeSampling_"
                << fieldName_ << "). They can only be read in processor"
                << " write mode (replicatedMeshWriteMode processor, same MPI"
                << " rank count or the general read path); this run uses"
                << " gathered write."
                << exit(FatalError);
        }
    }

    return false;
}


void dsmcVolFields::writeOut()
{
    if (time_.time().outputTime())
    {
        // avgfix: checksum line (collective: every rank)
        resumeCheck("write", 0);

        if (ownedStorageActive_)
        {
            // Owned mode: one owned-layout file per rank in its own
            // processor<rank>/<time>/uniform (no expansion to the full mesh,
            // no shared file).
            writeOutOwned();
            return;
        }

        // Replicated mesh, gathered write: after the output-time reduction
        // every rank holds the same global arrays, so one writer is enough
        // (all ranks used to open the same file at the same time).
        if (cloud_.replicatedMeshActive() && !cloud_.isOutputRank())
        {
            return;
        }

        IOdictionary dict
        (
            IOobject
            (
                "resumeSampling_" + fieldName_,
                time_.time().timeName(),
                "uniform",
                time_.time(),
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                false
            )
        );

        dict.add("nTimeSteps", nTimeSteps_);

        if (pruneUnusedCumArrays_) dict.add("pruned", word("true"));
        ResumeWriteRootCellOp writeCell = {dict};
        visitResumeCellArrays(writeCell);
        
        // boundary measurements
        dict.add("rhoNBF", rhoNBF_);
        dict.add("rhoMBF", rhoMBF_);
        dict.add("linearKEBF", linearKEBF_);
        dict.add("momentumBF", momentumBF_);
        dict.add("ErotBF", ErotBF_);
        dict.add("zetaRotBF", zetaRotBF_);
        dict.add("rhoNIntBF", rhoNIntBF_);
        dict.add("rhoNElecBF", rhoNElecBF_);
        dict.add("qBF", qBF_);
        dict.add("fDBF", fDBF_);
        dict.add("speciesRhoNBF", speciesRhoNBF_);
        dict.add("speciesEvibBF", speciesEvibBF_);
        dict.add("speciesEelecBF",  speciesEelecBF_);
        dict.add("speciesMccBF", speciesMccBF_);
        dict.add("speciesEvibModBF", speciesEvibModBF_);

        IOstream::streamFormat fmt = time_.time().writeFormat();
        IOstream::versionNumber ver = time_.time().writeVersion();
        IOstream::compressionType cmp = time_.time().writeCompression();

        dict.regIOobject::writeObject(fmt, ver, cmp);
    }
}


//- Initial configuration
// M2: construct the GeoFields on demand.  Core fields (written by the
// derive pass unconditionally or consumed through the virtual accessors)
// are always built; the rest follow their measure/write switches so that
// disabled families never pay their memory.
void dsmcVolFields::chooseOwnedMode()
{
    const dictionary& dict = mesh_.time().controlDict();
    const bool full = dict.lookupOrDefault<bool>("dsmcVolFieldsOwnedOutput", false);
    const bool wall = dict.lookupOrDefault<bool>("dsmcVolFieldsOwnedOutputWallOnly", false);
    ownedMode_ = OwnedMode::fallback;
    if (!full && !wall) ownedReason_ = "disabled";
    else if (!cloud_.replicatedMeshActive() || !cloud_.replicatedMesh().processorWriteEnabled())
        ownedReason_ = "nonProcessor";
    else if (functionsNeedResidentFields(mesh_.time())) ownedReason_ = "functionObjects";
    else if (averagingAcrossManyRuns_) ownedReason_ = "averagingAcrossManyRuns";
    else if (!lazyOutputFields_) ownedReason_ = "resident";
    else if (tovResident_) ownedReason_ = "residentTov";
    else if (measureMeanFreePath_ || measureErrors_ || measureClassifications_ || measureHeatFluxShearStress_)
        ownedReason_ = "measurementFamily";
    else
    {
        ownedMode_ = full ? OwnedMode::full : OwnedMode::wallOnly;
        ownedReason_ = "none";
    }
}

template<class Type>
void dsmcVolFields::constructSlot
(
    OutputField<Type>& out, const word& name, const dimensionSet& dims,
    bool wall, IOobject::writeOption opt
)
{
    if (out.live()) return;
    if (ownedMode_ == OwnedMode::full || (ownedMode_ == OwnedMode::wallOnly && wall))
    {
        out.model = this;
        out.objectName = name;
        out.dims.reset(dims);
        out.selected = opt == IOobject::AUTO_WRITE;
        if (!wall)
            out.internal.setSize(cloud_.replicatedMesh().myCells().size(), pTraits<Type>::zero);
        out.boundary.setSize(ownedBoundaryFaces_.size());
        forAll(out.boundary, patchi)
            out.boundary[patchi].setSize(ownedBoundaryFaces_[patchi].size(), pTraits<Type>::zero);
        ownedVersion_ = ownedBoundaryFacesOwnerVersion_;
        ++constructedOwned_;
        savedInternalBytes_ += std::int64_t(mesh_.nCells() - out.internal.size())*sizeof(Type);
    }
    else
    {
        out.reset
        (
            new GeometricField<Type, fvPatchField, volMesh>
            (
                IOobject(name, time_.time().timeName(), mesh_, IOobject::NO_READ, opt),
                mesh_, dimensioned<Type>("0.0", dims, pTraits<Type>::zero)
            )
        );
        ++constructedGlobal_;
    }
}

void dsmcVolFields::constructOutputFields(const bool tovOnly)
{
    if (tovOnly)
    {
        constructSlot(Tov_, "Tov" + fieldName_, dimTemperature, false);
        return;
    }
    constructSlot(dsmcN_, "dsmcN" + fieldName_, dimless, false);
    constructSlot(dsmcNMean_, "dsmcNMean" + fieldName_, dimless, false);
    constructSlot(rhoN_, "rhoN" + fieldName_, dimless/dimVolume, false);
    constructSlot(rhoM_, "rhoM" + fieldName_, dimMass/dimVolume, false);
    constructSlot(p_, "p" + fieldName_, dimPressure, false);
    constructSlot(Ttra_, "Ttra" + fieldName_, dimTemperature, false);
    constructSlot(Trot_, "Trot" + fieldName_, dimTemperature, false);
    constructSlot(Tvib_, "Tvib" + fieldName_, dimTemperature, false);
    constructSlot(Telec_, "Telec" + fieldName_, dimTemperature, false);
    constructSlot(Ma_, "Ma" + fieldName_, dimless, false);
    constructSlot(q_, "q" + fieldName_, dimensionSet(1, 0, -3, 0, 0), true);
    constructSlot(fD_, "fD_" + fieldName_, dimPressure, true);
    constructSlot(tau_, "tau" + fieldName_, dimPressure, true);
    constructSlot(UMean_, "UMean_" + fieldName_, dimensionSet(0, 1, -1, 0, 0), false);
    constructSlot(Tov_, "Tov" + fieldName_, dimTemperature, false);
    makeCoefficientFields();
}


void dsmcVolFields::exchangeInterfaceDsmcN()
{
    // Both sides visit complete-mesh internal faces in identical order.
    // Exchange the instantaneous cell counts before densityOnly applies its floor.
    const auto& repl = cloud_.replicatedMesh();
    const auto& owners = repl.cellOwner();
    const auto& own = mesh_.faceOwner();
    const auto& nei = mesh_.faceNeighbour();
    const label nr = repl.nProcs();
    const label me = repl.myRank();
    List<DynamicList<label>> interfaces(nr);
    forAll(nei, face)
    {
        const label a = owners[own[face]], b = owners[nei[face]];
        if (a != b && (a == me || b == me))
            interfaces[a == me ? b : a].append(face);
    }
    labelList counts(nr), offsets(nr);
    label total = 0;
    forAll(interfaces, peer)
    {
        offsets[peer] = total;
        counts[peer] = interfaces[peer].size();
        total += counts[peer];
    }
    scalarField send(total), recv(total);
    forAll(interfaces, peer)
        forAll(interfaces[peer], i)
        {
            const label face = interfaces[peer][i];
            const label local = owners[own[face]] == me ? own[face] : nei[face];
            send[offsets[peer] + i] = dsmcN_.cell(local);
        }
    static scalar emptySend, emptyRecv;
    MPI_Alltoallv(total ? send.data() : &emptySend, counts.data(), offsets.data(), MPI_DOUBLE,
        total ? recv.data() : &emptyRecv, counts.data(), offsets.data(), MPI_DOUBLE, MPI_COMM_WORLD);
    forAll(interfaces, peer)
        forAll(interfaces[peer], i)
            interfaceDsmcN_.insert(interfaces[peer][i], recv[offsets[peer] + i]);
}

void dsmcVolFields::ownedOutputNames(DynamicList<word>& names) const
{
    if (dsmcN_.model && dsmcN_.selected) names.append(dsmcN_.objectName);
    if (dsmcNMean_.model && dsmcNMean_.selected) names.append(dsmcNMean_.objectName);
    if (rhoN_.model && rhoN_.selected) names.append(rhoN_.objectName);
    if (rhoM_.model && rhoM_.selected) names.append(rhoM_.objectName);
    if (p_.model && p_.selected) names.append(p_.objectName);
    if (Ttra_.model && Ttra_.selected) names.append(Ttra_.objectName);
    if (Trot_.model && Trot_.selected) names.append(Trot_.objectName);
    if (Tvib_.model && Tvib_.selected) names.append(Tvib_.objectName);
    if (Telec_.model && Telec_.selected) names.append(Telec_.objectName);
    if (Tov_.model && Tov_.selected) names.append(Tov_.objectName);
    if (Ma_.model && Ma_.selected) names.append(Ma_.objectName);
    if (q_.model && q_.selected) names.append(q_.objectName);
    if (tau_.model && tau_.selected) names.append(tau_.objectName);
    if (Cp_.model && Cp_.selected) names.append(Cp_.objectName);
    if (Ch_.model && Ch_.selected) names.append(Ch_.objectName);
    if (fD_.model && fD_.selected) names.append(fD_.objectName);
    if (UMean_.model && UMean_.selected) names.append(UMean_.objectName);
}

template<class Type>
void dsmcVolFields::writeSlot
(
    const OutputField<Type>& slot, const fvMesh& proc, const labelList& cells,
    const labelList& faces, const labelList& patches, bool checked, bool instant
) const
{
    if (!slot.model || !slot.selected) return;
    typedef GeometricField<Type, fvPatchField, volMesh> Geo;
    Geo local
    (
        IOobject(slot.objectName, proc.time().timeName(), proc,
            IOobject::NO_READ, IOobject::NO_WRITE, false),
        proc, dimensioned<Type>("zero", slot.dims, pTraits<Type>::zero)
    );
    const auto& repl = cloud_.replicatedMesh();
    auto cellValue = [&](label cell) -> Type
    {
        if (cell < 0 || cell >= mesh_.nCells() || !repl.isMyCell(cell))
            FatalErrorInFunction << "Invalid owner addressing for " << cell << exit(FatalError);
        return slot.internal.empty() ? pTraits<Type>::zero : slot.internal[toOwned(cell)];
    };
    auto& internal = local.primitiveFieldRef();
    forAll(cells, i) internal[i] = cellValue(cells[i]);
    auto& boundary = local.boundaryFieldRef();
    forAll(boundary, pi)
    {
        auto& patch = boundary[pi];
        const label original = patches[pi];
        forAll(patch, i)
        {
            const label globalFace = mag(faces[proc.boundary()[pi].start() + i]) - 1;
            if (original >= 0)
            {
                const auto& ids = ownedBoundaryFaces_[original];
                const label k = globalFace - mesh_.boundaryMesh()[original].start();
                const auto found = std::lower_bound(ids.begin(), ids.end(), k);
                if (found == ids.end() || *found != k)
                    FatalErrorInFunction << "Unknown owned boundary face " << globalFace << exit(FatalError);
                patch[i] = slot.boundary[original][found - ids.begin()];
            }
            else if (globalFace >= mesh_.nInternalFaces())
            {
                patch[i] = cellValue(mesh_.faceOwner()[globalFace]);
            }
            else if (instant)
            {
                const auto it = interfaceDsmcN_.find(globalFace);
                // An output without samples retains the initial zero field.
                if (it != interfaceDsmcN_.end()) patch[i] = pTraits<Type>::one*it();
            }
        }
    }
    const bool ok = checked
        ? processorCloudIO::writeObjectChecked(local, proc.time().writeFormat(),
            proc.time().writeCompression(), local.type())
        : local.write();
    if (!ok) FatalErrorInFunction << "Failed writing " << local.objectPath() << exit(FatalError);
}

void dsmcVolFields::writeOwnedOutput
(
    const fvMesh& proc, const labelList& cells, const labelList& faces,
    const labelList& patches, bool checked
) const
{
    if (ownedVersion_ < 0) return;
    const auto& repl = cloud_.replicatedMesh();
    if (ownedVersion_ != repl.rebalanceCount() + repl.autoRebalanceCount()
        || cells.size() != proc.nCells() || faces.size() != proc.nFaces()
        || patches.size() != proc.boundary().size())
        FatalErrorInFunction << "Stale owned output addressing for " << fieldName_ << exit(FatalError);
    writeSlot(dsmcN_, proc, cells, faces, patches, checked, true);
    writeSlot(dsmcNMean_, proc, cells, faces, patches, checked, false);
    writeSlot(rhoN_, proc, cells, faces, patches, checked, false);
    writeSlot(rhoM_, proc, cells, faces, patches, checked, false);
    writeSlot(p_, proc, cells, faces, patches, checked, false);
    writeSlot(Ttra_, proc, cells, faces, patches, checked, false);
    writeSlot(Trot_, proc, cells, faces, patches, checked, false);
    writeSlot(Tvib_, proc, cells, faces, patches, checked, false);
    writeSlot(Telec_, proc, cells, faces, patches, checked, false);
    writeSlot(Tov_, proc, cells, faces, patches, checked, false);
    writeSlot(Ma_, proc, cells, faces, patches, checked, false);
    writeSlot(q_, proc, cells, faces, patches, checked, false);
    writeSlot(tau_, proc, cells, faces, patches, checked, false);
    writeSlot(Cp_, proc, cells, faces, patches, checked, false);
    writeSlot(Ch_, proc, cells, faces, patches, checked, false);
    writeSlot(fD_, proc, cells, faces, patches, checked, false);
    writeSlot(UMean_, proc, cells, faces, patches, checked, false);
}

void dsmcVolFields::releaseOutputFields()
{
    if (ownedVersion_ >= 0)
    {
        dsmcN_.releaseOwned();
        dsmcNMean_.releaseOwned();
        rhoN_.releaseOwned();
        rhoM_.releaseOwned();
        p_.releaseOwned();
        Ttra_.releaseOwned();
        Trot_.releaseOwned();
        Tvib_.releaseOwned();
        Telec_.releaseOwned();
        Tov_.releaseOwned();
        Ma_.releaseOwned();
        q_.releaseOwned();
        tau_.releaseOwned();
        Cp_.releaseOwned();
        Ch_.releaseOwned();
        fD_.releaseOwned();
        UMean_.releaseOwned();
        interfaceDsmcN_.clear();
        ownedVersion_ = -1;
    }

    if (!lazyOutputFields_)
    {
        return;
    }

    if
    (
        !dsmcN_.valid() && !dsmcNMean_.valid() && !rhoN_.valid()
     && !Cp_.valid() && !Ch_.valid()
     && (tovResident_ || !Tov_.valid())
    )
    {
        return;
    }

    if (!mesh_.time().functionObjects().empty())
    {
        return;
    }

    dsmcMemProfile::mark("dsmcVolFields outfields: before release");

    dsmcN_.clear();
    dsmcNMean_.clear();
    rhoN_.clear();
    rhoM_.clear();
    p_.clear();
    Ttra_.clear();
    Trot_.clear();
    Tvib_.clear();
    Telec_.clear();
    Ma_.clear();
    q_.clear();
    fD_.clear();
    tau_.clear();
    UMean_.clear();
    Cp_.clear();
    Ch_.clear();
    if (!tovResident_)
    {
        Tov_.clear();
    }

    dsmcMemProfile::mark("dsmcVolFields outfields: after release");
    memProfileInventory("outfields: after release");
}


void dsmcVolFields::createField()
{
    dsmcMemProfile::mark("dsmcVolFields createField: entry (after ctor incl. constructOutputFields)");

    // memory_opt.md 22.12: on-demand-page storage of the static sample cache
    sharedSampleCache_.lazy =
        mesh_.time().controlDict().lookupOrDefault<bool>
        (
            "dsmcVolFieldsLazySampleCache",
            false
        );
    dsmcLazyZeroArrayConfig::noHuge() =
        mesh_.time().controlDict().lookupOrDefault<bool>
        (
            "dsmcVolFieldsLazySampleCacheNoHugePage",
            true
        );
    sharedSampleCache_.validate =
        mesh_.time().controlDict().lookupOrDefault<bool>
        (
            "dsmcVolFieldsLazySampleCacheValidate",
            false
        );
    // memory_opt.md 27.5: with exactly one instance the shared cache is
    // skipped (direct sampling into the instance's own accumulators);
    // dsmcVolFieldsForceSharedSampleCache true keeps the cache path (A/B)
    sharedSampleCache_.forceShared =
        mesh_.time().controlDict().lookupOrDefault<bool>
        (
            "dsmcVolFieldsForceSharedSampleCache",
            false
        );
    if (Foam::dsmcIsPrintingRank())
    {
        Info<< "dsmcVolFields sample cache: lazy zero pages "
            << (sharedSampleCache_.lazy ? "ON" : "off")
            << ", validate " << (sharedSampleCache_.validate ? "ON" : "off")
            << endl;
        Info<< "dsmcVolFields [" << fieldName_ << "]: " << sharedSampleCache_.nInstances
            << " instance(s), sampling "
            << (
                   (sharedSampleCache_.nInstances == 1
                 && !sharedSampleCache_.forceShared
                 && cloud_.openmpEnabled())
                 ? "direct into the instance accumulators (no shared sample cache)"
                 : "through the shared sample cache"
               )
            << (sharedSampleCache_.forceShared ? " (dsmcVolFieldsForceSharedSampleCache true)" : "")
            << endl;
    }

    if (Foam::dsmcIsPrintingRank())
    {
        Info << "Initialising dsmcVolFields field" << endl;
    }

    const List<word>& species (propsDict_.lookup("typeIds"));

    DynamicList<word> speciesReduced(0);

    forAll(species, i)
    {
        const word& speciesName(species[i]);

        if (findIndex(speciesReduced, speciesName) == -1)
        {
            speciesReduced.append(speciesName);
        }
    }

    speciesReduced.shrink();

    speciesIds_.setSize(speciesReduced.size(), -1);

    forAll(speciesReduced, i)
    {
        const word& speciesName = speciesReduced[i];

        const label spId = findIndex(cloud_.typeIdList(), speciesName);

        if (spId == -1)
        {
            FatalErrorIn("dsmcVolFields::dsmcVolFields()")
                << "Cannot find typeId: " << speciesName << nl << "in: "
                << mesh_.time().system()/"fieldPropertiesDict"
                << exit(FatalError);
        }

        speciesIds_[i] = spId;
    }

    typeIdToSpeciesIndex_.setSize(cloud_.typeIdList().size(), -1);
    forAll(speciesIds_, i)
    {
        const label typeId = speciesIds_[i];

        if (typeId >= 0 && typeId < typeIdToSpeciesIndex_.size())
        {
            typeIdToSpeciesIndex_[typeId] = i;
        }
    }
    
    const label nSpecies = speciesIds_.size();
    const label nPatches = mesh_.boundaryMesh().size();

    //- Volume fields initialisation
    dsmcNSpeciesCum_.setSize(nSpecies);
    nSpeciesCum_.setSize(nSpecies);
    if (keepDeadCumArrays())
    {
        dsmcMccSpeciesCum_.setSize(nSpecies);
    }
    if (allocateOutputScratchArrays())
    {
        speciesMfp_.setSize(nSpecies);
        speciesMcr_.setSize(nSpecies);
    }
    if (keepDeadCumArrays())
    {
        speciesTvib_.setSize(nSpecies);
    }
    dsmcSpeciesEvibModCum_.setSize(nSpecies);
    if (keepDeadCumArrays())
    {
        dsmcSpeciesEelecCum_.setSize(nSpecies);
        dsmcNGrndElecLvlSpeciesCum_.setSize(nSpecies);
        dsmcN1stElecLvlSpeciesCum_.setSize(nSpecies);
    }
    
    forAll(speciesIds_, i)
    {
        const label spId = speciesIds_[i];
        const label zetaRot =
            cloud_.constProps(spId).rotationalDegreesOfFreedom();
        const label nVibMod = cloud_.constProps(spId).nVibrationalModes();
        const label nElecLevels = cloud_.constProps(spId).nElectronicLevels();
        
        if (zetaRot > 0 and (not writeRotationalTemperature_))
        {
            writeRotationalTemperature_ = true;
        }
        
        if (nVibMod > 0 and (not writeVibrationalTemperature_))
        {
            writeVibrationalTemperature_ = true;
        }
        
        if (nElecLevels > 1 and (not writeElectronicTemperature_))
        {
            writeElectronicTemperature_ = true;
        }
        
        // mem24 S1: only the list shells are sized here; the per-cell
        // arrays (formerly setSize(nCells, 0.0) in this loop) are created by
        // allocateCumArrays() at the end of createField().
        dsmcSpeciesEvibModCum_[i].setSize(nVibMod);
    }

    dsmcMemProfile::mark("dsmcVolFields createField: per-species list shells sized (per-cell arrays not allocated yet)");

    //- Boundary fields initialisation
    boundaryCells_.setSize(nPatches);
    rhoNBF_.setSize(nPatches);
    rhoMBF_.setSize(nPatches);
    linearKEBF_.setSize(nPatches);
    momentumBF_.setSize(nPatches);
    ErotBF_.setSize(nPatches);
    zetaRotBF_.setSize(nPatches);
    qBF_.setSize(nPatches);
    fDBF_.setSize(nPatches);
    zetaVibBF_.setSize(nPatches);
    rhoNIntBF_.setSize(nPatches);
    rhoNElecBF_.setSize(nPatches);

    n_.setSize(nPatches);
    t1_.setSize(nPatches);
    t2_.setSize(nPatches);
    
    forAll(boundaryCells_, j)
    {
        const polyPatch& patch = mesh_.boundaryMesh()[j];
        const label nFaces = patch.size();

        boundaryCells_[j].setSize(nFaces);
        rhoNBF_[j].setSize(nFaces, 0.0);
        rhoMBF_[j].setSize(nFaces, 0.0);
        linearKEBF_[j].setSize(nFaces, 0.0);
        momentumBF_[j].setSize(nFaces, vector::zero);
        ErotBF_[j].setSize(nFaces, 0.0);
        zetaRotBF_[j].setSize(nFaces, 0.0);
        qBF_[j].setSize(nFaces, 0.0);
        fDBF_[j].setSize(nFaces, vector::zero);
        zetaVibBF_[j].setSize(nFaces, 0.0);
        rhoNIntBF_[j].setSize(nFaces, 0.0);
        rhoNElecBF_[j].setSize(nFaces, 0.0);

        n_[j].setSize(nFaces, vector::zero);
        t1_[j].setSize(nFaces, vector::zero);
        t2_[j].setSize(nFaces, vector::zero);

        forAll(boundaryCells_[j], k)
        {
            boundaryCells_[j][k] = patch.faceCells()[k];
        }
    }

    DynamicList<label> sampledPatchIds(nPatches);
    forAll(mesh_.boundaryMesh(), patchi)
    {
        const polyPatch& patch = mesh_.boundaryMesh()[patchi];
        const word& patchType = patch.type();

        if
        (
            patch.size()
         && patchType != "processor"
         && patchType != "empty"
         && patchType != "symmetry"
         && patchType != "wedge"
        )
        {
            sampledPatchIds.append(patchi);
        }
    }

    sampledPatchIds.shrink();
    sampledBoundaryPatches_.setSize(sampledPatchIds.size());
    forAll(sampledPatchIds, i)
    {
        sampledBoundaryPatches_[i] = sampledPatchIds[i];
    }

    calculateWallUnitVectors();

    speciesRhoNBF_.setSize(nSpecies);
    speciesMccBF_.setSize(nSpecies);
    speciesEvibBF_.setSize(nSpecies);
    speciesTvibBF_.setSize(nSpecies);
    speciesZetaVibBF_.setSize(nSpecies);
    speciesEvibModBF_.setSize(nSpecies);
    speciesEelecBF_.setSize(nSpecies);

    forAll(speciesIds_, i)
    {
        const label spId = speciesIds_[i];
        
        speciesRhoNBF_[i].setSize(nPatches);
        speciesMccBF_[i].setSize(nPatches);
        
        speciesEvibBF_[i].setSize(nPatches);
        speciesTvibBF_[i].setSize(nPatches);
        speciesZetaVibBF_[i].setSize(nPatches);
        speciesEvibModBF_[i].setSize
        (
            cloud_.constProps(spId).nVibrationalModes()
        );
        speciesEelecBF_[i].setSize(nPatches);

        forAll(speciesEvibBF_[i], j)
        {
            const polyPatch& patch = mesh_.boundaryMesh()[j];
            const label nFaces = patch.size();

            speciesRhoNBF_[i][j].setSize(nFaces, 0.0);
            speciesMccBF_[i][j].setSize(nFaces, 0.0);
            speciesEvibBF_[i][j].setSize(nFaces, 0.0);
            speciesTvibBF_[i][j].setSize(nFaces, 0.0);
            speciesZetaVibBF_[i][j].setSize(nFaces, 0.0);
            speciesEelecBF_[i][j].setSize(nFaces, 0.0);
        }

        forAll(speciesEvibModBF_[i], mod)
        {
            speciesEvibModBF_[i][mod].setSize(nPatches);
            forAll(speciesEvibModBF_[i][mod], j)
            {
                const polyPatch& patch = mesh_.boundaryMesh()[j];
                const label nFaces = patch.size();
                speciesEvibModBF_[i][mod][j].setSize(nFaces, 0.0);
            }
        }
    }

    sampleInterval_ = propsDict_.lookupOrDefault("sampleInterval", 1);

    restrictOutputFields_ = false;
    outputFieldNames_.clear();
    if (propsDict_.found("writeFields"))
    {
        wordList requestedOutputFields(propsDict_.lookup("writeFields"));
        restrictOutputFields_ = true;
        forAll(requestedOutputFields, i)
        {
            outputFieldNames_.insert(requestedOutputFields[i]);
        }

        Info<< "dsmcVolFields [" << fieldName_
            << "]: restricting output fields to "
            << requestedOutputFields << endl;
    }

    openmpFieldSampling_ =
        mesh_.time().controlDict().lookupOrDefault<bool>
        (
            "openmpFieldSampling",
            true
        );

    // §47: schedule for the activeCells sampling/combine loops
    openmpFieldSamplingSchedule_ =
        mesh_.time().controlDict().lookupOrDefault<word>
        (
            "openmpFieldSamplingSchedule",
            "guided"
        );
    if
    (
        openmpFieldSamplingSchedule_ != "static"
     && openmpFieldSamplingSchedule_ != "guided"
     && openmpFieldSamplingSchedule_ != "dynamic"
    )
    {
        FatalErrorInFunction
            << "Unknown openmpFieldSamplingSchedule '"
            << openmpFieldSamplingSchedule_
            << "'. Valid values are static, guided and dynamic."
            << exit(FatalError);
    }

    measureClassifications_ =
        propsDict_.lookupOrDefault<bool>("measureClassifications", false);

    measureErrors_ = propsDict_.lookupOrDefault<bool>("measureErrors", false);

    densityOnly_ = propsDict_.lookupOrDefault<bool>("densityOnly", false);

    measureHeatFluxShearStress_ =
        propsDict_.lookupOrDefault<bool>("measureHeatFluxShearStress", false);

    measureMeanFreePath_ =
        propsDict_.lookupOrDefault<bool>("measureMeanFreePath", false);

    if (dsmcIsPrintingRank())
    {
        Info<< "dsmcVolFields [" << fieldName_ << "]: unused cum arrays ";
        if (pruneUnusedCumArrays_)
        {
            label core = 7 + 2*nSpecies;  // six scalar fields and one vector
            forAll(dsmcSpeciesEvibModCum_, i) core += dsmcSpeciesEvibModCum_[i].size();
            const label classes = measureClassifications_ ? 3 : 0;
            const label active = core + classes + (measureHeatFluxShearStress_ ? 15 : 0)
                + (measureMeanFreePath_ ? 2 : 0);
            const label full = core + classes + 15 + 2 + 3 + 4*nSpecies;
            Info<< "pruned (active=" << active << '/' << full << ", dead=off, heatFlux="
                << (measureHeatFluxShearStress_ ? "on" : "off") << ", class="
                << (measureClassifications_ ? "on" : "off") << ", mfp="
                << (measureMeanFreePath_ ? "on" : "off") << ", scratch=local)" << endl;
        }
        else
        {
            Info<< "full (dsmcVolFieldsPruneUnusedCumArrays false)" << endl;
        }
    }

    mfpTref_ =
        propsDict_.lookupOrDefault<scalar>("mfpReferenceTemperature", 273.0);

    nMinParcelsTvib_ =
        mesh_.time().controlDict().lookupOrDefault<label>("nMinParcelsTvib", 1);

    iMeanMinTvib_ =
        mesh_.time().controlDict().lookupOrDefault<scalar>("iMeanMinTvib", 0.01);

    averagingAcrossManyRuns_ =
        propsDict_.lookupOrDefault<bool>("averagingAcrossManyRuns", false);

    //- read in stored data from dictionary
    if (averagingAcrossManyRuns_)
    {
        if (!time_.resetFieldsAtOutput())
        {
            // M4: the load is deferred to initOwnedStorage() (first
            // sampling call) so that, in owned mode, the resume file can
            // be gathered onto the owned-cell layout.
            pendingResumeReadIn_ = true;

            // avgfix: the instance current now is the run's start time (the
            // time a restart reads its resume file from); the deferred read
            // happens at the first sampling call, one time step later
            resumeStartInstance_ = time_.time().timeName();

            Info<< "Averaging across many runs for field " << fieldName_
                << " is enabled. Sampled data will be read from file at the"
                << " first sampling step."
                << endl;
        }
        else
        {
            Info<< "Averaging across many runs for field " << fieldName_
                << " will be enabled as soon as resetAtOutput is turned off."
                << endl;
        }
    }

    updateOwnedBoundaryFaces();

    // mem24 S1: allocate the per-cell cumulative arrays now if the storage
    // layout is known: owned-size when the replicated mesh runs in
    // processor-write mode (initOwnedStorage), full-size for gathered write
    // or when no replicated mesh is requested.  When the replicated mesh is
    // requested but not built yet (cloud constructor path that reads the
    // initial fields before replicatedMesh_->initialize()), the allocation is
    // deferred to the first initOwnedStorage() call of calculateField() /
    // resetField(); nothing reads the arrays in between (audited).
    {
        const bool replicatedMeshRequested =
            mesh_.time().controlDict().lookupOrDefault<bool>
            (
                "replicatedMesh",
                false
            );

        if (cloud_.replicatedMeshActive() || !replicatedMeshRequested)
        {
            initOwnedStorage(false);
            dsmcMemProfile::mark("dsmcVolFields createField: cumulative arrays allocated (layout known)");
        }
        else
        {
            dsmcMemProfile::mark("dsmcVolFields createField: cumulative arrays deferred (replicated mesh not built yet)");
        }
    }

    dsmcMemProfile::mark("dsmcVolFields createField: before constructOutputFields");

    // outfields (memory_opt.md 27.4): Tov_ stays resident only when a reader
    // can ask for it: the collision model formulation that calls overallT()
    // (the same predicate as dsmcCloud::collisionModelUsesMacroscopicField-
    // Temperature(), inverseZvFormulation 2008) or the explicit switch.
    tovResident_ =
        !lazyOutputFields_
     || mesh_.time().controlDict().lookupOrDefault<bool>
        (
            "dsmcVolFieldsKeepTovResident",
            false
        )
     || cloud_.binaryCollision().coeffDict().lookupOrDefault<word>
        (
            "inverseZvFormulation",
            word::null
        ) == "2008";

    if (Foam::dsmcIsPrintingRank())
    {
        Info<< "dsmcVolFields [" << fieldName_ << "]: output fields "
            << (
                   lazyOutputFields_
                 ? "built at output steps only (released after the write)"
                 : functionsNeedResidentFields(mesh_.time())
                 ? "resident (auto: controlDict functions / functionObjects active)"
                 : "resident (dsmcVolFieldsResidentOutputFields true)"
               )
            << ", Tov_ " << (tovResident_ ? "resident" : "on demand")
            << endl;
    }

    if (!lazyOutputFields_)
    {
        // M2: GeoFields are built here, after all gate flags are known.
        constructOutputFields();
    }
    else if (tovResident_)
    {
        constructOutputFields(true);
    }

    dsmcMemProfile::mark("dsmcVolFields createField: end (after constructOutputFields)");
}


void dsmcVolFields::updateOwnedBoundaryFaces()
{
    if (!cloud_.replicatedMeshActive())
    {
        ownedBoundaryFaces_.clear();
        ownedBoundaryFacesOwnerVersion_ = -1;
        return;
    }

    const dsmcReplicatedMesh& replicatedMesh = cloud_.replicatedMesh();
    const label ownerVersion =
        replicatedMesh.rebalanceCount() + replicatedMesh.autoRebalanceCount();

    if
    (
        ownedBoundaryFacesOwnerVersion_ == ownerVersion
     && ownedBoundaryFaces_.size() == mesh_.boundaryMesh().size()
    )
    {
        return;
    }

    ownedBoundaryFaces_.setSize(mesh_.boundaryMesh().size());

    forAll(mesh_.boundaryMesh(), patchi)
    {
        const polyPatch& pp = mesh_.boundaryMesh()[patchi];
        const label startFace = pp.start();
        DynamicList<label> owned(pp.size()/8 + 1);

        forAll(pp, facei)
        {
            if (replicatedMesh.isMyCell(mesh_.faceOwner()[startFace + facei]))
            {
                owned.append(facei);
            }
        }

        ownedBoundaryFaces_[patchi].transfer(owned);
    }

    ownedBoundaryFacesOwnerVersion_ = ownerVersion;
}


void dsmcVolFields::calculateField()
{
    chooseOwnedMode();
    if (lazyOutputFields_ && functionsNeedResidentFields(mesh_.time()))
    {
        lazyOutputFields_ = false;
        if (Foam::dsmcIsPrintingRank())
        {
            Info<< "dsmcVolFields [" << fieldName_ << "]: switching output fields"
                << " to resident (runtime functionObjects detected)" << endl;
        }
        constructOutputFields();
    }

    sampleCounter_++;

    dsmcMemProfile::stageMark("dsmcVolFields calculateField: entry");

    updateOwnedBoundaryFaces();

    // M4: ensure the cumulative storage matches the current owned-cell set
    // (first call: allocate owned-size and apply any deferred resume load;
    // after a DLB owner reassignment: restart the averaging window).
    initOwnedStorage();

    dsmcMemProfile::stageMark("dsmcVolFields calculateField: after initOwnedStorage");

    // cellwindow (memory_opt.md 27.10): the averaging steps of a cell: its own
    // window when per-cell windows are active (owned mode), else nTimeSteps_.
    // Value of nTimeSteps_ - 0.0 = nTimeSteps_ when no cell ever moved.
    auto nAvCell = [this](const label celli) -> scalar
    {
        return cellSteps(toOwned(celli));
    };

    const scalar kB = physicoChemical::k.value();
    const scalar NAvo = physicoChemical::NA.value();
    const bool doProfile = profileDetailEnabled_;

    auto wallClockNow = []()
    {
        return std::chrono::steady_clock::now();
    };

    auto wallSeconds =
        [](const std::chrono::steady_clock::time_point& start,
           const std::chrono::steady_clock::time_point& end)
        {
            return std::chrono::duration<scalar>(end - start).count();
        };

    ++profileCalls_;
    
    // outfields (memory_opt.md 27.4): an output step builds the output
    // fields now (they are written after this call by the solver and then
    // released); other steps never touch them.
    if (lazyOutputFields_)
    {
        // safety net: nothing from an earlier output step may survive
        releaseOutputFields();

        if (time_.time().outputTime())
        {
            dsmcMemProfile::mark("dsmcVolFields outfields: output step, before construct");
            constructOutputFields();
            dsmcMemProfile::mark("dsmcVolFields outfields: output step, after construct");
            memProfileInventory("outfields: output step, after construct");
        }
    }

    // fields alive in this call (always in resident mode)
    const bool fieldsLive = dsmcN_.live();
    if (dsmcN_.valid()) dsmcN_() = 0.0;
    if (Foam::dsmcIsPrintingRank())
    {
        if (time_.time().outputTime())
            Info<< "sec34_owned_volfields: mode="
                << (ownedMode_ == OwnedMode::full ? "full" :
                    ownedMode_ == OwnedMode::wallOnly ? "wallOnly" : "fallback")
                << " fields=" << constructedOwned_ << " bytesSavedEst=" << std::to_string(static_cast<long long>(savedInternalBytes_)).c_str()
                << " skippedReason=" << ownedReason_ << endl;
        Info<< "sec34_output_construct: step=" << time_.time().timeIndex()
            << " instance=" << fieldName_ << " fullMesh=" << constructedGlobal_
            << " owned=" << constructedOwned_ << endl;
    }
    constructedOwned_ = constructedGlobal_ = 0;
    savedInternalBytes_ = 0;

    dsmcMemProfile::stageMark("dsmcVolFields calculateField: after dsmcN_() = 0");

    if (sampleInterval_ <= sampleCounter_)
    {
        nTimeSteps_ += 1.0;
        const scalar nAvTimeSteps = nTimeSteps_;
        (void)nAvTimeSteps;
        if (windowDiag_ && ownedStorageActive_)
        {
            diagBefore_ = dsmcNCum_;
        }
        const auto sampleAccumStart =
            doProfile ? wallClockNow() : std::chrono::steady_clock::time_point();
        const bool useOpenMPSampling =
            openmpFieldSampling_
         && cloud_.openmpEnabled()
         && cloud_.hasOccupancyOrderedParcels();
        const label nMappedTypes = typeIdToSpeciesIndex_.size();

        if (densityOnly_)
        {
            // M4: sample over all owned cells (ascending order) rather than
            // occupancyActiveCells so the same cell list is used by every
            // pass; empty cells contribute nothing and keep the RNG stream
            // untouched.
            const UList<label>* sampleCellsPtr =
                cloud_.replicatedMeshActive()
              ? static_cast<const UList<label>*>(&cloud_.replicatedMesh().myCells())
              : nullptr;
            const label sampleLoopSize =
                sampleCellsPtr ? sampleCellsPtr->size() : mesh_.nCells();

            if (useOpenMPSampling)
            {
                #ifdef _OPENMP
                #pragma omp parallel for schedule(static)
                #endif
                for (label sampleI = 0; sampleI < sampleLoopSize; ++sampleI)
                {
                    const label cell =
                        sampleCellsPtr ? (*sampleCellsPtr)[sampleI] : sampleI;
                    const label occStart = cloud_.occupancyStart(cell);
                    const label occEnd = cloud_.occupancyEnd(cell);

                    if (occStart == occEnd)
                    {
                        continue;
                    }

                    scalar dsmcNLocal = 0.0;
                    scalar nLocal = 0.0;
                    scalar mLocal = 0.0;

                    for (label occI = occStart; occI < occEnd; ++occI)
                    {
                        const dsmcParcel& p = *cloud_.occupancyParcel(occI);
                        const label typeId = p.typeId();
                        const label spId =
                        (
                            typeId >= 0 && typeId < nMappedTypes
                          ? typeIdToSpeciesIndex_[typeId]
                          : -1
                        );

                        //- Do not consider adsorbed parcels
                        if (spId != -1 && p.isFree())
                        {
                            const scalar nParticles = cloud_.nParticles(cell);
                            const scalar mass = cloud_.constProps(typeId).mass();

                            dsmcNLocal += 1.0;
                            nLocal += nParticles;
                            mLocal += mass*nParticles;
                        }
                    }

                    dsmcNCum_[toOwned(cell)] += dsmcNLocal;
                    if (fieldsLive) { dsmcN_.cell(cell) += dsmcNLocal; }
                    nCum_[toOwned(cell)] += nLocal;
                    mCum_[toOwned(cell)] += mLocal;
                }
            }
            else
            {
                //- Loop over the the entire parcel cloud
                forAllConstIter(dsmcCloud, cloud_, iter)
                {
                    const dsmcParcel& p = iter();
                    const label typeId = p.typeId();
                    const label spId =
                    (
                        typeId >= 0 && typeId < nMappedTypes
                      ? typeIdToSpeciesIndex_[typeId]
                      : -1
                    );

                    //- Do not consider adsorbed parcels
                    if (spId != -1 && p.isFree())
                    {
                        const label cell = p.cell();
                        const scalar nParticles = cloud_.nParticles(cell);
                        const scalar mass = cloud_.constProps(typeId).mass();

                        // cumulative number of DSMC parcels
                        dsmcNCum_[toOwned(cell)] += 1.0;
                        // instantaneous number of DSMC parcels in this time step
                        if (fieldsLive) { dsmcN_.cell(cell) += 1.0; }
                        // cumulative number of real particles
                        nCum_[toOwned(cell)] += nParticles;
                        // cumulative mass of real particles
                        mCum_[toOwned(cell)] += mass*nParticles;
                    }
                }
            }
        }
        else
        {
            bool needVibrational = false;
            forAll(speciesIds_, i)
            {
                if (cloud_.constProps(speciesIds_[i]).thetaV().size() > 0)
                {
                    needVibrational = true;
                    break;
                }
            }

            const bool needElectronic = false;
            const bool needClassification = measureClassifications_;
            const bool needHeatFluxShearStress = measureHeatFluxShearStress_;

            // memory_opt.md 27.5: exactly one dsmcVolFields instance (the
            // production configuration): nothing is shared, so the parcels
            // are accumulated per cell and added straight to this
            // instance's own accumulators; the full-mesh per-species cache
            // is never allocated.  Needs the OpenMP cell loops of the cache
            // build (cloud.openmpEnabled()); otherwise, or with
            // dsmcVolFieldsForceSharedSampleCache true or several
            // instances, the cache path below is used unchanged.
            const bool directSample =
                sharedSampleCache_.nInstances == 1
             && !sharedSampleCache_.forceShared
             && cloud_.openmpEnabled();

            if (directSample)
            {
                const auto directStart =
                    doProfile ? wallClockNow() : std::chrono::steady_clock::time_point();
                dsmcVolSharedSampleCache::BuildProfile directProfile;

                const bool singleSpeciesField = (speciesIds_.size() == 1);
                const label onlyTypeId =
                    singleSpeciesField ? speciesIds_[0] : -1;
                bool allSpeciesField =
                    !singleSpeciesField
                 && speciesIds_.size() == cloud_.constProps().size();
                if (allSpeciesField)
                {
                    for (label typeId = 0; typeId < typeIdToSpeciesIndex_.size(); ++typeId)
                    {
                        if (typeIdToSpeciesIndex_[typeId] < 0)
                        {
                            allSpeciesField = false;
                            break;
                        }
                    }
                }

                const bool replicated = cloud_.replicatedMeshActive();

                // One call per occupied cell, from the OpenMP loop of
                // sampleCache.build(): a cell is handled by exactly one
                // thread and every accumulator element written below is
                // indexed by that cell (toOwned(cell), or the cell itself
                // for the instantaneous field), so the writes are disjoint.
                // The statements are those of the shared-cache combine
                // loop below with column[typeId] in place of
                // cache[typeId][cell].
                const dsmcVolDirectSink directSink =
                [&](const label cell, dsmcVolCellColumn& col)
                {
                    if (replicated && !cloud_.replicatedMesh().isMyCell(cell))
                    {
                        // the combine loop of the cache path visits only
                        // the owned cells
                        return;
                    }

                    const scalar cellNParticles = cloud_.nParticles(cell);
                    scalar dsmcNLocal = 0.0;
                    scalar dsmcMLocal = 0.0;
                    scalar dsmcLinearKELocal = 0.0;
                    vector dsmcMomentumLocal = vector::zero;
                    scalar dsmcErotLocal = 0.0;
                    scalar dsmcZetaRotLocal = 0.0;
                    scalar dsmcNElecLvlLocal = 0.0;
                    scalar nLocal = 0.0;
                    scalar mLocal = 0.0;
                    vector momentumLocal = vector::zero;
                    scalar linearKELocal = 0.0;
                    scalar dsmcMuuLocal = 0.0;
                    scalar dsmcMuvLocal = 0.0;
                    scalar dsmcMuwLocal = 0.0;
                    scalar dsmcMvvLocal = 0.0;
                    scalar dsmcMvwLocal = 0.0;
                    scalar dsmcMwwLocal = 0.0;
                    scalar dsmcMccLocal = 0.0;
                    scalar dsmcMccuLocal = 0.0;
                    scalar dsmcMccvLocal = 0.0;
                    scalar dsmcMccwLocal = 0.0;
                    scalar dsmcEuLocal = 0.0;
                    scalar dsmcEvLocal = 0.0;
                    scalar dsmcEwLocal = 0.0;
                    scalar dsmcECumLocal = 0.0;
                    scalar dsmcNClassILocal = 0.0;
                    scalar dsmcNClassIILocal = 0.0;
                    scalar dsmcNClassIIILocal = 0.0;

                    if (singleSpeciesField)
                    {
                        dsmcNLocal = col.dsmcN[onlyTypeId];
                        dsmcMLocal = col.dsmcM[onlyTypeId];
                        dsmcLinearKELocal = col.dsmcLinearKE[onlyTypeId];
                        dsmcMomentumLocal = col.dsmcMomentum[onlyTypeId];
                        dsmcErotLocal = col.dsmcErot[onlyTypeId];
                        dsmcZetaRotLocal = col.dsmcZetaRot[onlyTypeId];
                        nLocal = dsmcNLocal*cellNParticles;
                        mLocal = dsmcMLocal*cellNParticles;
                        momentumLocal = dsmcMomentumLocal*cellNParticles;
                        linearKELocal = dsmcLinearKELocal*cellNParticles;

                        dsmcNSpeciesCum_[0][toOwned(cell)] += dsmcNLocal;
                        if (keepDeadCumArrays())
                        {
                            dsmcMccSpeciesCum_[0][toOwned(cell)] += dsmcLinearKELocal;
                        }
                        nSpeciesCum_[0][toOwned(cell)] += nLocal;

                        if (needVibrational)
                        {
                            forAll(dsmcSpeciesEvibModCum_[0], mod)
                            {
                                dsmcSpeciesEvibModCum_[0][mod][toOwned(cell)] +=
                                    col.dsmcSpeciesEvibMod[onlyTypeId][mod];
                            }
                        }

                        if (needHeatFluxShearStress)
                        {
                            dsmcMuuLocal = col.dsmcMuu[onlyTypeId];
                            dsmcMuvLocal = col.dsmcMuv[onlyTypeId];
                            dsmcMuwLocal = col.dsmcMuw[onlyTypeId];
                            dsmcMvvLocal = col.dsmcMvv[onlyTypeId];
                            dsmcMvwLocal = col.dsmcMvw[onlyTypeId];
                            dsmcMwwLocal = col.dsmcMww[onlyTypeId];
                            dsmcMccLocal = col.dsmcMcc[onlyTypeId];
                            dsmcMccuLocal = col.dsmcMccu[onlyTypeId];
                            dsmcMccvLocal = col.dsmcMccv[onlyTypeId];
                            dsmcMccwLocal = col.dsmcMccw[onlyTypeId];
                            dsmcEuLocal = col.dsmcEu[onlyTypeId];
                            dsmcEvLocal = col.dsmcEv[onlyTypeId];
                            dsmcEwLocal = col.dsmcEw[onlyTypeId];
                            dsmcECumLocal = col.dsmcECum[onlyTypeId];
                        }

                        if (needClassification)
                        {
                            dsmcNClassILocal = col.dsmcNClassI[onlyTypeId];
                            dsmcNClassIILocal = col.dsmcNClassII[onlyTypeId];
                            dsmcNClassIIILocal = col.dsmcNClassIII[onlyTypeId];
                        }
                    }
                    else
                    {
                        if (allSpeciesField)
                        {
                            dsmcNLocal = col.totalDsmcN;
                            dsmcMLocal = col.totalDsmcM;
                            dsmcLinearKELocal = col.totalDsmcLinearKE;
                            dsmcMomentumLocal = col.totalDsmcMomentum;
                            dsmcErotLocal = col.totalDsmcErot;
                            dsmcZetaRotLocal = col.totalDsmcZetaRot;
                            nLocal = dsmcNLocal*cellNParticles;
                            mLocal = dsmcMLocal*cellNParticles;
                            momentumLocal = dsmcMomentumLocal*cellNParticles;
                            linearKELocal = dsmcLinearKELocal*cellNParticles;
                        }

                        forAll(speciesIds_, i)
                        {
                            const label typeId = speciesIds_[i];

                            const scalar speciesDsmcN = col.dsmcN[typeId];
                            const scalar speciesDsmcLinearKE =
                                col.dsmcLinearKE[typeId];
                            const scalar speciesNReal =
                                speciesDsmcN*cellNParticles;

                            if (!allSpeciesField)
                            {
                                dsmcNLocal += speciesDsmcN;
                                dsmcMLocal += col.dsmcM[typeId];
                                dsmcLinearKELocal += speciesDsmcLinearKE;
                                dsmcMomentumLocal += col.dsmcMomentum[typeId];
                                dsmcErotLocal += col.dsmcErot[typeId];
                                dsmcZetaRotLocal += col.dsmcZetaRot[typeId];
                                nLocal += speciesNReal;
                                mLocal += col.dsmcM[typeId]*cellNParticles;
                                momentumLocal +=
                                    col.dsmcMomentum[typeId]*cellNParticles;
                                linearKELocal +=
                                    speciesDsmcLinearKE*cellNParticles;
                            }

                            dsmcNSpeciesCum_[i][toOwned(cell)] += speciesDsmcN;
                            if (keepDeadCumArrays())
                            {
                                dsmcMccSpeciesCum_[i][toOwned(cell)] += speciesDsmcLinearKE;
                            }
                            nSpeciesCum_[i][toOwned(cell)] += speciesNReal;

                            if (needVibrational)
                            {
                                forAll(dsmcSpeciesEvibModCum_[i], mod)
                                {
                                    dsmcSpeciesEvibModCum_[i][mod][toOwned(cell)] +=
                                        col.dsmcSpeciesEvibMod[typeId][mod];
                                }
                            }

                            if (needHeatFluxShearStress)
                            {
                                dsmcMuuLocal += col.dsmcMuu[typeId];
                                dsmcMuvLocal += col.dsmcMuv[typeId];
                                dsmcMuwLocal += col.dsmcMuw[typeId];
                                dsmcMvvLocal += col.dsmcMvv[typeId];
                                dsmcMvwLocal += col.dsmcMvw[typeId];
                                dsmcMwwLocal += col.dsmcMww[typeId];
                                dsmcMccLocal += col.dsmcMcc[typeId];
                                dsmcMccuLocal += col.dsmcMccu[typeId];
                                dsmcMccvLocal += col.dsmcMccv[typeId];
                                dsmcMccwLocal += col.dsmcMccw[typeId];
                                dsmcEuLocal += col.dsmcEu[typeId];
                                dsmcEvLocal += col.dsmcEv[typeId];
                                dsmcEwLocal += col.dsmcEw[typeId];
                                dsmcECumLocal += col.dsmcECum[typeId];
                            }

                            if (needClassification)
                            {
                                dsmcNClassILocal += col.dsmcNClassI[typeId];
                                dsmcNClassIILocal += col.dsmcNClassII[typeId];
                                dsmcNClassIIILocal += col.dsmcNClassIII[typeId];
                            }
                        }
                    }

                    dsmcNCum_[toOwned(cell)] += dsmcNLocal;
                    if (fieldsLive) { dsmcN_.cell(cell) += dsmcNLocal; }
                    if (allocateHeatFluxCumArrays())
                    {
                        dsmcMCum_[toOwned(cell)] += dsmcMLocal;
                    }
                    if (keepDeadCumArrays())
                    {
                        dsmcLinearKECum_[toOwned(cell)] += dsmcLinearKELocal;
                        dsmcMomentumCum_[toOwned(cell)] += dsmcMomentumLocal;
                    }
                    dsmcErotCum_[toOwned(cell)] += dsmcErotLocal;
                    dsmcZetaRotCum_[toOwned(cell)] += dsmcZetaRotLocal;
                    if (keepDeadCumArrays())
                    {
                        dsmcNElecLvlCum_[toOwned(cell)] += dsmcNElecLvlLocal;
                    }
                    nCum_[toOwned(cell)] += nLocal;
                    mCum_[toOwned(cell)] += mLocal;
                    momentumCum_[toOwned(cell)] += momentumLocal;
                    linearKECum_[toOwned(cell)] += linearKELocal;

                    if (needHeatFluxShearStress)
                    {
                        dsmcMuuCum_[toOwned(cell)] += dsmcMuuLocal;
                        dsmcMuvCum_[toOwned(cell)] += dsmcMuvLocal;
                        dsmcMuwCum_[toOwned(cell)] += dsmcMuwLocal;
                        dsmcMvvCum_[toOwned(cell)] += dsmcMvvLocal;
                        dsmcMvwCum_[toOwned(cell)] += dsmcMvwLocal;
                        dsmcMwwCum_[toOwned(cell)] += dsmcMwwLocal;
                        dsmcMccCum_[toOwned(cell)] += dsmcMccLocal;
                        dsmcMccuCum_[toOwned(cell)] += dsmcMccuLocal;
                        dsmcMccvCum_[toOwned(cell)] += dsmcMccvLocal;
                        dsmcMccwCum_[toOwned(cell)] += dsmcMccwLocal;
                        dsmcEuCum_[toOwned(cell)] += dsmcEuLocal;
                        dsmcEvCum_[toOwned(cell)] += dsmcEvLocal;
                        dsmcEwCum_[toOwned(cell)] += dsmcEwLocal;
                        dsmcECum_[toOwned(cell)] += dsmcECumLocal;
                    }

                    if (needClassification)
                    {
                        dsmcNClassICum_[toOwned(cell)] += dsmcNClassILocal;
                        dsmcNClassIICum_[toOwned(cell)] += dsmcNClassIILocal;
                        dsmcNClassIIICum_[toOwned(cell)] += dsmcNClassIIILocal;
                    }
                };

                sharedSampleCache_.build
                (
                    cloud_,
                    cloud_.hasOccupancyOrderedParcels() ? nullptr : &cloud_.cellOccupancy(),
                    cloud_.hasOccupancyOrderedParcels()
                      ? &cloud_.occupancyOrderedParcels()
                      : nullptr,
                    cloud_.hasOccupancyOrderedParcels()
                      ? &cloud_.occupancyCellOffsets()
                      : nullptr,
                    time_.time().value(),
                    needVibrational,
                    needElectronic,
                    needClassification,
                    needHeatFluxShearStress,
                    doProfile ? &directProfile : nullptr,
                    profileDetailEnabled_,
                    &directSink
                );

                dsmcMemProfile::stageMark("dsmcVolFields calculateField: after direct sampling (no shared sample cache)");

                if (doProfile)
                {
                    const scalar directWall =
                        wallSeconds(directStart, wallClockNow());
                    profileSharedCacheBuildWallTime_ += directWall;
                    profileSharedCacheParcelAccumWallTime_ +=
                        directProfile.parcelAccumWallTime;
                    profileSharedCacheDetailSampleCells_ +=
                        directProfile.detailSampleCells;
                    profileSharedCacheDetailSampleParcels_ +=
                        directProfile.detailSampleParcels;
                    profileSampleAccumWallTime_ +=
                        wallSeconds(sampleAccumStart, wallClockNow());
                }
            }
            else
            {
            const auto sharedCacheBuildStart =
                doProfile ? wallClockNow() : std::chrono::steady_clock::time_point();
            dsmcVolSharedSampleCache::BuildProfile sharedCacheBuildProfile;

            sharedSampleCache_.build
            (
                cloud_,
                cloud_.hasOccupancyOrderedParcels() ? nullptr : &cloud_.cellOccupancy(),
                cloud_.hasOccupancyOrderedParcels()
                  ? &cloud_.occupancyOrderedParcels()
                  : nullptr,
                cloud_.hasOccupancyOrderedParcels()
                  ? &cloud_.occupancyCellOffsets()
                  : nullptr,
                time_.time().value(),
                needVibrational,
                needElectronic,
                needClassification,
                needHeatFluxShearStress,
                doProfile ? &sharedCacheBuildProfile : nullptr,
                profileDetailEnabled_
            );

            dsmcMemProfile::stageMark("dsmcVolFields calculateField: after sharedSampleCache_.build (allocate+accumulate)");

            if (doProfile)
            {
                profileSharedCacheBuildWallTime_ +=
                    wallSeconds(sharedCacheBuildStart, wallClockNow());
                profileSharedCacheAllocateWallTime_ +=
                    sharedCacheBuildProfile.allocateWallTime;
                profileSharedCacheResetWallTime_ +=
                    sharedCacheBuildProfile.resetWallTime;
                profileSharedCacheParcelAccumWallTime_ +=
                    sharedCacheBuildProfile.parcelAccumWallTime;
                profileSharedCacheBaseAccumWallTime_ +=
                    sharedCacheBuildProfile.baseAccumWallTime;
                profileSharedCacheVibAccumWallTime_ +=
                    sharedCacheBuildProfile.vibAccumWallTime;
                profileSharedCacheElectronicAccumWallTime_ +=
                    sharedCacheBuildProfile.electronicAccumWallTime;
                profileSharedCacheClassAccumWallTime_ +=
                    sharedCacheBuildProfile.classAccumWallTime;
                profileSharedCacheDetailSampleCells_ +=
                    sharedCacheBuildProfile.detailSampleCells;
                profileSharedCacheDetailSampleParcels_ +=
                    sharedCacheBuildProfile.detailSampleParcels;
            }

            const auto fieldCombineStart =
	                doProfile ? wallClockNow() : std::chrono::steady_clock::time_point();
	            const bool singleSpeciesField = (speciesIds_.size() == 1);
	            const label onlyTypeId = singleSpeciesField ? speciesIds_[0] : -1;
	            bool allSpeciesField =
	                !singleSpeciesField
	             && speciesIds_.size() == cloud_.constProps().size();
	            if (allSpeciesField)
	            {
	                for (label typeId = 0; typeId < typeIdToSpeciesIndex_.size(); ++typeId)
	                {
	                    if (typeIdToSpeciesIndex_[typeId] < 0)
	                    {
	                        allSpeciesField = false;
	                        break;
	                    }
	                }
	            }
            // M4: combine over all owned cells (ascending order) rather than
            // occupancyActiveCells so the same cell list is used by every
            // pass; empty cells contribute nothing and keep the RNG stream
            // untouched.
            const UList<label>* combineCellsPtr =
                cloud_.replicatedMeshActive()
              ? static_cast<const UList<label>*>(&cloud_.replicatedMesh().myCells())
              : nullptr;
            const label combineLoopSize =
                combineCellsPtr ? combineCellsPtr->size() : dsmcNCum_.size();
            #ifdef _OPENMP
            #pragma omp parallel if (useOpenMPSampling)
            {
                // §47: per-thread runtime schedule for activeCells loops
                // (work per cell scales with its parcel count)
                omp_sched_t fSched = omp_sched_static;
                if (openmpFieldSamplingSchedule_ == "dynamic")
                {
                    fSched = omp_sched_dynamic;
                }
                else if (openmpFieldSamplingSchedule_ == "guided")
                {
                    fSched = omp_sched_guided;
                }
                omp_set_schedule(fSched, 1);
                #pragma omp for schedule(runtime)
            #endif
            for (label combineI = 0; combineI < combineLoopSize; ++combineI)
            {
                const label cell =
                    combineCellsPtr ? (*combineCellsPtr)[combineI] : combineI;
                const scalar cellNParticles = cloud_.nParticles(cell);
                scalar dsmcNLocal = 0.0;
                scalar dsmcMLocal = 0.0;
                scalar dsmcLinearKELocal = 0.0;
                vector dsmcMomentumLocal = vector::zero;
                scalar dsmcErotLocal = 0.0;
                scalar dsmcZetaRotLocal = 0.0;
                scalar dsmcNElecLvlLocal = 0.0;
                scalar nLocal = 0.0;
                scalar mLocal = 0.0;
                vector momentumLocal = vector::zero;
                scalar linearKELocal = 0.0;
                scalar dsmcMuuLocal = 0.0;
                scalar dsmcMuvLocal = 0.0;
                scalar dsmcMuwLocal = 0.0;
                scalar dsmcMvvLocal = 0.0;
                scalar dsmcMvwLocal = 0.0;
                scalar dsmcMwwLocal = 0.0;
                scalar dsmcMccLocal = 0.0;
                scalar dsmcMccuLocal = 0.0;
                scalar dsmcMccvLocal = 0.0;
                scalar dsmcMccwLocal = 0.0;
                scalar dsmcEuLocal = 0.0;
                scalar dsmcEvLocal = 0.0;
                scalar dsmcEwLocal = 0.0;
                scalar dsmcECumLocal = 0.0;
                scalar dsmcNClassILocal = 0.0;
                scalar dsmcNClassIILocal = 0.0;
                scalar dsmcNClassIIILocal = 0.0;

		                if (singleSpeciesField)
		                {
		                    dsmcNLocal = sharedSampleCache_.dsmcN[onlyTypeId][cell];
                    dsmcMLocal = sharedSampleCache_.dsmcM[onlyTypeId][cell];
                    dsmcLinearKELocal =
                        sharedSampleCache_.dsmcLinearKE[onlyTypeId][cell];
                    dsmcMomentumLocal =
                        sharedSampleCache_.dsmcMomentum[onlyTypeId][cell];
                    dsmcErotLocal = sharedSampleCache_.dsmcErot[onlyTypeId][cell];
                    dsmcZetaRotLocal =
                        sharedSampleCache_.dsmcZetaRot[onlyTypeId][cell];
                    nLocal = dsmcNLocal*cellNParticles;
                    mLocal = dsmcMLocal*cellNParticles;
                    momentumLocal = dsmcMomentumLocal*cellNParticles;
                    linearKELocal = dsmcLinearKELocal*cellNParticles;

                    dsmcNSpeciesCum_[0][toOwned(cell)] += dsmcNLocal;
                    if (keepDeadCumArrays())
                    {
                        dsmcMccSpeciesCum_[0][toOwned(cell)] += dsmcLinearKELocal;
                    }
                    nSpeciesCum_[0][toOwned(cell)] += nLocal;

                    if (needVibrational)
                    {
                        forAll(dsmcSpeciesEvibModCum_[0], mod)
                        {
                            dsmcSpeciesEvibModCum_[0][mod][toOwned(cell)] +=
                                sharedSampleCache_.dsmcSpeciesEvibMod[onlyTypeId][mod][cell];
                        }
                    }

                    if (needHeatFluxShearStress)
                    {
                        dsmcMuuLocal = sharedSampleCache_.dsmcMuu[onlyTypeId][cell];
                        dsmcMuvLocal = sharedSampleCache_.dsmcMuv[onlyTypeId][cell];
                        dsmcMuwLocal = sharedSampleCache_.dsmcMuw[onlyTypeId][cell];
                        dsmcMvvLocal = sharedSampleCache_.dsmcMvv[onlyTypeId][cell];
                        dsmcMvwLocal = sharedSampleCache_.dsmcMvw[onlyTypeId][cell];
                        dsmcMwwLocal = sharedSampleCache_.dsmcMww[onlyTypeId][cell];
                        dsmcMccLocal = sharedSampleCache_.dsmcMcc[onlyTypeId][cell];
                        dsmcMccuLocal = sharedSampleCache_.dsmcMccu[onlyTypeId][cell];
                        dsmcMccvLocal = sharedSampleCache_.dsmcMccv[onlyTypeId][cell];
                        dsmcMccwLocal = sharedSampleCache_.dsmcMccw[onlyTypeId][cell];
                        dsmcEuLocal = sharedSampleCache_.dsmcEu[onlyTypeId][cell];
                        dsmcEvLocal = sharedSampleCache_.dsmcEv[onlyTypeId][cell];
                        dsmcEwLocal = sharedSampleCache_.dsmcEw[onlyTypeId][cell];
                        dsmcECumLocal = sharedSampleCache_.dsmcECum[onlyTypeId][cell];
                    }

                    if (needClassification)
                    {
                        dsmcNClassILocal =
                            sharedSampleCache_.dsmcNClassI[onlyTypeId][cell];
                        dsmcNClassIILocal =
                            sharedSampleCache_.dsmcNClassII[onlyTypeId][cell];
                        dsmcNClassIIILocal =
                            sharedSampleCache_.dsmcNClassIII[onlyTypeId][cell];
	                    }
	                }
	                else
	                {
	                    if (allSpeciesField)
	                    {
	                        dsmcNLocal = sharedSampleCache_.totalDsmcN[cell];
	                        dsmcMLocal = sharedSampleCache_.totalDsmcM[cell];
	                        dsmcLinearKELocal =
	                            sharedSampleCache_.totalDsmcLinearKE[cell];
	                        dsmcMomentumLocal =
	                            sharedSampleCache_.totalDsmcMomentum[cell];
	                        dsmcErotLocal = sharedSampleCache_.totalDsmcErot[cell];
	                        dsmcZetaRotLocal =
	                            sharedSampleCache_.totalDsmcZetaRot[cell];
	                        nLocal = dsmcNLocal*cellNParticles;
	                        mLocal = dsmcMLocal*cellNParticles;
	                        momentumLocal = dsmcMomentumLocal*cellNParticles;
	                        linearKELocal = dsmcLinearKELocal*cellNParticles;
	                    }

	                    forAll(speciesIds_, i)
	                    {
	                        const label typeId = speciesIds_[i];

	                        const scalar speciesDsmcN =
	                            sharedSampleCache_.dsmcN[typeId][cell];
	                        const scalar speciesDsmcLinearKE =
	                            sharedSampleCache_.dsmcLinearKE[typeId][cell];
	                        const scalar speciesNReal =
	                            speciesDsmcN*cellNParticles;

	                        if (!allSpeciesField)
	                        {
	                            dsmcNLocal += speciesDsmcN;
	                            dsmcMLocal +=
	                                sharedSampleCache_.dsmcM[typeId][cell];
	                            dsmcLinearKELocal += speciesDsmcLinearKE;
	                            dsmcMomentumLocal +=
	                                sharedSampleCache_.dsmcMomentum[typeId][cell];
	                            dsmcErotLocal +=
	                                sharedSampleCache_.dsmcErot[typeId][cell];
	                            dsmcZetaRotLocal +=
	                                sharedSampleCache_.dsmcZetaRot[typeId][cell];
	                            nLocal += speciesNReal;
	                            mLocal +=
	                                sharedSampleCache_.dsmcM[typeId][cell]
	                               *cellNParticles;
	                            momentumLocal +=
	                                sharedSampleCache_.dsmcMomentum[typeId][cell]
	                               *cellNParticles;
	                            linearKELocal +=
	                                speciesDsmcLinearKE*cellNParticles;
	                        }

                        dsmcNSpeciesCum_[i][toOwned(cell)] += speciesDsmcN;
                        if (keepDeadCumArrays())
                        {
                            dsmcMccSpeciesCum_[i][toOwned(cell)] += speciesDsmcLinearKE;
                        }
                        nSpeciesCum_[i][toOwned(cell)] += speciesNReal;

                        if (needVibrational)
                        {
                            forAll(dsmcSpeciesEvibModCum_[i], mod)
                            {
                                dsmcSpeciesEvibModCum_[i][mod][toOwned(cell)] +=
                                    sharedSampleCache_.dsmcSpeciesEvibMod[typeId][mod][cell];
                            }
                        }

                        if (needHeatFluxShearStress)
                        {
                            dsmcMuuLocal += sharedSampleCache_.dsmcMuu[typeId][cell];
                            dsmcMuvLocal += sharedSampleCache_.dsmcMuv[typeId][cell];
                            dsmcMuwLocal += sharedSampleCache_.dsmcMuw[typeId][cell];
                            dsmcMvvLocal += sharedSampleCache_.dsmcMvv[typeId][cell];
                            dsmcMvwLocal += sharedSampleCache_.dsmcMvw[typeId][cell];
                            dsmcMwwLocal += sharedSampleCache_.dsmcMww[typeId][cell];
                            dsmcMccLocal += sharedSampleCache_.dsmcMcc[typeId][cell];
                            dsmcMccuLocal += sharedSampleCache_.dsmcMccu[typeId][cell];
                            dsmcMccvLocal += sharedSampleCache_.dsmcMccv[typeId][cell];
                            dsmcMccwLocal += sharedSampleCache_.dsmcMccw[typeId][cell];
                            dsmcEuLocal += sharedSampleCache_.dsmcEu[typeId][cell];
                            dsmcEvLocal += sharedSampleCache_.dsmcEv[typeId][cell];
                            dsmcEwLocal += sharedSampleCache_.dsmcEw[typeId][cell];
                            dsmcECumLocal += sharedSampleCache_.dsmcECum[typeId][cell];
                        }

                        if (needClassification)
                        {
                            dsmcNClassILocal +=
                                sharedSampleCache_.dsmcNClassI[typeId][cell];
                            dsmcNClassIILocal +=
                                sharedSampleCache_.dsmcNClassII[typeId][cell];
                            dsmcNClassIIILocal +=
                                sharedSampleCache_.dsmcNClassIII[typeId][cell];
                        }
                    }
                }

                dsmcNCum_[toOwned(cell)] += dsmcNLocal;
                if (fieldsLive) { dsmcN_.cell(cell) += dsmcNLocal; }
                if (allocateHeatFluxCumArrays())
                {
                    dsmcMCum_[toOwned(cell)] += dsmcMLocal;
                }
                if (keepDeadCumArrays())
                {
                    dsmcLinearKECum_[toOwned(cell)] += dsmcLinearKELocal;
                    dsmcMomentumCum_[toOwned(cell)] += dsmcMomentumLocal;
                }
                dsmcErotCum_[toOwned(cell)] += dsmcErotLocal;
                dsmcZetaRotCum_[toOwned(cell)] += dsmcZetaRotLocal;
                if (keepDeadCumArrays())
                {
                    dsmcNElecLvlCum_[toOwned(cell)] += dsmcNElecLvlLocal;
                }
                nCum_[toOwned(cell)] += nLocal;
                mCum_[toOwned(cell)] += mLocal;
                momentumCum_[toOwned(cell)] += momentumLocal;
                linearKECum_[toOwned(cell)] += linearKELocal;

                if (needHeatFluxShearStress)
                {
                    dsmcMuuCum_[toOwned(cell)] += dsmcMuuLocal;
                    dsmcMuvCum_[toOwned(cell)] += dsmcMuvLocal;
                    dsmcMuwCum_[toOwned(cell)] += dsmcMuwLocal;
                    dsmcMvvCum_[toOwned(cell)] += dsmcMvvLocal;
                    dsmcMvwCum_[toOwned(cell)] += dsmcMvwLocal;
                    dsmcMwwCum_[toOwned(cell)] += dsmcMwwLocal;
                    dsmcMccCum_[toOwned(cell)] += dsmcMccLocal;
                    dsmcMccuCum_[toOwned(cell)] += dsmcMccuLocal;
                    dsmcMccvCum_[toOwned(cell)] += dsmcMccvLocal;
                    dsmcMccwCum_[toOwned(cell)] += dsmcMccwLocal;
                    dsmcEuCum_[toOwned(cell)] += dsmcEuLocal;
                    dsmcEvCum_[toOwned(cell)] += dsmcEvLocal;
                    dsmcEwCum_[toOwned(cell)] += dsmcEwLocal;
                    dsmcECum_[toOwned(cell)] += dsmcECumLocal;
                }

                if (needClassification)
                {
                    dsmcNClassICum_[toOwned(cell)] += dsmcNClassILocal;
                    dsmcNClassIICum_[toOwned(cell)] += dsmcNClassIILocal;
                    dsmcNClassIIICum_[toOwned(cell)] += dsmcNClassIIILocal;
                }
            }
            #ifdef _OPENMP
            }
            #endif

            if (doProfile)
            {
                profileFieldCombineWallTime_ +=
                    wallSeconds(fieldCombineStart, wallClockNow());
                profileSampleAccumWallTime_ +=
                    wallSeconds(sampleAccumStart, wallClockNow());
            }
            }   // !directSample (shared sample cache path)

            //- Loop over all cells
            const auto cellReduceStart =
                doProfile ? wallClockNow() : std::chrono::steady_clock::time_point();
            const UList<label>* reduceCellsPtr =
                cloud_.replicatedMeshActive()
              ? static_cast<const UList<label>*>(&cloud_.replicatedMesh().myCells())
              : nullptr;
            const label reduceLoopSize =
                reduceCellsPtr ? reduceCellsPtr->size() : dsmcNCum_.size();
            #ifdef _OPENMP
            #pragma omp parallel if (useOpenMPSampling)
            {
                // §47: per-thread runtime schedule for activeCells loops
                // (work per cell scales with its parcel count)
                omp_sched_t fSched = omp_sched_static;
                if (openmpFieldSamplingSchedule_ == "dynamic")
                {
                    fSched = omp_sched_dynamic;
                }
                else if (openmpFieldSamplingSchedule_ == "guided")
                {
                    fSched = omp_sched_guided;
                }
                omp_set_schedule(fSched, 1);
                #pragma omp for schedule(runtime)
            #endif
            for (label reduceI = 0; reduceI < reduceLoopSize; ++reduceI)
            {
                const label celli =
                    reduceCellsPtr ? (*reduceCellsPtr)[reduceI] : reduceI;
                if (allocateMeanFreePathCumArrays())
                {
                    collisionSeparation_[toOwned(celli)] +=
                        cloud_.cellPropMeasurements().collisionSeparation()[celli];

                    dsmcNCollsCum_[toOwned(celli)] +=
                        cloud_.cellPropMeasurements().nColls()[celli];
                }

                // outfields: between output steps the output fields are not
                // resident and nothing reads these per-sample values (the
                // output step recomputes them from the cumulative arrays)
                if (!fieldsLive)
                {
                    continue;
                }

                if (dsmcNCum_[toOwned(celli)] > 1e-3)
                {
                    const scalar cellVolume = mesh_.cellVolumes()[celli];

                    dsmcNMean_.cell(celli) = dsmcNCum_[toOwned(celli)]/nAvCell(celli);

                    const scalar rhoNMean = nCum_[toOwned(celli)]
                        /(nAvCell(celli)*cellVolume);
                    const scalar rhoMMean = mCum_[toOwned(celli)]
                        /(nAvCell(celli)*cellVolume);

                    rhoN_.cell(celli) = rhoNMean;
                    rhoM_.cell(celli) = rhoMMean;
                    
                    UMean_.cell(celli) = momentumCum_[toOwned(celli)]/mCum_[toOwned(celli)];

                    const scalar linearKEMean = 0.5*linearKECum_[toOwned(celli)]
                        /(cellVolume*nAvCell(celli));

                    Ttra_.cell(celli) =
                        2.0/(3.0*kB*rhoNMean)
                       *(
                            linearKEMean - 0.5*rhoMMean
                           *(
                                UMean_.cell(celli) & UMean_.cell(celli)
                            )
                        );

                    p_.cell(celli) = rhoNMean*kB*Ttra_.cell(celli);
                }
                else
                {
                    // not zero so that weighted decomposition still works
                    dsmcNMean_.cell(celli) = 0.001;
                    rhoN_.cell(celli) = 0.0;
                    rhoM_.cell(celli) = 0.0;
                    UMean_.cell(celli) = vector::zero;
                    Ttra_.cell(celli) = 0.0;
                    p_.cell(celli) = 0.0;
                }
            }
            #ifdef _OPENMP
            }
            #endif

            if (doProfile)
            {
                profileCellReduceWallTime_ +=
                    wallSeconds(cellReduceStart, wallClockNow());
            }

            //- Obtain boundary measurements
            const auto boundaryAccumStart =
                doProfile ? wallClockNow() : std::chrono::steady_clock::time_point();
            const boundaryMeasurements& boundaryFlux =
                cloud_.boundaryFluxMeasurements();
            // Wall hits are recorded on the rank where the move occurs;
            // migration to the cell owner happens only after the move.
            // Accumulate every local face here and apply ownership only when
            // processor output is selected below.
            forAll(speciesIds_, i)
            {
                const label spId = speciesIds_[i];

                // Boundary accumulation is per-face disjoint (each face's
                // slots are written only here) and the boundaryFlux
                // accessors are const reads — OMP over the sampled patches
                // (§8.6).
                const label nSampledPatches = sampledBoundaryPatches_.size();
                #ifdef _OPENMP
                #pragma omp parallel for schedule(dynamic)
                #endif
                for (label patchi = 0; patchi < nSampledPatches; ++patchi)
                {
                    const label j = sampledBoundaryPatches_[patchi];
                    const label nFaces = mesh_.boundaryMesh()[j].size();
                    for (label facei = 0; facei < nFaces; ++facei)
                    {
                        const label k = facei;
                        rhoNBF_[j][k] +=
                            boundaryFlux.speciesRhoNBF(spId, j, k);
                        rhoMBF_[j][k] +=
                            boundaryFlux.speciesRhoMBF(spId, j, k);
                        linearKEBF_[j][k] +=
                            boundaryFlux.speciesLinearKEBF(spId, j, k);
                        momentumBF_[j][k] +=
                            boundaryFlux.speciesMomentumBF(spId, j, k);
                        ErotBF_[j][k] +=
                            boundaryFlux.speciesErotBF(spId, j, k);
                        zetaRotBF_[j][k] +=
                            boundaryFlux.speciesZetaRotBF(spId, j, k);
                        rhoNIntBF_[j][k] +=
                            boundaryFlux.speciesRhoNIntBF(spId, j, k);
                        rhoNElecBF_[j][k] +=
                            boundaryFlux.speciesRhoNElecBF(spId, j, k);
                        qBF_[j][k] +=
                            boundaryFlux.speciesqBF(spId, j, k);
                        fDBF_[j][k] +=
                            boundaryFlux.speciesfDBF(spId, j, k);
                        
                        speciesRhoNBF_[i][j][k] +=
                            boundaryFlux.speciesRhoNBF(spId, j, k);
                        speciesEvibBF_[i][j][k] +=
                            boundaryFlux.speciesEvibBF(spId, j, k);
                        speciesEelecBF_[i][j][k] +=
                            boundaryFlux.speciesEelecBF(spId, j, k);
                        speciesMccBF_[i][j][k] +=
                            boundaryFlux.speciesMccBF(spId, j, k);
                    }
                }

                forAll(speciesEvibModBF_[i], mod)
                {
                    #ifdef _OPENMP
                    #pragma omp parallel for schedule(dynamic)
                    #endif
                    for (label patchi = 0; patchi < nSampledPatches; ++patchi)
                    {
                        const label j = sampledBoundaryPatches_[patchi];
                        const label nFaces = mesh_.boundaryMesh()[j].size();
                        for (label facei = 0; facei < nFaces; ++facei)
                        {
                            speciesEvibModBF_[i][mod][j][facei] +=
                                boundaryFlux.speciesEvibModBF(spId, mod, j, facei);
                        }
                    }
                }
            }

            if (doProfile)
            {
                profileBoundaryAccumWallTime_ +=
                    wallSeconds(boundaryAccumStart, wallClockNow());
            }
        }

        dsmcMemProfile::stageMark("dsmcVolFields calculateField: sampling/accumulation done");

        // memory_opt.md 27.5 diagnostic (default off): at the time step
        // dsmcVolFieldsSampleDumpStep the owned accumulators are summed and,
        // with dsmcVolFieldsResumeDump true, dumped (17 digits, per rank and
        // array) by the resume check, whether or not an output step follows;
        // compares the direct and the cache path where no output exists
        // (e.g. measureHeatFluxShearStress, measureClassifications)
        {
            static const label sampleDumpStep =
                mesh_.time().controlDict().lookupOrDefault<label>
                (
                    "dsmcVolFieldsSampleDumpStep",
                    label(-1)
                );
            if (sampleDumpStep >= 0 && time_.time().timeIndex() == sampleDumpStep)
            {
                resumeCheck("sample", 0);
            }
        }

        // cellwindow diagnostic: the parcels this step added to each owned
        // cell go into the shadow history of the cell and the step total
        if (windowDiag_ && ownedStorageActive_)
        {
            const UList<label>& myCellsD = cloud_.replicatedMesh().myCells();
            double tot = 0;
            forAll(myCellsD, i)
            {
                const double d = dsmcNCum_[i] - diagBefore_[i];
                diagShadow_[myCellsD[i]] += d;
                tot += d;
            }
            while (label(diagStepSampled_.size()) < label(nTimeSteps_) - 1)
            {
                diagStepSampled_.append(-1.0);
            }
            diagStepSampled_.append(tot);
        }

        sampleCounter_ = 0;
    }

    if (time_.time().outputTime())
    {
        const auto outputTimeStart =
            doProfile ? wallClockNow() : std::chrono::steady_clock::time_point();
        const scalar nAvTimeSteps = nTimeSteps_;

        if (nAvTimeSteps <= SMALL)
        {
            if (cloud_.isOutputRank())
            {
                WarningInFunction
                    << "No valid DSMC samples are available at output time "
                    << time_.time().value()
                    << ". Skipping dsmcVolFields output calculation for field "
                    << fieldName_ << '.' << endl;
            }

            return;
        }

        const bool processorWrite =
            cloud_.replicatedMeshActive()
         && cloud_.replicatedMesh().processorWriteEnabled();
        const bool computeOutputFields =
            !cloud_.replicatedMeshActive()
         || cloud_.isOutputRank()
         || processorWrite;
        const bool restoreLocalAfterOutput =
            cloud_.replicatedMeshActive()
         && !time_.resetFieldsAtOutput();
        // DLB leaves sampled history on prior ranks when cell ownership moves.
        // Sum it before applying the current output owner map in every mode.
        const bool reduceForOutput = cloud_.replicatedMeshActive();
        const UList<label>* outputCellsPtr =
            (
                cloud_.replicatedMeshActive()
             && processorWrite
            )
          ? static_cast<const UList<label>*>(&cloud_.replicatedMesh().myCells())
          : nullptr;
        const label outputLoopSize =
            outputCellsPtr ? outputCellsPtr->size() : dsmcNCum_.size();

        scalarField localDsmcNCum;
        scalarField localNCum;
        scalarField localDsmcNElecLvlCum;
        scalarField localDsmcMCum;
        scalarField localMCum;
        scalarField localDsmcLinearKECum;
        scalarField localLinearKECum;
        scalarField localDsmcErotCum;
        scalarField localDsmcZetaRotCum;
        scalarField localDsmcMuuCum;
        scalarField localDsmcMuvCum;
        scalarField localDsmcMuwCum;
        scalarField localDsmcMvvCum;
        scalarField localDsmcMvwCum;
        scalarField localDsmcMwwCum;
        scalarField localDsmcMccCum;
        scalarField localDsmcMccuCum;
        scalarField localDsmcMccvCum;
        scalarField localDsmcMccwCum;
        scalarField localDsmcEuCum;
        scalarField localDsmcEvCum;
        scalarField localDsmcEwCum;
        scalarField localDsmcECum;
        scalarField localZetaVib;
        scalarField localDsmcNClassICum;
        scalarField localDsmcNClassIICum;
        scalarField localDsmcNClassIIICum;
        scalarField localCollisionSeparation;
        scalarField localDsmcNCollsCum;
        vectorField localDsmcMomentumCum;
        vectorField localMomentumCum;

        List<scalarField> localDsmcSpeciesEelecCum;
        List<scalarField> localDsmcNSpeciesCum;
        List<scalarField> localNSpeciesCum;
        List<scalarField> localDsmcMccSpeciesCum;
        List<scalarField> localDsmcNGrndElecLvlSpeciesCum;
        List<scalarField> localDsmcN1stElecLvlSpeciesCum;
        List<List<scalarField>> localDsmcSpeciesEvibModCum;

        List<scalarField> localRhoNBF;
        List<scalarField> localRhoMBF;
        List<scalarField> localLinearKEBF;
        List<scalarField> localErotBF;
        List<scalarField> localZetaRotBF;
        List<scalarField> localQBF;
        List<scalarField> localZetaVibBF;
        List<scalarField> localRhoNIntBF;
        List<scalarField> localRhoNElecBF;
        List<vectorField> localMomentumBF;
        List<vectorField> localFDBF;

        List<List<scalarField>> localSpeciesEvibBF;
        List<List<scalarField>> localSpeciesEelecBF;
        List<List<scalarField>> localSpeciesRhoNBF;
        List<List<scalarField>> localSpeciesMccBF;
        List<List<List<scalarField>>> localSpeciesEvibModBF;

        if (restoreLocalAfterOutput)
        {
            const auto outputSnapshotStart =
                doProfile ? wallClockNow() : std::chrono::steady_clock::time_point();
            snapshotField(dsmcNCum_, localDsmcNCum);
            snapshotField(nCum_, localNCum);
            if (keepDeadCumArrays())
            {
                snapshotField(dsmcNElecLvlCum_, localDsmcNElecLvlCum);
            }
            if (allocateHeatFluxCumArrays())
            {
                snapshotField(dsmcMCum_, localDsmcMCum);
            }
            snapshotField(mCum_, localMCum);
            if (keepDeadCumArrays())
            {
                snapshotField(dsmcLinearKECum_, localDsmcLinearKECum);
            }
            snapshotField(linearKECum_, localLinearKECum);
            snapshotField(dsmcErotCum_, localDsmcErotCum);
            snapshotField(dsmcZetaRotCum_, localDsmcZetaRotCum);
            if (allocateHeatFluxCumArrays())
            {
                snapshotField(dsmcMuuCum_, localDsmcMuuCum);
                snapshotField(dsmcMuvCum_, localDsmcMuvCum);
                snapshotField(dsmcMuwCum_, localDsmcMuwCum);
                snapshotField(dsmcMvvCum_, localDsmcMvvCum);
                snapshotField(dsmcMvwCum_, localDsmcMvwCum);
                snapshotField(dsmcMwwCum_, localDsmcMwwCum);
                snapshotField(dsmcMccCum_, localDsmcMccCum);
                snapshotField(dsmcMccuCum_, localDsmcMccuCum);
                snapshotField(dsmcMccvCum_, localDsmcMccvCum);
                snapshotField(dsmcMccwCum_, localDsmcMccwCum);
                snapshotField(dsmcEuCum_, localDsmcEuCum);
                snapshotField(dsmcEvCum_, localDsmcEvCum);
                snapshotField(dsmcEwCum_, localDsmcEwCum);
                snapshotField(dsmcECum_, localDsmcECum);
            }
            snapshotField(zetaVib_, localZetaVib);
            if (allocateClassificationCumArrays())
            {
                snapshotField(dsmcNClassICum_, localDsmcNClassICum);
                snapshotField(dsmcNClassIICum_, localDsmcNClassIICum);
                snapshotField(dsmcNClassIIICum_, localDsmcNClassIIICum);
            }
            if (allocateMeanFreePathCumArrays())
            {
                snapshotField(collisionSeparation_, localCollisionSeparation);
                snapshotField(dsmcNCollsCum_, localDsmcNCollsCum);
            }
            if (keepDeadCumArrays())
            {
                snapshotField(dsmcMomentumCum_, localDsmcMomentumCum);
            }
            snapshotField(momentumCum_, localMomentumCum);

            if (keepDeadCumArrays())
            {
                snapshotFieldList(dsmcSpeciesEelecCum_, localDsmcSpeciesEelecCum);
            }
            snapshotFieldList(dsmcNSpeciesCum_, localDsmcNSpeciesCum);
            snapshotFieldList(nSpeciesCum_, localNSpeciesCum);
            if (keepDeadCumArrays())
            {
                snapshotFieldList(dsmcMccSpeciesCum_, localDsmcMccSpeciesCum);
                snapshotFieldList
                (
                    dsmcNGrndElecLvlSpeciesCum_,
                    localDsmcNGrndElecLvlSpeciesCum
                );
                snapshotFieldList
                (
                    dsmcN1stElecLvlSpeciesCum_,
                    localDsmcN1stElecLvlSpeciesCum
                );
            }
            snapshotFieldListList
            (
                dsmcSpeciesEvibModCum_,
                localDsmcSpeciesEvibModCum
            );

            snapshotFieldList(rhoNBF_, localRhoNBF);
            snapshotFieldList(rhoMBF_, localRhoMBF);
            snapshotFieldList(linearKEBF_, localLinearKEBF);
            snapshotFieldList(ErotBF_, localErotBF);
            snapshotFieldList(zetaRotBF_, localZetaRotBF);
            snapshotFieldList(qBF_, localQBF);
            snapshotFieldList(zetaVibBF_, localZetaVibBF);
            snapshotFieldList(rhoNIntBF_, localRhoNIntBF);
            snapshotFieldList(rhoNElecBF_, localRhoNElecBF);
            snapshotFieldList(momentumBF_, localMomentumBF);
            snapshotFieldList(fDBF_, localFDBF);

            snapshotFieldListList(speciesEvibBF_, localSpeciesEvibBF);
            snapshotFieldListList(speciesEelecBF_, localSpeciesEelecBF);
            snapshotFieldListList(speciesRhoNBF_, localSpeciesRhoNBF);
            snapshotFieldListList(speciesMccBF_, localSpeciesMccBF);
            snapshotFieldListListList
            (
                speciesEvibModBF_,
                localSpeciesEvibModBF
            );

            if (doProfile)
            {
                profileOutputSnapshotWallTime_ +=
                    wallSeconds(outputSnapshotStart, wallClockNow());
            }
        }

        if (reduceForOutput)
        {
            const auto outputReduceStart =
                doProfile ? wallClockNow() : std::chrono::steady_clock::time_point();
            if (dsmcN_.model) exchangeInterfaceDsmcN();
            else sumReduceField(dsmcN_().primitiveFieldRef());
            // M4: in owned mode the per-cell cumulative arrays are
            // owned-size and each cell has exactly one owner rank, so the
            // cross-rank sum is unnecessary (and would mismatch sizes
            // across ranks).
            if (!ownedStorageActive_)
            {
            sumReduceField(dsmcNCum_);
            sumReduceField(nCum_);
            if (keepDeadCumArrays())
            {
                sumReduceField(dsmcNElecLvlCum_);
            }
            if (allocateHeatFluxCumArrays())
            {
                sumReduceField(dsmcMCum_);
            }
            sumReduceField(mCum_);
            if (keepDeadCumArrays())
            {
                sumReduceField(dsmcLinearKECum_);
            }
            sumReduceField(linearKECum_);
            sumReduceField(dsmcErotCum_);
            sumReduceField(dsmcZetaRotCum_);
            if (allocateHeatFluxCumArrays())
            {
                sumReduceField(dsmcMuuCum_);
                sumReduceField(dsmcMuvCum_);
                sumReduceField(dsmcMuwCum_);
                sumReduceField(dsmcMvvCum_);
                sumReduceField(dsmcMvwCum_);
                sumReduceField(dsmcMwwCum_);
                sumReduceField(dsmcMccCum_);
                sumReduceField(dsmcMccuCum_);
                sumReduceField(dsmcMccvCum_);
                sumReduceField(dsmcMccwCum_);
                sumReduceField(dsmcEuCum_);
                sumReduceField(dsmcEvCum_);
                sumReduceField(dsmcEwCum_);
                sumReduceField(dsmcECum_);
            }
            sumReduceField(zetaVib_);
            if (allocateClassificationCumArrays())
            {
                sumReduceField(dsmcNClassICum_);
                sumReduceField(dsmcNClassIICum_);
                sumReduceField(dsmcNClassIIICum_);
            }
            if (allocateMeanFreePathCumArrays())
            {
                sumReduceField(collisionSeparation_);
                sumReduceField(dsmcNCollsCum_);
            }
            if (keepDeadCumArrays())
            {
                sumReduceField(dsmcMomentumCum_);
            }
            sumReduceField(momentumCum_);

            if (keepDeadCumArrays())
            {
                sumReduceFieldList(dsmcSpeciesEelecCum_);
            }
            sumReduceFieldList(dsmcNSpeciesCum_);
            sumReduceFieldList(nSpeciesCum_);
            if (keepDeadCumArrays())
            {
                sumReduceFieldList(dsmcMccSpeciesCum_);
                sumReduceFieldList(dsmcNGrndElecLvlSpeciesCum_);
                sumReduceFieldList(dsmcN1stElecLvlSpeciesCum_);
            }
            sumReduceFieldListList(dsmcSpeciesEvibModCum_);
            }

            sumReduceFieldList(rhoNBF_);
            sumReduceFieldList(rhoMBF_);
            sumReduceFieldList(linearKEBF_);
            sumReduceFieldList(ErotBF_);
            sumReduceFieldList(zetaRotBF_);
            sumReduceFieldList(qBF_);
            sumReduceFieldList(zetaVibBF_);
            sumReduceFieldList(rhoNIntBF_);
            sumReduceFieldList(rhoNElecBF_);
            sumReduceFieldList(momentumBF_);
            sumReduceFieldList(fDBF_);

            sumReduceFieldListList(speciesEvibBF_);
            sumReduceFieldListList(speciesEelecBF_);
            sumReduceFieldListList(speciesRhoNBF_);
            sumReduceFieldListList(speciesMccBF_);
            sumReduceFieldListListList(speciesEvibModBF_);

            if (doProfile)
            {
                profileOutputReduceWallTime_ +=
                    wallSeconds(outputReduceStart, wallClockNow());
            }
        }

        const auto outputComputeStart =
            doProfile ? wallClockNow() : std::chrono::steady_clock::time_point();

        if
        (
            cloud_.replicatedMeshActive()
         && computeOutputFields
         && !densityOnly_
        )
        {
            const scalar kBLocal = physicoChemical::k.value();

            for (label outputI = 0; outputI < outputLoopSize; ++outputI)
            {
                const label celli =
                    outputCellsPtr ? (*outputCellsPtr)[outputI] : outputI;
                if (dsmcNCum_[toOwned(celli)] > 1e-3)
                {
                    const scalar cellVolume = mesh_.cellVolumes()[celli];

                    dsmcNMean_.cell(celli) = dsmcNCum_[toOwned(celli)]/nAvCell(celli);

                    const scalar rhoNMean =
                        nCum_[toOwned(celli)]/(nAvCell(celli)*cellVolume);
                    const scalar rhoMMean =
                        mCum_[toOwned(celli)]/(nAvCell(celli)*cellVolume);

                    rhoN_.cell(celli) = rhoNMean;
                    rhoM_.cell(celli) = rhoMMean;
                    UMean_.cell(celli) = momentumCum_[toOwned(celli)]/mCum_[toOwned(celli)];

                    const scalar linearKEMean =
                        0.5*linearKECum_[toOwned(celli)]/(cellVolume*nAvCell(celli));

                    Ttra_.cell(celli) =
                        2.0/(3.0*kBLocal*rhoNMean)
                       *(
                            linearKEMean
                          - 0.5*rhoMMean*(UMean_.cell(celli) & UMean_.cell(celli))
                        );

                    p_.cell(celli) = rhoNMean*kBLocal*Ttra_.cell(celli);
                }
                else
                {
                    dsmcNMean_.cell(celli) = 0.001;
                    rhoN_.cell(celli) = 0.0;
                    rhoM_.cell(celli) = 0.0;
                    UMean_.cell(celli) = vector::zero;
                    Ttra_.cell(celli) = 0.0;
                    p_.cell(celli) = 0.0;
                }
            }
        }

        if (computeOutputFields)
        {
            if (densityOnly_)
            {
                for (label outputI = 0; outputI < outputLoopSize; ++outputI)
                {
                    const label celli =
                        outputCellsPtr ? (*outputCellsPtr)[outputI] : outputI;
                    if (dsmcNCum_[toOwned(celli)] > SMALL)
                    {
                        const scalar cellVolume = mesh_.cellVolumes()[celli];

                        dsmcNMean_.cell(celli) = dsmcNCum_[toOwned(celli)]/nAvCell(celli);

                        rhoN_.cell(celli) = nCum_[toOwned(celli)]/(nAvCell(celli)*cellVolume);
                        rhoM_.cell(celli) = mCum_[toOwned(celli)]/(nAvCell(celli)*cellVolume);
                    }
                    else
                    {
                        // not zero so that weighted decomposition still works
                        dsmcNMean_.cell(celli) = 0.001;
                        rhoN_.cell(celli) = 0.0;
                        rhoM_.cell(celli) = 0.0;
                    }

                    if (dsmcN_.cell(celli) < SMALL)
                    {
                        // not zero so that weighted decomposition still works
                        dsmcN_.cell(celli) = 0.001;
                    }
                }
            }
            else
            {
                const label nSpecies = speciesIds_.size();

            for (label outputI = 0; outputI < outputLoopSize; ++outputI)
            {
                const label celli =
                    outputCellsPtr ? (*outputCellsPtr)[outputI] : outputI;
                //- Fields initialisation 
                scalar moleculesRhoN = 0.0;
                Tvib_.cell(celli) = 0.0;
                scalarList speciesTvib(nSpecies, 0.0);
                List<scalarList> speciesTvibMod(nSpecies);
                scalarList speciesZetaVib(nSpecies, 0.0);
                List<scalarList> speciesZetaVibMod(nSpecies);
                
                scalar molarCv_trarot = 0.0;
                scalar molarCp_trarot = 0.0;
                scalar molecularMass = 0.0;
                scalar particleCv = 0.0;
                scalar gamma = 0.0;
            
                //- Rotational energy mode
                const scalar zetaRotTot
                (
                    dsmcNCum_[toOwned(celli)] > SMALL
                  ? dsmcZetaRotCum_[toOwned(celli)]/dsmcNCum_[toOwned(celli)]
                  : 0.0
                );

                Trot_.cell(celli) =
                (
                    dsmcZetaRotCum_[toOwned(celli)] > SMALL
                  ? 2.0*dsmcErotCum_[toOwned(celli)]/(kB*dsmcZetaRotCum_[toOwned(celli)])
                  : 0.0
                );

                //- Vibrational energy mode
                forAll(speciesIds_, i)
                {
                    const label spId = speciesIds_[i];
                    const label nVibMod =
                        cloud_.constProps(spId).nVibrationalModes();
                        
                    speciesZetaVibMod[i].setSize(nVibMod, 0.0);
                    speciesTvibMod[i].setSize(nVibMod, 0.0);
                    scalar zetaByTvibMod = 0.0;
                    const bool enoughTvibSamples =
                        dsmcNSpeciesCum_[i][toOwned(celli)] >= nMinParcelsTvib_;

                    if (nVibMod > 0 && enoughTvibSamples)
                    {
                        moleculesRhoN += nSpeciesCum_[i][toOwned(celli)];
                    }

                    forAll(dsmcSpeciesEvibModCum_[i], mod)
                    {
                        if
                        (
                            dsmcSpeciesEvibModCum_[i][mod][toOwned(celli)] > VSMALL
                         && enoughTvibSamples
                         && nVibMod > 0
                        )
                        {
                            const scalar thetaV =
                                cloud_.constProps(spId).thetaV_m(mod);

                            const scalar iMean =
                                dsmcSpeciesEvibModCum_[i][mod][toOwned(celli)]
                               /(kB*thetaV*dsmcNSpeciesCum_[i][toOwned(celli)]);
                               
                            if (iMean > iMeanMinTvib_)
                            {
                                const scalar logFactor = log(1.0 + 1.0/iMean);

                                speciesTvibMod[i][mod] = thetaV/logFactor;

                                speciesZetaVibMod[i][mod] = 2.0*iMean*logFactor;

                                speciesZetaVib[i] += speciesZetaVibMod[i][mod];
                                    
                                zetaByTvibMod += speciesZetaVibMod[i][mod]
                                    *speciesTvibMod[i][mod];
                            }
                        }
                    }

                    if (speciesZetaVib[i] > SMALL)
                    {
                        speciesTvib[i] = zetaByTvibMod/speciesZetaVib[i];
                        
                        Tvib_.cell(celli) += nSpeciesCum_[i][toOwned(celli)]*speciesTvib[i];
                            
                        zetaVib_[toOwned(celli)] += nSpeciesCum_[i][toOwned(celli)]
                            *speciesZetaVib[i];    
                    }
                    
                } //- end species loop

                if (moleculesRhoN > SMALL)
                {
                    Tvib_.cell(celli) /= moleculesRhoN;
                    zetaVib_[toOwned(celli)] /= moleculesRhoN;
                }

                //- Electronic energy mode // TODO Vincent
                //  To reintroduce - I do not trust this part
                scalar zetaElecTot = 0.0;
                Telec_.cell(celli) = 0.0;

                //- Overall temperature
                Tov_.cell(celli) =
                    (
                        3.0*Ttra_.cell(celli)
                      + zetaRotTot*Trot_.cell(celli)
                      + zetaVib_[toOwned(celli)]*Tvib_.cell(celli)
                      + zetaElecTot*Telec_.cell(celli)
                    ) /
                    (3.0 + zetaRotTot + zetaVib_[toOwned(celli)] + zetaElecTot);


                if (measureHeatFluxShearStress_)
                {
                    if (dsmcNCum_[toOwned(celli)] > SMALL)
                    {
                        pressureTensor_()[celli].xx() =
                            rhoN_.cell(celli)/dsmcNCum_[toOwned(celli)]
                           *(
                                dsmcMuuCum_[toOwned(celli)]
                              - dsmcMCum_[toOwned(celli)]*sqr(UMean_.cell(celli).x())
                            );
                        pressureTensor_()[celli].xy() =
                            rhoN_.cell(celli)/dsmcNCum_[toOwned(celli)]
                           *(
                                dsmcMuvCum_[toOwned(celli)]
                              - dsmcMCum_[toOwned(celli)]*UMean_.cell(celli).x()
                              * UMean_.cell(celli).y()
                            );
                        pressureTensor_()[celli].xz() =
                            rhoN_.cell(celli)/dsmcNCum_[toOwned(celli)]
                           *(
                                dsmcMuwCum_[toOwned(celli)]
                              - dsmcMCum_[toOwned(celli)]*UMean_.cell(celli).x()
                              * UMean_.cell(celli).z()
                            );

                        pressureTensor_()[celli].yx() =
                            pressureTensor_()[celli].xy();
                        pressureTensor_()[celli].yy() =
                            rhoN_.cell(celli)/dsmcNCum_[toOwned(celli)]
                           *(
                                dsmcMvvCum_[toOwned(celli)]
                              - dsmcMCum_[toOwned(celli)]*sqr(UMean_.cell(celli).y())
                            );
                        pressureTensor_()[celli].yz() =
                            rhoN_.cell(celli)/dsmcNCum_[toOwned(celli)]
                           *(
                                dsmcMvwCum_[toOwned(celli)]
                              - dsmcMCum_[toOwned(celli)]*UMean_.cell(celli).y()
                              * UMean_.cell(celli).z()
                            );

                        pressureTensor_()[celli].zx() =
                            pressureTensor_()[celli].xz();
                        pressureTensor_()[celli].zy() =
                            pressureTensor_()[celli].yz();
                        pressureTensor_()[celli].zz() =
                            rhoN_.cell(celli)/dsmcNCum_[toOwned(celli)]
                           *(
                                dsmcMwwCum_[toOwned(celli)]
                              - dsmcMCum_[toOwned(celli)]*sqr(UMean_.cell(celli).z())
                            );

                        const scalar scalarPressure =
                            1.0/3.0
                           *(
                                pressureTensor_()[celli].xx()
                              + pressureTensor_()[celli].yy()
                              + pressureTensor_()[celli].zz()
                            );

                        shearStressTensor_()[celli] = -pressureTensor_()[celli];
                        shearStressTensor_()[celli].xx() += scalarPressure;
                        shearStressTensor_()[celli].yy() += scalarPressure;
                        shearStressTensor_()[celli].zz() += scalarPressure;

                        //- terms involving pressure tensor should not be
                        //  multiplied by the number density
                        //  (see Bird corrigendum)

                        heatFluxVector_()[celli].x() =
                            rhoN_.cell(celli)/dsmcNCum_[toOwned(celli)]
                           *(
                                0.5*dsmcMccuCum_[toOwned(celli)]
                              - 0.5*dsmcMccCum_[toOwned(celli)]*UMean_.cell(celli).x()
                              + dsmcEuCum_[toOwned(celli)]
                              - dsmcECum_[toOwned(celli)]*UMean_.cell(celli).x()
                            )
                          - pressureTensor_()[celli].xx()*UMean_.cell(celli).x()
                          - pressureTensor_()[celli].xy()*UMean_.cell(celli).y()
                          - pressureTensor_()[celli].xz()*UMean_.cell(celli).z();

                        heatFluxVector_()[celli].y() =
                            rhoN_.cell(celli)/dsmcNCum_[toOwned(celli)]
                           *(
                                0.5*dsmcMccvCum_[toOwned(celli)]
                              - 0.5*dsmcMccCum_[toOwned(celli)]*UMean_.cell(celli).y()
                              + dsmcEvCum_[toOwned(celli)]
                              - dsmcECum_[toOwned(celli)]*UMean_.cell(celli).y()
                            )
                          - pressureTensor_()[celli].yx()*UMean_.cell(celli).x()
                          - pressureTensor_()[celli].yy()*UMean_.cell(celli).y()
                          - pressureTensor_()[celli].yz()*UMean_.cell(celli).z();

                        heatFluxVector_()[celli].z() =
                            rhoN_.cell(celli)/dsmcNCum_[toOwned(celli)]
                           *(
                                0.5*dsmcMccwCum_[toOwned(celli)]
                              - 0.5*dsmcMccCum_[toOwned(celli)]*UMean_.cell(celli).z()
                              + dsmcEwCum_[toOwned(celli)]
                              - dsmcECum_[toOwned(celli)]*UMean_.cell(celli).z()
                            )
                          - pressureTensor_()[celli].zx()*UMean_.cell(celli).x()
                          - pressureTensor_()[celli].zy()*UMean_.cell(celli).y()
                          - pressureTensor_()[celli].zz()*UMean_.cell(celli).z();
                    }
                    else
                    {
                        pressureTensor_()[celli] = tensor::zero;
                        shearStressTensor_()[celli] = tensor::zero;
                        heatFluxVector_()[celli] = vector::zero;
                    }
                }
                
                if (dsmcNCum_[toOwned(celli)] > SMALL and Ttra_.cell(celli) > SMALL)
                {
                    forAll(speciesIds_, i)
                    {
                        const label spId = speciesIds_[i];
                        const scalar speciesZetaRot =
                            cloud_.constProps(spId)
                              .rotationalDegreesOfFreedom();
                        
                        const scalar Xs = nSpeciesCum_[i][toOwned(celli)]
                            /nCum_[toOwned(celli)];

                        molecularMass += Xs*cloud_.constProps(spId).mass();
                            
                         //- Heat capacity at constant volume/(0.5*kB)
                         //  trans-rotational
                         molarCv_trarot += Xs*(3.0 + speciesZetaRot);
                            
                        //- Heat capacity at constant pressure/(0.5*kB)
                        //  trans-rotational
                        molarCp_trarot += Xs*(5.0 + speciesZetaRot);
                    }

                    particleCv = molarCv_trarot/NAvo;

                    gamma = molarCp_trarot/molarCv_trarot;

                    const scalar speedOfSound = sqrt
                        (
                            gamma*kB/molecularMass*Ttra_.cell(celli)
                        );

                    Ma_.cell(celli) = mag(UMean_.cell(celli))/speedOfSound;
                }
                else
                {
                    Ma_.cell(celli) = 0.0;
                }

                if (measureMeanFreePath_ && Ttra_.cell(celli) > 1.0)
                {
                    const label scratchSize = allocateOutputScratchArrays() ? 0 : speciesIds_.size();
                    scalarList speciesMfpCell(scratchSize, 0.0);
                    scalarList speciesMcrCell(scratchSize, 0.0);
                    const label owned = toOwned(celli);
                    auto mfpFor = [&](label i) -> scalar&
                    {
                        return allocateOutputScratchArrays() ? speciesMfp_[i][owned] : speciesMfpCell[i];
                    };
                    auto mcrFor = [&](label i) -> scalar&
                    {
                        return allocateOutputScratchArrays() ? speciesMcr_[i][owned] : speciesMcrCell[i];
                    };
                    const scalar deltaT = cloud_.deltaTValue(celli);
                    
                    mfp_()[celli] = 0.0;
                    meanCollisionRate_()[celli] = 0.0;
                    
                    forAll(speciesIds_, s)
                    {
                        const label spIdp = speciesIds_[s];
                        
                        mfpFor(s) = 0.0;
                        mcrFor(s) = 0.0;

                        forAll(speciesIds_, r)
                        {
                            const label spIdq = speciesIds_[r];
                            
                            const scalar dPQ =
                                0.5*
                                (
                                    cloud_.constProps(spIdp).d()
                                  + cloud_.constProps(spIdq).d()
                                );
                            const scalar omegaPQ =
                                0.5*
                                (
                                    cloud_.constProps(spIdp).omega()
                                  + cloud_.constProps(spIdq).omega()
                                );
                            const scalar massRatio =
                                cloud_.constProps(spIdp).mass()
                               /cloud_.constProps(spIdq).mass();

                            if
                            (
                                dsmcNSpeciesCum_[r][toOwned(celli)] > SMALL
                             && Ttra_.cell(celli) > SMALL
                            )
                            {
                                const scalar nDensQ =
                                    nSpeciesCum_[r][toOwned(celli)]
                                   /(mesh_.cellVolumes()[celli]*nAvCell(celli));
                                const scalar reducedMass =
                                    cloud_.constProps(spIdp).mass()
                                   *cloud_.constProps(spIdq).mass()
                                   /
                                    (
                                       cloud_.constProps(spIdp).mass()
                                     + cloud_.constProps(spIdq).mass()
                                    );

                                // Bird 1994, eq (4.76)
                                mfpFor(s) += pi*sqr(dPQ)*nDensQ
                                   *pow
                                    (
                                        mfpTref_/Ttra_.cell(celli), omegaPQ - 0.5
                                    )*sqrt(1.0+massRatio);

                                // Bird 1994, eq (4.74)
                                mcrFor(s) +=
                                    2.0*sqrt(pi)*sqr(dPQ)*nDensQ
                                   *pow
                                    (
                                        Ttra_.cell(celli)/mfpTref_, 1.0 - omegaPQ
                                    )
                                   *sqrt
                                    (
                                        2.0*kB*mfpTref_/reducedMass
                                    );
                            }
                        }

                        if (mfpFor(s) > SMALL)
                        {
                            mfpFor(s) = 1.0/mfpFor(s);
                        }
                    }

                    meanCollisionSeparation_()[celli] =
                    (
                        dsmcNCollsCum_[toOwned(celli)] > SMALL
                      ? collisionSeparation_[toOwned(celli)]/dsmcNCollsCum_[toOwned(celli)]
                      : GREAT
                    );

                    if (nCum_[toOwned(celli)] > SMALL)
                    {
                        // const scalar symmFactor = 2.0;
                        // TODO (s == r ? 1.0 : 2.0);
                        measuredCollisionRate_()[celli] = dsmcNCollsCum_[toOwned(celli)]
                            *cloud_.nParticles(celli)/(nCum_[toOwned(celli)]*deltaT);
                    }

                    if (rhoN_.cell(celli) > SMALL)
                    {
                        forAll(speciesIds_, i)
                        {
                            const scalar rhoNi = nSpeciesCum_[i][toOwned(celli)];

                            // Bird 1994, eq (4.77)
                            mfp_()[celli] += mfpFor(i)
                                *rhoNi/nCum_[toOwned(celli)];

                            // Bird 1994, eq (1.38)
                            meanCollisionRate_()[celli] +=
                                mcrFor(i)*rhoNi/nCum_[toOwned(celli)];
                        }
                    }

                    if (mfp_()[celli] < SMALL)
                    {
                        mfp_()[celli] = GREAT;
                    }

                    if (meanCollisionRate_()[celli] > SMALL)
                    {
                        meanCollisionTime_()[celli] =
                            1.0/meanCollisionRate_()[celli];
                        mctToDt_()[celli] = meanCollisionTime_()[celli]/deltaT;
                    }
                    else
                    {
                        meanCollisionTime_()[celli] = GREAT;
                        mctToDt_()[celli] = GREAT;
                    }

                    if (mfp_()[celli] != GREAT)
                    {
                        scalar maxCellDx = 0.0;
                        scalarField cellDx(3, 0.0);

                        const labelList& pLabels
                        (
                            cell(cloudCellFaces::faces(mesh_,celli).labels()).labels(mesh_.faces())
                        );
                        pointField pLocal(pLabels.size(), vector::zero);

                        forAll (pLabels, pointi)
                        {
                            pLocal[pointi] = mesh_.points()[pLabels[pointi]];
                        }

                        cellDx[0] = Foam::max(pLocal & vector(1,0,0))
                            - Foam::min(pLocal & vector(1,0,0));
                        cellDx[1] = Foam::max(pLocal & vector(0,1,0))
                            - Foam::min(pLocal & vector(0,1,0));
                        cellDx[2] = Foam::max(pLocal & vector(0,0,1))
                            - Foam::min(pLocal & vector(0,0,1));

                        maxCellDx = cellDx[0];

                        forAll(cellDx, dim)
                        {
                            if (cellDx[dim] > maxCellDx)
                            {
                                maxCellDx = cellDx[dim];
                            }
                        }

                        mfpToDx_()[celli] = mfp_()[celli]/maxCellDx;

                        SOF_()[celli] =
                        (
                            mfp_()[celli] > SMALL
                          ? meanCollisionSeparation_()[celli]/mfp_()[celli]
                          : 0.0
                        );
                    }
                    else
                    {
                        mfpToDx_()[celli] = GREAT;
                        SOF_()[celli] = GREAT;
                    }

                    // when few particles in cell, undesired refinement
                    // this condition should eliminates this problem
                    if (dsmcN_.cell(celli) >= 4.0)
                    {
                        DxToMfp_()[celli] = 1.0/mfpToDx_()[celli];
                    }
                }

                if (measureClassifications_)
                {
                    if (dsmcNCum_[toOwned(celli)] > SMALL)
                    {
                        classIDistribution_()[celli] = dsmcNClassICum_[toOwned(celli)]
                            /dsmcNCum_[toOwned(celli)];
                        classIIDistribution_()[celli] = dsmcNClassIICum_[toOwned(celli)]
                            /dsmcNCum_[toOwned(celli)];
                        classIIIDistribution_()[celli] = dsmcNClassIIICum_[toOwned(celli)]
                            /dsmcNCum_[toOwned(celli)];
                    }
                }

                if (measureErrors_)
                {
                    if
                    (
                         dsmcNMean_.cell(celli) > SMALL && Ma_.cell(celli) > SMALL
                      && gamma > SMALL && particleCv > SMALL
                    )
                    {
                        const scalar deno = sqrt(dsmcNMean_.cell(celli)*nAvCell(celli));
                        
                        densityError_()[celli] = 1.0/deno;
                        velocityError_()[celli] = 1.0/(deno*Ma_.cell(celli)*sqrt(gamma));
                        temperatureError_()[celli] = sqrt(kB/particleCv)/deno;
                        pressureError_()[celli] = sqrt(gamma)/deno;
                    }

                }
            } //- end loop over cells

            //- Computing boundary measurements: loop over all boundary patches
            forAll(rhoNBF_, j)
            {
                //- Determine of the type of patch: patch, wall, cyclic, ...
                const polyPatch& patch = mesh_.boundaryMesh()[j];
                const bool useOwnedOutputBoundaryFaces =
                    processorWrite
                 && cloud_.replicatedMeshActive()
                 && ownedBoundaryFaces_.size() == mesh_.boundaryMesh().size();
                
                const bool isWall = isA<wallPolyPatch>(patch);
                
                const bool isNonEmptyNonCyclic = isA<polyPatch>(patch)
                    && !isA<emptyPolyPatch>(patch)
                    && !isA<cyclicPolyPatch>(patch);

                if (isWall)
                {
                    //- Loop over all wall boundary faces
                    const label nFaces =
                        useOwnedOutputBoundaryFaces
                      ? ownedBoundaryFaces_[j].size()
                      : patch.size();

                    for (label facei = 0; facei < nFaces; ++facei)
                    {
                        const label k =
                            useOwnedOutputBoundaryFaces
                          ? ownedBoundaryFaces_[j][facei]
                          : facei;
                        const label celli = boundaryCells_[j][k];
                        
                        //- Initialise face fields
                        Tvib_.face(j, k, facei) = 0.0;
                        zetaVibBF_[j][k] = 0.0;
                        scalar molecularMassBF = 0.0;
                        scalar molarCvBF_trarot = 0.0;
                        scalar molarCpBF_trarot = 0.0;
                        
                        // Note: do not use the nParticles value that includes
                        // the RWF here. This is wrong because boundary
                        // measurements are performend during move steps. Hence
                        // radial weighting (if simulation is axisymmetric or
                        // spherical) is performed after the measurement. That
                        // is why the parcel RWFs are already included during
                        // the measurement step and we only need the FNUM value
                        // here.
                        const scalar nParticles = cloud_.coordSystem().dtModel()
                            .nParticles(j, k);

                        const scalar rhoNMean =
                            rhoNBF_[j][k]*nParticles/nAvTimeSteps;
                        const scalar rhoMMean =
                            rhoMBF_[j][k]*nParticles/nAvTimeSteps;
                        const scalar linearKEMean =
                            linearKEBF_[j][k]*nParticles/nAvTimeSteps;

                        rhoN_.face(j, k, facei) = rhoNMean;
                        rhoM_.face(j, k, facei) = rhoMMean;
                        
                        //- Instantaneous and sampled numbers of DSMC parcels
                        //  are that of the neighbouring cell
                        dsmcN_.face(j, k, facei) = dsmcN_.cell(celli);
                        dsmcNMean_.face(j, k, facei) = dsmcNMean_.cell(celli);

                        //- Translational energy mode and velocity
                        if (rhoMMean > VSMALL)
                        {
                            UMean_.face(j, k, facei) = momentumBF_[j][k]
                                /rhoMBF_[j][k];

                            Ttra_.face(j, k, facei) =
                                2.0/(3.0*kB*rhoNMean)*
                                (
                                    linearKEMean - 0.5*rhoMMean*
                                    (
                                        UMean_.readFace(j, k, facei)
                                      & UMean_.readFace(j, k, facei)
                                    )
                                );
                        }
                        else
                        {
                            UMean_.face(j, k, facei) = vector::zero;
                            Ttra_.face(j, k, facei) = 0.0;
                        }

                        //- Rotational energy mode
                        const scalar zetaRotTot =
                        (
                            rhoNBF_[j][k] > SMALL
                          ? zetaRotBF_[j][k]/rhoNBF_[j][k]
                          : 0.0
                        );

                        Trot_.face(j, k, facei) =
                        (
                            zetaRotBF_[j][k] > SMALL
                          ? 2.0*ErotBF_[j][k]/(kB*zetaRotBF_[j][k])
                          : 0.0
                        );

                        //- Vibrational energy mode: loop over all species
                        scalar moleculesRhoN = 0.0;
                        
                        forAll(speciesIds_, i)
                        {
                            const label spId = speciesIds_[i];
                            const label nVibMod =
                                cloud_.constProps(spId).nVibrationalModes();
                            
                            speciesZetaVibBF_[i][j][k] = 0.0;
                            speciesTvibBF_[i][j][k] = 0.0;
                            
                            scalar zetaByTvibMod = 0.0;
                            scalarList speciesZetaVibMod(nVibMod, 0.0);
                            scalarList speciesTvibMod(nVibMod, 0.0);

                            const label tvibCellI = toOwned(celli);
                            const bool enoughTvibSamples =
                                tvibCellI >= 0
                             && tvibCellI < dsmcNSpeciesCum_[i].size()
                             && dsmcNSpeciesCum_[i][tvibCellI] >= nMinParcelsTvib_;

                            if
                            (
                                nVibMod > 0
                             && enoughTvibSamples
                             && speciesRhoNBF_[i][j][k] > SMALL
                            )
                            {
                                moleculesRhoN += speciesRhoNBF_[i][j][k];
                            }

                            if
                            (
                                speciesRhoNBF_[i][j][k] > SMALL
                             && enoughTvibSamples
                            )
                            {
                                forAll(speciesZetaVibMod, mod)
                                {
                                    const scalar thetaV =
                                        cloud_.constProps(spId).thetaV()[mod];

                                    const scalar iMean =
                                        speciesEvibModBF_[i][mod][j][k]
                                       /(kB*thetaV*speciesRhoNBF_[i][j][k]);

                                    if (iMean > iMeanMinTvib_)
                                    {
                                        const scalar logFactor =
                                            log(1.0 + 1.0/iMean);
                                        
                                        speciesTvibMod[mod] = thetaV/logFactor;

                                        speciesZetaVibMod[mod] =
                                            2.0*iMean*logFactor;

                                        speciesZetaVibBF_[i][j][k] +=
                                            speciesZetaVibMod[mod];
                                            
                                        zetaByTvibMod += speciesZetaVibMod[mod]
                                            *speciesTvibMod[mod];
                                    }
                                }
                            }

                            if (speciesZetaVibBF_[i][j][k] > SMALL)
                            {
                                speciesTvibBF_[i][j][k] = zetaByTvibMod
                                    /speciesZetaVibBF_[i][j][k];
                                    
                                Tvib_.face(j, k, facei) +=
                                    speciesRhoNBF_[i][j][k]
                                   *speciesTvibBF_[i][j][k];

                                zetaVibBF_[j][k] +=
                                    speciesRhoNBF_[i][j][k]
                                   *speciesZetaVibBF_[i][j][k];
                            }
                        }

                        if (moleculesRhoN > SMALL)
                        {
                            Tvib_.face(j, k, facei) /= moleculesRhoN;
                            zetaVibBF_[j][k] /= moleculesRhoN;
                        }

                        //- Electronic energy mode // TODO Vincent
                        //  Removed temporarily - I don't trust this part
                        scalar zetaElecTot = 0.0;
                        Telec_.face(j, k, facei) = 0.0;

                        Tov_.face(j, k, facei) =
                            (
                                (3.0*Ttra_.readFace(j, k, facei))
                              + (zetaRotTot*Trot_.readFace(j, k, facei))
                              + (
                                    zetaVibBF_[j][k]
                                   *Tvib_.readFace(j, k, facei)
                                )
                              + (
                                    zetaElecTot
                                   *Telec_.readFace(j, k, facei)
                                )
                            )
                           /(
                                3.0 + zetaRotTot + zetaVibBF_[j][k]
                              + zetaElecTot
                            );

                        if (rhoNBF_[j][k] > SMALL)
                        {
                            //- Loop over all species
                            forAll(speciesIds_, i)
                            {
                                const label spId = speciesIds_[i];
                                
                                const scalar speciesZetaRotBF =
                                    cloud_.constProps(spId)
                                      .rotationalDegreesOfFreedom();

                                const scalar Xs =
                                    speciesRhoNBF_[i][j][k]/rhoNBF_[j][k];

                                molecularMassBF += Xs
                                    *cloud_.constProps(spId).mass();

                                //- Heat capacity at constant volume/(0.5*kB)
                                //  trans-rotational energy mode
                                molarCvBF_trarot += Xs*(3.0 + speciesZetaRotBF);

                                //- Heat capacity at constant pressure/(0.5*kB)
                                //  trans-rotational energy mode
                                molarCpBF_trarot += Xs*(5.0 + speciesZetaRotBF);
                            }

                            //- Mach number calculation
                            const scalar gasConstant = 
                                (
                                    rhoNBF_[j][k] > SMALL
                                 && Ttra_.readFace(j, k, facei) > SMALL
                                  ? kB/molecularMassBF
                                  : 0.0
                                );

                            const scalar gamma = molarCpBF_trarot/molarCvBF_trarot;

                            const scalar speedOfSound =
                                sqrt
                                (
                                    gamma*gasConstant*Ttra_.readFace(j, k, facei)
                                );

                            Ma_.face(j, k, facei) =
                                mag(UMean_.readFace(j, k, facei))/speedOfSound;
                        }
                        else
                        {
                            Ma_.face(j, k, facei) = 0.0;
                        }

                        //- Force density
                        fD_.face(j, k, facei) = fDBF_[j][k]/nAvTimeSteps;

                        //- Surface pressure
                        p_.face(j, k, facei) =
                            fD_.readFace(j, k, facei) & n_[j][k];
                            
                        //- Wall shear stress
                        tau_.face(j, k, facei) =
                            sqrt
                            (
                                sqr(fD_.readFace(j, k, facei) & t1_[j][k])
                              + sqr(fD_.readFace(j, k, facei) & t2_[j][k])
                            );
                            
                        //- Heat flux
                        q_.face(j, k, facei) = qBF_[j][k]/nAvTimeSteps;

                        if (writeWallPressureCoefficient_)
                        {
                            Cp_.face(j, k, facei) =
                                (
                                    p_.readFace(j, k, facei)
                                  - forceMomentPInf_
                                )/forceMomentQInf_;
                        }

                        if (writeForceMomentCoefficients_)
                        {
                            Ch_.face(j, k, facei) =
                                q_.readFace(j, k, facei)
                               /forceMomentHeatFluxInf_;
                        }
                        
                        //- ZeroGradient condition assumed for Optional fields
                        if (measureMeanFreePath_)
                        {
                            mfp_().boundaryFieldRef()[j][k] = mfp_()[celli];
                            SOF_().boundaryFieldRef()[j][k] = SOF_()[celli];
                            mfpToDx_().boundaryFieldRef()[j][k] = mfpToDx_()[celli];
                            meanCollisionRate_().boundaryFieldRef()[j][k] =
                                meanCollisionRate_()[celli];
                            meanCollisionTime_().boundaryFieldRef()[j][k] =
                                meanCollisionTime_()[celli];
                            mctToDt_().boundaryFieldRef()[j][k] = mctToDt_()[celli];
                        }
                    }
                }
                else if (isNonEmptyNonCyclic)
                {
                    //- Loop over all boundary faces and set zeroGradient
                    //  conditions
                    const label nFaces =
                        useOwnedOutputBoundaryFaces
                      ? ownedBoundaryFaces_[j].size()
                      : boundaryCells_[j].size();

                    for (label facei = 0; facei < nFaces; ++facei)
                    {
                        const label k =
                            useOwnedOutputBoundaryFaces
                          ? ownedBoundaryFaces_[j][facei]
                          : facei;
                        const label celli = boundaryCells_[j][k];

                        //- Instantaneous and sampled numbers of DSMC parcels
                        //  are that of the neighbouring cell
                        dsmcN_.face(j, k, facei) = dsmcN_.cell(celli);
                        dsmcNMean_.face(j, k, facei) =
                            dsmcNMean_.cell(celli);
                            
                        //- Number density and mass density fields
                        rhoN_.face(j, k, facei) = rhoN_.cell(celli);
                        rhoM_.face(j, k, facei) = rhoM_.cell(celli);
                        
                        //- Temperature fields
                        Ttra_.face(j, k, facei) = Ttra_.cell(celli);
                        Trot_.face(j, k, facei) = Trot_.cell(celli);
                        Tvib_.face(j, k, facei) = Tvib_.cell(celli);
                        Tov_.face(j, k, facei) = Tov_.cell(celli);
                        
                        //- Pressure, Mach and velocity fields
                        p_.face(j, k, facei) = p_.cell(celli);
                        Ma_.face(j, k, facei) = Ma_.cell(celli);
                        UMean_.face(j, k, facei) = UMean_.cell(celli);
                        
                        //- Optional fields
                        if (measureMeanFreePath_)
                        {
                            mfp_().boundaryFieldRef()[j][k] = mfp_()[celli];
                            SOF_().boundaryFieldRef()[j][k] = SOF_()[celli];
                            mfpToDx_().boundaryFieldRef()[j][k] = mfpToDx_()[celli];
                            meanCollisionRate_().boundaryFieldRef()[j][k] =
                                meanCollisionRate_()[celli];
                            meanCollisionTime_().boundaryFieldRef()[j][k] =
                                meanCollisionTime_()[celli];
                            mctToDt_().boundaryFieldRef()[j][k] = mctToDt_()[celli];
                        }
                        
                        if (measureHeatFluxShearStress_)
                        {
                            shearStressTensor_().boundaryFieldRef()[j][k] =
                                shearStressTensor_()[celli];
                            heatFluxVector_().boundaryFieldRef()[j][k] =
                                heatFluxVector_()[celli];
                            pressureTensor_().boundaryFieldRef()[j][k] =
                                pressureTensor_()[celli];
                        }
                        
                        if (measureClassifications_)
                        {
                            classIDistribution_().boundaryFieldRef()[j][k] =
                                classIDistribution_()[celli];
                            classIIDistribution_().boundaryFieldRef()[j][k] =
                                classIIDistribution_()[celli];
                            classIIIDistribution_().boundaryFieldRef()[j][k] =
                                classIIIDistribution_()[celli];
                        }
                    }
                }
            }

            if (doProfile)
            {
                profileOutputComputeWallTime_ +=
                    wallSeconds(outputComputeStart, wallClockNow());
            }

            const auto fieldWriteStart =
                doProfile ? wallClockNow() : std::chrono::steady_clock::time_point();

            if (writeForceMoment_)
            {
                vector totalForce(vector::zero);
                vector totalMoment(vector::zero);
                vectorField wallForces
                (
                    forceMomentWallPatchIds_.size(),
                    vector::zero
                );
                vectorField wallMoments
                (
                    forceMomentWallPatchIds_.size(),
                    vector::zero
                );
                const bool useOwnedForceMomentFaces =
                    processorWrite
                 && cloud_.replicatedMeshActive()
                 && ownedBoundaryFaces_.size() == mesh_.boundaryMesh().size();

                forAll(mesh_.boundaryMesh(), patchi)
                {
                    const polyPatch& patch = mesh_.boundaryMesh()[patchi];
                    const label wallPatchI = forceMomentWallPatchIndices_[patchi];

                    if (wallPatchI < 0)
                    {
                        continue;
                    }

                    const label nFaces =
                        useOwnedForceMomentFaces
                      ? ownedBoundaryFaces_[patchi].size()
                      : patch.size();

                    for (label localFaceI = 0; localFaceI < nFaces; ++localFaceI)
                    {
                        const label facei =
                            useOwnedForceMomentFaces
                          ? ownedBoundaryFaces_[patchi][localFaceI]
                          : localFaceI;
                        const label meshFacei = patch.start() + facei;
                        const vector faceForce =
                            fD_.readFace(patchi, facei, localFaceI)
                           *mag(mesh_.faceAreas()[meshFacei]);

                        const vector faceMoment =
                            (mesh_.faceCentres()[meshFacei]
                           - forceMomentReferencePoint_) ^ faceForce;

                        totalForce += faceForce;
                        totalMoment += faceMoment;
                        wallForces[wallPatchI] += faceForce;
                        wallMoments[wallPatchI] += faceMoment;
                    }
                }

                if (processorWrite || !cloud_.replicatedMeshActive())
                {
                    vectorField forceMoment
                    (
                        2 + 2*forceMomentWallPatchIds_.size(),
                        vector::zero
                    );
                    forceMoment[0] = totalForce;
                    forceMoment[1] = totalMoment;
                    forAll(forceMomentWallPatchIds_, wallPatchI)
                    {
                        forceMoment[2 + 2*wallPatchI] = wallForces[wallPatchI];
                        forceMoment[3 + 2*wallPatchI] = wallMoments[wallPatchI];
                    }
                    sumReduceField(forceMoment);
                    totalForce = forceMoment[0];
                    totalMoment = forceMoment[1];
                    forAll(forceMomentWallPatchIds_, wallPatchI)
                    {
                        wallForces[wallPatchI] = forceMoment[2 + 2*wallPatchI];
                        wallMoments[wallPatchI] = forceMoment[3 + 2*wallPatchI];
                    }
                }

                if (cloud_.isOutputRank())
                {
                    const fileName timePath
                    (
                        time_.time().path()/time_.time().timeName()
                    );
                    const fileName uniformPath(timePath/"uniform");
                    mkDir(timePath);
                    mkDir(uniformPath);

                    OFstream forceMomentFile
                    (
                        uniformPath/("forceMoment_" + fieldName_)
                    );

                    if (!forceMomentFile.good())
                    {
                        FatalErrorInFunction
                            << "Cannot write force and moment output for field "
                            << fieldName_ << " to " << uniformPath
                            << exit(FatalError);
                    }

                    forceMomentFile
                        << "FoamFile" << nl
                        << "{" << nl
                        << "    version     2.0;" << nl
                        << "    format      ascii;" << nl
                        << "    class       dictionary;" << nl
                        << "    location    \"" << time_.time().timeName()
                        << "/uniform\";" << nl
                        << "    object      forceMoment_" << fieldName_ << ";" << nl
                        << "}" << nl << nl
                        << "referencePoint " << forceMomentReferencePoint_ << ";" << nl
                        << "referencePointAutomatic "
                        << forceMomentReferencePointAutomatic_ << ";" << nl
                        << "patchSelection allWallPatches;" << nl
                        << "force " << totalForce << "; // N" << nl
                        << "moment " << totalMoment << "; // N m" << nl;

                    vector totalForceCoefficients(vector::zero);
                    vector totalMomentCoefficients(vector::zero);
                    if (writeForceMomentCoefficients_)
                    {
                        const scalar forceScale =
                            1.0/(forceMomentQInf_*forceMomentReferenceArea_);
                        const scalar momentScale =
                            forceScale/forceMomentReferenceLength_;

                        totalForceCoefficients = vector
                        (
                            (totalForce & forceMomentDragDirection_)*forceScale,
                            (totalForce & forceMomentLiftDirection_)*forceScale,
                            (totalForce & forceMomentSideDirection_)*forceScale
                        );
                        totalMomentCoefficients = vector
                        (
                            (totalMoment & forceMomentDragDirection_)*momentScale,
                            (totalMoment & forceMomentLiftDirection_)*momentScale,
                            (totalMoment & forceMomentSideDirection_)*momentScale
                        );

                        forceMomentFile
                            << nl << "coefficients" << nl << "{" << nl
                            << "    qInf " << forceMomentQInf_ << "; // Pa" << nl
                            << "    pInf " << forceMomentPInf_ << "; // Pa" << nl
                            << "    heatFluxInf " << forceMomentHeatFluxInf_
                            << "; // W/m2" << nl
                            << "    referenceArea " << forceMomentReferenceArea_
                            << "; // m2" << nl
                            << "    referenceLength "
                            << forceMomentReferenceLength_ << "; // m" << nl
                            << "    freestreamSource "
                            << forceMomentFreestreamSource_ << ";" << nl
                            << "    referenceAreaDefinition "
                            << forceMomentReferenceAreaDefinition_ << ";" << nl
                            << "    referenceLengthDefinition "
                            << forceMomentReferenceLengthDefinition_ << ";" << nl
                            << "    dragDirection " << forceMomentDragDirection_
                            << ";" << nl
                            << "    liftDirection " << forceMomentLiftDirection_
                            << ";" << nl
                            << "    sideDirection " << forceMomentSideDirection_
                            << ";" << nl
                            << "    CD " << totalForceCoefficients.x() << ";" << nl
                            << "    CL " << totalForceCoefficients.y() << ";" << nl
                            << "    CS " << totalForceCoefficients.z() << ";" << nl
                            << "    CMdrag " << totalMomentCoefficients.x()
                            << ";" << nl
                            << "    CMlift " << totalMomentCoefficients.y()
                            << ";" << nl
                            << "    CMside " << totalMomentCoefficients.z()
                            << ";" << nl
                            << "    CMglobal " << totalMoment*momentScale
                            << ";" << nl
                            << "}" << nl;
                    }

                    if (!forceMomentWallPatchIds_.empty())
                    {
                        forceMomentFile << nl << "wallPatches" << nl << "{" << nl;

                        forAll(forceMomentWallPatchIds_, wallPatchI)
                        {
                            const label patchi = forceMomentWallPatchIds_[wallPatchI];
                            forceMomentFile
                                << "    " << mesh_.boundaryMesh()[patchi].name()
                                << nl << "    {" << nl
                                << "        force " << wallForces[wallPatchI]
                                << "; // N" << nl
                                << "        moment " << wallMoments[wallPatchI]
                                << "; // N m" << nl;

                            if (writeForceMomentCoefficients_)
                            {
                                const scalar forceScale =
                                    1.0/
                                    (
                                        forceMomentQInf_
                                       *forceMomentReferenceArea_
                                    );
                                const scalar momentScale =
                                    forceScale/forceMomentReferenceLength_;
                                const vector wallForceCoefficients
                                (
                                    (wallForces[wallPatchI]
                                   & forceMomentDragDirection_)*forceScale,
                                    (wallForces[wallPatchI]
                                   & forceMomentLiftDirection_)*forceScale,
                                    (wallForces[wallPatchI]
                                   & forceMomentSideDirection_)*forceScale
                                );
                                const vector wallMomentCoefficients
                                (
                                    (wallMoments[wallPatchI]
                                   & forceMomentDragDirection_)*momentScale,
                                    (wallMoments[wallPatchI]
                                   & forceMomentLiftDirection_)*momentScale,
                                    (wallMoments[wallPatchI]
                                   & forceMomentSideDirection_)*momentScale
                                );

                                forceMomentFile
                                    << "        coefficients" << nl
                                    << "        {" << nl
                                    << "            CD "
                                    << wallForceCoefficients.x() << ";" << nl
                                    << "            CL "
                                    << wallForceCoefficients.y() << ";" << nl
                                    << "            CS "
                                    << wallForceCoefficients.z() << ";" << nl
                                    << "            CMdrag "
                                    << wallMomentCoefficients.x() << ";" << nl
                                    << "            CMlift "
                                    << wallMomentCoefficients.y() << ";" << nl
                                    << "            CMside "
                                    << wallMomentCoefficients.z() << ";" << nl
                                    << "            CMglobal "
                                    << wallMoments[wallPatchI]*momentScale
                                    << ";" << nl
                                    << "        }" << nl;
                            }

                            forceMomentFile << "    }" << nl;
                        }

                        forceMomentFile << "}" << nl;
                    }

                    Info<< "dsmcVolFields [" << fieldName_
                        << "]: force " << totalForce << " N, moment about "
                        << forceMomentReferencePoint_ << " " << totalMoment
                        << " N m";

                    if (writeForceMomentCoefficients_)
                    {
                        Info<< ", CD " << totalForceCoefficients.x()
                            << ", CL " << totalForceCoefficients.y()
                            << ", CS " << totalForceCoefficients.z()
                            << ", CMside " << totalMomentCoefficients.z();
                    }

                    Info<< endl;
                }
            }

            const bool writeDsmcN =
                outputFieldEnabled("dsmcN", dsmcN_.name());
            const bool writeDsmcNMean =
                outputFieldEnabled("dsmcNMean", dsmcNMean_.name());
            const bool writeRhoN =
                outputFieldEnabled("rhoN", rhoN_.name());
            const bool writeRhoM =
                outputFieldEnabled("rhoM", rhoM_.name());
            const bool writeP =
                outputFieldEnabled("p", p_.name());
            const bool writeTtra =
                outputFieldEnabled("Ttra", Ttra_.name());
            const bool writeU =
                outputFieldEnabled("U", UMean_.name());
            const bool writeMa =
                outputFieldEnabled("Ma", Ma_.name());
            const bool writeQ =
                outputFieldEnabled("wallHeatFlux", q_.name());
            const bool writeFD =
                outputFieldEnabled("fD", fD_.name());
            const bool writeTau =
                outputFieldEnabled("wallShearStress", tau_.name());
            const bool writeCp =
                writeWallPressureCoefficient_
             && outputFieldEnabled
                (
                    "wallPressureCoefficient",
                    Cp_.name(),
                    writeWallPressureCoefficient_
                );
            const bool writeCh =
                writeForceMomentCoefficients_
             && outputFieldEnabled
                (
                    "wallHeatFluxCoefficient",
                    Ch_.name(),
                    writeForceMomentCoefficients_
                );
            const bool writeTrot =
                outputFieldEnabled
                (
                    "Trot",
                    Trot_.name(),
                    writeRotationalTemperature_
                );
            const bool writeTvib =
                outputFieldEnabled
                (
                    "Tvib",
                    Tvib_.name(),
                    writeVibrationalTemperature_
                );
            const bool writeTelec =
                outputFieldEnabled
                (
                    "Telec",
                    Telec_.name(),
                    writeElectronicTemperature_
                );
            const bool writeTov =
                outputFieldEnabled
                (
                    "Tov",
                    Tov_.name(),
                    writeRotationalTemperature_
                 || writeVibrationalTemperature_
                 || writeElectronicTemperature_
                );
            const bool writeMfp =
                measureMeanFreePath_
             && outputFieldEnabled("mfp", mfp_().name(), measureMeanFreePath_);
            const bool writeMfpToDx =
                measureMeanFreePath_
             && outputFieldEnabled
                (
                    "mfpToDx",
                    mfpToDx_().name(),
                    measureMeanFreePath_
                );
            const bool writeMct =
                measureMeanFreePath_
             && outputFieldEnabled
                (
                    "mct",
                    meanCollisionTime_().name(),
                    measureMeanFreePath_
                );
            const bool writeMctToDt =
                measureMeanFreePath_
             && outputFieldEnabled
                (
                    "mctToDt",
                    mctToDt_().name(),
                    measureMeanFreePath_
                );
            const bool writeSOF =
                measureMeanFreePath_
             && outputFieldEnabled("SOFP", SOF_().name(), measureMeanFreePath_);
            const bool writeClassI =
                measureClassifications_
             && outputFieldEnabled
                (
                    "classIDistribution",
                    classIDistribution_().name(),
                    measureClassifications_
                );
            const bool writeClassII =
                measureClassifications_
             && outputFieldEnabled
                (
                    "classIIDistribution",
                    classIIDistribution_().name(),
                    measureClassifications_
                );
            const bool writeClassIII =
                measureClassifications_
             && outputFieldEnabled
                (
                    "classIIIDistribution",
                    classIIIDistribution_().name(),
                    measureClassifications_
                );
            const bool writeDensityError =
                measureErrors_
             && outputFieldEnabled
                (
                    "rhoMError",
                    densityError_().name(),
                    measureErrors_
                );
            const bool writeVelocityError =
                measureErrors_
             && outputFieldEnabled
                (
                    "UError",
                    velocityError_().name(),
                    measureErrors_
                );
            const bool writeTemperatureError =
                measureErrors_
             && outputFieldEnabled
                (
                    "TError",
                    temperatureError_().name(),
                    measureErrors_
                );
            const bool writePressureError =
                measureErrors_
             && outputFieldEnabled
                (
                    "pError",
                    pressureError_().name(),
                    measureErrors_
                );
            const bool writeHeatFluxVector =
                measureHeatFluxShearStress_
             && outputFieldEnabled
                (
                    "heatFluxVector",
                    heatFluxVector_().name(),
                    measureHeatFluxShearStress_
                );
            const bool writePressureTensor =
                measureHeatFluxShearStress_
             && outputFieldEnabled
                (
                    "pressureTensor",
                    pressureTensor_().name(),
                    measureHeatFluxShearStress_
                );
            const bool writeShearStressTensor =
                measureHeatFluxShearStress_
             && outputFieldEnabled
                (
                    "shearStressTensor",
                    shearStressTensor_().name(),
                    measureHeatFluxShearStress_
                );

            dsmcN_.select(writeDsmcN);
            dsmcNMean_.select(writeDsmcNMean);
            rhoN_.select(writeRhoN);
            rhoM_.select(writeRhoM);
            p_.select(writeP);
            Ttra_.select(writeTtra);
            UMean_.select(writeU);
            Ma_.select(writeMa);
            q_.select(writeQ);
            fD_.select(writeFD);
            tau_.select(writeTau);
            Cp_.select(writeCp);
            Ch_.select(writeCh);
            Trot_.select(writeTrot);
            Tvib_.select(writeTvib);
            Telec_.select(writeTelec);
            Tov_.select(writeTov);
            if (mfp_.valid()) setProcessorWriteOpt(mfp_(), writeMfp);
            if (mfpToDx_.valid()) setProcessorWriteOpt(mfpToDx_(), writeMfpToDx);
            if (meanCollisionTime_.valid()) setProcessorWriteOpt(meanCollisionTime_(), writeMct);
            if (mctToDt_.valid()) setProcessorWriteOpt(mctToDt_(), writeMctToDt);
            if (SOF_.valid()) setProcessorWriteOpt(SOF_(), writeSOF);
            if (classIDistribution_.valid()) setProcessorWriteOpt(classIDistribution_(), writeClassI);
            if (classIIDistribution_.valid()) setProcessorWriteOpt(classIIDistribution_(), writeClassII);
            if (classIIIDistribution_.valid()) setProcessorWriteOpt(classIIIDistribution_(), writeClassIII);
            if (densityError_.valid()) setProcessorWriteOpt(densityError_(), writeDensityError);
            if (velocityError_.valid()) setProcessorWriteOpt(velocityError_(), writeVelocityError);
            if (temperatureError_.valid()) setProcessorWriteOpt(temperatureError_(), writeTemperatureError);
            if (pressureError_.valid()) setProcessorWriteOpt(pressureError_(), writePressureError);
            if (heatFluxVector_.valid()) setProcessorWriteOpt(heatFluxVector_(), writeHeatFluxVector);
            if (pressureTensor_.valid()) setProcessorWriteOpt(pressureTensor_(), writePressureTensor);
            if (shearStressTensor_.valid()) setProcessorWriteOpt(shearStressTensor_(), writeShearStressTensor);

            if (processorWrite)
            {
                // Processor output consumes writeOpt as a decompose/write filter.
            }
            else
            {
                //- Write solution fields
                if (writeP) p_().write();
                if (writeTtra) Ttra_().write();
                if (writeU) UMean_().write();
                if (writeMa) Ma_().write();
                if (writeQ) q_().write();
                if (writeFD) fD_().write();
                if (writeTau) tau_().write();
                if (writeCp) Cp_->write();
                if (writeCh) Ch_->write();
                if (writeTrot) Trot_().write();
                if (writeTvib) Tvib_().write();
                if (writeTelec) Telec_().write();
                if (writeTov) Tov_().write();
                if (writeMfp) mfp_().write();
                if (writeMfpToDx) mfpToDx_().write();
                if (writeMct) meanCollisionTime_().write();
                if (writeMctToDt) mctToDt_().write();
                if (writeSOF) SOF_().write();
                if (writeClassI) classIDistribution_().write();
                if (writeClassII) classIIDistribution_().write();
                if (writeClassIII) classIIIDistribution_().write();
                if (writeDensityError) densityError_().write();
                if (writeVelocityError) velocityError_().write();
                if (writeTemperatureError) temperatureError_().write();
                if (writePressureError) pressureError_().write();
                if (writeHeatFluxVector) heatFluxVector_().write();
                if (writePressureTensor) pressureTensor_().write();
                if (writeShearStressTensor) shearStressTensor_().write();
            }

            if (doProfile)
            {
                profileFieldWriteWallTime_ +=
                    wallSeconds(fieldWriteStart, wallClockNow());
            }
        }
        }
        
        // cellwindow: the averaging steps of the owned cells at this output
        windowReport("output");

        //- Reset fields after printing the instantaneous solution ... or
        //  continue sampling
        const bool resetAtOutput = time_.resetFieldsAtOutput();
        const auto outputResetStart =
            doProfile ? wallClockNow() : std::chrono::steady_clock::time_point();
        if (resetAtOutput)
        {
            nTimeSteps_ = 0.0;
            if (cellWindowStart_.size())
            {
                cellWindowStart_ = 0.0;
            }
            if (windowDiag_)
            {
                diagShadow_ = 0.0;
                diagBase_ = 0.0;
                diagStepSampled_.clear();
                diagDropped_ = 0.0;
            }

            // M4: measuredCollisionRate_ is a GeoField (full mesh size);
            // zero it over all cells independently of the cumulative
            // storage layout.  It only exists when measureMeanFreePath_ is
            // enabled (M2: lazily constructed).
            if (measuredCollisionRate_.valid())
            {
                forAll(measuredCollisionRate_(), gCelli)
                {
                    measuredCollisionRate_()[gCelli] = 0.0;
                }
            }

            forAll(dsmcNCum_, celli)
            {
                dsmcNCum_[celli] = 0.0;
                if (allocateHeatFluxCumArrays())
                {
                    dsmcMCum_[celli] = 0.0;
                }
                if (keepDeadCumArrays())
                {
                    dsmcLinearKECum_[celli] = 0.0;
                    dsmcMomentumCum_[celli] = vector::zero;
                }
                dsmcErotCum_[celli] = 0.0;
                dsmcZetaRotCum_[celli] = 0.0;
                if (keepDeadCumArrays())
                {
                    dsmcNElecLvlCum_[celli] = 0.0;
                }
                if (allocateClassificationCumArrays())
                {
                    dsmcNClassICum_[celli] = 0.0;
                    dsmcNClassIICum_[celli] = 0.0;
                    dsmcNClassIIICum_[celli] = 0.0;
                }
                if (allocateMeanFreePathCumArrays())
                {
                    collisionSeparation_[celli] = 0.0;
                    dsmcNCollsCum_[celli] = 0.0;
                }
                if (allocateHeatFluxCumArrays())
                {
                    dsmcMuuCum_[celli] = 0.0;
                    dsmcMuvCum_[celli] = 0.0;
                    dsmcMuwCum_[celli] = 0.0;
                    dsmcMvvCum_[celli] = 0.0;
                    dsmcMvwCum_[celli] = 0.0;
                    dsmcMwwCum_[celli] = 0.0;
                    dsmcMccCum_[celli] = 0.0;
                    dsmcMccuCum_[celli] = 0.0;
                    dsmcMccvCum_[celli] = 0.0;
                    dsmcMccwCum_[celli] = 0.0;
                    dsmcEuCum_[celli] = 0.0;
                    dsmcEvCum_[celli] = 0.0;
                    dsmcEwCum_[celli] = 0.0;
                    dsmcECum_[celli] = 0.0;
                }
                zetaVib_[celli] = 0.0;
                nCum_[celli] = 0.0;
                mCum_[celli] = 0.0;
                momentumCum_[celli] = vector::zero;
                linearKECum_[celli] = 0.0;
            }

            forAll(speciesIds_, i)
            {
                forAll(dsmcNSpeciesCum_[i], celli)
                {
                    dsmcNSpeciesCum_[i][celli] = 0.0;
                    nSpeciesCum_[i][celli] = 0.0;
                    if (keepDeadCumArrays())
                    {
                        dsmcMccSpeciesCum_[i][celli] = 0.0;
                    }
                    if (allocateOutputScratchArrays())
                    {
                        speciesMfp_[i][celli] = 0.0;
                        speciesMcr_[i][celli] = 0.0;
                    }
                    if (keepDeadCumArrays())
                    {
                        speciesTvib_[i][celli] = 0.0;
                        dsmcSpeciesEelecCum_[i][celli] = 0.0;
                        dsmcNGrndElecLvlSpeciesCum_[i][celli] = 0.0;
                        dsmcN1stElecLvlSpeciesCum_[i][celli] = 0.0;
                    }
                }

                forAll(dsmcSpeciesEvibModCum_[i], mod)
                {
                    forAll(dsmcSpeciesEvibModCum_[i][mod], celli)
                    {
                        dsmcSpeciesEvibModCum_[i][mod][celli] = 0.0;
                    }
                }
            }

            //- Reset boundary information
            forAll(rhoNBF_, j)
            {
                rhoNBF_[j] = 0.0;
                rhoMBF_[j] = 0.0;
                linearKEBF_[j] = 0.0;
                rhoNIntBF_[j] = 0.0;
                
                ErotBF_[j] = 0.0;
                zetaRotBF_[j] = 0.0;
                zetaVibBF_[j] = 0.0;
                rhoNElecBF_[j] = 0.0;
                
                qBF_[j] = 0.0;
                fDBF_[j] = vector::zero;
                momentumBF_[j] = vector::zero;
            }

            forAll(speciesIds_, i)
            {
                forAll(speciesTvibBF_[i], j)
                {
                    speciesRhoNBF_[i][j] = 0.0;
                    speciesMccBF_[i][j] = 0.0;
                    speciesEvibBF_[i][j] = 0.0;
                    speciesTvibBF_[i][j] = 0.0;
                    speciesZetaVibBF_[i][j] = 0.0;
                    speciesEelecBF_[i][j] = 0.0;
                }
                
                forAll(speciesEvibModBF_[i], mod)
                {
                    forAll(speciesEvibModBF_[i][mod], j)
                    {
                        speciesEvibModBF_[i][mod][j] = 0.0;
                    }
                }
            }
        }

        if (doProfile && resetAtOutput)
        {
            profileOutputResetWallTime_ +=
                wallSeconds(outputResetStart, wallClockNow());
        }

        if (averagingAcrossManyRuns_ && !time_.resetFieldsAtOutput())
        {
            writeOut();
        }

        if (restoreLocalAfterOutput)
        {
            const auto outputRestoreStart =
                doProfile ? wallClockNow() : std::chrono::steady_clock::time_point();
            restoreField(dsmcNCum_, localDsmcNCum);
            restoreField(nCum_, localNCum);
            if (keepDeadCumArrays())
            {
                restoreField(dsmcNElecLvlCum_, localDsmcNElecLvlCum);
            }
            if (allocateHeatFluxCumArrays())
            {
                restoreField(dsmcMCum_, localDsmcMCum);
            }
            restoreField(mCum_, localMCum);
            if (keepDeadCumArrays())
            {
                restoreField(dsmcLinearKECum_, localDsmcLinearKECum);
            }
            restoreField(linearKECum_, localLinearKECum);
            restoreField(dsmcErotCum_, localDsmcErotCum);
            restoreField(dsmcZetaRotCum_, localDsmcZetaRotCum);
            if (allocateHeatFluxCumArrays())
            {
                restoreField(dsmcMuuCum_, localDsmcMuuCum);
                restoreField(dsmcMuvCum_, localDsmcMuvCum);
                restoreField(dsmcMuwCum_, localDsmcMuwCum);
                restoreField(dsmcMvvCum_, localDsmcMvvCum);
                restoreField(dsmcMvwCum_, localDsmcMvwCum);
                restoreField(dsmcMwwCum_, localDsmcMwwCum);
                restoreField(dsmcMccCum_, localDsmcMccCum);
                restoreField(dsmcMccuCum_, localDsmcMccuCum);
                restoreField(dsmcMccvCum_, localDsmcMccvCum);
                restoreField(dsmcMccwCum_, localDsmcMccwCum);
                restoreField(dsmcEuCum_, localDsmcEuCum);
                restoreField(dsmcEvCum_, localDsmcEvCum);
                restoreField(dsmcEwCum_, localDsmcEwCum);
                restoreField(dsmcECum_, localDsmcECum);
            }
            restoreField(zetaVib_, localZetaVib);
            if (allocateClassificationCumArrays())
            {
                restoreField(dsmcNClassICum_, localDsmcNClassICum);
                restoreField(dsmcNClassIICum_, localDsmcNClassIICum);
                restoreField(dsmcNClassIIICum_, localDsmcNClassIIICum);
            }
            if (allocateMeanFreePathCumArrays())
            {
                restoreField(collisionSeparation_, localCollisionSeparation);
                restoreField(dsmcNCollsCum_, localDsmcNCollsCum);
            }
            if (keepDeadCumArrays())
            {
                restoreField(dsmcMomentumCum_, localDsmcMomentumCum);
            }
            restoreField(momentumCum_, localMomentumCum);

            if (keepDeadCumArrays())
            {
                restoreFieldList(dsmcSpeciesEelecCum_, localDsmcSpeciesEelecCum);
            }
            restoreFieldList(dsmcNSpeciesCum_, localDsmcNSpeciesCum);
            restoreFieldList(nSpeciesCum_, localNSpeciesCum);
            if (keepDeadCumArrays())
            {
                restoreFieldList(dsmcMccSpeciesCum_, localDsmcMccSpeciesCum);
                restoreFieldList
                (
                    dsmcNGrndElecLvlSpeciesCum_,
                    localDsmcNGrndElecLvlSpeciesCum
                );
                restoreFieldList
                (
                    dsmcN1stElecLvlSpeciesCum_,
                    localDsmcN1stElecLvlSpeciesCum
                );
            }
            restoreFieldListList
            (
                dsmcSpeciesEvibModCum_,
                localDsmcSpeciesEvibModCum
            );

            restoreFieldList(rhoNBF_, localRhoNBF);
            restoreFieldList(rhoMBF_, localRhoMBF);
            restoreFieldList(linearKEBF_, localLinearKEBF);
            restoreFieldList(ErotBF_, localErotBF);
            restoreFieldList(zetaRotBF_, localZetaRotBF);
            restoreFieldList(qBF_, localQBF);
            restoreFieldList(zetaVibBF_, localZetaVibBF);
            restoreFieldList(rhoNIntBF_, localRhoNIntBF);
            restoreFieldList(rhoNElecBF_, localRhoNElecBF);
            restoreFieldList(momentumBF_, localMomentumBF);
            restoreFieldList(fDBF_, localFDBF);

            restoreFieldListList(speciesEvibBF_, localSpeciesEvibBF);
            restoreFieldListList(speciesEelecBF_, localSpeciesEelecBF);
            restoreFieldListList(speciesRhoNBF_, localSpeciesRhoNBF);
            restoreFieldListList(speciesMccBF_, localSpeciesMccBF);
            restoreFieldListListList
            (
                speciesEvibModBF_,
                localSpeciesEvibModBF
            );

            if (doProfile)
            {
                profileOutputRestoreWallTime_ +=
                    wallSeconds(outputRestoreStart, wallClockNow());
            }
        }

        if (doProfile)
        {
            profileOutputTimeWallTime_ +=
                wallSeconds(outputTimeStart, wallClockNow());
        }
    }

    if
    (
        profileDetailEnabled_
	     && !finalProfilePrinted_
	     && time_.time().value() >= time_.time().endTime().value() - SMALL
	    )
    {
        finalProfilePrinted_ = true;
        // §10.1.1: the printed values are the output rank's LOCAL
        // cumulative timers.  Reduce max+argmax over ranks so the
        // numbers can be quoted as full-rank maxima.
        auto maxWithRank = [](double local) -> std::pair<double, int>
        {
            double v = local;
            int r = 0;
            int mpiInit = 0;
            MPI_Initialized(&mpiInit);
            if (!mpiInit)
            {
                // Serial run: MPI is not initialised, return the local value
                // (clean H8; the reduce below would be undefined).
                return std::make_pair(v, r);
            }
            MPI_Allreduce(&local, &v, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
            // argmax via MAXLOC semantics on a packed struct
            struct DV { double v; int r; } in, out;
            in.v = local;
            MPI_Comm_rank(MPI_COMM_WORLD, &in.r);
            MPI_Allreduce(&in, &out, 1, MPI_DOUBLE_INT, MPI_MAXLOC,
                          MPI_COMM_WORLD);
            v = out.v;
            r = out.r;
            return {v, r};
        };
        const auto sampleAccMax = maxWithRank(profileSampleAccumWallTime_);
        const auto cacheBuildMax = maxWithRank(profileSharedCacheBuildWallTime_);
        const auto parcelAccMax = maxWithRank(profileSharedCacheParcelAccumWallTime_);
        const auto combineMax = maxWithRank(profileFieldCombineWallTime_);
        const auto cellRedMax = maxWithRank(profileCellReduceWallTime_);
        const auto bndAccMax = maxWithRank(profileBoundaryAccumWallTime_);
        const auto deferrSumMax = maxWithRank
        (
            profileFieldCombineWallTime_
          + profileCellReduceWallTime_
          + profileBoundaryAccumWallTime_
        );
        // The reductions above are collective; only the output rank
        // prints.  (Per-rank Info does not reach job stdout anyway.)
        if (cloud_.isOutputRank())
        Info<< "dsmcVolFields final profiling [" << fieldName_ << "]" << nl
            << "    calls                 = " << profileCalls_ << nl
            << "    sample accumulation   = " << profileSampleAccumWallTime_ << " s"
            << " (max " << sampleAccMax.first << " s @r" << sampleAccMax.second << ")" << nl
            << "    shared cache build    = " << profileSharedCacheBuildWallTime_ << " s"
            << " (max " << cacheBuildMax.first << " s @r" << cacheBuildMax.second << ")" << nl
            << "      cache allocate      = " << profileSharedCacheAllocateWallTime_ << " s" << nl
            << "      cache reset         = " << profileSharedCacheResetWallTime_ << " s" << nl
            << "      parcel accumulate   = " << profileSharedCacheParcelAccumWallTime_ << " s"
            << " (max " << parcelAccMax.first << " s @r" << parcelAccMax.second << ")" << nl
            << "    field combine         = " << profileFieldCombineWallTime_ << " s"
            << " (max " << combineMax.first << " s @r" << combineMax.second << ")" << nl
            << "    cell reduction        = " << profileCellReduceWallTime_ << " s"
            << " (max " << cellRedMax.first << " s @r" << cellRedMax.second << ")" << nl
            << "    boundary accumulation = " << profileBoundaryAccumWallTime_ << " s"
            << " (max " << bndAccMax.first << " s @r" << bndAccMax.second << ")" << nl
            << "    deferrable sum (combine+reduce+boundary) max = "
            << deferrSumMax.first << " s @r" << deferrSumMax.second << nl
            << "    output snapshot       = " << profileOutputSnapshotWallTime_ << " s" << nl
            << "    output reduce         = " << profileOutputReduceWallTime_ << " s" << nl
            << "    output compute        = " << profileOutputComputeWallTime_ << " s" << nl
            << "    field writes          = " << profileFieldWriteWallTime_ << " s" << nl
            << "    output reset          = " << profileOutputResetWallTime_ << " s" << nl
            << "    output restore        = " << profileOutputRestoreWallTime_ << " s" << nl
            << "    output-time block     = " << profileOutputTimeWallTime_ << " s" << nl
            << "      detail sample cells = " << profileSharedCacheDetailSampleCells_ << nl
            << "      detail sample parcels = " << profileSharedCacheDetailSampleParcels_ << nl
            << "      base accum (sampled)= " << profileSharedCacheBaseAccumWallTime_ << " s" << nl
            << "      vib accum (sampled) = " << profileSharedCacheVibAccumWallTime_ << " s" << nl
            << "      electronic (sampled)= " << profileSharedCacheElectronicAccumWallTime_ << " s" << nl
            << "      class accum (sampled)= " << profileSharedCacheClassAccumWallTime_ << " s" << nl
            << endl;
    }
}


//- reset fields when mesh is edited
void dsmcVolFields::resetField()
{
    // M4: align the cumulative storage with the current owned-cell set
    // before resizing (also invalidates any stale owner version).
    initOwnedStorage(true, false);

    const label nCells =
        ownedStorageActive_
      ? cloud_.replicatedMesh().myCells().size()
      : mesh_.nCells();

    nTimeSteps_ = 0.0;
    if (cellWindowEnabled_ && ownedStorageActive_)
    {
        cellWindowStart_.clear();
        cellWindowStart_.setSize(nCells, 0.0);
    }
    if (windowDiag_ && ownedStorageActive_)
    {
        diagShadow_ = 0.0;
        diagBase_ = 0.0;
        diagStepSampled_.clear();
        diagDropped_ = 0.0;
    }

    //- Reset volume information
    dsmcNCum_.clear();
    dsmcMCum_.clear();
    dsmcLinearKECum_.clear();
    dsmcMomentumCum_.clear();
    dsmcErotCum_.clear();
    dsmcZetaRotCum_.clear();
    dsmcNElecLvlCum_.clear();
    dsmcNClassICum_.clear();
    dsmcNClassIICum_.clear();
    dsmcNClassIIICum_.clear();
    collisionSeparation_.clear();
    dsmcNCollsCum_.clear();
    dsmcMuuCum_.clear();
    dsmcMuvCum_.clear();
    dsmcMuwCum_.clear();
    dsmcMvvCum_.clear();
    dsmcMvwCum_.clear();
    dsmcMwwCum_.clear();
    dsmcMccCum_.clear();
    dsmcMccuCum_.clear();
    dsmcMccvCum_.clear();
    dsmcMccwCum_.clear();
    dsmcEuCum_.clear();
    dsmcEvCum_.clear();
    dsmcEwCum_.clear();
    dsmcECum_.clear();
    zetaVib_.clear();
    nCum_.clear();
    mCum_.clear();
    momentumCum_.clear();
    linearKECum_.clear();

    dsmcNCum_.setSize(nCells, 0.0);
    if (allocateHeatFluxCumArrays())
    {
        dsmcMCum_.setSize(nCells, 0.0);
    }
    if (keepDeadCumArrays())
    {
        dsmcLinearKECum_.setSize(nCells, 0.0);
        dsmcMomentumCum_.setSize(nCells, vector::zero);
    }
    dsmcErotCum_.setSize(nCells, 0.0);
    dsmcZetaRotCum_.setSize(nCells, 0.0);
    if (keepDeadCumArrays())
    {
        dsmcNElecLvlCum_.setSize(nCells, 0.0);
    }
    if (allocateClassificationCumArrays())
    {
        dsmcNClassICum_.setSize(nCells, 0.0);
        dsmcNClassIICum_.setSize(nCells, 0.0);
        dsmcNClassIIICum_.setSize(nCells, 0.0);
    }
    if (allocateMeanFreePathCumArrays())
    {
        collisionSeparation_.setSize(nCells, 0.0);
        dsmcNCollsCum_.setSize(nCells, 0.0);
    }
    if (measuredCollisionRate_.empty())
    {
        measuredCollisionRate_.reset
        (
            new volScalarField
            (
                IOobject
                (
                    "measuredCollisionRate_"+ fieldName_,
                    time_.time().timeName(),
                    mesh_,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                mesh_,
                dimensionedScalar("0.0", dimensionSet(0, 0, -1, 0, 0), 0.0)
            )
        );
    }
    measuredCollisionRate_() = 0.0;
    if (allocateHeatFluxCumArrays())
    {
        dsmcMuuCum_.setSize(nCells, 0.0);
        dsmcMuvCum_.setSize(nCells, 0.0);
        dsmcMuwCum_.setSize(nCells, 0.0);
        dsmcMvvCum_.setSize(nCells, 0.0);
        dsmcMvwCum_.setSize(nCells, 0.0);
        dsmcMwwCum_.setSize(nCells, 0.0);
        dsmcMccCum_.setSize(nCells, 0.0);
        dsmcMccuCum_.setSize(nCells, 0.0);
        dsmcMccvCum_.setSize(nCells, 0.0);
        dsmcMccwCum_.setSize(nCells, 0.0);
        dsmcEuCum_.setSize(nCells, 0.0);
        dsmcEvCum_.setSize(nCells, 0.0);
        dsmcEwCum_.setSize(nCells, 0.0);
        dsmcECum_.setSize(nCells, 0.0);
    }
    zetaVib_.setSize(nCells, 0.0);
    nCum_.setSize(nCells, 0.0);
    mCum_.setSize(nCells, 0.0);
    momentumCum_.setSize(nCells, vector::zero);
    linearKECum_.setSize(nCells, 0.0);

    forAll(speciesIds_, i)
    {
        dsmcNSpeciesCum_[i].clear();
        nSpeciesCum_[i].clear();
        if (keepDeadCumArrays())
        {
            dsmcMccSpeciesCum_[i].clear();
        }
        if (allocateOutputScratchArrays())
        {
            speciesMfp_[i].clear();
            speciesMcr_[i].clear();
        }
        if (keepDeadCumArrays())
        {
            speciesTvib_[i].clear();
            dsmcSpeciesEelecCum_[i].clear();
            dsmcNGrndElecLvlSpeciesCum_[i].clear();
            dsmcN1stElecLvlSpeciesCum_[i].clear();
        }

        dsmcNSpeciesCum_[i].setSize(nCells, 0.0);
        nSpeciesCum_[i].setSize(nCells, 0.0);
        if (keepDeadCumArrays())
        {
            dsmcMccSpeciesCum_[i].setSize(nCells, 0.0);
        }
        if (allocateOutputScratchArrays())
        {
            speciesMfp_[i].setSize(nCells, 0.0);
            speciesMcr_[i].setSize(nCells, 0.0);
        }
        if (keepDeadCumArrays())
        {
            speciesTvib_[i].setSize(nCells, 0.0);
            dsmcSpeciesEelecCum_[i].setSize(nCells, 0.0);
            dsmcNGrndElecLvlSpeciesCum_[i].setSize(nCells, 0.0);
            dsmcN1stElecLvlSpeciesCum_[i].setSize(nCells, 0.0);
        }
        
        forAll(dsmcSpeciesEvibModCum_[i], mod)
        {
           dsmcSpeciesEvibModCum_[i][mod].clear();
           dsmcSpeciesEvibModCum_[i][mod].setSize(nCells, 0.0);
        }
    }

    //- Reset boundary information
    forAll(mesh_.boundaryMesh(), j)
    {
        const polyPatch& patch = mesh_.boundaryMesh()[j];
        const label nFaces = patch.size();

        rhoNBF_[j].clear();
        rhoMBF_[j].clear();
        linearKEBF_[j].clear();
        momentumBF_[j].clear();
        ErotBF_[j].clear();
        zetaRotBF_[j].clear();
        qBF_[j].clear();
        fDBF_[j].clear();
        zetaVibBF_[j].clear();
        rhoNIntBF_[j].clear();
        rhoNElecBF_[j].clear();

        n_[j].clear();
        t1_[j].clear();
        t2_[j].clear();

        rhoNBF_[j].setSize(nFaces, 0.0);
        rhoMBF_[j].setSize(nFaces, 0.0);
        linearKEBF_[j].setSize(nFaces, 0.0);
        momentumBF_[j].setSize(nFaces, vector::zero);
        ErotBF_[j].setSize(nFaces, 0.0);
        zetaRotBF_[j].setSize(nFaces, 0.0);
        qBF_[j].setSize(nFaces, 0.0);
        fDBF_[j].setSize(nFaces, vector::zero);
        zetaVibBF_[j].setSize(nFaces, 0.0);
        rhoNIntBF_[j].setSize(nFaces, 0.0);
        rhoNElecBF_[j].setSize(nFaces, 0.0);

        n_[j].setSize(nFaces, vector::zero);
        t1_[j].setSize(nFaces, vector::zero);
        t2_[j].setSize(nFaces, vector::zero);
    }

    forAll(speciesIds_, i)
    {
        const label nPatches = mesh_.boundaryMesh().size();
        
        speciesEvibBF_[i].clear();
        speciesEelecBF_[i].clear();
        speciesRhoNBF_[i].clear();
        speciesMccBF_[i].clear();
        speciesTvibBF_[i].clear();
        speciesZetaVibBF_[i].clear();
        speciesEvibModBF_[i].clear();

        speciesRhoNBF_[i].setSize(nPatches);
        speciesMccBF_[i].setSize(nPatches);
        speciesEvibBF_[i].setSize(nPatches);
        speciesTvibBF_[i].setSize(nPatches);
        speciesZetaVibBF_[i].setSize(nPatches);
        speciesEelecBF_[i].setSize(nPatches);

        forAll(mesh_.boundaryMesh(), j)
        {
            const polyPatch& patch = mesh_.boundaryMesh()[j];
            const label nFaces = patch.size();

            speciesRhoNBF_[i][j].clear();
            speciesMccBF_[i][j].clear();
            speciesEvibBF_[i][j].clear();
            speciesTvibBF_[i][j].clear();
            speciesZetaVibBF_[i][j].clear();
            speciesEelecBF_[i][j].clear();

            speciesRhoNBF_[i][j].setSize(nFaces, 0.0);
            speciesMccBF_[i][j].setSize(nFaces, 0.0);
            speciesEvibBF_[i][j].setSize(nFaces, 0.0);
            speciesTvibBF_[i][j].setSize(nFaces, 0.0);
            speciesZetaVibBF_[i][j].setSize(nFaces, 0.0);
            speciesEelecBF_[i][j].setSize(nFaces, 0.0);
        }

        forAll(speciesEvibModBF_[i], mod)
        {
            const label nPatches = mesh_.boundaryMesh().size();
            speciesEvibModBF_[i][mod].setSize(nPatches);

            forAll(speciesEvibModBF_[i][mod], j)
            {
                const polyPatch& patch = mesh_.boundaryMesh()[j];
                const label nFaces = patch.size();
                speciesEvibModBF_[i][mod][j].setSize(nFaces, 0.0);
            }
        }
    }

    forAll(boundaryCells_, j)
    {
        const polyPatch& patch = mesh_.boundaryMesh()[j];
        const label nFaces = patch.size();

        boundaryCells_[j].clear();
        boundaryCells_[j].setSize(nFaces);

        forAll(boundaryCells_[j], k)
        {
            boundaryCells_[j][k] = patch.faceCells()[k];
        }
    }
}


void dsmcVolFields::writeField()
{}


void dsmcVolFields::updateProperties(const dictionary& newDict)
{
    //- the main properties should be updated first
    updateBasicFieldProperties(newDict);

    const dictionary& controlDict = mesh_.time().controlDict();

    const bool hasManualForceMomentCoefficients =
        controlDict.found("forceMomentCoefficients");
    const bool writeAutomaticForceMomentCoefficients =
        controlDict.lookupOrDefault<bool>
        (
            "writeForceMomentCoefficients",
            true
        );

    // Force, moment, and coefficients are enabled by default.  Explicit
    // switches remain available for cases that need to disable the output.
    writeForceMoment_ =
        controlDict.lookupOrDefault<bool>("writeForceMoment", true)
     || hasManualForceMomentCoefficients;

    writeForceMoment_ = writeForceMoment_ && fieldName_ == "mixture";

    const bool hasForceMomentReferencePoint =
        controlDict.found("forceMomentReferencePoint");
    const bool hasForceMomentReferenceArea = controlDict.found("Aref");
    const bool hasForceMomentReferenceLength = controlDict.found("lRef");

    forceMomentReferencePoint_ = controlDict.lookupOrDefault<vector>
    (
        "forceMomentReferencePoint",
        vector::zero
    );

    writeForceMomentCoefficients_ = false;
    writeWallPressureCoefficient_ = false;
    forceMomentQInf_ = 0.0;
    forceMomentPInf_ = 0.0;
    forceMomentHeatFluxInf_ = 0.0;
    forceMomentDragDirection_ = vector::zero;
    forceMomentLiftDirection_ = vector::zero;
    forceMomentSideDirection_ = vector::zero;
    forceMomentReferencePointAutomatic_ = false;

    if
    (
        hasManualForceMomentCoefficients
     || !writeAutomaticForceMomentCoefficients
    )
    {
        forceMomentReferenceArea_ = 0.0;
        forceMomentReferenceLength_ = 0.0;
        forceMomentFreestreamSource_ = word::null;
        forceMomentReferenceAreaDefinition_ = word::null;
        forceMomentReferenceLengthDefinition_ = word::null;
        forceMomentAutomaticReferencePoint_ = vector::zero;
        forceMomentReferenceGeometryDirection_ = vector::zero;
        forceMomentReferenceGeometryCached_ = false;
    }

    const label nBoundaryPatches = mesh_.boundaryMesh().size();
    forceMomentWallPatchIds_.clear();
    forceMomentWallPatchIndices_.setSize(nBoundaryPatches, -1);

    if (writeForceMoment_)
    {
        label nWallPatches = 0;

        forAll(mesh_.boundaryMesh(), patchi)
        {
            if (isA<wallPolyPatch>(mesh_.boundaryMesh()[patchi]))
            {
                ++nWallPatches;
            }
        }

        forceMomentWallPatchIds_.setSize(nWallPatches);
        nWallPatches = 0;

        forAll(mesh_.boundaryMesh(), patchi)
        {
            if (isA<wallPolyPatch>(mesh_.boundaryMesh()[patchi]))
            {
                forceMomentWallPatchIds_[nWallPatches] = patchi;
                forceMomentWallPatchIndices_[patchi] = nWallPatches;
                ++nWallPatches;
            }
        }
    }

    if
    (
        writeForceMoment_
     &&
        (
            hasManualForceMomentCoefficients
         || writeAutomaticForceMomentCoefficients
        )
    )
    {
        scalar rhoInf = 0.0;
        vector UInf(vector::zero);
        scalar pInf = 0.0;
        bool hasLiftDirection = false;
        vector liftDirection(vector(0, 1, 0));

        if (hasManualForceMomentCoefficients)
        {
            const dictionary& coefficientDict =
                controlDict.subDict("forceMomentCoefficients");

            rhoInf = readScalar(coefficientDict.lookup("rhoInf"));
            UInf = vector(coefficientDict.lookup("UInf"));
            pInf = coefficientDict.lookupOrDefault<scalar>("pInf", 0.0);
            forceMomentReferenceArea_ =
                readScalar(coefficientDict.lookup("Aref"));
            forceMomentReferenceLength_ =
                readScalar(coefficientDict.lookup("lRef"));
            hasLiftDirection = coefficientDict.found("liftDir");
            liftDirection = coefficientDict.lookupOrDefault<vector>
            (
                "liftDir",
                liftDirection
            );
            forceMomentFreestreamSource_ = "userSpecified";
            forceMomentReferenceAreaDefinition_ = "userSpecified";
            forceMomentReferenceLengthDefinition_ = "userSpecified";
        }
        else
        {
            if
            (
               !readAutomaticFreestream
                (
                    mesh_,
                    cloud_,
                    rhoInf,
                    UInf,
                    pInf,
                    forceMomentFreestreamSource_
                )
            )
            {
                FatalErrorInFunction
                    << "Cannot determine free-stream density and velocity. "
                    << "Define dsmcFreeStreamInflowPatch or "
                    << "dsmcChapmanEnskogFreeStreamInflowPatch in "
                    << "boundariesDict, or provide velocity and "
                    << "numberDensities in the first dsmcInitialiseDict "
                    << "configuration." << exit(FatalError);
            }

            hasLiftDirection = controlDict.found("forceMomentLiftDirection");
            liftDirection = controlDict.lookupOrDefault<vector>
            (
                "forceMomentLiftDirection",
                liftDirection
            );
        }

        const scalar magUInf = mag(UInf);
        if (rhoInf <= VSMALL || magUInf <= VSMALL)
        {
            FatalErrorInFunction
                << "Force-moment coefficients require positive free-stream "
                << "density and velocity." << exit(FatalError);
        }

        forceMomentDragDirection_ = UInf/magUInf;

        if (!hasManualForceMomentCoefficients)
        {
            const bool needsAutomaticReferenceGeometry =
                   !hasForceMomentReferencePoint
                || !hasForceMomentReferenceArea
                || !hasForceMomentReferenceLength;

            if
            (
                needsAutomaticReferenceGeometry
             &&
                (
                   !forceMomentReferenceGeometryCached_
                 || mag
                    (
                        forceMomentReferenceGeometryDirection_
                      - forceMomentDragDirection_
                    ) > SMALL
                )
            )
            {
                calculateAutomaticReferenceGeometry
                (
                    mesh_,
                    forceMomentWallPatchIds_,
                    forceMomentDragDirection_,
                    controlDict.lookupOrDefault<bool>("replicatedMesh", false),
                    forceMomentReferenceArea_,
                    forceMomentReferenceLength_,
                    forceMomentAutomaticReferencePoint_,
                    forceMomentReferenceAreaDefinition_,
                    forceMomentReferenceLengthDefinition_
                );
                forceMomentReferenceGeometryDirection_ =
                    forceMomentDragDirection_;
                forceMomentReferenceGeometryCached_ = true;
            }

            if (!hasForceMomentReferencePoint)
            {
                forceMomentReferencePoint_ = forceMomentAutomaticReferencePoint_;
                forceMomentReferencePointAutomatic_ = true;
            }

        }

        if (hasForceMomentReferenceArea)
        {
            forceMomentReferenceArea_ = readScalar(controlDict.lookup("Aref"));
            forceMomentReferenceAreaDefinition_ = "userSpecified";
        }

        if (hasForceMomentReferenceLength)
        {
            forceMomentReferenceLength_ = readScalar(controlDict.lookup("lRef"));
            forceMomentReferenceLengthDefinition_ = "userSpecified";
        }

        if
        (
            forceMomentReferenceArea_ <= VSMALL
         || forceMomentReferenceLength_ <= VSMALL
        )
        {
            FatalErrorInFunction
                << "Force-moment coefficients require positive reference area "
                << "and reference length." << exit(FatalError);
        }

        if (!hasLiftDirection)
        {
            const vector& dragDirection = forceMomentDragDirection_;

            if
            (
                   mag(dragDirection.y()) <= mag(dragDirection.x())
                && mag(dragDirection.y()) <= mag(dragDirection.z())
            )
            {
                liftDirection = vector(0, 1, 0);
            }
            else if (mag(dragDirection.z()) <= mag(dragDirection.x()))
            {
                liftDirection = vector(0, 0, 1);
            }
            else
            {
                liftDirection = vector(1, 0, 0);
            }
        }

        liftDirection -=
            (liftDirection & forceMomentDragDirection_)
           *forceMomentDragDirection_;

        if (mag(liftDirection) <= VSMALL)
        {
            FatalErrorInFunction
                << "forceMomentLiftDirection must not be parallel to the "
                << "free-stream velocity." << exit(FatalError);
        }

        forceMomentLiftDirection_ = liftDirection/mag(liftDirection);
        forceMomentSideDirection_ =
            forceMomentDragDirection_ ^ forceMomentLiftDirection_;
        forceMomentQInf_ = 0.5*rhoInf*sqr(magUInf);
        forceMomentPInf_ = pInf;
        forceMomentHeatFluxInf_ = forceMomentQInf_*magUInf;
        writeForceMomentCoefficients_ = true;
        writeWallPressureCoefficient_ = pInf > VSMALL;
    }

    if (!lazyOutputFields_)
    {
        makeCoefficientFields();
    }
    else
    {
        // outfields: built at output steps by constructOutputFields(); a
        // flag turned off while they are alive drops them
        if (!writeWallPressureCoefficient_)
        {
            Cp_.selected = false;
            Cp_.clear();
        }
        if (!writeForceMomentCoefficients_)
        {
            Ch_.selected = false;
            Ch_.clear();
        }
    }
}


void dsmcVolFields::makeCoefficientFields()
{
    if (writeWallPressureCoefficient_)
        constructSlot(Cp_, "wallPressureCoefficient_" + fieldName_, dimless, true, IOobject::NO_WRITE);
    else
        Cp_.clear();
    if (writeForceMomentCoefficients_)
        constructSlot(Ch_, "wallHeatFluxCoefficient_" + fieldName_, dimless, true, IOobject::NO_WRITE);
    else
        Ch_.clear();
}

// * * * * * * * * * * * * memory_opt.md 22b.A inventory * * * * * * * * * * //

namespace
{
    inline const char* vfInvClass
    (
        const std::int64_t n,
        const label nCells,
        const label nOwned
    )
    {
        if (n <= 0)
        {
            return "empty";
        }
        if (nCells > 0 && n % nCells == 0)
        {
            return "FULL-mesh size (k x nCells)";
        }
        if (nOwned > 0 && n % nOwned == 0)
        {
            return "owned-size (k x rank-0 owned cells)";
        }
        return "other";
    }

    inline void vfInvEmit
    (
        const char* tag,
        const char* name,
        const std::int64_t n,
        const int elemB,
        const std::int64_t bytes,
        std::int64_t& total,
        const label nCells,
        const label nOwned
    )
    {
        total += bytes;
        dsmcMemProfile::inventoryRow
        (
            tag, "dsmcVolFields", name, n, elemB, bytes,
            vfInvClass(n, nCells, nOwned)
        );
    }

    template<class T>
    void rowField
    (
        const char* tag, const char* name, const Field<T>& f,
        std::int64_t& total, const label nCells, const label nOwned
    )
    {
        vfInvEmit
        (
            tag, name, f.size(), int(sizeof(T)),
            std::int64_t(f.size())*std::int64_t(sizeof(T)),
            total, nCells, nOwned
        );
    }

    template<class T>
    void rowList1
    (
        const char* tag, const char* name, const List<Field<T>>& L,
        std::int64_t& total, const label nCells, const label nOwned
    )
    {
        std::int64_t n = 0;
        forAll(L, i)
        {
            n += L[i].size();
        }
        vfInvEmit
        (
            tag, name, n, int(sizeof(T)),
            n*std::int64_t(sizeof(T))
          + std::int64_t(L.size())*std::int64_t(sizeof(Field<T>)),
            total, nCells, nOwned
        );
    }

    // mem22c: rows for the static sample cache adaptor types.  Lazy storage
    // reports mincore residency (a page mapped to the shared zero page by a
    // read is counted present although it is not in RSS; see
    // dsmcLazyZeroArray::residentBytes) next to the mapped size.
    template<class Type>
    void rowSampleArr
    (
        const char* tag, const char* name, const dsmcSampleArray<Type>& a,
        std::int64_t& total, const label nCells, const label nOwned
    )
    {
        const std::int64_t n = a.size();
        const std::int64_t bytes = std::int64_t(a.rssBytes());
        total += bytes;
        char note[160];
        if (a.isLazy())
        {
            std::snprintf
            (
                note, sizeof(note),
                "LAZY: smaps Rss bytes (mapped %lld; mincore %lld)",
                (long long)a.capacityBytes(), (long long)a.mincoreBytes()
            );
        }
        dsmcMemProfile::inventoryRow
        (
            tag, "dsmcVolFields", name, n, int(sizeof(Type)), bytes,
            a.isLazy() ? note : vfInvClass(n, nCells, nOwned)
        );
    }

    template<class Type>
    void rowSample1
    (
        const char* tag, const char* name, const dsmcSampleList<Type>& L,
        std::int64_t& total, const label nCells, const label nOwned
    )
    {
        std::int64_t n = 0, bytes = 0, mapped = 0, minc = 0;
        bool lazy = false;
        forAll(L, i)
        {
            n += L[i].size();
            lazy = lazy || L[i].isLazy();
            bytes += std::int64_t(L[i].rssBytes());
            mapped += std::int64_t(L[i].capacityBytes());
            minc += std::int64_t(L[i].mincoreBytes());
        }
        total += bytes;
        char note[160];
        std::snprintf
        (
            note, sizeof(note),
            "LAZY: smaps Rss bytes (mapped %lld; mincore %lld)",
            (long long)mapped, (long long)minc
        );
        dsmcMemProfile::inventoryRow
        (
            tag, "dsmcVolFields", name, n, int(sizeof(Type)), bytes,
            lazy ? note : vfInvClass(n, nCells, nOwned)
        );
    }

    template<class Type>
    void rowSample2
    (
        const char* tag, const char* name, const dsmcSampleList2<Type>& L,
        std::int64_t& total, const label nCells, const label nOwned
    )
    {
        std::int64_t n = 0, bytes = 0, mapped = 0, minc = 0;
        bool lazy = false;
        forAll(L, i)
        {
            forAll(L[i], j)
            {
                n += L[i][j].size();
                lazy = lazy || L[i][j].isLazy();
                bytes += std::int64_t(L[i][j].rssBytes());
                mapped += std::int64_t(L[i][j].capacityBytes());
                minc += std::int64_t(L[i][j].mincoreBytes());
            }
        }
        total += bytes;
        char note[160];
        std::snprintf
        (
            note, sizeof(note),
            "LAZY: smaps Rss bytes (mapped %lld; mincore %lld)",
            (long long)mapped, (long long)minc
        );
        dsmcMemProfile::inventoryRow
        (
            tag, "dsmcVolFields", name, n, int(sizeof(Type)), bytes,
            lazy ? note : vfInvClass(n, nCells, nOwned)
        );
    }

    template<class T>
    void rowList2
    (
        const char* tag, const char* name, const List<List<Field<T>>>& L,
        std::int64_t& total, const label nCells, const label nOwned
    )
    {
        std::int64_t n = 0, nSub = 0;
        forAll(L, i)
        {
            forAll(L[i], j)
            {
                n += L[i][j].size();
                ++nSub;
            }
        }
        vfInvEmit
        (
            tag, name, n, int(sizeof(T)),
            n*std::int64_t(sizeof(T))
          + nSub*std::int64_t(sizeof(Field<T>)),
            total, nCells, nOwned
        );
    }

    template<class T>
    void rowList3
    (
        const char* tag, const char* name,
        const List<List<List<Field<T>>>>& L,
        std::int64_t& total, const label nCells, const label nOwned
    )
    {
        std::int64_t n = 0, nSub = 0;
        forAll(L, i)
        {
            forAll(L[i], j)
            {
                forAll(L[i][j], k)
                {
                    n += L[i][j][k].size();
                    ++nSub;
                }
            }
        }
        vfInvEmit
        (
            tag, name, n, int(sizeof(T)),
            n*std::int64_t(sizeof(T))
          + nSub*std::int64_t(sizeof(Field<T>)),
            total, nCells, nOwned
        );
    }

    void rowLabel
    (
        const char* tag, const char* name, const labelList& f,
        std::int64_t& total, const label nCells, const label nOwned
    )
    {
        vfInvEmit
        (
            tag, name, f.size(), 4, std::int64_t(f.size())*4,
            total, nCells, nOwned
        );
    }

    void rowListLabel
    (
        const char* tag, const char* name, const List<labelList>& L,
        std::int64_t& total, const label nCells, const label nOwned
    )
    {
        std::int64_t n = 0;
        forAll(L, i)
        {
            n += L[i].size();
        }
        vfInvEmit
        (
            tag, name, n, 4,
            n*4 + std::int64_t(L.size())*std::int64_t(sizeof(labelList)),
            total, nCells, nOwned
        );
    }

    void rowDynLabel
    (
        const char* tag, const char* name, const DynamicList<label>& f,
        std::int64_t& total
    )
    {
        vfInvEmit
        (
            tag, name, f.capacity(), 4, std::int64_t(f.capacity())*4,
            total, 0, 0
        );
    }

    template<class GeoField, class T>
    void rowGeo
    (
        const char* tag, const char* name, const autoPtr<GeoField>& p,
        std::int64_t& total, const label nCells, const label nOwned
    )
    {
        std::int64_t n = 0;
        if (p.valid())
        {
            n = p().primitiveField().size();
            forAll(p().boundaryField(), pi)
            {
                n += p().boundaryField()[pi].size();
            }
        }
        vfInvEmit
        (
            tag, name, n, int(sizeof(T)), n*std::int64_t(sizeof(T)),
            total, nCells, nOwned
        );
    }

    void rowSmall
    (
        const char* tag, const label nMembers, const std::int64_t bytes,
        std::int64_t& total
    )
    {
        total += bytes;
        dsmcMemProfile::inventoryRow
        (
            tag, "dsmcVolFields", "scalar/flag/word/dictionary/HashSet members",
            nMembers, 1, bytes, "sizeof only"
        );
    }
}


void dsmcVolFields::memProfileInventory(const char* tag) const
{
    if (!dsmcMemProfile::enabled())
    {
        return;
    }

    const label nCells = mesh_.nCells();
    const label nOwned =
        cloud_.replicatedMeshActive()
      ? cloud_.replicatedMesh().myCells().size()
      : nCells;
    std::int64_t total = 0;
    std::int64_t inactiveBytes = 0;
    std::int64_t& deadBytes = keepDeadCumArrays() ? total : inactiveBytes;
    std::int64_t& heatBytes = allocateHeatFluxCumArrays() ? total : inactiveBytes;
    std::int64_t& classBytes = allocateClassificationCumArrays() ? total : inactiveBytes;
    std::int64_t& mfpBytes = allocateMeanFreePathCumArrays() ? total : inactiveBytes;
    std::int64_t& scratchBytes = allocateOutputScratchArrays() ? total : inactiveBytes;

    rowLabel(tag, "speciesIds_", speciesIds_, total, nCells, nOwned);
    rowLabel(tag, "typeIdToSpeciesIndex_", typeIdToSpeciesIndex_, total, nCells, nOwned);
    rowGeo<volScalarField, scalar>(tag, "dsmcN_", dsmcN_, total, nCells, nOwned);
    rowGeo<volScalarField, scalar>(tag, "dsmcNMean_", dsmcNMean_, total, nCells, nOwned);
    rowGeo<volScalarField, scalar>(tag, "rhoN_", rhoN_, total, nCells, nOwned);
    rowGeo<volScalarField, scalar>(tag, "rhoM_", rhoM_, total, nCells, nOwned);
    rowGeo<volScalarField, scalar>(tag, "p_", p_, total, nCells, nOwned);
    rowGeo<volScalarField, scalar>(tag, "Ttra_", Ttra_, total, nCells, nOwned);
    rowGeo<volScalarField, scalar>(tag, "Trot_", Trot_, total, nCells, nOwned);
    rowGeo<volScalarField, scalar>(tag, "Tvib_", Tvib_, total, nCells, nOwned);
    rowGeo<volScalarField, scalar>(tag, "Telec_", Telec_, total, nCells, nOwned);
    rowGeo<volScalarField, scalar>(tag, "Tov_", Tov_, total, nCells, nOwned);
    rowGeo<volScalarField, scalar>(tag, "q_", q_, total, nCells, nOwned);
    rowGeo<volScalarField, scalar>(tag, "tau_", tau_, total, nCells, nOwned);
    rowGeo<volScalarField, scalar>(tag, "Cp_", Cp_, total, nCells, nOwned);
    rowGeo<volScalarField, scalar>(tag, "Ch_", Ch_, total, nCells, nOwned);
    rowGeo<volScalarField, scalar>(tag, "mfp_", mfp_, total, nCells, nOwned);
    rowGeo<volScalarField, scalar>(tag, "mfpToDx_", mfpToDx_, total, nCells, nOwned);
    rowGeo<volScalarField, scalar>(tag, "DxToMfp_", DxToMfp_, total, nCells, nOwned);
    rowGeo<volScalarField, scalar>(tag, "meanCollisionRate_", meanCollisionRate_, total, nCells, nOwned);
    rowGeo<volScalarField, scalar>(tag, "measuredCollisionRate_", measuredCollisionRate_, total, nCells, nOwned);
    rowGeo<volScalarField, scalar>(tag, "meanCollisionTime_", meanCollisionTime_, total, nCells, nOwned);
    rowGeo<volScalarField, scalar>(tag, "mctToDt_", mctToDt_, total, nCells, nOwned);
    rowGeo<volScalarField, scalar>(tag, "meanCollisionSeparation_", meanCollisionSeparation_, total, nCells, nOwned);
    rowGeo<volScalarField, scalar>(tag, "SOF_", SOF_, total, nCells, nOwned);
    rowGeo<volScalarField, scalar>(tag, "Ma_", Ma_, total, nCells, nOwned);
    rowGeo<volScalarField, scalar>(tag, "classIDistribution_", classIDistribution_, total, nCells, nOwned);
    rowGeo<volScalarField, scalar>(tag, "classIIDistribution_", classIIDistribution_, total, nCells, nOwned);
    rowGeo<volScalarField, scalar>(tag, "classIIIDistribution_", classIIIDistribution_, total, nCells, nOwned);
    rowGeo<volScalarField, scalar>(tag, "densityError_", densityError_, total, nCells, nOwned);
    rowGeo<volScalarField, scalar>(tag, "velocityError_", velocityError_, total, nCells, nOwned);
    rowGeo<volScalarField, scalar>(tag, "temperatureError_", temperatureError_, total, nCells, nOwned);
    rowGeo<volScalarField, scalar>(tag, "pressureError_", pressureError_, total, nCells, nOwned);
    rowGeo<volVectorField, vector>(tag, "UMean_", UMean_, total, nCells, nOwned);
    rowGeo<volVectorField, vector>(tag, "fD_", fD_, total, nCells, nOwned);
    rowGeo<volVectorField, vector>(tag, "heatFluxVector_", heatFluxVector_, total, nCells, nOwned);
    rowGeo<volTensorField, tensor>(tag, "pressureTensor_", pressureTensor_, total, nCells, nOwned);
    rowGeo<volTensorField, tensor>(tag, "shearStressTensor_", shearStressTensor_, total, nCells, nOwned);
    rowField(tag, "dsmcNCum_", dsmcNCum_, total, nCells, nOwned);
    rowField(tag, "nCum_", nCum_, total, nCells, nOwned);
    rowField(tag, "dsmcNElecLvlCum_", dsmcNElecLvlCum_, deadBytes, nCells, nOwned);
    rowField(tag, "dsmcMCum_", dsmcMCum_, heatBytes, nCells, nOwned);
    rowField(tag, "mCum_", mCum_, total, nCells, nOwned);
    rowField(tag, "dsmcLinearKECum_", dsmcLinearKECum_, deadBytes, nCells, nOwned);
    rowField(tag, "linearKECum_", linearKECum_, total, nCells, nOwned);
    rowField(tag, "dsmcErotCum_", dsmcErotCum_, total, nCells, nOwned);
    rowField(tag, "dsmcZetaRotCum_", dsmcZetaRotCum_, total, nCells, nOwned);
    rowField(tag, "dsmcMuuCum_", dsmcMuuCum_, heatBytes, nCells, nOwned);
    rowField(tag, "dsmcMuvCum_", dsmcMuvCum_, heatBytes, nCells, nOwned);
    rowField(tag, "dsmcMuwCum_", dsmcMuwCum_, heatBytes, nCells, nOwned);
    rowField(tag, "dsmcMvvCum_", dsmcMvvCum_, heatBytes, nCells, nOwned);
    rowField(tag, "dsmcMvwCum_", dsmcMvwCum_, heatBytes, nCells, nOwned);
    rowField(tag, "dsmcMwwCum_", dsmcMwwCum_, heatBytes, nCells, nOwned);
    rowField(tag, "dsmcMccCum_", dsmcMccCum_, heatBytes, nCells, nOwned);
    rowField(tag, "dsmcMccuCum_", dsmcMccuCum_, heatBytes, nCells, nOwned);
    rowField(tag, "dsmcMccvCum_", dsmcMccvCum_, heatBytes, nCells, nOwned);
    rowField(tag, "dsmcMccwCum_", dsmcMccwCum_, heatBytes, nCells, nOwned);
    rowField(tag, "dsmcEuCum_", dsmcEuCum_, heatBytes, nCells, nOwned);
    rowField(tag, "dsmcEvCum_", dsmcEvCum_, heatBytes, nCells, nOwned);
    rowField(tag, "dsmcEwCum_", dsmcEwCum_, heatBytes, nCells, nOwned);
    rowField(tag, "dsmcECum_", dsmcECum_, heatBytes, nCells, nOwned);
    rowField(tag, "zetaVib_", zetaVib_, total, nCells, nOwned);
    rowField(tag, "dsmcNClassICum_", dsmcNClassICum_, classBytes, nCells, nOwned);
    rowField(tag, "dsmcNClassIICum_", dsmcNClassIICum_, classBytes, nCells, nOwned);
    rowField(tag, "dsmcNClassIIICum_", dsmcNClassIIICum_, classBytes, nCells, nOwned);
    rowField(tag, "collisionSeparation_", collisionSeparation_, mfpBytes, nCells, nOwned);
    rowField(tag, "dsmcNCollsCum_", dsmcNCollsCum_, mfpBytes, nCells, nOwned);
    rowField(tag, "dsmcMomentumCum_", dsmcMomentumCum_, deadBytes, nCells, nOwned);
    rowField(tag, "momentumCum_", momentumCum_, total, nCells, nOwned);
    rowListLabel(tag, "boundaryCells_", boundaryCells_, total, nCells, nOwned);
    rowLabel(tag, "sampledBoundaryPatches_", sampledBoundaryPatches_, total, nCells, nOwned);
    rowList2(tag, "dsmcSpeciesEvibModCum_", dsmcSpeciesEvibModCum_, total, nCells, nOwned);
    rowList1(tag, "dsmcSpeciesEelecCum_", dsmcSpeciesEelecCum_, deadBytes, nCells, nOwned);
    rowList1(tag, "dsmcNSpeciesCum_", dsmcNSpeciesCum_, total, nCells, nOwned);
    rowList1(tag, "nSpeciesCum_", nSpeciesCum_, total, nCells, nOwned);
    rowList1(tag, "dsmcMccSpeciesCum_", dsmcMccSpeciesCum_, deadBytes, nCells, nOwned);
    rowList1(tag, "speciesTvib_", speciesTvib_, deadBytes, nCells, nOwned);
    rowList1(tag, "dsmcNGrndElecLvlSpeciesCum_", dsmcNGrndElecLvlSpeciesCum_, deadBytes, nCells, nOwned);
    rowList1(tag, "dsmcN1stElecLvlSpeciesCum_", dsmcN1stElecLvlSpeciesCum_, deadBytes, nCells, nOwned);
    rowList1(tag, "speciesMfp_", speciesMfp_, scratchBytes, nCells, nOwned);
    rowList1(tag, "speciesMcr_", speciesMcr_, scratchBytes, nCells, nOwned);

    total += inactiveBytes;
    if (pruneUnusedCumArrays_)
    {
        std::int64_t maxBytes = inactiveBytes;
        int mpiInit = 0;
        MPI_Initialized(&mpiInit);
        if (mpiInit)
        {
            MPI_Allreduce(&inactiveBytes, &maxBytes, 1, MPI_INT64_T, MPI_MAX, MPI_COMM_WORLD);
        }
        if (dsmcIsPrintingRank())
        {
            Info<< "MemInventory " << tag << " | dsmcVolFields [" << fieldName_
                << "] | inactive cumulative and scratch arrays | rankMaxBytes="
                << Foam::name(maxBytes) << endl;
        }
    }

    rowList1(tag, "rhoNBF_", rhoNBF_, total, nCells, nOwned);
    rowList1(tag, "rhoMBF_", rhoMBF_, total, nCells, nOwned);
    rowList1(tag, "linearKEBF_", linearKEBF_, total, nCells, nOwned);
    rowList1(tag, "ErotBF_", ErotBF_, total, nCells, nOwned);
    rowList1(tag, "zetaRotBF_", zetaRotBF_, total, nCells, nOwned);
    rowList1(tag, "qBF_", qBF_, total, nCells, nOwned);
    rowList1(tag, "zetaVibBF_", zetaVibBF_, total, nCells, nOwned);
    rowList1(tag, "rhoNIntBF_", rhoNIntBF_, total, nCells, nOwned);
    rowList1(tag, "rhoNElecBF_", rhoNElecBF_, total, nCells, nOwned);
    rowList1(tag, "momentumBF_", momentumBF_, total, nCells, nOwned);
    rowList1(tag, "fDBF_", fDBF_, total, nCells, nOwned);
    rowList2(tag, "speciesEvibBF_", speciesEvibBF_, total, nCells, nOwned);
    rowList2(tag, "speciesEelecBF_", speciesEelecBF_, total, nCells, nOwned);
    rowList2(tag, "speciesRhoNBF_", speciesRhoNBF_, total, nCells, nOwned);
    rowList2(tag, "speciesMccBF_", speciesMccBF_, total, nCells, nOwned);
    rowList2(tag, "speciesTvibBF_", speciesTvibBF_, total, nCells, nOwned);
    rowList2(tag, "speciesZetaVibBF_", speciesZetaVibBF_, total, nCells, nOwned);
    rowList3(tag, "speciesEvibModBF_", speciesEvibModBF_, total, nCells, nOwned);
    rowList1(tag, "n_", n_, total, nCells, nOwned);
    rowList1(tag, "t1_", t1_, total, nCells, nOwned);
    rowList1(tag, "t2_", t2_, total, nCells, nOwned);
    rowLabel(tag, "forceMomentWallPatchIds_", forceMomentWallPatchIds_, total, nCells, nOwned);
    rowLabel(tag, "forceMomentWallPatchIndices_", forceMomentWallPatchIndices_, total, nCells, nOwned);
    rowListLabel(tag, "ownedBoundaryFaces_", ownedBoundaryFaces_, total, nCells, nOwned);
    rowField(tag, "cellWindowStart_", cellWindowStart_, total, nCells, nOwned);
    rowLabel(tag, "ownedCellsLayout_", ownedCellsLayout_, total, nCells, nOwned);
    rowField(tag, "diagShadow_", diagShadow_, total, nCells, nOwned);
    rowField(tag, "diagBase_", diagBase_, total, nCells, nOwned);
    rowField(tag, "diagBefore_", diagBefore_, total, nCells, nOwned);
    // flags, scalars, words, dictionary, HashSet: sizeof only (heap parts of word/dictionary/HashSet << 1 MiB)
    rowSmall(tag, 68, std::int64_t(sizeof(propsDict_) + sizeof(sampleInterval_) + sizeof(sampleCounter_) + sizeof(nTimeSteps_) + sizeof(mfpTref_) + sizeof(nMinParcelsTvib_) + sizeof(iMeanMinTvib_) + sizeof(fieldName_) + sizeof(openmpFieldSampling_) + sizeof(openmpFieldSamplingSchedule_) + sizeof(averagingAcrossManyRuns_) + sizeof(measureClassifications_) + sizeof(measureMeanFreePath_) + sizeof(measureErrors_) + sizeof(densityOnly_) + sizeof(measureHeatFluxShearStress_) + sizeof(writeRotationalTemperature_) + sizeof(writeVibrationalTemperature_) + sizeof(writeElectronicTemperature_) + sizeof(restrictOutputFields_) + sizeof(outputFieldNames_) + sizeof(writeForceMoment_) + sizeof(forceMomentReferencePoint_) + sizeof(writeForceMomentCoefficients_) + sizeof(writeWallPressureCoefficient_) + sizeof(forceMomentQInf_) + sizeof(forceMomentPInf_) + sizeof(forceMomentHeatFluxInf_) + sizeof(forceMomentReferenceArea_) + sizeof(forceMomentReferenceLength_) + sizeof(forceMomentDragDirection_) + sizeof(forceMomentLiftDirection_) + sizeof(forceMomentSideDirection_) + sizeof(forceMomentFreestreamSource_) + sizeof(forceMomentReferenceAreaDefinition_) + sizeof(forceMomentReferenceLengthDefinition_) + sizeof(forceMomentReferencePointAutomatic_) + sizeof(forceMomentAutomaticReferencePoint_) + sizeof(forceMomentReferenceGeometryDirection_) + sizeof(forceMomentReferenceGeometryCached_) + sizeof(profileSummaryEnabled_) + sizeof(profileDetailEnabled_) + sizeof(profileSampleAccumWallTime_) + sizeof(profileSharedCacheBuildWallTime_) + sizeof(profileSharedCacheAllocateWallTime_) + sizeof(profileSharedCacheResetWallTime_) + sizeof(profileSharedCacheParcelAccumWallTime_) + sizeof(profileSharedCacheBaseAccumWallTime_) + sizeof(profileSharedCacheVibAccumWallTime_) + sizeof(profileSharedCacheElectronicAccumWallTime_) + sizeof(profileSharedCacheClassAccumWallTime_) + sizeof(profileSharedCacheDetailSampleCells_) + sizeof(profileSharedCacheDetailSampleParcels_) + sizeof(profileFieldCombineWallTime_) + sizeof(profileCellReduceWallTime_) + sizeof(profileBoundaryAccumWallTime_) + sizeof(profileOutputSnapshotWallTime_) + sizeof(profileOutputReduceWallTime_) + sizeof(profileOutputComputeWallTime_) + sizeof(profileFieldWriteWallTime_) + sizeof(profileOutputResetWallTime_) + sizeof(profileOutputRestoreWallTime_) + sizeof(profileOutputTimeWallTime_) + sizeof(profileCalls_) + sizeof(finalProfilePrinted_) + sizeof(ownedBoundaryFacesOwnerVersion_) + sizeof(ownedStorageActive_) + sizeof(ownedStorageOwnerVersion_)), total);
    // static shared sample cache (file-scope instance, used by calculateField)
    rowSample1(tag, "sharedSampleCache_.dsmcN", sharedSampleCache_.dsmcN, total, nCells, nOwned);
    rowSample1(tag, "sharedSampleCache_.dsmcM", sharedSampleCache_.dsmcM, total, nCells, nOwned);
    rowSample1(tag, "sharedSampleCache_.dsmcLinearKE", sharedSampleCache_.dsmcLinearKE, total, nCells, nOwned);
    rowSample1(tag, "sharedSampleCache_.dsmcMomentum", sharedSampleCache_.dsmcMomentum, total, nCells, nOwned);
    rowSample1(tag, "sharedSampleCache_.dsmcErot", sharedSampleCache_.dsmcErot, total, nCells, nOwned);
    rowSample1(tag, "sharedSampleCache_.dsmcZetaRot", sharedSampleCache_.dsmcZetaRot, total, nCells, nOwned);
    rowSample1(tag, "sharedSampleCache_.dsmcSpeciesEelec", sharedSampleCache_.dsmcSpeciesEelec, total, nCells, nOwned);
    rowSample1(tag, "sharedSampleCache_.dsmcNElecLvl", sharedSampleCache_.dsmcNElecLvl, total, nCells, nOwned);
    rowSample1(tag, "sharedSampleCache_.nGrndElecLvl", sharedSampleCache_.nGrndElecLvl, total, nCells, nOwned);
    rowSample1(tag, "sharedSampleCache_.n1stElecLvl", sharedSampleCache_.n1stElecLvl, total, nCells, nOwned);
    rowSample1(tag, "sharedSampleCache_.dsmcMuu", sharedSampleCache_.dsmcMuu, total, nCells, nOwned);
    rowSample1(tag, "sharedSampleCache_.dsmcMuv", sharedSampleCache_.dsmcMuv, total, nCells, nOwned);
    rowSample1(tag, "sharedSampleCache_.dsmcMuw", sharedSampleCache_.dsmcMuw, total, nCells, nOwned);
    rowSample1(tag, "sharedSampleCache_.dsmcMvv", sharedSampleCache_.dsmcMvv, total, nCells, nOwned);
    rowSample1(tag, "sharedSampleCache_.dsmcMvw", sharedSampleCache_.dsmcMvw, total, nCells, nOwned);
    rowSample1(tag, "sharedSampleCache_.dsmcMww", sharedSampleCache_.dsmcMww, total, nCells, nOwned);
    rowSample1(tag, "sharedSampleCache_.dsmcMcc", sharedSampleCache_.dsmcMcc, total, nCells, nOwned);
    rowSample1(tag, "sharedSampleCache_.dsmcMccu", sharedSampleCache_.dsmcMccu, total, nCells, nOwned);
    rowSample1(tag, "sharedSampleCache_.dsmcMccv", sharedSampleCache_.dsmcMccv, total, nCells, nOwned);
    rowSample1(tag, "sharedSampleCache_.dsmcMccw", sharedSampleCache_.dsmcMccw, total, nCells, nOwned);
    rowSample1(tag, "sharedSampleCache_.dsmcEu", sharedSampleCache_.dsmcEu, total, nCells, nOwned);
    rowSample1(tag, "sharedSampleCache_.dsmcEv", sharedSampleCache_.dsmcEv, total, nCells, nOwned);
    rowSample1(tag, "sharedSampleCache_.dsmcEw", sharedSampleCache_.dsmcEw, total, nCells, nOwned);
    rowSample1(tag, "sharedSampleCache_.dsmcECum", sharedSampleCache_.dsmcECum, total, nCells, nOwned);
    rowSample1(tag, "sharedSampleCache_.dsmcNClassI", sharedSampleCache_.dsmcNClassI, total, nCells, nOwned);
    rowSample1(tag, "sharedSampleCache_.dsmcNClassII", sharedSampleCache_.dsmcNClassII, total, nCells, nOwned);
    rowSample1(tag, "sharedSampleCache_.dsmcNClassIII", sharedSampleCache_.dsmcNClassIII, total, nCells, nOwned);
    rowSample2(tag, "sharedSampleCache_.dsmcSpeciesEvibMod", sharedSampleCache_.dsmcSpeciesEvibMod, total, nCells, nOwned);
    rowSampleArr(tag, "sharedSampleCache_.totalDsmcN", sharedSampleCache_.totalDsmcN, total, nCells, nOwned);
    rowSampleArr(tag, "sharedSampleCache_.totalDsmcM", sharedSampleCache_.totalDsmcM, total, nCells, nOwned);
    rowSampleArr(tag, "sharedSampleCache_.totalDsmcLinearKE", sharedSampleCache_.totalDsmcLinearKE, total, nCells, nOwned);
    rowSampleArr(tag, "sharedSampleCache_.totalDsmcMomentum", sharedSampleCache_.totalDsmcMomentum, total, nCells, nOwned);
    rowSampleArr(tag, "sharedSampleCache_.totalDsmcErot", sharedSampleCache_.totalDsmcErot, total, nCells, nOwned);
    rowSampleArr(tag, "sharedSampleCache_.totalDsmcZetaRot", sharedSampleCache_.totalDsmcZetaRot, total, nCells, nOwned);
    rowDynLabel(tag, "sharedSampleCache_.touchedCells", sharedSampleCache_.touchedCells, total);
    rowDynLabel(tag, "sharedSampleCache_.lastWrittenCells", sharedSampleCache_.lastWrittenCells, total);
    rowDynLabel(tag, "sharedSampleCache_.currentActiveCells", sharedSampleCache_.currentActiveCells, total);

    dsmcMemProfile::inventoryRow
    (
        tag, "dsmcVolFields", "TOTAL (sum of all rows above, incl. shared cache)",
        0, 1, total, "listed members only; compare with the RSS delta of the same checkpoints"
    );
}


} // End namespace Foam

// ************************************************************************** //

void Foam::dsmcVolFields::vmaMembers(dsmcMemProfile::Members& out) const
{
    using dsmcMemProfile::leaf;
    leaf(out, "vol_owned.dsmcNCum_", dsmcNCum_);
    leaf(out, "vol_owned.nCum_", nCum_);
    leaf(out, "vol_owned.dsmcNElecLvlCum_", dsmcNElecLvlCum_);
    leaf(out, "vol_owned.dsmcMCum_", dsmcMCum_);
    leaf(out, "vol_owned.mCum_", mCum_);
    leaf(out, "vol_owned.dsmcLinearKECum_", dsmcLinearKECum_);
    leaf(out, "vol_owned.linearKECum_", linearKECum_);
    leaf(out, "vol_owned.dsmcErotCum_", dsmcErotCum_);
    leaf(out, "vol_owned.dsmcZetaRotCum_", dsmcZetaRotCum_);
    leaf(out, "vol_owned.dsmcMuuCum_", dsmcMuuCum_);
    leaf(out, "vol_owned.dsmcMuvCum_", dsmcMuvCum_);
    leaf(out, "vol_owned.dsmcMuwCum_", dsmcMuwCum_);
    leaf(out, "vol_owned.dsmcMvvCum_", dsmcMvvCum_);
    leaf(out, "vol_owned.dsmcMvwCum_", dsmcMvwCum_);
    leaf(out, "vol_owned.dsmcMwwCum_", dsmcMwwCum_);
    leaf(out, "vol_owned.dsmcMccCum_", dsmcMccCum_);
    leaf(out, "vol_owned.dsmcMccuCum_", dsmcMccuCum_);
    leaf(out, "vol_owned.dsmcMccvCum_", dsmcMccvCum_);
    leaf(out, "vol_owned.dsmcMccwCum_", dsmcMccwCum_);
    leaf(out, "vol_owned.dsmcEuCum_", dsmcEuCum_);
    leaf(out, "vol_owned.dsmcEvCum_", dsmcEvCum_);
    leaf(out, "vol_owned.dsmcEwCum_", dsmcEwCum_);
    leaf(out, "vol_owned.dsmcECum_", dsmcECum_);
    leaf(out, "vol_owned.zetaVib_", zetaVib_);
    leaf(out, "vol_owned.dsmcNClassICum_", dsmcNClassICum_);
    leaf(out, "vol_owned.dsmcNClassIICum_", dsmcNClassIICum_);
    leaf(out, "vol_owned.dsmcNClassIIICum_", dsmcNClassIIICum_);
    leaf(out, "vol_owned.collisionSeparation_", collisionSeparation_);
    leaf(out, "vol_owned.dsmcNCollsCum_", dsmcNCollsCum_);
    leaf(out, "vol_owned.dsmcMomentumCum_", dsmcMomentumCum_);
    leaf(out, "vol_owned.momentumCum_", momentumCum_);
    forAll(boundaryCells_, i)
        leaf(out, "vol_boundary.boundaryCells_" + std::string(".") + std::to_string(i), boundaryCells_[i]);
    leaf(out, "vol_boundary.sampledBoundaryPatches_", sampledBoundaryPatches_);
    forAll(dsmcSpeciesEvibModCum_, i)
        forAll(dsmcSpeciesEvibModCum_[i], j)
            leaf(out, "vol_owned.dsmcSpeciesEvibModCum_" + std::string(".") + std::to_string(i) + std::string(".") + std::to_string(j), dsmcSpeciesEvibModCum_[i][j]);
    forAll(dsmcSpeciesEelecCum_, i)
        leaf(out, "vol_owned.dsmcSpeciesEelecCum_" + std::string(".") + std::to_string(i), dsmcSpeciesEelecCum_[i]);
    forAll(dsmcNSpeciesCum_, i)
        leaf(out, "vol_owned.dsmcNSpeciesCum_" + std::string(".") + std::to_string(i), dsmcNSpeciesCum_[i]);
    forAll(nSpeciesCum_, i)
        leaf(out, "vol_owned.nSpeciesCum_" + std::string(".") + std::to_string(i), nSpeciesCum_[i]);
    forAll(dsmcMccSpeciesCum_, i)
        leaf(out, "vol_owned.dsmcMccSpeciesCum_" + std::string(".") + std::to_string(i), dsmcMccSpeciesCum_[i]);
    forAll(speciesTvib_, i)
        leaf(out, "vol_owned.speciesTvib_" + std::string(".") + std::to_string(i), speciesTvib_[i]);
    forAll(dsmcNGrndElecLvlSpeciesCum_, i)
        leaf(out, "vol_owned.dsmcNGrndElecLvlSpeciesCum_" + std::string(".") + std::to_string(i), dsmcNGrndElecLvlSpeciesCum_[i]);
    forAll(dsmcN1stElecLvlSpeciesCum_, i)
        leaf(out, "vol_owned.dsmcN1stElecLvlSpeciesCum_" + std::string(".") + std::to_string(i), dsmcN1stElecLvlSpeciesCum_[i]);
    forAll(speciesMfp_, i)
        leaf(out, "vol_owned.speciesMfp_" + std::string(".") + std::to_string(i), speciesMfp_[i]);
    forAll(speciesMcr_, i)
        leaf(out, "vol_owned.speciesMcr_" + std::string(".") + std::to_string(i), speciesMcr_[i]);
    forAll(rhoNBF_, i)
        leaf(out, "vol_boundary.rhoNBF_" + std::string(".") + std::to_string(i), rhoNBF_[i]);
    forAll(rhoMBF_, i)
        leaf(out, "vol_boundary.rhoMBF_" + std::string(".") + std::to_string(i), rhoMBF_[i]);
    forAll(linearKEBF_, i)
        leaf(out, "vol_boundary.linearKEBF_" + std::string(".") + std::to_string(i), linearKEBF_[i]);
    forAll(ErotBF_, i)
        leaf(out, "vol_boundary.ErotBF_" + std::string(".") + std::to_string(i), ErotBF_[i]);
    forAll(zetaRotBF_, i)
        leaf(out, "vol_boundary.zetaRotBF_" + std::string(".") + std::to_string(i), zetaRotBF_[i]);
    forAll(qBF_, i)
        leaf(out, "vol_boundary.qBF_" + std::string(".") + std::to_string(i), qBF_[i]);
    forAll(zetaVibBF_, i)
        leaf(out, "vol_boundary.zetaVibBF_" + std::string(".") + std::to_string(i), zetaVibBF_[i]);
    forAll(rhoNIntBF_, i)
        leaf(out, "vol_boundary.rhoNIntBF_" + std::string(".") + std::to_string(i), rhoNIntBF_[i]);
    forAll(rhoNElecBF_, i)
        leaf(out, "vol_boundary.rhoNElecBF_" + std::string(".") + std::to_string(i), rhoNElecBF_[i]);
    forAll(momentumBF_, i)
        leaf(out, "vol_boundary.momentumBF_" + std::string(".") + std::to_string(i), momentumBF_[i]);
    forAll(fDBF_, i)
        leaf(out, "vol_boundary.fDBF_" + std::string(".") + std::to_string(i), fDBF_[i]);
    forAll(speciesEvibBF_, i)
        forAll(speciesEvibBF_[i], j)
            leaf(out, "vol_boundary.speciesEvibBF_" + std::string(".") + std::to_string(i) + std::string(".") + std::to_string(j), speciesEvibBF_[i][j]);
    forAll(speciesEelecBF_, i)
        forAll(speciesEelecBF_[i], j)
            leaf(out, "vol_boundary.speciesEelecBF_" + std::string(".") + std::to_string(i) + std::string(".") + std::to_string(j), speciesEelecBF_[i][j]);
    forAll(speciesRhoNBF_, i)
        forAll(speciesRhoNBF_[i], j)
            leaf(out, "vol_boundary.speciesRhoNBF_" + std::string(".") + std::to_string(i) + std::string(".") + std::to_string(j), speciesRhoNBF_[i][j]);
    forAll(speciesMccBF_, i)
        forAll(speciesMccBF_[i], j)
            leaf(out, "vol_boundary.speciesMccBF_" + std::string(".") + std::to_string(i) + std::string(".") + std::to_string(j), speciesMccBF_[i][j]);
    forAll(speciesTvibBF_, i)
        forAll(speciesTvibBF_[i], j)
            leaf(out, "vol_boundary.speciesTvibBF_" + std::string(".") + std::to_string(i) + std::string(".") + std::to_string(j), speciesTvibBF_[i][j]);
    forAll(speciesZetaVibBF_, i)
        forAll(speciesZetaVibBF_[i], j)
            leaf(out, "vol_boundary.speciesZetaVibBF_" + std::string(".") + std::to_string(i) + std::string(".") + std::to_string(j), speciesZetaVibBF_[i][j]);
    forAll(speciesEvibModBF_, i)
        forAll(speciesEvibModBF_[i], j)
            forAll(speciesEvibModBF_[i][j], k)
                leaf(out, "vol_boundary.speciesEvibModBF_" + std::string(".") + std::to_string(i) + std::string(".") + std::to_string(j) + std::string(".") + std::to_string(k), speciesEvibModBF_[i][j][k]);
    forAll(n_, i)
        leaf(out, "vol_boundary.n_" + std::string(".") + std::to_string(i), n_[i]);
    forAll(t1_, i)
        leaf(out, "vol_boundary.t1_" + std::string(".") + std::to_string(i), t1_[i]);
    forAll(t2_, i)
        leaf(out, "vol_boundary.t2_" + std::string(".") + std::to_string(i), t2_[i]);
    forAll(ownedBoundaryFaces_, p) leaf(out, "vol_boundary.ownedBoundaryFaces." + std::to_string(p), ownedBoundaryFaces_[p]);
    leaf(out, "to_owned_cell", toOwnedCell_);
    leaf(out, "vol_owned.cellWindowStart_", cellWindowStart_);
    leaf(out, "vol_owned.ownedCellsLayout_", ownedCellsLayout_);
    leaf(out, "vol_owned.resumeCellSteps_", resumeCellSteps_);
}
