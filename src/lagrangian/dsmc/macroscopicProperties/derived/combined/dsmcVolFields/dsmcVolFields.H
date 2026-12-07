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

Class
    dsmcVolFields

Description
    Geometric field for temperature, density, velocity, pressure.

SourceFiles
    dsmcVolFields.C

\*---------------------------------------------------------------------------*/

#ifndef dsmcVolFields_H
#define dsmcVolFields_H

#include "dsmcMemProfile.H"
#include "dsmcField.H"
#include "vector.H"
#include "polyMesh.H"
#include "volFields.H"
#include "dsmcCloud.H"
#include "HashSet.H"
#include <chrono>

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                        Class dsmcVolFields Declaration
\*---------------------------------------------------------------------------*/

class dsmcVolFields
:
	public dsmcField
{

protected:

    // Protected data

        dictionary propsDict_;

        label sampleInterval_;
        label sampleCounter_;
        scalar nTimeSteps_;
        
        scalar mfpTref_;
        label nMinParcelsTvib_;
        scalar iMeanMinTvib_;
        word fieldName_;
        
        labelList speciesIds_;
        labelList typeIdToSpeciesIndex_;
        
        // Each slot retains the legacy registry object in resident/fallback mode.
        // A live owned slot has no full-mesh GeometricField.
        template<class Type>
        class OutputField
        :
            public autoPtr<GeometricField<Type, fvPatchField, volMesh>>
        {
            typedef GeometricField<Type, fvPatchField, volMesh> Geo;
            typedef autoPtr<Geo> Base;
        public:
            const dsmcVolFields* model = nullptr;
            word objectName;
            dimensionSet dims = dimless;
            Field<Type> internal;
            List<Field<Type>> boundary;
            bool selected = false;

            bool live() const { return model || Base::valid(); }
            const word& name() const
            {
                return model ? objectName : Base::operator()().name();
            }
            Type& cell(label global)
            {
                return model ? internal[model->toOwned(global)] : Base::operator()()[global];
            }
            Type& face(label patch, label globalFace, label ownedFace)
            {
                return model ? boundary[patch][ownedFace]
                    : Base::operator()().boundaryFieldRef()[patch][globalFace];
            }
            const Type& readFace(label patch, label globalFace, label ownedFace) const
            {
                return model ? boundary[patch][ownedFace]
                    : Base::operator()().boundaryField()[patch][globalFace];
            }
            void select(bool enabled)
            {
                if (model) selected = enabled;
                else if (Base::valid()) Base::operator()().writeOpt() =
                    enabled ? IOobject::AUTO_WRITE : IOobject::NO_WRITE;
            }
            void releaseOwned()
            {
                model = nullptr;
                selected = false;
                internal.clear();
                boundary.clear();
            }
        };

        enum class OwnedMode { fallback, wallOnly, full };
        OwnedMode ownedMode_ = OwnedMode::fallback;
        label ownedVersion_ = -1;
        Map<scalar> interfaceDsmcN_;
        word ownedReason_;
        label constructedGlobal_ = 0;
        label constructedOwned_ = 0;
        std::int64_t savedInternalBytes_ = 0;
        void chooseOwnedMode();
        void exchangeInterfaceDsmcN();

        template<class Type>
        void constructSlot
        (
            OutputField<Type>&, const word&, const dimensionSet&, bool wall,
            IOobject::writeOption = IOobject::AUTO_WRITE
        );
        template<class Type>
        void writeSlot
        (
            const OutputField<Type>&, const fvMesh&, const labelList&,
            const labelList&, const labelList&, bool, bool
        ) const;

        OutputField<scalar> dsmcN_;
        OutputField<scalar> dsmcNMean_;
        OutputField<scalar> rhoN_;
        OutputField<scalar> rhoM_;
        OutputField<scalar> p_;
        OutputField<scalar> Ttra_;
        OutputField<scalar> Trot_;
        OutputField<scalar> Tvib_;
        OutputField<scalar> Telec_;
        OutputField<scalar> Tov_;
        OutputField<scalar> q_;
        OutputField<scalar> tau_;
        OutputField<scalar> Cp_;
        OutputField<scalar> Ch_;
        autoPtr<volScalarField> mfp_;
        autoPtr<volScalarField> mfpToDx_;
        autoPtr<volScalarField> DxToMfp_;
        autoPtr<volScalarField> meanCollisionRate_;
        autoPtr<volScalarField> measuredCollisionRate_;
        autoPtr<volScalarField> meanCollisionTime_;
        autoPtr<volScalarField> mctToDt_;
        autoPtr<volScalarField> meanCollisionSeparation_;
        autoPtr<volScalarField> SOF_;
        OutputField<scalar> Ma_;
        autoPtr<volScalarField> classIDistribution_;
        autoPtr<volScalarField> classIIDistribution_;
        autoPtr<volScalarField> classIIIDistribution_;
        autoPtr<volScalarField> densityError_;
        autoPtr<volScalarField> velocityError_;
        autoPtr<volScalarField> temperatureError_;
        autoPtr<volScalarField> pressureError_;
        OutputField<vector> UMean_;
        OutputField<vector> fD_;
        autoPtr<volVectorField> heatFluxVector_;
        autoPtr<volTensorField> pressureTensor_;
        autoPtr<volTensorField> shearStressTensor_;

        scalarField dsmcNCum_;
        scalarField nCum_;
        scalarField dsmcNElecLvlCum_;
        scalarField dsmcMCum_;
        scalarField mCum_;
        scalarField dsmcLinearKECum_;
        scalarField linearKECum_;
        scalarField dsmcErotCum_;
        scalarField dsmcZetaRotCum_;
        scalarField dsmcMuuCum_;
        scalarField dsmcMuvCum_;
        scalarField dsmcMuwCum_;
        scalarField dsmcMvvCum_;
        scalarField dsmcMvwCum_;
        scalarField dsmcMwwCum_;
        scalarField dsmcMccCum_;
        scalarField dsmcMccuCum_;
        scalarField dsmcMccvCum_;
        scalarField dsmcMccwCum_;
        scalarField dsmcEuCum_;
        scalarField dsmcEvCum_;
        scalarField dsmcEwCum_;
        scalarField dsmcECum_;
        scalarField zetaVib_;
        scalarField dsmcNClassICum_;
        scalarField dsmcNClassIICum_;
        scalarField dsmcNClassIIICum_;
        scalarField collisionSeparation_;
        scalarField dsmcNCollsCum_;
        vectorField dsmcMomentumCum_;
        vectorField momentumCum_;
        
        List<labelList> boundaryCells_;
        labelList sampledBoundaryPatches_;
        List<List<scalarField>> dsmcSpeciesEvibModCum_;
        List<scalarField> dsmcSpeciesEelecCum_;
        List<scalarField> dsmcNSpeciesCum_;
        List<scalarField> nSpeciesCum_;
        List<scalarField> dsmcMccSpeciesCum_;
        List<scalarField> speciesTvib_;
        List<scalarField> dsmcNGrndElecLvlSpeciesCum_;
        List<scalarField> dsmcN1stElecLvlSpeciesCum_;
        List<scalarField> speciesMfp_;
        List<scalarField> speciesMcr_;
        //- Boundary measurements
      
        List<scalarField> rhoNBF_;
        List<scalarField> rhoMBF_;
        List<scalarField> linearKEBF_;
        List<scalarField> ErotBF_;
        List<scalarField> zetaRotBF_;
        List<scalarField> qBF_;
        List<scalarField> zetaVibBF_;
        List<scalarField> rhoNIntBF_;
        List<scalarField> rhoNElecBF_;
        List<vectorField> momentumBF_;
        List<vectorField> fDBF_;

        List<List<scalarField>> speciesEvibBF_;
        List<List<scalarField>> speciesEelecBF_;
        List<List<scalarField>> speciesRhoNBF_;
        List<List<scalarField>> speciesMccBF_;
        List<List<scalarField>> speciesTvibBF_;
        List<List<scalarField>> speciesZetaVibBF_;
        List<List<List<scalarField>>> speciesEvibModBF_;

        //- Wall unit vectors
        //  temporary storage, should be done in boundaries/patch
        List<vectorField> n_;
        List<vectorField> t1_;
        List<vectorField> t2_;

        bool openmpFieldSampling_;
        //- §47: schedule for the activeCells sampling/combine loops
        // (static/guided/dynamic; default guided — per-cell parcel
        // counts are spatially clustered, static equal-cells split
        // is unfair).
        word openmpFieldSamplingSchedule_;
        bool averagingAcrossManyRuns_;
        bool pruneUnusedCumArrays_;
        bool measureClassifications_;
        bool measureMeanFreePath_;
        bool measureErrors_;
        bool densityOnly_;
        bool measureHeatFluxShearStress_;
        bool writeRotationalTemperature_;
        bool writeVibrationalTemperature_;
        bool writeElectronicTemperature_;
        bool restrictOutputFields_;
        HashSet<word> outputFieldNames_;
        bool writeForceMoment_;
        vector forceMomentReferencePoint_;
        labelList forceMomentWallPatchIds_;
        labelList forceMomentWallPatchIndices_;
        bool writeForceMomentCoefficients_;
        bool writeWallPressureCoefficient_;
        scalar forceMomentQInf_;
        scalar forceMomentPInf_;
        scalar forceMomentHeatFluxInf_;
        scalar forceMomentReferenceArea_;
        scalar forceMomentReferenceLength_;
        vector forceMomentDragDirection_;
        vector forceMomentLiftDirection_;
        vector forceMomentSideDirection_;
        word forceMomentFreestreamSource_;
        word forceMomentReferenceAreaDefinition_;
        word forceMomentReferenceLengthDefinition_;
        bool forceMomentReferencePointAutomatic_;
        vector forceMomentAutomaticReferencePoint_;
        vector forceMomentReferenceGeometryDirection_;
        bool forceMomentReferenceGeometryCached_;
        bool profileSummaryEnabled_;
        bool profileDetailEnabled_;
        scalar profileSampleAccumWallTime_;
        scalar profileSharedCacheBuildWallTime_;
        scalar profileSharedCacheAllocateWallTime_;
        scalar profileSharedCacheResetWallTime_;
        scalar profileSharedCacheParcelAccumWallTime_;
        scalar profileSharedCacheBaseAccumWallTime_;
        scalar profileSharedCacheVibAccumWallTime_;
        scalar profileSharedCacheElectronicAccumWallTime_;
        scalar profileSharedCacheClassAccumWallTime_;
        label profileSharedCacheDetailSampleCells_;
        label profileSharedCacheDetailSampleParcels_;
        scalar profileFieldCombineWallTime_;
        scalar profileCellReduceWallTime_;
        scalar profileBoundaryAccumWallTime_;
        scalar profileOutputSnapshotWallTime_;
        scalar profileOutputReduceWallTime_;
        scalar profileOutputComputeWallTime_;
        scalar profileFieldWriteWallTime_;
        scalar profileOutputResetWallTime_;
        scalar profileOutputRestoreWallTime_;
        scalar profileOutputTimeWallTime_;
        label profileCalls_;
        bool finalProfilePrinted_;

        //- Precomputed owned boundary face indices for replicated mesh sampling
        List<labelList> ownedBoundaryFaces_;

        //- Repartition version used to construct ownedBoundaryFaces_
        label ownedBoundaryFacesOwnerVersion_;

        //- M4 owned-only cumulative storage: when the replicated mesh runs in
        //  processor-write mode the per-cell cumulative arrays are allocated
        //  at owned-cell size and indexed through toOwnedCell_ instead of
        //  the global cell index.  GeoFields stay full-size for output.
        bool ownedStorageActive_;
        label ownedStorageOwnerVersion_;
        labelList toOwnedCell_;
        const dsmcOwnedCellIndex* sharedIndex_;
        bool pendingResumeReadIn_;

        //- mem24 S1: the per-cell cumulative arrays are NOT allocated by the
        //  constructor (the replicated-mesh owner map is unknown there).
        //  True once they hold their final-layout storage (owned-size or
        //  full-size); set by allocateCumArrays().
        bool cumStorageAllocated_;

        //- cellwindow (memory_opt.md 27.10): per-cell averaging window of the
        //  owned accumulators.  true (default, controlDict
        //  dsmcVolFieldsCellWindow): at an owner change a cell that stays on
        //  this rank keeps its accumulators and its window, a cell that
        //  arrives starts a new window, a departed one is dropped.  false:
        //  the old behaviour, every accumulator and the window restart.
        bool cellWindowEnabled_;
        bool migrateAccumulatorsEnabled_;

        //- cellwindow: owned layout; value of nTimeSteps_ at which the
        //  accumulators of owned cell i began.  The averaging steps of the
        //  cell are nTimeSteps_ - cellWindowStart_[i].  Empty = all 0 (not
        //  owned mode, or cellWindowEnabled_ false).
        scalarField cellWindowStart_;

        //- cellwindow: global ids of the cells of the current owned layout
        //  (to find the cells that stay at the next owner change); kept only
        //  while cellWindowEnabled_ in owned mode
        labelList ownedCellsLayout_;

        //- cellwindow: per-cell step counts read from a resume file (owned
        //  layout, -1 = not read); consumed by readResumeOwned()
        scalarField resumeCellSteps_;

        //- cellwindow diagnostic (controlDict dsmcVolFieldsWindowDiag,
        //  default false): shadow bookkeeping that is independent of the
        //  per-cell windows.  diagShadow_[g] = parcels sampled in cell g by
        //  the rank owning it at the time (full mesh, never remapped,
        //  summed over the ranks it is the whole-window history of the
        //  cell); diagBase_[g] = the global value of diagShadow_[g] when the
        //  cell arrived on this rank (so that dsmcNCum_ must equal
        //  global(diagShadow_) - diagBase_ for every owned cell)
        bool windowDiag_;
        scalarField diagShadow_;
        scalarField diagBase_;
        scalarField diagBefore_;
        DynamicList<scalar> diagStepSampled_;
        scalar diagDropped_;

        //- avgfix: value of the time instance a per-rank resume file was read
        //  from (0 if none); compared across ranks in resumeCheck()
        scalar resumeInstanceValue_;

        //- avgfix: time instance (directory name) current when the deferred
        //  resume read was armed in createField(): the run's start time, i.e.
        //  where the resume files of the run it restarts from are
        word resumeStartInstance_;

        //- avgfix: instance the last resume read took its file from
        word resumeUsedInstance_;

        //- outfields (memory_opt.md 27.4): when true (default; controlDict
        //  dsmcVolFieldsResidentOutputFields false) the full-mesh output
        //  GeoFields exist only for an output step: they are built at the
        //  start of the output-step calculateField() call, written by the
        //  solver (processor decomposition / runTime.write()), and released
        //  by releaseOutputFields().  false restores the old behaviour
        //  (all built once in createField() and resident for the whole run).
        bool lazyOutputFields_;

        //- outfields: Tov_ is kept resident for the whole run (it backs
        //  overallT(), read by the binary collision model during the run)
        //  when the collision model formulation needs it
        //  (inverseZvFormulation 2008) or dsmcVolFieldsKeepTovResident is on
        bool tovResident_;

        bool keepDeadCumArrays() const
        {
            return !pruneUnusedCumArrays_;
        }

        bool allocateHeatFluxCumArrays() const
        {
            return !pruneUnusedCumArrays_ || measureHeatFluxShearStress_;
        }

        bool allocateClassificationCumArrays() const
        {
            return !pruneUnusedCumArrays_ || measureClassifications_;
        }

        bool allocateMeanFreePathCumArrays() const
        {
            return !pruneUnusedCumArrays_ || measureMeanFreePath_;
        }

        bool allocateOutputScratchArrays() const
        {
            return !pruneUnusedCumArrays_;
        }

        //- mem24 S1: allocate active per-cell cumulative array (31
        //  scalar/vector arrays and the per-species lists) with n zeroed
        //  entries.  ownedLayout selects the pre-S1 owned-mode initial values
        //  (speciesTvib_ zeroed) or the pre-S1 full-size ones (speciesTvib_
        //  left uninitialised, as createField() used to do).  The two marks
        //  are the MemProfile labels of the first and second half.
        void allocateCumArrays
        (
            const label n,
            const bool ownedLayout,
            const char* scalarMark,
            const char* speciesMark
        );

        //- cellwindow: owner change in owned mode with per-cell windows.
        //  Re-allocate every persistent accumulator at the new owned size
        //  and copy the entries of the cells that stay (keepOld[new owned
        //  index] = old owned index, -1 for a cell that arrives, which
        //  starts at zero); the output scratch arrays (zetaVib_, species
        //  Mfp/Mcr/Tvib) are zeroed as at every re-allocation
        void resetOwnedScratch(const label n);
        void remapCumArrays(const labelList& keepOld, const label n);

        //- cellwindow: averaging steps of the owned cell with owned index o
        inline scalar cellSteps(const label o) const
        {
            return
                cellWindowStart_.size()
              ? nTimeSteps_ - cellWindowStart_[o]
              : nTimeSteps_;
        }

        //- cellwindow: one summary line (and, with
        //  dsmcVolFieldsWindowHist / dsmcVolFieldsWindowDiag, the histogram
        //  and the shadow check) at an output step; collective
        void windowReport(const char* phase);

        //- cellwindow diagnostic: the global shadow history of the cells
        //  (collective): G[g] = sum over the ranks of diagShadow_[g]
        void windowDiagGlobalShadow(scalarField& G) const;

        //- Allocate the cumulative arrays at owned-cell size (or full size in
        //  legacy modes) and rebuild the global-to-owned mapping.  A version
        //  mismatch after a DLB rebalance reallocates the accumulators: with
        //  cellWindowEnabled_ the cells that stay on this rank keep their
        //  accumulators and window, including arrivals when migration is enabled; without
        //  it every accumulator and the window restart (old behaviour).
        //  applyResume false (createField call): allocate only, leave the
        //  deferred averagingAcrossManyRuns resume read for the first
        //  sampling call.
        void initOwnedStorage
        (
            const bool applyResume = true,
            const bool allowMigrate = true
        );

        //- Global cell index to cumulative-array index.  In owned mode the
        //  mapping is precomputed; otherwise it is the identity.
        inline label toOwned(const label globalCell) const
        {
            if (sharedIndex_) return sharedIndex_->index(globalCell);
            return ownedStorageActive_ ? toOwnedCell_[globalCell] : globalCell;
        }

        //- True when per-cell cumulative arrays are owned-size
        inline bool ownedStorageActive() const
        {
            return ownedStorageActive_;
        }

    // Protected Member Functions

        //- Read the root (full-layout) resume file at the current time (or
        //  the latest earlier one).  Returns true if a file was read.
        bool readIn();

        void writeOut();

        // avgfix: averagingAcrossManyRuns resume files in owned
        // (replicatedMeshWriteMode processor) mode -- one file per rank in
        // processor<rank>/<time>/uniform/, owned layout, see dsmcVolFields.C

        //- Visit every accumulated per-cell array that is part of the resume
        //  state (same set and keys as the root resume file); op(key, array)
        template<class Op>
        void visitResumeCellArrays(Op& op);

        //- Visit every accumulated boundary array that is part of the resume
        //  state (same set and keys as the root resume file)
        template<class Op>
        void visitResumeBoundaryArrays(Op& op);

        //- Write this rank's owned-layout resume file (owned mode only)
        void writeOutOwned();

        //- Time directory name (<= current time) of processor<rank> that
        //  holds this field's per-rank resume file; word::null if none
        word findResumeInstance(const label rank) const;

        //- processor<rank>/<instance>/uniform below the case directory
        fileName resumeOwnedDir(const label rank, const word& instance) const;

        //- Load one per-rank file.  tryDirect: take it as this rank's own file
        //  if header, cell list and boundary face list equal the current ones
        //  (returns false, nothing modified, otherwise); !tryDirect: take only
        //  the entries of the cells/faces this rank owns now and count them
        //  in cellFound/faceFound.  Returns the header values in the
        //  reference arguments.
        bool loadResumeFile
        (
            const fileName& path,
            const bool tryDirect,
            const List<boolList>& ownedFaceMask,
            labelList& cellFound,
            List<labelList>& faceFound,
            scalar& fileNTimeSteps,
            label& fileRank,
            label& fileNRanks
        );

        //- Owned mode resume read from the per-rank files: true if per-rank
        //  files were used (readPath 'a' own file / 'b' general path),
        //  false if there is none (caller falls back to the root file)
        bool readResumeOwned(char& readPath);

        //- Keep only the entries of the faces this rank owns in every
        //  boundary accumulation array (the rest is zero)
        void maskBoundaryToOwnedFaces();

        //- Replicated full layout (gathered write): zero the cell entries of
        //  cells this rank does not own in every accumulated cell array, so
        //  that the next output-time reduction counts a history read from the
        //  root file exactly once
        void maskCellsToOwned();

        //- One log line per field at resume write / after resume read
        //  (nTimeSteps and MPI-reduced checksums); readPath is 0 for a write
        void resumeCheck(const char* phase, const char readPath);

        //- M2: build the GeoFields on demand (core set unconditionally,
        //  the rest behind their measure/write switches)
        //  tovOnly: build only Tov_ (resident reader of overallT())
        void constructOutputFields(const bool tovOnly = false);

        //- outfields: build / drop the wall coefficient GeoFields (Cp_, Ch_)
        //  according to writeWallPressureCoefficient_ and
        //  writeForceMomentCoefficients_
        void makeCoefficientFields();

        //- outfields: the output-step set is alive
        bool outputFieldsAlive() const
        {
            return dsmcN_.valid();
        }

        void calculateWallUnitVectors();

        void updateOwnedBoundaryFaces();

        bool outputFieldEnabled
        (
            const word& fieldKey,
            const word& objectName,
            const bool defaultEnabled = true
        ) const;


public:

    //- Runtime type information
    TypeName("dsmcVolFields");

    // Constructors

        //- Construct from components
        dsmcVolFields
        (
            Time& t,
            const polyMesh& mesh,
            dsmcCloud& cloud,
            const dictionary& dict
        );

    // Destructor

    ~dsmcVolFields();


    // Member Functions

      //- create initial field
      virtual void createField();

      //- calculate field
      virtual void calculateField();

      //- reset field if mesh has changed
      virtual void resetField();

      //- write field
      virtual void writeField();

      virtual void updateProperties(const dictionary& dict);

      //- memory_opt.md 22b.A: one MemInventory row per data member (and per
      //  member of the static shared sample cache); collective
      virtual void memProfileInventory(const char* tag) const;
    void vmaMembers(dsmcMemProfile::Members&) const;

    // Access

      //- outfields: release the output-step GeoFields (all except a
      //  resident Tov_); no-op when none is alive or when the fields are
      //  resident by configuration
      virtual void releaseOutputFields();
      void ownedOutputNames(DynamicList<word>& names) const override;
      void writeOwnedOutput
        (
            const fvMesh& procMesh, const labelList& cells,
            const labelList& faces, const labelList& patches, bool checked
        ) const override;

      //- outfields: a reader of a field that is not resident is a fatal
      //  error, never a silent zero
      virtual scalar translationalT(const label cellI)
      {
          if (!Ttra_.valid())
          {
              FatalErrorInFunction
                  << "Ttra_ is not resident (dsmcVolFieldsResidentOutputFields"
                  << " false builds the output fields only at output steps)."
                  << " Set dsmcVolFieldsResidentOutputFields true."
                  << exit(FatalError);
          }
          return Ttra_()[cellI];
      }

      virtual scalar overallT(const label cellI)
      {
          if (!Tov_.valid())
          {
              FatalErrorInFunction
                  << "Tov_ is not resident but overallT() was called"
                  << " (collision model reads the macroscopic temperature)."
                  << " Set dsmcVolFieldsKeepTovResident true or"
                  << " dsmcVolFieldsResidentOutputFields true."
                  << exit(FatalError);
          }
          return Tov_()[cellI];
      }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
