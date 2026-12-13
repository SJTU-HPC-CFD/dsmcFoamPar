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
    Foam::dsmcCloud

Description
    Templated base class for dsmc cloud

SourceFiles
    dsmcCloudI.H
    dsmcCloud.C

\*---------------------------------------------------------------------------*/

#ifndef dsmcCloud_H
#define dsmcCloud_H

#include "Cloud.H"

#include "dsmcParcel.H"
#include "IOdictionary.H"
#include "autoPtr.H"
#include "Random.H"
#include "dynamicFvMesh.H"
#include "volFields.H"
#include "scalarIOField.H"
#include "BinaryCollisionModel.H"

#include "dsmcBoundaries.H"
#include "dsmcAllConfigurations.H"
#include "dsmcFieldProperties.H"
#include "dsmcFaceTracker.H"
#include "dsmcControllers.H"
#include "dsmcCoordinateSystem.H"
#include "porousMeasurements.H"
#include "dsmcDynamicLoadBalancing.H"
#include "dsmcReplicatedMesh.H"

#include "dsmcReactions.H"
#include "collisionPartnerSelection.H"
#include "boundaryMeasurements.H"
#include "cellMeasurements.H"

#include "molsToDelete.H"
#include "dsmcLazyZeroBuffer.H"
#include "dsmcOwnedCellIndex.H"
#include "dsmcMemProfile.H"

#ifdef _OPENMP
#include <omp.h>
#endif

#include <cstdint>
#include <fstream>
#include <memory>
#include <vector>

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// A separate xoshiro256** stream per move worker. No cached Gaussian state.
class dsmcWallRng
{
    uint64_t s_[4];

    static uint64_t mix(uint64_t z)
    {
        z = (z ^ (z >> 30))*0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27))*0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }

    static uint64_t rotate(uint64_t x, unsigned k)
    {
        return (x << k) | (x >> (64 - k));
    }

public:
    void seed(label rank, label worker, label timeIndex, uint64_t call)
    {
        const uint64_t id = (uint64_t(rank) << 32) | uint32_t(worker);
        uint64_t state = mix(id) ^ mix(uint64_t(timeIndex) + 0x77616c6cULL);
        state = mix(state) ^ mix(call);
        for (auto& x : s_) x = mix(state += 0x9e3779b97f4a7c15ULL);
    }

    scalar sample01()
    {
        const uint64_t result = rotate(s_[1]*5, 7)*9;
        const uint64_t t = s_[1] << 17;
        s_[2] ^= s_[0];
        s_[3] ^= s_[1];
        s_[1] ^= s_[2];
        s_[0] ^= s_[3];
        s_[2] ^= t;
        s_[3] = rotate(s_[3], 45);
        return scalar((result >> 11)*1.1102230246251565e-16);
    }
};

/*---------------------------------------------------------------------------*\
                         Class dsmcCloud Declaration
\*---------------------------------------------------------------------------*/


class dsmcCloud
:
    public Cloud<dsmcParcel>
{
public:
    // One set of rank-local counters shared by all patches and fields.
    struct Phase4Next
    {
        explicit Phase4Next(const dictionary& dict);
        const bool lazyCounts, fluxCache, faceBlocks, parallelScan, batchId, diag;
        long long n1Skip = 0, n1Refresh = 0;
        long long n2Hit = 0, n2Miss = 0, n2Fallback = 0;
        long long n3Hit = 0, n3Fallback = 0, n4Hit = 0, n4Fallback = 0;
        long long n5Hit = 0, n5Parcels = 0, n5Fallback = 0;
        long long inbound = 0, chunks = 0, directCells = 0;
        double midMig = 0, unpack = 0, scan = 0;
        bool m1Delete = false, m2Release = false, f2Cache = false;
        scalar f1Weight = 0;
        long long m1DelHits = 0, m1DelParcels = 0, m2RelHits = 0, m2RelBytes = 0;
        long long f1Hits = 0, f2Hits = 0;
        struct DirectThread
        {
            double seconds = 0;
            long long parcels = 0, cells = 0;
        };
        std::vector<DirectThread> directThreads;
        struct Checkpoint
        {
            label step;
            double pre, mid, post;
        };
        std::vector<Checkpoint> checkpoints;
    };

    Phase4Next& phase4Next() const { return phase4Next_; }


private:

    // Private data

        //- Cloud type - used to set the name of the parcel properties
        //  dictionary by appending "Properties"
        const word& cloudName_;

        //- References to the mesh and time databases
        const dynamicFvMesh& mesh_;

        //- Dictionary of particle properties
        IOdictionary particleProperties_;

        //- Dictionary of simulation properties
        dictionary controlDict_;
        mutable Phase4Next phase4Next_;

        //- A list of unique instances of molecule types in the
        //  simulation.  The position of an entry in the list maps to
        //  the label identifying the typeId, i.e. where typeIdList_ =
        //  (N2 O2 CO2) N2 has typeId label = 0, O2 = 1, CO2 = 2.
        List<word> typeIdList_;

        //- Coordinate system model: Cartesian, axisymmetric, spherical
        autoPtr<dsmcCoordinateSystem> dsmcCoordinateSystem_;

        //- True when all cells share the same DSMC time-step
        bool uniformDeltaT_;

        //- Porous measurements model: no, instantaneous, global
        autoPtr<porousMeasurements> porousMeasurements_;

        //- Write out the information to terminal every nTerminalOutputs
        label nTerminalOutputs_;

        //- Enable low-overhead solver timing summary
        bool profileSummary_;

        //- Enable extra profiling diagnostics
        bool profileDetail_;

        //- True while timing an evolve step
        bool profileTimingActive_;

        //- Number of profiled evolve calls
        label profileSteps_;

        //- OpenMP controls
        bool openmpEnabled_;
        bool openmpMoveEnabled_;
        bool trackerActive_;
        label ompNumThreads_;
        word openmpCollisionSchedule_;
        label openmpCollisionChunk_;
        struct MovePhase3;
        std::unique_ptr<MovePhase3> movePhase3_;
        word openmpMoveSchedule_;
        label openmpMoveChunk_;

        //- cloudarrays 3c (memory_opt.md 27.6): cloudOwnedCollisionArrays
        //  (default true).  Master switch of the owned-sized run-time
        //  collision arrays below.
        bool ownedCollisionArrays_;

        //- Candidates of the last collide() summed over the cells: the only
        //  per-step quantity the DLB code and the diagnostics read from the
        //  former per-cell nCandidatesPerCell_.  Set by the collision model.
        label lastCandidateTotal_;

        //- Per-cell collision candidate counts.  Legacy full-mesh array,
        //  allocated and written ONLY with cloudOwnedCollisionArrays false
        //  (A/B memory comparison); nothing reads it.  Empty by default.
        labelList nCandidatesPerCell_;

        //- (moveItersPerCell_ and moveItersPerCellCumulative_ were never
        //  written or read: removed in cloudarrays 3c)

        //- Optional ordered parcel view used by migration paths
        List<dsmcParcel*> moveOrderedParcels_;
        labelList moveOrderedThreadOffsets_;
        bool moveOrderedParcelsValid_;
        bool moveAppendCaptureActive_;
        label moveAppendCaptureDepth_;
        DynamicList<dsmcParcel*> moveAppendedParcels_;

        //- Accumulated wall/cpu timings
        scalar profileFullEvolveWall_;
        scalar profileMoveAndCollideWall_;
        scalar profileMoveWall_;
        scalar profileBuildCellOccupancyWall_;
        scalar profileCollisionWall_;
        scalar profilePostFieldsWall_;
        scalar profilePostReactionsWall_;
        scalar profilePostFieldCalcWall_;
        scalar profilePostFieldWriteWall_;
        scalar profilePostControllersWall_;
        scalar profilePostBoundariesWall_;
        scalar profilePostBoundaryMeasWall_;
        scalar profilePostCleanWall_;
        scalar profilePostTrackingCleanWall_;
        scalar profilePostBoundaryMeasCleanWall_;
        scalar profilePostCellMeasCleanWall_;
        scalar profileFullEvolveCpu_;
        scalar profileMoveAndCollideCpu_;
        scalar profileMoveCpu_;
        scalar profileBuildCellOccupancyCpu_;
        scalar profileCollisionCpu_;
        scalar profilePostFieldsCpu_;
        scalar profilePostReactionsCpu_;
        scalar profilePostFieldCalcCpu_;
        scalar profilePostFieldWriteCpu_;
        scalar profilePostControllersCpu_;
        scalar profilePostBoundariesCpu_;
        scalar profilePostBoundaryMeasCpu_;
        scalar profilePostCleanCpu_;
        scalar profilePostTrackingCleanCpu_;
        scalar profilePostBoundaryMeasCleanCpu_;
        scalar profilePostCellMeasCleanCpu_;

        bool unifyMoveOccupancyView_;
        std::int64_t unifyZeroDelCopies_ = 0;
        std::int64_t unifyMoveOccInputs_ = 0;
        std::int64_t unifyMoveReleases_ = 0;
        std::int64_t unifyDlbOccInputs_ = 0;
        bool memProfileVmaTags_;
        void memProfileVmaTags(const char* tag);
        void memProfileDlbVmaTags(const label step);
        void releaseMoveOrderedParcelsKeepOccupancy();

        //- Flat cell occupancy view used by OpenMP paths
        DynamicList<dsmcParcel*> occupancyOrderedParcels_;
        labelList occupancyCellOffsets_;
        labelList occupancyActiveCells_;
        labelList occupancyCollisionCells_;
        labelList occupancyOwnedCollisionCells_;
        bool occupancyOrderedParcelsValid_;
        // Flat occupancy plus pending appends contains every live parcel exactly once.
        bool occupancyParcelsComplete_ = false;
        mutable bool cellOccupancyMaterialized_;
        // memory_opt.md 22.2: one lazily-zero mmap'd array of nCells labels
        // per OpenMP thread (replaces List<labelList>); untouched pages are
        // not resident.  Indexed by global cell index exactly as before.
        std::vector<std::unique_ptr<dsmcLazyZeroLabelArray>>
            occupancyThreadCellCounts_;
        //- owner version (rebalanceCount + autoRebalanceCount) seen by the
        //  last threaded build; a change makes the next build drop all pages
        label occupancyCountsOwnerVersion_;
        List<DynamicList<label>> occupancyThreadActiveCells_;
        labelList occupancyTotalCounts_;
        // §46 P1 reverted: the sparse-clear/parallel-classification trial
        // (saved last-active set + atomic-fill lists) measured slower than
        // the serial form at nCells = 5.8M; members removed with the code.
        // See worklog §46.5.

        //- A data structure holding which particles are in which cell
        //List<DynamicList<dsmcParcel*> > cellOccupancy_;
        DynamicList<DynamicList<dsmcParcel*>> cellOccupancy_; // EDITED VINCENT

        //- mem24 S2: the eight per-cell lists below (rhoNMeanElectron_ ..
        //  cellVelocity_) are only read/written by removeElectrons() and
        //  addElectrons(), which run only when the species list contains
        //  "e-".  They are default-constructed empty and allocated at nCells
        //  (global cell index, zero) by allocateElectronLists() on the first
        //  call of either function.
        //- A data structure holding electron number density
        scalarList rhoNMeanElectron_;

        //- A data structure holding electron mass density
        scalarList rhoMMeanElectron_;

        //- A data structure holding all species mass density
        scalarList rhoMMean_;

        //- A data structure holding electron momentum
        List<vector> momentumMeanElectron_;

        //- A data structure holding all species momentum
        List<vector> momentumMean_;

        //- A data structure holding electron linearKE
        scalarList linearKEMeanElectron_;

        //- A data structure holding electron temperature
        scalarList electronTemperature_;

        //- A data structure holding cell velocity
        List<vector> cellVelocity_;

        //- A field holding the value of (sigmaT * cR)max for each
        //  cell (see Bird p220). Initialised with the parcels,
        //  updated as required, and read in on start/restart.
        volScalarField sigmaTcRMax_;

        //- The remainder from the previous collision selections (NTC).
        //  cloudarrays 3c: with collisionRemainderOwned_ it is owned-sized
        //  and indexed by ownedCellIndex_.index(cell) (= position in the
        //  replicated mesh's ascending myCells_); otherwise full-mesh,
        //  indexed by the global cell as before.  Access through
        //  collisionRemainder(cell).
        scalarField collisionSelectionRemainder_;
        bool collisionRemainderOwned_;
        dsmcOwnedCellIndex ownedCellIndex_;

        //- Parcel constant properties - one for each type
        List<dsmcParcel::constantProperties> constProps_;

        //- Random number generator
        Random rndGen_;

        //- Controllers
        dsmcControllers controllers_;

        //- Load balancing
        dsmcDynamicLoadBalancing dynamicLoadBalancing_;

        //- Replicated mesh ownership/migration path
        autoPtr<dsmcReplicatedMesh> replicatedMesh_;

        //- Boundary measurements
        boundaryMeasurements boundaryMeas_;

        //- Measurement fields
        //dsmcStandardFields standardFields_;

        dsmcFieldProperties fields_;

        //- Boundaries
        dsmcBoundaries boundaries_;

        //- Flux-face tracking
        dsmcFaceTracker trackingInfo_;


      // References to the cloud sub-models

        //- Binary collision model
        autoPtr<BinaryCollisionModel> binaryCollisionModel_;

        //- Collision selection routine model
        autoPtr<collisionPartnerSelection> collisionPartnerSelectionModel_;

        //- Chemical reactions
        dsmcReactions reactions_;

        //- Calculation of the mean collision separation
        cellMeasurements cellMeas_;



    // Private Member Functions


        label pickFromCandidateList
        (
            DynamicList<label>& candidatesInCell
        );

        // Whenever you pick from the candidate list
        // always update the candidate sublist
        void updateCandidateSubList
        (
            const label& candidate,
            DynamicList<label>& candidatesInSubCell
        );

        label pickFromCandidateSubList
        (
            DynamicList<label>& candidatesInCell,
            DynamicList<label>& candidatesInSubCell
        );

        //- Build the constant properties for all of the species
        void buildConstProps();

        //- Print dsmcInitialise+ time-step parameters for control-file update
        void printInitialiseTimeStepCalculation
        (
            Time& runTime,
            const IOdictionary& dsmcInitialiseDict
        ) const;

        //- Record which particles are in which cell
        void buildCellOccupancy();

        //- memory_opt.md 22.1: collective memory checkpoints (inline tests
        //  of one bool when replicatedMeshMemProfile is off).  memStage only
        //  fires inside the first replicatedMeshMemProfileDetailSteps steps.
        inline void memMark(const char* l) const
        {
            if (dsmcMemProfile::enabled())
            {
                dsmcMemProfile::markImpl(l, std::int64_t(this->size()));
            }
        }

        inline void memStage(const char* l) const
        {
            if (dsmcMemProfile::stageActive())
            {
                dsmcMemProfile::markImpl(l, std::int64_t(this->size()));
            }
        }


        //- Materialize DynamicList cell occupancy from the flat view
        void materializeCellOccupancy();

        //- When mesh changed, relocate the patch/face of stuck parcels
        void relocateStuckParcels();

        //- memory_opt.md 22.3 F: copy the parcels of the least occupied arena
        //  blocks into free slots of the other blocks (cloud list order and
        //  every holder of dsmcParcel* preserved), so that the following
        //  arenaTrim can return the emptied blocks.  Serial point only.
        void compactParcelArena(const double retainFraction);

        //- When mesh has changed, changed the size of cellOccupancy_
        void buildCellOccupancyFromScratch();

        //- In-solver parallel fill from dsmcInitialiseDict (cells owned by
        //  this rank only); requires replicatedMesh initialised and the
        //  dsmcInitialiseDict configurations to support per-cell fill
        //  (dsmcMeshFill)
        void initialFillFromDict(const IOdictionary& dsmcInitialiseDict);

        //- When mesh has changed, change the size of collisionSelectionRemainder_
        void buildCollisionSelectionRemainderFromScratch();

        //- cloudarrays 3c: true if the owned-sized collision arrays may be
        //  used with the present configuration (logs the reason if not)
        bool ownedCollisionArraysSupported(const bool log);


        //- When mesh has changed, update the boundaries
        void resetBoundaries();

        //- When mesh has changed, update the measurement tools
        void resetMeasurementTools();

        //- Refresh whether face-flux tracking is required by active fields
        //  (also allocates/frees the face-flux arrays of trackingInfo_)
        void refreshTrackerUsage();

        //- Invalidate cached parcel-order/occupancy views after particle edits
        void invalidateParcelTraversalCaches();

        //- True when the current run has no scheduled solver write time
        bool noScheduledFieldOutput() const;

        //- True when collisions need live macroscopic field temperatures
        bool collisionModelUsesMacroscopicFieldTemperature() const;

        //- mem24 S2: allocate the eight electron/cell-velocity lists at
        //  mesh_.nCells() (zero) unless already allocated
        void allocateElectronLists();

        //- Remove electrons after adding their velocities to a DynamicList
        void removeElectrons();

        //- Add an electron where an ion is found, after the move function
        void addElectrons();

        //- Calculate collisions between molecules
        void collisions();

        //- Disallow default bitwise copy construct
        dsmcCloud(const dsmcCloud&);

        //- Disallow default bitwise assignment
        void operator=(const dsmcCloud&);


public:

    // Constructors

        //- Construct given name and mesh, will read Parcels and fields from
        //  file
        dsmcCloud
        (
            Time& t,
            const word& cloudName,
            const dynamicFvMesh& mesh,
            bool readFields = true
        );

        //- Construct given name, mesh and initialisation dictionary.
        dsmcCloud
        (
            Time& t,
            const word& cloudName,
            const dynamicFvMesh& mesh,
            const IOdictionary& dsmcInitialiseDict,
            const bool& clearFields
        );

/*
        //- Construct for deleteParcels
        dsmcCloud
        (
            Time& t,
            const word& cloudName,
            const fvMesh& mesh,
            label dummy,
            bool readFields = true
        );

        //- Construct for mapping
        dsmcCloud
        (
            Time& t,
            const word& cloudName,
            const fvMesh& mesh,
            const vector& translationVector,
            const vector& scaleVector,
            bool readFields = true
        );*/

    //- Destructor
     virtual ~dsmcCloud();


    //- Type of parcel the cloud was instantiated for
//     typedef dsmcParcel parcelType;


    // Member Functions

        // Access

    // References to the mesh and databases

        //- Return the cloud type
        inline const word& cloudName() const;

        //- Return refernce to the mesh
        inline const dynamicFvMesh& mesh() const;


    // References to the dsmc specific data

        //- Return particle properties dictionary
        inline const IOdictionary& particleProperties() const;

        //- Return particle properties dictionary
        inline const dictionary& controlDict() const;

        //- Return the idList
        inline const List<word>& typeIdList() const;

        //- Return the number of real particles represented by one parcel
        inline scalar nParticle() const;

        //- Return the number of real particles represented by one parcel
        inline const volScalarField& nParticles() const;

        //- Return the number of real particles represented by one parcel for
        //  a given cell
        inline scalar nParticles(const label celli) const;

        //- Return the number of real particles represented by one parcel for
        //  a given patch/face couple
        inline scalar nParticles(const label patchi, const label facei) const;

        //- Return the DSMC time-step field
        inline const scalarField& deltaTField() const;

        //- Return the DSMC time-step for a given cell
        inline scalar deltaTValue(const label celli = 0) const;

        //- Return true when all cells share the same DSMC time-step
        inline bool uniformDeltaT() const;

        //- Return the number of timesteps to write out to terminal at
        inline label nTerminalOutputs() const;

        //- Return the cell occupancy addressing
        inline const DynamicList<DynamicList<dsmcParcel*> >& //EDITED VINCENT
        cellOccupancy() const;

        //- Return the sigmaTcRMax field.  non-const access to allow
        // updating.
        inline volScalarField& sigmaTcRMax();

        //- Return the collision selection remainder of a cell (cloudarrays
        //  3c).  The cell must be owned by this rank when the remainder is
        //  owned-sized (FatalError otherwise).  Non-const to allow updating.
        inline scalar& collisionRemainder(const label cellI);

        //- True if the remainder is owned-sized
        inline bool collisionRemainderOwned() const
        {
            return collisionRemainderOwned_;
        }

        //- cloudarrays 3c: switch the remainder to owned storage (compact the
        //  full-mesh array, values kept bitwise).  Called once the owned set
        //  is final: at the end of the replicated mesh's initialize() (after
        //  a processor-checkpoint restore, which can change the owner map)
        //  and after the remainder is drawn when the mesh was initialised
        //  first.  No-op unless the replicated mesh is active and supports it.
        //  A later owner change goes through setOwnedCollisionRemainder().
        void adoptOwnedCollisionRemainder(const bool log = true);

        //- cloudarrays 3c: install the remainder of a NEW owned set (values
        //  ordered like the ascending list); rebuilds ownedCellIndex_.  Only
        //  with collisionRemainderOwned().
        void setOwnedCollisionRemainder
        (
            const labelList& ownedAscending,
            const scalarField& values
        );

        //- Owned-cell index (valid when collisionRemainderOwned())
        inline const dsmcOwnedCellIndex& ownedCellIndex() const
        {
            return ownedCellIndex_;
        }

        //- Return all of the constant properties
        inline const List<dsmcParcel::constantProperties>&
        constProps() const;

        //- Return the constant properties of the given typeId
        inline const dsmcParcel::constantProperties&
        constProps(label typeId) const;

        //- Return refernce to the random object
        inline Random& rndGen();

        //- Install a thread-local collision RNG while inside collision kernels
        void setCollisionRngContext(dsmcFastRng* rng);

        //- Clear the thread-local collision RNG context
        void clearCollisionRngContext();

        //- Collision/reaction hot-path random scalar with thread-local fallback
        scalar collisionSample01();

        //- Collision/reaction hot-path random label with thread-local fallback
        label collisionRandomLabel
        (
            const label valOne,
            const label valTwo
        );

    // Random implementation corrections
        //Generates a random integer between valMin and valMax
        label randomLabel
        (
            const label valOne,
            const label valTwo
        );

    // Kinetic theory helper functions

        //- Generate a random velocity sampled from the Maxwellian speed
        // distribution
        vector equipartitionLinearVelocity
        (
            const scalar temperature,
            const scalar mass
        );

        //- Generate a random velocity sampled from the Chapman-Enskog speed
        // distribution
        vector chapmanEnskogVelocity
        (
            const scalar temperature,
            const scalar mass,
            const vector& q,
            const tensor& tau
        );

        //- Generate a random velocity sampled from the Generalised
        //  Chapman-Enskog distribution speed
        void generalisedChapmanEnskog
        (
            const label& typeID,
            const scalar& translationalTemperature,
            const scalar& rotationalTemperature,
            const scalar& vibrationalTemperature,
            const scalar& mass,
            const vector& D,
            const vector& qTra,
            const vector& qRot,
            const vector& qVib,
            const tensor& tau,
            scalar& ERot,
            labelList& vibLevel,
            vector& U
        );

        //- Generate a random rotational energy, sampled from the
        // equilibrium distribution (Bird eqn 11.22 and 11.23 and
        // adapting code from DSMC3.FOR)
        scalar equipartitionRotationalEnergy
        (
            const scalar temperature,
            const scalar rotationalDegreesOfFreedom
        );

        //- Generate a random vibrational energy
        labelList equipartitionVibrationalEnergyLevel
        (
            const scalar temperature,
            const label nVibrationalModes,
            const label typeId
        );

        //- Generate a random electronic energy level
        label equipartitionElectronicLevel
        (
            const scalar temperature,
            const labelList& electronicDegeneracyList,
            const scalarList& electronicEnergyList
        );

        //- Random-generator-parameterised overloads for parallel fill
        vector equipartitionLinearVelocity
        (
            const scalar temperature,
            const scalar mass,
            Random& random
        );

        scalar equipartitionRotationalEnergy
        (
            const scalar temperature,
            const scalar rotationalDegreesOfFreedom,
            Random& random
        );

        labelList equipartitionVibrationalEnergyLevel
        (
            const scalar temperature,
            const label nVibrationalModes,
            const label typeId,
            Random& random
        );

        label equipartitionElectronicLevel
        (
            const scalar temperature,
            const labelList& electronicDegeneracyList,
            const scalarList& electronicEnergyList,
            Random& random
        );

        // - Generate a LB post-collision rotational energy
        scalar postCollisionRotationalEnergy
        (
            const scalar rotationalDof,
            const scalar ChiB
        );

        // - Generate a LB post-collision vibrational energy
        label postCollisionVibrationalEnergyLevel
        (
            bool postReaction,
            const label vibLevel,
            const label iMax,
            const scalar thetaV,
            const scalar thetaD,
            const scalar refTempZv,
            const scalar omega,
            const scalar Zref,
            const scalar Ec,
            const scalar fixedZv = 0,
            const label invZvFormulation = 2,
            const label cellI = 0
        );

        // - Generate a LB post-collision electronic energy level
        label postCollisionElectronicEnergyLevel
        (
            const scalar Ec,
            const label jMax,
            const scalar omega,
            const scalarList& EElist,
            const labelList& gList
        );

        // From the Maxwellian distribution:
        //- Average particle speed
        inline scalar maxwellianAverageSpeed
        (
            const scalar temperature,
            const scalar mass
        ) const;

        inline scalarField maxwellianAverageSpeed
        (
            const scalarField& temperature,
            const scalar mass
        ) const;

        //- RMS particle speed
        inline scalar maxwellianRMSSpeed
        (
            const scalar temperature,
            const scalar mass
        ) const;

        inline scalarField maxwellianRMSSpeed
        (
            const scalarField& temperature,
            const scalar mass
        ) const;

        //- Most probable speed
        inline scalar maxwellianMostProbableSpeed
        (
            const scalar temperature,
            const scalar mass
        ) const;

        inline scalarField maxwellianMostProbableSpeed
        (
            const scalarField& temperature,
            const scalar mass
        ) const;


    // Sub-models

        //- Return reference to binary elastic collision model
        inline const BinaryCollisionModel&  binaryCollision() const;

        //- Return non-const reference to binary elastic collision model
        inline BinaryCollisionModel& binaryCollision();

        inline const dsmcBoundaries& boundaries() const;
        inline dsmcBoundaries& boundaries();

        inline const dsmcFieldProperties& fields() const;
        inline dsmcFieldProperties& fields();

        inline const dsmcControllers& controllers() const;
        inline dsmcControllers& controllers();

        //- Return reference to coordinate system model
        inline const dsmcCoordinateSystem& coordSystem() const;

        //- Return non-const reference to coordinate system model
        inline dsmcCoordinateSystem& coordSystem();

        //- Return reference to porous measurements model
        inline const porousMeasurements& porousMeas() const;

        //- Return non-const reference to porous measurements model
        inline porousMeasurements& porousMeas();

        inline const dsmcDynamicLoadBalancing& dynamicLoadBalancing() const;
            inline dsmcDynamicLoadBalancing& dynamicLoadBalancing();

            inline bool replicatedMeshActive() const;
            inline bool ownsCellForInjection(const label cellI) const;
            inline bool isOutputRank() const;
            inline const dsmcReplicatedMesh& replicatedMesh() const;
            inline dsmcReplicatedMesh& replicatedMeshRef();

            inline const dsmcFaceTracker& tracker() const;
        inline dsmcFaceTracker& tracker();

        inline const dsmcReactions& reactions() const;
        inline dsmcReactions& reactions();


        inline const boundaryMeasurements& boundaryFluxMeasurements() const;
        inline boundaryMeasurements& boundaryFluxMeasurements();

        inline const cellMeasurements& cellPropMeasurements() const;
        inline cellMeasurements& cellPropMeasurements();

      // Check

            //- Calculate properties of system
            inline scalarList infoMeasurements();

            //- Print cloud information
            void info();

            //- Baseline move-counter values for the per-rank profile columns.
            double moveDetailCumulative(const label idx) const;

            //- §15.4: cumulative collision/candidate counters (hooked from
            //  the collision partner selection, O(1) per collide call).
            //  Double-backed: at 1200w scale these exceed int32 within
            //  ~100 steps (double->label conversion raises SIGFPE under
            //  FOAM_SIGFPE).
            void addToCumulativeCollisions
            (
                const label nColl,
                const label nCand
            );

            double cumulativeCollisions() const;

            double cumulativeCollisionCandidates() const;

            bool appendParcelsToOccupancy
            (
                const UList<dsmcParcel*>& parcels,
                const bool requireOwned
            );

            //- reactionOccupancyAppend switch (controlDict, default false)
            bool reactionOccupancyAppendEnabled() const;

            //- Replaces the post-collision buildCellOccupancy() of a step
            //  with reactions.  preSize/mark/preValid are the cloud size,
            //  moveAppendedParcels_ size and flat-view validity captured
            //  before collisions().  Switch off -> plain buildCellOccupancy().
            //  Returns true when the incremental path (or the zero-new
            //  skip) left a current flat view.
            bool updateOccupancyAfterReactions
            (
                const label preSize,
                const label mark,
                const bool preValid
            );

            //- Count a flat-view invalidation after controlAfterCollisions
            void noteReactionOccupancyLateInvalidate();

             //- Check if load balance is required
            void loadBalanceCheck();

            //- Perform load balance
            void loadBalance(const label noRefinement = 0);

	    // Mapping

            //- Remap the cells of particles corresponding to the
            //  mesh topology change with a default tracking data object
            void autoMap(const mapPolyMesh&);


            //- Dump particle positions to .obj file
            void dumpParticlePositions() const;

            void insertParcelInCellOccupancy(dsmcParcel* p);

            void removeParcelFromCellOccupancy
            (
                const label& cellMolId,
                const label& cell
            );

            void reBuildCellOccupancy();


        // Cloud evolution functions

            //- Add new parcel
            void addNewParcel
            (
                const vector& position,
                const vector& U,
                const scalar RWF,
                const scalar ERot,
                const label ELevel,
                const label cellI,
                const label tetFaceI,
                const label tetPtI,
                const label typeId,
                const label newParcel,
                const label classification,
                const UList<label>& vibLevel
            );

            //- Add new stuck parcel
            // used to clone stuck particles during evolution of coordinate
            // system (axisymmetric, spherical)
            void addNewStuckParcel
            (
                const vector& position,
                const vector& U,
                const scalar RWF,
                const scalar ERot,
                const label ELevel,
                const label cellI,
                const label tetFaceI,
                const label tetPtI,
                const label typeId,
                const label newParcel,
                const label classification,
                const UList<label>& vibLevel,
                // stuck properties of the parent parcel:
                // wallTemperature:
                //   [0]: Temperature
                //   [1]: Patch index
                //   [2]: Face index
                //   [3]: Pre-interaction energy (note: this is split across all
                //        splitted parcels)
                const scalarField& wallTemperature,
                // wallVectors:
                //   [0]: Wall unit tangential vector 1
                //   [1]: Wall unit tangential vector 2
                //   [2]: Wall unit normal vector
                //   [3]: Pre-interaction momentum (note: this is split across
                //        all splitted parcels)
                const vectorField& wallVectors
            );

            //- redistribute vibrational energy after a reaction
            scalar energyRatio
            (
                scalar ChiA,
                scalar ChiB
            );

            //- redistribute vibrational energy after a reaction
            scalar PSIm
            (
                scalar DOFm,
                scalar DOFtot
            );

            //- Evolve the cloud (move, collide, compute)
            void evolve();
            void profileAfterOutputRelease()
            {
                char tag[64];
                std::snprintf(tag, sizeof(tag), "step %d after output release", int(mesh_.time().timeIndex()));
                memProfileVmaTags(tag);
            }

            //- Evolve the cloud (move, collide)
            void evolve_moveAndCollide();

            //- Evolve the cloud (compute)
            void evolve_fields();

            //- Print accumulated profiling summary
            void printProfileSummary() const;

            //- memory_opt.md 22.1 (replicatedMeshMemProfile): print the
            //  large-array inventory; collective, no-op when switched off
            void memProfileInventory(const char* tag) const;

            //- memory_opt.md 22b.A: per-member inventory of every dsmcField
            //  model (dsmcVolFields); collective, no-op when switched off
            void memProfileFieldsInventory(const char* tag) const;

            //- memory_opt.md 22b.C1: dsmcParcel arena block statistics
            //  (collective; serial point; no-op when switched off)
            void memProfileArena(const char* tag) const;

            //- Report the full wall time of the last completed main-loop
            //  iteration (forwarded to the replicated mesh for the wall
            //  trigger metric; no-op without replicated mesh)
            void setLastStepWallTime(const scalar t);
            //- cloudarrays 3c: cells with candidates in the last collision step
            //  and their counts (parallel lists, a cell may appear twice)
            void accumulateCellCostCandidates
            (
                const labelList& cells,
                const labelList& counts
            );   // §45 P0

            inline bool openmpEnabled() const
            {
                return openmpEnabled_;
            }

            inline bool openmpMoveEnabled() const
            {
                return openmpMoveEnabled_;
            }

            inline bool trackerActive() const
            {
                return trackerActive_;
            }

            inline label ompNumThreads() const
            {
                return ompNumThreads_;
            }

            inline const word& openmpCollisionSchedule() const
            {
                return openmpCollisionSchedule_;
            }

            inline label openmpCollisionChunk() const
            {
                return openmpCollisionChunk_;
            }

            bool recordMoveDispatch();
            double* moveBreakdownTotals();
            void recordMoveDeletes(label count);
            bool tryDiffuseWall(label model, dsmcParcel& parcel);
            void sampleWallInternalEnergy
            (
                dsmcParcel&, scalar temperature, dsmcWallRng&
            ) const;
            bool moveDeletionEligible(label model) const;
            void recordLockFreeDeletion(label thread);
            bool sampleMoveBoundary(label thread, label model);
            void recordMoveBoundarySample
            (
                label thread, label model, double wait, double hold
            );

            inline const word& openmpMoveSchedule() const
            {
                return openmpMoveSchedule_;
            }

            inline label openmpMoveChunk() const
            {
                return openmpMoveChunk_;
            }

            inline scalar evolveMoveWallTime() const
            {
                return profileMoveWall_;
            }

            inline scalar evolveCollisionWallTime() const
            {
                return profileCollisionWall_;
            }

            inline scalar profileMoveWallTime() const
            {
                return profileMoveWall_;
            }

            inline scalar profileCollisionWallTime() const
            {
                return profileCollisionWall_;
            }

            inline label profileSteps() const
            {
                return profileSteps_;
            }

            inline scalar profileFullEvolveWallTime() const
            {
                return profileFullEvolveWall_;
            }

            inline scalar profileMoveAndCollideWallTime() const
            {
                return profileMoveAndCollideWall_;
            }

            inline scalar profileBuildCellOccupancyWallTime() const
            {
                return profileBuildCellOccupancyWall_;
            }

            inline scalar profilePostWallTime() const
            {
                return profilePostFieldsWall_;
            }

            inline scalar profilePostReactionsWallTime() const
            {
                return profilePostReactionsWall_;
            }

            inline scalar profilePostFieldCalcWallTime() const
            {
                return profilePostFieldCalcWall_;
            }

            inline scalar profilePostFieldWriteWallTime() const
            {
                return profilePostFieldWriteWall_;
            }

            inline scalar profilePostControllersWallTime() const
            {
                return profilePostControllersWall_;
            }

            inline scalar profilePostBoundariesWallTime() const
            {
                return profilePostBoundariesWall_;
            }

            inline scalar profilePostBoundaryMeasWallTime() const
            {
                return profilePostBoundaryMeasWall_;
            }

            inline scalar profilePostCleanWallTime() const
            {
                return profilePostCleanWall_;
            }

            //- cloudarrays 3c: the legacy per-cell array (empty unless
            //  cloudOwnedCollisionArrays false)
            inline const labelList& nCandidatesPerCell() const
            {
                return nCandidatesPerCell_;
            }

            inline labelList& nCandidatesPerCell()
            {
                return nCandidatesPerCell_;
            }

            //- cloudOwnedCollisionArrays (3c master switch)
            inline bool ownedCollisionArrays() const
            {
                return ownedCollisionArrays_;
            }

            //- Candidates of the last collide(), summed over the cells
            inline label lastCandidateTotal() const
            {
                return lastCandidateTotal_;
            }

            inline void setLastCandidateTotal(const label n)
            {
                lastCandidateTotal_ = n;
            }

            inline bool hasMoveOrderedParcels() const
            {
                return moveOrderedParcelsValid_;
            }

            inline const List<dsmcParcel*>& moveOrderedParcels() const
            {
                return moveOrderedParcels_;
            }

            inline const labelList& moveOrderedThreadOffsets() const
            {
                return moveOrderedThreadOffsets_;
            }

            inline const DynamicList<dsmcParcel*>& moveAppendedParcels() const
            {
                return moveAppendedParcels_;
            }

            void storeMoveOrderedParcels
            (
                const List<dsmcParcel*>& parcels,
                const labelList& threadOffsets
            );

            void transferMoveOrderedParcels
            (
                List<dsmcParcel*>& parcels,
                const labelList& threadOffsets
            );

            void processorWriteProfile(const char* stage, label cells=-1,
                label faces=-1, label internal=-1, label points=-1) const;
            void processorPostWriteTrim() const;
            void processorReleaseMoveOrdered();

            void beginMoveAppendCapture();

            void endMoveAppendCapture();

            void recordMoveAppendedParcel(dsmcParcel* pPtr);

            void clearMoveAppendedParcels();

            void rebuildMoveOrderedParcels();

            void setMoveOrderedParcels(const DynamicList<dsmcParcel*>& parcels);

            // §36.1: zero-copy variant — steals the caller's DynamicList
            // storage (already built during the migration pass) instead of
            // copying into a fresh List.  The argument is left empty and
            // must not be reused by the caller.
            void takeMoveOrderedParcels(DynamicList<dsmcParcel*>& parcels);

            void appendBatchToMoveOrdered(const DynamicList<dsmcParcel*>& parcels);

            inline void clearMoveOrderedParcels()
            {
                moveOrderedParcels_.clear();
                moveOrderedThreadOffsets_.clear();
                moveOrderedParcelsValid_ = false;
                moveAppendedParcels_.clear();
                occupancyParcelsComplete_ = false;
                occupancyOrderedParcelsValid_ = false;
                cellOccupancyMaterialized_ = false;
            }

            //- Transfer particle to cloud and invalidate stale traversal caches
            void addParticle(dsmcParcel* pPtr);

            //- Remove particle from cloud and invalidate stale traversal caches
            void deleteParticle(dsmcParcel& p);

            void deleteParcel(dsmcParcel* p);

            //- batchcompact 27.7: compaction of the parcel arena between the
            //  rounds of the batched DLB migration (default off,
            //  dsmcParcelArenaCompactBetweenBatches).
            //  arenaBatchCompactTrigger: true when the free slots of the
            //  arena beyond remainingIncoming (the slots that the rounds
            //  still to come will fill) pass the configured thresholds;
            //  local, no communication.
            //  compactParcelArenaBatch: serial point between two rounds
            //  (all sends and receives complete, no thread inside the
            //  arena).  'spans' are the pointer arrays that are live in the
            //  migration (their union is exactly the cloud); every other
            //  holder of parcel pointers (ordered views, appended list,
            //  occupancy tables) is stale at this point by construction
            //  (deleteParticle invalidated them) and is not read before the
            //  migration tail rebuilds it.  Returns true if parcels were
            //  moved; purely local, no MPI call.
            bool arenaBatchCompactEnabled() const;
            bool arenaBatchCompactTrigger
            (
                const long long remainingIncoming
            ) const;
            bool compactParcelArenaBatch
            (
                const std::vector<dsmcParcelSpan>& spans,
                const long long remainingIncoming,
                const int round,
                const int nRounds,
                double& wall,
                long long& moved,
                long long& bytesReturned
            );

            inline bool unifyMoveOccupancyView() const
            {
                return unifyMoveOccupancyView_;
            }

            inline bool occupancyParcelsComplete() const
            {
                return occupancyParcelsComplete_;
            }

            void appendAppendedToOccupancyForMove();

            inline void noteUnifyZeroDelCopy() { ++unifyZeroDelCopies_; }
            inline void noteUnifyMoveOccInput() { ++unifyMoveOccInputs_; }
            inline void noteUnifyDlbOccInput() { ++unifyDlbOccInputs_; }

            inline bool hasOccupancyOrderedParcels() const
            {
                return occupancyOrderedParcelsValid_;
            }

            inline const List<dsmcParcel*>& occupancyOrderedParcels() const
            {
                return occupancyOrderedParcels_;
            }

            inline const labelList& occupancyCellOffsets() const
            {
                return occupancyCellOffsets_;
            }

            inline const labelList& occupancyActiveCells() const
            {
                return occupancyActiveCells_;
            }

            inline const labelList& occupancyCollisionCells() const
            {
                return occupancyCollisionCells_;
            }

            inline const labelList& occupancyOwnedCollisionCells() const
            {
                return occupancyOwnedCollisionCells_;
            }

            inline label occupancyStart(const label celli) const
            {
                return occupancyCellOffsets_[celli];
            }

            inline label occupancyEnd(const label celli) const
            {
                return occupancyCellOffsets_[celli + 1];
            }

            inline label occupancyCount(const label celli) const
            {
                return occupancyCellOffsets_[celli + 1] - occupancyCellOffsets_[celli];
            }

            inline dsmcParcel* occupancyParcel(const label index) const
            {
                return occupancyOrderedParcels_[index];
            }

            inline bool emitStepDiagnostics() const
            {
                return profileDetail_;
            }

            inline bool profileSummaryEnabled() const
            {
                return profileSummary_;
            }

            // Return how often to write to terminal
            // (used for the solver to access this)
            label nTerminalOutputs();

            // NEW DANIEL
            /*void resetHybrid
            (
                volScalarField& TtrInitial,
                volVectorField& UInitial,
                PtrList<volScalarField>& TvInitial,
                PtrList<volScalarField>& numberDensitiesField,
                PtrList<volVectorField>& qInitial,
                PtrList<volTensorField>& tauInitial,
                dimensionedScalar& B,
                word& typeOfReset,
                wordList& zonesToReset
            );

            void resetHybrid2
            (
                volScalarField& TtrInitial,
                volVectorField& UInitial,
                PtrList<volScalarField>& TvInitial,
                PtrList<volScalarField>& numberDensitiesField,
                PtrList<volVectorField>& qInitial,
                PtrList<volTensorField>& tauInitial,
                dimensionedScalar& B,
                word& typeOfReset,
                wordList& zonesToReset
            );

            void resetHybridMax
            (
                volVectorField& UInitial,
                PtrList<volScalarField>& TtInitial,
                PtrList<volScalarField>& numberDensitiesField,
                word& typeOfReset,
                wordList& zonesToReset
            );

            void resetHybridTra
            (
                volVectorField& UInitial,
                PtrList<volScalarField>& TtInitial,
                PtrList<volScalarField>& numberDensitiesField,
                PtrList<volVectorField>& qtInitial,
                PtrList<volTensorField>& tauInitial,
                word& typeOfReset,
                wordList& zonesToReset
            );*/

            void resetHybridTraRotVib
            (
                volVectorField& UInitial,
                PtrList<volScalarField>& TtInitial,
                PtrList<volScalarField>& TrInitial,
                PtrList<volScalarField>& TvInitial,
                PtrList<volScalarField>& numberDensitiesField,
                PtrList<volVectorField>& DInitial,
                PtrList<volVectorField>& qtInitial,
                PtrList<volVectorField>& qrInitial,
                PtrList<volVectorField>& qvInitial,
                PtrList<volTensorField>& tauInitial,
                word& typeOfReset,
                wordList& zonesToReset
            );

            /*void resetHybridTraRotVib2
            (
                volVectorField& UInitial,
                PtrList<volScalarField>& TtInitial,
                PtrList<volScalarField>& TrInitial,
                PtrList<volScalarField>& TvInitial,
                PtrList<volScalarField>& numberDensitiesField,
                PtrList<volVectorField>& DInitial,
                PtrList<volVectorField>& qtInitial,
                PtrList<volVectorField>& qrInitial,
                PtrList<volVectorField>& qvInitial,
                PtrList<volTensorField>& tauInitial,
                word& typeOfReset,
                wordList& zonesToReset
            );*/

            void resetHybridWhenUpdated
            (
                volVectorField& UInitial,
                PtrList<volScalarField>& TtInitial,
                PtrList<volScalarField>& TrInitial,
                PtrList<volScalarField>& TvInitial,
                PtrList<volScalarField>& numberDensitiesField,
                PtrList<volVectorField>& DInitial,
                PtrList<volVectorField>& qtInitial,
                PtrList<volVectorField>& qrInitial,
                PtrList<volVectorField>& qvInitial,
                PtrList<volTensorField>& tauInitial,
                word& typeOfReset,
                word& zoneToReset
            );

            //- Function to help with steady normal shock wave simulation
            void shockReset();
            // END NEW DANIEL

            //- Clear the Cloud
            void clear();


          // I-O

            //- Update properties from given dictionary
            bool read();
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include "dsmcCloudI.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// #ifdef NoRepository
// #   include "dsmcCloud.C"
// #endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
