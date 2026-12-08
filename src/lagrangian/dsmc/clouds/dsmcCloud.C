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

\*---------------------------------------------------------------------------*/

#include "cloudCellFaces.H"
#include "dsmcMeshPageShare.H"
#include "dsmcCloud.H"
#include "constants.H"
#include "zeroGradientFvPatchFields.H"
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <new>
#include <chrono>
#include <cstdio>
#include <fstream>
#include <functional>
#include <queue>
#include <vector>
#include <mpi.h>
#include <malloc.h>

using namespace Foam::constant;

namespace Foam
{
    defineTemplateTypeNameAndDebug(Cloud<dsmcParcel>, 0);
};


namespace
{
    typedef std::chrono::steady_clock steadyWallClock;

    // memory_opt.md section 19: OpenFOAM v1706 Ostream::operator<<(int64_t)
    // truncates to the 32-bit label (int64IO.C: os.write(label(i))); print
    // 64-bit counts through a word instead.
    inline Foam::word int64Word(const int64_t v)
    {
        return Foam::word(std::to_string(v), false);
    }

    thread_local Foam::dsmcFastRng* collisionRngContext = nullptr;

    // buildCellOccupancy subphase wall accumulators (§6.4 diagnostics,
    // worklog dlb_further_opt.md).  OMP path only; serial fallback leaves
    // these unchanged.  Reported (max over ranks) by printProfileSummary.
    Foam::scalar buildOccResetWall = 0.0;
    Foam::scalar buildOccCountWall = 0.0;
    Foam::scalar buildOccReduceWall = 0.0;
    Foam::scalar buildOccFillWall = 0.0;
    Foam::label buildOccOrderedHits = 0;
    Foam::label buildOccFallbacks = 0;

    // memory_opt.md 22.2 diagnostics (per rank, reduced in the profile
    // summary): per-thread count arrays dropped wholesale (madvise) in
    // fallback builds / after an owner change, builds that saw an owner
    // change, and the occupancyThreadCountsValidate check statistics.
    long long buildOccFullZeroCalls = 0;
    long long buildOccOwnerResets = 0;
    long long buildOccValidateBuilds = 0;
    long long buildOccValidateViolations = 0;
    // cloudarrays 3d: threaded builds in owned-indexed mode, and the parcels
    // that were found in a cell this rank does not own (expected: none)
    long long buildOccOwnedBuilds = 0;
    long long buildOccForeignParcels = 0;

    // memory_opt.md 22b.C: dsmcParcel arena statistics / trim after a DLB
    // repartition (switches dsmcParcelArenaStats, dsmcParcelArenaTrimAfterRebalance,
    // dsmcParcelArenaTrimRetainFraction; all default off/0.05).
    bool arenaStatsOn = false;
    bool arenaTrimEnabled = false;
    double arenaTrimRetain = 0.05;
    long long arenaTrimCalls = 0;
    long long arenaTrimmedBlocksTotal = 0;
    double arenaTrimWallTotal = 0.0;
    Foam::label arenaEventStep = -1;       // time index of the last executed DLB
    long long arenaEventBase = 0;          // arena block count at that point
    long long arenaPostEvent[22];          // block allocations since the event, per step
    int arenaPostEventN = 0;
    long long arenaLastStats[8] = {0,0,0,0,0,0,0,0}; // blocks, fullyFree, freeBefore, freeAfter, trimmed, mmapBlocks, inUse, (unused)
    double arenaLastWall = 0.0;

    // memory_opt.md 22.3 F: compaction of the arena after a DLB
    // (dsmcParcelArenaCompactAfterRebalance, dsmcParcelArenaCompactVerify;
    // default off).  One record per executed compaction, filled by
    // compactParcelArena and completed/printed by the DLB hook.
    bool arenaCompactEnabled = false;
    bool arenaCompactVerify = false;
    struct dsmcCompactRep
    {
        bool ran = false;
        const char* skip = "";
        long long blocksBefore = 0, mmapBlocks = 0, freeBefore = 0, inUse = 0;
        long long retain = 0, canRemove = 0, evacBlocks = 0, evacFullyFree = 0;
        long long expected = 0, found = 0, moved = 0, holdersRemapped = 0;
        long long vmaBefore = 0;
        long long rssBeforeKiB = 0, rssAfterCompactKiB = 0, hwmKiB = 0;
        double tPlan = 0, tCollect = 0, tCommit = 0, tCopy = 0, tReplace = 0;
        double tRemap = 0, tRelease = 0, tVerify = 0, tTotal = 0;
        int verifyDone = 0, verifyListOk = 1, verifyHoldersOk = 1;
        // mem22v: coverage of the stuck_ / materialised-cellOccupancy_ /
        // async-pending branches
        long long movedStuck = 0;            // moved parcels that carry stuck_
        long long stuckInCloud0 = -1, stuckInCloud1 = -1;   // verify only
        long long stuckArenaBefore = -1, stuckArenaAfter = -1;
        int cellMat = 0;                     // cellOccupancy_ was materialised
        long long cellChecked = 0, cellBad = 0;   // verify only
        int testForced = 0;                  // skip forced by the test switch
        // mem22o
        double tFinish = 0;                  // free-list rebuild + unmap
        int fastPath = 0;                    // plan from the parcel pointers
        long long vmaLimit = 0, vmaEst = 0, vmaDropped = 0, vmaDroppedSeg = 0;
        long long freeAfter = 0;
    };
    // statistics of the in-place return done by arenaCompactFinish (the
    // ordinary arenaTrim is then not called)
    Foam::dsmcArenaStats arenaCompactFinishStats;
    bool arenaCompactFinishValid = false;
    long long procMaxMapCount()
    {
        long long v = 65530;
        if (std::FILE* f = std::fopen("/proc/sys/vm/max_map_count", "r"))
        {
            long long x = 0;
            if (std::fscanf(f, "%lld", &x) == 1 && x > 0)
            {
                v = x;
            }
            std::fclose(f);
        }
        return v;
    }
    // dsmcParcelArenaCompactTestAsyncPending: number of initial compaction
    // calls that behave as if an async migration were pending (test only)
    int arenaCompactTestAsyncRemaining = 0;
    dsmcCompactRep arenaCompactRep;
    long long arenaCompactCalls = 0;
    long long arenaCompactMovedTotal = 0;
    long long arenaCompactVerifyFails = 0;
    double arenaCompactWallTotal = 0.0;

    // batchcompact 27.7: compaction between the rounds of the batched DLB
    // migration (dsmcParcelArenaCompactBetweenBatches; default off)
    bool arenaBatchOn = false;
    double arenaBatchMinFreeFraction = 0.125;   // free slots / arena slots
    long long arenaBatchMinFreeSlots = 0;       // absolute floor (MiB -> slots)
    long long arenaBatchMaxMoveParcels = 0;     // parcels held by the blocks emptied by one event

    // /proc readers for the compaction record (serial point, rare)
    long long procRssKiB()
    {
        long long rssPages = 0;
        if (std::FILE* f = std::fopen("/proc/self/statm", "r"))
        {
            long long a = 0, b = 0;
            if (std::fscanf(f, "%lld %lld", &a, &b) == 2)
            {
                rssPages = b;
            }
            std::fclose(f);
        }
        return rssPages*4;
    }

    long long procHwmKiB()
    {
        long long v = 0;
        if (std::FILE* f = std::fopen("/proc/self/status", "r"))
        {
            char line[256];
            while (std::fgets(line, sizeof(line), f))
            {
                if (std::strncmp(line, "VmHWM:", 6) == 0)
                {
                    v = std::atoll(line + 6);
                    break;
                }
            }
            std::fclose(f);
        }
        return v;
    }

    long long procVmaCount()
    {
        long long n = 0;
        if (std::FILE* f = std::fopen("/proc/self/maps", "r"))
        {
            char line[1024];
            while (std::fgets(line, sizeof(line), f))
            {
                ++n;
            }
            std::fclose(f);
        }
        return n;
    }

    // One line per rank and executed compaction on stderr (per-rank Info
    // does not reach the job stdout in replicated-mesh mode).  Called from
    // the DLB hook after the ordinary trim ran.
    void arenaCompactReportEvent
    (
        const Foam::dsmcArenaStats& trim,
        const int step,
        const int rank,
        const dsmcCompactRep& r,
        const long long rssAfterTrimKiB,
        const long long vmaAfter
    )
    {
        std::fprintf
        (
            stderr,
            "ARENA-COMPACT rank=%d step=%d ran=%d skip=%s"
            " blocksBefore=%lld mmapBlocks=%lld freeBefore=%lld inUse=%lld"
            " retain=%lld canRemove=%lld evacBlocks=%lld evacFullyFree=%lld"
            " expectedParcels=%lld foundParcels=%lld moved=%lld"
            " blocksAfter=%lld freeAfter=%lld trimmedBlocks=%lld"
            " bytesReturned=%lld vmaBefore=%lld vmaAfter=%lld"
            " tPlan=%.4f tCollect=%.4f tCommit=%.4f tCopy=%.4f tReplace=%.4f"
            " tRemap=%.4f tRelease=%.4f tVerify=%.4f tCompact=%.4f tTrim=%.4f"
            " rssBeforeKiB=%lld rssAfterCompactKiB=%lld rssAfterTrimKiB=%lld"
            " vmHwmKiB=%lld holdersRemapped=%lld"
            " verify=%d listOk=%d holdersOk=%d"
            " movedStuck=%lld stuckInCloud0=%lld stuckInCloud1=%lld"
            " stuckArenaBefore=%lld stuckArenaAfter=%lld"
            " cellMat=%d cellChecked=%lld cellBad=%lld testForced=%d"
            " tFinish=%.4f fastPath=%d vmaLimit=%lld vmaEst=%lld"
            " vmaDropped=%lld vmaDroppedSeg=%lld freeAfterFinish=%lld\n",
            rank, step, r.ran ? 1 : 0, r.skip,
            r.blocksBefore, r.mmapBlocks, r.freeBefore, r.inUse,
            r.retain, r.canRemove, r.evacBlocks, r.evacFullyFree,
            r.expected, r.found, r.moved,
            trim.blocks - trim.trimmedBlocks, trim.freeSlotsAfter,
            trim.trimmedBlocks,
            trim.trimmedBlocks*Foam::dsmcParcel::arenaBlockBytes(),
            r.vmaBefore, vmaAfter,
            r.tPlan, r.tCollect, r.tCommit, r.tCopy, r.tReplace,
            r.tRemap, r.tRelease, r.tVerify, r.tTotal, trim.wall,
            r.rssBeforeKiB, r.rssAfterCompactKiB, rssAfterTrimKiB,
            r.hwmKiB, r.holdersRemapped,
            r.verifyDone, r.verifyListOk, r.verifyHoldersOk,
            r.movedStuck, r.stuckInCloud0, r.stuckInCloud1,
            r.stuckArenaBefore, r.stuckArenaAfter,
            r.cellMat, r.cellChecked, r.cellBad, r.testForced,
            r.tFinish, r.fastPath, r.vmaLimit, r.vmaEst, r.vmaDropped,
            r.vmaDroppedSeg, r.freeAfter
        );
        std::fflush(stderr);
    }

    // FNV-1a over the bytes of a value
    inline std::uint64_t fnvMix(std::uint64_t h, const void* d, std::size_t n)
    {
        const unsigned char* c = static_cast<const unsigned char*>(d);
        for (std::size_t i = 0; i < n; ++i)
        {
            h ^= c[i];
            h *= 1099511628211ULL;
        }
        return h;
    }

    // Hash of every field the compaction has to preserve
    std::uint64_t parcelHash(const Foam::dsmcParcel& p)
    {
        std::uint64_t h = 1469598103934665603ULL;
        const Foam::label ti = p.typeId();
        const Foam::vector U = p.U();
        const Foam::vector pos = p.position();
        const Foam::scalar rwf = p.RWF();
        const Foam::scalar er = p.ERot();
        const Foam::label el = p.ELevel();
        const Foam::label np = p.newParcel();
        const Foam::label cl = p.classification();
        const Foam::label cell = p.cell();
        const Foam::label face = p.face();
        const Foam::label tf = p.tetFace();
        const Foam::label tp = p.tetPt();
        const Foam::scalar sf = p.stepFraction();
        const Foam::label op = p.origProc();
        const Foam::label oi = p.origId();
        h = fnvMix(h, &ti, sizeof(ti));
        h = fnvMix(h, &U, sizeof(U));
        h = fnvMix(h, &pos, sizeof(pos));
        h = fnvMix(h, &rwf, sizeof(rwf));
        h = fnvMix(h, &er, sizeof(er));
        h = fnvMix(h, &el, sizeof(el));
        h = fnvMix(h, &np, sizeof(np));
        h = fnvMix(h, &cl, sizeof(cl));
        h = fnvMix(h, &cell, sizeof(cell));
        h = fnvMix(h, &face, sizeof(face));
        h = fnvMix(h, &tf, sizeof(tf));
        h = fnvMix(h, &tp, sizeof(tp));
        h = fnvMix(h, &sf, sizeof(sf));
        h = fnvMix(h, &op, sizeof(op));
        h = fnvMix(h, &oi, sizeof(oi));
        const auto vl = p.vibLevel();
        const Foam::label nvl = vl.size();
        h = fnvMix(h, &nvl, sizeof(nvl));
        if (nvl)
        {
            forAll(vl, i)
            {
                const Foam::label level = vl[i];
                h = fnvMix(h, &level, sizeof(level));
            }
        }
        const bool stuck = p.isStuck();
        h = fnvMix(h, &stuck, sizeof(stuck));
        if (stuck)
        {
            const Foam::scalarField& wt = p.stuck().wallTemperature();
            const Foam::vectorField& wv = p.stuck().wallVectors();
            const Foam::label nwt = wt.size();
            const Foam::label nwv = wv.size();
            h = fnvMix(h, &nwt, sizeof(nwt));
            h = fnvMix(h, &nwv, sizeof(nwv));
            if (nwt) h = fnvMix(h, wt.cdata(), sizeof(Foam::scalar)*std::size_t(nwt));
            if (nwv) h = fnvMix(h, wv.cdata(), sizeof(Foam::vector)*std::size_t(nwv));
        }
        const bool tr = p.isTracked();
        h = fnvMix(h, &tr, sizeof(tr));
        // A1: tracked_ is a pointer that the compaction deep-copies; hash
        // the tracer state itself as well (a tracked parcel only), so a
        // shallow or lost copy cannot pass the verification
        const bool hasTracer = p.hasTracked();
        h = fnvMix(h, &hasTracer, sizeof(hasTracer));
        if (hasTracer)
        {
            const Foam::dsmcParcel::TrackedParcel& tp = p.tracked();
            const Foam::label tpi = tp.inPatchId();
            const bool tsp = tp.storePositions();
            const Foam::scalar tt0 = tp.initialTime();
            const Foam::vector tip = tp.initialPosition();
            const Foam::vector tcp = tp.currentPosition();
            const Foam::vector tdt = tp.distanceTravelledVector();
            const Foam::vector tmsd = tp.meanSquaredDisplacementVector();
            h = fnvMix(h, &tpi, sizeof(tpi));
            h = fnvMix(h, &tsp, sizeof(tsp));
            h = fnvMix(h, &tt0, sizeof(tt0));
            h = fnvMix(h, &tip, sizeof(tip));
            h = fnvMix(h, &tcp, sizeof(tcp));
            h = fnvMix(h, &tdt, sizeof(tdt));
            h = fnvMix(h, &tmsd, sizeof(tmsd));
        }
        return h;
    }

    // Order-sensitive hash of the parcels addressed by an array of pointers
    std::uint64_t pointerSeqHash(Foam::dsmcParcel* const* data, const Foam::label n)
    {
        std::vector<std::uint64_t> eh(std::size_t(n > 0 ? n : 0));
        #pragma omp parallel for schedule(static)
        for (Foam::label i = 0; i < n; ++i)
        {
            eh[std::size_t(i)] = data[i] ? parcelHash(*data[i]) : 0ULL;
        }
        std::uint64_t h = 1469598103934665603ULL;
        for (std::size_t i = 0; i < eh.size(); ++i)
        {
            h = fnvMix(h, &eh[i], sizeof(std::uint64_t));
        }
        return h;
    }

    // Overflow-safe cumulative move-detail counters (worklog §11).  The
    // per-step trackingData label counters cannot overflow within one step,
    // but run-long label accumulators wrap at 13M-cell scale (200 steps x
    // 1.5e8 parcels), so the by-rank table reads these double accumulators
    // instead (exact to 2^53).  Zero header change (file-static pattern).
    // Index order: parcels, trackCalls, sameTet, internalTet, faceHits,
    // procHits, cyclicHits, patchHits, stuckHits, trackWall, trackerWall,
    // boundaryWall.
    double dsmcMoveDetailCum[12] = {0};

    // §15.4: cumulative collision/candidate counters (hooked from the
    // collision partner selection once per collide call; read by the
    // per-rank load tables at nTerminalOutputs and post-DLB cadences)
    double dsmcCumCollisions_ = 0;
    double dsmcCumCollisionCandidates_ = 0;

    // §28: evolve-residual attribution (per-step model info updates).
    double dsmcEvolveUpdateInfoWall_ = 0.0;
    double dsmcEvolveCoordWall_ = 0.0;
    double dsmcEvolveCtrlWall_ = 0.0;

    // §11.6 nearWall/interior track accounting.  Cumulative doubles
    // (wall-cell track calls, wall-cell track wall, interior track calls,
    // interior track wall) plus the lazily built nearWall flag table.
    double dsmcMoveDetailSplitCum[4] = {0};
    bool dsmcNearWallBuilt = false;
    const Foam::fvMesh* dsmcNearWallMeshPtr = nullptr;
    Foam::boolList dsmcNearWallCells;

    void buildNearWallCells(const Foam::fvMesh& mesh)
    {
        if (dsmcNearWallBuilt && dsmcNearWallMeshPtr == &mesh)
        {
            return;
        }

        Foam::boolList& flags = dsmcNearWallCells;
        flags.setSize(mesh.nCells());
        flags = false;

        const Foam::labelList& owner = mesh.faceOwner();
        const Foam::polyBoundaryMesh& pbMesh = mesh.boundaryMesh();
        forAll(pbMesh, patchi)
        {
            const Foam::polyPatch& pp = pbMesh[patchi];
            for (Foam::label fi = pp.start(); fi < pp.start() + pp.size(); ++fi)
            {
                flags[owner[fi]] = true;
            }
        }

        dsmcNearWallMeshPtr = &mesh;
        dsmcNearWallBuilt = true;
    }


    Foam::scalar elapsedWallSeconds
    (
        const steadyWallClock::time_point& start
    )
    {
        return std::chrono::duration_cast
        <
            std::chrono::duration<Foam::scalar>
        >(steadyWallClock::now() - start).count();
    }

    Foam::IOobject::readOption dsmcSigmaReadOption
    (
        const Foam::fvMesh& mesh
    )
    {
        const Foam::dictionary& controlDict = mesh.time().controlDict();
        const bool processorRestart =
            controlDict.lookupOrDefault<bool>("replicatedMesh", false)
         && controlDict.lookupOrDefault<Foam::word>
            ("replicatedMeshWriteMode", "gathered") == "processor"
         && controlDict.lookupOrDefault<Foam::word>
            ("startFrom", "latestTime") == "latestTime";

        if (processorRestart)
        {
            const Foam::fileName checkpoint =
                mesh.time().path()
               /"processor0"
               /mesh.time().timeName()
               /"dsmcSigmaTcRMax";

        if (Foam::isFile(checkpoint))
        {
            // Checkpoint restart: value constructor starts from zero and
            // restoreProcessorCheckpoint() fills it in explicitly.
            return Foam::IOobject::READ_IF_PRESENT;
        }
    }

    // Fresh start: the value constructor calls readIfPresent() internally,
    // which only performs a real read for READ_IF_PRESENT (MUST_READ would
    // just emit a warning and leave the field zeroed).
    return Foam::IOobject::READ_IF_PRESENT;
}


// Tier-2 initial-read filtering (see doc/worklog/v2506/dsmcFoam_todolist.md):
// for replicated-mesh fresh starts (startTime branch, positions file
// present) read only the parcels owned by this rank; the checkpoint
// restart path, single-rank runs and non-replicated runs are excluded.
// Controlled by replicatedMeshFilterInitialRead (default off).
static bool dsmcFilteredInitialRead
(
    const Foam::fvMesh& mesh,
    const Foam::word& cloudName
)
{
    const Foam::dictionary& controlDict = mesh.time().controlDict();

    if (!controlDict.lookupOrDefault<bool>("replicatedMesh", false))
    {
        return false;
    }

    if
    (
        !controlDict.lookupOrDefault<bool>
        (
            "replicatedMeshFilterInitialRead",
            false
        )
    )
    {
        return false;
    }

    const Foam::word startFrom = controlDict.lookupOrDefault<Foam::word>
    (
        "startFrom",
        "startTime"
    );

    if (startFrom == "latestTime")
    {
        // Checkpoint restart reads through restoreProcessorCheckpoint()
        return false;
    }

    // NB: no Pstream::nProcs() check here - without the -parallel flag
    // Pstream still reports 1 at this point (MPI is initialised later in
    // dsmcReplicatedMesh::initialize()).  For a genuine single-rank run
    // the filter keeps everything (cellOwner all zero == myRank), which
    // is harmless.

    // Same path resolution as IOPosition::headerOk (top-level positions
    // file only)
    const Foam::fileName posFile
    (
        mesh.time().path()
       /mesh.time().timeName()
       /"lagrangian"
       /cloudName
       /"positions"
    );

    return Foam::isFile(posFile);
}
}


// In-solver parallel fill (optimisation 3b): for replicated-mesh fresh
// starts without an initial cloud file, fill owned cells directly from
// dsmcInitialiseDict (zero file round-trip).  Off by default.
static bool dsmcInSolverFill
(
    const Foam::fvMesh& mesh,
    const Foam::word& cloudName
)
{
    const Foam::dictionary& controlDict = mesh.time().controlDict();

    if (!controlDict.lookupOrDefault<bool>("replicatedMesh", false))
    {
        return false;
    }

    if (!controlDict.lookupOrDefault<bool>("dsmcInSolverFill", false))
    {
        return false;
    }

    const Foam::word startFrom = controlDict.lookupOrDefault<Foam::word>
    (
        "startFrom",
        "startTime"
    );

    if (startFrom == "latestTime")
    {
        // Checkpoint restart reads through restoreProcessorCheckpoint()
        return false;
    }

    // Only when there is no initial cloud file to read
    const Foam::fileName posFile
    (
        mesh.time().path()
       /mesh.time().timeName()
       /"lagrangian"
       /cloudName
       /"positions"
    );

    return !Foam::isFile(posFile);
}


void Foam::dsmcCloud::initialFillFromDict(const IOdictionary& dsmcInitialiseDict)
{
    dsmcAllConfigurations conf(dsmcInitialiseDict, *this);
    conf.setInitialConfigParallel
    (
        replicatedMesh().cellOwner(),
        replicatedMesh().myRank()
    );
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::dsmcCloud::buildConstProps()
{
    Info<< nl << "Constructing constant properties for" << endl;
    constProps_.setSize(typeIdList_.size());

    dictionary moleculeProperties
    (
        particleProperties_.subDict("moleculeProperties")
    );

    forAll(typeIdList_, i)
    {
        const word& id(typeIdList_[i]);

        Info<< tab << id << endl;

        const dictionary& molDict(moleculeProperties.subDict(id));

        constProps_[i] = dsmcParcel::constantProperties(molDict);
    }
}


void Foam::dsmcCloud::printInitialiseTimeStepCalculation
(
    Time& runTime,
    const IOdictionary& dsmcInitialiseDict
) const
{
    if (!dsmcInitialiseDict.found("configurations"))
    {
        WarningIn("Foam::dsmcCloud::printInitialiseTimeStepCalculation")
            << "No configurations entry found in dsmcInitialiseDict. "
            << "Time step calculation skipped." << endl;
        return;
    }

    const PtrList<entry> configurations
    (
        dsmcInitialiseDict.lookup("configurations")
    );

    if (configurations.size() == 0)
    {
        WarningIn("Foam::dsmcCloud::printInitialiseTimeStepCalculation")
            << "No configurations found in dsmcInitialiseDict. "
            << "Time step calculation skipped." << endl;
        return;
    }

    const dictionary& configurationDict = configurations[0].dict();

    if
    (
       !configurationDict.found("translationalTemperature")
     || !configurationDict.found("velocity")
     || !configurationDict.found("numberDensities")
    )
    {
        WarningIn("Foam::dsmcCloud::printInitialiseTimeStepCalculation")
            << "The first dsmcInitialiseDict configuration must contain "
            << "translationalTemperature, velocity and numberDensities. "
            << "Time step calculation skipped." << endl;
        return;
    }

    const scalar temperature =
        readScalar(configurationDict.lookup("translationalTemperature"));
    const vector flowVelocity(configurationDict.lookup("velocity"));
    const scalar flowSpeed = mag(flowVelocity);
    const dictionary& numberDensitiesDict =
        configurationDict.subDict("numberDensities");
    const dictionary& moleculePropertiesDict =
        particleProperties_.subDict("moleculeProperties");

    scalar totalNumberDensity = 0.0;
    scalar totalMassDensity = 0.0;

    forAllConstIter(dictionary, numberDensitiesDict, iter)
    {
        const word& speciesName = iter().keyword();
        const scalar numberDensity =
            readScalar(numberDensitiesDict.lookup(speciesName));

        totalNumberDensity += numberDensity;

        if (moleculePropertiesDict.found(speciesName))
        {
            const dictionary& speciesDict =
                moleculePropertiesDict.subDict(speciesName);
            const scalar molecularMass =
                readScalar(speciesDict.lookup("mass"));

            totalMassDensity += numberDensity*molecularMass;

            if (Pstream::master())
            {
                Info<< "  Species " << speciesName
                    << ": mass = " << molecularMass
                    << " kg, numberDensity = " << numberDensity
                    << " m^-3" << endl;
            }
        }
        else if (Pstream::master())
        {
            WarningIn("Foam::dsmcCloud::printInitialiseTimeStepCalculation")
                << "Species '" << speciesName
                << "' not found in moleculeProperties. "
                << "Skipping this species in time step calculation." << endl;
        }
    }

    if (totalNumberDensity <= VSMALL || totalMassDensity <= VSMALL)
    {
        WarningIn("Foam::dsmcCloud::printInitialiseTimeStepCalculation")
            << "Invalid mixture density for time-step calculation. "
            << "totalNumberDensity = " << totalNumberDensity
            << ", totalMassDensity = " << totalMassDensity
            << ". Time step calculation skipped." << endl;
        return;
    }

    const scalar averageMolecularMass =
        totalMassDensity/totalNumberDensity;
    const scalar vThermal =
        maxwellianMostProbableSpeed(temperature, averageMolecularMass);
    const scalar characteristicSpeed = flowSpeed + vThermal;

    if (vThermal <= VSMALL || characteristicSpeed <= VSMALL)
    {
        WarningIn("Foam::dsmcCloud::printInitialiseTimeStepCalculation")
            << "Invalid molecular speed for time-step calculation. "
            << "vThermal = " << vThermal
            << ", characteristicSpeed = " << characteristicSpeed
            << ". Time step calculation skipped." << endl;
        return;
    }

    const boundBox localBounds(mesh_.bounds());
    scalar minX = localBounds.min().x();
    scalar minY = localBounds.min().y();
    scalar minZ = localBounds.min().z();
    scalar maxX = localBounds.max().x();
    scalar maxY = localBounds.max().y();
    scalar maxZ = localBounds.max().z();

    const scalarField& cellVolumes = mesh_.cellVolumes();
    scalar totalVolume = 0.0;
    scalar minVolume = GREAT;
    scalar maxVolume = -GREAT;

    forAll(cellVolumes, cellI)
    {
        const scalar volume = cellVolumes[cellI];
        totalVolume += volume;
        minVolume = min(minVolume, volume);
        maxVolume = max(maxVolume, volume);
    }

    label totalCells = mesh_.nCells();

    if (Pstream::parRun())
    {
        reduce(minX, minOp<scalar>());
        reduce(minY, minOp<scalar>());
        reduce(minZ, minOp<scalar>());
        reduce(maxX, maxOp<scalar>());
        reduce(maxY, maxOp<scalar>());
        reduce(maxZ, maxOp<scalar>());
        reduce(totalVolume, sumOp<scalar>());
        reduce(minVolume, minOp<scalar>());
        reduce(maxVolume, maxOp<scalar>());
        reduce(totalCells, sumOp<label>());
    }

    if (totalCells <= 0 || minVolume <= VSMALL || maxVolume <= VSMALL)
    {
        WarningIn("Foam::dsmcCloud::printInitialiseTimeStepCalculation")
            << "Invalid mesh statistics for time-step calculation. "
            << "totalCells = " << totalCells
            << ", minVolume = " << minVolume
            << ", maxVolume = " << maxVolume
            << ". Time step calculation skipped." << endl;
        return;
    }

    const scalar xLen = maxX - minX;
    const scalar yLen = maxY - minY;
    const scalar zLen = maxZ - minZ;
    const scalar maxDomainLength = max(xLen, max(yLen, zLen));
    const scalar meanCellVolume = totalVolume/scalar(totalCells);
    const scalar characteristicLength = pow(meanCellVolume, 1.0/3.0);

    const scalar CAC =
        controlDict_.lookupOrDefault<scalar>("CAC", 1.0);
    const scalar CTC =
        controlDict_.lookupOrDefault<scalar>("CTC", 1.0);
    const label sampleSteps =
        controlDict_.lookupOrDefault<label>("sampleSteps", 500);

    if (CTC <= VSMALL)
    {
        WarningIn("Foam::dsmcCloud::printInitialiseTimeStepCalculation")
            << "Invalid CTC = " << CTC
            << ". Time step calculation skipped." << endl;
        return;
    }

    const scalar preCtcDeltaT = characteristicLength/characteristicSpeed;
    const scalar newDeltaT = preCtcDeltaT*CTC;

    if (newDeltaT <= VSMALL)
    {
        WarningIn("Foam::dsmcCloud::printInitialiseTimeStepCalculation")
            << "Calculated invalid time step: " << newDeltaT
            << ". Time step calculation skipped." << endl;
        return;
    }

    const label naver =
        label(CAC*maxDomainLength/vThermal/newDeltaT + 1.0);
    const scalar steadyStateTime = naver*newDeltaT;
    const scalar totalTime = steadyStateTime + sampleSteps*newDeltaT;

    if (Pstream::master())
    {
        Info<< nl << "========== DSMC Time Step Calculation =========="
            << endl;
        Info<< "Input parameters:" << endl;
        Info<< "  Translational temperature: " << temperature << " K"
            << endl;
        Info<< "  Flow velocity: " << flowSpeed << " m/s" << endl;
        Info<< "  Total number density: " << totalNumberDensity
            << " m^-3" << endl;
        Info<< "Domain dimensions:" << endl;
        Info<< "  x-length: " << xLen << " m" << endl;
        Info<< "  y-length: " << yLen << " m" << endl;
        Info<< "  z-length: " << zLen << " m" << endl;
        Info<< "  Max domain length: " << maxDomainLength << " m"
            << endl;
        Info<< "  Total number of cells: " << totalCells << endl;
        Info<< "Calculated values:" << endl;
        Info<< "  Average molecular mass: " << averageMolecularMass
            << " kg" << endl;
        Info<< "  Thermal velocity: " << vThermal << " m/s" << endl;
        Info<< "  Characteristic speed: " << characteristicSpeed
            << " m/s" << endl;
        Info<< "  Mean cell volume: " << meanCellVolume << " m^3"
            << endl;
        Info<< "  Max cell volume: " << maxVolume << " m^3" << endl;
        Info<< "  Min cell volume: " << minVolume << " m^3" << endl;
        Info<< "  Max/Min: " << maxVolume/minVolume << endl;
        Info<< "  Characteristic length: " << characteristicLength
            << " m" << endl;
        Info<< "Time step adjustment:" << endl;
        Info<< "  Original time step: " << runTime.deltaTValue()
            << " s" << endl;
        Info<< "  New time step: " << newDeltaT
            << " s before CTC-" << CTC
            << " modification is " << preCtcDeltaT << endl;
        Info<< "  Steady state steps (naver): " << naver << endl;
        Info<< "  Sample steps: " << sampleSteps << endl;
        Info<< "  Total steps: " << naver + sampleSteps << endl;
        Info<< "------------------------------------------------" << endl;
        Info<< "For control file parameter replace:" << endl;
        Info<< "  deltaT             " << newDeltaT << endl;
        Info<< "  steadyStateTime    " << steadyStateTime << endl;
        Info<< "  totalTime          " << totalTime << endl;
        Info<< "================================================"
            << nl << endl;
    }
}


void Foam::dsmcCloud::appendAppendedToOccupancyForMove()
{
    occupancyOrderedParcels_.append(moveAppendedParcels_);
    moveAppendedParcels_.clear();
    occupancyOrderedParcelsValid_ = false;
}


void Foam::dsmcCloud::releaseMoveOrderedParcelsKeepOccupancy()
{
    moveOrderedParcels_.clear();
    moveOrderedThreadOffsets_.clear();
    moveAppendedParcels_.clear();
    moveOrderedParcelsValid_ = false;
}


void Foam::dsmcCloud::buildCellOccupancy()
{
    const steadyWallClock::time_point wallStart = steadyWallClock::now();
    const scalar cpu0 = profileSummary_ ? mesh_.time().elapsedCpuTime() : 0.0;
    const label nCells = mesh_.nCells();

    // mem24 S2b: the legacy per-cell table cellOccupancy_ is sized only on
    // the serial path below (and by materializeCellOccupancy()); the flat
    // OpenMP path returns before it and never touches the table.

    const bool reuseOccupancy =
        unifyMoveOccupancyView_ && !moveOrderedParcelsValid_
     && occupancyParcelsComplete_
     && occupancyOrderedParcels_.size() + moveAppendedParcels_.size() == this->size();
    occupancyParcelsComplete_ = false;
    occupancyOrderedParcelsValid_ = false;
    cellOccupancyMaterialized_ = false;

    const bool moveOrderedReady =
        openmpEnabled_
     && openmpMoveEnabled_
     && moveOrderedParcelsValid_
     && moveOrderedThreadOffsets_.size() == ompNumThreads_ + 1;

    const label appendedParcels = moveAppendedParcels_.size();
    const bool useMoveOrderedOnly =
        moveOrderedReady
     && moveOrderedParcels_.size() == this->size();
    const bool useMoveOrderedWithAppended =
        moveOrderedReady
     && !useMoveOrderedOnly
     && moveOrderedParcels_.size() + appendedParcels == this->size();
    const bool useMoveOrderedParcels =
        useMoveOrderedOnly || useMoveOrderedWithAppended;

    const label nParcels =
        useMoveOrderedParcels
      ? moveOrderedParcels_.size()
      + (useMoveOrderedWithAppended ? appendedParcels : 0)
      : this->size();

    #ifdef _OPENMP
    if (openmpEnabled_ && ompNumThreads_ > 1 && nParcels > 0)
    {
        const List<dsmcParcel*>* parcelsPtr = nullptr;
        const labelList* parcelThreadOffsetsPtr = nullptr;
        const DynamicList<dsmcParcel*>* appendedParcelsPtr = nullptr;
        labelList appendedThreadOffsets;
        List<dsmcParcel*> gatheredParcels;
        labelList generatedThreadOffsets;

        if (useMoveOrderedParcels)
        {
            parcelsPtr = &moveOrderedParcels_;
            parcelThreadOffsetsPtr = &moveOrderedThreadOffsets_;

            if (useMoveOrderedWithAppended)
            {
                appendedParcelsPtr = &moveAppendedParcels_;
                appendedThreadOffsets.setSize(ompNumThreads_ + 1, 0);

                for (label threadI = 0; threadI < ompNumThreads_; ++threadI)
                {
                    appendedThreadOffsets[threadI] = label
                    (
                        (
                            static_cast<long long>(threadI)
                          * static_cast<long long>(appendedParcels)
                        )
                      / static_cast<long long>(ompNumThreads_)
                    );
                }

                appendedThreadOffsets[ompNumThreads_] = appendedParcels;
            }
        }
        else
        {
            if (reuseOccupancy)
            {
                appendAppendedToOccupancyForMove();
                gatheredParcels.transfer(occupancyOrderedParcels_);
            }
            else
            {
                gatheredParcels.setSize(nParcels);
                label parcelI = 0;
                forAllIter(dsmcCloud, *this, iter)
                {
                    gatheredParcels[parcelI++] = &iter();
                }
                gatheredParcels.setSize(parcelI);
            }
            generatedThreadOffsets.setSize(ompNumThreads_ + 1, 0);

                for (label threadI = 0; threadI < ompNumThreads_; ++threadI)
                {
                    generatedThreadOffsets[threadI] = label
                    (
                        (
                            static_cast<long long>(threadI)
                          * static_cast<long long>(gatheredParcels.size())
                        )
                      / static_cast<long long>(ompNumThreads_)
                    );
                }

            generatedThreadOffsets[ompNumThreads_] = gatheredParcels.size();
            parcelsPtr = &gatheredParcels;
            parcelThreadOffsetsPtr = &generatedThreadOffsets;
        }

        const List<dsmcParcel*>& parcels = *parcelsPtr;
        const labelList& parcelThreadOffsets = *parcelThreadOffsetsPtr;
        const bool useAppendedParcels = appendedParcelsPtr != nullptr;

        if (useMoveOrderedParcels || reuseOccupancy)
        {
            ++buildOccOrderedHits;
        }
        else
        {
            ++buildOccFallbacks;
        }

        // ---- subphase: per-thread count reset ----
        const auto tBuildOccReset0 = steadyWallClock::now();

        if (occupancyThreadCellCounts_.size() != size_t(ompNumThreads_))
        {
            occupancyThreadCellCounts_.resize(size_t(ompNumThreads_));
        }

        if (occupancyThreadActiveCells_.size() != ompNumThreads_)
        {
            occupancyThreadActiveCells_.setSize(ompNumThreads_);
        }

        // memory_opt.md 22.2: the per-thread count arrays are mmap'd
        // lazy-zero buffers (dsmcLazyZeroLabelArray).  A new/resized array
        // is all zero without being written.  An array is dropped
        // wholesale (zeroAll = madvise(MADV_DONTNEED), contents become zero)
        // when the previous build was a fallback, or after a DLB/manual
        // owner change so that pages of cells this rank no longer owns do
        // not stay resident.  Owner version = rebalanceCount +
        // autoRebalanceCount (the same value dsmcVolFields and the
        // processor writer use).
        const label ownerVersion =
            replicatedMeshActive()
          ? replicatedMesh_->rebalanceCount()
          + replicatedMesh_->autoRebalanceCount()
          : label(0);

        // cloudarrays 3d: owned-indexed count arrays (see the member docs).
        // The mode needs the replicated mesh to be active (final owned set)
        // and an index of that set; a change of mode or of the owned set
        // (generation) makes the arrays meaningless: drop them all.
        const bool ownedMode =
            ownedOccupancyCounts_
         && nCells >= ownedOccupancyMinCells_
         && replicatedMeshActive()
         && occupancyOwnedIndex_.valid()
         && occupancyOwnedIndex_.nOwned() == replicatedMesh_->myCells().size();
        const label countsLen = ownedMode ? occupancyOwnedIndex_.nOwned() : nCells;
        const label* const myCellsPtr =
            ownedMode ? replicatedMesh_->myCells().cdata() : nullptr;
        const dsmcOwnedCellIndex& ownedIdx = occupancyOwnedIndex_;
        const bool modeChanged =
            occupancyCountsGeneration_ >= 0 && ownedMode != occupancyCountsOwnedMode_;
        const bool ownerChanged =
            modeChanged
         || (
                ownedMode
              ? (
                    occupancyCountsGeneration_ >= 0
                 && occupancyCountsGeneration_ != occupancyOwnedGeneration_
                )
              : (
                    occupancyCountsOwnerVersion_ >= 0
                 && ownerVersion != occupancyCountsOwnerVersion_
                )
            );
        if (occupancyCountsGeneration_ < 0 || modeChanged)
        {
            Info<< "Replicated mesh: owned occupancy counts "
                << (ownedMode ? "ON" : "OFF")
                << " (per-thread count arrays of " << countsLen << " entries"
                << (ownedMode ? ", owned cells" : ", all cells")
                << ", switch cloudOwnedOccupancyCounts "
                << ownedOccupancyCounts_ << ", needs nCells >= "
                << ownedOccupancyMinCells_ << " (cloudOwnedOccupancyMinCells), nCells "
                << nCells << ", replicated mesh active "
                << replicatedMeshActive() << ")" << endl;
        }
        if (modeChanged)
        {
            // different index meaning and length: start from fresh arrays
            forAll(occupancyThreadCellCounts_, t)
            {
                occupancyThreadCellCounts_[t].reset();
            }
        }
        if (occupancyThreadForeignCells_.size() != ompNumThreads_)
        {
            occupancyThreadForeignCells_.setSize(ompNumThreads_);
        }
        const bool validateCounts = occupancyCountsValidate_;
        long long validateViolations = 0;
        long long fullZeroCalls = 0;

        // Per-thread reset is thread-disjoint: each thread clears only its
        // own lists (§8.5).
        #pragma omp parallel for num_threads(ompNumThreads_) schedule(static) \
            reduction(+:validateViolations, fullZeroCalls)
        for (label threadI = 0; threadI < ompNumThreads_; ++threadI)
        {
            std::unique_ptr<dsmcLazyZeroLabelArray>& countsPtr =
                occupancyThreadCellCounts_[threadI];
            DynamicList<label>& localActiveCells =
                occupancyThreadActiveCells_[threadI];

            if (!countsPtr)
            {
                countsPtr.reset(new dsmcLazyZeroLabelArray(countsLen));
            }
            else if (countsPtr->size() != countsLen)
            {
                countsPtr->resize(countsLen);
            }
            else if (!useMoveOrderedParcels || ownerChanged)
            {
                countsPtr->zeroAll();
                ++fullZeroCalls;
            }
            else
            {
                dsmcLazyZeroLabelArray& localCounts = *countsPtr;

                forAll(localActiveCells, activeI)
                {
                    localCounts[localActiveCells[activeI]] = 0;
                }
            }

            if (validateCounts)
            {
                // occupancyThreadCountsValidate: after the reset every
                // element must be zero (reads every page)
                const dsmcLazyZeroLabelArray& chk = *countsPtr;
                long long bad = 0;
                for (label cellI = 0; cellI < countsLen; ++cellI)
                {
                    if (chk[cellI] != 0)
                    {
                        ++bad;
                    }
                }
                validateViolations += bad;
            }

            localActiveCells.clear();
            occupancyThreadForeignCells_[threadI].clear();
            localActiveCells.setCapacity
            (
                min
                (
                    countsLen,
                    (parcelThreadOffsets[threadI + 1]
                   - parcelThreadOffsets[threadI])
                  + (useAppendedParcels
                    ? appendedThreadOffsets[threadI + 1]
                    - appendedThreadOffsets[threadI]
                    : 0)
                )
            );
        }

        occupancyCountsOwnerVersion_ = ownerVersion;
        if (ownedMode)
        {
            ++buildOccOwnedBuilds;
        }
        occupancyCountsGeneration_ = occupancyOwnedGeneration_;
        occupancyCountsOwnedMode_ = ownedMode;
        buildOccFullZeroCalls += fullZeroCalls;
        if (ownerChanged)
        {
            ++buildOccOwnerResets;
        }
        if (validateCounts)
        {
            ++buildOccValidateBuilds;
            buildOccValidateViolations += validateViolations;
            if (validateViolations > 0)
            {
                std::fprintf
                (
                    stderr,
                    "occupancyThreadCountsValidate: VIOLATION on rank %d: "
                    "%lld non-zero entries after the reset phase "
                    "(build %lld, ownerChanged=%d, orderedParcels=%d)\n",
                    dsmcMemProfile::rank(), validateViolations,
                    buildOccValidateBuilds, int(ownerChanged),
                    int(useMoveOrderedParcels)
                );
                std::fflush(stderr);
            }
        }

        buildOccResetWall += elapsedWallSeconds(tBuildOccReset0);

        // ---- subphase: parallel counting ----
        const auto tBuildOccCount0 = steadyWallClock::now();

        #pragma omp parallel num_threads(ompNumThreads_)
        {
            const label threadI = omp_get_thread_num();
            dsmcLazyZeroLabelArray& localCounts =
                *occupancyThreadCellCounts_[threadI];
            DynamicList<label>& localActiveCells =
                occupancyThreadActiveCells_[threadI];
            DynamicList<label>& foreignCells =
                occupancyThreadForeignCells_[threadI];

            if (!ownedMode)
            {
                // legacy: count in the cell's own slot (global cell index)
                for
                (
                    label i = parcelThreadOffsets[threadI];
                    i < parcelThreadOffsets[threadI + 1];
                    ++i
                )
                {
                    const label cellI = parcels[i]->cell();

                    if (cellI >= 0 && cellI < nCells)
                    {
                        label& count = localCounts[cellI];

                        if (count == 0)
                        {
                            localActiveCells.append(cellI);
                        }

                        ++count;
                    }
                }

                if (useAppendedParcels)
                {
                    const DynamicList<dsmcParcel*>& appended =
                        *appendedParcelsPtr;

                    for
                    (
                        label i = appendedThreadOffsets[threadI];
                        i < appendedThreadOffsets[threadI + 1];
                        ++i
                    )
                    {
                        const label cellI = appended[i]->cell();

                        if (cellI >= 0 && cellI < nCells)
                        {
                            label& count = localCounts[cellI];

                            if (count == 0)
                            {
                                localActiveCells.append(cellI);
                            }

                            ++count;
                        }
                    }
                }
            }
            else
            {
                // cloudarrays 3d: the slot is the cell's position among the
                // owned cells; a parcel in a cell this rank does not own goes
                // to the foreign list (counted through totalCounts below).
                // The lookup is remembered while the cell does not change
                // (consecutive parcels of a thread are mostly NOT in the
                // same cell: cloud list order), and prefetched ahead (below).
                label lastCell = -1;
                label lastSlot = -2;    // -2: cell out of range, -1: not owned

                // Software pipeline: the parcels of a thread are in no cell
                // order (cloud list order), so each parcel costs a miss on
                // the parcel, one on the owned-cell record and one on the
                // count slot.  Prefetch the parcel 24 ahead, the record of
                // the parcel 12 ahead and the slot of the parcel 6 ahead.
                auto countRange =
                [&](dsmcParcel* const* P, const label b, const label e)
                {
                    for (label i = b; i < e; ++i)
                    {
                        if (i + 24 < e)
                        {
                            __builtin_prefetch(P[i + 24], 0, 1);
                        }
                        if (i + 12 < e)
                        {
                            ownedIdx.prefetch(P[i + 12]->cell());
                        }
                        if (i + 6 < e)
                        {
                            const label s6 = ownedIdx.index(P[i + 6]->cell());
                            if (s6 >= 0)
                            {
                                __builtin_prefetch(&localCounts[s6], 1, 1);
                            }
                        }

                        const label cellI = P[i]->cell();

                        if (cellI != lastCell)
                        {
                            lastCell = cellI;
                            lastSlot =
                                (cellI >= 0 && cellI < nCells)
                              ? ownedIdx.index(cellI)
                              : label(-2);
                        }

                        if (lastSlot >= 0)
                        {
                            label& count = localCounts[lastSlot];

                            if (count == 0)
                            {
                                localActiveCells.append(lastSlot);
                            }

                            ++count;
                        }
                        else if (lastSlot == -1)
                        {
                            foreignCells.append(cellI);
                        }
                    }
                };

                countRange
                (
                    parcels.cdata(),
                    parcelThreadOffsets[threadI],
                    parcelThreadOffsets[threadI + 1]
                );

                if (useAppendedParcels)
                {
                    countRange
                    (
                        appendedParcelsPtr->cdata(),
                        appendedThreadOffsets[threadI],
                        appendedThreadOffsets[threadI + 1]
                    );
                }
            }
        }

        buildOccCountWall += elapsedWallSeconds(tBuildOccCount0);

        // ---- subphase: thread reduce + active/collision cell lists ----
        const auto tBuildOccReduce0 = steadyWallClock::now();

        // Persistent total counts (no per-step 52 MB allocation) + parallel
        // zero and per-thread atomic merge: the per-thread active-cell lists
        // are disjoint, cells may be shared across threads (§8.5).
        // §46 P1 verdict: a sparse clear (saved last-active set) plus a
        // parallelised classification measured SLOWER than this serial
        // form (reduce 2.75 s vs 1.20 s per 100 steps, same node) — the
        // barrier/atomic overhead exceeds the two serial scans at
        // nCells = 5.8M.  Reverted; see worklog §46.5.
        labelList& totalCounts = occupancyTotalCounts_;
        if (totalCounts.size() != nCells)
        {
            totalCounts.setSize(nCells, 0);
        }

        #pragma omp parallel num_threads(ompNumThreads_)
        {
            #pragma omp for schedule(static)
            for (label cellI = 0; cellI < nCells; ++cellI)
            {
                totalCounts[cellI] = 0;
            }

            #pragma omp for schedule(static)
            for (label threadI = 0; threadI < ompNumThreads_; ++threadI)
            {
                const dsmcLazyZeroLabelArray& localCounts =
                    *occupancyThreadCellCounts_[threadI];
                const DynamicList<label>& activeCells =
                    occupancyThreadActiveCells_[threadI];

                if (!ownedMode)
                {
                    forAll(activeCells, activeI)
                    {
                        const label cellI = activeCells[activeI];
                        #pragma omp atomic
                        totalCounts[cellI] += localCounts[cellI];
                    }
                }
                else
                {
                    forAll(activeCells, activeI)
                    {
                        const label slotI = activeCells[activeI];
                        #pragma omp atomic
                        totalCounts[myCellsPtr[slotI]] += localCounts[slotI];
                    }

                    // parcels in cells this rank does not own
                    const DynamicList<label>& foreign =
                        occupancyThreadForeignCells_[threadI];
                    forAll(foreign, fI)
                    {
                        #pragma omp atomic
                        totalCounts[foreign[fI]] += 1;
                    }
                    if (foreign.size())
                    {
                        #pragma omp atomic
                        buildOccForeignParcels += foreign.size();
                    }
                }
            }
        }

        label activeCellCount = 0;
        label collisionCellCount = 0;

        for (label cellI = 0; cellI < nCells; ++cellI)
        {
            const label count = totalCounts[cellI];

            if (count > 0)
            {
                ++activeCellCount;

                if (count > 1)
                {
                    ++collisionCellCount;
                }
            }
        }

        occupancyActiveCells_.setSize(activeCellCount);
        occupancyCollisionCells_.setSize(collisionCellCount);

        activeCellCount = 0;
        collisionCellCount = 0;

        for (label cellI = 0; cellI < nCells; ++cellI)
        {
            const label count = totalCounts[cellI];

            if (count > 0)
            {
                occupancyActiveCells_[activeCellCount++] = cellI;

                if (count > 1)
                {
                    occupancyCollisionCells_[collisionCellCount++] = cellI;
                }
            }
        }

        // Build owned collision cells for replicated mesh
        if (replicatedMeshActive())
        {
            DynamicList<label> ownedCC(occupancyCollisionCells_.size());
            forAll(occupancyCollisionCells_, i)
            {
                const label cellI = occupancyCollisionCells_[i];
                if (replicatedMesh_->isMyCell(cellI))
                {
                    ownedCC.append(cellI);
                }
            }
            occupancyOwnedCollisionCells_.transfer(ownedCC);
        }
        else
        {
            occupancyOwnedCollisionCells_ = occupancyCollisionCells_;
        }

        buildOccReduceWall += elapsedWallSeconds(tBuildOccReduce0);

        // ---- subphase: offsets + flat ordered fill ----
        const auto tBuildOccFill0 = steadyWallClock::now();

        occupancyCellOffsets_.setSize(nCells + 1, 0);

        // Chunked parallel exclusive prefix sum over nCells (§8.5): the
        // serial 13M-cell pass was a measurable fill-subphase cost.
        const label nPrefixThreads = max(label(1), min(ompNumThreads_, nCells));
        const label chunkSize = (nCells + nPrefixThreads - 1)/nPrefixThreads;
        labelList chunkStart(nPrefixThreads, 0);
        #pragma omp parallel num_threads(nPrefixThreads)
        {
            #pragma omp for schedule(static)
            for (label c = 0; c < nPrefixThreads; ++c)
            {
                const label b = c*chunkSize;
                const label e = min(b + chunkSize, nCells);
                label s = 0;
                for (label i = b; i < e; ++i)
                {
                    s += totalCounts[i];
                }
                chunkStart[c] = s;
            }

            #pragma omp single
            {
                label run = 0;
                for (label c = 0; c < nPrefixThreads; ++c)
                {
                    const label v = chunkStart[c];
                    chunkStart[c] = run;
                    run += v;
                }
            }

            #pragma omp for schedule(static)
            for (label c = 0; c < nPrefixThreads; ++c)
            {
                const label b = c*chunkSize;
                const label e = min(b + chunkSize, nCells);
                label acc = chunkStart[c];
                for (label i = b; i < e; ++i)
                {
                    occupancyCellOffsets_[i + 1] = acc + totalCounts[i];
                    acc += totalCounts[i];
                }
            }
        }

        occupancyOrderedParcels_.resize(occupancyCellOffsets_.last());
        labelList nextCellOffsets(occupancyCellOffsets_);

        for (label threadI = 0; threadI < ompNumThreads_; ++threadI)
        {
            dsmcLazyZeroLabelArray& localCounts =
                *occupancyThreadCellCounts_[threadI];
            const DynamicList<label>& activeCells =
                occupancyThreadActiveCells_[threadI];

            if (!ownedMode)
            {
                forAll(activeCells, activeI)
                {
                    const label cellI = activeCells[activeI];
                    const label count = localCounts[cellI];
                    localCounts[cellI] = nextCellOffsets[cellI];
                    nextCellOffsets[cellI] += count;
                }
            }
            else
            {
                forAll(activeCells, activeI)
                {
                    const label slotI = activeCells[activeI];
                    const label cellI = myCellsPtr[slotI];
                    const label count = localCounts[slotI];
                    localCounts[slotI] = nextCellOffsets[cellI];
                    nextCellOffsets[cellI] += count;
                }
            }
        }

        #pragma omp parallel num_threads(ompNumThreads_)
        {
            const label threadI = omp_get_thread_num();
            dsmcLazyZeroLabelArray& localOffsets =
                *occupancyThreadCellCounts_[threadI];

            if (!ownedMode)
            {
                for
                (
                    label i = parcelThreadOffsets[threadI];
                    i < parcelThreadOffsets[threadI + 1];
                    ++i
                )
                {
                    dsmcParcel* pPtr = parcels[i];
                    const label cellI = pPtr->cell();

                    if (cellI >= 0 && cellI < nCells)
                    {
                        const label slot = localOffsets[cellI]++;
                        occupancyOrderedParcels_[slot] = pPtr;
                    }
                }

                if (useAppendedParcels)
                {
                    const DynamicList<dsmcParcel*>& appended =
                        *appendedParcelsPtr;

                    for
                    (
                        label i = appendedThreadOffsets[threadI];
                        i < appendedThreadOffsets[threadI + 1];
                        ++i
                    )
                    {
                        dsmcParcel* pPtr = appended[i];
                        const label cellI = pPtr->cell();

                        if (cellI >= 0 && cellI < nCells)
                        {
                            const label slot = localOffsets[cellI]++;
                            occupancyOrderedParcels_[slot] = pPtr;
                        }
                    }
                }
            }
            else
            {
                label lastCell = -1;
                label lastSlot = -2;    // -2: cell out of range, -1: not owned

                auto placeRange =
                [&](dsmcParcel* const* P, const label b, const label e)
                {
                    for (label i = b; i < e; ++i)
                    {
                        if (i + 24 < e)
                        {
                            __builtin_prefetch(P[i + 24], 0, 1);
                        }
                        if (i + 12 < e)
                        {
                            ownedIdx.prefetch(P[i + 12]->cell());
                        }
                        if (i + 6 < e)
                        {
                            const label s6 = ownedIdx.index(P[i + 6]->cell());
                            if (s6 >= 0)
                            {
                                __builtin_prefetch(&localOffsets[s6], 1, 1);
                            }
                        }

                        dsmcParcel* pPtr = P[i];
                        const label cellI = pPtr->cell();

                        if (cellI != lastCell)
                        {
                            lastCell = cellI;
                            lastSlot =
                                (cellI >= 0 && cellI < nCells)
                              ? ownedIdx.index(cellI)
                              : label(-2);
                        }

                        if (lastSlot >= 0)
                        {
                            const label slot = localOffsets[lastSlot]++;
                            occupancyOrderedParcels_[slot] = pPtr;
                        }
                        else if (lastSlot == -1)
                        {
                            // foreign cell: no thread owns a range of it;
                            // take the next free slot of its (reserved)
                            // range
                            label slot;
                            #pragma omp atomic capture
                            slot = nextCellOffsets[cellI]++;
                            occupancyOrderedParcels_[slot] = pPtr;
                        }
                    }
                };

                placeRange
                (
                    parcels.cdata(),
                    parcelThreadOffsets[threadI],
                    parcelThreadOffsets[threadI + 1]
                );

                if (useAppendedParcels)
                {
                    placeRange
                    (
                        appendedParcelsPtr->cdata(),
                        appendedThreadOffsets[threadI],
                        appendedThreadOffsets[threadI + 1]
                    );
                }
            }
        }

        occupancyOrderedParcelsValid_ = true;
        cellOccupancyMaterialized_ = false;
        if (unifyMoveOccupancyView_)
        {
            releaseMoveOrderedParcelsKeepOccupancy();
            ++unifyMoveReleases_;
        }
        occupancyParcelsComplete_ =
            moveAppendedParcels_.empty() && occupancyOrderedParcels_.size() == this->size();

        buildOccFillWall += elapsedWallSeconds(tBuildOccFill0);

        if (ownedMode && occupancyOwnedVerify_)
        {
            // cloudOwnedOccupancyVerify: every build, recount the parcels and
            // check the offsets and the placement (serial; diagnostic)
            verifyFlatOccupancy("cloudOwnedOccupancyVerify (owned-indexed counts)");
            // (verifyFlatOccupancy is silent when the view is correct; any
            // error aborts)
            static label nOwnedVerified = 0;
            ++nOwnedVerified;
            if (nOwnedVerified == 1 || nOwnedVerified % 100 == 0)
            {
                Info<< "cloudOwnedOccupancyVerify: " << nOwnedVerified
                    << " owned-indexed occupancy builds verified" << endl;
            }
        }

        if (profileSummary_ && profileTimingActive_)
        {
            profileBuildCellOccupancyWall_ += elapsedWallSeconds(wallStart);
            profileBuildCellOccupancyCpu_ +=
                mesh_.time().elapsedCpuTime() - cpu0;
        }

        return;
    }
    #endif

    // mem24 S2c: empty cloud on the OpenMP configuration.  The flat path
    // above takes every non-empty cloud (nParcels == this->size()), so only
    // an empty cloud reaches this point; its flat view is trivially empty and
    // needs no legacy table.  This is the first build of a restart: the
    // processor checkpoint adds its parcels only afterwards (in
    // dsmcReplicatedMesh::initialize()), and with nParcels == 0 the serial
    // branch below used to size cellOccupancy_ to nCells (24 B per cell) and
    // keep it for the whole run, because no later flat build releases it.
    // An empty rank during a run (nParcels == 0) takes the same branch.
    if (openmpEnabled_ && ompNumThreads_ > 1 && nParcels == 0)
    {
        occupancyCellOffsets_.setSize(nCells + 1);
        occupancyCellOffsets_ = label(0);
        occupancyActiveCells_.setSize(0);
        occupancyCollisionCells_.setSize(0);
        occupancyOwnedCollisionCells_.setSize(0);
        occupancyOrderedParcels_.resize(0);

        occupancyOrderedParcelsValid_ = true;
        cellOccupancyMaterialized_ = false;
        if (unifyMoveOccupancyView_)
        {
            releaseMoveOrderedParcelsKeepOccupancy();
            ++unifyMoveReleases_;
        }
        occupancyParcelsComplete_ =
            moveAppendedParcels_.empty() && occupancyOrderedParcels_.size() == this->size();

        if (profileSummary_ && profileTimingActive_)
        {
            profileBuildCellOccupancyWall_ += elapsedWallSeconds(wallStart);
            profileBuildCellOccupancyCpu_ +=
                mesh_.time().elapsedCpuTime() - cpu0;
        }

        return;
    }

    // mem24 S2b: serial path -- the legacy table is built here, so size it now
    if (cellOccupancy_.size() != nCells)
    {
        cellOccupancy_.setSize(nCells);
    }

    forAll(cellOccupancy_, celli)
    {
        cellOccupancy_[celli].clear();
    }

    forAllIter(dsmcCloud, *this, iter)
    {
        const label cellI = iter().cell();

        if (cellI >= 0 && cellI < nCells)
        {
            cellOccupancy_[cellI].append(&iter());
        }
    }

    labelList totalCounts(nCells, 0);
    occupancyCellOffsets_.setSize(nCells + 1, 0);

    for (label cellI = 0; cellI < nCells; ++cellI)
    {
        totalCounts[cellI] = cellOccupancy_[cellI].size();
        occupancyCellOffsets_[cellI + 1] =
            occupancyCellOffsets_[cellI] + totalCounts[cellI];
    }

    label activeCellCount = 0;
    label collisionCellCount = 0;

    for (label cellI = 0; cellI < nCells; ++cellI)
    {
        const label count = totalCounts[cellI];

        if (count > 0)
        {
            ++activeCellCount;

            if (count > 1)
            {
                ++collisionCellCount;
            }
        }
    }

    occupancyActiveCells_.setSize(activeCellCount);
    occupancyCollisionCells_.setSize(collisionCellCount);
    activeCellCount = 0;
    collisionCellCount = 0;

    for (label cellI = 0; cellI < nCells; ++cellI)
    {
        const label count = totalCounts[cellI];

        if (count > 0)
        {
            occupancyActiveCells_[activeCellCount++] = cellI;

            if (count > 1)
            {
                occupancyCollisionCells_[collisionCellCount++] = cellI;
            }
        }
    }

    // Build owned collision cells for replicated mesh
    if (replicatedMeshActive())
    {
        DynamicList<label> ownedCC(occupancyCollisionCells_.size());
        forAll(occupancyCollisionCells_, i)
        {
            const label cellI = occupancyCollisionCells_[i];
            if (replicatedMesh_->isMyCell(cellI))
            {
                ownedCC.append(cellI);
            }
        }
        occupancyOwnedCollisionCells_.transfer(ownedCC);
    }
    else
    {
        occupancyOwnedCollisionCells_ = occupancyCollisionCells_;
    }

    occupancyOrderedParcels_.resize(occupancyCellOffsets_.last());

    for (label cellI = 0; cellI < nCells; ++cellI)
    {
        label offset = occupancyCellOffsets_[cellI];
        const DynamicList<dsmcParcel*>& cellParcels = cellOccupancy_[cellI];

        forAll(cellParcels, i)
        {
            occupancyOrderedParcels_[offset++] = cellParcels[i];
        }
    }

    occupancyOrderedParcelsValid_ = true;
    cellOccupancyMaterialized_ = true;

    if (profileSummary_ && profileTimingActive_)
    {
        profileBuildCellOccupancyWall_ += elapsedWallSeconds(wallStart);
        profileBuildCellOccupancyCpu_ += mesh_.time().elapsedCpuTime() - cpu0;
    }
}



// comm_further_opt.md §2.3: occupancy "already current" flag for the
// post-migration build guard, and incremental-append switch caches.
// clean M6: real internal linkage (the previous definitions sat outside the
// anonymous namespace, so "File-static" was wrong and the symbols were
// exported).  Single cloud instance per process; no cross-TU consumer.
static bool dsmcOverlapOccCurrent_ = false;
static bool dsmcOverlapThresholdRead_ = false;
static Foam::scalar dsmcOverlapThresholdCache_ = 0.1;
static bool dsmcOverlapValidateRead_ = false;
static bool dsmcOverlapValidateCache_ = false;

// H4: cumulative wall time of the incremental-occupancy validation (only
// advanced while the debug validation is enabled); reported separately in
// the §35 migration stage table.
static double dsmcOccValidateWall_ = 0.0;

// H4 coverage counters: which input shapes the incremental append actually
// saw (empty receive, one affected cell, several affected cells, and a
// receive touching the last cell index).  Reported at the end of the run so
// the coverage claim is measured, not assumed.
static double dsmcOccAppendEmpty_ = 0.0;
static double dsmcOccAppendSingleCell_ = 0.0;
static double dsmcOccAppendMultiCell_ = 0.0;
static double dsmcOccAppendLastCell_ = 0.0;

// H4 self-test: while true, the debug full-rebuild validation is skipped —
// the synthetic received parcels are not part of the cloud, so a reference
// rebuild could not match them.
static bool dsmcOccSelfTestActive_ = false;

// ---- reactionOccupancyAppend / shared append core (O phase 2) ----
// Per-call scratch written by appendParcelsToOccupancy() and read by the
// reaction path (the async-migration path ignores it).
struct DsmcOccAppendLast
{
    double tSort = 0.0;
    double tShift = 0.0;
    double tOffsets = 0.0;
    double tDerived = 0.0;
    Foam::label nAffected = 0;
    Foam::label maxPerCell = 0;
    Foam::label nKeptOne = 0;
    Foam::label nKeptZero = 0;
    bool touchesLast = false;
};
static DsmcOccAppendLast dsmcOccLast_;

// Reaction-path counters (file-static, zero header change for the data).
struct DsmcRxnAppendStats
{
    double nCalls = 0;          // post-collision updates attempted (reaction steps)
    double nAppend = 0;         // successful incremental appends
    double nFbThreshold = 0;    // fallback: new fraction above threshold
    double nFbGuard = 0;        // fallback: a guard condition failed
    double nSkipZero = 0;       // reactions but no new parcel: nothing to do
    double nLate = 0;           // flat view invalidated after controlAfterCollisions
    double nParcels = 0;        // cumulative appended parcels
    double nShapeSingle = 0;    // appends touching exactly one cell
    double nShapeMulti = 0;     // appends touching several cells
    double nShapeSameCell = 0;  // appends with >=2 new parcels in one cell
    double nKeptOneCells = 0;   // cells that had 1 parcel (1 -> >=2 transition)
    double nKeptZeroCells = 0;  // cells that were empty (0 -> >=1 activation)
    double nShapeLast = 0;      // appends touching the last cell index
    double tAppend = 0.0;       // wall in append path (validation excluded)
    double tSort = 0.0;
    double tShift = 0.0;
    double tOffsets = 0.0;
    double tDerived = 0.0;
    double tValidate = 0.0;     // reference rebuild + comparison (separate)
    double nValidated = 0;
};
static DsmcRxnAppendStats dsmcRxn_;
static bool dsmcRxnAppendRead_ = false;
static bool dsmcRxnAppendEnabled_ = false;
static bool dsmcRxnAppendValidate_ = false;
static bool dsmcRxnAppendHasElectrons_ = false;

static void dsmcReadOverlapControls(const Foam::dictionary& controlDict)
{
    if (!dsmcOverlapThresholdRead_)
    {
        dsmcOverlapThresholdCache_ =
            controlDict.lookupOrDefault<Foam::scalar>
            (
                "replicatedMeshOverlapBuildThreshold",
                0.1
            );
        dsmcOverlapValidateCache_ =
            controlDict.lookupOrDefault<bool>
            (
                "replicatedMeshOverlapBuildValidate",
                false
            );
        if (dsmcOverlapValidateCache_ && Foam::Pstream::master())
        {
            Foam::Info<< "Replicated mesh: incremental occupancy validation"
                << " enabled (debug: full reference rebuild every append)"
                << Foam::endl;
        }
        dsmcOverlapThresholdRead_ = true;
    }
}

// Core of the incremental occupancy update (shared by the async-migration
// path and the post-reaction path).  Precondition (NOT checked here, it is
// the caller's guard): occupancyOrderedParcels_/occupancyCellOffsets_ hold
// exactly the cloud minus 'received'.  Returns false, with the flat state
// untouched, when the received fraction exceeds the threshold; the caller
// decides how to fall back (it must call buildCellOccupancy() itself and must
// NOT use markCurrent unless it is the async path).  Sets no validity flag.
bool Foam::dsmcCloud::appendParcelsToOccupancy
(
    const UList<dsmcParcel*>& received,
    const bool requireOwned
)
{
    typedef std::chrono::steady_clock clk;
    dsmcReadOverlapControls(controlDict_);
    dsmcOccLast_ = DsmcOccAppendLast();

    if (received.size() == 0)
    {
        return true;
    }

    const label nCells = mesh_.nCells();

    // ---- 0. Input validation (H4) ----
    // Runs before every consumer, including the threshold fallback below:
    // buildCellOccupancy() also classifies these parcels by cell, so an
    // out-of-range cell would corrupt memory there as well.  The check is
    // O(nRecv) and always on; its cost is accumulated in the validation
    // timer so it is never mixed into the incremental-append gain.
    {
        const auto tInput0 = clk::now();
        label nBadCell = 0;
        label firstBadCell = -1;
        label nForeign = 0;
        label firstForeign = -1;
        forAll(received, i)
        {
            const label c = received[i]->cell();
            if (c < 0 || c >= nCells)
            {
                if (nBadCell == 0)
                {
                    firstBadCell = c;
                }
                ++nBadCell;
            }
            else if
            (
                requireOwned
             && replicatedMeshActive()
             && !replicatedMesh_->isMyCell(c)
            )
            {
                if (nForeign == 0)
                {
                    firstForeign = c;
                }
                ++nForeign;
            }
        }
        if (nBadCell != 0 || nForeign != 0)
        {
            FatalErrorInFunction
                << "Incremental occupancy append received invalid parcels:"
                << " rank "
                << (replicatedMeshActive() ? replicatedMesh_->myRank() : 0)
                << " nRecv " << received.size()
                << " nCells " << nCells
                << " badCell " << nBadCell << " (first " << firstBadCell
                << ") foreignOwner " << nForeign << " (first "
                << firstForeign << ")"
                << abort(FatalError);
        }
        dsmcOccValidateWall_ += std::chrono::duration<double>
        (
            clk::now() - tInput0
        ).count();
    }

    // Fallback condition: received fraction too large (DLB repartition
    // windows).  The caller does the full rebuild.
    if (received.size() > dsmcOverlapThresholdCache_*this->size())
    {
        return false;
    }

    const auto tStep1 = clk::now();

    // ---- 1. Received per-cell counts (O(nRecv)) ----
    labelList recvCells(received.size());
    forAll(received, i)
    {
        recvCells[i] = received[i]->cell();
    }
    std::sort(recvCells.begin(), recvCells.end());

    label nAffected = 0;
    for (label i = 0; i < recvCells.size(); ++i)
    {
        if (i == 0 || recvCells[i] != recvCells[i-1])
        {
            ++nAffected;
        }
    }
    labelList affectedCells(nAffected);
    labelList affectedRecvCounts(nAffected);
    {
        label a = -1;
        for (label i = 0; i < recvCells.size(); ++i)
        {
            if (i == 0 || recvCells[i] != recvCells[i-1])
            {
                ++a;
                affectedCells[a] = recvCells[i];
                affectedRecvCounts[a] = 1;
            }
            else
            {
                ++affectedRecvCounts[a];
            }
        }
    }

    // Old offsets are needed only at the affected cells: capture them now
    // (replaces the former full copy of occupancyCellOffsets_ and lets the
    // offsets array be updated in place in step 4).
    //   oldStart[a] = offsets[cell_a],  oldAt[a] = offsets[cell_a + 1]
    labelList oldStart(nAffected);
    labelList oldAt(nAffected);
    for (label a = 0; a < nAffected; ++a)
    {
        oldStart[a] = occupancyCellOffsets_[affectedCells[a]];
        oldAt[a] = occupancyCellOffsets_[affectedCells[a] + 1];
    }
    const label oldTotal = occupancyCellOffsets_[nCells];
    const label recvTotal = received.size();

    // Shape of this receive (H4 coverage / reaction-path coverage).
    label maxPerCell = 0;
    label nKeptOne = 0;
    label nKeptZero = 0;
    for (label a = 0; a < nAffected; ++a)
    {
        maxPerCell = max(maxPerCell, affectedRecvCounts[a]);
        const label kept = oldAt[a] - oldStart[a];
        if (kept == 1)
        {
            ++nKeptOne;
        }
        else if (kept == 0)
        {
            ++nKeptZero;
        }
    }

    const auto tStep2 = clk::now();

    // ---- 2. Shift kept segments to their new positions ----
    // Block formulation: block a = cells (affected[a-1], affected[a]]
    // (block 0 = cells [0, affected[0]]; top block = cells above the
    // last affected).  Every cell in block a moves by the SAME shift
    // S(a) = sum(recv[a'] for a' < a): its own received parcels go after
    // its kept segment and do not move its start.  Process the top block
    // first, then affected blocks DESCENDING, so each memmove
    // destination never clobbers data that still needs moving (dest end
    // = srcEnd + S(a) <= the next-higher block's final start).
    occupancyOrderedParcels_.resize(oldTotal + recvTotal);

    {
        // Top block: cells (affectedCells[last], nCells) move by
        // recvTotal.
        if (nAffected > 0 && recvTotal > 0)
        {
            const label srcBegin = oldAt[nAffected - 1];
            const label srcEnd = oldTotal;
            if (srcEnd > srcBegin)
            {
                std::memmove
                (
                    occupancyOrderedParcels_.data() + srcBegin + recvTotal,
                    occupancyOrderedParcels_.data() + srcBegin,
                    sizeof(dsmcParcel*)*label(srcEnd - srcBegin)
                );
            }
        }

        // Affected blocks, descending.  shiftAcc holds
        // sum(recv[a'] for a' >= a) on entry of iteration a.
        label shiftAcc = recvTotal;
        for (label a = nAffected - 1; a >= 0; --a)
        {
            shiftAcc -= affectedRecvCounts[a];
            const label blockShift = shiftAcc;  // = S(a)
            if (blockShift == 0) continue;
            const label srcBegin = a > 0 ? oldAt[a - 1] : 0;
            const label srcEnd = oldAt[a];
            if (srcEnd > srcBegin)
            {
                std::memmove
                (
                    occupancyOrderedParcels_.data()
                  + srcBegin + blockShift,
                    occupancyOrderedParcels_.data() + srcBegin,
                    sizeof(dsmcParcel*)*label(srcEnd - srcBegin)
                );
            }
        }
        // Cells below the first affected cell: shift 0, no move.
    }

    // ---- 3. Place received parcels at their cell segment tails ----
    {
        // cursors[a] = new start of cell_a + kept count
        //            = oldStart[a] + S(a) + (oldAt[a] - oldStart[a])
        //            = oldAt[a] + S(a)
        labelList cursors(nAffected);
        label shift = 0;
        for (label a = 0; a < nAffected; ++a)
        {
            cursors[a] = oldAt[a] + shift;
            shift += affectedRecvCounts[a];
        }
        forAll(received, i)
        {
            const label cellI = received[i]->cell();
            const label a =
                std::lower_bound
                (
                    affectedCells.begin(),
                    affectedCells.end(),
                    cellI
                ) - affectedCells.begin();
            occupancyOrderedParcels_[cursors[a]++] = received[i];
        }
    }

    const auto tStep4 = clk::now();

    // ---- 4. Update the offsets array in place ----
    // offsets[c+1] += (number of received parcels in cells <= c).  Segment
    // a = cells [affected[a], affected[a+1]) all gain cum[a] = sum of the
    // first a+1 receive counts; cells below affected[0] are unchanged.
    {
        labelList cum(nAffected);
        label run = 0;
        for (label a = 0; a < nAffected; ++a)
        {
            run += affectedRecvCounts[a];
            cum[a] = run;
        }

        labelList& off = occupancyCellOffsets_;

        #ifdef _OPENMP
        #pragma omp parallel for num_threads(ompNumThreads_) \
            schedule(dynamic, 16) if (ompNumThreads_ > 1 && nAffected > 64)
        #endif
        for (label a = 0; a < nAffected; ++a)
        {
            const label cBegin = affectedCells[a];
            const label cEnd =
                (a + 1 < nAffected) ? affectedCells[a + 1] : nCells;
            const label add = cum[a];
            for (label c = cBegin; c < cEnd; ++c)
            {
                off[c + 1] += add;
            }
        }
    }

    const auto tStep5 = clk::now();

    // ---- 5. Derived lists (active / collision / owned) ----
    {
        label activeCellCount = 0;
        label collisionCellCount = 0;
        for (label cellI = 0; cellI < nCells; ++cellI)
        {
            const label count =
                occupancyCellOffsets_[cellI + 1]
              - occupancyCellOffsets_[cellI];
            if (count > 0)
            {
                ++activeCellCount;
                if (count > 1)
                {
                    ++collisionCellCount;
                }
            }
        }
        occupancyActiveCells_.setSize(activeCellCount);
        occupancyCollisionCells_.setSize(collisionCellCount);
        activeCellCount = 0;
        collisionCellCount = 0;
        for (label cellI = 0; cellI < nCells; ++cellI)
        {
            const label count =
                occupancyCellOffsets_[cellI + 1]
              - occupancyCellOffsets_[cellI];
            if (count > 0)
            {
                occupancyActiveCells_[activeCellCount++] = cellI;
                if (count > 1)
                {
                    occupancyCollisionCells_[collisionCellCount++] = cellI;
                }
            }
        }

        if (replicatedMeshActive())
        {
            DynamicList<label> ownedCC(occupancyCollisionCells_.size());
            forAll(occupancyCollisionCells_, i)
            {
                const label cellI = occupancyCollisionCells_[i];
                if (replicatedMesh_->isMyCell(cellI))
                {
                    ownedCC.append(cellI);
                }
            }
            occupancyOwnedCollisionCells_.transfer(ownedCC);
        }
        else
        {
            occupancyOwnedCollisionCells_ = occupancyCollisionCells_;
        }
    }

    const auto tStep6 = clk::now();

    // ---- 6. Per-cell DynamicList occupancy ----
    if (cellOccupancyMaterialized_)
    {
        for (label a = 0; a < nAffected; ++a)
        {
            const label cellI = affectedCells[a];
            DynamicList<dsmcParcel*>& cellParcels = cellOccupancy_[cellI];
            cellParcels.clear();
            for
            (
                label occI = occupancyCellOffsets_[cellI];
                occI < occupancyCellOffsets_[cellI + 1];
                ++occI
            )
            {
                cellParcels.append(occupancyOrderedParcels_[occI]);
            }
        }
    }

    auto sec = [](const clk::time_point& a, const clk::time_point& b)
    {
        return std::chrono::duration<double>(b - a).count();
    };
    dsmcOccLast_.tSort = sec(tStep1, tStep2);
    dsmcOccLast_.tShift = sec(tStep2, tStep4);
    dsmcOccLast_.tOffsets = sec(tStep4, tStep5);
    dsmcOccLast_.tDerived = sec(tStep5, tStep6);
    dsmcOccLast_.nAffected = nAffected;
    dsmcOccLast_.maxPerCell = maxPerCell;
    dsmcOccLast_.nKeptOne = nKeptOne;
    dsmcOccLast_.nKeptZero = nKeptZero;
    dsmcOccLast_.touchesLast = (affectedCells[nAffected - 1] == nCells - 1);

    return true;
}
bool Foam::dsmcCloud::appendReceivedToOccupancy
(
    const List<dsmcParcel*>& received
)
{
    // Set the "current" flag on every exit path so the caller's
    // post-migration buildCellOccupancy() is skipped exactly once, and
    // restore the ordered-view validity: the occupancy data IS the
    // complete post-migration state on every exit path (no-received
    // early exit keeps the gap build; fallback rebuilds; incremental
    // updates).  Without this, collide's lazy materialize would clear
    // the per-cell lists and skip the rebuild (worklog
    // comm_further_opt.md §6 root cause).
    auto markCurrent = [&](bool ok)
    {
        dsmcOverlapOccCurrent_ = true;
        occupancyOrderedParcelsValid_ = true;
        if (unifyMoveOccupancyView_ && !moveOrderedParcelsValid_ && ompNumThreads_ > 1)
        {
            moveAppendedParcels_.clear();
        }
        occupancyParcelsComplete_ =
            openmpEnabled_ && ompNumThreads_ > 1 && moveAppendedParcels_.empty()
         && occupancyOrderedParcels_.size() == this->size();
        return ok;
    };

    dsmcReadOverlapControls(controlDict_);

    // Nothing received: the gap build over kept is already complete.
    if (received.size() == 0)
    {
        dsmcOccAppendEmpty_ += 1.0;
        return markCurrent(true);
    }

    const label nCells = mesh_.nCells();

    // Input validation (H4), threshold fallback and the incremental update
    // itself live in the shared core.  NOTE: the entry validity is the
    // caller's gapBuildDone gate (passed via the mesh), NOT
    // occupancyOrderedParcelsValid_: the moveOrdered set/clear in
    // migrateFinish invalidates that flag while the ordered DATA from
    // the gap build remains intact.
    if (!appendParcelsToOccupancy(received, true))
    {
        buildCellOccupancy();
        return markCurrent(false);
    }

    // H4 coverage: record the shape of this receive.
    if (dsmcOccLast_.nAffected == 1)
    {
        dsmcOccAppendSingleCell_ += 1.0;
    }
    else
    {
        dsmcOccAppendMultiCell_ += 1.0;
    }
    if (dsmcOccLast_.touchesLast)
    {
        dsmcOccAppendLastCell_ += 1.0;
    }
    // ---- 7. Validation mode: recompute the reference and compare ----
    const auto tOccValidate0 = std::chrono::steady_clock::now();
    if (dsmcOverlapValidateCache_ && !dsmcOccSelfTestActive_)
    {
        labelList refCounts(nCells, 0);
        forAllIter(dsmcCloud, *this, iter)
        {
            const label cellI = iter().cell();
            if (cellI >= 0 && cellI < nCells)
            {
                ++refCounts[cellI];
            }
        }
        labelList refOff(nCells + 1, 0);
        for (label cellI = 0; cellI < nCells; ++cellI)
        {
            refOff[cellI + 1] = refOff[cellI] + refCounts[cellI];
        }
        List<dsmcParcel*> refOrdered(refOff[nCells]);
        {
            labelList cursor(refOff);
            forAllIter(dsmcCloud, *this, iter)
            {
                const label cellI = iter().cell();
                if (cellI >= 0 && cellI < nCells)
                {
                    refOrdered[cursor[cellI]++] = &iter();
                }
            }
        }

        label nMismatch = 0;
        if (refOff[nCells] != occupancyCellOffsets_[nCells])
        {
            ++nMismatch;
        }
        for
        (
            label cellI = 0;
            cellI <= nCells && nMismatch == 0;
            ++cellI
        )
        {
            if (refOff[cellI] != occupancyCellOffsets_[cellI])
            {
                ++nMismatch;
                break;
            }
        }
        if (nMismatch == 0)
        {
            for
            (
                label cellI = 0;
                cellI < nCells && nMismatch == 0;
                ++cellI
            )
            {
                const label b = refOff[cellI];
                const label e = refOff[cellI + 1];
                if
                (
                    e - b
                 != occupancyCellOffsets_[cellI + 1]
                  - occupancyCellOffsets_[cellI]
                )
                {
                    ++nMismatch;
                    break;
                }
                // Membership scan (order-free); validation mode only
                for (label i = b; i < e; ++i)
                {
                    const dsmcParcel* p = refOrdered[i];
                    bool found = false;
                    for
                    (
                        label j = occupancyCellOffsets_[cellI];
                        j < occupancyCellOffsets_[cellI + 1];
                        ++j
                    )
                    {
                        if (occupancyOrderedParcels_[j] == p)
                        {
                            found = true;
                            break;
                        }
                    }
                    if (!found)
                    {
                        ++nMismatch;
                        break;
                    }
                }
            }
        }
        if (nMismatch != 0)
        {
            FatalErrorInFunction
                << "Incremental occupancy append validation failed"
                << " (mismatch count " << nMismatch << ")"
                << " at time " << mesh_.time().timeName()
                << abort(FatalError);
        }
    }
    dsmcOccValidateWall_ += std::chrono::duration<double>
    (
        std::chrono::steady_clock::now() - tOccValidate0
    ).count();

    static label nIncrementalRuns_ = 0;
    if (nIncrementalRuns_ == 0 && Pstream::master())
    {
        Info<< "Replicated mesh: overlap incremental occupancy active"
            << " (first append: " << received.size() << " parcels)"
            << endl;
    }
    ++nIncrementalRuns_;

    return markCurrent(true);
}

// ---- reactionOccupancyAppend (O phase 2): post-reaction occupancy update ----

bool Foam::dsmcCloud::reactionOccupancyAppendEnabled() const
{
    if (!dsmcRxnAppendRead_)
    {
        dsmcRxnAppendEnabled_ =
            controlDict_.lookupOrDefault<bool>("reactionOccupancyAppend", false);
        dsmcRxnAppendValidate_ =
            controlDict_.lookupOrDefault<bool>
            (
                "reactionOccupancyAppendValidate",
                false
            );
        dsmcRxnAppendHasElectrons_ = findIndex(typeIdList_, word("e-")) != -1;
        dsmcRxnAppendRead_ = true;
        if (dsmcRxnAppendEnabled_ && isOutputRank())
        {
            Info<< "Reaction occupancy append: enabled"
                << (dsmcRxnAppendValidate_ ? " + VALIDATE (debug)" : "")
                << (dsmcRxnAppendHasElectrons_
                  ? " (e- species present: always falls back)" : "")
                << endl;
        }
    }
    return dsmcRxnAppendEnabled_;
}


void Foam::dsmcCloud::noteReactionOccupancyLateInvalidate()
{
    dsmcRxn_.nLate += 1.0;
}


namespace
{
    void dsmcRxnValidateFail(const std::string& msg)
    {
        FatalErrorInFunction
            << "reactionOccupancyAppend validation failed: " << msg.c_str()
            << Foam::abort(Foam::FatalError);
    }
}


void Foam::dsmcCloud::validateReactionOccupancy
(
    const char* outcome,
    const label appendedSizeBefore
)
{
    // Independent reference: the flat occupancy view is recomputed from the
    // cloud's IDLList (ground truth, no dependence on moveOrdered/appended)
    // and compared with the state the update left.  Nothing the solver
    // reads is modified - the state left behind is the APPEND result (or
    // the fallback's full-rebuild result), never the reference, so the
    // following consumers are exercised on the state under test.
    const auto t0 = std::chrono::steady_clock::now();
    const label nCells = mesh_.nCells();
    const label nParcels = this->size();
    const std::string tag = std::string("[") + outcome + "] time "
      + mesh_.time().timeName().c_str() + ": ";

    // ---- exit flags ----
    if (!occupancyOrderedParcelsValid_)
    {
        dsmcRxnValidateFail(tag + "occupancyOrderedParcelsValid_ is false");
    }
    if (dsmcOverlapOccCurrent_)
    {
        dsmcRxnValidateFail(tag + "dsmcOverlapOccCurrent_ was set");
    }
    if (moveAppendedParcels_.size() != appendedSizeBefore)
    {
        dsmcRxnValidateFail
        (
            tag + "moveAppendedParcels_ size changed "
          + std::to_string(appendedSizeBefore) + " -> "
          + std::to_string(moveAppendedParcels_.size())
        );
    }
    if (occupancyCellOffsets_.size() != nCells + 1)
    {
        dsmcRxnValidateFail(tag + "offsets size != nCells+1");
    }
    if (occupancyCellOffsets_.last() != nParcels)
    {
        dsmcRxnValidateFail
        (
            tag + "offsets.last()=" + std::to_string(occupancyCellOffsets_.last())
          + " != cloud size " + std::to_string(nParcels)
        );
    }
    if (occupancyOrderedParcels_.size() != nParcels)
    {
        dsmcRxnValidateFail(tag + "orderedParcels size != cloud size");
    }

    // ---- reference counts / offsets ----
    labelList refCount(nCells, 0);
    forAllIter(dsmcCloud, *this, iter)
    {
        const label c = iter().cell();
        if (c >= 0 && c < nCells)
        {
            ++refCount[c];
        }
    }
    labelList refOff(nCells + 1, 0);
    for (label c = 0; c < nCells; ++c)
    {
        refOff[c + 1] = refOff[c] + refCount[c];
    }
    if (occupancyCellOffsets_[0] != 0)
    {
        dsmcRxnValidateFail(tag + "offsets[0] != 0");
    }
    for (label c = 0; c <= nCells; ++c)
    {
        if (refOff[c] != occupancyCellOffsets_[c])
        {
            // first differing offset: report the cell and counts
            const label cc = (c > 0 ? c - 1 : 0);
            dsmcRxnValidateFail
            (
                tag + "offsets[" + std::to_string(c) + "] ref "
              + std::to_string(refOff[c]) + " got "
              + std::to_string(occupancyCellOffsets_[c]) + " (first differing"
                " cell ~" + std::to_string(cc) + ", ref count "
              + std::to_string(refCount[cc]) + ")"
            );
        }
    }

    // ---- per-cell pointer multiset (sorted comparison, O(n log n)) ----
    std::vector<dsmcParcel*> refOrdered(nParcels);
    {
        labelList cursor(refOff);
        forAllIter(dsmcCloud, *this, iter)
        {
            const label c = iter().cell();
            if (c >= 0 && c < nCells)
            {
                refOrdered[cursor[c]++] = &iter();
            }
        }
    }
    std::vector<dsmcParcel*> tmp;
    for (label c = 0; c < nCells; ++c)
    {
        const label b = refOff[c];
        const label e = refOff[c + 1];
        if (e - b == 0)
        {
            continue;
        }
        std::sort(refOrdered.begin() + b, refOrdered.begin() + e);
        tmp.assign
        (
            occupancyOrderedParcels_.begin() + b,
            occupancyOrderedParcels_.begin() + e
        );
        std::sort(tmp.begin(), tmp.end());
        for (label i = 0; i < e - b; ++i)
        {
            if (tmp[i] != refOrdered[b + i])
            {
                dsmcRxnValidateFail
                (
                    tag + "parcel multiset differs in cell " + std::to_string(c)
                  + " (count " + std::to_string(e - b) + ", position "
                  + std::to_string(i) + ")"
                );
            }
        }
    }

    // ---- derived lists ----
    DynamicList<label> act;
    DynamicList<label> col;
    for (label c = 0; c < nCells; ++c)
    {
        if (refCount[c] > 0)
        {
            act.append(c);
            if (refCount[c] > 1)
            {
                col.append(c);
            }
        }
    }
    DynamicList<label> own;
    forAll(col, i)
    {
        if (!replicatedMeshActive() || replicatedMesh_->isMyCell(col[i]))
        {
            own.append(col[i]);
        }
    }
    auto cmpList = [&](const char* name, const labelList& got, const UList<label>& ref)
    {
        if (got.size() != ref.size())
        {
            dsmcRxnValidateFail
            (
                tag + name + " size ref " + std::to_string(ref.size())
              + " got " + std::to_string(got.size())
            );
        }
        forAll(got, i)
        {
            if (got[i] != ref[i])
            {
                dsmcRxnValidateFail
                (
                    tag + name + "[" + std::to_string(i) + "] ref "
                  + std::to_string(ref[i]) + " got " + std::to_string(got[i])
                );
            }
        }
    };
    cmpList("occupancyActiveCells", occupancyActiveCells_, act);
    cmpList("occupancyCollisionCells", occupancyCollisionCells_, col);
    cmpList("occupancyOwnedCollisionCells", occupancyOwnedCollisionCells_, own);

    dsmcRxn_.tValidate += std::chrono::duration<double>
    (
        std::chrono::steady_clock::now() - t0
    ).count();
    dsmcRxn_.nValidated += 1.0;
}


bool Foam::dsmcCloud::updateOccupancyAfterReactions
(
    const label preSize,
    const label mark,
    const bool preValid
)
{
    if (!reactionOccupancyAppendEnabled())
    {
        buildCellOccupancy();
        return false;
    }

    typedef std::chrono::steady_clock clk;
    const auto tEntry = clk::now();
    const scalar cpu0 = profileSummary_ ? mesh_.time().elapsedCpuTime() : 0.0;
    const label nCells = mesh_.nCells();
    const label appSize0 = moveAppendedParcels_.size();
    label expectedAppendedSize = appSize0;
    const label nNew = appSize0 - mark;
    dsmcRxn_.nCalls += 1.0;

    // Guard (audit_1.3.md §5.2.3 / §5.2.5): every condition must hold or the
    // full rebuild runs.
    const bool structural =
        openmpEnabled_
     && openmpMoveEnabled_
     && ompNumThreads_ > 1
     && !dsmcRxnAppendHasElectrons_;
    const bool guard =
        structural
     && preValid
     && (moveOrderedParcelsValid_ || (unifyMoveOccupancyView_ && occupancyParcelsComplete_))
     && mark >= 0
     && nNew >= 0
     && this->size() == preSize + nNew
     && occupancyCellOffsets_.size() == nCells + 1
     && occupancyOrderedParcels_.size() == preSize;

    const char* outcome = "fallback-guard";
    bool current = false;

    auto rebuild = [&]()
    {
        const auto releasesBefore = unifyMoveReleases_;
        buildCellOccupancy();
        if (unifyMoveReleases_ != releasesBefore)
        {
            expectedAppendedSize = 0;
        }
    };

    if (!guard)
    {
        rebuild();
        dsmcRxn_.nFbGuard += 1.0;
    }
    else if (nNew == 0)
    {
        // Only typeId-type reactions (or allowSplitting no): the flat view
        // was not invalidated and is still exactly the cloud.
        if (occupancyOrderedParcelsValid_)
        {
            dsmcRxn_.nSkipZero += 1.0;
            current = true;
            outcome = "skip-zero";
        }
        else
        {
            rebuild();
            dsmcRxn_.nFbGuard += 1.0;
        }
    }
    else
    {
        UList<dsmcParcel*> newParcels(moveAppendedParcels_.data() + mark, nNew);
        const double inputValidate0 = dsmcOccValidateWall_;

        if (appendParcelsToOccupancy(newParcels, true))
        {
            if (unifyMoveOccupancyView_ && !moveOrderedParcelsValid_)
            {
                // The appended suffix is now in the flat occupancy view.
                moveAppendedParcels_.setSize(mark);
                expectedAppendedSize = mark;
                occupancyParcelsComplete_ = true;
            }
            else
            {
                occupancyParcelsComplete_ = false;
            }
            occupancyOrderedParcelsValid_ = true;

            const double wall =
                std::chrono::duration<double>(clk::now() - tEntry).count()
              - (dsmcOccValidateWall_ - inputValidate0);
            dsmcRxn_.nAppend += 1.0;
            dsmcRxn_.nParcels += double(nNew);
            if (dsmcOccLast_.nAffected == 1)
            {
                dsmcRxn_.nShapeSingle += 1.0;
            }
            else
            {
                dsmcRxn_.nShapeMulti += 1.0;
            }
            if (dsmcOccLast_.maxPerCell >= 2)
            {
                dsmcRxn_.nShapeSameCell += 1.0;
            }
            if (dsmcOccLast_.touchesLast)
            {
                dsmcRxn_.nShapeLast += 1.0;
            }
            dsmcRxn_.nKeptOneCells += double(dsmcOccLast_.nKeptOne);
            dsmcRxn_.nKeptZeroCells += double(dsmcOccLast_.nKeptZero);
            dsmcRxn_.tAppend += wall;
            dsmcRxn_.tSort += dsmcOccLast_.tSort;
            dsmcRxn_.tShift += dsmcOccLast_.tShift;
            dsmcRxn_.tOffsets += dsmcOccLast_.tOffsets;
            dsmcRxn_.tDerived += dsmcOccLast_.tDerived;

            // Counted in build_occupancy so the total stays comparable.
            if (profileSummary_ && profileTimingActive_)
            {
                profileBuildCellOccupancyWall_ += wall;
                profileBuildCellOccupancyCpu_ +=
                    mesh_.time().elapsedCpuTime() - cpu0;
            }
            current = true;
            outcome = "append";
        }
        else
        {
            rebuild();
            dsmcRxn_.nFbThreshold += 1.0;
            outcome = "fallback-threshold";
        }
    }

    if (dsmcRxnAppendValidate_)
    {
        validateReactionOccupancy(outcome, expectedAppendedSize);
    }

    return current;
}


double Foam::dsmcCloud::occupancyValidationWall() const
{
    return dsmcOccValidateWall_;
}


void Foam::dsmcCloud::occupancyAppendCoverage
(
    double& nEmpty,
    double& nSingleCell,
    double& nMultiCell,
    double& nLastCell
) const
{
    nEmpty = dsmcOccAppendEmpty_;
    nSingleCell = dsmcOccAppendSingleCell_;
    nMultiCell = dsmcOccAppendMultiCell_;
    nLastCell = dsmcOccAppendLastCell_;
}


bool Foam::dsmcCloud::occupancySelfTest
(
    const word& mode,
    label& nScratch,
    label& nErrors
)
{
    // H4: exercise the real incremental append with the input shapes that a
    // production schedule rarely produces (empty receive, all parcels in one
    // cell) and with the last cell index.  The scratch parcels are not in
    // the cloud; the occupancy is rebuilt from the cloud afterwards, so the
    // test leaves no trace beyond the counters.
    const label nCells = mesh_.nCells();
    if (nCells <= 0)
    {
        nScratch = 0;
        nErrors = 1;
        return false;
    }

    label celli = 0;
    if (mode == "lastCell" || mode == "singleCell")
    {
        if (replicatedMeshActive())
        {
            celli = -1;
            for (label c = nCells - 1; c >= 0; --c)
            {
                if (replicatedMesh_->isMyCell(c))
                {
                    celli = c;
                    break;
                }
            }
            if (celli < 0)
            {
                nScratch = 0;
                nErrors = 1;
                return false;
            }
        }
        else
        {
            celli = (mode == "lastCell") ? nCells - 1 : 0;
        }
    }

    List<dsmcParcel*> scratch;
    if (mode == "empty")
    {
        nScratch = 0;
    }
    else if (mode == "singleCell" || mode == "lastCell")
    {
        nScratch = 3;
        scratch.setSize(nScratch);
        for (label i = 0; i < nScratch; ++i)
        {
            auto* p = new dsmcParcel
            (
                mesh_,
                mesh_.cellCentres()[celli],
                celli,
                false
            );
            p->cell() = celli;
            scratch[i] = p;
        }
    }
    else
    {
        nScratch = 0;
        nErrors = 1;
        return false;
    }

    const labelList oldOff = occupancyCellOffsets_;
    const label oldSize = occupancyOrderedParcels_.size();
    List<dsmcParcel*> oldOrdered;
    if (oldSize > 0)
    {
        oldOrdered.setSize(oldSize);
        forAll(oldOrdered, i)
        {
            oldOrdered[i] = occupancyOrderedParcels_[i];
        }
    }

    dsmcOccSelfTestActive_ = true;
    const bool appended = appendReceivedToOccupancy(scratch);
    dsmcOccSelfTestActive_ = false;

    nErrors = 0;

    // 1. offsets: size, monotonic, end == total
    if (occupancyCellOffsets_.size() != nCells + 1)
    {
        ++nErrors;
    }
    else
    {
        for (label c = 0; c < nCells; ++c)
        {
            if (occupancyCellOffsets_[c] > occupancyCellOffsets_[c+1])
            {
                ++nErrors;
                break;
            }
        }
        if
        (
            occupancyCellOffsets_[nCells]
         != occupancyOrderedParcels_.size()
        )
        {
            ++nErrors;
        }
    }

    // 2. each scratch parcel appears exactly once
    forAll(scratch, i)
    {
        label nFound = 0;
        forAll(occupancyOrderedParcels_, k)
        {
            if (occupancyOrderedParcels_[k] == scratch[i])
            {
                ++nFound;
            }
        }
        if (nFound != 1)
        {
            ++nErrors;
        }
    }

    // 3. scratch parcels sit in the requested cell's segment
    if (nScratch > 0 && occupancyCellOffsets_.size() == nCells + 1)
    {
        forAll(scratch, i)
        {
            bool inCell = false;
            for
            (
                label k = occupancyCellOffsets_[celli];
                k < occupancyCellOffsets_[celli + 1];
                ++k
            )
            {
                if (occupancyOrderedParcels_[k] == scratch[i])
                {
                    inCell = true;
                    break;
                }
            }
            if (!inCell)
            {
                ++nErrors;
            }
        }
    }

    // 4. cells other than the target keep their old sequence, shifted by
    //    the inserted count
    if
    (
        occupancyCellOffsets_.size() == nCells + 1
     && oldOff.size() == nCells + 1
    )
    {
        for (label c = 0; c < nCells; ++c)
        {
            if (c == celli) continue;
            const label shift = (c > celli) ? nScratch : 0;
            const label oldLen = oldOff[c+1] - oldOff[c];
            const label newLen =
                occupancyCellOffsets_[c+1] - occupancyCellOffsets_[c];
            if (newLen != oldLen)
            {
                ++nErrors;
                break;
            }
            bool same = true;
            for (label k = 0; k < oldLen; ++k)
            {
                if
                (
                    occupancyOrderedParcels_[occupancyCellOffsets_[c] + k]
                 != oldOrdered[oldOff[c] + k]
                )
                {
                    same = false;
                    break;
                }
            }
            if (!same)
            {
                ++nErrors;
                break;
            }
            (void)shift;
        }
    }

    // Restore the occupancy from the cloud (also drops the scratch pointers).
    buildCellOccupancy();

    forAll(scratch, i)
    {
        delete scratch[i];
    }

    return appended;
}


void Foam::dsmcCloud::materializeCellOccupancy()
{
    if (cellOccupancyMaterialized_)
    {
        return;
    }

    const label nCells = mesh_.nCells();

    if (cellOccupancy_.size() != nCells)
    {
        cellOccupancy_.setSize(nCells);
    }

    forAll(cellOccupancy_, cellI)
    {
        cellOccupancy_[cellI].clear();
    }

    if (occupancyOrderedParcelsValid_)
    {
        forAll(occupancyActiveCells_, activeI)
        {
            const label cellI = occupancyActiveCells_[activeI];
            DynamicList<dsmcParcel*>& cellParcels = cellOccupancy_[cellI];

            for
            (
                label occI = occupancyCellOffsets_[cellI];
                occI < occupancyCellOffsets_[cellI + 1];
                ++occI
            )
            {
                cellParcels.append(occupancyOrderedParcels_[occI]);
            }
        }
    }

    cellOccupancyMaterialized_ = true;
}


// memory_opt.md 22.3 F -------------------------------------------------
//
// Compaction of the parcel arena after a DLB repartition (serial point).
//
// Interfaces used (OpenFOAM v1706):
//   DLListBase::replace(link* oldLink, link* newLink): the new link takes the
//     old link's list position (prev_/next_, first_/last_), the old link is
//     deregistered, nElmts_ is unchanged.  v1706 copies prev_/next_ blindly,
//     so for the first/last element the new link's prev_/next_ would still
//     hold the old link's "points to itself" end marker; fixed up below.
//   dsmcParcel::operator new(size_t, void*): placement construction into an
//     arena slot taken with dsmcParcel::arenaCompactCommit.
//   dsmcParcel copy constructor: particle(dP) copies mesh/position/cell/face/
//     stepFraction/tetFace/tetPt/origProc/origId and leaves the list link
//     default (unregistered); U, RWF, ERot, ELevel, typeId, newParcel,
//     classification and the inline vibLevel_[] array are copied by value
//     (A2: no heap block any more); tracked_ (A1: a pointer, null for untracked parcels) and
//     stuck_ are deep-copied through a new TrackedParcel / StuckParcel.
//   Explicit destructor on the old parcel (frees its tracked_
//     and stuck_; A2: vibLevel_ is part of the object)
//     followed by dsmcParcel::arenaCompactRelease (no operator delete: no
//     magazine involved).
void Foam::dsmcCloud::compactParcelArena
(
    const double retainFraction,
    const bool verify
)
{
    dsmcCompactRep& rep = arenaCompactRep;
    rep = dsmcCompactRep();
    const steadyWallClock::time_point tAll = steadyWallClock::now();
    auto lap = [](steadyWallClock::time_point& t)
    {
        const steadyWallClock::time_point n = steadyWallClock::now();
        const double d = std::chrono::duration<double>(n - t).count();
        t = n;
        return d;
    };
    steadyWallClock::time_point tl = tAll;

    #ifdef _OPENMP
    if (omp_in_parallel())
    {
        rep.skip = "inside parallel region";
        return;
    }
    #endif
    if (arenaCompactTestAsyncRemaining > 0)
    {
        // test switch: behave exactly as if the async migration were pending
        --arenaCompactTestAsyncRemaining;
        rep.skip = "async migration pending";
        rep.testForced = 1;
        rep.stuckArenaBefore = rep.stuckArenaAfter = dsmcParcel::stuckArenaInUse();
        return;
    }
    if (replicatedMeshActive() && replicatedMesh_->asyncMigrationPending())
    {
        rep.skip = "async migration pending";
        return;
    }

    rep.vmaBefore = procVmaCount();
    rep.stuckArenaBefore = dsmcParcel::stuckArenaInUse();
    rep.cellMat = cellOccupancyMaterialized_ ? 1 : 0;
    rep.rssBeforeKiB = procRssKiB();
    rep.hwmKiB = procHwmKiB();

    // Optional deterministic equivalence check: order-sensitive hash of the
    // whole cloud list and of every pointer holder, before and after.
    std::uint64_t hList0 = 0, hFlat0 = 0, hMove0 = 0, hApp0 = 0, hCell0 = 0;
    const bool flatValid =
        occupancyOrderedParcelsValid_
     && occupancyOrderedParcels_.size() == this->size();
    const bool cellValid = cellOccupancyMaterialized_;
    long long stuckSeen = 0;
    auto hashAll = [&](std::uint64_t& hl, std::uint64_t& hf, std::uint64_t& hm,
                       std::uint64_t& ha, std::uint64_t& hc)
    {
        hl = 1469598103934665603ULL;
        stuckSeen = 0;
        forAllConstIter(dsmcCloud, *this, iter)
        {
            const std::uint64_t e = parcelHash(iter());
            hl = fnvMix(hl, &e, sizeof(e));
            if (iter().isStuck())
            {
                ++stuckSeen;
            }
        }
        hf = flatValid
          ? pointerSeqHash(occupancyOrderedParcels_.cdata(), occupancyOrderedParcels_.size())
          : 0;
        hm = moveOrderedParcelsValid_
          ? pointerSeqHash(moveOrderedParcels_.cdata(), moveOrderedParcels_.size())
          : 0;
        ha = pointerSeqHash(moveAppendedParcels_.cdata(), moveAppendedParcels_.size());
        hc = 1469598103934665603ULL;
        if (cellValid)
        {
            forAll(cellOccupancy_, c)
            {
                const std::uint64_t e =
                    pointerSeqHash(cellOccupancy_[c].cdata(), cellOccupancy_[c].size());
                hc = fnvMix(hc, &e, sizeof(e));
            }
        }
    };
    if (verify)
    {
        hashAll(hList0, hFlat0, hMove0, hApp0, hCell0);
        rep.stuckInCloud0 = stuckSeen;
        rep.tVerify += lap(tl);
    }
    else
    {
        lap(tl);
    }

    // 1. flush the magazines, select the blocks to empty
    dsmcArenaCompactPlan plan;
    arenaCompactFinishValid = false;
    rep.fastPath = flatValid ? 1 : 0;
    if (flatValid)
    {
        // mem22o: slots in use from the parcel pointers (parallel), no walk
        // over the free list; VMA protection against vm.max_map_count
        const long long maxMap = procMaxMapCount();
        rep.vmaLimit = maxMap/2;
        const char* why = "";
        const bool okPlan = dsmcParcel::arenaCompactPlanFast
        (
            retainFraction, plan,
            reinterpret_cast<const void* const*>(occupancyOrderedParcels_.cdata()),
            (long long)(occupancyOrderedParcels_.size()),
            rep.vmaBefore, rep.vmaLimit, verify, why
        );
        rep.tPlan = lap(tl);
        rep.vmaEst = plan.vmaEstDelta;
        rep.vmaDropped = plan.vmaDroppedBlocks;
        rep.vmaDroppedSeg = plan.vmaDroppedSegments;
        if (!okPlan)
        {
            rep.skip = why;
            rep.tTotal = std::chrono::duration<double>(steadyWallClock::now() - tAll).count();
            return;
        }
    }
    else
    {
        dsmcParcel::arenaCompactPlan(retainFraction, plan);
        rep.tPlan = lap(tl);
    }
    rep.blocksBefore = plan.blocksBefore;
    rep.mmapBlocks = plan.mmapBlocks;
    rep.freeBefore = plan.freeSlotsBefore;
    rep.inUse = plan.inUse;
    rep.retain = plan.retainSlots;
    rep.canRemove = plan.canRemove;
    rep.evacBlocks = plan.evacBlocks;
    rep.evacFullyFree = plan.evacFullyFree;
    rep.expected = plan.expectedParcels;

    if (plan.evacBlocks == 0)
    {
        rep.skip = "no block selected";
        rep.tTotal = std::chrono::duration<double>(steadyWallClock::now() - tAll).count();
        return;
    }
    // every slot in use must be a parcel of this cloud (after the flush)
    if (!flatValid && plan.inUse != (long long)(this->size()))
    {
        rep.skip = "arena in-use slots != cloud size";
        rep.tTotal = std::chrono::duration<double>(steadyWallClock::now() - tAll).count();
        return;
    }

    // 2. collect the parcels that live in the selected blocks (no change)
    std::vector<dsmcParcel*> olds;
    olds.reserve(size_t(plan.expectedParcels));
    if (flatValid)
    {
        #ifdef _OPENMP
        const int nT = omp_get_max_threads();
        #else
        const int nT = 1;
        #endif
        std::vector<std::vector<dsmcParcel*>> part(static_cast<size_t>(nT));
        #pragma omp parallel num_threads(nT)
        {
            #ifdef _OPENMP
            const int t = omp_get_thread_num();
            const int nt = omp_get_num_threads();
            #else
            const int t = 0, nt = 1;
            #endif
            const label n = occupancyOrderedParcels_.size();
            const label lo = label((static_cast<long long>(n)*t)/nt);
            const label hi = label((static_cast<long long>(n)*(t + 1))/nt);
            std::vector<dsmcParcel*>& mine = part[size_t(t)];
            for (label i = lo; i < hi; ++i)
            {
                dsmcParcel* p = occupancyOrderedParcels_[i];
                if (plan.find(p) >= 0)
                {
                    mine.push_back(p);
                }
            }
        }
        for (size_t t = 0; t < part.size(); ++t)
        {
            olds.insert(olds.end(), part[t].begin(), part[t].end());
        }
    }
    else
    {
        forAllIter(dsmcCloud, *this, iter)
        {
            dsmcParcel* p = &iter();
            if (plan.find(p) >= 0)
            {
                olds.push_back(p);
            }
        }
    }
    rep.found = (long long)olds.size();
    {
        long long ns = 0;
        for (size_t i = 0; i < olds.size(); ++i)
        {
            if (olds[i]->isStuck())
            {
                ++ns;
            }
        }
        rep.movedStuck = ns;
    }
    rep.tCollect = lap(tl);

    if (rep.found != plan.expectedParcels)
    {
        rep.skip = "parcels found in blocks != in-use slots of blocks";
        rep.tTotal = std::chrono::duration<double>(steadyWallClock::now() - tAll).count();
        return;
    }
    const long long nMove = rep.found;

    // 3. restrict the free list to the other blocks and take the targets
    std::vector<void*> targets(static_cast<size_t>(nMove));
    const bool okCommit =
        flatValid
      ? dsmcParcel::arenaCompactAssign(plan, nMove, targets.data())
      : dsmcParcel::arenaCompactCommit(plan, nMove, targets.data());
    if (!okCommit)
    {
        rep.skip = "not enough free slots outside the selected blocks";
        rep.tTotal = std::chrono::duration<double>(steadyWallClock::now() - tAll).count();
        return;
    }
    rep.tCommit = lap(tl);

    // 4. copy-construct on the targets (parallel; the old parcels stay
    //    untouched), then forward table old slot -> new parcel
    std::vector<dsmcParcel*> news(size_t(nMove), nullptr);
    #pragma omp parallel for schedule(static)
    for (long long i = 0; i < nMove; ++i)
    {
        news[size_t(i)] = ::new (targets[size_t(i)]) dsmcParcel(*olds[size_t(i)]);
    }
    std::vector<dsmcParcel*> fwd
    (
        size_t(plan.evacBlocks)*size_t(plan.blockParcels), nullptr
    );
    #pragma omp parallel for schedule(static)
    for (long long i = 0; i < nMove; ++i)
    {
        fwd[size_t(plan.find(olds[size_t(i)]))] = news[size_t(i)];
    }
    rep.tCopy = lap(tl);

    // 5. replace every old list node by the new one, in place (serial: the
    //    neighbour pointers of adjacent nodes are updated one after the other)
    for (long long i = 0; i < nMove; ++i)
    {
        DLListBase::link* oldL = olds[size_t(i)];
        DLListBase::link* newL = news[size_t(i)];
        this->DLListBase::replace(oldL, newL);
        // v1706 copies the end markers (first->prev_ == first, last->next_
        // == last) from the old node; re-point them to the new node
        if (newL->prev_ == oldL)
        {
            newL->prev_ = newL;
        }
        if (newL->next_ == oldL)
        {
            newL->next_ = newL;
        }
    }
    rep.tReplace = lap(tl);

    // 6. every holder of dsmcParcel*: strict where the holder is valid
    //    (an unresolved pointer would be a dangling one -> fatal), soft for
    //    stale-by-design holders
    long long nRemapped = 0, nUnresolved = 0;
    auto remapArray = [&](dsmcParcel** data, const label n, const bool strict)
    {
        long long rm = 0, un = 0;
        #pragma omp parallel for schedule(static) reduction(+:rm,un)
        for (label i = 0; i < n; ++i)
        {
            const long long k = plan.find(data[i]);
            if (k >= 0)
            {
                dsmcParcel* np = fwd[size_t(k)];
                if (np)
                {
                    data[i] = np;
                    ++rm;
                }
                else if (strict)
                {
                    ++un;
                }
            }
        }
        nRemapped += rm;
        nUnresolved += un;
    };
    remapArray
    (
        occupancyOrderedParcels_.data(), occupancyOrderedParcels_.size(),
        occupancyOrderedParcelsValid_
    );
    remapArray
    (
        moveOrderedParcels_.data(), moveOrderedParcels_.size(),
        moveOrderedParcelsValid_
    );
    remapArray
    (
        moveAppendedParcels_.data(), moveAppendedParcels_.size(),
        moveOrderedParcelsValid_
    );
    if (cellOccupancyMaterialized_)
    {
        long long rm = 0, un = 0;
        const label nC = cellOccupancy_.size();
        #pragma omp parallel for schedule(dynamic, 4096) reduction(+:rm,un)
        for (label c = 0; c < nC; ++c)
        {
            DynamicList<dsmcParcel*>& l = cellOccupancy_[c];
            for (label i = 0; i < l.size(); ++i)
            {
                const long long k = plan.find(l[i]);
                if (k >= 0)
                {
                    dsmcParcel* np = fwd[size_t(k)];
                    if (np)
                    {
                        l[i] = np;
                        ++rm;
                    }
                    else
                    {
                        ++un;
                    }
                }
            }
        }
        nRemapped += rm;
        nUnresolved += un;
    }
    else
    {
        // not materialised: contents are stale by design (materialize
        // clears every list first); drop them so that no stale pointer
        // into a block that is about to be unmapped survives
        const label nC = cellOccupancy_.size();
        #pragma omp parallel for schedule(static)
        for (label c = 0; c < nC; ++c)
        {
            cellOccupancy_[c].clear();
        }
    }
    if (nUnresolved > 0)
    {
        FatalErrorInFunction
            << "dsmcParcel arena compaction: " << int64Word(nUnresolved)
            << " valid holder pointers refer to a slot that is not a parcel "
            << "of the cloud list" << exit(FatalError);
    }
    rep.holdersRemapped = nRemapped;
    rep.tRemap = lap(tl);

    // 7. destroy the old parcels (frees tracked_/stuck_), then give their
    //    slots back; the following arenaTrim returns the emptied blocks
    #pragma omp parallel for schedule(static)
    for (long long i = 0; i < nMove; ++i)
    {
        olds[size_t(i)]->~dsmcParcel();
    }
    bool finOk = true;
    if (flatValid)
    {
        // the emptied blocks are unmapped as a whole: their slots are not
        // given back one by one
        rep.tRelease = lap(tl);
        Foam::dsmcArenaStats fst;
        const bool okFin = dsmcParcel::arenaCompactFinish(plan, nMove, fst, verify);
        rep.tFinish = lap(tl);
        rep.freeAfter = fst.freeSlotsAfter;
        finOk = okFin;
        fst.wall = 0.0;     // reported as tFinish
        arenaCompactFinishStats = fst;
        arenaCompactFinishValid = true;
    }
    else
    {
        dsmcParcel::arenaCompactRelease
        (
            reinterpret_cast<void* const*>(olds.data()), nMove
        );
        rep.tRelease = lap(tl);
    }
    rep.moved = nMove;
    rep.stuckArenaAfter = dsmcParcel::stuckArenaInUse();
    rep.rssAfterCompactKiB = procRssKiB();

    if (verify)
    {
        std::uint64_t hList1, hFlat1, hMove1, hApp1, hCell1;
        hashAll(hList1, hFlat1, hMove1, hApp1, hCell1);
        rep.stuckInCloud1 = stuckSeen;
        if (cellValid)
        {
            // full check of the materialised per-cell table: every pointer
            // must be a live parcel of the cloud list and sit in its cell
            std::vector<std::uintptr_t> live;
            live.reserve(size_t(this->size()));
            forAllConstIter(dsmcCloud, *this, iter)
            {
                live.push_back(reinterpret_cast<std::uintptr_t>(&iter()));
            }
            std::sort(live.begin(), live.end());
            long long chk = 0, bad = 0;
            const label nC = cellOccupancy_.size();
            #pragma omp parallel for schedule(dynamic, 4096) reduction(+:chk,bad)
            for (label c = 0; c < nC; ++c)
            {
                const DynamicList<dsmcParcel*>& l = cellOccupancy_[c];
                for (label i = 0; i < l.size(); ++i)
                {
                    ++chk;
                    const std::uintptr_t a =
                        reinterpret_cast<std::uintptr_t>(l[i]);
                    if
                    (
                        !std::binary_search(live.begin(), live.end(), a)
                     || l[i]->cell() != c
                    )
                    {
                        ++bad;
                    }
                }
            }
            if (chk != (long long)(this->size()))
            {
                ++bad;      // the table must hold every parcel exactly once
            }
            rep.cellChecked = chk;
            rep.cellBad = bad;
            if (bad)
            {
                ++arenaCompactVerifyFails;
            }
        }
        rep.verifyDone = 1;
        rep.verifyListOk = (hList0 == hList1) ? 1 : 0;
        rep.verifyHoldersOk =
            (hFlat0 == hFlat1 && hMove0 == hMove1 && hApp0 == hApp1 && hCell0 == hCell1 && finOk)
          ? 1 : 0;
        if (!rep.verifyListOk || !rep.verifyHoldersOk)
        {
            ++arenaCompactVerifyFails;
        }
        rep.tVerify += lap(tl);
    }

    rep.ran = true;
    rep.tTotal =
        std::chrono::duration<double>(steadyWallClock::now() - tAll).count();
    ++arenaCompactCalls;
    arenaCompactMovedTotal += nMove;
    arenaCompactWallTotal += rep.tTotal - rep.tVerify;
}


// batchcompact 27.7 ----------------------------------------------------
//
// Compaction of the parcel arena between the rounds of the batched DLB
// migration (migrateParticlesBatched).  It is the post-rebalance compaction
// above (same arena plan, same copy / list replace / remap / finish steps,
// same verification) run at a point where a net-sender rank already holds
// the slots of the parcels it has sent and deleted in the earlier rounds.
//
// Live holders of dsmcParcel* at this point: the cloud list and the spans
// handed in (the sender's new ordered view 'kept' and the not yet deleted
// tail of every per-destination staging list); their union is exactly the
// cloud, which is checked (span elements == cloud size, arena slots in use
// == span elements).  Every other holder (moveOrderedParcels_,
// moveAppendedParcels_, occupancyOrderedParcels_, cellOccupancy_) was
// invalidated by the first deleteParticle of the migration (flags false,
// contents stale) and is replaced by the migration tail
// (takeMoveOrderedParcels / clearMoveOrderedParcels, then
// buildCellOccupancy) before anybody reads it; the function refuses to run
// if one of them is still flagged current.  No MPI call, no collective: the
// decision and the work are local to the rank (all sends and receives of the
// round are complete, no buffer refers to a parcel).
bool Foam::dsmcCloud::arenaBatchCompactEnabled() const
{
    return arenaBatchOn;
}

bool Foam::dsmcCloud::arenaBatchCompactTrigger
(
    const long long remainingIncoming
) const
{
    if (!arenaBatchOn)
    {
        return false;
    }
    const long long cap = dsmcParcel::arenaSlotCapacity();
    if (cap <= 0)
    {
        return false;
    }
    // free slots beyond the reserve that the compaction keeps anyway: the
    // retain fraction of the slots in use plus the parcels that the rounds
    // still to come will receive.  Only what exceeds one block, the absolute
    // floor and the configured fraction of the arena is worth an event.
    const long long freeSlots = dsmcParcel::arenaFreeSlotsApprox();
    const long long inUse = cap - freeSlots;
    const long long reserve =
        (long long)std::ceil(arenaTrimRetain*double(inUse)) + remainingIncoming;
    const long long excess = freeSlots - reserve;
    const long long blockSlots =
        dsmcParcel::arenaBlockBytes()/(long long)sizeof(dsmcParcel);
    return
        excess >= blockSlots
     && excess >= arenaBatchMinFreeSlots
     && double(excess) >= arenaBatchMinFreeFraction*double(cap);
}

bool Foam::dsmcCloud::compactParcelArenaBatch
(
    const std::vector<dsmcParcelSpan>& spans,
    const long long remainingIncoming,
    const int round,
    const int nRounds,
    double& wall,
    long long& moved,
    long long& bytesReturned
)
{
    const bool verify = arenaCompactVerify;
    dsmcCompactRep rep;
    wall = 0.0;
    moved = 0;
    bytesReturned = 0;
    const steadyWallClock::time_point tAll = steadyWallClock::now();
    auto lap = [](steadyWallClock::time_point& t)
    {
        const steadyWallClock::time_point n = steadyWallClock::now();
        const double d = std::chrono::duration<double>(n - t).count();
        t = n;
        return d;
    };
    steadyWallClock::time_point tl = tAll;
    long long spanElems = 0;
    for (size_t k = 0; k < spans.size(); ++k)
    {
        spanElems += spans[k].n;
    }
    long long blocksAfter = 0;
    long long vmaAfter = 0;
    long long rssAfterKiB = 0;
    bool didRun = false;
    const int rank = replicatedMeshActive() ? int(replicatedMesh().myRank()) : 0;
    const int step = int(mesh_.time().timeIndex());

    auto report = [&]()
    {
        rep.tTotal =
            std::chrono::duration<double>(steadyWallClock::now() - tAll).count();
        wall = rep.tTotal;
        std::fprintf
        (
            stderr,
            "ARENA-COMPACT-BATCH rank=%d step=%d round=%d nRounds=%d ran=%d skip=%s"
            " cloud=%lld spanElems=%lld remainingIncoming=%lld"
            " blocksBefore=%lld mmapBlocks=%lld freeBefore=%lld inUse=%lld"
            " retain=%lld canRemove=%lld evacBlocks=%lld evacFullyFree=%lld"
            " expectedParcels=%lld foundParcels=%lld moved=%lld"
            " blocksAfter=%lld freeAfter=%lld trimmedBlocks=%lld bytesReturned=%lld"
            " vmaBefore=%lld vmaAfter=%lld vmaDropped=%lld"
            " tPlan=%.4f tCollect=%.4f tCommit=%.4f tCopy=%.4f tReplace=%.4f"
            " tRemap=%.4f tRelease=%.4f tFinish=%.4f tVerify=%.4f tTotal=%.4f"
            " rssBeforeKiB=%lld rssAfterKiB=%lld holdersRemapped=%lld"
            " verify=%d listOk=%d holdersOk=%d\n",
            rank, step, round, nRounds, rep.ran ? 1 : 0, rep.skip,
            (long long)this->size(), spanElems, remainingIncoming,
            rep.blocksBefore, rep.mmapBlocks, rep.freeBefore, rep.inUse,
            rep.retain, rep.canRemove, rep.evacBlocks, rep.evacFullyFree,
            rep.expected, rep.found, rep.moved,
            blocksAfter, rep.freeAfter, bytesReturned/dsmcParcel::arenaBlockBytes(),
            bytesReturned, rep.vmaBefore, vmaAfter, rep.vmaDropped,
            rep.tPlan, rep.tCollect, rep.tCommit, rep.tCopy, rep.tReplace,
            rep.tRemap, rep.tRelease, rep.tFinish, rep.tVerify, rep.tTotal,
            rep.rssBeforeKiB, rssAfterKiB, rep.holdersRemapped,
            rep.verifyDone, rep.verifyListOk, rep.verifyHoldersOk
        );
        std::fflush(stderr);
    };

    #ifdef _OPENMP
    if (omp_in_parallel())
    {
        rep.skip = "inside parallel region";
        report();
        return false;
    }
    #endif
    if (replicatedMeshActive() && replicatedMesh_->asyncMigrationPending())
    {
        rep.skip = "async migration pending";
        report();
        return false;
    }
    if
    (
        moveOrderedParcelsValid_
     || occupancyOrderedParcelsValid_
     || cellOccupancyMaterialized_
    )
    {
        rep.skip = "a cached parcel view is still current";
        report();
        return false;
    }
    if (spanElems != (long long)(this->size()))
    {
        rep.skip = "span elements != cloud size";
        report();
        return false;
    }

    rep.vmaBefore = procVmaCount();
    rep.rssBeforeKiB = procRssKiB();

    // optional equivalence check: order-sensitive content hash of the cloud
    // list and of every span, before and after (the pointers change, the
    // parcel contents and the order must not)
    std::uint64_t hList0 = 0;
    std::vector<std::uint64_t> hSpan0(spans.size(), 0ULL);
    auto hashAll = [&](std::uint64_t& hl, std::vector<std::uint64_t>& hs)
    {
        hl = 1469598103934665603ULL;
        forAllConstIter(dsmcCloud, *this, iter)
        {
            const std::uint64_t e = parcelHash(iter());
            hl = fnvMix(hl, &e, sizeof(e));
        }
        for (size_t k = 0; k < spans.size(); ++k)
        {
            hs[k] =
                pointerSeqHash
                (
                    reinterpret_cast<Foam::dsmcParcel* const*>(spans[k].data),
                    Foam::label(spans[k].n)
                );
        }
    };
    if (verify)
    {
        hashAll(hList0, hSpan0);
        // the spans must be exactly the set of parcels of the list
        std::vector<std::uintptr_t> live;
        live.reserve(size_t(this->size()));
        forAllConstIter(dsmcCloud, *this, iter)
        {
            live.push_back(reinterpret_cast<std::uintptr_t>(&iter()));
        }
        std::sort(live.begin(), live.end());
        long long notInList = 0;
        for (size_t k = 0; k < spans.size(); ++k)
        {
            const std::uintptr_t* pp =
                reinterpret_cast<const std::uintptr_t*>(spans[k].data);
            #pragma omp parallel for schedule(static) reduction(+:notInList)
            for (long long i = 0; i < spans[k].n; ++i)
            {
                if (!std::binary_search(live.begin(), live.end(), pp[i]))
                {
                    ++notInList;
                }
            }
        }
        if (notInList)
        {
            FatalErrorInFunction
                << "batch compaction verify: " << int64Word(notInList)
                << " span pointers are not parcels of the cloud list"
                << exit(FatalError);
        }
        rep.tVerify += lap(tl);
    }
    else
    {
        lap(tl);
    }

    // 1. flush the magazines, select the blocks to empty (sparsest first,
    //    bounded by the free slots beyond what the later rounds fill and by
    //    the parcels the selected blocks may hold)
    dsmcArenaCompactPlan plan;
    const long long maxMap = procMaxMapCount();
    rep.vmaLimit = maxMap/2;
    const char* why = "";
    const bool okPlan = dsmcParcel::arenaCompactPlanFastSpans
    (
        arenaTrimRetain, remainingIncoming, arenaBatchMaxMoveParcels, plan,
        spans.data(), int(spans.size()), rep.vmaBefore, rep.vmaLimit, verify, why
    );
    rep.tPlan = lap(tl);
    rep.vmaEst = plan.vmaEstDelta;
    rep.vmaDropped = plan.vmaDroppedBlocks;
    rep.blocksBefore = plan.blocksBefore;
    rep.mmapBlocks = plan.mmapBlocks;
    rep.freeBefore = plan.freeSlotsBefore;
    rep.inUse = plan.inUse;
    rep.retain = plan.retainSlots;
    rep.canRemove = plan.canRemove;
    rep.evacBlocks = plan.evacBlocks;
    rep.evacFullyFree = plan.evacFullyFree;
    rep.expected = plan.expectedParcels;
    blocksAfter = plan.blocksBefore;
    rep.freeAfter = plan.freeSlotsBefore;
    if (!okPlan)
    {
        rep.skip = why;
        report();
        return false;
    }
    if (plan.evacBlocks == 0)
    {
        rep.skip = "no block selected";
        report();
        return false;
    }

    // 2. collect the parcels that live in the selected blocks (no change)
    std::vector<dsmcParcel*> olds;
    olds.reserve(size_t(plan.expectedParcels));
    {
        #ifdef _OPENMP
        const int nT = omp_get_max_threads();
        #else
        const int nT = 1;
        #endif
        std::vector<std::vector<dsmcParcel*>> part(static_cast<size_t>(nT));
        #pragma omp parallel num_threads(nT)
        {
            #ifdef _OPENMP
            const int t = omp_get_thread_num();
            #else
            const int t = 0;
            #endif
            std::vector<dsmcParcel*>& mine = part[size_t(t)];
            for (size_t k = 0; k < spans.size(); ++k)
            {
                dsmcParcel* const* ptrs =
                    reinterpret_cast<dsmcParcel* const*>(spans[k].data);
                const long long ns = spans[k].n;
                #pragma omp for schedule(static) nowait
                for (long long i = 0; i < ns; ++i)
                {
                    dsmcParcel* p = ptrs[i];
                    if (plan.find(p) >= 0)
                    {
                        mine.push_back(p);
                    }
                }
            }
        }
        for (size_t t = 0; t < part.size(); ++t)
        {
            olds.insert(olds.end(), part[t].begin(), part[t].end());
        }
    }
    rep.found = (long long)olds.size();
    {
        long long ns = 0;
        for (size_t i = 0; i < olds.size(); ++i)
        {
            if (olds[i]->isStuck())
            {
                ++ns;
            }
        }
        rep.movedStuck = ns;
    }
    rep.tCollect = lap(tl);
    if (rep.found != plan.expectedParcels)
    {
        rep.skip = "parcels found in blocks != in-use slots of blocks";
        report();
        return false;
    }
    const long long nMove = rep.found;

    // 3. take the target slots (free slots of the blocks that stay)
    std::vector<void*> targets(static_cast<size_t>(nMove));
    if (!dsmcParcel::arenaCompactAssign(plan, nMove, targets.data()))
    {
        rep.skip = "not enough free slots outside the selected blocks";
        report();
        return false;
    }
    rep.tCommit = lap(tl);

    // 4. copy-construct on the targets (parallel; the old parcels stay
    //    untouched), then forward table old slot -> new parcel
    std::vector<dsmcParcel*> news(size_t(nMove), nullptr);
    #pragma omp parallel for schedule(static)
    for (long long i = 0; i < nMove; ++i)
    {
        news[size_t(i)] = ::new (targets[size_t(i)]) dsmcParcel(*olds[size_t(i)]);
    }
    std::vector<dsmcParcel*> fwd
    (
        size_t(plan.evacBlocks)*size_t(plan.blockParcels), nullptr
    );
    #pragma omp parallel for schedule(static)
    for (long long i = 0; i < nMove; ++i)
    {
        fwd[size_t(plan.find(olds[size_t(i)]))] = news[size_t(i)];
    }
    rep.tCopy = lap(tl);

    // 5. replace every old list node by the new one, in place (serial)
    for (long long i = 0; i < nMove; ++i)
    {
        DLListBase::link* oldL = olds[size_t(i)];
        DLListBase::link* newL = news[size_t(i)];
        this->DLListBase::replace(oldL, newL);
        if (newL->prev_ == oldL)
        {
            newL->prev_ = newL;
        }
        if (newL->next_ == oldL)
        {
            newL->next_ = newL;
        }
    }
    rep.tReplace = lap(tl);

    // 6. remap every live holder (the spans): strict, an unresolved
    //    pointer would dangle
    long long nRemapped = 0, nUnresolved = 0;
    for (size_t k = 0; k < spans.size(); ++k)
    {
        dsmcParcel** data =
            const_cast<dsmcParcel**>
            (
                reinterpret_cast<dsmcParcel* const*>(spans[k].data)
            );
        const long long ns = spans[k].n;
        long long rm = 0, un = 0;
        #pragma omp parallel for schedule(static) reduction(+:rm,un)
        for (long long i = 0; i < ns; ++i)
        {
            const long long q = plan.find(data[i]);
            if (q >= 0)
            {
                dsmcParcel* np = fwd[size_t(q)];
                if (np)
                {
                    data[i] = np;
                    ++rm;
                }
                else
                {
                    ++un;
                }
            }
        }
        nRemapped += rm;
        nUnresolved += un;
    }
    if (nUnresolved > 0)
    {
        FatalErrorInFunction
            << "dsmcParcel arena batch compaction: " << int64Word(nUnresolved)
            << " live pointers refer to a slot that is not a parcel "
            << "of the cloud list" << exit(FatalError);
    }
    rep.holdersRemapped = nRemapped;
    rep.tRemap = lap(tl);

    // 7. destroy the old parcels (frees tracked_/stuck_), then rebuild the
    //    free list and unmap the emptied blocks
    #pragma omp parallel for schedule(static)
    for (long long i = 0; i < nMove; ++i)
    {
        olds[size_t(i)]->~dsmcParcel();
    }
    rep.tRelease = lap(tl);
    Foam::dsmcArenaStats fst;
    const bool okFin = dsmcParcel::arenaCompactFinish(plan, nMove, fst, verify);
    rep.tFinish = lap(tl);
    rep.freeAfter = fst.freeSlotsAfter;
    blocksAfter = fst.blocks - fst.trimmedBlocks;
    bytesReturned = fst.trimmedBlocks*dsmcParcel::arenaBlockBytes();
    rep.moved = nMove;
    moved = nMove;
    rssAfterKiB = procRssKiB();
    vmaAfter = procVmaCount();

    if (verify)
    {
        std::uint64_t hList1 = 0;
        std::vector<std::uint64_t> hSpan1(spans.size(), 0ULL);
        hashAll(hList1, hSpan1);
        rep.verifyDone = 1;
        rep.verifyListOk = (hList0 == hList1) ? 1 : 0;
        bool spansOk = okFin;
        for (size_t k = 0; k < spans.size(); ++k)
        {
            if (hSpan0[k] != hSpan1[k])
            {
                spansOk = false;
            }
        }
        rep.verifyHoldersOk = spansOk ? 1 : 0;
        if (!rep.verifyListOk || !rep.verifyHoldersOk)
        {
            ++arenaCompactVerifyFails;
            FatalErrorInFunction
                << "batch compaction verify failed: list hash "
                << (rep.verifyListOk ? "ok" : "DIFFERS") << ", holders "
                << (rep.verifyHoldersOk ? "ok" : "DIFFER") << " (round "
                << round << ")" << exit(FatalError);
        }
        rep.tVerify += lap(tl);
    }

    rep.ran = true;
    didRun = true;
    ++arenaCompactCalls;
    arenaCompactMovedTotal += nMove;
    report();
    return didRun;
}


void Foam::dsmcCloud::relocateStuckParcels()
{
    forAllIter(dsmcCloud, *this, iter)
    {
        if (iter().isStuck())
        {
            bool success = iter().relocateStuckParcel(mesh_);
            if (!success)
            {
                FatalErrorInFunction
                    << "Could not relocate stuck parcel!"
                    << exit(FatalError);
            }
        }
    }
}


void Foam::dsmcCloud::noteOwnedCellsChanged(const labelList& ownedAscending)
{
    if (!ownedOccupancyCounts_)
    {
        return;
    }

    occupancyOwnedIndex_.build(ownedAscending, mesh_.nCells());
    ++occupancyOwnedGeneration_;
}


void Foam::dsmcCloud::buildCellOccupancyFromScratch()
{
    // mem24 S2b: drop the legacy table; buildCellOccupancy() sizes it again
    // only if the serial path (or a materialisation) needs it
    cellOccupancy_.clear();

    if (!ownedCollisionArrays_)
    {
        nCandidatesPerCell_.setSize(mesh_.nCells(), 0);
    }

    buildCellOccupancy();
    relocateStuckParcels();
}


void Foam::dsmcCloud::buildCollisionSelectionRemainderFromScratch()
{
    collisionRemainderOwned_ = false;
    ownedCellIndex_.clear();
    collisionSelectionRemainder_.clear();
    collisionSelectionRemainder_.setSize(mesh_.nCells());

    // Initialise the collision selection remainder to a random value between 0
    // and 1.  (cloudarrays 3c: all nCells values are drawn, in cell order,
    // exactly as before, so that the random stream is unchanged; the owned
    // array keeps the owned subset below.)
    forAll(collisionSelectionRemainder_, cO)
    {
        collisionSelectionRemainder_[cO] = rndGen_.sample01<scalar>();
    }

    // when the replicated mesh already knows the owned cells (filtered read /
    // in-solver fill paths) compact now; otherwise its initialize() does it
    adoptOwnedCollisionRemainder(false);
}


bool Foam::dsmcCloud::ownedCollisionArraysSupported(const bool log)
{
    const char* why = nullptr;
    const dictionary& cd = mesh_.time().controlDict();

    if (!ownedCollisionArrays_)
    {
        why = "cloudOwnedCollisionArrays false";
    }
    else if (!replicatedMeshActive())
    {
        why = "replicated mesh not active (single rank or off)";
    }
    else if
    (
        !cd.lookupOrDefault<bool>("replicatedMeshCollisionStateMigrate", true)
    )
    {
        // the owned remainder of a newly owned cell can only come from the
        // old owner (27.3); without the migration there is no value for it
        why = "replicatedMeshCollisionStateMigrate false";
    }
    else if (replicatedMesh_->migrateInterval() != 1)
    {
        why = "replicatedMeshMigrateInterval != 1 (parcels may sit in "
              "non-owned cells at collision time)";
    }
    else if
    (
        cd.lookupOrDefault<bool>("replicatedMeshCollisionUseActiveCells", false)
    )
    {
        why = "replicatedMeshCollisionUseActiveCells true (collides "
              "non-owned cells)";
    }
    else if (replicatedMesh_->offloadEnabled())
    {
        why = "collision offload enabled";
    }

    if (log && why)
    {
        Info<< "Replicated mesh: owned collision remainder OFF (" << why
            << "); full-mesh storage" << endl;
    }

    return why == nullptr;
}


void Foam::dsmcCloud::adoptOwnedCollisionRemainder(const bool log)
{
    if (collisionRemainderOwned_)
    {
        // an owner change goes through setOwnedCollisionRemainder()
        return;
    }

    if (!ownedCollisionArraysSupported(log))
    {
        return;
    }

    const labelList& owned = replicatedMesh_->myCells();
    const label nCells = mesh_.nCells();

    if (collisionSelectionRemainder_.size() != nCells)
    {
        // not built yet: buildCollisionSelectionRemainderFromScratch()
        // calls this again after the full array exists
        return;
    }

    scalarField compact(owned.size());
    forAll(owned, i)
    {
        compact[i] = collisionSelectionRemainder_[owned[i]];
    }
    collisionSelectionRemainder_.transfer(compact);
    ownedCellIndex_.build(owned, nCells);
    collisionRemainderOwned_ = true;

    Info<< "Replicated mesh: owned collision remainder ON ("
        << owned.size() << " of " << nCells << " cells on this rank, "
        << "index " << ownedCellIndex_.bytes()/1024 << " KiB)" << endl;
}


void Foam::dsmcCloud::setOwnedCollisionRemainder
(
    const labelList& ownedAscending,
    const scalarField& values
)
{
    if (!collisionRemainderOwned_ || values.size() != ownedAscending.size())
    {
        FatalErrorInFunction
            << "setOwnedCollisionRemainder: owned mode "
            << collisionRemainderOwned_ << ", " << values.size()
            << " values for " << ownedAscending.size() << " cells"
            << exit(FatalError);
    }

    collisionSelectionRemainder_ = values;
    ownedCellIndex_.build(ownedAscending, mesh_.nCells());
}


void Foam::dsmcCloud::resetBoundaries()
{
    boundaryMeas_.reset();
    boundaries_.setNewConfig();
}


void Foam::dsmcCloud::resetMeasurementTools()
{
    refreshTrackerUsage();
    trackingInfo_.reset();
    fields_.resetFields();

    cellMeas_.reset();
}


void Foam::dsmcCloud::refreshTrackerUsage()
{
    trackerActive_ = false;

    const List< autoPtr<dsmcField> >& configuredFields = fields_.fields();

    forAll(configuredFields, fieldI)
    {
        if (configuredFields[fieldI].valid())
        {
            const word fieldType(configuredFields[fieldI]->type());

            if (fieldType == "dsmcFluxSurface")
            {
                trackerActive_ = true;
                break;
            }
        }
    }

    // memory_opt.md 22b.B: the face-flux arrays exist only while a
    // dsmcFluxSurface field needs them (no-op with
    // dsmcFaceTrackerAlwaysAllocate true)
    trackingInfo_.setActive(trackerActive_);
}


void Foam::dsmcCloud::allocateElectronLists()
{
    const label nCells = mesh_.nCells();

    if (rhoNMeanElectron_.size() == nCells)
    {
        return;
    }

    rhoNMeanElectron_.setSize(nCells, 0.0);
    rhoMMeanElectron_.setSize(nCells, 0.0);
    rhoMMean_.setSize(nCells, 0.0);
    momentumMeanElectron_.setSize(nCells, vector::zero);
    momentumMean_.setSize(nCells, vector::zero);
    linearKEMeanElectron_.setSize(nCells, 0.0);
    electronTemperature_.setSize(nCells, 0.0);
    cellVelocity_.setSize(nCells, vector::zero);
}


void Foam::dsmcCloud::removeElectrons()
{
    allocateElectronLists();

    forAll(cellOccupancy_, c)
    {
        const DynamicList<dsmcParcel*>& molsInCell = cellOccupancy_[c];

        forAll(molsInCell, mIC)
        {
            dsmcParcel* p = molsInCell[mIC];

            const dsmcParcel::constantProperties& constProp =
                constProps(p->typeId());

            const label& charge = constProp.charge();

            const scalar& RWF = coordSystem().RWF(c);

            const scalar mass = constProps(p->typeId()).mass();

            momentumMean_[c] += mass*RWF*p->U();
            rhoMMean_[c] += mass*RWF;

            if (charge == -1)
            {
                rhoNMeanElectron_[c] += 1.0*RWF;
                rhoMMeanElectron_[c] += mass*RWF;
                momentumMeanElectron_[c] += mass*RWF*p->U();
                linearKEMeanElectron_[c] += mass*RWF*(p->U() & p->U());

                //- found an electron
                deleteParticle(*p);
            }
        }
    }
}


void Foam::dsmcCloud::addElectrons()
{
    allocateElectronLists();

    label electronTypeId = -1;

    //- find electron typeId
    forAll(constProps_, cP)
    {
        const label& particleCharge = constProps_[cP].charge();

        if (particleCharge == -1)
        {
            electronTypeId = cP;
            break;
        }
    }

    forAll(cellOccupancy_, c)
    {
        if (rhoMMeanElectron_[c] > VSMALL)
        {
            scalar V = mesh_.cellVolumes()[c];

            scalar rhoMMeanElectron = rhoMMeanElectron_[c]*nParticles(c)/V;
            scalar rhoNMeanElectron = rhoNMeanElectron_[c]*nParticles(c)/V;
            vector UElectron = momentumMeanElectron_[c] /(rhoMMeanElectron*V);
            scalar linearKEMeanElectron =
		            (0.5*linearKEMeanElectron_[c]*nParticles(c))/V;

            electronTemperature_[c] = 2.0/(3.0*physicoChemical::k.value()
                * rhoNMeanElectron)*(linearKEMeanElectron
                - 0.5*rhoMMeanElectron
                * (UElectron & UElectron));
        }

        const DynamicList<dsmcParcel*>& molsInCell = cellOccupancy_[c];

        forAll(molsInCell, mIC)
        {
            dsmcParcel* p = molsInCell[mIC];

            const dsmcParcel::constantProperties& constProp =
                constProps(p->typeId());

            label charge = constProp.charge();

            if (charge == 1)
            {
                const label& cellI = p->cell();

                //- found an ion, add an electron here

                //- electron temperature will be zero if there have been no
                //  electrons in the cell during the simulation

                if (electronTemperature_[cellI] < SMALL)
                {
                    electronTemperature_[cellI] = 6000.0;
                }
                if (electronTemperature_[cellI] > 8.0e4)
                {
                    electronTemperature_[cellI] = 30000.0;
                }

                vector electronVelocity = equipartitionLinearVelocity
                    (
                        electronTemperature_[cellI],
                        constProps_[electronTypeId].mass()
                    );

                if (rhoMMean_[cellI] > VSMALL)
                {
                    cellVelocity_[cellI] = momentumMean_[cellI]
                        /rhoMMean_[cellI];
                }

                labelList vibLevel;

                electronVelocity += cellVelocity_[cellI];

                addNewParcel
                (
                    p->position(),
                    electronVelocity,
                    p->RWF(),
                    0.0,
                    0,
                    p->cell(),
                    p->tetFace(),
                    p->tetPt(),
                    electronTypeId,
                    -1,
                    0,
                    vibLevel
                );
            }
        }
    }
}


Foam::label Foam::dsmcCloud::pickFromCandidateList
(
    DynamicList<label>& candidatesInCell
)
{
    label entry = -1;
    label size = candidatesInCell.size();

    if (size > 0)
    {
        // choose a random number between 0 and the size of the candidateList
        //label randomIndex = rndGen_.position<label>(0, size - 1); OLD
        label randomIndex = randomLabel(0, size-1);
        entry = candidatesInCell[randomIndex];

        // build a new list without the chosen entry
        DynamicList<label> newCandidates(0);

        forAll(candidatesInCell, i)
        {
            if (i != randomIndex)
            {
                newCandidates.append(candidatesInCell[i]);
            }
        }

        // transfer the new list
        candidatesInCell.transfer(newCandidates);
        candidatesInCell.shrink();
    }

    return entry;
}

void Foam::dsmcCloud::updateCandidateSubList
(
    const label& candidate,
    DynamicList<label>& candidatesInSubCell
)
{
    label newIndex = findIndex(candidatesInSubCell, candidate);

    DynamicList<label> newCandidates(0);

    forAll(candidatesInSubCell, i)
    {
        if (i != newIndex)
        {
            newCandidates.append(candidatesInSubCell[i]);
        }
    }

    // transfer the new list
    candidatesInSubCell.transfer(newCandidates);
    candidatesInSubCell.shrink();

//     Info <<  " list (after) " << candidatesInSubCell << endl;
}


Foam::label Foam::dsmcCloud::pickFromCandidateSubList
(
    DynamicList<label>& candidatesInCell,
    DynamicList<label>& candidatesInSubCell
)
{
//     Info << " list (before) " << candidatesInCell << endl;
//     Info << " sub list (before) " << candidatesInSubCell << endl;


    label entry = -1;
    label subCellSize = candidatesInSubCell.size();

    if (subCellSize > 0)
    {
        //label randomIndex = rndGen_.position<label>(0, subCellSize - 1); OLD
        label randomIndex = randomLabel(0, subCellSize-1);
        entry = candidatesInSubCell[randomIndex];

//         Info<< "random index: " << randomIndex <<" entry "
//             << entry << endl;

        DynamicList<label> newSubCellList(0);

        forAll(candidatesInSubCell, i)
        {
            if (i != randomIndex)
            {
                newSubCellList.append(candidatesInSubCell[i]);
            }
        }

        candidatesInSubCell.transfer(newSubCellList);
        candidatesInSubCell.shrink();

//         Info <<  " sub list (after) " << candidatesInSubCell << endl;

        label newIndex = findIndex(candidatesInCell, entry);

        DynamicList<label> newList(0);

        forAll(candidatesInCell, i)
        {
            if (i != newIndex)
            {
                newList.append(candidatesInCell[i]);
            }
        }

        candidatesInCell.transfer(newList);
        candidatesInCell.shrink();

//         Info <<  " list (after) " << candidatesInCell << endl;
    }

    return entry;
}

void Foam::dsmcCloud::collisions()
{
    collisionPartnerSelectionModel_->collide();
}


void Foam::dsmcCloud::invalidateParcelTraversalCaches()
{
    // Keep the current arrays alive until the next explicit rebuild. Reaction
    // and split models can add parcels inside the OpenMP collision loop while
    // other threads are still reading the current-step occupancy snapshot.
    moveOrderedParcelsValid_ = false;
    moveAppendedParcels_.clear();
    occupancyParcelsComplete_ = false;
    occupancyOrderedParcelsValid_ = false;
    cellOccupancyMaterialized_ = false;
}


void Foam::dsmcCloud::addParticle(dsmcParcel* pPtr)
{
    Cloud<dsmcParcel>::addParticle(pPtr);

    if (moveOrderedParcelsValid_ || (unifyMoveOccupancyView_ && occupancyParcelsComplete_))
    {
        moveAppendedParcels_.append(pPtr);
        occupancyOrderedParcelsValid_ = false;
        cellOccupancyMaterialized_ = false;
    }
    else if (!moveAppendCaptureActive_)
    {
        invalidateParcelTraversalCaches();
    }
    else
    {
        occupancyOrderedParcelsValid_ = false;
        cellOccupancyMaterialized_ = false;
    }
}


void Foam::dsmcCloud::deleteParticle(dsmcParcel& p)
{
    Cloud<dsmcParcel>::deleteParticle(p);
    invalidateParcelTraversalCaches();
}


void Foam::dsmcCloud::addNewParcel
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
)
{
    if
    (
        replicatedMeshActive()
     && cellI >= 0
     && cellI < replicatedMesh().cellOwner().size()
     && replicatedMesh().cellOwner()[cellI] != replicatedMesh().myRank()
    )
    {
        return;
    }

    dsmcParcel* pPtr = new dsmcParcel
    (
        mesh_,
        position,
        U,
        RWF,
        ERot,
        ELevel,
        cellI,
        tetFaceI,
        tetPtI,
        typeId,
        newParcel,
        classification,
        vibLevel
    );

    // parcels that have been freshly injected on boundary patch faces should
    // be tracked as having crossed that boundary patch face in the time step
    // in which they have been inserted. This is justified as the trackFraction
    // is initialized to a random value in the interval [0, 1] (cf.
    // dsmcParcel::move newParcel handling).
    if (newParcel != -1 && trackerActive())
    {
        tracker().trackFaceTransition(typeId, U, RWF, tetFaceI);
    }

    porousMeas().additionInteraction(*pPtr, newParcel);

    #ifdef _OPENMP
    if (openmpEnabled_ && openmpMoveEnabled_ && omp_in_parallel())
    {
        #pragma omp critical(dsmcAddParticle)
        {
            addParticle(pPtr);
        }

        return;
    }
    #endif

    addParticle(pPtr);
}


void Foam::dsmcCloud::addNewStuckParcel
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
    const scalarField& wallTemperature,
    const vectorField& wallVectors
)
{
    if
    (
        replicatedMeshActive()
     && cellI >= 0
     && cellI < replicatedMesh().cellOwner().size()
     && replicatedMesh().cellOwner()[cellI] != replicatedMesh().myRank()
    )
    {
        return;
    }

    dsmcParcel* pPtr = new dsmcParcel
    (
        mesh_,
        position,
        U,
        RWF,
        ERot,
        ELevel,
        cellI,
        tetFaceI,
        tetPtI,
        typeId,
        newParcel,
        classification,
        vibLevel
    );

    // set parcel stuck
    dsmcParcel& p = *pPtr;
    p.setStuck();
    p.stuck().wallTemperature() = wallTemperature;
    p.stuck().wallVectors() = wallVectors;

    porousMeas().additionInteraction(p, newParcel);

    #ifdef _OPENMP
    if (openmpEnabled_ && openmpMoveEnabled_ && omp_in_parallel())
    {
        #pragma omp critical(dsmcAddParticle)
        {
            addParticle(pPtr);
        }

        return;
    }
    #endif

    addParticle(pPtr);
}


Foam::scalar Foam::dsmcCloud::energyRatio
(
    scalar ChiA,
    scalar ChiB
)
{
    scalar ChiAMinusOne = ChiA - 1;

    scalar ChiBMinusOne = ChiB - 1;

    if (ChiAMinusOne < SMALL && ChiBMinusOne < SMALL)
    {
        return collisionSample01();
    }

    scalar energyRatio;

    scalar P;

    do
    {
        P = 0;

        energyRatio = collisionSample01();

        if (ChiAMinusOne < SMALL)
        {
            P = pow((1.0 - energyRatio),ChiBMinusOne);
        }
        else if (ChiBMinusOne < SMALL)
        {
            P = pow((1.0 - energyRatio),ChiAMinusOne);
        }
        else
        {
            P =
                pow
                (
                    (ChiAMinusOne + ChiBMinusOne)*energyRatio/ChiAMinusOne,
                    ChiAMinusOne
                )
               *pow
                (
                    (ChiAMinusOne + ChiBMinusOne)*(1 - energyRatio)
                    /ChiBMinusOne,
                    ChiBMinusOne
                );
        }
    } while (P < collisionSample01());

    return energyRatio;
}

Foam::scalar Foam::dsmcCloud::PSIm
(
    scalar DOFm,
    scalar DOFtot
)
{
    if (DOFm == DOFtot)
    {
        return 1.0;
    }

    if (DOFm == 2.0 && DOFtot == 4.0)
    {
        return collisionSample01();
    }

    if (DOFtot < 4.0)
    {
        return (DOFm/DOFtot);
    }

    scalar rPSIm = 0.0;
    scalar prob = 0.0;

    scalar h1 = 0.5*DOFtot - 2.0;
    scalar h2 = 0.5*DOFm - 1.0 + 1.0e-5;
    scalar h3 = 0.5*(DOFtot-DOFm)-1.0 + 1.0e-5;

    do
    {
        rPSIm = collisionSample01();
        prob = pow(h1,h1)/(pow(h2,h2)*pow(h3,h3))*pow(rPSIm,h2)*pow(1.0-rPSIm,h3);
    } while (prob < collisionSample01());

    return rPSIm;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

// for running dsmcFoam+
Foam::dsmcCloud::dsmcCloud
(
    Time& t,
    const word& cloudName,
    const dynamicFvMesh& mesh,
    bool readFields
)
:
    Cloud<dsmcParcel>(mesh, cloudName, false, !dsmcFilteredInitialRead(mesh, cloudName)),
    cloudName_(cloudName),
    mesh_(mesh),
    particleProperties_
    (
        IOobject
        (
            cloudName + "Properties",
            mesh_.time().constant(),
            mesh_,
            IOobject::MUST_READ_IF_MODIFIED,
            IOobject::NO_WRITE
        )
    ),
    controlDict_(t.controlDict()),
    typeIdList_(particleProperties_.lookup("typeIdList")),
    dsmcCoordinateSystem_(dsmcCoordinateSystem::New(t, mesh, *this)),
    uniformDeltaT_(dsmcCoordinateSystem_->dtModel().uniformDeltaT()),
    porousMeasurements_(porousMeasurements::New(t, mesh, *this)),
    nTerminalOutputs_
    (
        controlDict_.lookupOrDefault<label>("nTerminalOutputs", 1)
    ),
    profileSummary_
    (
        controlDict_.lookupOrDefault<bool>("profileSummary", true)
    ),
    profileDetail_
    (
        controlDict_.lookupOrDefault<bool>("profileDetail", false)
    ),
    profileTimingActive_(false),
    profileSteps_(0),
    moveDetailParcels_(0),
    moveDetailTrackCalls_(0),
    moveDetailSameTetNoFaceHits_(0),
    moveDetailInternalTetNoFaceHits_(0),
    moveDetailFaceHits_(0),
    moveDetailProcessorHits_(0),
    moveDetailCyclicHits_(0),
    moveDetailPatchHits_(0),
    moveDetailStuckHits_(0),
    moveDetailTrackWallTime_(0.0),
    moveDetailTrackerWallTime_(0.0),
    moveDetailBoundaryWallTime_(0.0),
    openmpEnabled_
    (
        controlDict_.lookupOrDefault<bool>("useOpenMP", false)
    ),
    openmpMoveEnabled_
    (
        controlDict_.lookupOrDefault<bool>("openmpMove", openmpEnabled_)
    ),
    trackerActive_(true),
    ompNumThreads_(1),
    openmpCollisionSchedule_
    (
        controlDict_.lookupOrDefault<word>("openmpCollisionSchedule", "dynamic")
    ),
    openmpCollisionChunk_
    (
        max(label(1), controlDict_.lookupOrDefault<label>("openmpCollisionChunk", 1))
    ),
    openmpMoveSchedule_
    (
        controlDict_.lookupOrDefault<word>("openmpMoveSchedule", "static")
    ),
    openmpMoveChunk_
    (
        max(label(1), controlDict_.lookupOrDefault<label>("openmpMoveChunk", 1))
    ),
    offloadProbe_
    (
        controlDict_.lookupOrDefault<bool>("offloadProbe", false)
    ),
    offloadObserve_
    (
        controlDict_.lookupOrDefault<bool>("offloadObserve", false)
    ),
    offloadObserveDistMap_
    (
        controlDict_.lookupOrDefault<bool>("offloadObserveDistMap", true)
    ),
    offloadEnable_
    (
        controlDict_.lookupOrDefault<bool>("offloadEnable", false)
    ),
    offloadProbeInited_(false),
    offloadProbeRank_(0),
    offloadProbeEpoch_(0.0),
    tsMoveStart_(-1.0),
    tsMoveEnd_(-1.0),
    tsMigEnter_(-1.0),
    tsOccEnd_(-1.0),
    tsCollEnd_(-1.0),
    tsPostEnd_(-1.0),
    offHistP_(),
    offHistT_(),
    offHistB_(),
    offSafeP_(0),
    offSafeT_(0),
    offSafeB_(0),
    offMaxSpeed_(0.0),
    offDistBuilt_(false),
    offDistRef_(1.0),
    offDist_(),
    offSafeDist_(),
    offDistBuildWall_(0.0),
    ownedCollisionArrays_
    (
        (
            Foam::dsmcMemProfile::mark("cloud ctor: before nCandidatesPerCell_ (bases, dictionaries, coordinate system, porous model done)"),
            mesh_.time().controlDict().lookupOrDefault<bool>
            (
                "cloudOwnedCollisionArrays",
                true
            )
        )
    ),
    lastCandidateTotal_(0),
    nCandidatesPerCell_(ownedCollisionArrays_ ? label(0) : mesh_.nCells(), 0),
    moveOrderedParcels_(),
    moveOrderedThreadOffsets_(),
    moveOrderedParcelsValid_(false),
    moveAppendCaptureActive_(false),
    moveAppendCaptureDepth_(0),
    moveAppendedParcels_(),
    profileFullEvolveWall_(0.0),
    profileMoveAndCollideWall_(0.0),
    profileMoveWall_(0.0),
    profileBuildCellOccupancyWall_(0.0),
    profileCollisionWall_(0.0),
    profilePostFieldsWall_(0.0),
    profilePostReactionsWall_(0.0),
    profilePostFieldCalcWall_(0.0),
    profilePostFieldWriteWall_(0.0),
    profilePostControllersWall_(0.0),
    profilePostBoundariesWall_(0.0),
    profilePostBoundaryMeasWall_(0.0),
    profilePostCleanWall_(0.0),
    profilePostTrackingCleanWall_(0.0),
    profilePostBoundaryMeasCleanWall_(0.0),
    profilePostCellMeasCleanWall_(0.0),
    profileFullEvolveCpu_(0.0),
    profileMoveAndCollideCpu_(0.0),
    profileMoveCpu_(0.0),
    profileBuildCellOccupancyCpu_(0.0),
    profileCollisionCpu_(0.0),
    profilePostFieldsCpu_(0.0),
    profilePostReactionsCpu_(0.0),
    profilePostFieldCalcCpu_(0.0),
    profilePostFieldWriteCpu_(0.0),
    profilePostControllersCpu_(0.0),
    profilePostBoundariesCpu_(0.0),
    profilePostBoundaryMeasCpu_(0.0),
    profilePostCleanCpu_(0.0),
    profilePostTrackingCleanCpu_(0.0),
    profilePostBoundaryMeasCleanCpu_(0.0),
    profilePostCellMeasCleanCpu_(0.0),
    unifyMoveOccupancyView_(controlDict_.lookupOrDefault<bool>("dsmcCloudUnifyMoveOccupancyView", true)),
    memProfileVmaTags_(dsmcMemProfile::enabled()
        && controlDict_.lookupOrDefault<bool>("dsmcMemProfileVmaTags", false)
        && !(std::getenv("NOMEMPROF") && std::strcmp(std::getenv("NOMEMPROF"), "1") == 0)),
    occupancyOrderedParcels_(),
    occupancyCellOffsets_(),
    occupancyActiveCells_(),
    occupancyCollisionCells_(),
    occupancyOwnedCollisionCells_(),
    occupancyOrderedParcelsValid_(false),
    cellOccupancyMaterialized_(true),
    occupancyThreadCellCounts_(),
    occupancyCountsOwnerVersion_(-1),
    occupancyCountsValidate_
    (
        controlDict_.lookupOrDefault<bool>("occupancyThreadCountsValidate", false)
    ),
    ownedOccupancyCounts_
    (
        controlDict_.lookupOrDefault<bool>("cloudOwnedOccupancyCounts", false)
    ),
    ownedOccupancyMinCells_
    (
        controlDict_.lookupOrDefault<label>("cloudOwnedOccupancyMinCells", 2000000)
    ),
    occupancyOwnedVerify_
    (
        controlDict_.lookupOrDefault<bool>("cloudOwnedOccupancyVerify", false)
    ),
    occupancyOwnedIndex_(),
    occupancyOwnedGeneration_(0),
    occupancyCountsGeneration_(-1),
    occupancyCountsOwnedMode_(false),
    occupancyThreadForeignCells_(),
    occupancyThreadActiveCells_(),
    cellOccupancy_(),
    rhoNMeanElectron_
    (
        (Foam::dsmcMemProfile::mark("cloud ctor: before rhoNMeanElectron_ (3 per-cell label lists, profile/occupancy members done)"), scalarList())
    ),
    rhoMMeanElectron_(),
    rhoMMean_(),
    momentumMeanElectron_(),
    momentumMean_(),
    linearKEMeanElectron_(),
    electronTemperature_(),
    cellVelocity_(),
    sigmaTcRMax_
    (
        IOobject
        (
            (Foam::dsmcMemProfile::mark("cloud ctor: before sigmaTcRMax_ (8 rho/momentum/velocity lists left empty: allocated on first use by removeElectrons/addElectrons)"), this->name() + "SigmaTcRMax"),
            mesh_.time().timeName(),
            mesh_,
            dsmcSigmaReadOption(mesh_),
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedScalar("zero", dimensionSet(0, 3, -1, 0, 0), 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),
    collisionSelectionRemainder_(),
    collisionRemainderOwned_(false),
    ownedCellIndex_(),
    constProps_(),
    rndGen_
    (
        (
            Foam::dsmcMemProfile::mark("cloud ctor: before rndGen_ (sigmaTcRMax_ volScalarField done)"),
            particleProperties_.lookupOrDefault<label>
            (
                "seedNumber",
                label(clock::getTime()) + 7183*Pstream::myProcNo()
            )
        )
    ), 
    controllers_((Foam::dsmcMemProfile::mark("cloud ctor: before controllers_"), t), mesh, *this),
    dynamicLoadBalancing_((Foam::dsmcMemProfile::mark("cloud ctor: before dynamicLoadBalancing_ (controllers_ done)"), t), mesh, *this),
    replicatedMesh_(),
    boundaryMeas_((Foam::dsmcMemProfile::mark("cloud ctor: before boundaryMeas_ (dynamicLoadBalancing_ done)"), mesh), *this, true),
    fields_((Foam::dsmcMemProfile::mark("cloud ctor: before fields_ (boundaryMeas_ done)"), t), mesh, *this),
    boundaries_((Foam::dsmcMemProfile::mark("cloud ctor: before boundaries_ (fields_ done)"), t), mesh, *this),
    trackingInfo_((Foam::dsmcMemProfile::mark("cloud ctor: before trackingInfo_ (boundaries_ done)"), mesh), *this, true),
    binaryCollisionModel_
    (
        BinaryCollisionModel::New
        (
            (Foam::dsmcMemProfile::mark("cloud ctor: before binaryCollisionModel_ (trackingInfo_ done)"), particleProperties_),
            *this
        )
    ),
    collisionPartnerSelectionModel_(),
    reactions_((Foam::dsmcMemProfile::mark("cloud ctor: before reactions_ (binaryCollisionModel_ done)"), t), mesh, *this),
    cellMeas_((Foam::dsmcMemProfile::mark("cloud ctor: before cellMeas_ (reactions_ done)"), mesh), *this, true)
{
    // memory_opt.md 22b.C/D switches (all default to the production
    // behaviour).  Read before any parcel is created so that arena blocks
    // are mmap'd from the start when trimming is requested.
    dsmcLazyZeroLabelArray::noHugePage() =
        controlDict_.lookupOrDefault<bool>
        (
            "occupancyThreadCountsNoHugePage",
            false
        );
    arenaTrimEnabled =
        controlDict_.lookupOrDefault<bool>
        (
            "dsmcParcelArenaTrimAfterRebalance",
            false
        );
    arenaTrimRetain =
        max
        (
            scalar(0),
            controlDict_.lookupOrDefault<scalar>
            (
                "dsmcParcelArenaTrimRetainFraction",
                0.05
            )
        );
    arenaCompactEnabled =
        controlDict_.lookupOrDefault<bool>
        (
            "dsmcParcelArenaCompactAfterRebalance",
            false
        );
    arenaCompactVerify =
        controlDict_.lookupOrDefault<bool>
        (
            "dsmcParcelArenaCompactVerify",
            false
        );
    arenaCompactTestAsyncRemaining =
        max
        (
            label(0),
            controlDict_.lookupOrDefault<label>
            (
                "dsmcParcelArenaCompactTestAsyncPending",
                0
            )
        );
    // batchcompact 27.7: compaction between the rounds of the batched DLB
    // migration.  Needs mmap'd arena blocks (the only ones that can be
    // returned), like the other compaction switches.
    arenaBatchOn =
        controlDict_.lookupOrDefault<bool>
        (
            "dsmcParcelArenaCompactBetweenBatches",
            false
        );
    arenaBatchMinFreeFraction =
        max
        (
            scalar(0),
            controlDict_.lookupOrDefault<scalar>
            (
                "dsmcParcelArenaCompactBetweenBatchesMinFreeFraction",
                0.125
            )
        );
    {
        const label minFreeMB =
            max
            (
                label(0),
                controlDict_.lookupOrDefault<label>
                (
                    "dsmcParcelArenaCompactBetweenBatchesMinFreeMB",
                    256
                )
            );
        const label maxMoveMB =
            max
            (
                label(0),
                controlDict_.lookupOrDefault<label>
                (
                    "dsmcParcelArenaCompactBetweenBatchesMaxMoveMB",
                    2048
                )
            );
        const long long slot = (long long)(sizeof(Foam::dsmcParcel));
        arenaBatchMinFreeSlots = ((long long)minFreeMB*1024LL*1024LL)/slot;
        arenaBatchMaxMoveParcels = ((long long)maxMoveMB*1024LL*1024LL)/slot;
        if (arenaBatchOn)
        {
            Info<< "dsmcCloud: arena compaction between DLB migration batches = on"
                << " (free slots beyond the retained reserve (retain fraction of the slots in use + the parcels still to be received) >= "
                << arenaBatchMinFreeFraction << " of the arena and >= "
                << minFreeMB << " MiB; at most " << maxMoveMB
                << " MiB of parcels moved per event; verify "
                << arenaCompactVerify << ")" << endl;
        }
    }
    arenaStatsOn =
        arenaTrimEnabled
     || arenaCompactEnabled
     || controlDict_.lookupOrDefault<bool>("dsmcParcelArenaStats", false);
    if (arenaTrimEnabled || arenaCompactEnabled || arenaBatchOn)
    {
        dsmcParcel::setArenaMmapBlocks(true);
    }

    memMark("cloud ctor: body start (cellMeas_ done; before replicated mesh / fill)");

    // memory_opt.md 22b.B: fields_ (and therefore the configured field
    // types) exist at this point and trackingInfo_ was constructed without
    // arrays; decide now, before any parcel is created or moved.  The
    // trackerActive_ initial value true is only used until here; the call
    // after fields_.createFields() below repeats the (idempotent) decision.
    refreshTrackerUsage();

    if
    (
        openmpCollisionSchedule_ != "static"
     && openmpCollisionSchedule_ != "dynamic"
     && openmpCollisionSchedule_ != "guided"
    )
    // §47: "partition" removed from the valid set — it was accepted but
    // never implemented (noTimeCounter has no partition branch), so it
    // silently behaved as dynamic; validation now matches reality.
    {
        WarningInFunction
            << "Unknown openmpCollisionSchedule '"
            << openmpCollisionSchedule_
            << "', falling back to dynamic" << endl;
        openmpCollisionSchedule_ = "dynamic";
    }

    if
    (
        openmpMoveSchedule_ != "static"
     && openmpMoveSchedule_ != "dynamic"
     && openmpMoveSchedule_ != "guided"
    )
    {
        WarningInFunction
            << "Unknown openmpMoveSchedule '"
            << openmpMoveSchedule_
            << "', falling back to static" << endl;
        openmpMoveSchedule_ = "static";
    }

    #ifdef _OPENMP
    ompNumThreads_ =
        max
        (
            label(1),
            controlDict_.lookupOrDefault<label>
            (
                "openmpThreads",
                label(omp_get_max_threads())
            )
        );
    omp_set_num_threads(int(ompNumThreads_));
    #else
    openmpEnabled_ = false;
    openmpMoveEnabled_ = false;
    ompNumThreads_ = 1;
    #endif

    buildConstProps();

    bool inSolverFilled = false;

    if (readFields)
    {
        if (dsmcFilteredInitialRead(mesh, cloudName))
        {
            // Tier-2: construct the replicated mesh early so cellOwner_ is
            // available, then read only owned parcels (positions file and
            // parcel fields) - see doc/worklog/v2506/dsmcFoam_todolist.md.
            replicatedMesh_.reset(new dsmcReplicatedMesh(*this, mesh_));
            replicatedMesh_->initialize();
            cloudCellFaces::audit(mesh_,"init");
            memMark("cloud ctor: after replicatedMesh initialize (filtered read path)");

            Cloud<dsmcParcel>::readCloudFiltered
            (
                replicatedMesh_->cellOwner(),
                replicatedMesh_->myRank()
            );

            dsmcParcel::readFieldsFiltered
            (
                *this,
                initialReadKeep(),
                initialReadNFull()
            );
            memMark("cloud ctor: after filtered cloud read");

            Info<< "Replicated mesh: rank " << replicatedMesh_->myRank()
                << " filtered initial read: kept " << this->size()
                << " / " << initialReadNFull() << " particles (skipped "
                << initialReadNFull() - this->size()
                << " non-owned during read)" << endl;
        }
        else if (dsmcInSolverFill(mesh, cloudName))
        {
            // Optimisation 3b: in-solver parallel fill from
            // dsmcInitialiseDict (zero file round-trip)
            replicatedMesh_.reset(new dsmcReplicatedMesh(*this, mesh_));
            replicatedMesh_->initialize();
            cloudCellFaces::audit(mesh_,"init");
            memMark("cloud ctor: after replicatedMesh initialize (in-solver fill path)");

            IOdictionary dsmcInitialiseDict
            (
                IOobject
                (
                    "dsmcInitialiseDict",
                    mesh_.time().system(),
                    mesh_,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                )
            );

            memMark("cloud ctor: before initialFillFromDict");
            initialFillFromDict(dsmcInitialiseDict);
            cloudCellFaces::audit(mesh_,"fill");
            memMark("cloud ctor: after initialFillFromDict (in-solver fill)");

            inSolverFilled = true;

            Info<< "Replicated mesh: rank " << replicatedMesh_->myRank()
                << " in-solver fill: " << this->size() << " particles"
                << endl;
        }
        else
        {
            dsmcParcel::readFields(*this);
            memMark("cloud ctor: after dsmcParcel::readFields");
        }
    }

    if (!inSolverFilled)
    {
    // v1706 value-constructor + readIfPresent() does NOT read the file when
    // the read option is MUST_READ (warning only).  Read dsmcSigmaTcRMax
    // explicitly when present so fresh starts get the initial max cross
    // section (processor checkpoint restart restores it separately in
    // dsmcReplicatedMesh::restoreProcessorCheckpoint()).
    // dsmcSigmaTcRMax read guard.  The value constructor with
    // READ_IF_PRESENT reads the field when the file exists; the processor
    // checkpoint restart restores it explicitly.  If neither is available
    // the field would stay zero, which silently disables all NTC collisions
    // (zero is an absorbing state) - fail loudly instead.
    {
        const fileName sigmaFile
        (
            mesh_.time().path()
           /mesh_.time().timeName()
           /(this->name() + "SigmaTcRMax")
        );

        if (isFile(sigmaFile))
        {
            Info<< "dsmcSigmaTcRMax: initial field found at " << sigmaFile
                << endl;
        }
        else
        {
            const fileName checkpoint
            (
                mesh_.time().path()
               /"processor0"
               /mesh_.time().timeName()
               /"dsmcSigmaTcRMax"
            );

            if (!isFile(checkpoint))
            {
                FatalErrorInFunction
                    << "Cannot find dsmcSigmaTcRMax at " << sigmaFile << nl
                    << "A zero initial field would silently disable all "
                    << "NTC collisions." << exit(FatalError);
            }

            Info<< "dsmcSigmaTcRMax: expecting processor checkpoint "
                << "restore from " << checkpoint << endl;
        }
    }
    }

    coordSystem().checkCoordinateSystemInputs();
    porousMeas().checkPorousMeasurementsInputs();

    reactions_.initialConfiguration();
    memMark("cloud ctor: after reactions_.initialConfiguration");

    buildCellOccupancyFromScratch();
    memMark("cloud ctor: after buildCellOccupancyFromScratch (first buildCellOccupancy)");
    buildCollisionSelectionRemainderFromScratch();

    collisionPartnerSelectionModel_ = autoPtr<collisionPartnerSelection>
    (
        collisionPartnerSelection::New(mesh, *this, particleProperties_)
    );

    collisionPartnerSelectionModel_->initialConfiguration();
    memMark("cloud ctor: after collisionPartnerSelection (New + initialConfiguration)");

    fields_.createFields();
    memMark("cloud ctor: after fields_.createFields");
    cloudCellFaces::audit(mesh_,"after createField");
    memProfileFieldsInventory("after createFields");
    if (memProfileVmaTags_) memProfileVmaTags("after createField");
    refreshTrackerUsage();
    boundaryMeas_.setInitialConfig();
    boundaries_.setInitialConfig();
    controllers_.initialConfig();
    memMark("cloud ctor: after boundaryMeas_/boundaries_/controllers_ setInitialConfig");

    if (controlDict_.lookupOrDefault<bool>("replicatedMesh", false))
    {
        if (replicatedMesh_.empty())
        {
            replicatedMesh_.reset(new dsmcReplicatedMesh(*this, mesh_));
            replicatedMesh_->initialize();
            cloudCellFaces::audit(mesh_,"init");
        }
        // else: already constructed and initialized before the filtered
        // initial read (Tier-2 path)
    }

    if (replicatedMeshActive() && controlDict_.lookupOrDefault<bool>("replicatedMeshShareTetBase", false))
        dsmcMeshPageShare::shareObservedTet(mesh_, controlDict_);

    // A1 parcel slimming: the parcel slot size, printed once at startup (the
    // replicated mesh exists now, so isOutputRank() selects rank 0 only).
    // The end-of-run arena table repeats the slot size.
    if (isOutputRank())
    {
        Info<< "sec34_parcel_compact: slotBytes=" << label(sizeof(dsmcParcel))
            << " coldAllocs=" << std::to_string(dsmcParcel::coldAllocs()).c_str() << endl;
        Info<< "dsmcParcel arena: slot " << label(sizeof(dsmcParcel))
            << " B (sizeof TrackedParcel "
            << label(sizeof(dsmcParcel::TrackedParcel))
            << " B, allocated for tracked parcels only), block "
            << label(dsmcParcel::arenaBlockBytes()/label(sizeof(dsmcParcel)))
            << " slots = " << label(dsmcParcel::arenaBlockBytes())
            << " B" << endl;
    }

    memMark("cloud ctor: end");
    memProfileInventory("after cloud construction");
}


// running dsmcInitialise+
Foam::dsmcCloud::dsmcCloud
(
    Time& t,
    const word& cloudName,
    const dynamicFvMesh& mesh,
    const IOdictionary& dsmcInitialiseDict,
    const bool& clearFields
)
:
    Cloud<dsmcParcel>(mesh, cloudName, false),
    cloudName_(cloudName),
    mesh_(mesh),
    particleProperties_
    (
        IOobject
        (
            cloudName + "Properties",
            mesh_.time().constant(),
            mesh_,
            IOobject::MUST_READ_IF_MODIFIED,
            IOobject::NO_WRITE
        )
    ),
    controlDict_(t.controlDict()),
    typeIdList_(particleProperties_.lookup("typeIdList")),
    dsmcCoordinateSystem_(dsmcCoordinateSystem::New(t, mesh, *this)),
    uniformDeltaT_(dsmcCoordinateSystem_->dtModel().uniformDeltaT()),
    porousMeasurements_(porousMeasurements::New(t, mesh, *this)),
    nTerminalOutputs_
    (
        controlDict_.lookupOrDefault<label>("nTerminalOutputs", 1)
    ),
    profileSummary_
    (
        controlDict_.lookupOrDefault<bool>("profileSummary", true)
    ),
    profileDetail_
    (
        controlDict_.lookupOrDefault<bool>("profileDetail", false)
    ),
    profileTimingActive_(false),
    profileSteps_(0),
    moveDetailParcels_(0),
    moveDetailTrackCalls_(0),
    moveDetailSameTetNoFaceHits_(0),
    moveDetailInternalTetNoFaceHits_(0),
    moveDetailFaceHits_(0),
    moveDetailProcessorHits_(0),
    moveDetailCyclicHits_(0),
    moveDetailPatchHits_(0),
    moveDetailStuckHits_(0),
    moveDetailTrackWallTime_(0.0),
    moveDetailTrackerWallTime_(0.0),
    moveDetailBoundaryWallTime_(0.0),
    openmpEnabled_(false),
    openmpMoveEnabled_(false),
    trackerActive_(true),
    ompNumThreads_(1),
    openmpCollisionSchedule_("dynamic"),
    openmpCollisionChunk_(1),
    openmpMoveSchedule_("static"),
    openmpMoveChunk_(1),
    offloadProbe_(false),
    offloadObserve_(false),
    offloadObserveDistMap_(true),
    offloadEnable_(false),
    offloadProbeInited_(false),
    offloadProbeRank_(0),
    offloadProbeEpoch_(0.0),
    tsMoveStart_(-1.0),
    tsMoveEnd_(-1.0),
    tsMigEnter_(-1.0),
    tsOccEnd_(-1.0),
    tsCollEnd_(-1.0),
    tsPostEnd_(-1.0),
    offHistP_(),
    offHistT_(),
    offHistB_(),
    offSafeP_(0),
    offSafeT_(0),
    offSafeB_(0),
    offMaxSpeed_(0.0),
    offDistBuilt_(false),
    offDistRef_(1.0),
    offDist_(),
    offSafeDist_(),
    offDistBuildWall_(0.0),
    ownedCollisionArrays_(false),
    lastCandidateTotal_(0),
    nCandidatesPerCell_(),
    moveOrderedParcels_(),
    moveOrderedThreadOffsets_(),
    moveOrderedParcelsValid_(false),
    moveAppendCaptureActive_(false),
    moveAppendCaptureDepth_(0),
    moveAppendedParcels_(),
    profileFullEvolveWall_(0.0),
    profileMoveAndCollideWall_(0.0),
    profileMoveWall_(0.0),
    profileBuildCellOccupancyWall_(0.0),
    profileCollisionWall_(0.0),
    profilePostFieldsWall_(0.0),
    profilePostReactionsWall_(0.0),
    profilePostFieldCalcWall_(0.0),
    profilePostFieldWriteWall_(0.0),
    profilePostControllersWall_(0.0),
    profilePostBoundariesWall_(0.0),
    profilePostBoundaryMeasWall_(0.0),
    profilePostCleanWall_(0.0),
    profilePostTrackingCleanWall_(0.0),
    profilePostBoundaryMeasCleanWall_(0.0),
    profilePostCellMeasCleanWall_(0.0),
    profileFullEvolveCpu_(0.0),
    profileMoveAndCollideCpu_(0.0),
    profileMoveCpu_(0.0),
    profileBuildCellOccupancyCpu_(0.0),
    profileCollisionCpu_(0.0),
    profilePostFieldsCpu_(0.0),
    profilePostReactionsCpu_(0.0),
    profilePostFieldCalcCpu_(0.0),
    profilePostFieldWriteCpu_(0.0),
    profilePostControllersCpu_(0.0),
    profilePostBoundariesCpu_(0.0),
    profilePostBoundaryMeasCpu_(0.0),
    profilePostCleanCpu_(0.0),
    profilePostTrackingCleanCpu_(0.0),
    profilePostBoundaryMeasCleanCpu_(0.0),
    profilePostCellMeasCleanCpu_(0.0),
    unifyMoveOccupancyView_(controlDict_.lookupOrDefault<bool>("dsmcCloudUnifyMoveOccupancyView", true)),
    memProfileVmaTags_(dsmcMemProfile::enabled()
        && controlDict_.lookupOrDefault<bool>("dsmcMemProfileVmaTags", false)
        && !(std::getenv("NOMEMPROF") && std::strcmp(std::getenv("NOMEMPROF"), "1") == 0)),
    occupancyOrderedParcels_(),
    occupancyCellOffsets_(),
    occupancyActiveCells_(),
    occupancyCollisionCells_(),
    occupancyOwnedCollisionCells_(),
    occupancyOrderedParcelsValid_(false),
    cellOccupancyMaterialized_(true),
    occupancyThreadCellCounts_(),
    occupancyCountsOwnerVersion_(-1),
    occupancyCountsValidate_(false),
    ownedOccupancyCounts_(false),
    ownedOccupancyMinCells_(0),
    occupancyOwnedVerify_(false),
    occupancyOwnedIndex_(),
    occupancyOwnedGeneration_(0),
    occupancyCountsGeneration_(-1),
    occupancyCountsOwnedMode_(false),
    occupancyThreadForeignCells_(),
    occupancyThreadActiveCells_(),
    cellOccupancy_(),
    rhoNMeanElectron_(),
    rhoMMeanElectron_(),
    rhoMMean_(),
    momentumMeanElectron_(),
    momentumMean_(),
    linearKEMeanElectron_(),
    electronTemperature_(),
    cellVelocity_(),
    sigmaTcRMax_
    (
        IOobject
        (
            this->name() + "SigmaTcRMax",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedScalar("zero",  dimensionSet(0, 3, -1, 0, 0), 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),
    collisionSelectionRemainder_(),
    collisionRemainderOwned_(false),
    ownedCellIndex_(),
    constProps_(),
    rndGen_
    (
        particleProperties_.lookupOrDefault<label>
        (
            "seedNumber",
            label(clock::getTime()) + 1526*Pstream::myProcNo()
        )
    ),
    controllers_(t, mesh),
    dynamicLoadBalancing_(t, mesh, *this),
    replicatedMesh_(),
    boundaryMeas_(mesh, *this),
    fields_(t, mesh),
    boundaries_(t, mesh),
    trackingInfo_(mesh, *this),
    binaryCollisionModel_(),
    collisionPartnerSelectionModel_(),
    reactions_(t, mesh),
    cellMeas_(mesh, *this)
{
    if (!clearFields)
    {
        dsmcParcel::readFields(*this);
    }

    // memory_opt.md section 19: global parcel counts are 64-bit (a 32-bit
    // label sum overflows beyond 2^31-1 parcels).
    int64_t initialParcels = this->size();

    if (Pstream::parRun())
    {
        MPI_Allreduce
        (
            MPI_IN_PLACE, &initialParcels, 1, MPI_INT64_T, MPI_SUM,
            MPI_COMM_WORLD
        );
    }

    if (clearFields)
    {
        Info << "clearing existing field of parcels " << endl;

        clear();

        initialParcels = 0;

        printInitialiseTimeStepCalculation(t, dsmcInitialiseDict);
    }

    buildConstProps();

    coordSystem().checkCoordinateSystemInputs(true);

    dsmcAllConfigurations conf(dsmcInitialiseDict, *this);
    conf.setInitialConfig();

    int64_t finalParcels = this->size();

    if (Pstream::parRun())
    {
        MPI_Allreduce
        (
            MPI_IN_PLACE, &finalParcels, 1, MPI_INT64_T, MPI_SUM,
            MPI_COMM_WORLD
        );
    }

    Info << nl << "Initial no. of parcels: " << int64Word(initialParcels)
         << " added parcels: " << int64Word(finalParcels - initialParcels)
         << ", total no. of parcels: " << int64Word(finalParcels)
         << endl;
}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::dsmcCloud::~dsmcCloud()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

// * * * * * * * * * * dlb_offload.md P0/P1 probe  * * * * * * * * * * * * //

namespace Foam
{
namespace
{

//- One-time conservative boundary-clearance map (dlb_offload.md §3).
//  dist[c]: Dijkstra over cell adjacency with centre-to-centre edge
//  weights, sources = cells owning any boundary face at 0 (v1 treats
//  every patch as a side-effect boundary).  Lower-bound chain is valid
//  because distance-to-a-set is 1-Lipschitz.  safeDist[c] = dist[c] -
//  circumradius[c] (exact circumradius over the cell's vertices) then
//  bounds the clearance of ANY point of cell c from the boundary.
void offloadComputeClearance
(
    const dynamicFvMesh& mesh,
    scalarField& dist,
    scalarField& safeDist
)
{
    const label nCells = mesh.nCells();
    const label nIntFaces = mesh.nInternalFaces();
    const labelList& faceOwner = mesh.faceOwner();
    const labelList& faceNeighbour = mesh.faceNeighbour();
    const vectorField& cc = mesh.cellCentres();
    const vectorField& pts = mesh.points();
    
    const faceList& faces = mesh.faces();

    safeDist.setSize(nCells);

    // exact circumradius per cell (a convex function attains its max over
    // a polytope at a vertex; every cell vertex lies on one of its faces)
    for (label c = 0; c < nCells; ++c)
    {
        scalar s = 0.0;
        const auto fcs = cloudCellFaces::faces(mesh,c);
        forAll(fcs, i)
        {
            const face& f = faces[fcs[i]];
            forAll(f, j)
            {
                s = max(s, mag(pts[f[j]] - cc[c]));
            }
        }
        safeDist[c] = s;
    }

    dist.setSize(nCells);
    dist = GREAT;
    typedef std::pair<scalar, label> clearItem;
    std::priority_queue
    <
        clearItem,
        std::vector<clearItem>,
        std::greater<clearItem>
    > pq;
    for (label f = nIntFaces; f < faceOwner.size(); ++f)
    {
        dist[faceOwner[f]] = 0.0;
    }
    for (label c = 0; c < nCells; ++c)
    {
        if (dist[c] == 0.0)
        {
            pq.push(clearItem(0.0, c));
        }
    }
    while (!pq.empty())
    {
        const clearItem top = pq.top();
        pq.pop();
        const label c = top.second;
        if (top.first > dist[c])
        {
            continue;
        }
        const auto fcs = cloudCellFaces::faces(mesh,c);
        forAll(fcs, i)
        {
            const label f = fcs[i];
            if (f >= nIntFaces)
            {
                continue;
            }
            const label nb = (faceOwner[f] == c) ? faceNeighbour[f] : faceOwner[f];
            const scalar nd = dist[c] + mag(cc[nb] - cc[c]);
            if (nd < dist[nb])
            {
                dist[nb] = nd;
                pq.push(clearItem(nd, nb));
            }
        }
    }

    for (label c = 0; c < nCells; ++c)
    {
        safeDist[c] = dist[c] - safeDist[c];
    }
}

} // anonymous namespace
} // namespace Foam


double Foam::dsmcCloud::offloadProbeNow() const
{
    return std::chrono::duration<double>
    (
        std::chrono::steady_clock::now().time_since_epoch()
    ).count() - offloadProbeEpoch_;
}


void Foam::dsmcCloud::offloadProbeInit()
{
    if (offloadProbeInited_)
    {
        return;
    }
    offloadProbeInited_ = true;

    // MPI may not be initialised here: pure-OMP runs never start it and
    // the replicated mesh (which does) may not exist yet on some paths.
    int mpiIsInitialized = 0;
    MPI_Initialized(&mpiIsInitialized);
    if (mpiIsInitialized)
    {
        MPI_Comm_rank(MPI_COMM_WORLD, &offloadProbeRank_);

        // One shared clock reference: capture after a barrier so same-node
        // ranks agree within barrier-exit skew (CLOCK_MONOTONIC is per
        // boot, so cross-node absolute comparison is not claimed).
        MPI_Barrier(MPI_COMM_WORLD);
    }
    else
    {
        offloadProbeRank_ = 0;
    }
    offloadProbeEpoch_ = std::chrono::duration<double>
    (
        std::chrono::steady_clock::now().time_since_epoch()
    ).count();

    for (label b = 0; b < 12; ++b)
    {
        offHistP_[b] = 0;
        offHistT_[b] = 0;
        offHistB_[b] = 0;
    }
    offSafeP_ = 0;
    offSafeT_ = 0;
    offSafeB_ = 0;
    offMaxSpeed_ = 0.0;

    // Per-rank probe CSV in the run directory (CWD = case dir under the
    // job's mpirun).  Per-rank Info does not reach the job stdout in
    // replicated-mesh mode — only the cloud master's does — so all ranks
    // write their own file.
    offloadProbeFile_.open
    (
        "offloadProbe-r" + std::to_string(offloadProbeRank_) + ".csv"
    );
    offloadProbeFile_
        << "step,mv0,mv1,mig0,migPrep1,migSx1,mig1,migSent,migRecv,"
           "migSentB,migRecvB,occ1,coll1,post1";
    if (offloadObserve_)
    {
        offloadProbeFile_ << ",safeP,safeT,safeB,maxU,bytes";
        for (label b = 0; b < 12; ++b)
        {
            offloadProbeFile_ << ",bP" << b;
        }
        for (label b = 0; b < 12; ++b)
        {
            offloadProbeFile_ << ",bT" << b;
        }
        for (label b = 0; b < 12; ++b)
        {
            offloadProbeFile_ << ",bB" << b;
        }
    }
    offloadProbeFile_ << "\n";

    if ((offloadObserve_ || offloadEnable_) && offloadObserveDistMap_)
    {
        const auto t0 = steadyWallClock::now();
        offloadComputeClearance(mesh_, offDist_, offSafeDist_);
        offDistBuildWall_ =
            std::chrono::duration<scalar>(steadyWallClock::now() - t0).count();
        offDistBuilt_ = true;

        scalar maxDist = 0.0;
        forAll(offDist_, c)
        {
            maxDist = max(maxDist, offDist_[c]);
        }
        offDistRef_ = max(maxDist/12.0, ROOTVSMALL);

        // dlb_offload.md P1: connected-component sizes of the
        // positive-clearance set (the candidate task region structure).
        label nComp = 0;
        labelList compId(offDist_.size(), -1);
        DynamicList<label> stack(offDist_.size()/(1000*24) + 1024);
        DynamicList<label> compSizes;
        forAll(offSafeDist_, c)
        {
            if (offSafeDist_[c] <= 0 || compId[c] >= 0)
            {
                continue;
            }
            const label id = nComp++;
            compId[c] = id;
            stack.clear();
            stack.append(c);
            label size = 0;
            while (stack.size())
            {
                const label cc = stack.remove();
                ++size;
                const auto fcs = cloudCellFaces::faces(mesh_,cc);
                forAll(fcs, i)
                {
                    const label f = fcs[i];
                    if (f >= mesh_.nInternalFaces())
                    {
                        continue;
                    }
                    const label nb =
                        (mesh_.faceOwner()[f] == cc)
                      ? mesh_.faceNeighbour()[f]
                      : mesh_.faceOwner()[f];
                    if (offSafeDist_[nb] > 0 && compId[nb] < 0)
                    {
                        compId[nb] = id;
                        stack.append(nb);
                    }
                }
            }
            compSizes.append(size);
        }
        std::sort(compSizes.begin(), compSizes.end(),
                  std::greater<label>());

        if (offloadProbeRank_ == 0)
        {
            OStringStream os;
            os << "clearance>0 components: n=" << nComp
               << " top=";
            for (label i = 0; i < min(label(8), nComp); ++i)
            {
                os << compSizes[i] << (i < min(label(7), nComp - 1)
                                       ? "," : "");
            }
            Info<< "Offload observe: clearance map built in "
                << offDistBuildWall_ << " s"
                << " (nCells " << offDist_.size()
                << ", maxDist " << maxDist
                << ", bucket width " << offDistRef_
                << ", all patches treated as side-effect boundaries)"
                << nl << "Offload observe: " << os.str() << endl;
        }
    }

    if (offloadProbeRank_ == 0)
    {
        Info<< "Offload probe: enabled (observe=" << offloadObserve_
            << ", epoch aligned via MPI_Barrier)" << endl;
    }
}


void Foam::dsmcCloud::offloadProbeEmit()
{
    if (!offloadProbeFile_.is_open())
    {
        return;
    }
    std::ofstream& os = offloadProbeFile_;
    os << mesh_.time().timeIndex()
       << ',' << tsMoveStart_ << ',' << tsMoveEnd_
       << ',' << tsMigEnter_;
    if
    (
        replicatedMeshActive()
     && !replicatedMesh_->asyncOverlapEnabled()
    )
    {
        os << ',' << replicatedMesh_->offPrep1_
           << ',' << replicatedMesh_->offSx1_
           << ',' << replicatedMesh_->offMig1_
           << ',' << replicatedMesh_->offSent_
           << ',' << replicatedMesh_->offRecv_
           << ',' << replicatedMesh_->offSentB_
           << ',' << replicatedMesh_->offRecvB_;
    }
    else
    {
        // clean M1: the migration stamps are only produced by the
        // synchronous flat path.  Async overlap runs must report NA (-1)
        // instead of last step's values.
        os << ",-1,-1,-1,-1,-1,-1,-1";
    }
    os << ',' << tsOccEnd_
       << ',' << tsCollEnd_
       << ',' << tsPostEnd_;
    if (offloadObserve_)
    {
        // candidate task bytes: safe particles round-trip (task + result)
        // clean M14: widen before the multiply (int32 overflows above
        // ~9e6 safe parcels); the probe column is a diagnostic estimate.
        const double taskBytes =
            2.0*double(offSafeP_)*double(sizeof(dsmcParcel::TransferData));
        os << ',' << offSafeP_
           << ',' << offSafeT_
           << ',' << offSafeB_
           << ',' << offMaxSpeed_
           << ',' << taskBytes;
        for (label b = 0; b < 12; ++b)
        {
            os << ',' << offHistP_[b];
        }
        for (label b = 0; b < 12; ++b)
        {
            os << ',' << offHistT_[b];
        }
        for (label b = 0; b < 12; ++b)
        {
            os << ',' << offHistB_[b];
        }
    }
    os << '\n';
    if ((mesh_.time().timeIndex() % 50) == 0)
    {
        os.flush();
    }
}


void Foam::dsmcCloud::memProfileDlbVmaTags(const label step)
{
    char tag[48];
    std::snprintf(tag, sizeof(tag), "step %d after DLB", int(step));
    memProfileVmaTags(tag);
}


void Foam::dsmcCloud::evolve()
{
    dsmcMemProfile::stepBegin();

    if
    (
        (offloadProbe_ || offloadObserve_ || offloadEnable_)
     && !offloadProbeInited_
    )
    {
        offloadProbeInit();
    }

    const steadyWallClock::time_point wallStart = steadyWallClock::now();
    const scalar cpu0 = profileSummary_ ? mesh_.time().elapsedCpuTime() : 0.0;

    profileTimingActive_ = profileSummary_;

    evolve_moveAndCollide();
    evolve_fields();

    profileTimingActive_ = false;

    if (profileSummary_)
    {
        profileFullEvolveWall_ += elapsedWallSeconds(wallStart);
        profileFullEvolveCpu_ += mesh_.time().elapsedCpuTime() - cpu0;
        ++profileSteps_;
    }

    if (arenaStatsOn && arenaEventStep >= 0 && arenaPostEventN < 22)
    {
        arenaPostEvent[arenaPostEventN++] =
            dsmcParcel::unpackArenaBlockCount() - arenaEventBase;
    }

    if (dsmcMemProfile::enabled())
    {
        // memory_opt.md 22.1: step-end checkpoint (first steps, every N
        // steps, DLB step and the two after it) and the second inventory
        dsmcMemProfile::stepEnd(std::int64_t(this->size()));
        if (memProfileVmaTags_)
        {
            const label step = dsmcMemProfile::step();
            if (step == 1 || step == 20 || step == 30 || step == 40)
            {
                char tag[40];
                std::snprintf(tag, sizeof(tag), "step %d end", int(step));
                memProfileVmaTags(tag);
            }
        }

        if (dsmcMemProfile::step() == 3)
        {
            memProfileInventory("step 3 end");
            memProfileFieldsInventory("step 3 end");
            memProfileArena("step 3 end");
        }

        // cloudarrays 3b: the cloud / replicated-mesh inventory (no field
        // instances) again at the steps listed in cloudInventorySteps, e.g.
        // (10 29 45 60): the per-thread count arrays only reach their steady
        // residency after the parcels have been shuffled by moves and
        // migration (the step-3 values are the filled, still ordered state)
        {
            static labelList invSteps;
            static bool invRead = false;
            if (!invRead)
            {
                invSteps =
                    mesh_.time().controlDict().lookupOrDefault<labelList>
                    (
                        "cloudInventorySteps", labelList()
                    );
                invRead = true;
            }
            const label stepNow = dsmcMemProfile::step();
            forAll(invSteps, i)
            {
                if (invSteps[i] == stepNow && stepNow != 3)
                {
                    char tag[48];
                    std::snprintf(tag, sizeof(tag), "step %d end", int(stepNow));
                    memProfileInventory(tag);
                }
            }
        }
    }

    if (offloadProbe_)
    {
        tsPostEnd_ = offloadProbeNow();
        offloadProbeEmit();
    }
}


void Foam::dsmcCloud::evolve_moveAndCollide()
{
    const steadyWallClock::time_point moveAndCollideWallStart =
        steadyWallClock::now();
    const scalar moveAndCollideCpuStart =
        profileSummary_ ? mesh_.time().elapsedCpuTime() : 0.0;

    // §28: evolve-residual attribution.  The four core phases (move/
    // build/coll/post) leave ~20% of fullEvolve unattributed; two known
    // residents are the per-step model-info updates (timed here) and
    // updateParticleCounts (already accumulated in the mesh, reported
    // next to the residual).  File-static: zero header change.
    const auto dsmcEvolveInfoStart = steadyWallClock::now();
    boundaries_.updateTimeInfo();
    fields_.updateTimeInfo();
    controllers_.updateTimeInfo();
    dsmcEvolveUpdateInfoWall_ +=
        elapsedWallSeconds(dsmcEvolveInfoStart);

    dsmcParcel::trackingData td(*this);
    td.moveDetailProfile =
        profileDetail_
     && controlDict_.lookupOrDefault<bool>("moveDetailProfile", false);
    if (td.moveDetailProfile)
    {
        buildNearWallCells(mesh_);
        td.nearWallCells = &dsmcNearWallCells;
    }

    if (debug)
    {
        this->dumpParticlePositions();
    }

    const bool debugReplicatedParticleState =
        replicatedMeshActive()
     && controlDict_.lookupOrDefault<bool>
        (
            "replicatedMeshDebugParticleState",
            false
        );

    auto reportReplicatedParticleState = [&](const char* tag)
    {
        if (!debugReplicatedParticleState)
        {
            return;
        }

        label nParcels = 0;
        label nFree = 0;
        label nStuck = 0;
        label badCell = 0;
        label nonOwner = 0;
        label badFace = 0;
        label badTetFace = 0;
        label badTetPt = 0;
        label badStepFraction = 0;
        label minCell = mesh_.nCells();
        label maxCell = -1;
        label firstBadCell = -1;
        label firstBadFace = -1;
        label firstBadTetFace = -1;
        label firstBadTetPt = -1;

        forAllConstIter(dsmcCloud, *this, iter)
        {
            const dsmcParcel& p = iter();
            ++nParcels;

            if (p.isFree())
            {
                ++nFree;
            }
            else
            {
                ++nStuck;
            }

            const label cellI = p.cell();
            if (cellI >= 0 && cellI < mesh_.nCells())
            {
                minCell = min(minCell, cellI);
                maxCell = max(maxCell, cellI);

                if (!replicatedMesh_->isMyCell(cellI))
                {
                    ++nonOwner;
                }
            }
            else
            {
                ++badCell;
                if (firstBadCell < 0)
                {
                    firstBadCell = cellI;
                }
            }

            const label faceI = p.face();
            if (faceI < -1 || faceI >= mesh_.nFaces())
            {
                ++badFace;
                if (firstBadFace < 0)
                {
                    firstBadFace = faceI;
                }
            }

            const label tetFaceI = p.tetFace();
            const label tetPtI = p.tetPt();
            if (tetFaceI < 0 || tetFaceI >= mesh_.nFaces())
            {
                ++badTetFace;
                if (firstBadTetFace < 0)
                {
                    firstBadTetFace = tetFaceI;
                }
            }
            else if (tetPtI < 0 || tetPtI >= mesh_.faces()[tetFaceI].size())
            {
                ++badTetPt;
                if (firstBadTetPt < 0)
                {
                    firstBadTetPt = tetPtI;
                }
            }

            if (p.stepFraction() < -SMALL || p.stepFraction() > 1 + SMALL)
            {
                ++badStepFraction;
            }
        }

        Pout<< "Replicated mesh particle state [" << tag << "]: "
            << "rank=" << replicatedMesh_->myRank()
            << " parcels=" << nParcels
            << " free=" << nFree
            << " stuck=" << nStuck
            << " cellRange=[" << minCell << "," << maxCell << "]"
            << " badCell=" << badCell
            << " nonOwner=" << nonOwner
            << " badFace=" << badFace
            << " badTetFace=" << badTetFace
            << " badTetPt=" << badTetPt
            << " badStepFraction=" << badStepFraction
            << " firstBad(cell face tetFace tetPt)=("
            << firstBadCell << " " << firstBadFace << " "
            << firstBadTetFace << " " << firstBadTetPt << ")"
            << endl;
    };

    if (openmpEnabled_ && openmpMoveEnabled_)
    {
        beginMoveAppendCapture();
    }

    controllers_.controlBeforeMove();
    boundaries_.controlBeforeMove();

    if (replicatedMeshActive() && replicatedMesh_->migrationCalls() == 0)
    {
        Info<< "Replicated mesh: initial particle distribution" << nl << endl;
        const label oldMigrationContext =
            replicatedMesh_->migrationProfileContext();
        replicatedMesh_->setMigrationProfileContext
        (
            dsmcReplicatedMesh::migrationProfileInitial
        );
        if (Pstream::parRun())
        {
            replicatedMesh_->distributeInitialParticles();
        }
        else
        {
            replicatedMesh_->migrateParticlesByCellOwner();
        }
        replicatedMesh_->updateParticleCounts();
        replicatedMesh_->setMigrationProfileContext(oldMigrationContext);
        if (!hasMoveOrderedParcels())
        {
            clearMoveOrderedParcels();
        }
        buildCellOccupancy();
        reportReplicatedParticleState("afterInitialDistribution");
        memStage("step: after initial distribution + buildCellOccupancy");
    }

    const bool replicatedMeshDelayedReceive =
        replicatedMeshActive()
     && controlDict_.lookupOrDefault<bool>
        (
            "replicatedMeshDelayedReceive",
            false
        );

    if
    (
        replicatedMeshDelayedReceive
     && replicatedMesh_->asyncMigrationPending()
    )
    {
        const label oldMigrationContext =
            replicatedMesh_->migrationProfileContext();
        replicatedMesh_->setMigrationProfileContext
        (
            dsmcReplicatedMesh::migrationProfileRegular
        );
        replicatedMesh_->migrateFinish();
        replicatedMesh_->updateParticleCounts();
        replicatedMesh_->setMigrationProfileContext(oldMigrationContext);
        if (!hasMoveOrderedParcels())
        {
            clearMoveOrderedParcels();
        }
    }

    //- Remove electrons
    if (findIndex(typeIdList_, "e-") != -1)
    {
        // TODO VINCENT: there is a clever way than rebuilding entire cell occ.
        removeElectrons();
        buildCellOccupancy();
    }

    //- Move the particles ballistically with their current velocities
    // Note: The parcels radial weighting factor (RWF) will stay constant over
    // the _entire_ move step. It will be updated by coordSystem().evolve (see
    // below). Any function that operates on the parcel in between has to
    // consider this. This is especially relevant for boundary measurements
    // that are performed when a parcel hits a wall during the move step.
    // Consider the following situation:
    //  1. parcel starts in cell = x
    //  2. parcel is moved to cell = y
    //  3. parcel hits a wall face y1 that belongs to cell = y. This hit now has
    //     to be counted with the RWF that the parcel had at the beginning of
    //     its move step, i.e. RWF(cell = x), _neither_ RWF(cell = y) _nor_
    //     RWF(face = y1)

    if (openmpEnabled_ && openmpMoveEnabled_ && ompNumThreads_ > 1)
    {
        prepareOpenMPMoveMeshData();
    }
    if (mesh_.time().timeIndex()==1) cloudCellFaces::audit(mesh_,"before first move");
    memStage("step: after prepareOpenMPMoveMeshData / before move");

    // dlb_offload.md P2-P5: front dispatch of offload tasks before the
    // move (donor packs/sends/deletes; helper posts receives)
    if
    (
        replicatedMeshActive()
     && replicatedMesh_->offloadEnabled()
    )
    {
        replicatedMesh_->offloadDispatch();
    }

    //scalar timer = mesh_.time().elapsedCpuTime();
    const steadyWallClock::time_point moveWallStart = steadyWallClock::now();
    const scalar moveCpuStart =
        profileSummary_ ? mesh_.time().elapsedCpuTime() : 0.0;
    reportReplicatedParticleState("beforeMove");
    if (offloadProbe_)
    {
        tsMoveStart_ = offloadProbeNow();
    }
    Cloud<dsmcParcel>::move(td, deltaTValue());
    if (openmpEnabled_ && openmpMoveEnabled_)
    {
        endMoveAppendCapture();
    }
    if (offloadProbe_)
    {
        tsMoveEnd_ = offloadProbeNow();
    }
    if (offloadObserve_)
    {
        // merge thread-local observe counters (master td accumulated
        // inside Cloud::move via the per-thread critical sections)
        for (label b = 0; b < 12; ++b)
        {
            offHistP_[b] = td.offHistP[b];
            offHistT_[b] = td.offHistT[b];
            offHistB_[b] = td.offHistB[b];
        }
        offSafeP_ = td.offSafeP;
        offSafeT_ = td.offSafeT;
        offSafeB_ = td.offSafeB;
        offMaxSpeed_ = sqrt(td.offMaxMagSqrU);
    }

    // dlb_offload.md P2-P5: helper executes received tasks and inserts
    // results before the regular migration routes them to final owners
    if
    (
        replicatedMeshActive()
     && replicatedMesh_->offloadEnabled()
    )
    {
        replicatedMesh_->offloadExecuteAndInsert();
    }
    if (td.moveDetailProfile)
    {
        moveDetailParcels_ += td.moveParcels;
        moveDetailTrackCalls_ += td.moveTrackCalls;
        moveDetailSameTetNoFaceHits_ += td.moveSameTetNoFaceHits;
        moveDetailInternalTetNoFaceHits_ += td.moveInternalTetNoFaceHits;
        moveDetailFaceHits_ += td.moveFaceHits;
        moveDetailProcessorHits_ += td.moveProcessorHits;
        moveDetailCyclicHits_ += td.moveCyclicHits;
        moveDetailPatchHits_ += td.movePatchHits;
        moveDetailStuckHits_ += td.moveStuckHits;
        moveDetailTrackWallTime_ += td.moveTrackWallTime;
        moveDetailTrackerWallTime_ += td.moveTrackerWallTime;
        moveDetailBoundaryWallTime_ += td.moveBoundaryWallTime;

        dsmcMoveDetailCum[0] += double(td.moveParcels);
        dsmcMoveDetailCum[1] += double(td.moveTrackCalls);
        dsmcMoveDetailCum[2] += double(td.moveSameTetNoFaceHits);
        dsmcMoveDetailCum[3] += double(td.moveInternalTetNoFaceHits);
        dsmcMoveDetailCum[4] += double(td.moveFaceHits);
        dsmcMoveDetailCum[5] += double(td.moveProcessorHits);
        dsmcMoveDetailCum[6] += double(td.moveCyclicHits);
        dsmcMoveDetailCum[7] += double(td.movePatchHits);
        dsmcMoveDetailCum[8] += double(td.moveStuckHits);
        dsmcMoveDetailCum[9] += td.moveTrackWallTime;
        dsmcMoveDetailCum[10] += td.moveTrackerWallTime;
        dsmcMoveDetailCum[11] += td.moveBoundaryWallTime;

        dsmcMoveDetailSplitCum[0] += double(td.moveWallCellTrackCalls);
        dsmcMoveDetailSplitCum[1] += td.moveWallCellTrackWallTime;
        dsmcMoveDetailSplitCum[2] += double(td.moveInteriorTrackCalls);
        dsmcMoveDetailSplitCum[3] += td.moveInteriorTrackWallTime;
    }
    if (profileSummary_)
    {
        profileMoveWall_ += elapsedWallSeconds(moveWallStart);
        profileMoveCpu_ += mesh_.time().elapsedCpuTime() - moveCpuStart;
    }
    memStage("step: after move");
    //Info<< "move" << tab << mesh_.time().elapsedCpuTime() - timer << " s" << endl;

    if (replicatedMeshActive())
    {
        if (offloadProbe_)
        {
            tsMigEnter_ = offloadProbeNow();
        }
        if
        (
            replicatedMesh_->stepCounter() == 0
         || (
                replicatedMesh_->migrateInterval() > 0
             && replicatedMesh_->stepCounter() % replicatedMesh_->migrateInterval() == 0
            )
        )
        {
            const label oldMigrationContext =
                replicatedMesh_->migrationProfileContext();
            replicatedMesh_->setMigrationProfileContext
            (
                dsmcReplicatedMesh::migrationProfileRegular
            );
            const bool asyncOverlap =
                replicatedMesh_->asyncOverlapEnabled()
             && replicatedMesh_->asyncOverlapCapable();
            bool asyncOverlapRan = false;
            if (asyncOverlap)
            {
                // comm_further_opt.md §2: begin -> gap build -> finish.
                // begin packs + posts Isends and deletes migrated-out;
                // the gap builds occupancy over the kept parcels while
                // transfers are in flight; finish deserializes received
                // and appends them into the occupancy incrementally.
                // begin/finish own the moveOrdered lifecycle on this
                // path - the clear-if below must NOT run here: it
                // invalidates occupancyOrderedParcelsValid_ after
                // finish has established the current occupancy, and
                // collide's lazy materialize would then destroy the
                // per-cell lists (clear-then-skip-rebuild semantics).
                replicatedMesh_->migrateBegin();
                if (replicatedMesh_->asyncMigrationPending())
                {
                    replicatedMesh_->markAsyncOverlapGapBuild();
                    buildCellOccupancy();
                    replicatedMesh_->migrateFinish();
                    asyncOverlapRan = true;
                }
            }
            else if (replicatedMeshDelayedReceive)
            {
                replicatedMesh_->migrateBegin();
                replicatedMesh_->migrateFinish();
            }
            else
            {
                replicatedMesh_->migrateParticlesByCellOwner();
            }
            replicatedMesh_->updateParticleCounts();
            replicatedMesh_->setMigrationProfileContext(oldMigrationContext);
            if (!asyncOverlapRan && !hasMoveOrderedParcels())
            {
                clearMoveOrderedParcels();
            }
        }

        replicatedMesh_->advanceStepCounter();
    }

    // dlb_offload.md P2: post-migration particle-multiset checksum at
    // the configured dump step (off/on bitwise comparison)
    if
    (
        replicatedMeshActive()
     && replicatedMesh_->offloadEnabled()
    )
    {
        replicatedMesh_->offloadDumpChecksum();
    }

    memStage("step: after migration");

    bool manualRebalanced = false;
    if (replicatedMeshActive() && replicatedMesh_->rebalanceSteps().size())
    {
        const label currentStep = replicatedMesh_->stepCounter();
        const labelList& steps = replicatedMesh_->rebalanceSteps();

        forAll(steps, i)
        {
            if (steps[i] == currentStep)
            {
                if (replicatedMesh_->asyncMigrationPending())
                {
                    const label oldMigrationContext =
                        replicatedMesh_->migrationProfileContext();
                    replicatedMesh_->setMigrationProfileContext
                    (
                        dsmcReplicatedMesh::migrationProfileRegular
                    );
                    replicatedMesh_->migrateFinish();
                    replicatedMesh_->updateParticleCounts();
                    replicatedMesh_->setMigrationProfileContext
                    (
                        oldMigrationContext
                    );
                    if (!hasMoveOrderedParcels())
                    {
                        clearMoveOrderedParcels();
                    }
                }

                Info<< nl
                    << "Replicated mesh: manual cell owner reassignment at step "
                    << currentStep << nl << endl;
                // Manual rebalance re-migrates parcels after the async
                // overlap may have built the occupancy — invalidate it so
                // the unconditional build below runs (correctness first).
                dsmcOverlapOccCurrent_ = false;
                replicatedMesh_->reassignCellOwner();
                manualRebalanced = true;
                const label oldMigrationContext =
                    replicatedMesh_->migrationProfileContext();
                replicatedMesh_->setMigrationProfileContext
                (
                    dsmcReplicatedMesh::migrationProfileManual
                );
                replicatedMesh_->migrateParticlesByCellOwner();
                replicatedMesh_->updateParticleCounts();
                replicatedMesh_->setMigrationProfileContext(oldMigrationContext);
                if (!hasMoveOrderedParcels())
                {
                    clearMoveOrderedParcels();
                }
                break;
            }
        }
    }

    //- Update cell occupancy
    //timer = mesh_.time().elapsedCpuTime();
    // comm_further_opt.md §2: the async path already built occupancy over
    // kept in the gap and appended the received parcels incrementally in
    // migrateFinish — consume the flag instead of rebuilding.
    // clean M12 contract: exactly one consumer per migrateFinish()/
    // appendReceivedToOccupancy() pair.  The flag is set by
    // appendReceivedToOccupancy() on every exit path and consumed here
    // (reset) or in the equivalent post-migration branch; a migrateFinish()
    // that is not followed by one of these consumers must reset it.
    if (dsmcOverlapOccCurrent_)
    {
        dsmcOverlapOccCurrent_ = false;
    }
    else
    {
        buildCellOccupancy();
    }
    if (memProfileVmaTags_ && manualRebalanced)
    {
        memProfileDlbVmaTags(replicatedMesh_->stepCounter());
    }
    memStage("step: after buildCellOccupancy");
    //Info<< "buildCellOccupancy" << tab << mesh_.time().elapsedCpuTime() - timer << " s " << endl;

    //- Add electrons back after the move function
    if (findIndex(typeIdList_, "e-") != -1)
    {
        // TODO VINCENT: there is a clever way than rebuilding entire cell occ.
        addElectrons();
        buildCellOccupancy();
    }

    if (offloadProbe_)
    {
        tsOccEnd_ = offloadProbeNow();
    }

    //- Radial weighting for non-Cartesian flows (e.g., axisymmetric). This is
    // where parcels will receive their new RWF and will possibly be cloned or
    // deleted.
    const auto dsmcCoordStart = steadyWallClock::now();
    coordSystem().evolve();
    dsmcEvolveCoordWall_ += elapsedWallSeconds(dsmcCoordStart);

    const auto dsmcCtrlStart = steadyWallClock::now();
    controllers_.controlBeforeCollisions();
    boundaries_.controlBeforeCollisions();
    dsmcEvolveCtrlWall_ += elapsedWallSeconds(dsmcCtrlStart);

    //- Calculate new velocities via stochastic collisions
    //timer = mesh_.time().elapsedCpuTime();
    const steadyWallClock::time_point collisionWallStart =
        steadyWallClock::now();
    const scalar collisionCpuStart =
        profileSummary_ ? mesh_.time().elapsedCpuTime() : 0.0;
    // reactionOccupancyAppend: pre-collision snapshot (audit_1.3.md §5.2.3).
    // Collisions only ever ADD parcels (addNewParcel); addParticle clears
    // occupancyOrderedParcelsValid_ during the loop, so the state the
    // incremental path needs must be captured here.
    // (read the switch on every rank before the first reaction so the
    // profile print does not depend on whether rank 0 ever reacted)
    reactionOccupancyAppendEnabled();
    const label occPreSize = this->size();
    const label occPreMark = moveAppendedParcels_.size();
    const bool occPreValid =
        occupancyOrderedParcelsValid_
     && occupancyCellOffsets_.size() == mesh_.nCells() + 1
     && occupancyCellOffsets_.last() == occPreSize;
    collisions();
    if (profileSummary_)
    {
        profileCollisionWall_ += elapsedWallSeconds(collisionWallStart);
        profileCollisionCpu_ +=
            mesh_.time().elapsedCpuTime() - collisionCpuStart;
    }
    if (offloadProbe_)
    {
        tsCollEnd_ = offloadProbeNow();
    }
    memStage("step: after collisions");
    //Info<< "collisions" << tab << mesh_.time().elapsedCpuTime() - timer << " s" << endl;

    //- Reactions may have changed cell occupancy, update only if this step reacted
    bool occAppendCurrent = false;
    if (reactions_.nReactionsPerTimeStep() != 0)
    {
        // Switch off (default): exactly the former buildCellOccupancy().
        occAppendCurrent =
            updateOccupancyAfterReactions(occPreSize, occPreMark, occPreValid);
    }

    controllers_.controlAfterCollisions();
    boundaries_.controlAfterCollisions();

    // The incremental update left a current flat view; if a controller
    // changed the cloud afterwards (WIP density controllers add/delete
    // parcels), fall back to the full rebuild and count it.
    if (occAppendCurrent && !occupancyOrderedParcelsValid_)
    {
        noteReactionOccupancyLateInvalidate();
        buildCellOccupancy();
    }
    memStage("step: after reactions / controllers");

    if (replicatedMeshActive())
    {
        if (replicatedMesh_->asyncMigrationPending())
        {
            const label oldMigrationContext =
                replicatedMesh_->migrationProfileContext();
            replicatedMesh_->setMigrationProfileContext
            (
                dsmcReplicatedMesh::migrationProfileRegular
            );
            replicatedMesh_->migrateFinish();
            replicatedMesh_->updateParticleCounts();
            replicatedMesh_->setMigrationProfileContext(oldMigrationContext);
            if (!hasMoveOrderedParcels())
            {
                clearMoveOrderedParcels();
            }
            buildCellOccupancy();
        }

        // memory_opt.md 27.3: per-step global collision / candidate counts
        // (replicatedMeshCollisionStateDiag; no-op and no collective when off)
        replicatedMesh_->collisionStateStepDiag();

        const label prevRebalances = replicatedMesh_->autoRebalanceCount();
        replicatedMesh_->addEvolveTime
        (
            mesh_.time().elapsedCpuTime() - moveAndCollideCpuStart
        );
        replicatedMesh_->autoRebalance();

        if (replicatedMesh_->autoRebalanceCount() > prevRebalances)
        {
            const label event = replicatedMesh_->autoRebalanceCount();
            const label version = event + replicatedMesh_->rebalanceCount();
            const scalar occWait = replicatedMesh_->traceWaitSnapshot();
            const auto occStart = steadyWallClock::now();
            if (!hasMoveOrderedParcels())
            {
                clearMoveOrderedParcels();
            }
            buildCellOccupancy();
            replicatedMesh_->reportCost(event, version, dsmcReplicatedMesh::postOcc,
                std::chrono::duration<scalar>(steadyWallClock::now()-occStart).count(), occWait);
            if (replicatedMesh_->dlbMigVerify())
            {
                verifyFlatOccupancy("after the post-rebalance buildCellOccupancy");
            }
            if (dsmcMemProfile::enabled())
            {
                dsmcMemProfile::noteDlbEvent();
                memMark("DLB: after post-rebalance buildCellOccupancy (cloud)");
                memProfileArena("after DLB (before any trim)");
            }

            if (arenaStatsOn)
            {
                // Serial point: migration, count update and occupancy
                // rebuild are complete, no thread is inside the arena.
                // Executed once per executed DLB, never per step.
                if (arenaCompactEnabled)
                {
                    const scalar compactWait = replicatedMesh_->traceWaitSnapshot();
                    const auto compactStart = steadyWallClock::now();
                    compactParcelArena(arenaTrimRetain, arenaCompactVerify);
                    replicatedMesh_->reportCost(event, version, dsmcReplicatedMesh::postCompact,
                        std::chrono::duration<scalar>(steadyWallClock::now()-compactStart).count(), compactWait);
                    if (dsmcMemProfile::enabled())
                    {
                        memMark("DLB: after arena compaction (before trim)");
                    }
                }
                if (arenaTrimEnabled || arenaCompactEnabled)
                {
                    Foam::dsmcArenaStats st;
                    if (arenaCompactFinishValid)
                    {
                        // already returned by arenaCompactFinish
                        st = arenaCompactFinishStats;
                        arenaCompactFinishValid = false;
                    }
                    else
                    {
                        dsmcParcel::arenaTrim(arenaTrimRetain, st);
                    }
                    ++arenaTrimCalls;
                    arenaTrimmedBlocksTotal += st.trimmedBlocks;
                    arenaTrimWallTotal += st.wall;
                    arenaLastStats[0] = st.blocks;
                    arenaLastStats[1] = st.fullyFreeBlocks;
                    arenaLastStats[2] = st.freeSlots;
                    arenaLastStats[3] = st.freeSlotsAfter;
                    arenaLastStats[4] = st.trimmedBlocks;
                    arenaLastStats[5] = st.mmapBlocks;
                    arenaLastStats[6] = st.inUse;
                    arenaLastWall = st.wall;

                    if (arenaCompactEnabled)
                    {
                        arenaCompactReportEvent
                        (
                            st,
                            int(mesh_.time().timeIndex()),
                            replicatedMeshActive() ? int(replicatedMesh().myRank()) : 0,
                            arenaCompactRep,
                            procRssKiB(),
                            procVmaCount()
                        );
                        arenaCompactRep = dsmcCompactRep();
                    }
                }
                arenaEventStep = mesh_.time().timeIndex();
                arenaEventBase = dsmcParcel::unpackArenaBlockCount();
                arenaPostEventN = 0;
            }

            if (dsmcMemProfile::enabled() && (arenaTrimEnabled || arenaCompactEnabled))
            {
                memMark("DLB: after arena trim");
                memProfileArena("after DLB trim");
            }
            if (memProfileVmaTags_)
            {
                memProfileDlbVmaTags(replicatedMesh_->stepCounter());
            }
        }
    }
    memStage("step: after autoRebalance check");

    if (profileSummary_)
    {
        profileMoveAndCollideWall_ +=
            elapsedWallSeconds(moveAndCollideWallStart);
        profileMoveAndCollideCpu_ +=
            mesh_.time().elapsedCpuTime() - moveAndCollideCpuStart;
    }
}


void Foam::dsmcCloud::evolve_fields()
{
    const steadyWallClock::time_point wallStart = steadyWallClock::now();
    const scalar cpu0 = profileSummary_ ? mesh_.time().elapsedCpuTime() : 0.0;
    const bool detailTiming = profileSummary_ && profileDetail_;
    steadyWallClock::time_point detailWallStart = wallStart;
    scalar detailCpu0 = cpu0;

    auto resetDetailTimer = [&]()
    {
        if (detailTiming)
        {
            detailWallStart = steadyWallClock::now();
            detailCpu0 = mesh_.time().elapsedCpuTime();
        }
    };

    auto addDetailTimer = [&](scalar& wallTime, scalar& cpuTime)
    {
        if (detailTiming)
        {
            wallTime += elapsedWallSeconds(detailWallStart);
            cpuTime += mesh_.time().elapsedCpuTime() - detailCpu0;
            resetDetailTimer();
        }
    };

    reactions_.outputData();
    addDetailTimer(profilePostReactionsWall_, profilePostReactionsCpu_);

    if
    (
        !noScheduledFieldOutput()
     || collisionModelUsesMacroscopicFieldTemperature()
    )
    {
        fields_.calculateFields();
        if (memProfileVmaTags_ && replicatedMeshActive() &&
            dsmcMemProfile::step() == replicatedMesh_->stepCounter() &&
            dsmcMemProfile::step() == 30) dsmcMemProfile::peak("calculateFields_end");
        addDetailTimer(profilePostFieldCalcWall_, profilePostFieldCalcCpu_);

        fields_.writeFields();
        addDetailTimer(profilePostFieldWriteWall_, profilePostFieldWriteCpu_);
    }
    memStage("step: after fields calculate/write");
    if (dsmcMemProfile::enabled() && dsmcMemProfile::step() == 1)
    {
        memProfileFieldsInventory("after step 1 calculateFields");
    }

    controllers_.calculateProps();
    controllers_.outputResults();
    addDetailTimer(profilePostControllersWall_, profilePostControllersCpu_);

    boundaries_.calculateProps();
    boundaries_.outputResults();
    addDetailTimer(profilePostBoundariesWall_, profilePostBoundariesCpu_);

    boundaryMeas_.outputResults();
    addDetailTimer(profilePostBoundaryMeasWall_, profilePostBoundaryMeasCpu_);
    memStage("step: after controllers/boundaries/boundaryMeas output");

    const steadyWallClock::time_point cleanWallStart = detailWallStart;
    const scalar cleanCpu0 = detailCpu0;
    steadyWallClock::time_point cleanStageWallStart = cleanWallStart;
    scalar cleanStageCpu0 = cleanCpu0;

    trackingInfo_.clean();
    if (detailTiming)
    {
        profilePostTrackingCleanWall_ +=
            elapsedWallSeconds(cleanStageWallStart);
        profilePostTrackingCleanCpu_ +=
            mesh_.time().elapsedCpuTime() - cleanStageCpu0;
        cleanStageWallStart = steadyWallClock::now();
        cleanStageCpu0 = mesh_.time().elapsedCpuTime();
    }

    boundaryMeas_.clean();
    if (detailTiming)
    {
        profilePostBoundaryMeasCleanWall_ +=
            elapsedWallSeconds(cleanStageWallStart);
        profilePostBoundaryMeasCleanCpu_ +=
            mesh_.time().elapsedCpuTime() - cleanStageCpu0;
        cleanStageWallStart = steadyWallClock::now();
        cleanStageCpu0 = mesh_.time().elapsedCpuTime();
    }

    cellMeas_.clean();
    memStage("step: after tracking/boundaryMeas/cellMeas clean");

    if (detailTiming)
    {
        profilePostCellMeasCleanWall_ +=
            elapsedWallSeconds(cleanStageWallStart);
        profilePostCellMeasCleanCpu_ +=
            mesh_.time().elapsedCpuTime() - cleanStageCpu0;

        profilePostCleanWall_ += elapsedWallSeconds(cleanWallStart);
        profilePostCleanCpu_ += mesh_.time().elapsedCpuTime() - cleanCpu0;
        resetDetailTimer();
    }

    if (profileSummary_)
    {
        profilePostFieldsWall_ += elapsedWallSeconds(wallStart);
        profilePostFieldsCpu_ += mesh_.time().elapsedCpuTime() - cpu0;
    }
}


bool Foam::dsmcCloud::noScheduledFieldOutput() const
{
    const Time& runTime = mesh_.time();

    if (runTime.outputTime())
    {
        return false;
    }

    const dictionary& dict = runTime.controlDict();
    const word writeControl =
        dict.lookupOrDefault<word>("writeControl", "timeStep");

    if (writeControl != "runTime" && writeControl != "adjustableRunTime")
    {
        // §31 revert: the conservative legacy behaviour is restored —
        // timeStep-based writing assumes output may happen, so the
        // per-step field calculation always runs.  The lazyFieldCalculation
        // experiment (precise interval-vs-span prediction, −19.6% on the
        // no-output test config) was removed: production runs always have
        // scheduled field output, so the optimisation never applies there,
        // while as a default it would silently skip the per-step fields
        // for any run without output.
        return false;
    }

    const scalar writeInterval =
        dict.lookupOrDefault<scalar>("writeInterval", GREAT);
    const scalar runSpan =
        runTime.endTime().value() - runTime.startTime().value();

    return writeInterval > runSpan + 0.5*runTime.deltaT().value();
}


bool Foam::dsmcCloud::collisionModelUsesMacroscopicFieldTemperature() const
{
    if (!binaryCollisionModel_.valid())
    {
        return false;
    }

    const dictionary& coeffs = binaryCollisionModel_->coeffDict();
    const word inverseZvFormulation =
        coeffs.lookupOrDefault<word>("inverseZvFormulation", word::null);

    return inverseZvFormulation == "2008";
}


void Foam::dsmcCloud::rebuildMoveOrderedParcels()
{
    moveOrderedParcels_.setSize(this->size());

    label i = 0;
    forAllIter(dsmcCloud, *this, iter)
    {
        moveOrderedParcels_[i++] = &iter();
    }

    moveOrderedParcels_.setSize(i);
    const label nThreads = max(ompNumThreads_, label(1));
    moveOrderedThreadOffsets_.setSize(nThreads + 1);

    for (label threadI = 0; threadI <= nThreads; ++threadI)
    {
        moveOrderedThreadOffsets_[threadI] = label
        (
            (
                static_cast<long long>(threadI)
              * static_cast<long long>(i)
            )
          / static_cast<long long>(nThreads)
        );
    }
    moveOrderedParcelsValid_ = true;
    moveAppendedParcels_.clear();
    occupancyParcelsComplete_ = false;
    occupancyOrderedParcelsValid_ = false;
    cellOccupancyMaterialized_ = false;
}


void Foam::dsmcCloud::storeMoveOrderedParcels
(
    const List<dsmcParcel*>& parcels,
    const labelList& threadOffsets
)
{
    moveOrderedParcels_ = parcels;
    moveOrderedThreadOffsets_ = threadOffsets;
    moveOrderedParcelsValid_ = true;
    moveAppendedParcels_.clear();
    occupancyParcelsComplete_ = false;
    occupancyOrderedParcelsValid_ = false;
    cellOccupancyMaterialized_ = false;
}


void Foam::dsmcCloud::transferMoveOrderedParcels
(
    List<dsmcParcel*>& parcels,
    const labelList& threadOffsets
)
{
    moveOrderedParcels_.transfer(parcels);
    moveOrderedThreadOffsets_ = threadOffsets;
    moveOrderedParcelsValid_ = true;
    moveAppendedParcels_.clear();
    occupancyParcelsComplete_ = false;
    occupancyOrderedParcelsValid_ = false;
    cellOccupancyMaterialized_ = false;
}


void Foam::dsmcCloud::processorReleaseMoveOrdered()
{
    // Leave every valid ordering (including appended parcels and thread
    // offsets) available to loadBalanceCheck and to the next move.
    const label n = moveOrderedParcels_.size();
    const bool release = n && !moveOrderedParcelsValid_
        && !replicatedMeshRef().asyncMigrationPending();
    if (release) moveOrderedParcels_.clear();
    Info<< "sec33_release_move_ordered: action=" << (release ? "released" : "skipped")
        << " rank=" << dsmcMemProfile::rank() << " size=" << n
        << " valid=" << moveOrderedParcelsValid_ << endl;
}


void Foam::dsmcCloud::beginMoveAppendCapture()
{
    ++moveAppendCaptureDepth_;
    moveAppendCaptureActive_ = true;
}


void Foam::dsmcCloud::endMoveAppendCapture()
{
    if (moveAppendCaptureDepth_ > 0)
    {
        --moveAppendCaptureDepth_;
    }

    moveAppendCaptureActive_ = moveAppendCaptureDepth_ > 0;
}


void Foam::dsmcCloud::recordMoveAppendedParcel(dsmcParcel* pPtr)
{
    if (!pPtr || !moveAppendCaptureActive_)
    {
        return;
    }

    #ifdef _OPENMP
    if (openmpEnabled_ && openmpMoveEnabled_ && omp_in_parallel())
    {
        #pragma omp critical(moveAppendedParcelsAppend)
        {
            moveAppendedParcels_.append(pPtr);
        }
        return;
    }
    #endif

    moveAppendedParcels_.append(pPtr);
}


void Foam::dsmcCloud::clearMoveAppendedParcels()
{
    if (!moveAppendedParcels_.empty())
    {
        occupancyParcelsComplete_ = false;
    }
    moveAppendedParcels_.clear();
}


void Foam::dsmcCloud::setMoveOrderedParcels
(
    const DynamicList<dsmcParcel*>& parcels
)
{
    // §34.2: ownership-transfer fill.  List::setSize() allocates a fresh
    // array AND copies min(old,new) old elements (List.C:283 — no
    // capacity retention), which the fill loop below overwrites
    // completely: up to ~136 MB of dead memcpy per step at 17M parcels.
    // Fill a fresh list and transfer() its storage (O(1) swap) instead.
    List<dsmcParcel*> tmp(parcels.size());
    forAll(parcels, i)
    {
        tmp[i] = parcels[i];
    }
    moveOrderedParcels_.transfer(tmp);

    const label nThreads = max(ompNumThreads_, label(1));
    moveOrderedThreadOffsets_.setSize(nThreads + 1);

    for (label threadI = 0; threadI <= nThreads; ++threadI)
    {
        moveOrderedThreadOffsets_[threadI] = label
        (
            (
                static_cast<long long>(threadI)
              * static_cast<long long>(moveOrderedParcels_.size())
            )
          / static_cast<long long>(nThreads)
        );
    }
    moveOrderedParcelsValid_ = true;
    moveAppendedParcels_.clear();
    occupancyParcelsComplete_ = false;
    occupancyOrderedParcelsValid_ = false;
    cellOccupancyMaterialized_ = false;
}


void Foam::dsmcCloud::takeMoveOrderedParcels
(
    DynamicList<dsmcParcel*>& parcels
)
{
    // §36.1: zero-copy ownership transfer.  The caller's DynamicList was
    // filled by index during the migration pass; List::transfer() steals
    // its storage (v_/size_) instead of re-walking it into a fresh array
    // (the previous path copied ~136 MB of pointers per step at 17M
    // parcels, on top of the fill itself).  The DynamicList is left with
    // v_=nullptr and must not be reused by the caller.
    moveOrderedParcels_.transfer(parcels);

    const label nThreads = max(ompNumThreads_, label(1));
    moveOrderedThreadOffsets_.setSize(nThreads + 1);

    for (label threadI = 0; threadI <= nThreads; ++threadI)
    {
        moveOrderedThreadOffsets_[threadI] = label
        (
            (
                static_cast<long long>(threadI)
              * static_cast<long long>(moveOrderedParcels_.size())
            )
          / static_cast<long long>(nThreads)
        );
    }
    moveOrderedParcelsValid_ = true;
    moveAppendedParcels_.clear();
    occupancyParcelsComplete_ = false;
    occupancyOrderedParcelsValid_ = false;
    cellOccupancyMaterialized_ = false;
}


void Foam::dsmcCloud::appendBatchToMoveOrdered
(
    const DynamicList<dsmcParcel*>& parcels
)
{
    const label oldSize = moveOrderedParcels_.size();
    moveOrderedParcels_.setSize(oldSize + parcels.size());

    forAll(parcels, i)
    {
        moveOrderedParcels_[oldSize + i] = parcels[i];
    }

    const label nThreads = max(ompNumThreads_, label(1));
    moveOrderedThreadOffsets_.setSize(nThreads + 1);

    for (label threadI = 0; threadI <= nThreads; ++threadI)
    {
        moveOrderedThreadOffsets_[threadI] = label
        (
            (
                static_cast<long long>(threadI)
              * static_cast<long long>(moveOrderedParcels_.size())
            )
          / static_cast<long long>(nThreads)
        );
    }

    moveOrderedParcelsValid_ = true;
    moveAppendedParcels_.clear();
    occupancyParcelsComplete_ = false;
    occupancyOrderedParcelsValid_ = false;
    cellOccupancyMaterialized_ = false;
}


void Foam::dsmcCloud::verifyFlatOccupancy(const char* where) const
{
    if (!occupancyOrderedParcelsValid_)
    {
        FatalErrorInFunction
            << where << ": flat occupancy view is not valid after the "
            << "post-rebalance build" << abort(FatalError);
    }
    const label nCells = mesh_.nCells();
    if (occupancyCellOffsets_.size() != nCells + 1)
    {
        FatalErrorInFunction
            << where << ": offsets size " << occupancyCellOffsets_.size()
            << " != nCells + 1" << abort(FatalError);
    }
    labelList recount(nCells, 0);
    forAllConstIter(dsmcCloud, *this, iter)
    {
        ++recount[iter().cell()];
    }
    label nBad = 0;
    for (label c = 0; c < nCells; ++c)
    {
        if (occupancyCellOffsets_[c + 1] - occupancyCellOffsets_[c] != recount[c])
        {
            if (nBad == 0)
            {
                Pout<< "verifyFlatOccupancy " << where << ": first bad cell "
                    << c << " view " << (occupancyCellOffsets_[c + 1] - occupancyCellOffsets_[c])
                    << " recount " << recount[c] << endl;
            }
            ++nBad;
        }
    }
    label nWrongCell = 0;
    if (occupancyOrderedParcels_.size() == this->size())
    {
        for (label c = 0; c < nCells; ++c)
        {
            for (label i = occupancyCellOffsets_[c]; i < occupancyCellOffsets_[c + 1]; ++i)
            {
                if (occupancyOrderedParcels_[i]->cell() != c)
                {
                    ++nWrongCell;
                }
            }
        }
    }
    else
    {
        ++nBad;
    }
    if (nBad || nWrongCell || occupancyCellOffsets_.last() != this->size())
    {
        FatalErrorInFunction
            << where << ": flat occupancy view disagrees with the cloud: "
            << nBad << " cells with a different count, " << nWrongCell
            << " entries in the wrong cell, view size "
            << occupancyOrderedParcels_.size() << " cloud size " << this->size()
            << abort(FatalError);
    }
}


void Foam::dsmcCloud::deleteParcel(dsmcParcel* p)
{
    if (p)
    {
        deleteParticle(*p);
    }
}


void Foam::dsmcCloud::setLastStepWallTime(const scalar t)
{
    if (replicatedMeshActive())
    {
        replicatedMesh_->setLastStepWallTime(t);
    }
}

// §45 P0: 碰撞相每 cell 候选快照 → 复制网格的窗口观测累加
void Foam::dsmcCloud::accumulateCellCostCandidates
(
    const labelList& cells,
    const labelList& counts
)
{
    if (replicatedMeshActive())
    {
        replicatedMesh_->accumulateCellCostCandidates(cells, counts);
    }
}


// comm_further_opt.md §15.4: cumulative counters accessors
double Foam::dsmcCloud::moveDetailCumulative(const label idx) const
{
    return (idx >= 0 && idx < 12) ? dsmcMoveDetailCum[idx] : 0.0;
}

void Foam::dsmcCloud::addToCumulativeCollisions
(
    const label nColl,
    const label nCand
)
{
    dsmcCumCollisions_ += nColl;
    dsmcCumCollisionCandidates_ += nCand;
}

double Foam::dsmcCloud::cumulativeCollisions() const
{
    return dsmcCumCollisions_;
}

double Foam::dsmcCloud::cumulativeCollisionCandidates() const
{
    return dsmcCumCollisionCandidates_;
}

void Foam::dsmcCloud::printProfileSummary() const
{
    std::int64_t totals[] = {unifyMoveOccInputs_, unifyMoveReleases_, unifyDlbOccInputs_, unifyZeroDelCopies_};
    if (replicatedMeshActive() || Pstream::parRun())
    {
        MPI_Allreduce(MPI_IN_PLACE, totals, 4, MPI_INT64_T, MPI_SUM, MPI_COMM_WORLD);
    }
    if (isOutputRank())
    {
        Info<< "unifyMoveOcc: enabled=" << int(unifyMoveOccupancyView_)
            << " occInputs=" << int64Word(totals[0])
            << " moveReleases=" << int64Word(totals[1])
            << " dlbOccInputs=" << int64Word(totals[2])
            << " zeroDelCopies=" << int64Word(totals[3]) << endl;
    }

    if (!profileSummary_)
    {
        return;
    }

    label steps = profileSteps_;
    scalar fullEvolveWall = profileFullEvolveWall_;
    scalar moveAndCollideWall = profileMoveAndCollideWall_;
    scalar moveWall = profileMoveWall_;
    scalar buildCellOccupancyWall = profileBuildCellOccupancyWall_;
    scalar collisionWall = profileCollisionWall_;
    scalar postFieldsWall = profilePostFieldsWall_;
    scalar postReactionsWall = profilePostReactionsWall_;
    scalar postFieldCalcWall = profilePostFieldCalcWall_;
    scalar postFieldWriteWall = profilePostFieldWriteWall_;
    scalar postControllersWall = profilePostControllersWall_;
    scalar postBoundariesWall = profilePostBoundariesWall_;
    scalar postBoundaryMeasWall = profilePostBoundaryMeasWall_;
    scalar postCleanWall = profilePostCleanWall_;
    scalar postTrackingCleanWall = profilePostTrackingCleanWall_;
    scalar postBoundaryMeasCleanWall = profilePostBoundaryMeasCleanWall_;
    scalar postCellMeasCleanWall = profilePostCellMeasCleanWall_;

    const bool replicatedRawMpi =
        replicatedMeshActive() && replicatedMesh_->nProcs() > 1;
    const bool replicatedRawMpiOutput =
        replicatedRawMpi && replicatedMesh_->myRank() == 0;
    bool replicatedRawMpiInitialized = false;
    int replicatedRawMpiSize = 1;

    const label localProfileSteps = profileSteps_;
    const scalar localFullEvolveWall = profileFullEvolveWall_;
    const scalar localMoveWall = profileMoveWall_;
    const scalar localBuildCellOccupancyWall = profileBuildCellOccupancyWall_;
    const scalar localCollisionWall = profileCollisionWall_;
    const scalar localPostFieldsWall = profilePostFieldsWall_;
    const label localParcels = this->size();
    const label localOwnedCollisionCells = occupancyOwnedCollisionCells_.size();
    // cloudarrays 3c: candidates of the last collision step, summed by the
    // collision model (was: sum of the per-cell array)
    const label localFinalCandidates = lastCandidateTotal_;

    // §31: residual accounting.  The phase values below are per-phase
    // MAXes over ranks (possibly from different ranks), so
    // max(evolve) - sum(max(phase)) is not any rank's residual.  Compute
    // each rank's own residual and reduce MAX, together with the
    // residual sub-items, so the whole section shares one convention.
    const scalar localCoreWall =
        localMoveWall
      + localBuildCellOccupancyWall
      + localCollisionWall
      + localPostFieldsWall;
    scalar maxResidualWall = localFullEvolveWall - localCoreWall;
    scalar maxResidualUpdateInfo = dsmcEvolveUpdateInfoWall_;
    scalar maxResidualCoord = dsmcEvolveCoordWall_;
    scalar maxResidualCtrl = dsmcEvolveCtrlWall_;
    // Guarded: pure-OMP runs have no replicated mesh allocated.
    scalar maxResidualUpc =
        replicatedMeshActive()
      ? replicatedMesh_->updateParticleCountsWallTime()
      : 0.0;

    // §33: per-rank residual table.  max(E) and max(R) may come from
    // different ranks, so max E - max R is not any rank's phase sum;
    // this gathers each rank's own (E, C, R) plus the residual's known
    // residents (DLB migration wall, updateParticleCounts) so the
    // attribution is per-rank and unambiguous.
    List<scalar> perRankResidualRows;

    // reactionOccupancyAppend profile values: times (max over rank), rank-max
    // counters and rank-sum counters.  Local values unless raw-MPI reduces.
    double rxnTime[6] =
    {
        dsmcRxn_.tAppend, dsmcRxn_.tSort, dsmcRxn_.tShift,
        dsmcRxn_.tOffsets, dsmcRxn_.tDerived, dsmcRxn_.tValidate
    };
    double rxnMaxCnt[6] =
    {
        dsmcRxn_.nCalls, dsmcRxn_.nAppend, dsmcRxn_.nFbThreshold,
        dsmcRxn_.nFbGuard, dsmcRxn_.nSkipZero, dsmcRxn_.nLate
    };
    double rxnSumCnt[8] =
    {
        dsmcRxn_.nParcels, dsmcRxn_.nShapeSingle, dsmcRxn_.nShapeMulti,
        dsmcRxn_.nShapeSameCell, dsmcRxn_.nKeptOneCells,
        dsmcRxn_.nKeptZeroCells, dsmcRxn_.nShapeLast, dsmcRxn_.nValidated
    };

    if (replicatedRawMpi)
    {
        int mpiInit = 0;
        MPI_Initialized(&mpiInit);

        if (mpiInit)
        {
            replicatedRawMpiInitialized = true;
            MPI_Comm_size(MPI_COMM_WORLD, &replicatedRawMpiSize);

            MPI_Allreduce
            (
                MPI_IN_PLACE,
                &steps,
                1,
                MPI_INT,
                MPI_MAX,
                MPI_COMM_WORLD
            );

            const int nProfileValues = 16;
            scalar profileValues[nProfileValues] =
            {
                fullEvolveWall,
                moveAndCollideWall,
                moveWall,
                buildCellOccupancyWall,
                collisionWall,
                postFieldsWall,
                postReactionsWall,
                postFieldCalcWall,
                postFieldWriteWall,
                postControllersWall,
                postBoundariesWall,
                postBoundaryMeasWall,
                postCleanWall,
                postTrackingCleanWall,
                postBoundaryMeasCleanWall,
                postCellMeasCleanWall
            };

            MPI_Allreduce
            (
                MPI_IN_PLACE,
                profileValues,
                nProfileValues,
                MPI_DOUBLE,
                MPI_MAX,
                MPI_COMM_WORLD
            );

            fullEvolveWall = profileValues[0];
            moveAndCollideWall = profileValues[1];
            moveWall = profileValues[2];
            buildCellOccupancyWall = profileValues[3];
            collisionWall = profileValues[4];
            postFieldsWall = profileValues[5];
            postReactionsWall = profileValues[6];
            postFieldCalcWall = profileValues[7];
            postFieldWriteWall = profileValues[8];
            postControllersWall = profileValues[9];
            postBoundariesWall = profileValues[10];
            postBoundaryMeasWall = profileValues[11];
            postCleanWall = profileValues[12];
            postTrackingCleanWall = profileValues[13];
            postBoundaryMeasCleanWall = profileValues[14];
            postCellMeasCleanWall = profileValues[15];

            // §31: residual + sub-items reduced together (one call).
            scalar residualValues[5] =
            {
                maxResidualWall,
                maxResidualUpdateInfo,
                maxResidualCoord,
                maxResidualCtrl,
                maxResidualUpc
            };
            MPI_Allreduce
            (
                MPI_IN_PLACE,
                residualValues,
                5,
                MPI_DOUBLE,
                MPI_MAX,
                MPI_COMM_WORLD
            );
            maxResidualWall = residualValues[0];
            maxResidualUpdateInfo = residualValues[1];
            maxResidualCoord = residualValues[2];
            maxResidualCtrl = residualValues[3];
            maxResidualUpc = residualValues[4];

            // §33: gather the per-rank rows (E, C, R, DLB migration wall,
            // DLB count, updateParticleCounts).
            double myResidualRow[6] =
            {
                double(localFullEvolveWall),
                double(localCoreWall),
                double(localFullEvolveWall - localCoreWall),
                double(replicatedMesh_->autoRebalanceMigrationWallTime()),
                double(replicatedMesh_->autoRebalanceCount()),
                double(replicatedMesh_->updateParticleCountsWallTime())
            };
            perRankResidualRows.setSize(6*replicatedRawMpiSize, 0.0);
            MPI_Allgather
            (
                myResidualRow, 6, MPI_DOUBLE,
                perRankResidualRows.data(), 6, MPI_DOUBLE,
                MPI_COMM_WORLD
            );

            // buildCellOccupancy subphase diagnostics (§6.4)
            scalar buildOccValues[4] =
            {
                buildOccResetWall,
                buildOccCountWall,
                buildOccReduceWall,
                buildOccFillWall
            };
            MPI_Allreduce
            (
                MPI_IN_PLACE,
                buildOccValues,
                4,
                MPI_DOUBLE,
                MPI_MAX,
                MPI_COMM_WORLD
            );
            buildOccResetWall = buildOccValues[0];
            buildOccCountWall = buildOccValues[1];
            buildOccReduceWall = buildOccValues[2];
            buildOccFillWall = buildOccValues[3];

            label buildOccHits[2] =
            {
                buildOccOrderedHits,
                buildOccFallbacks
            };
            MPI_Allreduce
            (
                MPI_IN_PLACE,
                buildOccHits,
                2,
                MPI_INT,
                MPI_MAX,
                MPI_COMM_WORLD
            );
            buildOccOrderedHits = buildOccHits[0];
            buildOccFallbacks = buildOccHits[1];

            MPI_Allreduce
            (
                MPI_IN_PLACE, rxnTime, 6, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD
            );
            MPI_Allreduce
            (
                MPI_IN_PLACE, rxnMaxCnt, 6, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD
            );
            MPI_Allreduce
            (
                MPI_IN_PLACE, rxnSumCnt, 8, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD
            );
        }
    }
    else if (Pstream::parRun())
    {
        reduce(steps, maxOp<label>());
        reduce(fullEvolveWall, maxOp<scalar>());
        reduce(moveAndCollideWall, maxOp<scalar>());
        reduce(moveWall, maxOp<scalar>());
        reduce(buildCellOccupancyWall, maxOp<scalar>());
        reduce(collisionWall, maxOp<scalar>());
        reduce(postFieldsWall, maxOp<scalar>());
        reduce(postReactionsWall, maxOp<scalar>());
        reduce(postFieldCalcWall, maxOp<scalar>());
        reduce(postFieldWriteWall, maxOp<scalar>());
        reduce(postControllersWall, maxOp<scalar>());
        reduce(postBoundariesWall, maxOp<scalar>());
        reduce(postBoundaryMeasWall, maxOp<scalar>());
        reduce(postCleanWall, maxOp<scalar>());
        reduce(postTrackingCleanWall, maxOp<scalar>());
        reduce(postBoundaryMeasCleanWall, maxOp<scalar>());
        reduce(postCellMeasCleanWall, maxOp<scalar>());
    }

    if (profileDetail_ && replicatedRawMpi && replicatedRawMpiInitialized)
    {
        const int nScalarDetail = 5;
        const int nLabelDetail = 4;

        scalar localScalarDetail[nScalarDetail] =
        {
            localFullEvolveWall,
            localMoveWall,
            localBuildCellOccupancyWall,
            localCollisionWall,
            localPostFieldsWall
        };

        label localLabelDetail[nLabelDetail] =
        {
            localProfileSteps,
            localParcels,
            localOwnedCollisionCells,
            localFinalCandidates
        };

        List<scalar> allScalarDetail;
        List<label> allLabelDetail;

        if (replicatedRawMpiOutput)
        {
            allScalarDetail.setSize(replicatedRawMpiSize*nScalarDetail, 0.0);
            allLabelDetail.setSize(replicatedRawMpiSize*nLabelDetail, 0);
        }

        MPI_Gather
        (
            localScalarDetail,
            nScalarDetail,
            MPI_DOUBLE,
            replicatedRawMpiOutput ? allScalarDetail.data() : nullptr,
            nScalarDetail,
            MPI_DOUBLE,
            0,
            MPI_COMM_WORLD
        );

        MPI_Gather
        (
            localLabelDetail,
            nLabelDetail,
            MPI_INT,
            replicatedRawMpiOutput ? allLabelDetail.data() : nullptr,
            nLabelDetail,
            MPI_INT,
            0,
            MPI_COMM_WORLD
        );

        if (replicatedRawMpiOutput)
        {
            scalar minRankFull = GREAT;
            scalar maxRankFull = 0.0;
            scalar minRankCollision = GREAT;
            scalar maxRankCollision = 0.0;

            Info<< nl
                << "Replicated mesh profile detail by rank:" << nl
                << "    rank steps parcels ownedCollCells finalCandidates"
                << " full move build_occupancy coll post" << nl;

            for (int rankI = 0; rankI < replicatedRawMpiSize; ++rankI)
            {
                const label labelBase = rankI*nLabelDetail;
                const label scalarBase = rankI*nScalarDetail;
                const scalar rankFull = allScalarDetail[scalarBase + 0];
                const scalar rankCollision = allScalarDetail[scalarBase + 3];

                minRankFull = min(minRankFull, rankFull);
                maxRankFull = max(maxRankFull, rankFull);
                minRankCollision = min(minRankCollision, rankCollision);
                maxRankCollision = max(maxRankCollision, rankCollision);

                Info<< "    rank" << rankI
                    << " " << allLabelDetail[labelBase + 0]
                    << " " << allLabelDetail[labelBase + 1]
                    << " " << allLabelDetail[labelBase + 2]
                    << " " << allLabelDetail[labelBase + 3]
                    << " " << rankFull
                    << " " << allScalarDetail[scalarBase + 1]
                    << " " << allScalarDetail[scalarBase + 2]
                    << " " << rankCollision
                    << " " << allScalarDetail[scalarBase + 4]
                    << nl;
            }

            Info<< "    rank full max/min            = "
                << maxRankFull/max(minRankFull, SMALL) << nl
                << "    rank collision max/min       = "
                << maxRankCollision/max(minRankCollision, SMALL) << nl;
        }
    }

    // memory_opt.md 22.2: occupancy count buffer statistics.  Collective
    // when printed: the condition depends only on controlDict switches that
    // are identical on every rank.
    if (occupancyCountsValidate_ || dsmcMemProfile::enabled() || ownedOccupancyCounts_)
    {
        long long occSum[3] = {buildOccFullZeroCalls, buildOccValidateViolations, buildOccForeignParcels};
        long long occMax[3] = {buildOccOwnerResets, buildOccValidateBuilds, buildOccOwnedBuilds};

        if (replicatedRawMpi)
        {
            int mpiInit = 0;
            MPI_Initialized(&mpiInit);
            if (mpiInit)
            {
                MPI_Allreduce
                (
                    MPI_IN_PLACE, occSum, 3, MPI_LONG_LONG, MPI_SUM,
                    MPI_COMM_WORLD
                );
                MPI_Allreduce
                (
                    MPI_IN_PLACE, occMax, 3, MPI_LONG_LONG, MPI_MAX,
                    MPI_COMM_WORLD
                );
            }
        }

        if
        (
            (replicatedRawMpi && replicatedRawMpiOutput)
         || (!replicatedRawMpi && Pstream::master())
        )
        {
            Info<< nl
                << "Occupancy thread-count buffers (lazy-zero mmap)" << nl
                << "    full-array drops (madvise, sum over ranks x threads x builds) = "
                << int64Word(occSum[0]) << nl
                << "    builds that saw an owner change (rank max)           = "
                << int64Word(occMax[0]) << nl
                << "    occupancyThreadCountsValidate                        = "
                << (occupancyCountsValidate_ ? "on" : "off") << nl
                << "    cloudOwnedOccupancyCounts: owned-indexed builds (rank max) = "
                << int64Word(occMax[2]) << nl
                << "    cloudOwnedOccupancyCounts: parcels found in a cell the rank does not own (sum over ranks and builds) = "
                << int64Word(occSum[2]) << nl;
            if (occupancyCountsValidate_)
            {
                Info<< "    validated builds (rank max)                          = "
                    << int64Word(occMax[1]) << nl
                    << "    validation violations (non-zero after reset, rank sum) = "
                    << int64Word(occSum[1]) << nl;
            }
            Info<< endl;
        }
    }

    // memory_opt.md 22b.C: dsmcParcel arena statistics after the DLB
    // repartition (collective when printed: the condition is a controlDict
    // switch, identical on every rank).
    if (arenaStatsOn)
    {
        const int np = replicatedRawMpi ? replicatedRawMpiSize : 1;
        const int NA = 8, NP = 22;
        double locA[NA] =
        {
            double(arenaLastStats[0]), double(arenaLastStats[1]),
            double(arenaLastStats[2]), double(arenaLastStats[3]),
            double(arenaLastStats[4]), arenaLastWall,
            double(arenaLastStats[5]), double(arenaLastStats[6])
        };
        double locP[NP];
        for (int i = 0; i < NP; ++i)
        {
            locP[i] = (i < arenaPostEventN) ? double(arenaPostEvent[i]) : -1.0;
        }
        double locC[3] =
        {
            double(arenaTrimCalls), double(arenaTrimmedBlocksTotal),
            arenaTrimWallTotal
        };
        std::vector<double> allA(size_t(NA)*size_t(np), 0.0);
        std::vector<double> allP(size_t(NP)*size_t(np), 0.0);
        std::vector<double> allC(3*size_t(np), 0.0);

        if (replicatedRawMpi && replicatedRawMpiInitialized)
        {
            MPI_Allgather(locA, NA, MPI_DOUBLE, allA.data(), NA, MPI_DOUBLE, MPI_COMM_WORLD);
            MPI_Allgather(locP, NP, MPI_DOUBLE, allP.data(), NP, MPI_DOUBLE, MPI_COMM_WORLD);
            MPI_Allgather(locC, 3, MPI_DOUBLE, allC.data(), 3, MPI_DOUBLE, MPI_COMM_WORLD);
        }
        else
        {
            for (int i = 0; i < NA; ++i) allA[size_t(i)] = locA[i];
            for (int i = 0; i < NP; ++i) allP[size_t(i)] = locP[i];
            for (int i = 0; i < 3; ++i) allC[size_t(i)] = locC[i];
        }

        if
        (
            (replicatedRawMpi && replicatedRawMpiOutput)
         || (!replicatedRawMpi && Pstream::master())
        )
        {
            Info<< nl << "dsmcParcel arena (dsmcParcelArenaTrimAfterRebalance = "
                << (arenaTrimEnabled ? "on" : "off")
                << ", retain fraction " << arenaTrimRetain
                << ", slot " << label(sizeof(dsmcParcel)) << " B)" << nl
                << "    per rank at the last executed DLB (blocks, mmap'd blocks, fully free blocks,"
                << " free slots before/after, in-use slots, blocks returned, trim wall [s]):" << nl;
            double sumTrim = 0, maxWall = 0;
            for (int r = 0; r < np; ++r)
            {
                const double* a = &allA[size_t(NA)*size_t(r)];
                Info<< "      r" << r
                    << " blocks=" << int64Word(int64_t(a[0]))
                    << " mmap=" << int64Word(int64_t(a[6]))
                    << " fullyFree=" << int64Word(int64_t(a[1]))
                    << " freeBefore=" << int64Word(int64_t(a[2]))
                    << " freeAfter=" << int64Word(int64_t(a[3]))
                    << " inUse=" << int64Word(int64_t(a[7]))
                    << " trimmed=" << int64Word(int64_t(a[4]))
                    << " wall=" << a[5] << nl;
                sumTrim += a[4];
                maxWall = max(maxWall, a[5]);
            }
            Info<< "    trim calls (rank max) = ";
            double calls = 0, wallSum = 0;
            for (int r = 0; r < np; ++r)
            {
                calls = max(calls, allC[3*size_t(r)]);
                wallSum += allC[3*size_t(r) + 2];
            }
            Info<< calls << nl
                << "    blocks returned (rank sum) = " << int64Word(int64_t(sumTrim)) << nl
                << "    trim wall max over ranks [s] = " << maxWall << nl
                << "    block allocations since the DLB step (cumulative, step 0 = DLB step), sum over ranks:" << nl
                << "      ";
            for (int i = 0; i < NP; ++i)
            {
                double s = 0; bool any = false;
                for (int r = 0; r < np; ++r)
                {
                    const double v = allP[size_t(NP)*size_t(r) + size_t(i)];
                    if (v >= 0) { s += v; any = true; }
                }
                if (any) Info<< int64Word(int64_t(s)) << ' ';
            }
            Info<< nl << endl;
        }
    }

    if
    (
        (replicatedRawMpi && replicatedRawMpiOutput)
     || (!replicatedRawMpi && Pstream::master())
    )
    {
        const scalar coreAccountedWall =
            moveWall
          + buildCellOccupancyWall
          + collisionWall
          + postFieldsWall;
        const scalar postDetailWall =
            postReactionsWall
          + postFieldCalcWall
          + postFieldWriteWall
          + postControllersWall
          + postBoundariesWall
          + postBoundaryMeasWall
          + postCleanWall;

        Info<< nl
            << "DSMC cloud profile v2" << nl
            << "    profile steps                 = " << steps << nl
            << "    full evolve max [s]           = " << fullEvolveWall << nl
            << "    move+collide max [s]          = " << moveAndCollideWall << nl
            << "    move max [s]                  = " << moveWall << nl
            << "    build_occupancy max [s]       = "
            << buildCellOccupancyWall << nl
            << "    build_occupancy reset max [s] = "
            << buildOccResetWall << nl
            << "    build_occupancy count max [s] = "
            << buildOccCountWall << nl
            << "    build_occupancy reduce max [s] = "
            << buildOccReduceWall << nl
            << "    build_occupancy fill max [s]  = "
            << buildOccFillWall << nl
            << "    build_occupancy ordered/fallback = "
            << buildOccOrderedHits << "/" << buildOccFallbacks << nl
            << (
                dsmcRxnAppendRead_ && dsmcRxnAppendEnabled_
              ? "    build_occupancy reaction append max [s] = "
              + std::to_string(rxnTime[0]) + "  (included in build_occupancy)\n"
              + "      reaction append calls/append/fb-threshold/fb-guard/skip-zero/late (rank max) = "
              + std::to_string(label(rxnMaxCnt[0])) + "/"
              + std::to_string(label(rxnMaxCnt[1])) + "/"
              + std::to_string(label(rxnMaxCnt[2])) + "/"
              + std::to_string(label(rxnMaxCnt[3])) + "/"
              + std::to_string(label(rxnMaxCnt[4])) + "/"
              + std::to_string(label(rxnMaxCnt[5])) + "\n"
              + "      reaction append parcels (rank sum) = "
              + std::to_string(label(rxnSumCnt[0])) + "\n"
              + "      reaction append shapes (rank sum): single/multi/sameCellMulti/keptOne cells/keptZero cells/lastCell = "
              + std::to_string(label(rxnSumCnt[1])) + "/"
              + std::to_string(label(rxnSumCnt[2])) + "/"
              + std::to_string(label(rxnSumCnt[3])) + "/"
              + std::to_string(label(rxnSumCnt[4])) + "/"
              + std::to_string(label(rxnSumCnt[5])) + "/"
              + std::to_string(label(rxnSumCnt[6])) + "\n"
              + "      reaction append subphase max [s]: sort = "
              + std::to_string(rxnTime[1]) + " shift = "
              + std::to_string(rxnTime[2]) + " offsets = "
              + std::to_string(rxnTime[3]) + " derived = "
              + std::to_string(rxnTime[4]) + "\n"
              + "      reaction append validate: checked (rank sum) = "
              + std::to_string(label(rxnSumCnt[7]))
              + " mismatches = 0 (any mismatch aborts) wall max [s] = "
              + std::to_string(rxnTime[5]) + " (NOT in build_occupancy)\n"
              : std::string("")
              ).c_str()
            << "    coll max [s]                  = " << collisionWall << nl
            << "    post max [s]                  = " << postFieldsWall << nl
            << "    core phase sum [s]            = " << coreAccountedWall << nl
            << "    evolve residual (per-rank max) [s] = "
            << maxResidualWall << nl
            << "      residual: model info update (max) [s] = "
            << maxResidualUpdateInfo << nl
            << "      residual: coordSystem evolve (max) [s] = "
            << maxResidualCoord << nl
            << "      residual: controlBeforeCollisions (max) [s] = "
            << maxResidualCtrl << nl
            << "      residual: updateParticleCounts (max) [s] = "
            << maxResidualUpc << nl
            << "    per-rank residual table (E=evolve, C=4-phase sum,"
            << " R=E-C, dlbMig=DLB migration wall, nDLB=executed,"
            << " upc=updateParticleCounts):" << nl;
            if (perRankResidualRows.size() == 6*replicatedRawMpiSize)
            {
                label argmaxR = 0;
                for (label r = 0; r < replicatedRawMpiSize; ++r)
                {
                    if
                    (
                        perRankResidualRows[6*r + 2]
                      > perRankResidualRows[6*argmaxR + 2]
                    )
                    {
                        argmaxR = r;
                    }
                }
                for (label r = 0; r < replicatedRawMpiSize; ++r)
                {
                    Info<< "      r" << r
                        << " E=" << perRankResidualRows[6*r + 0]
                        << " C=" << perRankResidualRows[6*r + 1]
                        << " R=" << perRankResidualRows[6*r + 2]
                        << " dlbMig=" << perRankResidualRows[6*r + 3]
                        << " nDLB=" << label(perRankResidualRows[6*r + 4])
                        << " upc=" << perRankResidualRows[6*r + 5]
                        << nl;
                }
                Info<< "      argmax-R rank = r" << argmaxR
                    << " (E=" << perRankResidualRows[6*argmaxR + 0]
                    << ", C=" << perRankResidualRows[6*argmaxR + 1]
                    << ", R=" << perRankResidualRows[6*argmaxR + 2]
                    << ", dlbMig=" << perRankResidualRows[6*argmaxR + 3]
                    << ", upc=" << perRankResidualRows[6*argmaxR + 5]
                    << ", R - dlbMig - upc = "
                    << (perRankResidualRows[6*argmaxR + 2]
                      - perRankResidualRows[6*argmaxR + 3]
                      - perRankResidualRows[6*argmaxR + 5])
                    << ")" << nl;
            }
            Info<< "    post definition               = dsmcCloud::evolve_fields()" << nl
            << "    post reactions [s]            = "
            << postReactionsWall << nl
            << "    post field calculate [s]      = "
            << postFieldCalcWall << nl
            << "    post field write [s]          = "
            << postFieldWriteWall << nl
            << "    post controllers [s]          = "
            << postControllersWall << nl
            << "    post boundaries [s]           = "
            << postBoundariesWall << nl
            << "    post boundary meas [s]        = "
            << postBoundaryMeasWall << nl
            << "    post clean [s]                = "
            << postCleanWall << nl
            << "    post tracking clean [s]      = "
            << postTrackingCleanWall << nl
            << "    post boundary meas clean [s] = "
            << postBoundaryMeasCleanWall << nl
            << "    post cell meas clean [s]     = "
            << postCellMeasCleanWall << nl
            << "    post subphase sum [s]         = "
            << postDetailWall << nl
            << "    post residual [s]             = "
            << postFieldsWall - postDetailWall << nl
            << "    OpenMP enabled                = " << openmpEnabled_ << nl
            << "    OpenMP max threads            = " << ompNumThreads_ << nl
            << "    OpenMP move                   = " << openmpMoveEnabled_
            << " (" << openmpMoveSchedule_ << ", chunk "
            << openmpMoveChunk_ << ")" << nl
            << "    OpenMP collision              = "
            << openmpCollisionSchedule_ << ", chunk "
            << openmpCollisionChunk_ << nl
            << endl;

        if
        (
            profileDetail_
         && controlDict_.lookupOrDefault<bool>
            (
                "moveDetailProfile",
                false
            )
        )
        {
            Info<< "DSMC move detail profile (thread-summed diagnostics)" << nl
                << "    parcels [count]              = "
                << dsmcMoveDetailCum[0] << nl
                << "    track calls [count]          = "
                << dsmcMoveDetailCum[1] << nl
                << "    same-tet no-face [count]     = "
                << dsmcMoveDetailCum[2] << nl
                << "    internal-tet [count]         = "
                << dsmcMoveDetailCum[3] << nl
                << "    face hits [count]            = "
                << dsmcMoveDetailCum[4] << nl
                << "    processor hits [count]       = "
                << dsmcMoveDetailCum[5] << nl
                << "    cyclic hits [count]          = "
                << dsmcMoveDetailCum[6] << nl
                << "    patch hits [count]           = "
                << dsmcMoveDetailCum[7] << nl
                << "    stuck hits [count]           = "
                << dsmcMoveDetailCum[8] << nl
                << "    trackToFace sum [s]           = "
                << dsmcMoveDetailCum[9] << nl
                << "    tracker sum [s]              = "
                << dsmcMoveDetailCum[10] << nl
                << "    boundary sum [s]             = "
                << dsmcMoveDetailCum[11] << nl
                << endl;
        }
    }

    // Worklog dlb_further_opt.md §11: per-rank move sub-phase table.
    // Under replicated mesh each rank is a spatial region, so per-rank
    // counters locate the source of the measured ~1.5x per-parcel move
    // cost variation (tracking crossing rate vs boundary critical-section
    // cost vs thread imbalance).
    // NOTE: this block must be OUTSIDE the rank0-gated section above so
    // that every rank reaches the MPI_Gather (same collective-communication
    // placement rule as the §5.6 report() Allreduce fix).
    if
    (
        profileDetail_
     && controlDict_.lookupOrDefault<bool>
        (
            "moveDetailProfile",
            false
        )
     && replicatedRawMpi
     && replicatedRawMpiInitialized
    )
    {
        const int nMoveVals = 14;
        scalar localMoveVals[nMoveVals] =
        {
            dsmcMoveDetailCum[0],
            dsmcMoveDetailCum[1],
            dsmcMoveDetailCum[4],
            dsmcMoveDetailCum[6],
            dsmcMoveDetailCum[7],
            dsmcMoveDetailCum[5],
            dsmcMoveDetailCum[9],
            dsmcMoveDetailCum[10],
            dsmcMoveDetailCum[11],
            localMoveWall,
            dsmcMoveDetailSplitCum[0],
            dsmcMoveDetailSplitCum[1],
            dsmcMoveDetailSplitCum[2],
            dsmcMoveDetailSplitCum[3]
        };

        List<scalar> allMoveVals;
        if (replicatedRawMpiOutput)
        {
            allMoveVals.setSize(replicatedRawMpiSize*nMoveVals, 0.0);
        }
        MPI_Gather
        (
            localMoveVals,
            nMoveVals,
            MPI_DOUBLE,
            replicatedRawMpiOutput ? allMoveVals.data() : nullptr,
            nMoveVals,
            MPI_DOUBLE,
            0,
            MPI_COMM_WORLD
        );

        if (replicatedRawMpiOutput)
        {
            Info<< nl
                << "Move sub-phase by rank (spatial cost split):" << nl
                << "    rank parcels trackCalls tc/parcel"
                << " faceHits patchHits trackWall moveWall"
                << " | wallCellCalls wallCell_s wCall_us"
                << " | intCalls int_s iCall_us" << nl;

            scalar minTcPerParcel = GREAT;
            scalar maxTcPerParcel = 0.0;
            for (int rankI = 0; rankI < replicatedRawMpiSize; ++rankI)
            {
                const scalar base = rankI*nMoveVals;
                const scalar parcels = allMoveVals[base + 0];
                const scalar trackCalls = allMoveVals[base + 1];
                const scalar tcPerParcel =
                    parcels > 0.5 ? trackCalls/parcels : 0.0;
                minTcPerParcel = min(minTcPerParcel, tcPerParcel);
                maxTcPerParcel = max(maxTcPerParcel, tcPerParcel);

                const scalar wallCalls = allMoveVals[base + 10];
                const scalar wallTime = allMoveVals[base + 11];
                const scalar intCalls = allMoveVals[base + 12];
                const scalar intTime = allMoveVals[base + 13];
                const scalar wallPerCall_us =
                    wallCalls > 0.5 ? 1.0e6*wallTime/wallCalls : 0.0;
                const scalar intPerCall_us =
                    intCalls > 0.5 ? 1.0e6*intTime/intCalls : 0.0;

                // Counts printed as scalars: Info<< has no long overload
                // and a long here silently degrades to label (int32),
                // wrapping counts above 2^31 (worklog §11).
                Info<< "    rank" << rankI
                    << " " << parcels
                    << " " << trackCalls
                    << " " << tcPerParcel
                    << " " << allMoveVals[base + 2]
                    << " " << allMoveVals[base + 4]
                    << " " << allMoveVals[base + 6]
                    << " " << allMoveVals[base + 9]
                    << " | " << wallCalls
                    << " " << wallTime
                    << " " << wallPerCall_us
                    << " | " << intCalls
                    << " " << intTime
                    << " " << intPerCall_us
                    << nl;
            }

            Info<< "    rank trackCalls/parcel max/min = "
                << maxTcPerParcel/max(minTcPerParcel, SMALL) << nl
                << endl;
        }
    }

    if (replicatedMeshActive())
    {
        replicatedMesh_->report();
    }

    return;
}


Foam::label Foam::dsmcCloud::nTerminalOutputs()
{
    return nTerminalOutputs_;
}


void Foam::dsmcCloud::info()
{
    // memory_opt.md section 19: 64-bit global parcel count.  The
    // "> VSMALL" guard below must see the true value; a wrapped 32-bit
    // sum silently dropped the stuck/energy lines.
    int64_t nDsmcParticles = this->size();
    if (Pstream::parRun())
    {
        MPI_Allreduce
        (
            MPI_IN_PLACE, &nDsmcParticles, 1, MPI_INT64_T, MPI_SUM,
            MPI_COMM_WORLD
        );
    }

    const scalarList& iM = infoMeasurements();

    scalar nMol = iM[6];
    reduce(nMol, sumOp<scalar>());

    scalar linearKineticEnergy = iM[1];
    reduce(linearKineticEnergy, sumOp<scalar>());

    scalar rotationalEnergy = iM[2];
    reduce(rotationalEnergy, sumOp<scalar>());

    scalar vibrationalEnergy = iM[3];
    reduce(vibrationalEnergy, sumOp<scalar>());

    scalar electronicEnergy = iM[4];
    reduce(electronicEnergy, sumOp<scalar>());

    scalar stuckMolecules = iM[5];
    reduce(stuckMolecules, sumOp<scalar>());

    Info<< "    Number of DSMC particles        = "
        << int64Word(nDsmcParticles)
        << endl;

    if (nDsmcParticles > VSMALL)
    {
       Info << "    Number of stuck particles       = "
            << stuckMolecules/nParticle() << nl
            << "    Number of free particles        = "
            << nMol/nParticle() << nl
            << "    Average linear kinetic energy   = "
            << linearKineticEnergy/nMol << nl
            << "    Average rotational energy       = "
            << rotationalEnergy/nMol << nl
            << "    Average vibrational energy      = "
            << vibrationalEnergy/nMol << nl
            << "    Average electronic energy       = "
            << electronicEnergy/nMol << nl
            << "    Total energy                    = "
            << (linearKineticEnergy + rotationalEnergy
                + vibrationalEnergy + electronicEnergy)
            << endl;

        porousMeas().writePorousMeasurementsInfo();
    }
}


void Foam::dsmcCloud::loadBalanceCheck()
{
    dynamicLoadBalancing_.update();
}


void Foam::dsmcCloud::loadBalance(const label noRefinement)
{
    dynamicLoadBalancing_.perform(noRefinement);
}


void Foam::dsmcCloud::autoMap(const mapPolyMesh& mapper)
{
    dsmcParcel::trackingData td(*this);

    if (unifyMoveOccupancyView_ && openmpEnabled_ && ompNumThreads_ > 1)
    {
        clearMoveOrderedParcels();
    }
    Cloud<dsmcParcel>::autoMap(td, mapper);

    coordSystem().dtModel().update();

    buildCellOccupancyFromScratch();
    buildCollisionSelectionRemainderFromScratch();
    resetBoundaries();
    resetMeasurementTools();
}


Foam::label Foam::dsmcCloud::randomLabel
(
    const label valOne,
    const label valTwo
)
{
    if (valOne == valTwo)
    {
        return valOne;
    }
    else
    {
        const label start = Foam::min(valOne, valTwo);
        const label end = Foam::max(valOne, valTwo);

        label val = start + label(rndGen_.sample01<scalar>()*(end - start + 1));

        // Rare case when scalar01() returns exactly 1.000 and the truncated
        // value would be out of range.
        if(val == end + 1)
        {
            val = randomLabel(start, end);
        }
        return val;
    }
}


void Foam::dsmcCloud::setCollisionRngContext(dsmcFastRng* rng)
{
    collisionRngContext = rng;
}


void Foam::dsmcCloud::clearCollisionRngContext()
{
    collisionRngContext = nullptr;
}


Foam::scalar Foam::dsmcCloud::collisionSample01()
{
    if (collisionRngContext)
    {
        return collisionRngContext->sample01();
    }

    #ifdef _OPENMP
    if (omp_in_parallel())
    {
        scalar value = 0.0;
        #pragma omp critical(dsmcCollisionRndGen)
        {
            value = rndGen_.sample01<scalar>();
        }
        return value;
    }
    #endif

    return rndGen_.sample01<scalar>();
}


Foam::label Foam::dsmcCloud::collisionRandomLabel
(
    const label valOne,
    const label valTwo
)
{
    if (valOne == valTwo)
    {
        return valOne;
    }

    const label start = Foam::min(valOne, valTwo);
    const label end = Foam::max(valOne, valTwo);
    const label n = end - start + 1;

    if (collisionRngContext)
    {
        return start + collisionRngContext->position(n);
    }

    label val = start + label(collisionSample01()*n);
    if (val > end)
    {
        val = end;
    }

    return val;
}


Foam::vector Foam::dsmcCloud::equipartitionLinearVelocity
(
    const scalar temperature,
    const scalar mass
)
{
    return sqrt(physicoChemical::k.value()*temperature/mass)
        *rndGen_.GaussNormal<vector>();
}


Foam::vector Foam::dsmcCloud::chapmanEnskogVelocity
(
    const scalar temperature,
    const scalar mass,
    const vector& q,
    const tensor& tau
)
{
    const scalar B = max(mag(q), mag(tau));
    const scalar A = 1.0 + 30.0*B;

    bool repeatTry = true;

    vector CTry = vector::zero;

    while (repeatTry)
    {
        CTry = rndGen_.GaussNormal<vector>()/sqrt(2.0);

        const scalar gammaTry = 1.0 + (q & CTry)*(0.4*(CTry & CTry) - 1.0)
            - (CTry & (tau & CTry));

        if (gammaTry >= A*rndGen_.sample01<scalar>())
        {
            repeatTry = false;
        }
    }

    return CTry*sqrt(2.0*physicoChemical::k.value()*temperature/mass);
}


void Foam::dsmcCloud::generalisedChapmanEnskog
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
)
{
    const scalar kB = physicoChemical::k.value();
    const label nVibModes = constProps(typeID).nVibrationalModes();

    scalar B = max(mag(D), mag(tau));
    B = max(B, mag(qTra));
    B = max(B, mag(qRot));
    B = max(B, mag(qVib));
    const scalar A = 1.0 + 30.0*B;

    const scalarList& thetaV = constProps(typeID).thetaV();
    const scalar epsRotAv = rotationalTemperature/translationalTemperature;

    scalar epsVibAv = 0.0;
    if (nVibModes > 0 && vibrationalTemperature > 5.)
    {
        forAll(vibLevel, mode)
        {
            epsVibAv += thetaV[mode]/vibrationalTemperature
                /(exp(thetaV[mode]/vibrationalTemperature) - 1.0);
        }

    }

    vector CTry = vector::zero;

    scalar epsRot = 0.0;
    scalar epsVib = 0.0;

    bool repeatTry = true;

    while (repeatTry)
    {
        ERot =
            equipartitionRotationalEnergy
            (
                rotationalTemperature,
                constProps(typeID).rotationalDegreesOfFreedom()
            );

        epsRot = ERot/(kB*translationalTemperature);

        if (nVibModes > 0 && vibrationalTemperature > 5.)
        {
            vibLevel =
                equipartitionVibrationalEnergyLevel
                (
                    vibrationalTemperature,
                    nVibModes,
                    typeID
                );

            scalar epsVib = 0.0;
            forAll(vibLevel, mode)
            {
                epsVib += vibLevel[mode]*thetaV[mode];
            }

            epsVib /= vibrationalTemperature;
        }

        CTry = rndGen_.GaussNormal<vector>()/sqrt(2.0);

        const scalar gammaTry = 1.0 + 2.0*(D & CTry)
            + (qTra & CTry)*(0.4*(CTry & CTry) - 1.0)
            + (qRot & CTry)*(epsRot - epsRotAv)
            + (qVib & CTry)*(epsVib - epsVibAv)
            - (CTry & (tau & CTry));

        if (gammaTry >= A*rndGen_.sample01<scalar>())
        {
            repeatTry = false;
        }
    }

    U = CTry*sqrt(2.0*kB*translationalTemperature/mass);
}


Foam::scalar Foam::dsmcCloud::equipartitionRotationalEnergy
(
    const scalar temperature,
    const scalar rotationalDof
)
{
    scalar ERot = 0.0;

    if (rotationalDof < SMALL)
    {
        return ERot;
    }
    else if (rotationalDof < 2.0 + SMALL && rotationalDof > 2.0 - SMALL)
    {
        // Special case for rDof = 2, i.e. diatomics;
        ERot = -log(rndGen_.sample01<scalar>())*physicoChemical::k.value()*temperature;
    }
    else
    {
        scalar a = 0.5*rotationalDof - 1;

        scalar energyRatio;

        scalar P = -1;

        do
        {
            energyRatio = 10*rndGen_.sample01<scalar>();

            P = pow((energyRatio/a), a)*exp(a - energyRatio);

        } while (P < rndGen_.sample01<scalar>());

        ERot = energyRatio*physicoChemical::k.value()*temperature;
    }

    return ERot;
}


Foam::labelList Foam::dsmcCloud::equipartitionVibrationalEnergyLevel
(
    const scalar temperature,
    const label nVibrationalModes,
    const label typeId
)
{
    labelList vibLevel(nVibrationalModes, 0);

    if (nVibrationalModes == 0)
    {
        return vibLevel;
    }
    else
    {
        forAll(vibLevel, mode)
        {
            vibLevel[mode] = -log(rndGen_.sample01<scalar>())*temperature
                /constProps(typeId).thetaV_m(mode);
        }
    }

    return vibLevel;
}


Foam::label Foam::dsmcCloud::equipartitionElectronicLevel
(
    const scalar temperature,
    const labelList& electronicDegeneracyList,
    const scalarList& electronicEnergyList
)
{
    const scalar EMax = physicoChemical::k.value()*temperature;
    const label jMax = electronicDegeneracyList.size() - 1;

    //- Random integer between 0 and jMax
    label jDash = 0;
    //- Maximum possible electronic energy level within list based on k*TElec
    scalar EJ = 0.0;
    //- Maximum possible degeneracy level within list
    label gJ = 0;
    //- Selected intermediate integer electronic level (0 to jMax)
    label jSelect = 0;
    //- Maximum denominator value in Liechty pdf (see below)
    scalar expMax = 0.0;
    //- Summation term based on random electronic level
    scalar expSum = 0.0;
    //- Boltzmann distribution of Eq. 3.1.1 of Liechty thesis
    scalar boltz = 0.0;
    //- Distribution function Eq. 3.1.2 of Liechty thesis
    scalar func = 0.0;

    if (jMax > 0 and temperature > SMALL)
    {
        //- Calculate summation term in denominator of Eq. 3.1.1 in Liechty
        //  thesis
        forAll(electronicDegeneracyList, i)
        {
            expSum += electronicDegeneracyList[i]
                *exp(-electronicEnergyList[i]/EMax);
        }

        //- Select maximum integer energy level based on boltz value.
        //  Note that this depends on the temperature.
        scalar boltzMax = 0.0;

        forAll(electronicDegeneracyList, i)
        {
            //- Eq. 3.1.1 of Liechty thesis.
            boltz =
                electronicDegeneracyList[i]
               *exp(-electronicEnergyList[i]/EMax)
               /expSum;

            if (boltzMax < boltz)
            {
                boltzMax = boltz;
                jSelect = i;
            }
        }

        //- Max. poss energy in list: list goes from 0 to jMax
        EJ = electronicEnergyList[jSelect];
        //- Max. poss degeneracy in list: list goes from 0 to jMax
        gJ = electronicDegeneracyList[jSelect];
        //- Max. in denominator of Liechty pdf for initialisation/wall
        //  bcs/freestream EEle etc..
        expMax = gJ*exp(-EJ/EMax);

        //- Acceptance - rejection based on Eq. 3.1.2 of Liechty thesis
        do
        {
          //jDash = rndGen_.position<label>(0,jMax); OLD
            jDash = randomLabel(0, jMax);
            func =
                electronicDegeneracyList[jDash]
               *exp(-electronicEnergyList[jDash]/EMax)
               /expMax;
        } while(func < rndGen_.sample01<scalar>());
    }

    return jDash;
}


Foam::vector Foam::dsmcCloud::equipartitionLinearVelocity
(
    const scalar temperature,
    const scalar mass,
            Random& random
)
{
    return sqrt(physicoChemical::k.value()*temperature/mass)
        *random.GaussNormal<vector>();
}

Foam::scalar Foam::dsmcCloud::equipartitionRotationalEnergy
(
    const scalar temperature,
    const scalar rotationalDof,
            Random& random
)
{
    scalar ERot = 0.0;

    if (rotationalDof < SMALL)
    {
        return ERot;
    }
    else if (rotationalDof < 2.0 + SMALL && rotationalDof > 2.0 - SMALL)
    {
        // Special case for rDof = 2, i.e. diatomics;
        ERot = -log(random.sample01<scalar>())*physicoChemical::k.value()*temperature;
    }
    else
    {
        scalar a = 0.5*rotationalDof - 1;

        scalar energyRatio;

        scalar P = -1;

        do
        {
            energyRatio = 10*random.sample01<scalar>();

            P = pow((energyRatio/a), a)*exp(a - energyRatio);

        } while (P < random.sample01<scalar>());

        ERot = energyRatio*physicoChemical::k.value()*temperature;
    }

    return ERot;
}

Foam::labelList Foam::dsmcCloud::equipartitionVibrationalEnergyLevel
(
    const scalar temperature,
    const label nVibrationalModes,
    const label typeId,
            Random& random
)
{
    labelList vibLevel(nVibrationalModes, 0);

    if (nVibrationalModes == 0)
    {
        return vibLevel;
    }
    else
    {
        forAll(vibLevel, mode)
        {
            vibLevel[mode] = -log(random.sample01<scalar>())*temperature
                /constProps(typeId).thetaV_m(mode);
        }
    }

    return vibLevel;
}

Foam::label Foam::dsmcCloud::equipartitionElectronicLevel
(
    const scalar temperature,
    const labelList& electronicDegeneracyList,
    const scalarList& electronicEnergyList,
            Random& random
)
{
    const scalar EMax = physicoChemical::k.value()*temperature;
    const label jMax = electronicDegeneracyList.size() - 1;

    //- Random integer between 0 and jMax
    label jDash = 0;
    //- Maximum possible electronic energy level within list based on k*TElec
    scalar EJ = 0.0;
    //- Maximum possible degeneracy level within list
    label gJ = 0;
    //- Selected intermediate integer electronic level (0 to jMax)
    label jSelect = 0;
    //- Maximum denominator value in Liechty pdf (see below)
    scalar expMax = 0.0;
    //- Summation term based on random electronic level
    scalar expSum = 0.0;
    //- Boltzmann distribution of Eq. 3.1.1 of Liechty thesis
    scalar boltz = 0.0;
    //- Distribution function Eq. 3.1.2 of Liechty thesis
    scalar func = 0.0;

    if (jMax > 0 and temperature > SMALL)
    {
        //- Calculate summation term in denominator of Eq. 3.1.1 in Liechty
        //  thesis
        forAll(electronicDegeneracyList, i)
        {
            expSum += electronicDegeneracyList[i]
                *exp(-electronicEnergyList[i]/EMax);
        }

        //- Select maximum integer energy level based on boltz value.
        //  Note that this depends on the temperature.
        scalar boltzMax = 0.0;

        forAll(electronicDegeneracyList, i)
        {
            //- Eq. 3.1.1 of Liechty thesis.
            boltz =
                electronicDegeneracyList[i]
               *exp(-electronicEnergyList[i]/EMax)
               /expSum;

            if (boltzMax < boltz)
            {
                boltzMax = boltz;
                jSelect = i;
            }
        }

        //- Max. poss energy in list: list goes from 0 to jMax
        EJ = electronicEnergyList[jSelect];
        //- Max. poss degeneracy in list: list goes from 0 to jMax
        gJ = electronicDegeneracyList[jSelect];
        //- Max. in denominator of Liechty pdf for initialisation/wall
        //  bcs/freestream EEle etc..
        expMax = gJ*exp(-EJ/EMax);

        //- Acceptance - rejection based on Eq. 3.1.2 of Liechty thesis
        do
        {
          //jDash = random.position<label>(0,jMax); OLD
            jDash = randomLabel(0, jMax);
            func =
                electronicDegeneracyList[jDash]
               *exp(-electronicEnergyList[jDash]/EMax)
               /expMax;
        } while(func < random.sample01<scalar>());
    }

    return jDash;
}

Foam::scalar Foam::dsmcCloud::postCollisionRotationalEnergy
(
    const scalar rotationalDof,
    const scalar ChiB
)
{
    scalar energyRatio = 0.0;

    if (rotationalDof == 2.0)
    {
        energyRatio = 1.0 - pow(collisionSample01(), 1.0/ChiB);
    }
    else
    {
        const scalar ChiA = 0.5*rotationalDof;

        scalar ChiAMinusOne = ChiA - 1.;

        scalar ChiBMinusOne = ChiB - 1.;

        if (ChiAMinusOne < SMALL && ChiBMinusOne < SMALL)
        {
            return collisionSample01();
        }

        scalar P = 0.0;

        do
        {
            P = 0;

            energyRatio = collisionSample01();

            if (ChiAMinusOne < SMALL)
            {
                P = pow(1.0 - energyRatio, ChiBMinusOne);
            }
            else if (ChiBMinusOne < SMALL)
            {
                P = pow(1.0 - energyRatio, ChiAMinusOne);
            }
            else
            {
                P =
                    pow
                    (
                        (ChiAMinusOne + ChiBMinusOne)*energyRatio/ChiAMinusOne,
                        ChiAMinusOne
                    )
                *pow
                    (
                        (ChiAMinusOne + ChiBMinusOne)*(1 - energyRatio)
                        /ChiBMinusOne,
                        ChiBMinusOne
                    );
            }
        } while (P < collisionSample01());
    }

    return energyRatio;
}


Foam::label Foam::dsmcCloud::postCollisionVibrationalEnergyLevel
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
    const scalar fixedZv,
    const label invZvFormulation,
    const label cellI
)
{
    label iDash = vibLevel;

    if (postReaction)
    {
        // post-collision quantum number
        scalar func = 0.0;
        scalar EVib = 0.0;

        do // acceptance - rejection
        {
            iDash = collisionRandomLabel(0, iMax);
            EVib = iDash*physicoChemical::k.value()*thetaV;

            // - equation 5.61, Bird
            func = pow(1.0 - EVib/Ec, 1.5 - omega);

        } while(func < collisionSample01());
    }
    else
    {
        scalar inverseVibrationalCollisionNumber = 1.0;

        if (fixedZv == 0)
        {
            //- Temperature used to calculate Zv
            scalar T = 0;

            if (invZvFormulation == 0)
            {
                //- "Quantised collision temperature" (equation 3, Bird 2010)
                //  denominator from Bird 5.42
                T = iMax*thetaV/(3.5 - omega);
            }
            else if (invZvFormulation == 1)
            {
                //- Macroscopic (overall) temperature
                const scalar TMacro = fields().overallT(cellI);

                if (TMacro > SMALL)
                {
                    T = TMacro;
                }
                else
                {
                    //- Collision temperature used instead
                    //  the pre-2008 formulation is recovered
                    T = iMax*thetaV/(3.5 - omega);
                }

            }
            else
            {
                //- Macroscopic (translational) temperature
                /*const scalar TMacro = fields().translationalT(cellI);

                if (TMacro > SMALL)
                {
                    T = TMacro;
                }
                else
                {
                    //- Collision temperature used instead
                    //  the pre-2008 formulation is recovered
                    T = iMax*thetaV/(3.5 - omega);
                }*/ //TODO
                // Collision temperature for the time being
                // it gives a better agreement
                T = iMax*thetaV/(3.5 - omega);
            }

            const scalar pow1 = pow(thetaD/T, 1./3.) - 1.0;

            const scalar pow2 = pow(thetaD/refTempZv, 1./3.) - 1.0;

            //- vibrational collision number (equation 2, Bird 2010)
            const scalar ZvP1 = pow(thetaD/T, omega);

            const scalar ZvP2 =
                pow
                (
                    Zref*pow(thetaD/refTempZv, -omega),
                    pow1/pow2
                );

            const scalar Zv = ZvP1*ZvP2;

            //- In order to obtain the relaxation rate corresponding to Zv with the collision
            //  energy-based procedure, the inelastic fraction should be set to about 1/(5Zv)
            //  Bird 2008 RGD "A Comparison of Collision Energy-Based and Temperature-Based..."
            if (invZvFormulation == 2)
            {
                inverseVibrationalCollisionNumber = 1.0/(5.0*Zv);
            }
            else
            {
                inverseVibrationalCollisionNumber = 1.0/Zv;
            }
        }
        else
        {
            inverseVibrationalCollisionNumber = 1.0/fixedZv;
        }

        if (inverseVibrationalCollisionNumber > collisionSample01())
        {
            // post-collision quantum number
            scalar func = 0.0;
            scalar EVib = 0.0;

            do // acceptance - rejection
            {
                iDash = collisionRandomLabel(0, iMax);

                EVib = iDash*physicoChemical::k.value()*thetaV;

                // - equation 5.61, Bird
                func = pow(1.0 - EVib/Ec, 1.5 - omega);

            } while(func < collisionSample01());
        }
    }

    return iDash;
}


Foam::label Foam::dsmcCloud::postCollisionElectronicEnergyLevel
(
    const scalar Ec,
    const label jMax,
    const scalar omega,
    const scalarList& EElist,
    const labelList& gList
)
{
    /*label nPossibleStates = 0;

    //- Post collision electronic level uniformly selected, taking the
    //  degeneracies of the different energy levels into account.

    //- Summation for all levels with energy below the collision energy
    if (jMax == 1)
    {
        nPossibleStates = gList[0];
    }
    else
    {
        forAll(EElist, i)
        {
            if (Ec > EElist[i])
            {
                nPossibleStates += gList[i];
            }
        }
    }

    label II = 0;

    //- Post-collision electronic energy
    label jDash = -1;

    do
    {
        const label nState = collisionRandomLabel(1, nPossibleStates);
        label nAvailableStates = 0;
        label nLevel = -1;

        forAll(EElist, n)
        {
            nAvailableStates += gList[n];

            if (nState <= nAvailableStates && nLevel < 0)
            {
                nLevel = n;
                break;
            }
        }

        //- Acceptance - rejection based on Eq. 3.1.8 of Liechty thesis
        if (Ec > EElist[nLevel])
        {
            scalar prob = pow(1.0 - EElist[nLevel]/Ec, 1.5 - omega);

            if (prob > collisionSample01())
            {
                II = 1;
                jDash = nLevel;
            }
        }

    } while (II == 0);

    return jDash;*/

    //- Maximum allowable electronic level obtainable from Ecoll
    label jSelectA = 0;
    //- Energy level maximazing expression gList[j]*pow(Ec - EElist[j], 1.5 - omega)
    label jSelectB = 0;

    scalar g = 0.0;
    scalar gMax = 0.0;

    //- Determine the maximum possible integer energy level immediately below Ec
    forAll(gList, i)
    {
       if (EElist[i] > Ec)
       {
           break;
       }

       jSelectA = i;

       //- Eq. 3.1.6 of Liechty thesis.
       g = gList[i]*pow(Ec - EElist[i], 1.5 - omega);

       if (gMax < g)
       {
           gMax = g;
           jSelectB = i;
       }
    }

    //- Liechty's procedure - step 3
    //  Minimum of jSelectA and jSelectB
    const label jSelect = min(jSelectA, jSelectB);

    //- Max. poss energy in list: list goes from 0 to jSelect
    const scalar EJ = EElist[jSelect];
    //- Max. poss degeneracy in list: list goes from 0 to jSelect
    const label gJ = gList[jSelect];
    //- Max. denominator of Liechty pdf for post-collision pdf
    const scalar denomMax = gJ*pow(Ec - EJ, 1.5 - omega);

    //- Acceptance - rejection based on Eq. 3.1.8 of Liechty thesis
    //- Post-collision electronic energy
    label jDash = 0;
    scalar prob = 0.0;

    do
    {
     //jDash = rndGen_.position<label>(0,jSelectA); OLD
       jDash = collisionRandomLabel(0, jSelectA);
       prob = gList[jDash]*pow(Ec - EElist[jDash], 1.5 - omega)/denomMax;

    } while(prob < collisionSample01());

    return jDash;

}


void Foam::dsmcCloud::dumpParticlePositions() const
{
    OFstream pObj
    (
        this->db().time().path()/"parcelPositions_"
      + this->name() + "_"
      + this->db().time().timeName() + ".obj"
    );

    forAllConstIter(dsmcCloud, *this, iter)
    {
        const dsmcParcel& p = iter();

        pObj<< "v " << p.position().x()
            << " "  << p.position().y()
            << " "  << p.position().z()
            << nl;
    }

    pObj.flush();
}


void Foam::dsmcCloud::reBuildCellOccupancy()
{
    buildCellOccupancy();
}


void Foam::dsmcCloud::insertParcelInCellOccupancy(dsmcParcel* p)
{
    // mem24 S2b: the table may be unsized/stale on the flat path
    materializeCellOccupancy();
    cellOccupancy_[p->cell()].append(p);
    cellOccupancy_[p->cell()].shrink();
}


void Foam::dsmcCloud::removeParcelFromCellOccupancy
(
    const label& cellMolId,
    const label& cell
)
{
    // mem24 S2b: the table may be unsized/stale on the flat path
    materializeCellOccupancy();

    DynamicList<dsmcParcel*> molsInCell(0);

    forAll(cellOccupancy_[cell], c)
    {
        if (c != cellMolId)
        {
            molsInCell.append(cellOccupancy_[cell][c]);
        }
    }

    molsInCell.shrink();
    cellOccupancy_[cell].clear();
    cellOccupancy_[cell].transfer(molsInCell);
}


// NEW DANIEL *****************************************************************
/*void Foam::dsmcCloud::resetHybrid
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
)
{
    Info << "Deleting (" << typeOfReset << ")" << endl;
    molsToDeleteHybrid(mesh_, *this, typeOfReset);

    const cellZoneMesh& cellZones = mesh_.cellZones();
    forAll(zonesToReset, zoneToResetI)
    {
        word regionName(zonesToReset[zoneToResetI]);
        label zoneId = cellZones.findZoneID(regionName);

        if (zoneId == -1)
        {
            FatalErrorIn("resetHybrid")
                << "Cannot find region: " << regionName << nl << "in: "
                << mesh_.time().constant()/"cellZones"
                << exit(FatalError);
        }

        const cellZone& zone = cellZones[zoneId];

        if (zone.size())
        {
            Info << "Lattice in zone: " << regionName << endl;

            forAll(zone, c)
            {
                const label& cellI = zone[c];

                List<tetIndices> cellTets = cloudCellFaces::tets
                (
                    mesh_,
                    cellI
                );

                forAll(cellTets, tetI)
                {
                    const tetIndices& cellTetIs = cellTets[tetI];

                    tetPointRef tet = cellTetIs.tet(mesh_);

                    scalar tetVolume = tet.mag();

                    forAll(typeIdList_, i)
                    {
                        const dsmcParcel::constantProperties& cP = this->constProps(i);

                        scalar numberDensity = numberDensitiesField[i][cellI];
                        scalar translationalTemperature = TtrInitial[cellI];
                        scalar rotationalTemperature = TtrInitial[cellI];
                        scalar vibrationalTemperature = TvInitial[i][cellI];
                        vector velocity = UInitial[cellI];

                        // Calculate the number of particles required
                        scalar particlesRequired = numberDensity*tetVolume;

                        // Only integer numbers of particles can be inserted
                        label nParticlesToInsert = label(particlesRequired);

                        // Add another particle with a probability proportional to the
                        // remainder of taking the integer part of particlesRequired
                        if
                        (
                            (particlesRequired - nParticlesToInsert)
                                > rndGen_.sample01<scalar>()
                        )
                        {
                            nParticlesToInsert++;
                        }

                        for (label pI = 0; pI < nParticlesToInsert; pI++)
                        {
                            point p = tet.randomPoint(rndGen_);

                            vector U = this->chapmanEnskogVelocityMiu
                            (
                                translationalTemperature,
                                cP.mass(),
                                B.value(),
                                qInitial[i][cellI],
                                tauInitial[i][cellI]
                            );

                            scalar ERot = this->equipartitionRotationalEnergy
                            (
                                rotationalTemperature,
                                cP.rotationalDegreesOfFreedom()
                            );

                            scalar EVib = this->equipartitionVibrationalEnergy
                            (
                                vibrationalTemperature,
                                cP.nVibrationalModes(),
                                i
                            );

                            U += velocity;

                            label newParcel = -1;

                            label classification = 0;

                            this->addNewParcel
                            (
                                p,
                                U,
                                ERot,
                                EVib,
                                cellI,
                                cellTetIs.face(),
                                cellTetIs.tetPt(),
                                i,
                                newParcel,
                                classification
                            );
                        }
                    }
                }
            }
        }
    }
    buildCellOccupancy();
}

void Foam::dsmcCloud::resetHybrid2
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
)
{
    Info << "Deleting (" << typeOfReset << ")" << endl;
    molsToDeleteHybrid(mesh_, *this, typeOfReset);

    const cellZoneMesh& cellZones = mesh_.cellZones();
    forAll(zonesToReset, zoneToResetI)
    {
        word regionName(zonesToReset[zoneToResetI]);
        label zoneId = cellZones.findZoneID(regionName);

        if (zoneId == -1)
        {
            FatalErrorIn("resetHybrid")
                << "Cannot find region: " << regionName << nl << "in: "
                << mesh_.time().constant()/"cellZones"
                << exit(FatalError);
        }

        const cellZone& zone = cellZones[zoneId];

        if (zone.size())
        {
            Info << "Lattice in zone: " << regionName << endl;

            forAll(zone, c)
            {
                const label& cellI = zone[c];

                List<tetIndices> cellTets = cloudCellFaces::tets
                (
                    mesh_,
                    cellI
                );

                forAll(cellTets, tetI)
                {
                    const tetIndices& cellTetIs = cellTets[tetI];

                    tetPointRef tet = cellTetIs.tet(mesh_);

                    scalar tetVolume = tet.mag();

                    forAll(typeIdList_, i)
                    {
                        const dsmcParcel::constantProperties& cP = this->constProps(i);

                        scalar numberDensity = numberDensitiesField[i][cellI];
                        scalar translationalTemperature = TtrInitial[cellI];
                        scalar rotationalTemperature = TtrInitial[cellI];
                        scalar vibrationalTemperature = TvInitial[i][cellI];
                        vector velocity = UInitial[cellI];

                        // Calculate the number of particles required
                        scalar particlesRequired = numberDensity*tetVolume;

                        // Only integer numbers of particles can be inserted
                        label nParticlesToInsert = label(particlesRequired);

                        // Add another particle with a probability proportional to the
                        // remainder of taking the integer part of particlesRequired
                        if
                        (
                            (particlesRequired - nParticlesToInsert)
                                > rndGen_.sample01<scalar>()
                        )
                        {
                            nParticlesToInsert++;
                        }

                        for (label pI = 0; pI < nParticlesToInsert; pI++)
                        {
                            point p = tet.randomPoint(rndGen_);

                            vector U = this->chapmanEnskogVelocity
                            (
                                translationalTemperature,
                                cP.mass(),
                                qInitial[i][cellI],
                                tauInitial[i][cellI]
                            );

                            scalar ERot = this->equipartitionRotationalEnergy
                            (
                                rotationalTemperature,
                                cP.rotationalDegreesOfFreedom()
                            );

                            scalar EVib = this->equipartitionVibrationalEnergy
                            (
                                vibrationalTemperature,
                                cP.nVibrationalModes(),
                                i
                            );

                            U += velocity;

                            label newParcel = -1;

                            label classification = 0;

                            this->addNewParcel
                            (
                                p,
                                U,
                                ERot,
                                EVib,
                                cellI,
                                cellTetIs.face(),
                                cellTetIs.tetPt(),
                                i,
                                newParcel,
                                classification
                            );
                        }
                    }
                }
            }
        }
    }
    buildCellOccupancy();
}

// Hybrid Reset----------------------------------------------------------------
void Foam::dsmcCloud::resetHybridMax
(
    volVectorField& UInitial,
    PtrList<volScalarField>& TtInitial,
    PtrList<volScalarField>& TrInitial,
    PtrList<volScalarField>& TvInitial,
    PtrList<volScalarField>& numberDensitiesField,
    word& typeOfReset,
    wordList& zonesToReset
)
{
    Info << "Deleting (" << typeOfReset << ")" << endl;
    molsToDeleteHybrid(mesh_, *this, typeOfReset);

    const cellZoneMesh& cellZones = mesh_.cellZones();
    for(label zoneToReset = 0; zoneToReset < zonesToReset.size(); zoneToReset++)
    {
        word regionName(zonesToReset[zoneToReset]);
        label zoneId = cellZones.findZoneID(regionName);

        if (zoneId == -1)
        {
            FatalErrorIn("resetHybridChapEnsk")
                << "Cannot find region: " << regionName << nl << "in: "
                << mesh_.time().constant()/"cellZones"
                << exit(FatalError);
        }

        const cellZone& zone = cellZones[zoneId];

        if (zone.size())
        {
            Info << "Lattice in zone: " << regionName << endl;

            forAll(zone, c)
            {
                const label& cellI = zone[c];

                List<tetIndices> cellTets = cloudCellFaces::tets
                (
                    mesh_,
                    cellI
                );

                forAll(cellTets, tetI)
                {
                    const tetIndices& cellTetIs = cellTets[tetI];

                    tetPointRef tet = cellTetIs.tet(mesh_);

                    scalar tetVolume = tet.mag();

                    forAll(typeIdList_, i)
                    {
                        const dsmcParcel::constantProperties& cP = this->constProps(i);

                        scalar numberDensity = numberDensitiesField[i][cellI];
                        scalar translationalTemperature = TtInitial[i][cellI];
                        scalar rotationalTemperature = TrInitial[i][cellI];
                        scalar vibrationalTemperature = TvInitial[i][cellI];
                        vector velocity = UInitial[cellI];

                        // Calculate the number of particles required
                        scalar particlesRequired = numberDensity*tetVolume;

                        // Only integer numbers of particles can be inserted
                        label nParticlesToInsert = label(particlesRequired);

                        // Add another particle with a probability proportional to the
                        // remainder of taking the integer part of particlesRequired
                        if
                        (
                            (particlesRequired - nParticlesToInsert)
                                > rndGen_.sample01<scalar>()
                        )
                        {
                            nParticlesToInsert++;
                        }

                        for (label pI = 0; pI < nParticlesToInsert; pI++)
                        {
                            point p = tet.randomPoint(rndGen_);

                            vector U = this->equipartitionLinearVelocity
                            (
                                translationalTemperature,
                                cP.mass()
                            );

                            scalar ERot = this->equipartitionRotationalEnergy
                            (
                                rotationalTemperature,
                                cP.rotationalDegreesOfFreedom()
                            );

                            scalar EVib = this->equipartitionVibrationalEnergy
                            (
                                vibrationalTemperature,
                                cP.nVibrationalModes(),
                                i
                            );

                            U += velocity;

                            label newParcel = -1;

                            label classification = 0;

                            this->addNewParcel
                            (
                                p,
                                U,
                                ERot,
                                EVib,
                                cellI,
                                cellTetIs.face(),
                                cellTetIs.tetPt(),
                                i,
                                newParcel,
                                classification
                            );
                        }
                    }
                }
            }
        }
    }
    buildCellOccupancy();
}


void Foam::dsmcCloud::resetHybridTra
(
    volVectorField& UInitial,
    PtrList<volScalarField>& TtInitial,
    PtrList<volScalarField>& TrInitial,
    PtrList<volScalarField>& TvInitial,
    PtrList<volScalarField>& numberDensitiesField,
    PtrList<volVectorField>& qtInitial,
    PtrList<volTensorField>& tauInitial,
    word& typeOfReset,
    wordList& zonesToReset
)
{
    Info << "Deleting (" << typeOfReset << ")" << endl;
    molsToDeleteHybrid(mesh_, *this, typeOfReset);

    const cellZoneMesh& cellZones = mesh_.cellZones();
    for(label zoneToReset = 0; zoneToReset < zonesToReset.size(); zoneToReset++)
    {
        word regionName(zonesToReset[zoneToReset]);
        label zoneId = cellZones.findZoneID(regionName);

        if (zoneId == -1)
        {
            FatalErrorIn("resetHybridChapEnsk")
                << "Cannot find region: " << regionName << nl << "in: "
                << mesh_.time().constant()/"cellZones"
                << exit(FatalError);
        }

        const cellZone& zone = cellZones[zoneId];

        if (zone.size())
        {
            Info << "Lattice in zone: " << regionName << endl;

            forAll(zone, c)
            {
                const label& cellI = zone[c];

                List<tetIndices> cellTets = cloudCellFaces::tets
                (
                    mesh_,
                    cellI
                );

                forAll(cellTets, tetI)
                {
                    const tetIndices& cellTetIs = cellTets[tetI];

                    tetPointRef tet = cellTetIs.tet(mesh_);

                    scalar tetVolume = tet.mag();

                    forAll(typeIdList_, i)
                    {
                        const dsmcParcel::constantProperties& cP = this->constProps(i);

                        scalar numberDensity = numberDensitiesField[i][cellI];
                        scalar translationalTemperature = TtInitial[i][cellI];
                        scalar rotationalTemperature = TrInitial[i][cellI];
                        scalar vibrationalTemperature = TvInitial[i][cellI];
                        vector velocity = UInitial[cellI];

                        // Calculate the number of particles required
                        scalar particlesRequired = numberDensity*tetVolume;

                        // Only integer numbers of particles can be inserted
                        label nParticlesToInsert = label(particlesRequired);

                        // Add another particle with a probability proportional to the
                        // remainder of taking the integer part of particlesRequired
                        if
                        (
                            (particlesRequired - nParticlesToInsert)
                                > rndGen_.sample01<scalar>()
                        )
                        {
                            nParticlesToInsert++;
                        }

                        for (label pI = 0; pI < nParticlesToInsert; pI++)
                        {
                            point p = tet.randomPoint(rndGen_);

                            vector U = this->chapmanEnskogVelocity
                            (
                                translationalTemperature,
                                cP.mass(),
                                qtInitial[i][cellI],
                                tauInitial[i][cellI]
                            );

                            scalar ERot = this->equipartitionRotationalEnergy
                            (
                                rotationalTemperature,
                                cP.rotationalDegreesOfFreedom()
                            );

                            scalar EVib = this->equipartitionVibrationalEnergy
                            (
                                vibrationalTemperature,
                                cP.nVibrationalModes(),
                                i
                            );

                            U += velocity;

                            label newParcel = -1;

                            label classification = 0;

                            this->addNewParcel
                            (
                                p,
                                U,
                                ERot,
                                EVib,
                                cellI,
                                cellTetIs.face(),
                                cellTetIs.tetPt(),
                                i,
                                newParcel,
                                classification
                            );
                        }
                    }
                }
            }
        }
    }
    buildCellOccupancy();
}*/

void Foam::dsmcCloud::resetHybridTraRotVib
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
)
{
    //Info << "Deleting (" << typeOfReset << ")" << endl;
    //scalar time1_ = mesh_.time().elapsedCpuTime();
    //molsToDelete(mesh_, *this, typeOfReset);
    //scalar time2_ = mesh_.time().elapsedCpuTime();
    //Pout << "Proc " << UPstream::myProcNo() << " deletion time: " << time2_ - time1_ << "s (" << time1_ << ", " << time2_ << ")" << nl << endl;

    const cellZoneMesh& cellZones = mesh_.cellZones();
    forAll(zonesToReset, zoneToResetI)
    {
        List<scalar> massToIntroduce(TvInitial.size(), 0.0);//////////////
        List<scalar> massIntroduced(TvInitial.size(), 0.0);///////////////
        word regionName(zonesToReset[zoneToResetI]);
        label zoneId = cellZones.findZoneID(regionName);

        if (zoneId == -1)
        {
            FatalErrorIn("resetHybrid")
                << "Cannot find region: " << regionName << nl << "in: "
                << mesh_.time().constant()/"cellZones"
                << exit(FatalError);
        }

        const cellZone& zone = cellZones[zoneId];

        if (zone.size())
        {
            Info << "\nInserting particles in" << endl;

            forAll(zone, c)
            {
                const label cellI = zone[c];
                forAll(typeIdList_, i)  ////////////////////////////////
                {                       ////////////////////////////////
                    massToIntroduce[i] += numberDensitiesField[i][cellI]*mesh_.V()[cellI];
                }                       ////////////////////////////////
                List<tetIndices> cellTets = cloudCellFaces::tets
                (
                    mesh_,
                    cellI
                );

                forAll(cellTets, tetI)
                {
                    const tetIndices& cellTetIs = cellTets[tetI];

                    tetPointRef tet = cellTetIs.tet(mesh_);

                    const scalar tetVolume = tet.mag();

                    forAll(typeIdList_, i)
                    {
                        scalar numberDensity = numberDensitiesField[i][cellI];
                        scalar translationalTemperature = TtInitial[i][cellI];
                        scalar rotationalTemperature = TrInitial[i][cellI];
                        scalar vibrationalTemperature = TvInitial[i][cellI];
                        vector velocity = UInitial[cellI];

                        // Calculate the number of particles required
                        scalar particlesRequired = numberDensity*tetVolume;

                        // Only integer numbers of particles can be inserted
                        label nParticlesToInsert = label(particlesRequired);

                        // Add another particle with a probability proportional to the
                        // remainder of taking the integer part of particlesRequired
                        if
                        (
                            (particlesRequired - nParticlesToInsert)
                                > rndGen_.sample01<scalar>()
                        )
                        {
                            nParticlesToInsert++;
                        }

                        massIntroduced[i] += nParticlesToInsert;///////////////

                        for (label pI = 0; pI < nParticlesToInsert; pI++)
                        {
                            point p = tet.randomPoint(rndGen_);

                            vector U = vector::zero;

                            scalar ERot = 0.0;

                            labelList vibLevel
                            (
                                constProps(i).thetaV().size(),
                                0
                            );

                            label ELevel = 0; // TODO by generalisedChapmanEnskog

                            generalisedChapmanEnskog
                            (
                                i,
                                translationalTemperature,
                                rotationalTemperature,
                                vibrationalTemperature,
                                constProps(i).mass(),
                                DInitial[i][cellI],
                                qtInitial[i][cellI],
                                qrInitial[i][cellI],
                                qvInitial[i][cellI],
                                tauInitial[i][cellI],
                                ERot,
                                vibLevel,
                                U
                            );

                            U += velocity;

                            label newParcel = -1;

                            label classification = 0;

                            const scalar RWF = coordSystem().RWF(cellI);

                            addNewParcel
                            (
                                p,
                                U,
                                RWF,
                                ERot,
                                ELevel,
                                cellI,
                                cellTetIs.face(),
                                cellTetIs.tetPt(),
                                i,
                                newParcel,
                                classification,
                                vibLevel
                            );
                        }
                    }
                }
            }
        }

        Info<< "      Zone: " << regionName << endl;

        forAll(typeIdList_, i)
        {
            const scalar mass = this->constProps(i).mass();
            massToIntroduce[i] *= mass * nParticle();
            massIntroduced[i] *= mass * nParticle();
            Info<< "        Specie " << typeIdList_[i]
                << ", mTI: "
                << massToIntroduce[i] << "; mI: " << massIntroduced[i]
                << " (" << 100.0 * (massIntroduced[i]
                / (massToIntroduce[i] + VSMALL) - 1.0) << "% off)" << endl;
        }

        Info<< endl;
    }

    buildCellOccupancy();
}

/*void Foam::dsmcCloud::resetHybridTraRotVib2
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
)
{
    Info << "Deleting (" << typeOfReset << ")" << endl;
    molsToDeleteHybrid(mesh_, *this, typeOfReset);

    const cellZoneMesh& cellZones = mesh_.cellZones();
    forAll(zonesToReset, zoneToResetI)
    {
        word regionName(zonesToReset[zoneToResetI]);
        label zoneId = cellZones.findZoneID(regionName);

        if (zoneId == -1)
        {
            FatalErrorIn("resetHybrid")
                << "Cannot find region: " << regionName << nl << "in: "
                << mesh_.time().constant()/"cellZones"
                << exit(FatalError);
        }

        const cellZone& zone = cellZones[zoneId];

        if (zone.size())
        {
            Info << "Lattice in zone: " << regionName << endl;

            forAll(zone, c)
            {
                const label& cellI = zone[c];

                List<tetIndices> cellTets = cloudCellFaces::tets
                (
                    mesh_,
                    cellI
                );

                forAll(cellTets, tetI)
                {
                    const tetIndices& cellTetIs = cellTets[tetI];

                    tetPointRef tet = cellTetIs.tet(mesh_);

                    scalar tetVolume = tet.mag();

                    forAll(typeIdList_, i)
                    {
                        const dsmcParcel::constantProperties& cP = this->constProps(i);

                        scalar numberDensity = numberDensitiesField[i][cellI];
                        scalar translationalTemperature = TtInitial[i][cellI];
                        scalar rotationalTemperature = TrInitial[i][cellI];
                        scalar vibrationalTemperature = TvInitial[i][cellI];
                        vector velocity = UInitial[cellI];

                        // Calculate the number of particles required
                        scalar particlesRequired = numberDensity*tetVolume;

                        // Only integer numbers of particles can be inserted
                        label nParticlesToInsert = label(particlesRequired);

                        // Add another particle with a probability proportional to the
                        // remainder of taking the integer part of particlesRequired
                        if
                        (
                            (particlesRequired - nParticlesToInsert)
                                > rndGen_.sample01<scalar>()
                        )
                        {
                            nParticlesToInsert++;
                        }

                        for (label pI = 0; pI < nParticlesToInsert; pI++)
                        {
                            point p = tet.randomPoint(rndGen_);

                            vector U;

                            scalar ERot;
                            scalar EVib;

                            this->generalisedChapmanEnskog2
                            (
                                i,
                                translationalTemperature,
                                rotationalTemperature,
                                vibrationalTemperature,
                                cP.mass(),
                                DInitial[i][cellI],
                                qtInitial[i][cellI],
                                qrInitial[i][cellI],
                                qvInitial[i][cellI],
                                tauInitial[i][cellI],
                                ERot,
                                EVib,
                                U
                            );

                            U += velocity;

                            label newParcel = -1;

                            label classification = 0;

                            this->addNewParcel
                            (
                                p,
                                U,
                                ERot,
                                EVib,
                                cellI,
                                cellTetIs.face(),
                                cellTetIs.tetPt(),
                                i,
                                newParcel,
                                classification
                            );
                        }
                    }
                }
            }
        }
    }
    buildCellOccupancy();
}*/


void Foam::dsmcCloud::resetHybridWhenUpdated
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
)
{
    /*Info << "Deleting (" << typeOfReset << ")" << endl;
    scalar time1_ = mesh_.time().elapsedCpuTime();
    molsToDeleteHybrid(mesh_, *this, typeOfReset);
    scalar time2_ = mesh_.time().elapsedCpuTime();

    const cellZoneMesh& cellZones = mesh_.cellZones();
    List<scalar> massToIntroduce(TvInitial.size(), 0.0);//////////////
    List<scalar> massIntroduced(TvInitial.size(), 0.0);///////////////

    label zoneId = cellZones.findZoneID(zoneToReset);

    if(zoneId == -1)
    {
        FatalErrorIn("resetHybrid")
            << "Cannot find region: " << zoneToReset << nl << "in: "
            << mesh_.time().constant()/"cellZones"
            << exit(FatalError);
    }

    const cellZone& zone = cellZones[zoneId];

    if (zone.size())
    {
        Info << "Lattice in zone: " << zoneToReset << endl;

        forAll(zone, c)
        {
            const label& cellI = zone[c];
            forAll(typeIdList_, i)  ////////////////////////////////
            {                       ////////////////////////////////
                massToIntroduce[i] += numberDensitiesField[i][cellI]
                    * mesh_.V()[cellI];
            }                       ////////////////////////////////
            List<tetIndices> cellTets = cloudCellFaces::tets
            (
                mesh_,
                cellI
            );

            forAll(cellTets, tetI)
            {
                const tetIndices& cellTetIs = cellTets[tetI];

                tetPointRef tet = cellTetIs.tet(mesh_);

                scalar tetVolume = tet.mag();

                forAll(typeIdList_, i)
                {
                    const dsmcParcel::constantProperties& cP = this->constProps(i);

                    scalar numberDensity = numberDensitiesField[i][cellI];
                    scalar translationalTemperature = TtInitial[i][cellI];
                    scalar rotationalTemperature = TrInitial[i][cellI];
                    scalar vibrationalTemperature = TvInitial[i][cellI];
                    vector velocity = UInitial[cellI];

                    // Calculate the number of particles required
                    scalar particlesRequired = numberDensity*tetVolume;

                    // Only integer numbers of particles can be inserted
                    label nParticlesToInsert = label(particlesRequired);

                    // Add another particle with a probability proportional to the
                    // remainder of taking the integer part of particlesRequired
                    if
                    (
                        (particlesRequired - nParticlesToInsert)
                            > rndGen_.scalar01()
                    )
                    {
                        nParticlesToInsert++;
                    }
                    massIntroduced[i] += nParticlesToInsert;///////////////
                    for (label pI = 0; pI < nParticlesToInsert; pI++)
                    {
                        point p = tet.randomPoint(rndGen_);

                        vector U;

                        scalar ERot;
                        scalar EVib;

                        this->generalisedChapmanEnskog
                        (
                            i,
                            translationalTemperature,
                            rotationalTemperature,
                            vibrationalTemperature,
                            cP.mass(),
                            DInitial[i][cellI],
                            qtInitial[i][cellI],
                            qrInitial[i][cellI],
                            qvInitial[i][cellI],
                            tauInitial[i][cellI],
                            ERot,
                            EVib,
                            U
                        );

                        U += velocity;

                        label newParcel = 0;

                        label classification = 0;

                        this->addNewParcel
                        (
                            p,
                            U,
                            ERot,
                            EVib,
                            cellI,
                            cellTetIs.face(),
                            cellTetIs.tetPt(),
                            i,
                            newParcel,
                            classification
                        );
                    }
                }
            }
        }
    }
    Info << "For zone " + zoneToReset + ":" << endl;
    forAll(typeIdList_, i)
    {
        scalar mass = this->constProps(i).mass();
        massToIntroduce[i] *= mass*nParticle();
        massIntroduced[i] *= mass*nParticle();
        Info << "  Specie " << i << ", mTI: "
            << massToIntroduce[i] << "; mI: " << massIntroduced[i]
            << nl << "\t(" << 100.0 * (massIntroduced[i]
            / (massToIntroduce[i] + VSMALL) - 1.0) << "% off)" << endl;
    }

    buildCellOccupancy();*/
}


void Foam::dsmcCloud::shockReset()
{
    label nDsmcParticles = this->size();
    reduce(nDsmcParticles, sumOp<label>());

    const IOdictionary& shockDict
    (
        IOobject
        (
            "shockDict",
            mesh_.time().system(),
            mesh_,
            IOobject::MUST_READ_IF_MODIFIED,
            IOobject::NO_WRITE
        )
    );

    scalar initialParticles = readScalar(shockDict.lookup("initialParticles"));
    scalar maxPercentageParticles = readScalar(shockDict.lookup("maxPercentageParticles"));
    scalar rhoLeft = readScalar(shockDict.lookup("rhoLeft"));
    scalar rhoRight = readScalar(shockDict.lookup("rhoRight"));
    scalar xLeft = readScalar(shockDict.lookup("xLeft"));
    scalar xRight = readScalar(shockDict.lookup("xRight"));
    scalar areaTube = readScalar(shockDict.lookup("areaTube"));

    scalar maxDeltaParticles = maxPercentageParticles * initialParticles / 100.0;

    scalar deltaParticles = nDsmcParticles - initialParticles;
    Info << "deltaParticles [%]: " << 100.0 * deltaParticles / initialParticles
        << nl << "updating:" << (mag(deltaParticles) >= maxDeltaParticles)
        << endl;

    scalar deltaXTonParticles = deltaParticles * this->constProps(0).mass()
        / areaTube / (rhoRight - rhoLeft);
    Info << "deltaX/nEqParticles: " << deltaXTonParticles << endl;

    if (mag(deltaParticles) >= maxDeltaParticles)
    {
        for (label cellI=0; cellI<mesh_.nCells(); ++cellI)
        {
            const List<dsmcParcel*>& parcelsInCell
                = cellOccupancy_[cellI];

            scalar deltaX = deltaXTonParticles*nParticles(cellI); // NEW VINCENT

            forAll(parcelsInCell, pIC)
            {
                dsmcParcel* p = parcelsInCell[pIC];

                // deltaX > 0: if position > xRight + deltaX => out of domain
                // deltaX < 0: if position < xLeft + deltaX => out of domain
                if
                (
                    (p->classification() < 1000)
                    &&
                    (
                        (p->position().x() < xLeft + deltaX)
                            || (p->position().x() > xRight + deltaX)
                    )
                )
                {
                    p->setClassification(p->classification() + 2000);
                    dsmcParcel* pPtr = new dsmcParcel(*p);
                    addParticle(pPtr);
                    p->setClassification(p->classification() - 2000);
                }
            }
        }

        forAllIter(dsmcCloud, *this, iter)
        {
            dsmcParcel& p = iter();

            if (p.classification() > 1000)
            {
                p.setClassification(p.classification() - 2000);
            }
            else
            {
                p.position().x() += deltaXTonParticles*nParticles(p.cell()); // NEW VINCENT

                if ((p.position().x() > xRight) || (p.position().x() < xLeft))
                {
                    deleteParticle(p);
                }
            }
        }

        buildCellOccupancy();
    }
}
// END NEW DANIEL *************************************************************


bool Foam::dsmcCloud::read()
{
    if (regIOobject::read())
    {
        return true;
    }
    else
    {
        return false;
    }
}


// ************************************************************************* //
