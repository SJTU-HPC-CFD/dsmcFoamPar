/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2026 hyStrath
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of hyStrath, a derivative work of OpenFOAM.
    hyStrath is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.
    hyStrath is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.
\*---------------------------------------------------------------------------*/

#ifndef dsmcReplicatedMesh_H
#define dsmcReplicatedMesh_H

#include "dsmcMemProfile.H"
#include "fvMesh.H"
#include "labelList.H"
#include "Pstream.H"
#include <mpi.h>
#include <fstream>
#include <cstdint>

namespace Foam
{
class dsmcCloud;
class dsmcParcel;

class dsmcReplicatedMesh
{
public:
    enum MigrationProfileContext
    {
        migrationProfileOther = 0,
        migrationProfileRegular = 1,
        migrationProfileDLB = 2,
        migrationProfileOutput = 3,
        migrationProfileManual = 4,
        migrationProfileInitial = 5
    };

    enum CostTerm { repart, collState, particleMig, rebuildCells, postOcc, postCompact, accMig, nCostTerms };

private:
    bool profileParallelPhases_ = false;
    long long phaseSteps_ = 0;
    double phaseWall_ = 0, phaseWait_ = 0, phaseWork_ = 0;
    bool stepTrace_ = false;
    bool includeFullCost_ = true;
    bool diagCosts_ = false;
    bool measureEvents_ = false;
    bool dumpInputs_ = false;
    label dumpsWritten_ = 0;
    label eventNumber_ = -1, eventOwnerVersion_ = -1;
    label eventChanged_ = 0;
    const char* eventType_ = nullptr;
    mutable scalar eventCosts_[nCostTerms] = {};
    mutable bool executed_[nCostTerms] = {};
    scalar peakSums_[nCostTerms] = {};
    label executionCounts_[nCostTerms] = {};
    long long eventMigrated_ = 0;
    scalar autoRebalanceFullAcceptCostSum_ = 0;
    label completedFullCostEvents_ = 0;
    mutable scalar traceEventWork_ = 0;
    bool traceStarted_ = false;
    void finishDLBStep(scalar work);

    dsmcCloud& cloud_;
    const fvMesh& mesh_;
    labelList cellFaceOffsets_, cellFaceIndices_;
    labelList cellOwner_;
    DynamicList<label> myCells_;
    MPI_Request dsmcCountsReq_ = MPI_REQUEST_NULL;
    bool dsmcCountsPosted_ = false;
    label localParticleCount_;
    mutable labelList allParticleCounts_;
    label lastPostMigrationLocalCount_ = 0;
    label lastPostMigrationStep_ = -1;
    label lastPostMigrationPhase_ = migrationProfileOther;
    bool skippedRegularPost_ = false;
    void saveMigrationCount();

    scalar migrationWallTime_;
    scalar migrationPackWallTime_;
    scalar migrationLocalPrepWallTime_;
    scalar migrationSizeExchangeWallTime_;
    scalar migrationRequestPostWallTime_;
    scalar migrationWaitWallTime_;
    scalar migrationDeserializeWallTime_;
    scalar migrationCandidateGatherWallTime_;
    scalar migrationPostWallTime_;
    scalar updateParticleCountsWallTime_;
    label migrationCalls_;
    scalar evolveStepTime_;
    label evolveTimeSteps_;

    label migrationProfileContext_;
    scalar migrationCommWallTime_;
    scalar regularMigrationWallTime_;
    scalar regularMigrationCommWallTime_;
    scalar dlbMigrationWallTime_;
    scalar dlbMigrationCommWallTime_;
    scalar outputMigrationWallTime_;
    scalar outputMigrationCommWallTime_;
    scalar outputGatherCommWallTime_;
    scalar manualMigrationWallTime_;
    scalar manualMigrationCommWallTime_;
    scalar initialMigrationWallTime_;
    scalar initialMigrationCommWallTime_;
    scalar otherMigrationWallTime_;
    scalar otherMigrationCommWallTime_;

    bool active_;
    label nProcs_;
    label myRank_;
    void migrateByOwner(bool outputFallback);
    label migrateInterval_;
    label stepCounter_;
    label outputMoveAuditStep_ = -1;
    bool outputMoveSkipped_ = false;
    std::uint64_t outputMoveOrder_ = 0;
    label rebalanceCount_;
    label totalCellsChanged_;
    label totalParcelsMigrated_;

    // ---- Phase C: auto DLB ----
    bool autoDLBEnabled_;
    scalar imbalanceThreshold_;         // threshold trigger: max/min > this
    label dlbSteps_;                    // evaluation interval (steps)
    label sarSteps_;                    // minimum accumulated steps before SAR checks
    word autoDLBTriggerMode_;           // cumulative or legacyWindow
    labelList forcedDLBSteps_;          // optional deterministic DLB trigger steps
    label lastAutoRebalanceStep_;      // step of last auto rebalance
    label autoRebalanceCount_;         // number of auto rebalances performed

    // ParDSMC3D-style trend-based trigger (SAR)
    scalar productiveTime_;            // cumulative move+coll time in eval window
    scalar lastEvolveTime_;            // evolveStepTime_ snapshot for delta
    scalar lastMigrationTime_;         // migrationWallTime_ snapshot for delta
    scalar tidl_;                      // cumulative idle time across eval periods
    scalar tdecps_;                    // cumulative decomposition wall time
    scalar w1_, w2_;                   // previous / current avg idle rate
    label ndecps_;                     // steps in current eval window
    label sarEvalSteps_;               // steps in current SAR sampling window
    label nEvalPeriods_;              // number of eval periods since last trigger
    scalar sar_;                       // trend metric: sar > 0 triggers DLB

    // DLB diagnostics
    label postDLBSnapshotCountdown_;
    scalarList lastDLBMoveT_;
    scalarList lastDLBCollT_;
    label autoRebalanceChecks_;
    label autoRebalanceTriggeredChecks_;
    scalar autoRebalanceWallTime_;
    scalar autoRebalanceCheckWallTime_;
    scalar autoRebalanceRepartWallTime_;
    scalar autoRebalanceMigrationWallTime_;
    scalar autoRebalanceWriteWallTime_;
    scalar autoRebalancePostDiagWallTime_;
    scalar autoRebalanceExplicitCommWallTime_;

    // Particle-count exponent for the DLB proxy: w = N^alpha
    scalar dlbAlpha_;
    // ---- Async migration state ----
    bool asyncMigrationPending_;
    List<char> asyncSendBuf_;          // kept alive until Waitall
    List<char> asyncRecvBuf_;
    label asyncRecvSize_;
    // clean N1: per-peer received byte counts.  In the multi-rank non-flat
    // path asyncRecvBuf_ is a concatenation of per-peer streams, each with
    // its own <parcel count> header, so the reader must split it by these
    // sizes (reading a single count would drop the other peers' records).
    labelList asyncRecvSizes_;
    DynamicList<MPI_Request> asyncReqs_;

    bool useFlatTransfer_;                // flat POD buffer serialization
    // mem24 S3 option A: bounded-batch DLB migration (see
    // migrateParticlesBatched); 0 bytes = today's code path
    Switch deleteBeforeUnpack_{false}, releaseSendBeforeUnpack_{false};
    label dlbMigBatchBytes_;              // bytes per destination per round
    label transferChunkBytes_;            // maximum bytes per MPI transfer chunk
    // §36 A/B switches (default true = the §36 behaviour).  Both default
    // on; set false in controlDict to emulate the pre-§36 code path so the
    // same binary can measure each item against its own control.
    bool migTakeOrderedParcels_;          // §36.1 zero-copy ordered table
    bool migReuseMigBuffers_;             // §36.2 persistent migrate buffers
    word writeMode_;                      // gathered or processor
    mutable label processorWriteDecompVersion_;
    mutable word processorWriteMeshInstance_;

    // ---- Wall-time trigger metric (worklog dlb_further_opt.md §5.6) ----
    bool triggerWallTime_;                // replicatedMeshDLBTriggerWallTime
    scalar lastStepWallTime_;             // full wall of the previous iteration
                                          // (set by the solver main loop)
    scalar stepFullWallCum_;              // cumulative per-rank full iteration wall
    scalar lastStepWait_;                 // collective-wait delta of the previous
                                          // accounted step (paired with
                                          // lastStepWallTime_)
    scalar lastSizeExchangeWall_;         // wait-accumulator snapshots
    scalar lastWaitWall_;
    scalar lastUpcWall_;

    // ---- Futile-rebalance back-off (worklog dlb_further_opt.md §5.3) ----
    bool backOffEnabled_;                 // replicatedMeshDLBBackOff
    word backOffCriterion_;
    scalar backOffChangedRatio_;          // eps: ownership-change ratio floor
    scalar backOffTol_;                   // imbalance improvement tolerance
    label backOffFutileRuns_;             // consecutive futile rebalances
    label backOffSkipChecks_;             // checks to skip once in back-off
    scalar backOffEscalate_;              // safety valve (x threshold)
    label backOffRemaining_;              // checks remaining in back-off
    label futileCount_;
    scalar lastExecChangedRatio_;         // nChanged/nCells of last executed DLB
    scalar lastExecImbalance_;            // imbalance that triggered last DLB

    // ---- §45 P0: per-cell cost 观测（worklog §45） ----
    word cellCostMode_;                   // off | observe | weighted (§45 P3)
    label cellCostDumpEvery_;             // 每 N 个 DLB 事件 dump 一次（1=每次）
    label cellCostDumpCount_;             // 已 dump 窗口数
    label cellCostEventCount_;            // 已发生 DLB 事件数（含未 dump 事件）
    scalarList cellCostCoeffs_;           // §45 P3: weighted vwgt 系数 (A,B,C)
    // §45 P2: 受控迁移干预入口（observe-only 实验用，默认空=关闭）
    fileName cellCostInterveneFile_;      // owner 覆盖文件（"cellIdx owner" 两列）
    label cellCostInterveneEvent_;        // 第几个 DLB 事件应用（默认 2）
    bool cellCostInterveneDone_;          // 已应用标志
    List<label> cellCostInterveneOwner_;  // 覆盖表（全局 cell 号 → owner）
    List<scalar> cellCostQ_;              // 窗口内每 cell 候选和
    List<scalar> cellCostP_;              // 事件帧 per-cell 粒子快照（诊断）
    List<label> cellCostQtouched_;        // 触及过的 cell（掩码去重后追加）
    List<bool> cellCostTouchedMask_;      // 本窗口触及掩码（防列表无界增长）
    bool workFeedbackK_;
    word workFeedbackMode_;
    scalar integralAlpha_, integralGamma_, deadband_, maxStepFactor_;
    scalar scaleMin_, scaleMax_;
    List<scalar> workFeedbackLogScale_;
    label lastFeedbackStep_ = 0;
    struct FeedbackStats
    {
        label deadbandRanks = 0, clampedRanks = 0;
        label maxWorkRank = -1, minWorkRank = -1;
    };
    enum ProposalOutcome { AcceptedChanged, AcceptedNoChange, Rejected };
    label cellWeightK_;                   // 基础 cell 权重 k（§17/§42）

    // (Phase B) construct myCells_ from cellOwner_
    void rebuildMyCells();

    // Per-rank step-wall diagnostic at check time (§5.6)
    void printPerRankStepWall() const;

    // Verify that the replicated owner map and this rank's local view agree.
    // This is intentionally called only after an executed DLB repartition.
    void validateCellOwnerMap(const char* context) const;

    void addMigrationProfileSample(const scalar wallTime, const scalar commTime);
    void addAutoRebalanceCommTime(const scalar commTime);

    // Phase C: ParMETIS AdaptiveRepart — parallel incremental repartitioning
    // that minimises data movement while rebalancing vertex weights.
    //- comm_further_opt.md §7: checkImbalance selects the ParMETIS mode
    //- (PartKway when > hybridThreshold, AdaptiveRepart otherwise)
    ProposalOutcome reassignByParMetisAdaptiveRepart
    (
        scalar checkImbalance, label& nChanged, FeedbackStats& stats
    );

    // Restore a processor-write checkpoint selected by dsmcFoam+ at startup.
    bool restoreProcessorCheckpoint();

public:
    dsmcReplicatedMesh(dsmcCloud& cloud, const fvMesh& mesh);
    ~dsmcReplicatedMesh();

    inline const labelList& cellOwner() const { return cellOwner_; }
    inline bool isMyCell(const label cellI) const
        { return cellOwner_[cellI] == myRank_; }
    inline const DynamicList<label>& myCells() const { return myCells_; }
    inline bool active() const { return active_; }
    inline label myRank() const { return myRank_; }
    inline label nProcs() const { return nProcs_; }

    void initialize();

    // Phase A: static cellOwner decomposition
    void computeCellOwnerScotch();
    // Phase A: initial particle distribution (delete non-owned, no MPI)
    void distributeInitialParticles();
    // Phase A: particle migration (synchronous)
    void migrateParticlesByCellOwner();
    void alignProcessorOutputOwners();
    label outputMoveAuditStep() const { return outputMoveAuditStep_; }
    bool outputMoveSkipped() const { return outputMoveSkipped_; }
    std::uint64_t outputMoveOrder() const { return outputMoveOrder_; }
    static std::uint64_t appendOrigin(std::uint64_t h, label proc, label id)
    {
        const std::uint64_t prime = 1099511628211ULL;
        return ((h ^ std::uint32_t(proc))*prime ^ std::uint32_t(id))*prime;
    }
    // mem24 S3 option A: DLB migration in bounded rounds (flat synchronous path)
private:
    bool needsExtendedTransfer(bool gathering = false) const;
    static label writeMigrationFrame(Ostream&, const dsmcParcel&, label ordinal, bool allowFlat);
    static dsmcParcel* readMigrationFrame(const polyMesh&, Istream&, label, label, label);
public:
    void migrateParticlesBatched();
    // Phase A: async migration — begin (serialize + Isend/Irecv, non-blocking)
    void migrateBegin();
    // Phase A: async migration — finish (Waitall + deserialize + append)
    void migrateFinish();
    // Phase A: particle count sync
    void updateParticleCounts();
    void refreshMigrationCounts() const;
    void markRegularMigration(bool begin);
    bool deferRegularCounts();

    inline bool asyncMigrationPending() const { return asyncMigrationPending_; }
    // memory_opt.md 27.3: owner-only collision state (sigmaTcRMax_ and
    // collisionSelectionRemainder_ of dsmcCloud) of the cells that changed
    // owner is sent from the old owner to the new owner.  oldOwnedCells is
    // myCells_ as it was before the owner map was updated (ascending).
    // Collective over MPI_COMM_WORLD; call it on every rank, right after
    // an owner-map change that left myCells_ rebuilt.  Controls (controlDict):
    //   replicatedMeshCollisionStateMigrate  (default true)  fix on/off
    void migrateCollisionState
    (
        const labelList& oldOwnedCells,
        const char* context
    );

    // Phase C: automatic DLB — called once per step; checks trigger & executes
    void autoRebalance();
    void accumulateCellCostCandidates(const labelList& cells, const labelList& counts);   // §45 P0; cloudarrays 3c: parallel (cell, count) lists
    void dumpCellCostWindow
    (
        const label currentStep,
        const labelList& globalCellParticles
    );                                                        // §45 P0
    inline bool cellCostObserve() const { return cellCostMode_ == "observe"; }
    void writeCellOwner() const;
    void writeGatheredCloudOnRank0() const;
    bool processorWriteEnabled() const;
    void writeProcessorOutput() const;

    // ---- inline accessors ----
    inline scalar migrationWallTime() const { return migrationWallTime_; }
    inline label migrationCalls() const { return migrationCalls_; }
    inline label migrateInterval() const { return migrateInterval_; }
    inline label stepCounter() const { return stepCounter_; }
    inline void advanceStepCounter() { ++stepCounter_; }

    inline label rebalanceCount() const { return rebalanceCount_; }
    inline void addEvolveTime(scalar dt) { evolveStepTime_ += dt; ++evolveTimeSteps_; }
    inline bool autoDLBEnabled() const { return autoDLBEnabled_; }
    inline label autoRebalanceCount() const { return autoRebalanceCount_; }
    inline scalar commDLBWallTime() const
    {
        return dlbMigrationCommWallTime_ + autoRebalanceExplicitCommWallTime_;
    }
    inline scalar commOutputWallTime() const
    {
        return outputMigrationCommWallTime_ + outputGatherCommWallTime_;
    }
    inline scalar commTotalWallTime() const
    {
        return regularMigrationCommWallTime_
             + commDLBWallTime()
             + commOutputWallTime()
             + manualMigrationCommWallTime_
             + initialMigrationCommWallTime_
             + otherMigrationCommWallTime_;
    }
    inline scalar dlbNonCommWallTime() const
    {
        const scalar nonComm =
            autoRebalanceWallTime_
          - autoRebalanceExplicitCommWallTime_
          - dlbMigrationCommWallTime_;
        return nonComm > scalar(0.0) ? nonComm : scalar(0.0);
    }
    inline label migrationProfileContext() const { return migrationProfileContext_; }
    // §28: evolve-residual attribution (read by the cloud profile).
    inline scalar updateParticleCountsWallTime() const
    {
        return updateParticleCountsWallTime_;
    }
    // §33: per-rank residual table (DLB migration wall, total).
    inline scalar autoRebalanceMigrationWallTime() const
    {
        return autoRebalanceMigrationWallTime_;
    }
    inline void setMigrationProfileContext(const label context)
    {
        migrationProfileContext_ = context;
    }
    bool activeCostEvent(label event, label version) const
    {
        return eventNumber_ >= 0 && eventNumber_ == event && eventOwnerVersion_ == version
            && event == autoRebalanceCount_ && version == rebalanceCount_ + autoRebalanceCount_;
    }
    // Same cumulative counters as the paired end-of-step wait delta.
    scalar traceWaitSnapshot() const
    {
        return stepTrace_ ? migrationSizeExchangeWallTime_ + migrationWaitWallTime_
            + updateParticleCountsWallTime_ : 0;
    }
    void reportCost(label event, label version, CostTerm term, scalar wall, scalar waitStart) const;
    inline void setLastStepWallTime(const scalar t)
    {
        lastStepWallTime_ = t;
        // §17.5 fix: pair the collective wait with the SAME iteration as
        // the wall.  The wait delta was previously computed inside
        // autoRebalance (mid-iteration), so a DLB executed later in that
        // iteration deposited its migration-storm wait into the NEXT
        // step's delta: post-DLB step 1 showed the storm wall as "work"
        // (~30s) and step 2 clamped to 0 (storm wait > normal wall).
        // This setter is called at the end of each iteration, after every
        // collective, so wall(N) and wait(N) pair exactly.
        lastStepWait_ =
            (migrationSizeExchangeWallTime_ - lastSizeExchangeWall_)
          + (migrationWaitWallTime_ - lastWaitWall_)
          + (updateParticleCountsWallTime_ - lastUpcWall_);
        lastSizeExchangeWall_ = migrationSizeExchangeWallTime_;
        lastWaitWall_ = migrationWaitWallTime_;
        lastUpcWall_ = updateParticleCountsWallTime_;
        if (profileParallelPhases_)
        {
            ++phaseSteps_;
            phaseWall_ += t;
            phaseWait_ += lastStepWait_;
            phaseWork_ += max(t - lastStepWait_, scalar(0));
        }
        if (stepTrace_ || eventType_) finishDLBStep(t - lastStepWait_);
    }
    inline void addOutputGatherCommTime(const scalar dt)
    {
        outputGatherCommWallTime_ += dt;
    }

    void gatherParcelsToRank0();

    // §34.5: post the particle-count gather at the migration tail so its
    // collective convergence overlaps the ordered-view rebuild; the
    // cloud's updateParticleCounts() completes it.
    void postParticleCountsGather();

    void report() const;

    //- memory_opt.md 22.1: large-array inventory of this class (collective;
    //  no-op unless replicatedMeshMemProfile is on)
    void memProfileInventory(const char* tag) const;
    void vmaMembers(dsmcMemProfile::Members&) const;
};

} // End namespace Foam
#endif
