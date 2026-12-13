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

Application
    dsmcFoam+
    dsmcFoam+ -AMR

Description
    Direct simulation Monte Carlo (DSMC) solver for 3D, transient, multi-
    species flows

\*---------------------------------------------------------------------------*/

#include "cloudCellFaces.H"
#include "fvCFD.H"
#include "dsmcCloud.H"
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>
#include <sched.h>
#include <unistd.h>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace
{
    void captureAffinity(const dsmcCloud& cloud)
    {
        const char* dir = std::getenv("DSMC_AFFINITY_OUT_DIR");
        if (!dir || !*dir) return;

        int initialized = 0, rank = 0;
        MPI_Initialized(&initialized);
        if (initialized) MPI_Comm_rank(MPI_COMM_WORLD, &rank);
        char host[256] = {};
        gethostname(host, sizeof(host) - 1);
        const int pid = getpid();
        const int threads = cloud.ompNumThreads();
        struct Record { int cpu, team; std::string affinity; };
        std::vector<Record> records(threads);
        #ifdef _OPENMP
        #pragma omp parallel num_threads(threads)
        #endif
        {
            #ifdef _OPENMP
            const int tid = omp_get_thread_num();
            records[tid].team = omp_get_num_threads();
            #else
            const int tid = 0;
            records[tid].team = 1;
            #endif
            records[tid].cpu = sched_getcpu();
            #if defined(_OPENMP) && (_OPENMP >= 201811 || defined(omp_capture_affinity) || defined(__INTEL_COMPILER))
            char mask[4096] = {};
            omp_capture_affinity(mask, sizeof(mask), "%A");
            records[tid].affinity = mask;
            #endif
        }

        const std::string path = std::string(dir) + "/affinity.rank"
            + std::to_string(rank) + ".log";
        if (FILE* out = std::fopen(path.c_str(), "w"))
        {
            for (int tid = 0; tid < records[0].team; ++tid)
            {
                const Record& r = records[tid];
                std::fprintf(out, "rank=%d host=%s pid=%d tid=%d team=%d cpu=%d affinity=%s\n",
                    rank, host, pid, tid, r.team, r.cpu, r.affinity.c_str());
            }
            std::fclose(out);
        }
    }

    typedef std::chrono::steady_clock steadyWallClock;

    scalar wallElapsed(const steadyWallClock::time_point& start)
    {
        return std::chrono::duration_cast<std::chrono::duration<scalar>>
        (
            steadyWallClock::now() - start
        ).count();
    }
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

bool run
(
    argList& args,
    scalar& currentIterationTime,
    scalar& previousIterationTime,
    label& noRestart,
    label& noIteration
);


int main(int argc, char *argv[])
{
    argList::addBoolOption
    (
        "AMR",
        "activate Adaptive Mesh Refinement"
    );

    #include "setRootCase.H"

    scalar currentIterationTime = 0.0;
    scalar previousIterationTime = 1.0;

    label noRestart = 0;
    label noIteration = 1;
    label totNoIteration = 0;
    bool restart = false;

    do
    {
        noRestart += 1;

        restart = run
        (
            args,
            currentIterationTime,
            previousIterationTime,
            noRestart,
            noIteration
        );

        totNoIteration += noIteration - 1;
        noIteration = 1;

    } while(restart);

    Info<< "Total Iterations = " << totNoIteration << "\n"
        << "End main\n" << endl;

    if (Pstream::parRun())
    {
        Pstream::exit(0);
    }

    return 0;
}


bool run
(
    argList& args,
    scalar& currentIterationTime,
    scalar& previousIterationTime,
    label& noRestart,
    label& noIteration
)
{
    #include "createTime.H"

    // memory_opt.md 22.1: replicatedMeshMemProfile (default off; every
    // mark below is then an inline test of one bool)
    dsmcMemProfile::configure(runTime.controlDict());
    dsmcMemProfile::mark("main: after createTime (process baseline)");

    const bool activateAMR = args.optionFound("AMR");

    #include "createDynamicFvMesh.H"

    cloudCellFaces::startAudit(mesh);
    dsmcMemProfile::mark("main: after createDynamicFvMesh (mesh constructed)");

    Info<< nl << "Constructing dsmcCloud " << endl;

    dsmcCloud dsmc(runTime, "dsmc", mesh);

    if (activateAMR && dsmc.replicatedMeshActive())
    {
        FatalErrorInFunction
            << "replicatedMesh does not support -AMR dynamic topology changes. "
            << "Use a static mesh or standard decomposed -parallel."
            << exit(FatalError);
    }

    dsmcMemProfile::mark("main: after dsmcCloud construction", dsmc.size());

    captureAffinity(dsmc);

    Info<< "\nStarting time loop\n" << endl;

    label infoCounter = 0;
    label noRefinement = 0;
    const bool profileSummary = dsmc.profileSummaryEnabled();
    scalar loopWall = 0.0;
    scalar amrWall = 0.0;
    scalar timeBannerWall = 0.0;
    scalar evolveWall = 0.0;
    scalar infoWall = 0.0;
    scalar asyncFinishWall = 0.0;
    scalar outputOwnerAlignWall = 0.0;
    scalar outputGatherWall = 0.0;
    scalar outputWriteWall = 0.0;
    scalar outputCellOwnerWall = 0.0;
    scalar outputMigrateBackWall = 0.0;
    scalar serialWriteWall = 0.0;
    scalar iterationAccountingWall = 0.0;
    scalar stagePrintWall = 0.0;
    scalar loadBalanceCheckWall = 0.0;

    while (runTime.loop())
    {
        const steadyWallClock::time_point loopWallStart =
            steadyWallClock::now();

        if (activateAMR)
        {
            const steadyWallClock::time_point amrWallStart =
                steadyWallClock::now();
            scalar timeBeforeMeshUpdate = runTime.elapsedCpuTime();

            mesh.update();

            if (mesh.changing())
            {
                 ++noRefinement;

                 Info<< "Execution time for mesh.update() = "
                     << runTime.elapsedCpuTime() - timeBeforeMeshUpdate
                     << " s" << endl;
            }
            if (profileSummary)
            {
                amrWall += wallElapsed(amrWallStart);
            }
        }

        infoCounter++;

        if (infoCounter >= dsmc.nTerminalOutputs())
        {
            const steadyWallClock::time_point timeBannerWallStart =
                steadyWallClock::now();
            Info<< "Time = " << runTime.timeName() << nl << endl;
            if (profileSummary)
            {
                timeBannerWall += wallElapsed(timeBannerWallStart);
            }
        }

        const steadyWallClock::time_point evolveWallStart =
            steadyWallClock::now();
        dsmc.evolve();
        if (profileSummary)
        {
            evolveWall += wallElapsed(evolveWallStart);
        }

        if (infoCounter >= dsmc.nTerminalOutputs())
        {
            const steadyWallClock::time_point infoWallStart =
                steadyWallClock::now();
            dsmc.info();
            if (profileSummary)
            {
                infoWall += wallElapsed(infoWallStart);
            }
        }

        if (dsmc.replicatedMeshActive())
        {
            if (dsmc.replicatedMeshRef().asyncMigrationPending())
            {
                const label oldMigrationContext =
                    dsmc.replicatedMeshRef().migrationProfileContext();
                dsmc.replicatedMeshRef().setMigrationProfileContext
                (
                    dsmcReplicatedMesh::migrationProfileRegular
                );
                const steadyWallClock::time_point asyncFinishWallStart =
                    steadyWallClock::now();
                dsmc.replicatedMeshRef().migrateFinish();
                dsmc.replicatedMeshRef().updateParticleCounts();
                dsmc.replicatedMeshRef().setMigrationProfileContext
                (
                    oldMigrationContext
                );
                dsmc.clearMoveOrderedParcels();
                if (profileSummary)
                {
                    asyncFinishWall += wallElapsed(asyncFinishWallStart);
                }
            }

            const bool isOutput = runTime.outputTime();
            scalar gatherWall = 0.0;
            scalar writeWall = 0.0;
            scalar migrateBackWall = 0.0;

            if (dsmc.replicatedMeshRef().processorWriteEnabled())
            {
                if (isOutput)
                {
                    const label oldMigrationContext =
                        dsmc.replicatedMeshRef().migrationProfileContext();
                    dsmc.replicatedMeshRef().setMigrationProfileContext
                    (
                        dsmcReplicatedMesh::migrationProfileOutput
                    );
                    const bool profile = runTime.controlDict().lookupOrDefault<bool>
                        ("replicatedMeshProcessorWriteProfile",false);
                    if (profile) dsmc.processorWriteProfile("before_owner_align");
                    const steadyWallClock::time_point tOwnerAlign0 =
                        steadyWallClock::now();
                    dsmc.replicatedMeshRef().alignProcessorOutputOwners();
                    dsmc.replicatedMeshRef().updateParticleCounts();
                    dsmc.replicatedMeshRef().setMigrationProfileContext
                    (
                        oldMigrationContext
                    );
                    gatherWall = wallElapsed(tOwnerAlign0);
                    outputOwnerAlignWall += gatherWall;

                    if (profile) dsmc.processorWriteProfile("after_owner_align");
                    const steadyWallClock::time_point tWrite0 = steadyWallClock::now();
                    dsmc.replicatedMeshRef().writeProcessorOutput();
                    if (profile) dsmc.processorWriteProfile("writer_return");
                    cloudCellFaces::audit(mesh,"write");
                    writeWall = wallElapsed(tWrite0);
                    outputWriteWall += writeWall;
                }

                if (isOutput && dsmc.isOutputRank())
                {
                    Info<< "Replicated mesh processor output timing:" << nl
                        << "    owner-align migrate [s] = " << gatherWall << nl
                        << "    processor fields/cloud write [s] = "
                        << writeWall
                        << nl << endl;
                }
            }
            else
            {
                if (isOutput)
                {
                    const steadyWallClock::time_point tGather0 =
                        steadyWallClock::now();
                    dsmc.replicatedMeshRef().gatherParcelsToRank0();
                    gatherWall = wallElapsed(tGather0);
                    outputGatherWall += gatherWall;
                    dsmc.replicatedMeshRef().addOutputGatherCommTime(gatherWall);
                }

                if (dsmc.isOutputRank())
                {
                    IOobject::writeOption oldCloudWriteOpt = dsmc.writeOpt();
                    dsmc.writeOpt() = IOobject::NO_WRITE;

                    const steadyWallClock::time_point tWrite0 =
                        steadyWallClock::now();
                    runTime.write();
                    dsmc.writeOpt() = oldCloudWriteOpt;

                    if (isOutput)
                    {
                        dsmc.replicatedMeshRef().writeGatheredCloudOnRank0();
                    }

                    writeWall = wallElapsed(tWrite0);
                    outputWriteWall += writeWall;

                    if (isOutput)
                    {
                        const steadyWallClock::time_point tCellOwner0 =
                            steadyWallClock::now();
                        dsmc.replicatedMeshRef().writeCellOwner();
                        outputCellOwnerWall += wallElapsed(tCellOwner0);
                    }
                }

                if (isOutput)
                {
                    const label oldMigrationContext =
                        dsmc.replicatedMeshRef().migrationProfileContext();
                    dsmc.replicatedMeshRef().setMigrationProfileContext
                    (
                        dsmcReplicatedMesh::migrationProfileOutput
                    );
                    const steadyWallClock::time_point tMigrateBack0 =
                        steadyWallClock::now();
                    dsmc.replicatedMeshRef().migrateParticlesByCellOwner();
                    dsmc.replicatedMeshRef().updateParticleCounts();
                    dsmc.replicatedMeshRef().setMigrationProfileContext
                    (
                        oldMigrationContext
                    );
                    migrateBackWall = wallElapsed(tMigrateBack0);
                    outputMigrateBackWall += migrateBackWall;
                }

                if (isOutput && dsmc.isOutputRank())
                {
                    Info<< "Replicated mesh output timing:" << nl
                        << "    gather parcels [s]       = " << gatherWall << nl
                        << "    rank0 write [s]           = " << writeWall << nl
                        << "    migrate-back [s]          = " << migrateBackWall
                        << nl << endl;
                }
            }
        }
        else
        {
            const steadyWallClock::time_point serialWriteWallStart =
                steadyWallClock::now();
            runTime.write();
            if (profileSummary)
            {
                serialWriteWall += wallElapsed(serialWriteWallStart);
            }
        }

        // outfields (memory_opt.md 27.4): the output step is written; drop
        // the full-mesh output fields built for it (no-op unless a field
        // model built some, i.e. between output steps nothing is resident)
        {
            List<autoPtr<dsmcField>>& fieldModels = dsmc.fields().fields();
            forAll(fieldModels, fieldModelI)
            {
                if (fieldModels[fieldModelI].valid())
                {
                    fieldModels[fieldModelI]->releaseOutputFields();
                }
            }
        }

        if (runTime.outputTime() && dsmc.replicatedMeshActive()
            && dsmc.replicatedMeshRef().processorWriteEnabled())
        {
            const auto& dict = runTime.controlDict();
            const bool profile = dict.lookupOrDefault<bool>("replicatedMeshProcessorWriteProfile",false);
            if (profile) dsmc.processorWriteProfile("after_output_release");
            if (dict.lookupOrDefault<bool>("replicatedMeshProcessorReleaseMoveOrdered",false))
                dsmc.processorReleaseMoveOrdered();
            if (dict.lookupOrDefault<bool>("replicatedMeshProcessorTrim",false))
            {
                dsmc.processorPostWriteTrim();
                if (profile) dsmc.processorWriteProfile("after_trim");
            }
        }

        if (dsmcMemProfile::observeVma && runTime.outputTime())
            dsmc.profileAfterOutputRelease();

        const steadyWallClock::time_point iterationAccountingWallStart =
            steadyWallClock::now();
        previousIterationTime =
            max(runTime.elapsedCpuTime() - currentIterationTime, 1e-3);
        if (profileSummary)
        {
            iterationAccountingWall += wallElapsed(iterationAccountingWallStart);
        }

        if (infoCounter >= dsmc.nTerminalOutputs())
        {
            const steadyWallClock::time_point stagePrintWallStart =
                steadyWallClock::now();
            Info<< nl << "Stage " << noRestart << "." << noRefinement
                << "  ExecutionTime = " << runTime.elapsedCpuTime() << " s"
                << "  ClockTime = " << runTime.elapsedClockTime() << " s"
                << "  Iteration " << noIteration << " ("
                << previousIterationTime << " s)"
                << nl << endl;

            infoCounter = 0;
            if (profileSummary)
            {
                stagePrintWall += wallElapsed(stagePrintWallStart);
            }
        }

        currentIterationTime = runTime.elapsedCpuTime();
        if (noIteration==1) cloudCellFaces::audit(mesh,"step1");
        noIteration += 1;

        const steadyWallClock::time_point loadBalanceCheckWallStart =
            steadyWallClock::now();
        dsmc.loadBalanceCheck();
        if (profileSummary)
        {
            loadBalanceCheckWall += wallElapsed(loadBalanceCheckWallStart);
            loopWall += wallElapsed(loopWallStart);
        }

        // Full wall time of this completed iteration for the replicated
        // mesh wall trigger metric (§5.6 of worklog dlb_further_opt.md).
        dsmc.setLastStepWallTime(wallElapsed(loopWallStart));
    }

    dsmcMemProfile::mark("main: after time loop", dsmc.size());
    dsmc.memProfileArena("end of run");

    Info<< "End stage " << noRestart << "\n" << endl;

    if (profileSummary)
    {
        const steadyWallClock::time_point profileReportWallStart =
            steadyWallClock::now();
        dsmc.printProfileSummary();
        const scalar profileReportWall = wallElapsed(profileReportWallStart);
        loopWall += profileReportWall;

        const scalar ioInfoWall =
            timeBannerWall
          + infoWall
          + outputWriteWall
          + outputCellOwnerWall
          + serialWriteWall
          + stagePrintWall
          + iterationAccountingWall
          + loadBalanceCheckWall;
        const scalar commOutputWall =
            outputOwnerAlignWall
          + outputGatherWall
          + outputMigrateBackWall;
        const scalar commWall =
            dsmc.replicatedMeshActive()
          ? dsmc.replicatedMeshRef().commTotalWallTime()
          : scalar(0.0);
        const scalar dlbNonCommWall =
            dsmc.replicatedMeshActive()
          ? dsmc.replicatedMeshRef().dlbNonCommWallTime()
          : scalar(0.0);
        const scalar moveWall = dsmc.profileMoveWallTime();
        const scalar collWall = dsmc.profileCollisionWallTime();
        const scalar buildOccupancyWall =
            dsmc.profileBuildCellOccupancyWallTime();
        const scalar postWall = dsmc.profilePostWallTime();
        const scalar mainAccounted =
            moveWall
          + collWall
          + buildOccupancyWall
          + postWall
          + commWall
          + dlbNonCommWall
          + ioInfoWall
          + profileReportWall;
        const scalar mainResidual = loopWall - mainAccounted;
        const scalar localAccounted =
            amrWall + timeBannerWall + evolveWall + infoWall
          + asyncFinishWall + outputOwnerAlignWall + outputGatherWall
          + outputWriteWall + outputCellOwnerWall + outputMigrateBackWall
          + serialWriteWall + iterationAccountingWall + stagePrintWall
          + loadBalanceCheckWall + profileReportWall;

        scalar values[] =
        {
            loopWall,
            amrWall,
            timeBannerWall,
            evolveWall,
            infoWall,
            asyncFinishWall,
            outputOwnerAlignWall,
            outputGatherWall,
            outputWriteWall,
            outputCellOwnerWall,
            outputMigrateBackWall,
            serialWriteWall,
            iterationAccountingWall,
            stagePrintWall,
            loadBalanceCheckWall,
            localAccounted,
            loopWall - localAccounted,
            ioInfoWall,
            commOutputWall,
            profileReportWall,
            moveWall,
            collWall,
            buildOccupancyWall,
            postWall,
            commWall,
            dlbNonCommWall,
            mainAccounted,
            mainResidual
        };

        if (dsmc.replicatedMeshActive() && dsmc.replicatedMeshRef().nProcs() > 1)
        {
            int mpiInit = 0;
            MPI_Initialized(&mpiInit);
            if (mpiInit)
            {
                MPI_Allreduce
                (
                    MPI_IN_PLACE,
                    values,
                    28,
                    MPI_DOUBLE,
                    MPI_MAX,
                    MPI_COMM_WORLD
                );
            }
        }
        else if (Pstream::parRun())
        {
            for (label i = 0; i < 28; ++i)
            {
                reduce(values[i], maxOp<scalar>());
            }
        }

        const bool printProfile =
            (dsmc.replicatedMeshActive() && dsmc.replicatedMeshRef().myRank() == 0)
         || (!dsmc.replicatedMeshActive() && Pstream::master());

        if (printProfile)
        {
            const scalar componentMaxSum =
                values[1] + values[2] + values[3] + values[4] + values[5]
              + values[6] + values[7] + values[8] + values[9] + values[10]
              + values[11] + values[12] + values[13] + values[14]
              + values[19];

            Info<< nl
                << "DSMC profile v2 main phases" << nl
                << "    total_loop max [s]            = " << values[0] << nl
                << "    move max [s]                  = " << values[20] << nl
                << "    coll max [s]                  = " << values[21] << nl
                << "    build_occupancy max [s]       = " << values[22] << nl
                << "    post max [s]                  = " << values[23] << nl
                << "    comm max [s]                  = " << values[24] << nl
                << "    dlb_noncomm max [s]           = " << values[25] << nl
                << "    io_info max [s]               = " << values[17] << nl
                << "    profile_report max [s]        = " << values[19] << nl
                << "    accounted max [s]             = " << values[26] << nl
                << "    other_residual max [s]        = " << values[27] << nl
                << nl
                << "DSMC solver loop overhead profile v2" << nl
                << "    loop wall max [s]             = " << values[0] << nl
                << "    time banner max [s]           = " << values[2] << nl
                << "    dsmc.evolve max [s]           = " << values[3] << nl
                << "    dsmc.info max [s]             = " << values[4] << nl
                << "    AMR max [s]                   = " << values[1] << nl
                << "    async finish max [s]          = " << values[5] << nl
                << "    io_info max [s]               = " << values[17] << nl
                << "    comm_output max [s]           = " << values[18] << nl
                << "    profile_report max [s]        = " << values[19] << nl
                << "    output write max [s]          = " << values[8] << nl
                << "    output cellOwner max [s]      = " << values[9] << nl
                << "    output owner-align max [s]    = " << values[6] << nl
                << "    output gather max [s]         = " << values[7] << nl
                << "    output migrate-back max [s]   = " << values[10] << nl
                << "    serial runTime.write max [s]  = " << values[11] << nl
                << "    iteration accounting max [s]  = " << values[12] << nl
                << "    stage print max [s]           = " << values[13] << nl
                << "    loadBalanceCheck max [s]      = " << values[14] << nl
                << "    loop accounted local max [s]  = " << values[15] << nl
                << "    loop residual local max [s]   = " << values[16] << nl
                << "    loop component max sum [s]    = "
                << componentMaxSum << nl
                << endl;
        }
    }
    else
    {
        dsmc.printProfileSummary();
    }

    if (runTime.controlDict().lookupOrDefault<bool>("dsmcConstantNParticlesScalar",false))
    {
        const auto& weights = dsmc.coordSystem().dtModel();
        std::fprintf(stdout,"sec34_p3_4d1: stage=end materialized=%d\n",
            weights.existingNParticles() ? 1 : 0);
    }
    cloudCellFaces::audit(mesh,"end");
    if (dsmc.dynamicLoadBalancing().performBalance())
    {
        dsmc.loadBalance(noRefinement);
        return true;
    }

    return false;
}


// ************************************************************************* //
