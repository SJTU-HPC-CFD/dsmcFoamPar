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

Namespace
    Foam::dsmcMemProfile

Description
    Memory checkpoint diagnostics (memory_opt.md section 22.1).  Switched on
    by the controlDict key replicatedMeshMemProfile (default false).

    When off, every entry point below is an inline test of one file-static
    bool and nothing else happens: no /proc read, no collective, no output.

    When on, mark(label) reads VmRSS / RssAnon / VmHWM of this process from
    /proc/self/status and does ONE MPI_Allgather over MPI_COMM_WORLD; rank 0
    prints

        MemProfile <label>: rssMin=.. rssMax=.. rssSum=.. (MB=MiB) ...
        MemProfile <label> VmRSS per rank (MB): r0=.. r1=.. ...

    mark() is therefore COLLECTIVE: every rank must call the same marks in
    the same order, and never from inside an OpenMP parallel region or a
    rank-dependent branch.  Marks taken before MPI is initialised (the
    solver starts as a serial process; the replicated mesh calls MPI_Init
    inside dsmcReplicatedMesh::initialize) are recorded locally and
    gathered/printed, in order and tagged "deferred", at the first mark
    after MPI_Init.  Values are the ones read at the time of the mark.

    Units: MB in the output means MiB (kB/1024 from /proc).

    Other controlDict keys (only read when the switch is on):
        replicatedMeshMemProfileEvery        N  step-end mark every N steps (10)
        replicatedMeshMemProfileDetailSteps  S  per-stage marks inside the
                                                first S evolve steps (3)

\*---------------------------------------------------------------------------*/

#ifndef dsmcMemProfile_H
#define dsmcMemProfile_H

#include "dictionary.H"
#include "label.H"
#include <cstdint>
#include <string>
#include <vector>

namespace Foam
{

class polyMesh;
struct dsmcArenaStats;

namespace dsmcMemProfile
{

struct Member
{
    std::string name;
    std::uintptr_t begin, end;
    std::size_t used, capacity;
};
using Members = std::vector<Member>;
template<class T>
void member(Members& dest, const std::string& name, const T* ptr,
            std::size_t size, std::size_t capacity)
{
    if (!ptr || !capacity) return;
    auto begin = reinterpret_cast<std::uintptr_t>(ptr);
    dest.push_back({name, begin, begin + capacity*sizeof(T), size, capacity});
}
template<class ListType>
void leaf(Members& dest, const std::string& name, const ListType& list)
{
    member(dest, name, list.cdata(), list.size(), list.size());
}
extern bool observeVma;
const Member* observedTet(const polyMesh& mesh);
void sharedEdges(const polyMesh&, const std::string&, std::uintptr_t,
                 std::uintptr_t, std::uintptr_t, std::uintptr_t);
void peak(const char* phase, const Members& scratch = Members());

//- Master switch (replicatedMeshMemProfile)
extern bool enabled_;

//- True inside the first DetailSteps evolve steps (per-stage marks)
extern bool stageActive_;

inline bool enabled()
{
    return enabled_;
}

inline bool stageActive()
{
    return stageActive_;
}

//- Read the controlDict keys (idempotent, call on every rank)
void configure(const dictionary& controlDict);

//- Collective checkpoint implementation (use mark()/stageMark())
void markImpl(const char* label, const std::int64_t nParcels);

//- Checkpoint; nParcels >= 0 is the local parcel count (summed in output)
inline void mark(const char* label, const std::int64_t nParcels = -1)
{
    if (enabled_)
    {
        markImpl(label, nParcels);
    }
}

//- Checkpoint taken only inside the first DetailSteps evolve steps
inline void stageMark(const char* label, const std::int64_t nParcels = -1)
{
    if (stageActive_)
    {
        markImpl(label, nParcels);
    }
}

//- Implementations of stepBegin()/stepEnd()
void stepBeginImpl();
void stepEndImpl(const std::int64_t nParcels);

//- Start of dsmcCloud::evolve(): advance the step counter
inline void stepBegin()
{
    if (enabled_)
    {
        stepBeginImpl();
    }
}

//- End of dsmcCloud::evolve(): step-end mark (first S steps, every N steps,
//  and the DLB step plus the two following ones)
inline void stepEnd(const std::int64_t nParcels = -1)
{
    if (enabled_)
    {
        stepEndImpl(nParcels);
    }
}

//- A DLB repartition was executed in this step: mark this step's end and
//  the next two
void noteDlbEvent();

//- Current evolve step number (1-based, 0 before the first step)
label step();

// ---- helpers for the inventories (collective) ----

//- MPI rank (0 if MPI is not initialised)
int rank();

//- Number of MPI ranks (1 if MPI is not initialised)
int nRanks();

//- Allgather one int64 per rank
std::vector<std::int64_t> gatherInt64(const std::int64_t v);

//- Print one inventory row (collective: gathers count/bytes, rank 0 prints).
//  bytes is the local estimate; rank0 value plus min/max over ranks printed.
void inventoryRow
(
    const char* tag,
    const char* group,
    const char* name,
    const std::int64_t count,
    const int elemBytes,
    const std::int64_t bytes,
    const char* note
);

//- cloudarrays 3b: print one row listing the byte count of EVERY rank
//  (collective; rank 0 prints "MemInventoryRanks ... | MiB per rank: ...")
void inventoryRowRanks
(
    const char* tag,
    const char* group,
    const char* name,
    const std::int64_t bytes
);

//- cloudarrays 3b: bytes of [p, p + bytes) whose pages are resident
//  (mincore(2)).  Exact for memory that was written; a page that was only
//  read counts although it is the shared zero page.  Diagnostics only.
std::int64_t residentBytes(const void* p, const std::size_t bytes);

//- Print the primitiveMesh/polyMesh demand-driven topology + geometry
//  inventory (which has*() items are built, with byte estimates), the base
//  mesh arrays and the registered vol/surface fields (collective)
void meshTopologyInventory(const char* tag, const polyMesh& mesh);

//- memory_opt.md 22b.C1: print per-rank dsmcParcel arena block statistics
//  (collective)
void arenaReport(const char* tag, const dsmcArenaStats& st);

} // End namespace dsmcMemProfile

} // End namespace Foam

#endif
