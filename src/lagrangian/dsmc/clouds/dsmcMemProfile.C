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

    memory_opt.md section 22.1: memory checkpoint diagnostics.

\*---------------------------------------------------------------------------*/

#include "cloudCellFaces.H"
#include "dsmcMemProfile.H"
#include "dsmcCloud.H"
#include "dsmcVolFields.H"
#include "cloudTetObservation.H"
#include <map>
#include <sstream>
#include <limits>
#include "polyMesh.H"
#include "fvMesh.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "objectRegistry.H"

#include <mpi.h>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <cstdlib>
#include <algorithm>
#include <fstream>
#include <array>
#ifdef __GLIBC__
#include <malloc.h>
#endif
#include <sys/mman.h>
#include <unistd.h>

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace dsmcMemProfile
{

bool enabled_ = false;
bool stageActive_ = false;

namespace
{
    typedef std::chrono::steady_clock wallClock;

    label every_ = 10;
    label detailSteps_ = 3;
    label step_ = 0;
    label dlbFollow_ = 0;
    bool epochSet_ = false;
    wallClock::time_point epoch_;
    double lastAvgRssMB_ = -1.0;

    struct Rec
    {
        std::string label;
        std::int64_t rssKB;
        std::int64_t anonKB;
        std::int64_t hwmKB;
        std::int64_t nParcels;
        double t;
    };

    std::vector<Rec> pending_;

    double nowSeconds()
    {
        if (!epochSet_)
        {
            epoch_ = wallClock::now();
            epochSet_ = true;
        }
        return std::chrono::duration<double>(wallClock::now() - epoch_).count();
    }

    bool mpiReady()
    {
        int init = 0;
        int fin = 0;
        MPI_Initialized(&init);
        if (init)
        {
            MPI_Finalized(&fin);
        }
        return init && !fin;
    }

    void readProc
    (
        std::int64_t& rssKB,
        std::int64_t& anonKB,
        std::int64_t& hwmKB
    )
    {
        rssKB = anonKB = hwmKB = -1;
        std::ifstream f("/proc/self/status");
        std::string line;
        while (std::getline(f, line))
        {
            long long v = 0;
            if (std::sscanf(line.c_str(), "VmRSS: %lld kB", &v) == 1)
            {
                rssKB = v;
            }
            else if (std::sscanf(line.c_str(), "RssAnon: %lld kB", &v) == 1)
            {
                anonKB = v;
            }
            else if (std::sscanf(line.c_str(), "VmHWM: %lld kB", &v) == 1)
            {
                hwmKB = v;
            }
        }
    }

    void emit(const Rec& r, const bool deferred)
    {
        int np = 1;
        int me = 0;
        MPI_Comm_size(MPI_COMM_WORLD, &np);
        MPI_Comm_rank(MPI_COMM_WORLD, &me);

        std::int64_t loc[4] = {r.rssKB, r.anonKB, r.hwmKB, r.nParcels};
        std::vector<std::int64_t> all(4*size_t(np), 0);
        MPI_Allgather
        (
            loc, 4, MPI_INT64_T, all.data(), 4, MPI_INT64_T, MPI_COMM_WORLD
        );

        if (me != 0)
        {
            return;
        }

        double rmin = 1e300, rmax = -1e300, rsum = 0, asum = 0, hmax = 0;
        long long psum = 0;
        bool havePar = true;
        for (int i = 0; i < np; ++i)
        {
            const double rss = double(all[4*i])/1024.0;
            rmin = std::min(rmin, rss);
            rmax = std::max(rmax, rss);
            rsum += rss;
            asum += double(all[4*i + 1])/1024.0;
            hmax = std::max(hmax, double(all[4*i + 2])/1024.0);
            if (all[4*i + 3] < 0)
            {
                havePar = false;
            }
            else
            {
                psum += all[4*i + 3];
            }
        }
        const double avg = rsum/double(np);
        const double dAvg = (lastAvgRssMB_ < 0) ? 0.0 : avg - lastAvgRssMB_;
        lastAvgRssMB_ = avg;

        char buf[1024];
        std::snprintf
        (
            buf, sizeof(buf),
            "MemProfile %s: rssMin=%.1f rssMax=%.1f rssSum=%.1f (MB=MiB)"
            " anonSum=%.1f hwmMax=%.1f dAvg=%+.1f nParcelsSum=%lld"
            " t=%.2f s%s",
            r.label.c_str(), rmin, rmax, rsum, asum, hmax, dAvg,
            havePar ? psum : -1LL, r.t, deferred ? " [deferred]" : ""
        );
        Info<< buf << endl;

        std::string lst = "MemProfile " + r.label + " VmRSS per rank (MB):";
        for (int i = 0; i < np; ++i)
        {
            std::snprintf
            (
                buf, sizeof(buf), " r%d=%.1f", i, double(all[4*i])/1024.0
            );
            lst += buf;
        }
        if (havePar)
        {
            lst += "  parcels per rank:";
            for (int i = 0; i < np; ++i)
            {
                std::snprintf
                (
                    buf, sizeof(buf), " r%d=%lld", i, (long long)all[4*i + 3]
                );
                lst += buf;
            }
        }
        Info<< lst.c_str() << endl;
    }

    void flushPending()
    {
        if (pending_.empty())
        {
            return;
        }
        // copy: emit() must not see a half-modified vector
        std::vector<Rec> todo;
        todo.swap(pending_);
        for (size_t i = 0; i < todo.size(); ++i)
        {
            emit(todo[i], true);
        }
    }
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

bool observeVma = false;
namespace
{
    const polyMesh* tetMesh = nullptr;
    Member tet;
    const polyMesh* edgeMesh = nullptr;
    Members edges;

    void observeTet(const polyMesh& mesh, const labelList& list)
    {
        tetMesh = &mesh;
        auto begin = reinterpret_cast<std::uintptr_t>(list.cdata());
        tet = {"tet_base", begin, begin + sizeof(label)*std::size_t(list.size()),
               std::size_t(list.size()), std::size_t(list.size())};
    }
}

const Member* observedTet(const polyMesh& mesh)
{
    return tetMesh == &mesh ? &tet : nullptr;
}

void sharedEdges(const polyMesh& mesh, const std::string& name,
                 std::uintptr_t begin, std::uintptr_t lo,
                 std::uintptr_t hi, std::uintptr_t end)
{
    if (edgeMesh != &mesh) edges.clear();
    edgeMesh = &mesh;
    for (const auto& r : {std::make_pair(begin,lo), std::make_pair(hi,end)})
        if (r.first < r.second) edges.push_back({"mesh_private_edge." + name,
            r.first, r.second, r.second-r.first, r.second-r.first});
}

void peak(const char* phase, const Members& scratch)
{
    std::int64_t rss, anon, hwm;
    readProc(rss, anon, hwm);
    std::ofstream out("sec32-peaks-rank" + std::to_string(rank()) + ".tsv", std::ios::app);
    out << step() << '\t' << phase << '\t' << rss << '\t' << hwm << "\t-\t0\t0\n";
    for (const auto& a : scratch)
        out << step() << '\t' << phase << '\t' << rss << '\t' << hwm << '\t'
            << a.name << '\t' << a.begin << '\t' << a.end << '\n';
}

void configure(const dictionary& d)
{
    enabled_ = d.lookupOrDefault<bool>("replicatedMeshMemProfile", false);
    const char* disabled = std::getenv("NOMEMPROF");
    observeVma = enabled_ && d.lookupOrDefault<bool>("dsmcMemProfileVmaTags", false)
        && !(disabled && std::strcmp(disabled,"1") == 0);
    tetMesh = nullptr;
    cloudTetObserver() =
        (observeVma || d.lookupOrDefault<bool>("replicatedMeshShareTetBase", false))
      ? observeTet : nullptr;
    if (enabled_)
    {
        every_ = max(label(1), d.lookupOrDefault<label>
            ("replicatedMeshMemProfileEvery", 10));
        detailSteps_ = max(label(0), d.lookupOrDefault<label>
            ("replicatedMeshMemProfileDetailSteps", 3));
        (void)nowSeconds();
    }
    else
    {
        stageActive_ = false;
    }
}


void markImpl(const char* label, const std::int64_t nParcels)
{
    Rec r;
    r.label = label;
    readProc(r.rssKB, r.anonKB, r.hwmKB);
    r.nParcels = nParcels;
    r.t = nowSeconds();

    if (!mpiReady())
    {
        pending_.push_back(r);
        return;
    }

    flushPending();
    emit(r, false);
}


void stepBeginImpl()
{
    ++step_;
    stageActive_ = (step_ <= detailSteps_);
}


void stepEndImpl(const std::int64_t nParcels)
{
    const bool doMark =
        (step_ <= detailSteps_)
     || (step_ % every_ == 0)
     || (dlbFollow_ > 0);
    if (dlbFollow_ > 0)
    {
        --dlbFollow_;
    }
    stageActive_ = false;

    if (doMark)
    {
        char buf[64];
        std::snprintf(buf, sizeof(buf), "step %d end", int(step_));
        markImpl(buf, nParcels);
    }
}


void noteDlbEvent()
{
    if (enabled_)
    {
        dlbFollow_ = 3;
    }
}


label step()
{
    return step_;
}


int rank()
{
    int me = 0;
    if (mpiReady())
    {
        MPI_Comm_rank(MPI_COMM_WORLD, &me);
    }
    return me;
}


int nRanks()
{
    int np = 1;
    if (mpiReady())
    {
        MPI_Comm_size(MPI_COMM_WORLD, &np);
    }
    return np;
}


std::vector<std::int64_t> gatherInt64(const std::int64_t v)
{
    const int np = nRanks();
    std::vector<std::int64_t> all(size_t(np), v);
    if (mpiReady())
    {
        std::int64_t loc = v;
        MPI_Allgather
        (
            &loc, 1, MPI_INT64_T, all.data(), 1, MPI_INT64_T, MPI_COMM_WORLD
        );
    }
    return all;
}


void inventoryRow
(
    const char* tag,
    const char* group,
    const char* name,
    const std::int64_t count,
    const int elemBytes,
    const std::int64_t bytes,
    const char* note
)
{
    const int np = nRanks();
    std::vector<std::int64_t> allB(size_t(np), bytes);
    std::vector<std::int64_t> allN(size_t(np), count);
    if (mpiReady())
    {
        std::int64_t loc[2] = {bytes, count};
        std::vector<std::int64_t> all(2*size_t(np), 0);
        MPI_Allgather
        (
            loc, 2, MPI_INT64_T, all.data(), 2, MPI_INT64_T, MPI_COMM_WORLD
        );
        for (int i = 0; i < np; ++i)
        {
            allB[i] = all[2*i];
            allN[i] = all[2*i + 1];
        }
    }

    if (rank() != 0)
    {
        return;
    }

    const double MiB = 1024.0*1024.0;
    const double bmin = double(*std::min_element(allB.begin(), allB.end()))/MiB;
    const double bmax = double(*std::max_element(allB.begin(), allB.end()))/MiB;
    char buf[1024];
    std::snprintf
    (
        buf, sizeof(buf),
        "MemInventory %s | %s | %s | n=%lld | elem=%dB | est=%.2f MiB"
        " | rankMin=%.2f rankMax=%.2f MiB | %s",
        tag, group, name, (long long)allN[0], elemBytes,
        double(allB[0])/MiB, bmin, bmax, note
    );
    Info<< buf << endl;
}


void inventoryRowRanks
(
    const char* tag,
    const char* group,
    const char* name,
    const std::int64_t bytes
)
{
    const int np = nRanks();
    std::vector<std::int64_t> allB(size_t(np), bytes);
    if (mpiReady())
    {
        MPI_Allgather
        (
            &bytes, 1, MPI_INT64_T, allB.data(), 1, MPI_INT64_T, MPI_COMM_WORLD
        );
    }

    if (rank() != 0)
    {
        return;
    }

    std::string line;
    char one[48];
    for (int i = 0; i < np; ++i)
    {
        std::snprintf(one, sizeof(one), " %.2f", double(allB[i])/(1024.0*1024.0));
        line += one;
    }
    Info<< "MemInventoryRanks " << tag << " | " << group << " | " << name
        << " | MiB per rank:" << line.c_str() << endl;
}


std::int64_t residentBytes(const void* p, const std::size_t bytes)
{
    if (!p || bytes == 0)
    {
        return 0;
    }

    const std::size_t ps = std::size_t(sysconf(_SC_PAGESIZE));
    const std::uintptr_t lo = reinterpret_cast<std::uintptr_t>(p) & ~(ps - 1);
    const std::uintptr_t hi =
        (reinterpret_cast<std::uintptr_t>(p) + bytes + ps - 1) & ~(ps - 1);
    const std::size_t nPages = (hi - lo)/ps;
    std::vector<unsigned char> vec(nPages, 0);

    if (mincore(reinterpret_cast<void*>(lo), hi - lo, vec.data()) != 0)
    {
        return -1;
    }

    std::int64_t n = 0;
    for (std::size_t i = 0; i < nPages; ++i)
    {
        n += (vec[i] & 1u);
    }

    return n*std::int64_t(ps);
}


// * * * * * * * * * * * * * * Mesh topology  * * * * * * * * * * * * * * * //

namespace
{
    template<class LL>
    void nestedSize
    (
        const LL& L,
        const int elemSize,
        std::int64_t& elems,
        std::int64_t& bytes
    )
    {
        elems = 0;
        forAll(L, i)
        {
            elems += L[i].size();
        }
        bytes = elems*elemSize + std::int64_t(L.size())*std::int64_t(sizeof(L[0]));
    }

    template<class GeoField, class Type>
    void listRegistered
    (
        const char* tag,
        const char* typeName,
        const objectRegistry& db
    )
    {
        const HashTable<const GeoField*> t = db.lookupClass<GeoField>();
        wordList names(t.sortedToc());
        forAll(names, i)
        {
            const GeoField& f = *t[names[i]];
            std::int64_t n = f.primitiveField().size();
            std::int64_t nb = 0;
            forAll(f.boundaryField(), p)
            {
                nb += f.boundaryField()[p].size();
            }
            const std::int64_t bytes = (n + nb)*std::int64_t(sizeof(Type));
            const bool sliced =
                (names[i] == "C" || names[i] == "Cf" || names[i] == "Sf"
              || names[i] == "magSf");
            char buf[512];
            std::snprintf
            (
                buf, sizeof(buf),
                "MemInventory %s | registry | %s %s | n=%lld+%lld bnd | "
                "elem=%dB | est=%.2f MiB | %s",
                tag, typeName, names[i].c_str(), (long long)n, (long long)nb,
                int(sizeof(Type)), double(bytes)/(1024.0*1024.0),
                sliced ? "sliced view of mesh arrays (no extra copy)"
                       : "registered GeometricField (internal + boundary)"
            );
            Info<< buf << endl;
        }
    }
}


void meshTopologyInventory(const char* tag, const polyMesh& mesh)
{
    struct Item
    {
        const char* name;
        bool built;
        std::int64_t elems;
        std::int64_t bytes;
    };

    const int sl = int(sizeof(label));
    std::vector<Item> items;
    std::int64_t e, b;

    #define MEMINV_NESTED(NAME, HASFN, GETFN, ELEMSZ)                       \
    {                                                                       \
        Item it = {NAME, mesh.HASFN(), 0, 0};                               \
        if (it.built)                                                       \
        {                                                                   \
            nestedSize(mesh.GETFN(), ELEMSZ, e, b);                         \
            it.elems = e;                                                   \
            it.bytes = b;                                                   \
        }                                                                   \
        items.push_back(it);                                                \
    }

    MEMINV_NESTED("cellCells", hasCellCells, cellCells, sl)
    MEMINV_NESTED("edgeCells", hasEdgeCells, edgeCells, sl)
    MEMINV_NESTED("pointCells", hasPointCells, pointCells, sl)
    MEMINV_NESTED("edgeFaces", hasEdgeFaces, edgeFaces, sl)
    MEMINV_NESTED("pointFaces", hasPointFaces, pointFaces, sl)
    MEMINV_NESTED("cellEdges", hasCellEdges, cellEdges, sl)
    MEMINV_NESTED("faceEdges", hasFaceEdges, faceEdges, sl)
    MEMINV_NESTED("pointEdges", hasPointEdges, pointEdges, sl)
    MEMINV_NESTED("pointPoints", hasPointPoints, pointPoints, sl)
    MEMINV_NESTED("cellPoints", hasCellPoints, cellPoints, sl)
    MEMINV_NESTED("cells (cellList)", hasCells, cells, sl)
    #undef MEMINV_NESTED

    {
        Item it = {"edges (edgeList)", mesh.hasEdges(), 0, 0};
        if (it.built)
        {
            it.elems = mesh.edges().size();
            it.bytes = it.elems*std::int64_t(sizeof(edge));
        }
        items.push_back(it);
    }
    {
        Item it = {"cellCentres", mesh.hasCellCentres(), 0, 0};
        if (it.built)
        {
            it.elems = mesh.cellCentres().size();
            it.bytes = it.elems*std::int64_t(sizeof(vector));
        }
        items.push_back(it);
    }
    {
        Item it = {"faceCentres", mesh.hasFaceCentres(), 0, 0};
        if (it.built)
        {
            it.elems = mesh.faceCentres().size();
            it.bytes = it.elems*std::int64_t(sizeof(vector));
        }
        items.push_back(it);
    }
    {
        Item it = {"cellVolumes", mesh.hasCellVolumes(), 0, 0};
        if (it.built)
        {
            it.elems = mesh.cellVolumes().size();
            it.bytes = it.elems*std::int64_t(sizeof(scalar));
        }
        items.push_back(it);
    }
    {
        Item it = {"faceAreas", mesh.hasFaceAreas(), 0, 0};
        if (it.built)
        {
            it.elems = mesh.faceAreas().size();
            it.bytes = it.elems*std::int64_t(sizeof(vector));
        }
        items.push_back(it);
    }
    {
        // hasCellShapes: only the flag (the shape list is not sized)
        Item it = {"cellShapes", mesh.hasCellShapes(), 0, 0};
        items.push_back(it);
    }

    const int K = int(items.size());
    const int np = nRanks();
    std::vector<std::int64_t> loc(3*size_t(K));
    for (int i = 0; i < K; ++i)
    {
        loc[3*i] = items[i].built ? 1 : 0;
        loc[3*i + 1] = items[i].bytes;
        loc[3*i + 2] = items[i].elems;
    }
    std::vector<std::int64_t> all(loc);
    if (mpiReady())
    {
        all.assign(3*size_t(K)*size_t(np), 0);
        MPI_Allgather
        (
            loc.data(), 3*K, MPI_INT64_T,
            all.data(), 3*K, MPI_INT64_T, MPI_COMM_WORLD
        );
    }

    if (rank() != 0)
    {
        return;
    }

    const double MiB = 1024.0*1024.0;
    for (int i = 0; i < K; ++i)
    {
        int nBuilt = 0;
        std::int64_t bmax = 0, emax = 0;
        for (int r = 0; r < np; ++r)
        {
            const std::int64_t* p = &all[3*size_t(K)*size_t(r)];
            if (p[3*i])
            {
                ++nBuilt;
                bmax = std::max(bmax, p[3*i + 1]);
                emax = std::max(emax, p[3*i + 2]);
            }
        }
        char buf[512];
        std::snprintf
        (
            buf, sizeof(buf),
            "MemInventory %s | primitiveMesh | has%s | built on %d/%d ranks |"
            " n=%lld | est=%.2f MiB | %s",
            tag, items[i].name, nBuilt, np, (long long)emax,
            double(bmax)/MiB,
            "elements x elemSize + outer x sizeof(List) (excludes malloc "
            "chunk overhead per sub-list)"
        );
        Info<< buf << endl;
    }

    // Base arrays that are always present
    {
        std::int64_t fe = 0;
        const faceList& fcs = mesh.faces();
        forAll(fcs, i)
        {
            fe += fcs[i].size();
        }
        const std::int64_t fb =
            fe*sl + std::int64_t(fcs.size())*std::int64_t(sizeof(face));
        char buf[512];
        std::snprintf
        (
            buf, sizeof(buf),
            "MemInventory %s | polyMesh(base) | points | n=%lld | elem=%dB |"
            " est=%.2f MiB | pointField",
            tag, (long long)mesh.nPoints(), int(sizeof(point)),
            double(mesh.nPoints())*double(sizeof(point))/MiB
        );
        Info<< buf << endl;
        std::snprintf
        (
            buf, sizeof(buf),
            "MemInventory %s | polyMesh(base) | faces | n=%lld faces,"
            " %lld vertex refs | est=%.2f MiB | faceList (vertex labels +"
            " sizeof(face) per face; excludes malloc chunk overhead)",
            tag, (long long)mesh.nFaces(), (long long)fe, double(fb)/MiB
        );
        Info<< buf << endl;
        std::snprintf
        (
            buf, sizeof(buf),
            "MemInventory %s | polyMesh(base) | faceOwner+faceNeighbour |"
            " n=%lld+%lld | elem=%dB | est=%.2f MiB | labelList",
            tag, (long long)mesh.faceOwner().size(),
            (long long)mesh.faceNeighbour().size(), sl,
            double(mesh.faceOwner().size() + mesh.faceNeighbour().size())
          * double(sl)/MiB
        );
        Info<< buf << endl;
        Info<< "MemInventory " << tag
            << " | polyMesh(base) | tetBasePtIs, cellTree | no has*() accessor"
               " (private autoPtr); tetBasePtIs = nCells x 4 B if built"
               " (built by Cloud::prepareOpenMPMoveMeshData and the fill)"
            << endl;
    }

    // Registered fields
    const objectRegistry& db = mesh;
    listRegistered<volScalarField, scalar>(tag, "volScalarField", db);
    listRegistered<volVectorField, vector>(tag, "volVectorField", db);
    listRegistered<volSphericalTensorField, sphericalTensor>
        (tag, "volSphericalTensorField", db);
    listRegistered<volSymmTensorField, symmTensor>
        (tag, "volSymmTensorField", db);
    listRegistered<volTensorField, tensor>(tag, "volTensorField", db);
    listRegistered<surfaceScalarField, scalar>(tag, "surfaceScalarField", db);
    listRegistered<surfaceVectorField, vector>(tag, "surfaceVectorField", db);
}

} // End namespace dsmcMemProfile
} // End namespace Foam


// * * * * * * * * * * * * dsmcCloud inventory  * * * * * * * * * * * * * * //

namespace Foam
{
namespace dsmcMemProfile
{

void arenaReport(const char* tag, const dsmcArenaStats& st)
{
    const int np = nRanks();
    const int NV = 15;
    std::int64_t loc[NV] =
    {
        st.blocks, st.mmapBlocks, st.fullyFreeBlocks, st.freeSlots, st.inUse,
        st.blockAllocs, st.hist[0], st.hist[1], st.hist[2], st.hist[3],
        st.hist[4], st.hist[5], st.trimmedBlocks, st.freeSlotsAfter,
        std::int64_t(st.wall*1.0e6)
    };
    std::vector<std::int64_t> all(size_t(NV)*size_t(np), 0);
    if (mpiReady())
    {
        MPI_Allgather
        (
            loc, NV, MPI_INT64_T, all.data(), NV, MPI_INT64_T, MPI_COMM_WORLD
        );
    }
    else
    {
        for (int i = 0; i < NV; ++i)
        {
            all[size_t(i)] = loc[i];
        }
    }

    if (rank() != 0)
    {
        return;
    }

    const double slotMiB = double(sizeof(dsmcParcel))/(1024.0*1024.0);
    std::int64_t sum[NV] = {0};
    char buf[1024];
    for (int r = 0; r < np; ++r)
    {
        const std::int64_t* v = &all[size_t(NV)*size_t(r)];
        for (int i = 0; i < NV; ++i)
        {
            sum[i] += v[i];
        }
        std::snprintf
        (
            buf, sizeof(buf),
            "MemArena %s | r%d blocks=%lld mmapBlocks=%lld fullyFree=%lld "
            "hist[0%%,(0,25],(25,50],(50,75],(75,100),100%%]=%lld/%lld/%lld/%lld/%lld/%lld "
            "freeSlots=%lld (%.1f MiB) inUse=%lld blockAllocs=%lld "
            "trimmed=%lld freeSlotsAfter=%lld wall=%.3f s",
            tag, r, (long long)v[0], (long long)v[1], (long long)v[2],
            (long long)v[6], (long long)v[7], (long long)v[8],
            (long long)v[9], (long long)v[10], (long long)v[11],
            (long long)v[3], double(v[3])*slotMiB, (long long)v[4],
            (long long)v[5], (long long)v[12], (long long)v[13],
            double(v[14])*1.0e-6
        );
        Info<< buf << endl;
    }
    std::snprintf
    (
        buf, sizeof(buf),
        "MemArena %s | sum blocks=%lld fullyFree=%lld (%.1f%% of blocks, "
        "%.1f MiB) freeSlots=%lld (%.1f MiB) inUse=%lld trimmed=%lld",
        tag, (long long)sum[0], (long long)sum[2],
        sum[0] ? 100.0*double(sum[2])/double(sum[0]) : 0.0,
        double(sum[2])*4096.0*slotMiB, (long long)sum[3],
        double(sum[3])*slotMiB, (long long)sum[4], (long long)sum[12]
    );
    Info<< buf << endl;
}

} // End namespace dsmcMemProfile
} // End namespace Foam


void Foam::dsmcCloud::memProfileArena(const char* tag) const
{
    if (!dsmcMemProfile::enabled())
    {
        return;
    }

    dsmcArenaStats st;
    dsmcParcel::arenaMeasure(st);
    dsmcMemProfile::arenaReport(tag, st);
}


void Foam::dsmcCloud::memProfileFieldsInventory(const char* tag) const
{
    if (!dsmcMemProfile::enabled())
    {
        return;
    }

    const List<autoPtr<dsmcField>>& models = fields_.fields();

    forAll(models, i)
    {
        if (models[i].valid())
        {
            models[i]->memProfileInventory(tag);
        }
    }
}


void Foam::dsmcCloud::memProfileInventory(const char* tag) const
{
    using namespace dsmcMemProfile;

    if (!enabled())
    {
        return;
    }

    const std::int64_t nCells = mesh_.nCells();

    // All calls below are collective (every rank calls every row in the
    // same order).
    meshTopologyInventory(tag, mesh_);

    auto perCell = [&](const char* name, const std::int64_t n, const int es,
                       const char* note)
    {
        inventoryRow(tag, "dsmcCloud", name, n, es, n*es, note);
    };

    perCell("nCandidatesPerCell_ (legacy; only cloudOwnedCollisionArrays false)", nCandidatesPerCell_.size(), 4, "labelList, nCells or 0");
    perCell("occupancyCellOffsets_", occupancyCellOffsets_.size(), 4, "labelList, nCells+1");
    perCell("occupancyTotalCounts_", occupancyTotalCounts_.size(), 4, "labelList, ~nCells");
    perCell("occupancyActiveCells_", occupancyActiveCells_.size(), 4, "labelList, <= nCells (current size)");
    perCell("occupancyCollisionCells_", occupancyCollisionCells_.size(), 4, "labelList, <= nCells (current size)");
    perCell("occupancyOwnedCollisionCells_", occupancyOwnedCollisionCells_.size(), 4, "labelList, <= nCells (current size)");
    perCell("collisionSelectionRemainder_", collisionSelectionRemainder_.size(), 8,
            collisionRemainderOwned_ ? "scalarField, OWNED-sized (cloudarrays 3c)" : "scalarField, ~nCells");
    inventoryRow
    (
        tag, "dsmcCloud", "ownedCellIndex_ (bitmap + 64-cell prefix; remainder)",
        ownedCellIndex_.nOwned(), 0, std::int64_t(ownedCellIndex_.bytes()),
        "cloudarrays 3c: 0.25 B per cell instead of a 4 B/cell label map"
    );
    inventoryRow
    (
        tag, "dsmcCloud", "occupancyOwnedIndex_ (bitmap + 64-cell prefix; thread counts)",
        occupancyOwnedIndex_.nOwned(), 0, std::int64_t(occupancyOwnedIndex_.bytes()),
        "cloudarrays 3d: same structure, separate copy (follows rebuildMyCells())"
    );
    perCell("rhoNMeanElectron_", rhoNMeanElectron_.size(), 8, "scalarList, ~nCells");
    perCell("rhoMMeanElectron_", rhoMMeanElectron_.size(), 8, "scalarList, ~nCells");
    perCell("rhoMMean_", rhoMMean_.size(), 8, "scalarList, ~nCells");
    perCell("momentumMeanElectron_", momentumMeanElectron_.size(), 24, "List<vector>, ~nCells");
    perCell("momentumMean_", momentumMean_.size(), 24, "List<vector>, ~nCells");
    perCell("linearKEMeanElectron_", linearKEMeanElectron_.size(), 8, "scalarList, ~nCells");
    perCell("electronTemperature_", electronTemperature_.size(), 8, "scalarList, ~nCells");
    perCell("cellVelocity_", cellVelocity_.size(), 24, "List<vector>, ~nCells");
    perCell("offDist_", offDist_.size(), 8, "scalarField, only when offload observe/enable");
    perCell("offSafeDist_", offSafeDist_.size(), 8, "scalarField, only when offload observe/enable");

    {
        std::int64_t nb = 0;
        forAll(sigmaTcRMax_.boundaryField(), p)
        {
            nb += sigmaTcRMax_.boundaryField()[p].size();
        }
        const std::int64_t n = sigmaTcRMax_.primitiveField().size() + nb;
        inventoryRow
        (
            tag, "dsmcCloud", "sigmaTcRMax_ (volScalarField)", n, 8, n*8,
            "internal + boundary; also listed in the registry rows"
        );
    }

    // ---- cloudarrays 3b: pages actually resident (mincore) of the full-mesh
    //  arrays that remain.  These arrays are written when they are sized, so
    //  resident == size is the expected result; the row proves it.
    {
        auto resRow = [&](const char* name, const void* p, const std::size_t b)
        {
            inventoryRowRanks
            (
                tag, "dsmcCloud", name, dsmcMemProfile::residentBytes(p, b)
            );
        };
        resRow("3b resident occupancyCellOffsets_", occupancyCellOffsets_.cdata(), occupancyCellOffsets_.size()*sizeof(label));
        resRow("3b resident occupancyTotalCounts_", occupancyTotalCounts_.cdata(), occupancyTotalCounts_.size()*sizeof(label));
        resRow("3b resident collisionSelectionRemainder_", collisionSelectionRemainder_.cdata(), collisionSelectionRemainder_.size()*sizeof(scalar));
        resRow("3b resident sigmaTcRMax_ internal", sigmaTcRMax_.primitiveField().cdata(), sigmaTcRMax_.primitiveField().size()*sizeof(scalar));
        resRow("3b resident nCandidatesPerCell_ (legacy)", nCandidatesPerCell_.cdata(), nCandidatesPerCell_.size()*sizeof(label));
    }

    {
        // exact Rss of every per-thread lazy count array (smaps), against what
        // an owned-indexed (dense) array would take and against the pages
        // that contain owned cells (the floor of a full-mesh index)
        std::int64_t smaps = 0, smapsBad = 0, mapped = 0, nThr = 0;
        {
            // one pass over /proc/self/smaps for all arrays (the process can
            // have thousands of VMAs: the arena blocks)
            struct Vma { unsigned long long lo, hi; long long rssKb; };
            std::vector<Vma> vmas;
            if (std::FILE* f = std::fopen("/proc/self/smaps", "r"))
            {
                char line[512];
                Vma cur = {0, 0, -1};
                bool have = false;
                while (std::fgets(line, sizeof(line), f))
                {
                    unsigned long long lo = 0, hi = 0;
                    if (std::sscanf(line, "%llx-%llx ", &lo, &hi) == 2)
                    {
                        cur.lo = lo; cur.hi = hi; cur.rssKb = -1; have = true;
                    }
                    else if (have && std::strncmp(line, "Rss:", 4) == 0)
                    {
                        cur.rssKb = std::atoll(line + 4);
                        vmas.push_back(cur);
                        have = false;
                    }
                }
                std::fclose(f);
            }
            for (size_t t = 0; t < occupancyThreadCellCounts_.size(); ++t)
            {
                if (!occupancyThreadCellCounts_[t]) continue;
                ++nThr;
                const dsmcLazyZeroLabelArray& a = *occupancyThreadCellCounts_[t];
                mapped += std::int64_t(a.mappedBytes());
                const unsigned long long me =
                    reinterpret_cast<unsigned long long>(a.dataPtr());
                long long r = -1;
                for (size_t k = 0; k < vmas.size(); ++k)
                {
                    if (vmas[k].lo <= me && me < vmas[k].hi)
                    {
                        // a VMA larger than array + guard page was merged with
                        // a neighbour: its Rss is not this array's alone
                        if (vmas[k].hi - vmas[k].lo <= a.mappedBytes() + 65536)
                        {
                            r = vmas[k].rssKb*1024LL;
                        }
                        break;
                    }
                }
                if (r >= 0) smaps += r; else ++smapsBad;
            }
        }
        std::int64_t nOwned = 0, ownedPages4k = 0, ownedPages2m = 0;
        if (replicatedMeshActive())
        {
            const DynamicList<label>& mc = replicatedMesh_->myCells();
            nOwned = mc.size();
            label last4k = -1, last2m = -1;
            forAll(mc, i)
            {
                const label p4 = mc[i] >> 10;      // 1024 labels per 4 KiB page
                const label p2 = mc[i] >> 19;      // 524288 labels per 2 MiB page
                if (p4 != last4k) { ++ownedPages4k; last4k = p4; }
                if (p2 != last2m) { ++ownedPages2m; last2m = p2; }
            }
        }
        inventoryRowRanks(tag, "dsmcCloud", "3b occupancyThreadCellCounts_ Rss (smaps, exact)", smaps);
        inventoryRowRanks(tag, "dsmcCloud", "3b occupancyThreadCellCounts_ arrays whose smaps Rss was unavailable (count x 1 MiB)", smapsBad*1024*1024);
        inventoryRowRanks(tag, "dsmcCloud", "3b occupancyThreadCellCounts_ dense-owned equivalent (nThreads x nOwned x 4 B)", nThr*nOwned*4);
        inventoryRowRanks(tag, "dsmcCloud", "3b occupancyThreadCellCounts_ floor with full-mesh index, 4 KiB pages (nThreads x pages holding an owned cell)", nThr*ownedPages4k*4096);
        inventoryRowRanks(tag, "dsmcCloud", "3b occupancyThreadCellCounts_ floor with full-mesh index, 2 MiB pages", nThr*ownedPages2m*2*1024*1024);
        inventoryRowRanks(tag, "dsmcCloud", "3b occupancyThreadCellCounts_ mapped (virtual)", mapped);
        inventoryRowRanks(tag, "dsmcCloud", "3b nOwned cells x 1 (MiB column = cells/1048576)", nOwned*1024*1024);
    }

    {
        // cellOccupancy_ : outer list of per-cell DynamicLists
        std::int64_t cap = 0;
        forAll(cellOccupancy_, i)
        {
            cap += cellOccupancy_[i].capacity();
        }
        const std::int64_t outer =
            std::int64_t(cellOccupancy_.capacity())
          * std::int64_t(sizeof(DynamicList<dsmcParcel*>));
        inventoryRow
        (
            tag, "dsmcCloud", "cellOccupancy_ (outer + inner capacity)",
            cellOccupancy_.size(), int(sizeof(DynamicList<dsmcParcel*>)),
            outer + cap*std::int64_t(sizeof(dsmcParcel*)),
            "DynamicList<DynamicList<dsmcParcel*>>; outer header ~nCells x "
            "sizeof(DynamicList) plus inner capacity x 8 B (inner lists are "
            "only filled when the flat view is materialised)"
        );
    }

    {
        std::int64_t mapped = 0, resident = 0, nThr = 0;
        for (size_t t = 0; t < occupancyThreadCellCounts_.size(); ++t)
        {
            if (occupancyThreadCellCounts_[t])
            {
                ++nThr;
                mapped += std::int64_t(occupancyThreadCellCounts_[t]->mappedBytes());
                resident += std::int64_t
                (
                    occupancyThreadCellCounts_[t]->residentBytes()
                );
            }
        }
        inventoryRow
        (
            tag, "dsmcCloud",
            "occupancyThreadCellCounts_ (mapped = threads x nCells x 4 B)",
            nThr*nCells, 4, mapped,
            "mmap'd lazy-zero buffers: this row = virtual (mapped) size"
        );
        inventoryRow
        (
            tag, "dsmcCloud",
            "occupancyThreadCellCounts_ (resident, mincore)",
            nThr*nCells, 4, resident,
            "bytes actually resident (touched pages only)"
        );
    }

    {
        std::int64_t cap = 0;
        forAll(occupancyThreadActiveCells_, t)
        {
            cap += occupancyThreadActiveCells_[t].capacity();
        }
        inventoryRow
        (
            tag, "dsmcCloud", "occupancyThreadActiveCells_ (capacity)",
            cap, 4, cap*4,
            "~ per-thread parcel share (capacity set to min(nCells, parcels))"
        );
    }

    {
        // memory_opt.md 22b.B: dsmcFaceTracker face-flux arrays
        const List<scalarField>& pf = trackingInfo_.parcelIdFlux();
        const List<scalarField>& mf = trackingInfo_.massIdFlux();
        std::int64_t n = 0;
        forAll(pf, i)
        {
            n += pf[i].size() + mf[i].size();
        }
        inventoryRow
        (
            tag, "dsmcCloud", "trackingInfo_ parcelIdFlux_ + massIdFlux_",
            n, 8, n*8,
            trackingInfo_.allocated()
          ? "nFaces x nTypeIds x 2 arrays, allocated"
          : "not allocated (no dsmcFluxSurface field, dsmcFaceTrackerAlwaysAllocate off)"
        );
    }

    if (replicatedMeshActive())
    {
        replicatedMesh_->memProfileInventory(tag);
    }
}


namespace
{
    enum VmaBucket
    {
        heap, meshShm, fileShmStack, arenaBlocks, occOrdered, moveOrdered,
        moveAppended, occThreadCounts, occOtherCloud, csrOffsets, csrIndices, ge512MiB, from128MiB,
        from16MiB, lt16MiB, nBuckets
    };
    const char* const bucketName[nBuckets] =
    {
        "heap", "shm_mesh", "file_shm_stack", "arena_blocks", "occ_ordered",
        "move_ordered", "move_appended", "occ_thread_counts", "occ_other_cloud",
        "cellfaces_csr_offsets", "cellfaces_csr_indices",
        "untagged_anon.ge512MiB", "untagged_anon.128to512MiB",
        "untagged_anon.16to128MiB", "untagged_anon.lt16MiB"
    };
    enum Metric { sizeKiB, rssKiB, pssKiB, nMetrics };
    using Metrics = std::array<std::int64_t, nMetrics>;
    struct TaggedSpan
    {
        std::uintptr_t begin, end;
        VmaBucket bucket;
    };
    struct Mapping
    {
        std::uintptr_t begin, end;
        Metrics kib;
        std::string path;
    };
    struct Unassigned
    {
        std::uintptr_t begin, end, bytes;
        Metrics whole, share;
    };

    struct VmaLedger
    {
        Metrics totals{};
        std::array<Metrics, nBuckets> buckets{};
        std::vector<Unassigned> largest;
        size_t firstSpan = 0;
        bool valid = true;

        std::vector<TaggedSpan> csrSpans;

        void account(const Mapping& m, const std::vector<TaggedSpan>& spans)
        {
            const auto length = m.end - m.begin;
            if (!length || m.kib[sizeKiB] <= 0 || m.kib[rssKiB] < 0 || m.kib[pssKiB] < 0)
            {
                valid = false;
                return;
            }
            std::array<std::uintptr_t, nBuckets> bytes{};
            VmaBucket other = lt16MiB;
            if (!m.path.empty())
            {
                VmaBucket named = fileShmStack;
                if (m.path == "[heap]") named = heap;
                else if (m.path.find("/dev/shm/dsmcMeshShare.") == 0) named = meshShm;
                bytes[named] = length;
                // All CSR intervals are disjoint. Attribute their intersection
                // with named VMAs, including shared pages and private heap tails.
                if (named == heap || named == meshShm)
                {
                    for (const auto& s : csrSpans)
                    {
                        const auto lo = std::max(m.begin,s.begin);
                        const auto hi = std::min(m.end,s.end);
                        if (lo < hi)
                        {
                            bytes[s.bucket] += hi-lo;
                            bytes[named] -= hi-lo;
                        }
                    }
                }
            }
            else
            {
                while (firstSpan < spans.size() && spans[firstSpan].end <= m.begin)
                {
                    ++firstSpan;
                }
                auto cursor = m.begin;
                auto remaining = length;
                for (size_t i = firstSpan; i < spans.size() && spans[i].begin < m.end; ++i)
                {
                    const auto lo = std::max(cursor, spans[i].begin);
                    const auto hi = std::min(m.end, spans[i].end);
                    if (lo < hi)
                    {
                        bytes[spans[i].bucket] += hi - lo;
                        remaining -= hi - lo;
                        cursor = hi;
                    }
                }
                if (m.kib[sizeKiB] >= 512*1024) other = ge512MiB;
                else if (m.kib[sizeKiB] >= 128*1024) other = from128MiB;
                else if (m.kib[sizeKiB] >= 16*1024) other = from16MiB;
                bytes[other] = remaining;
            }

            // Differences of cumulative integer shares telescope to each
            // original smaps value, including a partially tagged final page.
            std::uintptr_t cumulative = 0;
            Metrics previous{}, unassigned{};
            for (int b = 0; b < nBuckets; ++b)
            {
                if (!bytes[b]) continue;
                cumulative += bytes[b];
                for (int k = 0; k < nMetrics; ++k)
                {
                    const auto next = static_cast<std::int64_t>
                    (
                        (static_cast<unsigned __int128>(m.kib[k])*cumulative)/length
                    );
                    const auto share = next - previous[k];
                    buckets[b][k] += share;
                    if (b == other) unassigned[k] = share;
                    previous[k] = next;
                }
            }
            for (int k = 0; k < nMetrics; ++k) totals[k] += m.kib[k];
            if (bytes[other])
            {
                largest.push_back({m.begin, m.end, bytes[other], m.kib, unassigned});
                std::sort(largest.begin(), largest.end(), [](const Unassigned& a, const Unassigned& b)
                {
                    if (a.share[pssKiB] != b.share[pssKiB])
                        return a.share[pssKiB] > b.share[pssKiB];
                    if (a.bytes != b.bytes) return a.bytes > b.bytes;
                    return a.begin < b.begin;
                });
                if (largest.size() > 8) largest.pop_back();
            }
        }
    };

    template<class Observe>
    void scanWriteMappings(VmaLedger& ledger, const std::vector<TaggedSpan>& spans,
                           const Observe& observe)
    {
        std::ifstream smaps("/proc/self/smaps");
        Mapping current{};
        std::string line;
        while (std::getline(smaps, line))
        {
            unsigned long long lo, hi;
            int offset = 0;
            if (std::sscanf(line.c_str(), "%llx-%llx %*s %*s %*s %*s %n", &lo, &hi, &offset) == 2
                && offset > 0)
            {
                if (current.end) { observe(current); ledger.account(current, spans); }
                current = {std::uintptr_t(lo), std::uintptr_t(hi), {{-1,-1,-1}}, line.substr(offset)};
            }
            else
            {
                long long value;
                if (std::sscanf(line.c_str(), "Size: %lld", &value) == 1) current.kib[sizeKiB] = value;
                else if (std::sscanf(line.c_str(), "Rss: %lld", &value) == 1) current.kib[rssKiB] = value;
                else if (std::sscanf(line.c_str(), "Pss: %lld", &value) == 1) current.kib[pssKiB] = value;
            }
        }
        if (current.end) { observe(current); ledger.account(current, spans); }
        ledger.valid = ledger.valid && current.end && smaps.eof() && !smaps.bad();
    }

    template<class Lists>
    void heapHistogram(std::ostream& out, const char* group, const Lists& lists,
                       const std::vector<Mapping>& heaps)
    {
        // Counts by degree. No per-face or per-cell records are retained.
        std::map<unsigned, std::array<std::uint64_t, 2>> counts;
        for (const auto& a : lists)
        {
            const auto ptr = reinterpret_cast<std::uintptr_t>(a.cdata());
            bool inside = false;
            for (const auto& h : heaps)
                if (ptr >= h.begin && ptr < h.end) { inside = true; break; }
            auto& bin = counts[a.size()];
            ++bin[0];
            if (inside) ++bin[1];
        }
        for (const auto& bin : counts)
        {
            const std::uint64_t bytes = sizeof(Foam::label)*std::uint64_t(bin.first);
            const std::uint64_t chunk = bytes ? std::max<std::uint64_t>(32,(bytes+8+15)&~15ULL) : 0;
            out << "hist\t" << group << '\t' << bin.first;
            for (auto n : bin.second)
                out << '\t' << n << '\t' << n*bytes << '\t' << n*chunk;
            out << '\n';
        }
    }

    struct ArenaTotals
    {
        unsigned long long system = 0, fast = 0, rest = 0;
        void print(std::ostream& out, const char* group) const
        {
            out << "malloc\t" << group << '\t' << system << '\t' << fast << '\t' << rest << '\n';
        }
    };

    bool allocatorTotals(std::ostream& out)
    {
        char* buffer = nullptr;
        size_t length = 0;
        FILE* fp = open_memstream(&buffer,&length);
        if (!fp) return false;
        int status = malloc_info(0,fp);
        int closed = fclose(fp);
        bool globalSeen = false, inHeap = false;
        ArenaTotals main, threads, global;
        ArenaTotals* target = &global;
        if (!status && !closed && buffer)
        {
            std::istringstream xml(std::string(buffer,length));
            std::string line;
            while (std::getline(xml,line))
            {
                unsigned id;
                unsigned long long count, size;
                if (std::sscanf(line.c_str(), "<heap nr=\"%u\"", &id) == 1)
                {
                    target = id == 0 ? &main : &threads;
                    inHeap = true;
                }
                else if (line.find("</heap>") != std::string::npos)
                {
                    target = &global;
                    inHeap = false;
                }
                else if (std::sscanf(line.c_str(), "<system type=\"current\" size=\"%llu", &size) == 1)
                {
                    target->system += size;
                    if (!inHeap) globalSeen = true;
                }
                else if (std::sscanf(line.c_str(), "<total type=\"fast\" count=\"%llu\" size=\"%llu", &count,&size)==2)
                    target->fast += size;
                else if (std::sscanf(line.c_str(), "<total type=\"rest\" count=\"%llu\" size=\"%llu", &count,&size)==2)
                    target->rest += size;
            }
        }
        free(buffer);
        if (!globalSeen || !main.system || main.system+threads.system != global.system) return false;
        main.print(out,"main"); threads.print(out,"threads"); global.print(out,"global");
        return true;
    }

    template<class T>
    void addBuffer
    (
        std::vector<TaggedSpan>& spans, VmaBucket bucket, const T* data,
        std::size_t elements
    )
    {
        if (data && elements)
        {
            const auto begin = reinterpret_cast<std::uintptr_t>(data);
            spans.push_back({begin, begin + elements*sizeof(T), bucket});
        }
    }
}


void Foam::dsmcCloud::processorWriteProfile(const char* stage, label cells,
    label faces, label internal, label points) const
{
    typedef std::chrono::steady_clock Clock;
    const auto start = Clock::now();
    static Clock::time_point last = start;
    const int rank = dsmcMemProfile::rank();
    std::int64_t rss, anon, hwm;
    dsmcMemProfile::readProc(rss,anon,hwm);
    std::vector<TaggedSpan> spans;
    VmaLedger ledger;
    if (cloudCellFaces::boundMesh == &mesh_)
    {
        addBuffer(ledger.csrSpans,csrOffsets,cloudCellFaces::offsets->cdata(),cloudCellFaces::offsets->size());
        addBuffer(ledger.csrSpans,csrIndices,cloudCellFaces::indices->cdata(),cloudCellFaces::indices->size());
        spans = ledger.csrSpans;
    }
    std::vector<std::pair<std::uintptr_t,std::uintptr_t>> blocks;
    dsmcParcel::arenaBlockSpans(blocks);
    for (const auto& b : blocks) spans.push_back({b.first,b.second,arenaBlocks});
    addBuffer(spans,moveOrdered,moveOrderedParcels_.cdata(),moveOrderedParcels_.size());
    addBuffer(spans,occOrdered,occupancyOrderedParcels_.cdata(),occupancyOrderedParcels_.capacity());
    addBuffer(spans,moveAppended,moveAppendedParcels_.cdata(),moveAppendedParcels_.capacity());
    std::sort(spans.begin(),spans.end(),[](const TaggedSpan& a,const TaggedSpan& b){return a.begin<b.begin;});
    scanWriteMappings(ledger,spans,[](const Mapping&){});
    std::ofstream out("sec33-write-rank"+std::to_string(rank)+".tsv",std::ios::app);
    out << "stage\t" << stage << "\ttime\t" << mesh_.time().value() << '\n';
    for (int i=0;i<nBuckets;++i)
        out << bucketName[i] << '\t' << ledger.buckets[i][pssKiB] << '\n';
    const bool alloc = allocatorTotals(out);
    out.flush();
    last = !std::strcmp(stage,"before_owner_align") ? start : last;
    const auto finish = Clock::now();
    const auto parcels = size();
    const bool valid = alloc && ledger.valid && bool(out);
    const double stageWall = std::chrono::duration<double>(start-last).count();
    const double probeWall = std::chrono::duration<double>(finish-start).count();
    out << "hwmKiB\t" << hwm << "\tNr\t" << cells << "\tFr\t" << faces
        << "\tIr\t" << internal << "\tQr\t" << points << "\tparcels\t" << parcels
        << "\tvalid\t" << valid << "\tstageWall\t" << stageWall
        << "\tprobeWall\t" << probeWall << '\n';
    out.flush();
    out.close();
    if (out.fail())
        FatalErrorInFunction << "Failed writing or closing sec33-write-rank"
            << rank << ".tsv at stage " << stage << exit(FatalError);
    Info<< "sec33_write_profile: stage=" << stage << " rank=" << rank
        << " time=" << mesh_.time().timeName() << " pssKiB=" << double(ledger.totals[pssKiB])
        << " hwmKiB=" << double(hwm) << " Nr=" << cells << " Fr=" << faces
        << " Ir=" << internal << " Qr=" << points << " parcels=" << parcels
        << " valid=" << (valid && bool(out))
        << " stageWall=" << stageWall << " probeWall=" << probeWall << endl;
    last = Clock::now();
}

void Foam::dsmcCloud::processorPostWriteTrim() const
{
    const auto pss = []()
    {
        std::ifstream in("/proc/self/smaps_rollup");
        std::string line;
        long long value;
        while (std::getline(in,line))
            if (std::sscanf(line.c_str(),"Pss: %lld",&value)==1) return value;
        std::ifstream smaps("/proc/self/smaps");
        long long total = 0;
        bool seen = false;
        while (std::getline(smaps,line))
            if (std::sscanf(line.c_str(),"Pss: %lld",&value)==1) { seen=true; total+=value; }
        return seen && smaps.eof() ? total : -1LL;
    };
    const long long before = pss();
    const auto start = std::chrono::steady_clock::now();
    int result = -1;
#ifdef __GLIBC__
    result = malloc_trim(0);
#endif
    const double wall = std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    const long long after = pss();
    Info<< "sec33_post_write_trim: rank=" << dsmcMemProfile::rank() << " result=" << result
        << " beforePssKiB=" << double(before) << " afterPssKiB=" << double(after)
        << " wall=" << wall << endl;
}

void Foam::dsmcCloud::memProfileVmaTags(const char* tag)
{
    if (!dsmcMemProfile::enabled() || !memProfileVmaTags_) return;

    std::vector<std::pair<std::uintptr_t, std::uintptr_t>> blocks;
    dsmcParcel::arenaBlockSpans(blocks);
    std::vector<TaggedSpan> spans;
    std::vector<TaggedSpan> csrSpans;
    if (cloudCellFaces::boundMesh == &mesh_)
    {
        const auto& offsets = *cloudCellFaces::offsets;
        const auto& faces = *cloudCellFaces::indices;
        addBuffer(csrSpans,csrOffsets,offsets.cdata(),offsets.size());
        addBuffer(csrSpans,csrIndices,faces.cdata(),faces.size());
        spans = csrSpans;
    }
    for (const auto& b : blocks) spans.push_back({b.first, b.second, arenaBlocks});
    addBuffer(spans, occOrdered, occupancyOrderedParcels_.cdata(), occupancyOrderedParcels_.capacity());
    addBuffer(spans, moveOrdered, moveOrderedParcels_.cdata(), moveOrderedParcels_.size());
    addBuffer(spans, moveAppended, moveAppendedParcels_.cdata(), moveAppendedParcels_.capacity());
    for (const auto& counts : occupancyThreadCellCounts_)
    {
        if (counts)
        {
            addBuffer(spans, occThreadCounts,
                reinterpret_cast<const char*>(counts->dataPtr()), counts->mappedBytes());
        }
    }

    const labelList* indices[] =
    {
        &occupancyCellOffsets_, &occupancyTotalCounts_, &occupancyActiveCells_,
        &occupancyCollisionCells_, &occupancyOwnedCollisionCells_, &moveOrderedThreadOffsets_
    };
    for (auto a : indices) addBuffer(spans, occOtherCloud, a->cdata(), a->size());
    for (const auto* threads : {&occupancyThreadForeignCells_, &occupancyThreadActiveCells_})
    {
        addBuffer(spans, occOtherCloud, threads->cdata(), threads->size());
        forAll(*threads, t)
        {
            const auto& a = (*threads)[t];
            addBuffer(spans, occOtherCloud, a.cdata(), a.capacity());
        }
    }
    addBuffer(spans, occOtherCloud, cellOccupancy_.cdata(), cellOccupancy_.capacity());
    forAll(cellOccupancy_, c)
    {
        const auto& a = cellOccupancy_[c];
        addBuffer(spans, occOtherCloud, a.cdata(), a.capacity());
    }
    std::sort(spans.begin(), spans.end(), [](const TaggedSpan& a, const TaggedSpan& b)
    {
        if (a.begin != b.begin) return a.begin < b.begin;
        return a.bucket < b.bucket;
    });

    using namespace dsmcMemProfile;
    Members members;
    const auto& mesh = mesh_;
    if (cloudCellFaces::boundMesh==&mesh)
    {
        leaf(members,"cellfaces_csr_offsets",*cloudCellFaces::offsets);
        leaf(members,"cellfaces_csr_indices",*cloudCellFaces::indices);
    }
    leaf(members,"faces_outer",mesh.faces());
    if (mesh.hasCells()) leaf(members,"cells_outer",mesh.cells());
    if (tetMesh == &mesh) members.push_back(tet);
    if (edgeMesh == &mesh) members.insert(members.end(),edges.begin(),edges.end());
    const auto recordField = [&](const char* name, const volScalarField& f)
    {
        leaf(members,name,f.primitiveField());
        forAll(f.boundaryField(), p)
            leaf(members,std::string(name)+".patch."+std::to_string(p),f.boundaryField()[p]);
    };
    recordField("sigma_tc_r_max",sigmaTcRMax_);
    const auto& weights = coordSystem().dtModel();
    if (const auto* field = weights.existingNParticles()) recordField("n_particles", *field);
    else dsmcMemProfile::member(members,"n_particles_scalar",&weights.constantNParticles(),1,1);
    if (replicatedMeshActive()) replicatedMesh_->vmaMembers(members);
    const auto& models = fields_.fields();
    forAll(models, i)
    {
        if (!models[i].valid()) continue;
        const auto* vol = dynamic_cast<const dsmcVolFields*>(&models[i]());
        if (vol) vol->vmaMembers(members);
    }
    const int localRank = dsmcMemProfile::rank();
    std::ofstream detail("sec32-members-rank"+std::to_string(localRank)+".tsv", std::ios::app);
    detail << "tag\t" << tag << '\n';
    detail << "unknown\ttree_observed\n";
    if (tetMesh != &mesh) detail << "unknown\ttet_base\n";
    std::vector<Mapping> heaps;
    const auto observe = [&](const Mapping& m)
    {
        if (m.path == "[heap]") heaps.push_back(m);
        const bool target = m.path.empty() && m.kib[sizeKiB] >= 128*1024;
        if (target)
            detail << "vma\t" << m.begin << '\t' << m.end << '\t' << m.kib[pssKiB] << '\n';
        for (const auto& a : members)
        {
            const auto lo = std::max(a.begin,m.begin), hi = std::min(a.end,m.end);
            if (lo < hi)
                detail << "member\t" << a.name << '\t' << a.begin << '\t' << a.end << '\t'
                    << a.used << '\t' << a.capacity << '\t' << m.begin << '\t' << m.end << '\t'
                    << lo << '\t' << hi << '\t' << m.kib[pssKiB] << '\n';
        }
    };
    VmaLedger ledger;
    ledger.csrSpans = csrSpans;
    scanWriteMappings(ledger, spans, observe);

    heapHistogram(detail,"face_inner",mesh.faces(),heaps);
    if (mesh.hasCells()) heapHistogram(detail,"cell_inner",mesh.cells(),heaps);
    if (!allocatorTotals(detail)) detail << "error\tmalloc_info\n";
    detail.close();
    ledger.valid = ledger.valid && bool(detail);
    const int rank = dsmcMemProfile::rank();
    std::ofstream out("memProfileVmaTags-rank" + std::to_string(rank) + ".log", std::ios::app);
    out << "tag=" << tag << " rank=" << rank << " totalSizeKiB=" << ledger.totals[sizeKiB]
        << " totalRssKiB=" << ledger.totals[rssKiB] << " totalPssKiB=" << ledger.totals[pssKiB] << '\n';
    std::int64_t diff = ledger.totals[pssKiB], untagged = 0;
    for (int b = 0; b < nBuckets; ++b)
    {
        const Metrics& row = ledger.buckets[b];
        diff -= row[pssKiB];
        if (b >= ge512MiB) untagged += row[pssKiB];
        out << bucketName[b] << " sizeKiB=" << row[sizeKiB]
            << " rssKiB=" << row[rssKiB] << " pssKiB=" << row[pssKiB] << '\n';
    }
    out << "checkDiffKiB=" << diff << '\n';
#ifdef __GLIBC__
#if __GLIBC__ > 2 || (__GLIBC__ == 2 && __GLIBC_MINOR__ >= 33)
    const auto mi = ::mallinfo2();
    out << "mallinfo2";

    out << " (bytes) arena=" << mi.arena << " uordblks=" << mi.uordblks
        << " fordblks=" << mi.fordblks << " keepcost=" << mi.keepcost
        << " hblkhd=" << mi.hblkhd << '\n';
#endif
#endif
    for (const auto& s : spans)
    {
        out << "span " << bucketName[s.bucket] << " [0x" << std::hex << s.begin
            << ",0x" << s.end << ")" << std::dec << '\n';
    }
    for (const auto& u : ledger.largest)
    {
        out << "top_untagged_anon [0x" << std::hex << u.begin << ",0x" << u.end << ")"
            << std::dec << " sizeKiB=" << u.whole[sizeKiB] << " rssKiB=" << u.whole[rssKiB]
            << " pssKiB=" << u.whole[pssKiB] << " untaggedBytes=" << u.bytes
            << " untaggedRssKiB=" << u.share[rssKiB] << " untaggedPssKiB=" << u.share[pssKiB] << '\n';
    }
    out.close();
    std::int64_t summary[] =
    {
        ledger.totals[pssKiB], ledger.buckets[arenaBlocks][pssKiB],
        ledger.buckets[occOrdered][pssKiB], ledger.buckets[moveOrdered][pssKiB],
        ledger.buckets[occThreadCounts][pssKiB], ledger.buckets[heap][pssKiB],
        untagged, diff, (!ledger.valid || !out || diff != 0)
    };
    if (dsmcMemProfile::nRanks() > 1)
    {
        MPI_Allreduce(MPI_IN_PLACE, summary, 9, MPI_INT64_T, MPI_SUM, MPI_COMM_WORLD);
    }
    if (!rank)
    {
        if (summary[8])
        {
            std::fprintf(stderr, "MemVmaError tag=%s failedRanks=%lld\n", tag, (long long)summary[8]);
        }
        else
        {
            std::printf("MemVmaSummary tag=%s totalPssKiB=%lld arenaKiB=%lld occOrdKiB=%lld"
                " moveOrdKiB=%lld occThrKiB=%lld heapKiB=%lld untaggedKiB=%lld checkDiffKiB=%lld\n",
                tag, (long long)summary[0], (long long)summary[1], (long long)summary[2],
                (long long)summary[3], (long long)summary[4], (long long)summary[5],
                (long long)summary[6], (long long)summary[7]);
        }
    }
}
