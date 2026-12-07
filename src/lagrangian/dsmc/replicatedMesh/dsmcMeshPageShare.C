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

#include "cloudCellFaces.H"
#include "dsmcMeshPageShare.H"
#include "dsmcMemProfile.H"
#include "fvMesh.H"
#include "staticFvMesh.H"
#include "IOstreams.H"

#include <mpi.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <sys/statvfs.h>
#include <fcntl.h>
#include <unistd.h>
#include <malloc.h>

#include <cerrno>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <sstream>
#include <string>
#include <typeinfo>
#include <vector>

namespace Foam
{
namespace dsmcMeshPageShare
{

namespace
{

typedef std::uint64_t u64;

// /proc/self/status memory fields (kB); -1 when unavailable
struct MemSnap
{
    long rss, anon, file, shmem, pss, pssAnon, pssFile, pssShmem;
    MemSnap() : rss(-1), anon(-1), file(-1), shmem(-1), pss(-1),
        pssAnon(-1), pssFile(-1), pssShmem(-1) {}
};

MemSnap snap(const bool withPss)
{
    MemSnap s;
    {
        std::ifstream f("/proc/self/status");
        std::string line;
        while (std::getline(f, line))
        {
            long v;
            if (std::sscanf(line.c_str(), "VmRSS: %ld", &v) == 1) s.rss = v;
            else if (std::sscanf(line.c_str(), "RssAnon: %ld", &v) == 1) s.anon = v;
            else if (std::sscanf(line.c_str(), "RssFile: %ld", &v) == 1) s.file = v;
            else if (std::sscanf(line.c_str(), "RssShmem: %ld", &v) == 1) s.shmem = v;
        }
    }
    if (withPss)
    {
        std::ifstream f("/proc/self/smaps_rollup");
        std::string line;
        while (std::getline(f, line))
        {
            long v;
            if (std::sscanf(line.c_str(), "Pss: %ld", &v) == 1) s.pss = v;
            else if (std::sscanf(line.c_str(), "Pss_Anon: %ld", &v) == 1) s.pssAnon = v;
            else if (std::sscanf(line.c_str(), "Pss_File: %ld", &v) == 1) s.pssFile = v;
            else if (std::sscanf(line.c_str(), "Pss_Shmem: %ld", &v) == 1) s.pssShmem = v;
        }
    }
    return s;
}

double wallNow()
{
    return std::chrono::duration<double>
    (
        std::chrono::steady_clock::now().time_since_epoch()
    ).count();
}

u64 checksum(const void* p, const std::size_t n)
{
    const u64* w = static_cast<const u64*>(p);
    const std::size_t nw = n / sizeof(u64);
    u64 s = 1469598103934665603ULL;
    for (std::size_t i = 0; i < nw; ++i)
    {
        s = (s ^ w[i]) * 1099511628211ULL;
    }
    return s;
}

int nodeMin(const int v, MPI_Comm c)
{
    int r = v;
    MPI_Allreduce(const_cast<int*>(&v), &r, 1, MPI_INT, MPI_MIN, c);
    return r;
}

// one array: what this rank knows about it
struct Local
{
    std::string name;
    std::uintptr_t begin;     // data pointer
    std::size_t bytes;        // data bytes
    std::uintptr_t lo;        // page-aligned region start
    std::size_t len;          // region length (0 = nothing replaceable)
    bool eligible;
    std::string why;          // reason when not eligible (or chunk info)
    std::string chunkInfo;
};

// Is [data, data+bytes) a stand-alone glibc mmap chunk, and which interior
// page range may be replaced?
void analyse
(
    const char* name,
    const void* data,
    const std::size_t bytes,
    const std::size_t page,
    Local& L
)
{
    L.name = name;
    L.begin = reinterpret_cast<std::uintptr_t>(data);
    L.bytes = bytes;
    L.lo = 0;
    L.len = 0;
    L.eligible = false;

    if (data == nullptr || bytes < 4*page)
    {
        L.why = "array empty/too small";
        return;
    }

    const std::uintptr_t b = L.begin;
    const std::uintptr_t e = b + bytes;
    const std::size_t hdrSz = sizeof(std::size_t);
    const std::size_t hdr =
        *reinterpret_cast<const std::size_t*>(b - hdrSz);
    const bool isMmapped = (hdr & std::size_t(2)) != 0;
    const std::size_t chunkSize = hdr & ~std::size_t(7);
    const std::size_t usable = malloc_usable_size(const_cast<void*>(data));

    std::ostringstream ci;
    ci << "hdr=0x" << std::hex << hdr << std::dec
       << " IS_MMAPPED=" << (isMmapped ? 1 : 0)
       << " chunkSize=" << chunkSize
       << " usable=" << usable
       << " offsetInPage=" << (b & (page - 1));
    L.chunkInfo = ci.str();

    if (!isMmapped)
    {
        L.why = "glibc chunk is not IS_MMAPPED (main heap/arena chunk)";
        return;
    }
    if ((b & (page - 1)) != 2*hdrSz)
    {
        L.why = "data pointer is not 16 bytes behind a page boundary";
        return;
    }
    if (chunkSize % page != 0 || chunkSize < bytes + 2*hdrSz)
    {
        L.why = "chunk size inconsistent";
        return;
    }
    if (usable != chunkSize - 2*hdrSz)
    {
        L.why = "malloc_usable_size inconsistent with chunk header";
        return;
    }
    const std::uintptr_t chunkStart = b - 2*hdrSz;
    const std::uintptr_t chunkEnd = chunkStart + chunkSize;

    // VMA cross-check
    bool vmaOk = false;
    {
        std::ifstream f("/proc/self/maps");
        std::string line;
        while (std::getline(f, line))
        {
            unsigned long long s, t;
            char perms[8] = {0};
            int nread = 0;
            if (std::sscanf(line.c_str(), "%llx-%llx %7s %*s %*s %*s %n", &s, &t, perms, &nread) < 3)
            {
                continue;
            }
            if (b >= s && b < t)
            {
                // everything after the 5th field is the pathname
                std::string rest = (nread > 0 && size_t(nread) <= line.size())
                    ? line.substr(nread) : std::string();
                const bool anon = rest.empty();
                if (anon && std::strcmp(perms, "rw-p") == 0
                    && s <= chunkStart && t >= chunkEnd)
                {
                    vmaOk = true;
                }
                std::ostringstream v;
                v << " vma=" << std::hex << s << "-" << t << std::dec
                  << " " << perms << (anon ? " anon" : (" file:" + rest));
                L.chunkInfo += v.str();
                break;
            }
        }
    }
    if (!vmaOk)
    {
        L.why = "VMA is not an anonymous rw-p mapping that covers the chunk";
        return;
    }

    const std::uintptr_t lo = (b + page - 1) & ~std::uintptr_t(page - 1);
    const std::uintptr_t hi = e & ~std::uintptr_t(page - 1);
    if (hi <= lo || lo < chunkStart + page || hi > chunkEnd)
    {
        L.why = "no replaceable whole-page interior";
        return;
    }
    L.lo = lo;
    L.len = hi - lo;
    L.eligible = true;
    L.why = "";
}

bool writeAll(const int fd, const void* p, std::size_t n, std::size_t off)
{
    const char* c = static_cast<const char*>(p);
    while (n > 0)
    {
        const std::size_t chunk = n > (std::size_t(64) << 20) ? (std::size_t(64) << 20) : n;
        const ssize_t w = ::pwrite(fd, c, chunk, off);
        if (w < 0)
        {
            if (errno == EINTR) continue;
            return false;
        }
        c += w; off += w; n -= w;
    }
    return true;
}

struct Rec
{
    std::string name;
    std::uintptr_t begin, lo;
    std::size_t bytes, len;
    std::string chunkInfo;
    std::string status;   // replaced / skipped(reason)
    int cmp;              // -1 not done, 0 mismatch, 1 equal
    u64 sumBefore, sumAfter;
    MemSnap before, after;
    double sec;
    Rec() : begin(0), lo(0), bytes(0), len(0), cmp(-1), sumBefore(0),
        sumAfter(0), sec(0) {}
};

} // End anonymous namespace


static void share(const fvMesh& mesh, const dictionary& controlDict, const bool tetOnly, const bool csr=false)
{
    const bool enabled =
        controlDict.lookupOrDefault<bool>("replicatedMeshShareMeshPages", false);
    if (!csr && !tetOnly && !enabled)
    {
        return;
    }
    const std::string fillMode =
        controlDict.lookupOrDefault<word>
        (
            "replicatedMeshShareMeshPagesFill", word("publisher")
        );
    const bool splitFill = (fillMode == "split");

    int mpiInit = 0;
    MPI_Initialized(&mpiInit);
    int wRank = 0, wSize = 1;
    if (mpiInit)
    {
        MPI_Comm_rank(MPI_COMM_WORLD, &wRank);
        MPI_Comm_size(MPI_COMM_WORLD, &wSize);
    }
    if (!mpiInit || wSize < 2)
    {
        return;
    }

    dsmcMemProfile::mark("RM initialize: before mesh page sharing");

    // The three mesh states that would rewrite these arrays: only a static
    // mesh is shared (staticFvMesh never changes points/topology/geometry).
    // The decision must be identical on every rank (it is: same case).
    const bool staticMesh = (dynamic_cast<const staticFvMesh*>(&mesh) != nullptr);

    const double t0 = wallNow();
    const std::size_t page = static_cast<std::size_t>(sysconf(_SC_PAGESIZE));

    MPI_Comm nodeComm;
    MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, &nodeComm);
    int nRank = 0, nSize = 1;
    MPI_Comm_rank(nodeComm, &nRank);
    MPI_Comm_size(nodeComm, &nSize);

    char host[128] = {0};
    gethostname(host, sizeof(host) - 1);

    int pubPid = static_cast<int>(getpid());
    MPI_Bcast(&pubPid, 1, MPI_INT, 0, nodeComm);
    const char* jobEnv = std::getenv("SLURM_JOB_ID");
    const std::string job = (jobEnv && *jobEnv) ? jobEnv : "nojob";

    std::vector<Rec> recs;
    std::string globalNote;

    const MemSnap snap0 = snap(true);

    if (!staticMesh)
    {
        globalNote = std::string("mesh class ") + typeid(mesh).name() + " is not staticFvMesh: nothing shared";
    }
    else if (nSize < 2)
    {
        globalNote = "only one MPI rank on this node: nothing to share";
    }
    else
    {
        struct Item { const char* name; const void* data; std::size_t bytes; };
        std::vector<Item> items;
        if (csr)
        {
            const auto& offsets=*cloudCellFaces::offsets;
            const auto& indices=*cloudCellFaces::indices;
            items={{"cellfaces_csr_offsets",offsets.cdata(),size_t(offsets.size())*sizeof(label)},
                   {"cellfaces_csr_indices",indices.cdata(),size_t(indices.size())*sizeof(label)}};
        }
        else if (tetOnly)
        {
            const auto* tet = dsmcMemProfile::observedTet(mesh);
            items.push_back({"tet_base", tet ? reinterpret_cast<const void*>(tet->begin) : nullptr,
                             tet ? tet->end - tet->begin : 0});
        }
        else
        {
            const vectorField& cc = mesh.cellCentres();
            const vectorField& fc = mesh.faceCentres();
            const vectorField& fa = mesh.faceAreas();
            const scalarField& cv = mesh.cellVolumes();
            const pointField& pts = mesh.points();
            const labelList& own = mesh.faceOwner();
            const labelList& nei = mesh.faceNeighbour();
            items =
            {
                { "points",        pts.cdata(), std::size_t(pts.size())*sizeof(point) },
                { "faceOwner",     own.cdata(), std::size_t(own.size())*sizeof(label) },
                { "faceNeighbour", nei.cdata(), std::size_t(nei.size())*sizeof(label) },
                { "cellCentres",   cc.cdata(),  std::size_t(cc.size())*sizeof(vector) },
                { "faceCentres",   fc.cdata(),  std::size_t(fc.size())*sizeof(vector) },
                { "faceAreas",     fa.cdata(),  std::size_t(fa.size())*sizeof(vector) },
                { "cellVolumes",   cv.cdata(),  std::size_t(cv.size())*sizeof(scalar) }
            };
        }
        const int nItems = items.size();

        // vm.max_map_count head-room: each replacement may add 2 VMAs
        int mapHeadroomOk = 1;
        {
            long maxMap = 65530, nMaps = 0;
            std::ifstream f("/proc/sys/vm/max_map_count");
            if (f) f >> maxMap;
            std::ifstream m("/proc/self/maps");
            std::string l;
            while (std::getline(m, l)) ++nMaps;
            if (nMaps + 4*nItems + 64 > maxMap) mapHeadroomOk = 0;
        }
        mapHeadroomOk = nodeMin(mapHeadroomOk, nodeComm);

        for (int k = 0; k < nItems; ++k)
        {
            Rec R;
            R.name = items[k].name;
            R.begin = reinterpret_cast<std::uintptr_t>(items[k].data);
            R.bytes = items[k].bytes;
            const double tk = wallNow();
            R.before = snap(false);

            Local L;
            analyse(items[k].name, items[k].data, items[k].bytes, page, L);
            R.lo = L.lo; R.len = L.len; R.chunkInfo = L.chunkInfo;

            // collective eligibility / agreement
            long long lenv[2] = { static_cast<long long>(L.len), -static_cast<long long>(L.len) };
            long long lenr[2] = { 0, 0 };
            MPI_Allreduce(lenv, lenr, 2, MPI_LONG_LONG, MPI_MAX, nodeComm);
            const bool sameLen = (lenr[0] == -lenr[1]);
            const int allElig = nodeMin(L.eligible ? 1 : 0, nodeComm);

            if (!mapHeadroomOk)
            {
                R.status = "skipped(vm.max_map_count head-room too small)";
            }
            else if (!allElig)
            {
                R.status = "skipped(" + (L.why.empty() ? std::string("another node rank is not eligible") : L.why) + ")";
            }
            else if (!sameLen)
            {
                R.status = "skipped(region length differs between node ranks)";
            }
            else
            {
                const std::size_t len = L.len;
                void* addr = reinterpret_cast<void*>(L.lo);
                std::ostringstream nm;
                nm << "/dsmcMeshShare." << job << "." << pubPid << "." << k << "." << items[k].name;
                const std::string shmName = nm.str();

                // ---- 2. publisher creates the object -------------------
                int fd = -1;
                int pubOk = 1;
                std::string pubWhy;
                if (nRank == 0)
                {
                    struct statvfs sv;
                    if (statvfs("/dev/shm", &sv) != 0
                        || double(sv.f_bavail) * double(sv.f_frsize) < double(len) + 64.0*1048576.0)
                    {
                        pubOk = 0; pubWhy = "/dev/shm has not enough free space";
                    }
                    else
                    {
                        fd = shm_open(shmName.c_str(), O_CREAT | O_EXCL | O_RDWR, 0600);
                        if (fd < 0)
                        {
                            pubOk = 0; pubWhy = std::string("shm_open(create): ") + std::strerror(errno);
                        }
                        else if (ftruncate(fd, static_cast<off_t>(len)) != 0)
                        {
                            pubOk = 0; pubWhy = std::string("ftruncate: ") + std::strerror(errno);
                        }
                        else if (!splitFill && !writeAll(fd, addr, len, 0))
                        {
                            pubOk = 0; pubWhy = std::string("write: ") + std::strerror(errno);
                        }
                        if (!pubOk && fd >= 0)
                        {
                            shm_unlink(shmName.c_str());
                            close(fd);
                            fd = -1;
                        }
                    }
                }
                MPI_Bcast(&pubOk, 1, MPI_INT, 0, nodeComm);

                if (!pubOk)
                {
                    R.status = "skipped(publisher: " + (nRank == 0 ? pubWhy : std::string("see publisher rank")) + ")";
                }
                else
                {
                    // ---- 3. everybody opens, publisher unlinks ------------
                    int openOk = 1;
                    if (nRank != 0)
                    {
                        fd = shm_open(shmName.c_str(), splitFill ? O_RDWR : O_RDONLY, 0);
                        if (fd < 0) openOk = 0;
                    }
                    openOk = nodeMin(openOk, nodeComm);   // all descriptors held
                    if (nRank == 0)
                    {
                        shm_unlink(shmName.c_str());      // name gone; object lives on via fds/mappings
                    }

                    if (!openOk)
                    {
                        R.status = "skipped(a node rank could not shm_open the object)";
                    }
                    else
                    {
                        // ---- split fill: every node rank writes its slice -
                        int writeOk = 1;
                        if (splitFill)
                        {
                            const std::size_t np = len / page;   // len is page multiple
                            const std::size_t s0 = (np * std::size_t(nRank) / std::size_t(nSize)) * page;
                            const std::size_t s1 = (np * std::size_t(nRank + 1) / std::size_t(nSize)) * page;
                            if (s1 > s0 && !writeAll(fd, static_cast<char*>(addr) + s0, s1 - s0, s0))
                            {
                                writeOk = 0;
                            }
                            writeOk = nodeMin(writeOk, nodeComm);
                        }

                        if (!writeOk)
                        {
                            R.status = "skipped(shared object write failed)";
                        }
                        else
                        {
                            // ---- 4. memcmp own region against the object --
                            void* tmp = mmap(nullptr, len, PROT_READ, MAP_SHARED, fd, 0);
                            int same = 0;
                            if (tmp != MAP_FAILED)
                            {
                                same = (std::memcmp(tmp, addr, len) == 0) ? 1 : 0;
                                munmap(tmp, len);
                            }
                            R.cmp = same;
                            // The original first and last partial pages stay private.
                            // Compare their bytes too before replacing any interior page.
                            if (tetOnly || csr)
                            {
                                unsigned long long bytes = L.bytes;
                                MPI_Bcast(&bytes, 1, MPI_UNSIGNED_LONG_LONG, 0, nodeComm);
                                if (nodeMin(bytes == L.bytes, nodeComm))
                                {
                                    const char* data = reinterpret_cast<const char*>(L.begin);
                                    const std::size_t head = L.lo - L.begin;
                                    const std::size_t tail = L.bytes - head - len;
                                    std::vector<char> edge(head + tail);
                                    if (nRank == 0)
                                    {
                                        std::memcpy(edge.data(), data, head);
                                        std::memcpy(edge.data()+head, data+head+len, tail);
                                    }
                                    MPI_Bcast(edge.data(), edge.size(), MPI_BYTE, 0, nodeComm);
                                    same = same && !std::memcmp(edge.data(), data, head)
                                        && !std::memcmp(edge.data()+head, data+head+len, tail);
                                }
                                else same = 0;
                            }
                            const int allSame = nodeMin(same, nodeComm);
                            if (!allSame)
                            {
                                R.status = same
                                    ? "skipped(WARNING: another node rank's memcmp differs)"
                                    : "skipped(WARNING: memcmp differs from the shared content)";
                            }
                            else
                            {
                                // ---- 5. replace in place ------------------
                                R.sumBefore = checksum(addr, len);
                                void* m = mmap
                                (
                                    addr, len, PROT_READ,
                                    MAP_SHARED | MAP_FIXED | MAP_POPULATE, fd, 0
                                );
                                if (m != addr)
                                {
                                    // the old mapping may already be gone
                                    std::fprintf
                                    (
                                        stderr,
                                        "dsmcMeshPageShare: FATAL: mmap(MAP_FIXED) of %s failed: %s\n",
                                        items[k].name, std::strerror(errno)
                                    );
                                    MPI_Abort(MPI_COMM_WORLD, 1);
                                }
                                R.sumAfter = checksum(addr, len);
                                R.status = (R.sumAfter == R.sumBefore)
                                    ? "replaced" : "replaced(CHECKSUM CHANGED)";
                            }
                        }
                    }
                    if (fd >= 0)
                    {
                        close(fd);
                    }
                    // everyone is done with this object before the next one
                    int dummy = 0;
                    MPI_Allreduce(MPI_IN_PLACE, &dummy, 1, MPI_INT, MPI_MIN, nodeComm);
                }
            }
            if (dsmcMemProfile::observeVma && R.status == "replaced")
                dsmcMemProfile::sharedEdges(mesh, R.name, R.begin, R.lo,
                    R.lo + R.len, R.begin + R.bytes);
            R.after = snap(false);
            R.sec = wallNow() - tk;
            recs.push_back(R);
        }
    }

    const MemSnap snap1 = snap(true);
    const double dt = wallNow() - t0;

    // ---- report: every rank formats its lines, rank 0 prints them -------
    std::ostringstream o;
    o << "MeshShare r" << wRank << " host=" << host
      << " nodeRank=" << nRank << "/" << nSize
      << " fill=" << (splitFill ? "split" : "publisher") << " pagesize=" << page
      << " wall=" << dt << "s"
      << " VmRSS_kB " << snap0.rss << "->" << snap1.rss
      << " RssAnon_kB " << snap0.anon << "->" << snap1.anon
      << " RssShmem_kB " << snap0.shmem << "->" << snap1.shmem
      << " RssFile_kB " << snap0.file << "->" << snap1.file
      << " Pss_kB " << snap0.pss << "->" << snap1.pss
      << " (PssAnon " << snap0.pssAnon << "->" << snap1.pssAnon
      << ", PssShmem " << snap0.pssShmem << "->" << snap1.pssShmem << ")";
    if (!globalNote.empty()) o << " NOTE: " << globalNote;
    o << "\n";
    for (std::size_t i = 0; i < recs.size(); ++i)
    {
        const Rec& R = recs[i];
        o << "MeshShare r" << wRank << " " << R.name
          << ": bytes=" << R.bytes << " region=" << R.len
          << " addr=0x" << std::hex << R.begin << std::dec
          << " [" << R.chunkInfo << "]"
          << " status=" << R.status
          << " memcmp=" << (R.cmp < 0 ? "n/a" : (R.cmp ? "equal" : "DIFFERENT"))
          << " checksum=" << (R.status.compare(0, 8, "replaced") != 0 ? "n/a" : (R.sumBefore == R.sumAfter ? "unchanged" : "CHANGED"))
          << " t=" << R.sec << "s"
          << " VmRSS_kB " << R.before.rss << "->" << R.after.rss
          << " RssAnon_kB " << R.before.anon << "->" << R.after.anon
          << " RssShmem_kB " << R.before.shmem << "->" << R.after.shmem << "\n";
    }
    if (csr && nRank==0)
    {
        size_t pages=0;
        for (const auto& r:recs) if (r.status=="replaced") pages+=r.len/page;
        o << "sec32c_cellfaces_csr: enabled=1 shared_pages=" << pages
          << " offsets_bytes=" << size_t(cloudCellFaces::offsets->size())*sizeof(label)
          << " indices_bytes=" << size_t(cloudCellFaces::indices->size())*sizeof(label) << "\n";
    }
    if (tetOnly && nRank == 0)
    {
        const bool shared = !recs.empty() && recs.front().status == "replaced";
        o << "sec32b_tet_share: shared=" << shared << " pages="
          << (shared ? recs.front().len/page : 0) << "\n";
    }
    const std::string mine = o.str();
    int myLen = static_cast<int>(mine.size());
    std::vector<int> lens(wSize, 0), disp(wSize, 0);
    MPI_Gather(&myLen, 1, MPI_INT, lens.data(), 1, MPI_INT, 0, MPI_COMM_WORLD);
    int tot = 0;
    if (wRank == 0)
    {
        for (int r = 0; r < wSize; ++r) { disp[r] = tot; tot += lens[r]; }
    }
    std::vector<char> all(wRank == 0 ? tot + 1 : 1, 0);
    MPI_Gatherv
    (
        const_cast<char*>(mine.data()), myLen, MPI_CHAR,
        all.data(), lens.data(), disp.data(), MPI_CHAR, 0, MPI_COMM_WORLD
    );
    if (wRank == 0)
    {
        Info<< "Replicated mesh: replicatedMeshShareMeshPages on (fill="
            << fillMode.c_str() << ")" << nl
            << std::string(all.data(), tot).c_str() << flush;
    }

    MPI_Comm_free(&nodeComm);
    dsmcMemProfile::mark("RM initialize: after mesh page sharing");
}

void run(const fvMesh& mesh, const dictionary& controlDict)
{
    share(mesh, controlDict, false);
}

void shareCsr(const fvMesh& mesh,const dictionary& dict) { share(mesh,dict,false,true); }

void shareObservedTet(const fvMesh& mesh, const dictionary& controlDict)
{
    share(mesh, controlDict, true);
}

} // End namespace dsmcMeshPageShare
} // End namespace Foam
