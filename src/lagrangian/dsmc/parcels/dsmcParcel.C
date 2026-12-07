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
#include "dsmcParcel.H"
#include "dsmcCloud.H"
#include "meshTools.H"

#include <cstdlib>
#include <cstring>
#include <atomic>
#include <mutex>
#include <new>
#include <algorithm>
#include <cmath>
#include <chrono>
#include <vector>
#include <sys/mman.h>

// * * * * * * * * * * * * H6 transfer round-trip check * * * * * * * * * * //

// Field-by-field verification of the flat TransferData record (default
// off; enabled by replicatedMeshVerifyTransfer).  The check runs on the
// migration pack path, which is single-threaded per rank, so plain file
// statics are enough.
static bool  dsmcVerifyTransferOn_ = false;
static Foam::label dsmcVerifyTransferLimit_ = 0;
static std::atomic<Foam::label> dsmcVerifyTransferCount_{0};
static std::atomic<Foam::label> dsmcVerifyTransferMismatch_{0};

// * * * * * * * * * * * * * * * M6 slab arena  * * * * * * * * * * * * * * //

// §25: per-thread allocation magazine (bounded cache over the global
// arena).  Declared before the arena class since operator new/delete
// below use it.
struct dsmcParcelMagazine
{
    static constexpr int capacity = 64;
    void* slots[capacity];
    int n = 0;
    int tid = -1;      // cached OMP thread index, set at refill (§36.4)
};

// memory_opt.md 22.3 F: the two per-thread magazines (allocate side and
// free side) are file-scope thread_local objects (they used to be
// function-local statics of operator new / operator delete) so that a
// serial-point flush can reach them from every thread.
static thread_local dsmcParcelMagazine dsmcMagazineNew_;
static thread_local dsmcParcelMagazine dsmcMagazineDel_;

// §36.4: per-thread allocation counters.  §36.3 put these inside the arena
// (i.e. under the global spinlock).  With ~48 threads queueing on that
// lock, the added critical-section work is amplified by roughly N/2, and
// the measurement showed it: unpack went 249 -> 1325 ns/parcel and the
// loop +20% (job 4916140 vs the pre-§36 baseline, same test).  The
// counters now live in a padded per-thread array, updated once per
// 64-slot magazine refill, i.e. OUTSIDE the lock and off the shared cache
// line.  Summing the array gives the process total; the per-thread slots
// also avoid false sharing.
struct dsmcAllocCounter
{
    long long v;
    char pad[56];
};
constexpr int dsmcMaxAllocThreads = 256;
static dsmcAllocCounter dsmcAllocSlots_[dsmcMaxAllocThreads];
static dsmcAllocCounter dsmcAllocRefills_[dsmcMaxAllocThreads];

// §36.3: real allocation counters for the unpack/rebuild path.  The
// magazine batches arena traffic (one global-arena lock per 64 slots), so
// the actual allocator work was invisible in the P0 report and the parcel
// count ("append") was often mistaken for an allocation count.  The arena
// counters are incremented under the arena spinlock, so they are exact
// without atomics; unpackTransfer runs in the serial receive loop, so the
// vibrational-scratch counters need no atomics either.
//   allocCalls — global-arena slot hand-outs (the real allocation count;
//                equals parcel constructions rounded up to a magazine)
//   blockAllocs — arena block mallocs (the actual ::malloc traffic)
//   peakInUse  — high-water mark of live slots (arena memory watermark)
//   vibReallocs — (A2) always 0 now: the vibrational levels are copied
//                 straight from the record into the parcel, there is no
//                 scratch list left that could grow (column kept)
//   vibMaxModes — largest vibrational-mode count seen in unpackTransfer
static long long dsmcVibReallocCount_ = 0;
static std::atomic<Foam::label> dsmcVibMaxModes_{0};

static_assert(sizeof(Foam::label) == 4 && sizeof(Foam::particle) == 88
    && sizeof(Foam::dsmcParcel) == 144 && alignof(Foam::dsmcParcel) == 8,
    "Unexpected compact parcel ABI");
static_assert(sizeof(Foam::dsmcParcel::TransferData) == 120, "flat transfer ABI");
static std::atomic<long long> coldAllocationCount{0};
static std::atomic<long long> liveColdCount{0};
static std::atomic<long long> extendedColdCount_{0};

Foam::dsmcParcel::ColdData::ColdData()
{
    ++coldAllocationCount;
    ++liveColdCount;
}

Foam::dsmcParcel::ColdData::ColdData(const ColdData& other)
:
    tracked(other.tracked ? new TrackedParcel(*other.tracked) : nullptr),
    stuck(other.stuck ? new StuckParcel(*other.stuck) : nullptr),
    vibOverflow(other.vibOverflow),
    rwf(other.rwf)
{
    std::copy_n(other.wide, 4, wide);
    updateExtended();
    ++coldAllocationCount;
    ++liveColdCount;
}

void Foam::dsmcParcel::ColdData::updateExtended()
{
    const bool needsExtended = tracked || stuck || vibOverflow.size() > 4;
    if (needsExtended != extended)
    {
        extendedColdCount_.fetch_add(needsExtended ? 1 : -1, std::memory_order_relaxed);
        extended = needsExtended;
    }
}

Foam::dsmcParcel::ColdData::~ColdData()
{
    if (extended) extendedColdCount_.fetch_sub(1, std::memory_order_relaxed);
    --liveColdCount;
}

long long Foam::dsmcParcel::extendedColdCount()
{
    return extendedColdCount_.load(std::memory_order_relaxed);
}

long long Foam::dsmcParcel::coldAllocs() { return coldAllocationCount.load(); }

bool Foam::dsmcParcel::hasColdParcels() { return liveColdCount.load() != 0; }

void Foam::dsmcParcel::releaseEmptyCold()
{
    if (cold_ && cold_->rwf == 1.0 && !cold_->tracked && !cold_->stuck && !vibEscaped()
        && typeId_ != INT16_MIN && ELevel_ != INT16_MIN
        && classification_ != INT16_MIN && newParcel_ != INT16_MIN)
    {
        delete cold_;
        cold_ = nullptr;
    }
}

void Foam::dsmcParcel::setInteger(int16_t& slot, label index, label value)
{
    if (value <= INT16_MIN || value > INT16_MAX)
    {
        ensureCold().wide[index] = value;
        slot = INT16_MIN;
    }
    else
    {
        const bool escaped = slot == INT16_MIN;
        slot = int16_t(value);
        if (escaped) releaseEmptyCold();
    }
}

Foam::labelList Foam::dsmcParcel::decodedVibLevels() const
{
    const VibView view = vibLevel();
    labelList levels(view.size());
    forAll(levels, i) levels[i] = view[i];
    return levels;
}

void Foam::dsmcParcel::fillVibLevels(label value)
{
    if (value < 0) vibLevelFatal("negative vibrational fill", value);
    setVibLevel(labelList(nVibLevels(), value));
}

void Foam::dsmcParcel::setVibLevel(label mode, label value)
{
    if (value < 0 || mode < 0 || mode >= nVibLevels())
        vibLevelFatal("invalid vibrational mode or level", value);
    if (!vibEscaped() && value < UINT16_MAX)
    {
        vibInline_[mode] = uint16_t(value);
        return;
    }
    labelList levels(decodedVibLevels());
    levels[mode] = value;
    setVibLevel(levels);
}

// Fixed-size slot allocator for dsmcParcel.  Blocks of `blockParcels_`
// parcels are carved from ::malloc'd chunks; freed slots are recycled
// through an intrusive free list stored in the slot itself (the first
// pointer-sized word, always overwritten by the next construction).
// Thread safety: a per-thread arena avoids locking on the hot path; the
// OMP thread number keys the arena.  MPI ranks never share memory.
namespace Foam
{

class dsmcParcelArena
{
public:

    static const size_t slotSize_ = sizeof(dsmcParcel);

private:

    // 4096 parcels per block (A1: 4096*176 B = 720896 B; it was
    // 4096*296 B = 1212416 B); keeps block count small while
    // bounding waste for shrinking clouds.
    static const label blockParcels_ = 4096;

public:

    //- Bytes of one block (read by the compaction/trim reports)
    static size_t blockBytes()
    {
        return slotSize_*size_t(blockParcels_);
    }

private:

    struct FreeSlot
    {
        FreeSlot* next_;
    };

    FreeSlot* freeList_;
    DynamicList<void*> blocks_;
    // memory_opt.md 22b.C: 1 = block obtained with mmap (can be returned
    // with munmap), 0 = std::malloc (default: unchanged production path)
    DynamicList<char> blockMapped_;
    label inUse_;

    // memory_opt.md 22.3 F: free slots of the blocks being emptied, taken
    // off the free list by compactCommit and put back by compactRelease
    // (so that the emptied blocks are completely free for the trim)
    std::vector<FreeSlot*> parked_;

    // §36.4: blockAllocs_ is incremented only in allocateBlock() (one per
    // 4096 parcels, under the arena lock) — too rare to matter.  The
    // per-slot counters are NOT here: see dsmcAllocSlots_ above.
    label blockAllocs_;

    void allocateBlock()
    {
        const size_t blockBytes = slotSize_*blockParcels_;
        void* mem = nullptr;
        char mapped = 0;

        if (mmapBlocks_)
        {
            // Direct mmap: glibc's dynamic mmap threshold rises to the size
            // of the first freed mmapped chunk, after which 1.2 MB blocks
            // would come from the (non-returnable) heap.
            void* p =
                mmap
                (
                    nullptr, blockBytes, PROT_READ | PROT_WRITE,
                    MAP_PRIVATE | MAP_ANONYMOUS, -1, 0
                );
            if (p != MAP_FAILED)
            {
                mem = p;
                mapped = 1;
            }
        }

        if (!mem)
        {
            mem = std::malloc(blockBytes);
        }

        if (!mem)
        {
            FatalErrorInFunction
                << "dsmcParcel arena: failed to allocate "
                << blockBytes << " bytes" << exit(FatalError);
        }
        blocks_.append(mem);
        blockMapped_.append(mapped);
        ++blockAllocs_;

        // Chain the new slots (ascending addresses for locality).
        char* base = reinterpret_cast<char*>(mem);
        for (label i = blockParcels_ - 1; i >= 0; --i)
        {
            FreeSlot* s = reinterpret_cast<FreeSlot*>(base + i*slotSize_);
            s->next_ = freeList_;
            freeList_ = s;
        }
    }

public:

    dsmcParcelArena()
    :
        freeList_(nullptr),
        blocks_(),
        blockMapped_(),
        inUse_(0),
        blockAllocs_(0)
    {}

    ~dsmcParcelArena()
    {
        forAll(blocks_, i)
        {
            if (blockMapped_[i])
            {
                munmap(blocks_[i], slotSize_*blockParcels_);
            }
            else
            {
                std::free(blocks_[i]);
            }
        }
    }

    static bool mmapBlocks_;

    void appendBlockSpans
    (
        std::vector<std::pair<std::uintptr_t, std::uintptr_t>>& spans
    ) const
    {
        forAll(blocks_, i)
        {
            const auto base = reinterpret_cast<std::uintptr_t>(blocks_[i]);
            spans.emplace_back(base, base + blockBytes());
        }
    }

    // memory_opt.md 22b.C ---------------------------------------------
    // Serial-point block accounting.  A block is "fully free" when all of
    // its slots are on the free list; slots cached in a thread magazine are
    // not on the list, so they keep their block alive.
    struct BlockRef
    {
        char* base;
        label idx;      // index into blocks_
    };

    // freeCount[p] / freeMap per position p in address-sorted order.
    void scan
    (
        std::vector<BlockRef>& sorted,
        std::vector<label>& freeCount,
        std::vector<unsigned char>* freeMap
    ) const
    {
        const label nB = blocks_.size();
        sorted.resize(nB);
        for (label i = 0; i < nB; ++i)
        {
            sorted[i].base = reinterpret_cast<char*>(blocks_[i]);
            sorted[i].idx = i;
        }
        std::sort
        (
            sorted.begin(), sorted.end(),
            [](const BlockRef& a, const BlockRef& b){ return a.base < b.base; }
        );

        freeCount.assign(size_t(nB), 0);
        if (freeMap)
        {
            freeMap->assign(size_t(nB)*size_t(blockParcels_), 0);
        }

        for (FreeSlot* s = freeList_; s; s = s->next_)
        {
            char* a = reinterpret_cast<char*>(s);
            auto it =
                std::upper_bound
                (
                    sorted.begin(), sorted.end(), a,
                    [](char* v, const BlockRef& b){ return v < b.base; }
                );
            if (it == sorted.begin())
            {
                FatalErrorInFunction
                    << "dsmcParcel arena: free-list slot outside every block"
                    << exit(FatalError);
            }
            --it;
            const size_t off = size_t(a - it->base);
            if (off >= slotSize_*size_t(blockParcels_))
            {
                FatalErrorInFunction
                    << "dsmcParcel arena: free-list slot outside every block"
                    << exit(FatalError);
            }
            const size_t p = size_t(it - sorted.begin());
            ++freeCount[p];
            if (freeMap)
            {
                (*freeMap)[p*size_t(blockParcels_) + off/slotSize_] = 1;
            }
        }
    }

    void fillStats
    (
        const std::vector<BlockRef>& sorted,
        const std::vector<label>& freeCount,
        dsmcArenaStats& st
    ) const
    {
        st.blocks = blocks_.size();
        st.inUse = inUse_;
        st.blockAllocs = blockAllocs_;
        st.freeSlots = 0;
        st.fullyFreeBlocks = 0;
        st.mmapBlocks = 0;
        for (int i = 0; i < 6; ++i)
        {
            st.hist[i] = 0;
        }
        for (size_t p = 0; p < sorted.size(); ++p)
        {
            const label used = blockParcels_ - freeCount[p];
            st.freeSlots += freeCount[p];
            if (blockMapped_[sorted[p].idx])
            {
                ++st.mmapBlocks;
            }
            if (used == 0)
            {
                ++st.fullyFreeBlocks;
                ++st.hist[0];
            }
            else if (used == blockParcels_)
            {
                ++st.hist[5];
            }
            else
            {
                const double f = double(used)/double(blockParcels_);
                ++st.hist[f <= 0.25 ? 1 : (f <= 0.5 ? 2 : (f <= 0.75 ? 3 : 4))];
            }
        }
    }

    void measure(dsmcArenaStats& st) const
    {
        const auto t0 = std::chrono::steady_clock::now();
        std::vector<BlockRef> sorted;
        std::vector<label> freeCount;
        scan(sorted, freeCount, nullptr);
        fillStats(sorted, freeCount, st);
        st.freeSlotsAfter = st.freeSlots;
        st.trimmedBlocks = 0;
        st.wall =
            std::chrono::duration<double>
            (
                std::chrono::steady_clock::now() - t0
            ).count();
    }

    // Return completely free mmap'd blocks, keeping at least
    // retainFraction*inUse free slots, then rebuild the free list in
    // ascending address order.  Stats are those BEFORE the trim, plus
    // trimmedBlocks/freeSlotsAfter.
    void trim(const double retainFraction, dsmcArenaStats& st)
    {
        const auto t0 = std::chrono::steady_clock::now();
        std::vector<BlockRef> sorted;
        std::vector<label> freeCount;
        std::vector<unsigned char> freeMap;
        scan(sorted, freeCount, &freeMap);
        fillStats(sorted, freeCount, st);

        const long long retain =
            (long long)std::ceil(retainFraction*double(inUse_));
        long long canRemove =
            (st.freeSlots > retain)
          ? (st.freeSlots - retain)/blockParcels_
          : 0;

        const size_t nB = sorted.size();
        std::vector<unsigned char> removed(nB, 0);
        long long nRemoved = 0;
        for (size_t q = nB; q-- > 0 && nRemoved < canRemove; )
        {
            if
            (
                freeCount[q] == blockParcels_
             && blockMapped_[sorted[q].idx]
            )
            {
                removed[q] = 1;
                ++nRemoved;
            }
        }

        if (nRemoved > 0)
        {
            std::vector<unsigned char> dropIdx(nB, 0);
            for (size_t q = 0; q < nB; ++q)
            {
                if (removed[q])
                {
                    dropIdx[size_t(sorted[q].idx)] = 1;
                    munmap
                    (
                        sorted[q].base, slotSize_*size_t(blockParcels_)
                    );
                }
            }

            DynamicList<void*> newBlocks;
            DynamicList<char> newMapped;
            newBlocks.setCapacity(blocks_.size());
            newMapped.setCapacity(blocks_.size());
            forAll(blocks_, i)
            {
                if (!dropIdx[size_t(i)])
                {
                    newBlocks.append(blocks_[i]);
                    newMapped.append(blockMapped_[i]);
                }
            }
            blocks_.transfer(newBlocks);
            blockMapped_.transfer(newMapped);
        }

        // Ascending-address free list over the surviving blocks
        freeList_ = nullptr;
        long long nFree = 0;
        for (size_t q = nB; q-- > 0; )
        {
            if (removed[q])
            {
                continue;
            }
            char* base = sorted[q].base;
            for (label i = blockParcels_ - 1; i >= 0; --i)
            {
                if (freeMap[q*size_t(blockParcels_) + size_t(i)])
                {
                    FreeSlot* s =
                        reinterpret_cast<FreeSlot*>(base + size_t(i)*slotSize_);
                    s->next_ = freeList_;
                    freeList_ = s;
                    ++nFree;
                }
            }
        }

        st.trimmedBlocks = nRemoved;
        st.freeSlotsAfter = nFree;
        st.wall =
            std::chrono::duration<double>
            (
                std::chrono::steady_clock::now() - t0
            ).count();
    }

    // memory_opt.md 22.3 F: choose the blocks to empty.  Only mmap'd blocks
    // can be returned.  The blocks with the fewest slots in use come first;
    // at most canRemove = floor((free - retain)/slotsPerBlock) blocks are
    // taken, which (a) leaves at least `retain` free slots after the
    // return and (b) guarantees that the other blocks hold enough free
    // slots for every parcel that has to move (free >= slotsPerBlock*n).
    void compactPlan
    (
        const double retainFraction,
        dsmcArenaCompactPlan& plan
    ) const
    {
        const auto t0 = std::chrono::steady_clock::now();
        std::vector<BlockRef> sorted;
        std::vector<label> freeCount;
        scan(sorted, freeCount, nullptr);
        dsmcArenaStats st;
        fillStats(sorted, freeCount, st);

        plan.blocksBefore = st.blocks;
        plan.mmapBlocks = st.mmapBlocks;
        plan.freeSlotsBefore = st.freeSlots;
        plan.inUse = inUse_;
        plan.retainSlots =
            (long long)std::ceil(retainFraction*double(inUse_));
        plan.canRemove =
            (st.freeSlots > plan.retainSlots)
          ? (st.freeSlots - plan.retainSlots)/blockParcels_
          : 0;
        plan.blockBytes = std::uintptr_t(slotSize_)*std::uintptr_t(blockParcels_);
        plan.slotSize = slotSize_;
        plan.blockParcels = blockParcels_;

        std::vector<size_t> cand;
        for (size_t p = 0; p < sorted.size(); ++p)
        {
            if (blockMapped_[sorted[p].idx])
            {
                cand.push_back(p);
            }
        }
        std::stable_sort
        (
            cand.begin(), cand.end(),
            [&](size_t x, size_t y)
            {
                return freeCount[x] > freeCount[y];     // fewest in use first
            }
        );

        const size_t nSel =
            size_t(std::min<long long>(plan.canRemove, (long long)cand.size()));
        plan.evacBase.clear();
        plan.evacBlocks = 0;
        plan.evacFullyFree = 0;
        plan.expectedParcels = 0;
        for (size_t k = 0; k < nSel; ++k)
        {
            const size_t p = cand[k];
            plan.evacBase.push_back
            (
                reinterpret_cast<std::uintptr_t>(sorted[p].base)
            );
            ++plan.evacBlocks;
            if (freeCount[p] == blockParcels_)
            {
                ++plan.evacFullyFree;
            }
            plan.expectedParcels += blockParcels_ - freeCount[p];
        }
        std::sort(plan.evacBase.begin(), plan.evacBase.end());
        plan.wallPlan =
            std::chrono::duration<double>
            (
                std::chrono::steady_clock::now() - t0
            ).count();
    }

    // Rebuild the free list over the blocks that are NOT being emptied
    // (ascending addresses) and take nTargets slots from it.  Returns
    // false, leaving the arena untouched, if those blocks do not hold
    // nTargets free slots.
    bool compactCommit
    (
        const dsmcArenaCompactPlan& plan,
        const long long nTargets,
        void** targets
    )
    {
        std::vector<BlockRef> sorted;
        std::vector<label> freeCount;
        std::vector<unsigned char> freeMap;
        scan(sorted, freeCount, &freeMap);

        const size_t nB = sorted.size();
        std::vector<unsigned char> isE(nB, 0);
        long long freeOutside = 0;
        for (size_t q = 0; q < nB; ++q)
        {
            isE[q] =
                std::binary_search
                (
                    plan.evacBase.begin(), plan.evacBase.end(),
                    reinterpret_cast<std::uintptr_t>(sorted[q].base)
                ) ? 1 : 0;
            if (!isE[q])
            {
                freeOutside += freeCount[q];
            }
        }
        if (freeOutside < nTargets)
        {
            return false;
        }

        freeList_ = nullptr;
        parked_.clear();
        for (size_t q = nB; q-- > 0; )
        {
            char* base = sorted[q].base;
            for (label i = blockParcels_ - 1; i >= 0; --i)
            {
                if (freeMap[q*size_t(blockParcels_) + size_t(i)])
                {
                    FreeSlot* s =
                        reinterpret_cast<FreeSlot*>(base + size_t(i)*slotSize_);
                    if (isE[q])
                    {
                        parked_.push_back(s);
                    }
                    else
                    {
                        s->next_ = freeList_;
                        freeList_ = s;
                    }
                }
            }
        }

        for (long long i = 0; i < nTargets; ++i)
        {
            targets[i] = allocate();
        }
        return true;
    }

    // Give the old slots back and put the parked free slots of the emptied
    // blocks on the free list again.  Their blocks are then completely free.
    void compactRelease(void* const* oldSlots, const long long n)
    {
        for (long long i = 0; i < n; ++i)
        {
            deallocate(oldSlots[i]);
        }
        for (size_t i = 0; i < parked_.size(); ++i)
        {
            parked_[i]->next_ = freeList_;
            freeList_ = parked_[i];
        }
        parked_.clear();
        parked_.shrink_to_fit();
    }

    // ------------------------------------------------------------------
    // mem22o: fast compaction.  State kept between PlanFast / Assign /
    // Finish (serial point, no thread allocates in between).
    // ------------------------------------------------------------------
    std::vector<BlockRef> cSorted_;            // blocks by address
    std::vector<std::uintptr_t> cBases_;       // their base addresses
    std::vector<unsigned char> cUsed_;         // one flag per slot (sorted order)
    std::vector<label> cFree_;                 // free slots per block
    std::vector<label> cTake_;                 // targets taken per block
    std::vector<unsigned char> cIsE_;          // block is emptied

    void compactClear()
    {
        std::vector<BlockRef>().swap(cSorted_);
        std::vector<std::uintptr_t>().swap(cBases_);
        std::vector<unsigned char>().swap(cUsed_);
        std::vector<label>().swap(cFree_);
        std::vector<label>().swap(cTake_);
        std::vector<unsigned char>().swap(cIsE_);
    }

    bool compactPlanFast
    (
        const double retainFraction,
        dsmcArenaCompactPlan& plan,
        const void* const* ptrs,
        const long long n,
        const long long vmaNow,
        const long long vmaLimit,
        const bool verifyFreeList,
        const char*& why
    )
    {
        const dsmcParcelSpan one = {const_cast<void* const*>(ptrs), n};
        return compactPlanFastSpans
        (
            retainFraction, 0, 0, plan, &one, 1,
            vmaNow, vmaLimit, verifyFreeList, why
        );
    }

    // batchcompact 27.7: the plan from several pointer arrays (a single
    // array, retainExtraSlots 0 and maxEvacParcels 0 is the former plan)
    bool compactPlanFastSpans
    (
        const double retainFraction,
        const long long retainExtraSlots,
        const long long maxEvacParcels,
        dsmcArenaCompactPlan& plan,
        const dsmcParcelSpan* spans,
        const int nSpans,
        const long long vmaNow,
        const long long vmaLimit,
        const bool verifyFreeList,
        const char*& why
    )
    {
        long long n = 0;
        for (int sp = 0; sp < nSpans; ++sp)
        {
            n += spans[sp].n;
        }
        const auto t0 = std::chrono::steady_clock::now();
        compactClear();
        why = "";
        const label nB = blocks_.size();
        const size_t bp = size_t(blockParcels_);
        const std::uintptr_t blockBytes =
            std::uintptr_t(slotSize_)*std::uintptr_t(blockParcels_);

        plan.blocksBefore = nB;
        plan.inUse = inUse_;
        plan.blockBytes = blockBytes;
        plan.slotSize = slotSize_;
        plan.blockParcels = blockParcels_;
        plan.evacBase.clear();
        plan.evacBlocks = plan.evacFullyFree = plan.expectedParcels = 0;
        plan.vmaNow = vmaNow;
        plan.vmaLimit = vmaLimit;
        plan.vmaEstDelta = 0;
        plan.vmaDroppedBlocks = plan.vmaDroppedSegments = 0;
        long long nMapped = 0;
        forAll(blockMapped_, i)
        {
            nMapped += blockMapped_[i] ? 1 : 0;
        }
        plan.mmapBlocks = nMapped;

        if (nB == 0)
        {
            why = "arena has no blocks";
            return false;
        }
        if (static_cast<long long>(inUse_) != n)
        {
            why = "arena in-use slots != parcels in the cloud";
            return false;
        }

        // free slots / retain / canRemove from the counters alone: ranks
        // without a compaction need return here without touching a slot
        const long long freeTotal = static_cast<long long>(nB)*blockParcels_ - inUse_;
        plan.freeSlotsBefore = freeTotal;
        plan.retainSlots =
            (long long)std::ceil(retainFraction*double(inUse_))
          + retainExtraSlots;
        plan.canRemove =
            (freeTotal > plan.retainSlots)
          ? (freeTotal - plan.retainSlots)/blockParcels_
          : 0;
        if (plan.canRemove == 0 || nMapped == 0)
        {
            plan.wallPlan =
                std::chrono::duration<double>
                (
                    std::chrono::steady_clock::now() - t0
                ).count();
            return true;
        }

        cSorted_.resize(nB);
        for (label i = 0; i < nB; ++i)
        {
            cSorted_[i].base = reinterpret_cast<char*>(blocks_[i]);
            cSorted_[i].idx = i;
        }
        std::sort
        (
            cSorted_.begin(), cSorted_.end(),
            [](const BlockRef& a, const BlockRef& b){ return a.base < b.base; }
        );
        cBases_.resize(nB);
        for (label i = 0; i < nB; ++i)
        {
            cBases_[i] = reinterpret_cast<std::uintptr_t>(cSorted_[i].base);
        }

        // used-slot map from the parcel pointers (parallel)
        cUsed_.assign(size_t(nB)*bp, 0);
        std::vector<label> usedCnt(nB, 0);
        long long bad = 0;
        #pragma omp parallel reduction(+:bad)
        {
            std::vector<label> loc(nB, 0);
            for (int sp = 0; sp < nSpans; ++sp)
            {
            const void* const* ptrs = spans[sp].data;
            const long long ns = spans[sp].n;
            #pragma omp for schedule(static) nowait
            for (long long i = 0; i < ns; ++i)
            {
                const std::uintptr_t a =
                    reinterpret_cast<std::uintptr_t>(ptrs[i]);
                auto it =
                    std::upper_bound(cBases_.begin(), cBases_.end(), a);
                if (it == cBases_.begin())
                {
                    ++bad;
                    continue;
                }
                --it;
                const std::uintptr_t off = a - *it;
                if (off >= blockBytes || off % slotSize_)
                {
                    ++bad;
                    continue;
                }
                const size_t pos = size_t(it - cBases_.begin());
                unsigned char& u = cUsed_[pos*bp + size_t(off/slotSize_)];
                if (u)
                {
                    ++bad;      // the same slot twice
                    continue;
                }
                u = 1;
                ++loc[pos];
            }
            }
            #pragma omp critical(dsmcCompactPlanFast)
            {
                for (label p = 0; p < nB; ++p)
                {
                    usedCnt[p] += loc[p];
                }
            }
        }
        if (bad)
        {
            why = "parcel pointer outside the arena blocks or duplicated";
            compactClear();
            return false;
        }

        if (verifyFreeList)
        {
            // independent check of the derived map: every slot on the free
            // list is unused and the list length is the complement
            long long len = 0, wrong = 0;
            for (FreeSlot* s = freeList_; s; s = s->next_)
            {
                const std::uintptr_t a = reinterpret_cast<std::uintptr_t>(s);
                auto it =
                    std::upper_bound(cBases_.begin(), cBases_.end(), a);
                if (it == cBases_.begin()) { ++wrong; ++len; continue; }
                --it;
                const std::uintptr_t off = a - *it;
                if
                (
                    off >= blockBytes || off % slotSize_
                 || cUsed_[size_t(it - cBases_.begin())*bp
                           + size_t(off/slotSize_)]
                )
                {
                    ++wrong;
                }
                ++len;
            }
            if (wrong || len != freeTotal)
            {
                why = "free list does not match the complement of the "
                      "parcel slots";
                compactClear();
                return false;
            }
        }

        cFree_.resize(nB);
        for (label p = 0; p < nB; ++p)
        {
            cFree_[p] = blockParcels_ - usedCnt[p];
        }

        // select: mapped blocks, 5%-occupancy buckets ascending, address
        // order inside a bucket (adjacent blocks are preferred, they split
        // fewer mappings when returned)
        std::vector<label> cand;
        for (label p = 0; p < nB; ++p)
        {
            if (blockMapped_[cSorted_[p].idx])
            {
                cand.push_back(p);
            }
        }
        auto bucket = [&](label p){ return (usedCnt[p]*20)/blockParcels_; };
        std::stable_sort
        (
            cand.begin(), cand.end(),
            [&](label x, label y){ return bucket(x) < bucket(y); }
        );
        size_t nSel =
            size_t(std::min<long long>(plan.canRemove, (long long)cand.size()));
        if (maxEvacParcels > 0)
        {
            // bound the copy work: the sparsest blocks first, stop before
            // the parcels held by the selected blocks exceed the limit
            long long held = 0;
            size_t k = 0;
            while (k < nSel && held + usedCnt[cand[k]] <= maxEvacParcels)
            {
                held += usedCnt[cand[k]];
                ++k;
            }
            nSel = k;
        }
        cIsE_.assign(size_t(nB), 0);
        for (size_t k = 0; k < nSel; ++k)
        {
            cIsE_[size_t(cand[k])] = 1;
        }

        // VMA protection: returning a block in the middle of a run of
        // address-adjacent blocks splits one mapping into two, at the end of
        // a run it changes nothing, a whole isolated block removes one.
        {
            auto adj = [&](label p)    // block p is address-adjacent to p+1
            {
                return p + 1 < nB && cBases_[p + 1] == cBases_[p] + blockBytes;
            };
            struct Seg { label s, e; int delta; };
            std::vector<Seg> segs;
            long long est = 0;
            for (label p = 0; p < nB; )
            {
                if (!cIsE_[p]) { ++p; continue; }
                label e = p;
                while (e + 1 < nB && cIsE_[e + 1] && adj(e)) ++e;
                const bool leftN = (p > 0 && adj(p - 1));
                const bool rightN = adj(e);
                const int d = (leftN && rightN) ? 1 : ((leftN || rightN) ? 0 : -1);
                segs.push_back({p, e, d});
                est += d;
                p = e + 1;
            }
            plan.vmaEstDelta = est;
            if (vmaLimit > 0 && vmaNow + est > vmaLimit)
            {
                std::vector<size_t> splitters;
                for (size_t i = 0; i < segs.size(); ++i)
                {
                    if (segs[i].delta > 0) splitters.push_back(i);
                }
                std::stable_sort
                (
                    splitters.begin(), splitters.end(),
                    [&](size_t x, size_t y)
                    {
                        return (segs[x].e - segs[x].s) < (segs[y].e - segs[y].s);
                    }
                );
                for (size_t k = 0; k < splitters.size() && vmaNow + est > vmaLimit; ++k)
                {
                    const Seg& g = segs[splitters[k]];
                    for (label q = g.s; q <= g.e; ++q)
                    {
                        cIsE_[q] = 0;
                        ++plan.vmaDroppedBlocks;
                    }
                    ++plan.vmaDroppedSegments;
                    est -= g.delta;
                }
                plan.vmaEstDelta = est;
            }
        }

        for (label p = 0; p < nB; ++p)
        {
            if (cIsE_[p])
            {
                plan.evacBase.push_back(cBases_[p]);
                ++plan.evacBlocks;
                if (usedCnt[p] == 0)
                {
                    ++plan.evacFullyFree;
                }
                plan.expectedParcels += usedCnt[p];
            }
        }
        plan.wallPlan =
            std::chrono::duration<double>
            (
                std::chrono::steady_clock::now() - t0
            ).count();
        return true;
    }

    // Ascending free slots of the blocks that are not emptied become the
    // targets; cUsed_ is updated so that Finish sees them as in use.
    bool compactAssign
    (
        const dsmcArenaCompactPlan& plan,
        const long long n,
        void** targets
    )
    {
        (void)plan;
        const label nB = cSorted_.size();
        if (nB == 0 || cIsE_.size() != size_t(nB))
        {
            return false;
        }
        const size_t bp = size_t(blockParcels_);
        std::vector<long long> off(size_t(nB) + 1, 0);
        for (label p = 0; p < nB; ++p)
        {
            off[size_t(p) + 1] = off[size_t(p)] + (cIsE_[p] ? 0 : cFree_[p]);
        }
        if (off[size_t(nB)] < n)
        {
            return false;
        }
        cTake_.assign(size_t(nB), 0);
        #pragma omp parallel for schedule(dynamic, 16)
        for (label p = 0; p < nB; ++p)
        {
            if (cIsE_[p] || off[size_t(p)] >= n)
            {
                continue;
            }
            const long long take = std::min<long long>(cFree_[p], n - off[size_t(p)]);
            cTake_[p] = label(take);
            long long k = 0;
            char* base = cSorted_[p].base;
            for (size_t s = 0; s < bp && k < take; ++s)
            {
                unsigned char& u = cUsed_[size_t(p)*bp + s];
                if (!u)
                {
                    u = 1;
                    targets[off[size_t(p)] + k] = base + s*slotSize_;
                    ++k;
                }
            }
        }
        return true;
    }

    // New free list from the slot map, unmap the emptied blocks.  inUse_ is
    // unchanged (the parcels were copied, not added).
    bool compactFinish
    (
        const dsmcArenaCompactPlan& plan,
        const long long nMoved,
        dsmcArenaStats& st,
        const bool verify
    )
    {
        (void)nMoved;
        const auto t0 = std::chrono::steady_clock::now();
        const label nB = cSorted_.size();
        const size_t bp = size_t(blockParcels_);
        std::vector<FreeSlot*> head(size_t(nB), nullptr), tail(size_t(nB), nullptr);
        std::vector<label> cnt(size_t(nB), 0);

        #pragma omp parallel for schedule(dynamic, 16)
        for (label p = 0; p < nB; ++p)
        {
            if (cIsE_[p])
            {
                continue;
            }
            char* base = cSorted_[p].base;
            FreeSlot* h = nullptr;
            FreeSlot* t = nullptr;
            label c = 0;
            for (size_t s = 0; s < bp; ++s)
            {
                if (!cUsed_[size_t(p)*bp + s])
                {
                    FreeSlot* f = reinterpret_cast<FreeSlot*>(base + s*slotSize_);
                    f->next_ = nullptr;
                    if (t) t->next_ = f; else h = f;
                    t = f;
                    ++c;
                }
            }
            head[size_t(p)] = h;
            tail[size_t(p)] = t;
            cnt[size_t(p)] = c;
        }
        freeList_ = nullptr;
        FreeSlot* lastTail = nullptr;
        long long nFree = 0;
        for (label p = 0; p < nB; ++p)
        {
            if (cIsE_[p] || !cnt[size_t(p)])
            {
                continue;
            }
            if (lastTail) lastTail->next_ = head[size_t(p)]; else freeList_ = head[size_t(p)];
            lastTail = tail[size_t(p)];
            nFree += cnt[size_t(p)];
        }

        bool ok = true;
        if (verify)
        {
            long long len = 0, wrong = 0;
            for (FreeSlot* f = freeList_; f; f = f->next_)
            {
                const std::uintptr_t a = reinterpret_cast<std::uintptr_t>(f);
                auto it = std::upper_bound(cBases_.begin(), cBases_.end(), a);
                if (it == cBases_.begin()) { ++wrong; ++len; continue; }
                --it;
                const size_t pos = size_t(it - cBases_.begin());
                const std::uintptr_t off = a - *it;
                if (cIsE_[pos] || off >= plan.blockBytes || off % slotSize_ || cUsed_[pos*bp + size_t(off/slotSize_)])
                {
                    ++wrong;
                }
                ++len;
            }
            ok = (wrong == 0 && len == nFree);
        }

        // unmap, drop from the block tables
        long long nRemoved = 0;
        std::vector<unsigned char> dropIdx(size_t(blocks_.size()), 0);
        for (label p = 0; p < nB; ++p)
        {
            if (cIsE_[p])
            {
                munmap(cSorted_[p].base, size_t(plan.blockBytes));
                dropIdx[size_t(cSorted_[p].idx)] = 1;
                ++nRemoved;
            }
        }
        if (nRemoved > 0)
        {
            DynamicList<void*> newBlocks;
            DynamicList<char> newMapped;
            newBlocks.setCapacity(blocks_.size());
            newMapped.setCapacity(blocks_.size());
            forAll(blocks_, i)
            {
                if (!dropIdx[size_t(i)])
                {
                    newBlocks.append(blocks_[i]);
                    newMapped.append(blockMapped_[i]);
                }
            }
            blocks_.transfer(newBlocks);
            blockMapped_.transfer(newMapped);
        }

        st.blocks = nB;
        st.trimmedBlocks = nRemoved;
        st.freeSlotsAfter = nFree;
        st.inUse = inUse_;
        st.freeSlots = plan.freeSlotsBefore;
        st.wall =
            std::chrono::duration<double>
            (
                std::chrono::steady_clock::now() - t0
            ).count();
        compactClear();
        return ok;
    }

    void* allocate()
    {
        if (!freeList_)
        {
            allocateBlock();
        }
        FreeSlot* s = freeList_;
        freeList_ = s->next_;
        ++inUse_;
        return s;
    }

    void deallocate(void* ptr)
    {
        if (!ptr)
        {
            return;
        }
        FreeSlot* s = reinterpret_cast<FreeSlot*>(ptr);
        s->next_ = freeList_;
        freeList_ = s;
        --inUse_;
    }

    // §36.4 accessors.  blockAllocs_/inUse_ are read at report time, when
    // no thread is inside the arena (the writers are serialized by the
    // arena lock, so the values are consistent).
    label blockAllocs() const { return blockAllocs_; }
    label inUse() const { return inUse_; }

    // batchcompact 27.7: free-slot count from the counters (no walk of the
    // free list; the thread magazines count as in use)
    long long slotCapacity() const
    {
        return static_cast<long long>(blocks_.size())*blockParcels_;
    }
    long long freeSlotsApprox() const
    {
        return slotCapacity() - static_cast<long long>(inUse_);
    }

    // M6-ratchet fix: a single global arena.  Per-thread arenas ratchet
    // when parcels are created and destroyed on different threads
    // (boundary injection/outflow, DLB repacking): each thread's arena
    // grows to its own peak and never shrinks, so total memory tracks
    // the SUM of per-thread peaks, which drifts upward without bound.
    // A global arena recycles slots across threads; the spinlock costs
    // ~100ns per op against a churn of ~1% of the cloud per step.
    static dsmcParcelArena& globalArena()
    {
        static dsmcParcelArena arena;
        return arena;
    }

    static std::atomic_flag lock_;

    static void lockArena()
    {
        while (lock_.test_and_set(std::memory_order_acquire))
        {
        }
    }

    static void unlockArena()
    {
        lock_.clear(std::memory_order_release);
    }
};


} // End namespace Foam

#include <chrono>

#ifdef _OPENMP
    #include <omp.h>
#endif

namespace
{
using MoveDetailClock = std::chrono::steady_clock;

inline Foam::scalar elapsedMoveDetailSeconds
(
    const MoveDetailClock::time_point& start
)
{
    return std::chrono::duration<Foam::scalar>
    (
        MoveDetailClock::now() - start
    ).count();
}

inline bool useOpenMPMoveCriticals(const Foam::dsmcCloud& cloud)
{
    #ifdef _OPENMP
    return cloud.openmpMoveEnabled() && omp_in_parallel();
    #else
    return false;
    #endif
}

inline Foam::scalar moveSample01
(
    Foam::dsmcCloud& cloud,
    Foam::dsmcParcel::trackingData& td
)
{
    if (useOpenMPMoveCriticals(cloud) && td.fastRng)
    {
        return td.moveRng.sample01();
    }

    #ifdef _OPENMP
    if (useOpenMPMoveCriticals(cloud))
    {
        Foam::scalar value = 0;
        #pragma omp critical(dsmcMoveRandom)
        {
            value = cloud.rndGen().sample01<Foam::scalar>();
        }
        return value;
    }
    #endif

    return cloud.rndGen().sample01<Foam::scalar>();
}

inline void trackParcelFaceTransitionThreadSafe
(
    Foam::dsmcCloud& cloud,
    const Foam::dsmcParcel& p
)
{
    if (useOpenMPMoveCriticals(cloud))
    {
        #pragma omp critical(dsmcMoveTracker)
        {
            cloud.tracker().trackParcelFaceTransition(p);
        }
    }
    else
    {
        cloud.tracker().trackParcelFaceTransition(p);
    }
}

inline void controlCyclicBoundaryThreadSafe
(
    Foam::dsmcCloud& cloud,
    const Foam::label modelI,
    Foam::dsmcParcel& p,
    Foam::dsmcParcel::trackingData& td
)
{
    if (useOpenMPMoveCriticals(cloud))
    {
        #pragma omp critical(dsmcMoveBoundary)
        {
            cloud.boundaries().cyclicBoundaryModels()[modelI]->controlMol(p, td);
        }
    }
    else
    {
        cloud.boundaries().cyclicBoundaryModels()[modelI]->controlMol(p, td);
    }
}

inline void controlPatchBoundaryThreadSafe
(
    Foam::dsmcCloud& cloud,
    const Foam::label modelI,
    Foam::dsmcParcel& p,
    Foam::dsmcParcel::trackingData& td
)
{
    Foam::dsmcPatchBoundary& model =
        cloud.boundaries().patchBoundaryModels()[modelI]();

    if (useOpenMPMoveCriticals(cloud))
    {
        // Patch models may update shared wall measurements and use cloud RNG.
        #pragma omp critical(dsmcMoveBoundary)
        {
            model.controlParticle(p, td);
        }
    }
    else
    {
        model.controlParticle(p, td);
    }
}
}


// * * * * * * * * * * * * * * * Static Data * * * * * * * * * * * * * * * * //

Foam::label Foam::dsmcParcel::TrackedParcel::nDELETED = 0;


// A1 parcel slimming: tracked_ is a pointer that is null for every untracked
// parcel.  The const accessor returns this object instead (built on first
// use, so no static-initialisation-order dependence on vector::zero).
const Foam::dsmcParcel::TrackedParcel& Foam::dsmcParcel::defaultTracked()
{
    static const TrackedParcel noTracked;
    return noTracked;
}


void Foam::dsmcParcel::trackedNullFatal
(
    const char* callerFile,
    const int callerLine
) const
{
    FatalErrorInFunction
        << "non-const dsmcParcel::tracked() called on a parcel that has no "
        << "TrackedParcel object (tracked_ == nullptr; the parcel is not "
        << "tracked). There is deliberately no implicit allocation: check "
        << "isTracked() or call setTracked(...) first, or use the const "
        << "accessor for read-only access. Called from "
        << (callerFile ? callerFile : "?") << ':' << callerLine << nl
        << "    parcel position " << position() << " cell " << cell()
        << " typeId " << typeId()
        << abort(FatalError);
}

void Foam::dsmcParcel::vibLevelFatal(const char* what, const label value)
{
    FatalErrorInFunction
        << "dsmcParcel vibrational levels: " << what << " (" << value
        << ")"
        << abort(FatalError);
}

const Foam::label Foam::dsmcParcel::trackingData::offloadNBuckets = 12;


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::dsmcParcel::trackingData::offloadProbeInit(bool observeOn)
{
    offloadProbeOn = observeOn;
    offloadCurBucket = -1;
    offloadCurSafe = false;
    for (label b = 0; b < offloadNBuckets; ++b)
    {
        offHistP[b] = 0;
        offHistT[b] = 0;
        offHistB[b] = 0;
    }
    offSafeP = 0;
    offSafeT = 0;
    offSafeB = 0;
    offMaxMagSqrU = 0.0;
}


void Foam::dsmcParcel::trackingData::offloadBeginParticle
(
    label celli,
    scalar magSqrU,
    scalar dtCell
)
{
    if (!offloadProbeOn)
    {
        offloadCurBucket = -1;
        offloadCurSafe = false;
        return;
    }

    if (magSqrU > offMaxMagSqrU)
    {
        offMaxMagSqrU = magSqrU;
    }

    const label b = cloud().offloadDistBucket(celli);
    offloadCurBucket = (b >= 0 && b < offloadNBuckets) ? b : 0;
    ++offHistP[offloadCurBucket];

    // dlb_offload.md §3: exact per-particle screen.  safeDist_[c] is a
    // conservative lower bound (Dijkstra over cell centres minus the cell
    // circumradius, sources at 0) on the clearance of any point of the
    // cell from any boundary face; a particle is safe when that clearance
    // exceeds twice its step displacement (margin 2).
    const scalar clearance = cloud().offloadCellClearance(celli);
    offloadCurSafe =
        clearance > 0
     && clearance*clearance > 4*magSqrU*dtCell*dtCell;
    if (offloadCurSafe)
    {
        ++offSafeP;
    }
}


void Foam::dsmcParcel::trackingData::offloadProbeAccumulate
(
    const trackingData& other
)
{
    if (!other.offloadProbeOn)
    {
        return;
    }
    for (label b = 0; b < offloadNBuckets; ++b)
    {
        offHistP[b] += other.offHistP[b];
        offHistT[b] += other.offHistT[b];
        offHistB[b] += other.offHistB[b];
    }
    offSafeP += other.offSafeP;
    offSafeT += other.offSafeT;
    offSafeB += other.offSafeB;
    offMaxMagSqrU = max(offMaxMagSqrU, other.offMaxMagSqrU);
}


bool Foam::dsmcParcel::move
(
    dsmcParcel::trackingData& td,
    const scalar trackTime
)
{
    td.switchProcessor = false;
    td.keepParticle = true;

    dsmcCloud& cloud = td.cloud();
    const dsmcBoundaries& boundaries = cloud.boundaries();
    const List<label>& cyclicBoundaryToModelIds =
        boundaries.cyclicBoundaryToModelIds();
    const List<label>& patchToModelIds = boundaries.patchToModelIds();
    const bool moveDetailProfile = td.moveDetailProfile;

    if (moveDetailProfile)
    {
        ++td.moveParcels;
    }

    if (isFree())
    {
        const polyMesh& mesh = cloud.pMesh();
        const polyBoundaryMesh& pbMesh = mesh.boundaryMesh();
        const bool cartesianTracking =
            cloud.coordSystem().type() == "dsmcCartesian";
        const bool constrainCartesianTracking =
            cartesianTracking
         && (mesh.nGeometricD() < 3 || mesh.nSolutionD() < 3);
        const bool trackerActive = cloud.trackerActive();
        const bool uniformDeltaT = cloud.uniformDeltaT();

        if (newParcel() != -1)
        {
            // note: this justifies that freshly inserted parcels should be
            // tracked as if they had passed the boundary face on which they
            // have been inserted in the time step in which they are inserted.
            stepFraction() = moveSample01(cloud, td);
            setNewParcel(-1);
        }

        //scalar tEnd = (1.0 - stepFraction())*trackTime; // OLD FORMULATION
        label orgCell = cell(); // NEW VINCENT
        scalar dtCell = uniformDeltaT ? trackTime : cloud.deltaTValue(orgCell);
        scalar tEnd = (1.0 - stepFraction())*dtCell; // NEW VINCENT

        // dlb_offload.md P1: charge this particle's whole move work to its
        // starting cell (start-cell attribution, not per-crossing cell).
        td.offloadBeginParticle(orgCell, magSqr(U_), dtCell);
        //const scalar dtMax = tEnd; // OLD FORMULATION

        // For reduced-D cases, the velocity used to track needs to be
        // constrained, but the actual U_ of the parcel must not be
        // altered or used, as it is altered by patch interactions one
        // needs to retain its 3D value for collision purposes.
        vector Utracking = U_;

        while (td.keepParticle && !td.switchProcessor && tEnd > ROOTVSMALL)
        {
            Utracking = U_;

            if (constrainCartesianTracking)
            {
                // Apply correction to position for reduced-D cases,
                // but not for axisymmetric cases
                meshTools::constrainToMeshCentre(mesh, position());

                // Apply correction to velocity to constrain tracking for
                // reduced-D cases,  but not for axisymmetric cases
                meshTools::constrainDirection(mesh, mesh.solutionD(), Utracking);
            }

            //- Set the Lagrangian time-step
            //scalar dt = min(dtMax, tEnd); // OLD FORMULATION
            scalar dt = tEnd; // NEW VINCENT

            orgCell = cell(); // NEW VINCENT
            label tetFaceBefore = -1;
            label tetPtBefore = -1;

            td.offloadTrackEvent();

            if (moveDetailProfile)
            {
                ++td.moveTrackCalls;
                tetFaceBefore = tetFace();
                tetPtBefore = tetPt();
                // Flag on the starting cell: cell() is stale after
                // trackToFace.
                const bool nearWallStart =
                    td.nearWallCells
                  ? (*td.nearWallCells)[cell()]
                  : false;
                const auto tTrack0 = MoveDetailClock::now();
                dt *= trackToFace(position() + dt*Utracking, td, true);
                const scalar tTrackElapsed =
                    elapsedMoveDetailSeconds(tTrack0);
                td.moveTrackWallTime += tTrackElapsed;

                // §11.6: split by nearWall vs interior cell.
                if (td.nearWallCells)
                {
                    if (nearWallStart)
                    {
                        ++td.moveWallCellTrackCalls;
                        td.moveWallCellTrackWallTime += tTrackElapsed;
                    }
                    else
                    {
                        ++td.moveInteriorTrackCalls;
                        td.moveInteriorTrackWallTime += tTrackElapsed;
                    }
                }

                if (face() != -1)
                {
                    ++td.moveFaceHits;
                }
                else if
                (
                    cell() == orgCell
                 && tetFace() == tetFaceBefore
                 && tetPt() == tetPtBefore
                )
                {
                    ++td.moveSameTetNoFaceHits;
                }
                else
                {
                    ++td.moveInternalTetNoFaceHits;
                }
            }
            else
            {
                dt *= trackToFace(position() + dt*Utracking, td, true);
            }
            const label destCell = cell(); // NEW VINCENT

            tEnd -= dt;

            if (!uniformDeltaT)
            {
                dtCell = cloud.deltaTValue(orgCell);
            }

            stepFraction() = 1.0 - tEnd/dtCell; // NEW VINCENT
            //stepFraction() = 1.0 - tEnd/trackTime; // OLD FORMULATION

            /*if (destCell != orgCell)
            {
                tEnd *= cloud.deltaTValue(destCell)
                    /cloud.deltaTValue(orgCell);
            } // NEW VINCENT*/

            //- face tracking info
            if (face() != -1 && trackerActive)
            {
                //- measure flux properties
                if (moveDetailProfile)
                {
                    const auto tTracker0 = MoveDetailClock::now();
                    trackParcelFaceTransitionThreadSafe(cloud, *this);
                    td.moveTrackerWallTime += elapsedMoveDetailSeconds(tTracker0);
                }
                else
                {
                    trackParcelFaceTransitionThreadSafe(cloud, *this);
                }
            }

            if (onBoundary() && td.keepParticle)
            {
                const label patchIndex = patch(face());

                if (isA<processorPolyPatch>(pbMesh[patchIndex]))
                {
                    if (moveDetailProfile)
                    {
                        ++td.moveProcessorHits;
                    }
                    td.switchProcessor = true;
                }

                if
                (
                    patchIndex >= 0
                 && patchIndex < cyclicBoundaryToModelIds.size()
                )
                {
                    const label cyclicModelId = cyclicBoundaryToModelIds[patchIndex];

                    if (cyclicModelId >= 0)
                    {
                        td.offloadBoundaryEvent();
                        if (moveDetailProfile)
                        {
                            ++td.moveCyclicHits;
                            const auto tBoundary0 = MoveDetailClock::now();
                            controlCyclicBoundaryThreadSafe
                            (
                                cloud,
                                cyclicModelId,
                                *this,
                                td
                            );
                            td.moveBoundaryWallTime +=
                                elapsedMoveDetailSeconds(tBoundary0);
                        }
                        else
                        {
                            controlCyclicBoundaryThreadSafe
                            (
                                cloud,
                                cyclicModelId,
                                *this,
                                td
                            );
                        }
                    }
                }
            }
        }
    }
    else
    {
        //- The stuck particle is considered for desorption
        const label patchIndex = stuck().wallTemperature()[1];

        if
        (
            patchIndex >= 0
         && patchIndex < patchToModelIds.size()
        )
        {
            const label patchModelId = patchToModelIds[patchIndex];

            if (patchModelId >= 0)
            {
                // then this patch is the "dsmc*Sticking*WallPatch" the particle is stuck on
                if (moveDetailProfile)
                {
                    ++td.moveStuckHits;
                    const auto tBoundary0 = MoveDetailClock::now();
                    controlPatchBoundaryThreadSafe
                    (
                        cloud,
                        patchModelId,
                        *this,
                        td
                    );
                    td.moveBoundaryWallTime +=
                        elapsedMoveDetailSeconds(tBoundary0);
                }
                else
                {
                    controlPatchBoundaryThreadSafe
                    (
                        cloud,
                        patchModelId,
                        *this,
                        td
                    );
                }
            }
        }
    }

    return td.keepParticle;
}


bool Foam::dsmcParcel::hitPatch
(
    const polyPatch&,
    trackingData& td,
    const label,
    const scalar,
    const tetIndices&
)
{
    return false;
}


void Foam::dsmcParcel::hitProcessorPatch
(
    const processorPolyPatch&,
    trackingData& td
)
{
    td.switchProcessor = true;
}


void Foam::dsmcParcel::hitWallPatch
(
    const wallPolyPatch& wpp,
    trackingData& td,
    const tetIndices& tetIs
)
{
    //- find which patch has been hit
    label patchIndex = wpp.index();

    const label& patchModelId = td.cloud().boundaries().patchToModelIds()[patchIndex];

    //- apply a boundary model when a molecule collides with this poly patch
    td.offloadBoundaryEvent();
    if (td.moveDetailProfile)
    {
        ++td.movePatchHits;
        const auto tBoundary0 = MoveDetailClock::now();
        controlPatchBoundaryThreadSafe(td.cloud(), patchModelId, *this, td);
        td.moveBoundaryWallTime += elapsedMoveDetailSeconds(tBoundary0);
    }
    else
    {
        controlPatchBoundaryThreadSafe(td.cloud(), patchModelId, *this, td);
    }
}


void Foam::dsmcParcel::hitPatch
(
    const polyPatch& pp,
    trackingData& td
)
{
    //- find which patch has been hit
    label patchIndex = pp.index();

    const label& patchModelId = td.cloud().boundaries().patchToModelIds()[patchIndex];

    //- apply a boundary model when a molecule collides with this poly patch
    td.offloadBoundaryEvent();
    if (td.moveDetailProfile)
    {
        ++td.movePatchHits;
        const auto tBoundary0 = MoveDetailClock::now();
        controlPatchBoundaryThreadSafe(td.cloud(), patchModelId, *this, td);
        td.moveBoundaryWallTime += elapsedMoveDetailSeconds(tBoundary0);
    }
    else
    {
        controlPatchBoundaryThreadSafe(td.cloud(), patchModelId, *this, td);
    }
}


void Foam::dsmcParcel::transformProperties
(
    const tensor& T
)
{
   particle::transformProperties(T);
   U_ = transform(T, U_);
}


void Foam::dsmcParcel::transformProperties
(
    const vector& separation
)
{
    particle::transformProperties(separation);
}


// * * * * * * * * * * * non-flat transfer record  * * * * * * * * * * * * //

namespace
{

//- Version of the explicit non-flat migration record.  A reader rejects
//  any other version: records from a different layout must not be mixed.
const Foam::label dsmcTransferRecordVersion = 2;

//- Trailing marker of a complete record (truncation/misalignment check).
const Foam::label dsmcTransferRecordEnd = 0x5A17C0DE;

template<class T>
inline void dsmcWriteRaw(Foam::Ostream& os, const T& v)
{
    os.write
    (
        reinterpret_cast<const char*>(&v),
        std::streamsize(sizeof(T))
    );
}

template<class T>
inline void dsmcReadRaw(Foam::Istream& is, T& v)
{
    is.read(reinterpret_cast<char*>(&v), std::streamsize(sizeof(T)));
}

//- Fixed part of the record.  The variable-length data (stuck wall
//  points, vibrational levels) follows it, then the end marker.
struct DsmcTransferRecordFixed
{
    Foam::label version;

    Foam::scalar position[3];
    Foam::scalar stepFraction;
    Foam::label celli;
    Foam::label facei;
    Foam::label tetFacei;
    Foam::label tetPti;
    Foam::label origProc;
    Foam::label origId;

    Foam::scalar U[3];
    Foam::scalar RWF;
    Foam::scalar ERot;
    Foam::label ELevel;
    Foam::label typeId;
    Foam::label newParcel;
    Foam::label classification;

    Foam::label tracked;
    Foam::label inPatchId;
    Foam::label storePositions;
    Foam::scalar t0;
    Foam::scalar initialPosition[3];
    Foam::scalar currentPosition[3];
    Foam::scalar distanceTravelled[3];
    Foam::scalar msd[3];

    Foam::label hasTracker, hasWall, nWallVectors;
    Foam::label nWallPoints;
    Foam::label nVibModes;
};

} // End anonymous namespace


void Foam::dsmcParcel::writeBinaryFast(Ostream& os) const
{
    // clean N1: explicit, versioned record.  The previous implementation
    // streamed the parcel through operator<< (ASCII tokens plus framed raw
    // blocks, including the base-particle serializer).  That made the
    // record layout implicit and length-dependent on the token reader, and
    // a mismatch only surfaced later as a stream error during migration.
    // Here every field has an explicit layout and the record ends with a
    // marker; see readTransferRecord().
    DsmcTransferRecordFixed r;
    std::memset(&r, 0, sizeof(r));

    r.version = dsmcTransferRecordVersion;

    r.position[0] = position_.x();
    r.position[1] = position_.y();
    r.position[2] = position_.z();
    r.stepFraction = stepFraction_;
    r.celli = cellI_;
    r.facei = faceI_;
    r.tetFacei = tetFaceI_;
    r.tetPti = tetPtI_;
    r.origProc = origProc_;
    r.origId = origId_;

    r.U[0] = U_.x();
    r.U[1] = U_.y();
    r.U[2] = U_.z();
    r.RWF = RWF();
    r.ERot = ERot_;
    r.ELevel = ELevel();
    r.typeId = typeId();
    r.newParcel = newParcel();
    r.classification = classification();

    // A1: a parcel without a TrackedParcel writes the state of a
    // default-constructed one (const tracked() returns it), i.e. exactly the
    // bytes the embedded default object produced before
    const TrackedParcel& trk = tracked();
    r.tracked = trk.tracked() ? 1 : 0;
    r.inPatchId = trk.inPatchId();
    r.storePositions = trk.storePositions() ? 1 : 0;
    r.t0 = trk.initialTime();
    const vector& tIP = trk.initialPosition();
    const vector& tCP = trk.currentPosition();
    const vector& tDT = trk.distanceTravelledVector();
    const vector& tMSD = trk.meanSquaredDisplacementVector();
    r.initialPosition[0] = tIP.x();
    r.initialPosition[1] = tIP.y();
    r.initialPosition[2] = tIP.z();
    r.currentPosition[0] = tCP.x();
    r.currentPosition[1] = tCP.y();
    r.currentPosition[2] = tCP.z();
    r.distanceTravelled[0] = tDT.x();
    r.distanceTravelled[1] = tDT.y();
    r.distanceTravelled[2] = tDT.z();
    r.msd[0] = tMSD.x();
    r.msd[1] = tMSD.y();
    r.msd[2] = tMSD.z();

    r.nWallPoints = isStuck() ? stuck().wallTemperature().size() : 0;
    r.nVibModes = nVibLevels();
    r.hasTracker = hasTracked();
    r.hasWall = isStuck();
    r.nWallVectors = isStuck() ? stuck().wallVectors().size() : 0;

    dsmcWriteRaw(os, r);

    if (r.hasWall)
    {
        const scalarField& wT = stuck().wallTemperature();
        const vectorField& wV = stuck().wallVectors();
        os.write
        (
            reinterpret_cast<const char*>(wT.cdata()),
            std::streamsize(wT.size()*sizeof(scalar))
        );
        os.write
        (
            reinterpret_cast<const char*>(wV.cdata()),
            std::streamsize(wV.size()*sizeof(vector))
        );
    }

    if (r.nVibModes > 0)
    {
        os.write
        (
            reinterpret_cast<const char*>(decodedVibLevels().cdata()),
            std::streamsize(r.nVibModes*sizeof(label))
        );
    }

    const label endMarker = dsmcTransferRecordEnd;
    dsmcWriteRaw(os, endMarker);

    os.check("dsmcParcel::writeBinaryFast");
}


Foam::dsmcParcel* Foam::dsmcParcel::readTransferRecord
(
    const polyMesh& mesh,
    Istream& is
)
{
    auto& buffer = *dynamic_cast<ISstream&>(is).stdStream().rdbuf();
    if (buffer.in_avail() < std::streamsize(sizeof(DsmcTransferRecordFixed)+2))
        FatalErrorInFunction << "Truncated extended parcel header" << abort(FatalError);
    DsmcTransferRecordFixed r{};
    dsmcReadRaw(is, r);

    if (r.version != dsmcTransferRecordVersion)
    {
        FatalErrorInFunction
            << "Unsupported non-flat parcel record version " << r.version
            << " (this build writes/reads version "
            << dsmcTransferRecordVersion << ")"
            << abort(FatalError);
    }
    if
    (
        r.nWallPoints < 0
     || r.tracked < 0 || r.tracked > 1 || r.storePositions < 0 || r.storePositions > 1
     || r.nVibModes < 0
     || r.nWallVectors < 0 || (r.hasWall & ~1) || (r.hasTracker & ~1)
    )
    {
        FatalErrorInFunction
            << "Invalid non-flat parcel record: nWallPoints "
            << r.nWallPoints << " nVibModes " << r.nVibModes
            << abort(FatalError);
    }

    const uint64_t variableBytes = uint64_t(r.nWallPoints)*sizeof(scalar)
        + uint64_t(r.nWallVectors)*sizeof(vector) + uint64_t(r.nVibModes)*sizeof(label);
    if ((!r.hasWall && (r.nWallPoints || r.nWallVectors))
        || variableBytes + sizeof(label) + 2 + (r.hasWall ? 4 : 0) + (r.nVibModes ? 2 : 0)
            != uint64_t(buffer.in_avail()))
        FatalErrorInFunction << "Truncated extended parcel payload" << abort(FatalError);

    scalarField wallT;
    vectorField wallV;
    if (r.hasWall)
    {
        wallT.setSize(r.nWallPoints);
        wallV.setSize(r.nWallVectors);
        is.read
        (
            reinterpret_cast<char*>(wallT.data()),
            std::streamsize(r.nWallPoints*sizeof(scalar))
        );
        is.read
        (
            reinterpret_cast<char*>(wallV.data()),
            std::streamsize(r.nWallVectors*sizeof(vector))
        );
    }

    labelList vib(r.nVibModes);
    if (r.nVibModes > 0)
    {
        is.read
        (
            reinterpret_cast<char*>(vib.data()),
            std::streamsize(r.nVibModes*sizeof(label))
        );
    }

    label endMarker = 0;
    dsmcReadRaw(is, endMarker);
    if (endMarker != dsmcTransferRecordEnd || !is.good() || buffer.in_avail())
    {
        FatalErrorInFunction
            << "Truncated or misaligned non-flat parcel record: end marker "
            << endMarker << " (expected " << dsmcTransferRecordEnd << ")"
            << abort(FatalError);
    }

    auto* p = new dsmcParcel
    (
        mesh,
        vector(r.position[0], r.position[1], r.position[2]),
        vector(r.U[0], r.U[1], r.U[2]),
        r.RWF,
        r.ERot,
        r.ELevel,
        r.celli,
        r.tetFacei,
        r.tetPti,
        r.typeId,
        r.newParcel,
        r.classification,
        vib
    );

    p->face() = r.facei;
    p->stepFraction() = r.stepFraction;
    p->origProc() = r.origProc;
    p->origId() = r.origId;

    // A1: the tracer state is restored into a temporary; a TrackedParcel
    // object is allocated only if the record carries something other than
    // the default state (every untracked parcel does not)
    TrackedParcel trk;
    trk.setMigrationState
    (
        r.tracked != 0,
        r.inPatchId,
        r.storePositions != 0,
        r.t0,
        vector
        (
            r.initialPosition[0], r.initialPosition[1], r.initialPosition[2]
        ),
        vector
        (
            r.currentPosition[0], r.currentPosition[1], r.currentPosition[2]
        ),
        vector
        (
            r.distanceTravelled[0],
            r.distanceTravelled[1],
            r.distanceTravelled[2]
        ),
        vector(r.msd[0], r.msd[1], r.msd[2])
    );
    if (r.hasTracker)
    {
        p->ensureCold().tracked.reset(new TrackedParcel(trk));
        p->cold_->updateExtended();
    }

    if (r.hasWall)
    {
        p->setStuck(wallT, wallV);
    }

    return p;
}


void Foam::dsmcParcel::packTransfer(TransferData& td) const
{
    // State contract: TransferData only carries the move input below.
    // Stuck (wall temperature/momentum) and tracked (tracer) states are not
    // representable, and the vibrational capacity is fixed — refuse instead
    // of silently resetting or truncating them.
    if (isStuck())
    {
        FatalErrorInFunction
            << "Cannot transfer a stuck parcel: the StuckParcel wall "
            << "temperature/momentum state is not part of TransferData. "
            << "Keep sticking-wall states out of replicated/DLB migration "
            << "or extend the transfer schema."
            << abort(FatalError);
    }
    if (hasTracked())
    {
        FatalErrorInFunction
            << "Cannot transfer a tracked parcel: the TrackedParcel tracer "
            << "state is not part of TransferData."
            << abort(FatalError);
    }
    if (nVibLevels() > label(maxVibModes))
    {
        FatalErrorInFunction
            << "Cannot transfer a parcel with " << nVibLevels()
            << " vibrational modes (TransferData capacity "
            << int(maxVibModes) << "): silent truncation is not allowed."
            << abort(FatalError);
    }

    td.position[0] = position().x();
    td.position[1] = position().y();
    td.position[2] = position().z();
    td.celli = cell();
    td.tetFacei = tetFace();
    td.tetPti = tetPt();

    td.U[0] = U_.x();
    td.U[1] = U_.y();
    td.U[2] = U_.z();
    td.RWF = RWF();
    td.ERot = ERot_;
    td.ELevel = ELevel();
    td.typeId = typeId();
    td.newParcel = newParcel();
    td.classification = classification();

    td.nVibModes = nVibLevels();
    for (label i = 0; i < td.nVibModes; ++i)
    {
        td.vibLevel[i] = vibLevel()[i];
    }
    for (label i = td.nVibModes; i < maxVibModes; ++i)
    {
        td.vibLevel[i] = 0;
    }

    // H6: compare the record with a real unpack, field by field.  The
    // values are copied bit-for-bit through the POD, so any difference is
    // a schema/offset defect, not rounding.  Identity fields carried by
    // the base particle (origProc_/origId_) are not part of TransferData
    // and are re-assigned on insertion; that limitation is explicitly
    // recorded in the state contract.
    label ticket = dsmcVerifyTransferCount_.load();
    while (dsmcVerifyTransferOn_ && ticket < dsmcVerifyTransferLimit_
        && !dsmcVerifyTransferCount_.compare_exchange_weak(ticket, ticket + 1)) {}
    if (dsmcVerifyTransferOn_ && ticket < dsmcVerifyTransferLimit_)
    {


        dsmcParcel* back = dsmcParcel::unpackTransfer(mesh(), td);

        const char* firstName = nullptr;
        scalar firstA = 0;
        scalar firstB = 0;
        const label nDiff =
            compareTransferFields(*this, *back, firstName, firstA, firstB);
        delete back;

        if (nDiff != 0)
        {
            ++dsmcVerifyTransferMismatch_;
            FatalErrorInFunction
                << "H6 flat transfer round-trip mismatch: " << nDiff
                << " field(s) differ, first " << (firstName ? firstName : "?")
                << " unpacked " << firstA << " != packed " << firstB
                << " (cell " << cell() << " type " << typeId() << ")"
                << abort(FatalError);
        }
    }
}


void Foam::dsmcParcel::verifyTransferRoundTrip
(
    const bool enabled,
    const label limit
)
{
    dsmcVerifyTransferOn_ = enabled;
    dsmcVerifyTransferLimit_ = max(label(0), limit);
    dsmcVerifyTransferCount_ = 0;
    dsmcVerifyTransferMismatch_ = 0;
}


void Foam::dsmcParcel::transferRoundTripStats
(
    label& nVerified,
    label& nMismatch
)
{
    nVerified = dsmcVerifyTransferCount_;
    nMismatch = dsmcVerifyTransferMismatch_;
}


Foam::label Foam::dsmcParcel::compareTransferFields
(
    const dsmcParcel& a,
    const dsmcParcel& b,
    const char*& firstName,
    scalar& firstA,
    scalar& firstB
)
{
    label nDiff = 0;
    firstName = nullptr;
    firstA = 0;
    firstB = 0;

    auto cmp = [&](const char* name, const scalar va, const scalar vb)
    {
        if (va != vb)
        {
            ++nDiff;
            if (!firstName)
            {
                firstName = name;
                firstA = va;
                firstB = vb;
            }
        }
    };

    cmp("position.x", a.position().x(), b.position().x());
    cmp("position.y", a.position().y(), b.position().y());
    cmp("position.z", a.position().z(), b.position().z());
    cmp("cell", scalar(a.cell()), scalar(b.cell()));
    cmp("tetFace", scalar(a.tetFace()), scalar(b.tetFace()));
    cmp("tetPt", scalar(a.tetPt()), scalar(b.tetPt()));
    cmp("U.x", a.U_.x(), b.U_.x());
    cmp("U.y", a.U_.y(), b.U_.y());
    cmp("U.z", a.U_.z(), b.U_.z());
    cmp("RWF", a.RWF(), b.RWF());
    cmp("ERot", a.ERot_, b.ERot_);
    cmp("ELevel", scalar(a.ELevel()), scalar(b.ELevel()));
    cmp("typeId", scalar(a.typeId()), scalar(b.typeId()));
    cmp("newParcel", scalar(a.newParcel()), scalar(b.newParcel()));
    cmp("classification", scalar(a.classification()), scalar(b.classification()));
    cmp("nVibModes", scalar(a.nVibLevels()), scalar(b.nVibLevels()));
    if (a.nVibLevels() == b.nVibLevels())
    {
        for (label i = 0; i < a.nVibLevels(); ++i)
        {
            cmp("vibLevel", scalar(a.vibLevel()[i]), scalar(b.vibLevel()[i]));
        }
    }

    // Stuck / tracked state (the non-flat serializer carries it; the flat
    // record refuses it, so both sides are absent there and compare equal).
    cmp("isStuck", a.isStuck() ? 1 : 0, b.isStuck() ? 1 : 0);
    if (a.isStuck() && b.isStuck())
    {
        const scalarField& ta = a.stuck().wallTemperature();
        const scalarField& tb = b.stuck().wallTemperature();
        cmp("stuckWT.size", scalar(ta.size()), scalar(tb.size()));
        if (ta.size() == tb.size())
        {
            forAll(ta, i)
            {
                cmp("stuckWT", ta[i], tb[i]);
            }
        }
        const vectorField& va = a.stuck().wallVectors();
        const vectorField& vb = b.stuck().wallVectors();
        cmp("stuckWV.size", scalar(va.size()), scalar(vb.size()));
        if (va.size() == vb.size())
        {
            forAll(va, i)
            {
                cmp("stuckWV.x", va[i].x(), vb[i].x());
                cmp("stuckWV.y", va[i].y(), vb[i].y());
                cmp("stuckWV.z", va[i].z(), vb[i].z());
            }
        }
    }

    cmp("hasTracked", a.hasTracked(), b.hasTracked());
    cmp("tracked", a.tracked().tracked() ? 1 : 0, b.tracked().tracked() ? 1 : 0);
    cmp
    (
        "inPatchId",
        scalar(a.tracked().inPatchId()),
        scalar(b.tracked().inPatchId())
    );
    cmp
    (
        "storePositions",
        a.tracked().storePositions() ? 1 : 0,
        b.tracked().storePositions() ? 1 : 0
    );
    cmp("tracked.t0", a.tracked().initialTime(), b.tracked().initialTime());
    cmp
    (
        "tracked.initialPosition.x",
        a.tracked().initialPosition().x(),
        b.tracked().initialPosition().x()
    );
    cmp
    (
        "tracked.initialPosition.y",
        a.tracked().initialPosition().y(),
        b.tracked().initialPosition().y()
    );
    cmp
    (
        "tracked.initialPosition.z",
        a.tracked().initialPosition().z(),
        b.tracked().initialPosition().z()
    );
    cmp
    (
        "tracked.currentPosition.x",
        a.tracked().currentPosition().x(),
        b.tracked().currentPosition().x()
    );
    cmp
    (
        "tracked.currentPosition.y",
        a.tracked().currentPosition().y(),
        b.tracked().currentPosition().y()
    );
    cmp
    (
        "tracked.currentPosition.z",
        a.tracked().currentPosition().z(),
        b.tracked().currentPosition().z()
    );
    cmp
    (
        "tracked.distance.x",
        a.tracked().distanceTravelledVector().x(),
        b.tracked().distanceTravelledVector().x()
    );
    cmp
    (
        "tracked.distance.y",
        a.tracked().distanceTravelledVector().y(),
        b.tracked().distanceTravelledVector().y()
    );
    cmp
    (
        "tracked.distance.z",
        a.tracked().distanceTravelledVector().z(),
        b.tracked().distanceTravelledVector().z()
    );
    cmp("tracked.msd", a.tracked().meanSquaredDisplacementVector().x(),
        b.tracked().meanSquaredDisplacementVector().x());
    cmp("tracked.msd.y", a.tracked().meanSquaredDisplacementVector().y(),
        b.tracked().meanSquaredDisplacementVector().y());
    cmp("tracked.msd.z", a.tracked().meanSquaredDisplacementVector().z(),
        b.tracked().meanSquaredDisplacementVector().z());

    return nDiff;
}


Foam::dsmcParcel* Foam::dsmcParcel::unpackTransfer
(
    const polyMesh& mesh,
    const TransferData& td
){
    // A2: the vibrational levels live inside the parcel, so the record's
    // levels are handed to the constructor as a view of the POD (no scratch
    // list, no allocation; §34.3/§36.3 history: the former thread-local
    // DynamicList vibScratch existed only to avoid one allocation per
    // parcel).  td.nVibModes above maxVibModes is a FatalError (the
    // constructor's setVibLevel; the record cannot hold more anyway).
    if (td.nVibModes < 0 || td.nVibModes > label(maxVibModes))
    {
        FatalErrorInFunction
            << "Invalid vibrational mode count " << td.nVibModes
            << " in a transfer record (capacity " << int(maxVibModes) << ")"
            << abort(FatalError);
    }
    label seen = dsmcVibMaxModes_.load();
    while (seen < td.nVibModes && !dsmcVibMaxModes_.compare_exchange_weak(seen, td.nVibModes)) {}

    return new dsmcParcel
    (
        mesh,
        vector(td.position[0], td.position[1], td.position[2]),
        vector(td.U[0], td.U[1], td.U[2]),
        td.RWF,
        td.ERot,
        td.ELevel,
        td.celli,
        td.tetFacei,
        td.tetPti,
        td.typeId,
        td.newParcel,
        td.classification,
        UList<label>(const_cast<label*>(td.vibLevel), td.nVibModes)
    );
}

bool Foam::dsmcParcel::relocateStuckParcel
(
    const polyMesh& mesh
)
{
    const polyBoundaryMesh& bMesh = mesh.boundaryMesh();

    // find the closest patch and patch face indices, as this is the patch/face
    // on which this parcel is stuck.
    scalar closestFaceDistance = GREAT;
    label closestPatchi = -1;
    label closestPatchFacei = -1;

    const auto row = cloudCellFaces::faces(mesh,cell());
    forAll(row, i)
    {
        const label facei = row[i];

        // find corresponding boundary patch
        const label patchi = bMesh.whichPatch(facei);

        if (patchi != -1)
        {
            // this is a boundary patch, i.e. a potential candidate for the
            // patch to which parcel is stuck.
            const polyPatch& wpp = bMesh[patchi];

            // patch face index:
            const label patchFacei = wpp.whichFace(facei);

            // calculate distance between parcel position and this patch face:
            pointHit pHit
            (
                wpp[patchFacei].nearestPoint(position(), wpp.points())
            );

            if (pHit.hit())
            {
                const scalar distance = pHit.distance();
                if (distance < closestFaceDistance)
                {
                    // found new closest patch face
                    closestFaceDistance = distance;
                    closestPatchi = patchi;
                    closestPatchFacei = patchFacei;
                }
            }
        }
    }

    // did we find a closest patch face?
    if (closestPatchi != -1)
    {
        // yes, reset stuck parcel information to this patch face
        stuck().wallTemperature()[1] = closestPatchi;
        stuck().wallTemperature()[2] = closestPatchFacei;
        return true;
    }
    // no, indicates fatal error
    return false;
}


// * * * * * * * * * * * * * * * *  IOStream operators * * * * * * * * * * * //


// * * * * * * * * * * * * * * * Operators  * * * * * * * * * * * * * * * * //

std::atomic_flag Foam::dsmcParcelArena::lock_ = ATOMIC_FLAG_INIT;
bool Foam::dsmcParcelArena::mmapBlocks_ = false;

void Foam::dsmcParcel::arenaMeasure(dsmcArenaStats& st)
{
    dsmcParcelArena::globalArena().measure(st);
}

void Foam::dsmcParcel::arenaTrim
(
    const double retainFraction,
    dsmcArenaStats& st
)
{
    dsmcParcelArena::globalArena().trim(retainFraction, st);
}

void Foam::dsmcParcel::setArenaMmapBlocks(const bool on)
{
    dsmcParcelArena::mmapBlocks_ = on;
}

// memory_opt.md 22.3 F -------------------------------------------------
namespace
{
// Return the calling thread's two magazines to the global arena
void dsmcFlushMyMagazines()
{
    Foam::dsmcParcelArena& arena = Foam::dsmcParcelArena::globalArena();
    Foam::dsmcParcelArena::lockArena();
    dsmcParcelMagazine* mags[2] = {&dsmcMagazineNew_, &dsmcMagazineDel_};
    for (int m = 0; m < 2; ++m)
    {
        for (int i = 0; i < mags[m]->n; ++i)
        {
            arena.deallocate(mags[m]->slots[i]);
        }
        mags[m]->n = 0;
    }
    Foam::dsmcParcelArena::unlockArena();
}
}

void Foam::dsmcParcel::arenaCompactPlan
(
    const double retainFraction,
    dsmcArenaCompactPlan& plan
)
{
    // Every thread of the pool returns its own magazines; the barrier at
    // the end of the region makes the arena state consistent for the scan.
    #ifdef _OPENMP
    if (!omp_in_parallel())
    {
        #pragma omp parallel
        {
            dsmcFlushMyMagazines();
        }
    }
    else
    #endif
    {
        dsmcFlushMyMagazines();
    }

    dsmcParcelArena::globalArena().compactPlan(retainFraction, plan);
}

bool Foam::dsmcParcel::arenaCompactCommit
(
    const dsmcArenaCompactPlan& plan,
    const long long nTargets,
    void** targets
)
{
    return
        dsmcParcelArena::globalArena().compactCommit(plan, nTargets, targets);
}

void Foam::dsmcParcel::arenaCompactRelease
(
    void* const* oldSlots,
    const long long n
)
{
    dsmcParcelArena::globalArena().compactRelease(oldSlots, n);
}

bool Foam::dsmcParcel::arenaCompactPlanFast
(
    const double retainFraction,
    dsmcArenaCompactPlan& plan,
    const void* const* parcelPtrs,
    const long long nParcels,
    const long long vmaNow,
    const long long vmaLimit,
    const bool verifyFreeList,
    const char*& why
)
{
    #ifdef _OPENMP
    if (!omp_in_parallel())
    {
        #pragma omp parallel
        {
            dsmcFlushMyMagazines();
        }
    }
    else
    #endif
    {
        dsmcFlushMyMagazines();
    }

    return
        dsmcParcelArena::globalArena().compactPlanFast
        (
            retainFraction, plan, parcelPtrs, nParcels, vmaNow, vmaLimit,
            verifyFreeList, why
        );
}

bool Foam::dsmcParcel::arenaCompactPlanFastSpans
(
    const double retainFraction,
    const long long retainExtraSlots,
    const long long maxEvacParcels,
    dsmcArenaCompactPlan& plan,
    const dsmcParcelSpan* spans,
    const int nSpans,
    const long long vmaNow,
    const long long vmaLimit,
    const bool verifyFreeList,
    const char*& why
)
{
    #ifdef _OPENMP
    if (!omp_in_parallel())
    {
        #pragma omp parallel
        {
            dsmcFlushMyMagazines();
        }
    }
    else
    #endif
    {
        dsmcFlushMyMagazines();
    }

    return
        dsmcParcelArena::globalArena().compactPlanFastSpans
        (
            retainFraction, retainExtraSlots, maxEvacParcels, plan, spans,
            nSpans, vmaNow, vmaLimit, verifyFreeList, why
        );
}

long long Foam::dsmcParcel::arenaFreeSlotsApprox()
{
    return dsmcParcelArena::globalArena().freeSlotsApprox();
}

long long Foam::dsmcParcel::arenaSlotCapacity()
{
    return dsmcParcelArena::globalArena().slotCapacity();
}

bool Foam::dsmcParcel::arenaCompactAssign
(
    const dsmcArenaCompactPlan& plan,
    const long long nTargets,
    void** targets
)
{
    return
        dsmcParcelArena::globalArena().compactAssign(plan, nTargets, targets);
}

bool Foam::dsmcParcel::arenaCompactFinish
(
    const dsmcArenaCompactPlan& plan,
    const long long nMoved,
    dsmcArenaStats& st,
    const bool verify
)
{
    return
        dsmcParcelArena::globalArena().compactFinish(plan, nMoved, st, verify);
}

// §36.4: unpack-path allocation counters, read by the replicated-mesh P0
// report.  No arena lock is needed: the per-slot counters above are
// per-thread and only written while the owning thread is inside a parcel
// allocation; the report runs after every parallel region has been left,
// so the values are stable.  blockAllocs_/inUse_ are serialized by the
// arena lock anyway.
Foam::label Foam::dsmcParcel::unpackAllocCount()
{
    long long total = 0;
    for (int i = 0; i < dsmcMaxAllocThreads; ++i)
    {
        total += dsmcAllocSlots_[i].v;
    }
    return label(total);
}

Foam::label Foam::dsmcParcel::unpackMagazineRefillCount()
{
    long long total = 0;
    for (int i = 0; i < dsmcMaxAllocThreads; ++i)
    {
        total += dsmcAllocRefills_[i].v;
    }
    return label(total);
}

Foam::label Foam::dsmcParcel::unpackArenaBlockCount()
{
    return dsmcParcelArena::globalArena().blockAllocs();
}

Foam::label Foam::dsmcParcel::unpackArenaInUse()
{
    return dsmcParcelArena::globalArena().inUse();
}

Foam::label Foam::dsmcParcel::unpackVibReallocCount()
{
    return label(dsmcVibReallocCount_);
}

Foam::label Foam::dsmcParcel::unpackVibMaxModes()
{
    return dsmcVibMaxModes_;
}

// M7 phase 1: dedicated arena for StuckParcel cold data.  Stuck parcels are
// a small fraction of the cloud, so a single shared arena (no per-thread
// split) is sufficient; a mutex guards the rare concurrent wall-stick.
namespace
{

Foam::dsmcParcelArena& stuckParcelArena()
{
    static Foam::dsmcParcelArena arena;
    return arena;
}

// A1 (separate fix, memory_opt.md 22.17): operator new and operator delete
// used to hold a function-local static mutex each, i.e. two different locks,
// so an allocation and a release of StuckParcel could run concurrently on
// the same arena.  Both now take this one lock.
std::mutex& stuckParcelMutex()
{
    static std::mutex m;
    return m;
}

} // anonymous namespace


void* Foam::dsmcParcel::StuckParcel::operator new(size_t sz)
{
    // StuckParcel is small and allocation is rare: the general arena slot
    // size is larger than needed, so use a simple mutex-protected pool of
    // exact-size slots via the shared parcel arena of the master thread.
    if (sz != sizeof(Foam::dsmcParcel::StuckParcel))
    {
        return std::malloc(sz);
    }
    std::lock_guard<std::mutex> lock(stuckParcelMutex());
    return stuckParcelArena().allocate();
}


void Foam::dsmcParcel::StuckParcel::operator delete(void* ptr) noexcept
{
    if (!ptr)
    {
        return;
    }
    std::lock_guard<std::mutex> lock(stuckParcelMutex());
    stuckParcelArena().deallocate(ptr);
}


Foam::label Foam::dsmcParcel::stuckArenaInUse()
{
    return stuckParcelArena().inUse();
}


void Foam::dsmcParcel::arenaBlockSpans
(
    std::vector<std::pair<std::uintptr_t, std::uintptr_t>>& spans
)
{
    spans.clear();
    dsmcParcelArena::globalArena().appendBlockSpans(spans);
    stuckParcelArena().appendBlockSpans(spans);
    std::sort(spans.begin(), spans.end());
    std::size_t count = 0;
    for (const auto& span : spans)
    {
        if (count && spans[count - 1].second >= span.first)
        {
            spans[count - 1].second = std::max(spans[count - 1].second, span.second);
        }
        else
        {
            spans[count++] = span;
        }
    }
    spans.resize(count);
}


long long Foam::dsmcParcel::arenaBlockBytes()
{
    return static_cast<long long>(dsmcParcelArena::blockBytes());
}


void* Foam::dsmcParcel::operator new(size_t sz)
{
    if (sz != dsmcParcelArena::slotSize_)
    {
        // Derived-class or padded request: fall back to the heap.
        static bool warnedOnce = false;
        if (!warnedOnce)
        {
            warnedOnce = true;
            Info<< "dsmcParcel arena FALLBACK: sz=" << label(sz)
                << " slotSize_=" << label(dsmcParcelArena::slotSize_)
                << " (this message prints once)" << endl;
        }
        return std::malloc(sz);
    }

    // §25: per-thread magazine.  The global arena spinlock costs ~100ns
    // per op at the design's spread churn, but a migration is a 48-thread
    // allocation BURST: the deser probe (job 4844354) measured 2.36us per
    // allocation in the parallel unpack loop while the serial append
    // (no allocation) ran at 83ns.  Each thread now takes a fixed-size
    // batch under one lock and pops locally, so the shared cache line is
    // touched once per 64 allocations.  The magazine is a bounded cache
    // over the SINGLE global arena — the M6 ratchet fix (no per-thread
    // pools that grow without bound) is preserved.
    dsmcParcelMagazine& magazine = dsmcMagazineNew_;
    if (magazine.n == 0)
    {
        #ifdef _OPENMP
        const int ompTid = omp_in_parallel() ? omp_get_thread_num() : 0;
        #else
        const int ompTid = 0;
        #endif
        magazine.tid =
        (
            ompTid >= 0 && ompTid < dsmcMaxAllocThreads ? ompTid : 0
        );

        dsmcParcelArena& arena = dsmcParcelArena::globalArena();
        dsmcParcelArena::lockArena();
        for (label i = 0; i < magazine.capacity; ++i)
        {
            magazine.slots[i] = arena.allocate();
        }
        dsmcParcelArena::unlockArena();
        magazine.n = magazine.capacity;

        // §36.4: count the batch here — per-thread, outside the lock.
        dsmcAllocSlots_[magazine.tid].v += magazine.capacity;
        ++dsmcAllocRefills_[magazine.tid].v;
    }
    return magazine.slots[--magazine.n];
}


void* Foam::dsmcParcel::operator new(size_t, void* ptr) noexcept
{
    return ptr;
}


void Foam::dsmcParcel::operator delete(void* ptr) noexcept
{
    if (!ptr)
    {
        return;
    }
    // §25: return to the thread's magazine; flush the whole batch to the
    // global arena only when the magazine is full (one lock per 64 frees).
    // Slots from the fallback heap path cannot be distinguished from
    // arena slots by value; the arena only ever receives sizeof(dsmcParcel)
    // requests, so any delete of a base-size parcel is an arena slot.
    dsmcParcelMagazine& magazine = dsmcMagazineDel_;
    if (magazine.n < magazine.capacity)
    {
        magazine.slots[magazine.n++] = ptr;
        return;
    }

    dsmcParcelArena& arena = dsmcParcelArena::globalArena();
    dsmcParcelArena::lockArena();
    for (label i = 0; i < magazine.n; ++i)
    {
        arena.deallocate(magazine.slots[i]);
    }
    arena.deallocate(ptr);
    dsmcParcelArena::unlockArena();
    magazine.n = 0;
}


void Foam::dsmcParcel::operator delete(void* ptr, size_t sz) noexcept
{
    Foam::dsmcParcel::operator delete(ptr);
}


#include "dsmcParcelIO.C"


// ************************************************************************* //
