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

Class
    Foam::dsmcLazyZeroLabelArray

Description
    Fixed-length label array backed by an anonymous private mmap
    (MAP_PRIVATE | MAP_ANONYMOUS | MAP_NORESERVE).  The kernel supplies
    zero-filled pages on first touch, so

      - construction/resize never writes the array (untouched pages do not
        count towards RSS),
      - zeroAll() is madvise(MADV_DONTNEED): it drops the pages and the
        next access sees zeros again, i.e. it is semantically identical to
        writing zero to every element but costs O(touched pages) and frees
        the memory.

    Element access is the plain index operator (global cell index), so the
    hot paths are unchanged.  Not copyable.  resize() discards the contents
    (the new contents are all zero).

    memory_opt.md section 22.2: replaces the per-thread
    "labelList of length nCells" that dsmcCloud::buildCellOccupancy kept
    resident (and fully written) for every OpenMP thread.

\*---------------------------------------------------------------------------*/

#ifndef dsmcLazyZeroBuffer_H
#define dsmcLazyZeroBuffer_H

#include "label.H"
#include "error.H"

#include <sys/mman.h>
#include <unistd.h>
#include <cstddef>
#include <cstring>
#include <cstdio>
#include <cstdlib>
#include <vector>

namespace Foam
{

class dsmcLazyZeroLabelArray
{
    label* data_;
    label size_;
    std::size_t bytes_;     // mapped length (multiple of the page size)

    dsmcLazyZeroLabelArray(const dsmcLazyZeroLabelArray&) = delete;
    dsmcLazyZeroLabelArray& operator=(const dsmcLazyZeroLabelArray&) = delete;

    static std::size_t pageSize()
    {
        static const std::size_t ps =
            std::size_t(sysconf(_SC_PAGESIZE) > 0 ? sysconf(_SC_PAGESIZE) : 4096);
        return ps;
    }

    void release()
    {
        if (data_)
        {
            // + the trailing PROT_NONE guard page (cloudarrays 3b)
            munmap(static_cast<void*>(data_), bytes_ + pageSize());
        }
        data_ = nullptr;
        size_ = 0;
        bytes_ = 0;
    }

public:

    //- memory_opt.md 22b.D: occupancyThreadCountsNoHugePage — madvise
    //  (MADV_NOHUGEPAGE) every newly mapped array (default off)
    static bool& noHugePage()
    {
        static bool v = false;
        return v;
    }

    dsmcLazyZeroLabelArray()
    :
        data_(nullptr),
        size_(0),
        bytes_(0)
    {}

    explicit dsmcLazyZeroLabelArray(const label n)
    :
        data_(nullptr),
        size_(0),
        bytes_(0)
    {
        resize(n);
    }

    ~dsmcLazyZeroLabelArray()
    {
        release();
    }

    //- Unmap and map a fresh zero-filled array of n labels (no write)
    void resize(const label n)
    {
        release();

        if (n <= 0)
        {
            return;
        }

        const std::size_t ps = pageSize();
        const std::size_t want = std::size_t(n)*sizeof(label);
        const std::size_t len = ((want + ps - 1)/ps)*ps;

        void* p =
            mmap
            (
                nullptr,
                len + ps,       // + one trailing PROT_NONE guard page
                PROT_READ | PROT_WRITE,
                MAP_PRIVATE | MAP_ANONYMOUS | MAP_NORESERVE,
                -1,
                0
            );

        if (p == MAP_FAILED)
        {
            FatalErrorInFunction
                << "mmap of " << len << " bytes failed for a lazy-zero "
                << "occupancy count array of " << n << " labels"
                << exit(FatalError);
        }

        // cloudarrays 3b: the guard page keeps neighbouring arrays in
        // separate VMAs so that smapsRssBytes() reports exactly one array
        (void)mprotect(static_cast<char*>(p) + len, ps, PROT_NONE);

        if (noHugePage())
        {
            (void)madvise(p, len, MADV_NOHUGEPAGE);
        }

        data_ = static_cast<label*>(p);
        size_ = n;
        bytes_ = len;
    }

    inline label size() const
    {
        return size_;
    }

    inline label& operator[](const label i)
    {
        return data_[i];
    }

    inline const label& operator[](const label i) const
    {
        return data_[i];
    }

    //- Make every element zero and release the physical pages
    //  (madvise(MADV_DONTNEED) on an anonymous private mapping refills
    //  with zero pages on the next access).  Falls back to memset.
    void zeroAll()
    {
        if (!data_)
        {
            return;
        }

        if (madvise(static_cast<void*>(data_), bytes_, MADV_DONTNEED) != 0)
        {
            std::memset(static_cast<void*>(data_), 0, size_t(size_)*sizeof(label));
        }
    }

    inline std::size_t mappedBytes() const
    {
        return bytes_;
    }

    inline const label* dataPtr() const
    {
        return data_;
    }

    //- Rss of this array's VMA from /proc/self/smaps (exact: pages mapped
    //  to the shared zero page by a read do NOT count).  -1 if not found.
    //  Diagnostics only (cloudarrays 3b); needs the guard page above.
    long long smapsRssBytes() const
    {
        if (!data_)
        {
            return 0;
        }

        std::FILE* f = std::fopen("/proc/self/smaps", "r");
        if (!f)
        {
            return -1;
        }

        char line[512];
        bool inVma = false;
        bool merged = false;
        long long rssKb = -1;
        const unsigned long long me =
            reinterpret_cast<unsigned long long>(data_);

        while (std::fgets(line, sizeof(line), f))
        {
            unsigned long long lo = 0, hi = 0;
            if (std::sscanf(line, "%llx-%llx ", &lo, &hi) == 2)
            {
                if (inVma)
                {
                    break;
                }
                inVma = (lo <= me && me < hi);
                // a VMA larger than this array + guard page: merged with a
                // neighbour, the Rss is then not this array's alone
                merged = inVma && (hi - lo > bytes_ + pageSize());
            }
            else if (inVma && std::strncmp(line, "Rss:", 4) == 0)
            {
                rssKb = std::atoll(line + 4);
                break;
            }
        }

        std::fclose(f);

        return merged ? -2 : (rssKb < 0 ? -1 : rssKb*1024LL);
    }

    //- Bytes currently resident, from mincore(2) (diagnostics only).  NOTE:
    //  a page that was only READ is mapped to the shared zero page and is
    //  reported present although it does not count towards the RSS.
    std::size_t residentBytes() const
    {
        if (!data_)
        {
            return 0;
        }

        const std::size_t ps = pageSize();
        const std::size_t nPages = bytes_/ps;
        std::vector<unsigned char> vec(nPages, 0);

        if (mincore(static_cast<void*>(data_), bytes_, vec.data()) != 0)
        {
            return 0;
        }

        std::size_t n = 0;
        for (std::size_t i = 0; i < nPages; ++i)
        {
            n += (vec[i] & 1u);
        }

        return n*ps;
    }
};


//- memory_opt.md 22.12: the same anonymous-mmap zero-page buffer for an
//  arbitrary trivially copyable element type whose all-zero bit pattern is
//  the value zero: scalar (IEEE-754 +0.0 is 0x0000000000000000) and vector
//  (three such scalars, 24 bytes, no padding; vector::zero == (0 0 0)).
//- memory_opt.md 22.12: madvise(MADV_NOHUGEPAGE) for the lazy sample-cache
//  arrays (default on: with THP=always one scattered write would otherwise
//  fault a whole 2 MiB page).  controlDict dsmcVolFieldsLazySampleCacheNoHugePage.
struct dsmcLazyZeroArrayConfig
{
    static bool& noHuge()
    {
        static bool v = true;
        return v;
    }
};

template<class Type>
class dsmcLazyZeroArray
{
    Type* data_;
    label size_;
    std::size_t bytes_;

    dsmcLazyZeroArray(const dsmcLazyZeroArray&) = delete;
    dsmcLazyZeroArray& operator=(const dsmcLazyZeroArray&) = delete;

    static std::size_t pageSize()
    {
        static const std::size_t ps =
            std::size_t(sysconf(_SC_PAGESIZE) > 0 ? sysconf(_SC_PAGESIZE) : 4096);
        return ps;
    }

    void release()
    {
        if (data_)
        {
            munmap(static_cast<void*>(data_), bytes_ + pageSize());
        }
        data_ = nullptr;
        size_ = 0;
        bytes_ = 0;
    }

public:

    dsmcLazyZeroArray()
    :
        data_(nullptr),
        size_(0),
        bytes_(0)
    {}

    ~dsmcLazyZeroArray()
    {
        release();
    }

    //- Unmap and map a fresh zero-filled array of n elements (no write)
    void resize(const label n)
    {
        release();

        if (n <= 0)
        {
            return;
        }

        const std::size_t ps = pageSize();
        const std::size_t want = std::size_t(n)*sizeof(Type);
        const std::size_t len = ((want + ps - 1)/ps)*ps;

        void* p =
            mmap
            (
                nullptr,
                len + ps,       // + one trailing PROT_NONE guard page
                PROT_READ | PROT_WRITE,
                MAP_PRIVATE | MAP_ANONYMOUS | MAP_NORESERVE,
                -1,
                0
            );

        if (p == MAP_FAILED)
        {
            FatalErrorInFunction
                << "mmap of " << len << " bytes failed for a lazy-zero "
                << "array of " << n << " elements"
                << exit(FatalError);
        }

        // The guard page keeps neighbouring arrays in separate VMAs so that
        // /proc/self/smaps reports the Rss of exactly one array
        (void)mprotect
        (
            static_cast<char*>(p) + len, ps, PROT_NONE
        );

        if (dsmcLazyZeroArrayConfig::noHuge() || dsmcLazyZeroLabelArray::noHugePage())
        {
            (void)madvise(p, len, MADV_NOHUGEPAGE);
        }

        data_ = static_cast<Type*>(p);
        size_ = n;
        bytes_ = len;
    }

    inline label size() const
    {
        return size_;
    }

    inline Type* data()
    {
        return data_;
    }

    inline Type& operator[](const label i)
    {
        return data_[i];
    }

    inline const Type& operator[](const label i) const
    {
        return data_[i];
    }

    //- Make every element zero and release the physical pages
    void zeroAll()
    {
        if (!data_)
        {
            return;
        }

        if (madvise(static_cast<void*>(data_), bytes_, MADV_DONTNEED) != 0)
        {
            std::memset
            (
                static_cast<void*>(data_), 0, size_t(size_)*sizeof(Type)
            );
        }
    }

    inline std::size_t mappedBytes() const
    {
        return bytes_;
    }

    //- Rss of this array's VMA from /proc/self/smaps (exact: pages mapped to
    //  the shared zero page by a read are NOT counted).  -1 if not found.
    long long smapsRssBytes() const
    {
        if (!data_)
        {
            return 0;
        }

        std::FILE* f = std::fopen("/proc/self/smaps", "r");
        if (!f)
        {
            return -1;
        }

        char line[512];
        bool inVma = false;
        long long rssKb = -1;

        while (std::fgets(line, sizeof(line), f))
        {
            unsigned long long lo = 0, hi = 0;
            if (std::sscanf(line, "%llx-%llx ", &lo, &hi) == 2)
            {
                if (inVma)
                {
                    break;      // next VMA header reached without Rss
                }
                inVma = (lo == reinterpret_cast<unsigned long long>(data_));
            }
            else if (inVma && std::strncmp(line, "Rss:", 4) == 0)
            {
                rssKb = std::atoll(line + 4);
                break;
            }
        }

        std::fclose(f);

        return rssKb < 0 ? -1 : rssKb*1024LL;
    }

    //- Pages present according to mincore(2).  NOTE: a page that was only
    //  READ is mapped to the shared zero page and is reported present
    //  although it does not count towards the RSS.
    std::size_t residentBytes() const
    {
        if (!data_)
        {
            return 0;
        }

        const std::size_t ps = pageSize();
        const std::size_t nPages = bytes_/ps;   // guard page excluded
        std::vector<unsigned char> vec(nPages, 0);

        if (mincore(static_cast<void*>(data_), bytes_, vec.data()) != 0)
        {
            return 0;
        }

        std::size_t n = 0;
        for (std::size_t i = 0; i < nPages; ++i)
        {
            n += (vec[i] & 1u);
        }

        return n*ps;
    }
};

} // End namespace Foam

#endif
