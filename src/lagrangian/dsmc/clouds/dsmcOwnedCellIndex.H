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
    Foam::dsmcOwnedCellIndex

Description
    memory_opt.md 27.6 (cloudarrays 3c/3d): global cell index -> position in
    this rank's ascending owned-cell list (-1 if the cell is not owned),
    without a full-mesh label map.

    One bit per cell plus one running count per 64 cells, stored together in
    one 16-byte record per 64 cells (one cache line access per lookup):
        index(c) = w.prefix + popcount(w.bits & ((1 << c%64) - 1)),  w = words[c/64]
    i.e. one load and a popcount; 0.25 B per cell (12 MB for the 48.8 M cell
    mesh of the 5000w case) instead of 4 B per cell (195 MB) for a label map.  The position equals the index of the cell in the replicated mesh's
    myCells_ (ascending), so an owned-sized array indexed by it is laid out in
    the same order as myCells_.

\*---------------------------------------------------------------------------*/

#ifndef dsmcOwnedCellIndex_H
#define dsmcOwnedCellIndex_H

#include "labelList.H"

#include <cstdint>
#include <cstddef>
#include <vector>

namespace Foam
{

class dsmcOwnedCellIndex
{
    struct Word
    {
        std::uint64_t bits;     // one bit per cell of this 64-cell block
        std::uint32_t prefix;   // owned cells in the blocks before this one
        std::uint32_t pad;
    };

    label nCells_;
    label nOwned_;
    std::vector<Word> words_;

public:

    dsmcOwnedCellIndex()
    :
        nCells_(0),
        nOwned_(0),
        words_()
    {}

    //- Build from an ASCENDING list of owned cells
    void build(const labelList& ownedAscending, const label nCells)
    {
        nCells_ = nCells;
        nOwned_ = ownedAscending.size();
        const std::size_t nWords = (std::size_t(nCells) + 63)/64;
        words_.assign(nWords, Word());

        label previous = -1;
        forAll(ownedAscending, i)
        {
            const label c = ownedAscending[i];
            if (c <= previous || c >= nCells)
            {
                FatalErrorInFunction
                    << "owned cell list is not ascending / out of range at "
                    << "position " << i << ": cell " << c << " after "
                    << previous << ", nCells " << nCells
                    << exit(FatalError);
            }
            previous = c;
            words_[std::size_t(c) >> 6].bits |= (std::uint64_t(1) << (c & 63));
        }

        std::uint32_t run = 0;
        for (std::size_t w = 0; w < nWords; ++w)
        {
            words_[w].prefix = run;
            run += std::uint32_t(__builtin_popcountll(words_[w].bits));
        }
    }

    void clear()
    {
        nCells_ = 0;
        nOwned_ = 0;
        std::vector<Word>().swap(words_);
    }

    inline bool valid() const
    {
        return !words_.empty();
    }

    inline label nCells() const
    {
        return nCells_;
    }

    inline label nOwned() const
    {
        return nOwned_;
    }

    //- Position of cell c in the owned list, -1 if c is not owned
    inline label index(const label c) const
    {
        if (c < 0 || c >= nCells_)
        {
            return -1;
        }
        const Word& w = words_[std::size_t(c) >> 6];
        const unsigned bit = unsigned(c) & 63u;
        if (!((w.bits >> bit) & 1))
        {
            return -1;
        }
        return label(w.prefix)
             + label(__builtin_popcountll(w.bits & ((std::uint64_t(1) << bit) - 1)));
    }

    //- Prefetch the record that index(c) will read
    inline void prefetch(const label c) const
    {
        if (c >= 0 && c < nCells_)
        {
            __builtin_prefetch(&words_[std::size_t(c) >> 6], 0, 1);
        }
    }

    inline std::size_t bytes() const
    {
        return words_.capacity()*sizeof(Word);
    }
};

} // End namespace Foam

#endif
