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

Description
    Node-memory-aware target shares for the initial METIS partition of the
    replicated mesh (replicatedMeshInitialNodeMemoryBalance).  Header only,
    standard library only, no OpenFOAM or MPI types, so that the arithmetic
    can be unit-tested in isolation (tests/test_nodeshares.cpp).

    Model.  The memory that a node still has after the initial fill is
        F_n = A_n - c * N * s_n
    A_n  MemAvailable of node n when the partition is computed [bytes]
    c    bytes per parcel that the node's peak grows by (BytesPerParcel)
    N    predicted (or actual) number of parcels of the whole fill
    s_n  share of the parcels that node n receives, sum_n s_n = 1
    Levelling F_n over the nodes gives
        s_n = 1/K + (A_n - mean(A)) / (c N)                        (raw)
    A dead band (spread of A below MinImbalance: shares stay uniform) and a
    box constraint |s_n - u_n| <= MaxShift * u_n around the uniform share
    u_n = r_n / R (r_n ranks on node n, R all ranks) are applied; with the
    box the shares are the solution of  sum_n clamp((A_n - L)/(cN)) = 1  for
    the common level L (bisection), which keeps the clamp exact and the sum
    equal to one without a second renormalisation.  The parts (= ranks) of
    node n each get the METIS target weight s_n / r_n.

    Cell term (2nd stage).  The node peak up to the end of step 1 also grows
    with the number of owned cells (cumulative sampling arrays, occupancy
    tables, lazily touched sample cache; ~950 B per owned cell at 5000w), and
    the volume-weighted partition is very uneven in cells, so
        G_n = c * P_n + d * C_n,     F_n = A_n - G_n
    with P_n the parcels and C_n the owned cells of node n.  C_n is known
    only after METIS.  iterateShares() therefore alternates METIS calls
    (through a callback) and corrections of the shares:
      call 1   firstShares if given (the caller passes the parcel-only
               levelling = the stage-1 shares, so MaxCalls 1 reproduces
               stage 1 exactly), else the uniform shares
      call k+1 s_n <- clamp(s_n + (F_n - L)/W_n), sum s_n = 1, with the
               correction taken from the best iterate so far and the
               sensitivity W_n = -dF_n/ds_n: c*N (parcel term only) until a
               second iterate gives a per-node secant, then the secant
               (limited to [0.5, 30] c*N).
      stop     when the predicted spread max F - min F <= tolerance, when
               the next shares coincide with an iterate already evaluated,
               or after MaxMetisCalls calls.  The result is the iterate with
               the smallest predicted spread (not necessarily the last).
    Pure arithmetic and a callback, no MPI: the caller runs it on rank 0 only.
\*---------------------------------------------------------------------------*/

#ifndef dsmcInitialNodeMemBalance_H
#define dsmcInitialNodeMemBalance_H

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <functional>
#include <string>
#include <vector>

namespace dsmcNodeMem
{

// Value of a /proc/meminfo field in kB, -1 if the file or the field is
// missing
inline long long readMeminfoKiB(const char* key)
{
    std::FILE* f = std::fopen("/proc/meminfo", "r");
    if (!f)
    {
        return -1;
    }
    char line[256];
    const std::size_t klen = std::strlen(key);
    long long value = -1;
    while (std::fgets(line, sizeof(line), f))
    {
        if (std::strncmp(line, key, klen) == 0 && line[klen] == ':')
        {
            long long v = 0;
            if (std::sscanf(line + klen + 1, " %lld", &v) == 1)
            {
                value = v;
            }
            break;
        }
    }
    std::fclose(f);
    return value;
}

// Nodes in order of first appearance by rank.  nodeOfRank[r] is the node
// index of rank r, hosts the host name of each node.
inline void groupByHost
(
    const std::vector<std::string>& hostOfRank,
    std::vector<int>& nodeOfRank,
    std::vector<std::string>& hosts,
    std::vector<int>& ranksPerNode
)
{
    nodeOfRank.assign(hostOfRank.size(), -1);
    hosts.clear();
    ranksPerNode.clear();
    for (std::size_t r = 0; r < hostOfRank.size(); ++r)
    {
        std::size_t n = 0;
        while (n < hosts.size() && hosts[n] != hostOfRank[r])
        {
            ++n;
        }
        if (n == hosts.size())
        {
            hosts.push_back(hostOfRank[r]);
            ranksPerNode.push_back(0);
        }
        nodeOfRank[r] = int(n);
        ++ranksPerNode[n];
    }
}

struct ShareResult
{
    std::vector<double> uniform;   // r_n / R
    std::vector<double> raw;       // levelled, no dead band, no box
    std::vector<double> shares;    // final (= uniform when !active)
    std::vector<bool> atBound;     // node share sits on its box bound
    double spreadBytes;            // max A - min A
    bool active;                   // shares differ from uniform
    std::string reason;            // why not active / how it was reached
    ShareResult() : spreadBytes(0), active(false) {}
};

inline double clampTo(double x, double lo, double hi)
{
    return x < lo ? lo : (x > hi ? hi : x);
}

// ranks[n] ranks on node n, avail[n] bytes, nParticles N, bytesPerParcel c,
// minImbalanceBytes (dead band), maxShift (relative box half width, 0..1)
inline ShareResult computeNodeShares
(
    const std::vector<int>& ranks,
    const std::vector<double>& avail,
    const double nParticles,
    const double bytesPerParcel,
    const double minImbalanceBytes,
    const double maxShift
)
{
    ShareResult res;
    const std::size_t K = ranks.size();
    double R = 0;
    for (std::size_t n = 0; n < K; ++n)
    {
        R += ranks[n];
    }
    res.uniform.assign(K, 0.0);
    for (std::size_t n = 0; n < K; ++n)
    {
        res.uniform[n] = ranks[n]/R;
    }
    res.raw = res.uniform;
    res.shares = res.uniform;
    res.atBound.assign(K, false);
    if (K < 2)
    {
        res.reason = "single node: nothing to level";
        return res;
    }
    const double W = bytesPerParcel*nParticles;
    if (!(W > 0) || !std::isfinite(W))
    {
        res.reason = "c*N is not positive";
        return res;
    }
    double sumA = 0, minA = avail[0], maxA = avail[0];
    for (std::size_t n = 0; n < K; ++n)
    {
        sumA += avail[n];
        minA = std::min(minA, avail[n]);
        maxA = std::max(maxA, avail[n]);
    }
    res.spreadBytes = maxA - minA;
    for (std::size_t n = 0; n < K; ++n)
    {
        res.raw[n] = 1.0/K + (avail[n] - sumA/K)/W;
    }
    if (res.spreadBytes < minImbalanceBytes)
    {
        res.reason = "inside the dead band: shares stay uniform";
        return res;
    }

    std::vector<double> lo(K), hi(K);
    double llo = 1e300, lhi = -1e300;
    for (std::size_t n = 0; n < K; ++n)
    {
        lo[n] = res.uniform[n]*(1.0 - maxShift);
        hi[n] = res.uniform[n]*(1.0 + maxShift);
        llo = std::min(llo, avail[n] - W*hi[n]);
        lhi = std::max(lhi, avail[n] - W*lo[n]);
    }
    llo -= 1.0;
    lhi += 1.0;
    // g(L) = sum clamp((A_n - L)/W) decreases in L; g(llo) = sum hi >= 1,
    // g(lhi) = sum lo <= 1
    for (int it = 0; it < 300; ++it)
    {
        const double L = 0.5*(llo + lhi);
        double g = 0;
        for (std::size_t n = 0; n < K; ++n)
        {
            g += clampTo((avail[n] - L)/W, lo[n], hi[n]);
        }
        if (g > 1.0)
        {
            llo = L;
        }
        else
        {
            lhi = L;
        }
    }
    const double L = 0.5*(llo + lhi);
    double sum = 0;
    int nFree = 0;
    for (std::size_t n = 0; n < K; ++n)
    {
        const double x = (avail[n] - L)/W;
        res.shares[n] = clampTo(x, lo[n], hi[n]);
        res.atBound[n] = (x <= lo[n] || x >= hi[n]);
        sum += res.shares[n];
        nFree += res.atBound[n] ? 0 : 1;
    }
    // |sum - 1| is a few 1e-13 at most after the bisection; give the
    // difference to the nodes that are not on a bound (all nodes if none)
    const double diff = 1.0 - sum;
    for (std::size_t n = 0; n < K; ++n)
    {
        if (nFree == 0 || !res.atBound[n])
        {
            res.shares[n] += diff/(nFree ? nFree : int(K));
        }
    }
    double dev = 0;
    for (std::size_t n = 0; n < K; ++n)
    {
        dev = std::max(dev, std::fabs(res.shares[n] - res.uniform[n]));
    }
    if (dev < 1e-9)
    {
        res.shares = res.uniform;
        res.atBound.assign(K, false);
        res.reason = "levelled shares equal the uniform shares";
        return res;
    }
    res.active = true;
    bool any = false;
    for (std::size_t n = 0; n < K; ++n)
    {
        any = any || res.atBound[n];
    }
    res.reason = any ? "levelled, limited by MaxShift" : "levelled";
    return res;
}

// METIS target part weights: the parts (ranks) of node n each get
// shares[n]/ranks[n]; normalised so that the sum is exactly one.
inline std::vector<double> partWeights
(
    const std::vector<int>& nodeOfRank,
    const std::vector<int>& ranksPerNode,
    const std::vector<double>& shares
)
{
    std::vector<double> w(nodeOfRank.size());
    long double sum = 0;
    for (std::size_t r = 0; r < w.size(); ++r)
    {
        const int n = nodeOfRank[r];
        w[r] = shares[n]/ranksPerNode[n];
        sum += w[r];
    }
    for (std::size_t r = 0; r < w.size(); ++r)
    {
        w[r] = double(w[r]/sum);
    }
    return w;
}


// ---------------------------------------------------------------------------
// Iteration on the node shares with the cell term
// ---------------------------------------------------------------------------

struct NodePoint
{
    std::vector<double> shares;    // target shares handed to METIS (sum 1)
    std::vector<double> cells;     // owned cells per node (achieved)
    std::vector<double> parcels;   // predicted parcels per node (achieved)
    std::vector<double> freeBytes; // A_n - c*P_n - d*C_n
    std::vector<double> W;         // sensitivity used to reach this point (0 for the first)
    std::vector<bool> atBound;     // target share on a box bound
    double spread;                 // max - min of freeBytes
    NodePoint() : spread(0) {}
};

struct IterationSetup
{
    std::vector<int> ranks;        // ranks per node
    std::vector<double> avail;     // A_n [bytes]
    double nParticles;             // N
    double bytesPerParcel;         // c
    double bytesPerCell;           // d (0 = no cell term)
    double toleranceBytes;         // stop when the predicted spread is <= this
    double maxShift;               // box half width, relative
    int maxCalls;                  // METIS calls, >= 1
    std::vector<double> firstShares;   // shares of call 1 (sum 1, inside the box); empty = uniform
    IterationSetup()
    :
        nParticles(0), bytesPerParcel(0), bytesPerCell(0),
        toleranceBytes(0), maxShift(0.15), maxCalls(3)
    {}
};

struct IterationResult
{
    std::vector<NodePoint> points; // evaluated iterates in call order
    int best;                      // index of the smallest predicted spread
    bool failed;                   // the evaluator reported a failure
    std::string stopReason;
    IterationResult() : best(0), failed(false) {}
};

// Shares for the next call: s_n = clamp(s0_n + (F_n - L)/W_n, lo_n, hi_n)
// with L such that sum s_n = 1 (bisection; g(L) decreases in L).
inline std::vector<double> levelStep
(
    const std::vector<double>& s0,
    const std::vector<double>& F,
    const std::vector<double>& W,
    const std::vector<double>& lo,
    const std::vector<double>& hi,
    std::vector<bool>& atBound
)
{
    const std::size_t K = s0.size();
    double llo = 1e300, lhi = -1e300;
    for (std::size_t n = 0; n < K; ++n)
    {
        llo = std::min(llo, F[n] - W[n]*(hi[n] - s0[n]));
        lhi = std::max(lhi, F[n] + W[n]*(s0[n] - lo[n]));
    }
    llo -= 1.0;
    lhi += 1.0;
    for (int it = 0; it < 300; ++it)
    {
        const double L = 0.5*(llo + lhi);
        double g = 0;
        for (std::size_t n = 0; n < K; ++n)
        {
            g += clampTo(s0[n] + (F[n] - L)/W[n], lo[n], hi[n]);
        }
        if (g > 1.0)
        {
            llo = L;
        }
        else
        {
            lhi = L;
        }
    }
    const double L = 0.5*(llo + lhi);
    std::vector<double> s(K);
    atBound.assign(K, false);
    double sum = 0;
    int nFree = 0;
    for (std::size_t n = 0; n < K; ++n)
    {
        const double x = s0[n] + (F[n] - L)/W[n];
        s[n] = clampTo(x, lo[n], hi[n]);
        atBound[n] = (x <= lo[n] || x >= hi[n]);
        sum += s[n];
        nFree += atBound[n] ? 0 : 1;
    }
    const double diff = 1.0 - sum;
    for (std::size_t n = 0; n < K; ++n)
    {
        if (nFree == 0 || !atBound[n])
        {
            s[n] += diff/(nFree ? nFree : int(K));
        }
    }
    return s;
}

// eval(shares, uniform, cells, parcels): run METIS for the shares (uniform =
// no tpwgts) and return the owned cells and predicted parcels per node;
// false = failure.
typedef std::function
<
    bool
    (
        const std::vector<double>& shares,
        bool uniform,
        std::vector<double>& cells,
        std::vector<double>& parcels
    )
> NodeEvaluator;

inline double spreadOf(const std::vector<double>& v)
{
    double lo = v[0], hi = v[0];
    for (double x : v)
    {
        lo = std::min(lo, x);
        hi = std::max(hi, x);
    }
    return hi - lo;
}

inline IterationResult iterateShares
(
    const IterationSetup& in,
    const NodeEvaluator& eval
)
{
    IterationResult res;
    const std::size_t K = in.ranks.size();
    double R = 0;
    for (int r : in.ranks)
    {
        R += r;
    }
    std::vector<double> uniform(K), lo(K), hi(K);
    for (std::size_t n = 0; n < K; ++n)
    {
        uniform[n] = in.ranks[n]/R;
        lo[n] = uniform[n]*(1.0 - in.maxShift);
        hi[n] = uniform[n]*(1.0 + in.maxShift);
    }
    const double W0 = in.bytesPerParcel*in.nParticles;

    auto evaluate = [&](const std::vector<double>& shares, bool isUniform,
                        const std::vector<double>& Wused) -> bool
    {
        NodePoint p;
        p.shares = shares;
        p.W = Wused;
        if (!eval(shares, isUniform, p.cells, p.parcels)
         || p.cells.size() != K || p.parcels.size() != K)
        {
            res.failed = true;
            return false;
        }
        p.freeBytes.resize(K);
        for (std::size_t n = 0; n < K; ++n)
        {
            p.freeBytes[n] = in.avail[n] - in.bytesPerParcel*p.parcels[n]
                           - in.bytesPerCell*p.cells[n];
        }
        p.spread = spreadOf(p.freeBytes);
        p.atBound.assign(K, false);
        for (std::size_t n = 0; n < K; ++n)
        {
            p.atBound[n] = !isUniform
              && (shares[n] <= lo[n]*(1 + 1e-12) || shares[n] >= hi[n]*(1 - 1e-12));
        }
        res.points.push_back(p);
        if (p.spread < res.points[res.best].spread)
        {
            res.best = int(res.points.size()) - 1;
        }
        return true;
    };

    const bool startUniform = in.firstShares.size() != K;
    if (!evaluate(startUniform ? uniform : in.firstShares, startUniform, std::vector<double>(K, 0.0)))
    {
        res.stopReason = "METIS or evaluation failed";
        return res;
    }
    res.best = 0;
    const int maxCalls = std::max(1, in.maxCalls);
    while (true)
    {
        const NodePoint& base = res.points[res.best];
        if (base.spread <= in.toleranceBytes)
        {
            res.stopReason = "predicted spread within the tolerance";
            break;
        }
        if (int(res.points.size()) >= maxCalls)
        {
            res.stopReason = "METIS call limit reached";
            break;
        }
        // Secant partner: the latest evaluated iterate other than the base
        int partner = -1;
        for (int i = int(res.points.size()) - 1; i >= 0; --i)
        {
            if (i != res.best)
            {
                partner = i;
                break;
            }
        }
        std::vector<double> W(K, W0);
        if (partner >= 0)
        {
            const NodePoint& q = res.points[partner];
            for (std::size_t n = 0; n < K; ++n)
            {
                const double ds = q.shares[n] - base.shares[n];
                if (std::fabs(ds) > 1e-6)
                {
                    const double slope =
                        -(q.freeBytes[n] - base.freeBytes[n])/ds;
                    if (std::isfinite(slope))
                    {
                        W[n] = clampTo(slope, 0.5*W0, 30.0*W0);
                    }
                }
            }
        }
        std::vector<bool> atBound;
        const std::vector<double> next = levelStep
        (
            base.shares, base.freeBytes, W, lo, hi, atBound
        );
        bool seen = false;
        for (const NodePoint& p : res.points)
        {
            double dev = 0;
            for (std::size_t n = 0; n < K; ++n)
            {
                dev = std::max(dev, std::fabs(next[n] - p.shares[n]));
            }
            seen = seen || dev < 1e-6;
        }
        if (seen)
        {
            res.stopReason =
                "the next shares coincide with an evaluated iterate "
                "(box bounds reached or no further move)";
            break;
        }
        if (!evaluate(next, false, W))
        {
            res.stopReason = "METIS or evaluation failed";
            break;
        }
    }
    return res;
}

} // End namespace dsmcNodeMem

#endif
