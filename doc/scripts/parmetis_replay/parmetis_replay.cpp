// parmetis_replay — standalone replay / fuzz driver for the ParMETIS call made
// by dsmcReplicatedMesh::reassignByParMetisAdaptiveRepart (parmetis-hang-20261119).
//
// Reads the per-rank input files written by the solver with
//   replicatedMeshDLBParMetisDump true;   (<case>/parmetisInput/e<k>/r<rank>.bin)
// or by the solver / this driver's watchdog (<dir>/r<rank>.bin), and calls
// ParMETIS_V3_AdaptiveRepart (or PartKway) with the same arguments.
//
//   mpirun -n <nProcs of the dump> parmetis_replay --input DIR [options]
//     --mode exact|fuzz     exact: the dumped input as is (default)
//                           fuzz : per-cell particle counts resampled
//                                  N' ~ Poisson(N); vwgt / vsize rebuilt with
//                                  the solver's rules
//     --iters N             number of calls (default 1)
//     --seed S              fuzz seed (default 1); call k uses (S, k)
//     --first K             first call index (to re-run one fuzz call exactly)
//     --chain               next call starts from the previous call's output
//     --kjitter F           fuzz: scale each owner rank's per-cell constant by
//                           (1 + U(-F, F))  (default 0)
//     --vsexp E             vsize exponent used when rebuilding (default 0.5)
//     --ubvec U, --itr I, --pseed P, --kway   override dumped parameters
//     --timeout T           watchdog seconds (default 120): on expiry write the
//                           input of the hanging call, backtrace and gstack to
//                           --out DIR, then terminate
//     --out DIR             (default ./replay-hang)
//     --nodump              on a hang only report and exit 86
//
// Build: mpiicpc -O2 -std=c++11 -I$PARMETIS_DIR/include parmetis_replay.cpp \
//        -L$PARMETIS_DIR/lib -lparmetis -lmetis -lGKlib -lpthread -o parmetis_replay

#include <mpi.h>
#include "parmetis.h"

#include <chrono>
#include <condition_variable>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <mutex>
#include <random>
#include <string>
#include <thread>
#include <vector>

#include <execinfo.h>
#include <fcntl.h>
#include <pthread.h>
#include <signal.h>
#include <sys/prctl.h>
#include <sys/stat.h>
#include <unistd.h>

namespace
{

struct Input
{
    int nProcs, myRank, myN, nEdges, ncon, nparts, wgtflag, numflag;
    int options[4];
    int usePartKway, step, event;
    double ubvec, itr, checkImbalance;
    std::vector<idx_t> vtxdist, xadj, adjncy, vwgt, vsize, part, npart;
};

bool readInput(const std::string& file, Input& in)
{
    FILE* f = std::fopen(file.c_str(), "rb");
    if (!f) return false;
    int magic = 0, idxSize = 0, hdr[15];
    double dbl[3];
    bool ok = true;
    ok = ok && std::fread(&magic, sizeof(int), 1, f) == 1;
    ok = ok && std::fread(&idxSize, sizeof(int), 1, f) == 1;
    ok = ok && magic == 0x504D4831 && idxSize == int(sizeof(idx_t));
    ok = ok && std::fread(hdr, sizeof(int), 15, f) == 15;
    ok = ok && std::fread(dbl, sizeof(double), 3, f) == 3;
    if (ok)
    {
        in.nProcs = hdr[0]; in.myRank = hdr[1]; in.myN = hdr[2];
        in.nEdges = hdr[3]; in.ncon = hdr[4]; in.nparts = hdr[5];
        in.wgtflag = hdr[6]; in.numflag = hdr[7];
        for (int k = 0; k < 4; ++k) in.options[k] = hdr[8 + k];
        in.usePartKway = hdr[12]; in.step = hdr[13]; in.event = hdr[14];
        in.ubvec = dbl[0]; in.itr = dbl[1]; in.checkImbalance = dbl[2];
        auto get = [&](std::vector<idx_t>& a, const size_t n)
        {
            a.resize(n);
            if (n > 0) ok = ok && std::fread(a.data(), sizeof(idx_t), n, f) == n;
        };
        get(in.vtxdist, size_t(in.nProcs) + 1);
        get(in.xadj, size_t(in.myN) + 1);
        get(in.adjncy, size_t(in.nEdges));
        get(in.vwgt, size_t(in.myN)*size_t(in.ncon));
        get(in.vsize, size_t(in.myN));
        get(in.part, size_t(in.myN));
        get(in.npart, size_t(in.myN));
    }
    std::fclose(f);
    return ok;
}

bool writeInput(const std::string& file, const Input& v)
{
    FILE* f = std::fopen(file.c_str(), "wb");
    if (!f) return false;
    const int magic = 0x504D4831;
    const int idxSize = int(sizeof(idx_t));
    const int hdr[15] =
    {
        v.nProcs, v.myRank, v.myN, v.nEdges, v.ncon, v.nparts, v.wgtflag,
        v.numflag, v.options[0], v.options[1], v.options[2], v.options[3],
        v.usePartKway, v.step, v.event
    };
    const double dbl[3] = {v.ubvec, v.itr, v.checkImbalance};
    bool ok = true;
    ok = ok && std::fwrite(&magic, sizeof(int), 1, f) == 1;
    ok = ok && std::fwrite(&idxSize, sizeof(int), 1, f) == 1;
    ok = ok && std::fwrite(hdr, sizeof(int), 15, f) == 15;
    ok = ok && std::fwrite(dbl, sizeof(double), 3, f) == 3;
    auto put = [&](const std::vector<idx_t>& a)
    {
        if (!a.empty())
            ok = ok && std::fwrite(a.data(), sizeof(idx_t), a.size(), f) == a.size();
    };
    put(v.vtxdist); put(v.xadj); put(v.adjncy); put(v.vwgt); put(v.vsize);
    put(v.part); put(v.npart);
    ok = (std::fclose(f) == 0) && ok;
    return ok;
}

// The solver's positiveWeight()
idx_t positiveWeight(const double value)
{
    const idx_t maxW = std::numeric_limits<idx_t>::max()/4;
    if (value <= 0.0) return 0;
    if (value <= 1.0) return 1;
    if (value > double(maxW)) return maxW;
    return std::max(idx_t(1), idx_t(value + 0.5));
}

int btFd = -1;
bool noDump = false;   // --nodump: on a hang only report and exit (no input dump / gstack)
void btHandler(int)
{
    void* frames[128];
    const int n = backtrace(frames, 128);
    if (btFd >= 0) backtrace_symbols_fd(frames, n, btFd);
}

class Watchdog
{
    std::mutex m_;
    std::condition_variable cv_;
    bool done_;
    std::thread th_;

    static void run
    (
        Watchdog* self, const double timeoutSec, const std::string dir,
        const Input* cur, const long call, const pthread_t mainThread
    )
    {
        {
            std::unique_lock<std::mutex> lk(self->m_);
            if (self->cv_.wait_for(lk, std::chrono::duration<double>(timeoutSec),
                                   [self]{ return self->done_; }))
            {
                return;
            }
        }
        const std::string base = dir + "/r" + std::to_string(cur->myRank);
        std::fprintf(stderr, "[replay-watchdog] rank %d pid %d: call %ld exceeded "
                     "%.0f s; writing %s.*\n", cur->myRank, int(getpid()), call,
                     timeoutSec, base.c_str());
        std::fflush(stderr);

        if (noDump)
        {
            ::sleep(5);
            std::_Exit(86);
        }
        btFd = ::open((base + ".backtrace.txt").c_str(),
                      O_WRONLY | O_CREAT | O_TRUNC, 0644);
        struct sigaction sa, old;
        std::memset(&sa, 0, sizeof(sa));
        sa.sa_handler = btHandler;
        sigemptyset(&sa.sa_mask);
        sigaction(SIGUSR2, &sa, &old);
        for (int k = 0; k < 3; ++k)
        {
            const char sep[] = "---- sample ----\n";
            if (btFd >= 0 && ::write(btFd, sep, sizeof(sep) - 1) < 0) {}
            pthread_kill(mainThread, SIGUSR2);
            ::sleep(2);
        }
        sigaction(SIGUSR2, &old, nullptr);
        if (btFd >= 0) { ::close(btFd); btFd = -1; }

        const bool wrote = writeInput(base + ".bin", *cur);

        prctl(PR_SET_PTRACER, PR_SET_PTRACER_ANY, 0, 0, 0);
        const std::string cmd = "timeout 120 gstack " + std::to_string(int(getpid()))
                              + " > " + base + ".gstack.txt 2>&1";
        const int rc = std::system(cmd.c_str());
        std::fprintf(stderr, "[replay-watchdog] rank %d: input dump %s, gstack rc=%d; "
                     "exiting in 60 s\n", cur->myRank, (wrote ? "ok" : "FAILED"), rc);
        std::fflush(stderr);
        ::sleep(60);
        std::_Exit(86);
    }

public:
    Watchdog(const double timeoutSec, const std::string& dir, const Input* cur,
             const long call)
    :
        done_(false)
    {
        if (timeoutSec > 0)
            th_ = std::thread(run, this, timeoutSec, dir, cur, call, pthread_self());
    }
    ~Watchdog()
    {
        if (th_.joinable())
        {
            { std::lock_guard<std::mutex> lk(m_); done_ = true; }
            cv_.notify_all();
            th_.join();
        }
    }
};

} // namespace


int main(int argc, char** argv)
{
    MPI_Init(&argc, &argv);
    int rank = 0, size = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    std::string inDir, outDir = "replay-hang", mode = "exact";
    long iters = 1, first = 0;
    unsigned long seed = 1;
    bool chain = false, forceKway = false;
    double kjitter = 0.0, vsexp = 0.5, timeoutSec = 120.0;
    double ubvecOv = -1.0, itrOv = -1.0;
    int pseedOv = -1;
    for (int i = 1; i < argc; ++i)
    {
        const std::string a = argv[i];
        auto next = [&]() -> std::string
        {
            if (i + 1 >= argc) { MPI_Abort(MPI_COMM_WORLD, 2); }
            return argv[++i];
        };
        if (a == "--input") inDir = next();
        else if (a == "--out") outDir = next();
        else if (a == "--mode") mode = next();
        else if (a == "--iters") iters = std::atol(next().c_str());
        else if (a == "--first") first = std::atol(next().c_str());
        else if (a == "--seed") seed = std::strtoul(next().c_str(), nullptr, 10);
        else if (a == "--chain") chain = true;
        else if (a == "--kway") forceKway = true;
        else if (a == "--nodump") noDump = true;
        else if (a == "--kjitter") kjitter = std::atof(next().c_str());
        else if (a == "--vsexp") vsexp = std::atof(next().c_str());
        else if (a == "--timeout") timeoutSec = std::atof(next().c_str());
        else if (a == "--ubvec") ubvecOv = std::atof(next().c_str());
        else if (a == "--itr") itrOv = std::atof(next().c_str());
        else if (a == "--pseed") pseedOv = std::atoi(next().c_str());
        else
        {
            if (rank == 0) std::fprintf(stderr, "unknown option %s\n", a.c_str());
            MPI_Abort(MPI_COMM_WORLD, 2);
        }
    }

    Input base;
    const std::string file = inDir + "/r" + std::to_string(rank) + ".bin";
    int ok = readInput(file, base) ? 1 : 0;
    if (ok && (base.nProcs != size || base.myRank != rank)) ok = 0;
    int allOk = 0;
    MPI_Allreduce(&ok, &allOk, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    if (!allOk)
    {
        if (!ok) std::fprintf(stderr, "rank %d: cannot use %s (dump nProcs %d, run %d)\n",
                              rank, file.c_str(), base.nProcs, size);
        MPI_Abort(MPI_COMM_WORLD, 3);
    }
    if (ubvecOv > 0) base.ubvec = ubvecOv;
    if (itrOv > 0) base.itr = itrOv;
    if (pseedOv >= 0) base.options[2] = pseedOv;
    if (forceKway) base.usePartKway = 1;
    if (rank == 0) ::mkdir(outDir.c_str(), 0755);

    const int myN = base.myN;
    // per-cell constant part of the weight: vwgt = k + w(N)
    std::vector<idx_t> kpart(myN);
    for (int i = 0; i < myN; ++i)
        kpart[i] = base.vwgt[i] - positiveWeight(double(base.npart[i]));

    if (rank == 0)
    {
        std::printf("parmetis_replay: input %s (solver step %d event %d) nProcs %d "
                    "mode %s iters %ld first %ld seed %lu chain %d kjitter %g "
                    "ubvec %g itr %g pseed %d %s timeout %g\n",
                    inDir.c_str(), base.step, base.event, size, mode.c_str(), iters,
                    first, seed, int(chain), kjitter, base.ubvec, base.itr,
                    base.options[2], base.usePartKway ? "PartKway" : "AdaptiveRepart",
                    timeoutSec);
        std::fflush(stdout);
    }

    Input cur = base;
    std::vector<idx_t> prevOut;
    MPI_Comm comm = MPI_COMM_WORLD;

    for (long call = first; call < first + iters; ++call)
    {
        cur.vwgt = base.vwgt;
        cur.vsize = base.vsize;
        cur.npart = base.npart;
        cur.part = (chain && !prevOut.empty()) ? prevOut : base.part;

        if (mode == "fuzz")
        {
            // owner-rank jitter of the per-cell constant: same on every rank
            std::vector<double> kScale(base.nparts, 1.0);
            if (kjitter > 0)
            {
                std::mt19937_64 g(seed*1000003UL + (unsigned long)call*7919UL + 17UL);
                std::uniform_real_distribution<double> u(-kjitter, kjitter);
                for (int r = 0; r < base.nparts; ++r) kScale[r] = 1.0 + u(g);
            }
            std::mt19937_64 g(seed*1000003UL + (unsigned long)call*7919UL
                              + 104729UL*(unsigned long)(rank + 1));
            for (int i = 0; i < myN; ++i)
            {
                const idx_t n0 = base.npart[i];
                idx_t n1 = 0;
                if (n0 > 0)
                {
                    std::poisson_distribution<int> p{double(n0)};
                    n1 = idx_t(p(g));
                }
                cur.npart[i] = n1;
                const int owner = cur.part[i];
                const double ks =
                    (owner >= 0 && owner < base.nparts) ? kScale[owner] : 1.0;
                cur.vwgt[i] = idx_t(double(kpart[i])*ks) + positiveWeight(double(n1));
                cur.vsize[i] = (n1 > 1 && vsexp > 0)
                    ? positiveWeight(std::pow(double(n1), vsexp)) : 1;
            }
        }

        idx_t wgtflag = cur.wgtflag, numflag = cur.numflag, ncon = cur.ncon,
              nparts = cur.nparts, edgecut = 0;
        std::vector<real_t> tpwgts(size_t(ncon)*nparts, real_t(1.0)/real_t(nparts));
        std::vector<real_t> ubvec(ncon, real_t(cur.ubvec));
        real_t itr = real_t(cur.itr);
        idx_t options[4] = {cur.options[0], cur.options[1], cur.options[2],
                            cur.options[3]};
        std::vector<idx_t> part = cur.part;
        // ParMETIS renumbers adjncy in place during the call (and restores it on
        // return): give it scratch copies so that `cur`, which the watchdog
        // writes on a hang, always holds the pristine input.
        std::vector<idx_t> wAdj = cur.adjncy, wVwgt = cur.vwgt, wVsize = cur.vsize,
                           wXadj = cur.xadj, wVtx = cur.vtxdist;

        const double t0 = MPI_Wtime();
        {
            Watchdog wd(timeoutSec, outDir, &cur, call);
            if (cur.usePartKway)
            {
                ParMETIS_V3_PartKway(wVtx.data(), wXadj.data(),
                    wAdj.data(), wVwgt.data(), nullptr, &wgtflag, &numflag,
                    &ncon, &nparts, tpwgts.data(), ubvec.data(), options, &edgecut,
                    part.data(), &comm);
            }
            else
            {
                ParMETIS_V3_AdaptiveRepart(wVtx.data(), wXadj.data(),
                    wAdj.data(), wVwgt.data(), wVsize.data(), nullptr,
                    &wgtflag, &numflag, &ncon, &nparts, tpwgts.data(), ubvec.data(),
                    &itr, options, &edgecut, part.data(), &comm);
            }
        }
        const double dt = MPI_Wtime() - t0;

        long changed = 0, gChanged = 0;
        for (int i = 0; i < myN; ++i) if (part[i] != cur.part[i]) ++changed;
        MPI_Allreduce(&changed, &gChanged, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
        // balance of the result in vertex weight
        std::vector<double> lw(nparts, 0.0), gw(nparts, 0.0);
        for (int i = 0; i < myN; ++i)
            if (part[i] >= 0 && part[i] < nparts) lw[part[i]] += double(cur.vwgt[i]);
        MPI_Allreduce(lw.data(), gw.data(), nparts, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
        double mx = 0, sum = 0;
        for (int r = 0; r < nparts; ++r) { mx = std::max(mx, gw[r]); sum += gw[r]; }
        if (rank == 0)
        {
            std::printf("call %ld wall %.3f s edgecut %d changed %ld balance %.4f\n",
                        call, dt, int(edgecut), gChanged,
                        sum > 0 ? mx*nparts/sum : 0.0);
            std::fflush(stdout);
        }
        prevOut = part;
    }

    if (rank == 0) { std::printf("parmetis_replay: done\n"); std::fflush(stdout); }
    MPI_Finalize();
    return 0;
}
