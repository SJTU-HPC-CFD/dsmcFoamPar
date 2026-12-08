/*---------------------------------------------------------------------------*\
| offload_bench.c — dlb_offload.md P1 独立微基准（不依赖 OpenFOAM）
|
| 测量 move-offload 任务/结果包的环节耗时（P1 §5 微基准要求）：
|   pack    : N 个 TransferData 尺寸(160B)记录的紧凑打包（memcpy）
|   post    : MPI_Isend/Irecv 张贴（非阻塞，8-chunk 或整包）
|   spin    : OMP busy loop 模拟本地 move（默认 8 线程）
|             modeA = spin 期间不轮询（MPI 自行推进）
|             modeB = 主线程每 ~100us 轮询 MPI_Test（分块 move 模拟）
|   arrive  : 自 post 起 recv 全部完成时刻（-1 = spin 结束仍未完成）
|   waitAfter: spin 结束后 MPI_Waitall 的剩余等待
|   unpack  : 接收缓冲解包 + 逐 chunk malloc/copy/free
|
| 尺寸 1k/10k/100k/500k 记录；整包与 8-chunk；同节点对 (0,1) 与跨节点对
| (0,ppn)；各 3 次重复取中位。输出 CSV 到 stdout。
| 编译: mpiicx -qopenmp -O2 -o offload_bench offload_bench.c
| 运行: mpirun -n 48 -ppn 24 ./offload_bench > bench.csv
\*---------------------------------------------------------------------------*/
#include <mpi.h>
#include <omp.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define TD_SIZE 160
#define SPIN_MS 12
#define REPS 3

static double now_s(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + 1e-9*ts.tv_nsec;
}

static double med3(double a, double b, double c)
{
    const double mx = a > b ? (a > c ? a : c) : (b > c ? b : c);
    const double mn = a < b ? (a < c ? a : c) : (b < c ? b : c);
    return a + b + c - mx - mn;
}

static void busy_spin_ms(double ms)
{
    const double tEnd = now_s() + ms*1e-3;
    #pragma omp parallel
    {
        volatile double a = (double)(omp_get_thread_num() + 1);
        while (now_s() < tEnd)
        {
            for (int i = 0; i < 20000; ++i)
            {
                a = a*1.0000001 + 0.5;
            }
        }
    }
}

static void fill_src(unsigned char* src, size_t n)
{
    for (size_t i = 0; i < n; ++i)
    {
        src[i] = (unsigned char)(i*7 + i/251);
    }
}

/* 参与方执行一次测量；out = {pack, post, spin, waitAfter, unpack} */
static void one_measure
(
    int peer,
    int nchunks,
    size_t nparcels,
    int pollDuringSpin,
    const unsigned char* src,
    unsigned char* sbuf,
    unsigned char* rbuf,
    unsigned char* dbuf,
    double out[5],
    double* arrive
)
{
    const size_t msgBytes = nparcels*TD_SIZE;
    const size_t chunkBytes = msgBytes/(size_t)nchunks;
    MPI_Request sreq[8], rreq[8];
    const int tagBase = 700;

    const double tPack0 = now_s();
    for (int c = 0; c < nchunks; ++c)
    {
        memcpy(sbuf + (size_t)c*chunkBytes, src + (size_t)c*chunkBytes,
               chunkBytes);
    }
    out[0] = now_s() - tPack0;

    /* 注意：barrier 只在主循环每 rep 一次（全体 rank），此处不加，
       否则非参与方 barrier 计数不匹配会死锁 */
    const double tPost0 = now_s();
    for (int c = 0; c < nchunks; ++c)
    {
        MPI_Irecv(rbuf + (size_t)c*chunkBytes, (int)chunkBytes,
                  MPI_UNSIGNED_CHAR, peer, tagBase + c, MPI_COMM_WORLD,
                  &rreq[c]);
        MPI_Isend(sbuf + (size_t)c*chunkBytes, (int)chunkBytes,
                  MPI_UNSIGNED_CHAR, peer, tagBase + c, MPI_COMM_WORLD,
                  &sreq[c]);
    }
    out[1] = now_s() - tPost0;

    /* 到达时刻按"自 post 起"计；spin 时长计入 out[2] */
    const double tSpin0 = now_s();
    *arrive = -1.0;
    if (pollDuringSpin)
    {
        int done = 0;
        while (now_s() - tSpin0 < SPIN_MS*1e-3)
        {
            busy_spin_ms(0.1);
            MPI_Testall(nchunks, rreq, &done, MPI_STATUSES_IGNORE);
            if (done)
            {
                *arrive = now_s() - tPost0;
                break;
            }
        }
        if (!done)
        {
            busy_spin_ms(SPIN_MS*1e-3 - (now_s() - tSpin0));
        }
    }
    else
    {
        busy_spin_ms(SPIN_MS);
        int done = 0;
        MPI_Testall(nchunks, rreq, &done, MPI_STATUSES_IGNORE);
        if (done)
        {
            *arrive = now_s() - tPost0;
        }
    }
    out[2] = now_s() - tSpin0;

    const double tWait0 = now_s();
    MPI_Waitall(nchunks, rreq, MPI_STATUSES_IGNORE);
    out[3] = now_s() - tWait0;
    MPI_Waitall(nchunks, sreq, MPI_STATUSES_IGNORE);

    const double tUnpack0 = now_s();
    for (int c = 0; c < nchunks; ++c)
    {
        unsigned char* tmp = (unsigned char*)malloc(chunkBytes);
        memcpy(tmp, rbuf + (size_t)c*chunkBytes, chunkBytes);
        memcpy(dbuf + (size_t)c*chunkBytes, tmp, chunkBytes);
        free(tmp);
    }
    out[4] = now_s() - tUnpack0;
}

int main(int argc, char** argv)
{
    MPI_Init(&argc, &argv);
    int nrank = 0, rank = 0;
    MPI_Comm_size(MPI_COMM_WORLD, &nrank);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    char host[256];
    int hostlen = 0;
    MPI_Get_processor_name(host, &hostlen);
    host[hostlen] = 0;
    char (*hosts)[256] = (char(*)[256])malloc((size_t)nrank*256);
    MPI_Allgather(host, 256, MPI_CHAR, hosts, 256, MPI_CHAR, MPI_COMM_WORLD);
    int ppn = 0;
    for (int r = 0; r < nrank; ++r)
    {
        if (strcmp(hosts[r], hosts[0]) == 0)
        {
            ++ppn;
        }
    }

    const size_t sizes[4] = {1000, 10000, 100000, 500000};
    const int nSizes = 4;
    const int chunkModes[2] = {1, 8};

    /* pair 对列表：{0,1} 同节点期望，{0,ppn} 跨节点期望 */
    int peers[2];
    int nPeers = 0;
    if (nrank > 1)
    {
        peers[nPeers++] = 1;
    }
    if (ppn < nrank && ppn > 1)
    {
        peers[nPeers++] = ppn;
    }

    /* 全部 barrier 计数 = Σ pair × sizes × chunkModes × modes × REPS */
    long totalBarriers = 0;
    for (int p = 0; p < nPeers; ++p)
    {
        totalBarriers +=
            (long)nSizes*2*2*REPS;
    }

    const size_t maxParcels = 500000;
    const size_t bufBytes = maxParcels*TD_SIZE;
    unsigned char* src = (unsigned char*)malloc(bufBytes);
    unsigned char* sbuf = (unsigned char*)malloc(bufBytes);
    unsigned char* rbuf = (unsigned char*)malloc(bufBytes);
    unsigned char* dbuf = (unsigned char*)malloc(bufBytes);
    fill_src(src, bufBytes);

    if (rank == 0)
    {
        printf("# offload_bench nrank=%d ppn0=%d spinMs=%d tdSize=%d "
               "ompThreads=%d\n",
               nrank, ppn, SPIN_MS, TD_SIZE, omp_get_max_threads());
        printf("peer,pairKind,sameNode,nparcels,bytes,chunks,poll,"
               "packS,postS,spinS,waitAfterS,unpackS,arriveS\n");
        fflush(stdout);
    }

    long barrierCount = 0;
    for (int p = 0; p < nPeers; ++p)
    {
        const int peer = peers[p];
        const int sameNode = strcmp(hosts[0], hosts[peer]) == 0;
        const int participant = (rank == 0 || rank == peer);
        /* 关键：两个参与方的对端不同——rank0 对 peer，peer 对 rank0。
           若两方都用同一个 peer 值会出现自发自收而永远等不到对方。 */
        const int peerForMe = (rank == 0) ? peer : 0;

        for (int mi = 0; mi < nSizes; ++mi)
        {
            for (int cm = 0; cm < 2; ++cm)
            {
                const int nchunks = chunkModes[cm];
                for (int poll = 0; poll <= 1; ++poll)
                {
                    double packS[REPS], postS[REPS], spinS[REPS];
                    double waitS[REPS], unpS[REPS], arrS[REPS];
                    for (int r = 0; r < REPS; ++r)
                    {
                        double o[5];
                        double arr = -1.0;
                        if (participant)
                        {
                            one_measure(peerForMe, nchunks, sizes[mi], poll,
                                        src, sbuf, rbuf, dbuf, o, &arr);
                        }
                        MPI_Barrier(MPI_COMM_WORLD);
                        ++barrierCount;
                        packS[r] = o[0]; postS[r] = o[1]; spinS[r] = o[2];
                        waitS[r] = o[3]; unpS[r] = o[4]; arrS[r] = arr;
                    }
                    if (rank == 0)
                    {
                        printf("%d,%d,%d,%zu,%zu,%d,%d,%.6f,%.6f,%.6f,"
                               "%.6f,%.6f,%.6f\n",
                               peer, p, sameNode, sizes[mi],
                               sizes[mi]*TD_SIZE, nchunks, poll,
                               med3(packS[0], packS[1], packS[2]),
                               med3(postS[0], postS[1], postS[2]),
                               med3(spinS[0], spinS[1], spinS[2]),
                               med3(waitS[0], waitS[1], waitS[2]),
                               med3(unpS[0], unpS[1], unpS[2]),
                               med3(arrS[0], arrS[1], arrS[2]));
                        fflush(stdout);
                    }
                }
            }
        }
    }
    (void)totalBarriers;   /* barrier 全部在循环内成对发生 */
    (void)barrierCount;

    free(src); free(sbuf); free(rbuf); free(dbuf); free(hosts);
    MPI_Finalize();
    return 0;
}
