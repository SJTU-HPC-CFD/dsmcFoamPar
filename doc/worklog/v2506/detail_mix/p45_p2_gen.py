#!/usr/bin/env python3
# §45 P2: 受控迁移干预文件生成器
# 输入：数据臂 run 目录（拟合系数）+ 干预状态 dump（w1）+ 目标迁移量
# 输出：owner 覆盖文件（"cellIdx owner" 两列）+ 预测 Δwork 报告
#
# 用法：python3 p45_p2_gen.py <dumpDir> <fitRun1> <fitRun2> ... <outFile>
#   <dumpDir> = 干预状态（如 .../d4/cellCost/w1），hot/cold 由其 rankwork 定
#   拟合系数用全部窗口（无留出），特征集 B1: Np + SN2 + Qw
import glob
import os
import struct
import sys

BASEN = 242602          # 5822470 / 24（尾 rank 吸收余数）
NRANK = 24
TARGET_SHIFT = 30.0     # 目标迁移预测功 [s]
MAXCELLS = 600000


def load_samples(rundir):
    out = []
    for wf in sorted(glob.glob(os.path.join(rundir, "cellCost", "w*", "rankwork_r0.dat"))):
        rows = []
        with open(wf) as fh:
            for ln in fh:
                t = ln.split()
                if len(t) == 7 and t[0].startswith("r"):
                    rows.append((int(t[0][1:]), float(t[1]), float(t[2]),
                                 float(t[3]), float(t[4]), float(t[5]), float(t[6])))
        if not rows or any(r[1] < 0 for r in rows):
            continue
        for r in rows:
            out.append((r[1], {"Np": r[3], "SN2": r[4], "CC": r[5], "Qw": r[6]}))
    return out


def solve(A, b):
    n = len(b)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(M[r][col]))
        if abs(M[piv][col]) < 1e-30:
            return None
        M[col], M[piv] = M[piv], M[col]
        for r in range(n):
            if r != col and abs(M[r][col]) > 0:
                f = M[r][col] / M[col][col]
                for k in range(col, n + 1):
                    M[r][k] -= f * M[col][k]
    return [M[i][n] / M[i][i] for i in range(n)]


def fit(samples, feats):
    k = len(feats)
    A = [[0.0] * (k + 1) for _ in range(k + 1)]
    v = [0.0] * (k + 1)
    for y, f in samples:
        row = [f[c] for c in feats] + [1.0]
        for i in range(k + 1):
            v[i] += row[i] * y
            for j in range(k + 1):
                A[i][j] += row[i] * row[j]
    return solve(A, v)


def main():
    dumpdir, outpath = sys.argv[1], sys.argv[-1]
    fitruns = sys.argv[2:-1]
    samples = []
    for rd in fitruns:
        s = load_samples(rd)
        print("fit data %-12s windows-samples=%d" % (os.path.basename(rd.rstrip('/')), len(s)))
        samples.extend(s)
    x = fit(samples, ["Np", "SN2", "Qw"])
    a, b, c, d = x
    print("B1 coefficients (m4cl all-window): work = %.3e*Np + %.3e*SN2 + %.3e*Qw + %.3f"
          % (a, b, c, d))

    # 干预状态：hot/cold rank
    w = [l.split() for l in open(os.path.join(dumpdir, "rankwork_r0.dat")).read().splitlines()[1:] if l.strip()]
    rows = [(int(r[0][1:]), float(r[1]), float(r[3]), float(r[4]), float(r[6])) for r in w]
    hot = max(rows, key=lambda r: r[2])  # w0 work=-1：按 Np 选热
    cold = min(rows, key=lambda r: r[2])
    print("hot r%d work=%.2f  cold r%d work=%.2f  gap=%.2f  target shift=%.1f s"
          % (hot[0], hot[1], cold[0], cold[1], hot[1] - cold[1], TARGET_SHIFT))

    # r7 拥有 cell 的 (cell, Q) + P 查表
    qf = os.path.join(dumpdir, "r%d.Qs.bin" % hot[0])
    data = open(qf, "rb").read()
    pairs = list(struct.iter_unpack("<id", data))
    print("hot rank owned cells with Q: %d" % len(pairs))

    _pcache = {}

    def p_of(cell):
        sl = cell // BASEN
        if sl >= NRANK - 1:
            sl = NRANK - 1
        pos = cell - sl * BASEN
        if sl not in _pcache:
            with open(os.path.join(dumpdir, "r%d.P.f64" % sl), "rb") as fh:
                _pcache[sl] = fh.read()
        return struct.unpack_from("<d", _pcache[sl], pos * 8)[0]

    scored = []
    for cell, q in pairs:
        n = p_of(cell)
        cost = a * n + b * n * n + c * q
        scored.append((cost, cell, n, q))
    scored.sort(key=lambda t: -t[0])

    moved = []
    acc = 0.0
    for cost, cell, n, q in scored:
        if acc >= TARGET_SHIFT or len(moved) >= MAXCELLS:
            break
        moved.append((cell, n, q, cost))
        acc += cost
    dNp = sum(m[1] for m in moved)
    dSN2 = sum(m[1] * m[1] for m in moved)
    dQw = sum(m[2] for m in moved)
    print("moved %d cells: predicted shift = %.2f s (dNp=%.3g dSN2=%.3g dQw=%.3g)"
          % (len(moved), acc, dNp, dSN2, dQw))
    print("predicted: hot r%d %.2f -> %.2f   cold r%d %.2f -> %.2f"
          % (hot[0], hot[1], hot[1] - acc, cold[0], cold[1], cold[1] + acc))
    newmax = max(r[1] for r in rows if r[0] != hot[0])
    print("predicted new max/min = %.3f (was %.3f)"
          % (newmax / (cold[1] + acc), hot[1] / cold[1]))

    with open(outpath, "w") as fh:
        for cell, n, q, cost in moved:
            fh.write("%d %d\n" % (cell, cold[0]))
    print("written:", outpath)


if __name__ == "__main__":
    main()
