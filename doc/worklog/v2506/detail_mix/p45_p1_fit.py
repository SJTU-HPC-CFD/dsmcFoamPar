#!/usr/bin/env python3
# §45 P1 离线可预测性验证（worklog §45.5 的离线部分）
#
# 输入：observe 模式 run 的 cellCost/w*/rankwork_r0.dat（§45 P0 dump，
# 7 列：r work wait Np SN2 CC Qw）。w0 的 work/wait 为 -1（基线未武装），
# 自动跳过。
#
# 模型（每 rank-窗口样本，y = 窗口净工作 [s]）：
#   B0 (k+N 基线):  y ~ a*Np + c
#   B1 (per-cell):  y ~ a*Np + b*SN2 + c*Qw + d
#   B2 (加占用):    y ~ a*Np + b*SN2 + c*Qw + e*CC + f
#
# 协议：leave-one-window-out（LOWO）。每个留出窗口上报告：
#   - 归一化 MAE（对窗口均值工作归一）
#   - 瓶颈命中：argmax(pred) == argmax(true)
# 通过门（§45.5）：B1 留出 MAE <= 0.9 * B0 留出 MAE，且瓶颈命中率更高。
#
# 用法：python3 p45_p1_fit.py <runDir1> [runDir2 ...]
#   每个 runDir 下应有 cellCost/w*/rankwork_r0.dat
import glob
import os
import sys

RUNS = sys.argv[1:] if len(sys.argv) > 1 else []


def load_samples(rundir):
    """返回 [(runTag, winTag, y, feats(dict))]；只收 work>=0 的窗口。"""
    tag = os.path.basename(rundir.rstrip("/"))
    out = []
    for wf in sorted(glob.glob(os.path.join(rundir, "cellCost", "w*", "rankwork_r0.dat"))):
        win = os.path.basename(os.path.dirname(wf))
        rows = []
        with open(wf) as fh:
            for ln in fh:
                t = ln.split()
                if len(t) == 7 and t[0].startswith("r"):
                    rows.append((int(t[0][1:]),
                                 float(t[1]), float(t[2]),
                                 float(t[3]), float(t[4]),
                                 float(t[5]), float(t[6])))
        if not rows or any(r[1] < 0 for r in rows):
            continue  # 首窗基线未武装
        for r in rows:
            out.append((tag, win, r[1],
                        {"Np": r[3], "SN2": r[4], "CC": r[5], "Qw": r[6]}))
    return out


def solve(A, b):
    """高斯消元解 A x = b（小规模）。"""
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


def fit_predict(train, test, feats):
    """在 train 上拟 y ~ [feats..., 1]，返回 test 的预测列表。"""
    k = len(feats)
    A = [[0.0] * (k + 1) for _ in range(k + 1)]
    v = [0.0] * (k + 1)
    for _, _, y, f in train:
        row = [f[c] for c in feats] + [1.0]
        for i in range(k + 1):
            v[i] += row[i] * y
            for j in range(k + 1):
                A[i][j] += row[i] * row[j]
    x = solve(A, v)
    if x is None:
        return None
    return [sum(x[i] * f[c] for i, c in enumerate(feats)) + x[k]
            for _, _, _, f in test]


def mae_norm(pred, test):
    mean_y = sum(y for _, _, y, _ in test) / len(test)
    return sum(abs(p - y) for p, (_, _, y, _) in zip(pred, test)) / (mean_y * len(test))


def bottleneck_hits(pred, test):
    """按窗口分组比较 argmax。返回 (命中, 总窗数)。"""
    bywin = {}
    for p, (_, w, y, _) in zip(pred, test):
        bywin.setdefault(w, ([], []))
        bywin[w][0].append(p)
        bywin[w][1].append(y)
    hit = tot = 0
    for w, (ps, ys) in bywin.items():
        tot += 1
        if max(range(len(ps)), key=lambda i: ps[i]) == \
           max(range(len(ys)), key=lambda i: ys[i]):
            hit += 1
    return hit, tot


def lowo(samples, feats):
    """留一窗口：返回 (平均归一化 MAE, 瓶颈命中率, 窗口数)。"""
    wins = sorted({(t, w) for t, w, _, _ in samples})
    maes, hit, tot = [], 0, 0
    for wt in wins:
        test = [s for s in samples if (s[0], s[1]) == wt]
        train = [s for s in samples if (s[0], s[1]) != wt]
        pred = fit_predict(train, test, feats)
        if pred is None:
            continue
        maes.append(mae_norm(pred, test))
        h, n = bottleneck_hits(pred, test)
        hit += h
        tot += n
    return (sum(maes) / len(maes) if maes else float("nan"),
            hit / tot if tot else float("nan"), len(wins))


def main():
    if not RUNS:
        print("usage: p45_p1_fit.py <runDir> [...]")
        return 1
    samples = []
    for rd in RUNS:
        s = load_samples(rd)
        print("loaded %-12s samples=%d" % (os.path.basename(rd.rstrip('/')), len(s)))
        samples.extend(s)
    if not samples:
        print("no valid window samples (work>=0)")
        return 1
    wins = sorted({(t, w) for t, w, _, _ in samples})
    print("\nsamples=%d ranks/window=24 windows=%d" % (len(samples), len(wins)))
    mean_y = sum(y for _, _, y, _ in samples) / len(samples)
    print("mean work per rank-window = %.4f s" % mean_y)

    print("\n%-6s %-28s %12s %10s %8s" % ("model", "features", "LOWO MAEn", "bnHit", "wins"))
    res = {}
    for name, feats in [
        ("B0", ["Np"]),
        ("B0+", ["Np", "CC"]),
        ("B1", ["Np", "SN2", "Qw"]),
        ("B2", ["Np", "SN2", "Qw", "CC"]),
    ]:
        m, h, nw = lowo(samples, feats)
        res[name] = (m, h)
        print("%-6s %-28s %12.5f %10.2f%% %8d" %
              (name, "+".join(feats), m, 100 * h, nw))

    b0, b1 = res["B0"][0], res["B1"][0]
    hb0, hb1 = res["B0"][1], res["B1"][1]
    print("\nB1 vs B0: MAE improvement = %.1f%% (gate >=10%%)" % (100 * (1 - b1 / b0)))
    print("bottleneck hit: B0=%.1f%% B1=%.1f%%" % (100 * hb0, 100 * hb1))
    gate = (b1 <= 0.9 * b0) and (hb1 >= hb0)
    print("§45.5 gate:", "PASS" if gate else "FAIL")
    return 0


if __name__ == "__main__":
    sys.exit(main())
