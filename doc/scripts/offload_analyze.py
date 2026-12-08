#!/usr/bin/env python3
"""offload_analyze.py — dlb_offload.md P0/P1 结果分析

用法: python3 offload_analyze.py RUNDIR1 [RUNDIR2 ...] [-b BENCHCSV] [-o OUTMD]

对每个 run 目录（含 *.out 与 offloadProbe-r*.csv）：
  1. 正确性门: End main / Total energy / stuck / 粒子数 / fatal 扫描
  2. total_loop max / full evolve max（探针开销 A/B 用）
  3. 反事实 gate 上界（dlb_offload.md §1 模型）:
       donor = argmax_r moveDur(s); helper = argmin_r stepWallDelta(s)
       x     = moveDur(d) * safeT_d / T_d          (T 分桶和 = 总 track 调用)
       H     = 微基准拟合 pack+post+unpack+wait(bytes)
       gate_new = max( moveDur_d - x + H, wall_h + x, max_others wall )
  4. 安全子集覆盖 donor move 时间比例（P1 报告要求）
"""
import argparse
import csv
import glob
import os
import re
import sys
from collections import defaultdict

TOTAL_RE = re.compile(r"total_loop max \[s\]\s+=\s+([\d.eE+-]+)")
EVOLVE_RE = re.compile(r"full evolve max \[s\]\s+=\s+([\d.eE+-]+)")
ENERGY_RE = re.compile(r"Total energy\s+=\s+([\d.eE+-]+)")
STUCK_RE = re.compile(r"stuck particles\s*=\s*(\d+)", re.I)


def parse_summary(path):
    out = {"totalLoop": None, "evolveMax": None, "energy": [],
           "stuck": None, "endMain": False, "fatal": False}
    try:
        with open(path, errors="replace") as f:
            for line in f:
                m = TOTAL_RE.search(line)
                if m:
                    out["totalLoop"] = float(m.group(1))
                m = EVOLVE_RE.search(line)
                if m:
                    out["evolveMax"] = float(m.group(1))
                for e in ENERGY_RE.finditer(line):
                    out["energy"].append(float(e.group(1)))
                m = STUCK_RE.search(line)
                if m:
                    out["stuck"] = int(m.group(1))
                if "End main" in line:
                    out["endMain"] = True
                if "FOAM FATAL" in line or "segmentation" in line.lower():
                    out["fatal"] = True
    except OSError:
        pass
    return out


def load_probe_csvs(rundir):
    """返回 per-step: {step: {rank: row}}；row 含 moveDur/stepWall/safeT/T/
    ownWork (= wall − sizeX 等待) 等"""
    by_step = defaultdict(dict)
    for path in sorted(glob.glob(os.path.join(rundir, "offloadProbe-r*.csv"))):
        rank = int(re.search(r"-r(\d+)\.csv$", path).group(1))
        with open(path) as f:
            rd = csv.DictReader(f)
            observe = "safeP" in (rd.fieldnames or [])
            prev1 = None
            for row in rd:
                s = int(row["step"])
                mv0, mv1 = float(row["mv0"]), float(row["mv1"])
                step1 = float(row["step1"])
                wall = (step1 - prev1) if prev1 is not None else None
                size_x = (float(row["migSx1"]) - float(row["migPrep1"])
                          if float(row["migSx1"]) >= 0 else 0.0)
                if observe:
                    bT = [int(row[f"bT{b}"]) for b in range(12)]
                    safeT = int(row["safeT"])
                    safeP = int(row["safeP"])
                    P = sum(int(row[f"bP{b}"]) for b in range(12))
                    nbytes = int(row["bytes"])
                else:
                    bT, safeT, safeP, P, nbytes = [], 0, 0, 0, 0
                r = {
                    "moveDur": mv1 - mv0,
                    "wall": wall,
                    "sizeX": size_x,
                    "own": (wall - size_x) if wall is not None else None,
                    "safeT": safeT,
                    "T": sum(bT),
                    "safeP": safeP,
                    "P": P,
                    "bytes": nbytes,
                }
                by_step[s][rank] = r
                prev1 = step1
    return by_step


def load_bench(path):
    """返回 [(bytes, overheadS)] —— overhead = pack+post+unpack+max(waitAfter,0)"""
    rows = []
    with open(path) as f:
        for line in f:
            if line.startswith("#") or line.startswith("peer,"):
                continue
            p = line.strip().split(",")
            if len(p) < 13:
                continue
            nbytes = int(p[4])
            pack, post, spin, wait, unp = (float(p[7]), float(p[8]),
                                           float(p[9]), float(p[10]),
                                           float(p[11]))
            rows.append((nbytes, pack + post + unp + max(wait, 0.0)))
    return rows


def bench_H(bytes_, bench):
    """保守取不超过该字节的同量级最大 overhead"""
    if not bench:
        return 0.0
    cand = [o for (b, o) in bench if b <= max(bytes_, 1000)]
    if not cand:
        cand = [o for (_, o) in bench]
    # 同量级：取 bytes 恰好 <= 目标的最大组
    return max(cand)


def analyze_rundir(rundir, bench, args):
    outs = sorted(glob.glob(os.path.join(rundir, "*.out")))
    if not outs:
        return None
    summ = parse_summary(outs[-1])
    by_step = load_probe_csvs(rundir)

    nsteps = len(by_step)
    # 三档反事实上界（稳态 tail 口径）:
    #  v1pair  : 单 donor/helper 对、最优转移量、安全占比与 helper 窗口受限
    #  ideal   : 全部 move 完全平摊（无安全/字节/配对约束的绝对上界）
    #  safeAdj : ideal 的每 donor 超额部分乘以该 rank 安全占比
    v1_imps, ideal_imps, safe_imps = [], [], []
    safe_shares = []
    helper_windows = []
    barrier_res = []
    for s, ranks in sorted(by_step.items()):
        if s < nsteps * 0.6:
            continue
        walls = {r: v["wall"] for r, v in ranks.items() if v["wall"]}
        owns = {r: v["own"] for r, v in ranks.items() if v["own"]}
        moves = {r: v["moveDur"] for r, v in ranks.items()}
        if len(walls) < 2 or any(o is None for o in owns.values()):
            continue
        gate = max(walls.values())
        barrier = gate - max(owns.values())
        barrier_res.append(barrier)
        d = max(owns, key=owns.get)
        h = min(owns, key=owns.get)
        Td = ranks[d]["T"]
        safe_shares.append(ranks[d]["safeT"] / Td if Td > 0 else 0.0)
        x_max = moves[d] * (ranks[d]["safeT"] / Td) if Td > 0 else 0.0
        second = sorted(owns.values())[-2]
        helper_win = gate - owns[h]
        helper_windows.append(helper_win)
        # v1: x* = min(x_max, (own_d - max(second, own_h))/2, helper_win)
        if owns[d] > max(second, owns[h]):
            x1 = min(x_max, (owns[d] - max(second, owns[h])) / 2.0,
                     max(helper_win, 0.0))
        else:
            x1 = 0.0
        gn = max(owns[d] - x1, second, owns[h] + x1) + barrier
        v1_imps.append((gate - gn) / gate)
        # ideal: move 全平摊
        mm = sum(moves.values()) / len(moves)
        own_bal = sorted(o - m + mm for o, m in
                         zip(owns.values(), moves.values()))
        ideal_imps.append((gate - (own_bal[-1] + barrier)) / gate)
        # safeAdj: 超额 move 中只有安全份额可移
        excess = {r: max(0.0, m - mm) for r, m in moves.items()}
        mov = {r: excess[r] * (ranks[r]["safeT"] / ranks[r]["T"]
                               if ranks[r]["T"] > 0 else 0.0)
               for r in owns}
        own_sa = sorted(owns[r] - mov[r] for r in owns)
        safe_imps.append((gate - (own_sa[-1] + barrier)) / gate)

    med = lambda v: sorted(v)[len(v) // 2] if v else 0.0
    res = {
        "rundir": rundir,
        "summary": summ,
        "nsteps": nsteps,
        "nRanks": max((len(r) for r in by_step.values()), default=0),
        "v1Imp": med(v1_imps),
        "idealImp": med(ideal_imps),
        "safeImp": med(safe_imps),
        "safeShare": med(safe_shares),
        "helperWin": med(helper_windows),
        "barrier": med(barrier_res),
        "gateOld": {}, "gateNew": {},
    }
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("rundirs", nargs="+")
    ap.add_argument("-b", "--bench", default="")
    ap.add_argument("-o", "--out", default="")
    args = ap.parse_args()
    bench = load_bench(args.bench) if args.bench else []

    lines = ["# dlb_offload P0/P1 分析", ""]
    for rd in args.rundirs:
        res = analyze_rundir(rd, bench, args)
        if res is None:
            lines.append(f"## {rd}: 无 .out")
            continue
        s = res["summary"]
        lines.append(f"## {os.path.basename(rd.rstrip('/'))}")
        lines.append(f"- 正确性: End main={s['endMain']} fatal={s['fatal']} "
                     f"stuck={s['stuck']} E={s['energy'][-1] if s['energy'] else '?'}")
        lines.append(f"- total_loop max={s['totalLoop']} evolveMax={s['evolveMax']}")
        lines.append(f"- probe steps={res['nsteps']} ranks={res['nRanks']} "
                     f"barrierResidual={res['barrier']*1000:.0f}ms")
        lines.append(f"- donor 安全工作占比(中位)={res['safeShare']*100:.1f}% "
                     f"helper 窗口(中位)={res['helperWin']:.3f}s")
        lines.append(f"- 反事实 gate 上界(尾段 60% 中位): "
                     f"v1单对={res['v1Imp']*100:.2f}% "
                     f"理想平摊={res['idealImp']*100:.2f}% "
                     f"安全折算={res['safeImp']*100:.2f}%")
        lines.append("")
    text = "\n".join(lines)
    print(text)
    if args.out:
        with open(args.out, "w") as f:
            f.write(text + "\n")


if __name__ == "__main__":
    sys.exit(main())
