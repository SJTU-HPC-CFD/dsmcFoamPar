#!/usr/bin/env python3
"""offload_parse_probe.py — dlb_offload.md P0/P1 探针日志解析

用法: python3 offload_parse_probe.py LOG1.out [LOG2.out ...] -o outdir

从 dsmcFoam+ stdout 中提取 OFFPROBE / OFFPROBEMIG 行，输出:
  probe.csv    step,rank,mv0,mv1,mig0,occ1,coll1,post1,step1 [+ observe 列]
  probeMig.csv step,r,m0,prep1,sx1,m1,sent,recv,sentB,recvB
  derived.csv  step,rank,moveDur,migWait,migDur,stepWallDelta,...
汇总 stdout: per-step gate(max stepWallDelta)、move max、安全工作占比等。
"""
import argparse
import csv
import re
import sys
from collections import defaultdict

PROBE_RE = re.compile(
    r"OFFPROBE s=(\d+) r=(\d+) mv0=([-\d.e+]+) mv1=([-\d.e+]+) "
    r"mig0=([-\d.e+]+) occ1=([-\d.e+]+) coll1=([-\d.e+]+) "
    r"post1=([-\d.e+]+) step1=([-\d.e+]+)"
    r"(?: safeP=(\d+) safeT=(\d+) safeB=(\d+) maxU=([-\d.e+]+) "
    r"bytes=(\d+) bP=([\d,]*) bT=([\d,]*) bB=([\d,]*)?)?")
MIG_RE = re.compile(
    r"OFFPROBEMIG s=(\d+) r=(\d+) m0=([-\d.e+]+) prep1=([-\d.e+]+) "
    r"sx1=([-\d.e+]+) m1=([-\d.e+]+) sent=(\d+) recv=(\d+) "
    r"sentB=(\d+) recvB=(\d+)")


def parse_buckets(s):
    if not s:
        return []
    return [int(x) for x in s.strip(",").split(",") if x != ""]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("logs", nargs="+")
    ap.add_argument("-o", "--outdir", default="probe_csv")
    args = ap.parse_args()

    probe_rows = []
    mig_rows = []
    for path in args.logs:
        with open(path, errors="replace") as f:
            for line in f:
                m = PROBE_RE.search(line)
                if m:
                    (s, r, mv0, mv1, mig0, occ1, coll1, post1, step1,
                     safeP, safeT, safeB, maxU, nbytes,
                     bp, bt, bb) = m.groups()
                    row = dict(src=path.split("/")[-1], step=int(s),
                               rank=int(r), mv0=float(mv0), mv1=float(mv1),
                               mig0=float(mig0), occ1=float(occ1),
                               coll1=float(coll1), post1=float(post1),
                               step1=float(step1))
                    if safeP is not None:
                        row.update(safeP=int(safeP), safeT=int(safeT),
                                   safeB=int(safeB), maxU=float(maxU),
                                   bytes=int(nbytes),
                                   bP="|".join(parse_buckets(bp)),
                                   bT="|".join(parse_buckets(bt)),
                                   bB="|".join(parse_buckets(bb)))
                    probe_rows.append(row)
                    continue
                m = MIG_RE.search(line)
                if m:
                    s, r, m0, prep1, sx1, m1, sent, recv, sentB, recvB = \
                        m.groups()
                    mig_rows.append(dict(src=path.split("/")[-1],
                                         step=int(s), rank=int(r),
                                         m0=float(m0), prep1=float(prep1),
                                         sx1=float(sx1), m1=float(m1),
                                         sent=int(sent), recv=int(recv),
                                         sentB=int(sentB), recvB=int(recvB)))

    probe_rows.sort(key=lambda x: (x["step"], x["rank"]))
    mig_rows.sort(key=lambda x: (x["step"], x["rank"]))

    # 派生量
    # stepWallDelta: 同 rank 相邻 step1 差
    last_step1 = {}
    for row in probe_rows:
        key = row["rank"]
        prev = last_step1.get(key)
        row["moveDur"] = (row["mv1"] - row["mv0"]
                          if row["mv0"] >= 0 and row["mv1"] >= 0 else "")
        row["stepWallDelta"] = (row["step1"] - prev
                                if prev is not None else "")
        last_step1[key] = row["step1"]

    import os
    os.makedirs(args.outdir, exist_ok=True)
    if probe_rows:
        cols = (["src", "step", "rank", "mv0", "mv1", "mig0", "occ1",
                 "coll1", "post1", "step1", "moveDur", "stepWallDelta",
                 "safeP", "safeT", "safeB", "maxU", "bytes", "bP", "bT",
                 "bB"] if "safeP" in probe_rows[0]
                else ["src", "step", "rank", "mv0", "mv1", "mig0", "occ1",
                      "coll1", "post1", "step1", "moveDur",
                      "stepWallDelta"])
        with open(f"{args.outdir}/probe.csv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore")
            w.writeheader()
            w.writerows(probe_rows)
    if mig_rows:
        with open(f"{args.outdir}/probeMig.csv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(mig_rows[0].keys()))
            w.writeheader()
            w.writerows(mig_rows)

    # 汇总
    if probe_rows:
        by_step = defaultdict(list)
        for row in probe_rows:
            if row["stepWallDelta"] != "":
                by_step[row["step"]].append(row["stepWallDelta"])
            if row["moveDur"] != "":
                by_step[("move", row["step"])].append(row["moveDur"])
        walls = {s: max(v) for s, v in by_step.items()
                 if not isinstance(s, tuple)}
        moves = {s[1]: max(v) for s, v in by_step.items()
                 if isinstance(s, tuple) and s[0] == "move"}
        nsteps = len(walls)
        if nsteps:
            wall_med = sorted(walls.values())[nsteps // 2]
            move_med = (sorted(moves.values())[len(moves) // 2]
                        if moves else 0.0)
            print(f"# steps={nsteps} stepGate(median of per-step max "
                  f"wallDelta)={wall_med:.4f}s moveMax(median)={move_med:.4f}s")
            # 后半段稳态（避开首 DLB 瞬态）
            tail = sorted(s for s in walls if s > nsteps * 0.6)
            if tail:
                tw = [walls[s] for s in tail]
                tm = [moves.get(s, 0.0) for s in tail]
                print(f"# tail(>60%): gateMed={sorted(tw)[len(tw)//2]:.4f} "
                      f"moveMed={sorted(tm)[len(tm)//2]:.4f} "
                      f"gateMax={max(tw):.4f}")
    if mig_rows:
        sx = defaultdict(list)
        for row in mig_rows:
            sx[row["rank"]].append(row["sx1"] - row["prep1"])
        if sx:
            tot = {r: sum(v) for r, v in sx.items()}
            rmax = max(tot, key=tot.get)
            print(f"# sizeX total: rank {rmax} = {tot[rmax]:.2f}s "
                  f"(per-step med {sorted(sx[rmax])[len(sx[rmax])//2]:.4f}s)")


if __name__ == "__main__":
    sys.exit(main())
