#!/usr/bin/env python3
# §45 P2 判定：a1（事件 2 干预）vs d4（自然 ParMETIS），同节点 m4cl0704
# 用法：python3 - <B>/a1 <B>/d4   （B = 500wcell case 目录）
import os
import struct
import sys


def rankwork(rundir, win):
    p = os.path.join(rundir, "cellCost", win, "rankwork_r0.dat")
    rows = {}
    for ln in open(p).read().splitlines()[1:]:
        t = ln.split()
        if len(t) == 7 and t[0].startswith("r"):
            rows[int(t[0][1:])] = tuple(float(x) for x in t[1:])
    return rows  # r -> (work, wait, Np, SN2, CC, Qw)


def psum(rundir, win):
    tot = 0.0
    for r in range(24):
        f = os.path.join(rundir, "cellCost", win, "r%d.P.f64" % r)
        tot += sum(struct.unpack("<%dd" % (os.path.getsize(f) // 8), open(f, "rb").read()))
    return tot


def qsum(rundir, win):
    tot = 0.0
    for r in range(24):
        f = os.path.join(rundir, "cellCost", win, "r%d.Qs.bin" % r)
        d = open(f, "rb").read()
        tot += sum(q for _, q in struct.iter_unpack("<id", d))
    return tot


a1, d4 = sys.argv[1], sys.argv[2]

print("== 1) 确定性校验：cA2 w0 vs cB2b w0（fork 后干预前，应一致）")
for name, fn in [("P", psum), ("Q", qsum)]:
    va, vd = fn(a1, "w0"), fn(d4, "w0")
    rel = abs(va - vd) / max(abs(vd), 1.0)
    print("   %s: a1=%.6g d4=%.6g rel=%.4f%%" % (name, va, vd, 100 * rel))
wa, wd = rankwork(a1, "w0"), rankwork(d4, "w0")
dn = max(abs(wa[r][2] - wd[r][2]) / max(wd[r][2], 1.0) for r in wd)
print("   max |dNp|/Np per rank = %.4f%%" % (100 * dn))
traj_ok = dn < 0.002

print("== 2) 因果检验：cA2 w1（干预后窗口）vs cB2b w1（自然窗口）")
w2a, w2d = rankwork(a1, "w1"), rankwork(d4, "w1")
for r in sorted(w2a):
    wa_, wd_ = w2a[r], w2d[r]
    print("   r%-2d work a1=%7.2f d4=%7.2f d=%+7.2f | Np a1=%9.0f d4=%9.0f"
          % (r, wa_[0], wd_[0], wa_[0] - wd_[0], wa_[2], wd_[2]))
mx_a = max(v[0] for v in w2a.values()); mx_d = max(v[0] for v in w2d.values())
mn_a = min(v[0] for v in w2a.values()); mn_d = min(v[0] for v in w2d.values())
print("   max work: a1=%.2f d4=%.2f | max/min: a1=%.3f d4=%.3f"
      % (mx_a, mx_d, mx_a / mn_a, mx_d / mn_d))
hot_pred = 52.25
d_r7 = w2a[7][0] - w2d[7][0]
print("== 3) 判定")
print("   r7 变化 = %+.2f s（预测干预迁移 ~12s；d4 自然重分区后 r7=%.2f）"
      % (d_r7, w2d[7][0]))
print("   轨迹校验: %s | max/min a1=%.3f vs d4=%.3f | a1 max work %.2f vs d4 %.2f"
      % ("OK" if traj_ok else "FAIL", mx_a / mn_a, mx_d / mn_d, mx_a, mx_d))
