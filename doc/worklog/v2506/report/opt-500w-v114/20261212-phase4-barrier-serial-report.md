# opt-500w-v114 Phase 4 去冗余同步、全复制串行与高线程扩展实测

2026-12-12 · `bjm8 amd_9755-m83` · run `phase4-p1-bjm8-01` · [冻结计划 v1.0-frozen](../../plan/opt-500w-v114/20261212-phase4-barrier-serial-opt.md) · [前序 P0 报告](20261212-phase4-p0-slots-mpi-report.md)

**本轮正式通过三个同作业计时配对。** 8×64 的 N1 用时 271 → 260 s（−4.06%）。16×32 的 PkgA、PkgAll 分别用时 247 → 224 s（−9.31%）和 247 → 220 s（−10.93%）。16×32 的 PD-next 以 227 s 通过诊断臂门禁，排除于干净计时排名。

十个求解臂的求解退出码均为 0，500/500 帧 `stuck=0`。两档都实现每机 0–255 独立绑核全覆盖，`solver.stdout` 零绑核记录混入。所有物理量严格低于冻结限值，开项逐 rank 命中、关项零命中。原比较器与独立复核均判定 6 臂通过、4 臂内存失败。8×64 的 PkgA、PkgAll、PD-next 最大同机峰值分别为 IFB 的 106.54%、108.40%、106.36%，16×32 的 N1 为 107.30%，都超过 105%。两份求解作业的 Slurm 状态均为 `FAILED`，退出 `1:0`。

| 主张 ID | plan 版本 | 基线 run vs 候选 run | 原始证据/表 | 结论 |
|---|---|---|---|---|
| P4-P1-01 | v1.0-frozen | 6508603 · 8×64 IFB → N1 | [summary](evidence/bjm8-p4-p1-summary.csv)、[memory](evidence/bjm8-p4-p1-memory.csv) | 正式通过，271 → 260 s（−4.06%） |
| P4-P1-02 | v1.0-frozen | 6508604 · 16×32 IFB → PkgA | [summary](evidence/bjm8-p4-p1-summary.csv)、[memory](evidence/bjm8-p4-p1-memory.csv) | 正式通过，247 → 224 s（−9.31%） |
| P4-P1-03 | v1.0-frozen | 6508604 · 16×32 IFB → PkgAll | [summary](evidence/bjm8-p4-p1-summary.csv)、[memory](evidence/bjm8-p4-p1-memory.csv) | 正式通过，247 → 220 s（−10.93%） |
| P4-P1-04 | v1.0-frozen | 6508604 · 16×32 IFB → PD-next | [summary](evidence/bjm8-p4-p1-summary.csv)、[D1](evidence/bjm8-p4-p1-d1-extrema.csv)、[memory](evidence/bjm8-p4-p1-memory.csv) | 227 s，诊断臂通过，干净排名不含此臂 |
| P4-P1-05 | v1.0-frozen | 6508603 · 8×64 IFB → PkgA、PkgAll、PD-next | [summary](evidence/bjm8-p4-p1-summary.csv)、[memory](evidence/bjm8-p4-p1-memory.csv) | 247、249、244 s，内存未过 105% 门槛，仅供定位，不作正式加速主张 |
| P4-P1-06 | v1.0-frozen | 6508604 · 16×32 IFB → N1 | [summary](evidence/bjm8-p4-p1-summary.csv)、[memory](evidence/bjm8-p4-p1-memory.csv) | 233 s，内存未过 105% 门槛，仅供定位，不作正式加速主张 |
| P4-P1-07 | v1.0-frozen | 6504776 / 6504778 · P0 PD → 6508603 / 6508604 · PD-next | [P0 ranks](evidence/bjm8-p4-p0-ranks.csv)、[P1 ranks](evidence/bjm8-p4-p1-ranks.csv)、[diagnostics](evidence/bjm8-p4-p1-diagnostics.csv)、[逐 rank 原日志](../../../../../worklog/log/opt-500w-v114/phase4-p1-bjm8-01/collected/archive/) | 两档常规步 `countWait` 全 rank 归零，入口计划和边界累加用时下降，解包结果随档位而异 |

## 试验设计与门禁

500w 工况，500 步、50 帧/臂，种子 412153。两档均为双节点各 256 核独占，使用同一隔离候选 `cand-v114p4r-20261212`。同作业 IFB 对照启用 `guided,64`、Wave B、并行入口、直通场采样和入口批提交。N1 单开懒更新计数，PkgA 开 N1–N3，PkgAll 开 N1–N5，PD-next 在全包上开启 `profileParallelPhases` 和 D1。8×64 执行顺序为 IFB、N1、PkgA、PkgAll、PD-next，16×32 为 IFB、PkgAll、PkgA、N1、PD-next。

主指标为第 10→490 步 `ClockTime` 差，变化率为 `(候选 / IFB − 1) × 100%`。以下为单轮、单种子观测，时间单位为秒。配对均使用本档同作业 IFB 原始基线。诊断臂与干净臂的计时口径相同，配置有采证开销。

| 档位 | 通过门禁的臂 | ClockTime 10→490 | 相对 IFB | total_loop max | real | 最大同机内存比 |
|---|---|---:|---:|---:|---:|---:|
| 8×64 | IFB | 271 | 对照 | 286.77 | 324.92 | 100.00% |
| 8×64 | N1 | 260 | −4.06% | 274.77 | 312.92 | 100.78% |
| 16×32 | IFB | 247 | 对照 | 257.59 | 285.51 | 100.00% |
| 16×32 | PkgA | 224 | −9.31% | 234.10 | 262.63 | 101.72% |
| 16×32 | PkgAll | 220 | −10.93% | 229.58 | 257.19 | 98.90% |
| 16×32 | PD-next（诊断） | 227 | — | 236.51 | 264.01 | 102.83% |

| 档位 | 探索臂 | ClockTime 10→490 | total_loop max | real | 最大同机内存比 |
|---|---|---:|---:|---:|---:|
| 8×64 | PkgA | 247 | 263.77 | 301.56 | 106.54% |
| 8×64 | PkgAll | 249 | 263.09 | 300.86 | 108.40% |
| 8×64 | PD-next | 244 | 259.70 | 297.65 | 106.36% |
| 16×32 | N1 | 233 | 242.17 | 269.95 | 107.30% |

探索臂内存未过 105% 门槛，仅供定位，不作正式加速主张。配对状态与时间见 [summary](evidence/bjm8-p4-p1-summary.csv)，逐机峰值以 [memory](evidence/bjm8-p4-p1-memory.csv) 为准。8×64 PkgAll 的 `summary.errors` 记录先报出的 `m3cq1303` 105.25%，`m3cq1304` 实际最高为 108.40%。

| 物理对照（臂间最大绝对相对差） | 末帧粒子数 | 末帧能量 | 末帧碰撞 | 打印帧累计碰撞 |
|---|---:|---:|---:|---:|
| 8×64 对同作业 IFB | 0.005369% | 0.005808% | 0.121497% | 0.024693% |
| 8×64 对历史 GW | 0.005111% | 0.006408% | 0.091099% | 0.034866% |
| 16×32 对同作业 IFB | 0.004810% | 0.004569% | 0.126364% | 0.032406% |
| 16×32 对历史 GW | 0.006004% | 0.002821% | 0.086259% | 0.032013% |
| 冻结门槛（严格小于） | 0.05% | 0.02% | 0.20% | 0.20% |

四段状态分别由各臂 `solver.exit`、物理帧及实际换主、6 件 SHA 与独立绑核及开关计数、同机 cgroup 内存复核。10 臂均有实际换主，合计 28 次。120 条逐 rank 记录均符合掩码和绑核要求。所有开启 N1 的臂每 rank 跳过 500 次常规同步，保留 20 次按需刷新。N2 每 rank 命中 499、冷失效 1、回退 0。N3 每 rank 命中 500。PkgAll 与 PD-next 每 rank 均有 N4、N5 命中。8×64 两臂 N4 各为 504 次/rank，16×32 分别为 505、506 次/rank。关闭的对应项计数全为 0。[原判与独立复核 audit](../../../../../worklog/log/opt-500w-v114/phase4-p1-bjm8-01/collected/archive/audit.json)、[ranks](evidence/bjm8-p4-p1-ranks.csv)、[dlb](evidence/bjm8-p4-p1-dlb.csv)、[6 件 SHA](evidence/bjm8-p4-p1-m83.sha256)

`summary.warnings` 的 `move / build_occupancy / coll / post max [s]` 在十个 `solver.stdout` 中各有两条同值记录，分别来自 rank 0 的 `DSMC cloud profile v2` 和 `DSMC profile v2 main phases`。拆分后的 `rank-0.stdout` 也保留了两份。比较器 `exact()` 只接受一次匹配，因此这四个标签报 `timing unavailable`。`ClockTime` 直接取物理帧，`total_loop` 只有一条匹配，`real` 取自 `solver.time`，PD-next 的 `Phase4` 分项取各 rank 的独立 stdout，四者均有直接读数。[原始 stdout 和比较器](../../../../../worklog/log/opt-500w-v114/phase4-p1-bjm8-01/collected/archive/)

## 内存峰值与换主对齐

下表列出 16×32 N1、PkgAll 两机及 8×64 全部越线主机。相对时刻为 `peak_epoch_s − solve_start_epoch`。分子为原始 `mem_<host>.tsv` 中严格大于同机 IFB 峰值 105% 的样本数，分母包括采样首尾标记。相邻间隔约 0.5 s。持续列为同一连续越线段首末样本的最大跨度，单点记 0.000 s。真实越线时长须由两侧未越线的采样点约束。

| 档位/臂 | 主机 | 峰值 GiB | 同机 IFB 比 | 峰值相对时刻 s | 超线点 / 样本 | 最长超线段采样跨度 s |
|---|---|---:|---:|---:|---:|---:|
| 16×32 N1 | m3cq1305 | 34.809 | 102.56% | 76.831 | 0 / 538 | — |
| 16×32 N1 | m3cq1403 | 36.666 | 107.30% | 122.337 | 1 / 538 | 0.000 |
| 16×32 PkgAll | m3cq1305 | 32.773 | 96.56% | 117.431 | 0 / 512 | — |
| 16×32 PkgAll | m3cq1403 | 33.795 | 98.90% | 117.865 | 0 / 512 | — |
| 8×64 PkgA | m3cq1303 | 25.991 | 106.54% | 138.060 | 2 / 600 | 0.504 |
| 8×64 PkgAll | m3cq1303 | 25.677 | 105.25% | 288.772 | 1 / 599 | 0.000 |
| 8×64 PkgAll | m3cq1304 | 26.618 | 108.40% | 135.112 | 13 / 598 | 1.012 |
| 8×64 PD-next | m3cq1303 | 25.949 | 106.36% | 136.010 | 4 / 592 | 0.505 |
| 8×64 PD-next | m3cq1304 | 26.062 | 106.13% | 291.797 | 6 / 592 | 1.515 |

16×32 的 `m3cq1403` 上，IFB 峰值为 36,691,996,672 B（34.172 GiB），105% 线为 35.881 GiB。N1 峰值 39,370,121,216 B 前后，121.832 s 和 122.842 s 的采样分别为 35.170、35.325 GiB。这个孤立越线点的采样夹界约 1.010 s，123.852 s 已回至 27.333 GiB。同机 PkgAll 的 512 个样本均未超线，峰值为 36,287,172,608 B。两臂在该机的样本分布中，取相对启动 30 s 后至求解结束前 5 s 的样本，中位数为 N1 27.849 GiB、PkgAll 28.775 GiB。PkgAll 峰更低而中位数更高，107.30% 反映 N1 的瞬时峰而非持续抬升。96.56% 是 PkgAll 在另一台主机 `m3cq1305` 的读数。[memory](evidence/bjm8-p4-p1-memory.csv)、[16×32 原始 mem TSV](../../../../../worklog/log/opt-500w-v114/phase4-p1-bjm8-01/collected/archive/16x32/)

| 16×32 臂 | 第 100 步 变更单元 / 迁移粒子 | 第 200 步 变更单元 / 迁移粒子 | 第 300 步 变更单元 / 迁移粒子 | rank 0 第 190→200 步 ClockTime |
|---|---:|---:|---:|---:|
| IFB | 2,202,507 / 52,713,914 | 1,102,503 / 32,995,328 | 570,108 / 22,638,884 | 122 → 129 s |
| N1 | 2,405,181 / 64,404,540 | 1,784,270 / 45,073,453 | 66,152 / 3,353,840 | 116 → 123 s |
| PkgAll | 2,835,012 / 55,642,387 | 1,332,595 / 37,362,433 | 102,263 / 3,683,106 | 112 → 118 s |

N1 的超线峰与 PkgAll 的两机峰都接近各自第 200 步换主窗口。N1 在该步比 PkgAll 多变更 451,675 个单元、多迁移 7,711,020 个粒子。第 100 步变更更多却没有出现同机最高峰，8×64 的若干超线点也出现在后段。因此现有证据支持换主附近的短时进程组内存峰与换主轨迹有关。N1 的新增计数状态为 $O(R)$，其尺寸不足以解释数 GiB 的峰差。两套时钟只用于对齐窗口，整秒 `ClockTime` 和 TSV 未提供分配时间戳、逐 rank 缓冲、页缓存或内存分项，暂时无法确定具体分配或归因于 N2–N5 的某一项。硬门禁仍按单个最高采样判定。[dlb](evidence/bjm8-p4-p1-dlb.csv)、[16×32 rank 0 原日志](../../../../../worklog/log/opt-500w-v114/phase4-p1-bjm8-01/collected/archive/16x32/)、[8×64 原始 mem TSV](../../../../../worklog/log/opt-500w-v114/phase4-p1-bjm8-01/collected/archive/8x64/)

## D1 与逐 rank 诊断

P0 的 PD 为前序诊断参照。P0 PD 同时使用批量取槽和 MPI 格式判定重叠，本轮 PD-next 用 N1–N5 且关闭前述两项，分项耗时对照只支持定位。P1 的 `ranks.csv` 存绑核、掩码及触发，`diagnostics.csv` 存 D1。下表的 `countWait`、`inflow_plan_s`、`field_boundary_s`、`build`、`unpack` 从两档 PD-next 的 `rank-*.stdout` 取最终汇总，P0 取上一轮 ranks 表。时间单位为秒。

| 指标 | 8×64 P0 PD → P1 PD-next | 16×32 P0 PD → P1 PD-next |
|---|---|---|
| N1 `countWait`，rank 均值及 r0 | 8.34 → 0，r0 22.73 → 0 | 4.84 → 0，r0 11.09 → 0 |
| N2 `inflow_plan_s`，rank 范围（均值） | 10.99–13.09（11.99）→ 3.98–6.25（4.80） | 9.93–11.92（10.92）→ 3.01–4.56（3.81） |
| N3 `field_boundary_s`，rank 范围（均值） | 5.57–6.14（5.83）→ 0.76–0.91（0.81） | 6.09–7.25（6.59）→ 1.32–1.72（1.45） |
| N4 `build`，rank 均值，含分类之外工作 | 22.19 → 17.27 | 19.53 → 15.25 |
| N4 `n4Scan`，P1 rank 范围（均值） | 0.241–0.742（0.519） | 0.163–0.715（0.414） |
| N5 `unpack`，rank 均值 / 最大 | 13.77 / 20.87（r2）→ 11.71 / 20.67（r7） | 7.60 / 12.11（r11）→ 8.09 / 12.77（r15） |
| N5 `unpackNsPerParcel`，P1 rank 范围（算术均值） | 162.78–191.41（172.14）ns/粒子 | 148.10–184.05（168.62）ns/粒子 |

N1 的 `countPost`、`countUpdate` 也在 24 个 PD-next rank 上都为 0，与所有开启 N1 的臂每 rank 500 次常规跳过相符。N2 在固定工况下缓存命中后仍有 3–6 s 的入口计划成本，所测 `plan_s` 包含未被替换的逐面累加及抽样等工作。N3 的边界累加均值分别下降约 86% 和 78%。P0 没有同口径 `n4Scan` 独立计时。16×32 同作业干净 PkgA → PkgAll 的 profile v2 `build_occupancy max` 为 22.92 → 20.82 s，观察到的是 N4 与 N5 同开后的整体建表变化。8×64 的对应构建分项仅用于定位。D1 的 N5 chunk 命中为 20,197/20,233 和 55,406/57,005。跨轮解包均值在 8×64 下降，在 16×32 上升。同作业干净 PkgA → PkgAll 在 16×32 的 rank 0 profile v2 §35 中，逐 rank 的 `unpack*` 最大值为 13.85 → 13.01 s，按该表 `Σunpack* / ΣparcelsIn` 得 160.18 → 155.55 ns/粒子。该表覆盖全表迁移，与 D1 常规步口径有别。P0 缺少同口径的常规解包 ns/粒子记录，跨轮接收量、换主和配置均有变化，现有数据无法单独量化 N5 的单位成本收益。[P0 ranks](evidence/bjm8-p4-p0-ranks.csv)、[P1 ranks](evidence/bjm8-p4-p1-ranks.csv)、[diagnostics](evidence/bjm8-p4-p1-diagnostics.csv)、[逐 rank 原日志](../../../../../worklog/log/opt-500w-v114/phase4-p1-bjm8-01/collected/archive/)

D1 每 10 步记录三段本地累计量，两档各有 50 个检查点，各 3 项，共 300 条跨 rank 极值记录。`preBarrierA = beforeMove + move`，`midMig = pack + unpack + append`，`postBarrier = build + coll + post`。下表列若干检查点的极小、极大及差值，均按秒计。累计差值用于定位阶段偏斜，不能相加当作可节省墙钟。

| 档位 / 步 | preBarrierA 最小 → 最大（差） | midMig 最小 → 最大（差） | postBarrier 最小 → 最大（差） |
|---|---|---|---|
| 8×64 / 100 | 16.50 r3 → 23.95 r1（7.45） | 2.11 r5 → 4.73 r3（2.62） | 6.50 r6 → 9.37 r5（2.87） |
| 8×64 / 200 | 31.96 r4 → 49.25 r1（17.30） | 4.36 r5 → 10.59 r7（6.23） | 13.89 r7 → 20.28 r0（6.39） |
| 8×64 / 300 | 51.14 r4 → 74.19 r1（23.05） | 7.11 r5 → 17.50 r7（10.39） | 22.49 r7 → 32.51 r0（10.02） |
| 8×64 / 500 | 89.58 r2 → 126.94 r1（37.36） | 13.57 r5 → 32.19 r7（18.62） | 42.68 r7 → 59.20 r0（16.52） |
| 16×32 / 100 | 13.53 r15 → 24.93 r13（11.40） | 1.56 r12 → 3.94 r13（2.38） | 6.23 r12 → 11.48 r13（5.25） |
| 16×32 / 200 | 23.69 r15 → 45.04 r13（21.35） | 3.62 r12 → 7.92 r11（4.30） | 12.84 r15 → 21.49 r13（8.65） |
| 16×32 / 300 | 38.95 r15 → 65.64 r13（26.70） | 6.17 r12 → 12.26 r11（6.09） | 22.14 r15 → 32.49 r13（10.35） |
| 16×32 / 500 | 76.56 r15 → 109.78 r13（33.22） | 13.08 r12 → 23.01 r4（9.93） | 42.66 r5 → 56.44 r13（13.78） |

六组阶段的全检查点最大差均出现在第 500 步。8×64 前段有 49/50 个检查点以 r1 最慢，中段由 r3 或 r7 最慢，后段 41/50 个以 r0 最慢。16×32 前后段的 50 个检查点均以 r13 最慢，中段最慢 rank 在 r13、r11、r8、r4 间变化。常规计数等待归零后，两档的 `sizeExchange` 最大仍为 44.73 和 55.28 s，其中 `extCheck` 最大为 36.59 和 47.34 s，包含于前者。剩余定位应优先关注移动前后负载、迁移格式判定等待与分阶段关键 rank。[D1 逐检查点](evidence/bjm8-p4-p1-d1-extrema.csv)、[逐 rank Phase4 原日志](../../../../../worklog/log/opt-500w-v114/phase4-p1-bjm8-01/collected/archive/)

8×64 PD-next 的 r4 在直通场采样里累计处理 88.68 亿粒子次，少于 r7 的 112.57 亿，但累计活跃单元次数为 4.008 亿，接近 r7 的 2.090 亿的 1.92 倍。`field_direct_s` 为 23.44 对 15.06 s，线程最大/均值累计为 23.39/12.62 对 14.25/14.03 s。r4 的线程均值还是该档最低，最大却最高，比值 1.85，r7 约 1.02。直通采样要等最慢线程，这一现象与活跃单元较多及线程负载偏斜相符（但同档 r0 活跃单元约 4.37 亿高于 r4 而线程最大仅 16.25 s，说明还受其他局部因素影响）。该档 r4 的 `stepWait` 又达到 48.38 s，以 `sizeExchange` 42.40 s 为主。16×32 中同类现象见 r7 对 r4，r7 处理 47.76 亿对 55.80 亿粒子次，活跃单元次数 1.633 亿对 1.012 亿，线程最大/均值 21.34/13.06 对 14.40/14.01 s，`field_direct_s` 为 22.11 对 14.72 s。粒子总数不足以刻画直通采样的线程尾部，后续 DLB 指标验证宜同时采集阶段负载、活跃单元和线程极差。现有累计量无法进一步分解单元成本、缓存和 NUMA 影响。[diagnostics](evidence/bjm8-p4-p1-diagnostics.csv)、[8×64 原日志](../../../../../worklog/log/opt-500w-v114/phase4-p1-bjm8-01/collected/archive/8x64/)、[16×32 原日志](../../../../../worklog/log/opt-500w-v114/phase4-p1-bjm8-01/collected/archive/16x32/)

## 三轮本地独立验证与复审

**local-01。** 27 项检查中 26 通过、1 失败。四线程、关闭并行移动的反应夹具暴露既有并发增粒竞态，`n1-hot-off` 退出 1 并报索引接收长度不一致，`n1-hot-on` 与基准复现退出 255 并报 SIGSEGV。隔离树在 `dsmcCloud.C:4107/4177/5834` 修正三个临界区入口，让并行碰撞增粒也进入既有保护。固定夹具复跑的 40 / 40 / 5 步均退出 0，帧无 stuck。首轮记录同时保留 N1 快照消费者、跳迁、空 rank、写出和恢复，N2 单步、换主、变步长与场权重，N3 边界与振动模态，N4 三表与缩队/空云/单线程，N5 多 chunk、格式回退与负例等证据。[local-01](evidence/phase4-p1-local-01.json)、[竞态修正专项](../../../../../worklog/log/opt-500w-v114/phase4-p1-dev/repro-fix/summary.json)

**local-02。** 修正后独立四项均通过。热反应 N1 开态第 40 步迁移后快照为 `[853006, 653647]`，碰撞增粒 3,241 后为 `[856247, 653647]`，DLB 与最终报告在两 rank 均保留迁移后快照，常规计数计时均为 0。2r×4t、`zb-cylinder-react-validate`、种子 412153 的 IFB、全包、D1 各跑 300 步，90 个打印帧全无 stuck，六个正式求解均退出 0。对 IFB 的末帧粒子、末帧能量、累计碰撞、末帧碰撞最大偏差依次为 0.013791%、0.008641%、0.022138%、0.103738%，都严格低于 0.05%、0.05%、0.20%、1.00%。独立比较器拒绝 13 个故障注入。归并 stdout 的初次取证尝试保留在原目录，正式结果采用分离输出复验。[local-02](evidence/phase4-p1-local-02.json)、[归并输出尝试](../../../../../worklog/log/opt-500w-v114/phase4-p1-local-02/merged-output-attempt/local-verify-summary.json)

**review1 与 local-03。** 派活记录称 review1 四项阻断已关闭。按修订与复验证据可核对四方面，分别是 N2 实际变步长与拓扑状态专项、N3 边界列表及面块在 `resetField()` 时重建并实证吸收壁字段、N5 短尾/串行 chunk 同样作 ID 容量检查、N5 解包字段与 ID 唯一性实证。`review1-fix.patch` 直接记录 N3 重建与 N5 容量检查两项源码修订。上述四方面是归档能核对的关闭证据，原始复审条目正文未随归档提供。local-03 前后源码 SHA 均与本轮上机补丁相同，复审补丁反向核验退出 0，候选和主树各六件哈希前后相同。

- N2 改变运行时 `deltaT` 后重新计算，开关两侧通量、残差和 RNG 核对一致。拓扑证据来自单进程非复制网格的受控 `topoChanging` 标志，但该非复制网格路径在拓扑标志关闭时也会回退，无法独立验证拓扑变化守卫，且实际复制网格拓扑变化未实测（项目全部算例均为静态网格）。
- N3 吸收壁 `BCWall` 的 `qBF/fDBF` 各有 398 个非零面，开关两态的 15 项逐字段绝对与相对差均为 0。
- N5 同源短尾为 31 粒子，剩余 7 个 ID 时明确触发容量错误并退出 1，正对照退出 0。字段专项两 rank 各核对 4 个标记粒子，8 个写出字段一致并核对各臂 ID 非负且同 rank 唯一。专项复核退出 0。
- 100 步回归共两轮。首轮三臂求解退出 0、全部 30 帧无 stuck，但全包和 D1 的累计碰撞差分别为 0.212567%、0.223380%，门禁退出 1。复跑三臂全退出 0、30 帧无 stuck，累计碰撞差为 0.176992%、0.126666%，复核退出 0。脚本该项复跑记录的末帧碰撞上限为 2.00%，实测首轮和复跑的最大值分别为 0.407950%、0.256564%，按冻结计划 1.00% 核对也都合限。首轮累计碰撞超限仍保留为失败记录。

按派活记录，决策卡 `dc-20261212-p4gate02` 放行上机。当前可离线验证的后续证据是冻结补丁与构建归档 SHA 一致，并在隔离构建通过后投递两档。决策卡原件未见于本轮归档。[review1 修订](../../../../../worklog/log/opt-500w-v114/phase4-p1-dev/review1-fix.patch)、[local-03](evidence/phase4-p1-local-03.json)、[作业账本](evidence/bjm8-p4-p1-manifest.json)

## 作业核算与归档

| bjm8 作业 | JobID | Slurm / 退出 | 节点 | 实际运行秒 | 节点秒 | 节点时 |
|---|---:|---|---:|---:|---:|---:|
| 隔离构建 16 核 | 6508575 | COMPLETED / 0:0 | 1 | 160 | 160 | 0.044444 |
| 8×64 | 6508603 | FAILED / 1:0 | 2 | 1,548 | 3,096 | 0.860000 |
| 16×32 | 6508604 | FAILED / 1:0 | 2 | 1,350 | 2,700 | 0.750000 |
| 合计 | 3 个 JobID | — | — | 3,058 | **5,956** | **1.654444** |

以 `manifest.json`、三份 `scheduler.json` 和 `slurm-accounting.psv` 的主作业行交叉核算。节点秒为各作业分配节点数乘实际运行秒，含失败作业，占 11,400 节点秒（190 节点分钟）上限的 52.25%。实耗 99 节点分钟又 16 节点秒，余 5,444 节点秒。时限预留依次为 1,200、5,400、4,800 节点秒。三笔均为 `collected`，三份回收时的队列快照为空，账本内无在途或额外 JobID。[manifest](evidence/bjm8-p4-p1-manifest.json)、[原始 scheduler/accounting/queue](../../../../../worklog/log/opt-500w-v114/phase4-p1-bjm8-01/collected/archive/)

主树 HEAD 为 `bca0e92360323a33454ff5c632799781b7aeb9e3`，隔离树 HEAD 为 `a606c70e4c9aca5894be68b3e36f7b334c1c4dc3`。累计补丁 SHA-256 为 `336374836f9891581101d6bcb7411acf991421bbf18f75a179be21ec0718c2c8`，与 local-03、隔离树业务 diff、上机账本和构建源补丁一致。构建归档 `build.complete` 为 `VERIFY_OK`，保留 6 件 SHA、依赖和帮助输出、独立绑核探针。运行记录指向隔离候选及独立算例目录。文档整理仅写本报告与所列证据，未触碰主树业务代码、`doc/ops/`、`AGENTS.md` 或远端生产 `$D`（V-1.14）。远端状态按归档确认，未在线查询生产目录或队列。[构建归档](../../../../../worklog/log/opt-500w-v114/phase4-p1-bjm8-01/collected/archive/build/)

- [累计补丁](evidence/phase4-p1.patch)、[增量补丁](evidence/phase4-p1-delta.patch)、[local-01](evidence/phase4-p1-local-01.json)、[local-02](evidence/phase4-p1-local-02.json)、[local-03](evidence/phase4-p1-local-03.json)
- [manifest](evidence/bjm8-p4-p1-manifest.json)、[m83 六件 SHA](evidence/bjm8-p4-p1-m83.sha256)、[summary](evidence/bjm8-p4-p1-summary.csv)、[ranks](evidence/bjm8-p4-p1-ranks.csv)、[dlb](evidence/bjm8-p4-p1-dlb.csv)、[memory](evidence/bjm8-p4-p1-memory.csv)、[diagnostics](evidence/bjm8-p4-p1-diagnostics.csv)、[D1 extrema](evidence/bjm8-p4-p1-d1-extrema.csv)

轻量 CSV 仅将行尾规范为 LF。逐臂原始日志、完整 audit 和内存 TSV 均留在回收目录原处。
