# opt-500w-v114 Phase 4 500w 四档验证收口报告

2026-12-13 · 定稿（Sol high 起草 · Astra medium 复核 0 阻断 · Neon 定稿）· bjm8 · Job `6531935`（`phase4-closeout-bjm8-04`）

| 主张 ID | plan 版本 | 基线 vs 候选 | 原始证据文件 | 结论 |
| --- | --- | --- | --- | --- |
| P4-CLOSE-01 | [v1.0-frozen](../../plan/opt-500w-v114/20261212-phase4-500w-closeout-verify.md) | Job `6531935` 四档各自同机、同作业 `IFB` → `PkgAll+M1M2+F1F2`（附跨作业 `base-512x1` Job `6492211` 参照） | [summary.csv](evidence/bjm8-p4-closeout-summary.csv)、[memory.csv](evidence/bjm8-p4-closeout-memory.csv)、[dlb.csv](evidence/bjm8-p4-closeout-dlb.csv)、[ranks.csv](evidence/bjm8-p4-closeout-ranks.csv)、[audit.json](evidence/bjm8-p4-closeout-audit.json)、[bjm8-m83-6arm-summary.csv](evidence/bjm8-m83-6arm-summary.csv) | **放行** · `8/8 PASS`，`full_batch_release_passed = true`。**门禁** · 400/400 帧零滞留，物理、身份、绑核、触发和 8 组同节点内存比全部通过。**性能** · 四档主计时相对 `IFB` 下降 7.00%–13.00%，相对冻结 `base-512x1`（`790.0 s`，跨作业参照）达 **3.28×–3.87×**（均为单轮、单种子观测）。 |

## 1. 四档干净计时与 DLB

正式批次在 `amd_9755-m83` 的 `m3cq0106`、`m3cq0203` 上完成，每节点 256 核，共 512 核。500w 基准 `500wcell-1.5yiparticle-scale` 有 582 万静态单元，本轮各臂均跑 500 步、50 帧，种子为 `412153`。两臂共用 Wave 1+2 冻结候选 `cand-v114p4s-20261212`。`IFB` 关闭全部 Phase 4 Wave 1+2 开关，按冻结计划等效 `V-1.14`。全开臂启用 `N1–N5`、`M1/M2`、`F1/F2`。两臂均为 `NOMEMPROF=1`、`replicatedMeshDLBSkipPostDiag=true`、`profilePhase4NextDiag=false`，按同一 JobID、档位和臂唯一配对。放行采用冻结方案 1 的四档 8 个干净臂。 [冻结计划](../../plan/opt-500w-v114/20261212-phase4-500w-closeout-verify.md) · [正式作业归档](../../../../../worklog/log/opt-500w-v114/phase4-closeout-bjm8-04/collected/archive/)

下表每格按 `IFB → 候选（候选 / IFB − 1）` 列出，原值单位均为秒。`ClockTime 10→490` 是主指标，`real` 是单臂端到端求解进程墙钟时间，阶段最大值按原 CSV 字段列示，存在统计区间重叠。 [summary.csv](evidence/bjm8-p4-closeout-summary.csv)

| 指标（s） | 64×8 | 32×16 | 16×32 | 8×64 |
| --- | --- | --- | --- | --- |
| **ClockTime 10→490** | 220 → 204 (-7.27%) | 232 → 204 (-12.07%) | 243 → 226 (-7.00%) | 277 → 241 (-13.00%) |
| real | 255.85 → 239.10 (-6.55%) | 265.78 → 237.57 (-10.61%) | 281.91 → 263.24 (-6.62%) | 330.48 → 297.21 (-10.07%) |
| total_loop max | 229.0504858 → 212.8857827 (-7.06%) | 240.6890485 → 212.604888 (-11.67%) | 254.0110808 → 235.0829616 (-7.45%) | 291.7848364 → 258.4400365 (-11.43%) |
| full_evolve max | 220.7954946 → 204.2688524 (-7.49%) | 227.4180541 → 201.7077507 (-11.31%) | 242.9924667 → 224.1249006 (-7.76%) | 280.1787956 → 246.8867983 (-11.88%) |
| move max | 94.07301391 → 93.7414946 (-0.35%) | 97.04753061 → 99.47947531 (+2.51%) | 98.83475702 → 102.6347407 (+3.84%) | 99.83248136 → 100.1124751 (+0.28%) |
| occupancy max | 23.05622633 → 21.1809339 (-8.13%) | 23.2141962 → 20.12281173 (-13.32%) | 24.92804258 → 20.88104998 (-16.23%) | 35.52803926 → 30.0448196 (-15.43%) |
| coll max | 18.47513301 → 18.0653502 (-2.22%) | 17.42294904 → 17.58811556 (+0.95%) | 17.20961378 → 19.90332698 (+15.65%) | 19.92679391 → 21.20275713 (+6.40%) |
| post max | 34.87197408 → 30.25571556 (-13.24%) | 33.77043245 → 24.18142367 (-28.39%) | 30.72378455 → 20.55081825 (-33.11%) | 33.05983203 → 20.4281019 (-38.21%) |
| comm max | 96.50243281 → 94.98885634 (-1.57%) | 65.94731842 → 60.4784115 (-8.29%) | 69.95709379 → 66.2553019 (-5.29%) | 75.13417164 → 63.35713858 (-15.67%) |
| DLB wall max | 5.465868783 → 5.407935281 (-1.06%) | 5.134172753 → 5.374582721 (+4.68%) | 6.974180098 → 6.831292804 (-2.05%) | 5.596781376 → 7.426595605 (+32.69%) |
| migration wall max | 101.1954874 → 104.7035501 (+3.47%) | 83.93589373 → 81.20094483 (-3.26%) | 93.14250707 → 96.78808737 (+3.91%) | 104.6377384 → 98.92224188 (-5.46%) |
| migration ext check max | 76.18011918 → 80.07276456 (+5.11%) | 49.29878014 → 47.53139539 (-3.59%) | 47.93650963 → 46.97063772 (-2.01%) | 42.51773429 → 39.7799397 (-6.44%) |
| migration pack max | 16.52516053 → 16.48113836 (-0.27%) | 17.85945742 → 17.41812282 (-2.47%) | 17.85936952 → 17.99225749 (+0.74%) | 17.29115433 → 17.61282687 (+1.86%) |

`triggered` 和 `accepted-changed` 分别列示。全部 8 臂 `rebalances > 0`，每个 `AcceptedChanged` 的换主单元数为正。 [dlb.csv](evidence/bjm8-p4-closeout-dlb.csv)

| 档位 | rebalances（IFB → 候选） | triggered 步（IFB → 候选） | accepted-changed 步（IFB → 候选） |
| --- | --- | --- | --- |
| 64×8 | 5 → 5 | 75 150 250 350 450 → 75 150 250 350 450 | 75 150 250 350 450 → 75 150 250 350 450 |
| 32×16 | 5 → 3 | 75 150 250 350 450 → 75 150 250 | 75 150 250 350 450 → 75 150 250 |
| 16×32 | 3 → 3 | 100 200 300 → 100 200 300 | 100 200 300 → 100 200 300 |
| 8×64 | 2 → 2 | 100 200 → 100 200 | 100 200 → 100 200 |

**`32×16` 和 `64×8` 的候选主计时均为 `204 s`。** `32×16` 的端到端 `real` 为 `237.57 s`，`64×8` 为 `239.10 s`，相差 `1.53 s`。`32×16` 相对本档 IFB 的 `−12.07%` 包含 DLB 由 5 次降至 3 次的耦合效应，候选保留第 `75/150/250` 步换主，IFB 另有第 `350/450` 步。`64×8`（5 对 5）、`16×32`（3 对 3）和 `8×64`（2 对 2）在相同 DLB 次数和步序下分别实测配对墙钟耗时下降 `7.27%`、`7.00%` 和 `13.00%`。这些是整套开关的配对结果，实际换主规模随臂变化。`16×32` 两臂均在第 400 步正常输出且均无该步触发或换主，Wave 2 全开臂的第 400 步额外换主在正式批次未复现。 [summary.csv](evidence/bjm8-p4-closeout-summary.csv) · [dlb.csv](evidence/bjm8-p4-closeout-dlb.csv) · [Wave 2 报告](20261212-phase4-rebal-mem-direct-tail-report.md)

### 1.1 相对冻结只读 `base-512x1` 的跨作业加速比与内存参照

按同分区（`amd_9755-m83`，双节点 512 核、500w、500 步、种子 `412153`）冻结只读纯 MPI 基线 `base-512x1`（Job `6492211`，节点 `m3cq0105;m3cq0106`，`tcp;ofi_rxm` 规避满核纯 MPI `mlx` 死锁；主计时 `ClockTime 10→490 = 790.0 s`，求解 `real = 863.44 s`，另含 `decomposePar + dsmcInitialise+` 预处理 `123.67 s`；双节点峰值内存 `65.993 / 64.628 GiB`，较高节点 `70,859,034,624` 字节 = `65.99 GiB`），下表给出本轮四档 `IFB` 与全开候选的跨作业加速比、较高节点内存变化及相对 `base-512x1` 的四项物理偏差。注：此对照属**跨作业、不同计算节点（`m3cq0105;m3cq0106` vs `m3cq0106;m3cq0203`）且单轮单种子**参照，不替代同作业 `IFB` 放行分母。 [bjm8-m83-6arm-summary.csv](evidence/bjm8-m83-6arm-summary.csv) · [summary.csv](evidence/bjm8-p4-closeout-summary.csv) · [memory.csv](evidence/bjm8-p4-closeout-memory.csv)

| 档位 | 臂 | ClockTime 10→490（s） | 主计时加速比 vs base | 求解 real（s） | 求解 real 加速比（含 base 预处理） | 较高节点峰（GiB / vs base） | 相对 base 物理偏差（ΔN / ΔE / ΔcumC / ΔC500） |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `base-512x1` | 冻结基线（Job `6492211`） | 790.0 | 1.00× | 863.44（+123.67 预处理） | 1.00×（1.00×） | 65.99 / 基线 | 基线 |
| `64×8` | `IFB`（`V-1.14`） | 220 | 3.59× | 255.85 | 3.37×（3.86×） | 81.49 / +23.48% | 0.0047% / 0.0049% / 0.0304% / 0.1394% |
| **`64×8`** | **候选（`PkgAll+M1M2+F1F2`）** | **204** | **3.87×** | **239.10** | **3.61×（4.13×）** | **81.49 / +23.48%** | **0.0078% / 0.0041% / 0.0473% / 0.0944%** |
| `32×16` | `IFB`（`V-1.14`） | 232 | 3.41× | 265.78 | 3.25×（3.71×） | 47.25 / -28.41% | 0.0060% / 0.0007% / 0.0422% / 0.1603% |
| **`32×16`** | **候选（`PkgAll+M1M2+F1F2`）** | **204** | **3.87×** | **237.57** | **3.63×（4.16×）** | **45.12 / -31.62%** | **0.0051% / 0.0018% / 0.0423% / 0.0207%** |
| `16×32` | `IFB`（`V-1.14`） | 243 | 3.25× | 281.91 | 3.06×（3.50×） | 33.84 / -48.72% | 0.0100% / 0.0019% / 0.0435% / 0.0770% |
| **`16×32`** | **候选（`PkgAll+M1M2+F1F2`）** | **226** | **3.50×** | **263.24** | **3.28×（3.75×）** | **32.18 / -51.23%** | **0.0059% / 0.0006% / 0.0372% / 0.0529%** |
| `8×64` | `IFB`（`V-1.14`） | 277 | 2.85× | 330.48 | 2.61×（2.99×） | 24.86 / -62.33% | 0.0085% / 0.0006% / 0.0439% / 0.0838% |
| **`8×64`** | **候选（`PkgAll+M1M2+F1F2`）** | **241** | **3.28×** | **297.21** | **2.91×（3.32×）** | **25.83 / -60.86%** | **0.0096% / 0.0014% / 0.0644% / 0.1565%** |

相对冻结 `base-512x1`，Phase 4 全开候选将 500w 四档主计时加速比从 `V-1.14` 的 `2.85×–3.59×` 进一步提升至 **`3.28×–3.87×`**（计入 `base` 预处理后端到端墙钟加速比达 **`3.32×–4.16×`**），其中 **`32×16` 同时实现最高主计时/端到端加速比（`3.87×` / `4.16×`）与 `-31.62%` 节点峰值内存节省**，而 `16×32` 和 `8×64` 在保持 **`3.50×` / `3.28×`** 加速比的同时分别节省 **`51.23%` / `60.86%`** 节点内存；全部 8 臂相对 `base-512x1` 的四项物理偏差同样全过 `<0.05% N / <0.02% E / <0.20% cumC & C500` 门禁。

## 2. 双节点 cgroup v1 内存门禁

每臂两台主机均记录 Job `6531935` 对应的 job 级 `memory.usage_in_bytes`。正式审计确认首样本身份及新鲜度、`srun-start`/`srun-end`、采样退出 0、时间戳单调和完整求解窗覆盖。峰值取窗口内有效 `interval` 样本，比较器采用冻结实现的 ±1 s 时钟偏差容差。表中 GiB 按 `bytes / 2^30` 换算至五位小数，最大间隔取从首标记到尾标记相邻样本的最大值。内存以同作业、同档、同主机的 IFB 峰值为分母，整数交叉乘法校验 `候选字节 × 100 ≤ IFB 字节 × 105`。 [memory.csv](evidence/bjm8-p4-closeout-memory.csv) · [原始采样与求解窗](../../../../../worklog/log/opt-500w-v114/phase4-closeout-bjm8-04/collected/archive/)

| 档位 | 节点 | IFB 峰值（字节 / GiB） | 候选峰值（字节 / GiB） | 候选 / IFB | 求解窗有效样本（IFB → 候选） | 最大间隔 s（IFB → 候选） | 门禁 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 64×8 | m3cq0106 | 87494492160 / 81.48560 | 87496347648 / 81.48732 | 100.00212% | 506 → 473 | 0.551704741 → 0.532838555 | PASS |
| 64×8 | m3cq0203 | 87300317184 / 81.30476 | 87467048960 / 81.46004 | 100.19099% | 506 → 473 | 0.537442339 → 0.552187594 | PASS |
| 32×16 | m3cq0106 | 49622638592 / 46.21468 | 48452227072 / 45.12465 | 97.64138% | 526 → 470 | 0.527990293 → 0.520838230 | PASS |
| 32×16 | m3cq0203 | 50730635264 / 47.24659 | 47897378816 / 44.60791 | 94.41510% | 526 → 470 | 0.577552774 → 0.516375283 | PASS |
| 16×32 | m3cq0106 | 34172485632 / 31.82561 | 34557247488 / 32.18394 | 101.12594% | 558 → 521 | 0.535548832 → 0.527989675 | PASS |
| 16×32 | m3cq0203 | 36335886336 / 33.84043 | 34032463872 / 31.69520 | 93.66075% | 558 → 521 | 0.533800731 → 0.527938486 | PASS |
| 8×64 | m3cq0106 | 26694426624 / 24.86112 | 27737317376 / 25.83239 | 103.90677% | 654 → 588 | 0.571130411 → 0.554592559 | PASS |
| 8×64 | m3cq0203 | 26333224960 / 24.52473 | 27526295552 / 25.63586 | 104.53067% | 654 → 588 | 0.532894792 → 0.527578708 | PASS |

8 组配对全部通过，16 路采样最长间隔 `0.577552774 s`，小于冻结上限 `10 s`。`8×64` 的 Wave 1 `PkgAll` 同机最差比值曾为 `108.40%`（Job `6508603`，`m3cq1304`，原值 `108.39585666728287%`）。本轮全开臂在 `m3cq0106 / m3cq0203` 分别为 **`103.91% / 104.53%`**，完成 `≤105%` 门禁闭环。Wave 1 比值只用于追踪历史超限，两轮分母均使用各自作业的同档同机 IFB。 [Wave 1 内存原始值](evidence/bjm8-p4-p1-memory.csv) · [memory.csv](evidence/bjm8-p4-closeout-memory.csv)

**`32×16` 候选节点峰值为 `45.12 / 44.61 GiB`**。`64×8` 候选为 `81.49 / 81.46 GiB`，`32×16` 候选峰值分别为 `64×8` 候选峰值的 `55.38% / 54.76%`（约 55%）。在这一轮的四档候选中，`32×16` 与 `64×8` 并列主计时最快，同时具有更短的 `real` 和更低的双节点峰值。 [summary.csv](evidence/bjm8-p4-closeout-summary.csv) · [memory.csv](evidence/bjm8-p4-closeout-memory.csv)

## 3. 正确性、身份、绑核与开关触发

### 3.1 完成性与物理等价

八臂均为 `solver.exit=0`、`verify.exit=0`，各自 `50/50` 帧 `stuck=0`（共 `400/400`），都有 `Total Iterations = 500` 和 `End main`，审计未检出 `fatal/segfault/MPI abort/NaN`。粒子数和总能量取全 50 帧最大绝对相对误差，打印帧累计碰撞按 50 个打印帧的碰撞数求和，末帧单步碰撞取第 500 步。比较以同档 IFB 为分母，用 `Decimal` 严格小于门槛，等于门槛即失败。下表显示到百分数小数点后 12 位，CSV 保留完整精度。 [summary.csv](evidence/bjm8-p4-closeout-summary.csv) · [audit.json](evidence/bjm8-p4-closeout-audit.json) · [八臂日志](../../../../../worklog/log/opt-500w-v114/phase4-closeout-bjm8-04/collected/archive/)

| 档位 | ΔN < 0.05% | ΔE < 0.02% | 打印帧累计碰撞 < 0.20% | 末帧单步碰撞 < 0.20% |
| --- | --- | --- | --- | --- |
| 64×8 | 0.005723868775% | 0.006240596802% | 0.016900575989% | 0.045019685503% |
| 32×16 | 0.004058783070% | 0.003594341846% | 0.000088943290% | 0.139803362260% |
| 16×32 | 0.004371028808% | 0.004075355390% | 0.006292264845% | 0.024107340431% |
| 8×64 | 0.003983721549% | 0.005635805023% | 0.020416182031% | 0.072722789886% |

四项列最大值依次出现在 `64×8`、`64×8`、`8×64`、`32×16`，均通过严格不等式门禁。 [summary.csv](evidence/bjm8-p4-closeout-summary.csv)

### 3.2 产物与运行时身份

复用 Job `6509600` 构建的 `$D/frozen/cand-v114p4s-20261212`。归档实测 SHA 与独立历史锁 **6/6 相同**，对应 `dsmcFoam+`、`dsmcInitialise+`、`reconstructPar`、`libdsmcFoam+.so`、`liblagrangian+.so`、`libreconstruct.so`。归档的 solver 路径位于候选树，六份 `ldd` 中项目关键库均解析到候选树，生产 `$D` 产物零混入。正式作业归档的源码补丁和独立锁均与本地对应证据匹配。 [历史 SHA 锁](evidence/bjm8-p4-p2-m83.sha256) · [当轮实测 SHA](../../../../../worklog/log/opt-500w-v114/phase4-closeout-bjm8-04/collected/archive/artifacts.sha256) · [solver 路径](../../../../../worklog/log/opt-500w-v114/phase4-closeout-bjm8-04/collected/archive/solver.path) · [运行时 ldd 归档](../../../../../worklog/log/opt-500w-v114/phase4-closeout-bjm8-04/collected/archive/)

### 3.3 逐 rank CCX/NUMA 双射

Node 0 为 `m3cq0106`，Node 1 为 `m3cq0203`。两台主机的 NUMA 0 均占核 `0–127`，NUMA 1 占核 `128–255`。每节点有 32 个连续 8 核 CCX，CCX 编号 `c=0..31` 对应核域 `[8c, 8c+7]`。下表列全局 rank 闭区间。对每个单元格中的 rank `r`，以该格首 rank 为 `r0`、NUMA 起始核为 `n`（`0` 或 `128`）、每 rank 线程数为 `T`，实测核域为 `[n+(r−r0)T, n+(r−r0+1)T−1]`。例如 `32×16` 的 rank 16 在 Node 1 取 `128–143`，rank 24 取 `0–15`。 [ranks.csv](evidence/bjm8-p4-closeout-ranks.csv) · [Node 0 拓扑](../../../../../worklog/log/opt-500w-v114/phase4-closeout-bjm8-04/collected/archive/topology-m3cq0106.json) · [Node 1 拓扑](../../../../../worklog/log/opt-500w-v114/phase4-closeout-bjm8-04/collected/archive/topology-m3cq0203.json)

| 档位 | 每节点 rank | 每 rank 核域 | Node 0 NUMA 0 | Node 0 NUMA 1 | Node 1 NUMA 1 | Node 1 NUMA 0 |
| --- | --- | --- | --- | --- | --- | --- |
| 64×8 | 32 | 8 核 / 1 CCX | 0–15 | 16–31 | 32–47 | 48–63 |
| 32×16 | 16 | 16 核 / 2 CCX | 0–7 | 8–15 | 16–23 | 24–31 |
| 16×32 | 8 | 32 核 / 4 CCX | 0–3 | 4–7 | 8–11 | 12–15 |
| 8×64 | 4 | 64 核 / 8 CCX | 0–1 | 2–3 | 4–5 | 6–7 |

两臂四档共 240 条 rank 记录，两台机器每臂均以完整域无重叠覆盖 `0–255`。**Node 1 先 NUMA 1、后 NUMA 0 仍是严格双射**，每个 rank 落在合法 CCX 拼接域内，每个合法域恰好被用一次。实测各并行团队宽度与 `controlDict.openmpThreads`、`OMP_NUM_THREADS`、`I_MPI_PIN_DOMAIN` 一致，`64×8` 每 rank 恰占一个 CCX，其余三档均不跨 NUMA。本次 `serial_records=0`，冻结比较器仍对可选 `tid=0 team=1` 串行记录校验主核一致性。 [ranks.csv](evidence/bjm8-p4-closeout-ranks.csv) · [逐线程绑核与环境归档](../../../../../worklog/log/opt-500w-v114/phase4-closeout-bjm8-04/collected/archive/)

### 3.4 N1–N5、M1/M2 和 F1/F2

四个 IFB 臂的 Phase 4 开关和命中计数全部为零。120 个候选 rank 均为 `N1:1,N2:1,N3:1,N4:1,N5:1,D1:0`。逐 rank `n1Skip=500`、`n1Refresh=20`、**`n2Hit=499, n2Miss=1, n2Fallback=0`**、`n3Hit=500`，`n4Hit` 四档依次为 `507 / 505 / 505 / 504`。逐 rank 开关标志为 `m1DelBeforeUnpack=1`、`m2RelSendBeforeUnpack=1`、`f1CellWeight=24`、`f2OwnedCache=1`。下表均为候选臂内跨 rank 合计。 [ranks.csv](evidence/bjm8-p4-closeout-ranks.csv)

| 开关 | 计数口径 | 64×8 | 32×16 | 16×32 | 8×64 |
| --- | --- | --- | --- | --- | --- |
| N1 | n1Skip / n1Refresh | 32000 / 1280 | 16000 / 640 | 8000 / 320 | 4000 / 160 |
| N2 | n2Hit / n2Miss / n2Fallback | 31936 / 64 / 0 | 15968 / 32 / 0 | 7984 / 16 / 0 | 3992 / 8 / 0 |
| N3 | n3Hit / n3Fallback | 32000 / 0 | 16000 / 0 | 8000 / 0 | 4000 / 0 |
| N4 | n4Hit / n4Fallback | 32448 / 0 | 16160 / 0 | 8080 / 0 | 4032 / 0 |
| N5 | n5Hit / n5Parcels / n5Fallback | 293471 / 1378317066 / 31861 | 126087 / 997197578 / 6804 | 56029 / 746300408 / 2217 | 19598 / 489599066 / 609 |
| M1 | m1DelHits / m1DelParcels | 320 / 134541562 | 104 / 117026478 | 64 / 109754514 | 30 / 57568463 |
| M2 | m2RelHits / m2RelBytes | 320 / 16144987440 | 104 / 14043177360 | 64 / 13170541680 | 30 / 6908215560 |
| F1 | f1Hits | 32000 | 16000 | 8000 | 4000 |
| F2 | f2Hits | 32000 | 16000 | 8000 | 4000 |

实测每个候选 rank 均有迁移工作和字段活动，`N5`、`M1/M2`、`F1/F2` 均有真实正命中。`N5` 的部分回退保留在表中。`M1/M2` 的逐 rank 命中是局部操作计数，求解器 DLB 换主次数使用第 1 节事件口径。冻结判据按全局正命中与单 rank 工作资格分别检查，允许无搬运或无活跃工作的 rank 合法零命中。 [ranks.csv](evidence/bjm8-p4-closeout-ranks.csv) · [dlb.csv](evidence/bjm8-p4-closeout-dlb.csv)

## 4. 作业账目与止损复盘

节点分钟按每笔 `ceil(2 × elapsed_seconds / 60)` 结算。冻结方案 1 原始单作业授权上限为 `170` 节点分钟、最多 `1 JobID`，失败后须重新授权。下表累计 `371` 节点分钟上限采用本次任务交接给出的追加授权口径。`-04` 本地 manifest 显示该次新作业预留及上限均为 `140` 节点分钟。按交接台账，前 3 笔已结算 `231`，与 `140` 的合计恰为 `371`。各次 manifest 中的 `settled_node_minutes` 是本次提交上下文，累计台账按四笔逐项加总。 [冻结计划](../../plan/opt-500w-v114/20261212-phase4-500w-closeout-verify.md) · [正式作业 manifest](../../../../../worklog/log/opt-500w-v114/phase4-closeout-bjm8-04/collected/manifest.json)

| Job / run | 调度 | 求解 | 比较器 | 独立复核（本报告） | 本地依据 |
| --- | --- | --- | --- | --- | --- |
| `6522614` / `-01` | `FAILED 1:0`，`140 s / 5 节点分钟` | 双节点首样本校验 fail-fast，8/8 个 `verify.exit=1`，0 臂进入求解，求解机时为零 | 未形成比较器放行结果 | 核对主作业账目、8 臂退出记录和 `time.time_ns()` 异常，双节点 cgroup v1 真实样本、6/6 SHA 与候选运行时路径均有现场记录 | [manifest](../../../../../worklog/log/opt-500w-v114/phase4-closeout-bjm8-01/collected/manifest.json) · [accounting](../../../../../worklog/log/opt-500w-v114/phase4-closeout-bjm8-01/collected/accounting.psv) · [首臂归档](../../../../../worklog/log/opt-500w-v114/phase4-closeout-bjm8-01/collected/archive/64x8/64x8-IFB/) |
| `6523193` / `-02` | 交接记载 `CANCELLED`，`4388 s / 147 节点分钟` | 交接记载首臂 62/64 rank 报 `Invalid argument`，首臂挂起，取消止损 | 无放行结果可核 | 本地目录仅有提交包。可核实自写 `taskset -c` 与 `--cpus-per-task=1` 同用，调度、报错 rank 数及实耗待原始回执复核 | [本地提交包](../../../../../worklog/log/opt-500w-v114/phase4-closeout-bjm8-02/bundle/) |
| `6528477` / `-03` | `COMPLETED 0:0`，`2365 s / 79 节点分钟` | 39 分 25 秒跑完四档 8 臂，`8/8 solver.exit=0` | `0/8 PASS`，`full_batch_release_passed=false`，候选触发及调度身份、绑核审计均有错误 | 核对 8 份配置和原始候选计数，`120/120` rank 的 `N2` 均为 `0 hit / 0 miss / 500 fallback`。候选节点内存比 `88.37027%–99.79613%`，四档观察到正加速，该批只用于定位 | [manifest](../../../../../worklog/log/opt-500w-v114/phase4-closeout-bjm8-03/collected/manifest.json) · [summary](../../../../../worklog/log/opt-500w-v114/phase4-closeout-bjm8-03/collected/archive/summary.csv) · [audit](../../../../../worklog/log/opt-500w-v114/phase4-closeout-bjm8-03/collected/archive/audit.json) |
| `6531935` / `-04` | `COMPLETED 0:0`，`2189 s / 73 节点分钟`（36 分 29 秒） | 完成正式四档 8 臂，`8/8 solver.exit=0` | `8/8 PASS`，`full_batch_release_passed=true`，审计无错误 | 对照归档复核帧、物理量、节点内存、域双射、SHA、运行时路径与开关证据，符合正式门禁 | [manifest](../../../../../worklog/log/opt-500w-v114/phase4-closeout-bjm8-04/collected/manifest.json) · [accounting](../../../../../worklog/log/opt-500w-v114/phase4-closeout-bjm8-04/collected/accounting.psv) · [audit.json](evidence/bjm8-p4-closeout-audit.json) |

四笔累计台账为 **`304 节点分钟（5.07 节点时）`**，低于交接授权上限 `371` 节点分钟，余 `67` 节点分钟，按交接口径零超支。可用本地调度原件直接核验三笔合计 `157` 节点分钟，另 `147` 节点分钟使用任务交接值。`-02` 的 `collected/manifest.json`、`summary.csv` 和调度回执在本地未找到，追加授权原件也未见于本次所核归档。早期作业的独立人员签核以原始归档为准，本表独立复核列记录本次只读复核。 [-01 账目](../../../../../worklog/log/opt-500w-v114/phase4-closeout-bjm8-01/collected/accounting.psv) · [-03 账目](../../../../../worklog/log/opt-500w-v114/phase4-closeout-bjm8-03/collected/accounting.psv) · [-04 账目](../../../../../worklog/log/opt-500w-v114/phase4-closeout-bjm8-04/collected/accounting.psv)

- **Python 3.6 兼容。** `-01` 的首样本校验在交接记录标明的 Python `3.6.8` 环境调用 `time.time_ns()`，原始 `monitor.stdout` 留存 `AttributeError`。双机 `m3cq0205 / m3cq0403` 当时已写下正数 cgroup v1 样本，首值分别是 `43450368 / 12140544` 字节，两台采样器都以 0 退出。后续校验改用 `Decimal(str(time.time()))`，保留双分支、首样本 fail-fast、退出码传递和全窗断采门禁。 [`-01` 首臂日志](../../../../../worklog/log/opt-500w-v114/phase4-closeout-bjm8-01/collected/archive/64x8/64x8-IFB/monitor.stdout) · [`-04` 采样校验实现](../../../../../worklog/log/opt-500w-v114/phase4-closeout-bjm8-04/collected/archive/bjm8_p4close_ctl.py)
- **沿用 Wave 2 原生 Intel MPI 绑核。** 自写 `taskset -c` 对 rank 固定核域与 Hydra/Slurm 可用 cpuset 冲突的复盘口径来自 `-02` 交接。`-03` 与 `-04` 的脚本均恢复 `I_MPI_PIN=on I_MPI_PIN_DOMAIN="$threads" I_MPI_PIN_ORDER=compact`，并增加单臂 `720 s` 超时和 `30 s` 强制终止宽限。此入口用原生绑核，以逐线程记录校验域，避免自写 `taskset` 与调度 cpuset 叠加。 [`-02` 提交脚本](../../../../../worklog/log/opt-500w-v114/phase4-closeout-bjm8-02/bundle/p4close_job.sh) · [Wave 2 入口复盘](20261212-phase4-rebal-mem-direct-tail-report.md) · [`-04` 作业脚本](../../../../../worklog/log/opt-500w-v114/phase4-closeout-bjm8-04/collected/archive/p4close_job.sh)
- **以完整 `V-1.14` 字典生成两臂并复验比较器身份。** `-03` 直接沿用旧 `template/system/controlDict`。逐臂对比归档文件，`-04` 每臂补齐 `41` 个键、修正 `5` 个既有键的文本值，落实交接所述完整 `V-1.14` 配置覆盖。两次的 DLB 反馈策略也不同，故 `-03` 的四档加速不进入正式排名。原比较器还报调度身份不一致，并将 Node 1 每档首 rank 的合法 NUMA 1 域判为错误。`-04` 将 `--run-id` 经 `P4CLOSE_RUN_ID` 传给比较器，按正确作业名及路径核账，并对每台主机比较合法域集合、禁止重复、要求完整覆盖。新校验接受 NUMA 顺序置换，同时保留跨 CCX/NUMA 错配阻断。正式批次实际恢复 `N2` 命中并全绿，原 `-03` 失败判定留档。 [`-03` 样例字典](../../../../../worklog/log/opt-500w-v114/phase4-closeout-bjm8-03/collected/archive/64x8/64x8-IFB/system/controlDict) · [`-04` 样例字典](../../../../../worklog/log/opt-500w-v114/phase4-closeout-bjm8-04/collected/archive/64x8/64x8-IFB/system/controlDict) · [`-04` 比较器](../../../../../worklog/log/opt-500w-v114/phase4-closeout-bjm8-04/collected/archive/p4close_check.py)

## 5. 版本隔离与收口边界

主树为 `bca0e923`，业务源码差异为空。候选源码仍隔离于 `.worktrees/opt-500w-v114`，detached HEAD 为 `a606c70e`。本地重新计算该树相对 `bca0e923` 的业务补丁 SHA-256，与归档及正式作业 manifest 同为 `05472c8e9854803ea99858794cafd1b3482b11a2994b8e71f1457273998a402a`。线上 `$D` 按冻结计划和交接仍锁定 `V-1.14`，本起草任务只依据本地证据。 [冻结计划](../../plan/opt-500w-v114/20261212-phase4-500w-closeout-verify.md) · [隔离补丁](evidence/phase4-p2.patch) · [正式作业 manifest](../../../../../worklog/log/opt-500w-v114/phase4-closeout-bjm8-04/collected/manifest.json)

本次技术结论限于 `bjm8` 双节点、500w、500 步、种子 `412153` 和单轮配对。多重复性能统计、置信区间和显著性留待后续正式试验。报告已经 Astra medium 只读复核（0 阻断）并由 Neon 逐段核实末段版本声明后定稿；随后按用户拍板（`dc-20261213-p4closefinal`）补充第 1.1 节跨作业 `base-512x1` 加速比对照，并完成：① `.worktrees/opt-500w-v114` 12 文件补丁合入主树（diff SHA 与 `phase4-p2.patch` 一致）及本地 8 目标重编校验（6/6 `ldd`、3/3 `-help` `VERIFY_OK`，未自动 `git commit/push`）；② `bjm8` 生产 `$D` 原子发布升级至 `deploy-v114p4-20261213`（前置 `ROLLBACK_SELFTEST_OK`、20/20 `after.sha256` 与 6/6 `published.sha256`、`ldd` 及 3/3 `-help` 全绿，保留 `deploy-v114-20261212` 回滚点）；③ 按预览向 `doc/ops/sites/bjm8.md` 补充 3 条本站避坑记录。
