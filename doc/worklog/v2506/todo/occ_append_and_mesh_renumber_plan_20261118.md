# 两项后续优化的完整计划：反应后 occupancy 增量追加（O）与网格重编号（R）— 2026-11-18

**状态：仅计划。本文件没有改动源码、没有构建、没有提交任何作业。**
下文的"实测"指已有日志或本地只读测量，"估算"是由这些数字推出的，尚未验证。

- 基线二进制：build87b（`results/clean-20261101-build87b/`，远端 .so `ed0544b7`）。
- 测试算例（用户指定）：bjm8
  `/publicfs01/fs1-m8/home/m8s000774/users/xiao_chen_xiang/611/dsmcFoamPar/v1706/dlb-new/case/ltz-paper/ocm-moss3d/500wcell/m24o8`，
  24 rank × 8 OMP，**500 步**（`endTime 25e-4; deltaT 5e-6`，即该目录现行值）。
- 下文 `$D` = `/publicfs01/fs1-m8/home/m8s000774/users/xiao_chen_xiang/611/dsmcFoamPar/v1706/dlb-new`。
- **源码行号以主 checkout 的未提交工作树（build87b 对应源码）为准**，不是 V-1.11 提交。
  本文件写在 worktree 分支 `claude/project-overview-0c5054`，引用的 `results/`、`clean/`
  等文档在主 checkout 中。

## 0. 来源、历史核对与基线数字

### 0.1 这两项在工作日志里的状态

| 项 | 日志核对 | 结论 |
|---|---|---|
| O：反应后的第二次 `buildCellOccupancy()` 改增量追加 | 只在 `dlb_further_opt.md` §46.4 作为正确性场景出现；§46 做的是 build 子相位稀疏化（P1 负收益回退）；`detail_omp/stage18`（稀疏清零失败）、`stage25`（追加构建）是别的问题 | 没做过 |
| R：网格重编号 | `renumber/RCM/Cuthill/重编号` 在 `doc/`、`results/` 零命中；相近的是 §11.7 每步粒子按 cell 排序（move +37%，证伪）与 `dlb_weighted_partition_survey` R1 的 Hilbert SFC（分区对照组，未执行） | 没做过 |

### 0.2 基线（build87b 的 A/B 基线臂，`results/clean-20261101-build87b/performance-build87b/`）

| 指标 | 基线中位 [min,max]（s，500 步） |
|---|---|
| REAL | 858.32 [836.38, 866.46]，重复带 3.60% |
| loop wall max | 802.94 [780.35, 808.71] |
| move max | 382.85 [367.57, 394.37]，重复带 7.29% |
| build_occupancy max | 72.24 [71.78, 74.60]，重复带 3.92% |
| post max | 147.34，coll max 53.61 |

yb1 单次：build 72.24 s = reset 0.90 + count 25.57 + reduce 7.11 + fill 39.15；
`ordered/fallback = 1004/2`；末窗口每步 work 平均 1.41 s / 最大 1.60 s / 步墙钟 1.647 s。

### 0.3 统一纪律（沿用 clean.md §2.9 与 AGENTS）

1. 原始 m24o8 目录不就地改写；每臂从它独立复制，保存原件 md5 与逐臂 diff。
2. 正式性能：`profileSummary true; profileDetail false; moveDetailProfile false`，
   保留真实 autoDLB；每臂 ≥3 次，A/B 交错，**同一 slurm 作业、同一节点、同一绑核**顺序运行
   （沿用 build87b 轮 `cleanAB4` 的作业形态）。
3. 每次运行前记录 `which dsmcFoam+ / mpirun`、二进制 md5；replicated 路径不 `decomposePar`、不加 `-parallel`。
4. 每次运行必检：`Replicated mesh: initialized with 24 MPI ranks`、`OpenMP max threads = 8`、
   `Total Iterations = 500`、`End main`、stuck=0、无 fatal/NaN/MPI abort；N、E 落在历史带
   （N ≈ 1.868e8，E 8050.8–8053.0）。
5. 失败、超时、无收益的日志原样保留；单次快慢不作结论。
6. 判据优先用**同 run 的结构量与目标子相位**，总墙钟只在超出重复带时才作结论（`dlb_optimization_report.md` §1）。
7. 构建后三件套确认：日志含目标源文件编译行、`.so` 时间戳更新、`strings .so` 命中新开关名（§33.4、§45.16 的教训）。

---

## 1. 计划 O：反应后 occupancy 增量追加

### 1.1 现状（源码事实）

- `dsmcCloud.C:4099-4102`：碰撞之后，只要本步有反应就整表 `buildCellOccupancy()`。
- 反应模型只**新增**粒子（`dissociationQK.C:363`、`ionisationQK.C:308` 调 `addNewParcel`）或原地改 typeId，
  `reactions/` 下没有删除调用。
- 新增粒子经 `dsmcCloud::addParticle`（:2272）进入 `moveAppendedParcels_`，所以第二次 build 走
  "有序表 + 追加"分支（计入 ordered），但仍对全部粒子重新 count + fill。
- 已有通用增量例程 `appendReceivedToOccupancy(const List<dsmcParcel*>&)`（:1166）：
  按 cell 排序 → 分块 memmove → 更新 offsets → 重建 active/collision/owned 列表；
  超过 `replicatedMeshOverlapBuildThreshold`（0.1）回退完整重建；clean 轮 H4 已验证
  （自然 118 次 append 与完整重建一致）。**它目前只在异步迁移路径调用，生产不活跃**。

### 1.2 设计

1. **拆出核心例程**：把 :1166 中"校验 → 阈值回退 → 移位 → offsets → 派生列表"抽为
   `appendParcelsToOccupancy(const UList<dsmcParcel*>&, const bool requireOwned)`；
   原 `appendReceivedToOccupancy` 变为薄封装（保留 `markCurrent`）。
   **反应路径不得调用 `markCurrent`**：它会置 `dsmcOverlapOccCurrent_`，导致下一步迁移后的
   build 被跳过一次。
2. **水位线**：`moveAppendedParcels_` 在第一次 build 后不清空（含入流粒子）。在 `collisions()`
   之前记录 `label reactAppendMark = moveAppendedParcels_.size()`，之后只把
   `[mark, size)` 这一段传给核心例程。
3. **适用条件（任一不满足 → 走原 `buildCellOccupancy()`）**：
   - 开关开启；
   - `moveOrderedParcelsValid_` 在碰撞前后都为 true（否则 `addParticle` 走的是
     `invalidateParcelTraversalCaches()`，追加表不完整）；
   - `occupancyOrderedParcelsValid_` 在碰撞前为 true（flat 表是当前状态）；
   - `this->size() == 碰撞前 size + (appended.size() − mark)`（无删除、无漏记）；
   - 新增数 ≤ 阈值比例（复用 0.1）。
4. **副作用对齐**：追加完成后各标志必须与完整重建结束时一致——
   `occupancyOrderedParcelsValid_`、`cellOccupancyMaterialized_`（碰撞惰性物化，
   comm_further_opt §6.2 的根因点）、`occupancyThreadActiveCells_`、`moveOrdered*` 的有效性。
   实施第一步是把 `buildCellOccupancy()` 出口处的全部状态写成清单，逐项对照。
5. **开关**（controlDict，默认均为 false，生产行为不变）：
   - `reactionOccupancyAppend`：启用增量路径；
   - `reactionOccupancyAppendValidate`：每次追加后做一次完整参考重建并逐 cell 比对
     （count、offset 首尾、parcel 指针多重集、active/collision/owned 列表），仅调试用。
6. **计量**：`profileSummary` 下新增 `build_occupancy reaction append max [s]`、追加调用次数、
   回退次数、累计追加粒子数；增量时间仍计入 build_occupancy 总量，保证口径可比。

### 1.3 实施前审计（不通过则停止）

列出"反应结束 → 下一步迁移后 build"之间所有读 occupancy 的消费者，确认它们只依赖
核心例程维护的数据：`controllers_/boundaries_.controlAfterCollisions()`、`autoRebalance()`
的 cell 粒子数、`evolve_fields()`（dsmcVolFields 采样、cellMeasurements）、cell-block
`infoMeasurements()`、下一步 `controlBeforeMove` 与 `Cloud::move` 的有序遍历、迁移 classify。
任何一个依赖 `buildCellOccupancy()` 的其他副作用而无法等价 → 记录原因，方案关闭。

### 1.4 验证

| 阶段 | 算例 | 内容 | 通过标准 |
|---|---|---|---|
| O-L1 本地机制 | `zb-cylinder-react-validate/mpi4omp2` 与 `omp8`，300 步 | Validate 开启 | 每次追加与参考重建 0 mismatch；`End main`、stuck=0 |
| O-L2 本地回归 | 同上 | 开关 off / on 各跑 | off 与 build87b 行为一致；on 的 N、E、碰撞数在历史噪声带 |
| O-L3 边界 | 同上 | 阈值设极小强制回退；OMP=1；本步零反应 | 回退路径正常；无追加时不调用 |
| O-C1 远端正确性 | `pal-phd-3.3.1-react/template/mpi16_omp4_check` 派生，16×4，1250 步 ×2 | on（先一轮 Validate 短跑 100 步） | `End main`、stuck=0，N/E 在 build85–87b 带内（N ≈ 5.983e6，E ≈ 37.66–37.67） |
| O-P1 远端性能 | **m24o8，500 步** | 单二进制 build88，off×3 / on×3 交错，同作业同节点 | 见 1.5 |

O-P1 的两臂 controlDict 只差 `reactionOccupancyAppend` 一行；另保留一次 on + Validate 的
50 步短跑（不计入性能）证明生产规模下 0 mismatch。

### 1.5 收益估算与判据

- 估算：每次 build ≈ 72 ms（72.2 s / 1004）。增量例程含一次 23 MB offsets 拷贝、
  三遍 O(nCells) 串行扫描和指针 memmove，估计 20–30 ms。净省约 40–50 ms/步，
  即 **20–25 s，约 2.5%–3.2% 的主循环**（上界；重载 rank 的 build 是真实工作，在关键路径上）。
- 主判据（结构量，同量级不受总墙钟噪声影响）：
  1. `build_occupancy max` 下降 ≥25%（基线重复带 3.92%）；
  2. 追加次数 ≈ 500、回退次数 ≈ 0（DLB 事件步除外）。
- 次判据：loop wall max / REAL 的中位差与配对差。**总墙钟差若落在重复带（3.6%）内，
  只报告"子相位收益已证实、端到端未分辨"，不写作端到端加速**。
- 停止条件：主判据 1 不成立，或增量例程自身 > 40 ms/次（收益不足 1.5%）→ 开关保持默认 off，
  负结果归档；不为此改写 flat 表示层（§46 P2 的结论仍然有效）。
- 若追加例程的三遍 O(nCells) 扫描是主要成本，可选的后续（单独立项）：只对受影响 cell 更新
  派生列表。先看实测分项再决定。

### 1.6 归档

`results/occ-append-<date>-build88/`：`README.md`、`patches/source.diff`、`binary_hashes.txt`、
构建日志、`controls/`（原件 md5 + 逐臂 diff）、`correctness/`、`performance/<arm>/`
（solver.stdout、time.txt、slurm 脚本）、`timing.csv`、`gate.md`。
源码改动同时记入本文件的"实施记录"小节。

---

## 2. 计划 R：网格重编号（renumberMesh）

### 2.1 依据

- §11.6（1200w，m12o48）：interior trackToFace 单次成本在 rank 间差 1.57×，
  与粒子数相关系数 −0.66，日志自己的假设是 cache/访存。
- 本地只读测量（2026-11-18，`run/.../orion105km`，2,293,832 cells，与 500wcell 同为
  blockMesh + snappyHexMesh 流程；脚本 `doc/scripts/mesh_numbering_locality.py`）：

  | 量 | 值 |
  |---|---|
  | 内部面 \|owner−neighbour\| 中位 / p75 / p90 | 78 / 11,171 / 1,118,128 |
  | 编号差 > nCells/10 的内部面 | 17.8% |
  | 至少有一个邻居相差 > 65536 的 cell | 40.2% |
  | L0 面（背景网格） | 远跳 0% |
  | L1 面 / L2 面 | 远跳 27.3% / 39.6% |

  500wcell 的 L1+L2 占 58%（L0 2.46M / L1 2.80M / L2 0.57M，`mesh_family_50w_5000w_20261015.md`），
  且集中在物体周围。**500wcell 自身的数值须在 R-0 步现场测量，不能直接引用上表。**
- 与已证伪方案的区别：§11.7 每步付排序成本；6 月的 transition/geometry cache 是用查表换计算。
  重编号是一次性预处理，求解器零改动、每步零成本。

### 2.2 不利因素（预登记，避免事后解释）

1. §11.7 的论点"冷数据的量不变，只改访问序"对重编号部分成立：稀疏区每 cell 粒子少，
   每 cell 的数据足迹不会因编号变小。
2. 6 月 tet-walk 采样显示 tracking 含大量 lambda 计算（200 步 27 亿次），属计算密集。
3. v1706 的 `renumberMesh` 重排 cell 和 face，**不重排 points**（`orderPoints` 只分内部/边界点）；
   每 cell 读 8 个点，这部分局部性不变。
4. 重编号后 METIS 初始分区与 DLB 轨迹都会变，轨迹混沌（§45.15）会放大运行间差异。

因此预期收益区间是 move 0–15%（主循环 0–7%），**无收益是完全可能的结果**。

### 2.3 步骤

**R-0 现场取证（只读）**
- 记录原 m24o8 的 `constant/polyMesh` 文件清单与 md5、`checkMesh` 摘要（cells/faces/points、
  非正交、skewness）。
- 确认初始化方式：`dsmcInSolverFill true` 且无 `0/` 粒子云（若有任何按 cell 编号的输入——
  `0/` 下的 vol 场、`processor*/` checkpoint、cellOwner 文件——逐个列出并决定重映射或删除）。
- 对原网格运行 `mesh_numbering_locality.py`，保存输出。若远跳面比例 < 5%（即编号已经规整），
  **直接关闭本计划**。

**R-1 生成重编号副本**
- `cp -r`（不用硬链接）得到 `m24o8-renum`；在副本内：
  ```bash
  renumberMesh -overwrite > log.renumberMesh 2>&1
  ```
  `system/renumberMeshDict` 用 `method CuthillMcKee;`（默认）、`writeMaps true;`。
- v1706 的 `renumberMesh` 不处理 `cellLevel`/`pointLevel`/`level0Edge`/`surfaceIndex`
  （源码中无引用）：这些文件在副本里移入 `polyMesh/unused-prerenum/`，避免留下与新编号
  不一致的数据（dsmcFoam+ 非 AMR 运行不读它们；R-0 时用一次原网格短跑确认）。
- 校验：`checkMesh` 摘要与原网格逐项一致（数量与质量指标）；boundary patch 名称、面数一致；
  记录 `log.renumberMesh` 中 band 前后值；再跑一次 locality 脚本。
  **通过标准：远跳面比例下降一个量级；否则换 `method` 重做一次，仍不达标则关闭。**

**R-2 正确性（重编号副本，build87b，生产 controlDict 原样）**
- 500 步一次：0.3 的全部必检项；N、E 与基线带可比（统计等价，不要求逐位）。
- 额外核对：patch 受力/热流（`writeForceMoment`）与基线同量级；初始粒子数与基线一致
  （in-solver 填充按 cell 体积，编号变化只改变随机数消耗顺序）。

**R-3 机制诊断（单列，不计入性能结论）**
- 原网格与重编号各一次、100 步、`moveDetailProfile true`（仅此项打开），取 per-rank
  `trackWall/trackCall`、interior/nearWall per-call。
- 目的：直接看单次 track 成本是否下降、rank 间差异（1.57×）是否收窄。
  诊断运行有额外开销，其总时间不与 R-4 混用。

**R-4 生产 A/B（m24o8，500 步）**
- 同一二进制 build87b；臂 B0 = 原网格 ×3，B1 = 重编号 ×3，交错，同作业同节点同绑核。
- 两臂的 controlDict 与原件逐字节相同，唯一差异是 `constant/polyMesh`。

### 2.4 判据

| 结果 | 判定 |
|---|---|
| R-3 的 interior per-call 下降 ≥10%，且 R-4 的 `move max` 中位下降超过其重复带（7.3%），N/E 正常 | 机制与收益都成立：记录为预处理步骤建议，进入 5000wcell 等网格族复测；并据此重新评估大网格上的 tracking 数据布局方向 |
| R-3 有下降但 R-4 在噪声带内 | "机制存在、端到端未分辨"；按 `dlb_from_tpds.md` §8.3 可申请固定 DLB 事件的补充对照，否则收尾 |
| R-3 无下降 | 假设不成立，关闭；同时作为"大网格 move 成本差不是编号局部性造成"的证据归档 |

沿用项目的 3% 工程门槛（§45.9）：端到端 REAL 中位改善 < 3% 或配对差变号 → 不写作优化收益。

### 2.5 风险与回退

- 完全不动源码与原算例目录；回退 = 不使用副本。
- 重编号网格与旧 processor checkpoint、旧 cellOwner 输出不兼容：副本只做 fresh start。
- 若论文后续网格族（50w/5000w）要采纳，需在网格生成流程里固定加入该步并重新生成，
  不得混用编号前后的结果做对比。

### 2.6 归档

`results/mesh-renumber-<date>/`：`README.md`、`mesh/`（两份 locality 输出、checkMesh 摘要、
`log.renumberMesh`、renumberMeshDict、polyMesh md5）、`correctness/`、`diag-R3/`、
`performance/<arm>/`、`timing.csv`、`gate.md`、`binary_hashes.txt`。

---

## 3. 执行顺序与资源

| 序 | 工作 | 位置 | 估计机时 |
|---|---|---|---|
| 0 | 提交/冻结当前源码（build87b 对应的工作树）作为两项计划的共同基线 | 本地 | — |
| 1 | R-0、R-1（只读取证 + 生成副本） | bjm8 登录/计算节点 | renumberMesh 串行，< 1 h |
| 2 | O 的 1.3 审计 + 实现 + O-L1..L3 | 本地 | 无机时 |
| 3 | R-2、R-3 | bjm8 单节点 | ≈ 15 min + 2×5 min |
| 4 | R-4（6 次 500 步） | bjm8 单节点一个作业 | ≈ 3 h（上轮同形态 172 min） |
| 5 | O-C1、O-P1 | bjm8 单节点 | ≈ 1 h + ≈ 3 h |

R 不依赖 O 的代码，二者可并行推进；两组 A/B 各带自己的基线臂，**不跨作业、跨节点拼接数字**。
O 与 R 都通过后，再做一次"O 开启 + 重编号网格"的 3+3 组合确认，不提前假定收益可加。

## 4. 实施记录

执行方式：Sonnet 5.5（high）子代理实施，主会话在检查点评估放行。过程原始记录：
`results/mesh-renumber-20261118/worklog.md`（R）、`results/occ-append-20261118/worklog.md`（O）。

### 4.1 R-0 / R-1 完成（2026-11-18，bjm8；未提交任何求解器作业）

**R-0 现场事实**（原 m24o8 只读，作业前后 stat 一致）

- 网格：5,822,470 cells / 17,673,723 faces（内部 17,436,837）/ 6,081,800 points，ascii。
- 无 `0/`、无 `processor*/`；`dsmcInSolverFill true`、`startTime 0`；fresh start 没有按 cell 编号的输入。
- `system/` 16 个文件 md5 与 `results/clean-20261101-build84/controls/m24o8-original` 一致（现行值未变）。
- 原网格编号（500wcell 自身实测）：远跳面（编号差 > nCells/100）**17.67%**；L1 25.5%、L2 38.6%、L0 0%；
  35.4% 的 cell 有编号差 > 65536 的邻居。高于 5% 的关闭阈值 → 计划 R 继续。

**与计划不符、已更正的三点**

1. `dsmcFoam+` 经 `createDynamicFvMesh.H` 构造 `dynamicRefineFvMesh`，**启动时读 `cellLevel/pointLevel/level0Edge`**
   并写 `sets/protectedCells`。计划 §2.3 R-1"移走层级文件"的前提不成立。处置：用 cellMap 把
   `cellLevel` 重映射后放回（点未重排，`pointLevel/level0Edge` 原样可用）；探针程序验证重映射版的
   受保护 cell 集合经 cellMap 映回后与原网格**完全相同**（105,670），而缺失层级文件时为 201,989（启动路径不同，不采用）。
2. v1706 的 `renumberMesh` 不加 `-dict` 不读 `renumberMeshDict`。正式命令：
   `renumberMesh -overwrite -dict $PWD/system/renumberMeshDict`（首次无 dict 的尝试保留为 `m24o8-renum-attempt0-nodict`）。
3. `moveDetailProfile` 受 `profileDetail` 约束，R-3 需同时打开两者。

**R-1 结果**（CuthillMcKee，作业 5622615，41 s，峰值 4.06 GB）

| 指标 | 原网格 | CuthillMcKee |
|---|---|---|
| band | 5,460,287 | 45,457 |
| 远跳面（> nCells/100） | 17.67% | 0.00% |
| 有 > 65536 邻居的 cell | 35.39% | 0.00% |
| 编号差 p50 / p90 | 105 / 3,207,269 | 30,900 / 44,332 |
| 编号差 ≤ 8 的面 | 41.7% | 15.2% |
| 编号差 ≤ 1024 的面 | 62.3% | 22.0% |

checkMesh 两份摘要数量与质量指标一致（Mesh OK）；cellMap 为置换、pointMap 恒等。
远端副本：`$D/case/ltz-paper/ocm-moss3d/500wcell/renum-20261118/{m24o8-orig,m24o8-renum}`（实体复制）。

**检查点评估（主会话）**

- 通过标准（远跳面降一个量级）达到，层级文件处置正确，放行后续。
- **新风险**：CuthillMcKee 消除了远跳，但把近邻局部性也打散了（中位编号差 105 → 30,900；
  L0 背景块原本是规整的字典序）。它对 L2 级缓存可能更差，净效应不可预判——这是方法本身的性质，
  不是本计划想检验的"修复 snappy 细化 cell 的散乱编号"。
- **计划修订**：增加第三种编号 **Hilbert 空间填充曲线**（按 cell 中心排序，经 `manual` 方法喂给
  `renumberMesh`），它同时保持近邻与远邻局部性。R-3 改为三网格（orig / CM / Hilbert）各 100 步诊断，
  按 interior per-call 结果决定 R-4 带哪一种（或两种）进入 500 步 A/B。
- R-2 并入流程：R-3 的 100 步运行同时充当新网格的首次正确性冒烟，R-4 每臂照 §0.3 逐项检查；
  不再单独花一次 500 步。

### 4.2 O 阶段 1 完成：基线冻结、隔离构建、§1.3 审计（2026-11-18，本地）

**基线**
- 主 checkout 相对 V-1.11 的源码差异为 13 个已跟踪文件（无未跟踪源文件），已原样导入 worktree；
  13 个文件 md5 与主 checkout 一致；`git diff HEAD -- src applications` 的 md5（`972e5e68…`）与
  `results/clean-20261101-build87b/patches/source.diff` 相同 → **worktree 源码 = build87b 源码**。
- 提交：`bd1e69a`（源码快照）、`48c5599`（计划与脚本）、`98562c3`（隔离构建脚本）。主 checkout 未被改动。
- 隔离构建：`doc/scripts/env-worktree.sh` + `doc/scripts/build-worktree.sh`，产物只落在 worktree 的
  `platforms/`；全量构建 87 s，`dsmcFoam+` md5 `42f94ddb…` 与主 checkout 现有二进制逐字节相同。

**冒烟（`zb-cylinder-react-validate/mpi4omp2` 副本，300 步，两次）**
- final particles 1,957,960 / 1,957,432，Total energy 1.961947e-3 / 1.961890e-3，stuck=0，End main ——
  与历史参考（1,957,830 / 1.9622e-3）在噪声内。build_occupancy max 3.94 / 3.72 s，ordered/fallback 309/2、305/2。

**既有问题（与本计划无关，但影响本地验证方式）**
- 默认 `FOAM_SIGFPE` 下，build87b 基线在该算例第 30 步于 `dsmcReplicatedMesh::autoRebalance()` 触发
  FPE_FLTINV（向量化比较遇到 NaN 操作数）；主 checkout 自己的二进制同样复现。上面两次冒烟是在
  `unset FOAM_SIGFPE` 下取得的（偏离已记录）。clean.md §3.4 第 8 条记过"人工配置 4-rank 后段 SIGFPE"，
  应是同一问题。阶段 2 顺带定位 NaN 来源变量（只定位、单独报告，不混入 O 的补丁）。

**§1.3 审计结论**（全文 `results/occ-append-20261118/audit_1.3.md`）
- 可行：未发现依赖完整重建其他副作用而无法等价的消费者。反应只新增（`dissociationQK`、`ionisationQK`），不删除。
- m24o8 现场配置核对（主会话，用 R-0 拷回的原件）：边界只有 deletion / diffuseWall / freeStreamInflow，
  无 controllers，物种 N2 O2 NO N O（无 e-），`writeRatesToTerminal no` → 审计中列出的风险消费者都不在该算例。
- 对 §1.2 设计的修订（采纳）：
  1. 追加成功后必须把 `occupancyOrderedParcelsValid_` 置回 true（碰撞中 `addParticle` 已把它置 false；
     不恢复会让 DLB 权重读到全零、info/采样静默走慢路径）；
  2. 反应路径不调 `markCurrent`，回退直接调 `buildCellOccupancy()`；
  3. size / 水位线 / valid 的快照取在 `collisions()` 之前；
  4. 不清空 `moveAppendedParcels_`（下一步 `Cloud::move` 靠它复用有序表）；
  5. 要求 OMP 线程 > 1 且 openmpMove 开启；存在 `e-` 时自动关闭；
  6. 本步零新增粒子（只有 typeId 类反应）时什么都不做——现状会做一次纯浪费的完整重建；
  7. Validate 模式补上 active/collision/owned 列表与出口标志的比对。
- 更正计划 §1.2 第 2 点的理由：标准流程里入流粒子在 `Cloud::move` 内已并入有序表，第一次 build 后
  `moveAppendedParcels_` 通常为空；水位线仍保留（电子回填、轴对称克隆等会在碰撞前追加）。
- 不等价项：cell 内粒子顺序与浮点求和顺序 → 统计等价，不是逐位相同。

**检查点评估（主会话）**：放行实现。两点要求——
(a) 本地 zb 算例 300 步只有约 5–9 次反应后重建，覆盖太薄：本地验证必须另造反应更密的运行
（加长或提高来流条件的派生副本），并以 Validate 的 0 mismatch 为判据；
(b) 第一版保持与完整重建完全等价（不提前裁剪派生列表），先在 m24o8 实测追加例程的分项耗时。

### 4.3 用户指示：本地不做运行，验证全部移到 bjm8（2026-11-18）

- 本地算例配置与当前代码不配套；§4.2 记录的本地第 30 步 SIGFPE 归因于此，**不作为代码缺陷结论**，
  相关本地日志仅存档。§4.2 的本地冒烟数字同样只作"隔离构建链可用"的旁证，不作正确性依据。
- 计划 §1.4 的 O-L1/L2/L3（本地）作废，改为远端：
  - 隔离远端构建树 `$D/wt-occ-append-20261118/`（不动 `$D/src`、`$D/platforms`）：先用未改动的基线源码
    复现 build87b 以验证构建链，再构建 build88；
  - 正确性：`mpi16_omp4_check` 派生，C0（off，1250 步）、C1（on + Validate，追加 ≥ 200 次且累计 ≥ 1e4 粒子，
    0 mismatch）、C2（on，1250 步 ×2）、强制回退与 DLB 触发步；
  - m24o8 机制确认：M1（on + Validate，50 步）、M2（同一作业 off→on→off 各 100 步，取追加例程分项耗时，
    对照 §1.5 的停止条件）；通过后才进 500 步 O-P1。
- 本地只做代码实现与编译检查。SIGFPE 附带任务降级为源码静态说明。

### 4.4 R 阶段 2：Hilbert 副本与 R-3 三网格诊断（2026-11-18，作业 5622946，节点 m4cm1007，冻结 build87b）

**Hilbert 副本**（`renum-20261118/m24o8-hilbert`，`manual` 方法，列表语义 new→old）：cellMap 与请求顺序逐项相等，
pointMap 恒等，checkMesh 与原网格一致，层级文件重映射后受保护 cell 集合与原网格相同（105,670）。

| 局部性指标 | 原编号 | CuthillMcKee | Hilbert |
|---|---|---|---|
| 编号差 ≤ 8 的面 | 41.7% | 15.2% | 58.5% |
| 编号差 ≤ 1024 的面 | 62.3% | 22.0% | 91.9% |
| 远跳面（> nCells/100） | 17.67% | 0.00% | 1.87% |
| 中位 / p90 编号差 | 105 / 3,207,269 | 30,900 / 44,332 | 5 / 508 |
| RCB 24 块内邻居编号差 p90（替代指标） | 3.2e6 | 4.4e4 | 468 |

**R-3 结果**（各 100 步，`profileDetail true; moveDetailProfile true`，其余与生产 controlDict 相同；四臂均
24 ranks / 8 threads / `Total Iterations = 100` / `End main` / stuck=0；总 track 调用数四臂相同 2.318e10）

| 指标 | d-orig | d-orig2（重复） | d-cm | d-hilbert |
|---|---|---|---|---|
| interior 单次 track 成本 iCall（µs，按调用数加权） | 0.3181 | 0.3184 | 0.3424 | 0.3486 |
| 相对 orig 均值 | — | +0.09% | **+7.58%** | **+9.53%** |
| 等负载回归后相对 orig | — | — | +9.6% | +9.3% |
| move max（s） | 83.35 | 82.68 | 89.87 | 88.25 |
| loop wall max（s） | 162.06 | 161.19 | 164.47 | 167.56 |
| build_occupancy max（s） | 13.61 | 14.20 | 15.62 | 13.20 |

（主会话已对照四份原始 stdout 抽查 move max、loop wall、迭代数与 per-rank 表，与汇总一致。）

**检查点评估（主会话）**

1. **两种重编号都让单次 track 变慢 7.6%–9.5%**，重复噪声只有 0.1%，等负载下同样成立。
   按 §2.4 第三行，CuthillMcKee 与 Hilbert 关闭，**不进入 R-4**。
2. 这同时是一个有用的负结果：把远跳面从 17.7% 降到 0–2%、中位编号差从 105 降到 5，tracking 没有变快。
   "500wcell 的 move 成本差来自 cell 编号散乱"这一假设，在这两种编号下不成立。
3. 但这两种编号都**同时改动了背景块（L0，占 42%）**原本规整的编号，混入了两个因素：
   (a) L0 原来是 i-j-k 字典序，x 方向邻居编号差为 1，来流沿 +x；
   (b) `renumberMesh` 不重排 points，L0 的 cell 顺序原本与 point 顺序一致，重排 cell 后两者错位。
   所以现有数据还不能回答计划最初的问题："只修复 snappy 细化 cell（L1/L2）的散乱编号"有没有用。
4. **追加一次、也是最后一次判别**：构造"父块字典序"编号——L0 cell 保持原相对顺序，L1/L2 及边界层 cell
   按其所在背景块 cell 的字典序位置插回（块内按 Morton 序），只消除远跳、不动 L0。一个作业内跑
   d-orig3 → d-plex → d-plex2 → d-orig4 各 100 步。预登记判据不变：interior iCall 相对 orig 下降 ≥10%
   才进 R-4；否则计划 R 整体关闭，不再尝试其他编号。

### 4.5 O 阶段 2：实现、远端隔离构建、正确性与 m24o8 机制确认（2026-11-18，bjm8）

**实现**：commit `5c613b4`（`dsmcCloud.{C,H}`，+716/−75）。开关 `reactionOccupancyAppend`、
`reactionOccupancyAppendValidate` 默认 false。`appendReceivedToOccupancy` 拆为共用核心
`appendParcelsToOccupancy` + 薄封装；反应路径入口 `updateOccupancyAfterReactions`，§4.2 的 7 条修订全部实现。
第一版与完整重建保持等价：只去掉了 `oldOff` 整表拷贝，派生列表的两遍串行扫描未动。
主会话复核了入口函数：守卫条件、零新增跳过、不调 `markCurrent`、不清空 `moveAppendedParcels_`、
成功后置回 valid 标志，均与审计一致。

**远端隔离构建**（`$D/wt-occ-append-20261118/`，未动 `$D/src`、`$D/platforms`）
- 基线源码 `bd1e69a` 复现 build87b：`dsmcFoam+` 的 `.text` 段相同，md5 差异只来自 88 字节的路径字符串；
  `libdsmcFoam+.so` 814,905 条指令反汇编一致 → 构建链可信。
- 最终二进制 b88b：`dsmcFoam+` `0401ce57…`，`libdsmcFoam+.so` `55893984…`。
- 远端 `FOAM_SIGFPE` 开启，全部运行未中止；本地第 30 步 SIGFPE 不在远端复现（与 §4.3 一致）。

**正确性：`mpi16_omp4_check` 派生，16×4**（历史带 N ≈ 5.983e6，E 37.66–37.67；全部 End main、stuck=0）

| 运行 | 步数 | N | E | build_occupancy max [s] | ordered/fallback |
|---|---|---|---|---|---|
| C0 off | 1250 | 5,981,730 | 37.66035 | 8.38 | 2510/2 |
| C2 on r1 | 1250 | 5,983,744 | 37.67296 | 4.21 | 1266/2 |
| C2 on r2 | 1250 | 5,983,649 | 37.67081 | 4.36 | 1260/2 |
| C2 on（b88b） | 1250 | 5,983,012 | 37.66909 | 4.27 | 1268/2 |

on 与 off 的 N 差 ≤ 0.034%；move max 60.7–65.7 s 对 62.6 s（没有退回慢路径）；追加/回退/late = 1247–1248 / 0 / 0。

**逐次比对（Validate，全部 0 mismatch）**

| 运行 | 步数 | 追加次数（rank max） | 累计追加粒子 | 形态 单cell / 多cell / 同cell多个 | 比对次数 |
|---|---|---|---|---|---|
| C1 pal-phd | 300 | 297 | 166,568 | 374 / 2207 / 971 | 3030 |
| C3 阈值 1e-9（强制回退） | 100 | 0（98 次阈值回退） | 0 | — | 782 |
| M1 m24o8 24×8 | 50 | 50 | 239,393 | 18 / 468 / 343 | 486 |

C1 中 DLB 在第 50、100、…、300 步触发，rebalance 之后的追加同样 0 mismatch。
"count 1→2 / 0→1"形态为 0 是必然的（能发生反应的 cell 至少已有 2 个粒子）。

**m24o8 机制确认 M2**（同一作业 off → on → off，各 100 步，节点 m4cm0708）

| 运行 | build_occupancy max [s] | ordered/fallback | move max [s] | loop wall max [s] |
|---|---|---|---|---|
| off-a | 13.56 | 201/2 | 73.86 | 152.64 |
| on | 10.73（其中追加 0.96） | 101/2 | 73.50 | 154.08 |
| off-b | 13.67 | 201/2 | 72.90 | 152.09 |

追加 100 次、回退 0 次；单次追加 ≈ 9.6 ms（排序 0.09 / 移位 2.4 / offsets 2.7 / 派生列表 4.9 ms）。

**检查点评估（主会话，已对照原始 stdout 复核上表）**

1. 正确性与机制成立：三个算例形态下逐次比对 0 mismatch，on/off 的 N、E 在历史带内。
2. 停止条件未触发：单次追加 9.6 ms，低于 40 ms 上限。
3. **收益比计划 §1.5 的估算小**。估算假设两次 build 各约 72 ms，实测被替换掉的反应后 build 只有约 38 ms
   （它紧跟第一次 build，数据仍在缓存里），第一次 build 才是贵的那次。净省约 29 ms/步：
   build_occupancy −21%（100 步口径），折合主循环约 1.8%，**低于 3.6% 的重复带**；
   100 步的 loop wall 也没有可分辨的变化（154.1 对 152.1–152.6）。
4. 因此对 O-P1 的预期更正为：主判据 1（build max 下降 ≥ 25%）可能差一点不达标，端到端大概率"未分辨"。
   仍按计划执行 500 步 3+3，以实测为准；判据不事后放宽。
5. 放行 O-P1，并补两类回归：共用核心被重构过，需重跑异步路径的 H4 回归；守卫路径（OMP=1、`-parallel`）各跑一次。

### 4.6 R 阶段 3：父块字典序（plex）判别与计划 R 关闭（2026-11-18，作业 5624330，节点 m4cm0906）

**plex 编号**（`renum-20261118/m24o8-plex`）：L0 的 2,456,608 个 cell 相对顺序与原编号完全相同（背景块公式先用全部
L0 cell 验证：key 沿原编号严格递增）；L1/L2 与边界层 cell 按所在背景块位置插回、块内 Morton 序。
cellMap = 请求顺序，pointMap 恒等，checkMesh 一致，受保护 cell 集合映回后与原网格相同。

| 指标 | 原 | CuthillMcKee | Hilbert | plex |
|---|---|---|---|---|
| L0-L0 面编号差为 1 的占比（流向邻居紧邻） | 0.332 | 0 | 0.310 | 0.332 |
| L1-L1 面编号差 中位 / p90 | 15 / 3,522,012 | 24,588 / 43,801 | 5 / 547 | 4 / 57,197 |
| L2-L2 面编号差 中位 / p90 | 12 / 2,677,497 | 26,217 / 43,842 | 5 / 201 | 4 / 620 |
| 远跳面（> nCells/100） | 17.67% | 0.00% | 1.87% | 9.29%（带宽 62,565；按 65,536 阈值为 0） |
| 连续 L0 cell 的最小顶点编号差 中位 / p90（cell 与 point 顺序一致性） | 1 / 1 | 20,366 / 23,538 | 108 / 22,381 | 1 / 1 |

**第二轮诊断**（原编号与 plex 各两次，各 100 步；环境、绑核、二进制、controlDict 三行 diff 与第一轮相同；
八个运行全部 End main、stuck=0、总 track 调用数 2.318e10）

| 轮次（节点） | 臂 | interior iCall（µs） | 相对该轮 orig 均值 | move max（s） |
|---|---|---|---|---|
| 1（m4cm1007） | orig / orig2 | 0.3181 / 0.3184 | — | 83.35 / 82.68 |
| 1 | CuthillMcKee | 0.3424 | +7.6% | 89.87 |
| 1 | Hilbert | 0.3486 | +9.5% | 88.25 |
| 2（m4cm0906） | orig3 / orig4 | 0.3169 / 0.3171 | — | 83.35 / 82.89 |
| 2 | plex / plex2 | 0.3168 / 0.3169 | −0.07% / −0.04% | 82.73 / 82.68 |

（主会话用独立脚本从四份原始 stdout 的 per-rank 表重算了第二轮的加权 iCall，与上表一致。）

plex 两次的 loop wall 比 orig 低 4.4%–4.8%，但差值出在 comm 与 post 阶段，同一编号的重复里这两项本身就有
5–20% 的离散；move max 与单次 track 成本都没变。**不作为收益记录。**

**检查点评估与最终判定（主会话）**

1. 预登记判据（interior iCall 下降 ≥ 10%）：plex 为 −0.07% / −0.04%，未达到。
   **计划 R 整体关闭，R-4（500 步 A/B）不执行。** 对照 §2.4：第三行成立。
2. 对最初问题的回答：在 500wcell / m24o8 / build87b / bjm8 上，只修复细化 cell 的散乱编号、不动 L0，
   单次 track 成本不变；把 L0 也重排（CM、Hilbert）则变慢 7.6%–9.5%。
   **move 的单次成本不由 cell 编号的散乱程度决定**——细化区编号从"p90 = 350 万"改到"p90 = 620"，成本纹丝不动。
3. 由此得到的两条可引用结论：
   - §11.6 观察到的 interior 单次成本随 rank 变化（与粒子密度负相关），不是 cell 编号局部性造成的，
     这条解释可以排除；大网格上"tracking 数据布局重排"方向因此失去主要依据，不建议立项。
   - 不要对该网格族使用 `renumberMesh` 的 CuthillMcKee 或按 cell 中心的空间填充曲线重排：会破坏
     背景块"字典序与来流方向对齐"和"cell 顺序与 point 顺序一致"这两个现有性质中的至少一个，代价是 move +6%–8%。
     两个因素各自的贡献这几次运行分不开。
4. 适用范围与未覆盖：每种编号只有 1–2 次 100 步运行、两个节点；没有 500 步、没有 50w/5000w 网格、
   没有试重排 points；100 步包含第 50 步首次 DLB 之前、分区强依赖编号的阶段。结论限于"机制判据"，
   不是端到端性能结论。
5. 归档：`results/mesh-renumber-20261118/`（README.md、gate.md、diag-R3/、diag-R3b/、mesh/）。
   远端 `renum-20261118/` 实占 8.1 GB，可清理项清单见 README §6（未删除，待用户决定）。
   备注：原 m24o8 的 polyMesh 硬链接计数从 96 升到 110，来自 O 的 m24o8 派生臂（按约定硬链接大网格文件），
   原件 md5、inode、mtime 未变。

### 4.7 远端 `renum-20261118/` 清理（2026-11-18，用户指示）

已删除：两个失败尝试（`m24o8-renum-attempt0-nodict`、`m24o8-hilbert-attempt0-noorder`）、八个诊断臂
（`d-orig`、`d-orig2`、`d-orig3`、`d-orig4`、`d-cm`、`d-hilbert`、`d-plex`、`d-plex2`）、中间件 `hilbert/`、`plex/`、
三个重编号副本（`m24o8-renum`、`m24o8-hilbert`、`m24o8-plex`）。
保留：`m24o8-orig`（1.2 GB）以及脚本、`logs/`、`mesh-md5/`、`probe/`、`tools/`、`scripts-dicts/`。
目录体积 8.1 GB → 1.2 GB。全部诊断 stdout、网格 md5、locality 输出此前已拷回本地 `results/mesh-renumber-20261118/`。
清理后原 m24o8 的 `polyMesh/owner` md5 未变（`2cc7f981…`），mtime 仍为 2026-10-08。
重编号副本如需重建：`m24o8-orig` + 本地 `scripts/` 中的排序脚本与 `renumberMesh -dict` 命令即可复现。

### 4.8 O 阶段 3：O-P1（m24o8，500 步，3+3）与补充回归（2026-11-18，作业 5624795，节点 m4cl1208）

**设置**：单二进制 b88b（`5c613b4`，`dsmcFoam+` md5 `0401ce57…`）；off 臂 controlDict 与原件逐字节相同
（不写开关，默认 false），on 臂只多一行 `reactionOccupancyAppend true;`；同一作业、同一独占节点、同一绑核，
顺序 off1 on1 off2 on2 on3 off3；`profileSummary true`、`profileDetail false`，真实 autoDLB（各臂 3 次 rebalance）。

**逐次结果**（主会话从六份原始 stdout 与 time.txt 独立提取；全部 24 ranks / 8 threads /
`Total Iterations = 500` / `End main` / stuck=0）

| 臂 | REAL [s] | loop wall max | build_occupancy max | move max | post max | coll max | N | E |
|---|---|---|---|---|---|---|---|---|
| off1 | 853.65 | 795.37 | 73.78 | 372.89 | 144.89 | 57.92 | 186,796,412 | 8051.759 |
| on1 | 804.13 | 748.22 | 44.86 | 359.36 | 134.81 | 46.19 | 186,781,126 | 8051.492 |
| off2 | 841.00 | 785.76 | 74.87 | 384.95 | 157.46 | 55.18 | 186,794,106 | 8051.364 |
| on2 | 812.60 | 756.22 | 44.75 | 362.77 | 144.59 | 53.16 | 186,784,549 | 8051.480 |
| on3 | 807.36 | 752.21 | 45.17 | 372.08 | 145.38 | 47.48 | 186,719,284 | 8050.847 |
| off3 | 852.02 | 796.74 | 74.42 | 390.85 | 157.77 | 57.37 | 186,826,530 | 8052.417 |

| 指标 | off 中位 [min,max] | on 中位 [min,max] | Δ中位 | 重复带 off / on |
|---|---|---|---|---|
| REAL | 852.02 [841.00, 853.65] | 807.36 [804.13, 812.60] | **−5.24%** | 1.50% / 1.05% |
| loop wall max | 795.37 | 752.21 | −5.43% | 1.40% / 1.07% |
| build_occupancy max | 74.42 [73.78, 74.87] | 44.86 [44.75, 45.17] | **−39.7%** | 1.48% / 0.93% |
| move max | 384.95 | 362.77 | −5.8% | 4.81% / 3.54% |

- 配对差（on − off）：REAL −49.5 / −28.4 / −44.7 s（−5.8% / −3.4% / −5.2%），三对同号；两臂 REAL 区间不重叠。
- 追加计数（每个 on 运行）：追加 500 次、阈值回退 0、守卫回退 0、late 0；零新增跳过 90 / 163 / 123（rank max）；
  ordered/fallback 由约 1003/2 变为约 503/2。
- 单次追加 8.6–8.8 ms（500 次合计 max rank：排序 0.1 / 移位 1.8 / offsets 0.4 / 派生列表 2.4 s）。
- N 差 ≤ 0.06%，E 8050.85–8052.42，均在历史带内（on3 的 E 8050.847 在下沿）。

**补充回归（pal-phd，16 rank，b88b）**
- 异步路径 H4 回归：8 个 100 步短跑（无自检 / empty / singleCell / lastCell，各在开关 off 与 on + Validate 下）
  全部通过：`replicatedMeshOverlapBuildValidate` 下 0 mismatch，自检 `ranks ok 16/16`、layout errors 0，
  parcelsOut = parcelsIn；开关 on 时反应追加与异步追加同步工作（98–99 次追加，0 mismatch）。
- OMP=1（16×1，on + Validate，300 步）：297 次全部走守卫回退、0 次追加、2876 次比对 0 mismatch，End main。
- 标准 decomposed（`decomposePar` + `-parallel`）：**未能验证**——模板无 `0/` 初始场（用求解器内填充），
  求解器启动即报缺 `dsmcSigmaTcRMax`；未人工构造初始场，记录为未覆盖。
- `e-` 守卫：仅代码走查。

**检查点评估与最终判定（主会话）**

1. 计划 §1.5 判据：主判据 1（build 下降 ≥ 25%）**通过**（−39.7%，两臂重复带 < 1.5%）；主判据 2（追加 ≈ 500、回退 ≈ 0）
   **通过**；停止条件（单次 > 40 ms）未触发（8.7 ms）。
2. **更正 §4.5 第 3 点**：那里由 100 步运行推得"被替换的 build 约 38 ms、净省约 1.8%"，是错的——
   100 步里两次一次性的大重建（初始分配与 DLB）被摊进了每步平均。500 步实测：build 从约 148 ms/步降到约 90 ms/步，
   净省约 59 ms/步（29.3 s，约 3.7% 的主循环），与 §1.5 的原始估算同量级。
3. 端到端：REAL 中位 −5.24%，超出两臂各自的重复带（1.5% / 1.05%），区间不重叠，三对配对差同号。
   按 §1.5 的口径，这**超出了"端到端未分辨"的范围**，可以记为"本作业内观察到端到端下降"。
   同时保留两条限制，不写成已确认的生产加速比：
   - 只有一个作业、一个节点（m4cl1208）；没有第二个节点的重复；
   - 墙钟下降 44–45 s 中，build 直接解释约 29 s；其余落在未改动的阶段（move −22 s、post −13 s 等，
     各阶段 max 取自不同 rank，不能直接相加）。末窗口每步平均 work 由 1.410 s 降到 1.335 s（−5.4%）与总量一致，
     但其余部分的成因（少一遍全量扫描后缓存/内存带宽压力减小，是猜测）未验证。
4. 正确性：三种形态逐次比对 0 mismatch（pal-phd 同步/异步、m24o8），on/off 的 N、E 在历史带；
   未覆盖项为 decomposed `-parallel` 形态与 `e-` 物种（两者由守卫回退完整重建，前者未实跑）。
5. **结论：计划 O 完成并通过。** 开关保持默认 false（生产行为不变），是否在生产配置中启用由用户决定；
   建议启用前在另一节点族（m4cm）再做一次同形态 3+3 作为独立重复。

归档：`results/occ-append-20261118/`（README.md、gate.md、analysis.md、timing.csv、patches/source.diff、
binary_hashes.txt；原始 stdout 在 `remote/` 下，未入库）。

## 5. 总结（2026-11-18）

| 计划 | 结果 | 判定 |
|---|---|---|
| O：反应后 occupancy 增量追加 | 主判据在三个作业、三个节点上都成立：build_occupancy −39.7%（O-P1）、−38.6% / −38.3%（§4.10，原网格 / plex）；追加 500/500、回退 0；逐次比对 0 mismatch。**端到端 REAL：O-P1 −5.24%，§4.10 的四个独立对比为 −1.40% / −1.79% / −0.5% / −3.3%**，方向全部为负但多数在重复带内 | **通过（子相位收益已证实，端到端未分辨，量级约 1%–3%）**；代码在 worktree 分支 commit `5c613b4`，开关默认关闭。O-P1 的 −5.24% 不应单独引用（2026-11-19 修正，见 §4.10） |
| R：网格重编号 | CuthillMcKee / Hilbert 使单次 track 成本 +7.6% / +9.5%；只修细化区编号（plex）无变化（−0.07% / −0.04%）。R-4（§4.10，plex 对原网格，500 步）：`move max` +0.5%（重复带 10.6%），REAL −2.13%（作业 1）/ −0.6%（作业 2），未过 3% 门槛 | **关闭**（R-4 已实跑，结论不变）；得到"move 单次成本不由 cell 编号散乱程度决定"的负结果 |

原计划 §3 第 6 条的"O + R 组合确认"最初因 R 关闭而取消，后在 §4.10 实跑：plex + on 对原网格 + off 的 REAL 为 −3.88%（作业 1，两个配对 −3.6% / −6.0%）与 −3.9%（作业 2，单次），是唯一过 3% 门槛的组合；但其中 plex 的贡献没有机制支持（`move` 不变），不据此推荐重编号。

**待用户决定的事项**
1. worktree 分支 `claude/project-overview-0c5054` 上的提交（`bd1e69a` 基线快照、`5c613b4` 实现、`98562c3` 隔离构建脚本、
   文档提交）如何并回主 checkout——主 checkout 的 13 个文件仍是未提交状态，本轮没有改动它。
2. 是否在 m24o8 生产 controlDict 中启用 `reactionOccupancyAppend`，以及是否先做第二节点的独立重复。
3. 远端可清理项（未删除）：`$D/wt-occ-append-20261118/`（341 MB，建议保留 b88b 与 b87b 的 `platforms/`）、
   pal-phd `occ-20261118/`（3.6 GB，主要是四个 1250 步臂的 processor 输出）、m24o8 `occ-20261118/`（约 13 MB，网格为硬链接）。
   清单见 `results/occ-append-20261118/README.md` §7。

### 5.1 对照计划逐项的完成情况（2026-11-18 补记）

| 计划条目 | 状态 | 说明 |
|---|---|---|
| §3 第 0 步：冻结源码基线 | 已完成（在 worktree 分支） | `bd1e69a` 把主 checkout 的 build87b 工作树原样提交为快照，md5 与 build87b 归档补丁一致；O 的全部构建与 A/B 都以它为基线。本会话无权写主 checkout，所以主 checkout 自身仍是未提交状态——这是并回方式的问题，不影响两项计划的基线。 |
| 执行方式：Sonnet 5.5（high） | 已按要求 | 两个执行子代理均以模型 `sonnet`（本环境即 Sonnet 5.5）、effort `high` 启动；主会话只做检查点评估与文档记录，没有代替它们实施。 |
| O：§1.3 审计、实现、Validate、O-C1、O-P1 | 已完成 | §4.2、§4.5、§4.8。O-L1..L3（本地）按用户指示改为远端等价项。 |
| O：守卫路径 OMP=1、阈值回退、零新增、DLB 触发步 | 已完成 | §4.5、§4.8。 |
| O：decomposed `-parallel` 形态、`e-` 守卫 | 已完成 | 首轮未能实跑（§4.8），已补跑，结果见 §4.9。 |
| R：R-0、R-1、R-3（含追加的 Hilbert、plex） | 已完成 | §4.1、§4.4、§4.6。 |
| R：R-2（单独 500 步正确性）、R-4（500 步 A/B） | 已完成（2026-11-18 晚补跑） | §4.10。最初按预登记判据记为不执行，后改为实跑：plex 6 次 500 步全部正常结束；R-4 未过门槛，R 维持关闭。 |
| §3 末尾：O + R 组合 3+3 确认 | 已完成（2026-11-18 晚补跑） | §4.10 四臂作业（plex 副本由 `m24o8-orig` 重新生成，md5 与首次逐文件相同）。D 臂在作业 1 只有 2 次有效（第 3 次遇 ParMETIS 卡死），作业 2 补 1 次。 |

### 4.9 O 阶段 4：decomposed `-parallel` 形态与 `e-` 守卫补跑（2026-11-18，bjm8，b88b）

**decomposed 形态**（作业 5628090；pal-phd 派生，`replicatedMesh false`，`dsmcInitialise+` → `decomposePar -force`
（scotch 16）→ `mpirun -n 16 dsmcFoam+ -parallel`，各 300 步；源码确认 `dsmcInSolverFill` 只在 replicated 下可用）

| 配置 | 走的路径 | N / E | build max [s]，ordered/fallback | 逐次比对 |
|---|---|---|---|---|
| 单线程 off | 串行 build | 3,173,366 / 27.70469 | 10.01，0/0 | — |
| 单线程 on + Validate | 294 次全部守卫回退，0 次追加 | 3,172,924 / 27.70143 | 10.04，0/0 | 294 次，0 mismatch |
| 4 线程 off | OpenMP build | 3,173,425 / 27.70608 | 0.827，597/1 | — |
| 4 线程 on + Validate | 294 次全部追加（回退 0），19,405 粒子 | 3,173,511 / 27.70531 | 0.649，300/1 | 294 次，0 mismatch |

四个运行都 `Total Iterations = 300`、`End main`、stuck=0；N、E 彼此一致，也与 replicated 形态 300 步的结果一致。
**decomposed + 多线程确实走增量路径**，processor 边界下 0 mismatch。
（非 replicated 的 profile 只打印 rank 0 的计数；其他 rank 若有 mismatch 会使整个运行中止。）

**`e-` 守卫**（没有现成可用的含电子算例：仓库与远端的电子算例用大写 `E-` 和本源码已不存在的反应模型名。
为此在 pal-phd 上加物种 `N+`、`e-`（初始密度 0）和一条 `ionisationQK` 反应构造了一个**仅用于守卫测试**的算例，不具物理意义）

| 运行 | 结果 |
|---|---|
| on + Validate，120 步 ×3 | 全部完成；每个反应步都走守卫回退（118 / 120 / 119 次），0 次追加；比对 956 / 905 / 916 次，0 mismatch |
| off，120 步 ×2 | 全部完成；N、E 与 on 同带 |
| on（无 Validate），300 步 ×2 | 全部完成；298 / 299 次守卫回退，0 次追加 |
| off，300 步 ×4 | 2 次完成，**2 次段错误**（约第 190、270 步） |
| on + Validate，300 步 ×3 | **3 次都段错误**（约第 230、280、280 步） |

（主会话从原始 stdout 复核了上面两张表的路径计数、比对次数与迭代数。）

**检查点评估（主会话）**

1. decomposed 形态通过：两种线程配置下开关 on 的结果与 off 一致，逐次比对 0 mismatch。§4.8 的"未覆盖"解除。
2. `e-` 守卫按设计工作：存在 `e-` 时 0 次追加、全部回退完整重建，120 步内逐次比对 0 mismatch。
3. **发现一个既有缺陷（不属于本计划，未修）**：含电子物种的算例在开关 **off** 时也会段错误（4 次里 2 次），
   调用栈为 `DLListBase::remove ← dsmcCloud::deleteParticle ← removeElectrons ← evolve_moveAndCollide`。
   这就是 §1.3 审计里标出的隐患：`removeElectrons()` 直接读成员 `cellOccupancy_`，而 OpenMP 路径的 build
   之后该成员是陈旧的。build87b 的生产算例（m24o8、pal-phd）不含电子，不受影响。
4. 关于"开关 on 是否加重该崩溃"：各组崩溃次数为 on + Validate 3/3、off 2/4、on 无 Validate 0/2。
   样本太小，三组之间分不出差别；开关 on 且有 `e-` 时代码走的是与 off 相同的完整重建，Validate 只读，
   没有机制上的理由让新代码参与。结论只写到"未见由 O 引起的证据"，不写"已排除"。
5. 至此计划 O 的验证项全部实跑完毕。`keptOne/keptZero` 两种形态只由 H4 自检覆盖（反应路径下不可能出现）。

**追加的待用户决定事项**
- 含电子物种路径的既有段错误是否立项修复（修复点在 `removeElectrons()/addElectrons()` 改经 `cellOccupancy()` 访问器
  或先物化；在修复前，含 `e-` 的算例不应与 OpenMP move 路径一起用于生产）。
- 远端新增可清理项：`$D/case/occ-guard-20261118/`（约 600 MB）。

### 5.2 执行模型核实与剩余条目的处置（2026-11-18 补记）

- **执行模型核实**：从两个子代理的运行记录中提取模型标识，O 代理 888 条、R 代理 468 条响应的模型均为
  `claude-sonnet-5-5`（effort high）。§5.1 中"`sonnet` 即 Sonnet 5.5"由此得到证实，不再是推断。
- **R-2、R-4 与 O+R 组合确认改为实际执行**：§5.1 把这三项记为"按判据不执行/不适用"。为了让计划条目全部有实测、
  同时给 O 一个独立作业的重复（§4.8 第 5 点的建议），合并为一个四臂作业：
  原网格 off / 原网格 on / plex off / plex on，各 3 次 500 步，同一节点、同一二进制 b88b。
  重编号臂选用 plex——它是三种编号里唯一没有使单次 track 变慢的；CuthillMcKee 与 Hilbert 已在机制层面被否定，不再占用机时。
  预登记预期：plex 对 off 臂无收益（§4.6 的机制结论）；O 的收益在两种网格上都应重现；判据沿用 §1.5 与 §2.4，不放宽。
  这同时可以检验 §4.6 中 plex 的 loop wall −4.4%/−4.8%（当时不作结论）在 500 步、3 次重复下是否存在。

### 4.10 最终四臂 500 步 A/B：R-2、R-4、O 的独立重复、O+R 组合（2026-11-18 晚，bjm8，b88b）

执行：R 子代理（Sonnet 5.5，high）。归档 `results/mesh-renumber-20261118/final-4arm/`（`analysis.md`、`stats.md`、`timing.csv`、`runs.md`、
逐臂 controlDict diff、原始 `solver.stdout`），文档提交 `b081df1`。

**设置**
- 四臂：A = 原网格 / off，B = 原网格 / on，C = plex / off，D = plex / on。A、C 的 controlDict 与生产原件逐字节相同；
  B、D 只多 `reactionOccupancyAppend true;` 一行。24 ranks × 8 threads，独占单节点，环境与绑核同 O-P1。
- plex 副本由保留的 `m24o8-orig` 和归档脚本重新生成（作业 5628326），polyMesh 与 cellMap 的 md5 与首次生成逐文件相同。
- 作业 1（5628409，节点 m4cm1501）：顺序 A1 B1 C1 D1 · D2 C2 B2 A2 · B3 A3 D3 C3。完成前 10 次。
- **D3 卡死**：第 150 步 DLB 触发后停在 `Phase C ParMETIS: AdaptiveRepart` 内，24 个 rank 空转 19 分钟无输出，子代理取消作业，C3 未跑。
  原始日志保留在 `final-4arm/runs-failed/f-D3-hung/`。这是 500wcell 算例族已有记录的 ParMETIS 非确定性卡死
  （`dsmcFoam_todolist.md`：约 300 步的重平衡内挂起 27 分钟；440 步卡死一次，"权重为静态 N，与趋势无关"）。
  同臂 D1、D2 在同一步正常通过。卡住的位置在 ParMETIS 库内，开关 on 不改变传给 ParMETIS 的图与权重的构造方式；
  但本轮只有这一次样本且恰在 on 臂上，结论写到"与已知问题现象一致，未见由 O 或 plex 引起的证据"，不写"已排除"。
- 作业 2（5633495，节点 m4cl1205）：D3r C3 B4 A4，四臂各 1 次。两个节点绝对速度差约 5.6%（A 臂 875–899 s 对 833 s），**不跨作业比较绝对值**。

**逐次结果**（秒；全部 `Total Iterations = 500`、`End main`、24 ranks / 8 threads、stuck = 0）

| 运行 | 臂 | 节点 | REAL | loop wall max | move max | coll max | build max | post max | N | E | DLB 次数 |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| A1 | 原 / off | m4cm1501 | 882.54 | 826.48 | 425.07 | 50.28 | 76.73 | 149.27 | 186,742,404 | 8050.746 | 5 |
| A2 | 原 / off | m4cm1501 | 899.15 | 828.56 | 407.32 | 57.72 | 75.80 | 160.08 | 186,815,414 | 8052.706 | 4 |
| A3 | 原 / off | m4cm1501 | 874.63 | 816.98 | 384.48 | 48.97 | 75.60 | 160.83 | 186,808,163 | 8051.881 | 5 |
| B1 | 原 / on | m4cm1501 | 879.45 | 822.06 | 404.74 | 62.02 | 46.57 | 146.23 | 186,813,846 | 8052.118 | 7 |
| B2 | 原 / on | m4cm1501 | 868.07 | 812.68 | 423.97 | 59.45 | 48.52 | 159.40 | 186,775,075 | 8051.506 | 6 |
| B3 | 原 / on | m4cm1501 | 870.20 | 814.97 | 407.48 | 59.05 | 45.80 | 165.96 | 186,800,041 | 8052.306 | 5 |
| C1 | plex / off | m4cm1501 | 865.58 | 811.05 | 417.16 | 61.00 | 75.76 | 146.54 | 186,766,003 | 8051.136 | 3 |
| C2 | plex / off | m4cm1501 | 861.94 | 806.98 | 401.23 | 50.95 | 73.80 | 136.27 | 186,757,501 | 8048.914 | 7 |
| D1 | plex / on | m4cm1501 | 850.95 | 796.40 | 418.69 | 60.56 | 46.91 | 154.74 | 186,756,205 | 8050.105 | 4 |
| D2 | plex / on | m4cm1501 | 845.64 | 789.23 | 399.07 | 63.27 | 45.32 | 157.03 | 186,763,591 | 8051.075 | 5 |
| D3 | plex / on | m4cm1501 | 卡死，取消 | | | | | | | | |
| A4 | 原 / off | m4cl1205 | 833.46 | 776.42 | 353.75 | 53.20 | 74.19 | 154.15 | 186,744,250 | 8050.775 | 4 |
| B4 | 原 / on | m4cl1205 | 828.94 | 772.75 | 382.98 | 55.28 | 45.53 | 154.45 | 186,770,677 | 8051.011 | 3 |
| C3 | plex / off | m4cl1205 | 828.25 | 773.64 | 383.85 | 63.18 | 75.00 | 141.20 | 186,774,921 | 8050.859 | 4 |
| D3r | plex / on | m4cl1205 | 801.05 | 745.25 | 378.03 | 63.11 | 46.44 | 126.40 | 186,738,914 | 8050.227 | 5 |

（主会话从本地归档的 14 份原始 `solver.stdout` 与 `time.txt` 逐项复核了 REAL、loop wall、move、coll、build、post、N、E，与上表一致。
各 `max` 是 rank 最大值，彼此不可相加。）

**四组对比**（作业 1 用中位数，括号内为同一顺序块内的配对差；作业 2 为单次配对）

| 对比 | REAL | loop wall max | build_occupancy max | move max |
|---|---|---|---|---|
| B 对 A：原网格上的 O（独立重复） | −1.40%（−0.4% / −3.5% / −0.5%）；作业 2 −0.5% | −1.39%；作业 2 −0.5% | −38.6%（三对 −39.3% / −36.0% / −39.4%）；作业 2 −38.6% | +0.0% |
| D 对 C：plex 网格上的 O | −1.79%（−1.7% / −1.9%）；作业 2 −3.3% | −2.00%；作业 2 −3.7% | −38.3%；作业 2 −38.1% | −0.1% |
| C 对 A：只做 plex 重编号（R-4） | −2.13%（−1.9% / −4.1%）；作业 2 −0.6% | −2.11%；作业 2 −0.4% | −1.4% | +0.5%（A 的重复带 10.6%） |
| D 对 A：组合 | −3.88%（−3.6% / −6.0%）；作业 2 −3.9% | −4.07%；作业 2 −4.0% | −39.2% | +0.4% |

作业 1 的重复带：A 的 REAL 2.80%，B 1.31%，C 0.42%，D 0.63%。

O 的机制计数（B、D 共 7 次）：每次 500 次追加、阈值回退 0、守卫回退 0，追加 4.5–4.7 s（约 9.1–9.5 ms/次），
完整重建次数由约 1005 降到约 505。最后窗口每 rank 的 step work 均值 A 1.479 s → B 1.411 s（−4.6%，三对同号，A 的带 0.44%）。

**检查点评估（主会话）**

1. **O 的主判据在第三、第四个节点 × 两种网格上重现**。build_occupancy −38% 至 −39%，追加 500 / 回退 0，与 O-P1（−39.7%）一致，
   §1.5 的主判据 1、2 成立，"通过"的判定不变。
2. **O 的端到端收益必须下调，§4.8 的表述由此修正**。五个独立对比的 REAL 差为 −5.24%（O-P1）、−1.40%、−1.79%、−0.5%、−3.3%：
   方向全部为负，但除 O-P1 外都小于或接近各自的重复带。按 §1.5 次判据，正确表述是
   **"子相位收益已证实，端到端未分辨；量级约 1%–3%"**，与 §1.5 事前估算的上界 2.5%–3.2% 相容。
   O-P1 的 −5.24% 是五次里的最大值，不应单独引用。子代理建议"读作约 −1%"，我认为同样偏于一端——
   on 臂的 rank 平均 work 稳定降 4.6%，说明节省是真实的，只是没有等量传到墙钟上。
3. **build 省下的约 29 s 为何只换来约 12 s 墙钟**：未查明。可见的线索是 on 臂的 `coll max` 偏高
   （A 48.97–57.72，B 55.28–62.02；作业 1 三个配对 +11.7 / +1.7 / +10.1 s）。但 plex / off 的 C1、C3 也到 61–63 s，
   所以 `coll max` 偏高并不只出现在 on 臂；它是 rank 最大值，随 DLB 轨迹变化（各次 3–7 次重平衡）。
   目前不能判断这是开关带来的代价还是轨迹差异，**列为未解决项**；要分辨需要固定 DLB 事件的对照（`dlb_from_tpds.md` §8.3）。
4. **R-4：重编号单独没有可确认的收益，R 维持关闭**。`move max` 没有变化（+0.5%，带 10.6%），与 §4.6"单次 track 成本不变"一致。
   REAL −2.13% 未过 3% 门槛，且落在 A 臂 2.8% 的重复带内；作业 2 只有 −0.6%。差值主要来自 `post max` 与 `migration`，
   这两项自身离散 7%–27%。§4.6 的 100 步 loop wall −4.4% / −4.8% 在 500 步下缩小到约 −2% / −0.4%，没有按原大小重现。
5. **组合 D 对 A 过了 3% 门槛（−3.9%，三个配对全部 ≤ −3.6%），但不据此推荐重编号**。它等于"未分辨的 O"加"未分辨的 plex"，
   D 臂在作业 1 只有 2 次；plex 的那部分没有机制解释。只作现象记录。
6. **R-2 正确性**：plex 的 6 次 500 步运行全部正常结束、stuck = 0。但有一个**未解释的小偏差**：
   plex 6 次的 E 均值 8050.386，原网格 8 次 8051.631，低 0.015%（子代理给出 t ≈ −2.9）；N 低 0.013%（t ≈ −2.1）；
   C2 的 E = 8048.914 比原网格 8 次的最小值还低 1.8。原网格的 A1（8050.746）、A4（8050.775）也略低于计划 §1.4 写的下沿 8050.8，
   说明该下沿本身定得偏紧。偏差对性能结论无影响；**若将来用重编号网格做物理计算，需要先查清**。R 已关闭，本轮不追。
   另：500 步内 `writeInterval` 不触发，没有力 / 力矩输出可比。
7. 至此计划文档 §3 的全部条目都有实测结果，没有"按判据不执行"的剩余项。

**追加的待用户决定事项**
- 是否启用 `reactionOccupancyAppend`：正确性证据充分（各形态 0 mismatch），收益为 build 子相位 −38%、端到端约 1%–3%（未分辨）。
- 是否为评估点 3（`coll max` 偏高）做固定 DLB 事件的补充对照。
- 500wcell 的 ParMETIS 卡死本轮再次出现（14 次完成对 1 次卡死），生产长程运行前是否需要超时保护或重试机制。
- 远端 `renum-20261118/` 新增约 2.9 GB（未删）：`m24o8-plex` 1.5 GB、`hilbert/` 178 MB、`plex/` 44 MB、15 个 `f-*` 运行目录（网格为硬链接，各约 1.5 MB 自有数据）、作业输出。

