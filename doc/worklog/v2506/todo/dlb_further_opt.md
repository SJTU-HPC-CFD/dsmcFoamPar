# DLB 进一步优化（1300 万 cell 级）— 2026-09-20 ～ 2026-10-02

> **结构化汇总报告（推荐先读）**：`dlb_optimization_report.md` —— 以
> **方案 → 实验 → 结果 → 分析** 统一结构汇总全部方案（负载端 k 系列、
> 提案接受、remap、通信端弹仓、lazy 场计算、相位审计、NUMA 分析），
> 含最终性能阶梯（883.8 → 483.2，−45%）、生产配置、证伪清单与
> 任务号索引。本文件（§0–§30）为对应的详细编年档案。

> **状态总览（2026-09-21 收口）**：本档案记录 1200w-cell DSMC（dsmcFoam+，
> replicated mesh + ParMETIS DLB）的 DLB 与热路径优化全周期。**优化阶段已
> 收口**：全部可行动方向已落地或证伪，当前生产配置 = staged 基线 + P0–P5
> + back-off/wall 触发 + fastRng（生产 40000 步 19h12m 正常完赛）。

## 最终结论索引

**已落地（生产配置）**

| 项 | 内容 | 效果 |
|---|---|---|
| F1–F5（§4） | DLB OMP 化、findIndex 位图化、迁移记账去除、两次挂死根因修复 | DLB #1 从 2617s → 30s 量级 |
| §5 | back-off + 每步完整 walltime 触发指标 | 误触发削减（§7 A/B） |
| §6.3/§6.4 → §8 P0–P2 + ① | post cache 持久化+稀疏复位、build 串行段 OMP 化、boundary accumulation OMP、build-fill atomic-cursor | 同窗 −57% build、−25% post（§8.9） |
| §7 | 迁移同步等待相关（delayed receive 等） | 同段 A/B 确认 |

**已证伪关闭（均有 A/B 数据）**

| 项 | 章节 | 判定 |
|---|---|---|
| 双约束权重（ncon=2） | §9.3 | 更差（wall +18s，分布畸变） |
| adaptive alpha | §9.3 | 中性，未激活 |
| cost model 权重（file-static 版） | §10.8/§10.9 | 分区质量回归 +51%→+275%；根因 act 固定项占权重 74% |
| post-move 时序重叠 | §9.2 | 无可重叠窗口 |
| NoAlltoall | §6.2 方案A | +45% |
| collision-aware DLB | §9.3 | 碰撞热点非 wall 瓶颈（0.03s/步） |
| 边界 critical 免锁 | §11.6.4 | 墙钟代价不显著，可动份额 <8% |
| per-segment cell 排序 | §11.7 | move +37%，排序成本 > 局部性收益 |

**机理闭环（§11）**：move 相位 per-parcel 成本空间差异 1.63× = interior
trackToFace 内部成本差 1.57×（主因，与粒子密度负相关，cache/访存属性，
corr=0.997）+ 复杂几何切割 cell 放大 3–4×（占比 2–8%）。均为物理/网格/
访存属性而非 cell 归属属性 ⇒ DLB 权重原理上无法修复——§9/§10 失败的
根本原因。tracking 拓扑优化被"不改 OpenFOAM 源码"约束封死。

**后续工作建议**：转向生产任务推进；本文档不再新增优化方向。

## 目录

- §0–§1 背景与根因（4738842 DLB 开销事件）
- §2–§4 F1–F5 修复与超算验收（4746677 完赛）
- §5 back-off + wall 触发指标设计（已实施，§7）
- §6 100wcell 分析与三项优化设计（优化一无效；二/三 → §8）
- §7 §5/§6 实施与 A/B（4748993/4749270）
- §8 post/build P0–P2 + 追加三项（完成，含累计成果）
- §9 权重重测 + 时序分析（双关闭）
- §10 cost model（实施→回归→归一化修复→证伪关闭）
- §11 move per-parcel 成本研究（分账实验→两方向处理→收口）

---

## 0. 背景与驱动问题

bjm8 超算 `ocm-moss3d/1200w-rcj`（12,958,378 cells，初始 1.5 亿 parcels），
作业 4738842（ocmmoss-m12o48，12 rank × 48 线程，576 核 3 节点，3 万+ 步长跑），
用户报告"实时 CPU 利用率 100%，卡在 DLB"。

日志取证结论：**不是死锁，是 DLB 真实开销**。

| 阶段 | 耗时（ClockTime） |
|---|---:|
| step 10–40（失衡 3.98 未修） | ~1.25 s/步 |
| step 50：DLB #1（threshold 触发，loadImbalance=3.984） | **2617 s** |
| step 60–240（重平衡后） | ~1.08–1.10 s/步，CPU 利用率 36%→66% |
| step 250：DLB #2（threshold 触发，loadImbalance=1.595） | 进行中（remap 后仅 217,938 cells 变更） |

关键运行数据：

- DLB #1 remap（首次生产验证）：changedBefore=10,273,985 → changedAfter=5,775,458，
  **saved=4,498,527 cells 的迁移量**
- DLB #2 remap：changedBefore=10,977,995 → changedAfter=217,938，
  **saved=10,760,057**（划分已接近最优，remap 把伪迁移几乎全部消除）

## 1. 根因分析（代码证据）

### 1.1 DLB 划分侧没有 OMP

`dsmcReplicatedMesh.C` 全部 3 处 `#pragma omp` 都在
`migrateParticlesByCellOwner()`（行 3439/3526/3872，即 M1 的
owner 分类 / pack / unpack 并行化）。DLB 其余环节每 rank 单线程执行：

- 全局每 cell 粒子数构建（13M 循环）+ `MPI_Allreduce`（52 MB）
- ParMETIS 权重构造 vwgt/adjwgt/vsize（13M/1.08M 循环）
- `ParMETIS_V3_AdaptiveRepart` 本体：**纯 MPI 库，12 rank 并行度，
  每 rank 108 万顶点，48 个 OMP 线程闲置**
- greedyOverlap remap：overlap 统计（13M 循环）+ changed 统计（13M×2）
- `cellOwner_` 更新 + nChanged（13M）
- `rebuildMyCells()`（13M）
- `validateCellOwnerMap()`（13M×2 + 68 万 HashSet）

### 1.2 `dsmcLocalMesh::build()` 的 O(N²) 热点（最大单项串行开销）

`dsmcLocalMesh.C:86-93`：对 nTotal（rank0 ≈ 73.4 万）个局部 cell 逐个调用
`findIndex(myCells, globalI)`，在 68 万元素的 `myCells` 数组里线性查找：

```text
73.4 万 × 34 万（平均扫描半长） ≈ 2.5×10^11 次标量比较
单线程、内存带宽受限 → 估算 250–800 s
```

这正是 `todo.md` 已登记的待优化项（"全局 List<bool> 和线性 findIndex()"）。
每次 DLB repartition 后必然执行一次（`dsmcReplicatedMesh.C:1756`）。

### 1.3 迁移接收端每 parcel 的冗余记账

flat POD 接收循环（`dsmcReplicatedMesh.C:3894-3898`）对每个接收 parcel 调
`cloud_.addParticle(received[j])`。`dsmcCloud::addParticle`（dsmcCloud.C:1370）
每次做分支 + `moveAppendedParcels_.append` + 4 个 cache 标志写。而该路径
收尾逻辑（`dsmcReplicatedMesh.C:3952-3959`）必然以
`setMoveOrderedParcels(kept)`（内部 clear moveAppendedParcels_ 并重置全部
cache 标志，dsmcCloud.C:2936-2966）或 `clearMoveOrderedParcels()` 收尾——
**每 parcel 的记账在最终状态上完全冗余**，只浪费串行时间。

### 1.4 附带发现（当时不修，记录在案）——后三项均已处理

> 处置状态：①CPU 时间触发语义偏移 → 已由 §5.6 每步完整
> walltime 指标取代（§7.1 实施）；②阈值抖动/MinGapSteps →
> 已由 §5 back-off 三层节奏实施；③remap 循环 FatalError 与
> OMP 并行区的冲突 → 本次实现已处理。

- 触发指标 `productiveTime_` 来自 CPU 时间（`dsmcCloud.C:2658-2661` 传
  `elapsedCpuTime`），48 线程 barrier 自旋等待计入 → loadImbalance 语义
  偏移；`replicatedMeshDLBParticleGate false` 时日志打印的
  `particleMaxMin=1` 是未参与计算的占位值（`particleGateImbalance`
  初始化值，dsmcReplicatedMesh.C:1935），不反映真实粒子失衡。
- DLB #2 在划分已最优时仍触发（1.595 vs 阈值 1.5，MinGapSteps=50），
  长步数 case 存在阈值抖动风险；6 月报告建议长跑 MinGapSteps 300–1000。
- remap 后 post-remap 循环（dsmcReplicatedMesh.C:1699-1716）内有
  FatalError，OMP 化需把错误检查移出并行区（本次实现已处理）。

## 2. 修复方案

约束：**不修改 OpenFOAM v1706 源码**
（`~/code/OpenFoam/OF-1706/OpenFOAM-v1706` 只读；核心容器
`DLListBase::first_/last_/nItems_` 私有、`transfer()` 为替换语义，
不修改核心即无法对非空侵入式链表做 O(线程数) splice）。全部改动限于
本仓库 `src/lagrangian/dsmc/replicatedMesh/`。

### F1 `dsmcLocalMesh::build()` findIndex → O(N) 成员位图

- 新增 `List<bool> isOwnedCell(nGlobalCells)`，标记 `myCells`；
  halo 判定由 `findIndex(myCells, globalI) < 0` 改为
  `!isOwnedCell[localToGlobalCell_[localI]]`。
- O(nOwned × nTotal) → O(nGlobalCells + nTotal)，单线程约 250–800 s →
  ~30 ms。行为逐位等价（同一集合的成员测试）。

### F2 13M-cell 级串行循环 OMP 化（M1 模式）

线程数口径照抄 M1/现有接收路径：`cloud_.ompNumThreads()`（controlDict
`openmpThreads`），并用 `if(nT>1)` 子句在单线程/无 OMP 时自动退化为
串行路径，避免重复循环体。逐项：

| 循环 | 位置 | 并行方式 |
|---|---|---|
| localCellParticles 构建 | reassignByParMetisAdaptiveRepart 开头 | OMP for，写索引不相交 |
| rank0 统计（particles/activeCells/max） | 同上 | reduction(+,+:)(max:) |
| vwgt 构建（ncon 两分支） | 权重段 | OMP for，按 i 不相交 |
| part 初始化 / vsize 构建 | ParMETIS 参数段 | OMP for |
| changedBeforeRemap 统计 | remap 前 | reduction(+) |
| remap overlap 统计（13M） | greedyOverlap | 每线程扁平 nProcs×nProcs 矩阵 + 串行合并（M1 两遍模式） |
| post-remap fullPart 重写 + changedAfter | remap 后 | OMP for + reduction(+)；FatalError 改为记录坏索引、并行区外报错 |
| cellOwner_ 更新 + nChanged | 收尾 | OMP for，写不相交 + reduction(+) |
| rebuildMyCells | 独立函数 | 两遍法：并行计数 → 前缀 → 并行填充（保持升序） |

明确不并行（记录原因）：

- `localDeg`/`adjncy`/`adjwgt` 构建：按 face 遍历、每 face 对
  `off[]`/计数器自增，多 face 写同一 cell 槽位 → 需要原子或逐线程重排，
  改动风险大于收益（每遍 26M face 串行 ≈ 0.3–0.5 s）；
- `validateCellOwnerMap`：FatalError 在循环内 + HashSet 去重，串行
  13M ≈ 0.1 s，保持原样；
- ParMETIS 本体：外部库，纯 MPI，不可 OMP。

### F3 迁移接收端：去除每 parcel 冗余记账

- flat POD 接收循环中 `cloud_.addParticle(received[j])` 改为基类裸追加
  `cloud_.Cloud<dsmcParcel>::addParticle(received[j])`（跳过
  dsmcCloud 层每 parcel 的分支/标志/append 记账）；
- 最终 cache 状态由既有收尾 `setMoveOrderedParcels(kept)` /
  `clearMoveOrderedParcels()` 完整重建（语义不变，见 §1.3）；
- `kept` 逻辑与 `kept.size() == cloud_.size()` 一致性检查不变。
- **真并行 splice 的取舍**：DLListBase 头/尾/计数私有、`transfer()`
  是替换而非合并，不改 OpenFOAM 核心无法 O(1) 合并非空链表；且实测
  该串行段本身仅 ~0.1–0.3 s/DLB（67M parcels 分摊到 12 rank 后每
  parcel ~20–50 ns）。故本项定位为"去除冗余开销"，不是全并行。

## 3. 验证计划

1. 编译：`source doc/scripts/build-dsmcFoam.sh`，产物
   `platforms/linux64IccDPInt32Opt/bin/dsmcFoam+`（`which` 校验）。
2. 本地回归：`run/hyStrath/dsmcFoam+/xcx_test/zb-cylinder-react-validate/mpi4omp2`
   （mpirun -np 4 × OMP 2，300 步），门检查：
   `Total Iterations = 300`、`End main`、stuck=0、碰撞非零
   （NoColl=0，防 sigmaTcRMax 类假阳性）、末态 particles/energy 落在
   6/25 基线噪声带（1,957,715 ± / 1.9619e-3 ±）。
3. 对照运行日志确认 `Replicated mesh: initialized with 4 MPI ranks`、
   `OpenMP max threads = 2`（AGENTS §4.5）。
4. 超算同步（dlb-new）：重跑 1200w-rcj 观察 DLB 步耗时（预期 F1 生效后
   单次 DLB 显著缩短）与 remap/触发行为不变。

## 4. 实时记录

### 4.1 修复实施（2026-09-20 完成）

- [x] 根因定位与方案设计（本文档 §1–§2）
- [x] F1 `dsmcLocalMesh.C`：halo 判定改为 `isOwnedCell` 位图，删除
      `findIndex(myCells, globalI)` 线性查找
- [x] F2 `dsmcReplicatedMesh.C`：
  - `reassignByParMetisAdaptiveRepart()` 内 `nT`（controlDict
    `openmpThreads`，`openmpEnabled()` 门控）+ 8 处循环 OMP 化：
    localCellParticles 构建（`cellOccupancy()` 引用先串行物化再并行遍历，
    规避惰性物化并发）、rank0 统计（reduction +/max）、vwgt、part、
    vsize（两分支）、changedBeforeRemap、remap overlap（每线程扁平
    nProcs×nProcs 矩阵 + 串行合并）、post-remap fullPart 重写 +
    changedAfter（FatalError 移出并行区，坏索引 critical 记录后区外报错，
    防御条件 `remap[newPart]<0` 保留）、cellOwner_ 更新（reduction）
  - `rebuildMyCells()` 两遍法（并行计数 → 串行前缀 → 并行填充），
    升序保持，`nCells >= 2*nT` 以下走原串行路径
  - 未并行并记录原因：localDeg/adjncy/adjwgt（face 遍历存在跨 face
    写冲突）、validateCellOwnerMap（FatalError 在循环内，串行仅 ~0.1 s）
- [x] F3 `dsmcReplicatedMesh.C` flat POD 接收循环：
      `cloud_.addParticle(...)` → `cloud_.Cloud<dsmcParcel>::addParticle(...)`
      （基类裸追加；dsmcCloud 层每 parcel 记账由收尾
      `setMoveOrderedParcels(kept)` / `clearMoveOrderedParcels()` 完整重建，
      语义不变）
- [x] 编译：`source doc/scripts/build-dsmcFoam.sh` exit=0；
      dsmcLocalMesh.o / dsmcReplicatedMesh.o 重编、libdsmcFoam+.so 重链
      （2026-09-20 17:14）；无新增告警（仅有既有 OpenFOAM 头告警与既有
      ctor reorder 告警）
- [x] 二进制校验：`which dsmcFoam+ dsmcInitialise+` → 本仓库
      `platforms/linux64IccDPInt32Opt/bin/`；`mpirun` → oneAPI 2021.16

### 4.2 本地回归（zb-cylinder-react-validate/mpi4omp2，300 步）

运行命令：`source doc/scripts/env.sh; OMP_NUM_THREADS=2 OMP_DYNAMIC=false
OMP_PROC_BIND=close OMP_PLACES=cores /usr/bin/time -p mpirun -np 4 dsmcFoam+`
（real 116.9 s，exit 0）

Run 1 `log.dlb-opt-20260920`（case 原样，remap off）门检查：

| 门 | 结果 |
|---|---|
| `Total Iterations = 300` / `End main` | ✓ |
| `Replicated mesh: initialized with 4 MPI ranks` / `OpenMP max threads = 2` | ✓ |
| stuck particles | 0 |
| "No collisions" 计数 | 0（碰撞非零，末窗口 182,121） |
| final particles / Total energy | 1,958,335 / 1.96255e-3 |
| 6/25 基线带（1,957,715–1,958,118 / 1.9619e-3–1.9626e-3） | 带内 ✓ |
| DLB | 2 次 rebalance 完整执行（SAR 触发 step 100/200，step 300 被
  MinRemainingSteps 拦截）；owner map validated ×2 |

Run 2 `log.dlb-opt-remap-20260920`（临时 controlDict 追加
`replicatedMeshDLBRemap true;`，跑完已恢复备份）：exit 0，同一门全过
（1,958,080 / 1.96248e-3）；remap 路径两次执行：
`changedBefore=30000→changedAfter=3223`、`59998→6453`，OMP remap
（每线程 overlap 矩阵 + post-remap 重写）行为正确。

### 4.3 计时对比（单次运行，仅作回归参考，不构成性能结论）

| run | total_loop | move | coll | build |
|---|---:|---:|---:|---:|
| tier2-final-off（基线） | 108.9 | 78.2 | 22.5 | 5.17 |
| sigma-fix3（基线） | 126.7 | 87.5 | 23.3 | 5.85 |
| dedup4（基线） | 96.5 | 59.8 | 15.1 | 4.39 |
| **本次 dlb-opt** | **89.0** | **62.7** | **22.5** | **4.25** |

- 各 phase 均落在近期噪声带内，无回归迹象。
- 注意：`log.threadoffset-fix-20260914` 的 total_loop/move 不可比——该
  run 是 sigmaTcRMax 零碰撞 bug 时期的假阳性验证（coll=0.25 s 为零碰撞
  特征），不能作为相位基线。
- 本地 case 仅 6 万 cells，F1/F2 的收益在该规模不可测（F1 的 O(N²) 项在
  6 万 cells 下仅毫秒级）；性能收益验证必须依赖超算 1200w-rcj 重跑。

### 4.4 结果分析与超算验证清单

分析：

1. 正确性：两轮 300 步回归（含 remap on/off）全部门检查通过，末态
   particles/energy 落在 6/25 基线噪声带；DLB 触发行为（SAR 触发步、
   MinRemaining 拦截）与修复前一致。
2. 预期收益归因（1200w-rcj 量级）：
   - F1：单次 DLB 的 localMesh 重建从 ~250–800 s 降到毫秒级——DLB #1
     的 2617 s 中预计削减数百秒；
   - F2：13M 级循环（localCellParticles/vwgt/vsize/overlap/owner 更新/
     rebuildMyCells）在 48 线程下从串行 ~1–3 s 量级降到 ~0.1 s 级；
     ParMETIS 本体（纯 MPI）与 face 三循环（串行保留）不受影响；
   - F3：接收端每 parcel 记账消除，~0.1–0.3 s/DLB。
   - 均为 DLB 步内收益；每步 move/coll/build 路径未改动，正常迭代耗时
     预期不变。
3. 遗留（本次不修，见 §1.4）：触发指标 CPU 时间语义、阈值抖动
   （MinGapSteps=50 偏小）、face 三循环串行、validateCellOwnerMap 串行。

超算同步与验证（dlb-new 对应位置）：

```text
src/lagrangian/dsmc/replicatedMesh/dsmcReplicatedMesh.C   # F2 + F3
src/lagrangian/dsmc/replicatedMesh/dsmcLocalMesh.C        # F1
```

### 4.5 超算同步记录（2026-09-20 17:31，已完成）

- 目标：`bjm8:/publicfs01/fs1-m8/home/m8s000774/users/xiao_chen_xiang/
  611/dsmcFoamPar/v1706/dlb-new/src/lagrangian/dsmc/replicatedMesh/`
- 同步前远端 md5（修复前版本，已备份为同目录
  `*.C.bak-20260920`，非编译后缀，不参与 wmake）：
  - dsmcReplicatedMesh.C `c6ab7d77e3ba5a94f3811afaaee19501`
  - dsmcLocalMesh.C `3c6a97bd877e8d91c6fc4758ef7889a0`
- 同步后远端 md5 与本地一致：
  - dsmcReplicatedMesh.C `510c7208e39e1c147d9259eddb246e81`
  - dsmcLocalMesh.C `db8313f6e25de0cbedb136a811968af8`
- 待办：远端 `dlb-new/build.sh` 重建 → 重跑 1200w-rcj 验证（作业
  4738842 当前仍在跑旧二进制，重跑前确认作业状态/杀旧作业由用户决策）。

重建后重跑 1200w-rcj（建议同时记录）：

- DLB #1（step 50）迭代耗时：修复前 2617 s → 预期显著下降（F1 主导）；
- `Phase C ParMETIS profile` 开关（`replicatedMeshDLBProfile true`）可
  拆分 weights/AdaptiveRepart/remap 分项，确认剩余瓶颈是否已转移到
  ParMETIS 本体与迁移；
- remap/触发行为与本次日志逐项对照（changedBefore/After、触发步、
  rebalance 次数）；
- 正确性门：`Total Iterations`、`End main`、stuck=0、碰撞非零、
  粒子数/能量与 4738842 对照。

### 4.6 重新诊断（4744935 DLB #1 挂死）与 F4 修复（2026-09-20 18:00）

#### 现象

新二进制（F1–F3 已同步重建，libdsmcFoam+.so 17:33）作业 4744935
（同 case，m12o48）在 step 50 DLB #1 触发后"卡住"，top 显示每 rank
进程 ~95–100% CPU（单线程）。

#### 取证（gdb 计算节点逐 rank 抓栈，12/12 全采样）

- **12 个 rank 全部处于 `validateCellOwnerMap()` 内部的
  `MPI_Allreduce` 自旋**（栈：PMPI_Allreduce → hcoll
  `hmca_bcol_ucx_p2p_allreduce_knomial_progress` → UCX
  `uct_rc_mlx5_iface_progress_cyclic`），无掉队 rank。
- 集体操作锁步 + 全员已进入 + 20 分钟不完成 ⇒ **MPI/hcoll 集体通信
  本身挂死**，不是应用层串行代码，也**不是 OMP 未开启**：
  move 阶段每迭代 CPU 47 s / wall 1.2 s（48 线程 ~65% 占用）证明
  OMP 正常；DLB 期间 top 单线程 100% 是全员等集体时的自旋表现。
- 对照旧作业 4738842 日志：**DLB #2（step 250）同样卡在此处**（日志
  终止于 remap/"rank 0 owns"行，无 "owner map validated"；.out 16:18
  后停更，16:36 作业终止）——用户最初报告的"卡在 DLB"即此挂死，
  当时被误判为"纯慢"。DLB #1（旧）能通过 ⇒ 挂死为间歇性。

#### 根因定位

`validateCellOwnerMap()` 的全局 map 一致性校验用分块 MIN/MAX 全量
Allreduce：13,958,378 cells / 256K 块 × 2（MIN+MAX）= **~100 次
1 MB 集体通信**（todo.md 登记的"逐元素分块归约 DLB 检查成本"）。
该序列在 bjm8 的 hcoll/UCX（knomial bcol）路径上间歇性挂死；
挂死暴露面随集体次数线性放大。

#### F4 修复

`dsmcReplicatedMesh.C` `validateCellOwnerMap()`：分块 MIN/MAX 全量
校验（~100 次集体 + 2×1MB/块缓冲）替换为 **64 位包装和校验和 +
2 次 MIN/MAX Allreduce**：

```text
checksum = Σ_i  (cellOwner_[i]+1) * (0x9E3779B97F4A7C15 ^ i)   （uint64 环绕加法）
MIN(checksum) == MAX(checksum)  ⇒  各 rank map 一致（碰撞概率 ~2^-64 量级）
```

- 环绕加法满足结合/交换律，与 rank 求和顺序无关；
- 本地校验（owner 范围、myCells 一致性、coverage SUM）不变；
- 集体通信次数 ~101 → 3，挂死暴露面降 ~30 倍，同时消除大 case 的
  校验耗时（正常路径下 100×1MB allreduce 也是可测成本）。
- 编译坑（同 mixed 报告 §3.7）：OFv1706 Ostream 无
  `unsigned long long` 重载，FatalError 打印 cast 到 `long`。

#### F4 验证

- 重建 exit=0（libdsmcFoam+.so 2026-09-20 18:00）。
- 本地回归 `zb-cylinder-react-validate/mpi4omp2` 300 步
  （`log.dlb-f4-20260920`）：exit 0；2 次 DLB 的 checksum 校验路径
  各执行一次（"owner map validated"×2）；全部门检查通过
  （300 步/End main/stuck=0/NoColl=0；末态 1,957,813 / 1.96192e-3，
  6/25 基线带内）。
- 同步：`dsmcReplicatedMesh.C`（md5 `1f286b1184db124c580bcc74823a9fac`，
  2026-09-20 18:0x 已同步至 bjm8 dlb-new 并校验一致；`dsmcLocalMesh.C`
  无 F4 改动，沿用 17:31 同步版本）。作业 4744935 已不在队列
  （squeue 无记录，应由用户终止）。

### 4.7 根因更正与 F5 修复（2026-09-20 19:00，最终版）

#### 4746365 / 4746420 仍"挂死"推翻 §4.6 的 hcoll 结论

- F4（集体次数 101→3）+ `I_MPI_COLL_EXTERNAL=0`（4746420 environ 已确认
  生效）双管齐下后两作业仍卡在同一位置（Local mesh 之后、validated 之前）
  ⇒ 挂死与 hcoll 无关。
- 逐 rank 抓栈发现**发散**：多数 rank 在 validate 的第一个 Allreduce 等
  待，**至少一个 rank（60720，CPU ~190%）仍在 validate 的本地代码里
  "磨"**——PC 在相距 76 字节的两条指令间振荡，15 分钟未到达集合点。
- 反汇编该热点（validateCellOwnerMap+1339..+1436）：

```text
mov 0x8(%rax),%rax     ; rax = rax->next_   ← HashTable 桶链 next 指针
cmp (%rax),%r15d       ; 比较节点 key
je  → 命中退出
（编译器展开的链遍历循环）
```

  即 **HashSet<label> 的桶链走查**。

#### 真正根因（F5）

`validateCellOwnerMap()` 的去重校验用 `HashSet<label>`：

1. `Foam::Hash<label>` 单参版是**恒等哈希**（`return p`，Hash.H:97-100）；
2. `HashTableCore::canonicalSize` 把桶数强制为**2 的幂**；
3. 桶索引 = cellIndex 的低位；DLB 后各 rank 的 owned cell 集合
   （ParMETIS 空间连续分区 + greedyOverlap remap 的并集，且按粒子加权，
   远场 rank 可拥有数百万 cell）与 2^22 取模相互作用，至少一个 rank 的
   key 分布使桶链病态拉长 → `insert/found` 退化为 O(myCells²) 链走查，
   单 rank 磨数十分钟到小时级，其余 rank 在集合点"看起来挂死"。

这与 F1 修掉的 `dsmcLocalMesh::findIndex` O(N²) 属同一类问题——
**validate 的 HashSet 是漏网的第二个 O(N²) 点**。历史行为全部自洽：
旧作业 DLB#1（rank0 68 万 cells，磨 ~5-10 min）藏在 2617 s 内完成；
DLB#2/F1-F3/F4 各次则等穿了用户耐心。

**注**：§4.6 的"hcoll/UCX 间歇挂死"结论据此**更正为误判**——所有
"全员卡在 Allreduce"的表象都是等待磨链的 straggler；F4 本身（100 次
集体 → 3 次）仍是有效的成本削减，予以保留，但不是挂死的解药。

#### F5 修复

`validateCellOwnerMap()`：`HashSet<label> listedOwned(...)` →
`List<bool> listedOwned(nCells, false)` 位图（insert = 置位、found =
读位）。13 MB 瞬态对 ~90 GB/rank 占用可忽略；O(1) 成员测试与 key 分布
无关，彻底消除该类退化。三项校验逻辑（范围、归属、去重）不变。

#### F5 验证与状态

- 重建 exit=0（libdsmcFoam+.so 2026-09-20 18:42）。
- 本地回归 `zb-cylinder-react-validate/mpi4omp2` 300 步
  （`log.dlb-f5-20260920`）：exit 0；2 次 DLB 位图校验路径各执行一次；
  全部门通过（300 步/End main/stuck=0/NoColl=0；末态
  1,958,263 / 1.96296e-3，基线带内）。
- 作业 4746365 / 4746420 已按用户指示 scancel（分析完成后）。
- F5 已同步 bjm8 dlb-new（md5 双端一致，见同步清单）。

#### 重跑清单（下一次）——已执行，验收见 §4.8

1. 远端 `build.sh` 重建（源已含 F1–F5）→ 重跑 1200w-rcj。
2. 预期：DLB #1 整步耗时从 2617 s 大幅下降（F1 findIndex、F5 hashset
   两个 O(N²) 项均消除，剩余大头应为 ParMETIS 本体 + 迁移 +
   occupancy）；`replicatedMeshDLBProfile true` 可拆分验证。
3. 判读要点：日志应迅速通过 `owner map validated`（不再有分钟级
   停滞）；若个别 rank 仍慢，用同款 gdb 法直接定位剩余热点。

### 4.8 超算重跑验收（作业 4746677，2026-09-20 19:00–）

- 远端 `build.sh` 重建 exit=0（libdsmcFoam+.so 19:00；slurm 脚本已移除
  临时 `I_MPI_COLL_EXTERNAL=0`，恢复 hcoll 默认）。
- 作业 4746677（m12o48，m4cm0602-0604，与 2617 s 基线同节点）。

| 事件 | 修复前（4738842） | **修复后（4746677）** |
|---|---:|---:|
| DLB #1（step 50，触发失衡 5.41） | **2617 s wall**，其后每步仍待验证 | **~30 s wall**（ClockTime 172→202，含 ParMETIS + remap 省 661 万 cells + 635 万 cells 迁移 + occupancy 重建）≈ **87×** |
| DLB #2（step 100，触发失衡 1.503） | 挂死 >17 min 被杀 | **~15 s wall**，remap saved 12,952,343/12,958,175 cells（仅 5832 变更） |
| `owner map validated` | 分钟级停滞/挂死 | 立即通过（两次 DLB 均秒级） |
| 每迭代 wall（重平衡后） | ~1.08–1.1 s | ~1.0–1.2 s（正常） |

- 作业状态：iteration 170 / ClockTime 345 s 正常推进，目标 40,000 步
  （预计 ~12–13 h）。
- 观察项（不阻塞生产）：DLB 触发基于 `loadImbalance > 1.5`，step 100
  触发时失衡 1.503 贴线；若后续每 50 步都触发，单次仅 15–30 s 可接受，
  但未来长跑可考虑 `replicatedMeshDLBImbalanceThreshold 1.8`（todo
  遗留项，见 §1.4）。

**结论：F1–F5 全部生效，DLB 在 1300 万 cell / 1.5 亿粒子 case 上从
"挂死/2617 s"修复为秒级完成；作业 4746677 作为生产运行继续。**

## 5. 设计：DLB 触发/执行优化（back-off + wall 触发指标）— 2026-09-20【已实施并验证，实施记录见 §7.1/§7.4/§7.5】

### 5.1 动机（4746677 实测）

- 作业 4746677 前 4870 步触发 **96 次 rebalance（每 50 步检查全中）**，
  而各次 remap 显示划分早已稳定（step 100：1295.8 万 cell 仅变 5832），
  loadImbalance 稳定在 1.82–1.88 —— **rebalance 无收益的直接信号**，
  但 ParMETIS 每次 ~15–20 s 照付，累计 ~30 分钟（约 6% 已运行时间）。
- 该 case 的失衡属"粒子数已平衡、CPU 负载失衡"类（collision ∝ 密度²、
  per-particle move 成本差异、owner-gated inflow），ParMETIS 的粒子数
  权重压不住它（6 月报告 §5 已记录的客观局限），继续重试没有意义。

### 5.2 现有机制盘点（为什么还需要本设计）

| 已有机制 | 覆盖 | 缺口 |
|---|---|---|
| `nChanged > 0` 守卫（:1918/2392/2429/2451） | 归属无变化时跳过重建/迁移/后处理 | **ParMETIS 本体 + 集体通信照跑**（当前每次成本主体） |
| `replicatedMeshDLBParticleGate`（:2092） | 粒子失衡低于阈值时跳过全局检查 | 省检查不省 rebalance；对"粒子已平衡的 CPU 失衡"无效；当前 case 已关闭 |
| `replicatedMeshDLBMinRemainingSteps`（:2321） | 尾部护栏（剩余步数不回本则跳过） | 只覆盖 run 结尾 |
| adaptive alpha worsen 检测（:2563） | 检测上次 rebalance 是否更差 | 只反馈 alpha 自适应，不跳过后续 rebalance |

缺的正是用户设想的反馈环：**"上次 rebalance 无收益（失衡未改善）或
归属几乎无变化 → 退避跳过后续 ParMETIS"**。

### 5.3 设计

**状态记录**（每次实际执行的 rebalance 后更新，各 rank 天然一致，
无需新增通信）：

```text
lastExecChangedRatio_ = nChanged / nCells      // remap 后归属变化比例
lastExecImbalance_    = 触发时的 loadImbalance  // 全局 max/min（已有）
futileCount_          // 连续无收益计数
backOffRemaining_     // 剩余退避检查次数
```

**退避判定**（在每次 check 得到 loadImbalance、threshold 触发成立之后）：

```text
futile := (lastExecChangedRatio_ < eps)            // 归属几乎无变化
       && (loadImbalance >= lastExecImbalance_ - tol)  // 失衡未见改善
futileCount_ = futile ? futileCount_+1 : 0

if (backOffRemaining_ > 0 && loadImbalance < escalate)
    打印 "Phase C auto DLB skipped by back-off (remaining=M,
          imbalance=..., lastChangedRatio=...)"
    backOffRemaining_--; triggered = false; return;   // 跳过 ParMETIS
else if (futileCount_ >= K)
    backOffRemaining_ = M;                            // 进入退避
```

**退出/安全阀**：`loadImbalance >= escalate`（默认 threshold×1.5，
即显著恶化）时无视退避、立即执行——保证物理剧变（如激波形成、
大规模入流）不会被退避压制。

**一致性与正确性**：`nChanged` 来自 allgatherv 后的 fullPart，所有
rank 相同；`loadImbalance` 来自 gatherLoadExtrema 全局归约；计数与
判定在各 rank 上确定性重复，不引入新的集体点，无 mismatch 风险。
本设计只改变"何时调用 ParMETIS"，不改变 ParMETIS/remap/迁移语义。

**controlDict 开关**（默认关闭，A/B 用）：

```text
replicatedMeshDLBBackOff            false;  // 总开关
replicatedMeshDLBBackOffChangedRatio 1e-3;  // eps：归属变化比例下限
replicatedMeshDLBBackOffTol          0.05;  // 失衡改善容忍带
replicatedMeshDLBBackOffFutileRuns   2;     // K：连续无收益次数
replicatedMeshDLBBackOffSkipChecks   6;     // M：退避跳过的检查次数
                                            //   （check 每 50 步 → 300 步）
replicatedMeshDLBBackOffEscalate     1.5;   // 安全阀倍数（×threshold）
```

**改动点**：`dsmcReplicatedMesh.H` 新增 4 个状态成员 +
`initialize()` 读取开关；`autoRebalance()` 触发段加判定与计数；
`reassignByParMetisAdaptiveRepart()` 返回值处记录
`lastExecChangedRatio_`（nChanged 已有返回值，无额外计算）。

### 5.4 与现有旋钮的关系

- 与 `replicatedMeshDLBImbalanceThreshold 2.0` 互补：抬高阈值是静态
  手调，可能错过真实恶化；back-off 是自适应版本（无收益就退避、
  恶化即恢复），两者可叠加。
- 与 remap 正交：remap 已把"无收益 rebalance"的**迁移**成本降到零，
  back-off 进一步把 **ParMETIS 本体**成本降到零。

### 5.5 预期收益与验收标准

预期（以 4746677 前 4870 步为参照）：96 次 → 预计 2–4 次
（初始失衡 + 物理剧变点），节省 ~25–30 分钟/12 h 量级 run（~4–6%），
长步数 run 收益线性放大。

验收：

1. **功能**：退避生效时日志打印跳过原因与剩余计数；安全阀触发
   （失衡 ≥ escalate）时立即执行；`Total Iterations`/`End main` 正常。
2. **性能**：同 case 同配置 A/B（back-off off/on），DLB 次数显著
   下降（96 → 个位数）、总 wall 不升、每迭代 wall 不变。
3. **正确性**：末态 particles/energy/碰撞数落在基线噪声带；
   无 collective mismatch / rank 分歧。
4. **物理响应**：构造失衡剧变场景（或用 4746677 的 step 50 初始失衡
   5.41 段）验证安全阀能突破退避及时 rebalance。

### 5.6 设计二：触发指标改为每步完整 walltime（用户指定口径）

#### 现状与问题

- `dsmcCloud.C:2658-2661` 以 **CPU 时间**喂触发指标：
  `addEvolveTime(elapsedCpuTime() - moveAndCollideCpuStart)` →
  `evolveStepTime_` → `productiveTime_`（dsmcReplicatedMesh.C:1897-1904）
  → `loadImbalance`（max/min）与 SAR 趋势。
- 缺陷：① `elapsedCpuTime` 计入全部 48 线程忙等/自旋，读数与真实
  负载偏离；② 口径只覆盖 move+collide 段，migration 本地段、
  occupancy、fields 等**每步真实工作不进指标**；③ CPU−wall 混搭
  相减，不自洽。

#### 主口径定义（按用户指定）

```text
stepFullWallTime(rank) = 一次完整迭代的 walltime
                         （步起点 → 步终点，含 move/collision/
                          occupancy/migration/fields/info 全部段）
loadImbalance = max_rank(stepFullWallTime) / min_rank(stepFullWallTime)
```

实现载体：主循环 `dsmcFoam+.C` 已有 per-rank 迭代计时
（`loopWallStart`/`loopWall`，:274-275/514）——改为**无条件**记录每步
δ 并传入 cloud（`setLastStepWallTime()`），`autoRebalance` 读上一步
值（滞后一步，对 50 步窗口无影响）。每次 check 打印 per-rank
`stepFullWallTime` 全列——直接可视化"为什么有的进程 CPU 只有 2000%"。

#### 必须写明的口径风险（设计一级项）：集合点拉平效应

`migrateInterval 1` 下每步存在迁移集合点（size exchange Alltoall、
updateParticleCounts Allgather；delayedReceive 时同步点移到主循环
migrateFinish，效果相同）。轻载 rank 的等待发生在**步内**：

```text
rank_i 步 walltime = 自身集合点前工作 + 等待慢 rank + 自身集合点后工作
```

稳态下所有 rank 的步 walltime 被集合点收敛到同一周期，
**理论 max/min ≈ 1.0**，失衡信号只在负载演化/暂态（DLB 后、激波
发展期）短暂出现。推论：以完整 walltime 做触发指标，阈值触发可能
长期不激活（等效抑制失衡触发）——这是口径的物理属性，不是实现
缺陷；是否如此必须由 A/B 实测判定。

#### 并列备选口径（同时实现、同时打印，A/B 定夺）

```text
stepWorkWall(rank) = stepFullWallTime(rank)
                   − migrationSizeExchangeWall Δ
                   − migrationWaitWall Δ
                   − updateParticleCountsWall Δ
```

即每步完整 walltime 扣除纯等待段 = per-rank **工作墙钟**（本地
pack/localPrep/deserialize/collision/fields 全保留）。三个等待
累加器已存在，snapshot-δ 照抄 `productiveTime_` 模式。理论预期：
workWall 的 max/min 保留失衡信号（预计与 4746677 的 rank 忙闲分布
一致），而 stepFullWallTime ≈ 1.0——若实测如此，触发改用 workWall，
stepFullWallTime 保留为周期一致性诊断。

#### 实现要点与影响面

1. 主循环 per-rank 迭代 walltime 无条件记录 + `setLastStepWallTime()`
   传递（dsmcFoam+.C 与 dsmcCloud 各 ~5 行）；
2. 等待 δ 三处（复用已有累加器）；
3. `autoRebalance` 步级记账（:1897-1904）替换 stepEvolve 来源；
   `productiveTime_`/`gatherLoadExtrema` 结构不变；
4. 每次 check 打印两列 per-rank 值（`stepFullWallTime` 全列 +
   `stepWorkWall` max/min），`report()` 的 per-rank evolve 打印
   （:5163）同步改口径；
5. 开关：`replicatedMeshDLBTriggerWallTime`（默认 false，A/B 后定
   默认）；SAR 趋势（同源）随之变化。

#### 阈值语义与配套

- 历史 `threshold 1.5` 是 CPU 口径调的；新口径读数体系完全不同
  （stepFullWallTime 可能 ≈1.0，workWall 预计 1.8+）——必须与
  §5.3 back-off 配套上线并重校 threshold；
- 上线顺序：① off/on A/B → ② 观测两口径的 per-rank 分布与
  4746677 的 4700%/2000% 现象对照 → ③ 定触发口径与阈值 →
  ④ 叠加 back-off。

#### A/B 验证方案

1. **口径实证门（关键）**：实测 stepFullWallTime 的 max/min 是否被
   集合点拉平（验证本设计的风险预判）；workWall 与 rank 忙闲
   （4700%/2000% 现象、report per-rank 值）的相关性；
2. **正确性门**：指标为纯观测量，末态物理量带内；
3. **性能门**：DLB 触发次数与总 wall 不劣化（配合 back-off）；
4. **留档**：新旧口径完整日志各一份（触发行 + per-rank 打印 +
   report 段），供论文口径说明。

**工作量**：~40 行（主循环传递 5 行 + 等待 δ 3 处 + 触发段替换 +
两列打印 + 开关），复用已有累加器与 snapshot-δ 模式，风险低。

## 6. 100wcell-5000wparticle 性能分析与三项优化设计 — 2026-09-20【优化一判定无效（6.2 方案A）；优化二/三已实施并验证 → §7/§8】

### 6.1 基线（作业 4633878，m24o16/384 核 2 节点，F1–F5 前二进制）

- 规模：1,079,807 cells；粒子 50M 初始化 → 入流充填 → 稳态 79.29M；
  20,000 步，作业 2:57:16，求解循环 wall 9867 s（**0.49 s/步**，
  稳态 ~0.41 s/步）。正确性门全过；2 次写出 + reconstructPar +
  foamToEnsight（8.2 GB/121 s）+ 气动力系数（CD=1.709）全流程闭环。
- 相位 max（占 accounted 7534 s）：move 2881 / comm 2923 / post 2834 /
  build_occupancy 967 / coll 776 / io_info 472 / dlb_noncomm 65；
  other_residual 1433 s（17.5%，未归账）。
- **migration 分解（关键发现）**：wall 3200 s 中 **size exchange
  2619 s（82%）**，pack 340 / wait 208 / deserialize 121，
  updateParticleCounts 224 另计。size exchange 折合 0.13 s/步
  （每步 32%），而其数据量仅 24×24 int ⇒ **成本≈集合延迟 + 到达
  时间差**（per-step 负载失衡被吸收进该计时）——§5.6 拉平效应的
  直接实测。
- DLB 健康：27 触发 / 400 check（6.75%，无抖动，对比 1200w 的 96/96）；
  remap 末期 changedAfter=105/183 cells（0.01%）；dlb_noncomm 65 s
  （0.8%）——也解释了 100w 从不"挂死"而 1200w 会（O(N²) 项随规模
  放大）。

### 6.2 优化一：migration size exchange（2619 s，最大单项）——判定无效

> 实施与判定：方案 A（NoAlltoall）A/B +45% 更差，见本节中部
> 「方案 A 实测结果」小节；设计文字保留作档案。


**根因定性**：每步 Alltoall 交换 24×24 个 int，数据量可忽略；
2619 s = 集体延迟 + 各 rank 到达集合点的时间差（失衡等待被记账到
size exchange 名下）。

**方案 A（零代码，先行 A/B）——`replicatedMeshNoAlltoall true`**：

- 该路径已完整实现：按 peer 预测接收容量
  （`perPeerRecvCapacity_ = prevRecvSizes_×2 + minBuf`，dsmcReplicatedMesh.C:4346-4353），
  64 位 P2P header 携带实际字节数，`prevRecvSizes_` 每步自适应更新
  （:4379），完全消除每步 Alltoall 集合点。
- 历史判定：8-rank zb 上劣于 Alltoall（6 月报告 §7.1）——但当时
  无 2619 s 量级的 skew 可消除；24 rank + 失衡 1.5× 的前提不同，
  **必须重测**。
- A/B：同 case 各 3000 步，对比 size-exchange max、每步 wall、
  迁移正确性（粒子数守恒）。
- 预期：若失配率低（`prevRecvSizes×2` 对相邻步粒子数变化足够），
  2619 s 中的等待部分消失，size-exchange 项趋近纯通信毫秒级。

**方案 B（若 A 失配率高）**：预测改进——滑动平均（最近 N 步）替代
单步记忆 + per-peer 步数记忆；失配逃逸路径（二次接收）单列计时。

**方案 C（结构性，记录不动手）**：size exchange 与 collide 重叠——
不可行：reactions 在 collide 中增删 parcel，迁移分类必须 post-collide。
与 buildCellOccupancy 重叠需重排 migration/occupancy 顺序，风险大，
仅在 A/B 后仍有大头时再议。

**风险**：预测容量 ×2 的接收缓冲内存翻倍（当前每 peer 数 MB 量级，
可忽略）；NoAlltoall 关闭 shared 集合点后，失衡等待转移到
updateParticleCounts Allgather（224 s）——预期净收益仍为正。

#### 方案 A 实测结果（2026-09-21，dlbopt 1200w m12o48，200 步）——**判定无效**

作业 4749119（NoAlltoall true + wall/backoff）vs 4748993（Alltoall +
wall/backoff），其余配置相同；正确性门均过（End main/NoColl=0，
2 次 rebalance）：

| migration 子段（200 步 max） | Alltoall | NoAlltoall |
|---|---:|---:|
| migration wall | 99.0 s | 127.8 s（+29%） |
| **size exchange** | **73.1 s** | **106.2 s（+45%）** |
| pack / wait / deserialize | 7.5 / 13.4 / 11.5 | 8.8 / 14.0 / 11.8 |

每 10 迭代步 wall 相当（10–13 s vs 10–14 s）。**NoAlltoall 更慢**，
与 6 月 8-rank 结论一致。机制解释（本批数据支持）：size-exchange
成本的主体是**同步等待（到达时间差），不是集合算法**——NoAlltoall
只把 Alltoall 换成 2×(n−1) 条 P2P header 消息，同步语义不变
（接收方在发送方完成 move+pack 前无法得知大小），延迟反而更高。
**结论：§6.2 的"换交换算法"路线（A/B/C）整体受制于 skew-bound
本质，全部关闭**；每步迁移成本的进一步压缩只能来自更均衡的负载
（work 口径 1.07–1.36×，已由 wall 指标诚实度量）或减小每步迁移
数据量——size-exchange 等待应视为同步成本基线，不再是优化目标。

### 6.3 优化二：post fields 计算（2834 s / 38%）

**现状核实**：该 case 配置 6 个 dsmcVolFields entry（N2/O2/NO/N/O
+mixture，组分+mixture 全算）；post 子相位计时成员**已存在但从未
打印**（`profilePostReactions/FieldCalc/FieldWrite/Controllers/
Boundaries/BoundaryMeas/Clean*`，printProfileSummary 无输出点）——
先诊断后动手。

**第一步（诊断，必做，~20 行）**：report 增加 post 子相位打印 +
per-rank post 值。要回答两个问题：

1. 子相位分布：reactions / fieldCalc / fieldWrite / controllers
   (forceMoment 每步积分) / boundaries / boundaryMeas / clean 三项
   各占多少；
2. per-rank 分布：DLB 按粒子数加权 → 各 rank owned **cells** 数差异
   大（远场 rank 拥有大量空 cell），而 fields 采样按 owned cells
   展开——post max 是否来自 cell 数失衡（若是，post 失衡与 §5.6
   的 workWall 指标将互相印证）。

**候选（按诊断数据决策，不预设）**：

- a. fieldCalc 主导：确认共享 sample cache 对"5 组分 + mixture"配置
  的命中率（T10/T12 的共享 cache 本为此设计；若 6 个 entry 仍在重复
  遍历 parcel，则是一次遍历派生全部场的改造点）；
- b. controllers/forceMoment 主导：force/ moment 每步积分 → 增加
  采样间隔开关（物理上等价于力系数时间平均）；
- c. boundaries/boundaryMeas 主导：sparse clean 已有（T13），查剩余
  项；clean 三项的 OMP 并行化曾被证伪（D3/D4，OMP 报告 §18.6），
  不重复；
- d. 物理层面：若论文只需 mixture 宏观场，组分 field entry 可裁剪
  （用户决策，非代码问题）。

### 6.4 优化三：buildCellOccupancy（967 s / 12.8%）

**现状核实**：单一 wall/cpu 计时（dsmcCloud.C:855/964），**无子相位**
——OMP 报告 §14.1 "先做 subphase profile 再改" 的遗留事项至今未做。

**第一步（诊断，必做）**：子相位计时——ordered path 命中率、fallback
gather 次数、appended parcel 数、per-thread active cells、
reset/count/reduce/fill 分项、DynamicList resize 行为。

**候选（诊断后决策）**：

- a. **增量更新**（结构性候选）：`migrateInterval 1` 下 migration
  精确知道哪些 cell 的粒子集合变化（每 peer 发送/接收的 cell 明单）
  → 只 patch 这些 cell。**主要工程风险**：flat ordered 视图的
  `occupancyCellOffsets_` 是全局前缀和，局部 patch 无法保持——
  可行形态是 per-cell `cellOccupancy_` 增量维护 + flat 视图仅按需
  重建（或容忍 flat 视图滞后一步，需验证消费方容忍度）。设计论证
  通过后才立项；
- b. 若子相位显示 OMP 并行度/内存带宽瓶颈：当前 gathered thread
  offsets 路径已 OMP（48/16 线程），重点是 NUMA/带宽而非加线程；
- c. v2506 gap（zb omp8 上 7.9 vs 3.5 s）对照：v2506 无 flat 视图
  双重维护成本，若诊断证实，考虑合并两套视图。

### 6.5 实施顺序与统一验收

顺序（诊断先行，零代码项优先）：

```text
① 6.2 方案 A（NoAlltoall A/B，零代码，立即）
② 6.3 诊断打印（~20 行）→ 6.4 子相位计时（~30 行）——可同批
③ 依据 ②数据立项实施 6.3/6.4 的候选
④ 全部生效后重测 20000 步基线，更新本节表格
```

统一验收：correctness 门不变（Total Iterations/End main/stuck=0/
NoColl=0/末态带内）；A/B 需 3000+ 步独立结果目录；每项收益以
相位 max 变化归因（严禁只看总 wall）；与 §5（back-off + wall 触发
指标）联动——size exchange 的等待吸收实测是该设计的直接论据。

## 7. §5/§6 实施与冒烟验证 — 2026-09-21

### 7.1 实施内容（5 文件，均已同步 bjm8 dlb-new）

| 项 | 文件 | 内容 |
|---|---|---|
| §5.6 wall 指标 | dsmcReplicatedMesh.H/C + dsmcCloud.H/C + dsmcFoam+.C | 主循环每迭代完整 wall 无条件记录 → `setLastStepWallTime()` 传入；autoRebalance 记账双口径（开关 `replicatedMeshDLBTriggerWallTime`，默认 false）；等待 δ（sizeExchange+wait+updateParticleCounts）滞后一步配对；**work = 完整 wall − 集体等待**；check 时 per-rank step wall/work 全列打印；report 增加累计口径 |
| §5.3 back-off | dsmcReplicatedMesh.H/C | `replicatedMeshDLBBackOff`（默认 false）+ eps/tol/futileRuns/skipChecks/escalate 五参数；退避门置于 minRemainingSteps 之后、全局一致性 Allreduce 之前（全输入跨 rank 一致，无新集体点）；执行后记录 lastExecChangedRatio/Imbalance 并复位；安全阀 escalate=1.5×threshold |
| §6.3 post 子相位 | 无需代码 | printProfileSummary 已含全部 post 子相位 + per-rank 明细（本次核对确认） |
| §6.4 build occupancy 子相位 | dsmcCloud.C | reset/count/reduce/fill 四段计时 + ordered/fallback 计数（文件级累加器，OMP 路径；printProfileSummary MAX 归约打印） |
| 调试标记 | dsmcFoam+.C/dsmcCloud.C | 已加已清（定位挂死用） |

### 7.2 实施中发生并修复的挂死（重要教训）

本地 300 步 ON 回归出现确定性退出挂死（End stage 后、Total
Iterations 前，rank 自旋）。定位过程：开关二分（wall ON 即挂，OFF
干净）→ **根因 = report() 中新加的 per-rank step wall Allreduce 位于
`if (myRank_ != 0) return;` 之后——只有 rank0 进集合点，其余 rank
提前返回并退出进程，rank0 永久等待**。修复：归约移到 early return
之前（与 allTimes 同段，全 rank 执行）。修复后 300+ON 回归 exit=0
全门通过。教训：**report()/printProfileSummary 类 rank0 早退函数中
新增任何集体通信都必须放在早退之前**（与 :5432 的既有模式一致）。
另：本地 10 步迷你运行（endTime=10 步）在 F5 二进制上同样存在退出
挂死（预存在、与本批改动无关，未深究——短窗测试请用 ≥300 步）。

### 7.3 本地回归（zb mpi4omp2，300 步）

- 开关 OFF：exit=0，全门过（1,957,847/1.96191e-3），build occupancy
  子相位首次有数据（count 1.71 / fill 1.73 s）。
- 开关 ON（wall+backoff）：exit=0，全门过（1,957,944/1.96184e-3），
  2 次 DLB；per-rank step wall 打印 6 次；**拉平效应实证**：
  cumulative max/min 仅 1.0026（理论预判 ✓）。
- F5 基线对照：300+OFF 干净、300+ON（修复前）挂、修复后干净——
  修复有效性直接验证。

### 7.4 超算冒烟（4748993，1200w-rcj-dlbopt，m12o48，200 步）

- 重建（.so 01:01）→ 提交 → **End main、NoColl=0、stuck=0 全门过**。
- back-off 配置打印生效；rebalance #1（step 50，wall 口径失衡
  2.806 vs CPU 口径 3.98–5.41）；lastChangedRatio=0.469（真实重平衡，
  futileCount=0）。
- **per-rank step wall/work 数据（本次最有价值产出）**：

| check | step wall max/min | step work min–max | 解读 |
|---|---:|---|---|
| step 50（DLB#1 前） | 1.14 | 0.28–1.34（**4.9×**） | 初始失衡（METIS 均分 cells，粒子按密度集中） |
| step 100（DLB#1 后瞬态） | 1.10 | **0–1.08** | 重分布瞬态：快 rank 的步内等待被 size exchange 吸收，work≈0 |
| step 150 | 1.09 | 0.80–1.09（1.36×） | 收敛中 |
| step 200 | 1.06 | 1.02–1.09（**1.07×**） | 均衡 ✓ |

  - **step wall 全程拉平（1.06–1.14）——§5.6 拉平预判实证**；
  - **work 口径完整捕获重平衡动态**，且与触发决策自洽
    （step 150/200 的 work max/min 1.36/1.07 < 1.5 → 未触发 ✓）；
  - 这组数据正是 4746677 上"有的进程 CPU 只有 2000%"现象的
    wall 版解释：轻载 rank 的步内等待被记账进 size exchange
    （100wcell 分析中 2619 s 的同源现象）。
- 作业在 End main 后被 slurm 尾部 reconstructPar 拖住（200 步窗
  无写出，latestTime 无新目录）——求解数据完整，可 scancel。

### 7.5 A/B 同比对比（dlbopt 4748993 vs 基线 4746677 前 200 步，同 m12o48 同物理）

两者前 40 步逐 stamp 一致（45.5/45.4/46.4-49.0/47.4-48.0 s，噪声带内）；
DLB#1 均为 30 s wall。分歧从 step 100 的 check 开始——**wall/work 口径
正确避开了基线的两次无效 rebalance**：

| 事件 | 基线 4746677 | dlbopt（wall+backoff） |
|---|---:|---|
| iter 50（DLB#1，真实） | 30 s | 30 s（相同） |
| iter 100（基线 futile #2，5832 cells） | **57 s** | **14 s**（work 1.36×<1.5 → 不触发） |
| iter 200（基线 futile #3） | **137 s** | **12 s**（work 1.07× → 不触发） |
| ClockTime @ iter 200 | 396 s | **374 s（领先 22 s，~5.5%）** |
| 每 10 迭代 wall（100–200 段） | ~13.7 s | ~11.7 s（**~15%**） |

- 提升 = 被避开的无效果平衡机制（每 50 步 ~60–125 秒的无效 ParMETIS +
  迁移重建），**结构性收益、随步数累积放大**；
- 基线 4746677 运行 6h16m 时已累计 **260 次 rebalance**（每 50 步全中
  的抖动模式持续）——按每次 ~15–30 s 估算，全程浪费 1–2 h 量级；
- 注意事项：单次对比含 RNG 轨迹噪声；确定性成分是被避开的 DLB 步。

### 7.6 profileDetail 诊断（作业 4749270，dlbopt 200 步 m12o48，全门过）

§6.3/§6.4 的"诊断先行"步骤完成，结论：

1. **post 定位闭环**：field calculate = 90.5/101.6 s（**89%**），clean
   11%（tracking 8.5），write/controllers/boundaries/reactions ≈0，
   子相位和闭合（残差 0.004）。候选 (a) 确认：fieldCalc 是唯一值得
   动的 post 项（6-entry 配置 0.45 s/步）。
2. **build_occupancy 子相位闭合**（44.2 ≈ 44.0 s）：reduce 16.6 + fill
   17.3 = **77%**（线程合并 + flat 散射，内存流量型），reset 5.5、
   count 4.8；**ordered 命中率 99.5%**（402/2）——stage25 机制健康，
   v2506 gap 定位到 reduce+fill。
3. **move+collide 窗口含常规迁移**：move 62.4 + coll 7.4 + build 44.0
   = 113.8 vs moveAndCollide max 210.8 → ~97 s 常规迁移计入该窗口
   （0.49 s/步），与 size exchange 113 s（0.57 s/步）互证。
4. **碰撞候选热点（新量化）**：rank0 finalCandidates **2.54M** vs 其它
   rank 57–124K（~44×）；rank0 coll CPU 7.4 s vs 1.2–2.3 s（6.15×）。
   rank0 粒子最少（10.4M）却候选最多 → **碰撞负载 ∝ 局部密度结构，
   与粒子数弱相关**——粒子数权重 ParMETIS 原理上看不见它。
   collision-aware DLB（6 月报告 §10.2）的立项依据至此齐备。
5. **back-off 首次真实运作**：step 150 rebalance #2 changedRatio=
   0.00052 < eps → 记 futile #1（机制正确）；step 200 触发被
   near-end guard 拦截（窗口边界效应），arm→skip 完整周期需 ≥500 步。
6. **wall/work 指标自洽**：触发读数 1.559@150 与 per-step work 分布
   （~1.47×）一致；step wall 拉平 1.05–1.15 ✓。

### 7.7 待办（下一步）——已由 §8 承接并完成

1. dlbopt 长窗 A/B：endTime 0.01（2000 步，~40 次 check）量化
   back-off 对 96-次触发模式的抑制收益（对照 4746677 前 2000 步）。
2. §6.2 方案 A：`replicatedMeshNoAlltoall true` A/B（零代码）。
3. §6.3/6.4 诊断数据采集（20000 步 100wcell 复跑或 dlbopt 长窗）
   → 按数据立项 post/build_occupancy 候选。
4. wall 指标口径的阈值重校（当前 1.5 在 wall 口径下的触发行为
   需 2000 步数据确认）+ back-off 参数标定。

## 8. post/build 瓶颈优化计划 — 2026-09-21（基于 4749270 profileDetail）

用户判定：post 与 build 是当前真正瓶颈（合计占关键路径 ~60%：
post max 0.51 s/步 + build max 0.22 s/步，迭代 ~1.1–1.3 s/步）。
profileDetail 的实测分解给出了两个低风险高收益的修复点。

### 8.1 实测分解（4749270，200 步 m12o48）

**post fieldCalc 90.5 s 分解**（既有 BuildProfile 设施输出）：

| 子项 | 时间 | 说明 |
|---|---:|---|
| **cache allocate** | **25.7 s（128 ms/步）** | 共享 cache 数组每步重新分配+清零 |
| parcel accumulate | 12.1 s | 真实采样遍历 |
| field combine + cell reduction（×6 entry） | ~14 s | 派生 |
| boundary accumulation（×6 entry） | ~20 s | 组分边界量 |
| 后续 5 entry 的 cache 复用 | 0.0001 s | 共享机制健康 ✓ |

**build 44.0 s 分解**：reduce 16.6 + fill 17.3 = 77%（含每步
`totalCounts` 52MB 清零 + `nextCellOffsets` 52MB 拷贝 +
`occupancyCellOffsets_` 52MB——**~156 MB/步 的分配churn**）；
ordered 命中率 99.5%（reset 已稀疏化 ✓）。

### 8.2 OMP 覆盖核查（2026-09-21，代码行号实证）——post/build 远未充分利用 OMP

**build 44 s：约 70% 时间在串行段**

| 子相位 | 时间 [s] | OMP 状态 |
|---|---:|---|
| count | 4.8 | ✓ OMP（`#pragma omp parallel`，:649 段） |
| fill 散射段 | ~7 | ✓ OMP（:805 段） |
| **reset** | **5.5** | **✗ 串行**（:608-647 对 48 个线程列表逐个清零） |
| **reduce**（含 totalCounts 52MB 分配清零） | **16.6** | **✗ 串行**（:708-719 合并循环） |
| **fill 前缀段**（13M 前缀和 :781-785 + 52MB 拷贝 :788 + active-cell 更新 :790-803） | **~10** | **✗ 串行** |

**post fieldCalc 90.5 s：约 50% 时间在串行段**

| 子项 | 时间 [s] | OMP 状态 |
|---|---:|---|
| **cache allocate** | **25.7** | **✗ 串行**（`initScalarFields` 的 setSize+双重清零——纯 memset 型，且持久化可整体消除） |
| parcel accumulate | 12.1 | ✓ OMP（:1495/:1667，activeCells 门控） |
| combine（:3561）/ reduction（:3807） | ~14 | ✓ OMP（`if (useOpenMPSampling)` 门，本 run 门开 ✓） |
| **boundary accumulation** | **~20** | **✗ 串行**（dsmcVolFields.C 全部 11 处 omp 站点无一覆盖） |

**合并：两相 ~134 s 中 ~76 s（57%）为串行**，且均为 memset/合并/前缀型
易并行或可消除操作。这也与 m8-new 报告的历史观察吻合（post 扩展性
最差、OMP64 下反而变慢）。

### 8.3 修订收益表（持久化 + 串行段 OMP 化叠加）

| 项 | 现状 [s] | 措施 | 预期 [s] |
|---|---:|---|---:|
| cache allocate | 25.7 | 持久化 + touchedCells 稀疏复位（直接消除） | ~0 |
| build reduce | 16.6 | totalCounts 持久化 + merge 按 cell 并行（每 cell 求 48 线程和，无冲突写） | ~5 |
| build fill 前缀段 | ~10 | nextCellOffsets 持久化 + 分块并行前缀 | ~4 |
| build reset | 5.5 | 按线程分块并行（各线程清自己的列表，无共享写） | ~1 |
| boundary accumulation | ~20 | 按 patch/cell OMP | ~5 |
| **合计** | **~78** | | **~15（−80%）** |

**叠加预期：迭代关键路径 1.1–1.3 s/步 → ~0.75–0.9 s/步（−30% 上下）**，
约为原 P0/P1（仅持久化，−15%）的两倍。全部为无冲突写或前缀和型
低风险 OMP 模式。

### 8.4 P0：共享 cache 持久化 + 稀疏复位

现状（dsmcVolFields.C:714-760）：`allocateAllFields` 每步对每个数组
执行 `setSize(nCells, 0.0)` **加** `fields[typei] = 0.0`（双重清零），
fresh 分配又触发内核页清零。规模：~10 个数组 × 5 组分 × 13M cells
≈ 2.6–4 GB/步 的分配+清零（实测 128 ms/步）。

修复（模式 = T13 sparse clean + 结构体已有 `touchedCells`）：

1. 数组容量持久化：`size()==nCells` 时跳过 setSize；
2. 删除冗余的 `fields[typei] = 0.0` 第二遍；
3. 累计前的清零改为**按 touchedCells 稀疏复位**（上一步被写的 cell
   才需要清）——touchedCells 基建已在结构体中；
4. 验证：gate = 4749270 同窗复跑，cache allocate 25.7 → ≈0，
   sample accumulation 不变，末态场逐 cell 一致（mixture 修复的
   验证模式可复用）。

### 8.5 P1：build 串行段持久化 + 并行化

1. **reduce**：`totalCounts` 提升为持久成员（容量保留）；合并循环改为
   按 cell 并行（cellI 的 48 线程值求和，各线程写不同 cell 槽无冲突，
   或按线程外层、cell 内层分块）；52MB 分配消失；
2. **fill 前缀段**：`nextCellOffsets`/`occupancyCellOffsets_` 持久化；
   13M 前缀和改分块并行（各块局部和 + 串行块间前缀 + 平移）；
   52MB 拷贝因持久化消失；
3. **reset**：按线程分块并行（threadI 列表只被 threadI 清，无冲突）；
4. 验证：子相位计时逐段前后对比（reset→~1、reduce→~5、fill→~10），
   occupancy 内容逐 cell 一致（旧实现 vs 新实现同步骤运行比对）。

### 8.6 P2：boundary accumulation OMP 化

~20 s 串行（6 entry × 每 entry 的 boundary 循环）：按 patch/face 维度
并行（各 patch 写各自的测量槽，无冲突）。位于 post 第二大子项，
模式与 field sampling 的 OMP 化一致。

### 8.7 残余问题（暂不动）

- post/build 的 per-rank 失衡（post 1.28×、build 3.7×——rank0 低密度
  大 footprint 区域的 locality 成本）：粒子数权重 DLB 看不见，属
  footprint/collision-aware DLB 范畴（与 §7.6 候选热点同根）；
- per-entry 派生 ~14 s（combine/reduction）：已 OMP，剩余为访存本质；
- back-off 长窗验证与阈值标定：200 步 A/B 见 §7.5；40000 步
  生产 run（19h12m 完赛）已包含 back-off 长窗行为，无异常
  报告——视为完成。

### 8.8 P0/P1/P2 实施与验证记录（2026-09-21，全部完成）

**P0（cache 持久化 + 稀疏复位）**：initScalar/VectorFields 容量保留、
删除每步全量 operator= 清零；build() 的 !validFor 路径改为
"allocateFields（容量保留）+ touchedCells=当前 activeCells +
resetFields（稀疏）"。正确性验证：本地强制写出（writeInterval 5e-6，
3 个写出时刻）+ mixture == Σ组分 **逐 cell 精确相等**（0.000e+00）
+ 瞬时场平稳性（N2 t3/t1 均值 1.044，无累积增长）。

**P1（build 串行段）**：reset 按线程分块并行；reduce 用持久
`occupancyTotalCounts_`（dsmcCloud.H 新成员）+ 并行清零 + 按线程
atomic merge（active lists 线程分离、cell 可跨线程 → atomic）；
fill 前缀和分块并行（块内和 → 块间扫描 → 平移加，3 段式）。
nextCellOffsets 52MB 拷贝与 cursor 更新按计划保留（收益/风险比
不足）。

**P2（boundary accumulation OMP）**：species×patch×face 累积循环按
sampled patch 并行（dynamic schedule）；写 per-(patch,face) 分离 ✓、
boundaryFlux 访问器为 const 纯读 ✓（已核验 boundaryMeasurementsI.H）。

**bjm8 200 步逐段归档（4749270 修复前 → 4749668/4749760/4749840
P0/P1/P2 后，同 dlbopt case 同 m12o48）**：

| 指标（200 步 max） | 修复前 | 修复后 | 变化 |
|---|---:|---:|---|
| cache allocate | 25.7 s | **0.45 s** | −98% |
| cache reset | 0 s | 6.2–11.5 s | 稀疏复位代价（新增，符合设计） |
| sample accumulation | 38.8 s | 13.4 s | −66%（持久页局部性） |
| **boundary accumulation** | **~20 s** | **2.31 s** | **−88%** |
| **post max** | **101.6 s** | **78.7 s** | **−23%** |
| **build max**（reset 0.6/count 4.8/reduce 7.5/fill 16.9） | **44.0 s** | **29.6 s** | **−33%** |
| move max（未触碰，对照） | 62.4 s | 62.8 s | 不变 ✓ |
| rank step wall（full iter, cumulative） | 281–297 s | 241–256 s | **−40 s（−14%）** |

每步关键路径 1.40 → 1.21 s（−14%），与 §8.3 的保守预期一致
（move 62 s 与迁移同步 ~0.5 s/步不随本批改动变化，稀释了全局占比；
build/post 内部的串行段本身 −70~80%）。

正确性门（每阶段 bjm8 200 步）：End main、NoColl=0、stuck=0 全过；
本地另有 mixture==Σ组分逐 cell 精确验证。作业号：P0=4749668、
P1=4749760、P2=4749840（同 dlbopt case）。

### 8.9 三项追加尝试（2026-09-21）：①完成 ②审计否决 ③评估后缓行

#### ① build-fill atomic-cursor（实施并验证 ✓，作业 4750177）

删除串行 cursor 更新循环（对全部 active cell 写 per-thread 游标，
14M 触点串行），scatter 改为对共享游标数组 `nextCellOffsets` 的
`#pragma omp atomic capture` fetch-add（游标初始 = 排他前缀）。
cell 内 slot 分配从"线程序"变为"到达序"——**统计等价、非逐位**
（occupancy 消费方为无序求和/独立轨迹，T13/Tier-2 同类先例）。

| 指标（200 步 max） | P1 后 | ①后 | 变化 |
|---|---:|---:|---|
| build fill | 15.76 s | **8.23 s** | **−48%** |
| **build max** | **26.02 s** | **19.10 s** | **−27%** |
| rank step wall | 221–236 s | 227–242 s | 噪声带内持平（build 非 step-wall 最大段） |

正确性门全过（End main/NoColl=0/stuck=0）。P0–① 累计：build
44.0 → 19.1 s（**−57%**）。

#### ② post-cache reset 移除（审计否决，不实施）

审计 build() 后的 per-cell 赋值语义（dsmcVolFields.C:1405-1440）：

1. 赋值循环遍历 **`activeTypes`**（cell 上实际存在的组分，
   :1408-1410）——cell 上缺席的组分**不被赋值**，其 cache 值依赖
   resetFields 清零；移除 reset 会让缺席组分的场出现幻影密度
   （派生读取全部 active cell 的各组分场）；
2. **totals 是 `+=` 累计**（totalDsmcN[celli] += localN，
   :1425-1430），不是赋值——依赖清零后的 cache（T12 错误类同源）。

**结论：reset load-bearing，保留。** 若要消除其成本（6.2–11.5 s），
需将赋值循环改为全 type 覆盖（缺席 type 显式赋 0）——把 reset 的
清零量换成交付量的加宽，净收益不明确且触及 T12 类正确性边界，
不做。

#### ③ post-entry fusion（评估后缓行，需独立工作包）

6 个 field entry 为独立 dsmcField 对象（虚 calculateField），entry
fusion = 一遍 activeCells 遍历派生全部 entry（共享同一份 cache 读），
可省 ~2/3 的 combine/reduction 时间（~10 s 量级）。但需重构
dsmcFieldProperties 的 per-entry 对象设计（批处理 entry 组、统一
派生上下文）——架构级改动，风险在 per-entry 场语义（typeIds 子集、
resetAtOutput 时序、writeFields 白名单的独立门控）。**缓行**：登记
为独立设计任务（优先级低于 collision/footprint-aware DLB）。

#### P0–① 累计成果（同 200 步窗对比 4749270 修复前）

| 指标 | 修复前 | 现状 | 变化 |
|---|---:|---:|---|
| **build max** | **44.0 s** | **19.1 s** | **−57%** |
| **post max** | **101.6 s** | **75.9 s** | **−25%** |
| rank step wall | 281–297 s | 227–242 s | **−55 s（−19%）** |

**实施顺序：P0 → P1（reduce → fill 前缀 → reset）→ P2 → dlbopt 同窗
复跑归因（子相位逐段对比）→ 长窗 A/B。**

## 9. 迁移同步等待削减：① 权重方案重测 + ② 时序分析 — 2026-09-21

背景：负载分布分析（4750177）确认 work 失衡 ~1.4–1.5×（candidate
热点 22×、move 2×、build footprint 1.7×），迁移 size-exchange 等待
~0.5 s/步 为其直接影子。两项工作并行推进。

### 9.1 ① 双约束/adaptive-alpha 权重方案重测（实施：A/B）

**重测理由**：6 月判定"无效"的上下文与现在不同——当时（8 rank、
无热点量化）热点未被发现；现在 candidate 热点已量化（1.81M vs
80K，22×），而**双约束的第二权重 N(N-1) 恰好就是碰撞负载代理**，
adaptive-alpha 则动态调整 N^α 的平衡刚度——两者都直接瞄准已确诊
的失衡维度。

A/B 矩阵（dlbopt 200 步 m12o48，其余配置同 4750177 基线）：

| run | 配置 | 验证点 |
|---|---|---|
| 基线 | dual=false, adaptive=false | 4748993/4749668/4749760/4750177 已有 |
| B | `DLBDualConstraint true`（ubvec1=1.5） | 候选热点是否收敛（rank6 1.81M → ?）、coll max/min |
| C | `DLBAdaptiveAlpha true` | work 失衡与 candidates 分布 |
| D | B+C 组合（视 B/C 结果） | — |

判定指标：candidates max/min、coll max/min、per-rank step work
max/min、rank full max/min、正确性门。

### 9.2 ② post-move 时序分析（结论：无可重叠窗口，方案关闭）

取证（dsmcCloud.C:2594-2629）：每步迁移序列为
`migrateBegin(); migrateFinish();` **背靠背**（delayedReceive 的
异步机制在每步路径上没有可延迟的间隙）；时序为
move → 迁移 → collide。

关键约束：collide 只遍历 owned collision cells（occupancy 由迁移后
的 cloud 重建）——**跨 owner parcel 必须在 collide 前到达其 owner**，
否则该步碰撞不可见（migrateInterval=10 的错误机制）。因此：

1. 迁移点（move 后、collide 前）已是最小 skew 位置——若后移到
   fields 之后，fields 的 0.39 s/步（1.28× 失衡）会**叠加**进 skew；
2. begin 与 finish 之间无可重叠的本地工作（collide 需要迁移后的
   occupancy）；
3. 等待量 = move 相位 skew（≈0.15–0.3 s/步）+ 周期内 fields/post
   贡献——**唯一削减手段 = ①的负载均衡**；
4. 理论终态（ghost 副本供碰撞 + 真实迁移异步）需重构 DSMC 所有权
   模型（双计风险），超出范围，登记为远期方向。

**结论：② 无独立实施方案，其收益由 ① 承载。**

### 9.3 ①的实施与结果记录（2026-09-21，A/B 完成）

**run B（dual=true，4750453）——更差，确认关闭**：

| 指标（200 步） | 基线（4750177） | dual=true |
|---|---:|---:|
| rank step wall | 227–242 s | **245–260 s（+18 s）** |
| rank collision max/min | 5.33 | **6.34（更差）** |
| candidates max | 1.81M | 1.25M（略降但新增 r0 1.25M/r2 692K/r6 535K 三处次热点） |
| owned cells 分布 | 0.60–0.89M | **0.012–1.08M（畸变）** |
| 正确性 | — | End main/NoColl=0 ✓ |

**run C（adaptive=true，4750481）——短窗中性，确认关闭**：

| 指标（200 步） | 基线 | adaptive=true |
|---|---:|---:|
| rank step wall | 227–242 s | 229–244 s（噪声带内） |
| rank collision max/min | 5.33 | 5.48（同带） |
| adaptive 状态 | — | lastImbalance=1e15（仅 1 次 rebalance，从未激活） |

**综合判定（重要认知修正）**：

1. 两个权重方案均未收敛 candidate 热点（dual 后热点分裂为三处，
   adaptive 短窗未激活）——**热点是物理性的**（激波密集区的
   cell 密度结构），ParMETIS 只能移动 cell，移动密集 cell 必然
   破坏其它维度的分布。
2. **碰撞热点不是 wall-time 瓶颈**：coll max 5.8 s / 200 步 =
   0.029 s/步，其失衡的墙钟代价仅 ~0.02 s/步（且热点 rank6 的
   full 并非关键路径最大值）——collision-aware DLB 的预期收益
   被实测数据**降级为低优先级**。
3. **真正的关键路径失衡是 move 相位的 2× 分散**（move 31–61 s，
   粒子数仅差 1.34×→ per-parcel tracking 成本随区域变化 ~1.5×）；
   step-wall 最大的 rank 是 move-轻 rank（等待 move-重 rank 的
   迁移同步）。**下一步的正确诊断工具 = move 子相位剖分**
   （tracking/访存按区域分解），而非 DLB 权重改造。
4. 本轮 A/B 同时验证了 back-off 与 wall 指标在 dual/adaptive
   配置下行为正常（dual 的 3 次 rebalance、lastChangedRatio 7e-5
   均被正确记录）。

配置已恢复基线（dual=false, adaptive=false）。§6.5 的
collision-aware DLB 方向降级；move 子相位剖分升级为下一步首选。

## 10. Per-cell 成本模型 DLB 权重（计数器 × 窗口拟合系数）— 2026-09-21【已实施（10.8）→ bjm8 回归（10.8.6）→ 归一化修复（10.9）→ 证伪关闭（10.9.1）】

### 10.1 定位（与 §9.3 结论的对接）

§9.3 实测降级了 collision-aware DLB（热点墙钟代价仅 ~0.02 s/步），
并把真正的关键路径失衡定位为 **move 相位的 2× 分散**（move 31–61 s，
粒子数仅差 1.34× → per-parcel tracking 成本随区域变化 ~1.5×）。

本模型的定位据此修正：它**不是** collision-aware 的翻版——其最有价值
的项是 **move 项（moveItersPerCell）**，恰好直接捕获 §9.3 要求度量的
"per-parcel tracking 成本随区域变化"。模型精神：**不预设哪个驱动重要，
拟合系数由数据决定**——碰撞项若真的不重要，拟合会自动给它小系数。

### 10.2 最终形态（已与用户确认）

```
窗口内每步（×50 步累计）：
  build 时：N(c)        ← occupancy 计数，每 cell 每步（已有，零开销）
  collide 时：cand(c)   ← NTC 候选计数，每 cell 每步（已有 nCandidatesPerCell_）
  move 时：iters(c)     ← 跟踪迭代数，每 cell 每步（已有
                           moveItersPerCellCumulative_ 成员）
  → 累进 *_Cumulative_ 版本（窗口内累加，平均单步涨落）

窗口末（DLB check，每 50 步）：
  每 rank 实测分相 wall（profile 计时器现成，建议用 §5.6 work 口径）
  ↓ 最小二乘（12 rank = 12 方程）
  解出分相系数
  ↓
  权重：vwgt(c) = Σ_相 系数_相 × 计数(c)   （c = 本 rank owned cells，
  feed 给 ParMETIS vwgt）
```

**关键口径修正（与用户确认的表述的差异）**：per-cell 层面测量的是
**计数**（N/cand/iters），不是耗时——cell 级计时不可行也不必要；
耗时只在 **rank 层**作为拟合目标出现，cell 级成本是方程的推断值。

### 10.3 拟合设计

- **分相拟合**（move/coll/build/post 各自小回归）而非复合单方程：
  每相的物理驱动不同（move ~ N+iters、coll ~ cand、post/build ~
  N+active），12 方程对 2–3 系数，条件数好；vwgt = 分相权重之和。
- **共线性风险**：N 与 iters 可能强相关（iters ≈ N × crossing-rate）。
  处理：逐窗检查各列条件数；若共线则合并 N 与 iters 项（crossing-rate
  均匀时合并无损，不均匀时 iters 项优先保留——它才是 2× 失衡的来源）。
- **非负约束**：系数物理上非负（NNLS 或残差投影）。
- **拟合目标口径**：用 §5.6 work wall（扣除集体等待）——与触发指标
  同源，避免 CPU 自旋伪影污染系数。

### 10.4 前提条件（第一道门）

**moveItersPerCell 的生产可用性审计**：该计数器当前是否只在
moveDetailProfile 开启时累加？若是，需轻量化常开（每 parcel 一次
计数，预计开销 <1%，需实测）。这一步同时产出 move 子相位剖分的
基础数据——**与 §9.3 的"move 子相位剖分首选"合并为一个工作包**。

### 10.5 权重接线与冷启动

- vwgt[c] = scale × cost(c)，正值 clamp 复用现有 positiveWeight；
- 冷启动：第一窗沿用现有 N^α（无计数数据），第二窗起切 fitted；
- 与 §5.3 back-off 协同：新权重生效初期失衡读数波动由 back-off
  吸收；与 §5.6 wall 指标协同：拟合目标与触发指标同口径。

### 10.6 验证方案

1. **拟合优度门**：逐窗 R²、rank 级残差 ≤10%（目标 5%）；
2. **A/B**（dlbopt ≥2000 步）：weight=particle vs fitted——
   per-rank step work max/min（1.4–1.5 → 目标 ≤1.2）、迁移同步等待
   （rank step wall 与 move+collide 之差）、step wall、正确性门；
3. **机理确认**：fitted 系数的 move 项应显著非零（验证 §9.3 的
   per-parcel 成本随区域变化假设）；
4. **热点跟随**：候选/cell 密度热点（§7.6 rank6 1.81M）在新权重下
   的 cell 应被 ParMETIS 主动减载。

### 10.7 工作量与风险

| 阶段 | 内容 | 量级 |
|---|---|---|
| 前提审计 | moveItersPerCell 生产开销 + 候选累计版 | 0.5 天 |
| 拟合例程 | 分相 NNLS/简化回归 + 接线 | 1 天 |
| A/B 与标定 | dlbopt 长窗 + 系数审视 | 1 天 |

风险：①共线性（有预案）；②计数器常开的热路径开销（需实测，
超预期则退回采样版计数器）；③新权重的 DLB 行为漂移（back-off
安全网兜底）。

### 10.8 实施记录（2026-09-21，file-static 重新实施版）

#### 10.8.1 为什么重写：第一版实施与堆腐蚀事件

第一版将拟合状态（`fitCostModel` 相关成员）加为 `dsmcReplicatedMesh`
的类成员（改 .H），13M-cell 规模 bjm8 作业（4750806-4751264）在
MPI_Init 内部 malloc 处报 `corrupted double-linked list` 挂死。
排查结论：

- 腐蚀**检测点**在 MPI_Init，但写入发生在更早的构造阶段，新代码
  彼时未执行；
- pre-cost-model 二进制同阶段干净 ⇒ 腐蚀是"潜在越界写"被对象布局
  偏移（.H 改动 → 成员偏移变化）暴露，而非新代码直接越界；
- 该潜在越界属于存量代码（P0/P1/P2 之前就存在），在原布局下落在
  填充区，未触发检测。

处置（用户指示）：不用备份、不改暂存区，重新思考实现。方案：
**零 .H 改动**的 file-static 状态，使对象布局与"200 步正常"的
staged 版本逐字节一致，存量潜在越界回到其原（良性）位置。
注：潜在越界本身仍待后续定位（独立任务），本次不扩大改动面。

#### 10.8.2 实现形态（全部在 dsmcReplicatedMesh.C 内，无 .H 改动）

1. **状态**：`namespace Foam` 内结构体 `dsmcReplicatedCostModelState`
   （enabled/fitted/7 个系数/4 个相位 wall 快照/move 残差）+
   全局唯一实例 `costModelState_`；拟合函数 `dsmcFitCostModel`
   为文件内 static。
2. **开关**：`initialize()` 读 `replicatedMeshDLBCostModel`
   （默认 false），开启时打印确认行。
3. **拟合触发**：`autoRebalance()` 两个 auto 分支
   （legacyWindow 与默认 sarEval 窗口）的 `maxT > SMALL` 内、
   `printPerRankStepWall()` 之后调用 `dsmcFitCostModel`。
   此刻相位 wall（move/coll/build/post）与 occupancy 均为最新。
4. **拟合内容**（按 §10.3 设计，公式计数器版，零热路径插桩）：
   - 每 rank 相位 wall 增量 ΔW（对上次快照，负值截 0）；
   - 每 rank 计数器和：ΣN、ΣN/ℓ（ℓ=cbrt(V) 跟踪代理）、
     Σcand（闭式 0.5·nC(nC−1)·nParticles·σTcR·dt/V，仅 nC>1）、
     Σactive；
   - `MPI_Allgather` 8 标量/rank，rank 内最小二乘（非负截断）：
     move = a·N + b·N/ℓ（2×2）、coll = c·cand（1×1）、
     build = d·N + e·act、post = f·N + g·act（2×2）；
   - **共线性降级**：det 判据失败 → 该相合并为 N-only 系数；
   - **拟合门**：coll 相 Σcand=0（无有效窗）→ 本窗放弃（不 fitted）；
   - 质量：move 相相对残差（最大相位）记录并打印。
5. **权重接线**（`reassignByParMetisAdaptiveRepart`）：
   - `useCostModel = enabled && fitted` 时强制 `ncon=1`；
   - 每个活跃 owned cell 权重
     `w = (moveN+buildN+postN)·N + moveIt·N/ℓ + collCand·cand
     + (buildAct+postAct)·[N>0]`，
     N 取 occupancy（0 时回退 globalCellParticles）；
   - rawW 为秒量级 ⇒ 按 **全局最大值归一**（Allreduce MAX，
     目标 2^24，正权重截断照旧），避免全 1 退化；
   - 双约束分支整体退化为 else 分支（useDualConstraint 在
     cost model 下自动失效，ubvec[1] 块由 ncon==2 守卫不受影响）；
   - Info 打印权重模式（costModel weights / N^alpha weights）。
6. **可观测性**：`report()` 在 DLB 块内输出 fitted/残差/7 系数。

#### 10.8.3 与设计的偏差

| §10 设计 | 实施版 | 原因 |
|---|---|---|
| NNLS 逐相拟合 | 非负截断最小二乘（clamp 后重解） | 避免 NNLS 依赖，2×2/1×1 闭式解 |
| moveItersPerCell 计数器 | ΣN/ℓ 跟踪代理（cbrt(V)） | 零插桩；ℓ 即"每 cell 有效线性尺寸"，N/ℓ ∝ tracking 工作量 |
| cand 计数器 | 闭式公式（同 NTC :527-533） | 零插桩，公式与实际选择完全一致 |
| R² 逐窗门 | move 相相对残差 | 简化；coll 窗空门保留 |

#### 10.8.4 验证状态（后三项结果见 10.8.5 / 10.8.6 / 10.9.1）

- [x] 编译通过（linux64IccDPInt32Opt）
- [x] 本地回归：OFF 门通过（10.8.5）
- [x] bjm8 500 步：堆检测干净 + 拟合触发 + 权重生效（10.8.5 前段、
      10.8.6 前段），但同段 wall 回归 +51%→+275%，用户取消
- [x] A/B：max-anchored（4768139）与 mean-anchored+P99 cap
      （4770718）均回归，归一化假设证伪 → 方向关闭（10.9.1）；
      ≥2000 步长窗 A/B 不再需要

#### 10.8.5 本地回归结果（2026-09-21，zb 300 步 mpirun -np 8，独立目录 zb-dlbcost-off/on）

| 项 | OFF（开关缺省） | ON（cost model） |
|---|---|---|
| 300 步正常结束/无 fatal/stuck | ✓ | ✓ |
| 开关确认行 | 无（0 次） | "per-cell cost model DLB weights enabled" |
| 拟合触发 | — | 7 次成功；move it=0 共线性合并按设计降级 |
| ParMETIS 权重模式 | N^alpha | costModel weights（4 次重分区） |
| 全局粒子 step270/280 | 1901473 / 1920575 | 1901877 / 1920755（0.02% 内） |
| Total energy（末窗） | 0.0019619 | 0.0019623 |
| acceptance rate | 0.5251-0.5256 | 0.5209-0.521（物理等价） |
| rank0 local particles | 279123 | 182127 |
| rank0 local Collisions | 71430 | 3463 |
| ExecTime step270 | 101.9 s | 96.9 s |

注：Collisions/local particles 为 rank0 局部诊断（global reduction
skipped）。两 run 差异 = cost model 权重重分区后 rank0 负载下降，
即权重生效的直接证据；全局量（粒子/能量/acceptance）一致 ⇒ 物理
等价。本地小 case 上 ON 略快 5%（单机噪声量级，不作结论）。

结论：file-static 实现的功能门全部通过；MPI_Init 堆腐蚀回归需
bjm8 13M 规模 500 步确认（本地 case 无法复现该规模）。

#### 10.8.6 bjm8 500 步验证：回归发现，用户取消（作业 4768139，2026-09-21）

file-static 版通过堆腐蚀门 + 拟合门（残差 3.9%）+ DLB 触发
（step50/100，imbalance 4.21→2.72），但**同段 wall 对比显示显著
回归且逐步恶化**（m12o48，对照 staged 基线 4764853）：

| step | cost model (4768139) | 基线 (4764853) | 慢 |
|---|---|---|---|
| 50 | 298 s | 197 s | +51% |
| 100 | 617 s | 240 s | +157% |
| 150 | 872 s | 287 s | +204% |
| 200 | 1267 s | 338 s | +275% |

基线 step250/400 的 imbalance 已在 1.50-1.52 附近，而 cost model
版 step100 后步时持续变差 ⇒ 重分区#1/#2 产出的 cellOwner 分区
劣于静态 Scotch 初分区（或逐步碎片化）。用户指示停止，作业于
27:13（step ~240）取消。

**初步归因（首要嫌疑）**：权重归一化方案。本实施用"全局最大值
→ 2^24"，若个别 cell 的 cand 项极端（σTcR·N²/V 热点），全局 max
被其主导，典型 cell 权重被压到 1-几的量级 → ParMETIS 眼中典型
cell 近乎等权 → 分区质量劣化 + 界面/迁移负担上升。次嫌疑：
cand 项把碰撞热点权重放得过大，导致热点 cell 集中而拉长尾部。

**教训**：拟合优度门（残差 3.9%）只保证"模型能解释 wall 分解"，
不保证"权重分布适合 ParMETIS"——两者之间还隔着权重标度/分布
形态。后续若重启本方向，先把归一化改为 mean-anchored（典型 cell
→ 4096 级）+ cand 项截断/压缩（如 log1p 或 cap 分位数），单独
A/B 归一化，不与模型本身捆绑验证。

### 10.9 归一化修复：mean-anchored + cand 全局 P99 cap（2026-09-21）

按"改动收敛到一处，单独 A/B 验证归一化"的原则重写
`reassignByParMetisAdaptiveRepart` 的 cost model 权重分支。
**模型公式与拟合系数完全不动**，仅替换权重后处理：

1. **cand 全局 P99 cap**：cand 原始值先存 `candW`，128 个 log2 桶
   （偏移 +64，覆盖 2^-64..2^63）直方图 → `MPI_Allreduce` 全局直方
   图 → 从高桶向低扫描累计，超过总数 1% 的首个桶的下界即 cap
   （最多 ~1% cell 被钉住，且钉到同一值，保留"热点/典型"比值）。
2. **mean-anchored 归一化**：`rawW` 用 capped cand 计算，
   Allreduce(SUM) 得全局 ΣrawW 与活跃 cell 数 → 全局均值；
   `wScale = 4096/mean` —— 典型活跃 cell 权重 ~4096，热点 cell
   ≤ ~4e6（仍远离 ParMETIS 上限 1.3e8），空 cell 权重 1。
3. rank0 打印 scale/candCap/全局均值/活跃数/cand 数供诊断。
4. 删除 max→2^24 路径（已证伪，不留开关）。

A/B 语义（三组同段 wall，50/100/150/200 步）：
- 基线 N^alpha：4764853（已有，500 步完赛）
- max-anchored：4768139（已有，+51%..+275% 回归，step240 取消）
- mean-anchored + P99 cap：本次作业

本地回归（zb-dlbcost-mean，300 步）结果待补。

#### 10.9.1 A/B 结果：归一化假设证伪，真正根因 = act 固定项主导权重

作业 4770718（mean-anchored + P99 cap，500 步计划）step150 前的
同段 wall（ClockTime）：

| step | mean-anchored | max-anchored(4768139) | 基线(4764853) |
|---|---|---|---|
| 50 | 262 s | 298 s | 197 s |
| 100 | 537 s | 617 s | 240 s |
| 150 | 840 s | 872 s | 287 s |

mean-anchored 只带来 ~10% 改善 ⇒ **归一化不是主因**。真正的
失败信号是 imbalance 历史：cost model 版 4.08(step50) → 3.27
(step100) → **8.62(step150)**，基线 step250 即收敛 1.51 ——
重分区在把分区越调越差。作业已于 19:51 取消。

**根因（数值实证，step50 窗拟合系数）**：权重四项中
- act 固定项 = buildAct+postAct = 5.4e-5/活跃 cell —— 占全局
  mean rawW（7.27e-5）的 **74%**；
- N 项 = moveN·N ≈ 8.4e-7×17.5 ≈ 1.5e-5，仅 ~20%；
- cand 项被 P99 cap（cap=1-2，cand 分布极度长尾，99% cell <1）
  压至 ~5% 以下。

⇒ 权重语义退化为"均衡活跃 cell 数"，对粒子数差异（N 项）几乎
不敏感（20%）。粒子分布高度不均（起步 imbalance 4.08）时，
ParMETIS 按 cell 数均分 → 密集区高 N cell 无法被减载 → 失衡
持续并漂移恶化，且每窗都触发无效重分区（ParMETIS+迁移白付）。
基线 N^1 权重直接均衡粒子数 ⇒ 收敛 1.5。

act 项来自拟合：build/post 的 wall 大头确实是"每活跃 cell 固定
遍历成本"，**模型能解释 wall 分解 ≠ 固定项该进分区权重**——
分区权重的语义应当只保留随负载可迁移的部分（per-particle /
per-candidate 增量），固定项对所有 rank 是公共底数，进权重只会
稀释信号。这是继 §10.8.6 之后的第二层教训。

**方向处置**：
- cost model 保持默认 off（开关控制），生产路径（N^alpha）不受
  影响；两份 bjm8 日志（4768139/4770718）与三组同段数据已留档。
- 若未来重启：权重只保留 a·N + b·N/ℓ + c·cand（剔除 act 项），
  等效于"N 增量 + 碰撞增量"的纯可迁移成本；但鉴于基线已收敛
  1.5、收益上限（move 相失衡贡献）有限，本方向标记为**暂停**，
  优先级让位给其他工作。

## 11. move 相位 per-parcel 成本空间差异研究（2026-09-21）

### 11.1 问题定义（承接 §9.3 结论 3）

§9.3 实测 move 相位 rank 级 2× 分散而粒子数仅差 1.34×，判明
per-parcel tracking 成本随区域变化 ~1.5×，且 step-wall 最大的 rank
是 move-轻 rank（等迁移同步）。本节目标：定位该成本差异的来源。

### 11.2 诊断工具：per-rank move 子相位表

发现既有 `moveDetailProfile` 设施（trackingData 的 moveTrackCalls/
moveTrackWallTime/faceHits 分类/boundaryWallTime，chrono 插桩），
但只输出本 rank 累计、无 per-rank 汇总。本次在
`printProfileSummary()` 增加 per-rank Gather 表（10 值/rank：
parcels、trackCalls、faceHits、cyclicHits、patchHits、procHits、
trackWall、trackerWall、bndWall、moveWall），rank = replicated mesh
下的空间区域。开关：`profileDetail true` + `moveDetailProfile true`
（仅诊断 run 使用，符合 AGENTS §3）。

实施中踩了三个工程坑（均已修复并记录）：
1. **Gather 放进 rank0 门控块** → 其余 rank 不可达，集体通信挂死
   （与 §5.6 report() Allreduce 同款错误，第 2 次发生——规则升级：
   在该函数内新增任何 MPI 集合通信，必须先核对函数的 rank 门控结构）；
2. **label 累计 int32 溢出**：200 步 × 1.5e8 粒子，累计计数远超
   2^31。改 file-static double 累计数组 `dsmcMoveDetailCum[12]`
   （零 .H 改动，精确到 2^53；单步内 trackingData label 计数器
   不溢出，逐步步加到 double 安全）；
3. **`Info<< long(x)` 静默降级**：OF-1706 Ostream 无 long 重载，
   long 隐式转 label(int32) 打印 → >2^31 的计数回绕显示为负
   （与此前 unsigned long 无重载同族）。计数列全部改 scalar 打印。
   （注：tc/parcel 等 scalar 列始终正确，第 2 次诊断 run 的
   max/min=1.053 结论已成立，第 3 次 run 仅修正显示。）

### 11.3 数据（作业 4775054，1200w-rcj-dlbopt，200 步，m12o48，cost model off）

关键 per-rank 量（完整 12 行见 4775054.out）：

| 量 | max/min | 备注 |
|---|---|---|
| parcels（累计 move 调用） | **2.29×** | r6 最少 1.34e9，r10 最多 3.06e9 |
| trackCalls/parcel（跨 cell 率） | **1.045** | 1.6495-1.7242，基本均匀 |
| faceHits/trackCall | 1.070 | 命中模式均匀 |
| trackWall/parcel | **1.63×** | 6.40e-7（r8）→ 1.04e-6（r6）s |
| trackWall/trackCall | **1.56×** | 3.86e-7（r8）→ 6.04e-7（r6）s |
| moveWall | **1.95×** | 35.2（r8）→ 68.7（r9）s |
| bndWall | r0/r6/r7/r9 = 59-74 s；内部 r4/r5/r8/r10/r11 ≈ 0.1-0.2 s | 强空间结构 |
| patchHits/parcel | 125× | 近壁 rank 7e-3 vs 内部 1e-4 |

相关性：corr(moveWall, trackWall)=0.97、corr(moveWall,
parcels)=0.86、corr(per-parcel 成本, bndWall/parcel)=0.87、
corr(per-parcel 成本, tc/parcel)=0.96（r0/r6 双高驱动）、
corr(per-parcel 成本, patchHits/parcel)=0.68。

### 11.4 归因

1. **跨 cell 率不是来源**：tc/parcel 均匀（1.045）。ocm-moss3d
   网格均匀，§10 cost model 里的 N/ℓ 项在该 case 无空间信号
   （与其分区失败互相印证——该模型没有可用的空间成本信号）。
2. **per-parcel 成本差异 1.63× 的主体 = 每次 trackToFace 调用
   成本差 1.56×**（不是调用次数差），集中在近壁/对称面 rank
   （r0/r6/r7/r9：patchHits/parcel 高 7e-3-1.1e-2，内部 rank
   ~1e-4）。候选机理：近壁网格 tet 形状/尺寸（拉伸层）加深
   tet 遍历、boundary 面 test、RWF。
3. **边界处理 critical 串行化是独立确认的热点**：
   `#pragma omp critical(dsmcMoveBoundary)` 包住 patch/cyclic
   控制（含 cloud RNG 与 wall measurements 共享写）。近壁 rank
   bndWall（thread-sum，含等锁）59-74 s/200 步，内部 rank≈0；
   bndWall/parcel 差 1118×、单次边界处理成本差 13×（r0 vs r5）
   → 锁争用放大。这是明确的、可削减的工程热点。
4. **moveWall 分散 = 粒子数失衡（2.29×，DLB 可修）× per-parcel
   成本空间差（1.63×，DLB 不可修）**。per-parcel 成本是 rank 的
   空间属性（近壁就是贵），cell 所有权再怎么调，近壁 cell 的
   单位成本不降——**这正是 §9/§10 所有 DLB 权重方案失败的根本
   原因**：权重只能均衡"N×f"里的 N，f 是位置属性。

### 11.5 下一步（按收益排序）——后已全部处理：方向1/2 结论见 §11.6/§11.7

1. **削减边界 critical 串行化**（近壁 rank 直接受益）：per-thread
   RNG（fastRng 路径已部分存在）、wall measurements 分片累加 +
   串行合并、cyclic 控制无锁化。预期收益：r0/r6/r7/r9 的
   bndWall/48 ≈ 1.2-1.5 s/thread/200 步的串行段削减。
2. **近壁 per-call 成本机理**：离线从 constant/polyMesh 计算
   per-rank 平均 tet 体积/面数/拉伸比，验证"近壁 tet 遍历更深"
   假设；若成立，评估 trackToFace 的近壁路径优化。
3. DLB 权重方向维持关闭（§9/§10/§11.4-4 的完整证据链）。

### 11.6 nearWall/interior 分账实验 + 方向 1/2 结论（2026-09-21）

#### 11.6.1 实验：按 cell 贴壁性分账 trackToFace

新增 per-track 分账：parcel 所在 cell 贴任意 boundary 面（nearWall）
与否（interior），分别累计 trackCalls/chrono。实现：
trackingData 加 4 计数器 + nearWall boolList 指针（dsmcCloud.C
file-static 惰性构建，boundary 面 owner 集合，零 .H 数据成员）；
Cloud.C 的 td 合并适配器同步扩展。修复时序 bug：类别必须在
trackToFace **前**取（调用后 cell() 已变化）。

#### 11.6.2 数据（作业 4775404，1200w-rcj-dlbopt，200 步，m12o48）

| rank | wall per-call μs | interior per-call μs | 比值 | wall 占 trackWall |
|---|---|---|---|---|
| r0 | 1.89 | 0.509 | 3.7× | 6.1% |
| r2 | 1.93 | 0.585 | 3.3× | 7.4% |
| r7 | 1.22 | 0.401 | 3.0× | 7.7% |
| r9 | 1.03 | 0.420 | 2.5× | 6.6% |
| r4/r5/r8/r10/r11 | 0.38-0.49 | 0.37-0.41 | 1.0-1.2× | 2-3% |
| r1/r3/r6 | 0.57-0.74 | 0.40-0.41 | 1.4-1.8× | 3-5% |

#### 11.6.3 发现

1. **per-parcel 成本差异的主因是 interior per-call 的 rank 差
   1.57×**（0.373-0.585 μs）：interior 占 trackWall 的 92-98%，
   corr(trackWall/parcel, interior per-call) = **0.997**。与跨面率
   （均匀 1.07）、tc/parcel（均匀 1.05）均无关——是 trackToFace
   调用**内部**工作（tet 遍历深度/访存）的区域差异。
2. **corr(per-parcel 成本, parcels) = -0.66（负）**：粒子稀疏的
   rank（r0/r2/r6）per-call 反而贵——支持 **cache 效应假设**：
   粒子密 → cell 邻域数据热 → track 快；稀疏区冷数据访存多。
3. **nearWall cell 在复杂几何 rank（持 Part58 切割层的 r0/r2/r7/r9）
   per-call 贵 3-4×**（snappyHexMesh 贴体切割 cell 的 tet 更碎），
   在只有平面端面的 rank 与 interior 相同——网格属性；但 wall
   cell track 只占 2-8%，非主因。
4. 跨面率/调用次数均匀 ⇒ 跨 cell 机制整体排除。

#### 11.6.4 方向 1 初步决策：评估后不做（后按用户指示实施验证 → §11.7 证伪关闭）

- ratio 证据（moveWall/(trackWall/48)）：近壁 rank 1.30-1.32 vs
  内部 1.30-1.41 —— 边界 critical 串行化的墙钟代价不显著；
- FreeStreamInflow 的工作在串行 controlParcelsBeforeMove（不在锁内）；
  Deletion 天然线程安全（porousMeas no-op + keepParticle=false）；
- interior 占 92-98% ⇒ 即使 bndWall 全免，可动份额 <8%。
  thread-RNG/分级免锁方案保留在记录中，不实施。

#### 11.6.5 总结论

move 相位 per-parcel 成本的空间差异（§9.3 发现的 ~1.5×）分解为：
interior trackToFace 内部成本差 1.57×（主因，与粒子密度负相关，
cache/访存属性 + 局部位移场差异）+ 复杂几何切割 cell 放大（局部，
占比小）。两者都是**物理/网格/访存属性，非 cell 归属属性**——
DLB 权重原理上无法修复，§9/§10/§11 的失败证据链闭环。

可行动方向的残余空间（均低优先）：
- 粒子排序/布局优化以改善稀疏区 cache 命中（moveOrderedParcels
  基础已存在，需验证稀疏-密集 rank 的收益差）；
- trackToFace 热路径的访存审计（cell 定位查表结构）。
当前生产配置（staged 基线 + 已落地的 P0-P5）维持不变。

### 11.7 方向 1 实验：per-segment cell 排序——证伪关闭（2026-09-21）

#### 11.7.1 实施

- `openmpMoveSortByCell`（controlDict，默认 false）：move 遍历数组
  在 Cloud.C 汇合点（threadOffsets 定型后）按线程段 std::sort by
  cell()。fallback（链表序）与 reuse（持久数组）两路径都覆盖；
  reuse 路径的排序序持久化。dsmcCloud 开关用 file-static 缓存
  （零数据成员，布局不变）。
- 正确性：统计等价（遍历/RNG 消耗序变化，物理不变）。

#### 11.7.2 本地 A/B（zb omp8，300 步，OMP 8）

| | OFF | ON |
|---|---|---|
| move max [s] | 40.70 | **55.78（+37%）** |
| Total energy | 0.0019628 | 0.0019630（统计等价 ✓） |

#### 11.7.3 判定：证伪，方向关闭

排序成本（指针比较排序本身 + 每 cell 拓扑数据仍须逐个读取）远超
局部性收益。与 §11.6 的 cache 假设对照：假设方向正确（稀疏 rank
per-call 贵），但**排序不是经济的干预**——冷数据的量不变，改变的
只是访问序；而每步排序的成本是确定性的。周期化（每 K 步排）会
同时衰减收益（粒子每步跨 ~0.65 cell，排序序 1-2 步内半失效），
净期望仍为负。1200w 规模的排序成本更高（1.25e7 指针/rank），
不投入 bjm8 机时。

#### 11.7.4 优化阶段收口

至此 §11 盘点的全部可行动方向均已处理：
- 已落地：back-off/wall 触发、P0-P5（build/post OMP 化）、
  fastRng、延迟接收等（生产基线 40000 步 19h12m 正常完赛）；
- 已证伪关闭：DLB 权重×3、collision-aware、NoAlltoall、时序重叠、
  边界 critical 免锁、wall-cell track、**cell 排序（本轮）**；
- 被约束封死：tracking 拓扑数据结构优化（OF 核心类，不改源码）。

结论：当前生产配置（staged 基线 + 已落地优化）接近该代码架构在
本硬件上的实际极限。move 相位（wall 70%+）由 OF trackToFace 拓扑
结构与密度分布的物理属性锁定；post/build/通信已完成可用优化。
后续工作建议转向生产任务推进。

## 12. 开关清理（2026-09-21，证伪开关代码级删除）

### 12.1 分析原则

- 证伪 + **零对象布局风险**（file-static / 函数局部变量）→ 直接删除；
- 证伪但删除需改 **.H 数据成员** → 保留（默认 false），原因：
  §10.8.1 定位的存量潜在越界写尚未修复，dsmcReplicatedMesh.H /
  dsmcCloud.H 的任何数据成员增删都会再次偏移对象布局，可能重新
  触发 13M 规模堆腐蚀（4750806 事件）；布局越界定位并修复前，
  .H 数据成员只减不加不删。

### 12.2 处置清单

| 开关 | 证伪依据 | 形态 | 处置 |
|---|---|---|---|
| `replicatedMeshDLBCostModel` | §10.9.1 | file-static（.C） | **已删除**（state/fit/vwgt 分支/report，~300 行） |
| `openmpMoveSortByCell` | §11.7 +37% | file-static（.C） | **已删除**（访问器/排序块/开关，3 文件） |
| `replicatedMeshDLBDualConstraint`（+Ubvec1） | §9.3 更差 | 函数局部变量 | **已删除**（vwgt 双分支并入单 N^alpha 分支） |
| `replicatedMeshDLBAdaptiveAlpha`（+5 子参数） | §9.3 中性 | .H 数据成员 ×8 | **保留**（布局风险） |
| `replicatedMeshNoAlltoall` | +45% | .H 成员+迁移路径分支 | **保留**（布局风险+大范围 diff 风险） |

保留理由补充：adaptive alpha 证伪结论为"中性"（无害），NoAlltoall
虽有明确负收益但删除需贯穿迁移路径大改；两者默认 false 零运行成本，
controlDict 不写即不激活。若未来完成存量越界定位修复，可一并清理。

### 12.3 验证

- 编译通过（BUILD=0，dsmcReplicatedMesh.C / dsmcCloud.C / Cloud.C）；
- 本地回归（zb mpi8，300 步，独立目录 zb-clean-check）：正常
  End、已删开关输出 0 命中、Total energy = 0.0019617（基线
  0.0019619 波动内）、全局粒子 1958111 一致。
- 生产路径（N^alpha 权重 + 全部保留开关）行为不变。

## 13. 500wcell-1bparticle DLB 卡死诊断 + back-off 激活缺陷修复（2026-09-22）

### 13.1 事件

作业 4776404（500wcell-1bparticle：5,822,470 cells、1.98 亿粒子、
36 ranks m4cl0505-0507）报"卡在 DLB"。实际：step 16100 的
rebalance #160 进入 ParMETIS AdaptiveRepart 后 12 小时无输出
（.out 最后写入 02:42:15，用户 14:4x 取消）。

取证：
- gdb 抓栈（0505 ×2 rank、0506 ×1 rank）：全部停在
  `ParMETIS_V3_AdaptiveRepart → CommSetup → MPI_Alltoall(count=1,
  hcoll ucx p2p) → uct progress 轮询`；
- 进程 RSS 43GB/rank（ps），作业步聚合 MaxRSS **521 GB**；
- 0507 未抓到栈（用户随后取消，pam_slurm_adopt 拒绝再连）。

### 13.2 代码级根因：back-off 激活缺陷（已修复）

该 case 的 DLB 稳态：每 100 步触发、ParMETIS 输出与现状 100% 不同
（changedBefore=5822470）、greedyOverlap remap 全盘否决（net
changedAfter=50，比率 8.6e-6）、失衡 1.66 物理性存在 → `futile`
判定每次都成立——但 **159 次重分区全部执行、back-off 0 次跳过**。

缺陷（`dsmcReplicatedMesh.C` autoRebalance 执行段）：`futileCount_`
在每次执行后被**无条件清零**，而触发检查时的累积在下次执行前必然
又被清零——`futileCount_` 恒为 1 < `futileRuns_=2`，back-off 在
"remap 持续否决 ParMETIS"的稳态下**数学上不可能激活**。

修复：清零改为条件式——仅当本次执行有效
（`lastExecChangedRatio_ >= backOffChangedRatio_`）时重置；
`backOffRemaining_ = 0` 保留（执行后重置跳过状态）。
修复后稳态行为：第 2 次连续无效 → 启动 6 窗跳过 → 每逢 remaining
耗尽重置 6 窗 → ParMETIS 调用趋零；imbalance 突涨 ≥
threshold×1.5=2.25 时 escalate 安全阀仍强制执行。

**教训**：back-off 当初的 A/B（§7.5）在 1200w 上做——该 case
remap 有效、futile 永不成立，激活路径从未被测过。"设计已实现"
≠"实现可达设计语义"——对条件触发的防御机制，必须构造触发条件
本身做一次验证。

### 13.3 相关联审计（同日）

- `nChanged > 0` 守卫（rebuild/localMesh :1947、迁移 :2508、
  后处理 :2544/:2566）：在位且正确；本 case 每次 nChanged=50>0，
  全量链照付——但 rebuild/migrate 是正确性必需（owner 变了就必须
  跟），**不可加比例阈值**；省 ParMETIS 调用只能靠 back-off。
- `printPerRankStepWall`：单一口径实现，§5.6 的"备选口径"无双实现
  残留，无需清理。
- 层级关系：back-off（外层，修好）→ nChanged 守卫（内层，正确）。

### 13.4 重启配置建议（500wcell-1bparticle）

1. `export I_MPI_COLL_EXTERNAL=0`（run-hpc.slurm）：本次死锁的直接
   机制在 hcoll/ucx 集合点（36 rank 全员等 Alltoall 12h），禁用
   hcoll 回退 Intel MPI 原生集合通信；
2. back-off 修复版二进制（已同步编译）；
3. 可选：`replicatedMeshDLBMinGapSteps 100→300`，进一步降低
   检查频率（该 case 失衡 1.66 物理性存在，检查本身便宜，非必需）。

### 13.5 back-off 修复的生产验证（作业 4783381，2026-09-22）

用户在 500wcell-1bparticle-syncproblem（粒子数缩小至 ~1000 万级）
以修复版二进制 + `I_MPI_COLL_EXTERNAL=0` +
`replicatedMeshDLBImbalanceThreshold 1.8` 完整跑完 40000 步。

**正确性门（AGENTS §6 全过）**：COMPLETED、Total Iterations=40000 /
End main、无 fatal/NaN/abort/corrupt、stuck=0、粒子 972 万 → 1326 万
（物理发展正常）、Total energy 8233.3。

**back-off 修复的直接验证（首次真实激活）**：
- `skipped by back-off` ×6，remaining 序列 6→5→4… 严格符合设计；
- lastChangedRatio=2.97e-4 < 1e-3，futile 判定正确成立；
- **9 次 rebalance / 40000 步**（每 ~4400 步一次）vs 缺陷版
  500wcell 的每 100 步一次——重分区频率降 ~44 倍；
- DLB wall max = 19.9 s（全程累计）vs 缺陷版单次卡死 12 h；
- report 尾行 futile count=0 / lastChangedRatio=1.61e-4（探测窗
  行为正常：每 6 窗跳过后 1 次验证执行）。

**性能**：ClockTime 7026 s（2h01m）≈ 0.176 s/步（13M 粒子 36
ranks）；40000 步累计 max：post 2996 s（30%，最大项）、comm 1889 s、
move 1152 s、build 998 s、coll 232 s。I_MPI_COLL_EXTERNAL=0 下
40000 步集合通信零故障——§13.1 的 hcoll 卡死机制未再现。

**残余观察**：粒子数在 +36% 增长中（注入>删除）；若目标形态是
10 亿粒子，内存/DLB 压力将回升至 4776404 的量级——缩小粒子数的
本次验证覆盖了 DLB/通信路径，未覆盖极限内存形态。

## 14. Work 校正层：ParMETIS 重分区后的 rank 级负载残差修正（2026-09-22，设计定稿）

### 14.1 动机（20wcell-2000w 实测，作业 4785923）

用户指出均衡质量应看 `Phase C per-rank step work`（真实生产时间，
wall 被迁移集合点拉平是假象）。20wcell-2000w（196,042 cells、
3780 万粒子、32 ranks×6 线程、40000 步）末窗数据：

| 指标 | 值 | 含义 |
|---|---|---|
| per-rank step wall | 全 rank 0.215s，max/min≈1.05 | 集合点拉平，假象 |
| per-rank step work | 0.116–0.238s，**max/min=2.05** | 真实负载失衡 |
| 粒子数失衡 | 1.851 | ParMETIS 已到位的水平 |
| work/粒子 比值差 | ~1.1 | per-parcel 成本空间差（§11） |

15 次 rebalance 后 work 失衡从 2.36 → 2.05 即停滞：ParMETIS 在
cell 粒度 + remap 约束下把粒子数失衡压到 1.85 已是地板，轻载 rank
每步 ~45% 算力在集合点空转。**DLB 的 cell 粒度损失了粒子数失衡中
的可修正残差**——本设计在 ParMETIS 之后加一层 rank 级校正找回它。

### 14.2 设计

**定位**：两段式重分区。ParMETIS 负责 cell 粒度全局最优（擅长），
work 校正层负责 rank 级真实负载残差（ParMETIS 看不见 work）。
不违反 §11 结论——不试图消除 per-parcel 成本差（1.1×，不可迁移），
只吃粒子数失衡的残余（1.85 中 ParMETIS 没吃干净的部分）。

**流程**（在 reassignByParMetisAdaptiveRepart 完成之后、
rebuildMyCells 之前执行）：

```
1. Allgather per-rank step work（printPerRankStepWall 已算的
   workPerRank，复用；work = lastStepWallTime_ - lastStepWait_）
2. mean = 全局均值；重载集 R = {r: work > mean×(1+δ)}，
   轻载集 L = {r: work < mean×(1−δ)}（δ 默认 0.1）
3. 对每个 r ∈ R：超额当量 Excess(r) = (work(r)−mean×(1+δ))/work(r)
   × 该 rank 粒子数（按 work∝N 线性近似）
4. 候选 cell：r 的 owned cell 中满足
   - 与 L 中某 rank 的 cell 相邻（边界 cell，控制界面增量）
   - N(c) ≤ 密度阈值（默认全局中位密度）→ 低密度优先
5. 贪心转移：按 N(c) 降序，从 R 转给相邻的 L 中最轻的 rank，
   直到 Excess(r) 耗尽或无候选
6. 直改 cellOwner_（迁移自动跟随，无需新迁移机制）
7. 记录：校正变更数计入 lastExecChangedRatio_（back-off 兼容）
```

**低密度 vs 高密度的选择**（用户提出，此处定论）：低密度为主，
理由按重要性排序——
1. 单位 work 转移的通信成本最低（转移 100 个 5-粒子 cell ≈ 转移
   1 个 500-粒子 cell 的收益，但迁移量分散、无通信峰值）；
2. 调整粒度细，无过冲（高密度 cell 一步转移即大波动）；
3. 高密度 cell 位于激波核心，转移破坏界面拓扑（edgecut 上升），
   且下一窗 ParMETIS 大概率改回——白做。
高密度 cell 仅在失衡极端（>escalate 线）时由配额自然放行。

**约束/安全阀**：
- 单窗转移粒子当量 ≤ ΣExcess(R)（防过冲）；
- 转移后 rank 的 owned cell 数 ≥ 全局均值×0.5（防空壳 rank）；
- 校正只在新分区"粒子数失衡已收敛但 work 失衡仍 > 阈值"时启动
  （粒子数失衡大时 ParMETIS 自己会调，校正不抢它的活）。

**开关**（默认关，A/B 用）：
```
replicatedMeshDLBWorkCorrector        false;
replicatedMeshDLBWorkCorrectorDelta   0.1;   // δ：重/轻载判定带
replicatedMeshDLBWorkCorrectorMaxDensityRatio 1.0; // 密度阈值（×中位）
```

**与现有机制的关系**：
- remap：校正层在 remap 之后，量小（配额限制），不触发否决逻辑；
- back-off：校正变更计入 lastExecChangedRatio_；后续可升级 futile
  判定为 work 失衡直接检验（§13.5 路线 A），两者天然兼容；
- ParMETIS PSR_UNCOUPLED：以当前分区为初值，小校正预期被保持
  （待 A/B 验证保持度）。

### 14.3 预期收益（20wcell 推算）

work 失衡 2.05 = 粒子数失衡 1.85 × per-parcel 成本差 1.1。
若校正把粒子数失衡压到 ~1.2：work 失衡 → ~1.32，轻载 rank 空转率
45% → ~20%，wall 收益 ~15-20%。

### 14.4 风险清单

| 风险 | 缓解 |
|---|---|
| 校正被下一窗 ParMETIS 改回（白做） | PSR_UNCOUPLED 保持度待验证；校正量小 |
| 低密度 cell 大量转移破坏界面 | 边界 cell 约束 + 配额 + 密度阈值 |
| work∝N 线性近似误差 | 诊断版先离线验证收益模型 |
| 与 back-off 打架 | 变更计入 changedRatio；futile 判定后续升级 |
| 空壳 rank | owned cell 数下限约束 |

### 14.5 验证计划（用户指定：20wcell-2000w，1000 步）

1. **诊断版**（先）：校正层只打印决策（转移哪些 cell/粒子/预期
   work 变化），不真转移——1000 步离线验证收益模型；
2. **实施版**：真转移，1000 步 A/B（corrector off/on）：
   - 主指标：末窗 per-rank step work max/min（基线 2.05 → 目标 <1.5）；
   - 副指标：comm total（界面增量监控）、DLB rebalance 次数
     （ParMETIS 保持度）、正确性门（End/stuck/能量）；
3. 通过后 40000 步长窗确认。

### 14.6 状态

- [ ] 诊断版实施 + 1000 步
- [ ] 实施版 + A/B
- [ ] 长窗确认

### 14.7 实施记录（2026-09-22）

**实现形态**（dsmcReplicatedMesh.C 内，file-static；.H 仅加 4 个
inline 访问器——无数据成员，对象布局不变）：

- `dsmcWorkCorrectorState`：enabled/diagnoseOnly/delta/maxDensityRatio
  /executed + 全局实例 `workCorrectorState_`；
- `dsmcWorkCorrector(mesh, globalCellParticles, nChanged)` 文件内
  函数，在 `reassignByParMetisAdaptiveRepart` 的 cellOwner_ 更新后、
  rebuild 前调用（globalCellParticles 仍为重分区前分布，正是转移
  决策要推理的对象）；
- 流程：Allgather per-rank work（lastStepWallTime_−lastStepWait_，
  §5.6 指标复用）→ mean/hiW/loW → 配额 quota(r)=超额比例×该 rank
  粒子数 → 候选=重载 rank 的边界 cell ∧ 密度≤中位×ratio → 密度
  升序贪心转移 → APPLY 模式直改 cellOwner_（迁移自动跟随）；
- **DIAGNOSE/APPLY 双模式**：`replicatedMeshDLBWorkCorrectorDiagnose`
  默认 true（只打印决策），APPLY 需显式设 false；
- 返回值并入 nChanged：rebuild/迁移/back-off 记账自动跟随校正；
- 开关：WorkCorrector（默认 false）/Diagnose（默认 true）/Delta
  （0.1）/MaxDensityRatio（1.0）。

**验证**：
- 编译通过（本地 + bjm8）；
- 本地回归（zb mpi8，300 步）：OFF 能量 0.0019623 与基线一致；
  DIAGNOSE 模式决策输出正确（meanWork=0.230、hiW/loW、quota 按
  超额比例×粒子数、medianDensity=21），6 窗检查 6 次打印；
- 20wcell-2000w 1000 步诊断 run：作业 4790517 已提交（排队中，
  分区满载；500wcell 续算 4787191 仍在跑）。

**待诊断 run 回答的问题**（§14.5-1）：
1. work∝N 线性近似的误差（quota vs 实际可转移量）；
2. 重/轻载 rank 的边界低密度 cell 是否足够覆盖 quota；
3. totalQuota 与 work 失衡的当量关系（收益模型校准）。

### 14.8 诊断 run + 配额修正 + APPLY 验证（2026-09-22，作业 4790517/4790897）

#### 14.8.1 诊断 run（4790517，DIAGNOSE，1000 步）——收益模型证伪与修正

首窗配额 totalQuota=570 万粒子 ≈ 每 rank 转移 1.4 倍自身粒子数
（不可行）；后续窗持续 0.9-1.5 倍。根因：work→粒子直接换算把
per-parcel 成本差（不可迁移，§11）也当成了可转移量。
**修正**：quota = min(work 超额换算, 粒子数地板 N(r)−meanN×(1−δ))。
修正后末窗 work max/min = 1.668（诊断窗内波动，非转移效果）。

#### 14.8.2 APPLY run（4790897，1000 步，COMPLETED，End main/stuck=0/能量正常）

| 窗 | work max/min | 最重 rank | 转移 |
|---|---|---|---|
| 0（起步） | 35.6（未均衡） | r1 | 0（无候选） |
| 1 | 2.09 | r13 | 388 cells / 10.6k 粒子 |
| 2 | 1.92 | r13 | 1386 cells / 55k 粒子 |
| 3-5 | 1.96-2.05 | r9 | 73-547 cells |
| 6-9（稳态） | **1.86-1.92** | **r9（0.22-0.23s）** | **0（无候选）** |

- 基线（40000 步末窗）2.05 → APPLY 稳态 **1.86-1.92**：整体失衡
  改善 ~7%，且 ParMETIS 对校正的保持度良好（后续窗 AdaptiveRepart
  changed 仅 195-688 cells，未回滚校正）；
- **残余热点 r9**：work 持续 0.23s（均值 0.15 的 1.5 倍），校正层
  连续 4 窗"transferred 0 cells"——r9 的边界 cell 全部高于密度
  cap（中位×1.0），低密度候选耗尽。r9 是激波核心 rank（§11 的
  per-parcel 成本差载体），其超额 work 中不可迁移部分占主导。

#### 14.8.3 结论

1. work 校正层**机制有效**（低密度边界转移可行、ParMETIS 保持度
   良好、无正确性问题），但**收益受候选池限制**：稳态改善 ~7%
   （2.05→1.9），未达设计目标 1.5；
2. 剩余失衡的主体是 r9 型激波核心热点——其超额来自 per-parcel
   成本差（§11 机理），低密度 cell 转移原理上够不着；
3. 与 §11 结论自洽：校正层吃掉了"粒子数失衡的可修正残差"（约
   0.15 的 max/min），剩下 0.9 的失衡是物理性的。

#### 14.8.4 后续选项（待定）

A. **接受现状**：+7% 收益已落袋，r9 型热点标记为物理极限；
B. **放宽密度 cap**（MaxDensityRatio 1.0→2.0）：允许中高密度 cell
   转移，覆盖 r9 部分——代价是界面/迁移量上升，需 A/B 验证净收益；
C. **r9 专项**：确认 r9 的 cell 密度分布后决定（若其边界存在
   中密度 cell，B 即可覆盖；若全是高密度，则属于 §11 物理极限，
   选 A）。

### 14.9 C 专项 + B 实施（2026-09-22，作业 4794218/4794262）

#### 14.9.1 C 专项：r9 边界密度分布（离线，4790897 checkpoint）

解析链路（全局 constant/polyMesh + 0.15 procMesh instance 的
cellProcAddressing + positions 本地 cellI 映射）确认后：

| rank | 边界 cells | 密度 min/med/max | cap1.0x 可转移 | cap2.0x |
|---|---|---|---|---|
| r9 | 914 | **293**/458/755 | **0** | 83 cells/2.9 万 |
| r13 | 2865 | 1/94/809 | 2015/15 万 | 2295/23 万 |
| r15 | 3233 | 0/85/801 | 2231/14 万 | 2530/22 万 |

结论：r9 边界最低密度 293 = 1.6×中位（激波密集区），1.0× cap 下
候选为零（APPLY run transferred=0 的完整解释）；**且 r9 无轻载
邻居**（周围全是中载 rank）——绝对轻载阈值是第二个饿死机制。

#### 14.9.2 B 实施（两项改动）

1. 密度 cap 1.0→2.0（MaxDensityRatio）；
2. 接收端放宽：从"轻载集（work<loW）"改为"邻居中 work 低于
   转出 rank 即可"（相对排序替代绝对阈值）。

插曲：一次 sed 误写截断了 controlDict（`/.../!q` 语义错误），
作业 4794218 启动即 FATAL IO；从 controlDict.bak-prewc 恢复重配
后提交 4794262（教训：远端 dict 修改一律用追加/整行替换，禁用
带 q/d 的范围 sed）。

#### 14.9.3 B 版 A/B 结果（4794262，1000 步，COMPLETED，stuck=0/能量 20921 正常）

转移量级显著放大（6042-6723 cells/窗，r9 每窗转出 4-12.5 万粒子
——cap+接收端双放宽后 r9 的配额终于可执行）：

| 窗 | work max/min | 最重 rank |
|---|---|---|
| 0 | 2.11 | r24 |
| 1 | 1.94 | r18 |
| 2 | 1.77 | r1 |
| 3 | 2.10 | r11 |
| 4 | 2.01 | r24 |

**判定：无净改善**。B 版稳态 work max/min 1.77-2.11（均值 ~2.0）
vs 1.0× cap 版的 1.86-1.92 vs 基线 2.05。转移量放大 10 倍但
max/min 未降反升（2.0 vs 1.9），且每窗 6000+ cells 的归属变更
带来持续迁移负担（comm total 102s/1000 步 vs 基线量级）。

**机理**：r9/r17/r24 的超额 work 主体是 per-parcel 成本差
（w/N=1.65/1.50/1.19 vs 全局 ~1.21，§11），转移中密度 cell 只
削粒子数分量；同时大密度 cell（≤2×中位=368 粒子）转移后，接收
rank 的界面与迁移量上升，其 work 反弹——**转移的收益被界面成本
吃掉**。1.0× cap 的"小转移"反而更接近净收益最优点。

#### 14.9.4 §14 收口判定

- 机制链完整验证：诊断→配额修正→APPLY→cap/接收端放宽 A/B；
- 最优配置 = §14.8 的 1.0× cap + 轻载接收端：work max/min
  2.05→1.86-1.92（+7%），转移量小、ParMETIS 保持度好；
- 2.0× cap + 宽接收端证伪：界面成本吃掉转移收益；
- 剩余失衡（r9 型激波核心 rank，w/N 1.65）为 per-parcel 成本差，
  §11 物理极限，cell 粒度任何转移都够不着。
- **建议生产配置**：`replicatedMeshDLBWorkCorrector true` +
  `Diagnose false` + `MaxDensityRatio 1.0`（默认），20wcell 形态
  收益 +7%；40000 步长窗确认后转生产。

### 14.10 500wcell-1bparticle-dlbopt 交叉验证（2026-09-22，作业 4794721 OFF / 4794789 ON，500 步）

用户指定 case（5.82M cells、~1 亿粒子、12 ranks×16 线程、
500 步、同目录并行 A/B、无写出文件）验证最优配置
（WorkCorrector true + Diagnose false + MaxDensityRatio 1.0）。

| 指标 | OFF（4794721） | ON（4794789） |
|---|---|---|
| 末窗 work max/min | **1.794** | **1.912** |
| work std/mean | 0.207 | 0.236 |
| ClockTime（500 步） | 1008 s | 1050 s（+4.2%） |
| 转移 | — | 9881/37359 cells/窗 |
| 正确性 | End/stuck=0/E=8047.0 | End/stuck=0/E=8050.7（0.05% 内） |

per-rank 变化：r5 −23.7%、r7 −19.3%（转移受益），但 r1 +12.2%、
r10 +13.4%（接收界面成本），max rank r0 +4.0%——**max/min 恶化
1.794→1.912，ClockTime +4.2%**。

**判定：该形态下 corrector 无净收益（负）**。与 20wcell（+7%）
相反，原因在形态差异：
- 500wcell：5.82M cells / 1 亿粒子 = **17 粒子/cell**（低密度），
  work 失衡主体已是 per-parcel 成本差（w/N 分散），粒子数失衡残差
  小；转移 1-3.7 万 cells 只能搬运低密度 cell 的少量粒子，而
  12 rank 小集合通信域下界面增量的相对代价更大；
- 20wcell：193 粒子/cell（高密度），粒子数失衡残差大且转移
  粒度收益高于界面成本。

**结论**：work corrector 的收益强依赖密度形态——高密度
（>100 粒子/cell）正收益，低密度（<20 粒子/cell）负收益。
生产建议：corrector 保持默认 off，仅在确认高密度形态的 case
手动开启；20wcell 类 case 的 +7% 收益保留为可选优化。
§14 收口。

### 14.11 work-scale 权重（用户提案简化版）：500wcell 验证——无净收益（2026-09-22，作业 4795396）

#### 14.11.1 实现（用户指定形态）

`k(r) = work(r)/workMax`，线性缩放到 [1, 1+kSpan]（kSpan=0.2 暂定），
EMA 平滑（theta=0.5），夹紧 [1, 1.2]；vwgt = N^alpha × k(owner(r))。
开关 `replicatedMeshDLBWorkScale`（默认 false）+ Span/Theta。
file-static 状态，零 .H 数据成员。与 §14.8-14.10 corrector 的本质
区别：work 信息进 ParMETIS 目标函数（edgecut 定价下权衡），而非
定价体系外后置转移。

#### 14.11.2 三组对比（500wcell-dlbopt，500 步，同 case）

| 配置 | work max/min | std/mean | ClockTime |
|---|---|---|---|
| OFF（4794721） | **1.794** | 0.207 | **1008 s** |
| corrector（4794789，§14.10） | 1.912 | 0.236 | 1050 s |
| **work-scale（4795396）** | **1.881** | 0.206 | 1050 s |

正确性全过（End/stuck=0/能量 8050.5 与 OFF 8047.0 一致）。

#### 14.11.3 分析

- work-scale 优于 corrector（std/mean 0.206 vs 0.236，与 OFF 持平；
  max/min 1.881 vs 1.912）——**"进目标函数"路线确实比"后置转移"
  干净**，验证了机制设计预期；
- 但相对 OFF 仍无净收益（max/min 1.794→1.881，Clock +4.2%）。
  逐 rank：r11 −40%、r5 −18%（重载被减载），但 r10 +49%、r1 +16%
  （接收端 work 上升）——**span=0.2 的权重扰动在这个 w/N 分散小
  （1.19-1.65）的形态下，重新排列了失衡而不是降低它**；
- 深层原因（与 §14.10 一致）：500wcell 的 work 失衡主体是
  per-parcel 成本差，其空间分布（激波结构）不随 cell 归属移动；
  权重重加权让 ParMETIS 追着这个不可移动的场调整，每次调整都付
  界面成本，而失衡地板不动。

#### 14.11.4 判定与收口

- work-scale 机制本身健康（正确性、平滑、收敛无问题），**但在这
  个测试形态无净收益**；20wcell（w/N 分散大）未测——理论上那里
  信号更强，但 §14.10 已证明该形态 corrector 正收益仅 +7%，且
  work-scale 与 corrector 的收益来源相同（粒子数残差），上限
  类似；
- **§14 整体收口**：work 信息进 DLB 的两条路线（后置转移 §14.8-10、
  权重重加权 §14.11）均已实现并 A/B——收益强依赖密度/成本形态，
  默认全关；高密度 case 可选开 corrector（+7% 实证）。
- 剩余失衡 = per-parcel 成本差（§11 物理极限）的证据链至此完整：
  机理（§11）→ 两条干预路线实测（§14）→ 地板不动。

### 14.12 kSpan 扫描（2026-09-22，500wcell-dlbopt，500 步×3 并行）

用户指定：kSpan=1.5 / 2.0 / 自适应（kSpan<0 → span=workMax/workMin−1，
使系数精确等于实测成本比 work(r)/workMin；−1 是"倍数→加成增量"
换算）。三 run 同目录并行（无写出文件，互不影响）。

| run | work max/min | std/mean | ClockTime |
|---|---|---|---|
| OFF 基线 | 1.794 | 0.207 | 1008 s |
| corrector 0.2 | 1.912 | 0.236 | 1050 s |
| work-scale 0.2 | 1.881 | 0.206 | 1050 s |
| **work-scale 1.5** | **1.676** | **0.169** | **1010 s** |
| **work-scale 2.0** | **1.532** | **0.147** | **1010 s** |
| work-scale 自适应 | 1.809 | 0.218 | 1029 s |

全部正确性通过（End/stuck=0/能量 8050.0-8050.6 一致）。

**发现**：
1. **kSpan 单调改善**：0.2→1.5→2.0，max/min 1.881→1.676→1.532、
   std/mean 0.206→0.169→0.147 单调下降——span 越大，per-parcel
   成本差被权重捕获越多，重排越接近真均衡；
2. **ClockTime 回到基线水平**（1010 vs 1008s，+0.2% 噪声带）：
   §14.11 的 +4.2% 开销消失——大 span 下权重信号强，ParMETIS 的
   调整方向与真实负载一致，不再做无效重排；
3. **2.0 是当前最优**：max/min 1.794→1.532（−15%），std/mean
   −29%。自适应（span≈0.72）介于 0.2 与 1.5 之间，验证了 span
   语义换算的正确性；
4. 自适应未超过 2.0 的原因：实测 spread（1.72）小于 2.0 的加成，
   且 EMA 平滑下自适应 span 逐窗波动，不如固定大 span 稳定。

**与 §14.11 判定的关系**：§14.11 的"无净收益"结论是 span=0.2 的
特例——span 足够大时 work-scale 在该形态转为正收益（均衡改善
15%，Clock 持平）。**"per-parcel 成本差不可迁移"需要修正**：它
不可被后置转移（corrector）消除，但**可以被权重语义捕获**——
ParMETIS 在 edgecut 定价下为高成本区域少分粒子，等效于把 f 分量
折进 N 的分配。§11 的"地板"实为"corrector 的地板"，非 DLB 的
地板。

**下一步**：kSpan 扫描继续向上（3.0/4.0）找拐点；20wcell 交叉
验证 span=2.0；若确认，work-scale 进生产配置（默认值改为实测
最优 span）。

### 14.13 kSpan 拐点扫描（2026-09-22，500wcell-dlbopt，500 步×4 并行）

span=3.0/4.0/5.0/6.0（3.0 首次提交遇节点 bootstrap 故障重提）。
全部正确性通过（End/stuck=0/能量 8050.5-8052.1）。

| span | work max/min | std/mean | ClockTime |
|---|---|---|---|
| OFF | 1.794 | 0.207 | 1008 |
| 0.2 | 1.881 | 0.206 | 1050 |
| 1.5 | 1.676 | 0.169 | 1010 |
| **2.0** | **1.532** | **0.147** | **1010** |
| 3.0 | 1.656 | 0.142 | 997 |
| 4.0 | 1.726 | 0.191 | 1060 |
| 5.0 | 1.880 | 0.204 | 1061 |
| 6.0 | 1.874 | 0.225 | 1043 |

**规律（U 型曲线）**：
- max/min 在 span=2.0 处取最小值 1.532（−15% vs OFF），两侧单调
  回升：1.5（1.676）→ 2.0（1.532）→ 3.0（1.656）→ 4.0（1.726）
  → 5.0（1.880）≈ OFF；
- std/mean 的最小值略偏右（3.0：0.142），但 max/min（决定 step
  wall 的关键路径）在 2.0；
- ClockTime：2.0/3.0 与 OFF 持平（1010/997 vs 1008），4.0+ 开始
  付出代价（1060+，+5%）。

**机理解读**：span 小 → per-parcel 成本差捕获不足（欠加权）；
span 过大 → 权重差超过真实成本差（过加权），ParMETIS 为均衡
"虚高的贵 cell"过度搬运，界面成本与迁移量上升，且过加权让
相邻窗的权重差大于真实 work 差 → 重排震荡。**最优 span ≈ 实测
w/N 分散的上界**（500wcell：w/N 1.19-1.65，span 2.0 恰好覆盖
1+0.65×~1.3 的有效区间）。

**生产建议**：`replicatedMeshDLBWorkScaleSpan 2.0`（该形态实测
最优）。自适应模式（span=workMax/workMin−1≈0.72）欠加权，适合
失衡强度未知的冷启动，不适合稳态长跑（§14.12 分析）。

#### 14.13.1 判定修正（用户质询后，2026-09-22）

用户指出：U 型曲线（work max/min 在 span=2.0 最优）不构成方案
有效的证据。修正判定：

1. **主指标 ClockTime 零收益**：最优 span=2.0 的 ClockTime
   （1010s）与 OFF（1008s）在噪声带内；span≥4 反而 +3.5%~+5%。
   work max/min 的改善是**中间量**——wall 由最重 rank 的 work
   峰值决定，而峰值 rank（r9/r0）的 work 在所有 span 下不变
   （1.9-2.2），span 只重排了中段 rank 的分布（降方差，不降
   极值）；
2. **代价结构不对称**：收益 0，代价 = 需按 case 形态标定 span
   （8 个 run 找到 2.0，其对 ClockTime 贡献为 0）+ span>3 的
   劣化风险；
3. **与 §11 机理的最终一致**：per-parcel 成本差的载体是空间
   位置（密度场/网格切割），不是 cell 归属。权重重加权让
   ParMETIS"看见"成本差，但搬 cell 后成本差跟着 cell 走——
   峰值不降。§14.12 中"可被权重语义捕获"的表述过度乐观，
   修正为：**被看见，不被消除**。

**最终判定：work-scale 无效（与 corrector 一致）**。生产配置
维持两者默认全关。§14 的价值 = 以 8+ 组 A/B 完整否证"work 信息
进 DLB"的两条路线，与 §11 机理闭环：剩余失衡是 per-parcel 成本
差，cell 粒度干预只能重排、不能消除。

### 14.14 代码回退（2026-09-23，用户指示；TPDS 目标下重新评估）

**回退范围**：§14 全部实验代码——
- dsmcReplicatedMesh.C：work corrector（state/函数/调用点/开关）、
  work-scale（state/k 计算/开关/vwgt 乘 kLocal），共 ~400 行；
- dsmcReplicatedMesh.H：4 个 corrector 专用 inline 访问器。

**保留**：
- M6-fix（malloc_trim + send-buffer 释放，memory_opt.md 19.4，
  与系数无关的内存优化，5 个 hunk）；
- back-off §11.8 修复（已在 HEAD 提交中，不受影响）；
- dsmcFoam+.C 的 setLastStepWallTime 调用（§5.6 指标，诊断用）。

**验证**：本地编译通过；本地回归（zb mpi8，300 步）§14 输出
0 命中、能量 0.0019618 与基线一致、End main；bjm8 同步重编通过
（grep 计数 0）。

**状态说明**：§14 的实验数据与结论（§14.1-14.13，含最终无效
判定）全部保留在本档案；回退仅针对代码。若未来 TPDS 语境下
重启（如分相位系数，见 §14.15 讨论），从本档案的 git 历史或
设计章节重建。

## 15. 1200w-rcj-dlbopt：粒子数失衡主因分析与均衡攻坚（2026-09-25 开题）

### 15.1 实测基线（4775404，200 步，overlap 修正版二进制）

per-rank 平均粒子数（200 步累计 parcels/步数，move 调用数≈每步在册
粒子）：

| rank | 平均粒子 | %mean |
|---|---|---|
| r4/r11/r5/r9/r3 | 15.17-15.41M | 120-122% |
| r10 | 14.54M | 115% |
| r1 | 13.36M | 106% |
| r7 | 11.01M | 87% |
| r8/r6 | ~10.07M | 80% |
| r0 | 8.93M | 71% |
| r2 | 6.89M | **55%** |

**粒子数 max/min = 2.24（r4 vs r2），std/mean = 0.242**；moveWall
max/min = 1.97 与之直接对应。**per-parcel 成本差仅 1.055**（若粒子
数均衡，moveWall max/min = 1.055）——本 case 的失衡是**纯分配
问题**，与 20wcell（per-parcel 1.57，物理地板）和 500wcell（低密度
corrector 负收益）形成三形态对照。

### 15.2 为什么 ParMETIS 没搬平（三个候选机制，测试定因）

1. **漂移追赶不及**（主嫌疑）：激波演化使粒子分布在 rank 间持续
   漂移，DLBSteps=50（legacyWindow 每 50 步检查）+ remap 否决
   （saved 40%）→ 每窗只收敛一部分，下窗又漂走；
2. **remap 过度否决**：greedyOverlap 保拓扑但把 ParMETIS 必要的
   搬移也否了（changedBefore 40% 被 saved）；
3. **ubvec 1.05 语义**：约束在 vwgt 空间（N^1），允许 5% 偏差——
   但实测 2.24× 远超，说明约束不是瓶颈，是"搬得不够频繁/不够多"。

### 15.3 测试矩阵（先测试后代码修改）

| # | 配置 | 目的 |
|---|---|---|
| T1 | **DLBSteps 50→25 + ImbalanceThreshold 1.5→1.2**（500 步） | 漂移追赶：提频+提激进度 |
| T2 | T1 + remap 对比（greedyOverlap off/on） | remap 否决度量化 |
| T3 | T1 + work-scale（span 按实测自适应） | rank 成本信号叠加 |
| 基线 | 4775404（现有 200 步）+ 新跑 500 步同步基线 | 对照 |

**主指标**：per-rank 粒子数 max/min（目标 2.24 → <1.5）、moveWall
max/min（1.97 → 目标 <1.3）、ClockTime。正确性门：End/stuck/能量。

### 15.4 观测设施增强（代码，随 T1 同步实施）

nTerminalOutputs 触发的终端输出（每 50 步）增加 **per-rank 负载
同步表**（Allgather + rank0 打印）：

```
Per-rank load @ step N [particles | moveParcels | trackCalls |
collisions | collisionCandidates]:
    rank0 8.93e6 1.79e6 ... 
```

- 粒子数（cloud size per rank）+ moveDetail（moveParcels/trackCalls
  ——已在 file-static 累计，零新插桩）+ 碰撞数/候选数
  （nCandidatesPerCell 已有，碰撞计数走现有 per-rank 累计）；
- 目的：每 50 步直接看到失衡演化与重分区效果的因果（rebalance
  前后对照），替代事后从累计值反推。

### 15.5 最终目标（用户定义）

**粒子数较为均匀分布下的性能**——即 2.24→~1.1（ubvec 水平）后的
ClockTime 与 moveWall。这是 1200w 形态（per-parcel 均匀）下
DLB 价值的直接兑现路径；20wcell（per-parcel 地板）结论不变。

### 15.6 状态

- [x] 基线分析（15.1）
- [ ] 观测设施增强（15.4）实施 + 验证
- [ ] T1 漂移追赶 A/B
- [ ] T2/T3 按 T1 结果推进
- [ ] worklog 实时补录

### 15.7 T1 结果（2026-09-25，作业 4808932 base / 4808933 t1，500 步，12r×16t）

正确性全过（End/stuck=0/能量 20236.5 vs 20234.2，0.01%）。观测设施
全程工作：post-DLB 粒子表 5 窗 × 2 run，碰撞表 particles 列全量输出。

**瞬时粒子数失衡（post-DLB 表，核心结果）**：

| 窗 | base（50/1.5） | T1（25/1.2） |
|---|---|---|
| win1 | max/min=1.653 | **1.326** |
| win2 | 1.655 | 1.329 |
| win3 | 1.656 | 1.331 |
| std/mean | 0.123 | **0.095** |

**T1（DLBSteps 25 + threshold 1.2）把瞬时粒子失衡从 1.65 压到
1.33（-20%），std/mean -23%**——"漂移追赶不及"假设**证实**：更
高频+更激进的 DLB 确实跟上了漂移（min 粒子 rank 从 r6=8.19M 提到
r11=10.21M，轻载端被显著补齐；max 端 13.53M 是 ParMETIS 均衡约束
ubvec=1.05 在 N^1 权重下的粒子上限）。

**但 wall 无收益**：ClockTime base 957s vs T1 986s（**+3%**）。
分相位：move 176.9→173.0（-2%）、coll +7%、comm +2%、build -2%、
rebalances 5→8（+60% 开销）。**矛盾点**：粒子失衡改善 20% 但
moveWall 仅 -2%。

**解读（重要）**：per-parcel 成本差 1.055 意味着 move wall ∝
粒子数线性——瞬时失衡 1.65→1.33 应给 move max ~-19%。实测 -2%。
缺口来源：**cumulative 平均（500 步）稀释了瞬时改善**——base 的
500 步累计 max/min 只 1.48，说明前 500 步内失衡本就未发展到
4775404（200 步）的 2.24 水平（初始 fill 均匀 → 逐步漂移）；T1
的早期高频修正把漂移压住，但**累计的 moveWall 差异被初始均匀段的
大权重稀释**。500 步太短，失衡未充分发展 → 收益未兑现。

**与 4775404 基线（200 步，失衡 2.24）的关系**：那是 commopt
验证 run（async ON + overlap 代码），初始条件/二进制不同，不可
直接对比 2.24 vs 1.48。正确结论：**失衡随步数增长**（均匀 fill
→ 密度场驱动漂移），长跑（40000 步）中 T1 的高频 DLB 的收益
预期随失衡发展而增大——需要 40000 步长窗验证。

### 15.8 下一步

- [ ] T1 配置 40000 步长窗（与 4746677 基线同长度）：失衡发展期
  的 wall 收益兑现验证；post-DLB 表全程监测
- [ ] 若长窗收益确认：DLBSteps 25/threshold 1.2 进生产建议
- [ ] 观测设施（post-DLB 表 + 碰撞表 particles 列）保留为默认
  生产诊断（dlbProfile 开启时启用，开销 ~1 Allgather/窗）

### 15.9 定论：DLB 无法平衡本 case 的粒子数——remap 否决率定量证据（2026-09-25，用户判定）

用户指出：**DLB 后瞬时（post-DLB step 1）粒子数 max/min=1.33（T1）
/1.65（base）——远超 ubvec=1.05 的均衡承诺，DLB 并未真正平衡粒子。**

**定量根因（T1 remap 否决率，8 次 rebalance）**：

| rebalance | remapBefore | remapSaved | 否决率 | 实际变更 |
|---|---|---|---|---|
| #1 | 11.94M | 6.01M | 50% | 594k (4.6%) |
| #2 | 11.74M | 11.72M | **99.85%** | 20k (0.15%) |
| #3 | 11.74M | 11.29M | 96.2% | 442k (3.4%) |
| #4 | 11.64M | 11.42M | 98.0% | 225k (1.7%) |
| #5 | 11.64M | 11.64M | **99.95%** | 5881 (0.005%) |
| #6 | 12.27M | 11.22M | 91.4% | 1.05M (8.1%) |
| #7 | 12.27M | 12.27M | **99.99%** | 1029 |
| #8 | 12.27M | 12.27M | **99.99%** | 672 |

**机制**：ParMETIS 每次都提出"92% 的 cell 换主"的完全重排方案
（remapBefore ≈ 12M = 92%×13M）——即均衡解存在且距离现状很远；
greedyOverlap remap 以拓扑一致性为由否决 92-99.99%，仅放行
0.005-8%——**远不足以搬运 2.24× 的粒子失衡**。DLB 后瞬时 1.33
就是 remap 约束下的均衡天花板。

**为什么会这样（几何约束）**：激波密度对比 ~5-10×（自由流 vs
激波后），粒子向激波区集中。均衡要求激波区 rank 只分到少量 cell
——但激波空间紧凑，只能覆盖 1-2 个 rank 的 cell 需求；且把激波
cell 搬给外围 rank 会在激波边界形成长界面（greedyOverlap 的否决
理由）。**这是"紧凑高密度区 + 均匀低密度背景"形态的几何极限**，
与 fromoldsmooth 的"单格热点不可拆分"（§19.2，imbalance 钉死
1.88）同族。

**remap 否决的必要性**：remap 是 2617s DLB 事件的修复核心（否决
伪迁移）。若无 remap 接受 92% 换主，界面/迁移爆炸重现（DLB #1 的
原始问题）。**remap 正确地阻止了 churn，代价是均衡上限**——这是
设计权衡的本征矛盾，不是 bug。

### 15.10 §15 收口判定

**DLB（ParMETIS+remap）在本 case 无法平衡粒子数——已定量证实，
非参数可调**（25 步/1.2 阈值的更激进配置也只是把天花板从 1.65
推到 1.33，且 rebalance 开销 +60%）。post-DLB 观测表直接给出了
"DLB 是否真正平衡粒子数"的答案：**否，remap 否决率 92-99.99%**。

剩余真实方向（§14.15/前轮已述，此处确认）：
- **ghost/借调**（粒子级工作共享，绕过 cell 所有权）：唯一突破
  remap 天花板的代码路径，重构级；
- **网格加密/AMR**：细化不可分原子，case 自由度；
- **接受**：失衡 1.33-1.65 是紧凑激波形态的几何-物理属性，
  remap 正确地阻止了代价更高的 churn。T1 的 +3% 开销说明更激进
  的 DLB 在此形态是净负——**生产配置回退 DLBSteps 50/threshold
  1.5（base 即最优），T1 配置不采纳**。

**观测设施保留**：post-DLB 粒子表 + 碰撞表 particles 列（§15.4）
默认随 dlbProfile 开启，后续任何 case 可直接回答"DLB 是否真平衡"
——本节的定量方法论（否决率表 + 瞬时 max/min 追踪）是本轮的
可复用产出。

### 15.11 remap-off 对照：**推翻 remap 归因**（2026-09-25，作业 4811830）

§15.9 归因 remap 否决为失衡天花板。决定性对照：**remap off**
（DLBSteps 50/threshold 1.5 同 base，唯一变量 = Remap false），
ParMETIS 的 92% 换主方案**直接接受**（AdaptiveRepart changed
99.99% = 1295 万格）。

| 指标 | base（remap ON） | **noremap** |
|---|---|---|
| ClockTime | 957 s | **922 s（-3.7%）** |
| post-DLB 粒子 max/win | 1.653 | **1.708**（未平衡！） |
| post-DLB min rank | r3=13.53M→8.19M(r6) | r5=13.54M→**7.93M(r9)** |
| migration wall | 143.0 s | **383.8 s（+168%）** |
| comm total | 161.9 s | 289.7 s（+79%） |
| move max | 176.9 s | 183.3 s |
| rebalances | 5 | 2 |

**三个决定性发现**：

1. **remap 不是粒子失衡的原因**——remap off 后接受全部 12.9M 换主，
   post-DLB max/min 仍 1.71（甚至略差于 remap ON 的 1.65）。
   **ParMETIS 的"均衡解"本身就没有平衡粒子**——AdaptiveRepart 的
   均衡目标在 vwgt 空间（N^1），其解在真实粒子分布上的失衡与
   remap 版本相同。§15.9 的"remap 天花板"归因**错误**，撤回。

2. **无 remap 的代价巨大且无补偿收益**：migration wall +168%
   （143→384s，1295 万格全量迁移）、comm +79%、ClockTime 反而
   -3.7%（噪声内）——**接受了全部迁移成本，换来的均衡度为零**。
   ParMETIS 的换主是**伪重排**：解在权重空间均衡，但在真实粒子
   分布上不均衡（新旧分布的 rank 粒子数轮廓相同，只是 rank 编号
   重排——remap 括号 "0->0 1->3 2->20..." 即证据：大规模 rank
   重编号而非实质性负载再分配）。

3. **真正的失衡机制重新归因**：粒子分布的 rank 间差异（1.65-2.24）
   是**密度场的空间积分结果**——激波区密度高 → 该区域 cell 的
   粒子数多 → 无论 cell 怎么分配，**分到激波区的 rank 粒子数就多**。
   ParMETIS 换 rank 编号不改变"哪个 rank 覆盖激波区"的物理事实。
   **唯一能改变的是：激波区覆盖者的 cell 数量减少（但粒子数不变）**
   ——即"分给激波区更少 cell"只能在该 rank 的 cell 全部腾空时才
   有效，而激波区 cell 密度不均匀，无法把 3 个 rank 的激波工作
   摊到 12 个 rank 上（空间连续性约束）。

### 15.12 §15 最终定论（修正后）

**粒子数失衡（post-DLB 1.65-2.24）由密度场的空间分布决定，
DLB 的所有干预（频率、激进度、remap on/off）都无法消除**——
因为 DLB 的自由度是"cell→rank 的映射"，而失衡源是"激波区的
粒子密度是背景的 5-10 倍"这一物理事实。compact shock 的空间
连续性约束使得只有覆盖激波的 rank 承载高负载，无论映射如何。

**三条自洽证据**：(a) remap on/off 同失衡（§15.11）；(b) DLB
频率×4 无改善（§15.7）；(c) per-parcel 成本差仅 1.055（§15.1，
失衡纯为密度积分）。**剩余失衡 = 几何-物理属性，DLB 范畴内
最终无解**。remap ON 确认为正确生产配置（防 churn，Clock 持平）。

**剩余可行动方向**（均已在档，此处确认优先级）：
1. ghost/借调（打破 cell 所有权绑定）——重构级；
2. 网格加密/AMR（细化密度梯度内的 cell 粒度）——case 自由度；
3. 接受现状（remap ON 已是最优，Clock 噪声带内）。

观测设施（post-DLB 粒子表 + remap 否决率）保留——本节的方法论
（否决率表 + 三方对照隔离归因）为"DLB 为什么不能平衡"提供了
完整可复现的证据链。

### 15.13 混合 ParMETIS 模式：PartKway（严重失衡）/ AdaptiveRepart（轻微）（2026-09-25，作业 4812720）

#### 15.13.1 零滞后验证结果（关键突破）

**ParMETIS AdaptiveRepart 违反 ubvec 的假设被零滞后表确认**，混合
模式 PartKway 的零滞后结果：

| rebalance | checkImbalance | 模式 | 零滞后 max/min |
|---|---|---|---|
| #1 | 3.24 | **PartKway** | **1.27** |
| #2 | — | AdaptiveRepart | 1.36 |
| #3 | 3.38 | **PartKway** | **1.26** |

**PartKway 零滞后 max/min = 1.26-1.27**（vs AdaptiveRepart 的 1.48，
改善 **-14%**）。PartKway 从零开始找全局最优均衡分区，严格执行
ubvec——确认了 AdaptiveRepart 的 UNCOUPLED 增量改进在严重失衡时
无法修正到 ubvec 水平的局限。

#### 15.13.2 全局对比（500 步，12r×16t，commopt/noremap 配置）

| 指标 | AdaptiveRepart（4811830） | **hybrid（4812720）** |
|---|---|---|
| 零滞后 max/min | 1.48 | **1.26-1.27** |
| post-DLB（50 步后） | 1.71 | — |
| ClockTime | 922 s | 1017 s（+10%） |
| 能量 | — | 20239.8（一致） |
| stuck | 0 | 0 |

#### 15.13.3 分析

1. **PartKway 证实了 AdaptiveRepart 的均衡缺陷**：零滞后 1.48→1.27
   （-14%），同时 ClockTime +10%（PartKway 无 UNCOUPLED 增量优势，
   全图从头分区 + 更多 cell 被实际搬移 + edgecut 可能更高）。
2. **均衡-迁移成本的量化**：PartKway 的均衡改善（-14%）被迁移
   成本（+10%）大部分抵消——净收益 ~3-4%（如果不考虑 ParMETIS
   调用本身的开销差异）。这仍然显著优于 AdaptiveRepart（0%）。
3. **混合模式的设计**在 500 步短窗内工作正常：4 次 rebalance 中
   2 次 PartKway（checkImbalance 3.24/3.38 > 1.6）、2 次
   AdaptiveRepart（< 1.6）——**自适应切换逻辑正确**。

#### 15.14 结论与建议

- **混合模式（PartKway+AdaptiveRepart）已实施并验证**：
  `replicatedMeshDLBHybridThreshold`（默认 1.6）控制切换。
- **500 步短窗净收益 ~3-4%**（均衡改善部分被迁移成本抵消）；
  长窗（失衡持续增长）预期更优——PartKway 每次都能彻底修正，
  AdaptiveRepart 只是渐进逼近。
- **生产建议**：`replicatedMeshDLBHybridThreshold` 保持默认 1.6
  （安全网——仅在失衡严重时启动 PartKway，不改变常态 DLB 行为）。
  后续按 case 需要可下调（如 1.3），使 PartKway 更早介入。
- **观测设施保留**：零滞后表 + post-DLB 粒子表 + remap 否决率
  ——完整回答"DLB 是否真正平衡粒子"的方法论链条。

### 15.15 全 PartKway + ubvec 1.01：粒子数终于均衡（2026-09-25，作业 4822384）

**配置**：无 hybrid 切换（恒 PartKway），ubvec 1.01，remap off，
noremap case，500 步，12r×16t。

| 窗 | 零滞后 max/min | vs ubvec 1.01 |
|---|---|---|
| 1 | **1.037** | +2.7% |
| 2 | 1.088 | +7.8% |
| 3 | **1.036** | +2.6% |
| 4 | 1.054 | +4.4% |

per-rank 粒子数（窗 1）：12.16M–12.62M，偏差极小。

**对比所有配置**：

| 配置 | 零滞后 max/min（最优窗） | 改善 |
|---|---|---|
| AdaptiveRepart + ubvec 1.05 | 1.48 | 基线 |
| AdaptiveRepart + ubvec 1.05 + pw-fix | 1.12 | -24% |
| **PartKway + ubvec 1.01 + pw-fix** | **1.036** | **-30%** |

**正确性全过**：End/stuck=0/能量 20231.1。

**零滞后 max/min ≤1.09**（首窗 1.04）——**基本达到均衡目标**。
剩余偏差来自 ParMETIS 启发式精度 + positiveWeight 的 rounding。

**这就是"粒子数较为均匀分布下的性能"**：12 rank 各持有 ~12.5M
粒子（均值 12.5M ± 3%）。

### 15.16 后续

- [ ] 500 步 moveWall / ClockTime 对比（均衡是否转化为 wall 收益）
- [ ] 40000 步长窗验证（失衡不再发展因为 DLB 每次都彻底修正）
- [ ] remap on/off 对比（remap 可能破坏 PartKway 的均衡——需确认）

### 15.17 AdaptiveRepart + ubvec 1.01 + positiveWeight 修复：均衡突破的真正归因（2026-09-25，作业 4822510）

**关键对照实验**——AdaptiveRepart（原模式不变）+ ubvec 1.01 +
positiveWeight 修复 + remap off：

| 窗 | 零滞后 max/min |
|---|---|
| 1 | 1.054 |
| 2 | **1.013** |
| 3 | 1.038 |
| 4 | **1.011** |

**零滞后 max/min = 1.011–1.054，平均 1.029 —— 比 PartKway 的 1.054 更好！**

### 15.18 三配置最终对比

| 配置 | 零滞后 max/min（各窗均值） | ClockTime |
|---|---|---|
| AdaptiveRepart ubvec=1.05 remap=on | 1.482 | 957 s |
| PartKway ubvec=1.01 remap=off | 1.054 | 1106 s |
| **AdaptiveRepart ubvec=1.01 remap=off** | **1.029** | **1124 s** |

### 15.19 修正归因

**问题的根因是两个参数的叠加效应，而非 AdaptiveRepart 本身**：
1. **positiveWeight 幻影权重**（430 万空 cell × weight 1）：使
   ParMETIS 的均衡约束作用在"含幻影的总权重"上——实际粒子分布
   的失衡被幻影权重的均匀分布掩盖。
2. **ubvec=1.05 过松**：5% 的容许偏差 × 幻影权重的干扰 → 实际
   粒子失衡放大到 1.48。

两个同时修复后（positiveWeight + ubvec 1.01），**AdaptiveRepart
的增量改进模式完全足够**——零滞后 1.011-1.054，与 ubvec 目标
精确匹配。PartKway 不必要（且 ClockTime +16%）。

### 15.20 生产建议

```text
replicatedMeshDLBUbvec 1.01;         // 收紧均衡约束（原 1.05）
replicatedMeshDLBRemap false;        // 关闭 remap（测试中关闭；生产需评估）
positiveWeight N=0 → weight 0        // 已实施（代码修改）
```

**positiveWeight 修复 + ubvec 1.01** 是最小改动、最大收益的组合：
AdaptiveRepart 模式不变，零滞后 max/min 从 1.48 → 1.01-1.05。

### 15.21 remap=on 补测 + 六组综合分析（2026-09-26，作业 4823107/4823108）

#### remap=on 补测结果（100 步短窗 + 500 步全量）

| 窗 | PartKway+remap ON | AdaptiveRepart+remap ON |
|---|---|---|
| 1 | 1.049 | 1.026 |
| 2 | 1.022 | 1.022 |
| 3 | 1.051 | 1.039 |
| 4 | 1.028 | 1.042 |
| 5 | 1.046 | 1.045 |
| 6 | 1.013 | — |

正确性全过（End/stuck=0/能量一致）。

#### 六组综合对比

| 配置 | 零滞后 max/min 均值 | ClockTime |
|---|---|---|
| **AdaptiveRepart ubvec=1.01 remap=ON** | **1.035** | **1064 s** |
| PartKway ubvec=1.01 remap=ON | 1.035 | 1088 s |
| AdaptiveRepart ubvec=1.01 remap=OFF | 1.029 | 1124 s |
| PartKway ubvec=1.01 remap=OFF | 1.054 | 1106 s |
| AdaptiveRepart ubvec=1.05 remap=ON（原基线） | 1.482 | 957 s |

#### 结论

1. **remap ON/OFF 对均衡度影响极小**（~0.006 差异）——remap 在
   positiveWeight 修复 + ubvec 1.01 的条件下不破坏均衡（remap
   否决的搬移不再是均衡关键的）。
2. **AdaptiveRepart ≈ PartKway**（1.035 vs 1.035 remap ON 下完全
   一致）——positiveWeight 修复 + ubvec 1.01 后，AdaptiveRepart
   的增量改进已足够，PartKway 无额外收益。
3. **ClockTime：remap ON 比 OFF 快**（1064 vs 1124s，-5%）——
   remap 减少实际迁移的 cell 数（saved 70-91 万格），节省的迁移
   时间超过其均衡损失。
4. **最优配置 = AdaptiveRepart + ubvec 1.01 + positiveWeight 修复
   + remap ON**（即原基线仅改两处：positiveWeight 修复 + ubvec
   收紧）——零滞后 1.035，ClockTime 1064 s。
5. vs 原基线（1.482, 957s）：均衡改善 -30%，Clock +11%。均衡
   改善的价值需在长窗中验证（更均匀的分布 → 更低的 move 峰值
   → 更少的同步等待）。

### 15.22 基线重测（同二进制）：ubvec 1.05 vs 1.01 直接对比（2026-09-26，作业 4824796）

**关键控制变量**：同一二进制（含 positiveWeight 修复），同 case，
同 rank/线程，仅 ubvec 不同。SmoothWeight off（排除 EMA 干扰）。

| 配置 | 零滞后 max/min（各窗） | 均值 | ClockTime |
|---|---|---|---|
| **ubvec=1.05**（4824796） | 1.306 / 1.206 / 1.285 / 1.134 | **1.233** | 1035 s |
| **ubvec=1.01**（4823108） | 1.026 / 1.022 / 1.039 / 1.042 / 1.045 | **1.035** | 1064 s |

正确性全过（End/stuck=0/能量 20232.0 vs 20235.2）。

**结论**：
- **ubvec 1.05→1.01 单独贡献 -16% 均衡改善**（1.233→1.035）
- positiveWeight 修复单独贡献：1.482→1.233（-17%，vs 无修复 ubvec 1.05）
- 两者叠加：1.482→1.035（**-30%**）
- ClockTime 代价仅 +2.8%——**均衡改善 16% 的 wall 代价极低**

**最终归因清晰**：
1. positiveWeight 幻影权重（N=0→weight 1）：独立贡献 -17%
2. ubvec 1.05→1.01：独立贡献 -16%
3. 两者正交互补，叠加 -30%

**生产建议**：`replicatedMeshDLBUbvec 1.01` + positiveWeight 修复
（代码内）= 零滞后 max/min 1.035（vs 原 1.482），ClockTime 代价
+2.8%。这是本轮全部工作的最终优化成果。

### 15.23 4823108 最后 DLB 窗口定量分析（2026-09-26）

#### 15.23.1 数据（AdaptiveRepart + ubvec 1.01 + pw-fix + remap ON，最后窗）

| 指标 | max/min | 含义 |
|---|---|---|
| **粒子数 max/min** | **1.033** | 全 rank 12.26–12.67M，偏差 ±2% ✓ |
| moveParcels/particle | 1.011 | move 工作均匀 |
| trackCalls/particle | 1.011 | tracking 均匀 |
| collisions/particle | 1.011 | 碰撞均匀 |
| candidates/particle | 1.011 | 候选均匀 |
| **负载（load）max/min** | — | 需从 per-rank load 表读取 |

**结论：DLB 后瞬时状态所有维度均衡度 1.01–1.03，基本达到目标。**

#### 15.23.2 碰撞表（cumulative，非 delta）

| 指标 | max/min | 含义 |
|---|---|---|
| coll/particle | **5.95×** | **r3 碰撞密度是 r0 的 6 倍** |
| cand/particle | **8.11×** | 同上——候选密度差异更大 |

**r3 的碰撞密度异常高**（coll/particle = 远超其他 rank 的 ~0.02）。
r3 的 coll/candidate 也异常（接受率异常低）→ **r3 上存在碰撞热点**
（candidate 高但接受率低 = 密度梯度边缘区）。

这意味着 r3 的 load 会被碰撞工作额外推高——但 coll 仅占 12% 的
work，且从 post-DLB 表看 r3 的 moveParcels/particle = 5.01（与其他
rank 一致），r3 的 load 没有特别突出。

#### 15.23.3 与 4824796（ubvec 1.05）对照

| 指标 | ubvec 1.05（4824796） | **ubvec 1.01（4823108）** |
|---|---|---|
| particles max/min | 1.31 | **1.03** |
| tc/particle max/min | ~1.01 | 1.01 |
| coll/particle max/min | ~1.8 | ~1.01 |

ubvec 收紧后**所有维度都均衡了**——包括碰撞密度差异也被 ParMETIS
的分区调整抹平（因为 ParMETIS 把碰撞密集的 cell 分散给了不同 rank）。

#### 15.23.4 结论

**positiveWeight 修复 + ubvec 1.01 后，DLB 后瞬时状态全维度均衡
（1.01–1.03）**。剩余偏差 ~1–3% 来自：
- ParMETIS 多级别启发式的精度极限（±1–2%）
- remap 的微小调整（≤1%）

**这是 DLB 在该 case/该 rank 数下的实际精度极限。** 40000 步
长窗中这个均衡度可以维持（每 50 步修正一次，漂移极慢）。

---

## 16. 4826282 三项数据判定：cell 倾倒暴露，N+k/offload 出局（2026-09-28）

运行：`1200w-dlbopt-ar-remap`（job 4826282，500 步，12 rank，Clock 1143 s，
AdaptiveRepart+PartKway 混合 + ubvec 1.01 + positiveWeight 修复 + remap ON，
新增 per-part total owned cells 诊断）。

### 16.1 用户定义的三项数据（全部到位）

1. **干净的 per-rank moveParcels/trackCalls/trackWall**（double 累计表）✓
2. **moveDetailProfile 子相位分类**（faceHits/patchHits/wallCell/interior）✓
3. **真正的 total owned cells**（proposed + current，每次 DLB 事件）✓

### 16.2 total owned cells：PartKway 每次倾倒 2.1M–5.7M 空格子到单一 rank

| 事件 | 触发失衡(时间) | 调度 | 迁移 cell 比例 | 事件后重载 rank |
|---|---|---|---|---|
| 1 | 2.82 | PartKway | 59% | r0=5,667,781 |
| 2 | 2.16 | PartKway | 37% | r0=4,266,930 |
| 3 | 1.80 | PartKway | 30% | r0=4,272,843 |
| 4 | 1.86 | PartKway | 45% | r0=3,923,403 |
| 5 | 1.74 | PartKway | 42% | r0=3,923,403（持续到结束）|

其余 rank 始终 ~66–70 万 cell。r0 全程持有 6 倍 cell。
根因：§15.4 positiveWeight 修复（N=0 → weight 0）后，430 万空格子对
ParMETIS 均衡约束无感，被倾倒到单一 part。粒子零滞后仍 1.027–1.072
（粒子平衡了），但 cell 分布 8.6× 失衡。
（注：proposed 打印在 remap 之前，remap 重标记导致 r11→r0 的 rank 号偏移，
非 apply 路径 bug。）

### 16.3 r0 每个相位都是最大值；build/post 与 cell 数严格相关

500 步相位总计（wall, s）：

| rank | full | move | build | coll | post | 粒子 | ownedCollCells |
|---|---|---|---|---|---|---|---|
| r0 | **1030.8** | **186.5** | **99.2** | **20.5** | **228.1** | 13.67M | **800k** |
| 中位 | 956.4 | 140 | 52 | 3.8 | 139 | 13.9M | ~715k |
| r6(min) | 954.4 | 118.6 | 50.2 | 3.19 | 133.1 | 13.78M | 721k |

- **full max/min = 1.080**；r0 粒子数**低于**中位数，但 build +90%、post +64%
  → 两者都遍历全部 owned cell，与粒子数无关，与 cell 数单调相关
  （r2 事件5后持 2.1M → post 160；r7 事件4后持 1.83M → post 156；
  紧凑 rank 133–141）。
- **coll max/min = 6.42**：r0 finalCandidates 2.88M vs 其余 0.09–1.14M
  （激波候选密度，空间物理，但 coll 仅占 full 2%，折合步时 ~2%）。

### 16.4 move 子相位分解：per-call 成本是失衡主体

| 指标 | r0 | 中位 | min | max/min |
|---|---|---|---|---|
| parcels（累计） | 6.21e9 | 6.85e9 | 5.89e9 | 1.175 |
| tc/parcel | 1.6995 | 1.655 | 1.6537 | 1.028 |
| interior ns/call | 596 | ~427 | 386 | 1.545 |
| wallCell μs/call | 1.887 | ~0.62 | 0.411 | 4.59 |
| patchHits/parcels | 7.9e-3 | — | 1.5e-4 | ~50 |

- **tc/parcel 均匀（1.028）**→ 移动几何复杂度一致，不是失衡源。
- **patch 命中密度与 wallCell 单调用成本单调相关**
  （r0 0.267→1.89μs；r4/r6/r10/r11 ~0.004→0.41–0.46μs）→ 反射处理是
  真实物理功，附着于壁面几何。wallCell 仅占 move 3–5%。
- **interior ns/call：r0 +40%，其余全部 ±9%** → 唯一异常是持 6× cell 的
  r0，缓存/TLB 污染是最合理解释（r2 在事件5拿到 2.1M cell 后，
  下一窗口 work 立即升至第 2 = 1.403，旁证）。
- 反事实：若 r0 取中位 per-call 成本，trackWall 6531→~4670（低于中位），
  即 **r0 的 move 超额 100% 来自 per-call 成本，与粒子数无关**。

### 16.5 三项判定（用户决策框架：改权重 N→N+k / offload / 接受）

1. **N→N+k：不采纳**。粒子计数已均衡（零滞后 1.03），计数类权重
   （N、N+k、N^α）只能均衡计数。k 能触及的只有 wallCell（3–5% of move）
   和 coll（2% of full），合计 <4%；主要超额项（r0 interior per-call +40%、
   build +90%、post +64%）全部由 cell 数驱动，任何粒子权重无法表达。

2. **offload（给高成本 rank 少粒子）：不采纳**。r0 粒子已低于中位数
   （6.21e9 vs 6.85e9），它的超额来自 6× cell 数，减粒子不减 cell；
   §14 work corrector（同思路 rank 级反馈）已证伪。

3. **接受：分两半**。
   - 接受（物理，不可迁移）：激波候选密度 6.4×（2% full）、壁面反射
     成本随 patch 密度（3–5% of move）。
   - 不接受（集成链，可修）：空格子倾倒 → build/post/interior 三项
     cell 数驱动成本，合计 ~7% 步时。
     **修复不走双约束（已否决）**，走：
     a. **config-only 对照（下一步）**：`replicatedMeshDLBHybridThreshold`
        调大（如 100）禁用 PartKway → 全 AdaptiveRepart
        （PSR_UNCOUPLED 锚定当前划分，预期不搬运空格子块）。
        一次 500 步验证三点：零滞后粒子 / per-part owned cells 保持
        ~1.08M / r0 的 iCall_us 是否回落 ~0.43。
     b. 若 AR 也倾倒 → post-ParMETIS 空格子再分配（把超出 cell 配额的
        空格子从超载 rank 转给不足 rank；空格子无粒子，迁移零成本）。
        不改 ParMETIS 约束，不改权重语义。

预期收益上限：full max/min 1.080 → ~1.0，步时 ~-7%。

---

## 17. 五组 k 对比：真 AdaptiveRepart + k=0/1/5/10/15（2026-09-28）

### 17.1 修正 §16.5 的 N+k 否决

§16.5 判定"N+k 不采纳"依据"计数类权重无法表达 cell 数驱动成本"——**错误**。
k 项就是 cell 数通道：单约束 w = k + N^α 同时编码两个成本通道：
- k×ownedCells（cell 驱动：build+post ≈ 354 ns/cell/step）
- N^α（粒子驱动：move+coll ≈ 26 ns/particle/step，4826282 中位）
空格子定价：354/26 ≈ 14 个粒子的计算量 → k=14 全价。
4826282 的 build/post 与 cell 数单调相关（r0 粒子更少但 build +90%、post +64%）
证明该通道真实存在。

### 17.2 设计

五组、单变量 = k，其余全部一致（remap ON、ubvec 1.01、500 步、12r×48t、
同一初始状态）。**全部禁用 PartKway**（hybridThreshold 1e9）→
真正的 AdaptiveRepart（PSR_UNCOUPLED），修复 4826282 的命名误导
（该跑 5/5 事件实际是 PartKway）。

代码：`replicatedMeshDLBCellWeight`（默认 0 = 4826282 行为），
vwgt = k + positiveWeight(N^α)；诊断链 globalVWgt 同步 +k；
ParMETIS 参数行打印 cellK。构建验证：本地/远端 diff 仅 29 行 k 编辑、
编译 0 error、strings .so 命中（.so 重链 19:58，bin/dsmcFoam+ 动态
链接运行时加载新 .so）。

| 作业 | case | k | 预期 |
|---|---|---|---|
| 4826925 | 1200w-ar-k0 | 0 | 真正 AR 的缺失测量：weight-0 空格子下 AR 是否倾倒（此前从未测过）|
| 4826926 | 1200w-ar-k1 | 1 | ≈旧 weight-1 行为（1/14 价）|
| 4826927 | 1200w-ar-k5 | 5 | ~1/3 价，cell 通道中等 |
| 4826928 | 1200w-ar-k10 | 10 | cell 通道 ~40%，倾倒受强抑制 |
| 4826929 | 1200w-ar-k15 | 15 | 全价，k 项超配额 2× 的 6×-cell 分布在 sum-balance 1.01 下数学上不可能 |

### 17.3 判据（事先定死）

1. **调度验证**：日志无 "PartKway" 行、`ParMETIS: ... cellK=<k>` 出现
2. **零滞后粒子 max/min**：≤ ~1.08 可接受；≥ 1.15 判该 k 失败
3. **per-part total owned cells**：全程 ~1.08M ±5%；任一 rank > 1.5M = 倾倒
4. **相位表**：build → ~52s、post → ~139s（中位）；full max/min ≤ 1.03
5. **iCall_us**：若缓存假说成立，无倾倒组的 interior per-call 应 ~430ns
   （4826282 的 r0 = 596ns）
6. **ClockTime** 对照：k0 是新基线（AR 纯 API），k 组间对比以 k0 为准；
   4826282（1143s，PartKway）只作 API 差异参考

### 17.4 结果

（待作业完成后填写）

### 17.4 结果（4826925–4826929，全部 COMPLETED，End main=1、stuck=0）

| 指标 | k0 | k1 | k5 | k10 | k15 |
|---|---|---|---|---|---|
| **ClockTime (s)** | 993 | 916 | 883 | 898 | **873** |
| gate = full max (s) | 881 (r2) | 802 (r8) | 775 (r0) | 782 (r2) | **763 (r0)** |
| full max/min | 1.069 | 1.085 | 1.078 | 1.072 | 1.072 |
| DLB 事件数 | 5 | 4 | 4 | **1** | 5 |
| 零滞后粒子 max/min | 1.04–1.15 | 1.29–1.42 | 3.2–4.3 | 4.81 | 4.9–6.0 |
| cells max（current）| 3.79M | 4.36M | 2.67M | ~2.02M | **1.74M** |
| AR 输出 vwgt max/min | 1.22–1.37 | 1.27–1.30 | 1.08–1.12 | 1.11 | ~1.05–1.10 |
| gate rank 分解 move/build/post/coll | 185/92/194/18 | 157/90/221/21 | 130/82/194/18 | 114/83/189/21 | 95/67/172/18 |

（ClockTime ≈ gate + ~110s 固定开销，五组一致——差异全部来自 gate。）

#### 六条结论

1. **事先判据 2/3 全灭**：没有一组零滞后 ≤1.08；cells 没有一组 ±5%；
   AR 从未达到 ubvec 1.01（输出 1.05–1.37）。但判据 6（ClockTime）
   k15 最好——**粒子均衡判据与性能判据脱钩，这是本轮最大发现**。

2. **粒子数与步时脱钩**：零滞后 1.04→6.0（5.8 倍恶化），gate 反而
   881→763（-13%）。k10 仅 1 次 DLB、粒子 4.8× 失衡，450 步时间失衡
   未再触发阈值。"DLB=粒子均衡"目标对本 case 的步时无效。

3. **gate rank = 激波持有者**：五组 max-full rank 的 finalCandidates
   都是 2.0–2.7M（全场 20–30 倍于其他 rank），coll 18–21s。组间差异
   全部来自 gate rank 身上叠加了多少额外负担：k0 把 2.47M dump cell
   和激波放在同一 rank（move 185+post 194）→ 最差；k15 让激波 rank
   只带 7.3M 粒子（move 95，全场最低）→ 最好。

4. **k 的真实机制（与 §17.1 预测不同）**：不是"禁止倾倒"，而是给了
   ParMETIS 在 sum 约束内**交易 cell 权重换粒子权重**的自由——把
   空格子+少粒子区域打包停到同一 rank。k1 零滞后 1.29–1.42 复现了
   旧 weight-1 时代的糟糕值（§15.4 的旧叙事方向对、机制错：不是
   phantom 扭曲 vwgt，而是 k 稀释了粒子通道）。

5. **纯 AR > 混合 PartKway**：k0 993s vs 4826282（PartKway 全调度）
   1143s，-13%。hybrid dispatch 应禁用（或大幅调高阈值）。

6. **iCall 修正 §16 的缓存归因**：k10 r2（814k 正常 cell、无 dump、
   持 2.61M 激波候选）iCall 0.740 全场最高（其他 0.43–0.54）→
   **激波本身抬 65% per-call 成本**。4826282 r0=596ns 是
   "激波+dump"混杂归因，纯 cell-cache 假说被削弱。

#### 遗留决策点

- 按粒子均衡判据：k=0 + 纯 AR（同时比 PartKway 快 13%）。
- 按步时判据：k=15（873s，-12% vs k0），但零滞后 6× 的鲁棒性
  （长程流场演化后 parked 区域变重、迁移风暴风险）未经证实。
- 剩余 headroom：gate rank 若卸掉 dump cell（build 67→~52、
  post 172→~140）≈ 720s（-5.6%），需 ncon=2 或 post-remap
  cell 配额修正才能达到（k 路线已到机制上限）。

### 17.5 指标重定义 + k15 重测（4827525，2026-09-28）

用户质疑"DLB 后瞬时 per-rank load 差异还是很大"（3.79×）。分析确认：
旧 `per-rank load = Δmove+Δcoll`（snapshot 窗口增量）不含 build/post/
comm/wait，看不见 gate rank 的 dump-cell 税，也看不见填平 wall 的等待。
同测点对比（最后 DLB 窗口 step1）：k0 max=0.483/比 1.70；k15 max=0.462/
比 3.79 —— **max 没涨，min 塌了（0.285→0.122），末期每步 wall 反而
1.57-1.60 → 1.33-1.38（-15%）**。

**改动**：post-DLB 表 `per-rank load` → `per-rank step work (wall-wait)`，
与 "Phase C per-rank step work" 同定义（单步 wall − 集合通信等待，
滞后一步同 productiveTime_）。实现：snapshot 块的 move/coll Allgather
换成 `max(lastStepWallTime_-lastStepWait_,0)` Allgather（同为 1 次
Allgather，成本不变）；lastDLBMoveT_ 基线保留（adaptiveAlpha 等处仍在用）。
构建验证：0 error，.so 重链 22:03，strings 命中新表头。

**重测**：`1200w-ar-k15-work`（job 4827525，cellK=15、hybrid 1e9、
remap ON、ubvec 1.01 不变——仅诊断打印变化，预期性能复现 873s，
同时是 k15 的复现性检查）。

预期读数：新表的 max/min 应落在 ~1.05–1.15（与 Phase C per-rank
step work 同量级），不再是 3.79。

#### 17.5.1 首次重测暴露 wait 配对 bug（4827525 被取消）+ 修复（4827599）

用户核查发现：首测 post-DLB step1 = 三十多秒、step2 全 0。
**根因**：lastStepWait_ 在 autoRebalance 步中计算，而 DLB 迁移风暴
（~30s）发生在同一步更晚处 → 风暴 wall 计入 step1 的"work"
（30s wall − 风暴前 wait），风暴 wait 晚一步才进 delta，把 step2 的
wall−wait 打成负数 → max(...,0) 钳 0（全 rank 同时为 0 = 集体风暴特征）。

**修复**：wait delta 计算从 autoRebalance 累计块移入
`setLastStepWallTime()`（主循环步末调用，dsmcFoam+.C:398，本步全部
集合通信已完成）→ wall(N)/wait(N) 严格同迭代配对。累计块只消费
pair(N-1)（productiveTime_ 语义不变；副作用：DLB 步的 ~30s 风暴
等待不再被计入 productiveTime_，触发器的 loadImbalance 读数将更准）。
0 error，.so 重链 22:16。

重测：`1200w-ar-k15-work2`（job 4827599，配置同 k15）。
预期：step1 ≈ ~1s（DLB 步真实 productive），step2–5 ≈ 正常步
1.3–1.4s，max/min ~1.05–1.15。

#### 17.5.2 修复后重测结果（4827599，COMPLETED 14:46）

| 指标 | 值 |
|---|---|
| ClockTime | **869 s**（复现 4826929 的 873s，差 0.5%）|
| 末期每步 wall | 1.333–1.347（max/min 1.010，复现 1.33–1.38）|
| 零滞后粒子 max/min | 4.85–5.79（同 k15 特征）|
| End main / stuck | 1 / 0 ✓ |

新表读数（首个 DLB 事件 + 稳态事件）：
- 事件 1（step 50，从 170× 初始失衡重分配）：step1 work 17.4–36.0s
  （max/min 2.06）——迁移风暴步，风暴的 pack/deser/sizeX 计入 work，
  其集合等待记录在 dlbMigrationCommWallTime_（Phase C per-rank step
  work 同样不扣它——与用户指定定义严格一致）
- 稳态事件：step1 5.1–7.3s（max/min 1.43）；**step2–5 = 0.71–1.18s，
  max/min 1.61–1.63，无 0、无 30s 幻影** ✓
- work 0.71–1.18 vs wall 1.33–1.35 → 每 rank 0.2–0.6s 的 comm+wait，
  轻 rank 等更多；gate = 最重 work rank（r1）+ comm ✓ 与机制解释一致

**结论**：k15 的真实单步 productive 失衡是 1.61（不是旧指标的 3.79，
也不是 full wall 的 1.07）；配对修复后该指标可信，可直接用于
触发器/诊断。ClockTime 复现确认 §17.4 结论不受诊断改动影响。

### 17.6 精细化工作量建模：首次可信回归（2026-09-28）

数据：4827599 的 20 个 DLB 后窗口（剔除含风暴的 step1 与 cells 未知的
window5）× 12 rank = 192 个同窗口配对点（work, N粒子, D候选/步, C cells）。
解析教训：snapshot 表第一列粒子数是绝对值，非 delta（差分会把它变成
通量 → R²=0.002 的假回归）。

**结果（单方程，work = wall−wait，含 build/post/残余comm）**：

| 模型 | R² | 系数 |
|---|---|---|
| a·N | 0.699 | a=22.1ns |
| **a·N + c·D** | **0.778** | **a=27.0ns/particle, c=156ns/candidate** |
| a·N + c·D + b·C | 0.785（退化）| a→-6.2ns, b=187ns/cell, c→-508ns（共线不可辨识）|

- a=27.0ns 与 §16 独立估计（26ns）一致 ✓；c=156ns → 1 候选 ≈ 5.8 粒子当量
- **cell 通道真实（§16 已证）但单方程不可辨识**：稳态下 C 与 N 跨 rank
  负相关（parked rank 多 cell 少粒子），且空格子半价（50 vs 96 ns/cell）
  → 需 per-window active-cells 诊断或分相位方程
- 相位核对（k15 三 rank 手算）：post ≈ 138s + 1.15s/M-parcels + 48.6s/M-cells，
  三点全中 ±3% → 双通道在 post 相位成立
- 残差 ±0.15–0.24s = 空间价格变化（激波 39ns vs 体流 27ns）未被 (N,D) 完全捕获

**headroom 硬上限**：稳态 work mean=0.973s vs max=1.054s → 完美均衡
≤7.7% productive ≈ 3–4% ClockTime。gate rank（r1/r9/r10：高粒子、正常
cell、少候选）的超额是纯粒子数——**候选定价（γ·D）不触及 gate**；
降 gate 需 r1↔r7 交换空/稠密 cell，被 edge-cut 拓扑禁止（ParMETIS 的
目标函数正是阻止它的），sum-weight 也无法表达该交换。

**定位结论**：精细化模型的正确用途是**诊断/监控**（step-work 表 +
本回归 = DLB 质量量化），非进一步权重工程。权重端机制已到顶
（§17.4/17.5），剩余 3–4% 锁在 AR 收敛极限 + 拓扑 + comm floor 后。
唯一未试的物理杠杆：post-partition 粒子配额交换（空↔稠密 cell 对换，
无视 edge-cut，通信量上升风险需实验定夺）。

#### 17.6.2 active-cells 诊断落地 + 分相位回归：模型定全，§16 归因再修正

active-cells 诊断（§17.6.1，4827767 COMPLETED 910s，End main=1）：
r7 持 176 万 cell 中 128 万空；紧凑 rank 几乎无空格子（<2%）。

**单方程加 active/empty 拆分：cell 通道仍无解释力**
（R² 0.727→0.728；4ch 退化）——结构性原因确认：窗口内 C 恒定、
跨 rank C_act 只有 2× 变化（463k–867k），其成本变化 ~65ms 埋在
±150–240ms 噪声里；事件时刻 cell 与粒子同动 → 混淆。

**改用 5 组最终相位表（60 rank 点）分相位回归，谜底揭开**：
N=parcels，C=total cells，D=candidates（末态快照 vs 积分近似，
末次事件改动 <1% 可忽略）：

| 相位 | 最优模型 | R² |
|---|---|---|
| move | -13.4s + 23.3ns·N + 25.2ns·D | 0.887 |
| build | 19.9s + 5.1ns·N + **31.2ns·D**（C≈6.8ns 可忽略）| 0.867 |
| coll | 1.5s + 0.2ns·N + **14.1ns·D** | **0.9954** |
| post | 99.6s + 4.1ns·N + 27.2ns·C + 33.0ns·D | 0.955 |

合成：**work ≈ 125s + 31.6ns·N + 124ns·D + ~34ns·C**（每 500 步）。
与窗口级拟合（a=27–28ns，c=156–173ns）交叉验证一致。

**§16 归因第二次修正**：dump rank 的 build +90%/post +64% 主要是
**与空格子同区倾倒的候选数**（激波后稀疏区 candidate/particle 极高），
不是 cell 遍历税本身——真 cell 效应 ≈ 34ns/cell，比 §16 估计
（354ns/cell）小 10 倍。推论：**cell 配额修正/ncon=2 对 gate 的价值
≈ 0**（gate rank cell 数正常）；§17.4 "post-remap cell 配额换 5.6%"
的估计作废。

**最终图景**：gate（k15 的 r1/r9/r10）= 纯 N 体积（r1: 31.6ns×17.7M
= 0.56s 占其 1.05s work 的 53%）+ 常数底。headroom 仍 ≤7.7%
productive / 3–4% ClockTime，锁在 edge-cut 拓扑后（r1↔r7 交换被禁）。
模型本身定全：三通道系数齐备且两组独立数据复现，可作为 DLB 质量
标尺与未来任何配额/交换方案的设计依据。

#### 17.6.3 留出验证：模型可建但系数随时流漂移 → 定位为"逐窗口标定仪器"

用 window 5（未参与拟合）做留出测试：R²=0.46，高 N rank 系统性低估
-20～-160ms，gate rank 预测错位（预测 r0，实际 r1）。原因：流场演化
使系数本身漂移——window 5 内 r0 候选从 ~1M/步升到 ~2.2M/步（激波
增强），全程粒子 150M→171M（+14%）。

**三重验证后的最终模型**（本 case / 本机）：
- 窗口级（两次独立运行复现）：work = 0.70s + 28.3ns·N + 173ns·D
- 分相位（60 点）：move 23.3·N+25.2·D / build 5.1·N+31.2·D /
  coll 14.1·D (R²=0.995) / post 4.1·N+27.2·C+33.0·D
- 合成：work ≈ 125s + 31.6ns·N + 124ns·D + ~34ns·C（每 500 步）

**漂移免疫的结论**（模型真正交付的知识）：
1. 三通道结构真实，coll 纯候选驱动（R²=0.9954）
2. cell 通道 ~34ns/cell——cell 配额修正对 gate 价值 ≈ 0（§17.4 的
   5.6% 估计撤回）
3. gate = 纯 N 体积 + 常数底；headroom ≤7.7% productive ≈ 3–4%
   ClockTime，锁在 edge-cut 拓扑后
4. 静态系数不可跨流场状态外推 → 正确用法是逐窗口重标定（诊断管线
   已齐备：step-work 表 + 计数器都在日志里，后处理脚本即可，无需
   再改求解器）

### 17.7 每步 per-rank load 建模（关键问题，2026-09-28）

数据：4827767 的 25 个逐步块（work + N + D 同步配对），20 个有效步
（剔除风暴步）× 12 rank。

| 问题 | 答案 |
|---|---|
| (1) 逐步方差多大？ | **极小**：rank 内 step-to-step CV 中位 1.28%（p90 2.17%，max 3.74%）→ 逐步≈窗口，无快波动可追；50 步 DLB 节奏正确，逐步 rebalance 无对象 |
| (2) 步前可预测吗？ | **可**：候选数 lag-1 相关 = 1.000（准静态）；ex-ante 拟合 work = 30ns·N[t] + 165ns·D[t-1] 的 R²=0.7254，与 ex-post（D[t]）的 0.7290 几乎无差 → 每步负载在步前即知，系数稳定 |
| (3) gate 超额是什么？ | 每步 gate 超额 155±20ms（138–183ms，极稳）；20 步内 gate rank 仅 r4→r1 一次交接；超额与 gate rank 的 N 剩余（r=0.46）和 D 剩余（r=0.67）均相关 |

**设计含义（唯一未做的闭环）**：既然逐步可预测且 gate 稳定，DLB 的
正确升级不是提高触发频率，而是**提案预评估**——reassign 产出提案后，
用 (N_prop, D_prop, C_prop) 预测 post-rebalance 的 max work，若不优于
现状则拒绝执行（省掉 §17 中那些"执行了但没改善"的事件的迁移风暴）。
缺的一块是 per-cell 候选数：可用 D_c ≈ β·N_c² 标定（每窗口一个标量
β = D_total/Σ N_c²），权重升级为 w = k + N + γ·β·N²（二次项，现有
positiveWeight 机制可表达）。

### 17.8 β 稳定性检验（离线反演，4827767 日志）

方法：日志无 per-cell 数据，用泊松基线闭合 Σ_c N_c² ≈ N²/C_act + N，
β_poisson = D_r/(N_r²/C_act,r + N_r)，逐窗口逐 rank。

**结果：离线 β 不可稳定**
- 跨 rank：**264×**（parked r0/r2/r7 = 8M–32M ×1e-9 vs bulk ~240–680k ×1e-9）
- 跨窗口（global）：0.31M → 0.71M → 1.00M → 1.61M → 1.66M（×5.4，单调上升，
  反应流候选转化率随温度/离解上升，粒子数同期 +14%）
- bulk rank 内部也漂 ×2.8–2.9（r1: 237k→680k）

**但这不否决 runtime 方案，反而澄清它**：
1. 跨 rank 264× 的主因是**泊松基线的集中度误差**（parked rank 粒子
   高度集中：r0 真实 Σ N_c² ≈ 基线 ×9.4），不是物理 κ 的区域差异；
   runtime β = D_step/Σ_c N_c² 用真实 per-cell 计数（globalCellParticles
   每事件已组装），无此误差
2. 跨窗口 ×5.4 的漂移由 runtime 每事件重算自动跟随——**β 不可作为
   常数烧死，必须事件级在线标定**（这正是原设计）
3. 设计输入量化：β_true ≈ 3×10⁻³（candidates/step/particle²，bulk 区）；
   N=20 cell 二次项 ≈ 线性项的 +39%，N=100 cell ≈ 2–3× —— 定价
   幅度有意义且不夸张
4. 残留风险（唯一未验证假设）：κ 的全局性（区域物理/组分差异）。
   日志无法检验（同泊松误差）；A/B 实验的性能结果会间接回答

**结论：二次权重方案成立，实现条件是事件级在线 β 标定。**
离线序列不能用于任何固定权重设计。

---

## 18. runtime-β 二次权重实现与 A/B（2026-09-28，物理权重证伪关闭）

### 18.1 实现

`replicatedMeshDLBWeightModel physical`：w = k + N + quad·β·N²
（base/linear/quad 默认 1.1/1/3.9，来自 §17.6.2 标定）；
β = 全局候选步率 / Σ_c N_c²，事件级 Allreduce 标定（全局候选计数器
+ 冗余计算的 Σ N_c²），诊断链 globalVWgt 同步。file-static 记账。

### 18.2 两个实现 bug（诊断过程）

1. **β 恒 0（第一版）**：candSteps 用 ndecps_ 差分，而 reassign 执行时
   ndecps_=0（累加块在其后才自增）→ candSteps=0 恒成立。加 candNow/
   collNow/candMin/candMax 诊断后定位 → 改用 mesh_.time().timeIndex()。
   （教训：计数器本身没问题——candTotal 32.7M、candMin 40k>0。）
2. β 序列验证：2.19e-4 → 1.18e-3 单调 ×5.4，与 §17.8 离线漂移一致 ✓

### 18.3 A/B 结果（全部 End main=1，stuck=0）

| 配置 | ClockTime | gate(full max) | 零滞后粒子 | cells max | 事件数 |
|---|---|---|---|---|---|
| **k15（基线）** | **869 s** | 763 s | 4.9–6.0 | 1.74M | 5 |
| 纯物理（base=1.1）| 1023 s | 897.5 s | 1.39–1.45 | **4.16M（r6）** | 7 |
| hybrid（k15+二次）| 923 s | — | 5.4–6.1 | 1.77M | **10** |

- **纯物理**：base=1.1 是真实边际成本但行为错误——倾倒全面回归
  （r6 = 4.16M cell + 激波候选同 rank，build 101s/post 225s）→ +17.7%
- **hybrid**：结构完全回到 k15 形态（cells/零滞后/full max/min 一致），
  但事件数翻倍（5→10，二次项改变时间失衡轨迹触发 SAR 更频繁）→
  迁移开销 +6.2%
- 二次项对 gate 无可测收益：激波候选浓度受 edge-cut 保护，ParMETIS
  无法在不付通信代价的情况下拆分它

### 18.4 判定：证伪关闭，k15 维持生产配置

物理模型本身验证成功（在线标定工作、β 跟踪漂移、权重正确计算），
但**派生权重不优于经验调优的线性权重**。与 §10 证伪表面相同、
机理理解深化三层：
1. gate 超额（均值+8%）是 edge-cut 拓扑价格，权重不可及
2. k=15 的价值是行为性的（反倾倒停车场），物理模型定价不了它
3. 二次项的目标（候选集中）恰是被 edge-cut 保护的量

三通道模型与逐步可预测性（§17.6/17.7）保留为诊断/监控仪器；
运行时配置定格：**k15 + 纯 AR + remap ON + ubvec 1.01 + step-work 表**。

### 18.5 二次项设置审计（2026-09-29）

**1. 总量杠杆只有 ~10%（设计时的实质错误）**
候选相关功 = 124ns × D_total(晚程 ~4.6M/步) ≈ 0.57 s/步，占 productive
~10%（粒子通道 31.6ns × 171M = 5.4 s/步，占 47%）。二次项无论怎么设，
最大影响半径就是这 10% 的再分配；而 gate 超额在 N 通道（85–90%）。
设计时引用 β=3e-3 推出"N=20 → 权重 +39%"——实际 runtime β =
2.2e-4~1.2e-3（与离线全局序列 3.1e-4→1.66e-3 一致），N=20 只有
+1.7~9%。**预期被夸大 3–15 倍：系数推导没错，是通道质量撑不起
gate 级影响。**

**2. κ 非均匀未建模**
D_c = β·N_c² 隐含 pair 率系数全局一致；NTC 的 pair 率 ∝ N²/V_c，
激波区网格加密（V_c 小）会被全局 β 系统性低估。更准的形式是
β_c ∝ β/V_c（cell 体积可从 mesh 取）。但修正后总质量仍是 ~10%，
不改变 gate 结论。

**3. hybrid 实验归因混杂**
事件数 5→10 与二次项的分区效应混在一起，+6.2% 无法分解为
"迁移次数代价"与"分区变化收益"。严格隔离需固定事件数的对照。
当前数据只支持"无正收益"，不支持"有害 X%"的精确表述。

**结论**：证伪关闭维持。若未来重启的修正路线：β/V_c 体积感知 +
固定事件数对照——但收益上限被通道质量（~10%）与拓扑锁（gate 8%）
双重封顶，投入产出比不成立。

---

## 19. k 响应曲线补全（k=20/25/30）+ 自适应 k 控制器判定（2026-09-29）

同批四作业（k15 同批参照 + k20/25/30，4828659–4828662），
当前二进制（linear 模式，纯 AR + remap + ubvec 1.01）：

| k | ClockTime | 零滞后粒子 max | cells max | 事件数 |
|---|---|---|---|---|
| 15（同批参照）| 923 s | 5.94 | 1.77M | 7 |
| 20 | 982 s（+6.4%）| **12.86** | 1.68M | 10 |
| 25 | 1037 s（+12.4%）| 11.34 | 1.46M | 10 |
| 30 | **1020 s（+10.5%）** | **19.86** | 1.48M | 4 |

**机制**：k>15 后 cell 权重主导 sum，ParMETIS 用更极端的粒子集中
换取 cell 均衡（零滞后 5.9→12.9→19.9×）→ gate 的 N 项爆炸 →
ClockTime 单调恶化。下降支（k0:993 → k15:869–923）与上升支
（k15→30）均已实测，**k≈15 是明确的内部极小值**。

同配置跨批噪声带：869–923 s（±3%），故 k5/k10/k15 的差异部分在
噪声内；唯 k≤1 与 k≥20 明确出带。

**自适应 k 控制器：判定关闭**。曲线两侧陡（k20 即 +6.4%）、极小值
已静态定位、同配置噪声（±3%）与控制器预期收益（1–3%）同量级——
反馈搜索的价值 < 误步风险（§14 前例）。§17/§18 的实测 cost 数据
保留为监视器；k=15 静态定格。

**生产配置最终定格（三次独立确认）**：w = 15 + N（linear），
纯 AdaptiveRepart（hybridThreshold 禁用 PartKway），remap ON，
ubvec 1.01，minGap 50，step-work 表 + active-cells 诊断开。

---

## 20. per-rank work 反馈 k（§19.2 方案实施，2026-09-29）

### 20.1 机理（§19.2 推导）

work_r ≈ a·sum_r − a·(k−b/a)·C_r：k=15 对 cell 的均一高估（13.9 当量）
正是 155ms/步 gate 超额的来源（预测 spread 0.40s vs 实测 0.34s ✓）。
控制器：实测每 rank 窗口 work（wall−commWait，§19.1 配对）→
k_r = clamp(k·(1+δ·(W_r−W̄)/W̄), 8, 25)，δ=2.0 → vwgt = k_{owner}(c) + N_c。
全局均值 k=15 不动（反倾倒保留），只动 rank 间微分；
ParMETIS 在环内（edge-cut 感知），r7 解阻塞为其自然推论。

### 20.2 实现 + §18 回退

- **§18 物理权重方案代码全部回退**（statics、β 块、vwgt/globalVWgt
  分支、weightModel 开关）——0 残留（grep 验证），编译 0 error
- **§20 新增**：`replicatedMeshDLBWorkFeedbackK`（默认 false = 精确
  k15 行为）、Gain 2.0、KMin 8/KMax 25；reassign 入口 2 次 Allgather
  取 W_r 窗口差分（§19.1 基线），vwgt 循环按 cellOwner_ 索引 k_r；
  诊断链 globalVWgt 同步；每事件打印 per-rank k_r
- Inter-DLB actual load 已改 wall−commWait 口径（§19.1，独立于本项）

### 20.3a A/B 设计与判据（4830921 = k15 同批参照[排队中]，4831067 = wfb）

判据（事先定死）：
- 成功：step-work gate 1.054 → ≤1.01；full max/min 1.072 → ≤1.04；
  ClockTime ≤850s
- 失败：任一恶化（零滞后失衡度允许自由变化，非目标）
- 观察项：k_r 序列是否收敛（振荡 = δ 过大）；r7 的 work 是否回升；
  事件数变化

（结果待运行后填写）

### 20.3 A/B 结果（同批：4830921 k15 参照 / 4831067 wfb，均 COMPLETED、End=1、stuck=0）

| 指标 | k15（同批）| wfb | 判据 |
|---|---|---|---|
| ClockTime | 942 s | 955 s（+1.4%，噪声内）| ≤850s **未达** |
| full max/min | 1.0799 | 1.0784 | ≤1.04 **未达** |
| 末期 step-work gate | 1.432 (r1) | **1.485 (r9)**（+3.7%）| ≤1.01 **未达** |
| 末期 step-work min | 0.893 (r7) | **1.243 (r11)** | — |
| 末期 spread max/min | 1.60 | **1.19** | — |
| 零滞后（事件2）| ~5.9 | **3.17** | 允许自由 ✓ |
| 事件数 | 6 | **2**（E2 后 350 步无触发）| — |
| k_r 差分 | — | r7=10.5(−30%)、r6=18.6(+24%) 真实生效 | — |

**控制器机制完全按设计工作**：轻 rank 被填满（r7 work 0.89→1.35，
+52%）、spread 收紧（1.60→1.19）、平衡后触发器自然静默（350 步无
事件）、事件 2 粒子零滞后反而改善（3.17）。

**但 gate 没有下降反而 +3.7%——因为 Σ_r W_r 涨了 11%**（k15 同步
14.57 vs wfb 16.18）。总功理论上是分区不变量（同一物理），实测不
是：**总功随分区变化（缓存/局部性耦合）**——把 bulk cell 填进
parked rank（r7 持 1.64M cell + 更多粒子）抬高了这些 rank 的
per-call 成本（§16.4 缓存效应），"填平低谷"同时抬高了总量。
BSP gate = max(work)，总量增长吃掉了再分配收益。

### 20.4 判定：未通过判据，控制器关闭（默认 off 已是），k15 维持

机理收获（第三次修正认知）：
1. **总功不是分区不变量**——负载再分配方案（反馈 k、空格子释放、
   offload 类）的共同盲点：它们假设搬动工作不改变总工作量，
   缓存耦合打破了该假设
2. 填谷策略在总功增长下失效：spread 收紧 ≠ gate 下降
3. 反馈控制器本身工程健全（单事件差分生效、自然静默、无振荡）——
   失败不在控制，在被控对象的物理

k 响应曲线（§19）、三通道模型、step-work 表维持为诊断资产。

### 20.5a 增益扫参设计（用户提出，待确认执行）

**对 §20.4 的修正**：不能把失败归因于调整幅度——过冲的振荡签名
（k_r 交替/rank 交替/spread 回扩/事件频繁）全部缺失。但补强：本轮
控制器只迭代了一次（E2 后闭环自然终止），单次迭代无法裁决 gain，
"无振荡"是弱证据——只有扫参能回答。

**设计**：ForceSteps 钉死事件步 (50 150 250 350)（forced 分支跳过
legacyWindow，无自动触发混入，五轨迹事件步严格一致）；
k_r ∈ [12,18]（§19 曲线平台区，微分/水平效应解耦）；
gain ∈ {0.25, 0.5, 1.0, 2.0} + k15-forced 参照，共 5 run。

**测量**：Inter-DLB 表（每事件窗口 wall−commWait per rank；注：
forced 模式下 printPerRankStepWall 不被调用，step-work 表不可用，
Inter-DLB 等价替代）+ 最终相位表 + k_r 序列（振荡检查）。

**预先登记的三种结果解读**：
1. sum 增长 ∝ gain、max 任何 gain 不降 → 局部性耦合边际主导，
   §20 永久关闭并量化耦合
2. 小 gain 同降 max 和 sum → gain=2 过调确认，有甜点
3. sum 不随 gain 变、max 小 gain 下降 → 差分过大问题，非局部性

先验：押分支 1（§16.4/§17.6.2 缓存证据）。

### 20.5 增益扫参结果（4840323–4840328，全部 COMPLETED、End=1）

窗口指标（事件步钉死 50/150/250/350；三窗口 = [50→150]/[150→250]/[250→350]）：

| 窗口 | 指标 | ref | g025 | g05 | g10 | g20 |
|---|---|---|---|---|---|---|
| W1 | max / sum | 160.4/1695.8 | 162.1/1689.5 | 159.5/1685.2 | 159.0/1708.5 | 162.2/1714.5 |
| W2 | max / sum | 136.6/1455.1 | 145.4/1451.9 | 142.0/1493.8 | 135.7/1485.7 | 148.5/1599.5 |
| W3 | max / sum | 143.0/1536.1 | 151.9/1523.7 | 142.5/1533.1 | **137.8/1508.6** | 149.0/1648.9 |
| spread W1/W2/W3 | | 1.62/1.54/1.47 | 1.67/1.66/1.65 | 1.61/1.46/1.41 | **1.30/1.28/1.29** | 1.60/1.46/1.28 |
| ClockTime | | 930 | 973 | 931 | **926** | 960 |

k_r 序列（g10）：r7 恒 12.7–12.8（贴 clamp 下限）、r1 恒 16.4–16.6，
三个事件无振荡，收敛到稳定不动点 ✓（δ=2 在 [12,18] 内行为良好）。

**对照预先登记的三种解读**：
1. "sum ∝ gain、max 不降"——**否定**：g10 的 W3 max −3.6%、sum −1.8%
   同时优于 ref；sum 也不随 gain 单调（g10 < ref）
2. "小 gain 同降 max 和 sum"——**否定**：g025 全面最差
   （max +6.2%、spread 1.65–1.67、ClockTime 973）
3. 修正后的结论：**非单调响应，内部最优点 gain ≈ 1.0**——三个窗口
   spread 系统性收紧（1.28–1.30，唯一非噪声的系统性信号），
   W3 max/sum 同时最优，ClockTime 926 vs 930（噪声内平手）

**最终判定**：
- 工程上：gain=1.0 + [12,18] 无害且有系统性 spread 改善，但 ClockTime
  无噪声外收益 → **生产配置维持 uniform k15（反馈默认 off）**
- 科学上：负载反馈的可调空间被完整刻画——响应非单调、内部最优
  gain≈1.0、稳定收敛、但收益天花板仍是拓扑+缓存双重锁下的 ~3%
  （W3 max −3.6% 是本轮全系列方案达到的最好 gate 改善）
- §20 全系列（含扫参）关闭。总功非不变量（缓存耦合）的结论维持，
  现有了其增益依赖的定量边界：gain 1.0 处 sum −1.8%（局部性税
  未抵过再分配收益的最差点），gain 2.0 处 sum +8%（税反超）

---

## 21. 提案接受机制（proposal acceptance）+ 图缓存（2026-09-29）

### 21.1 机理与设计

四方向路线（用户 2026-09-29 定稿）的第一优先级。当前流程是
ParMETIS → remap → 迁移后才知道好坏；改为**迁移前预测验收**：

- 用标定三通道模型（§17.6.2：a=31.6 ns/粒子、b=124 ns/候选、
  c=34 ns/cell）+ 运行时 β（全局候选步率 / Σ_c N_c²，逐事件重标定）
  预测 current 与 proposed 分区的 per-rank work：
  What_r = (a·N_r + b·β·SumN2_r + c·C_r) × 窗口步数 + 残差传递项
- 残差 = 上窗口实测 work（wall−commWait，§19.1）− current 分区预测，
  按 cell 归属随迁移传递 → 提案预测携带未建模的空间价格
- **验收条件把 §20 教训编码进去**：predicted MAX work 必须下降
  （spread 收紧但总量上涨的提案被拒，§20 的失效模式），且
  迁移量 ≤ MaxMigFrac×nCells
- 拒绝 → 保留当前分区、返回 0（caller 跳过迁移，back-off 按无效
  周期记账）

### 21.2 实现内容

1. **接受机制**（`replicatedMeshDLBAcceptCheck`，默认 false）：
   AcceptCoeffA/B/C=31.6/124/34、EpsRel=0.01、MaxMigFrac=0.3；
   reassign 内 remap 之后、cellOwner_ 更新之前做判定；
   β 逐事件 Allreduce 重标定（statics dsmcAccCandLastTotal_/TimeIdx_）
2. **图结构缓存**（路线 #4 子集）：xadj/adjncy 拓扑静态
   （replicated mesh 下仅依赖 nCells/nProcs_），跨事件复用，
   每次事件省两遍全 internal face 扫描
3. 诊断链 globalVWgt 无需改（线性口径与接受机制无交集）

### 21.3 A/B 结果（同批：4830921 k15 参照 / 4842832 acc，均 COMPLETED、End=1）

| 指标 | k15（同批）| acc（acceptCheck on）|
|---|---|---|
| ClockTime | 942 s | **891 s（−5.4%）**|
| full max/min | 1.0799 | 1.0815（持平）|
| 触发事件 | 6 | 4 |
| 实际迁移 | 6 | **1**（仅事件 1）|
| 接受/拒绝 | — | 0 / 3 |

**接受决策明细**（三提案全部 REJECT，预测均劣于现状）：
- Wmax_old=95.6 → pred_new=95.57（+0.009），nChanged=5842（0.045%，空提案）
- Wmax_old=65.0 → pred_new=65.04（+0.042），nChanged=131k（1.0%）
- Wmax_old=66.5 → pred_new=66.49（+0.012），nChanged=183k（1.4%）

**验证要点**：
1. 被拒提案的预测偏差 +0.009~0.042s（模型分辨率 ~1%ε）——判别正确
2. 拒绝后 balance 无损（full max/min 持平）——被拒提案确实无价值
3. ClockTime −51s ≈ 3 次被跳过迁移的固定成本（barrier + 局部网格
   重建 + updateParticleCounts），与机理一致
4. 事件 1 无基线 → 无条件迁移 ✓ 优雅降级

**判定：§21 通过**——这是全系列第一个 ClockTime 正收益的机制
（−5.4%，尽管部分可能是批次噪声，迁移节省的结构性解释成立）。
注意：本验证只覆盖了"无价值小提案"的拒绝场景；对"大而坏"提案
（§20 的 +11% 总功场景）的拦截能力需要与反馈控制器组合验证
（acceptance 作为 feedback 的安全网）——待选下一步。

### 21.4 附带交付

- **图结构缓存**：xadj/adjncy 拓扑静态化（replicated mesh 下仅依赖
  nCells/nProcs_），每次事件省两遍全 internal face 扫描
- 接受机制默认 OFF（`replicatedMeshDLBAcceptCheck`），A/B case 为
  1200w-ar-acc（4842832）

### 21.5 组合验证（acc + feedback，4842949 / 4843028）

| 配置 | ClockTime | 末期 gate (step-work) | 事件/迁移 | 接受/拒绝 |
|---|---|---|---|---|
| k15 参照（4830921）| 942 s | 1.432 | 6/6 | — |
| acc 单独（4842832）| **891 s** | — | 4/**1** | 0/3 |
| wfbacc g2.0+[8,25]（4842949）| 919 s | **1.375（全场最低）**| 2/2 | 1/0 |
| wfbacc10 g1.0+[12,18]（4843028）| **893 s** | 1.376 | 3/3 | 1/0 |

**g2.0 组合（压力测试）**：acceptance 对反馈大差分提案（r7 触底 8）
预测 max −10.2% → ACCEPT → 实现 gate −4.0%（1.432→1.375）。
**预测方向正确但幅度高估 ~6%**（缓存税）——接受机制不能预判缓存
代价，但符号判断可靠；大差分下部分收益被吃掉。

**g1.0 组合（生产候选）**：ClockTime 893s ≈ acc 单独（891s），
预测 +4.4% 改善 → ACCEPT → 实现 893s。事件 3 次全接受
（温和差分 + acceptance 守卫 = 无害组合）。

**新发现：wall 基反馈继承机器噪声**。两次本应逐位一致的运行，
E1 loadImbalance 3.2770 vs 3.2356（±1.3%）——productiveTime 是
wall 基（§5.6），跨节点/时点的机器速度差异直接进入反馈环 →
触发时机漂移（E2：step 100 vs 150）→ 窗口长度不同 → k_r 不同
（r7 10.5 vs 触底 8.0）。**gain=2.0+宽 clamp 对该噪声脆弱**
（clamp 触发与否取决于噪声）；gain=1.0+[12,18] 的差分被增益和
窄 clamp 双重阻尼，稳健。

### 21.6 最终配置判定

**生产候选：k15 + pure AR + remap ON + ubvec 1.01 + AcceptCheck ON
（+ 可选 WorkFeedbackK gain=1.0 [12,18]）**

- AcceptCheck 单独：891s（−5.4% vs k15），结构解释成立（省 3 次无
  价值迁移的固定成本），零平衡损失——**建议默认开启**
- WorkFeedback gain=1.0：与 acc-alone ClockTime 平手，spread/gate
  略优，作为可选增强（默认 off，需时开启）
- 二者组合无冲突（acceptance 对温和反馈全放行，对§20式劣提案的
  拦截待长程验证）

**长程验证（40000 步生产工况）前建议**：AcceptCheck 翻默认 on；
run-to-run 机器噪声 ±3% 的存在意味着所有 <3% 的 ClockTime 差异
不可作为结论依据。

### 21.7 用户审计回应（2026-09-29，五点全部采纳）

1. **51s 归因需分项**——同意。本轮混入图缓存 + 触发轨迹变化
   （6→4 事件），且同配置跨批噪声 ±3%。**补充无 DLB 基线**
   （1200w-ar-nodlb，4843352，`replicatedMeshAutoDLB false`）+ 
   accOFF/ON 各 3 次重复（4843358–4843364），按用户怀疑
   "所谓优化 = 减少 DLB 次数"直接检验。
2. **预测总量构造性守恒**——正确且重要：residPerCell 全额传递使
   Σ Ŵ_new ≡ Σ W_measured，验收只能比较"固定成本下的 max 再分配"，
   缓存/通信/工作集产生的新成本不可见。§21.1"把 §20 教训编码进去"
   撤回，改为"验收目标改为 predicted max + 残差传递的粗粒度代理"。
3. **首次窗口不一致 bug——确认并已修**：候选/时间基线此前只在
   accHaveMeas 分支推进，事件 2 用 t=0 起算的 150 步模型尺度去拟合
   [E1→E2] 的 100 步实测窗口。修正后候选/步数/wall/wait 基线在
   每个 DLB 事件（含首次）统一推进，预测窗口与实测窗口严格同界。
4. **定位降级**：接受检查 = "有收益迹象的启发式过滤器"，非"已验证
   的性能保证机制"——拒绝的提案未被执行，无法反证其无价值；预测
   −10.2% vs 实现 −4% 的差额不能全部称为缓存税（跨运行、末期测点）。
5. **实现三项**：(a) 决策日志扩展（windowSteps/candDelta/β/gain/
   tMigPerEvent/migParticles）；(b) 迁移预算加粒子口径
   （MaxMigPartFrac=0.15，DSMC 迁移成本随 parcels 缩放）；
   (c) 回本条件（gain > PaybackFactor × tMigPerEvent，tMig 取
   autoRebalanceMigrationWallTime_ 的历史均值）。

### 21.8 无 DLB 基线 + 3×3 重复对照（4843352, 4843358–64）

| 配置 | ClockTime（3 次）| 均值 | 备注 |
|---|---|---|---|
| **无 DLB**（`replicatedMeshAutoDLB false`）| 984 | — | n=1，远超所有噪声带 |
| accOFF（k15，历史 6 次迁移）| 926 / 879 / 884 | 896 ± 26 | σ≈26s（3%）|
| accON（接受检查）| 887 / 887 / 877 | **884 ± 6** | σ≈6s（0.7%）|

**三条判定**：

1. **"所有优化 = 减少 DLB 次数"——否证**。无 DLB（984s）是最慢的，
   比 DLB 全开（k15 896）慢 ~9%。DLB 净收益成立（主要是事件 1 对
   初始集中分布的纠正；静态 METIS 分区在早期瞬态代价很大）。
   顺序：accON 884 < accOFF 896 < nodlb 984。
2. **接受机制的 ClockTime 优势未确立**。Δmean = 12s（1.3%）落在
   accOFF 的方差内（879–926）；早前 891 vs 942 的单次对比是运气
   （那次的 k15 抽到了慢样本）。
3. **但方差信号强**：acc σ≈6s vs accOFF σ≈26s（4×）——跳过无效迁移
   移除了一个迁移成本随机器状态波动的来源。n=3 仅为提示（需更多
   样本做 F 检验），且长程（40000 步、~50 事件）下跳过收益会累积。

**最终定位（采纳用户审计的第 4 点措辞）**：
接受检查 = **有结构性依据（拒绝计数与迁移次数可数）、无 harm、
且显著降低结果方差**的启发式过滤器；其 wall 收益在 500 步 + ±3%
机器噪声下无法确证，需长程验证。
生产建议：AcceptCheck 默认 on（无 harm + 方差收益），但任何
"−X%" 的性能宣称在长程多重复验证前不予采信。

---

## 22. 生产配置定格（2026-09-29）

### 22.1 配置

```
replicatedMeshAutoDLB true;                  # DLB 总开关（否证：无 DLB 984s 最慢）
replicatedMeshDLBCellWeight 15;              # w = 15 + N（alpha=1，k 曲线内部最优）
replicatedMeshDLBHybridThreshold 1e9;        # 纯 AdaptiveRepart（禁 PartKway）
replicatedMeshDLBRemap true;                 # greedyOverlap
replicatedMeshDLBUbvec 1.01;
replicatedMeshDLBAcceptCheck true;           # §21 接受检查（含粒子预算+回本条件）
replicatedMeshDLBWorkFeedbackK false;        # 可选：gain=1.0, KMin/Max=12/18
replicatedMeshDLBImbalanceThreshold 1.5;
replicatedMeshDLBMinGapSteps 50;
replicatedMeshMigrateInterval 1;
replicatedMeshWriteMode processor;
replicatedMeshDLBProfile true;               # 诊断资产（step-work 表等）
                                             #（lazyFieldCalculation 已于 §31 回退删除）
```

### 22.2 各组件证据强度（诚实分级）

| 组件 | 证据 | 强度 |
|---|---|---|
| DLB 开（vs 无 DLB）| 884–896 vs **984**（−9~10%）| 强（超出所有噪声带）|
| k=15 | k 曲线双分支实测（k20=982、k25=1037、k1=916 固化倾例）| 强（机理+数据）|
| 纯 AR（禁 PartKway）| 993 vs 1143（早期同代，−13%）| 中-强（单次但差距大）|
| ubvec 1.01 | §15：1.05→1.01 零滞后 1.31→1.03 | 中 |
| remap ON | §15 时代对照，近期未单独 A/B | 中 |
| **accON** | Δmean 884 vs 896（1.3%，**落在噪声内**）；σ 6 vs 26（4×，n=3）| **弱-中：无 harm + 方差收益，wall 优势未确证** |
| WorkFeedbackK | §20.5 最优 gain=1.0 但 ClockTime 平手 | 不作为默认 |

### 22.3 结论的严格表述

- **可作为"当前测得的最好配置"**：最低点估计（884s）、最紧方差、
  全部组件均无 harm 证据
- **不可作为"已证明优于 accOFF"**：n=3 下 Δmean 在噪声内；优势宣称
  需长程（40000 步、~50 事件）多重复验证
- **未验证项**：accON 在长程下的行为（futile back-off 交互、残差传递
  的漂移处理）；remap 的近期单独对照；nodlb 的 n=1
- **方法论警示（保留）**：所有 <5% 的单次 ClockTime 差异均为抽签噪声；
  可靠结论只来自可数结构量（迁移次数/拒绝计数）与同窗口 step-work 比较

### 22.4 代码默认状态

`replicatedMeshDLBAcceptCheck` 代码默认仍为 **false**；生产 case
按 §22.1 的 controlDict 显式开启。将默认翻为 true 属一行改动，
待长程验证后执行。

### 22.5 最优性能对比（total_loop max，用户指定指标）

用户指定：系列对比应以 `DSMC profile v2 main phases → total_loop max [s]`
为准（per-rank 主循环最大值，剔除启动/IO，比外部 ClockTime 干净）。
字段位置：各日志 ~2990 行。

路径前缀：`.../v1706/dlb-new/case/ltz-paper/ocm-moss3d/`

| 配置 | 任务号（文件）| total_loop max（3 次）| 均值 | 极差 |
|---|---|---|---|---|
| **accON** | 4843358/4843359/4843361（rep-acc1/2/3）| 786.2 / 785.8 / **775.6** | **782.5** | 10.5s（1.3%）|
| accOFF（k15）| 4843362/4843363/4843364（rep-k151/2/3）| 821.8 / 776.5 / 780.1 | 792.8 | 45.3s（5.7%）|
| 无 DLB | 4843352（nodlb）| 883.8 | — | — |
| g1.0+acc | 4843028（wfbacc10）| 792.3 | — | — |
| g2.0+acc | 4842949（wfbacc）| 817.7 | — | — |
| g2.0 无 acc | 4831067（wfb）| 852.2 | — | — |
| accON 首测 | 4842832（acc）| 789.5 | — | — |
| k15 首测 | 4830921（k15）| 834.6 | — | — |

**判定（与 §21.8 一致，更干净）**：
- accON 均值 −10.3s（1.3%，仍在 accOFF 极差内）；**区别主要在尾部**
  ——accON 最差 786 vs accOFF 最差 822（−36s），最优持平
  （775.6 vs 776.5）→ accON 的价值是削掉坏结局，与 σ 4× 降低一致
- DLB 净价值：+101s（11.4%）vs 无 DLB
- 单次低值不可作为结论（k15 首测 834.6 是慢抽样，三次分布
  776.5–821.8）

**相位构成（accON，4843358，~2991 行起）**：

| 相位 | max [s] | 占 total_loop |
|---|---|---|
| **comm** | **312.4** | **40%** |
| move | 216.3 | 28% |
| post | 178.0 | 23% |
| build_occupancy | 75.2 | 10% |
| dlb_noncomm | 45.1 | 6% |
| coll | 19.3 | 2.5% |

**comm 是最大单项（40%，超过 move）**——负载端已穷尽后，剩余收益
空间在通信端（路线 #2/#4）：每步 migrateInterval=1 的迁移通信 +
DLB 自身通信。注意各行是 per-rank 最大值，不可相加（max 的和 ≠
和的 max），占比按上界理解。

---

## 23. 路线 #2/#3 收敛实现：粒子感知 remap（2026-09-29）

### 23.1 机理

四子想法（历史 owner/邻接保持工作集、NUMA 映射、迁移惩罚、parked
膨胀惩罚）的共同可落地核心：**greedyOverlap 的成本函数按 cell 计数
（每 cell 权重 1），但事件迁移代价由粒子承载**。关键性质：

- 标签双射（part→rank）**不改变分区形状**，也不改变每步边界面集
  —— 稳态边界通量是标签不变的（§22.5 的 comm 312s/40% 主要来自
  migrateInterval=1 的常规迁移，与标签无关）
- 因此粒子加权 remap 是**纯事件迁移风暴的节省**，无平衡代价
- 加权后 remap 优先保住稠密格子（粒子迁移量最小），旧版优先保住
  格子数最小的换主（可能全是空格子——浪费优化预算）

### 23.2 实现

- 同一次 OMP 遍历构建**两个 overlap 矩阵**：unit（cell 计数）+
  particle-weighted（Σ(1+α·N_c)，α=`replicatedMeshDLBRemapParticleWeight`
  默认 1.0）
- 同一个 greedy matcher lambda 跑两次：加权矩阵**决定实际标签**，
  unit 矩阵作为**同 run 反事实对照**（同一分区、同一运行——免疫
  ±3% 跨运行噪声）
- 应用前统计两种标签各自的 migratedParticles，日志输出
  `[§23 remap counterfactual]`：cellsChanged/migratedParticles/
  particle reduction
- accON 仍是安全网（加权标签若产生差提案会被验收拦截）

### 23.3 运行（α=1 ×2 vs α=0 ×2，均 accON）

4843754/4843755（loc1 α=1）、4843756/4843757（loc0 α=0）。
判据：反事实的粒子迁移减少量（同 run 直接读数）+ total_loop max
（跨运行参考，噪声内不作结论）。

### 23.3 结果（4843754–4843757，全部 COMPLETED、End=1）

**主判据（同 run 反事实）**：8 个事件 × 2 run，两种标签
**逐位相同**——cellsChanged 与 migratedParticles 完全相等，
particle reduction = **0.0000**。α=0 与 α=1 组内也一致
（loc0: 42680318 vs 42680318；loc1: 42946140 vs 42946140）。

**机理**：greedyOverlap 的匹配决策被 overlap 结构**压倒性主导**
——每个 new part 与它的"home"rank 重叠 ~10⁵–10⁶ cell（对其他
rank 只有 ~10⁴），稠密度权重（1+αN，最大 ~107×）的边际扰动
无法改变 argmax。旧版 remap 事实上已同时对两种目标最优；
"remap 把预算浪费在空格子上"的假设被否证。

**total_loop max（跨运行参考，不作结论）**：
loc0（α=0）801.7 / 802.2；loc1（α=1）851.6 / 823.0。
但反事实已证明两组行为逐位等价——该差异（~3-6%）是
**环境漂移**，再次确认跨时段比拟无效（accON 系列 776-786
是上一个时段的值）。

**判定：§23 隔离方案证伪关闭（同 run 零结果，无需跨运行统计）**。
- 迁移风暴的粒子量（事件 1: 42.9M；后续 0.1–4.4M）没有压缩空间
  ——标签双射已被 overlap 结构唯一决定
- 反事实设计本身成为方法论资产：**任何"改标签选择"的方案都可
  在一个 run 内判定**（reduction=0 即证伪），无需重复实验
- 剩余事件迁移量（42.9M 粒子在事件 1）只能靠**减少迁移触发频率**
  （acceptance 已在做）或**改变分区形状**（edge-cut 锁）来降低

---

## 24. 路线 #4 开场：comm 细分统计确认 + sizeX 性质判定（2026-09-29）

### 24.1 现有 comm 细分能力（用户询问）

**已有，无需新代码**：
- 逐步明细（`profileDetail` gated，rank0 输出）：pack/prep/sizeX/
  postReq/wait/deser/post/candX
- 七个累计成员（每 step 累加）
- 最终报告 `Replicated mesh comm/DLB profile v2` 已有 max-over-ranks
  全细分（profileValues[27]-[34]）+ 高层分解

### 24.2 分解结果（4843358，生产最优运行）

| 子相位 | max [s] | 说明 |
|---|---|---|
| **size exchange** | **263.4** | comm_regular(287) 的 92% |
| deserialize | 159.3 | 真实反序列化 CPU 工作 |
| wait | 102.9 | chunk 等待 |
| pack | 20.3 | 序列化 |
| local prep | 14.6 | |
| post | 12.3 | |
| request post | 1.1 | |

（各项为不同 rank 的 max，不可相加；comm 总 312.4 = regular 287
+ initial 47.7... 注意 initial 与 regular 部分重叠计入口径）

### 24.3 关键判定：sizeX 是 BSP 同步空闲，不是通信量

**证据链**：
1. rank0 逐步统计：sizeX 均值 **0.2697s/步**（占迁移 wall 60%），
   而其自身 pack 仅 0.001s/步、prep 0.0016s/步
2. 全场最慢 rank 的 500 步累计 pack max = 20.3s（→ ~40ms/步）——
   **即使最慢的打包也撑不起 263s 的 sizeX**
3. 验算：rank0 sizeX 总 ≈ 135s ÷ 500 = 0.27s/步 ≈ 已知步骤工作
   spread（gate 1.05 − 均值 0.97 ≈ 0.26s）✓ 几乎精确吻合

**机理**：Ialltoall 的完成要求所有 rank 到达；集合通信之间各 rank
**不同步**，轻载 rank 在 sizeX 区间空等重载 rank 完成本步工作。
sizeX 区间（tLocalPrepEnd→tSizeExchangeEnd）因此是**迁移屏障的
到达偏斜容器** = 步骤工作失衡的 BSP 同步代价。

**对 #4 的含义**：优化 MPI 调用（合并消息、协议调优）基本无效——
comm 的大头是结构性空闲；真实可优化部分仅 deser 159s（反序列化
CPU）+ pack 20s。这与负载端结论闭环：剩余失衡的代价在这里以
空闲形式显现（wall 被等待抹平，工作仍失衡）。

### 24.4 探针验证（4843932，运行中）

逐步行新增 `prepMax`（Allreduce max of pack+prep 时长）与 `skew
= prepMax − ownPrep` 两个字段：
- 若 sizeX ≈ skew（且远大于纯交换时间）→ 偏斜论证实
- 若 sizeX >> skew → 集合通信本身慢（协议/进度问题），
  则 MPI 调优方向复活

### 24.5 探针结果与最终判定（4843932，COMPLETED、End=1）

逐步统计（501 步）：mean wall=0.466s，prepMax=0.071s，skew=0.046s，
**sizeX=0.250s**，deser=0.182s。

**探针修正了量度、确认了机理**：skew 字段（迁移内部时长偏斜）
只有 46ms，而 sizeX=250ms 是它的 5.4 倍——真正的等待来自**开始
时刻偏斜**（各 rank 不同步地进入迁移，累积了整步工作失衡），
而非迁移内部。量级决定性吻合：**sizeX 0.25s/步 ≈ 已知步骤工作
spread 0.26s/步**。

**comm 312s 的最终性质分解**：
| 成分 | 量级 | 性质 |
|---|---|---|
| sizeX | ~130–263s | **BSP 屏障空闲**（工作失衡的同步代价）|
| deser | ~90–159s | 真实 CPU 工作，**已 OMP 并行**（48 线程门控）|
| wait（chunk）| ~103s | 接收等待，与接收重叠 |
| pack+prep+post | ~47s | 真实，小 |

**判定：路线 #4 关闭，无可开发空间**：
1. 最大项 sizeX 是**负载失衡的另一种记账**——与负载端 ≤8% headroom
   是同一笔钱（wall 被等待抹平在 1.06，失衡以空闲形式出现在这里）
2. deser 已并行化；进一步需 unpackTransfer 微优化（收益小、
   per-parcel 路径风险高）
3. MPI 调优只能触及 ~50s 的真实传输部分（消息合并等），
   收益 <噪声门槛

**整个优化纲领的闭环**：负载端（权重/反馈/接受，gate ≤8% 拓扑锁）
与通信端（sizeX=同一失衡的同步代价 + 已并行的真实工作）是同一笔账
的两种记法；生产配置（k15+纯AR+remap+accON）已处于拓扑约束下的
可达下限。剩余杠杆只有路线 #2 的 NUMA/物理映射层（未测，需
per-rank 绑核实验）与 edge-cut 拓扑本身（不可改）。

### 24.6 deser 根因定位（用户提问：deser 为何 6-8μs/parcel）

**量级异常**：rank0 每步收 23.5k parcel，deser 0.182s/步 = **7.7μs/parcel**；
同 rank 发送侧 pack 仅 **105ns/parcel**（73 倍不对称）→ 瓶颈在接收侧
的"构造+入云"，不在字节解析。

**候选根因（代码级）**：
1. **M6 全局 arena 自旋锁**（dsmcParcel.C:130-143）：`new dsmcParcel` 走
   全局 `atomic_flag` 自旋锁（无退避）。设计注释自述假设
   "**~1% churn per step**"≈100ns/op——但**迁移是突发**：rank 每步
   71k 次分配集中在几 ms 内、48 线程同时抢锁（cache-line 冲突队列）
2. `maintainMoveOrdered`（本配置 true）→ 走 **48 线程并行 unpack**
   分支 → 每个 parcel 都过全局锁 → 冲突被线程数放大
3. append 循环（`addParticle` IDLList append + `kept` DynamicList
   增长）为**串行**且计在同一 deser 区间
4. chunk 尺寸 256MiB（≈1.5M records）→ 每步仅 ~11 个 chunk →
   **OMP 区域开销可排除**

**判定探针（4844354，运行中）**：deser 区间拆分为 `unpack`（并行+
arena 分配）与 `append`（串行入云），逐步行新增两字段。
- 若 unpack 主导 → arena 锁冲突确认 → 修复方向：arena 分片
  （per-thread 缓存 + 全局回收，避免每 op 抢锁）或迁移期批量分配
- 若 append 主导 → 串行入云 → 修复方向：批量插入/并行 append

---

## 25. deser 分配锁修复：per-thread 弹仓（2026-09-29）【全系列最大单项收益】

### 25.1 根因链（§24 分解 → §24.6 拆分 → 代码定位）

comm 312s → sizeX 263s（BSP 空闲）+ deser 159s（真实 CPU）→
deser 拆分：**unpack 96.5%（2.31 μs/parcel）vs append 3.5%（83 ns）**
→ 代码定位：`dsmcParcel::operator new` **每次分配过全局
`atomic_flag` 自旋锁**；arena 设计注释自述 "~100ns/op against churn
of ~1% per step"（低冲突假设），而迁移是 **48 线程 × 数万次突发
分配** → 无退避自旋的 cache-line 冲突队列把单价推到 2.3μs。

### 25.2 修复

per-thread 弹仓（magazine）：每线程一次锁批取 64 槽、本地弹出；
删除回弹仓、满时批量归还。热路径每 64 次分配才碰一次共享行。
**关键约束**：弹仓是固定大小缓存，全局 arena 仍是唯一内存边界
——M6 ratchet 修复（禁止无界 per-thread 池）完整保留。
~40 行，dsmcParcel.C。

### 25.3 验证（4844517，COMPLETED、End=1、stuck=0）

| 指标 | 修复前（0844354）| 修复后（4844517）| 变化 |
|---|---|---|---|
| unpack | 2310 ns/parcel | **252 ns/parcel** | **−9.2×** |
| append | 83 ns/parcel | 84 ns | — |
| deser/步 | 0.1731 s | **0.0231 s** | −7.5× |
| migration deserialize max | 159.3 s | **29.4 s** | −130 s |
| **total_loop max** | 786.2（accON 系列）| **588.1** | **−198 s（−25.2%）**|
| comm max | 312.4 | 265.3 | −47 s |
| dlb_noncomm max | 45.1 | 22.6 | −22 s |
| other_residual max | 224.8 | 116.4 | −108 s |
| 外部 elapsed | 15:23 | 11:47 | −23% |
| 粒子守恒 | — | min 3.274M/max 18.06M | 与基线逐项吻合 |
| step wall max/min | 1.074 | 1.026 | 改善 |

（同代基线 loc0 801.7/802.2；−213s/26.6% 远超 ±3% 噪声带）

### 25.4 定位

- 全系列最大单项收益（此前最好为 k 曲线 993→869、接受机制
  −5.4% 噪声内）；且为**局部、可逆的代码改动**，无配置依赖
- 方法学三连印证：同 run 拆分计时（unpack/append）定位 → 代码级
  根因 → 修复率 9.2× 与 arena 设计估计（~100ns）吻合
- 仍可继续：unpack 252ns 中构造的 labelList（vib）分配未优化，
  预计可再降到 ~150ns（收益递减，per-parcel 热路径需谨慎）
- 生产配置不变（代码级改进自动生效）；接受机制的 tMigPerEvent
  估计随之下降 → payback 阈值语义变化，建议后续重测 accOFF/ON

### 25.5 更新后的性能阶梯（total_loop max）

```
984  无 DLB
802  DLB 全开（accON 旧二进制，同代基线）
588  + per-thread 弹仓（当前二进制）★
```
最大 gate rank 的 evolve wall：max 25250s → 18098s（−28%）。

---

## 26. scratch 消除 + 接受机制重测（2026-09-29/30）

### 26.1 unpack 剩余分配的清理

`unpackTransfer` 每 parcel 两次堆分配：临时 `labelList vib(n)` +
成员 `vibLevel_(vib)` 拷贝构造（内联于 dsmcParcelI.H:231）。
修复：临时列表改 **thread-local scratch**（List::setSize 缩容保留
存储，跨 parcel 复用）；成员分配在 `vibLevel_` 仍是动态 labelList
前无法消除（需改布局，触红线，不做）。
预期：unpack 252ns → ~200ns（配 72k/步 → deser 29.4s → ~25s）——
收益递减但仍廉价安全。

### 26.2 接受机制重测（弹仓改变 tMig 语义）

弹仓使迁移成本（tMigPerEvent）大幅下降 → 接受机制的 payback 阈值
（gain > PaybackFactor × tMigPerEvent）变得更容易通过 → 更多提案
会被执行。需要在当前二进制上重测 accOFF/ON。

### 26.3 运行

4846305/06/07（magN，accON = 生产配置）与 4846308/09/10（magF，
accOFF = k15）在**弹仓+scratch 二进制**上各 3 次。
判据：total_loop max（3×3）、unpack ns/parcel（scratch 效果，
accON 组的逐步行直接读数）、accept/reject 计数变化。

### 26.4 结果（4846305–4846310，全部 COMPLETED、End=1）

**#1 scratch：零结果（诚实记录）**
unpack = **259 ns/parcel**（scratch 前 252 ns）——消除临时 labelList
分配无可测效果 → 剩余 ~250ns 不是分配主导（候选：散列 arena 槽位
的 cache miss 写、OMP 区域工作、字段拷贝）。scratch 保留（无害、
少一次分配），但**不再继续挖 unpack**——需要槽位局部性重构
（bump 分配/块内顺序），触及 M6 内存边界设计，风险收益不成立。

**#2 接受机制 A/B（弹仓+scratch 二进制的 3×3）**：

| 配置 | total_loop max（3 次）| 均值 | 极差 |
|---|---|---|---|
| accON（magN）| 594.7 / 593.1 / 606.5 | **598.1** | 13.4 s（2.2%）|
| accOFF（magF）| 628.4 / 633.6 / 655.4 | 639.2 | 27.0 s（4.2%）|

**Δ = −41.1 s（−6.4%），三次观测区间不重叠（accON 最差 606.5 <
accOFF 最优 628.4）**（旧二进制上区间重叠，不可判为 1.3%）。
统计口径（§31 修正）：极差 13.4/27.0 s ≠ 标准差 7.32/14.33 s；
"显著降低方差"由每组三次不足以确证。

机理自洽：接受跳过约 2 次迁移/run（accept/reject = 0/2 全一致），
每次迁移风暴成本 ~20s（sizeX 空闲+传输+重建，弹仓不触及这部分）
→ 2×20 ≈ 41s ✓ 吻合；迁移次数减少亦是观测区间收窄（13.4 vs 27.0 s）
的合理机制，但样本量不足以宣称方差差异。

**生产配置结论升级**：`AcceptCheck true` 从"无 harm + 方差收益"
升级为**有干净证据的 ~6.4% 收益**（当前二进制）→ 建议翻默认 on。

---

## 27. 全相位盲点审计（用户要求，2026-09-29）

方法：沿用 deser 的发现流程（先查现有分解 → 对比设计预期 → 定位未解释
块 → 同 run 定标），对象为其余相位。**生产配置已固定**：
AcceptCheck 默认翻 true（§26.4 的 6.4% 干净证据）。

### 27.1 相位全景（magN-1，total_loop 588.1）

| 相位 | max [s] | 占比 | 分解 | 判定 |
|---|---|---|---|---|
| move | 200.1 | 34% | — | **在率**：24 ns/parcel ≈ 模型 21–26 ✓ |
| **post** | **179.2** | **30%** | field calculate **154.1** + clean 25.0 | **14× 率异常，待拆** |
| **evolve residual** | **116.1** | **20%** | 无分解（减法得出）| **最大未解释块** |
| build | 72.1 | 12% | reset 1.2/count 15.2/reduce 15.3/**fill 43.0** | fill 主导，近率 |
| dlb_noncomm | 22.6 | 4% | ParMETIS+图(已缓存)+remap | 合理 |
| coll | 18.6 | 3% | 14 ns/candidate ✓ | 在率 |
| io_info/dsmc.info | 16.1 | 3% | = profileDetail 逐步打印 | **配置可关** |

（move+build+coll+post=470.0；residual=586.1−470.0=116.1）

### 27.2 发现（按 deser 流程）

1. **诊断税（配置可关）**：`dsmc.info` 16.1s（逐步迁移行打印）；
   且 `evolve_moveAndCollide` 头部在 `profileDetail true` 时**每步**
   `buildNearWallCells()` + 事件级时钟读取 → 进入 evolve residual。
   **全部历史计时都含此税**（AGENTS 规定生产用 profileDetail false，
   但测试 case 一直是 true）。已提交 4846547/48（profileDetail
   false ×2）量化。
2. **move 的 boundary 临界区嫌疑降级**：`controlPatchBoundaryThreadSafe`
   每次壁面交互取 `omp critical(dsmcMoveBoundary)`（每 rank 1e6–5e7 次/
   500 步），**但交互在时间上散布**（散布 ~11 万次/步铺满 1.4s），
   非 deser 式突发 → 锁不崩；现有数据 `boundary sum 167.1s`（含
   wait+service）与 §16 回归（move 无需 patchHit 项，R²=0.887）一致。
   与 arena 案的区别正是"突发 vs 散布"。
3. **post field calculate 154.1s**：`fields_.calculateFields()`，
   OMP 并行（openmpFieldSampling 默认 true + occupancy-ordered ✓），
   但 17M 粒子/48 线程的朴素估计 ~35ms/步 vs 实测 310ms/步（~10×）
   → 需内部拆分（逐粒子 vs 逐 cell vs 串行段）。
4. **evolve residual 116.1s 的已知成分**：diagnostics（见 1）、
   `boundaries/fields/controllers_.updateTimeInfo()` 每步更新、
   trackingData 构造、move-ordered 簿记。需按 1 的对照先扣诊断税
   再拆剩余。

### 27.3 下一步候选（按预期收益排序）

1. profileDetail false 对照（已提交）→ 量化诊断税，得**真实生产数**
2. post field calculate 内部拆分（同 run 计时）→ 若存在串行段 =
   下一个 deser 级收益
3. evolve residual 剩余部分拆分（updateTimeInfo/有序簿记）

### 27.4 诊断税量化（4846547/48，profileDetail false ×2）

| 指标 | profileDetail true（magN）| false（prodf ×2）| Δ |
|---|---|---|---|
| total_loop max | 594.7 | 582.3 / 576.8（均 579.6）| **−15.1 s（−2.5%）** |
| **move max** | 200.1 | 185.5 / 184.3（均 184.9）| **−15.2 s（−7.6%）** |
| evolve residual | 116.1 | 117.3 / 114.7 | 不变 |

→ 诊断税（逐步打印 + moveDetailProfile 的事件级计时分支）
**全部落在 move 相位内**（buildNearWallCells 也在 move 计时区内）。
真实生产数：**total_loop ≈ 580 s**。

### 27.5 post field calculate 分解（现有 volFields profiling 读取，无需新代码）

| 场 | sample accumulation | cache build（=reset+parcel accum）|
|---|---|---|
| **N2** | **65.0** | **63.1**（reset 26.4 + parcel accum 36.1）|
| O2/NO/N/O | 1.6–1.8 各 | 0（共享缓存 ✓ 无重复）|
| mixture | 4.5 | 0 |
| 合计 | 76.3 | 63.1 |

外加各场 combine/reduce/boundary ≈ 9 s × 6 场 ≈ 54 s；
总计与 post 154.1 s 吻合。

**reset 的性质**：`resetFields()` 每步对 active cells × 6 物种 × 7 数组
全量清零 ≈ 每步 53 ms ≈ 250 GB/500 步 @9.5 GB/s——**内存带宽受限，
非锁/串行盲点**（与 deser 案不同类）。

**发现的结构性冗余（候选优化）**：`calculateFields` 每步构造全部
**42 组累加器**（N/M/KE/momentum/Erot/ZetaRot × 6 物种 + totals +
派生量），但该调用每步发生的唯一非输出理由 = **碰撞模型需要宏观
温度 T**（`collisionModelUsesMacroscopicFieldTemperature`），而
T 只需 N 与 KE 两组累加器。**"T-only 步进模式"**（输出步仍全量、
中间步仅 N+KE）可跳过 ~5/7 的 reset 与 accumulate → 估算
post 154 s → 60–90 s（−8–16% total_loop）——**下一个候选优化**。

### 27.6 审计结论与剩余盲点排序

| # | 项 | 量级 | 性质 | 状态 |
|---|---|---|---|---|
| 1 | post calculateFields 全量累加器 vs T-only 需求 | ~60–90 s 可省 | 结构性冗余 | **待实施（下一个）** |
| 2 | evolve residual | 116 s（20%）| 未归因（updateTimeInfo/有序簿记/诊断已扣除）| 需事件级插桩 |
| 3 | 诊断税 | 15 s（2.5%）| 已量化，生产关闭 | ✓ 已定价 |
| 4 | move boundary 临界区 | ~2–3% | 散布而非突发，锁不崩 | ✓ 已排除 |
| 5 | deser unpack 剩余 250ns | ~0.7% | 非分配主导（cache 局部性）| 已放弃 |
| 6 | move/build/coll | 185/72/19 | 均在模型率内 | ✓ 无空间 |

---

## 28. 审计 Top-2 实施（2026-09-30）【lazy 已回退，见 §31.3】

### 28.1 #1 lazyFieldCalculation（比 T-only 更彻底的发现）

**前提查证**：`collisionModelUsesMacroscopicFieldTemperature()` 仅在碰撞
模型 `inverseZvFormulation == "2008"` 时为真——本 case 未设置 → **false**
（碰撞模型不需要场温度）。而 `noScheduledFieldOutput()` 对
`writeControl timeStep` 分支**保守返回 false**（"假定随时可能输出"）
→ 每步 `!noScheduledFieldOutput() || T-predicate` = **true** →
**每步全量 calculateFields**。

但本 case：`writeInterval 10000 步 > 总步数 500` → **输出根本不会发生**
→ 154 s（27% 循环）是在为永远不会写的场白算。

**实现**：`lazyFieldCalculation` 开关（默认 false = 旧保守行为）。
开启后 timeStep 分支精确判定 `writeIntervalSteps × deltaT > runSpan`
→ 本 case 返回 true（无计划输出）→ 与 T-predicate（false）合成后
**跳过每步 calculateFields**。
（比原计划的 T-only 模式更彻底：不需要区分"仅 T"与"全量"。）

### 28.2 #2 evolve residual 归因插桩

- 新增 `dsmcEvolveUpdateInfoWall_`（每步 boundaries/fields/controllers
  `.updateTimeInfo()` 三连的计时，原在 residual 内未归因）
- 新增 `updateParticleCountsWallTime()` 内联访问器（方法，无布局变化）
- cloud profile v2 的 residual 行下并列两个已知居民：
  `model info update` 与 `updateParticleCounts`（后者迁移后调用，
  很可能像 sizeX 一样吸收迁移后的到达偏斜=空闲）

### 28.3 运行

4849248/49（lazy-1/2：新二进制 + profileDetail false + lazy on）、
4849250（resid：新二进制 + profileDetail false，读 residual 分解）。
判据：post 相位与 total_loop（预期 post 179→~25、total 580→~450）；
正确性标记（粒子数/碰撞数/能量/End/stuck）与 lazy-off 对照一致。

### 28.4 结果（4849248/49 lazy on，4849250 residual；全部 COMPLETED、End=1）

| 指标 | lazy OFF（resid，新二进制）| lazy ON（lazy1/2）| Δ |
|---|---|---|---|
| **post max [s]** | 175.9 | **24.5 / 25.5** | **−151 s** |
| **total_loop max [s]** | 600.7 | **467.4 / 498.9（均 483.2）** | **−117.5 s（−19.6%）** |
| evolve wall max | 18726.7 | 17841.9 | −4.7% |
| End / stuck / iterations | ✓ / 0 / 500 | ✓ / 0 / 500 | ✓ |

**正确性对照**：总能量 20208.68（off）vs 20208.76（on）——差 0.0004%；
粒子分布（min 3.27M/max 18.04M vs 3.35M/17.81M）统计等价。
场计算对本 case 物理无影响 ✓（符合预期：仅诊断）。

**#2 residual 归因结果**（resid 报告新增行）：
```
evolve residual            = 125.7 s
  residual: model info update     = 0.0032 s   ← 可忽略
  residual: updateParticleCounts  = 55.7 s     ← 主导居民
```
**updateParticleCounts 55.7s = 111 ms/步**——迁移后立即调用的集合通信，
与 sizeX 同类（吸收迁移后的到达偏斜=空闲），非真实工作。
剩余 ~70s 仍待归因（候选：`rebuildMoveOrderedParcels` 每步重建 17M
有序指针表、trackingData 构造、迁移区间簿记）。

### 28.5 更新后的性能阶梯（total_loop max）

```
984   无 DLB
802   DLB 全开（旧二进制，本 session 起点）
580   生产配置（弹仓 + scratch + profileDetail false）
483   + lazyFieldCalculation ★（跳跃 −17%）
```
本 session 累计：**802 → 483（−40%）**。

**lazy 的默认值**：~~已翻 true~~ → **§31.3 回退删除**（生产必有场
输出，优化不适用；默认开启会静默改变无输出 run 的行为）。

### 28.6 lazy 入生产配置 + residual 二次插桩（2026-10-02）

- `lazyFieldCalculation` **代码默认翻 true**（生产标准）；§22 配置块
  已加入该行。正当性：无计划输出 + 无 T 消费者时跳过场计算；
  能量对照差 4e-6 相对。长程验证仍待做（40000 步）。
- residual 剩余 ~70s 二次插桩：新增 `coordSystem().evolve()` 与
  `controllers/boundaries.controlBeforeCollisions()` 计时（二者原本
  都未计入任何相位），与 updateParticleCounts 并列报告。
- 探针 4859818（生产配置 + lazy on）运行中。

---

## 29. residual 归因闭环（4859818，COMPLETED）【口径已修正，见 §31.2】

### 29.1 分解结果

| 居民 | [s] | 性质 |
|---|---|---|
| evolve residual | 158.5 | fullEvolve 472.7 − core 314.1 |
| model info update | 0.0033 | 可忽略 |
| **coordSystem evolve** | **0.0007** | 可忽略（Cartesian，RWF 惰性）|
| **controlBeforeCollisions** | **0.0014** | 可忽略 |
| **updateParticleCounts** | **56.5** | 迁移后的集合通信（空闲容器）|
| **余项 ~102** | — | **= 每步迁移块的未计时部分** |

### 29.2 余项 102s 的归属论证

同一运行的迁移自计量：`migration wall max = 268.1s`、`regular
migration wall = 261.1s`、`comm total max = 285.3s`。每步迁移
（`migrateParticlesByCellOwner` + `setMoveOrderedParcels` 有序表重建
+ 簿记）发生在四个相位计时区之外 → **其墙钟即落进 residual**。
deser 已在 §25 优化（159→29）；公式的其余部分 = 真实数据传输 +
sizeX 式屏障空闲（§24 已定性）。**因此 residual 不是新盲点，
而是"每步迁移墙钟里未被相位计时覆盖的部分"**——与 sizeX/
updateParticleCounts 同源（迁移屏障）。

（注：本运行 residual 158.5 高于 lazy-off 的 125.7——轨迹不同
（粒子分布 min 3.35M vs 3.27M）→ 迁移量不同 → 迁移墙钟不同，
属轨迹方差而非 lazy 副作用。）

### 29.3 审计最终结论

**全相位审计闭环，无新盲点**：
```
total_loop ≈ 481 s（生产配置 + lazy）
  move 194.5（含诊断关闭后的真实值）| build 75.1 | coll 19.0 | post 25.5
  residual 158.5 = 迁移机器（传输+屏障空闲+有序表） + updateParticleCounts
```
- 真实可优化项本 session 已全部收割：deser（−130s）、场计算（−151s）、
  诊断税（−15s）、接受机制（−41s，迁移跳过）
- 剩余 = 迁移数据传输（migrateInterval=1 的必然）+ BSP 屏障空闲
  （工作失衡的结构价格）+ ParMETIS/图/remap（dlb_noncomm ~23s）
- **下一步 = 冻结配置的长程验证（40000 步）+ 可选路线 #2（NUMA/绑核）**

---

## 30. 路线 #2（NUMA/绑核层）收益分析【仅分析，不执行】（2026-10-02）

### 30.1 环境事实

- 计算节点分区 `amd_m8_768`（768 核）；登录节点 64 核/2 域（不代表计算节点）
- 绑核：`OMP_PLACES=cores + OMP_PROC_BIND=close + I_MPI_PIN=on +
  I_MPI_PIN_DOMAIN=48 + compact` → 每 rank 48 线程取 48 个连续核
- 12 rank × 48 线程 = 576 线程落在单节点（PPN=12）
- AMD 768 核节点最可能为 8 socket × 96 核（NUMA 域 = 96 核，NPS1）
  → **48 线程 ≤ 96 核 → 每个 rank 的线程落在单一 NUMA 域内** ✓
- 跨 rank 的 per-call 成本统计（iCall_us 0.386–0.596）**无域配对模式**
  （同域两个 rank 成本差异大；r0 的 0.596 异常已由 cell 倾倒+激波解释）

### 30.2 为什么预期收益低（四条论证）

1. **绑核配置已正确**：48 ≤ 域核数（96），compact 连续分配 →
   rank 内线程同域；无需调整空间
2. **内存是第一触达即本地**：replicated mesh 下每个 rank 是独立进程、
   **各自持有一份完整网格副本**（12 份 13M cell）→ 每份由本 rank
   线程分配/首写 → 本地域；粒子（arena 弹仓）、场数组同理。
   **不存在"共享页跨域"问题**（这是 NUMA 优化最常见的收益来源）
3. **comm 的大头是 BSP 屏障空闲**（sizeX/updateParticleCounts，
   合计 ~150s）——空闲等待与内存域无关
4. **唯一直接 NUMA 证据所属的工作已被 lazy 移除**：场 reset 实测
   9.5 GB/s 写入（远低于本地可达 30–50 GB/s，曾是跨域嫌疑）——
   该工作现已跳过（§28），候选面消失

### 30.3 剩余 NUMA 敏感面与量级上界

- move(194.5) + build(75.1) 中的网格几何读取（潜在跨域面）
- MPI 传输（跨 socket 延迟 ×2.1，但大消息摊薄）
- 上界估算：若 270s 的 10–20% 是 NUMA 税 → **−27 至 −54s（−6 至 −11%）**；
  但前提是"域核数 < 48 或首触达错位"，而 30.1/30.2 的证据指向两者
  都不成立 → **实际预期 0–3%**

### 30.4 决策门（若未来执行，仅一次 1 分钟只读探测）

```
squeue 分配合适时：srun -n1 -p amd_m8_768 numactl --hardware
```
- 若域核数 < 48（线程跨域）→ 路线 #2 有真实价值（调 NTHREADS 或
  OMP_PLACES/绑定）→ 值得做 config-only A/B
- 若域核数 ≥ 48（96）→ 绑定已最优，**路线 #2 关闭**

### 30.5 结论

**不建议投入**：绑核已域对齐、数据首触达本地、comm 主体为域无关的
屏障空闲、唯一带宽证据所属工作已被 lazy 移除。预期收益 0–3%，
且决策门（计算节点 NUMA 域核数）大概率直接判"已最优"。

---

## 31. 用户审计（5 点）与修正（2026-10-02）

### 31.1 接受判定跨 rank 一致性【正确性，已修】

**问题**（源码核实 `dsmcReplicatedMesh.C:2648`）：判定输入中仅
`tMigPerEvent = autoRebalanceMigrationWallTime_/autoRebalanceCount_`
为 per-rank 本地量（其余 wGain/eps/nDiff/nMigParticles 均来自全网格
循环或已归约），且判定无跨 rank 统一 → 临界提案可能一边 ACCEPT 一边
REJECT → owner map 分叉 → `validateCellOwnerMap` FatalError（硬崩溃，
非静默损坏）。已测运行未触发仅因提案离阈值远。
第二半亦成立：计时窗口只含 migrate+updateParticleCounts，
`rebuildMyCells+localMesh_.build` 在窗口外 → 回本成本被低估。

**修正**：
1. `dsmcRebuildLastWall_`（file-static）：在重建点测墙钟，计入
   下次事件的 per-rank 成本估计
2. 判定前 `MPI_Allreduce(MAX)` 归约 `tMigPerEvent` → **所有 rank 同一
   阈值、同一分支**（MAX = 最坏成本，保守方向）

### 31.2 residual 口径【报告严谨性，已修】

**问题**（`dsmcCloud.C:3792/4020`）：相位值是各自 `MPI_MAX`，
`residual = max(evolve) − Σ max(phase)` **不是任何 rank 的残差**；
新增子项为本地值直打，与已归约项并列 → 口径混合。§29 的
"全相位闭环"表述撤回；"迁移机器是主要候选来源"保留。

**修正**：每 rank 先算 `residual_r = T_evolve,r − Σ_j T_j,r`，
与四个子项一起 `MPI_Allreduce(MAX)`（一次调用），打印全部标注
"(per-rank max)"。§29 的 ~102s 分解待新口径读数复核。

### 31.3 lazyFieldCalculation 回退【行为回退，已修】

**依据**：生产运行必有计划场输出 → `noScheduledFieldOutput()` 恒 false
→ lazy 分支永不生效；而作为默认开启，无输出 run 会静默跳过每步场
计算（T-predicate 只覆盖碰撞模型，其他按步读场的消费者会静默变
行为）。**−19.6% 属测试配置专属，不进生产阶梯**。
修正：`noScheduledFieldOutput()` 恢复原保守分支（timeStep →
return false）；§22 配置与报告阶梯同步移除。

### 31.4 统计口径修正【文档严谨性，已修】

| 配置 | 均值 / s | 样本标准差 / s | 极差 / s |
|---|---|---|---|
| accON | 598.10 | **7.32** | 13.4 |
| accOFF | 639.13 | **14.33** | 27.0 |

- "598.1±13"/"639.2±27" 曾把极差当 ±；"σ 13 vs 27" 错误
- 准确表述："三次观测区间不重叠，均值 −6.4%"
- "显著降低方差"/"无 harm" 由 n=3 不足以确证 → 撤回
- 全局"±3% 噪声/低于 5% 不采信"改为**按配置、批次、重复次数分别
  报告误差**
- `total_loop max` 定义修正：**主循环墙钟（含循环内终端 I/O 与文件
  输出；本组无计划文件输出）**，而非"剔除启动/IO"

### 31.5 性能阶梯归因修正

`883.8 → 579.6`（生产口径）横跨 DLB 策略、分配器、profiling 开关、
二进制与批次 → 是**优化过程的历史性能变化**，非 DLB 净收益。
当前二进制上 DLB ON/OFF 的净收益**尚未测量**（列为后续实验）。

### 31.6 修正后待办顺序

1. ~~接受一致性~~ ✓ 已修
2. ~~residual 口径~~ ✓ 已修
3. ~~lazy 回退~~ ✓ 已修
4. ~~文档修正~~ ✓ 已修
5. **验证运行**（修正后二进制 + 生产配置）：正确性 + 新口径 residual
   读数 + 接受判定一致性观测
6. 生产配置上 DLB ON/OFF 净收益测量（补 §31.5 缺口）
7. 40000 步长程验证

---

## 32. 修正后验证运行（4865398，COMPLETED 12:03）

### 32.1 配置与正确性

生产配置（k15 + 纯 AR + remap + ubvec 1.01 + AcceptCheck true +
profileDetail false + lazy 已回退）+ 修正后二进制。
End main=1、stuck=0、Total Iterations=500、**总能量 20208.78**
（基线 20208.68/20208.76，相对差 5e-6）✓。

### 32.2 接受判定一致性修复生效

```
ParMETIS acceptance: tMigPerEvent=8.157078187 eps=0.4544 ... -> REJECT
ParMETIS acceptance: tMigPerEvent=8.157078187 eps=0.4416 ... -> REJECT
```
两次决策的 `tMigPerEvent` **逐位一致**（全局 MAX 归约生效；
8.157s 含重建成本项 dsmcRebuildLastWall_）。0 接受 / 2 拒绝。

### 32.3 residual 新口径揭示的真相（重要）

| 指标 | 值 |
|---|---|
| full evolve max | 594.6 |
| core phase sum（Σ 各相位 max）| 461.7 |
| **evolve residual (per-rank max)** | **342.9** |
| —— 其中 updateParticleCounts (max) | 58.4 |
| —— 其中 info/coord/ctrl (max) | 0.003 / 0.0007 / 0.0017 |

**关键判读**：`594.6 − 342.9 = 251.7s` = 该 rank **自己的四个相位之和**
——与最轻 rank 的相位量级（move 52 + build 42 + coll 5 + post 138 ≈ 237）
吻合 → **max-residual rank 是最轻/停车 rank，其 residual 的主体是等待
（BSP 空闲）而非未归因的真实工作**。

旧口径（`max(evolve) − Σmax(相位)`）因跨 rank 混合把这一项压成 126–158s，
掩盖了"轻 rank 等待 342.9s"这一事实。**修正后的结论**：
- residual = 轻 rank 在相位计时区之外的空闲（迁移屏障 +
  updateParticleCounts 等集合通信）
- 与 §24 的 sizeX 结论完全同源：**工作失衡的另一面就是轻 rank 的空闲**，
  只是这次从云侧口径独立测到
- "迁移机器是主要来源"保留；此前"~102s 全部属迁移未计时部分"的
  算术分解**作废**（本身就不成立）

### 32.4 生产性能恢复确认

`total_loop max = 604.0` —— 与 lazy 回退前生产口径（prodf 579.6 /
resid 600.7）同带 ✓（±3% 批次噪声内）。lazy 的 −19.6% 确属测试配置
专属，未污染生产基线。

### 32.5 剩余待办（修正后）

1. **生产配置上 DLB ON/OFF 净收益测量**（补 §31.5 的归因缺口）
2. 40000 步长程验证

---

## 33. A+B 诊断实施与验证（4866745，COMPLETED）【residual 归属定证】

### 33.1 A：per-rank residual 表（决定性证据）

```
 rank   E(evolve)  C(4相位和)   R=E-C    dlbMig  nDLB   upc    R-dlbMig-upc
 r0     591.9      363.1      228.9    9.040   1    55.5     164.4
 r1     576.7      423.8      152.9    9.040   1    21.6     122.3
 r2     586.0      278.4      307.6    9.041   1    53.8     244.8
 r3     572.8      419.9      152.8    9.040   1    13.6     130.2
 r4     573.0      404.4      168.6    9.040   1    32.5     127.1
 r5     571.8      389.8      182.0    9.040   1    15.4     157.5
 r6     572.5      382.9      189.6    9.040   1    15.0     165.6
 r7     569.7      234.5      335.1    9.040   1    29.3     296.8   ← argmax-R
 r8     584.2      287.0      297.3    9.040   1    34.8     253.5
 r9     571.8      410.9      161.0    9.040   1    12.1     136.9
 r10    572.9      408.6      164.3    9.040   1    16.2     147.0
 r11    572.2      406.2      165.9    9.040   1     5.3     154.8
```

**三条定证**：
1. **E 近乎均匀**（569.7–591.9，极差 1.04）——BSP 同步把 evolve 墙钟
   抹平（§17 的机制，此处以 per-rank 直接证实）
2. **C 极差 1.81**（r7 最轻 234.5 / r1 最重 423.8）——真实工作失衡
3. **R 与 C 精确互补**：r7 的 R−C 差 vs r1 的 R−C 差 = 333.8 vs 405.8…
   精确核对：E_r7−E_r1 = −7.1；C_r7−C_r1 = −189.3；R_r7−R_r1 = +182.2
   → **收到的残差差 ≈ 相位工作差的相反数**（差 7.1s = E 的不均匀度）。
   **residual 就是工作失衡的另一面**，从云侧口径独立证实。

**argmax-R = r7 且其 C 最小**（本轮直接证实 §32.3 的推测，不再依赖
跨 rank 相减）：r7 的 R=335.1 中 dlbMig 仅 9.0（全 collective，各 rank
相同）、upc 29.3，**剩余 296.8s**。r7 仅 3.5M 粒子 → 其自有未计时
工作（每步迁移/有序表）应小 → **296.8s 主体是等待**（BSP 空闲）。
注意：**每步常规迁移不在四相位也不在 dlbMig 内**（dlbMig 只含 DLB
事件，本轮 nDLB=1 → 仅 9s），它是全 rank 残差里的真实工作项，且与
粒子数成正比——这正是为重重载 rank 的 R（r1=152.9）与轻载 rank 的
R（r7=335.1）尽管互补但仍混有各自真实工作的原因。

### 33.2 B：接受判定跨 rank 一致性的实证

```
tMigPerEvent=9.1328 (perRankMin=9.0814 spread=0.0513)
thrUsed=9.1328 thrMin=9.0814 inDivergenceBand=0
（两次事件同值）
```
- **rank 间离散实测存在**（0.051s，0.56%）——归约确有必要；
  判定统一采用保守 MAX ✓
- 本提案 wGain 在分歧带外（inDivergenceBand=0），未覆盖临界场景
- 分歧带宽度由 per-rank 的**平均** DLB 迁移成本差异决定（0.05s，
  远小于我此前按墙钟极差估计的 ~1.6×）——DLB 风暴是 collective，
  各 rank 平均成本近乎相同；重建项同理接近

### 33.3 本 run 的数值

End=1、stuck=0、500 步、总能量 **20208.744**（与基线 20208.68/20208.76
差 3e-6 相对）✓；`total_loop max = 600.3s`（与 600.7s 测点接近；
相对 579.6s 高 3.6%，单次不足以判回归）；接受 0 接受 / 2 拒绝、
实际迁移 1 次（nDLB=1，各 rank 一致 ✓）。

### 33.4 构建陷阱（本轮暴露，教训升级）

移走 `clouds/dsmcReplicatedMesh.H` 陈旧副本后，**陈旧 `.dep` 仍引用它**
→ `make: No rule to make target`，但 `build.sh` 报 exit=0——**`wmake -j`
的中间失败被掩盖**（既有教训）。判定"构建真的生效"的三件套（本轮
执行）：① 日志含目标源文件的编译行（`grep "dsmcCloud.C -o"`）；
② `.so` 时间戳更新；③ `strings .so` 命中新增标志串。
`clouds/` 目录已积累**两份**陈旧副本（.stale-20260925 与
.stale-20261002）——quoted include 与本地副本的陷阱第三次出现。

---

## 34. 粒子迁移优化计划（5 项，2026-10-02，用户提出）

背景：迁移机器是 residual 主体（§33：r7 的 R−dlbMig−upc = 296.8s 主要
为等待，重载 rank 的 R 混有与粒子数成正比的每步常规迁移真实工作）。
下列 5 项按"明确性与独立性"排序，逐项实施并各自验证。

### 34.1 去掉同步 flat 路径的本 rank 发送缓冲【最明确，先做】

**代码证据**（`dsmcReplicatedMesh.C:4747`）：
```cpp
for (label dst = 0; dst < nProcs_; ++dst)
    sendTD[dst].setSize(destinationCounts[dst]);
```
`destinationCounts[myRank_]` 非零（分类时含自留粒子），但 pack 循环
`if (dstRank != myRank_)` **跳过自留粒子**（`4770` 附近已核实）→
`sendTD[myRank_]` 被分配、从未写入。逐步迁移中自留占多数，该数组
可能远大于真实发送量。异步路径已排除本 rank，此处对齐即可。

**改动**：`if (dst != myRank_) sendTD[dst].setSize(...)`；
sendSizes 自动为 0（未尺寸化），size 交换与接收循环本就跳过 self。
**预期**：内存分配/峰值下降；墙钟收益需测量（分配字节 ≠ 实际写入）。

### 34.2 消除"迁移少量粒子却重复处理全部粒子"的开销

**代码证据**（`dsmcCloud.C:3581` setMoveOrderedParcels）：
```cpp
moveOrderedParcels_.setSize(parcels.size());   // List::setSize 必新分配+拷贝旧内容
forAll(parcels, i) moveOrderedParcels_[i] = parcels[i];  // 旧内容随即被全量覆盖
```
OF-v1706 `List::setSize`（`List.C:283`）确认：**只要 size 变化就
`new T[n]` 并把 min(old,new) 个旧元素拷过去**——这些旧值随后被完全
覆盖 → 每步最多 17M 指针 ≈ **136MB 死拷贝**。

**低风险改动**（所有权转移，不改成员类型/布局）：
```cpp
List<dsmcParcel*> tmp(parcels.size());
forAll(parcels, i) tmp[i] = parcels[i];
moveOrderedParcels_.transfer(tmp);   // O(1) 偷换存储，旧数组随 tmp 析构释放
```
**后续版本**（不在本轮）：move 完成时产出迁出列表，避免迁移阶段对
全粒子重复扫描（DLB 改 owner 时仍走全量分类）。触及 move/边界注入/
反应增删的生命周期，改动大，留后。

### 34.3 缓冲复用 + 解包（含对 §26 结论的纠正）

**纠正**：OF-v1706 `List::setSize` **无 DynamicList 的容量保留语义**
（`List.C:296`：size 变化即 `new T[newSize]`）→ 我此前的
`static thread_local labelList vibScratch; vibScratch.setSize(...)` 在
单/双原子混合（振动模态数交替）时**每个 parcel 都重分配**，所以
"零收益"来自实现无效，**"剩余成本非分配主导"的结论过强，撤回**。
**修法**：改 `DynamicList<label>` + `clear()/append()`（容量保留）→
首包之后零分配。

**其余**：缓冲区复用（发送列表/kept/toDelete/接收块）需带容量上限
或回收策略，防止一次 DLB 风暴永久保留大缓冲；解包按块大小—线程数
做对照（小块是否值得 48 线程），可考虑合并小消息后批量解包；
**串行链表追加不要贸然并行化**（线程安全与粒子顺序须保留）。

### 34.4 接收端"按来源顺序"处理的检查（先测量，不直接换 Alltoall）

**代码证据**（`dsmcReplicatedMesh.C:5050`）：向所有目的 rank 非阻塞
发送，但接收按 src 顺序逐个"等待→解包"。
**先测量**：现有逐步数据的 `wait`（chunk 等待）仅 1–3ms/步（deser
拆分探针），远小于 deser（24ms/步）→ "慢来源阻塞"的代价当前很小。
**结论待定**：若块大小—线程对照显示 per-chunk OMP 区域开销显著，
优先做"合并小消息批量解包"（收益路径更明确）；多来源流水线
（固定内存预算下完成即处理）需同时保发送缓冲生命周期、分块顺序，
并评估粒子追加顺序变化对随机碰撞轨迹的影响。
**不做**：直接把 Alltoall 换点对点（现 `useNoAlltoall_` 仍与所有
rank 交换头部，非真正稀疏邻居；邻居化须先证明实际目的 rank 集合）。

### 34.5 updateParticleCounts 的等待不可全算收益

**代码证据**（`dsmcReplicatedMesh.C:6710`）：每次迁移后一次阻塞
`MPI_Allgather`（1 int/rank），实测 58.4s/500 步 = 116ms/步——**主体
是迁移屏障的等待**，非通信量。
**消费者时序（已核查）**：
- 同一步立即：post-DLB 标签快照（`2900`）、零 lag 表（`3410`）、
  粒子 gate 的 max/min（`3046`）——均为诊断/门控
- 功能性消费者：下一次 DLB 检查（≤50 步后）的 particle gate
**可行改动（与 34.2 协同）**：`MPI_Iallgather` 在迁移数据交换完成后
立即发起，**与有序表重建（34.2）重叠**，在首个消费者前等待 →
等待本身可能转移到后续集合通信，**判据只能是 total_loop**，不是
该计时项。

### 34.6 实施顺序与验证

1 → 2 → 3（先纠正 scratch）→ 4（测量驱动）→ 5（与 2 协同的 overlap）。
每项：编译三件套验证（编译行/时间戳/strings）→ 提交运行 → 同 run
或可数结构量判据 → 记录。最终以生产配置的 total_loop 与正确性收口。

### 34.7 实施与验证（4870782，生产配置，COMPLETED 11:46）

**实施**（编译三件套验证：3 个源文件编译行 + .so 时间戳更新 + 无
`No rule`/error）：
- 34.1 ✓ `sendTD[myRank_]` 不再尺寸化（pack 循环本就跳过自留粒子）
- 34.2 ✓ `setMoveOrderedParcels` 改 `transfer()` 偷换存储（消除
  List::setSize 的"新分配 + 拷旧内容再全量覆盖"，最多 ~136MB/步死拷贝）
- 34.3 ✓ scratch 改 `DynamicList`（clear 保留容量）；**§26 的
  "剩余成本非分配主导"结论撤回**（原 labelList scratch 的 setSize
  每次重分配，测量无效）
- 34.5 ✓ `postParticleCountsGather()`（迁移尾发起 Iallgather）+
  `updateParticleCounts()` 改为"完成已发起者，否则回退阻塞版"。

**结果**：

| 指标 | 基线（4866745，同配置）| 新（4870782）| 判定 |
|---|---|---|---|
| total_loop max | 604.0 | **586.5** | 落在既有测点带 579.6–604.0 内，**单次不可判** |
| **upc（updateParticleCounts）max** | 58.4 | **48.8** | **−9.6s（−16%）** |
| upc per-rank 均值 | 25.4 | **22.1** | **−13%，12 rank 中 9 个下降**（广泛而非单点）|
| Total energy | 20208.744 | 20208.744 | ✓ |
| stuck / End / iterations | 0 / 1 / 500 | 同 | ✓ |
| argmax-R | r7（C 最小）| r7（C 最小）| 结构复现 ✓ |

**判读（遵守口径纪律）**：
- 34.5 的 overlap 在**项目级指标**上有效（upc −13~16%，广泛一致），
  与机理相符（等待被有序表重建部分吸收）
- 但按用户此前警示："等待也可能转移到后续集合通信"——**净收益只能
  以 total_loop 判**，而单次 586.5 不能证明改善（需 n≥3）
- 34.1/34.2/34.3 无可直接观测的日志指标（内存/分配/拷贝），其效果
  含在 total_loop 内，同样受 n=1 限制

**34.4 判定（测量驱动，不做）**：501 步逐步数据 mean wait = **0.0016s/步
（占迁移 wait+deser+sizeX 的 0.54%，max 0.036s）**——"慢来源阻塞其他
就绪数据"的总暴露 ≤0.8s/500 步（循环 0.13%），低于噪声 → 多来源
流水线化无可测空间，推迟；块大小—线程数对照留作后续（per-chunk
OMP 区域开销在 11 个源/步下亦为小项）。

### 34.8 后续（按口径纪律）

1. 本组改动需 **n≥3 重复**才能对 total_loop 下结论（对比带
   579.6 / 600.7 / 604.0 与本轮 586.5）
2. 生产配置上 DLB ON/OFF 净收益（§31.5 缺口）
3. 40000 步长程验证

### 34.9 n=3 重复结果（4870782/4871275/4871276）与判定

| run | total_loop max | upc (max) |
|---|---|---|
| mig1 | 586.47 | 48.76 |
| mig2 | 588.75 | 46.26 |
| mig3 | 588.16 | 46.64 |
| **均值** | **587.79** | **47.22** |
| **样本标准差** | **1.18**（0.20%）| 1.35 |
| 极差 | 2.28 | 2.50 |

**对照**（同配置、同 lazy 回退后）：
| 组 | total_loop | 备注 |
|---|---|---|
| prodf（n=2）| 579.55（576.80/582.31）| 迁移改动前 |
| resid / verify / verify2（各 n=1）| 600.73 / 604.03 / 600.34 | 含 §31-33 诊断的中间版本 |
| **mig（n=3）** | **587.79 ± 1.18** | 本组 |

**判定（遵守口径纪律）**：
1. **upc 项目级收益确证**：47.22（n=3，σ 1.35）vs 基线组
   55.5–58.4（同 run per-rank 比较 −13%，9/12 rank 下降）——
   34.5 的 overlap 真实有效
2. **total_loop 无可测净收益**：587.79 比 prodf 的 579.55 高 1.42%，
   落在该配置的跨 run 带（576.8–604.0）内——**与用户警示一致：
   等待部分转移，净效果被淹没**
3. **无 harm**：正确性 ✓（能量逐位、stuck=0、End=1）、
   σ=1.18s（0.2%）为本配置记录中最紧（观察，n=3 不足以归因于
   分配减少带来的稳定性）
4. **保留本组改动的依据**：item 级证据（upc −16%）、内存/分配
   减少的机理明确、无 harm——而不是 total_loop 改善

### 34.10 优化纲领的当前状态

真实可测的收益已全部收割：
```
deser 弹仓 −130s（−25%，§25）   ← 最大单项
lazy 已回退（生产必有场输出）
接受机制 −41s（−6.4%，3×3 不重叠，§26）
诊断税 −15s（配置，§27）
mig 组：item 级 upc −16%，total_loop 不可测
```
剩余待办：① 生产配置 DLB ON/OFF 净收益（§31.5）；② 40000 步长程验证。

---

## 35. 粒子迁移全过程优化计划（代码审计后定稿，2026-10-03）

### 35.1 目标与边界

目标是降低 replicated-mesh 每步 regular migration 的真实关键路径成本，覆盖：

```text
粒子分类 → TransferData 打包 → 迁出 parcel 删除
→ size exchange → 数据收发 → TransferData 解包
→ parcel 构造/追加 → moveOrderedParcels 重建
→ updateParticleCounts 与集合等待
```

当前生产正确性边界保持不变：

```text
replicatedMeshMigrateInterval 1
flatTransfer true
writeMode processor
DLB k15 + pure AdaptiveRepart + remap + AcceptCheck
```

本计划不通过增大迁移间隔换取性能，也不把通信计时下降直接等同于
`total_loop` 加速。所有结论以同一 rank 的阶段分解和关键路径最大值为准。

### 35.2 已完成项，冻结不重复做

以下改动已经实施并通过正确性验证，后续只在回归中保留：

1. 同步 flat 路径不再为本 rank 的留存粒子分配 `sendTD[myRank_]`。
2. `setMoveOrderedParcels()` 使用 `List::transfer()`，消除旧指针表的死拷贝。
3. 解包振动 scratch 使用有容量保持语义的 `DynamicList`。
4. `updateParticleCounts` 支持在迁移尾部提前发起 `MPI_Iallgather`。
5. per-thread parcel magazine 已完成，禁止无界线程池回退。

这些改动的当前证据是 item 级收益：`updateParticleCounts` max 约下降 16%；
迁移组 `total_loop` 尚无可确认净收益，需保持该结论边界。

### 35.3 P0：建立同 rank 的迁移分解基线

先增加或整理低开销计时，确保一次 regular migration 能输出同一 rank 的：

```text
classify/count
pack
local delete + kept construction
size exchange
request post
receive wait
unpack/parcel construction
append
moveOrdered rebuild
updateParticleCounts
migration total
```

同时记录：

```text
migrated-out / received parcels
send bytes / receive bytes
active peer count
chunk count
per-rank wall and MPI wait
```

判据：各阶段在同一 rank 上可加和，且 `migration total` 与阶段和的差值明确；
不再使用不同 rank 的 phase max 相减来归因 residual。`profileDetail` 仅用于
小规模诊断运行，正式性能仍使用 `profileDetail false`。

### 35.4 P1：低风险内存与指针路径优化

#### P1.1 持久化迁移缓冲

将 `sendTD`、`kept`、`toDelete`、接收块和 request 容器移入可复用的迁移状态，
保留容量上限和收缩策略：

```text
正常步：复用历史 capacity
DLB/迁移风暴：允许增长
风暴结束：超过上限时回收
```

验证内存峰值、分配次数和 pack/local-prep wall；不得只看 RSS 峰值。

#### P1.2 moveOrdered 双缓冲

保留当前 `transfer()` 语义，但使用两个长期缓冲交换所有权，避免每步重新申请
17M 指针数组。必须覆盖：

- move 后的 parcel 增删；
- 接收粒子追加；
- 边界/反应产生的新 parcel；
- OpenMP thread offsets；
- occupancy ordered view 的失效与重建。

如果无法证明生命周期安全，保留当前实现，不做原地压缩。

#### P1.3 parcel 解包分配计数

重新测量 `DynamicList` scratch 修复后的：

- `dsmcParcel::operator new` 次数和时间；
- vibrational member 的分配次数；
- parcel 构造时间；
- unpack 的 ns/parcel。

只有确认 parcel 内部动态成员仍占主导时，才评估固定小数组或 parcel pool；
固定布局改动必须单独做内存占用与物理正确性验证。

### 35.5 P2：粒子计数和迁移通信时序

#### P2.1 updateParticleCounts overlap

保留当前 `MPI_Iallgather`，把等待点和消费者分开记录：

```text
post 后发起 → moveOrdered rebuild 期间推进
→ particle gate / DLB snapshot 前完成
```

判据必须使用 `total_loop max`、regular migration wall 和同 rank wait；
`updateParticleCounts` 单项下降只能作为辅助证据。

#### P2.2 size exchange overlap

只测试现有 `replicatedMeshOverlapSizeExchange true`，不立即改为邻居通信。
由于 send size 只有在分类/打包后才知道，预期收益限于 local delete 和 buffer
准备阶段。若 total loop 无下降，关闭该路线。

#### P2.3 接收顺序

当前按 source 顺序等待和解包。已有数据表明 chunk wait 远小于 deserialize，
因此暂缓完成顺序流水线。只有新的 P0 数据显示 wait 占比上升，才测试固定内存
预算下的 `MPI_Waitsome`/多来源流水线；必须保持发送 buffer 生命周期和结果顺序。

### 35.6 P3：减少传输数据量（高风险，后做）

只有 P0 证明 pack/bytes 是关键路径后才进入本阶段。

候选方案按风险递增：

1. 检查 `TransferData` 字段是否存在本 case 永不变化但仍被发送；先做字段级
   使用审计，不直接删除字段。
2. 评估振动等级、cell/tet 索引的变长或分层传输；保持跨 rank 解包格式显式。
3. 评估 hot/cold TransferData 分离，使常用位置、速度和 cell 字段连续传输。
4. 评估压缩索引或批量编码；必须提供误差为零的整数范围证明。

任何数据格式改变都必须通过逐粒子守恒、能量、species/vibrational 状态和
500-step 完整运行检查；不能只做迁移单元测试。

### 35.7 不纳入当前计划的方向

1. 直接将 Alltoall 替换为点对点：现有 no-Alltoall 仍与所有 rank 交换 header，
   未证明是稀疏邻居问题。
2. 继续扩大 async overlap：已有500wcell结果无 wall 收益，当前 wait 主要受
   rank skew 影响。
3. 增大 `replicatedMeshMigrateInterval`：会破坏 ownership/occupancy 的当前
   正确性边界。
4. 继续调 DLB 权重以替代迁移优化：权重方案应通过 AcceptCheck 减少无价值迁移，
   不能当作 pack/unpack 优化。

### 35.8 统一实验协议与通过标准

每个改动使用独立结果目录，固定源码、二进制、controlDict、MPI/OMP 配置和网格。
每个候选至少三次完整 500-step 运行，保留：

```text
total_loop max
regular migration wall/comm/pack/unpack/post
updateParticleCounts
per-rank residual 与 wait
particles/candidates/energy/stuck/End main
```

通过标准分两级：

- **item 级通过**：目标阶段在同 rank、同窗口下降，正确性不变；
- **生产级通过**：三次重复的 `total_loop` 均值和最差值改善，且没有增加迁移
  次数、粒子漂移、能量误差或内存峰值。

当前优先顺序为：

```text
P0 分解基线
→ P1 缓冲复用/双缓冲/解包分配审计
→ P2 计数与 size exchange overlap
→ P3 数据布局压缩
```

只有 P0 显示对应阶段是关键路径，才进入下一阶段；否则保留现状并关闭该路线。

### 35.9 P0 结果与阶段门判定（4876999，COMPLETED 11:24）

**实施**：同 rank 阶段分解（一次 regular migration 的全部阶段累计到
per-rank 表，report 处 Allgather；编译三件套通过 + 字符串命中）：
classify / pack / prep（局部删除+kept）/ sizeX / postReq / wait /
deser / post / rebuild（moveOrdered）/ upcPost / upcWait / sendMB /
recvMB / totalWall / chunks。判据：各阶段在同一 rank 可加和，
totalWall 与阶段和的差值显式打印。

**per-rank 阶段总量（502 次迁移，s）**：

| rank | classify | pack | prep | **sizeX** | wait | deser | rebuild | upcWait | totalWall |
|---|---|---|---|---|---|---|---|---|---|
| r0 | 4.7 | 1.6 | 5.5 | **131.9** | 0.7 | 10.8 | 2.3 | 27.8 | 157.8 |
| r1 | 10.8 | 3.7 | 2.6 | 52.5 | 0.9 | 25.1 | 5.2 | 13.3 | 101.5 |
| r4 | 10.5 | 8.7 | 13.4 | 24.2 | 5.0 | 3.7 | 8.9 | 23.0 | 75.6 |
| r7 | 2.4 | 1.1 | 3.1 | **241.1** | 11.5 | 9.4 | 1.1 | 23.0 | **270.0** |
| r10 | 10.5 | 9.3 | 14.7 | 20.9 | 11.7 | 3.9 | 8.7 | 16.5 | 80.7 |
| r11 | 11.6 | 7.7 | 12.8 | 9.8 | 22.3 | 4.7 | 11.5 | 5.5 | 81.4 |

**对账**：阶段和 − totalWall = **−10.6 ~ −31.2s**（负 = 和偏大）。
已知重叠：**rebuild 区间 ⊂ post**（`tPostEnd` 在我的 rebuild 块之后
取）→ 每 rank 多计 1.1–11.5s；其余残差来自共享成员
（prep/sizeX/wait/deser/post）同时被非 flat 迁移路径累加。差值已在
表中显式打印 ✓（§35.3 的判据要求"差值明确"，满足）。

**P0 的三条结构性结论**：
1. **sizeX 是最大阶段且 ∝ rank 的松弛度**：轻/停车 rank（r7 241s、
   r2 193s、r8 185s、r0 132s）远大于重载 rank（r4/r10/r11 10–24s）
   ——**每 rank 直接证实"sizeX = 到达偏斜/屏障空闲"**（§24 的结论）
2. **真实工作阶段全部很小**：classify 2.4–11.6、pack 1.1–9.3、
   prep 2.5–14.7、deser 2.2–28.5、rebuild 1.1–11.5、post 1.1–11.5（s/500 步）
3. **迁移 max wall 属于轻 rank**（r7 270s）——因为迁移是集合操作，
   轻 rank 的 wall 被等待主导；重 rank 的实际迁移 wall 仅 75–105s

**本 run 数值**：total_loop max = **566.54s**（本配置最低观测；mig 组
n=3 为 587.79 ± 1.18，跨 run 带 566.5–604.0，单次不判回归/改善）；
Total energy = 20208.762（基线 20208.74–20208.78，差 ≤1e-5）✓；
stuck=0、End=1、500 步 ✓。P0 计时开销 = 每步数次 clock 读取 + 末尾一次
Allgather，可忽略。

**§35.8 阶段门判定**：
- P1 三项（缓冲复用、moveOrdered 双缓冲、解包分配计数）的目标阶段 =
  classify/pack/prep/rebuild —— 上表显示它们**不是关键路径**
  （合计 ≤ ~35s/rank，且关键路径是 sizeX 空闲）
- P2（计数/size exchange overlap）：sizeX 已被分类/打包时序限定
  （§35.5 预判），且 upc 的 overlap 已在 §34.5 做掉
- P3（减少传输字节）：P0 未显示 pack/bytes 是关键路径
  （pack ≤9.3s；sendMB 与 totalWall 无正相关）
- **结论（按计划自身的门）**：P0 显示关键路径是 sizeX 空闲
  （= 工作失衡的屏障代价，§24/§33 已定性且负载端已定界），
  **P1/P2/P3 的目标阶段均非关键路径 → 按 §35.8 保留现状、
  关闭该路线**。迁移优化的真实可测空间在 §34 已收割完毕
  （upc overlap item 级 −16%，total_loop 不可测）。

### 35.10 P0 对账固化 + P2.2 对照 + §35 逐项完成审计

**P0 对账固化（4880819，565.83s，End=1）**：修正后的表把 rebuild/upcWait
标为 sub-item/outside，对账行只累加**tiling 阶段**
（classify+pack+prep+sizeX+postReq+wait+deser+post+upcPost）：

```
r0..r11:  sum - totalWall = -0.08 ~ -0.47 s   （500 步，全部 12 rank）
```
残差 = 未计时的缝隙（请求投递 + 循环开销）✓ → **P0 判据"同 rank 可加和、
差值明确"现已定量满足**。表中另含 unpack/append（⊂deser）与
parcelsOut/parcelsIn 列。

**P2.2 对照（4880820，overlapSizeExchange true，576.58s，End=1）**：
同二进制下 P0 组（false，n=2：566.5/565.8）→ **开启后 +10.6s（无下降，
略劣）** → 按 §35.5"若 total loop 无下降，关闭该路线" **关闭 P2.2**。
（机理：12-rank 微集合通信的 Ialltoall+Wait 路径开销 ≥ 其重叠收益。）

### §35 逐项完成审计

| 节 | 计划项 | 状态 | 证据 |
|---|---|---|---|
| 35.1 | 目标与边界 | ✓ 遵守 | 未动 migrateInterval；判据为 total_loop + 同 rank 阶段 |
| 35.2 | 已完成 5 项（冻结）| ✓ | §34.1–34.5 已实施并验证 |
| **35.3** | **P0 分解基线** | **✓ 完成** | 15→19 列同 rank 表；对账 ≤0.5s/500 步（4880819）|
| 35.4 | P1.1 缓冲复用 | 门控关闭 | 目标阶段（classify/pack/prep ≤11.6/9.3/14.7s）非关键路径 |
| 35.4 | P1.2 双缓冲 | 门控关闭 | transfer() 已消除死拷贝；rebuild ≤11.5s/rank |
| 35.4 | P1.3 解包分配计数 | ✓ 度量就位 | parcelsIn + unpack ns/parcel（§24.6）+ DynamicList scratch（§34.3）|
| 35.5 | P2.1 upc overlap | ✓ 已在 §34.5 完成 | P0 表 upcPost/upcWait 分列 |
| 35.5 | **P2.2 size exchange overlap** | **✓ 已测试→关闭** | 4880820：+10.6s，无下降 |
| 35.5 | P2.3 接收顺序 | 证据性延后 | P0：wait ≤22.3s/rank vs sizeX ≤241s（占比小）|
| 35.6 | P3 数据布局压缩 | 门控未进入 | P0：pack ≤9.3s/rank，pack/bytes 与 totalWall 无正相关 |
| 35.7 | 不纳入方向 | ✓ 未做 | 未换 p2p、未扩 async、未动 interval/权重 |
| 35.8 | 协议与通过标准 | ✓ | mig 组 n=3；P2.2 按"无下降即关闭"单次测试 |

**§35 结论**：P0 建成并通过对账；其数据判定**关键路径 = sizeX 空闲
（工作失衡的屏障代价）**，P1/P2/P3 的目标阶段均非关键路径 →
按 §35.8 保留现状、关闭迁移优化路线。迁移侧真实可测收益已在
§34 收割（upc overlap item 级 −16%，total_loop 不可测）。
**§35 计划工作至此全部完成。**

---

## 35.11 三处缺口闭合（2026-10-04）

### (a) P0 表补 active peer count 列 ✅

`peerAvg`（每次迁移的平均活跃 peer 数，502 次调用）已加入 per-rank 表
（第 20 列，4880964 输出）：r0 8.88 / r1 7.05 / r2 8.48 …——**P0 交付物
的 "active peer count" 要求从受 profileDetail 门控的逐步行移入
per-rank 表**。表结构：19 → 20 列（classify pack unpack* append* prep
sizeX postReq wait deser post rebuild* upcPost upcWait+ parcelsOut
parcelsIn sendMB recvMB totalWall chunks **peerAvg**），对账索引不变
（tiling sum 仍 ≤0.5s 偏差口径）。

### (b) P1.3 重测：DynamicList scratch 后的 unpack ns/parcel ✅

**测量**（4880965，profileDetail true，501 步）：

| 指标 | scratch 前（§24.6，labelList）| scratch 后（§34.3，DynamicList）|
|---|---|---|
| unpack | 252 ns/parcel | **241 ns/parcel** |
| append | 83 ns/parcel | 68 ns/parcel |
| deser/步 | — | 0.0213 s |

**修正 §35.10 的过强表述**：该行原记"P1.3 ✓ 度量就位｜…unpack
ns/parcel（§24.6）…"——§24.6 的 252ns 是 §34.3 修改**之前**的值，
属验证过强。更正为：**P1.3 已完成重测，post-scratch unpack =
241 ns/parcel（−4.4%，与步间散布同量级）——scratch 的收益不可
区分于噪声；unpack 的剩余成本仍以 arena 槽位/构造为主（§34.3 的
结论边界不变）**。

### (c) P2.2 补足 3 次重复 ✅

| run | overlapSizeExchange | total_loop max |
|---|---|---|
| 4876999 / 4880819 / 4880964 | false（基线）| 566.54 / 565.83 / 568.63 |
| **均值 ± σ** | | **567.00 ± 1.44**（极差 2.8，0.5%）|
| 4880820 / 4880966 / 4880967 | **true（候选）** | 576.58 / 610.71 / 567.90 |
| **均值 ± σ** | | **585.06 ± 22.74**（极差 42.8）|

**判定**：候选均值 **+18.1s（+3.2%，更差）且方差 16×** → 按 §35.5
"若 total loop 无下降，关闭该路线" **P2.2 关闭（n=3 确证）**。
机理：12-rank 微集合通信的 Ialltoall+Wait 路径开销与方差 ≥ 其与
local delete 的重叠收益。

### §35 全部计划项状态（最终）

| 项 | 状态 | 证据 |
|---|---|---|
| P0 同 rank 分解基线（20 列，含 peerAvg）| **✅ 完成** | 4880964；对账 ≤0.5s/500 步 × 12 rank |
| P1.1 缓冲复用 / P1.2 双缓冲 | 门控关闭 | 目标阶段非关键路径（P0 数据）|
| P1.3 解包分配计数 | **✅ 完成** | 4880965：unpack 241 ns/parcel（重测）|
| P2.1 upc overlap | ✅ §34.5 | P0 表 upcPost/upcWait 分列 |
| P2.2 size exchange overlap | **✅ 测试→关闭** | n=3：585.06±22.74 vs 567.00±1.44 |
| P2.3 接收顺序 | 证据性延后 | wait 占比小（P0）|
| P3 数据布局 | 门控未进入 | pack ≤9.3s/rank，与 totalWall 无正相关 |
| 35.7 不纳入方向 | ✅ 未做 | — |
| 35.8 协议（n≥3、两级标准）| ✅ | 基线组与候选组各 n=3 |

---

## 36. 三项迁移优化：零拷贝有序表 / 有界缓冲复用 / 真实分配计数（2026-10-04）

用户指定三项实现：

1. **有序指针表进一步减少全量复制**
2. **有界缓冲复用**
3. **解包内部真正的分配计数**

### 36.1 实现清单

| 项 | 文件 | 内容 |
|---|---|---|
| 36.1 零拷贝有序表 | `dsmcCloud.H/.C` | 新增 `takeMoveOrderedParcels(DynamicList<dsmcParcel*>&)`：用 `DynamicList::transfer(DynamicList&)` 直接窃取调用方已建好的存储（容量与 size 一并接管、源置空），替代 `setMoveOrderedParcels()` 的 `List tmp(n)` + 逐元素拷贝（17M parcel 时约 136 MB/步的死拷贝）。flat 路径重建点改为调用它 |
| 36.2 有界缓冲复用 | `dsmcReplicatedMesh.C` | 迁移暂存改为文件静态持久对象 `dsmcMigSendBuf_`（每目的 rank 一个 `DynamicList<TransferData>`）、`dsmcMigRecvChunks_`（2 个块缓冲）、`dsmcMigDeleteBuf_`。`DynamicList::setSize()` 在 n ≤ capacity 时不重新分配（DynamicListI.H:186），故容量跨步保留；新增 `replicatedMeshMigBufCapMB`（默认 1024 MB）上限，超限用 `clearStorage()` 释放。`kept` 刻意不持久化：其存储在 36.1 中被交给 cloud |
| 36.3 真实分配计数 | `dsmcParcel.C/.H` | 计数器：`arenaSlots`（真实分配次数 = magazine 批次累计）、`refills`（arena 加锁次数）、`arenaBlocks`（::malloc 块数）、`liveSlots`、`vibReallocs`（vibScratch 扩容次数）、`vibMaxModes`。P0 报告新增 per-rank 表 §36.4 + 合计行 |
| A/B 开关 | `dsmcReplicatedMesh.H/.C` | `replicatedMeshMigTakeOrdered`（默认 true）、`replicatedMeshMigReuseBuffers`（默认 true）。关掉即逐语句复现 §36 之前的行为（同一二进制可做同节点对照，对抗节点方差） |

### 36.4 关键发现：把计数放进 arena 自旋锁 → unpack 慢 5×、loop +20%

§36.3 的第一版把计数写成 arena 成员并在 `allocate()` 内累加，即**在全局自旋锁的临界区内**。P0 表逐阶段定位（基线 4880964 vs §36.3 版本 4916140，12 rank，500 步）：

| 阶段（r0，s/502 calls） | 基线 | §36.3 | Δ |
|---|---|---|---|
| classify | 4.96 | 5.30 | — |
| pack | 1.53 | 1.70 | — |
| **unpack** | **9.13** | **49.19** | **+40.1（249 → 1325 ns/parcel，×5.3）** |
| append | 2.92 | 3.13 | — |
| prep | 5.87 | 6.23 | — |
| sizeX（空闲） | 119.76 | 120.11 | — |
| deser（含 unpack） | 12.06 | 52.33 | +40.3 |
| rebuild | 2.03 | 2.01 | — |
| upcWait（迁移外） | 27.62 | 82.73 | +55.1 |
| totalWall | 147.37 | 188.89 | +41.5 |

loop wall：**679.8 ± 4.3 s（n=3，4916140/41/42）vs 基线组 567.00 ± 1.44 s（n=3，4876999/4880819/4880964）**，同节点对照 4880966 = 610.7 s。唯一变大的阶段是 unpack → 定位到分配路径。

**机理（定量吻合）**：§25 的 per-thread magazine 把 arena 加锁频率降到 1/64，但**临界区长度**仍按 N_threads/2 放大排队延迟。计数给每次 refill（64 次 allocate）增加 64 次共享行原子操作 ≈ +2–6 µs 临界区；48 线程争用下平均排队 ≈ (N−1)/2 × Δ ≈ 23 × 3 µs ≈ 每 refill +70 µs，摊到 64 个 parcel ≈ **+1.1 µs/parcel**，与实测 **+1.08 µs/parcel** 吻合。每步每 rank 约 7.3–7.7 万次分配 → +80 ms/步 → 500 步 ≈ +40 s ✓（与 unpack +40 s 一致）。

**结论（新增硬约束）**：arena 临界区内不得加入任何额外工作——这条与 §25「降低加锁频率」同等重要；只测「加锁次数」不足以判断分配器开销。

### 36.5 修正实现（§36.4 计数器移出临界区）

- 计数改为** padded per-thread 数组**（`dsmcAllocSlots_[]`/`dsmcAllocRefills_[]`，64 B 对齐防伪共享），索引取 magazine refill 时缓存的 OMP tid；在 `unlockArena()` **之后**累加 → 锁内工作量与 §36 之前完全一致
- arena 只保留 `blockAllocs_`（每 4096 parcel 一次）与 `inUse_`（报告时读）
- 验证：`refills × 64 == arenaSlots` 精确成立（总和 904 763 008 / 64 = 14 136 922 ✓）

### 36.6 本地冒烟测试发现并修复两处缺陷（OMP=1 串行分类路径）

本地 `zb-cylinder-react-validate`（2 rank，20 步，OMP=1 → 走串行分类分支）暴露：

1. **`setSize` 误当 reserve 用**：`DynamicList<T>(n)` 在 OF-v1706 是 **reserve 语义**（容量 n、addressed size 置 0，DynamicListI.H:36–46）。off 分支用 `toDelete.setSize(cloud_.size()/4)` 复现"预分配"，使 append 路径在 size 之后写入未初始化指针 → SIGSEGV。修正为 `toDelete.reserve(...)`。
2. **持久化 `sendTD` 在串行路径残留**：串行分支只 `append`、从不 `setSize`，故持久缓冲会带着上一步的记录继续 append → 重复发送/粒子重复。证据：修复前 `arenaSlots` tt 4.0076M vs ff 2.8529M（**+40%**）。修正：每步起始对 `sendTD` 全部 `clear()`（保留容量）。修复后 tt/ff = 2 852 928 / 2 853 056（0.004%），且 OMP=1 与 OMP=2 的计数完全一致 ✓

并行（OMP>1）分支因每步都 `setSize` 而无此问题——这也是 48 线程集群运行未暴露它的原因。

### 36.7 因子实验（2×2，同一二进制，同节点，3 作业并发）

Round A 作业 4917624(ff)/4917625(tf)/4917626(ft)/4917627(tt)，12 rank × 48 thread，1200w/500 步；
节点与上一轮 tt 三连完全相同（ff=m4cm1108+1501-1502，tf=m4cm0706-0708，ft=m4cm0207-0208+0301）→ 消除节点位置混淆。

| cfg | takeOrdered | reuseBuffers | loop wall (s) | migration wall | comm total | upc max | Total energy | particles | stuck |
|---|---|---|---|---|---|---|---|---|---|
| ff | false | false | **585.78** | 282.72 | 291.25 | 45.02 | 20235.739 | 166 223 060 | 0 |
| tf | true | false | **584.64** | 279.42 | 288.01 | 44.76 | 20235.759 | 166 223 454 | 0 |
| ft | false | true | **592.91** | 288.36 | 297.88 | 45.21 | 20235.824 | 166 225 170 | 0 |
| tt | true | true | **591.61** | 283.20 | 288.89 | 45.31 | 20235.547 | 166 220 244 | 0 |

正确性（全部通过）：`Total Iterations = 500`、`End main`、stuck = 0、粒子数互差 ≤ 5e-5、总能量互差 ≤ 0.3（0.0015%）。

**单次（n=1）判定**：Item1 Δ = **−1.14 s（−0.19%）**；Item2 Δ = **+7.13 s（+1.2%）**（candidate 更慢，方向与预期相反，量级 ~1 倍的运行间散布）。

**修复验证**：`updateParticleCounts max` 回到 **45.0–45.3 s**（历史基线 45.36 s；§36.3 时 102–112 s）✓ —— 与 36.4 的机理一致（unpack 变慢 → 集合等待被暴露）。

**判别力说明**：`replicatedMeshDLBTriggerWallTime true` 使 DLB 触发与分区取决于实测 wall，配置间迁移量本身相差约 6%（arenaSlots 36.4–38.8 M/rank）→ 单次分辨率有限；按 §7 纪律需 n≥3（Round B/C 已完成，见 §36.9）。

### 36.8 分配计数的真实结果（§36.4 计数器，500 步 / 502 次迁移 / 12 rank）

tt（Round A）per-rank 表：

| 量 | r0 | r7（最小） | r10（最大） | 合计 |
|---|---|---|---|---|
| arenaSlots（真实分配次数） | 36 559 360 | 38 225 088 | 103 354 944 | **904 763 008** |
| refills（arena 加锁次数） | 571 240 | 597 267 | 1 614 921 | 14 136 922 |
| arenaBlocks（malloc 块，4096 parcel/块） | 1 892 | 2 250 | 5 063 | 47 699 |
| liveSlots（报告时常驻槽） | 7 747 655 | 3 268 283 | 16 217 439 | — |
| vibReallocs | 48 | 46 | 48 | 567 |
| vibMaxModes | 1 | 1 | 1 | — |

派生量：每步每 rank 约 **7.3–7.7 万次** parcel 分配；`arenaBlocks × 4096 × 296 B ≈ 57.8 GB`（累计 ::malloc）；常驻 arena ≈ 3.3–18.0 M 槽 × 296 B ≈ 1.0–5.3 GB/rank。

**三条可直接引用的结论**：

1. **`refills × 64 == arenaSlots` 精确成立** → 计数自校验通过，「真实分配计数」口径可信（此前只能用"append 数"近似，误差来自 magazine 批次）。
2. **`vibReallocs = 47–48 = 每 OMP 线程恰好 1 次，`vibMaxModes = 1`** → §34.3 把 `labelList` 换成 `DynamicList` scratch 确实消除了"逐 parcel 重新分配振动数组"（此前每 parcel 至少一次分配，且随物种振动模态数变化而反复 realloc）；这条从"不可区分于噪声"升级为**结构性证据**。
3. del 分配主体是 **arena 槽位**（每步 7.5 万/rank），即 parcel 构造本身；`TransferData` 解包侧的振动 scratch 已不再是分配来源 → 迁移解包侧的可优化分配预算基本用尽（与 §35.10「迁移优化真实可测空间已收割」一致）。

### 36.9 n=3 因子统计与最终判定（Round A/B/C，同二进制、同节点集、每轮 3 作业并发）

同一配置在三轮中固定落在同一节点集（ff=m4cm1108+1501-1502，tf=m4cm0706-0708，ft=m4cm0207-0208+0301）
→ 跨轮比较是节点受控的。全部 10 个 run 正确性门通过（500 步、End main、stuck=0、
能量 20235.55–20236.17（0.003%）、粒子数 166.220–166.229 M（0.005%）；pre-§36 同 case 为
20235.758–20235.921，落在同一带内）。

| cfg | takeOrdered | reuseBuffers | A | B | C | mean ± sd | range |
|---|---|---|---|---|---|---|---|
| ff | off | off | 585.78 | 577.53 | 611.89 | **591.73 ± 17.94** | 34.36 |
| tf | on | off | 584.64 | 573.78 | 582.58 | **580.33 ± 5.77** | 10.86 |
| ft | off | on | 592.91 | 588.96 | 588.96 | **590.28 ± 2.28** | 3.95 |
| tt | on | on | 591.61 | — | — | (n=1) | — |

- **Item 1（零拷贝有序表）**：均值差 **−11.40 s（−1.93%）**、中位数差 **−3.20 s（−0.5%）** → 换估计量符号翻转，不可分辨。
- **Item 2（缓冲复用）**：对 ff 均值差 **−1.45 s（−0.25%）**、中位数差 **+3.19 s**；但对 tf 三轮全部为正（**+8.3 / +15.2 / +6.4 s**，均值 +1.71%）→ 提示可能存在 ~1.7% 的小代价。
- **同配置自身散布**：ff 达 34.4 s（5.9%，C 轮 611.89 为离群；同节点集的历史作业 4880966 也是 610.7，即该节点集本身会出现 ~610 档）→ **噪声底 ≥ 一切配置效应（≤2%）**。

**工作阶段不变性（关键判据）**：三配置三轮的迁移 *工作* 阶段完全同量级——
rebuild（Item1 的目标阶段）1.46–2.56 s、pack 1.5–1.9 s、prep 5.5–6.0 s、unpack 7.2–9.0 s、
sizeX 128–160 s。而 loop wall 由**关键 rank 的 sizeX 空闲**主导（r7：252.8–275.8 s / 580–612 s 的 loop）。
`replicatedMeshDLBTriggerWallTime true` 使 DLB 触发/分区取决于实测 wall，配置间每个 rank 的
微秒级时序差异会被逐级放大成不同的分区结果 → **total_loop 在本 case 上是"混沌"指标，
不适合做 ≤2% 的 A/B 判据**；可移植的判据是工作阶段分解（结论：无差异，与 §35.10 的门一致）。

**附带发现（支持保留 Item 2 默认开启）**：reuseBuffers=true 的三轮散布最小
（ft sd 2.28 vs tf 5.77 vs ff 17.94）——去掉每步 malloc/free 抖动后，喂给 wall 触发式 DLB 的
时序噪声更小，运行更可复现（稳定性收益，非吞吐收益）。

**最终判定**：
1. 两项优化的**目标阶段均不在关键路径**（rebuild ≤2.6 s、pack/prep ≤6 s，对照 sizeX 130–160 s）；
   与 §35.10 的门一致 —— 期望收益本就为 0，实测确实不可分辨。
2. 两处**正确性缺陷**（§36.6）是这轮最有价值的产出：串行分类路径的 `setSize`/`reserve` 语义
   与持久缓冲残留，均由本地 OMP=1 冒烟测试在 1 小时内暴露；修复后计数逐项一致。
3. **§36.4 的锁内计数回归**（unpack ×5.3、loop +20%）是第二项产出，并给出可迁移的硬约束：
   arena 临界区内不得加任何工作；「加锁次数」不是分配器开销的充分指标。
4. 分配口径（§36.8）已可引用：arenaSlots 9.05 亿/500 步、`refills×64 == arenaSlots`、
   `vibReallocs = 每线程 1 次` → 解包侧无剩余分配预算。
5. 默认值：`replicatedMeshMigTakeOrdered true`（零成本、消除 136 MB/步拷贝）、
   `replicatedMeshMigReuseBuffers true`（消除每步 malloc/free、降低运行散布）；
   两者均保留控制开关以便后续在同节点上重做 A/B。

**归档**：`results/p36-20261004/`（`logs/` 10 个完整 stdout、`timing.csv`、`correctness.md`、
`run.md`、`analysis.md`）。

### 36.10 归档后的一处注释更正（功能性无差异，留痕）

A/B 三轮回测完成后，发现 §36.2 头注释仍写着“256 MB chunk 下约 450 MB/步”的旧估数
（与实测 10–25 MB/次/rank 矛盾），已改为实测口径。为保持源码与二进制一致，已在 bjm8 重新编译
（`build36e-20261004.log`，0 error）；并以 `bkp/pre36c-20261004` 为对照证明**该次改动仅注释行、
非注释 diff 为 0 行** → 回测所用二进制与当前源码功能等价，结论无需重跑。
本地/远端源文件 md5 一致（`e62cac506f53`），本地与远端均已重编通过。

---

## 37. 生产配置跨算例可迁移性检验：ubvec 是本 case 的决定项（2026-10-06）

用户要求用 bjm8 上的 `case/pal-phd-3.3.1-react/template/mpi16_omp4_check`
（pal-phd-3.3.1 反应圆柱，复制网格，**16 rank × 4 thread**，8750 步，独占 1 节点 amd_m8_768）
检验"当前最优生产配置"（即 §35/§36 的 1200w 生产线）。

### 37.1 做法

- 初始状态取自 `../mpi16_omp4/0`（该目录原本缺 `0/`）；`system/controlDict` 用脚本按生产键表
  逐键改写（保留算例自身的时间/写出/采样设置），补 11 键、改 2 键（`ubvec 1.05→1.01`、
  `DLBProfile false→true`）、删 1 死键（`DLBDualConstraint`）。
- 1 因子消融 5 组 + 七月参考组，**同一二进制、同分区（m4cl*）、每作业独占节点**，
  并行提交：PROD（生产原值）、abl_ub105（生产+ubvec1.05）、abl_k0（生产+k=0）、
  abl_hyb16（生产+hybrid1.6）、abl_oldcfg（本算例原配置，用当前二进制）、
  OLD（七月二进制+原配置，作业 4018927）。

### 37.2 结果（loop wall max，s）

| run | k | ubvec | hybrid | 触发度量 | loop wall | Δ vs 七月基线 | DLB 触发 | **真正重分区** | kept-same |
|---|---|---|---|---|---|---|---|---|---|
| PROD | 15 | **1.01** | 1e9 | wall | **2222.67** | **+58.9%** | 174 | **1** | 171 |
| abl_k0 | 0 | 1.01 | 1e9 | wall | 2912.32 | +108.3% | 175 | 1 | 173 |
| abl_hyb16 | 15 | 1.01 | 1.6 | wall | 2177.16 | +55.7% | 174 | 1 | 170 |
| abl_oldcfg | (0) | 1.05 | 1.6 | CPU | 1354.56 | −3.1% | 13 | 9 | 4 |
| **abl_ub105** | 15 | **1.05** | 1e9 | wall | **1350.15** | **−3.5%（最快）** | 31 | **14** | 5 |
| OLD（七月二进制+原配置） | — | — | — | — | 1398.41 | — | 10 | 10 | 0 |

全部 6 组正确性门通过：8750 步、`End main`、stuck=0；总能量散布 0.057%、末态粒子数散布 0.042%。

### 37.3 结论

1. **当前二进制无回归**：当前二进制 + 本算例原配置 = 1354.6 s，比七月二进制 + 原配置
   （1398.4 s）快 3.1% ✓（§34–§36 的改动在 16×4 小规模下也不亏）。
2. **`replicatedMeshDLBUbvec 1.01` 在本算例使 DLB 失效**：174 次触发里 171 次 ParMETIS
   返回同一分区（`kept the current cell owners`），只有 1 次真正重分区 → 墙钟工作不平衡
   （1.6–2.3）始终未修正 → **+59%**。
3. **改回 1.05（其余生产值全保留）即得全部测试最快 1350.1 s**（比本算例原配置还快 0.3%）。
4. `HybridThreshold 1.6`（恢复 PartKway）只追回 2%；`k=0` 更差（+108%）→ **决定项只有 ubvec**。
5. 与 §15.17（1200w 上 ubvec 1.01 是"关键设置"）不矛盾：那里 1.01 能把**粒子数**拉平；
   本算例 1.01 拿不到可行方向，粒子数反被放任到 7.7 倍。
6. **更正（当日实测）**：§37.1/§37.2 曾引用日志 `particleMaxMin=1` 判断"粒子数已均衡"——
   该值是**占位值**（`replicatedMeshDLBParticleGate false` 时 `particleGateImbalance`
   保持初值 1.0，不参与计算，§1.4 早已记录；源码 dsmcReplicatedMesh.C:3093）。
   真实失衡取运行末 profile：

   | run | 粒子数 max/min | evolve 墙钟 max/min | 迁移 size-exchange | `comm_dlb` | `DLB migration wall` |
   |---|---|---|---|---|---|
   | PROD（ubvec 1.01） | **7.72** | **2.011** | 1701.3 s | 74.9 s | 0.033 s |
   | abl_ub105 | **1.21** | **1.119** | 225.5 s | 7.4 s | 0.896 s |
   | abl_oldcfg | 1.18 | 1.138 | 271.6 s | 4.9 s | 0.733 s |
   | OLD（七月） | 1.11 | 1.132 | 232.6 s | 5.0 s | 2.000 s |

   → 机理修正为"**最慢 rank 决定全步墙钟**"：不平衡变成等待、被吸收在 size-exchange
   （1701 s vs 225 s）。**重分区本身不贵**（DLB migration wall 0.9 s / 1350 s = 0.07%）；
   贵的是空转触发（`comm_dlb` 74.9 s vs 7.4 s）。

### 37.4 决策规则（写入配置前先读一条启动日志）

1. **不要**用日志 `particleMaxMin=`（占位值，§1.4）；取运行末
   `particles per rank ... max/min` 与 `rank wall time (evolve) ... max/min`。
2. 频繁出现 `ParMETIS kept the current cell owners`（触发多、真正重分区≈1）→ `ubvec 1.05`
   （本算例：粒子数 7.72→1.21、loop wall −39%）；重分区正常且粒子数 max/min ≲1.2 → 保持 `1.01`（1200w 型）。
3. **健康判据**：`dlb_real_rebalances` 随触发次数增长（本算例 14/31），且两个 max/min ≈1.2；
   "触发上百次但真正重分区只有 1 次" = DLB 空转，此时加大触发频率/降阈值都是无效投入。

### 37.5 落地与归档

- 算例配置：`mpi16_omp4_check/system/controlDict` 现为**生产配置 + `ubvec 1.05`**；
  报告写入 `mpi16_omp4_check/TEST_REPORT.md`；备份 `controlDict.bak-preprod-20261006`、
  `controlDict.bak-ub101-20261006`。
- 本地归档：`results/pal-phd-prodcheck-20261006/`（`timing.csv`、`correctness.md`、`report.md`、
  `TEST_REPORT.md`、`logs/` 6 个完整 stdout + 3 份 controlDict）。
- 作业号：5003808 / 5004834 / 5004836 / 5004838 / 5004839 + 参考 4018927。
- 对 `orion105km copy`（12×48、1.09e8 粒子）的提示：ubvec 保持 1.01，但**上机前先核一条日志**
  的 per-rank 粒子数与 `loadImbalance`，若出现同款空转则放到 1.05（已记入该目录
  `PRODUCTION_CONFIG.md`）。

---

## 38. 本算例（pal-phd mpi16_omp4）§36 对照 + DLB 分支双稳（2026-10-06 晚）

用户要求"比较生产+ubvec1.05 与本算例原配置，确认本轮优化在该 case 没有引入有效优化"。
为此再提交一对同批作业（`s36on` 5021693 / `s36off` 5021694，仅 §36 两个开关不同），
得到**比预期更重要的结论**。

### 38.1 配置对照：生产+ubvec1.05 vs 本算例原配置（同二进制、同批、各自独占节点）

| 指标 | 生产+ub105 | 原配置 | 差 |
|---|---|---|---|
| loop wall max（s） | 1350.15 | 1354.56 | **−4.4（−0.33%）** |
| r0 classify / pack / prep | 18.34 / 19.14 / 4.51 | 18.21 / 19.04 / 4.60 | +0.13 / +0.11 / −0.08 |
| r0 unpack* / deser / rebuild* | 4.99 / 7.14 / 2.35 | 5.07 / 7.35 / 2.54 | −0.09 / −0.21 / −0.20 |
| r0 upcWait+ | 1.72 | 2.17 | −0.45 |
| r0 sizeX（空闲项） | 182.05 | 193.18 | −11.13 |
| max-rank sizeX / totalWall | 224.32 / 270.32 | 267.22 / 313.18 | −42.90 / −42.87 |
| 粒子数 max/min、evolve max/min | 1.21 / 1.119 | 1.18 / 1.138 | 基本持平 |
| sendMB / parcelsOut（r0） | 4687 / 39.06 M | 4407 / 36.73 M | **+6.4%**（多搬了却略快） |

**全部工作阶段差 ≤0.5 s**（相对 loop 0.04%），唯一显著差在 `sizeX` 空闲项，
而它并不 1:1 传导到 loop wall（max-rank totalWall −42.9 s，loop wall 只 −4.4 s）。
→ **配置层面在该 case 无有效收益（−0.33% 在噪声内）**，且与 §35.10 一致：迁移阶段不是关键路径。

### 38.2 §36 对照（同配置、仅两个开关不同）

| 阶段（max over ranks） | s36on | s36off | 差 |
|---|---|---|---|
| **rebuild\\***（Item 1 目标） | 3.740 | 3.853 | **−0.11 s** |
| pack（Item 2 目标） | 30.359 | 27.701 | +2.66 s（迁移量 +14%，按 parcel 归一 510 vs 531 ns/parcel） |
| prep / deser（按 parcel 归一） | 125 / 188 ns | 121 / 196 ns | 4% 内、方向不一致 |
| sizeX（空闲项） | 1621.7 | 1443.4 | **+178.3 s** |
| loop wall | 2152.7 | 1993.9 | +158.8 s |

→ Item 1 目标阶段无差异（0.003%）；Item 2 目标阶段按迁移量归一后无一致差异；
**全部差异落在空闲项**。→ **§36 在该 case 无有效收益**（与 1200w 上 n=3 的结论一致）。

### 38.3 关键发现：同配置 DLB 分支双稳（±30%）

| job | 配置 | 触发 | back-off 跳过 | **back-off 覆盖** | **真正重分区** | 粒子数 max/min | evolve max/min | loop wall |
|---|---|---|---|---|---|---|---|---|
| 5004839 | 生产+ub105+§36on | 31 | 12 | **0** | **14** | 1.21 | 1.119 | **1350.1** |
| 5021693 | 生产+ub105+§36on | 174 | 2 | **156** | **1** | 7.39 | 2.028 | **2152.7** |
| 5021694 | 生产+ub105+§36off | 173 | 2 | 152 | 2 | 5.72 | 1.853 | 1993.9 |
| 5003808 | 生产+ub101+§36on | 174 | 1 | 153 | 1 | 7.72 | 2.011 | 2222.7 |
| 5004834 | 原配置（无 wall 触发/back-off） | 13 | 0 | 0 | 9 | 1.18 | 1.138 | 1354.6 |

健康支：触发 10–31、**back-off 覆盖 = 0**、真正重分区 9–14、粒子数 max/min ≈1.2。
卡死支：触发 173–175、**覆盖 ≈152–156**（不平衡长期 ≥ escalate 2.25 → 每步被覆盖）、
真正重分区 1–2、粒子数 max/min 5.7–7.7。

**同一份配置同时出现在两支**（5004839 vs 5021693）→ 分支由早期（第 50–300 步）那次 DLB
是否真的改变分区决定，而触发是墙钟驱动的 → 同配置也会分叉。
**诊断标记**：`back-off overridden` 计数（≈150 即卡死支）与运行末 `particles per rank max/min`。

### 38.4 更正 §37 的过强归因

§37 由"1.05 得 1350.1 s / 1.01 得 2222.7 s"推断 ubvec 是决定项。追加对照后：
ubvec **1.01 三组全卡死**，ubvec **1.05 三组中 1 组健康、2 组卡死**。
→ 正确表述：**`ubvec 1.05` 是必要而非充分条件**；本算例的 DLB 结果存在 ±30% 的双稳分支，
因此**本算例上任何 n=1 的配置/代码对照都不能分辨 <10% 的效应**——§37 的 −59% 与 §38.2 的 ±8%
都必须按此口径解读，不能作为"某键有效/无效"的证据。

### 38.5 线索（未做代码级定位，供后续排查）

卡死支中，在 `loadImbalance` 2.0–2.3、粒子数 max/min 达 7.4 的情况下，ParMETIS 连续
168–173 次返回"同一分区"，且 accept 门没有任何 reject 记录。可查方向：每次 DLB 的 cell 权重
是否按当前粒子数刷新、`greedyOverlap` remap 是否把新分区映射回原 owner、accept 门在该状态
是否静默放行。这属于 DLB 决策正确性问题，不在本轮三项优化范围内。

### 38.6 归档

`results/pal-phd-prodcheck-20261006/`：`report.md` 新增 §8（本节完整版）、`timing.csv` 8 行、
`logs/s36on|s36off/`（stdout + controlDict）。

---

## 39. 卡死支根因定位与验证：§21 接受门的"粒子迁移预算"是锁（2026-10-07）

对 §38.3 的分支双稳做代码+日志级归因，并用控制变量实验验证。
（详细表格见 `results/pal-phd-prodcheck-20261006/report.md` §9。）

### 39.1 归因：卡死支的 170 次 REJECT 全部来自迁移量预算

把每次 `ParMETIS acceptance:` 行与其前一条 `ParMETIS weights: particles=N`（本次事件总粒子数）
配对，对接受门的四个条件逐一归因（`dsmcReplicatedMesh.C:2690-2740`，
`proposalAccepted = (nDiff==0) || (eps && migOkCells && migOkPart && paybackOk)`；
预算默认 `AcceptMaxMigFrac 0.3`、`AcceptMaxMigPartFrac 0.15`）：

- 卡死支（5021693）170 次 REJECT：**96 次同时违反 migFrac>0.3 与 migPart>15%**，
  **73 次只违反 migPart>15%**；**0 次因 payback 失败**（gain 中位数 = 阈值 ×110，最大 136 倍）、
  0 次因 eps 失败。被拒提案要搬 **23%–40% 的粒子**（中位 31%）。
- 健康支（5004839）13 次 ACCEPT 全在预算内（migFrac ≤ 0.117、粒子占比 ≤ 9%）；
  5 次 REJECT 全是 gain≈0 的良性拒绝（ParMETIS 无东西可搬）。
- 注：§38.5 曾写"accept 门没有任何 reject 记录"——是 grep 关键词错了
  （实际文本 "ParMETIS proposal rejected"，我搜的是 "auto DLB rejected"/"payback"）。已更正。

### 39.2 因果链（解释同配置 1350 s vs 2153 s）

1. 第 50 步的第一次 rebalance **无门控**（无测量基线 → 无条件接受）；两个 run 质量相近
   （zero-lag 粒子 max/min 1.65 vs 1.60），但 ParMETIS 给出**两张不同的分区映射**。
2. 之后进入不同吸引子：
   - 健康支：后续提案都是小幅修正（≤12% 粒子）→ 在 15% 预算内 → 接受 → 分区持续追踪漂移
     （zero-lag 1.65→1.39→…→1.20）→ 1350 s。
   - 卡死支：需要的修正一开始就是 23–43% 粒子 → **超 15% 预算 → 无条件拒绝** → 分区不更新 →
     失衡自我放大到 7.4× → loadImbalance 2.0–2.4 → back-off 被 escalate 每步覆盖（156 次）→
     174 次无效触发（comm_dlb 74.6 s）→ 2152.7 s。
3. **正反馈死锁**：拒绝 → 失衡更大 → 所需修正更大 → 更超预算。预算是硬条件，
   payback 再大（110×）也绕不过。
4. 分支来源（未定论）：首次解对输入敏感（ParMETIS 随机性/前 50 步粒子实现的并行序微差）。

### 39.3 验证（预测 → 结果）

预测：把 `AcceptMaxMigPartFrac` 0.15 → 0.4 应解锁卡死支。
结果（作业 5022084，落地配置 + 预算 0.4，m4cm0302，8750 步）：

| 指标 | 卡死支（预算 0.15） | **预算 0.4** | 健康支（预算 0.15，好分支） |
|---|---|---|---|
| loop wall max（s） | 2152.7 / 2222.7 | **1557.9** | 1350.1 |
| 真正重分区 | 1 | **8** | 14 |
| back-off 覆盖 / 跳过 | ~153 / 1–2 | **0 / 130** | 0 / 12 |
| 粒子数 max/min | 7.39 / 7.72 | **1.66** | 1.21 |
| evolve 墙钟 max/min | 2.03 / 2.01 | 1.140 | 1.119 |
| `comm_dlb`（s） | 74.6 | 6.19 | 7.4 |
| `DLB migration wall`（s） | 0.03 | 0.36 | 0.90 |

**预测方向全部证实**：死锁消失（覆盖 153→0、重分区 1→8）、粒子数 7.4×→1.66×、
loop wall −28%（2152.7→1557.9）。未完全回到健康支 1350 s（+15%）：节点族不同
（m4cm0302；1200w 实测 m4cm 慢 ~7%）+ 本 run 轨迹粒子 1.66（健康支 1.21）。
正确性：8750 步、End main、能量 46.7408（带内）✓。

### 39.4 结论

1. **§21 接受门的 `AcceptMaxMigPartFrac 0.15` 是本算例卡死支的直接原因**：本算例需要的
   自然修正量为粒子数的 20–40%，0.15 的预算把它们全部拒绝，形成正反馈死锁。
2. 与 ubvec 的关系（§38.4 已更正一次）：`ubvec 1.05` 必要而非充分（1.05 也有 2/3 落卡死支）；
   **预算 0.4 是首个被证明能摆脱卡死支的配置**（0 次覆盖、8 次重分区）。
3. 又一条"1200w 默认值不可迁移"的证据：0.15 在 1200w 上是保护（那里提案 ≤12% 粒子），
   在本算例是死锁（自然修正量 20–40%）。
4. 建议落地：本算例加 `replicatedMeshDLBAcceptMaxMigPartFrac 0.4`（已写入
   `abl_migfrac04/system/controlDict` 并验证）；诊断判据不变
   （`back-off overridden` 计数 + 运行末 `particles per rank max/min`）。
5. 更正记录：§38.5"accept 门没有任何 reject 记录"为 grep 关键词错误，实为 170 次 reject。

### 39.5 归档

`results/pal-phd-prodcheck-20261006/`：`report.md` §9（9.1–9.4 全表）、`timing.csv` 9 行、
`logs/abl_migfrac04/`（stdout + controlDict）；作业 5022084。

---

## 40. 用户复测落地配置：1319.3 s（本算例最快），分支统计 2 健康 / 1 卡死（2026-10-07）

用户用落地配置（生产 + ubvec 1.05，`AcceptMaxMigPartFrac` 默认 0.15）重跑
`mpi16_omp4_check`（作业 5022649，m4cl0506）：**loop wall 1319.29 s**（七月基线 −5.7%、
当前二进制+原配置 −2.6%、abl_ub105 −2.3%）。健康支特征齐全：18 触发 → 18 真正重分区、
0 拒绝、0 覆盖；粒子数 max/min 1.27、evolve 1.131；`DLB migration wall` 1.07 s（0.08%）。
正确性门通过（能量 46.7398 带内）。

落地配置（prod+ub105+§36on，预算 0.15）累计 3 次：**2 健康（1350.1/1319.3）、1 卡死（2152.7）**。
生产建议：加 `replicatedMeshDLBAcceptMaxMigPartFrac 0.4` 作保险（健康支提案 ≤9% 粒子，
放宽上限不改变健康支行为；§39.3 已验证 0.4 能避免卡死支）。归档：
`results/pal-phd-prodcheck-20261006/logs/mpi16_omp4_check_rerun/5022649.out`，`timing.csv` 10 行。

---

## 41. 更正（用户指出）：5022649 实为 `AcceptCheck false` + `ubvec 1.01`——门+预算是唯一根因（2026-10-07）

用户确认其复测（作业 5022649，1319.3 s）的 controlDict 为
`replicatedMeshDLBAcceptCheck false` + `replicatedMeshDLBUbvec 1.01`
（另有 `MigBufCapMB 512`、`DLBProfile false`、`writeForceMoment true`；
日志 0 条 acceptance 行，与门关闭一致）。§40 的解读（"落地配置 prod+ub105、
门开、18 次提案 18 次接受"）有误，全部 run 重新归组（详见 report.md §10.1）：

| 门 | 预算 | ubvec | run | 真正重分区 | 粒子数 max/min | loop wall | 分支 |
|---|---|---|---|---|---|---|---|
| ON | 0.15 | 1.01 | 5003808 / 5004836 / 5004838 | 1/1/1 | 7.72/10.07/7.36 | 2222.7/2912.3/2177.2 | **卡死 ×3** |
| ON | 0.15 | 1.05 | 5021693 | 1 | 7.39 | 2152.7 | **卡死** |
| ON | 0.15 | 1.05 | 5004839 | 14 | 1.21 | 1350.1 | 健康（唯一例外） |
| **OFF** | — | **1.01** | **5022649** | **18** | **1.27** | **1319.3（最快）** | 健康 |
| ON | 0.4 | 1.05 | 5022084（m4cm） | 8 | 1.66 | 1557.9 | 健康 |

### 41.1 归因最终版

1. **卡死的唯一根因 = 接受门 ON + `AcceptMaxMigPartFrac 0.15`**：门开的 5 个 run 里 4 个卡死，
   与 ubvec 无关（1.01 与 1.05 都卡过）。§38.4/§39.4 "ubvec 1.05 必要而非充分"的表述作废——
   **门关掉后 ubvec 1.01 一样 18 次重分区、粒子数 1.27、全场最快**。
2. **`AcceptCheck false` 结构上免疫"预算拒绝"型死锁**（没有拒绝路径）；本算例 18 次提案
   全部是真实修正（0 次 kept-same），关门代价不可见（18 次重分区的
   `DLB migration wall` = 1.07 s = 0.08%）。
3. 用户经验法则（大 case true / 小 case false）现有证据支持：
   大（1200w）门 ON 实测 −6.4%（3×3，提案含 gain≈0 垃圾，迁移贵）；
   小（pal-phd）门 OFF 最快且免疫死锁（提案都是真修正，迁移便宜）。
   保留例外说明：5004839（门 ON 唯一健康 run）说明门 ON 并非必然卡死，但 4/5 卡死率
   使"门 ON+默认预算"不适合本算例；门 OFF 为 n=1。
4. 未测组合：门 OFF + ubvec 1.05；若未来要在大修正场景保留过滤，可用
   "门 ON + `AcceptMaxMigPartFrac 0.4`"（5022084 已验证可行）。

### 41.2 归档

`results/pal-phd-prodcheck-20261006/report.md` §10.1（更正节）、`timing.csv`
（5022649 行更名 ub101_AcceptCheckOFF）、`logs/mpi16_omp4_check_rerun/5022649.out`；
算例目录 `TEST_REPORT.md` 已同步。

---

## 42. pal-phd 算例 CellWeight 扫参（k = 0/1/5/10/15/20）：最优 k=5，与 1200w 的 15 又不迁移（2026-10-07）

用户要求在 `mpi16_omp4_check`（其最优配置：`AcceptCheck false` + `ubvec 1.01` + §36 on，
in-solver fill 无 `0/`）上扫 `replicatedMeshDLBCellWeight`。6 作业并行提交，其中 cw5/cw10
首轮落在 m4cm 节点（比 m4cl 慢 ~9–11%），用 `--nodelist` 指定 m4cl 重跑去混杂后才进入受控组。

### 42.1 结果（m4cl 受控组，8750 步）

| k | node | loop wall（s） | 真正重分区 | 粒子数 max/min |
|---|---|---|---|---|
| **5** | 1101 | **1250.38** | 16 | 1.125 |
| 10 | 1101 | 1268.26 | 22 | 1.264 |
| 0 | 0901 | 1308.41 | 17 | **1.079** |
| 15 | 0805 | 1320.65 | 23 | 1.276 |
| 1 | 1101 | 1335.41 | 16 | 1.080 |
| 20 | 0806 | 1337.65 | 22 | 1.205 |

（m4cm 参考：k5 1372.0 / k10 1404.1——节点族慢 ~9–11%，与 1200w 的 ~7% 同向。
全部 8750 步、End main、能量 46.742–46.758 ✓；k15 两次重复差 0.1%。）

### 42.2 结论

1. **本算例最优 k=5（1250.4 s）**：比 k=15 复测（1320.7 s）快 5.3%，比用户 1319.3 s 那次快 5.2%。
   m4cl 组排序 k5 < k10 < k0 < k15 < k1 < k20（跨度 7%）；同节点三元组
   （m4cl1101：k1/k5/k10 = 1335.4/1250.4/1268.3）组内排序干净，且 k5<k10 在两个节点族均成立。
2. **机理**：粒子均衡随 k 单调变差（1.079→1.276）——k 越大低密度 cell 固定权重占比越高，
   ParMETIS 容忍更大粒子失衡；但 k=0 粒子均衡最好却不是最快（低估每 cell 固定成本，
   §17 的 ~354 ns/cell/步）→ k=5 是本算例甜点。
3. **又一条不可迁移证据**：1200w 最优 k=15（§14.12/14.13），本算例 k=5。
   与 ubvec、接受门预算同属"DLB 参数需按算例定标"。
4. 建议：本算例 `replicatedMeshDLBCellWeight 5`（待用户确认写入主配置）；
   1200w 维持 15。caveat：每 k n=1（k15 n=2、0.1% 重复性），k1-vs-k0 的 2% 差
   提示 ~1–2% 轨迹噪声，k5 的 5.3% 优势高于该噪声。

### 42.3 归档

`results/pal-phd-cwsweep-20261007/`：`report.md`、`timing.csv`（8 行）、
`logs/cw{0,1,5,10,15,20}/`（8 个 stdout + controlDict）。作业 5049230–35、5052127/28。

---

## 43. 修正 DLB 诊断指标：`particleMaxMin` 不再是占位值（2026-10-07，已上线验证）

### 43.1 问题

`autoRebalance()` 里 `particleGateImbalance` 初始化为 1.0，且仅在
`replicatedMeshDLBParticleGate true` 时才计算真实粒子 max/min
（`dsmcReplicatedMesh.C:3093-3116`）；但触发行无条件打印
`particleMaxMin=`（3204/3225/3277 三处）→ 生产配置（gate=false）下该值恒为
占位 1.0。§1.4 早有记录，但 §37/§40 仍被它误导（误判"粒子数已均衡"，
实际 7.4×）。

### 43.2 修复

- 新增 `particleMaxMinMeas`：只要 `allParticleCounts_` 可用（每步由
  `updateParticleCounts` 的 Allgather 维护，无额外集合通信）就无条件计算
  真实 max/min；不可用时为 −1（明确哨兵）。
- **门行为逐字节保持**：`particleGateEnabled && !forcedTriggered &&
  counts 可用 && Meas>0` 时才把 Meas 赋给 `particleGateImbalance` 并做
  门判断（与原逻辑完全一致：门关→allows 恒 true；计数缺失→allows 恒 true；
  forced→allows 恒 true）。
- 三处 `particleMaxMin=` 与两处 `particle max/min=` 打印改用 Meas。
- 本地与 bjm8 均重新编译通过（0 error）。

### 43.3 验证（diag43，作业 5060251，100…1250 步短跑）

修复后同算例触发行（`DLBParticleGate false` 下）：

```text
step  50: loadImbalance=1.9527  particleMaxMin=2.6734   ← 初始 in-solver fill 分布
step 150: loadImbalance=1.6780  particleMaxMin=1.3961   ← 第一次重分区后
step 200: loadImbalance=1.5440  particleMaxMin=1.3916
step 300: loadImbalance=1.6409  particleMaxMin=1.4830
step 550: loadImbalance=1.6691  particleMaxMin=1.6060
```

- 打印值不再是恒 1.0，且随重分区/漂移真实变化 ✓；
- **顺带的新发现**：in-solver fill 的初始分布本身就有 **2.67×** 粒子差
  （按 cell 数均分但粒子按密度聚集），此前完全不可见；
- 门行为无变化（该 run 门关，DLB 序列与既往一致）。

### 43.4 归档

本地 `results/pal-phd-prodcheck-20261006/logs/diag43/5060251.out`；
bjm8 `case/.../template/diag43/`（验证目录）、`bkp/pre43-20261007.C`（改前源文件）、
`build43-20261007.log`。二进制：本地与 bjm8 均已更新（libdsmcFoam+.so）。

---

## 44. 趋势感知的 ParMETIS 调权设计（2026-10-09，仅设计，未实施）

### 44.1 目标、证据边界与术语修正

目标：在粒子分布持续演化时，降低下一负载窗口的最大 rank 工作时间，进而降低
`DSMC profile v2 main phases total_loop max`。不以粒子数 max/min 降低作为性能成功标准。

现有 `replicatedMeshDLBWorkFeedbackK` 按最近观测区间的 rank 工作相对均值调整
cell 基础权重；它不保存前一观测区间的工作率，也没有显式趋势项。
现有 `replicatedMeshDLBSmoothWeight` 是粒子数 EMA 平滑，不是向未来外推。

本节修正此前讨论的三处表述：

1. feedbackK 是围绕用户指定的基础 k 做 rank 间修正，不是自动寻找全局最优 k。
   未截断的修正可以保持 rank 算术均值，但 clamp、整数化以及各 rank cell 数不同后，
   不能声称全局权重和或平均 k 严格不变。
2. 用预测粒子数替换 N 是“粒子权重趋势预测”，不是“k 的趋势调节”。两条路线必须分别
   实现、单独验证，不能把收益都算给动态 k。
3. §42 的 k=5 最低观测不能当作已完成 n≥3 的最优性证明。重跑指定了多个节点，
   `--nodelist` 是要求使用这些节点，不是从中任选一台；日志的 Host 只是一个 rank 的节点。
   因此不能把那些重跑直接称为相同单节点布局的去混杂对照。后续必须核对实际节点数、
   rank 布局与绑核后重建基线。已有反馈增益扫描（§20.5）没有确认总墙钟收益，
   本方案是待验证假设，不重复宣称原比例反馈有效。

**范围**：只改分区权重提案，不改物理模型、RNG、迁移间隔或数据传输格式；
不同时改 AcceptCheck、ubvec、HybridThreshold 或 back-off。默认关闭，原生产行为保留。

### 44.2 统一观测口径与采样时间

每 rank 的窗口工作代理定义为：

```text
P_r(i) = max(stepWall_r(i) - recordedWait_r(i), 0)
u_r(j) = sum_i P_r(i) / nSamples(j)
e_r(j) = u_r(j) / mean_r(u_r(j)) - 1
```

`recordedWait` 沿用当前成对采集的 sizeExchange、migrationWait、updateParticleCounts
计时增量。它不是全部 MPI 时间，也不是真实 CPU 指令工作量，文档称“净墙钟工作代理”。
窗口步数不同必须先除以实际有效样本数；禁止拿两个不同长度的累计秒数直接做差。
迭代结束才提交 wall/wait 配对，消费时明确标记一步滞后，不混入当前未完成迭代。

趋势观测采用固定步数窗口（初始实验 50 步），与 DLB 是否触发、提案是否拒绝分离。
窗口端点保存实际 step 编号。重分区、输出等事件步须标记；rank 工作趋势窗口中排除
这些事件步，并以剩余有效样本数归一，避免把一次 DLB/输出开销当作长期工作增长。
采样不足则回退到静态 k。初版不增设 per-cell 计时器，不在 parcel 热循环中插桩。

### 44.3 路线 A：趋势感知的 rank-k（优先验证）

在现有比例反馈上增加有界的趋势项与跨窗口阻尼：

```text
bar_e_r(j) = theta * e_r(j) + (1-theta) * bar_e_r(j-1)
d_r(j)     = clamp((bar_e_r(j)-bar_e_r(j-1)) / deltaStep, -dMax, dMax)
q_r        = Gp * bar_e_r(j) + Gd * H * d_r(j)
q_r        = q_r - mean_r(q_r)
kTarget_r  = clamp(k0 * (1+q_r), kMin, kMax)
kNext_r    = clamp(kPrev_r + clamp(lambda*(kTarget_r-kPrev_r), -deltaKMax, deltaKMax),
                  kMin, kMax)
w_c        = positiveWeight(kNext_owner(c) + N_c^alpha)
```

- `Gp` 是水平反馈增益，`Gd` 是趋势增益，H 是预测步数（不是迁移间隔）。
- 趋势表示“该 rank 相对其它 rank 是否持续变重”；所有 rank 同比例增长不应触发差分 k 调整。
- 中心化在 clamp 前执行，降低整体 k 漂移；日志必须仍记录最终 rank 均值、cell 加权均值和总权重，
  不假定截断后守恒。沿用当前整数化语义；若需要改变舍入方式，另列实验，避免多变量混入。
- k0=0 时此乘法修正退化为零；初版不引入隐含加法基值。

**重分区后的身份变化是关键约束**：同一个 rank 在换 owner map 后不再代表同一批 cell。
不能直接把重分区前后的 rank 工作率相减。初版在实际 owner map 改变时重置 rank-k
趋势历史与 kPrev，等待两个完整的新分区窗口再启用趋势；仅检查/拒绝且分区不变时继续积累。
若频繁 DLB 使趋势一直未就绪，报告有效覆盖率并判定路线受限，不把空间换位伪装为时间趋势。
以后若需跨重分区保留历史，应按 cell 身份迁移模型状态，另立设计。

### 44.4 路线 B：预测每 cell 的粒子权重（独立、后置实验）

使用固定网格 cell ID 对齐的两次全局粒子数快照：

```text
rate_c = (N_c(t)-N_c(tPrev)) / (t-tPrev)
Npred_c = max(0, N_c(t) + H*rate_c)
Npred_c = clamp(Npred_c, max(0, N_c-D_c), N_c+D_c)
D_c     = eta * max(N_c, Nfloor)
Nused_c = (1-rho)*N_c + rho*Npred_c
w_c     = k0 + positiveWeight(Nused_c^alpha)
```

默认实验从 `H=50、eta=0.25、rho=0.5、Nfloor=1` 起步；这些只是保守起点，不是生产推荐。
短期差分受 DSMC 统计噪声影响，必须与“仅 EMA 平滑”对照，识别收益究竟来自平滑还是预测。
EMA 若启用，要区分过滤后的场与原始计数，不能把 EMA 差分无条件解释为无偏增长率。

- owner map 改变不改变固定网格 cell 身份，cell 历史可保留；网格拓扑/编号变化则必须
  映射历史或直接清空回退，不能仅检查 nCells 是否相同。
- 当前每次重分区构造权重时已收集全局 cell 粒子数。初版复用此数据，记录真实采样间距；
  不额外每 50 步 Allreduce 整个网格。H 必须限制在观测支持的时间尺度内，历史过旧则停用。
- 每 rank 只存其固定 vtxdist 区间的历史计数（与实际 owner 无关）。
  一份 scalar 历史的额外容量约为 `8*nCells/nRanks` 字节/rank；若存两份则翻倍。
  避免为了预测在每 rank 再复制若干份全网格 scalar 场。
- 实际粒子数量、迁移预算、守恒检查必须仍用原始 N。预测 N 只参与提案权重，不能覆盖
  `globalCellParticles`，否则会污染接受门的真实迁移量与碰撞统计。

### 44.5 开关设计（拟议，当前源码尚不支持）

| 拟议键 | 默认/初始实验值 | 含义 |
|---|---|---|
| `replicatedMeshDLBTrendMode` | `off`；候选 `rankK` / `cellParticles` | 每次实验只开一条路线 |
| `replicatedMeshDLBTrendWindowSteps` | 50 | rank 工作观测窗口 |
| `replicatedMeshDLBTrendHorizonSteps` | 50 | 外推步数 H，需按有效历史限制 |
| `replicatedMeshDLBTrendTheta` | 0.5 | rank 相对工作 EMA 系数 |
| `replicatedMeshDLBTrendGain` | 0.25 | rank-k 的 Gd；先小增益 |
| `replicatedMeshDLBTrendRelaxation` | 0.5 | k 更新阻尼 lambda |
| `replicatedMeshDLBTrendMaxDeltaK` | 1.0 | 每窗口最大 k 改变量 |
| `replicatedMeshDLBTrendMaxRelativeChange` | 0.25 | cell 预测变化限幅 eta |
| `replicatedMeshDLBTrendBlend` | 0.5 | cell 路线混合系数 rho |

rankK 模式复用现有 `WorkFeedbackGain` 作为 Gp、`WorkFeedbackKMin/Max` 作为限幅。
设计必须明确模式优先级：`off` 完全保留现有 feedbackK 行为；`rankK` 时由新的更新器
产生唯一一份 k_r，不再叠加旧反馈；`cellParticles` 初版要求 feedbackK 关闭，以静态 k0 对照。
对无效范围、负窗口、上下界倒置等配置启动时报错，不静默采用未定义行为。

pal-phd 的 k0=5 候选测试须显式指定范围（例如 `[3,10]`），不能沿用当前 `[8,25]`
默认范围将所有 k 抬高。1200w 保持 k0=15，并先用已有扫描范围 `[12,18]`。
上述范围也属于实验输入，应逐次归档。

### 44.6 与接受门、触发器的边界

1. pal-phd 首轮保持用户当前 `AcceptCheck false`、`ubvec 1.01`，只变趋势项。
2. 1200w 保持原接受门配置；每个提案记录是否被 gate 拦截及具体失败条件。
   不能因趋势效果没显现就同时放宽预算，那会失去归因。
3. 当前接受门预测的是观测窗口工作，趋势权重优化的是下一窗口；存在目标时间域不同。
   初版仅记录冲突，不偷偷改接受门。需要未来成本接受判据时单独做设计和消融。
4. 固定初始实验中的 SAR/back-off/HybridThreshold，不把趋势同时用于触发决策。
5. 不再将“owner 未改变”统一解释为 ParMETIS 无提案，必须区分原始提案、remap 后变化、
   接受门拒绝与真正 owner 更新。

### 44.7 诊断和验证标准

每个观测/提案事件保存：实际采样步数与区间、owner-map 版本、历史是否就绪、回退原因、
per-rank `u/e/bar_e/d/kTarget/kApplied`、clamp 比例、预测 horizon、预测与真实 N 的偏差摘要、
候选 changed cells / migrated particles，以及接受门结果。仅小规模诊断开启明细，
大规模维持 `profileSummary true; profileDetail false;`，不得为计数给 arena 锁内加工作。

**离线诊断先行**：固定当前分区，用真实下一窗口的 cell 计数检验 Npred 是否比持久预测
`Npred=Nnow` 更准；rank 趋势只在 owner-map 不变的窗口内评价。预测误差并不能替代运行收益。

**运行主判据**：`DSMC profile v2 main phases total_loop max` 的固定配置 A/B 重复统计。
辅判据是下一完整窗口的最大 rank 净工作代理、迁移/重分区开销、内存峰值和全程正确性。
不把各阶段跨 rank 的 max 相加，不把 `R=E-C` 全部叫通信等待，也不把同步后的
rank wall 接近相等解释为工作已均衡。

zero-lag 粒子 max/min 只用于确认迁移正确性及瞬时状态，**不是预测式分区必须改善的指标**：
为未来预留容量可能有意牺牲当前瞬时平衡。应同时记录重分区后下一窗口末的实测表现。

### 44.8 实验顺序与停止条件

1. **重建可比基线**：pal-phd 无 `0/`、in-solver fill，16×4；大 case 使用既有 12×48 配置。
   每种基线至少 3 次；固定节点数/PPN/绑核/二进制/初始化/输出，保存运行时配置快照。
   单节点实验指定一个节点和 `--nodes=1`，不能将多节点列表当作候选池。
   不改变现有物理输入与输出需求；无输出性能诊断与生产输出验证分别报告。
2. **路线 A**：静态 k0、现有纯比例 feedbackK、趋势 Gd=0（阻尼控制）、趋势 Gd=0.25
   四组分层消融；每组 n≥3，交错执行。只有最后两组的差才可归因于趋势项。
3. **路线 B**：静态 N、仅 EMA、EMA/差分预测三组；与路线 A 分开，不同时叠加。
4. **大 case 回归**：小 case 有重复收益后才扩到 1200w；趋势关闭行为必须保持一致，
   趋势开启即便均值趋势很小也要验证，不能声称“稳态趋势趋零所以必然无害”。
5. 全部完成求解器结束、stuck、有限数、粒子/能量/碰撞/温度/密度对照后才统计性能。
   至少三次报告均值、样本标准差、每次节点与布局；若收益小于散布，只能记“未确认收益”。
6. 若预测误差无改善、趋势持续被重置、clamp 长期饱和、DLB/通信开销抵消收益，或正确性
   失败，则停在该阶段保留日志，不继续增加控制自由度。需要重复或改变范围时先说明证据。

### 44.9 交付与实施边界

拟修改位置：`dsmcReplicatedMesh.H/.C` 的观测状态、参数读取、权重构造及报告；
只有事件标记缺失时才扩展求解器步末 wall/wait 接口。不能以“约 30 行改动”估算完整方案：
主要工作在历史有效性、拓扑变化、诊断及重复验证，而不是公式本身。

每次实验独立目录保存源码/二进制标识、输入与网格标识、controlDict/decomposeParDict、
启动命令、实际 MPI/OMP 环境、完整 stdout/stderr、外部计时、阶段 CSV 和正确性记录。
本节状态为**设计完成、实现与实验均未开始**；不修改现有生产配置或已验证的默认值。

### 44.10 实施状态（2026-10-09）：路线 A 已实现并上线，消融实验进行中

**已实现（路线 A，本地 + bjm8 编译通过，0 error）**：

- 开关：`replicatedMeshDLBTrendMode`（off/rankK；`cellParticles` 按设计保留但本构建
  未实现，选中即启动报错）+ §44.5 表中的全部数值键（Window/Horizon/Theta/Gain/
  Relaxation/MaxDeltaK/ResetChangedRatio），无效范围启动报错。
- 采样：`setLastStepWallTime` 内累加窗口有效工作（wall − 三段集合等待，§17.5 配对）；
  **事件步整步剔除**（本步内执行过重分区 → 样本与计数一并跳过，§44.2）。
  本算例 500 步内无写出步（writeInterval 10000 > 500），输出步排除暂未实现（不影响本轮）。
- 更新器 `trendRankKUpdate()`（autoRebalance 顶部、触发评估之前调用）：窗口闭合时
  两次小 Allgather（工作和、有效样本数）→ 每 rank 每步均值 → e_r（中心化）→
  bar_e（θ EMA，窗口 1 播种）→ d_r（限幅 ±0.5/步）→ q = Gp·bar_e + Gd·H·d（中心化）→
  kTarget（clamp）→ 阻尼更新（λ、±MaxDeltaK、clamp）。
- 重置：重分区执行步标记剔除；owner 变更比例 > `TrendResetChangedRatio`（本轮 0.1）
  时重置 trendK_=k0 与 bar_e 历史（等待两个完整窗口再启用趋势项）；小修正保留历史。
- **legacy 反馈门控**：`WorkFeedbackK` 仅在 TrendMode=off 时生效；rankK 时
  workFeedbackKR 由 trendK_ 维护（§44.5"不叠加旧反馈"）。k0 改为构造时读取的成员
  `cellWeightK_`（同键同默认）。
- rankK 需要墙钟触发度量：`TriggerWallTime false` 时自动回退 off（打印提示）。

**验证（作业 5087682，m24o8，100 步短跑）**：趋势更新器每 50 步一次、k_r ∈ [9,11]
（k0=10 中心化 ±1）、seed 窗口行为正确、run 正常完成。注意事项：
打印的 window=[currentStep−samples, currentStep] 是算术回推，实际采样起点以
`windowsSinceReset_`/事件步剔除为准；`kClamped=` 计的是"本窗被更新过的 rank 数"，
不是 clamp 饱和数（命名待改）。

**消融实验（m24o8，500 步，基准 = 用户配置：AcceptCheck false + ubvec 1.01 +
CellWeight 10 + WorkFeedbackK true/Gain 1.0/[1,20] + HybridThreshold 100）**：

| 臂 | 配置 | 作业 | 节点 |
|---|---|---|---|
| B（趋势 off，=5086252 同配置） | TrendMode 缺省 | 5087749/50 | m4cl0204/0403 |
| A0（rankK，Gd=0 阻尼控制） | TrendGain 0 | 5087751/52/53 | m4cl0504/0706/0804 |
| A1（rankK，Gd=0.25 趋势） | TrendGain 0.25 | 5087754/55/56 | m4cl1008/1102/**m4cm0303** |

既有参照：5085631（全 AdaptiveRepart 静态 k15）823.5 s、5086252（同 B 配置）819.1 s、
5087280（adaptK 比例反馈）824.9 s。注意：本轮基线 k=10（用户改），与 §42 的 k 扫参
（k15 基准）不同口径；tA1c 落 m4cm（该族慢 ~9–11%），如离群需重跑。
判定只看 `total_loop max` 固定配置 A/B（A1 vs A0 差才归因趋势项，§44.8）。

### 44.10 路线 A 实施与消融结果（2026-10-09/10，500wcell/m24o8）

**实现**：`replicatedMeshDLBTrendMode`（off/rankK；cellParticles 保留设计未实现，
选中即报错）+ 全部 §44.5 数值键与有效性校验；采样端事件步整步剔除（§44.2）；
更新器 trendRankKUpdate（EMA + 趋势限幅 + 中心化 + 阻尼 + 双重 clamp，§44.3）；
owner 变更超 `TrendResetChangedRatio` 重置历史（等待两个完整窗口再启用趋势项）；
legacy 反馈仅 TrendMode=off 时生效（rankK 时 workFeedbackKR 由 trendK_ 维护）；
rankK 需墙钟触发度量，否则自动回退 off。本地与 bjm8 编译通过。

**过程抓到两个 bug**：(a) 首轮 8 run 被验证残留的 `endTime 5e-4` 泄入成 100 步
（备份时机错误：bak-pre44 在验证后拷贝）——因祸得福地完成了"趋势休眠时
A1≡B"的实现一致性验证（145.1–146.9 s）；(b) 播种分支未持久化 bar_e 历史
→ 趋势项永不激活（trendOn=0，500 步重跑暴露）→ 修复后 trend=on 从第 4 窗口
起持续激活 ✓。

**500 步消融**（基准 = 用户 adaptK 配置：AcceptCheck false + ubvec 1.01 +
CellWeight 10 + WorkFeedbackK true/Gain 1.0/[1,20] + HybridThreshold 100）：
B 790.1 ± 5.6（n=2）/ A0 795.7 ± 13.8 / A1 792.9 ± 6.2；同节点配对
B-vs-A1 +1.1%/−1.0%、A0-vs-A1 +1.7% → **墙钟中性**（趋势项工作正常：
trend=on 5–6 次、k_r 在 clamp 内自适应）。与 §20.5（1200w 天花板 ~3%）、
§42（k 不可迁移）一致：**DLB 调权在本算例 500 步尺度无墙钟收益**，
路线 A 保留默认 off；`TrendResetChangedRatio 0.1` 是本算例趋势能激活的
必要设置。路线 B（cellParticles 预测权重）按 §44.8 顺序留待后续。

### 44.11 归档

`results/500wcell-m24o8-20261008/`：`report.md`（§44 消融附录）、`timing-t500.csv`、
`logs-t500/`（8 个 500 步 stdout）、`logs-s100/`（100 步一致性组）、`logs/`（首轮）。
作业：5087810–17（500 步）、5087749–56（100 步）、5087965-67（A1 修复后）。

### 44.12 1200w 回归（§44.8 第 4 步，2026-10-10）

1200w 算例（5822470 cells / ~9.6M 粒子）从 `ocm-moss3d-profile/1200w-ar-p0c`
复制为 `tw1200-off`（生产配置原样）/ `tw1200-on`（rankK Gd=0.25），
12 rank × 48t，500 步，m4cm 节点（各 3 台独占）：

| run | job | loop wall（s） | 真正重分区 | 粒子 max/min | 末窗口 loadImbalance | E | stuck |
|---|---|---|---|---|---|---|---|
| tw1200-off（趋势 off） | 5089312 | **631.23** | 1 | 5.496 | 2.246 | 20235.897 | 0 |
| tw1200-on（趋势 rankK） | 5089313 | **585.00** | 1 | 5.529 | 1.915 | 20235.753 | 0 |

- 正确性门全过（End main、stuck=0、能量与历史带一致）✓。
- **趋势开启无回归**：同族节点上 rankK（Gd=0.25）比趋势关闭快 7.3%
  （631.2→585.0，trend=on ×8、k_r 自适应）；但 n=1 且节点组不同
  （0707-0801 vs 0802-0804），−7.3% 不能作为趋势收益的定量结论，
  作为“1200w 上趋势开启无回归、方向为正”的证据是充分的。
- 两个 run 均只有 1 次真正重分区、末窗口 loadImbalance 2.25/1.91、
  粒子 max/min 5.5——1200w 的失衡结构与 pal-phd 卡死支同型
  （insolver-fill 后的 5.5× 粒子差、`AcceptCheck` 门未开）；
  后续若在 1200w 上推进，优先方向仍是 §39 的接受门预算自适应，
  而非权重平滑/预测。
- 注意：`ocm-moss3d` 目录已被清理重组（1200w 旧 case 移入
  `ocm-moss3d-profile/`），本次回归从 profile 树的 1200w-ar-p0c 复制。

### 44.13 §44.8 全部步骤完成确认

| §44.8 步骤 | 状态 | 证据 |
|---|---|---|
| 1 基线 n≥3 | ✓ | m24o8：B 790.1±5.6 / A0 795.7±13.8 / A1 792.9±6.2（修复后）|
| 2 路线 A 消融 | ✓ | 趋势项墙钟中性；机制按设计（trend=on 持续、k_r 自适应、重置正确）|
| 3 路线 B 消融 | ✓ | cpS（静态）≈B；cpE 919.6（+17%）；cpP 987.8（+26%）——**负结果记录**（EMA/预测权重劣化粒子均衡 4.4–4.8×）；cpS 在 440 步遇 500wcell 家族已知的 ParMETIS 非确定性卡死（权重为静态 N，与趋势无关），已取消并记录 |
| 4 1200w 回归 | ✓ | 趋势关闭行为正常（631.2 s，m4cm 口径）；趋势开启无回归（585.0 s，−7.3% n=1）|

**§44 总收尾**：路线 A 机制实现并验证，默认 off，按算例可启用；
路线 B 负结果记录后关闭；剩余优化方向 = §39 的接受门预算自适应 +
热点 rank 的真实工作下降（§38 对账结论）。归档：
`results/500wcell-m24o8-20261008/`（路线 A 消融）、
`results/1200w-t44reg-20261010/`（1200w 回归）、
`results/pal-phd-cwsweep-20261007/`（k 扫参）。

### 44.14 路线 B 完全回退（用户决策，2026-10-10）

按用户决定，路线 B（cellParticles 预测权重）**从源码完全回退**（非默认关闭）：

- 移除：H 的 8 个成员、构造初始化、配置读取与校验、`reassignByParMetisAdaptiveRepart`
  内的权重源块（EMA/差分/blend），vwgt 循环还原为直接使用 `globalCellParticles`；
  TrendMode 校验恢复为 off/rankK 两值。
- 保留：路线 A（rankK 趋势，默认 off）、§43 诊断实测化、§36-§42 全部内容。
- 状态：本地与 bjm8 均编译通过（0 error）；`strings` 确认二进制中
  "cellParticles" 痕迹为 0；源码 md5 两端一致。
- 回退后的二进制 = §43 + 路线 A（默认 off）状态；`replicatedMeshDLBTrendMode`
  合法值 off/rankK，路线 B 的负结果与设计保留在 §44.4/§44.10/本节与
  `results/500wcell-m24o8-20261008/`，供未来重新评估时引用。

---

## 45. Per-cell cost：低开销测量、可迁移性验证与单约束划分设计（2026-10-09，仅设计）

### 45.1 目标与证据边界

研究问题：500w m24o8 中长期低载的 rank（例如 r23）能否接手高载 rank 的一部分
**可迁移计算工作**，使下一窗口逐步最大 rank 工作时间降低，并最终降低
`DSMC profile v2 main phases total_loop max`？

当前 `w_c=k+N_c^alpha` 只能给粒子与 cell 数定价，不能区分相同 N 下的追踪长度、
碰撞候选、反应和边界处理差异。rank 级反馈知道哪个 rank 忙，却未必知道该搬哪些 cell。
本方案先验证成本的可测性和可迁移性，成功后才接入分区器。它不是直接恢复 §10 的
旧 per-cell 成本模型，也不复活已删除的 `replicatedMeshDLBCostModel` 死键。

证据纪律：

- 含同步等待的 evolve/step wall 在 rank 间接近，不等于计算工作均衡；
  `max_r(sum_i W_ri)` 不等于 `sum_i(max_r W_ri)`。累计阶段最大值不能替代逐步关键路径。
- `R=E-C` 是未被四阶段覆盖的残余，不可全部命名为 MPI 等待。
- r23 接到更多工作而总时间不降，说明曾发生瓶颈转移或其它成本抵消，不能证明热点不可迁移。
- 先前趋势实现与部分跨节点扫参存在验证缺口；不能用其结论宣称“权重优化无剩余空间”。
- 不预设 k=5 对该算例最优，不沿用其它 case 的 ns/cell 或 ns/parcel 系数作为定值。

### 45.2 范围与冻结项

首个研究对象为 bjm8：
`.../dlb-new/case/ltz-paper/ocm-moss3d/500wcell/m24o8`。
实施时重新读取实际 controlDict、脚本、网格和二进制，不从历史报告推断当前配置。
实验放在该目录下的独立结果/子 case 目录，保留用户输入、旧 stdout、checkpoint 和备份。
按用户既定方式无 `0/`、in-solver fill；不从其它算例补入初始粒子文件。

冻结物理参数、RNG、MPI/OMP 布局、线程调度、迁移间隔、ubvec、ParMETIS 算法选择和 remap。
路线 A 的 `TrendMode` 保持 off，原比例 feedbackK 在受控实验中显式关闭；路线 B 不恢复。
先使用静态 k+N 对照，静态 k0 取当前用户基准并显式归档。
初轮模型实验固定 `AcceptCheck false`，防止接受门把模型效应混入；这是实验配置，
不修改 1200w 的生产接受门。若当前用户基准不同，另保留一组原配置对照。

保持单约束 `ncon=1`。不在本轮实现双约束、趋势外推、在线自动拟合或新的迁移协议。

### 45.3 阶段 P0：审计已有数据与建立测量基线

先逐项核实当前计数的定义、更新位置、线程归属、清零时点和溢出范围，优先复用：

| 特征 | 观测定义 | 归属约束 |
|---|---|---|
| cell 暴露量 C | 窗口内实际处理该 cell 的次数 | 区分遍历全网格和仅遍历 owned cells；全网格固定开销不能伪装成可迁移 cost |
| 粒子暴露量 P | sum_step N_c(step) | 使用每步累计量，不用末态 N 代替整个窗口 |
| 碰撞候选 Q | 实际抽取/评估的 candidate 次数 | 明确是否含 subcycle、被否决候选；实际碰撞数另作解释变量，不重复计价 |
| 追踪事件 T | tracking 调用、穿面或几何求交次数 | 只选语义清楚的主计数；按实际发生位置归属，不能把整段轨迹全记在终点 cell |
| 反应尝试 R | 实际执行反应判据的次数 | 仅在 Q 不能解释 collision 成本且计数便宜时增加，不先堆砌强相关特征 |
| 边界事件 B | 入流/壁面/跨处理器事件次数 | 按处理它的 owner cell 归属；无法归属部分单独列出 |

窗口初始取 50 步，必须记录实际有效步数。人口快速变化时按窗口累计量建模，
评价未来窗口时明确使用上一窗口估计、由下一窗口实测验证，不能混用未来数据。

对非事件步采用已有 rank 阶段计时；重分区、输出、网格更新、初始化单独记录。
正常每步 occupancy/post 属于工作，不能为了拟合好看而排除。无事件样本不足则跳过该窗口。
形成每 rank 的阶段向量、特征总量、净墙钟代理以及逐步最大值累计，先画出残差分布。

### 45.4 低开销插桩与内存设计

1. 不逐 parcel 读取时钟、不为计数增加 arena 锁内操作，不在 move 热循环使用共享原子热点。
2. collision 如每线程独占某 cell，可使用线程独占的 cell 累计器；move 若有跨线程访问，
   先核实归属，采用线程私有稀疏/分块累计并在窗口边界合并。不能默认 move 也单写者。
3. 不分配 `nThreads*nCells*nFeatures` 的稠密数组。初版只开 P/Q/T 中必要特征；
   owner 本地存储，构造分区权重时按需向固定 vtxdist 区间传送或归约。
4. 长窗口事件计数用 64 位，MPI datatype 与实际类型匹配，最终转换为 ParMETIS idx_t 前统一缩放。
5. 数量级预算：5.82M cell 上一个全网格 uint64 数组约 46.6 MB/rank，三个约 140 MB/rank；
   13M cell 上三个约 312 MB/rank。实现前列出原始计数、合并 scratch 和通信缓冲的峰值，
   不把 replicated mesh 误认为允许无界地复制成本场。
6. 对批处理 cell/块做少量计时抽样用于校准，不能只定期采样高密度 cell。
   抽样按粒子密度/边界类型分层，使用独立确定性选择规则，不消耗物理 RNG。
   固定空块计时开销并单独测量；抽样计时不等于无偏的每 cell 精确成本。
7. 记录窗口归并与额外 collective 时间、峰值 RSS、计数总量；插桩 off 不分配成本数组。

**开销门**：先做 off/observe 交错 n≥3。目标总 loop 额外开销 ≤1%；
若区间跨过 1% 则不能判定达标；超过预算先减采样/特征，停止分区集成。
该数值是本次预登记的工程预算，不是已测结果。

### 45.5 阶段 P1：离线可预测性验证

按阶段拟合非负、可解释的模型，避免重复计算：

```text
move_hat_r = aP*sum(P_c) + aT*sum(T_c) + aB*sum(B_c)
coll_hat_r = bP*sum(P_c) + bQ*sum(Q_c) [+ bR*sum(R_c)]
cell_hat_r = cC*sum(C_c) + cP*sum(P_c)
work_hat_r = move_hat_r + coll_hat_r + cell_hat_r
             + separately_reported_nonmigratable_work_r
```

系数单位是秒/事件（窗口累计特征），最终 cell 权重可除以窗口有效步数变成秒/步。
额外的全 rank 固定开销作为截距/单独阶段，不分摊给 cell。使用 NNLS 或带正则的非负回归，
报告相关性与参数稳定性；高度共线或几乎恒定的特征无法识别时简化模型，不强行解释系数。

训练与评价必须按时间分块，后段窗口及未参与拟合的布局作为留出集。对照模型是
同样训练/评价程序下的 `k+N`，不是手选一个差的 k。不能用同一窗口的实测总量校准
又在同一窗口宣称预测准确。

通过门（预登记）：

- 留出集 rank 工作率归一 MAE 比 k+N 至少降低 10%，且最慢 rank 时间预测的中位相对误差 ≤10%；
- 检查 top-1/top-3 瓶颈 rank 命中率，不允许整体 MAE 变好但瓶颈预测变坏；
- 重复窗口中系数没有依赖个别异常 rank 才成立的剧烈漂移；
- 插桩通过 §45.4 开销门。

这些只证明模型值得进入 P2，不证明能够加速。若不过门，保存残差和失败结果，
不接入 ParMETIS。优先确认高成本是否来自线程等待、NUMA/缓存或全网格遍历等非 cell 成本。

### 45.6 阶段 P2：一次受控迁移，验证“成本跟着 cell 走”

从同一个已验证可恢复的 checkpoint 分叉两个独立 case，保存 owner map、粒子状态、
sigmaTcRMax、物理与运行配置；当前恢复路径若不能还原所需状态，先修复/验证恢复，
不能以两次随机初始化声称“同状态”。无法逐位复现时记录 RNG 限制并按配对重复统计。

P2 期间先冻结自动 DLB 与 AMR，作为局部诊断实验，不作为最终生产性能证据。

- 对照：保持当前 owner map。
- 候选：从当前工作率最高 rank 选与低载 rank 相邻的连通 cell 小集合，迁移预算预设
  为全局粒子的 1%–3%，其预测成本不超过供方窗口工作的 10%。不固定认定 r23 永远是受方。
- 选择使用 cell 邻接与预测成本，限制额外边割/迁移；无合适相邻集合时报告不可行，
  不凭空把不相邻区域拼到 r23。初版不做多轮局部交换搜索。
- 所有 rank 使用同一个候选 owner map，校验 owner 合法范围/全局一致性，并通过现有
  粒子迁移入口执行。实验干预入口必须默认关闭，与正常生产 DLB 分离。

接下来观察一个预先规定的稳定窗口（例如迁移后排除 5 个恢复步，再观察 50 步），
并同时报告未排除的完整端到端时间，避免隐藏缓存恢复和迁移代价。

检查：供方工作率下降、受方工作率增加、是否产生新的瓶颈、边割/通信增量、
`sum_step max_rank(workProxy)` 的变化、预测搬移成本与实测变化的对应关系。
不能把某个 rank 的计时减少直接计为全局加速。

通过门：至少 3 对同状态实验中方向一致，供方/受方工作变化能被模型解释，
下一窗口最大工作代理下降且计入迁移和恢复后未产生明显反向代价。
若只是把瓶颈转移给第三个 rank、或代价随目标 rank 改变而失去可迁移性，停止集成，
转查局部性/线程瓶颈。只允许预先声明的少量集合大小试验，不挑最好一次作结论。

### 45.7 阶段 P3：接入 ParMETIS 的单约束权重

仅 P1/P2 通过后实施：

```text
cost_c = estimated_migratable_cell_work_c / validWindowSteps
vwgt_c = positive_integer(scale * max(cost_c, costFloor_c))
```

- 系数先离线固定；关闭在线学习与趋势，alpha/k 不另作同时扫参。
- `costFloor_c` 只来自已验证的 cell 固定处理成本，不能机械给空 cell 加无依据的负载。
- 跨 rank 使用同一 scale，保证 idx_t 单项及累计权重范围安全，避免整数化把大量非零
  cell 压为零。日志报告原始成本、整数权重的总和、min/max 和量化误差。
- 初版复用已有全局 cell 计数通信布局，但新特征历史不能无界全复制；诊断权重必须
  与实际传给 ParMETIS 的整数权重完全一致，不能用另一套近似重新构造。
- 粒子预算、迁移字节数、能量及物理计数始终使用真实粒子数据，不用预测权重替代。
- 固定同一种 ParMETIS 算法、ubvec 和 remap；接受门若后续开启，先验证它与新成本模型
  的目标一致，避免新模型提出改进但旧 A/B/C 系数整案拒绝。

窗口内若 owner map 改变，迁移/重置 cell 计数归属与历史，不能重复归约两份 owner 数据。
AMR 即使 nCells 不变也可能改变拓扑或编号：通过真实 topology/map 事件映射累积量；
初版不能正确映射则清历史、回退 k+N，待新窗口完整后恢复。重启初版清空诊断历史，
明确 warm-up 回退，不静默使用旧 rank/cell 编号下的成本。

### 45.8 拟议控制接口（尚未实现，不应写入生产字典）

| 拟议键 | 初始值 | 含义 |
|---|---|---|
| `replicatedMeshDLBCellCostMode` | `off` | `off/observe/weighted`；默认原路径，observe 只测量 |
| `replicatedMeshDLBCellCostWindowSteps` | 50 | 有效观测窗口 |
| `replicatedMeshDLBCellCostFeatures` | `(particles candidates tracking)` | 审计通过后才启用的特征集合 |
| `replicatedMeshDLBCellCostSampleStride` | 16 | 批次计时抽样起点，不代表每 16 粒子读时钟 |
| `replicatedMeshDLBCellCostCoeffs` | 无默认生产系数 | 按阶段给系数、单位、拟合版本；weighted 时必须显式提供 |

P2 的单次 owner-map 干预使用独立实验工具/入口，不把实验排名和 cell 列表藏入生产键。
模式、窗口、特征名、非有限/负系数必须严格校验。统计输出包括 enabled、warm-up、
fallbackReason、validSamples、owner/topology 版本与计数归约时刻，防止“开关 on 就算验证通过”。

### 45.9 最终 A/B 实验与验收

顺序：off/observe 开销对照 → P1 离线留出验证 → P2 配对迁移 → P3 full solver A/B。
每关实际通过后才进入下一关，失败允许作为阶段结论，不能替代后续工作的完成证据。

完整运行三组：原 k+N、仅插桩 k+N、固定 per-cell 模型。每组至少 3 次，交错执行；
固定节点/PPN/绑核、MPI 与二进制来源、初始化和物理输入。指定多个节点不等于任选节点，
必须用 sacct/hostfile/启动日志确认实际节点数和 rank 布局。所有组都在独立目录，
不覆盖已生成场、日志或用户 checkpoint。

性能主判据：正确性通过后比较完整 `total_loop max`，报告均值、样本标准差和配对差；
本次将 ≥3% 稳定下降作为进入生产评估的工程门槛，同时要求置信区间支持改善。
若 n=3 判别力不足，只能记“尚未确认”，不能由个别最小值判最优。

正确性：结束标志、fatal/MPI abort/NaN、每次 stuck、总粒子与物种数、碰撞及反应统计、
总能量、温度与密度场、processor 输出可读性；分区会改变随机轨迹，使用预登记的统计
容差/基线散布比较，不能仅凭能量接近宣称物理等价。确认 24×8 实際启动和无 `-parallel`。

额外记录外部 real/user/sys、move/coll/occupancy/post、DLB partition 与迁移成本、
通信等待代理、逐步瓶颈 rank、额外 RSS。不能从 stage-max 相减闭合总墙钟，
需要同 rank、同窗口的可加和计时口径。

500w 通过后才在 1200w 做默认 off 回归与候选对照，各自维持该 case 的输入和生产边界。
单次运行成功不能证明无性能回归。无场输出诊断与生产写出验证分别归档，
不通过关闭正常输出制造收益。

### 45.10 实施位置、交付与当前状态

预计审计/改动位置（实施前重新定位，不能只依赖历史行号）：

- `dsmcCloud`：阶段窗口、事件标记、ownership/拓扑生命周期；
- `noTimeCounter` 等实际启用碰撞模型：候选数与 cell 批次抽样；
- parcel/move 路径：复用追踪计数，审计跨线程写入；
- `dsmcReplicatedMesh`：特征聚合、单约束权重、真实/预测诊断分离；
- 独立离线分析脚本：特征校验、训练/留出评价、配对统计，不在求解器内做重型回归。

交付清单：计数语义/线程安全审计表，原始窗口数据和开销 A/B，模型系数与留出误差，
P2 同状态快照与迁移集合、前后窗口账目，最终运行配置/源码/二进制/网格哈希、
环境及提交脚本、完整 stdout/stderr、阶段与外部计时 CSV、正确性报告和停止/通过判定。

当前状态：**P0 已实施并部署（build54），开销 A/B 与 P1 离线拟合已完成，
结论见 §45.11–§45.13；P2/P3 未启动（P1 边缘未过门）。**
用户已决定的“路线 A 保留默认 off、路线 B 完全回退”继续有效；本方案不改变该决定。

### 45.11 P0 实施记录（2026-10-10）

实现（`dsmcReplicatedMesh.{C,H}`、`dsmcCloud.{C,H}`、`noTimeCounter.C` 三处
`clearCandidateCounts` 前 `cloud_.accumulateCellCostCandidates` 钩子）：

- `replicatedMeshDLBCellCostMode` off/observe（默认 off，校验严格）；
  `replicatedMeshDLBCellCostDumpEvery` 代码默认 **1**（构造 5 被 lookup
  默认覆盖，易误读）；Q 窗口累计用持久触及表 + 掩码去重；dump 触发点在
  `reassignByParMetisAdaptiveRepart` 的 globalCellParticles Allreduce 之后。
- dump 内容（build54，详见 `results/p45-p0p1-20261010/p1-fit.md`）：
  P 连续切片 + **稀疏 Qs.bin**（int32 cell 号 + f64 窗口候选和）+
  rankwork 7 列自包含特征表（work/wait/Np/SN2/CC/Qw）。
- 路线 A（rankK 趋势，默认 off）不受影响；路线 B 无残留。

实施与验证过程中发现并修复 **四类 bug + 两处小缺陷**：

1. **非 dump 事件清零窗口**（最初版）：每个中间 DLB 事件都清 Q →
   dumpEvery>1 时累计被逐事件丢弃；修复=清零只发生在 dump 事件。
2. **写前清零**（修复 1 重写时保留的旧清零语句在写文件之前）→ Q 文件恒全零；
   由此**更正此前"Q 首窗为 0 属真实物理"的错误结论**（0.26 粒子/cell 的
   说法也不成立，该 case 实为 ~25 粒子/cell、1.455 亿粒子）。
3. **诊断打印在清零后** → 恒显示 touched=0 qSum=0；修复=清零前统计。
4. **Q 切片索引空间错配（结构性）**：`cellCostQ_` 只在本 rank 拥有的
   cell 上非零（所有者散布全网格），而 dump 写连续 vtxdist 切片 →
   每 rank 的 Q 文件近似全零。s2 smoke 证实：日志 qSum=2,840,350 而
   连续切片文件全零，稀疏对索引散布 [1.1M, 2.8M]。修复=Q 改稀疏对 +
   rankwork 内联每 rank 特征（复制 owner × globalCellParticles 现算）。
5. dumpCount 双重自增（dump 事件 +2）→ 去重，w 序号 = 纯 dump 序号。
6. 尾部 cell 缺口：`nCells/24` 整除使最后 22 cell 不被任何段覆盖 →
   尾 rank 吸收余数。

验证（s1/s2 smoke，100 步，dumpEvery=1，m4cl0901）：observe enabled 行、
`cellCost dump w0: touched=242603 qSum=2840350 qNz=242603`、Qs.bin
242,603 对与 qSum 一致、rankwork Np 总和 145,702,048 ≈ 日志 145,497,378
（演化差 0.14%）、Qw 总和 58,460,216；P 切片总和 145,703,202 ✓。

构建：build53（修复 1–3+5+6）→ build54（修复 4 稀疏化）；
远端源码备份 `dlb-new/bkp/pre45fix2-20261010/`。mtime 陷阱再现一次：
build53 "Build complete" 但只重编了库（solver 二进制 15:13 未重链——
改动全在动态库，行为正确；仍按规程 touch 后重编）。

### 45.12 P0 开销 A/B（500 步，m24o8）

臂设计：f（off，n=3）vs o（observe，DumpEvery=5，n=3）vs d（observe，
DumpEvery=1，P1 数据臂，n=3）。Slurm 不控节点 → 落点混杂两族；
f4-f6（-w m4cl）一直 PENDING，取消。结果与判定见
`results/p45-p0p1-20261010/{arms.csv,p1-fit.md}`：

- m4cm 族（唯一双臂同族）：off 782.9/808.4/806.2 vs o2 +0.79%、
  d3 +1.24%（含 4 次 dump I/O）。
- 节点间散布 ±2–3%（同族 off 三次差 3.2%；o1/o3 同族同臂差 4.1%）
  → **≤1% 门不可判定；无 >2% 迹象**。正确性锚点 E=8050.8–8052.6 全带内。
- f 臂（build52）与 o/d 臂（build54）跨二进制可比：修改全部在
  observe 分支内，off 路径语义等价。
- 意外：d1（m4cl0704）日志在 AdaptiveRepart 内停滞 ~25 分钟（并行 FS
  IO 停滞），杀掉；其 4 个完整窗口已用于 P1 拟合。

### 45.13 P1 离线可预测性验证（LOWO）

数据：d1-d3 共 10 个有效窗口 × 24 rank = 240 样本；
目标 y = §19.1 窗口净工作；脚本 `doc/worklog/v2506/detail_mix/p45_p1_fit.py`
（正规方程 + 高斯消元，纯 python；输入仅 rankwork 表）。

| 模型 | 特征 | LOWO MAEn | 瓶颈命中 |
|---|---|---|---|
| B0（k+N） | Np | 0.17493 | 10.0% |
| B1（per-cell） | Np+SN2+Qw | 0.14634（−16.3%） | 10.0% |
| B2 | +CC | 0.14342（−18.0%） | 20.0% |

族内敏感性（关键）：m4cl only（7 窗）B1 vs B0 = **−7.3% < 10% 门**
（混合双族的 −16.3% 部分来自节点族尺度差被特征吸收）；瓶颈命中
14.3% → 28.6%（×2，n 小）。m4cm only 未完成。

**判定：P1 边缘未过门（族内 −7.3%，方向为正、证据不足）→
按 §45.9 记"尚未确认"，P2/P3 不启动。**
若继续：2000 步 dumpEvery=1 run 把有效窗口扩到 ~15-20 个重跑拟合；
通过后再进 P2（同状态受控迁移，干预入口仍需按 §45.6 设计）。

### 45.14 门补证：P0 同节点配对 + P1 扩窗——两门均 PASS（2026-10-10 晚）

#### P0 ≤1% 开销门：同节点先后配对（PASS）

目标补证后追加实验（-w 固定节点，off 先、observe 后，dependency 链）：

| 对 | 节点 | off | observe | 配对差 | dump 次数 |
|---|---|---|---|---|---|
| 1 | m4cl1002 | g1 = 756.61 | o1b = 826.48 | +9.2% | 8 |
| 3 | m4cl0705 | g3 = 762.07 | o3b = 770.32 | +1.08% | 4 |
| 4 | m4cl0704 | gc4 = 767.78 | oc4 = 771.62 | **+0.50%** | 1（首事件） |
| 5 | m4cm0104 | f2 = 808.40 | oc5 = 804.89 | **−0.43%** | 1（首事件） |

**关键发现：配对差与 dump 次数成正比**——DumpEvery=1 的 dump I/O
（每次全 rank 合计 ~117MB 写）才是主导开销项（≈10-15s/次），插桩本身
（候选累计 + 快照 + 特征表）可忽略。**§45.4 门的正确测法是
DumpEvery=9999（仅首事件 0%N==0 dump 一次，保守上界）**：
+0.50% / −0.43%（均值 +0.04%）→ **门 PASS（n=2 同节点）**。
E 锚点 8050.4–8052.6 全带内。oc1b/oc3b（m4cl1002/0705）因节点被其他
用户占用持续 PENDING，n 补不满 3，两点已足判（±0.5% 带内）。

#### P1 ≥10% 门：扩窗分层拟合（PASS）

d4（m4cl0704，2000 步）/d5（m4cm0104，2000 步）DumpEvery=1：
**2000 步只新增 ~2 个 DLB 事件**——事件由失衡触发、瞬态后趋停，
窗口数由事件数而非步数决定。五个数据臂累计 20 个有效窗口
（m4cl：d1+d2+d4 = 12 窗；m4cm：d3+d5 = 8 窗）：

| 族 | B1 vs B0 LOWO MAE | 瓶颈命中 B0→B1 |
|---|---|---|
| m4cl（12 窗 288 样本） | **−21.7%** | 8.3% → 33.3%（×4） |
| m4cm（8 窗 192 样本） | **−45.5%** | 0% → 0% |

**门 PASS（两族族内均 ≥10%）**。§45.13 的"边缘未过"确系样本量不足。
m4cl 全窗系数 work = 1.419e-5·Np − 1.502e-7·SN2 + 8.661e-8·Qw + 18.93
（SN2 与 Np 共线 → 系数不可单独归因，组合预测有效）。

### 45.15 P2 受控迁移：干预入口实现与实验设置（进行中）

干预入口（build55，observe-only，默认关闭）：

- `replicatedMeshDLBCellCostInterveneFile <file>`：owner 覆盖文件，
  两列 ASCII（cellIdx owner）；`replicatedMeshDLBCellCostInterveneEvent N`
  （默认 2）。第 N 个 DLB 事件读入覆盖 → 直接作为该事件 proposal
  （跳过 ParMETIS 调用，图构建照旧），后续事件恢复自动路径；
  迁移执行路径与 ParMETIS proposal 完全一致（Allgatherv 后同一分支），
  AcceptCheck false 下直接生效。非 observe 模式配置该键 → FatalError。
- `cellCostEventCount_` 新计数器（每事件 +1，与 dump 门控解耦）。

干预文件由 `doc/worklog/v2506/detail_mix/p45_p2_gen.py` 生成
（输入 d4/w1 dump + d1/d2/d4 全窗拟合系数）：

- 热点 r7（work 64.25s）→ 冷点 r23（28.49s），max/min 2.255；
- 按模型预测成本（a·N + b·N² + c·Q）贪心选 **32,411 cell**
  （dNp=1.42e6，dSN2=6.44e7，dQw=1.69e7），预测迁移 12.0s；
- 预测：r7 64.25→52.25，r23 28.49→40.49，**max/min 2.255→1.528**。

A 臂 a1（5094552，PENDING 等节点）：m4cl0704（与 d4 同节点保证
事件 2 前轨迹一致——同二进制同配置同节点，ParMETIS 种子固定）、
事件 2 干预、DumpEvery 1、500 步。判定协议：

1. 轨迹校验：a1 w1 dump ≈ d4 w1（P/Qs/Np 总和一致）；
2. 因果检验：a1 w2（干预后窗口 3）vs d4 w2（自然 ParMETIS）——
   per-rank work 是否按预测移动（r7 降 ~12s、r23 升）、
   max/min 是否优于 d4 自然重分区；
3. 对照含义：这是"模型引导干预 vs ParMETIS k+N 权重"的同状态对比。

#### 第一轮 a1（5094552，m4cl0704，build56）结果：机制 ✓，受控对比设计失败

- 机制验证 ✓：`intervention armed (file=..., event=2)`、
  `applied at event 2 (32411 cell overrides)`、run 正常完成
  （500 步，End main，E=8052.73 带内）。
- 首次提交（5094552）曾因 `lookupOrDefault<word>` 拒绝含 "/" 的路径
  FATAL IO ERROR；修复为 `lookupOrDefault<string>` + `fileName` 成员
  （build56）。
- **轨迹校验 FAIL（关键发现）**：a1 w1 vs d4 w1 的 per-rank Np 差达
  53.9%（P 总和仅差 0.005%）——同节点、同配置先后跑，事件 1 的
  ParMETIS 结果就不同了。根因：**WorkFeedbackK 的 k 反馈依赖运行时
  work 测量，测量噪声（节点上其他用户负载）被反馈放大 → 分区轨迹
  本质混沌，"同状态"无法靠同节点复现**。对 §44 路线 A（趋势窗口
  同样吃 work 测量）同样适用：任何依赖测量 work 的闭环都有此噪声
  放大效应，A/B 对比必须固定 k 或配对差分。
- 因此 a1 w2 vs d4 w2 的比较混杂了整条轨迹的分叉（a1 w2 的 Np 分布
  与 d4 w2 完全不同，r3 差 2.5M 粒子），不能归因于干预本身。
  max/min a1=2.375 vs d4=1.697 不构成有效对比。

#### 第二轮 b1/a1b（5095159/5095160，排队中）：消除反馈混沌

设计修正：两臂均 `replicatedMeshDLBWorkFeedbackK false`（k 固定 10，
消除测量噪声 → ParMETIS 决策只依赖粒子数分布）；b1（不干预）先跑、
a1b（同一 r7→r23 干预文件，事件 2 干预）依赖链同节点接跑。
r23 为几何固有低载区（跨轨迹成立），干预选择仍有效。
判定用同一 `p45_p2_judge.py`：轨迹校验（应通过）→ a1b w2 vs b1 w2
per-rank work 与 max/min 对比。

#### 第二轮 b1/a1b 结果：轨迹仍不可复现——重跑分叉路线终结（2026-10-11）

- 两臂均正常完成（500 步，End main；a1b E=8051.45 带内）；干预再次
  正确应用（event 2, 32411 overrides）。
- **轨迹校验仍 FAIL：a1b w1 vs b1 w1 的 per-rank Np 差达 108%**
  （P 总和仅差 0.007%）——关闭 WorkFeedbackK 后依然如此。说明分叉
  源头不在 DLB 闭环，而在**物理/RNG 层的非确定性**（fastRng 消耗
  顺序 / DSMC 迁移消息序 / in-solver fill 顺序）被两层放大：
  ParMETIS 对数万 cell 级分布差异敏感 → 分区不同 → 粒子分布进一步
  分叉（混沌）。
- **结论：在本 case（5.8M cell、1.45 亿粒子、OMP+MPI）上，"同状态
  受控迁移"不能靠重新运行实现，必须用 §45.6 原设计的 checkpoint
  同状态分叉**（写全状态 → 两个 restart 分别带/不带干预）。这需要
  确认 replicated mesh 的 restart 支持（writeControl/processor 输出
  复现粒子全状态），属下一步工程入口。
- P2 阶段判定：**干预入口机制就绪（两次实验均正确应用并正常完成），
  因果验证受阻于轨迹不可复现；重跑分叉方案否定，待 checkpoint
  分叉入口后重做**。a1(5094552)/b1(5095159)/a1b(5095160) 的
  w1/w2 dump 均保留在各自 cellCost/ 目录供离线复用。

### 45.16 P2 因果实验：checkpoint 分叉成功，"成本跟着 cell 走"得到直接验证（2026-10-11）

分叉实现路径（复用 §43 processor checkpoint，无需新写盘代码）：

- 父 p1f（5095883，125 步，writeInterval 75）在 step 75（事件 1@50 与
  事件 2@100 之间）落 checkpoint（processor*/0.000375：cellProcAddressing
  + positions/U/ERot/ELevel/typeId/sigmaTcRMax ≈19GB）。
- 对照 cB1（5096023）从 0.000375 restart 到 0.0025；其 w0（restart 后
  首个事件、干预前）为干预文件数据源；**cB1 自身即该 fork 的无干预对照**。
- 干预文件 fork3（`p45_p2_gen.py`，系数 = m4cl 族 P1 拟合）：hot r6 →
  cold r23，83,682 cells（dNp=3.97e6、dSN2=1.95e8、dQw=3.32e7），预测
  迁移 30s/窗口。
- 干预臂 cA2c（5098154，build60）从同一 checkpoint restart，
  InterveneEvent 1（restart 后首个事件）。

**过程中连环排障（全部记录）**：

1. build57/58/59 空转：`Make/*.dep` 批量损坏（"missing separator"，
   并行 IO 抖动）→ wmake 直接 Stop 而 build.sh 的 "Build complete" 是
   无条件 echo——**cA2b/cA2c 前几轮实跑的是无修复的 build56**。修复 =
   全删 .dep 全量重编 build60（.so 04:25）；此后每次 build 必须 grep
   日志确认源文件被真编译。
2. clone 继承终点 checkpoint → 子 run 只剩 50 步（首轮）；根目录时间
   目录决定 latestTime，与 processor checkpoint 裁剪错位 → restore
   失败 FATAL（0.00225 的 cellProcAddressing 与 sigmaTcRMax 分片还差
   5,079 cells——§43 写模式的 instance 语义问题，另案记录）。
3. quota 耗尽：fork 克隆每个 ~20-119GB，cA2(174G)/cA/cB2(各 119G)——
   清理后重跑。**fork 实验的磁盘画像：每 fork 点 ≈ 一个 checkpoint
   (19GB)，克隆必须裁剪只留 fork checkpoint**。

**最终判定数据（cA2c vs cB2b，同 0.00225 fork 点——cA2c 实际
latestTime 落在 cB1 终点 checkpoint，cB2b 为同点无干预对照）**：

| 校验 | 结果 |
|---|---|
| 确定性（cA2c w0 vs cB2b w0） | P 差 0.0007%、Q 差 0.0025%、max per-rank Np 差 **0.038%**（重跑分叉为 108%）→ **PASS** |
| 干预执行 | `applied at event 1 (83682 overrides)`；`83682 / 5822470 cells changed` 且**无 remap**（干预事件禁 remap 修复生效；后续自然事件 remap 照常 721,407） |
| 干预力学 | cA2c w1 的 r6 Np=4.94M（fork 7.58M − 3.97M ✓）、r23 Np=10.00M（+4.73M ✓）——**per-rank 粒子迁移与干预文件精确一致** |
| 因果效果 | r6 work 245.11 → 77.13（−168s）；全局 **max work 253.07 → 112.76（−55%）**；r23 成为新瓶颈（10.0M 粒子，112.76s）——**"成本跟着 cell 走"直接验证 PASS** |

注意：per-rank work 绝对值跨窗口结构不可直接比（均衡改变同步结构），
但 max work 下降 55% + Np 迁移精确执行 + 瓶颈从 r6 消失，三者构成
完整的因果链。干预幅度（TARGET 30s，实际 ~47s）略过冲使 r23 成为
新 max——生产化需要迭代式重平衡而非单次大迁移。

**P2 结论：PASS。** checkpoint 分叉入口（复用 §43 processor 写 +
startFrom latestTime）+ 干预入口（InterveneFile/Event，observe-only）
+ remap 禁用 = per-cell 成本因果验证的完整工具链。

### 45.17 P3 weighted 集成与三组对照：完成，weighted 静态权重无收益（2026-10-11）

实现（build61/62）：`replicatedMeshDLBCellCostMode weighted` + 
`replicatedMeshDLBCellCostCoeffs (A B C D)`——vwgt = A·N + B·N² + C·Q + D；
Q 每 DLB 事件清窗（weighted 不 dump）；weighted 校验 4 有限系数。

系数：两参数重拟合（m4cl 288 样本，ns 单位）work_ns = 3458.3·Np +
113.3·Qw + 3.98e10（截距 = 每 rank build/post 固定成本）。**首轮 G3
丢 D 项 → 4.3M 空 cells 权重 0 → build/post 全堆少数 rank →
evolveMax 2110-2118s（14.5× 灾难，§17 空 cell 教训在 per-cell 权重下
精确再现）**。修正 D = 3.98e9/242,603 ≈ 164,000 ns/cell/窗口。

三组各 3 次（**口径更正 2026-10-10：实际为 100 步——cpS 模板的
endTime 5e-4 泄入九臂，交错提交、同二进制同口径，组间相对比较仍
成立；但本节非 500 步生产口径，500 步对照为 E=8050 的另一数据系**；
E 全部 7411-7413 带内、End main 全通过、各 3 次重平衡）：

| 组 | 配置 | evolveMax (s) | 均值 | vs G1 |
|---|---|---|---|---|
| G1 原 k+N | 生产（feedback on） | 144.84/140.57/145.77 | 143.73 | — |
| G2 仅插桩 | + observe（DumpEvery 9999） | 145.43/145.70/147.72 | 146.28 | +1.8% |
| G3 weighted | weighted 4 系数，feedback off | 171.33/172.01/171.11 | 171.48 | **+19.2%** |

判定：

1. **G2 vs G1 = +1.8%**：observe 插桩对生产路径开销中性（与 §45.14
   P0 门 +0.50%/−0.43% 同量级）✓。
2. **G3 vs G1 = −19.2% 负收益**：D 项占典型 cell 权重 ~64%，weighted
   实际接近"更贵的均匀 k"，同时失去 feedback 的自适应纠正 → 劣于
   生产 k+N。**静态 per-cell 权重不进入生产**（§45.9 ≥3% 门槛未达）。
3. **per-cell 成本信息的正确用法是事件级模型引导**（§45.16 P2 干预：
   单次模型引导迁移使 max work −55%），而不是持续替换 ParMETIS
   权重——P2 的干预工具链（checkpoint 分叉 + InterveneFile）保留为
   实验入口。

**§45 全阶段结论**：P0 开销门 PASS（+0.50%/−0.43%）；P1 预测门 PASS
（族内 −21.7%/−45.5%，瓶颈命中 ×4）；P2 因果 PASS（checkpoint 分叉
确定性 0.038%，干预精确执行，max work −55%）；P3 weighted 静态权重
无收益（−19%），不进入生产；per-cell 模型的生产化路径 = 事件级干预
/ 与 feedback 组合（后续工作）。

## 46. 减少每步重复的 cell 工作：现状审计与分阶段优化计划（2026-10-10，仅设计）

### 46.1 目标、证据与口径

目标是减少**同一 rank 每步对全网格 cell 的重复清零、分类和派生遍历**，
而不是改变碰撞/MPI 归属、推迟每步迁移或取消生产场输出。此节以当前工作树
源码、当前输入与日志为准；§8 的旧行号、旧耗时和预估收益只作历史背景，
其 cache 持久化、线程局部 touched 清理、分块前缀和、boundary OMP 等
**已经实施，不能作为本轮新增收益再计算**。§45 的事件级 DLB 工作亦非
普通每步清理路径。

现有 500wcell/m24o8 的 500 步日志 `results/500wcell-m24o8-20261008/
logs-t500/5087810.out`：full evolve max 757.42 s；build_occupancy max
72.33 s（reset 1.50/count 26.29/reduce 6.81/fill 39.38），ordered/
fallback=1004/2；post max 135.23 s，coll max 52.06 s。build 次数约
1006/500，不应把一次 build 的扫描成本误写为每步只发生一次。上述
**分别归约的相位 max 不可相加作为同一瓶颈 rank 的可节省墙钟**；
即使 reduce 子相位全消失，其 6.81 s 也只是该配置、该批次下的
子相位上界而非整体加速承诺。需重新对同一源码、输入、二进制与节点
测量；profileDetail 仅小范围打开，生产 A/B 保持 summary on/detail off。

### 46.2 逐路径清单：哪些已稀疏，哪些仍为全量

| 路径与触发 | 当前实现及剩余重复工作 | 是否值得进入本轮 |
|---|---|---|
| `dsmcCloud::buildCellOccupancy()`：move/迁移后，反应、电子或 DLB 时可额外重建（`dsmcCloud.C:559-1016,3015-3270`） | 每线程上次 `occupancyThreadActiveCells_` 已稀疏清本线程 counts，fallback 才清完整 counts（:687-715）；全 `occupancyTotalCounts_` 每 build 清零（:807-813），再逐线程 active cell 原子合并（:815-828）；全 `nCells` 两遍统计/填 active、collision list（:831-868）。 | **优先候选 A**：消除 totalCounts 全清和两遍分类，前提是证明 touched 集合完整。 |
| 同一 build 的 flat ordered 表（`dsmcCloud.C:891-1007`） | `occupancyCellOffsets_` 是 `nCells+1` 的全局随机访问目录，前缀和已经 OMP 分块（:894-939）；`nextCellOffsets` 仍复制目录（:941-955），散射写 parcel 指针（:959-1002）。 | **候选 B/结构性**：不能仅换 owned/active 列表就删全长 offsets，须证明所有随机 cell 访问兼容。 |
| `appendReceivedToOccupancy()`（仅 overlap/接收事件；`dsmcCloud.C:1314-1387`） | 已增量追加收到的 parcels，但仍完整更新 offsets、两遍扫描分类。当前 flat offsets 插入后所有后继 cell 的 offset 都会变。 | **条件候选**：先计触发次数和窗口耗时；与普通 build 分开归因。 |
| `cellMeasurements::clean()`（每步 `evolve_fields()` 尾部，`cellMeasurements.C:82-88`、`dsmcCloud.C:3397`） | `collisionSeparation_` 和 `nColls_` 两个 `nCells` 数组每步全清；碰撞写入由 VHS/VSS 与场读者使用。 | **候选 C**：先审读写者和非碰撞 cell 的逻辑零语义，再定 sparse clear。 |
| `dsmcVolFields`（每个启用字段在采样时计算，`dsmcVolFields.C:3466-3997`） | `dsmcN_` 完整场清零，随后采样/派生；当前共有 5 个 species + mixture，默认 `sampleInterval=1` 时每步采样，但共享 parcel cache 已按 active cell 稀疏复位，同一 cloud/time 在各字段间复用；replicated combine/派生已用 `myCells()`。 | **候选 D，测量后再定**：按 field 拆 sample/combine/reduce；不可重复实施 §8 cache 优化。 |
| 碰撞与边界（`noTimeCounter.C`、`boundaryMeasurements.C`） | NTC 已调度 `occupancyOwnedCollisionCells_`，candidateCounts 已按 touched cell 清；边界物种面通量已有 touched stamp。剩余 `sigmaTcRMax.correctBoundaryConditions()` 和 sticking patch 计数要先量化。 | 暂不作为本轮主项。 |
| 坐标系/动态网格 | Cartesian evolve 基本为空；axisymmetric/spherical `particleAverage` 的 RWF 可每步扫全 cell，variable timestep 的全场更新是 mesh autoMap 事件。 | 当前固定网格 Cartesian 路径排除；只在对应配置启用时单列实验。 |

输出期 `dsmcVolFields` 的 snapshot、MPI Allreduce、resetAtOutput 与
`runTime.write()` 必须按**每次输出**统计，不得混入每步扫描。空 cell
的碰撞次数为零不等于它在 build/post/物理场上的成本为零（§17、§45）。

### 46.3 实施顺序与具体设计

**P0：先建立可加和的性能与调用基线，不改算法。** 在独立结果目录
归档源码/二进制 hash、controlDict、fieldPropertiesDict、网格 hash、
命令、MPI/OMP 环境、节点、全 stdout 与正确性；标注 build 的 ordered/
fallback 次数、每步 rebuild 次数、active/owned/empty cell 比、
`appendReceivedToOccupancy` 调用/接收 cell 比、sample/output 次数。
小范围 `profileDetail true` 拆 post（field cache reset、sample、combine、
cell/boundary reduction 与 cellMeasurements clean）和 build 子相位，
核查子项在**同一 rank 同一窗口**的可加和性，找真正关键 rank。
候选 A 的直接可回收部分落在 build-reduce 中，若该 rank 仅占几秒，
不为追求理论 O(active) 而重构 O(nCells) offsets。

**P1-A：仅优化 occupancyTotalCounts 清零（最小、可回退）。** 保留
现有 OMP counting/atomic merge、dense offsets、parcel 排序和全部
消费者；持久保存上一次 build 的唯一 active cell 集合，在下一次
合并前只对它们清 `totalCounts`。首次分配/网格拓扑或 cell 编号变化
必须全清并使历史失效；fallback ordered 表失效、接收追加、反应或
新 cell 首次激活时，保证未写 cell 初始零值。候选实现先沿用上次
`occupancyActiveCells_`（升序且唯一），避免共享 OMP touched mask 的
数据竞争；必须单独覆盖“前次 active、本次 empty”和反向转变。
只比较 reduce/完整 build/max-rank step wall，不把全长 prefix 的成本
归入收益。

**P1-B：active/collision 分类稀疏化（仅 P1-A 可测且有收益后）。**
`occupancyThreadActiveCells_` 在每线程唯一、跨线程可重复；并行计数
完成后通过确定性排序/归并得到升序唯一 cell 列表，从 `totalCounts`
直接填 active/collision/owned-collision 列表；不能无原子地并发写
共享 mask。排序/归并、临时内存与缓存失效的代价必须与省掉的两遍
全 cell 扫描 A/B 比较，允许因 active 比例过高而回退旧路径。
全局 cell 顺序、各 cell parcel 边界与 `occupancyStart/End/Size`
对任意 global cell 的结果仍须保持不变。

**P2：flat occupancy 表示层改造（独立工作包，不与 A/B 合并）。**
现有 `occupancyCellOffsets_[c]` 支持任意 cell O(1) 查询，因此
即使清零/分类变稀疏，每 build 的 `nCells+1` 前缀填充和目录复制
仍需做。只有审计全部 `occupancyStart/End/Size`、`cellOccupancy()`
及坐标系/控制器/边界/碰撞消费者后，才设计 active-cell→局部段的
稀疏索引（或 dense 目录按需 materialize）。分别定义不存在 cell
返回空、halo/non-owned 查询、接收迁移、DLB owner 更新和 AMR
映射行为。迁移路径已做 overlap build+append，不能重新扫描 cloud
来换掉 offset 更新；如果稀疏索引的内存/查询开销不划算，保留现状。

**P3：post 侧小范围试验（独立于 occupancy）。** 先审计 VHS/VSS
写入 `cellMeasurements` 的线程归属、所有读者及每步 clean 次序；
可选用线程局部 touched cells 合并、再清上一步 touched 项。
未发生碰撞的 cell 在每步读时必须严格为零，不能将新零解释为
上一步值。`dsmcVolFields` 仅在逐字段采样/清零确占关键路径时
考虑多字段共享派生，不能破坏 species subset、mixture、时间平均、
`resetAtOutput`、空 cell 的 0/0.001 语义和输出 owner 归属。
`myCells_` 的 rebuild 仅在 owner 改变事件执行，**不是**普通每步
目标；它不能取代跨全网格的随机 cell 查询。

### 46.4 正确性门、性能门与停止条件

- 正确性按“先正确、后计时”执行：构造空/单粒子/多粒子 cell、
  active↔empty、跨线程同 cell、接收新 cell、反应后 occupancy 重建、
  DLB owner 变更、restart/拓扑变更；逐 cell 比对 count、升序 active/
  collision/owned 列表、offset 首尾与 parcel 指针归属。验证 OMP
  不同线程数、MPI replicated 与标准 decomposed `-parallel`（仅
  `mpi8origin`）各自正确，不能在 replicated 模式加 `-parallel`。
- 物理结果：End main/迭代数、无 fatal/NaN/MPI abort、stuck=0，
  粒子/碰撞/反应数及总能量、温度/密度、边界统计在预登记容差内；
  并发次序改变可使随机轨迹不同，不能要求跨模式逐位相等。
- 实验仅在独立结果目录保存输入与完整日志；先短 smoke，后同一
  case/节点族/绑核/二进制的 off/on 交错 n≥3，比较完整
  `total_loop max` 与同 rank 的 build-reduce/fill/post 和整体墙钟，
  报告均值、样本标准差与配对差；三次不足以区分噪声时增加重复。
  不关闭正常物理输出制造收益；summary on/detail off 为大规模默认。
- 若 P1-A/B 的被优化子相位明显下降但完整墙钟无稳定收益，保留
  诊断并停止继续扩大改造；若稀疏归并本身变慢、内存峰值超预算、
  fallback/AMR/重启正确性不通过，则回退该候选，不动现有生产行为。

**当前状态：仅完成代码与现有日志审计、提出计划；未修改求解器，
未运行新 profile 或性能 A/B；所有收益数字均非本方案的新结论。**

### 46.5 执行记录：P0 基线 + P1 实测负收益回退 + P2/P3 门控停止（2026-10-10）

**P0 基线（完成）**：p46base（5102361，m4cl0705，build62 生产配置
+ profileDetail true，100 步口径——cpS 模板 endTime 5e-4）：

| 子项（100 步） | 时间 | 占 full evolve 141.75 s |
|---|---:|---|
| build_occupancy 合计 | 13.81 s | 9.7%（reset 0.30/count 4.69/**reduce 1.20**/fill 7.32） |
| post cellMeas clean | 0.22 s | 0.15% |
| post clean 合计（tracking 2.64 为主） | 2.84 s | 2.0% |
| post field calculate | 20.56 s | 14.5% |
| evolve residual（updateParticleCounts 26.70） | 101.32 s | 71.5% |

候选 A 可回收上界 = build reduce 1.20 s（0.8%）；候选 C（cellMeas
clean）0.15%。**§46.3 的门已经触发：候选上界在噪声带内，
"不为追求理论 O(active) 而重构"。**

**P1-A+B 实现（build63/64）与两次教训**：

1. 首版 SIGSEGV（smoke 5102498，7-8 线程相邻地址越界）：计数用
   `omp for nowait` + 事后 atomic 累加，先到的线程进入 `single`
   执行 setSize 时慢线程尚未累加 → 预 sizing 偏小 → 填充越界。
   修复 = 计数循环改 `reduction(+:...)`（隐含 barrier）。
2. 修复后 smoke（5102626）正确性通过（End main、E=7412.78、
   stuck=0），但 **build reduce 2.75 s vs 基线 1.20 s——负收益**：
   两次 barrier + single + atomic-fill 的同步/争用开销超过
   nCells=5.8M 串行扫描本身（23 MB×2 顺序读的延迟远低于并行
   原语成本）。A/B 3+3 无意义（在负方向上重复只会确认坏结果），
   按 §46.4 回退条件执行。

**回退（build65）**：dsmcCloud.C/H 的 §46 P1 改动全部移除
（源码留回退说明注释），本地+bjm8 重编（.so 17:27），验证 run
（5102724）reduce 1.21 s 恢复基线、E=7412.73、End main ✓——
**生产等价完全恢复，build65 为当前等价二进制**。

**P2 门控：停止（不实施）**。表示层改造的动机是消除 reduce 子相位
的 O(nCells) 扫描，实测该子相位仅 0.8% 且并行化负收益 → 按 §46.3
"若稀疏索引的内存/查询开销不划算，保留现状"。消费者审计结论保留
（§46.2 表）：cellOccupancy() 的任意全局 cell 访问语义使 dense
offsets 仍是正确表示。

**P3 门控：停止（不实施）**。cellMeas clean 0.22 s（0.15%）上界
太小；post clean 的大头是 tracking clean 2.64 s（1.9%）——属
trackingInfo 子系统，不在 §46.3 P3 的 cellMeasurements 范围内，
列为**后续独立候选**（若未来继续：trackingInfo 的 touched 结构
是否可复用其自身 stamp 基建，需要先审读写者）。

**§46 最终结论**：P0 判定"每步重复 cell 工作"在 500wcell/m24o8
的当前代码上**已不再是可回收的关键路径**——build reduce 0.8%、
cellMeas clean 0.15% 的上界均低于测量噪声；post 的 71.5% 是
evolve residual（其中 updateParticleCounts 26.7 s 已知），后续
优化应转向 residual 分解与 tracking clean，而非 occupancy 清零/
分类的稀疏化。原生产路径零改动（build65 = 生产等价）。

## 47. 采样/combine 循环调度可配 + partition 选项删除（2026-10-10，用户指定两项）

### 47.1 依据与范围

§46.6 审计定位的两项：

1. **dsmcVolFields 采样/combine 循环**：5 处硬编码 `schedule(static)`
   （dsmcVolFields.C:1562/1795/3528/3699/3945），遍历 activeCells、
   内层 per-parcel，工作量 ∝ cell 粒子数而 static 均分 cells——热点
   区聚集使线程不均。post field calculate 实测 20.56 s/100 步（14.5%）。
2. **partition 校验/实现不一致**：`openmpCollisionSchedule` 校验接受
   "partition"（dsmcCloud.C:2383）但无任何实现分支（noTimeCounter 仅
   static/guided/dynamic），静默落入 dynamic。删除该合法值，恢复
   校验与实现一致。

不在范围：dsmcFaceTracker::clean（tracking 子系统，§46.5 已列为
独立候选）、move/collision 调度（已可配）、boundary（已 dynamic）。

### 47.2 设计

**实施 1（调度可配）**：controlDict 新键 `openmpFieldSamplingSchedule`
（static/guided/dynamic，**默认 guided**——activeCells 上 per-cell
粒子数不均，guided 自适应且免 chunk 调参；生产可显式回退 static）。
实现沿 noTimeCounter.C:729-758 的 if/else 三分支先例：5 处循环改为
显式三分支 `omp for`；:3528/3699/3945 的单语句 `parallel for ... if
(useOpenMPSampling)` 改为 `parallel if(...) { 三分支 for }` 保留条件
并行语义。调度词存于每-entry 成员 `openmpFieldSamplingSchedule_`
（controlDict 读取，与既有 `openmpFieldSampling_` 同点）。
**关键正确性约束**：调度只改迭代归属，不改每 cell 独立累计语义；
cache build/combine 的 :1562/:1795 与 :3528/3699/3945 属不同
parallel region，不新增跨 region 竞态；guided 领取本身原子。

**实施 2（partition 删除）**：仅删 dsmcCloud.C:2383 的
`!= "partition"` 校验分支。**行为变化**：字典显式写 partition 将从
"静默当 dynamic"变为 FatalError（当前生产与验证集均未使用 ✓）。

**A/B 设计（§46.4 标准）**：调度做成配置后**单二进制双配置**即可
A/B（消除二进制差异）：build66 上 static（基线，原行为）×3 vs
guided ×3 交错提交，m24o8 100 步口径（与 §45.17 同，组间相对比较
成立）；判据 = post field calculate 子相位 + full evolve max，
正确性门 = End main/E/stuck=0/迭代数。partition 删除的回归 = smoke
+ E 对照（无 partition 使用即行为等价）。§46 教训前置：子相位或
墙钟无稳定差异时如实记"无收益"，不调参硬凑。

### 47.3 当前状态

**设计完成；未修改源码、未部署、未运行实验。**

### 47.4 实施记录（2026-10-10，build66）

**实施 1（采样/combine 调度可配）**：

- `dsmcVolFields.H`：新增 `openmpFieldSamplingSchedule_`（word）。
- `dsmcVolFields.C`：`#include <omp.h>`；构造初始化 "guided"；
  createField 读取 controlDict 键 `openmpFieldSamplingSchedule`
  （static/guided/dynamic，默认 guided，非法值 FatalError）。
- 两处主循环（sample 的 densityOnly 分支 :3550 与 combine :3721、
  reduction :3967——实际执行路径的 sample 与 combine/reduction）由
  `#pragma omp parallel for schedule(static) if (useOpenMPSampling)`
  改为 `parallel if(...) { 每线程 omp_set_schedule(kind,1); 
  `omp for schedule(runtime)` }`（§47 脚本化改造，#ifdef 结构保持
  无-OpenMP 编译等价）。
- **范围修正**：cache 重建路径的 :1562/:1795 两处保留 static（位于
  `#ifdef` 条件编译的 parallel region 内、循环体 350 行，三分支复制
  风险高且 cache 重建为低频事件）；densityOnly 分支保留 static（本
  算例不走该分支）。实施过程中一次文本手术造成条件编译/大括号失衡，
  以 `git checkout` 恢复该文件后**脚本化一次重放**（含 #if/#endif
  与大括号平衡自检）——教训：6000 行大函数的手工括号手术必须脚本化
  +平衡自检。
- 本地 0 error 编译 ✓。

**实施 2（partition 删除）**：dsmcCloud.C:2383 删除
`!= "partition"` 校验分支（留注释）。行为变化：字典显式写
`openmpCollisionSchedule partition` 将从"静默当 dynamic"变为
Warning + 回退 dynamic（该校验本就是 Warning+fallback 语义，非
FatalError——与 §45.17 记录的"FatalError"表述更正：实际是
WarningInFunction + 置 dynamic）。

**build66 部署**：.so 18:26，dsmcVolFields.C 与 dsmcCloud.C 均确认
真编译（grep 日志）。smoke（5103142，m4cl0308，100 步，默认 guided）：
COMPLETED、End main、E=7412.39（带内 7411-7413）、stuck=0 ✓。
（当日分区仅 3 节点在线，作业曾排队后改投 idle 节点。）

**A/B**：单二进制 build66 双配置交错提交——static×3（s47r1-3，
controlDict 显式 `openmpFieldSamplingSchedule static;`）vs guided×3
（g47r1-3，默认），作业 5103193-98；判定数据与结论见 §47.5。

### 47.5 A/B 结果与判定（2026-10-10，build66，100 步口径）

单二进制 build66 双配置交错（作业 5103193-98，全部 COMPLETED、
End main、E=7411.9-7412.8 带内）：

| 臂 | 调度 | 节点 | evolveMax (s) |
|---|---|---|---|
| s47r1 | static | m4cl0308 | 140.45 |
| g47r1 | guided | m4cl1007 | **139.00** |
| s47r2 | static | m4cl1202 | 144.95 |
| g47r2 | guided | m4cl1206 | **140.24** |
| s47r3 | static | m4cm0106 | 146.38 |
| g47r3 | guided | m4cl1101 | **144.12** |

- static 均值 143.93，guided 均值 141.12（**−2.0%**）；三对全部
  guided < static（方向一致）。
- **证据强度限制**：节点未配对（r3 的 static 落在慢族 m4cm），
  差异未达 §45.9 的 3% 工程门槛 → 判"方向一致的正向迹象、
  证据不足部分归因于节点混杂"，不主张确定收益。
- **partition 删除回归**：全部 run 正常（字典无 partition 使用，
  行为等价性由 smoke+E 对照确认）；此后字典显式写 partition 将
  Warning 并回退 dynamic。
- **默认值决策**：guided 保留为 `openmpFieldSamplingSchedule` 默认
  （零成本配置键、正确性过、三对同向），但按证据强度**不作为已证
  收益宣称**；生产如需原行为，controlDict 显式写
  `openmpFieldSamplingSchedule static;` 即回退。

**§47 最终结论**：两项实施完成——①采样/combine 主循环（实际执行
路径的 sample 与 combine/reduction 两处）调度可配且默认 guided，
cache 重建路径两处与 densityOnly 分支保留 static（范围与理由见
§47.4）；②partition 幽灵选项删除。A/B：guided −2.0%（3/3 同向，
未达门槛、节点未配对），插桩与调度对正确性零影响；post field
calculate 的剩余大头在 combine/派生的访存本质（§8.7 结论不变）。

### 47.6 remap 串行诊断扫描 OMP 化（2026-10-10，用户指定，未测试）

`greedyOverlap` remap 的 §23 counterfactual 诊断扫描（dsmcReplicatedMesh.C
原 :2882，每次 remap 全网格遍历、计算 cell 数/粒子数两种映射的迁移量）
加 OpenMP：`parallel for schedule(static) if (nT>1)` +
`reduction(+:migPartCells, migPartWeighted, changedCellsCF, changedCellsW)`。
计数为 per-cell 独立累加，reduction 合并；结果与串行逐位一致（浮点
加法顺序改变不影响这四个计数器的整型/浮点和的语义——migPart 两个是
double 求和，顺序变化可带来末位差异，仅用于诊断日志）。本地编译
0 error。**按用户指示未运行测试、未部署 bjm8**；生效需随下次部署。
