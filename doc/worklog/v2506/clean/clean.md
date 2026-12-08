
# 1. 分析

三个只读审计代理已完成，报告很厚。我先逐条核对所有 high 级结论（行号、原文、语义），避免把误读直接转述给你。

## 审计范围与方法

- 代码：本轮累计改动 `git diff HEAD` 覆盖 11 个文件、+7491/−984 行；重点通读 `dsmcReplicatedMesh.{C,H}`、`dsmcCloud.{H,C}`、`Cloud.C`、`dsmcParcel.{H,C}`、`dsmcVolFields.{H,C}`、`noTimeCounter.C`、`dsmcFoam+.C`。
- 方式：3 个只读审计代理按文件分工 + 我对**每一条 high 结论逐条回到源码核对**（行号、原文、OpenFOAM 语义）。下面 ✅ 表示我已亲自核实，⚠️ 表示审计代理报告、我未逐条复核。
- 未修改任何文件、未重新构建。

## 结论摘要

**有 4 处会让"实验结论本身"失真**（不是普通风格问题）：§44 趋势项恒为 0、§45 weighted 的 Q 索引空间错配、DLB 后 per-rank 诊断表的 MPI 类型不匹配、增量 occupancy 的校验成本既默认开启又不在现有分项计时里。另有 6 处会造成**物理状态或物理量错误**（stuck/tracked 跨迁移丢失、空 cell 幽灵累计、gathered 写模式丢粒子等）。冗余/不清晰问题集中在一批"只写不读"的字段、重复实现和与注释不符的全局状态。

---

## 一、会直接影响实验结论的问题（建议优先处理）

### ✅ H1. §44 趋势项恒等于 0（`rankK` 实际只做了比例反馈）

`src/lagrangian/dsmc/replicatedMesh/dsmcReplicatedMesh.C:3517` 与 `:3544`

```cpp
trendPrevBarE_ = barE;          // 3517：先覆盖历史
...
const scalar dRaw = (barE[r] - trendPrevBarE_[r])/max(dSteps, 1);   // 3544：恒为 0
```

`List::operator=` 是深拷贝，赋值后两者逐元素相等，因此 `q += Gd*H*d` 永远加 0。上面 3515-3516 的注释恰好写着"必须存为**下一窗口**的历史"，即赋值应在 `d` 计算之后。

影响：`TrendMode rankK` 退化成"长窗口比例反馈"，worklog §44 里 `Gd=0` vs `Gd=0.25` 的消融（结论"趋势项墙钟中性"）是**假阴性**——功能从未真正生效过。这条直接决定 §44 的结论是否成立，建议先修再重跑那组消融。

### ✅ H2. DLB 后 per-rank 诊断表：`MPI_Allgather` 收发类型不一致

`dsmcReplicatedMesh.C:3702-3713`（触发条件 `dlbProfile && postDLBSnapshotCountdown_>0`）

```cpp
MPI_Allgather(myLabels, 5, MPI_DOUBLE, snapLabels.data(), 5, MPI_INT, MPI_COMM_WORLD);
```

`myLabels`/`snapLabels` 都是 double，收端却写 `MPI_INT`。同文件 `4493-4502` 的另一处同表 Allgather 用的是 `MPI_DOUBLE`，可确认是笔误。后果：打开 `replicatedMeshDLBProfile` 时要么 MPI abort，要么写坏表、后续按 double 读全是垃圾。仅诊断路径，但**所有依赖该表的 DLB 调参观测都不可信**。

### ✅ H3. §45 `weighted` 模式的 Q 用错了索引空间

`dsmcReplicatedMesh.C:2325-2327`

```cpp
const label gi = myStart + i;                                   // ParMETIS 连续切片
const double q = (gi < cellCostQ_.size()) ? double(cellCostQ_[gi]) : 0.0;
```

`cellCostQ_` 只在**本 rank 拥有/触及**的 cell 上累加（`accumulateCellCostCandidates`，全仓无 MPI 汇总；`3257-3262` 的注释自己已诊断出这个错配，dump 路径改成了稀疏输出，但 vwgt 读取没跟着改）。24 rank 下约 96% 的 cell 在别人的切片里读到 0，`weighted` 实际退化成 `A*N + B*N² + C*D`。这很可能就是 worklog §45 "weighted 无收益"的原因。

### ✅ H4. 增量 occupancy：缺范围校验 + 校验默认开启且不在分项计时里

- `dsmcCloud.C:1203-1210` / `1310-1320`：`appendReceivedToOccupancy` 对 `received[i]->cell()` **不做** `0<=cell<nCells` 校验（同文件 `buildCellOccupancy` 的每个 parcel 都做了）。越界 cell 会让 `lower_bound` 返回 `end()`，随后 `cursors[a]` 越界读并写 `occupancyOrderedParcels_[garbage]`；默认开启的 validation 在越界写**之后**才报错。
- `dsmcCloud.C:1171-1177`：`replicatedMeshOverlapBuildValidate` 默认 **true**；校验体（`1422-1522`）每次分配 `refCounts(nCells)+refOff(nCells+1)+refOrdered(N)`，做两遍全 cloud 遍历，再对每个 cell 做 O(k²) 成员比对。
- 计时归属：该调用在 `flatMigrateFinish`（`7266-7268`），只计入 `migrationWallTime_`；`dsmcMigAppendWall_`（§35 的 `append*` 列）只在同步 chunk 路径累加（`6150`）。**所以现有 profile 看不到这块成本**，而现场配置 `replicatedMeshDelayedReceive true` 正是走这条路。

### ✅ H5. `dsmcVolFields` 稀疏清零 + 全 cell combine → 变空 cell 的"幽灵累计"

`dsmcVolFields.C:1135-1144` 只把 `touchedCells = occupancyActiveCells()`（当步有粒子的 cell）交给 `resetFields()`；而 combine 循环（`4251-4256` 循环头、`4290` 起读 `sharedSampleCache_.dsmcN[type][cell]`、`4441` 起无条件累加）遍历的是 `myCells()`/全部 cell，**没有空 cell 跳过**。于是"上一步有粒子、本步变空"的 cell 保留旧样本值，并且每步再累加一次；输出场是累计均值，这类 cell 的值按 1/N 衰减但永远不归零。

注释 `4227-4230` 写的 "empty cells contribute nothing" 只有在这些 cell 从未有过粒子时才成立，与实现不符。影响面：后处理物理量（rhoN/T/U/p 等）系统性偏高，不回灌求解器。空 cell 越多的算例（稀薄区、尾流）越明显。

### ✅ H6. `TransferData` 不含 `stuck_`/`tracked_`/`origProc_`/`origId_`，迁移即丢状态

`dsmcParcel.H:1543-1558` 的 `TransferData` 只有 position/cell/tet/U/RWF/ERot/ELevel/typeId/newParcel/classification/vib；而迁移分类（`dsmcReplicatedMesh.C:5700-5760`、异步路径 `6889-6940`）**不过滤 `isStuck()`**，`unpackTransfer` 用默认构造重建（`stuck_=nullptr`、`origProc_=myProcNo()`、`origId_` 重新取号）。

`StuckParcel`（`dsmcParcel.H:241-255`）保存的是壁面温度、patch/face、壁面切向/法向与前一次相互作用动量——丢失后，粘附在壁面的分子会在 DLB 后变成自由分子（对该 fork 的 sticking/diffuse 壁面是物理错误）；tracer 状态与粒子 ID 同样丢失（影响后处理与重启可比性）。这是**既有设计缺陷**，不是本轮引入，但 `TransferData` 的完整性正是本轮多次碰到的主题。

### ✅ H7. `gatherParcelsToRank0`：`DynamicList(n)` 的 size 语义 → gathered 写模式静默丢粒子

`dsmcReplicatedMesh.C:8004-8011`

```cpp
DynamicList<char> buf(s.size());   // v1706: capacity=n, size=0
forAll(s, si) { buf[si] = s[si]; }
label sendSize = buf.size();       // 恒为 0
```

`DynamicListI.H:36-46` 确认构造后 `List::size(0)`。结果：非 0 号 rank 已 `cloud_.clear()`，`sendSize==0` 不发送，rank 0 收不到任何数据。`git show HEAD` 同一段代码一致 → **既有缺陷**；AGENTS 规定生产用 `replicatedMeshWriteMode processor` 所以平时不触发，但一旦有人用 `gathered` 就会静默丢粒子。

### ✅ H8. `dsmcVolFields` 收尾 profiling 在串行运行时调用 MPI

`dsmcVolFields.C:6655-6669` 的 `maxWithRank` 直接 `MPI_Allreduce`/`MPI_Comm_rank`，无 `MPI_Initialized` 守卫（同文件 `75-80` 的 `sumReduceField` 就有）。触发条件 `profileDetailEnabled_ && !finalProfilePrinted_ && time>=endTime`；**串行 + `profileDetail true`（小算例调试的常见组合）就在 endTime 踩未定义行为**。

### ✅ H9. 采样探针 checksum 在空线程缓冲上 `size_t` 下溢

`dsmcVolFields.C:2342-2344`（另一分支 `2363-2365` 同）

```cpp
const size_t nb = size_t(bufPtr->size())*sizeof(ExtractRecB) - 4;
```

`bufPtr` 是该线程本 block 的打包缓冲；某线程本 block 一个候选都没有时 `size()==0` → `nb = SIZE_MAX-3` → 从 `begin()` 起近乎无限越界读（必崩）。仅在 `sampleOffloadProbe true` 时触发。

### ✅ H10. `abs()` 作用在 scalar 上被解析成整数 abs（编译告警已证实）

`dsmcParcel.H:854`

```cpp
if(abs(nw[dim]) > SMALL)
```

整库无 `abs(scalar)` 重载，`<cstdlib>` 的 `abs(int)` 胜出 → `nw[dim]` 先截断成 int。单位法向的分量一般 <1，于是**斜壁面的分量一个都不会翻转**，`distanceTravelled_`/MSD 统计错。构建日志：`dsmcParcel.H:854:28: warning: using integer absolute value function 'abs' when argument is of floating point type`。既有代码，影响面是多孔介质/反射膜后处理。

---

## 二、冗余 / 计时漏路径 / 一致性（不影响物理，但会误导判断）

| #   | 位置                                                           | 问题                                                                                                                                                                                                                                     | 置信 |
| --- | -------------------------------------------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | ---- |
| M1  | `dsmcCloud.C:3140-3149` + `dsmcReplicatedMesh.C:6348-6359` | `offPrep1_/offSx1_/offMig1_/offSent_/offRecv_/...` 只在**同步**迁移路径赋值；异步 overlap（现场配置）不写也不复位 → probe CSV 的 mig 列全是 -1 或幻影值                                                                         | ✅   |
| M2  | `dsmcReplicatedMesh.C:6150` vs `7266-7268`                 | §35 `append*` 列不含异步路径的 append+validation（见 H4）                                                                                                                                                                             | ✅   |
| M3  | `dsmcReplicatedMesh.C:8739-8743`                             | `singlePairSync` 分支 `nSel` 既无 `capN` 也无 `nSel<=0` 检查（greedy 分支两者都有）；`nSel*sizeof(TransferData)` 用 int32 `label`，极端值下溢出成负容量                                                                      | ✅   |
| M4  | `dsmcReplicatedMesh.H:129/199/284/389`、`dsmcCloud.H:195`  | 只写不读/恒定的"假指标"：`autoRebalanceWriteWallTime_` 从未赋值（报表里永远是 0）、`offMig0_`、`trendWindowsSinceReset_`、`offloadRecvTotal_`；`tsStepEnd_` 只是 `tsPostEnd_` 的别名（CSV 的 `step1` 列与 `post1` 恒等） | ✅   |
| M5  | `dsmcReplicatedMesh.H:202-203`                               | `offloadDumpTaskCells_`、`offloadDumpFile_` 全仓零使用（机械扫描 197 个成员中仅这 2 个）                                                                                                                                             | ✅   |
| M6  | `dsmcCloud.C:1136-1143`                                      | 注释写 "File-static"，实际是**外部链接的全局变量**（匿名 namespace 在 225 行已闭合；`nm` 可见 `B dsmcOverlapOccCurrent_`）。同名符号有 ODR 风险，且与 worklog 的"file-static"设计描述不符                                      | ✅   |
| M7  | `dsmcReplicatedMesh.C:7256-7264`                             | 同一段 "Incremental occupancy update" 注释重复两遍（后一版是修正版）                                                                                                                                                                     | ✅   |
| M8  | `dsmcParcel.C:397-400`、`dsmcReplicatedMesh.C:8873/8890`   | 同一"safe"谓词 3 份拷贝，且**时间步来源不同**（parcel 用逐 cell `deltaTValue(orgCell)`，mesh 用统一 `deltaTValue()`）→ 非均匀 dt 算例两处判据会不一致                                                                         | ✅   |
| M9  | `dsmcReplicatedMesh.C:2346-2366`                             | `adjwgt` 每个内部面都算一遍，但 `PartKway/AdaptiveRepart` 的第 5/6 实参都是 `nullptr`（`wgtflag=2`），纯浪费                                                                                                                     | ✅   |
| M10 | `dsmcReplicatedMesh.C:2568-2583`                             | `globalVWgt` 诊断声称 "matching the vwgt passed to ParMETIS"，实际空 cell 的 `positiveWeight` 语义、`kR` 取整、weighted 模式公式都对不上 → ParMETIS chain 表可能误判                                                              | ✅   |
| M11 | `dsmcReplicatedMesh.C:8939/9121`                             | `dumpOnly` 保存裸指针，跨过 `Cloud::move` 后解引用；若边界模型在 move 中删除粒子即悬垂（需确认 dump 步骤是否会命中删除窗口）                                                                                                         | ⚠️ |
| M12 | `dsmcCloud.C:3765`                                           | 唯一一处 `migrateFinish()` 分支后没有复位 `dsmcOverlapOccCurrent_`（当前因 begin 后同步 finish 而不可达，属"未来重构即爆"的隐患；`3673` 已有一次手工补丁）                                                                         | ✅   |
| M13 | `noTimeCounter.C:222-284`                                    | rank 表 `MPI_INT` 承载累计 `label`（同一函数自己在 234-236 行承认 int32 会在约 10 步溢出，moveDetail 已换 double，这两个累计量没换）；`localMoveDetail[2]` 与 `localScalarValues[4..5]` 完全重复且 `(void)` 掉                 | ⚠️ |
| M14 | `dsmcCloud.C:3157-3158`                                      | `label taskBytes = 2*offSafeP_*sizeof(TransferData)`：`offSafeP_` 上百万即 int32 溢出（同文件已有"int32 在 1200w 规模溢出"的教训）                                                                                                   | ⚠️ |

## 三、可读性 / 魔法数（低）

- 桶数 12（`dsmcCloud.H:203-208`、`dsmcParcel.H:1060-1062`、`dsmcParcel.C:346`）与 `min(b, label(11))` 多处字面量；`profileValues[20]/[23]`、`row[17]` 等裸下标（35 处，语义正确但易错）。
- `dsmcVolFields.C:4005-6721` 的 `calculateField()` 约 2717 行、内含三份 500+ 行大块，职责混杂；同文件 `4517-4567` 与 `4932-4982` 是逐字重复的归约公式；`4242-4251` 与 `4505-4514` 重复的 schedule 选择块。
- `dsmcReplicatedMesh.C:8121-8158/8341-8362` 报表裸下标；`4100/64/7` tag 常量；`offloadDispatchRate_(60e-9)` 等无注释魔法数。
- `dsmcCloud.C:1139` 的 `tsStepEnd_`、`offloadHdrBuf_` 里塞 6 个 `int`（类型与用途不一致）等。

## 四、已核实**不是**问题（避免误修）

- `dsmcFoam+.C:396` 的 `setLastStepWallTime(wallElapsed(loopWallStart))` 放在 `loadBalanceCheck()` 之后是**一步滞后设计**，`.H:490-526` 有明确注释，不是 bug。
- DLB wall/wait 配对、`poster` 归因（`dsmcReplicatedMesh.C:7623` 附近）在异步路径上偏大属已知口径问题，不是数据错误。
- `dsmcVolFields.C:4852-4920` owned 模式跳过 per-cell 跨 rank 求和是正确的（每 cell 唯一 owner）。

## 五、建议的修复顺序（未执行）

1. **H1**（一行移动）→ 修完必须重跑 §44 `Gd=0/0.25` 消融，否则现存"趋势中性"结论无效。
2. **H2**（`MPI_INT`→`MPI_DOUBLE`，一行）→ 恢复 DLB 诊断表可信度。
3. **H3**（Q 全局化或明确禁用 `weighted` + 多 rank），并复核 §45 结论。
4. **H4**（补 cell 范围校验；`replicatedMeshOverlapBuildValidate` 默认改 false 或改为抽样；把 append+validation 计入 §35 分项）。
5. **H5/H6/H10**（物理量/状态类）：空 cell combine 加零值跳过或用"上一步 ∪ 当前步"清零；`TransferData` 补 stuck/tracked/ID 或迁移后 `relocateStuckParcel`；`abs`→`mag`。
6. **H7/H8/H9**（路径级崩溃/丢数据）：`gatherParcelsToRank0` 的 `buf` 改用 `setSize`/`append`；`maxWithRank` 加 `MPI_Initialized` 守卫；checksum 空缓冲跳过。

需要我按这个顺序开始改（每步单独提交、保留可回退边界），还是先把某一条做成最小复现验证？

# 2. 第一轮计划

本节记录 2026-11-01 的复核结论与完整清理流程。**状态：仅完成源码审计与计划整理，以下修复、构建、复现和性能实验均未在本节执行。** 第一节保留为原始审计报告；涉及范围、原因和修复顺序的更正以本节为准，不能把第一节的全部 high 标签直接作为已完成实验验证。

## 2.1 收尾目标与工作边界

当前可以结束新增性能机制探索，但尚不能直接冻结源码用于论文正式测试。第一轮目标是恢复生产物理正确性、诊断可信度和同步/异步计时的一致性，再清理无行为影响的冗余。

- 优先顺序：生产正确性 → 诊断与计量 → 实验机制修复或明确禁用 → 低风险代码整理。
- 不重新开启 extra 执行、配对复制扩容、LB4OMP 或新型 DLB 权重研究。
- 不把关闭校验、减少输出或更改物理模型当作正确性修复。
- 不把修复带来的耗时变化直接称为性能优化收益；修复前的错误计算不能作为合法物理解的性能基线。
- 每个行为修复形成独立补丁及证据边界；纯整理与行为修复分开。保留所有现有暂存、未暂存、未跟踪文件和历史有效结果，禁止用整体 checkout/reset 覆盖用户工作。
- 本节不要求为注释、死字段等低风险整理专门编写性能测试。测试针对真实不变量、缺陷触发路径和最终生产候选。

## 2.2 用户指定的算例与 controlDict 标准

**性能算例及生产 controlDict 配置标准：**

```text
/publicfs01/fs1-m8/home/m8s000774/users/xiao_chen_xiang/611/dsmcFoamPar/v1706/dlb-new/case/ltz-paper/ocm-moss3d/500wcell/m24o8
```

**正确性验证模板：**

```text
/publicfs01/fs1-m8/home/m8s000774/users/xiao_chen_xiang/611/dsmcFoamPar/v1706/dlb-new/case/pal-phd-3.3.1-react/template/mpi16_omp4_check
```

实施时现场读取并冻结两目录的真实文件、启动命令及当前日志。本节没有读取远端配置，不把目录名或旧快照当成当前 rank/thread 数、endTime 或完整控制项的证明。

1. 性能臂从 m24o8 独立复制，基线 controlDict 以该目录当前配置为准；先保存原件与 hash，再生成逐臂配置差异。不得用 orion105km、results/1200wcell 或历史“最优配置”覆盖这一标准。
2. 正确性臂从 mpi16_omp4_check 独立派生，保留其反应模型、物种、边界、网格及初始状态。涉及通用求解器/DLB/迁移开关时，对照 m24o8 的生产语义逐项映射并保存差异；不把性能算例的时间步、线程数或物理参数整份移植过去。
3. 串行、纯 MPI、小粒子集合、sticking/tracer、非 flat gathered、非均匀 dt 等专门复现，均在正确性模板的独立派生目录或最小测试程序中构造，明确哪些设置偏离模板。原始模板不得就地改写。
4. 正式性能默认 `profileSummary true; profileDetail false;`，关闭 moveDetail 和各实验探针；若现场原件不同，将变更显式登记。诊断可单独开启 detail/DLBProfile，不混入正式加速比。
5. 保持真实场计算与输出语义。缩短 endTime 可能使 writeInterval 大于运行跨度，从而走不同的场计算分支；必须检查 `noScheduledFieldOutput()` 及实际输出事件，不能把未执行场计算的短跑当生产回归。
6. 运行前按 AGENTS 核实本仓库二进制、MPI 来源、实际 rank/thread 和绑核；replicated 路径不执行 decomposePar，不加 `-parallel`。环境入口为 `doc/scripts/env.sh`，构建入口为 `doc/scripts/build-dsmcFoam.sh`。

## 2.3 High 项复核及影响范围更正

以下源码锚点对应本次审计快照，后续以函数/符号为准，不机械依赖行号。

| 编号 | 复核与范围 | 必须采取的处置 |
|---|---|---|
| H1 | `trendRankKUpdate` 在计算差分前覆盖 `trendPrevBarE_`，趋势贡献恒为零；`trend=on` 不是数值生效证据 | 保存旧历史，完成计算后更新历史；先做确定性窗口测试。若本轮不保留该能力，明确禁止该模式并撤回相关机制结论 |
| H2 | post-DLB `myLabels/snapLabels` 的 Allgather 收发类型不匹配属实 | 同时核对缓冲类型、MPI 类型和 count；检查该表及对应基线表，恢复可核验诊断 |
| H3 | weighted 直接用本 rank 的 Q 填 ParMETIS 连续切片，缺少正确的数据汇聚 | 保留功能则建立全局 cell ID 到切片的数据交付；否则明确禁止未经修复的多 rank weighted 路径 |
| H4 | received cell 范围未检查，完整 occupancy validation 默认开启，异步 append/validation 缺少对应分项 | 在任何 offsets/数组访问前验证输入；补齐计时；通过正确性门后再调整生产校验策略 |
| H5 | `validFor()` 包含时间；跨步准备保留数组，却清除旧 touched 集合并只清当前 active cells，变空 cell 可能重复贡献旧样本 | 修复缓存生命周期，保留/清除上一批实际写入位置，验证全部消费者，不能只在一个 combine 分支跳过空 cell |
| H6 | flat TransferData 不包含完整 stuck/tracked/身份信息，反序列化按现有构造重建 | 明确所有迁移消费者的状态契约，完整保留或对不支持状态安全拒绝；不能静默重置 |
| H7 | DynamicList 容量构造后 size=0；缺陷位于 `gatherParcelsToRank0()` 的非 flat 分支 | 改为有正确 size 的缓冲或 append；验证 gathered+non-flat、flat gathered 及 processor 模式，不能概括为所有 gathered 必然丢粒子 |
| H8 | `maxWithRank` 没有 MPI 初始化保护；MPI 未初始化的串行路径不合法 | 与工程现有安全归约语义统一，串行返回 local/rank0；MPI 有效时所有参与 rank 按相同顺序归约 |
| H9 | 空线程缓冲的字节数减 4 下溢；整批只减 4 还没有逐记录跳过 padding | 空批合法处理；按有效字段或逐记录的明确有效字节计算 hash，两个执行顺序分支同时修复 |
| H10 | 浮点参数调用未限定 `abs` 的表达式已核对，原报告提供了整数重载告警；本轮未独立重编复核告警 | 使用明确浮点语义，核对目标编译器告警及斜壁面的追踪量结果 |

对第一节的解释另作以下限定：

- H3 的“24 rank 约 96% 为零”没有实际 owner/切片重合统计支持，不能作为测量结果。Q 缺失处的表达式为 `A*N+B*N²+D`，不是 `A*N+B*N²+C*D`；其余 cell 仍可能有 Q。不能把 Q 缺失直接认定为全部性能退化的唯一原因。
- H4 中非法 cell 会先进入 affectedCells，因此不必导致 lower_bound 返回 end；在此前 `oldOff[cell+1]`、块区间计算等位置就可能越界。校验必须置于破坏发生之前。
- H4 的工作并非从总运行时间消失，而是未被现有异步分项完整解释；不能写成“所有 profile 都看不到”。
- H5 的错误判据是空步仍增加虚假样本。正确的历史平均本来就不必在 cell 变空时立即归零；若错误地每步重复累加旧样本，偏差也不一定按 1/N 衰减。温度、速度等比值量的偏差方向不能统称为偏高。
- H5 是否回灌物理解需核对当前 collision/控制模型的场依赖；不能无条件声明“只影响后处理”。
- H6 中 relocateStuckParcel 只能辅助重新定位，不能重建已经没有传输的壁面温度、动量和追踪历史。另须核对 `maxVibModes=4` 的截断语义，禁止不支持模态数被静默丢弃。
- H2 影响范围是该诊断路径及依赖它的结论；独立粒子计数、zero-lag 数据、正常完成的端到端 wall 不因这一条自动全部失效。

## 2.4 C0：冻结现场和建立影响清单

在修复前完成一次证据冻结，输出原始 HEAD、完整 staged/unstaged 差异、相关未跟踪源码/脚本、源文件 hash、本地与远端构建身份、MPI/OpenMP 动态库、两个模板的配置与启动脚本。

建立逐问题记录表：`编号 / 代码锚点 / 触发配置 / 涉及历史 build / 最小复现 / 预期不变量 / 修复补丁 / 验证结果 / 剩余限制`。初始复核状态要区分“源码确定”“条件性风险”“仅原审计报告”，不能用一列 PASS 代替。

先确认生产标准是否开启 delayed receive、overlap build、完整 validation、profile、特殊壁面、tracked、gathered 和实验权重。只修改命中本轮问题的路径；不借此扫描性重写全部大函数。

## 2.5 C1：生产正确性修复与最小复现

### C1a：H5 缓存清零生命周期

优先复现一个 cell 的“有粒子 → 空 → 再有粒子”，并对共享缓存同时服务 species/mixture 的情况核对每步样本和累计器。简单参考实现可完整清零后采样，作为正确性 oracle，不作为性能候选。

修复方向：把缓存存储兼容性、时间有效性、能力升级与 touched 生命周期分清。对复用数组先清上一批实际写入的 cell，再建立本批 touched 集合；如采用前后集合并集，也必须保留旧集合直到清零完成。能力升级、新分配、owner 变化和多消费者复用都要有定义。

验收：空步的粒子数/质量/动量/能量采样增量为零；历史累计与参考一致；空场派生分母安全；species/mixture 一致；DLB 和实际输出前后没有幽灵样本。不得通过清掉历史平均累计器来掩盖旧样本残留。

### C1b：H4 增量 occupancy

进入 received 分类前检查 cell 范围，按当前迁移契约核对所属 rank；非法输入在任何数组访问前明确报错，不静默丢弃粒子。检测应覆盖空接收、单 cell、多 cell、末尾 cell、阈值 fallback 和 owner 改变。

小验证将增量结果与完整 build 对比：粒子身份/指针多重集合一致、每个粒子恰好出现一次、offset 单调、末尾 offset 等于真实粒子数、cell 归属正确。非法 cell=-1/nCells 为故障注入用例，预期安全拒绝。

完整 validation 先保留用于验证。通过上述门后，可将生产默认改为关闭或明确抽样策略；必要的 O(nRecv) 输入检查仍保留。验证开销必须独立计时，不得与算法收益混写。

### C1c：H6/H7 迁移及输出状态

先列出状态表：free/stuck、TrackedParcel 内容、origProc/origId、位置与拓扑、速度、权重、内能、物种、newParcel、classification、振动状态，以及对当前转移阶段有意义的其他基类状态。

逐项标记“原样保留/可有证据重建/此路径不支持”。对不支持状态优先 fail-fast，不能用默认值继续。不能简单不迁移 stuck 粒子而让其与 owner 永久不一致。若修改记录布局，要同步所有 pack/unpack、MPI 字节长度、chunk 预算、输出 gather、实验 dump/加载和版本校验；旧二进制 dump 与新布局不得混读。

最小验证包括同步/异步正常迁移、强制 owner 改变、带 stuck/tracked 状态往返、粒子身份及内能逐字段对比。H7 单独验证 non-flat gathered 的发送长度非零、全局粒子守恒、写出再读和迁回；常规性能仍用用户标准的 processor 输出。

### C1d：H8/H9/H10 的小范围修复

- H8：串行未初始化 MPI、单 rank MPI、多 rank MPI，均运行至触发最终 field profile；串行打印 local，多 rank max/argmax 正确，所有 rank 参与顺序一致。
- H9：空 batch、只有部分线程有记录、单记录、多记录、两种 accumulate/extract 顺序。hash 不读取 padding 或越界内存；不靠一次无崩溃证明正确。
- H10：使用含绝对值小于 1 的非零法向分量的确定性例子，核对反射相关追踪量；编译告警消失与数值验证同时满足。

以上从指定正确性模板派生。模板没有激活的模型不能宣称已覆盖；必要时附最小输入/测试程序并写清覆盖范围。

## 2.6 C2：诊断与 profile 计量闭合

### C2a：H2、M13、M14 的类型与范围

- 修复 double 诊断表的 MPI 类型不匹配，以各 rank 本地计数和独立全局合计交叉核对。
- 累计碰撞、候选、字节、粒子数等检查从源变量、算术中间值到 MPI 和输出的全链路。采用足够宽的表示，乘法前提升类型，MPI count 超限则分块或明确拒绝，不能只改接收类型。
- 用接近/跨越 2^31 的合成计数做小规模验证，无需为了检查溢出运行数十亿次碰撞。若采用 double 统计，明确其整数精确范围与用途，不把它当任意精度计数器。

### C2b：H4、M1/M2、M4、M10 的计时和报表

同步/异步分别画出父子区间：classify、pack、prep、size exchange、post request、wait、unpack、Cloud append、occupancy update、validation、ordered rebuild、particle-count update。名称相近但语义不同的 append 操作必须分列或注明。

在异步路径补齐真实发生的区间与计数；每步复位探针状态，未执行路径用有效标志或 NA，不沿用旧步值。区分 0（确实零成本）、disabled（未采集）、not-applicable（路径不适用）。

报表必须满足：

1. 同 rank、同窗口的互斥分项可与其父区间对账；子项不能重复加入父项之和。
2. gap 中可重叠的计算与通信不重复计入总时间；MPI wait 不是纯网络传输时间，wall-wait 也不自动等于纯计算时间。
3. total_loop、full evolve、真实输出、末尾 profiling 开销分清；不得用不同 rank 的 phase max 相减归因。
4. M10 的权重诊断直接从实际送入 ParMETIS 的整数 vwgt 及 global cell ID 重建，避免另写一套不等价公式；真实粒子分布另列。
5. M4 的未维护字段若保留，说明不可用；假 step-end 列改名或在真实边界采集，并同步 CSV schema 与解析器。不能让永远为零的列继续代表已测量。

正式论文 A/B 仍用 summary on/detail off；短诊断打开 detail。H8/H2、计数宽度、异步覆盖修复前，不能宣称“两个 profile 开关已经保证论文数据完整可信”。

## 2.7 C3：实验机制的修复或隔离

### H1：趋势项

保留 rankK 时，先用两个以上已知误差窗口验证：播种窗口无导数；误差变化时 dRaw 与独立公式一致；Gd=0 与非零 Gd 的趋势贡献可区分；owner 重置、无效窗口、clamp 和中心化仍按设计执行。必须记录数值贡献，不能只查 trend=on。

只有继续保留“趋势机制效果”的论文结论时，才在指定 m24o8 上重跑 Gd 消融。若不再研究，显式禁用未修复模式并标记 §44 的趋势效果未被正确验证，即可收束，不强制开启新研究。

### H3：weighted 的 Q

保留 weighted 时，先用人为构造的非连续 owner 分布和每 cell 已知 Q 校验切片输入。若统计窗口跨 ownership 变化，需要合并该 cell 在窗口内分布于多个 rank 的贡献，或有明确清窗契约；不能只读取当前 owner 的本地数组。

汇聚成本只在所需事件发生并计入 DLB。全局总和正确只是必要条件，必须逐 cell 对比 Q 和最终整数 vwgt。性能实验只有在机制验证通过后才有解释力。

若本轮仅保留既有生产 k+N 路径，可明确拒绝多 rank weighted 配置，保留离线模型与干预资产；不把带索引缺陷的旧 weighted 实验用于否定正确实现。

## 2.8 C4：全部 medium 项与纯清理的处置

| 项目 | 第一轮处置 |
|---|---|
| M1/M2 | 纳入 C2 异步探针、append/validation 的采集修复 |
| M3 | 检查 singlePairSync 的正数/数量/字节上限，保证拒绝发生在分配和通信前；零任务和溢出边界做小验证，停止路线也不能留下可误启的危险入口 |
| M4/M5 | 重新搜索当前读写点、构造、输出及解析器；确认无消费者再删除死字段。对仍输出的假指标先修语义，不能仅改名字 |
| M6 | 核对跨翻译单元 extern 引用后再收紧链接；occupancy 有效性等 cloud 相关状态优先由实例持有，不能机械加 static 后破坏共享契约 |
| M7 | 删除重复注释，保持功能不变 |
| M8 | 先确定逐 cell dt 与统一 dt 的适用条件，再提取共同谓词；非均匀 dt 是行为验证项，不按纯去重处理 |
| M9 | 核实所有 partitioner 调用、wgtflag 和旁路消费者，才删除无人使用的 adjwgt 构建；不顺便把 edge weights 接入算法 |
| M10 | 纳入 C2，实际 vwgt 与粒子数口径分开 |
| M11 | 优先确认 move 期间删除粒子的真实路径。跨 move 使用裸指针属于条件性生命周期风险；改为生命周期安全的快照/标识或禁用该 dump 路径，不能靠“通常不删粒子”放行 |
| M12 | 审计全部 begin/finish/fallback/异常返回的状态转移，按同一契约维护 current 标志；不在未确认时序前简单无条件复位 |
| M13/M14 | 纳入 C2 全链路宽计数检查；“约十步溢出”的旧说明针对 move 计数，不能直接作为碰撞计数的实测溢出时间 |

低优先级：把固定桶数、报表字段、tag 和有物理含义的默认成本常数命名；保留文本/CSV 兼容性或显式升级 schema。大函数拆分、三份计算分支合并和状态协议重构留到独立工作，不作为本轮收尾前置条件。

保留已核实的正确设计：setLastStepWallTime 的一步滞后配对、owned cell 唯一归属下的场处理。不要因其看起来复杂而改写；异步计时归属问题通过 C2 明确，不更改物理执行顺序。

## 2.9 验证矩阵与需要性能测试的条件

| 类别 | 算例/来源 | 核心要求 |
|---|---|---|
| 缺陷最小复现 | 正确性模板派生/小程序 | 修复前能证明违反不变量，修复后恢复；危险越界在隔离小进程验证 |
| 物理回归 | mpi16_omp4_check 独立副本 | 正常结束、实际 rank/thread 正确、无 NaN/fatal/MPI abort；N、碰撞、能量、T/rho/U 与可信参考可比 |
| 特殊状态 | 正确性模板派生 | stuck 专项验证粘附状态守恒；常规无粘附算例才要求 stuck=0。tracer/ID、振动、输出重启按字段检查 |
| 计量回归 | 正确性模板短诊断 | detail on/off、同步/异步、串行/MPI；NA/零值正确，分项对账和 MPI 表正确 |
| 生产性能回归 | 指定 m24o8 | 固定配置、物理路径与输出，先正确性后至少三次匹配重复 |

正确性 oracle 优先选择可信完整重建/完整清零/完整序列化参考或确定性最小问题。修复前的 bug 版本只用于复现，不作为必须逐位匹配的正确答案。生产随机轨迹按预登记容差与参考重复波动判断，不能只靠全局能量和粒子数证明局部场正确。

需要性能测试的改动：生产热路径验证策略、异步 occupancy/迁移计量、TransferData 布局、采样清零策略，以及最终生产候选的整体回归。纯注释、无消费者字段删除等不单独跑性能矩阵；构建和必要兼容检查即可。

性能默认 500 步、每臂至少 3 次，A/B 交错，在同一资源分配/相同节点与绑核下顺序运行。现场若需其他长度以覆盖真实输出/发展阶段，先登记统一窗口。窗口、checkpoint、DLB 事件策略、统计和输出必须一致；不得因不同节点族、自动 DLB 轨迹或不等价物理工作量归因小幅收益。

最终候选保留真实 autoDLB 和生产输出，报告完整外部 real/user/sys、solver loop、阶段、通信分类、DLB 事件、粒子迁移量、内存峰值及物理正确性。必要的机制诊断可采用共同固定 DLB 窗口，但其结果单列，不替代生产 A/B。profiling 自身开销单独估计，未采集值不填零。

## 2.10 历史结论修订、归档与完成标准

建立历史证据影响矩阵，至少覆盖：

- §44：缺陷实现不能支持趋势导数项效果结论；保留旧运行身份和真实 wall。
- §45：weighted 与正确 Q 的实验含义不成立；observe/离线拟合/受控干预逐条检查其数据链，不连带全部作废。
- post-DLB 诊断表：受 H2 影响的字段不可引用；独立真实粒子计数按各自证据保留。
- 采样/物理场：按 H5 触发、共享缓存与实际模型消费范围复核；整体 N/E 正常不能自动豁免场误差。
- 同步/异步 profile：总 wall 与分项覆盖分别标注；同步分解不能套用于异步，修复前后的计时 schema 不能直接拼接。
- 迁移与输出：按 flat、写模式、stuck/tracked/振动实际使用情况限定历史结果；不笼统声称全部历史算例失效。

每项小修至少保留补丁、构建日志、实际输入、运行命令、环境、完整 stdout、正确性结果及已知限制。结果目录采用独立版本，例如：

```text
results/clean-20261101-<build>/
  baseline/                 # 原源码差异、二进制与环境身份
  controls/                 # 两个用户指定模板原件、hash、每臂差异
  repro-H*/                 # 最小复现与预期不变量
  correctness/<case-run>/   # 完整输入、stdout、命令、校验
  performance/<arm-run>/    # 每次独立结果，失败/超时原样保留
  issue_matrix.csv
  history_impact.md
  timing.csv
  gate.md
```

完成门：

1. 生产可达的错误状态、内存安全与诊断类型缺陷已修复并验证；保留但不支持的路径有明确安全拒绝，不仅仅默认 off。
2. H1/H3 等实验模式已正确验证或明确禁用，历史结论已标注适用范围；没有因修复需要而强制重启已关闭的性能研究。
3. 同步/异步计量能解释自身父区间，宽计数与串行/detail 路径验证通过；已知空缺显式记录。
4. 指定正确性模板回归通过，最终性能在指定 m24o8 标准下完成并保留至少三次有效重复；失败/超时不从记录中删除。
5. 文档区分计划、源码复核、已实施和实测；最终源码/二进制/配置冻结一致，未实施项不冒充完成。

**达到以上条件后结束第一轮清理，转入论文正式对比与结果组织。仅有新证据表明存在生产正确性/稳定性问题时再修改实现；不以大函数尚可拆分或仍有潜在优化为由延长本轮。**

# 3. 第一轮实施记录（2026-11-01，build85）

本节记录 §2 计划的执行结果；**已实施/已验证**与**未覆盖**严格区分。
归档：`results/clean-20261101-build84/`（索引 README.md；逐项状态
issue_matrix.csv；完成门门审 gate.md）。

## 3.1 冻结与范围（C0）

- 现场两模板原件、hash、启动脚本存 `controls/`；源码/二进制/差异/环境存
  `baseline/`。生产标准**实际激活**的路径见 `active_paths.md`：
  `replicatedMeshAsyncMigration` 未启用 → 异步 overlap、增量 occupancy、
  overlap validation 均不活跃；`writeMode processor`；`TrendMode off`；
  `CellCostMode off`；两算例均无 sticking/tracked、振动模态 1。
  由此确定"生产可达"集合为 H5 与同步 flat 迁移路径。

## 3.2 实施清单（补丁见 patches/）

| 项 | 实施 | 验证 |
|---|---|---|
| H5 | 清零集 = 上次写入 ∪ 本次 active；网格变化全零；非 flat 全清 | 修复前 59/60 步违规（max 19,897 空 cell），修复后 0/60；DLB 变体 0/60 |
| H4 | 入口 O(nRecv) cell 范围/owner 校验；validation 独立计时；默认 false | 异步 60 步每步 pointer 多重集通过；cell=-1/异主注入 FatalError；阈值 fallback 正常 |
| H6 | `packTransfer` 对 stuck/tracked/超容量振动 fail-fast；origProc/origId 记录为限制 | stuck/vib 注入中止并给出原因；tracked 端到端未覆盖 |
| H11 | parcel 二进制序列化逐字段（裸块与 `tracked_` 成员错位） | 构建+运行；非 flat 路径仍因 TrackedParcel 裸块不可用 |
| N1 | 非 flat 迁移/写路径**启动即拒绝** | 启动 FatalError |
| H7 | gathered 缓冲改定长 `List<char>` | flat gathered 60 步输出守恒（精确整数序列）；非 flat 分支随 N1 不可达 |
| H1 | `trendPrevBarE_` 更新移到差分之后 | 9/9 窗口与独立公式一致；Gd=0/0.25 可区分；播种窗无导数 |
| H3 | 多 rank weighted **启动即拒绝** | 2-rank 运行拒绝 |
| H2 | post-DLB Allgather 收端 `MPI_DOUBLE` | 45 步含 DLB，表正常无 abort |
| H8/H9/H10 | MPI 守卫；逐字段哈希（空缓冲安全）；`abs→mag` | probe 3 步 ×8 块无崩溃；H10 数值用例未做 |
| M1/M2/M4/M9/M10/M13/M14 | 异步迁移列 NA、occcAppend/Valid 计时、死字段删除、未用 adjwgt 删除、诊断 vwgt 同式、宽计数 | 见 repro-metering；M13 表无调用点（N2） |
| M3/M5/M6/M7/M8/M11/M12 | singlePairSync 上限、死成员、真实 static、重复注释、逐 cell dt、dumpOnly 拒绝、状态契约注释 | nm 导出符号 0；dumpOnly 拒绝；其余代码核对 |

## 3.3 验证矩阵结果

- 正确性：`mpi16_omp4_check` 派生（仅 endTime→0.0005）2 次：1250 步、
  16 rank × 4 thread、End main、stuck=0；N 5.9828e6/5.9814e6、
  E 37.6637/37.6601；历史 5.9831e6/37.6685 —— 在重复带内。
- 生产性能（中间版 build85，节点 m4cm0208）：REAL 中位 877.80 vs 877.30（+0.06%）。
- 生产性能（**最终 build86，节点 m4cl1108**）：500 步、build86 vs build80 各 3 次
  交错：REAL 中位 **855.50 vs 851.87（+0.43%）**、loop wall +0.59%、分项范围
  重叠、N/E 中位差 0.00%；基线重复带 0.9%、修复臂 4.6%
  → **当前分辨率下未确认增量**；全部 End main、stuck=0。
  原始：`performance-build86/`、`timing-build86.csv`。

## 3.4 未覆盖/已知空缺（见 gate.md）

1. H10 数值用例（porous/membrane）未做；2. H9 未构造确定性空缓冲用例；
3. H6 tracked 端到端未覆盖；4. N1 仅拒绝未重写（H7 该分支不可达）；
5. §35 同步/异步分项未按路径拆分；6. M13 目标表无调用点（N2）；
7. H8 串行 detail 结尾用例未实跑；8. 人工配置 4-rank 验证运行后段 SIGFPE
   （生产形态全部正常，按人工配置伪影记录）。

## 3.5 补证（2026-11-01 晚，build86）

针对完成门复核提出的三项空缺：

1. **H9 用例已补**：把两分支的 checksum 提取为文件级 `dsmcExtractChecksum`
   （消除重复实现），并用临时自检对空 batch / 单记录 / 5 记录 / 两缓冲（部分线程）
   分别取值，与独立 Python FNV 逐位一致（空 batch 返回 FNV 初值，
   两缓冲 XOR 与顺序无关 orderSame=1）。证据：`repro-H9/`。
2. **H10 用例已补，结论更正**：确定性用例（`distanceTravelled=(1,2,3)`，
   `nw=(0.6,0,-0.8)`）在修复前（`abs`）与修复后（`mag`）均得到 `(-1,2,-3)`。
   因此 **原审计的"整数 abs 截断导致斜壁面不翻转"不成立**（该编译单元中
   `abs(double)` 实际解析为浮点重载）；保留 `mag` 修改仅为消除编译器告警与
   去掉对 include 链的隐式依赖。证据：`repro-H10/`。
3. **§35 同步/异步拆分已完成**：新增异步专属分项表 P2
   （classifyPack/prep/postReq/finish/totalWall + parcels/bytes + finish 子项），
   每 rank 自洽（实测 diff=0）；P0 表保留同步 tiling 对账，在同步专属运行下
   残差 −1.1%/−1.9%（未纳入 tiling 的过渡区间，逐 rank 打印）；异步开启时
   P0 的共享列明确标注"不可 tiling，见 P2"，不再做错误的减法。
   证据：`repro-metering/`。

## 3.6 补证（2026-11-02，build87）

针对完成门复核剩余的 C1b/C1c/C1d/C2a 空缺：

1. **N1 重写（C1c）**：非 flat 迁移/写出不再使用 `operator<<` 流式拼装，改为
   **显式版本化记录**（`dsmcParcel::writeBinaryFast` / `readTransferRecord`）：
   base 拓扑（position/stepFraction/cell/face/tetFace/tetPt/origProc/origId）+
   dsmc 字段 + tracked 全字段 + stuck wallT/wallVectors + vib，尾部 marker + 版本号。
   每条记录前写长度、每条流前写计数；读取按计数循环，不再依赖 `is.eof()`
   （这正是旧实现 "Attempt to get back from bad stream" 的根因：缓冲区精确结束时
   再读一条会走坏 token）。
   另外两处实测缺陷一并修正：
   - `TrackedParcel::operator>>` 旧裸块从 `initialPosition_` 起读且丢
     tracked_/inPatchId_/storePositions_/t0_ → 逐成员；
   - binary 流中 `os << label` 写文本，连续两个 label 无分隔会拼成一个数
     （实测 count 与 record 长度拼成 68262）→ 计数/长度后显式 `token::SPACE`。
   验证（`results/clean-20261101-build87/repro-N1/`）：2 rank 60 步 End main；
   首步发送 18227 B（count 68）；sent == received = 236019 条（61,836,978 B）；
   记录级 16 条逐字段 0 mismatch；processor 写出后重启 10 步 End main。
2. **H6 逐字段校验（C1c）**：新增 `replicatedMeshVerifyTransfer`（默认 off）：
   flat 路径 pack 后立即 unpack 并逐字段比较（position/cell/tet/U/RWF/ERot/
   ELevel/typeId/newParcel/classification/vib）；non-flat 路径每条记录写后回读比较。
   non-flat 另加合成 stuck/tracked 记录各 1 条/rank，覆盖 flat 契约拒绝的状态。
   结果：flat 16 条 0 mismatch；non-flat 16 条（含 stuck/tracked）0 mismatch。
   状态契约见 `results/clean-20261101-build87/README.md` §3
   （flat 不携带 origProc/origId，stuck/tracked fail-fast；non-flat 全保留）。
3. **H4 顺序与覆盖（C1b）**：输入校验移到阈值 fallback **之前**（fallback 的
   `buildCellOccupancy` 同样按 cell 分类，旧顺序会把非法 cell 放过去）；校验耗时
   并入 validation 计时；新增 append 形状计数（empty/single/multi/lastCell）与
   `replicatedMeshOccSelfTest`。
   证据（`repro-H4/`）：自然 118 次 append 与完整重建一致；自检 empty/singleCell/
   lastCell 均 2/2 rank ok、0 layout errors；`OverlapBuildThreshold 1e-9` 强制
   fallback 时 `occValid` 仍 >0（r0 1.93e-3 s、r1 1.87e-3 s）。
4. **H8 实跑（C1d）**：串行（MPI 未初始化）、`mpirun -np 1`、`-np 2` 三类运行
   均到 endTime 且输出步对齐（`writeControl timeStep; writeInterval 10`）：
   串行打印 local `@r0` 无 MPI 调用；1 rank local==max；2 rank global max
   0.157018 s `@r1` > rank0 local 0.143869 s，argmax 正确。
5. **M13 宽计数（C2a）**：`profileLocalCollisions_/profileLocalCollisionCandidates_`
   改 double；gather 保持 MPI_DOUBLE；打印改 `%.0f`（旧 `int64_t`→`label` 路径实测
   在 2^31 处回绕成负数 -2147483223）；min 哨兵去掉 `labelMax`（否则 max/min 恒为
   2.0）。新增 `collisionDetailSyntheticOffset` 合成计数开关，经真实 gather/打印
   链路验证 2^31/2^32 值精确（2147484082/2147484105、4294967700/4294967727）。
   **N2 更正**：`printReplicatedRankCollisionDetail` 的调用点存在
   （`noTimeCounter.C:850`），在 `profileDetail=true` 且 replicated+nProcs>1 时执行。
6. **回归**：正确性 clean-c1（16×4，1250 步 ×2）：两次 End main、stuck=0，
   N 5,982,623/5,982,093、E 37.66566/37.66558，与 build85/86 及历史模板同带；
   m24o8 A/B（500 步 ×3+3，build87 vs build86）：REAL 中位 +0.35%、基线重复带
   5.83%、配对差 −2.50%…+0.92% → **未确认增量**（本轮生产路径只多一个默认关闭的
   verify 分支）。证据：`results/clean-20261101-build87/correctness-build87/`、
   `performance-build87/`、`timing-build87.csv`。

## 3.7 补证二（2026-11-02，build87b）：非 flat 多 rank 接收缺陷与定稿

§3.6 的 build87 验证完成后，补做 4 rank 非 flat 用例时发现并修复一个真实缺陷：

1. **缺陷**：非 flat 异步接收的 `asyncRecvBuf_` 在多 rank（>2）分支是**每 peer
   一条**带 `<parcel count>` 头的流拼接；`migrateFinish` 只读第一个计数，随后
   只解出第一个 peer 的记录，其余 peer 的粒子被静默丢弃（2 rank 不受影响）。
2. **修复**：`migrateBegin` 的三条分支分别记录 `asyncRecvSizes_`（2 rank 写
   peer 位置、no-Alltoall 置空由 `MPI_Get_count` 提供、multi-rank 保存
   `recvSizes`）；`migrateFinish` 按 `asyncRecvSizes_` 逐 peer 切分并各自读
   计数/记录（无存储尺寸时回退单流）。见 `results/clean-20261101-build87b/`。
3. **验证**（build87b，本地 .so `405eef5f`）：
   - 4 rank 非 flat：60 步 End main；292 次调用 sent == received = 558,699 条
     （146,379,138 B）；记录往返 32 条 0 mismatch；
   - 2 rank 非 flat：146 次调用 249,470 条，0 mismatch；
   - gathered：写出 405,227 条，重启读回后按 owner 保留 206k 条，10 步 End main；
   - 跨模式末态一致性：flat 405,225 / non-flat 2rank 405,282 / non-flat 4rank
     405,181 / gathered 405,227；E 4.72229/4.72247/4.72192/4.72216 e-4
     （N 散布 0.025%）。
4. **回归（build87b 最终二进制）**：
   - 正确性 clean-c1 16×4 ×1250 步 ×2：End main、stuck=0，
     N 5,983,333/5,982,932，E 37.66681/37.67129（历史带内）；
   - m24o8 A/B（500 步 ×3+3，build87b vs build86，节点 m4cl1003）：
     REAL 中位 868.61 vs 858.32（**+1.20%**），基线带 3.60%、fixed 4.22%，
     配对差 −3.29%…+4.39% 变号 → **未确认增量**；分项方向不一致、范围重叠。
   - 结论：生产 flat 路径唯一差异是 `packTransfer` 内默认关闭的 verify 分支，
     两轮 A/B（+0.35% / +1.20%，均低于各自重复带）都不能分辨。
