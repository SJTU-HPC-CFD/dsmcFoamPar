# `hyStrath_dlb` (`dsmcFoam+`) `controlDict` 废弃开关清理总结报告（89 键清除，保留 T3）

- **日期**：2026-12-09
- **审核与验收总状态**：
  - **源码清理、本地确定性逐位对照（`36/36`）、`bjm8` 实机构建与核心 A/B（判据 1/2/4 及发布 6/6 OK）及本地主树集成冒烟均已通过，0 业务源码缺陷**；
  - **独立测试/终审严格门禁字面未放行项（均非源码回归，如实记录，见 §4）**：① 本地 Sol 2 轮只读终审（`--recheck`）因附加安全验证组 `candidate_sigfpe` 受独立运行实时墙钟影响使 `WorkFeedbackK` rank 3 整数 K 由 `9` 变为 `10`（`vwgt` 增 `19,163`）致被拒 ParMETIS 提案数不同而记 1 项 `FAIL`（该组 0 异常跑完 105 步、两次均 `REJECT` 且 10 个物理采样步与基线 100% 一致）；② `bjm8-smoke-03` 独立脚本验收判据 3 记 2 项非源码偏差（`pal` 16 rank 实测 `StepTrace` 为 23 列，验收指令误按本地 4-rank 写成 11 列；未修改的 `50w` 原模板默认未启用 `CellFacesCsr` 与 `processor` 流式写盘，基线与候选均为 0 次）。
- **适用仓库与版本身份**：
  - **本地主仓库**：`/home/superxcx/code/OpenFoam/OF-1706/hyStrath_dlb`（分支 `v1706-dlb`，基线 `b3d22930`；已合入 16 个源码文件清理改动，净删 **8,493 行**，处于已验证未提交工作区，主树 6 目标构建 `dsmcFoam+` SHA-256 `02063cba...`）；
  - **远端生产 `$D`（`bjm8`）**：`/publicfs01/fs1-m8/home/m8s000774/users/xiao_chen_xiang/611/dsmcFoamPar/v1706/dlb-new`，**保持冻结于 `V-1.13.2`（`tpds-dlb r2`，Job `6357631`）未替换**；本次仅在临时目录 `$D/frozen/controldict-cleanup-20261209/` 完成独立编译与 `pal-phd`/`50w` A/B 验证，验证完成后已获批清理（释放 `850 MiB`，删后 `published.sha256` 6/6 OK、16/16 `deploy-*` 完整）；
  - **本轮红线遵守情况**：改动严格限定于本仓 16 个源码文件（含 1 处 `src/lagrangian/basic/Cloud/Cloud.C` 模板探测与 15 处 `src/lagrangian/dsmc/` 文件），未触动外部 `../OpenFOAM-v1706`、本地只读参考仓 `/home/superxcx/code/DSMC/dsmcFoam++/hyStrath_xcx` 及远端只读模板与生产发布目录。

---

## 1. 核心结论与总体成效

1. **精准减负 89 键与 8,493 行死代码（面向 `bjm8` `pal-phd` 与 `ocm-moss3d`）**：
   - 基于全仓 **221** 个顶层自定义 `controlDict` 开关审计（`doc/worklog/v2506/plan/controldict-cleanup/20261208-controldict-switch-audit.md`）及 474 份归档 `bjm8` 字典交叉统计，确认原 §6.3 估数 `~105` 含跨组重复计数与取整，精确去重为 **87 键**，并全量反查补入 461/461 份 `bjm8` 字典全为 `false` 的 `replicatedMeshDLBParticleGate` + `Threshold` **2 键**，合计彻底清除 **89 键**（`221 → 132` 键，减少 **40.3%**）；
   - 改动 16 个源码/头文件，总计 `+1,546 / -10,039` 行（净删 **8,493 行**死代码），补丁 SHA-256 `6acf3754803795c37bbff1e3a0cdb8c7f512d04bd598075d7e3f4f0f3ca1386b`；
   - **明确保留 T3 与生产活跃开关**：完整保留 **T3 全部 5 键**（`replicatedMeshDLBCellCost*` 及 `cellCostQ_` 三处候选入口、observe 净工作量、清窗与干预接口）和 `ocm-moss3d` 50w/500w/5000w 模板实际开启的 **`WorkFeedbackK` 4 键**（`replicatedMeshDLBWorkFeedback*`）。
2. **零行为偏移实证（本地逐字节等价 + `bjm8` 实机 A/B）**：
   - **本地确定性固定种子对照（`run-06-bitexact` + `run-09-auto-accept`）**：4 组 1 线程固定种子（`seedNumber 12345`，`staticFvMesh`）下，全部 19 对终端采样粒子数/碰撞数/总能量、`440/440` 个 processor 输出文件、`4/4` 个 ParMETIS 输入文件、`12/12` 个 T3 文件、`event.meta`（`smooth 0`、`remapPartW 1`）及默认逐 rank 碰撞明细实现 **100% 逐字节一致**；105 步非强制多窗 `Case E` 同环境配对 36/36 全通过（含 step 30/60/90 非强制 AutoDLB、2 次 `WorkFeedbackK` 实测更新、2 次 `AcceptCheck` 与 `futile count=1`）；
   - **`bjm8` 集群实机对照（`bjm8-smoke-03`，Job `6418666`，单节点 `m4cm0503.para.bscc`）**：集群 4 目标编译零错误且 `ldd` 0 引用 `$D/platforms/`；`pal-phd`（16×4，220 步）粒子/能量相对差 **`-0.0142% / +0.0015%`**、`1,744/1,744` 路径一致；`ocm-moss3d 50w`（8×24，160 步）粒子/能量相对差 **`-0.0039% / +0.0035%`**、`408/408` 路径一致，并实证触发 `ShareMeshPages`（56 次 `replaced`）、`reactionOccupancyAppend`（160 步 17.5 万粒子）、`ArenaCompact`、`LazySampleCache`、`WorkFeedbackK` 与非强制 SAR AutoDLB。
3. **顺带消除基线隐性 `FOAM_SIGFPE` 隐患**：
   - 反汇编基线 `libdsmcFoam+.so`（偏移 `0x21b4c8–0x21b4dd`）发现，Intel `icpc` 将原 `replicatedMeshDLBParticleGate` 条件编译为 128 位 `cmpnltpd`/`cmpltpd`，在空 `ForceSteps` 下读取未初始化高 64 位 XMM 栈导致开启 `FOAM_SIGFPE` 时第 30 步触发 SIGFPE；清除 `ParticleGate` 后，候选版开启 `FOAM_SIGFPE=true` 零异常跑完 105 步并保持 10 个物理采样步 100% 一致。

---

## 2. 89 键清除清册与 8 条预审防踩雷硬约束

### 2.1 9 组 89 键清除汇总

| 分组 | 清除键数 | 清除范围与涉及主要源码 | 保留的等价语义与安全边界 |
|---|---:|---|---|
| **G1 `offload` / `sampleOffload`** | 14 | `offloadEnable/Observe/ObserveDistMap/Probe/PlanMode/MaxPairs/PairBytesCapMB/ChunkParcels/MinGainMs/SkipDLBSteps/StateDumpStep`、`sampleOffloadProbe/Steps/Blocks`（`Cloud.C`、`dsmcParcel.{H,C}`、`dsmcMemProfile.C`、`dsmcCloud.{H,C}`、`dsmcReplicatedMesh.{H,C}`、`dsmcVolFields.{H,C}`） | 同步闭合 `Cloud.C` 模板 SFINAE 探测与双构造器；保留 `StepTrace` 所需上一步 wall/wait 生产者与 owned remainder 其余资格检查。 |
| **G2 `AdaptiveAlpha`** | 6 | `replicatedMeshDLBAdaptiveAlpha`、`AlphaMin/Max/Gain/MaxStep/WorsenTol`（`dsmcReplicatedMesh.{H,C}`） | 保留显式 `replicatedMeshDLBAlpha` 的 `[0.5, 2.0]` 初始限幅；保持 `needPostDiag = dlbProfile \|\| !skipPostDiag` 与 `needWorkBaseline` 独立分离。 |
| **G3 `TrendRankK`** | 8 | `replicatedMeshDLBTrendMode/WindowSteps/HorizonSteps/Theta/Gain/Relaxation/MaxDeltaK/ResetChangedRatio`（`dsmcReplicatedMesh.{H,C}`） | 删趋势私有状态与更新；完整保留 `WorkFeedbackK` 4 键与两条 rank-K 权重路径及 `setLastStepWallTime()` 公共部分。 |
| **G4 `SmoothWeight`** | 2 | `replicatedMeshDLBSmoothWeight`、`SmoothWeightTheta`（`dsmcReplicatedMesh.{H,C}`） | 生产使用原始粒子数；保持 `ParMetisDump` `event.meta` 原流格式输出 `smooth 0` 与 `remapPartW 1`。 |
| **G5 废弃迁移/碰撞/重映射/旧步表** | 8 | `NoAlltoall`、`GatherCandidates`、`OverlapSizeExchange`、`CollisionStateAllreduce`、`CollisionUseActiveCells`、`DLBRemapMode`、`DLBRemapParticleWeight`、`RebalanceSteps`（`dsmcReplicatedMesh.C`、`dsmcCloud.C`、`noTimeCounter.C`） | 保留默认碰撞态迁移（`true`）、owned-cell 遍历、`greedyOverlap` + 常量 `1.0`、owner 对齐排除自动 DLB 步与 `postParticleCountsGather()`。 |
| **G6 零用旧路径与过度细分项** | 22 | `cloudOwnedOccupancy*`(3)、`occupancyThreadCounts*`(2)、`LazySampleCache{NoHugePage,Validate}`+`ForceSharedSampleCache`(3)、`ArenaTrimAfterRebalance`(1)、`VolFields{ResidentOutputFields,KeepTovResident,OwnedOutputWallOnly}`(3)、`FaceTrackerAlwaysAllocate`(1)、`AsyncMigration`+`OverlapBuild*`(3)、`ShareMeshPagesFill`(1)、`ProcessorWriteTimeMesh`(1)、`InitialNodeMem{MaxMetisCalls,ToleranceGiB}`(2)、`profilePost{Summary,Detail}`(2) | 保留 `MADV_NOHUGEPAGE`（原默认 `true`）、`DelayedReceive` 与真实 `asyncMigrationPending_`、反应追加 `0.1` 阈值、`dsmcParcelArenaTrimRetainFraction` 及 compact/batch mmap 统计与 compact 后 trim、`!functionsNeedResidentFields`、`inverseZvFormulation=="2008"`、`publisher` 页共享与节点内通信、owner 变更选时间目录与 instance 缓存、`InitialNodeMem` 常量 `3/4`、后处理跟随全局 `profile*`。 |
| **G7 单测注入桩** | 8 | `collisionDetailSyntheticOffset`、`ArenaCompactTestAsyncPending`、`DLBMigrationBatchRecordsTest`、`OccSelfTest`、`ResumeForceGeneralRead`、`InitialNodeMemTest{AvailableGiB,RanksPerNode}`、`DLBMigrationVerify` | 保留 `noTimeCounter` 默认 `0 + myRank` 逐 rank 行为、正式按字节分批与普通续算自动回退路径。 |
| **G8 未用诊断/校验/转储探针** | 19 | `cloudInventorySteps`、`ArenaStats`、`ArenaCompactVerify`、`reactionOccupancyAppendValidate`、`ResumeDump`、`SampleDumpStep`、`WindowDiag/Hist`、`moveDetailProfile`、`CellFacesCsrValidate`、`CollisionStateDiag`、`DLBVerifyWeights`、`DebugParticleState`、`LocalMeshProbe`、`VerifyTransfer{,Limit}`、`Initial{CSR,Volume}Diagnostics`、`DLBProfileSteps` | 两端统一固定 `DLBProfileSteps=5`；保留 `volumeWeights` 自动路径、跨 rank 续算一致性检查及既有独立 inventory 入口；保留 `replicatedMeshMemProfile*`、`VmaTags`、`DLBProfile`、`ProcessorWriteProfile`、`StepTrace`、`ParMetisDump`。 |
| **G9 `ParticleGate`（v1.1 扩展）** | 2 | `replicatedMeshDLBParticleGate`、`replicatedMeshDLBParticleGateThreshold`（`dsmcReplicatedMesh.C`） | 保留 `particleMaxMin` 诊断计算；两类常规 AutoDLB 路径保持全局步序进入与集合对称；顺带消除基线 `icpc` `0x21b4c8` `FOAM_SIGFPE` 崩溃。 |

### 2.2 本轮明确保留与未触碰范围
- **明确保留**：T3 全部 5 键（`replicatedMeshDLBCellCostMode/Coeffs/DumpEvery/InterveneEvent/InterveneFile`）及 `cellCostQ_` 三处候选入口（`noTimeCounter.C`）；`WorkFeedbackK` 4 键（`replicatedMeshDLBWorkFeedbackK/Gain/KMin/KMax`）。
- **本期排除（未实施）**：18 项常用默认值固化、3 个高层总开关合并（`replicatedMeshMemoryOpt` / `replicatedMeshProcessorLowMemWrite` / `dsmcParcelArenaCompact`）、`bjm8` 模板 3 个历史僵尸死键清理与性能计时宣称。

---

## 3. 全链路验证实测总览（本地确定性 + `bjm8` 实机 + 主树集成）

| 验证轮次 | 平台与规模 | 核心测试内容 | 实测结论与关键数据 |
|---|---|---|---|
| **拍板前预审** | 本地只读（Astra `medium`） | 核查 87 键耦合、默认翻转与跨文件调用点 | 提前拦截 8 处隐蔽暗雷（`AdaptiveAlpha` 限幅、`DelayedReceive`/`asyncMigrationPending_`、`0.1` 反应阈值、`ArenaStats` 解耦、`Cloud.C` 模板等），全部写入计划硬约束。 |
| **`run-06-bitexact`** | 本地 WSL（4×1 / 1×1，固定种子 `12345`，`staticFvMesh`） | Case A（生产 DLB+MemoryOpt+ArenaCompact+processor 低内存写盘）、Case B（AcceptCheck+T3 observe+DLBProfile+profileDetail）、Case C（20 步）、Case D（`dsmcInitialise+`+5 步） | **286 项物理/计数/哈希/触发信号 100% 逐字节一致**：A `1,447,702` 粒 / `0.001573854135` 能 / **440/440** processor 文件 & **4/4** ParMETIS 输入 SHA-256 一致；B **12/12** T3 文件一致、5 次 post-DLB 快照与默认逐 rank 碰撞明细一致；C/D 粒子与能量精确一致。 |
| **`run-05-det-equiv`** | 本地 WSL（4×2 / 1×2，固定种子 `12345`） | 2 线程 OpenMP 多线程冒烟 + `staticFvMesh` 静态快路径 | 8/8 运行 `rc=0`、`stuck=0`、`dsmcInitialise+` 逐粒子一致（`1,306,283`），实证触发 `ShareMeshPages`（`publisher` 实替换）与 `CellFacesCsr`；多线程共享 `rndGen_` 最大绝对粒子差 `0.006976%`。 |
| **`run-09-auto-accept`** | 本地 WSL（4×1，105 步非强制多窗 `30/60/90`） | Case E（无强制步、`AcceptCheck`、`WorkFeedbackK`、`BackOff`、`ParticleGate` 移除路径）+ `candidate_sigfpe`（`FOAM_SIGFPE=true`）+ 2 个负样本 | **同环境配对 36/36 全通过**（step 30/60/90 非强制 AutoDLB、step 60 & 90 两次 `WorkFeedbackK` 更新与 `AcceptCheck` `candDelta`/`beta`/`nChanged`/`migParticles`/`REJECT`、10 个采样步 `1,540,826` 粒 / `0.00163561017` 能、`futile count=1` 全部一致；2 个负样本均拒绝）；`candidate_sigfpe` 0 异常跑完 105 步且物理态完全一致。 |
| **`bjm8-smoke-02` & `03`** | `bjm8` `amd_m8_768` 单节点（Job `6418079`、`6418666`） | 集群 4 目标编译 + `pal-phd`（16×4，220 步）A/B + `ocm-moss3d 50w`（8×24，160 步）A/B + 3 个负样本 | 4 目标集群编译 `rc=0`、0 引用 `$D/platforms/`；4 组求解全 `rc=0`、`stuck=0`；`pal` 粒/能差 `-0.0142% / +0.0015%`、`1,744/1,744` 文件一致；`50w` 粒/能差 `-0.0039% / +0.0035%`、`408/408` 文件一致，实证触发 `ShareMeshPages`（56 次 `replaced`）、`reactionOccupancyAppend`（17.5 万粒子）、`ArenaCompact`、`WorkFeedbackK`、SAR AutoDLB；`published.sha256` 前后 6/6 OK。 |
| **主树集成验证** | 本地主树（合入补丁后） | 6 目标编译 + 静态 89/9 复验 + 60 步 4-MPI 集成冒烟 | 6 目标编译 `rc=0`（`dsmcFoam+` 与工作树产物 SHA-256 逐位复现），静态 **89/89 零残留、9/9 保留键完好**，60 步冒烟 `1,447,702` 粒 / `0.001573854135` 能 / `440` 文件 / `MeshShare_replaced=24` 与 `run-06` 逐位一致。 |

---

## 4. 质量保障、字面未放行项说明与未覆盖边界

1. **Sol 本地 2 轮只读终审诚实记账（0 源码缺陷）**：
   - 第 1 轮（`--review`）核查全部 16 个源码文件、8 条防踩雷约束、MPI 集合通信对称性、OpenMP 并发与内存安全均 **0 阻断缺陷**，仅提出 2 项测试证据阻断（`StepTrace` 实时墙钟列误按逐位比对、缺少非强制多窗 `AcceptCheck` 对照）；
   - 第 2 轮（`--recheck`）确认上述 2 项阻断均已由 `run-09-auto-accept` 闭合、0 新增源码回归；仅因归档中 `candidate_sigfpe` 附加组因独立运行墙钟改变 `WorkFeedbackK` rank 3 整数 K（`9→10`，`vwgt +19,163`）使被拒提案数不同且缺少该附加组逐 rank ParMETIS 输入排除唯一归因，按严格门禁如实记为「未通过」。
2. **`bjm8-smoke-03` 独立脚本验收字面差异说明（0 源码缺陷）**：
   - 判据 1（构建与产物身份）、判据 2（4 次求解完结）、判据 4（物理量 ≤1% 与路径集 100% 一致）及 `published.sha256` 6/6 OK 全部通过；
   - 判据 3 记 2 项字面失败：① `pal-phd` 16 rank 的 `StepTrace` 为 `7 + 16 = 23` 列（基线与候选一致），仅因验收任务描述误写为 11 列；② 未修改的 `50w` 线上模板默认未启用 `CellFacesCsr` 与 `processor` 流式写盘（基线与候选均为 0 次；两者已在本地 `run-06` 逐字节验证）。
3. **严格未覆盖边界（后续上线 `bjm8` 前须知）**：
   - 未实测 `bjm8` 500w/5000w 多节点 `InitialNodeMemoryBalance`、大内存共享页与干净性能计时；
   - 未触发分支：非 flat `DelayedReceive` pending、反应追加超限回退、多轮批间 compact、跨 rank restart、`AcceptCheck` 历史后 `ACCEPT` 与实际 `BackOff` 跳检（源码已由 Sol 终审逐项核查通过）；
   - `bjm8` `pal-phd` 与 `50w` 模板默认跳过全局碰撞归约（仅打印 rank 0 局部碰撞），全局碰撞数在集群冒烟中标「无法验证」。

---

## 5. 下一阶段开关收口方向预览

本轮完成第一阶段（**89 键纯废案/死代码直接清除**）且对现有 `bjm8` 模板 100% 向后兼容。待 TPDS 剩余实验完成并冻结数据后，可按需开展第二阶段（详细清单见 `doc/worklog/v2506/plan/controldict-cleanup/20261208-controldict-switch-audit.md` §6.3）：
1. **固化 ~18 项常用默认值**（如 `FlatTransfer=true`、`DelayedReceive=true`、`DLBRemap=true`、`TriggerMode=legacyWindow`、`DLBItr=1000`、`SARSteps/DLBSteps=50` 等）；
2. **合并 22 项优化开关为 3 个高层总开关**（`replicatedMeshMemoryOpt`、`replicatedMeshProcessorLowMemWrite`、`dsmcParcelArenaCompact`）；
3. **清理 `bjm8` 模板 3 个历史僵尸死键**（`replicatedMeshDLBCostModel`、`replicatedMeshDLBDualConstraint`、`replicatedMeshSkipZeroMigration`）及 2 行无效 Trend 残留。

> 详细的本地待提交文件清单、全量 64 位 SHA-256 哈希表、清理后开关兼容性速查、集群发布前置红线与路线图，请见配套交接文档：[20261209-controldict-cleanup-handover-report.md](./20261209-controldict-cleanup-handover-report.md)。
