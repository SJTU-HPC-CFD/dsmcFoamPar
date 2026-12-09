# `controlDict` 废案/无用开关直接清除计划（`plan v1`，经 Astra 只读预审修订）

- **日期**：2026-12-08
- **源码基线**：`v1706-dlb` @ `b3d22930`（与 `bjm8:$D` 线上 `V-1.13.2` 源码一致）
- **风险档位**：高风险（核心并行求解器 10+ 源码/头文件清理；完整 7 步流程，独立 worktree 开发，未验收拍板不合主树、不改 `bjm8` 生产）
- **预审记录**：已由 `gpt-6.2-astra`（`medium`，strict read-only，0 SSH，0 非零退出，日志 `~/.askgpt/20261208-233650-206227-explore-astra.log`）完成 1 轮交叉只读预审，全部 8 条暗雷修订已并入下方执行约束。

### 运行补充约束（自 run-01 起生效）
- **范围确认（v1.1，用户确认扩展至 89 键）**：在 87 键基础盘之外，经全量反查确认 `replicatedMeshDLBParticleGate`（461/461 份 `bjm8` 字典全为 `false`）与 `replicatedMeshDLBParticleGateThreshold`（从未出现）一并清除，总计 **89 键**；仍严格保留 T3 全部 5 键与 `WorkFeedbackK` 4 键。
- **StepTrace 比较口径澄清与非强制 AutoDLB 补充（v1.2，自 run-07 起生效）**：`StepTrace` 中离散/状态列（`step,event,nChanged,migParticles,imbalance` 与表头/行数）要求严格精确一致；真实墙钟计时列（`fullEventCostWall,marginalAcceptCostWall,work_r*`）仅校验有限性、非负性与事件行非零形态（不要求两次运行的实时微秒计时逐位一致）。新增非强制多窗算例 `caseE_auto_accept_workfb_backoff`（100 步、无强制步、显式 `ParticleGate=false`）覆盖 `AcceptCheck` 实际决策、`WorkFeedbackK` 实测更新与移除 `ParticleGate` 后的常规 AutoDLB 集体通信对称性。
- **沙盒 MPI 边界**：本地 `askgpt` 沙盒禁用本地监听 socket（oneAPI Hydra `HYD_sock_listen_on_port` 报 `Operation not permitted`），故 Astra 在沙盒内仅负责源码清理、6 目标完整构建（`build-dsmcFoam.sh`）、静态零残留扫描与单进程 OpenMP 短冒烟（不调用 `mpirun`）；基线 vs 候选的 `mpirun` 并行对照实测由宿主 shell 确定性执行并完整归档至 `worklog/log/controldict-cleanup/`，随后由 Sol 独立核验二进制身份、触发信号与对照判定（含 1 个负样本测试）。
- **算例拷贝边界**：本地 `zb-cylinder-react-validate/mpi4omp2` 顶层存在历史 `log.*`/`leakdbg*.xml`，冒烟拷贝至 `/tmp/` 时仅只读复制 `0/ constant/ system/`，严禁改动原算例目录。

---

## 1. 范围与排除项

### 本期做（直接清除）
- 清除审计文档 `doc/worklog/v2506/plan/controldict-cleanup/20261208-controldict-switch-audit.md` §6.3 归类的 **87 键基础盘（G1–G8）** 及其死代码分支：
  - **G1 `offload` / `sampleOffload`（14 键）**：`offloadEnable`, `offloadObserve`, `offloadObserveDistMap`, `offloadProbe`, `offloadPlanMode`, `offloadMaxPairs`, `offloadPairBytesCapMB`, `offloadChunkParcels`, `offloadMinGainMs`, `offloadSkipDLBSteps`, `offloadStateDumpStep`, `sampleOffloadProbe`, `sampleOffloadProbeSteps`, `sampleOffloadProbeBlocks`
  - **G2 `AdaptiveAlpha`（6 键）**：`replicatedMeshDLBAdaptiveAlpha`, `replicatedMeshDLBAlphaMin`, `replicatedMeshDLBAlphaMax`, `replicatedMeshDLBAlphaGain`, `replicatedMeshDLBAlphaMaxStep`, `replicatedMeshDLBAlphaWorsenTol`
  - **G3 `TrendRankK`（8 键）**：`replicatedMeshDLBTrendMode`, `replicatedMeshDLBTrendWindowSteps`, `replicatedMeshDLBTrendHorizonSteps`, `replicatedMeshDLBTrendTheta`, `replicatedMeshDLBTrendGain`, `replicatedMeshDLBTrendRelaxation`, `replicatedMeshDLBTrendMaxDeltaK`, `replicatedMeshDLBTrendResetChangedRatio`
  - **G4 `SmoothWeight`（2 键）**：`replicatedMeshDLBSmoothWeight`, `replicatedMeshDLBSmoothWeightTheta`
  - **G5 废弃迁移/碰撞/重映射/旧步表（8 键）**：`replicatedMeshNoAlltoall`, `replicatedMeshGatherCandidates`, `replicatedMeshOverlapSizeExchange`, `replicatedMeshCollisionStateAllreduce`, `replicatedMeshCollisionUseActiveCells`, `replicatedMeshDLBRemapMode`, `replicatedMeshDLBRemapParticleWeight`, `replicatedMeshRebalanceSteps`
  - **G6 两大算例零使用的旧路径与过度细分项（22 键）**：`cloudOwnedOccupancyCounts`, `cloudOwnedOccupancyMinCells`, `cloudOwnedOccupancyVerify`, `occupancyThreadCountsNoHugePage`, `occupancyThreadCountsValidate`, `dsmcVolFieldsLazySampleCacheNoHugePage`, `dsmcVolFieldsLazySampleCacheValidate`, `dsmcVolFieldsForceSharedSampleCache`, `dsmcParcelArenaTrimAfterRebalance`, `dsmcVolFieldsResidentOutputFields`, `dsmcVolFieldsKeepTovResident`, `dsmcVolFieldsOwnedOutputWallOnly`, `dsmcFaceTrackerAlwaysAllocate`, `replicatedMeshAsyncMigration`, `replicatedMeshOverlapBuildThreshold`, `replicatedMeshOverlapBuildValidate`, `replicatedMeshShareMeshPagesFill`, `replicatedMeshProcessorWriteTimeMesh`, `replicatedMeshInitialNodeMemMaxMetisCalls`, `replicatedMeshInitialNodeMemToleranceGiB`, `profilePostSummary`, `profilePostDetail`
  - **G7 单测注入桩（8 键）**：`collisionDetailSyntheticOffset`, `dsmcParcelArenaCompactTestAsyncPending`, `replicatedMeshDLBMigrationBatchRecordsTest`, `replicatedMeshOccSelfTest`, `dsmcVolFieldsResumeForceGeneralRead`, `replicatedMeshInitialNodeMemTestAvailableGiB`, `replicatedMeshInitialNodeMemTestRanksPerNode`, `replicatedMeshDLBMigrationVerify`
  - **G8 未用诊断/校验/转储探针（19 键）**：`cloudInventorySteps`, `dsmcParcelArenaStats`, `dsmcParcelArenaCompactVerify`, `reactionOccupancyAppendValidate`, `dsmcVolFieldsResumeDump`, `dsmcVolFieldsSampleDumpStep`, `dsmcVolFieldsWindowDiag`, `dsmcVolFieldsWindowHist`, `moveDetailProfile`, `replicatedMeshCellFacesCsrValidate`, `replicatedMeshCollisionStateDiag`, `replicatedMeshDLBVerifyWeights`, `replicatedMeshDebugParticleState`, `replicatedMeshLocalMeshProbe`, `replicatedMeshVerifyTransfer`, `replicatedMeshVerifyTransferLimit`, `replicatedMeshInitialCSRDiagnostics`, `replicatedMeshInitialVolumeDiagnostics`, `replicatedMeshDLBProfileSteps`

### 明确保留与本期排除
- **明确保留 T3 全部 5 键及实现**：`replicatedMeshDLBCellCostMode`、`replicatedMeshDLBCellCostCoeffs`、`replicatedMeshDLBCellCostDumpEvery`、`replicatedMeshDLBCellCostInterveneEvent`、`replicatedMeshDLBCellCostInterveneFile`（含 `cellCostQ_` 三处候选入口 `noTimeCounter.C:456,504,1008`、observe 净工作量基线、清窗顺序与干预接口，不得改动 T3 算法）。
- **待用户拍板 `WorkFeedbackK` 4 键**：`replicatedMeshDLBWorkFeedbackK` / `Gain` / `KMin` / `KMax`（**推荐保留**，因 `bjm8` `ocm-moss3d` 50w/500w/5000w 模板实际开启；若选择一并删除则总量变为 91 键，OCM 普通权重回到固定 `CellWeight=10`）。
- **本期不做**：不固化 18 项常用默认值、不合并 3 个高层总开关、不改 `bjm8` 线上冻结模板或 `deploy-*` 目录、不做性能宣称改动。

---

## 2. Astra 只读预审锁定的 8 条防踩雷硬约束（全部写入派活单）

1. **`AdaptiveAlpha` 限幅与 `needPostDiag` / `needWorkBaseline` 分离**：
   - `dsmcReplicatedMesh.C:2225,2229,2245` 对显式 `replicatedMeshDLBAlpha` 的 `[0.5, 2.0]` 初始限幅必须保留；
   - `needPostDiag = dlbProfile || !skipPostDiag`；`needWorkBaseline` 仍独立覆盖 `WorkFeedbackK`（若保留）、T3 `observe`、`AcceptCheck`，严禁合并两条件。
2. **G1 `offload` 跨模板/ABI 全闭合**：
   - 必须同步清理 `src/lagrangian/basic/Cloud/Cloud.C:203,976,1387`（模板 SFINAE 探测与双 move 循环）、`dsmcParcel.{H,C}`（`1257` / `1506,1634`）、`dsmcMemProfile.C:931,943`、`dsmcCloud.C` 两个构造器（`5044,5646`）；
   - 保留 `R.H:573,591` 上一步 wall/wait 生产者（服务 `StepTrace`）及 owned collision remainder 其余资格检查。
3. **`AsyncMigration` 与 `OverlapBuildThreshold` 不可误伤生产路径**：
   - `DelayedReceive`（`dsmcCloud.C:6677`）仍调用 `migrateBegin/Finish`，非 flat 仍可置 `asyncMigrationPending_`，须保留 `DelayedReceive` 链路、真实 `asyncMigrationPending_`、`dsmcFoam+.C:232` 写前收尾与 `dsmcCloud.C:3849` batch compact 的 pending 防护；仅退役 `replicatedMeshAsyncMigration` 开关与 flat gap-build（`OverlapBuild`）实验；
   - 阈值常量 `0.1` 同时控制生产 `reactionOccupancyAppend`（`dsmcCloud.C:1983,2009,2084,2866`），必须硬编码保留 `0.1` 及其超限回退。
4. **`dsmcParcelArenaStats` / `TrimAfterRebalance` / `RetainFraction` 解耦**：
   - `dsmcCloud.C:5328,5331,6930,6944` 中 compact 自动开启 Arena 统计并经其执行 compact + compact 后 trim；删 `dsmcParcelArenaStats` 与 `dsmcParcelArenaTrimAfterRebalance` 时，必须保留 compact/batch 触发的 mmap 统计、`dsmcParcelArenaTrimRetainFraction` 共享参数以及 compact 后的实际 trim 回收。
5. **输出格式与诊断契约保持不变**：
   - `ParMetisDump` 仍以原流格式写出 `smooth 0` 与 `remapPartW`（值 `1.0`）；
   - `replicatedMeshDLBProfileSteps` 两端（`dsmcReplicatedMesh.C:5849,6673`）统一固定常量 `5`；
   - `noTimeCounter.C:244,250,254` 删除 `collisionDetailSyntheticOffset` 可配项，但保持默认 `0 + myRank` 的逐 rank 输出行为；
   - `StepTrace` 表头与字段（含 `work_r*`、`postCompact`、`skip_backoff`）与基线完全一致。
6. **自动条件与隐藏依赖不可裁掉**：
   - `dsmcVolFieldsLazySampleCacheNoHugePage` 默认为 **`true`**，删开关必须保留 `MADV_NOHUGEPAGE`；
   - `dsmcVolFieldsResidentOutputFields` 保留 `!functionsNeedResidentFields(mesh_.time())`；
   - `dsmcVolFieldsKeepTovResident` 保留 `inverseZvFormulation == "2008"`；
   - `replicatedMeshShareMeshPagesFill` 固定走 `"publisher"`，保留节点内通信；
   - `replicatedMeshProcessorWriteTimeMesh` 删开关后，仍保留 owner 版本变化后选时间目录并缓存 instance（不可一律写到 `constant`）；
   - `replicatedMeshInitialVolumeDiagnostics` 删开关但保留 `volumeWeights` 自动路径；`dsmcVolFieldsResumeDump` 删 dump 但保留其前面的跨 rank 续算一致性检查；`replicatedMeshRebalanceSteps` 删旧步表但保留 processor owner 对齐排除自动 DLB 步；`replicatedMeshGatherCandidates` 删可选收集但保留相邻的 `postParticleCountsGather()`；`replicatedMeshInitialNodeMem{MaxMetisCalls,ToleranceGiB}` 分别硬编码保留 `3` 和 `4`。
7. **可写文件边界**：
   - 仅限 `.worktrees/<topic>/` 内以下源码文件：`src/lagrangian/basic/Cloud/Cloud.C`、`src/lagrangian/dsmc/replicatedMesh/dsmcReplicatedMesh.{H,C}`、`src/lagrangian/dsmc/replicatedMesh/dsmcMeshPageShare.{H,C}`、`src/lagrangian/dsmc/clouds/dsmcCloud.{H,C}`、`src/lagrangian/dsmc/clouds/dsmcMemProfile.C`、`src/lagrangian/dsmc/clouds/dsmcLazyZeroBuffer.H`、`src/lagrangian/dsmc/parcels/dsmcParcel.{H,C}`、`src/lagrangian/dsmc/macroscopicProperties/derived/combined/dsmcVolFields/dsmcVolFields.{H,C}`、`src/lagrangian/dsmc/collisionPartnerSelection/derived/noTimeCounter/noTimeCounter.{H,C}`、`src/lagrangian/dsmc/faceTracker/dsmcFaceTracker.{H,C}`（如触及 `dsmcFoam+.C` 仅限清理已删成员调用，须同步确认 `dsmcInitialise+` 编译通过）。
   - 严禁修改参考仓库 `hyStrath_xcx`、严禁修改 `bjm8` 只读模板或 `deploy-*`。

---

## 3. 正确性承诺与冻结验收标准

- **正确性承诺**：对 `bjm8` `pal-phd` 与 `ocm-moss3d` 生产配置组合保持**精确不变量 + 行为等价**（基线 `b3d22930` vs 候选版）。
- **冻结验收项（缺任一项不放行）**：
  1. **零错误构建**：`source doc/scripts/env.sh && bash doc/scripts/build-dsmcFoam.sh` 编译出新的 `dsmcFoam+` 与 `dsmcInitialise+`（核对新旧二进制路径与 `sha256` 不同）。
  2. **静态洁净门禁**：87 键（或 91 键）在 `src/`、`applications/` 出现次数为 `0`（排除非代码注释误报并同步清理明显过时键名注释）；T3 5 键及 `cellCostQ_` 三处候选入口完整留存。
  3. **基线 vs 候选对照行为等价冒烟**（由 Sol 独立执行）：
     - 在本地使用与 `bjm8` 生产路径一致的 `controlDict`（覆盖 `replicatedMesh + OpenMP + METIS + InitialVolumeWeights + AutoDLB + BackOff + StepTrace + ParMetisDump + MemoryOpt + ArenaCompact + processor low-mem write`，以及 `AcceptCheck=true` 和 `T3 cellCostMode=observe` 两个探针用例）分别跑基线二进制与新二进制；
     - 核对：`Total Iterations` 与 `End main`、`stuck particles = 0`、总粒子数/碰撞数/总能量/DLB 事件步与权重、`StepTrace` 表头与数值、`ParMetisDump` `event.meta`（`smooth 0`、`remapPartW 1`）及 `processor` 写盘完整度与基线严格一致（同种子同拓扑下确定性等价，或记录精确差异项）。
  4. **独立只读终审**：Sol `--review`（`medium`，本地 `read-only`）对照 `git diff` 与 `worklog/log/<topic>/` 证据通过（0 挡上线项）。
- **剩余风险与上线条件**：本地验证算例规模远小于 `bjm8` 500w/5000w（尤其 `InitialNodeMemoryBalance` 多节点路径与大内存 `ShareMeshPages`），因此若本轮选择「仅本地验收」，合并后首次上 `bjm8` 生产前仍须在 `bjm8` 跑一次短冒烟验证再替换 `deploy-*`。

---

## 4. `bjm8` 独立集群短冒烟验证（`plan v1.3`，用户已拍板）

- **批准决定**：决策卡 `dc-20261209-controldict-merge-v1` 已确认——在合入主树之前，先推送至 `bjm8` 独立验证目录编译并运行 1 次 `pal-phd` + `50w` 短冒烟对照；保留 `.worktrees/controldict-cleanup` 待验收收口后再确认清理。
- **超算主机与目录红线**：
  - 允许访问主机：`bjm8`（`ln201.para.bscc`）
  - 生产根 `$D`：`/publicfs01/fs1-m8/home/m8s000774/users/xiao_chen_xiang/611/dsmcFoamPar/v1706/dlb-new`
  - **唯一允许写入的远端目录**：`$D/frozen/controldict-cleanup-20261209/`（含 `cand/` 编译树与 `runs/<run-id>/`）
  - **绝对禁动目录**：`$D/platforms/`、`$D/src/`、`$D/applications/`、全部 `$D/frozen/deploy-*`、全部 `*/template`（`$D/case/pal-phd-3.3.1-react/template/mpi16_omp4` 与 `$D/case/ltz-paper/dlb-new/ocm-moss3d/50wcell-1500wparticle-scale/template` 仅只读拷贝）。
- **作业预算与调度**：
  - **运行补充约束（自 `bjm8-smoke-03` 起生效）**：`bjm8-smoke-02`（Job `6418079`）已完成候选 4 目标在计算节点 `m4cm1102` 的零错误构建（`artifacts.json` 4/4 SHA-256 与 6 项动态库链接验证通过），且 `pal_baseline` 在第 150 步触发 SAR DLB 但因模板 `minRemainingSteps=50`（`remainingSteps=0`）跳过执行导致脚本中止。自 `bjm8-smoke-03` 起将 `pal-phd` 步数由 150 调为 **220 步**、`50w` 由 120 调为 **160 步**（复用已构建并经源码哈希核验的 `cand/`），确保第 150/100 步 DLB 不被末窗守卫拦截。
  - 预算上限：**1 个单节点短作业**（`-p amd_m8_768 -N 1 -n 192 --ntasks-per-node=192 --exclusive --mem=750G -t 01:00:00`），严禁在登录节点编译或运行求解器；
  - 同一计算节点内顺序完成：① 拷贝 `$D/{src,applications,platforms}` 至 `cand/`、校验 16 个基线文件 SHA-256、打 `candidate.patch` 并校验修改后 SHA-256、执行 `wmakeLnInclude` + `wmake -j 16` 重建 `liblagrangian+`、`libdsmcFoam+`、`dsmcFoam+`、`dsmcInitialise+`、核验 `sha256sum` 与 `ldd`；② `pal-phd` 150 步 A/B（`16 MPI × 4 OMP`，`baseline=$D` vs `candidate=cand`，原模板 `controlDict` 仅调整 `endTime`/`writeControl`/`writeInterval 150` 与 `StepTrace`/`ParMetisDump`）；③ `50w` (`ocm-moss3d`) 120 步 A/B（`8 MPI × 24 OMP`，`baseline=$D` vs `candidate=cand`，原模板 `controlDict` 仅调整 `endTime`/`writeControl`/`writeInterval 120`）。
- **冻结验收判据（`bjm8` 短冒烟）**：
  1. 候选在 `bjm8` 计算节点 4 目标编译退出码 `0`，新产物 `liblagrangian+.so`/`libdsmcFoam+.so`/`dsmcFoam+`/`dsmcInitialise+` SHA-256 均与 `$D` 生产基线不同且 `ldd` 严格解析到 `cand/platforms/` 与集群 `PARMETIS`/`I_MPI`；
  2. `pal-phd`（baseline/candidate）与 `50w`（baseline/candidate）共 4 次运行全部退出码 `0`，均含 `Total Iterations`、`End main`、`stuck particles = 0`，0 `fatal`/`segfault`/`MPI abort`/`NaN`/`SIGFPE`；
  3. 关键路径触发实证：`pal-phd` 确认 `16 MPI × 4 OMP`、AutoDLB、`BackOff`、`StepTrace`/`ParMetisDump`、`processor` 写盘；`50w` 确认 `8 MPI × 24 OMP`、`dsmcInSolverFill`、`WorkFeedbackK`、`ShareMeshPages`（`fill=publisher` 实替换）、`CellFacesCsr`、`LazySampleCache`、`ArenaCompact`、AutoDLB 与 `processor` 流式写盘；
  4. 物理量/计数对照：两算例下候选与基线的终态粒子数、总能量相对偏差在正常 DSMC 随机波动范围内（≤ 1%，且如实记录实际相对差）、`processor` 输出文件集数量一致；
  5. 保护红线核验：`$D/frozen/deploy-tpds-dlb-20261208-r2-sngFJX/published.sha256` 完好未动，未修改 `$D` 生产目录或任何 `*/template`。
