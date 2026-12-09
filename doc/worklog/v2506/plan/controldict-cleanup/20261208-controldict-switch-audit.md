# `hyStrath_dlb` (`dsmcFoam+`) `controlDict` 全量开关审计与精简重构方案（`v2`，经 `GPT-6.2-Astra high` 复核定稿）

- **核查与复核日期**：2026-12-08
- **源码基线**：`v1706-dlb` @ `b3d22930`（与 `bjm8:$D` 线上 `V-1.13.2` 源码一致；本次仅只读源码与脚本核验，未修改源码、未连 SSH、未跑算例）
- **复核状态**：已由 `gpt-6.2-astra`（`high`，只读模式）对照全仓源码、`zb-cylinder-react-validate` 5 个验证 case 及 `results/{tpds-dlb,sec32..36}/` 回归脚本完成逐项把关。**最终裁定：同意精简配置入口（采用统一配置解析层 + 显式可选预设），退回激进删键、强行固化旧路径与全局翻转默认值的激进方案**。

---

## 1. 核心结论与关键修正摘要（相比初稿 `v1`）

1. **真实顶层自定义开关总数修正为 `221` 个**（非初稿的 215 个）：
   - 按 `v1` 表格去重实际为 **216** 个，补齐初稿漏扫的 **5 个**真实顶层 `controlDict` 键：
     - `replicatedMeshMemProfile`（`false`）、`replicatedMeshMemProfileEvery`（`10`）、`replicatedMeshMemProfileDetailSteps`（`3`）（`dsmcFoam+.C:126`、`dsmcMemProfile.H:110`、`dsmcMemProfile.C:274,284`；`dsmcMemProfileVmaTags` 依赖总探针且受 `NOMEMPROF=1` 抑制）；
     - `nMinParcelsTvib`（`1`）、`iMeanMinTvib`（`0.01`）（`dsmcVolFields.C:7818,7821`，影响振动温度统计）；
   - 另登记 1 个现存验证模板中的**遗留死输入键**：`replicatedMeshDLBDualConstraint=false`（见于 `zb-cylinder-react-validate` 模板，当前源码无读取点，DLB 固定 `ncon=1`）。
2. **明确排雷：以下开关不可贸然固化或删除（均有现存算例/脚本/语义反例）**：
   - `replicatedMeshDelayedReceive`（3 个 `zb-cylinder-react-validate` replicated case 均显式开启且实际走 `migrateBegin/Finish`）；
   - `replicatedMeshFilterInitialRead`（`mpi4omp2` 验证 case 正在用，会提前初始化 owner 并排除 `latestTime`）；
   - `replicatedMeshOwnerGatedInflow`（改变非 owner 面余量与随机数，换主统计等价性尚未验证）；
   - `replicatedMeshFlatTransfer=false`（受支持逐成员路径 + `sec35` 独立回归）；
   - `replicatedMeshDLBAcceptIncludeFullCost=false`（`tpds-dlb` negative/diagnostic 对照硬依赖）；
   - `replicatedMeshRebalanceSteps`（可在第 5 步执行，`ForceSteps` 受第 30 步守卫限制，`sec32` 回归硬依赖）；
   - `dsmcVolFields{ResidentOutputFields,KeepTovResident,CellWindow,MigrateAccumulators,PruneUnusedCumArrays}` 与 `dsmcFaceTrackerAlwaysAllocate`（涉及续算布局标记、回归矩阵对照与自定义追踪消费者）；
   - `dsmcConstantNParticlesScalar`（须移出写盘合并组，它在时间步模型构造期生效并依赖笛卡尔坐标/库/functionObjects）；
   - `D3` 单测注入桩与 `D4` 校验开关（被 `sec32..36` 回归脚本直接调用，须在迁移调用者后才能退役）。
3. **5 项全局默认值翻转全部暂缓（兼容模式维持旧默认，仅放入显式可选的新预设）**：
   - `DLBRemap`（`false→true`）与 `InitialVolumeWeights`（METIS 下 `false→true`）：**仅在新预设中条件启用**（缺键旧算例维持原行为，避免改变既有 owner/续算/基线）；
   - `DLBHybridThreshold`（`1.6→1e9`）、`SkipPostDiag` 绑定 `!DLBProfile`、`processor` 低内存写盘全局默认开：**反对全局翻转**（尤其低内存写盘默认开须先补齐旧写→新读、新写→旧读、重构及**真实变 `RWF`** 轴对称/球对称对照）。

### 修正后的总处置分布（221 项）

| 处置类别 | 数量 | 定位与处置策略 |
|---|---:|---|
| **A. 上游物理 / 估算 / 气动力矩 / 振动温度键** | **13** | 原样保留（含补齐的 `nMinParcelsTvib`/`iMeanMinTvib`） |
| **B. 保留为顶层核心与显式必选控制键** | **47** | 包含并行入口、核心 DLB、TPDS 复现钩子、以及经排雷确认不可固化的显式选择/兼容回退开关 |
| **C. 通过“统一配置解析层 + 显式预设 / 子字典”收纳** | **77** | 保留旧顶层键兼容覆盖，新增可选预设/子字典将日常手配从 ~35 行压减至 **~8–10 行** |
| **D. 经验证可列入 Batch 3 退役候选的纯废案** | **~34** | 聚焦 `offload`（14）、`AdaptiveAlpha`（6）、`WorkFeedbackK`/`TrendRankK`（12）、`SmoothWeight`（2）等明确证伪/关闭路线（须保留 1 个兼容过渡版本） |
| **E. 待成对审查/待迁移调用者的过渡开关与测试桩** | **~50** | 包含 D2 过渡试验（须成对审查实现+校验）、D3/D4 注入桩与校验探针（先作显式测试入口，待 `sec32..36` 调用者迁移或归档冻结后再清理） |
| **合计** | **221** | **零破坏兼容现有验证集与论文脚本，同时彻底解决长配置易错痛点** |

---

## 2. 六大合并组与五项默认值翻转逐项把关结论

| 议题 | Astra (`high`) 裁定 | 必须保留的边界与修正设计 |
|---|---|---|
| **合并组 1：网格共享（6 开关）** | **条件同意做可选预设** | 保留 `publisher/split` 首触覆盖；逐项独立判断与记录回退原因（页共享限静态网格、CSR 查已绑定与 `parRun`、owned index 依赖 owned collision）；**必须保留 `replicatedMesh + -AMR` 的现有致命报错**，不得将局部快路回退误述为支持 AMR。 |
| **合并组 2：`processor` 低内存写盘** | **条件同意显式预设，反对全局默认开** | 保留 `off / wallOnly / full` 三档（对应 0/5/17 场验收）；保留写后释放与 `trim` 独立覆盖；**移出 `dsmcConstantNParticlesScalar`**（维持常量时间步模型独立入口）。 |
| **合并组 3：Arena 压缩（8 开关）** | **反对互斥三态，同意子字典** | 实际支持**同时**开启事件后压缩与批间压缩；`trimOnly` 仅归还空块、`compact` 会搬移粒子，且保留比例也传给 `compact`。须分开表达“事件后动作”和“批间动作”，保留批大小、空闲门槛、最大搬移量与 pending 防护。 |
| **合并组 4：`InitialNodeMem`（9 开关）** | **同意收纳，反对硬编码为内部常量** | 保留 METIS/体积权重/多 rank 前置条件及全 rank 一致报错；2 个测试注入键保留至 `sec35` 测试迁移完成。 |
| **合并组 5：OpenMP 调度（7 开关）** | **同意收纳进子字典，保留分阶段语义** | 保持默认 move=`static` / collision=`dynamic` / sampling=`guided`，保留前两项非法值回退与 sampling 报错差异，以及单线程路径与 occupancy 依赖。 |
| **合并组 6：DLB 高级参数与诊断** | **同意参数入子字典，反对绑定 `SkipPostDiag = !DLBProfile`** | 源码区分 `needPostDiag` 与 `needWorkBaseline`；保留显式 postDiag 覆盖、独立 `StepTrace`/`ParMetisDump`；保留 `collisionReduceOnlyOnOutput`/`collisionOutputGlobalReduce` 完整真值表与逐 rank 详情/`rank 0 local` 标记语义；保留 `profilePostSummary/Detail` 覆盖全局值能力。 |
| **5 项默认值翻转** | **兼容模式全部维持旧默认** | 仅允许在**显式选定的新预设**中启用 `DLBRemap=true` 与 `InitialVolumeWeights=true`；反对全局翻转 `HybridThreshold`、`SkipPostDiag` 及 `processor` 低内存写盘默认开。 |

---

## 3. 现有验证模板与回归脚本硬引用清单（防踩雷）

| 引用源 | 关键依赖与直接影响 |
|---|---|
| `run/hyStrath/dsmcFoam+/xcx_test/zb-cylinder-react-validate/`（5 case） | 3 个 replicated case 均显式设 `replicatedMeshDelayedReceive true`、METIS、`SkipPostDiag false`、`DLBProfile false`；`mpi4omp2` 另开 `FilterInitialRead`；模板含遗留无读取键 `replicatedMeshDLBDualConstraint false`。 |
| `results/tpds-dlb-20261207/{jobctl.py,compare.py}` | negative/diagnostic 对照显式切 `AcceptIncludeFullCost=false` 与 `SkipPostDiag`；`compare.py:595` 硬性解析**恰好一个显式顶层** `replicatedMeshDLBParMetisDump=false`。 |
| `results/sec32-20261205/`、`sec33-20261206/`、`sec34-20261206/` | §32 同测 `RebalanceSteps=5` 与 `ForceSteps=30` 及独立 CSR validate；§33 拆测 stream/local 与 trim/release；§34 显式测 `wallOnly`、双开关同开、常驻回退与 2 记录批迁移核验。 |
| `results/sec35-20261207/`、`sec36-20261207/` | §35 显式使用非 flat、球坐标变 RWF、节点内存注入桩与迁移/arena 校验；§36 5000w 显式关 `InitialVolumeWeights` 并开 CSR 诊断与 `replicatedMeshMemProfile*`。 |

---

## 4. 全量 221 开关按功能域审计清册（已补齐 5 项漏扫并修正作用说明）

### 4.1 上游物理、估算、气动力矩与振动温度键（13 个，全部原样保留）

| 开关名 | 源码位置 | 默认值 | 真实作用（已核对修正） | 处置 |
|---|---|---|---|---|
| `CAC` | `dsmcCloud.C:812` | `1.0` | 初始化时估算并打印建议时间步长/稳态步数的系数（非碰撞开关） | **保留** |
| `CTC` | `dsmcCloud.C:814` | `1.0` | 初始化时估算建议总时间的系数 | **保留** |
| `sampleSteps` | `dsmcCloud.C:816` | `500` | 初始化估算稳态采样步数 | **保留** |
| `nTerminalOutputs` | `dsmcCloud.C:4994` | `1` | 终端步进摘要打印间隔步数 | **保留** |
| `nMinParcelsTvib` | `dsmcVolFields.C:7818` | `1` | **【补齐】** 振动温度统计所需最小粒子数门槛 | **保留** |
| `iMeanMinTvib` | `dsmcVolFields.C:7821` | `0.01` | **【补齐】** 振动温度统计平均能级下限 | **保留** |
| `writeForceMoment` | `dsmcVolFields.C:11585` | `true` | 是否写出壁面力/力矩 | **保留** |
| `writeForceMomentCoefficients` | `dsmcVolFields.C:11576` | `true` | 是否写出气动力/力矩系数（限 `mixture`） | **保留** |
| `forceMomentCoefficients` | `dsmcVolFields.C:11574` | 子字典 | 手动气动力系数子字典（含 `rhoInf`/`UInf`/`pInf`/`Aref`/`lRef`/`liftDir`，存在即请求输出） | **保留** |
| `forceMomentReferencePoint` | `dsmcVolFields.C:11591` | `(0 0 0)` | 力矩参考点 | **保留** |
| `forceMomentLiftDirection` | `dsmcVolFields.C:11719` | `(0 1 0)` | 自动分支升力方向初值 | **保留** |
| `Aref` | `dsmcVolFields.C:11592` | 无 | 参考面积 | **保留** |
| `lRef` | `dsmcVolFields.C:11593` | 无 | 参考长度 | **保留** |

### 4.2 并行入口、OpenMP、RNG、内存总探针与日志（23 个）

| 开关名 | 源码位置 | 默认值 | 真实作用与核对说明 | 处置 |
|---|---|---|---|---|
| `replicatedMesh` | `dsmcCloud.C:5547`, `particle.C:284` 等 | `false` | 复制网格总入口 | **保留** |
| `useOpenMP` | `dsmcCloud.C:5020` | `false` | OpenMP 并行总开关 | **保留** |
| `openmpThreads` | `dsmcCloud.C:5381` | `omp_get_max_threads()` | 显式线程数 | **保留** |
| `fastRng` | `noTimeCounter.C:77` | `false` | 统一高速线程局部 RNG | **保留** |
| `dsmcInSolverFill` | `dsmcCloud.C:574`, `R:1015` | `false` | 求解器内按分区并行填粒 | **保留** |
| `profileSummary` / `profileDetail` | `dsmcCloud.C:4998,5002`, `V:3725,3727` | `true` / `false` | 全局阶段汇总/详尽计时 | **保留** |
| `profilePostSummary` / `profilePostDetail` | `V:3730,3736` | 同全局 | 可覆盖全局值的 `dsmcVolFields` 后处理计时 | **收纳进子字典（保留覆盖语义）** |
| `collisionReduceOnlyOnOutput` / `collisionOutputGlobalReduce` | `noTimeCounter.C:82,88` | `replicatedMpiDefault` / `!replicatedMpiDefault` | 控制碰撞全局归约时机、逐 rank 详情与 `rank 0 local` 标记 | **保留真值表（可配高级子字典）** |
| `replicatedMeshMemProfile` | `dsmcFoam+.C:126`, `dsmcMemProfile.C:274` | `false` | **【补齐】** 内存探针总开关（`NOMEMPROF=1` 可强制抑制） | **保留（与 VMA 标签联动）** |
| `replicatedMeshMemProfileEvery` | `dsmcMemProfile.C:274` | `10` | **【补齐】** 周期内存采样步间隔 | **收纳进 `memProfile {}`** |
| `replicatedMeshMemProfileDetailSteps` | `dsmcMemProfile.C:284` | `3` | **【补齐】** 早期详尽内存采样步数 | **收纳进 `memProfile {}`** |
| `openmpMove` / `openmpMoveSchedule` / `openmpMoveChunk` / `openmpCollisionSchedule` / `openmpCollisionChunk` / `openmpFieldSampling` / `openmpFieldSamplingSchedule` | `C:5024–5042`, `V:7752,7760` | 见正文 | 分阶段 OpenMP 调度与开关（保留非法值回退/报错差异） | **收纳进 `openmpControls {}`（保留兼容顶层键）** |
| `openmpMoveOrderedReuse` | `R:8604` | `true` | OpenMP 复用 move 有序指针表（带资格条件） | **保留（暂不盲目移除）** |
| `collisionDetailSyntheticOffset` | `noTimeCounter.C:245` | `0.0` | 单测合成偏移注入桩 | **E：显式测试入口，待迁移后退役** |

### 4.3 初始分区与异构节点内存均衡（14 个）

- **保留**：`replicatedMeshDecompMethod`（`"block"`）、`replicatedMeshInitialVolumeWeights`（`false`，仅新预设条件默认开）、`replicatedMeshInitialNodeMemoryBalance`（`false`）；
- **收纳进 `initialNodeMemBalance {}`（保留参数可配，不硬编码）**：`replicatedMeshInitialNodeMemBytesPerParcel`(`200`)、`BytesPerCell`(`950`)、`ToleranceGiB`(`4`)、`MaxMetisCalls`(`3`)、`MinImbalanceGiB`(`16`)、`MaxShift`(`0.15`)、`Particles`(`0`)；
- **E（显式测试/诊断入口，被 `sec35`/`sec36` 引用，暂留至迁移）**：`replicatedMeshInitialNodeMemTestAvailableGiB`、`TestRanksPerNode`、`replicatedMeshInitialCSRDiagnostics`、`replicatedMeshInitialVolumeDiagnostics`。

### 4.4 自动 DLB 核心、触发、门控与重映射（44 个）

- **顶层核心保留（19 个）**：`replicatedMeshAutoDLB`、`replicatedMeshDLBTriggerMode`（可补非法值校验）、`replicatedMeshDLBTriggerWallTime`、`replicatedMeshDLBImbalanceThreshold`、`replicatedMeshSARSteps`、`replicatedMeshDLBSteps`、`replicatedMeshDLBMinGapSteps`、`replicatedMeshDLBMinRemainingSteps`、`replicatedMeshDLBParticleGate`、`replicatedMeshDLBParticleGateThreshold`、`replicatedMeshDLBForceSteps`、`replicatedMeshDLBUbvec`、`replicatedMeshDLBCellWeight`、`replicatedMeshDLBHybridThreshold`（兼容维持 `1.6`）、`replicatedMeshDLBRemap`（仅新预设默认 `true`）、`replicatedMeshDLBBackOff`、`replicatedMeshDLBAcceptCheck`（默认 `false`）、`replicatedMeshDLBAcceptIncludeFullCost`（`true`，**不可移除**，TPDS 对照硬依赖）、`replicatedMeshDLBProfile`、`replicatedMeshDLBSkipPostDiag`（**不可简单绑定 `!DLBProfile`**，保留显式覆盖）、`replicatedMeshDLBStepTrace`、`replicatedMeshDLBParMetisDump`；*(实际 22 项核心/显式必留)*
- **收纳进 `dlbAdvanced {}` / `dlbAcceptControls {}` / `dlbDebug {}`（19 个）**：`BackOff` 5 参数（`ChangedRatio`/`Tol`/`FutileRuns`/`SkipChecks`/`Escalate`）、`Accept` 7 参数（`CoeffA`/`B`/`C`/`EpsRel`/`MaxMigFrac`/`MaxMigPartFrac`/`PaybackFactor`）、ParMETIS 5 参数（`Itr`/`VsizeExp`/`Alpha`/`WeightSumLimit`/`CheckCollective`）、`ParMetisDumpDir`、`ParMetisDumpMaxEvents`；
- **待审/过渡项（3 个）**：`replicatedMeshDLBProfileSteps`（归入 `dlbDebug`）、`replicatedMeshDLBRemapMode`（仅实现 `greedyOverlap`，可列 Batch 3 退役候选）、`replicatedMeshDLBRemapParticleWeight`（`1.0`，仍有转储与加权语义，保留或与转储格式同步审视）。

### 4.5 已证伪 / 待定 DLB 算法实验与 `offload`（40 个）

- **D 类 Batch 3 明确退役候选（34 个，须保留 1 个兼容过渡版本）**：
  - `move offload`（11 个）：`offloadEnable`、`offloadObserve`、`offloadObserveDistMap`、`offloadProbe`、`offloadPlanMode`、`offloadMaxPairs`、`offloadPairBytesCapMB`、`offloadChunkParcels`、`offloadMinGainMs`、`offloadSkipDLBSteps`、`offloadStateDumpStep`；
  - `sample offload`（3 个）：`sampleOffloadProbe`、`sampleOffloadProbeSteps`、`sampleOffloadProbeBlocks`；
  - `AdaptiveAlpha`（6 个）：`replicatedMeshDLBAdaptiveAlpha`、`replicatedMeshDLBAlphaMin`、`replicatedMeshDLBAlphaMax`、`replicatedMeshDLBAlphaGain`、`replicatedMeshDLBAlphaMaxStep`、`replicatedMeshDLBAlphaWorsenTol`；
  - `WorkFeedbackK`（4 个）：`replicatedMeshDLBWorkFeedbackK`、`replicatedMeshDLBWorkFeedbackGain`、`replicatedMeshDLBWorkFeedbackKMin`、`replicatedMeshDLBWorkFeedbackKMax`；
  - `TrendRankK`（8 个）：`replicatedMeshDLBTrendMode`、`replicatedMeshDLBTrendWindowSteps`、`replicatedMeshDLBTrendHorizonSteps`、`replicatedMeshDLBTrendTheta`、`replicatedMeshDLBTrendGain`、`replicatedMeshDLBTrendRelaxation`、`replicatedMeshDLBTrendMaxDeltaK`、`replicatedMeshDLBTrendResetChangedRatio`；
  - `SmoothWeight`（2 个）：`replicatedMeshDLBSmoothWeight`、`replicatedMeshDLBSmoothWeightTheta`。
- **保留 / 按 T3 待定（6 个）**：
  - `replicatedMeshRebalanceSteps`（**保留**：可在第 5 步执行，不可被受 30 步守卫的 `ForceSteps` 取代，`sec32` 硬依赖）；
  - `replicatedMeshDLBCellCostMode`、`replicatedMeshDLBCellCostCoeffs`、`replicatedMeshDLBCellCostDumpEvery`、`replicatedMeshDLBCellCostInterveneEvent`、`replicatedMeshDLBCellCostInterveneFile`（`observe` 与干预事件仍有执行语义；待 T3 决策）。

### 4.6 常规迁移、通信优化与边界控制（20 个）

- **明确保留（8 个，经排雷确认不可误删/误固化）**：`replicatedMeshMigrateInterval`、`replicatedMeshFlatTransfer`（非 flat 有独立回归）、`replicatedMeshMigTakeOrdered` & `replicatedMeshMigReuseBuffers`（同二进制 A/B 用）、`replicatedMeshCollisionStateMigrate`（生产正确性 + 对照）、`replicatedMeshDelayedReceive`（3 个 `zb-cylinder-react-validate` case 显式开启）、`replicatedMeshFilterInitialRead`（`mpi4omp2` 正在用）、`replicatedMeshOwnerGatedInflow`（统计等价未证）；
- **收纳进 `migrationControls {}`（4 个）**：`replicatedMeshMigBufCapMB`、`replicatedMeshTransferChunkMB`、`replicatedMeshAsyncMigration`、`replicatedMeshOverlapBuildThreshold`；
- **E 类待核实/待审退役（8 个）**：`replicatedMeshNoAlltoall`（部分分支仍调 `MPI_Alltoall`）、`replicatedMeshGatherCandidates`、`replicatedMeshOverlapSizeExchange`、`replicatedMeshCollisionStateAllreduce`、`replicatedMeshCollisionUseActiveCells`（均无现存活跃生产引用，核清后入 Batch 3 退役），以及 `replicatedMeshDLBMigrationBatchRecordsTest`、`replicatedMeshOccSelfTest`、`replicatedMeshDLBMigrationVerify`（被 `sec34`/`sec35` 引用，先保留为显式测试入口）。

### 4.7 内存共享、Arena 压缩、场窗口与数据结构（30 个）

- **合并组 1（可选预设 `replicatedMeshMemoryOpt`，保留逐项回退与 `-AMR` 报错，6 个）**：`replicatedMeshShareMeshPages`、`replicatedMeshShareMeshPagesFill`、`replicatedMeshShareTetBase`、`replicatedMeshReleaseParmetisGraph`、`dsmcVolFieldsShareOwnedIndex`、`replicatedMeshCellFacesCsr`；
- **合并组 3（子字典 `dsmcParcelArena {}`，保留事件后/批间可同时启用与 `trim` vs `compact` 区分，8 个）**：`dsmcParcelArenaCompactAfterRebalance`、`dsmcParcelArenaCompactBetweenBatches`、`replicatedMeshDLBMigrationBatchMB`、`dsmcParcelArenaCompactBetweenBatchesMaxMoveMB`、`MinFreeFraction`、`MinFreeMB`、`dsmcParcelArenaTrimAfterRebalance`、`dsmcParcelArenaTrimRetainFraction`；
- **明确保留（8 个，经排雷不可盲目固化移除）**：`cloudOwnedCollisionArrays`、`dsmcCloudUnifyMoveOccupancyView`、`dsmcVolFieldsPruneUnusedCumArrays`、`dsmcVolFieldsCellWindow`、`dsmcVolFieldsMigrateAccumulators`、`dsmcVolFieldsResidentOutputFields`、`dsmcVolFieldsKeepTovResident`、`dsmcFaceTrackerAlwaysAllocate`；
- **E 类成对审查实现+校验后再决定退役（8 个）**：`dsmcParcelArenaCompactTestAsyncPending`（测试桩）、`dsmcVolFieldsLazySampleCache`、`dsmcVolFieldsLazySampleCacheNoHugePage`、`dsmcVolFieldsForceSharedSampleCache`、`cloudOwnedOccupancyCounts`、`cloudOwnedOccupancyMinCells`、`occupancyThreadCountsNoHugePage`、`reactionOccupancyAppend`（不可只删校验入口不删实现）。

### 4.8 `processor` 写盘与输出优化（16 个）

- **核心保留（4 个）**：`replicatedMeshWriteMode`、`replicatedMeshProcessorWriteCloud`、`replicatedMeshProcessorWriteTimeMesh`、`dsmcConstantNParticlesScalar`（**移出写盘组，维持常量时间步模型独立入口**）；
- **合并组 2（可选显式预设 `replicatedMeshProcessorLowMemWrite`，保留 `off/wallOnly/full` 与独立覆盖，兼容模式维持旧默认，9 个）**：`replicatedMeshProcessorStreamCloud`、`replicatedMeshProcessorLocalMesh`、`replicatedMeshProcessorTrim`、`replicatedMeshProcessorReleaseMoveOrdered`、`dsmcVolFieldsOwnedOutput`、`dsmcVolFieldsOwnedOutputWallOnly`、`replicatedMeshOutputSkipZeroMigration`、`replicatedMeshProcessorCompactMeshMaps`、`replicatedMeshProcessorUseOwnedCellLookup`；
- **保留/待迁移测试项（3 个）**：`dsmcVolFieldsResumeWritePrecision`（`17` 默认保留，兼容旧文件须单独验收）、`dsmcVolFieldsResumeForceGeneralRead`（测试入口）、`replicatedMeshProcessorWriteProfile`（诊断开关）。

### 4.9 诊断、校验与转储入口（21 个）

- **保留诊断核心（1 个）**：`dsmcMemProfileVmaTags`（与 `replicatedMeshMemProfile*` 联动，受 `NOMEMPROF=1` 抑制）；
- **E 类保留为显式测试/诊断入口，待回归矩阵迁移后再退役（20 个）**：`cloudInventorySteps`、`dsmcParcelArenaStats`、`dsmcParcelArenaCompactVerify`、`cloudOwnedOccupancyVerify`、`occupancyThreadCountsValidate`、`reactionOccupancyAppendValidate`、`dsmcVolFieldsLazySampleCacheValidate`、`dsmcVolFieldsResumeDump`、`dsmcVolFieldsSampleDumpStep`、`dsmcVolFieldsWindowDiag`、`dsmcVolFieldsWindowHist`、`moveDetailProfile`、`replicatedMeshCellFacesCsrValidate`、`replicatedMeshCollisionStateDiag`、`replicatedMeshDLBVerifyWeights`、`replicatedMeshDebugParticleState`、`replicatedMeshLocalMeshProbe`、`replicatedMeshOverlapBuildValidate`、`replicatedMeshVerifyTransfer`、`replicatedMeshVerifyTransferLimit`（**已修正作用**：限制核验记录数，非打印错误条数）。

---

## 5. 最终推荐落地蓝图（零破坏、分三批推进）

> **论文期间零源码变动替代方案（立即可用）**：若在 TPDS 剩余实验期间就想缓解 35 行长配置痛点，可直接用外置配置模板生成器把预设展开为当前顶层键，**求解器保持 `V-1.13.2` 零改动**，100% 不影响冻结二进制与所有回归脚本。

论文剩余实验全部完成并归档哈希后，建议在独立分支按以下 3 批渐进实施：

1. **Batch 1｜统一配置解析层 + 100% 向后兼容读取（0 行为变更）**
   - 保留现有算法与全部实现，新增统一配置解析层；同时支持旧顶层键与新子字典/预设；
   - **冲突与优先级规则**：显式单键永远覆盖预设；新旧拼法同值仅在 rank 0 提示一次，**异值在进入集合通信前全 rank 一致报错**；保留原有按事件/写步重新读取语义。
2. **Batch 2｜逐组落地显式可选预设并独立验证（旧缺省行为不变）**
   - 依次落地 6 组可选预设（网格共享、`processor` 低内存写盘、Arena 压缩子字典、节点内存、OMP 调度、DLB 预设）；旧配置缺键时 100% 维持旧默认；
   - 最小改动面集中于 `dsmcFoam+.C`、`dsmcCloud.C`、`dsmcReplicatedMesh.C`、`dsmcMeshPageShare.C`、`dsmcProcessorMeshWriter.C`、`dsmcVolFields.C`、`noTimeCounter.C`、`dsmcMemProfile.C`（`dsmcConstantTimeStepModel.C` 维持独立入口）；
   - 逐项验收 5 模式、2-rank、单线程、多场实例、真实变 `RWF`、续算、重构与 `-AMR` 拒绝路径，并做固定配置 ≥3 次 A/B。
3. **Batch 3｜退役纯废案开关（至少保留 1 个兼容过渡版本）**
   - 优先清理 ~34 项已证伪路线（`offload`、`AdaptiveAlpha`、`WorkFeedbackK`/`TrendRankK`、`SmoothWeight`）；
   - **废弃策略**：有等价映射的旧键自动映射并提示一次；请求已删非等价行为的旧键启动期直接报错（打印键名、取值与可复现历史版本）；`D3`/`D4` 测试桩在逐项迁移完 `sec32..36` 调用者与原断言后再删。

---

## 6. 专项收敛分析：仅考虑 `bjm8` 的 `pal-phd` 与 `ocm-moss3d`（不考虑本地算例，2026-12-08 增补）

按用户最新范围约束——**仅考虑 `bjm8` 两大核心算例族（`pal-phd-3.3.1-react` 与 `ocm-moss3d` 50w/500w/5000w），不背负本地 `zb-cylinder-react-validate`、动态网格/`-AMR`、轴/球对称变 `RWF` 与旧 `gathered` 写盘兼容包袱**——我们对本地归档的 **303 份 `bjm8` 真实 `controlDict`** 做了全量交叉统计，结论发生重大简化：

### 6.1 303 份 `bjm8` 真实 `controlDict` 实测分布（基于 221 个源码键）

| 实测类别 | 数量 | 关键事实 |
|---|---:|---|
| **从未在 `pal-phd` 或 `ocm-moss3d` 中出现** | **81** | 包含大量从未启用过的实验路线、过渡项、微调参数与测试桩 |
| **出现但永远为 `false` / `off` / `0` / 空** | **28** | 均为防御性关闭或已停用旧开关（含 `replicatedMeshRebalanceSteps=( )`、`replicatedMeshDLBParticleGate=false` 等） |
| **实际活跃（至少在某算例设过有效值）** | **111** | 含 ~15 个仅单次实验开启的诊断/测试项；日常常规运行核心约 **~70 项**，且大量跨算例同值 |
| **模板僵尸死键（模板写了但源码不读）** | **3** | `replicatedMeshDLBCostModel`、`replicatedMeshDLBDualConstraint`、`replicatedMeshSkipZeroMigration`（源码实际读 `replicatedMeshOutputSkipZeroMigration`），另加 `TrendMode=off` 下 2 行无效残留 `TrendGain`/`TrendResetChangedRatio` |

### 6.2 实测发现的 6 个“反直觉活跃开关”（严禁在未确认前误删）

扫描 303 份真实字典后，确认以下 6 项在 `bjm8` 实际模板中**正在开启**：
1. **`replicatedMeshDelayedReceive = true`**：**`pal-phd`、50w、500w、5000w 四套算例 100% 全开**（非本地算例专属！应保留或直接固化为默认 `true`）；
2. **`dsmcVolFieldsLazySampleCache = true`**：50w / 500w / 5000w 全开（并入内存总开关）；
3. **`reactionOccupancyAppend = true`**：50w / 500w / 5000w 全开（并入内存/并行总开关）；
4. **`replicatedMeshFilterInitialRead = on`**：50w / 500w / 5000w 全开（保留或并入 `replicatedMesh` 读取）；
5. **`replicatedMeshOwnerGatedInflow = true`**：50w / 500w / 5000w 全开（保留）；
6. **`replicatedMeshDLBWorkFeedbackK = true`**：50w / 500w / 5000w 模板实际开着（配 `CellWeight=10, Gain=1, KMin=1, KMax=20`）。虽早期 1200w 证伪，但**清除前须先拍板确认是否在 `ocm-moss3d` 模板中关闭它**，不可静默删源码导致 50w/500w/5000w 行为暗变。

### 6.3 面向 `bjm8` 两大算例的激进精简版处置汇总（221 → ~28 顶层开关）

1. **可直接清除（~105 个，占 48%）**：
   - **全部未启用/证伪路线（38 个）**：`offload`(14)、`AdaptiveAlpha`(6)、`TrendRankK`(8)、`SmoothWeight`(2)、`NoAlltoall`、`GatherCandidates`、`OverlapSizeExchange`、`CollisionStateAllreduce`、`CollisionUseActiveCells`、`RemapMode`、`RemapParticleWeight`、`RebalanceSteps`（`pal-phd` 与 `ocm` 全为空）；
   - **两大算例零使用的旧路径与过度细分项（~25 个）**：`cloudOwnedOccupancy*`(3)、`occupancyThreadCounts*`(2)、`LazySampleCache{NoHugePage,Validate}`+`ForceSharedSampleCache`(3)、`dsmcParcelArenaTrimAfterRebalance`(1)、`dsmcVolFields{ResidentOutputFields,KeepTovResident,OwnedOutputWallOnly}`(3)、`dsmcFaceTrackerAlwaysAllocate`(1)、`AsyncMigration`+`OverlapBuild*`(3)、`ShareMeshPagesFill`(1)、`ProcessorWriteTimeMesh`(1)、`InitialNodeMem{MaxMetisCalls,ToleranceGiB}`(2)、`profilePost{Summary,Detail}`(2) 等；
   - **单测注入桩与在 `bjm8` 永远关闭/未出现的校验探针（~37 个）**：7 个测试注入桩（`SyntheticOffset`、`CompactTestAsyncPending`、`BatchRecordsTest`、`OccSelfTest`、`ResumeForceGeneralRead`、`NodeMemTest*`）+ ~30 个 `Verify`/`Validate`/`Diag`/`Dump`/`Probe`（仅保留 4 个真实用过的诊断开关：`replicatedMeshMemProfile*`、`dsmcMemProfileVmaTags`、`replicatedMeshDLBProfile`、`replicatedMeshProcessorWriteProfile` + 2 个 TPDS 钩子 `StepTrace`/`ParMetisDump`）；
   - **按决策另计（5 + 4 = 9 个）**：`CellCost*`(5，不做 T3 即删)；`WorkFeedbackK*`(4，确认 `ocm-moss3d` 关闭后即删)。

2. **可直接固化为常驻默认（~18 个，四大算例 100% 同值开启/关闭）**：
   - 永远 `true`：`cloudOwnedCollisionArrays`、`dsmcCloudUnifyMoveOccupancyView`、`dsmcVolFields{PruneUnusedCumArrays,CellWindow,MigrateAccumulators}`、`replicatedMesh{FlatTransfer,DelayedReceive,MigTakeOrdered,MigReuseBuffers,CollisionStateMigrate,DLBRemap}`、`openmpMoveOrderedReuse`、`replicatedMeshDLBAcceptIncludeFullCost`（论文不再跑旧负样本后固化）；
   - 固定常量/默认翻转：`dsmcVolFieldsResumeWritePrecision` 固定 `17`、`replicatedMeshDLBAlpha` 固定 `1`、`replicatedMeshDLBVsizeExp` 默认 `0`、`replicatedMeshDLBCheckCollective` 固定 `allgather`、`replicatedMeshDLBParticleGate` 默认翻为 `false`、`replicatedMeshDLBTriggerMode` 默认改为 `legacyWindow`、`replicatedMeshDLBItr` 默认 `1000`、`replicatedMeshSARSteps`/`DLBSteps` 默认 `50`。

3. **合并为 3 个高层总开关（将 `ocm-moss3d` 25+ 行压缩为 3 行）**：
   - **`replicatedMeshMemoryOpt`（1 控 7，默认 `true`）**：`ShareMeshPages` + `ShareTetBase` + `ReleaseParmetisGraph` + `ShareOwnedIndex` + `CellFacesCsr` + `dsmcVolFieldsLazySampleCache` + `reactionOccupancyAppend`；
   - **`replicatedMeshProcessorLowMemWrite`（1 控 9，默认 `true`）**：`StreamCloud` + `LocalMesh` + `Trim` + `ReleaseMoveOrdered` + `OwnedOutput` + `OutputSkipZeroMigration` + `CompactMeshMaps` + `UseOwnedCellLookup` + `ConstantNParticlesScalar`（两大算例均为 3D Cartesian 恒 `RWF=1` 静态网格，可直接成套默认开！）；
   - **`dsmcParcelArenaCompact`（1 控 6，默认 `afterDLB`）**：`off` / `afterDLB` / `betweenBatches`（`betweenBatches` 内部自动包含 `afterDLB`）+ `replicatedMeshDLBMigrationBatchMB`（默认 `256`，紧内存改 `64`）。

4. **最终 `bjm8` 两大算例极简 `controlDict` 形态（仅 ~12 行差异化配置）**：
```cpp
// pal-phd 与 ocm-moss3d 共享极简核心（其余均已固化/合并默认生效）
replicatedMesh                        true;
useOpenMP                             true;
openmpThreads                         48;         // pal-phd 填 4
fastRng                               true;
dsmcInSolverFill                      true;       // pal-phd 不需填粒则 false
replicatedMeshDecompMethod            metis;
replicatedMeshInitialVolumeWeights    true;       // 按算例开/关
replicatedMeshWriteMode               processor;  // 自动启用 LowMemWrite
replicatedMeshMemoryOpt               true;       // 一键开 7 项内存/共享优化
dsmcParcelArenaCompact                afterDLB;   // 紧内存改 betweenBatches

// 自动 DLB 核心（已默认 legacyWindow / Remap=true / AcceptCheck=false / ParticleGate=false）
replicatedMeshAutoDLB                 true;
replicatedMeshDLBBackOff              true;
replicatedMeshDLBImbalanceThreshold   1.5;
replicatedMeshDLBCellWeight           10;         // pal-phd 填 0 或 5
replicatedMeshDLBMinGapSteps          50;
replicatedMeshDLBMinRemainingSteps    50;
replicatedMeshDLBSkipPostDiag         true;       // clean 计时关诊断通信
```

