# `opt-500w-v114` Phase 3｜`move` 跨 CCX 扩展性与边界锁诊断优化计划

- **Plan 版本**：`v1.1-frozen`（已于 `2026-12-11` 经用户决策卡 `dc-20261211-p3go` 冻结开工：首轮实施 `P3-0` + `P3-1 (blockStatic)` + `P3-3`，暂缓 `P3-2`；`bjm8` `amd_9755-m83` Stage 3A 跑 250 步 9 臂严格单开消融与两端拆账）
- **专题目录**：`doc/worklog/v2506/{plan,report}/opt-500w-v114/`，`worklog/log/opt-500w-v114/`
- **开发隔离**：继续复用既有隔离工作区 `.worktrees/opt-500w-v114`（建立在 Phase 1+2 补丁快照 `phase2-review1.patch` 之上）；保持主 checkout、`bjm8` 生产 `$D`（`deploy-v1135-20261210`）及既有候选 `cand-v114p1-20261211`、`cand-v114p2-20261211` 洁净未动
- **前置基线**：
  - Git 基线：`v1706-dlb` @ `a606c70e` + `doc/worklog/v2506/report/opt-500w-v114/evidence/phase2-review1.patch`（SHA-256 `95da162d…`）
  - `bjm8` `amd_9755-m83` 512 核 500 步历史参考：`doc/worklog/v2506/report/opt-500w-v114/evidence/bjm8-m83-6arm-summary.csv`（Job `6490034` 5 档 DLB + Job `6492211` `base-512x1`）
  - **Phase 3 正式对照基线（`C2-clean`）**：Phase 1 (`integralScale` + `backOff(imbalance)`) + Phase 2 **`P2-1`–`P2-5` 开启、`P2-6`（`reactionOccupancyTiledShift`）关闭**（同作业配对以 `C2-clean` 为基准，历史 `C2` 仅作参考）
- **风险档位**：高风险任务（涉及 `Cloud<dsmcParcel>::move()` OpenMP 调度与边界回调并发锁）
- **前期只读勘察与预审档案**：
  - Astra 摸底：`doc/worklog/v2506/plan/opt-500w-v114/20261211-phase3-astra-explore.md`（0-Token 审计 `SSH=0`）
  - Sol 预审：`doc/worklog/v2506/plan/opt-500w-v114/20261211-phase3-sol-prereview.md`（0-Token 审计 `SSH=0`）

---

## 运行补充约束（含生效起点）

- **自 `Phase 3 run-01` 起生效（继承 `bjm8` `amd_9755-m83` 全部已验真约束 + Sol 预审修订）**：
  1. **目标分区与隔离边界**：在 `bjm8` `amd_9755-m83`（256 核/节点、双 NUMA `0-127`/`128-255`、32 CCX × 8 核、`MaxMemPerCPU=2764M`）执行隔离候选编译 `$D/frozen/cand-v114p3-20261211/`（`--time=00:25:00`）与独立运行 `$D/case/ltz-paper/runs/opt-500w-v114-p3-s3a-m83-20261211/`（`--time=00:42:00`，合计申请上限 `<= 1.43 节点时 < 1.5 节点时`），**严禁覆写 `$D`、`cand-v114p1-*`、`cand-v114p2-*`、`deploy-*`、`base` 与只读模板**；
  2. **本地与远端 8 目标构建入口**：本地编译门禁沿用已验证专题入口 `bash worklog/log/opt-500w-v114/scripts/local_build.sh pre` / `post`（8 目标全编 + 6 件 `ldd`/`SHA` + 3 个绝对路径 `-help`）；`bjm8` 隔离构建沿用 16 核 `amd_9755-m83` 8 目标编译与 6/6 校验；
  3. **代码范围与 `.H` 最小化**：优先 `.C` 内实现（`src/lagrangian/basic/Cloud/Cloud.C`、`src/lagrangian/dsmc/clouds/dsmcCloud.C`、`src/lagrangian/dsmc/parcels/dsmcParcel.C`），仅当跨编译单元 `cloudOpenMP` hook 必须声明时才最小化增补 `dsmcCloud.H`；首轮**暂不改 `dsmcReplicatedMesh.C`**（待拆账证实 `compact` 占大头再决定是否立项 `P3-2`）；
  4. **监控与解析防坑**：修复 `bjm8` 控制器对 `§35 P0` 跨 rank stdout 交错行的容错解析；`replicatedMesh` 严禁 `decomposePar` / `-parallel`、`profileDetail` 保持默认关闭；新增每线程网格缓冲 `== 0`。

---

## 1. 实证问题与核心待拆解假设（Job `6490034` 512 核 500 步）

| 配比 | CCX/rank | 粒子/rank | `move max` | 相对 `64x8` 增量 | `clock 10→490` |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **`64x8-C2`** | 1 | ~2.9M | `95.74 s` | 基线 | `228.0 s` |
| **`32x16-C2`** | 2 | ~5.8M | `114.70 s` | `+18.96 s (+19.8%)` | `256.0 s` |
| **`16x32-C2`** | 4 | ~11.7M | `128.09 s` | `+32.35 s (+33.8%)` | `292.0 s` |
| **`8x64-C2`** | 8 | ~23.3M | **`146.44 s`** | **`+50.70 s (+53.0%)`** | `357.0 s` |

经 Astra 摸底与 Sol 预审确认，目前 `+50.70 s` 为未分摊增量，源码级存在 **4 个候选根因**，必须**先用 `P3-0` 定量拆账并做纯配置调度 A/B**，再按实测秒数精准下刀，避免再出现 `P2-6` 式负优化：
1. **调度与跨 CCX 局部性 / 线程尾延迟**（`Cloud.C:1138, 1220–1269`）：`occupancyMoveInput` 按 cell 分组但热循环用 `static,64` 轮转跨 8 CCX；
2. **边界全局锁竞争**（`dsmcParcel.C:1398–1429`）：2 个 `dsmcDeletionPatch`（`dsmcNoPorousMediumMeasurements` 下实际零共享写）与 `dsmcDiffuseWallPatch` 共用 `critical(dsmcMoveBoundary)`；
3. **容器收尾与内存分配**（`Cloud.C:1211, 1317–1423`）：每步有删除时分配 `keepParticleFlags`（~`22 MiB/rank`）与 `survivingParticles`（~`178 MiB/rank`）并拷贝、释放（注：经 Sol 核实，统一视图下 `releaseMoveOrderedParcelsKeepOccupancy()` 会在每步建完 occupancy 后释放 ordered，简单 swap 无法跨步零分配，必须等 `P3-0` 证实 `compact` 占比显著才值得立项单缓冲迁移闭环）；
4. **主线程串行删除摘链**（`Cloud.C:1412–1415`）：`8x64` 单 rank 待删粒子数为 `64x8` 的 8 倍。

---

## 2. 技术设计方案（已吸收 Sol 预审全部 5 项修订，全部默认 `false`/`legacy`）

### 2.1 `P3-0`：轻量 `move` 内部 6 项可加和拆账 + 边界锁稀疏诊断（`profileMoveBreakdown`，默认 `false`）
- **可加和对账 6 分项**（同时输出 **rank-max** 与 **累计 `move` 最大那个 rank 的完整单行分项** + 同窗总表，保证 `prep + track + compact + serialDel + publish + residual == move_total`）：
  1. `prep`：输入选择、指针快照与 `keepParticleFlags` 准备；
  2. `track`：完整并行跟踪区墙钟，及各线程到达末端 barrier **前**写入缓存行隔离私有槽的 `t_min / t_mean / t_max`（`tail = t_max - t_mean` 直接区分“线程尾延迟”与“单线程变慢”）；
  3. `compact`：有删除路径的 `survivorCounts`/`deleteCounts` 扫描、前缀和、`survivingParticles`/`deletedParticles` 分配与稳定填表；
  4. `serialDel`：`forAll(deletedParticles) deleteParticle(...)` 串行摘链与删除总数；
  5. `publish`：零删除 `storeMoveOrderedParcels` 拷贝与有删除 `transferMoveOrderedParcels` 发布；
  6. `residual`：`move_total - (prep + track + compact + serialDel + publish)`（模板前导、`endMoveAppendCapture` 等残余）。
- **边界锁稀疏采样（零热路径放大）**：仅在 `profileMoveBreakdown true` 时启用；按线程错相稀疏采样（默认每线程每 64 次命中采样 1 次，采样率可调），分 `deletion` / `other(wall/cyclic)` 记录入锁前、入锁后、释放前耗时及总命中数（累计线程等待只作竞争指标，**绝不与 `track` 墙钟相加**）。关闭时零读钟、零计数、零打印；并在 `Stage 3A` 首对用 `C2-clean` 开/关实测插桩扰动。

### 2.2 `P3-1`：连续块静态调度 + 既有配置 A/B（`openmpMoveDispatchMode`，默认 `legacy`）
- **既有纯配置对比（零代码改动）**：直接用现有 `openmpMoveSchedule` / `openmpMoveChunk` 在 `8x64` 对比 `static,64` vs `static,512` vs `guided,64`，立刻区分“跨 CCX 局部性”与“线程尾延迟”；
- **代码项 `blockStatic`（吸收 Sol 缩队修订）**：当 `openmpMoveDispatchMode blockStatic;` 时，对逻辑切片 `0..nSlices-1`（校验 `threadOffsets` 从 `0` 单调增至 `N`，允许空片）使用 `#pragma omp for schedule(static)`（或 `for (s = tid; s < nSlices; s += team)`），确保**即使 `team < moveThreads` 缩队也 100% 覆盖全部粒子、零遗漏零重复**；
- **`sec34_p3_dispatch` 审计修订**：`legacy` 模式完整保留原 `(i/moveChunk)%team` 校验；`blockStatic` 记录请求线程、实际 `team`、逻辑切片与总访问数校验；
- **`ccxGuided` 暂缓至拆账后**：经 Sol 指出“若激波重负载集中在 1 个 CCX 组内，仅组内偷活会导致最长组无外部支援，极端可达 8× 失衡”，因此待 `P3-0` + `static,512`/`guided,64`/`blockStatic` 实证尾部与局部性特征后再决定是否需要跨组窃取设计。

### 2.3 `P3-3`：精确删除边界免锁快路径（`openmpMoveLockFreeDeletion`，默认 `false`）
- **精确类型与有效期安全边界（吸收 Sol 修订）**：
  - 严禁启动永久缓存；当开关启用时，在 **`controlBeforeMove()` 之后、进入 `Cloud::move()` 之前**由主线程按当前 `boundaries().patchBoundaryModels()` 与 `porousMeas()` 逐个重算每 patch 1-bit 免锁资格，跟踪期间只读，退出 `Cloud::move()` 后立即撤销；
  - 授予条件严格限定为精确动态类型匹配：**`typeid(model) == typeid(Foam::dsmcDeletionPatch)`** 且 **`typeid(cloud.porousMeas()) == typeid(Foam::dsmcNoPorousMediumMeasurements)`**（拒绝一切派生子类）；
  - 命中免锁资格时跳过 `critical(dsmcMoveBoundary)`，仍调用原 `model.controlParticle(p, td)`（仅置线程私有 `td.keepParticle = false`）；其余所有模型（含 `dsmcDiffuseWallPatch`、cyclic）严格走原锁。

### 2.4 `P3-2`（`Cloud::move()` 单缓冲复用闭环）：条件暂缓（待 `P3-0` 拆账证实后再立项）
- 经 Sol 预审确认，统一视图在每步建完 occupancy 后调用 `releaseMoveOrderedParcelsKeepOccupancy()`，简单 swap 无法跨步零分配，完整单缓冲复用需同步改造 `dsmcReplicatedMesh.C` 迁移 `kept` 闭环并核算 `+710 MiB/节点` 容量账。
- 因此**本期首轮暂不写 `P3-2` 代码**；若 `Stage 3A` `P3-0` 拆账实测 `compact`（分配+拷贝+发布）占比 **`>= 8 s`**（在 `8x64` 占 `move` 增量显著份额），再按 Sol 预审的单缓冲交接方案单独立项 `Phase 3-Wave B`。

---

## 3. 科学计算 5 字段派活与验收契约

- **改动假设**：通过 `P3-0` 精确定量 `8x64`（`146.44 s`）相对 `64x8`（`95.74 s`）的 `+50.70 s` 拆账归因，并在同阶段以纯配置（`static,512` / `guided,64`）+ 最小低风险代码项（`P3-1 blockStatic` 与 `P3-3` 精确删除免锁）做严格单开消融，实证局部性、尾延迟、边界锁、容器分配四者的真实贡献，仅保留净提速且过门禁的项进入 500 步 4 档正式验收。
- **参考基线**：
  - 源码基线：`.worktrees/opt-500w-v114`（`a606c70e` + `phase2-review1.patch`）；可写范围限于 `.worktrees/opt-500w-v114/src/lagrangian/basic/Cloud/Cloud.C`、`.worktrees/opt-500w-v114/src/lagrangian/dsmc/clouds/dsmcCloud.{H,C}`（`.H` 仅最小声明，能免则免）、`.worktrees/opt-500w-v114/src/lagrangian/dsmc/parcels/dsmcParcel.C` 及 `worklog/log/opt-500w-v114/scripts/`；
  - **`bjm8` `amd_9755-m83`（2 节点 512 核，单轮不重复）两阶段验证**：
    - **Stage 3A（拆账 + 单项严格消融，1 个 ~28 分钟作业，统一用同二进制、250 步 `endTime 0.00125` 覆盖 2–3 次 DLB 与稳定反应激波期）**：
      - `8x64`（7 臂，每臂 ~2.5–3 分钟，合计 ~20 分钟）：
        1. `8x64-C2-clean`（关诊断，正式净收益对照基线）
        2. `8x64-C2-diag`（开 `P3-0`，测插桩扰动 + 拿到 `prep/track/tail/compact/serialDel/publish/lock` 完整账单！）
        3. `8x64-sched-s512`（关诊断，纯配置 `static,512`）
        4. `8x64-sched-g64`（关诊断，纯配置 `guided,64`）
        5. `8x64-P31-block`（关诊断，单开 `P3-1 blockStatic`）
        6. `8x64-P33-lockfree`（关诊断，单开 `P3-3` 精确删除免锁）
        7. `8x64-combo`（关诊断，组合 `P3-1` 优胜调度 + `P3-3`）
      - `64x8`（2 臂，每臂 ~2 分钟，合计 ~4 分钟）：
        8. `64x8-C2-clean`（关诊断）
        9. `64x8-C2-diag`（开 `P3-0`，与 `8x64-C2-diag` 两端精确对账 `+50.7 s` 差值来源！）
    - **Stage 3B（条件触发：仅当 Stage 3A 存在实测净提速项时执行）**：
      - 同 2 节点 512 核跑 **500 步** 匹配配对（`64x8 / 32x16 / 16x32 / 8x64` × `C2-clean` vs 胜出 `C3` 组合，或按 Stage 3A 结论定向验证），并与冻结 `base-512x1`（Job `6492211`）合龙；若 Stage 3A 显示 `compact` 占比 `>= 8 s` 或 `diffuseWall` 锁占比显著，先回交用户决定是否进入 Wave B 编码。
- **正确性承诺**：
  - **精确不变量**：① 每步每粒子恰好处理 1 次（含缩队 `team < moveThreads`、空 rank、`1 < N < team`）；② `P3-3` 固定快照下删除粒子 ID、幸存顺序与通量与关开关参考逐元素一致，派生子类与模型替换后必拒绝免锁；③ `stuck_max == 0`；④ 默认开关下与 `C2-clean` 完全等价；
  - **观测物理偏差门禁**：`bjm8` `500w` 各臂（`nTerminalOutputs 10`，沿用 Phase 1/2 统一终端采样口径：250 步 25 帧 / 500 步 50 帧，避免每步全局归约扭曲性能）相对同窗 `C2-clean`（及 500 步时对 `base-512x1`）严守 **粒子 `< 0.05%`、能量 `< 0.02%`、末步与全采样帧累计碰撞 `< 0.20%`、全采样帧 `stuck_max == 0`**；本地 `M1`（1.95M）能量 `< 0.05%`、累计碰撞 `< 0.20%`、单步 `< 1.0%`；注：`Phase 3 opt summary:` 始终记录路径命中计数用于审计，`profileMoveBreakdown false` 时严格零新增读钟与零拆账打印；
  - **内存上限门禁**：新增每线程网格缓冲 `== 0`；`C3` 双节点峰值内存 `<= C2-clean * 1.05`；
  - **本期排除项**：`P3-2` 迁移闭环（待拆账证实后立项）、`dsmcDiffuseWallPatch` 拆锁、`post`（`evolve_fields`）优化、`AoS→SoA` 重构、主树合入与线上 `$D` 发布。
- **必须触发的行为与验证矩阵**：
  - **本地 WSL（`local_build.sh` 8 目标全编 + Sol 独立 `--test`）**：
    - `M1`：`zb-cylinder-react-validate` `2r×4t` 300 步 `C2-clean` vs `P3-1`/`P3-3`；
    - `M2`：2/4 ranks × 实测观察到缩队 `team=1/3/4/8/9`、`1 < N < team`、空 rank、0 删除/有删除交替、仅测试占位检测防重访/遗漏；
    - `M3`：`P3-3` exact/exact 命中 + 两侧派生子类负样本 + reload/同索引替换后资格撤销 + 固定快照逐元素一致性；
    - `M4`：`P3-0` 6 项加和对账（`residual` 合理、最大 rank 完整行）+ `Phase 3 opt summary:` 独立命中计数 + 比较器负样本。
- **预算上限与停止线**：
  - `bjm8` Phase 3 首轮封顶 **1 次 16 核隔离编译 + 1 次 Stage 3A（~28 分钟，2 节点），总计 ≤ 1.5 节点时**；根据 Stage 3A 拆账与消融实测结果回交用户拍板是否进入 Stage 3B 或 Wave B（`P3-2` / `diffuseWall` / 其他实证大头），绝不盲跑。
