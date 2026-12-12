# opt-500w-v114 Phase 3 Wave B 优化实施计划（`dsmcDiffuseWallPatch` 去全局壁面锁）

> **版本**：`v1.1-frozen`（用户通过 `dc-20261212-wavebgo` 正式冻结，选定 **矩阵 A：8 臂全 4 档 `G` vs `G+W`，总预算停止线 `≤ 2.0 nh`**）  
> **专题**：`opt-500w-v114`（Phase 3 Wave B）  
> **工作目录**：隔离工作树 `.worktrees/opt-500w-v114`（严禁改主 checkout 业务源码、严禁覆写 `bjm8` 生产 `$D`、严禁自动 `git commit/push`）  
> **上游依据**：
> - Stage 3A 报告：`doc/worklog/v2506/report/opt-500w-v114/20261211-phase3-move-stage3a-report.md`
> - Astra 只读勘察：`doc/worklog/v2506/plan/opt-500w-v114/20261212-phase3-waveb-astra-explore.md`
> - Sol 交叉预审：`doc/worklog/v2506/plan/opt-500w-v114/20261212-phase3-waveb-sol-prereview.md`

---

## 1. 目标与核心问题定案

Stage 3A（`bjm8 amd_9755-m83` 2N 512 核、500w 250 步，Job `6493339`）通过 `P3-0` 精确拆账（残差 `0.00049%`）证实：
- `64x8 → 8x64` 的 `move` 劣化（`47.65 → 70.98 s`，`+23.33 s`）主因是 `dsmcDiffuseWallPatch` 争抢 rank 全局 `#pragma omp critical(dsmcMoveBoundary)` 锁：`8x64-C2-diag` 上 `boundary other` 共 `63.66M` 次撞击，累计锁等待 `3,898.62 thread·s`（512 配置线程均摊 `7.61 s/线程`，且 `95.8%` 集中在 3 个壁面 rank），累计串行持锁 `54.13 s`；
- 即便在 `64x8` 主力档，最慢 `move` rank（`r36`，`47.65 s`，`deletes=0`）也是承载 `10.51M` 次壁面撞击的纯壁面 rank；
- 纯配置 `guided,64` 拆散 64 线程锁车队使 `8x64` `move` 降至 `51.14 s`（`-28.6%`），但单 rank 壁面串行持锁仍未解除；`compact` 全 rank 最大仅 `0.78 s`，正式放弃 `P3-2`。

**Wave B 目标**：在不违背“新增每线程网格缓冲 `== 0`”与物理精确性门禁的前提下，绕过 `dsmcDiffuseWallPatch` 的 rank 全局边界锁，将漫反射计算、内能与随机采样、入/出射通量计算全部释放到线程内无锁并行执行，并采用**每 rank 256 路分面条带锁 + 条带私有 dirty bitmap + 步末串行 `markTouched` 发布**完成测量提交，力争同时提升 `64x8 / 32x16 / 16x32 / 8x64` 全档位性能。

---

## 2. 架构设计、三大隐藏竞态治理与预审阻断闭环

### 2.1 方案 C：256 路分面条带锁 + 条带私有 dirty bitmap（解决预审阻断 #3）
- **排除方案 A（每线程稠密壁面副本）**：500w `8x64` 新增 `~2.25 GB/rank`，5000w `8x32` 高达 `~11.3 GB/rank`，违背零每线程网格缓冲红线。
- **排除方案 B（每线程稀疏事件日志）**：热 rank 约 `15 MB/步` 动态增长且有步末排序/合并尾部成本。
- **采用方案 C（固定地址 256 路分面条带锁 + 唯一块号 dirty bitmap）**：
  1. **唯一块索引与尾块防越界**：在步前串行快照中，对每个合格壁面 patch `p`（面数 `F[p]`）计算 `B[p] = (F[p] + 7) / 8`（`F[p] == 0` 时 `B[p] = 0`），按前缀和分配全局唯一块号 `gb = patchBlockBase[p] + (faceI >> 3)`。
     - 锁条带号 `stripe = gb & 255`（仅共享锁，不混用 dirty 槽）；
     - 条带内局部块号 `lb = gb >> 8`，物种 `s` 与块内面偏移 `bitInBlock = faceI & 7` 映射到该条带私有 `uint64_t` 切片 `words[(s * blocksInStripe[stripe] + lb) * 8 / 64]`，移位量严格保证 `< 64`，并在反解发布时按 `faceI < F[p]` 精确裁剪尾块。
  2. **内存对齐与 `omp_lock_t` 生命周期**：256 个条带槽采用固定地址堆分配（C++11 显式 64B 对齐分配封装 `posix_memalign`/对齐缓冲区），逐个调用 `omp_init_lock` 并在析构时 `omp_destroy_lock`，**严禁拷贝、赋值或 `std::vector` 重配搬迁**。按 8 连续面成组降低 SoA 测量数组伪共享（不作“现有 OpenFOAM SoA 指针必按 64B 对齐”的过度断言）；同一 `(species, patch, face)` 数值累加与对应条带私有 dirty word 置位严格在同一把条带锁内完成，零数据竞争、条带间 bitmap 零伪共享。
  3. **内存量级（待实测核准）**：按 5 组分、50k / 500k 壁面估算，每 rank 新增结构约 `~64 KB / ~350 KB`（`0` 每线程网格缓冲），最终峰值以双节点 cgroup 实测为准。
  4. **步末发布与清零闭环**：待外层 `Cloud::move()` 所有 OpenMP 线程退出后、且在快照失效或重配前，主线程扫描 `anyDirty != 0` 的条带，按置位反解 `(s, patchI, faceI)` 调既有 `markTouched` 去重登记并清空对应 dirty word 与 `anyDirty`。

### 2.2 三大隐藏竞态治理与退化/RNG 契约（解决预审阻断 #4）
1. **`dsmcPatchBoundary::preIE_` / `preIMom_` 共享可变成员**：入射能量与动量在近法向建基扰动**之前**采集并保存在本次撞击的栈局部 struct 中，原基类成员与虚接口原封不动保留给未放行模型。
2. **壁面私有 RNG 流与物理等价性**：
   - 开关开启时，在 `MovePhase3` 中按实际并发线程数维护每线程独立壁面 RNG 流（复写 `dsmcFastRng` 同族 64-bit 优质流，以 `replicatedMesh().myRank()` + `workerId` + `timeIndex` + 步内外层 move 调用序号确定互不重叠的独立流；每次外层 `dsmcCloud::move()` 仅播种一次，步内多次 tracking pass 按 worker 续流；DLB 改 owner 不重置种子）。
   - **彻底切断 `cloud_.rndGen()` 回退**：覆盖 `dsmcPatchBoundary` 近法向建基扰动（`:220-263`）、平动 Box-Muller 切向高斯对（`u1` 防零 `max(u1, VSMALL)`）与向内法向 `max(1 - u, VSMALL)`、转动三分支（`<SMALL` / `~2` / `>2` 原 `[0,10)` 拒绝采样）、振动逐模 `thetaV_m` 整数截断、以及**电子能级采样（修复 `:6818` 内部调 `randomLabel` 回退 `rndGen_` 的隐藏竞态，提议 `[0, jMax]` 与简并度/Boltzmann 接受判定全走私有流）**。
   - **近法向建基退化有界守卫**：旧实现在轴对齐纯法向（切向恒为 0）时乘法扰动可能无限循环；快路径保留前 16 次原扰动尝试，超限后回退确定性正交切向量基 `(t1, t2) ⊥ n`（仍保持两独立标准正态切向与向内法向分布），并配单测验证。
3. **`boundaryMeasurements` 隐式 `markTouched` 竞态**：新增无 `markTouched` 副作用的整击直接提交方法（按既有前后次序更新全部 `17+m` 字段并由条带锁保护）及步末串行登记方法；快线程绝不碰 3 个全 rank `DynamicList`。

---

## 3. 可执行准入白名单、范围收紧与计时对账（解决预审阻断 #1、#2、#5）

### 3.1 开关与严格准入规则（缺一即回退原全局锁）
- 新增 `controlDict` 开关：**`openmpMoveLockFreeDiffuseWall`**，默认 **`false`**（关闭时零额外内存分配、100% 走旧路径与旧 RNG）。
- **明确支持范围（收紧过度承诺）**：
  - 仅承诺运行时从 `mesh_.time().controlDict()` 热切 `openmpMoveLockFreeDiffuseWall` 及 `dsmcDiffuseWallPatch` 既有的就地属性更新（`velocity_`、`temperature_`）；
  - 仅支持**固定网格拓扑**与真实 `replicatedMesh` OpenMP move（支持 replicatedMesh DLB 迁移 owner；若检测到网格拓扑变化/`autoMap`/patch 或面数变化或 `boundariesDict` 换型重排，立即禁用 Wave B 并整步安全回退原路径，避免触发 OpenFOAM 既有 `touchedStamp_.setSize(nFaces,-1)` 与 `cleanStamp_=0` 重置缺口）。
- **可执行 6 条准入白名单（每步进并行区前串行校验）**：
  1. 已开启 `openmpMoveLockFreeDiffuseWall`、处于真实 `replicatedMesh` 的 OpenMP move 且固定拓扑未变；
  2. `typeid(patchModel) == typeid(dsmcDiffuseWallPatch)`（精确类型匹配，100% 拒绝催化/黏附/吸收/混合反射等所有派生类）；
  3. `typeid(cloud.porousMeas()) == typeid(dsmcNoPorousMediumMeasurements)`（精确匹配）；
  4. 时间步模型为已审计的恒定/只读步长模型，且 `patch → model → patch` 双向映射一致、索引与 `boundaryMeasurements` 尺寸有效、壁面几何与温度有效；
  5. **无混写冲突**：目标 `patchI` 不被任何 cyclic 模型或其他未审计回调写入同一 `(patchI, faceI)` 测量槽；**已黏附粒子解吸路径（`dsmcParcel.C:1630-1653`）明确留在原临界区路径（不传 fast 标志）**，若本步存在可能走旧路径写同一合格壁面槽的回调，则进并行区前整步回退；
  6. 进并行区前串行预热 `mesh_.faceAreas()`。

### 3.2 计时归账与零开销命中对账
- **不漏账**：每步新增的开关重读、资格快照校验、`faceAreas()` 预热与按需配置全部放在外层 `move_total` / **`prep`** 计时段内（不放进计时外的 `prepareOpenMPMoveMeshData()`）；步末串行 dirty 发布放在 `Cloud::move()` 返回后、快照失效前，计入外层 **`publish`** 一次；单 rank 完整行维持 `abs(residual) / move_total < 0.1%`。
- **完整命中对账（零钟读开销）**：`Phase 3 opt summary` 增打 **`lockFreeWallHits`** 与 **`lockFreeWallFallbackHits`**（均按线程累加后步末汇入 rank，无需开 `profileMoveBreakdown`）。正式 500 步 `G+W` 臂验证 `lockFreeWallHits > 0 && lockFreeWallFallbackHits == 0`；本地 1.95M `P3-0` 诊断臂验证 `boundary other == 0`（及 `Wave B + P3-3` 联合臂总边界锁归零）。

### 3.3 实施分批与 9 个源码文件清单（`.worktrees/opt-500w-v114`）
- **Batch 1（内核公式与显式 RNG，不改分派）**：
  - `src/lagrangian/dsmc/clouds/dsmcCloud.H`、`.C`（显式私有 RNG 版转/振/电内能采样，消除 `:6818` 回退）
  - `src/lagrangian/dsmc/boundaries/basic/dsmcPatchBoundary/dsmcPatchBoundary.H`、`.C`（栈局部入射/出射测量计算 + 显式 RNG 有界建基）
  - `src/lagrangian/dsmc/boundaries/derived/patchBoundaries/dsmcDiffuseWallPatch/dsmcDiffuseWallPatch.H`、`.C`（非虚 `controlParticleFast`，保留深度温度与壁速）
  - `src/lagrangian/dsmc/boundaryMeasurements/boundaryMeasurements.H`、`.C`（无 `markTouched` 副作用的整击提交与步末串行登记入口）
- **Batch 2（条带锁、dirty 发布、分派与诊断）**：
  - `src/lagrangian/dsmc/clouds/dsmcCloud.H`、`.C`（`MovePhase3` 256 路对齐条带锁、唯一块号 dirty bitmap、步前校验与预热、步末发布计时与 `lockFreeWallHits`/`lockFreeWallFallbackHits`）
  - `src/lagrangian/dsmc/parcels/dsmcParcel.C`（仅真实碰壁分派接 exact diffuse 快路径，解吸路径保持原锁；不改 `Cloud.C`、`trackingData`、parcel 144 B 与 flat 120 B 断言）

---

## 4. 本地验证与终审门禁（上机前全部通过）

1. **8 目标全编与 6 件核验**：从主 checkout 跑 `bash worklog/log/opt-500w-v114/scripts/local_build.sh pre` 与 `post`，验 6 件 SHA/`ldd not_found=0` 与 3 个绝对路径 `-help`。
2. **确定性内核单测**：重跑既有 `python3 worklog/log/opt-500w-v114/scripts/test_p3_kernels.py` + 新增 `worklog/log/opt-500w-v114/scripts/test_p3b_wall_kernels.py`：
   - 固定随机输入带单线程逐击精确对账 parcel 终态、`17+m` 字段、`touched` 键、清零后下一步；
   - 覆盖多电子能级（显式断言 `rndGen_` 未被读取）、0/多振动模、移动壁、非单位 `RWF`、轴对齐纯法向退化、零面/7/8/9 面/跨 patch 同条带、cold 数据溢出回收、空 rank、缩队、跨 rank 独立流与同一步多 pass 续流；
   - 多线程并发（同面/相邻面/跨条带/多物种）整数计数与精确增量零丢加；派生类/porous/拓扑变动/热切关开关 100% 撤销资格。
3. **1.95M 小算例端到端回归（`2r×4t`，300 步）**：
   - `off` vs `Wave B on`（验证 `lockFreeWallHits > 0`、`lockFreeWallFallbackHits == 0`、`boundary other == 0`、`P3-0` 单 rank `residual < 0.1%`、`ΔN < 0.05%`、`ΔE < 0.05%`、`ΔcumC < 0.20%`、`ΔC300 < 1.0%`、`stuck == 0`）+ `Wave B + P3-3` 联合臂验证总边界锁归零；
   - **壁面场写盘短回归（解决预审阻断 #6）**：在 `1.95M` 开启 `BCWall` 输出，实测写出并检查 `wallHeatFlux`、`fD`、`p`、`wallShearStress`、`rhoN`（mixture 及各物种）：文件完整、全有限值、命中面非空、精确核对 `p == fD · n` 与 `tau == |fD_t|`，以及 `off/on` 面积加权积分相对误差 `< 2.0%`（近零分量 `< 1e-6` 绝对容差，且含 DLB 跨 rank 归并一致性验证）。
4. **Sol 严格只读终审（`--review`，必要时 `--recheck`）**：0 阻断通过后方可上机。

---

## 5. `bjm8 amd_9755-m83` 500 步 4 档位验证矩阵与实算预算（解决预审阻断 #6）

- **构建入口**：`amd_9755-m83` 16 核计算节点隔离编译 `cand-v114p3b-20261212`（与 Stage 3A Job `6493304` 相同分区与 8 目标/6 件校验流程；绝不覆写线上 `$D`）。
- **运行公共口径**：`amd_9755-m83` 2 节点 512 核独占，500 步、`nTerminalOutputs=10`（50 帧），单次不重复，交错配对顺序；`openmpThreads == OMP_NUM_THREADS == 绑核域宽度`；正式臂统一 `P3-3=false`、`P2-6=false`、`profileMoveBreakdown=false`、`profileDetail=false`；每臂必过 `ΔN < 0.05%`、`ΔE < 0.02%`、`ΔC500 < 0.20%`、`ΔcumC < 0.20%`、`stuck == 0`（50/50 帧）、双节点峰值内存逐节点 `≤ 1.05×` 基线、新增每线程网格缓冲 `== 0`、`lockFreeWallHits > 0 && lockFreeWallFallbackHits == 0`。
- **预算精确核算**（按 Phase 2 归档四档 `solver real` 合计 `265.22 + 291.15 + 332.01 + 413.82 = 1,302.20 s` 计算；16 核隔离构建实测 ~3 分钟，按核折算 `< 0.01 nh`、即便按整节点上限 20 分钟保守折算 `≤ 0.33 nh`）：

| 方案 | 臂数与配置（覆盖 `64x8 / 32x16 / 16x32 / 8x64` 四档） | 直接比较分母 | 纯求解估算 | 含启动/监控/构建总预算停止线 |
|---|---|---|---:|---:|
| **矩阵 A（推荐，高性价比）** | **8 臂**：四档各跑 `G`（`guided,64`）vs `G+W`（`guided,64 + Wave B`） | 同作业同档 `G` 直接归因 Wave B 净收益；跨作业对照 Phase 2 `C2`（`228/256/292/357 s`）与冻结 `base-512x1`（Job `6492211`，`tcp;ofi_rxm`，`clk10→490=790.0 s`） | `~43.4 min`（`1.45 nh`） | **`≤ 2.0 nh`**（2N 运行 `--time=00:58:00`） |
| **矩阵 B（全量同窗消融）** | **12 臂**：四档各跑 `C2-clean`（`static,64`）+ `G` + `G+W` | 同作业直接产出 `C2 → G → G+W` 三段全归因（消除跨作业节点微差），并对照冻结 `base-512x1` | `~65.1 min`（`2.17 nh`） | **`≤ 3.0 nh`**（2N 运行 `--time=01:25:00`） |
