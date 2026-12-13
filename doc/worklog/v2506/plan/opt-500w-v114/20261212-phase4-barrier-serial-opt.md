# opt-500w-v114 Phase 4：去冗余同步、全复制串行与高线程扩展优化计划（v1.0-frozen）

> 状态：`v1.0-frozen`（已于 2026-12-12 经决策卡 `dc-20261212-p4nextgo` 定稿冻结并获批开工及 `bjm8` 上机预算上限 `190 节点分钟 = 3.17 节点时`）
> 日期：2026-12-12 · 专题：`opt-500w-v114` · 前序报告：[Phase 4 P0 报告](../../report/opt-500w-v114/20261212-phase4-p0-slots-mpi-report.md) · [交接断点](../../report/opt-500w-v114/handoff/current.md)

## 运行补充约束（自本轮 run-01 起生效）
1. **绑核输出与求解日志物理分离（根治 `V1135_AFF` 撕裂 `Time =` 行）**：oneAPI 2022.1 `libiomp5.so` 的 `OMP_DISPLAY_AFFINITY=true` 写向 `stdout`，仅拆 `stderr` 无效。本轮所有臂关闭 `OMP_DISPLAY_AFFINITY=true` 自动打印，改为在求解器 MPI 初始化完成、主计时循环前，按环境变量（如 `DSMC_AFFINITY_OUT_DIR`）在真实 OpenMP 满队并行区内采集每线程绑核信息（优先 `omp_capture_affinity`，同时记录 `sched_getcpu()`/`omp_get_thread_num()`/`omp_get_num_threads()`），由各 rank 直接写入独立的 `affinity.rank<r>.log`。物理帧只读 `solver.stdout`，错误扫描覆盖 `stdout/stderr`，绑核验收读取独立文件（本地 WSL 门禁 + `bjm8` 构建内探针双验真）。
2. **`bjm8 amd_9755-m83` 站点约束**：单节点 256 核 / 2 NUMA（`0-127`, `128-255`）/ 32 CCX，整节点 `--exclusive`，`DefMemPerCPU=2700M`；计算节点 Python 3.6.8 禁用 `subprocess(..., text=True)`（改用 `universal_newlines=True`）；登录节点仅同步、自检、提交、回收，严禁编译或求解。多臂脚本启动新臂前的剩余墙钟门槛按历史最慢臂加采证余量设为 `420 s`（`8×64`）/ `360 s`（`16×32`），不沿用旧 `240 s`，剩余不足时明确标示缺臂并干净收尾。
3. **身份与红线**：`replicatedMesh` 严禁 `decomposePar` 或 `-parallel`；`openmpThreads == OMP_NUM_THREADS == I_MPI_PIN_DOMAIN`；严禁动主树业务源码、线上生产 `$D`（当前 `V-1.14`）、`frozen/deploy-*` 与只读基准；严禁自动 `git commit/push`、合回或清理。

---

## 1. 五项 Worktree 基线（复用 `.worktrees/opt-500w-v114`）

| 基线项 | 本轮固定事实 |
| :--- | :--- |
| **工作树 HEAD** | 主仓 `/home/superxcx/code/OpenFoam/OF-1706/hyStrath_dlb` `HEAD = bca0e92360323a33454ff5c632799781b7aeb9e3`；隔离树 `.worktrees/opt-500w-v114` detached `HEAD = a606c70e4c9aca5894be68b3e36f7b334c1c4dc3` |
| **业务基线** | 以主仓 `bca0e923` 为累计源码审查基线；同作业性能对照以本候选二进制内关闭 `N1–N5` 的 `IFB` 臂为准（开 `guided,64` + Wave B + `openmpParallelInflow` + `openmpDirectSamplingBalance` + `openmpInflowBatchCommit`，其余实验开关均关） |
| **开工前快照** | 隔离树已有 Phase 4 累计未提交增量（10 个业务文件，0 未跟踪文件），`git -C .worktrees/opt-500w-v114 diff --binary bca0e923 -- src applications \| sha256sum` = `3d1f9837133231e277289c1ef143934fff9a8ced5107dd3c37da77eb30ff35b4`（对应 [phase4-p0.patch](../../report/opt-500w-v114/evidence/phase4-p0.patch)） |
| **本轮增量** | 相对开工前快照新增 `N1–N5 + D1`（默认全部 `false`）及独立绑核采集输出（环境变量触发，默认关）；开工前与完工后分别归档相对开工前快照增量补丁与相对 `bca0e923` 累计补丁 |
| **实测版本** | 本地 WSL 门禁与 `bjm8` 隔离候选 `$D/frozen/cand-v114p4r-20261212` 共用同一冻结源码快照与 6 件 SHA 校验 |

---

## 2. 问题定义、可证伪假设与技术设计（已吸收 Sol 预审修正）

### 候选优化项（全部默认 `false`，独立 `controlDict` 开关；每臂结束由各 rank 打印 1 行轻量命中/回退汇总，热循环零日志/零计时/零附加 MPI）

| 编号 | 开关名（默认 `false`） | 目标文件 | 实现机制与 Sol 预审补齐的硬守卫 | 机会量（500 步）与内存 |
| :--- | :--- | :--- | :--- | :--- |
| **N1** | `replicatedMeshLazyParticleCounts` | `dsmcReplicatedMesh.{H,C}`、`dsmcCloud.C` | ① 启动时全 rank 核对 N1 及旧 C（`replicatedMeshMigOverlapCounts`）配置一致性；首轮**仅跳过常规 flat 迁移的一对 `dsmcCountsPosted_` post/Wait**（N1 开启时与旧 C 互斥，不发起常规步 `Iallgather`），**保留**初分布、延迟接收收尾、换主后重采样、processor 写前 owner 对齐、rank 0 gather 写出迁回、restart 等全部既有调用。② 每次常规迁移终点仍在原位置保存**本地迁移后、碰撞前粒子数快照**及快照步号/阶段。③ 仅在全 rank 一致的消费者入口（DLB 统一检查窗口或共同触发分支——覆盖触发但 owner 未变的情形——以及最终报告）对**已保存的迁移后快照**执行集体 `Allgather`，严禁临时改取碰撞后 `cloud_.size()`（防止反应增粒/克隆删粒改变语义），严禁按单 rank 局部状态决定是否进入集体通信。④ 保留 `lastStepWait_` 差分口径（`sizeExchange + wait + countUpdate`）。 | 消除常规步屏障 D：`8×64` r0 暴露 `22.7 s`、`16×32` `11–12.6 s`；内存 $O(R)$ |
| **N2** | `openmpInflowFluxCache` | `dsmcFreeStreamInflowPatch.{H,C}` | ① 首轮限定精确 `dsmcFreeStreamInflowPatch`、静态网格（`!mesh_.moving() && !mesh_.changing()`）、`dsmcConstantTimeStepModel`、`existingNParticles()==nullptr` 标量权重路径。② 缓存键逐次精确校验实际 `Time::deltaTValue()`、标量 `nParticles`、物种 ID/质量/数密度/平动温度/速度及网格拓扑/面数/几何状态（任意变化自动失效重算或回退；RWF 在提交时照常现取）。③ 缓存**仅替换 `I:183–191` 右侧步通量增量**，严格保留原浮点表达式、逐面累加顺序、非 owner 面取整抽样、批次及 worker RNG 序列（换主继续使用各 rank 原累加器与 RNG）。 | 全四档所有 rank 砍掉 `~8–11 s` 冗余 `exp/erf`；每 `(species, face)` 1 `scalar`（约 `3–5 MiB/rank`） |
| **N3** | `openmpBoundaryAccumFaceBlocks` | `dsmcVolFields.{H,C}` | **首轮收敛为纯 face-block 并行（不做脏面过滤，规避吸收壁直写 `q/fD` 漏面与 `markTouched` 并发风险）**：改造 `dsmcVolFields.C:8170–8242`，沿用原 `sampledBoundaryPatches_` 集合，在单一持久化 `#pragma omp parallel` 团队内按连续 face 块（如 `1024` 面/块，覆盖所有采样 patch 展开后的连续面区间）并行遍历并累加全物种与振动模态，每个 `(patch, face)` 严格单写者，保持原物种/模态累加顺序并在 `clean()` 前完成，保留原有写出时才筛 owner 规则。 | 解决 `patch` 少于线程数的空转与反复 fork-join（`64×8` `12–14 s`、`16×32` `6.6–7.1 s`、`8×64` `6.0–6.3 s`）；内存 $O(\text{blocks})$ |
| **N4** | `openmpOccupancyParallelScan` | `dsmcCloud.{H,C}` | 改造 `dsmcCloud.C:1705–1757` 中 `buildCellOccupancy()` 的两趟 582 万单元串行全网扫描与 owned 过滤，精确覆盖三张表：**`occupancyActiveCells_`（`count>0`）、`occupancyCollisionCells_`（`count>1`）、`occupancyOwnedCollisionCells_`（碰撞表按 owner 稳定过滤）**。按连续逻辑 cell 块经 `omp for` 分发计数（防止实际团队缩队时漏块）→ 按块号做 $O(B)$ 串行前缀 → 并行填充各自连续输出区间，严格保证三表元素顺序与串行版逐项完全一致；保留空云、单线程及两趟间 owner 固定前提；反应后全量重建自动复用，增量 `updateOccupancyAfterReactions` 保持原实现不变。 | 压低四档 `build`（`18–25 s`）串行段，独立记录分类段以防回归；内存 $O(B)$ |
| **N5** | `replicatedMeshMigBatchUnpackId` | `dsmcReplicatedMesh.{H,C}`、`dsmcParcel.{H,C}` | 仅限常规 indexed flat 接收路径（`M:8573–8643`）且 chunk 粒子数达阈值时生效：每个已校验收包 chunk 在 worker 启动前，由主线程（经受保护事务/唯一写者核验）以 64 位宽整数检查 `n > 0 && base >= 0 && n <= labelMax - base` 一次性原子预留连续 ID 段 `[base, base+n)`；**容量不足或溢出必须显式 `FatalError` 中止（绝不静默回退到同样会溢出的旧 `particleCount_++`）**。各 worker 通过带显式 `(origProc, origId)` 的专用 flat 解包构造器原位构造，完整保留 `origProc`、振动模态校验/统计、`classification`、`newParcel` 与全部 flat 字段，随后仍按 `j` 串行挂链；小块、非 indexed 与扩展传输沿用原路径。*身份语义说明*：flat 传输本就重编号，N5 将 chunk 内 worker 竞争编号收敛为确定性 `base+j`（限已审计不依赖竞争顺序的工况）。 | 消除接收构造逐粒子全局原子 ID 争抢（`8×64` `unpack` 峰 `20.9 s`、`16×32` `12.1 s`）；额外内存 $O(1)$ |
| **D1** | `profilePhase4NextDiag`（挂接在 `PD-next` 诊断臂，默认 `false`） | `dsmcReplicatedMesh.{H,C}`、`dsmcCloud.{H,C}`、`dsmcVolFields.{H,C}` | 仅本地累计、步末**零额外 MPI 同步**，运行结束汇总打印：① 常规步分阶段累计（`preBarrierA = beforeMove+move`、`midMig = pack+unpack+append`、`postBarrier = build+coll+post`）及检查点本地记录（离线合成跨 rank 极值）；② 常规 `unpack` 入站粒子数、chunk 数、平均 ns/粒子与 batch-ID 命中/回退计数；③ `field_direct` 活跃 cell 数与每线程最大/均值耗时；④ N4 分类扫描段独立耗时。所有 4 个干净计时臂均关闭 D1 与 `profileParallelPhases`。 | 为后续是否立项分阶段 DLB/通量边权提供逐步证据；内存 $O(T)$ |
| **辅助** | 独立绑核采集（`DSMC_AFFINITY_OUT_DIR` 环境变量触发，默认关） | `dsmcFoam+.C` | 在 MPI 初始化完成、计时循环前采集每个 rank 真实 OpenMP 满队绑核信息并直写独立 `affinity.rank<r>.log`，替代会混入 `solver.stdout` 的 `OMP_DISPLAY_AFFINITY=true`。 | 彻底消除 `V1135_AFF` 撕裂 `Time =` 风险；零计时循环开销 |

### 本期明确排除项
- 不改 DLB 触发阈值、SAR、`integralScale` 增益或 ParMETIS 权重/边权；不启用 `P2-6`、`P3-2`、`A/L`、`U`、`C`、`S`、`openmpMoveLockFreeDeletion`；本轮 5 臂保持 `M`（`replicatedMeshMigOverlapExtCheck`）关闭以确保净归因干净。
- 不修改主树、不发布生产 `$D`、不清理 worktree、不自动 `git commit/push`。

---

## 3. 正确性承诺与冻结验收门禁

### 正确性承诺
1. **精确不变量**：N1 全部消费者检查点 `allParticleCounts_` 与关态口径一致且集体调用零死锁；N3 边界宏量场与关态逐项等价（`≤1e-12`）；N4 三张表与关态逐元素完全一致；N5 常规 indexed flat 接收 `origId` 同 rank 唯一无溢出、`classification/newParcel/字段` 完整，且溢出明确报错。
2. **数值与统计等价**：N2 固定工况下逐面累加器、RNG 抽样与注入顺序一致；300 步本地与 500 步 `bjm8` 有碰撞运行满足冻结物理容差。

### 本地 WSL 门禁（必须 100% 通过且经 Astra `high` `--review` 0 阻断后方放行 `bjm8`）
1. **官方构建与 6 件校验**：在 `.worktrees/opt-500w-v114` 按 [local-wsl.md](../../../ops/sites/local-wsl.md) 运行 `bash doc/scripts/build-worktree.sh -j 6` 并补编 `libreconstruct.so` / `reconstructPar`，核对 6 件路径、`ldd`（`not_found=0`）、3 个绝对路径 `-help`（`rc=0`）及主树 6 件哈希前后不变。
2. **独立正确性与边界矩阵（Sol `medium` 编写/维护独立比较器，含 ≥4 个故意损坏负样本）**：
   - **N1 专项**：反应增粒步对比迁移后快照与碰撞后 `size()` 口径、空 rank、跳迁步（`migrateInterval>1`）、触发检查但 owner 未变、processor 写出与 rank 0 gather 写出、restart 恢复，验证全检查点无死锁且 `allParticleCounts_` 一致。
   - **N2 专项**：固定/核对 owner 图单步与第 40 步强制换主前后对比注入粒子数/顺序/字段；在独立算例副本显式构造**非均匀/变步长、`existingNParticles` 场权重、支持路径的动拓扑**验证自动回退。
   - **N3 专项**：混合壁面（含漫反射 + 吸收壁）与多振动模态算例下，核对所有边界宏量场与关态逐字段等价。
   - **N4 专项**：逐元素比对三张表与串行关态一致，并显式测试**实际 OpenMP 团队小于请求线程数**（缩队）与空云/单线程。
   - **N5 专项**：设置 `replicatedMeshTransferChunkMB=1` 制造**常规迁移**同源多 chunk 及尾块，验证命中 `>0` 与字段/ID 唯一性；显式测试**仅源 rank 请求扩展**回退、小块/非 indexed 回退，以及单测/受控负例验证容量上限与负计数显式 `FatalError`。
   - **绑核分离专项**：验证 `DSMC_AFFINITY_OUT_DIR` 独立生成每 rank 绑核文件、全线程覆盖预期核域且 `solver.stdout` 零亲和性混入。
   - **300 步统计回归（`2r×4t`、`zb-cylinder-react-validate`、种子 `412153`、全帧 `stuck=0`）**：`ΔN < 0.05%`、`ΔE < 0.05%`、打印帧累计碰撞 `< 0.20%`、末帧碰撞 `< 1.00%`。
   - **独立触发信号**：所有臂核验结束 1 行计数汇总——关项命中 `== 0`，开项有效命中 `> 0`。

### `bjm8 amd_9755-m83` 精简合批矩阵（500w、500 步、50 帧、种子 `412153`）
- **单次隔离构建**：`$D/frozen/cand-v114p4r-20261212`，`-N 1 -n 16 --time=00:20:00`，6/6 SHA + `ldd` + 3×`-help` + 1 核独立绑核输出探针通过后再提交两份求解作业。
- **2 个双节点 512 核独占作业（`8×64` 与 `16×32`，每档 5 臂同作业串行，逐臂独立采证不连坐）**：

| 臂名 | 配置（均含 `guided,64` + Wave B + `IFB`） | `8×64` 顺序 | `16×32` 顺序 | 用途 |
|---|---|---|---|---|
| `IFB` | `N1–N5` 均关，`D1/profileParallelPhases` 关 | #1 | #1 | 同作业干净对照 |
| `N1` | 仅开 `N1`（去计数同步） | #2 | #4 | 独立归因消除屏障 D |
| `PkgA` | 开 `N1 + N2 + N3`（核心包 A） | #3 | #3 | 归因核心三件套净增量 |
| `PkgAll` | 开 `N1 + N2 + N3 + N4 + N5`（全包） | #4 | #2 | 归因全包净增量与高线程扩展 |
| `PD-next` | 开 `N1–N5 + profileParallelPhases + D1` | #5 | #5 | 分阶段/逐 rank 诊断（独立判定，不参与干净排名） |

- **超算硬门禁**（逐臂对同作业 `IFB` 判定，同时交叉核对历史冻结 `GW` 物理参考）：
  - 物理：`ΔN < 0.05%`、`ΔE < 0.02%`、末帧碰撞 `< 0.20%`、打印帧累计碰撞 `< 0.20%`、50/50 帧 `stuck = 0`、真实换主 `> 0`；
  - 内存：每台主机本臂 `cgroup memory.current` 采样峰值 `≤ 105%` 同作业同机 `IFB` 峰值（同步记录换主步、变更单元与迁移粒子以便因果对照）；
  - 独立触发信号与身份：每臂结束 1 行开关掩码与命中/回退校验通过、6 件二进制 SHA 锁定、独立 `affinity.rank*.log` 覆盖每机 `0–255` 且 `solver.stdout` 零混入；
  - 性能口径：主指标第 10→490 步 `ClockTime` 差 `(测试/IFB − 1) × 100%`，辅看 `total_loop` 与 `real`；单次单种子明确标明“单轮观测值”。

---

## 4. 预算与分阶段授权核算（`bjm8 amd_9755-m83`）

| 项目 | 详情 |
| :--- | :--- |
| **范围** | 站点 `bjm8` 分区 `amd_9755-m83`；允许 1 次 16 核隔离构建 + 2 个双节点 512 核独占求解作业（`8×64`、`16×32` 各 5 臂，构建过门禁后并发提交）；前置门禁为本地 WSL 回归 + Astra `high` 终审 0 阻断；失败保留现场不自动重提 |
| **历史实耗** | Phase 4 P0 同分区同规模：构建 Job `6504717`（1N 16c）`133 s`（`0.037 nh`）；`8×64` 7 臂 Job `6504776` `2,355 s`（`1.308 nh`，均 `5.6 min/臂`）；`16×32` 7 臂 Job `6504778` `1,992 s`（`1.107 nh`，均 `4.7 min/臂`） |
| **预计实耗** | 构建 `~2.5 min`（`0.04 nh`）+ `8×64` 5 臂 `~28 min`（`0.93 nh`）+ `16×32` 5 臂 `~24 min`（`0.80 nh`）+ 采证收尾余量 ≈ **`1.8–2.1 节点时`**（排队时间单列） |
| **授权上限** | 逐笔时限：构建 `1N × 20 min`（`0.33 nh`）、`8×64` `2N × 45 min`（`1.50 nh`）、`16×32` `2N × 40 min`（`1.33 nh`）；**全批硬上限 `3.17 节点时`（`190 节点分钟`），最多 3 个 JobID** |

---

## 5. 分工与闭环顺序

1. **Neon 弹纯手动决策卡** → 用户确认后冻结本计划为 `v1.0-frozen` 并解锁开工。
2. **Astra `high` 编码与本地自测**：在 `.worktrees/opt-500w-v114` 实现 `N1–N5 + D1`、独立绑核输出与 `bjm8` 精简控制器脚本（离线 `--self-test` 通过），完成本地 8 目标编译与短冒烟。
3. **Sol `medium` 独立本地验证**：编写独立比较器（含 ≥4 负例），完成上述全部专项边界、不变量、触发信号、绑核分离与 300 步回归。
4. **Astra `high` 干净只读终审（`--review`）**：仅传冻结 `plan`、完整 diff 与 Sol 证据，0 阻断后推进 `bjm8` 隔离构建与 2 个双节点 5 臂作业（单条后台幂等脚本 0-Token 等待回收，异常交 Luna）。
5. **Sol `high` 起草报告 → Astra `medium` 复核 → Neon 定稿交付**（含可选 `doc/ops/` 审核清单，零静默落盘）。
