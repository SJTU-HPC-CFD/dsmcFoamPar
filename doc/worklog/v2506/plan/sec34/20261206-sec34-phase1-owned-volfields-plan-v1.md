# Section 34（Phase 1）实施计划 v1：17 个宏观输出场改为 owned 存储与 processor 直写

- **计划版本**：`plan v1`（2026-12-06）
- **专题目录**：`sec34`（用户拍板合并于 `sec34` 下分 Phase 1 / Phase 2 / Phase 3 演进；本文件为 **Phase 1** 冻结计划）
- **计划状态**：待 1 轮 Sol 交叉只读预审与用户最终拍板（拍板前严禁改业务源码、建 worktree 或交超算作业）
- **风险档位**：高风险（涉及宏观流场构造、边界 patch 映射、processor 输出契约、`resetAtOutput` 时序及 `reconstructPar` 兼容）
- **前置架构依据**：`results/sec33-20261206/next-mem-opt-brainstorm-astra.md`（GPT‑6.2 Astra `high` 只读分析）

---

## Section 34 三期总览与预算停止线（用户已拍板）

| 阶段 | 范围（全部纯本仓，不改 `../OpenFOAM-v1706`） | 5000w 理论省量（8-rank 合计） | 中间验证尺度 |
|---|---|---:|---|
| **Phase 1（本期）** | **① 17 个 `dsmcVolFields` 输出场改 owned 存储 + processor 直写**（从 5 个壁面场试点验证边界等价，再覆盖全部 17 场） | **~53.43 GiB**（写前/写盘峰；5 壁面场占 `20.35 GiB`） | **50w + 5000w**（单对同节点） |
| **Phase 2（下期）** | **②a/b/c `dsmcParcel` 粒子本体无损瘦身 `176→152 B`**（冷指针合并 + 振动态常见态内联 + 4 整数压缩） | **~10.85 → 32.55 GiB**（稳态+写盘+DLB 全程常驻） | **50w + 5000w**（单对同节点） |
| **Phase 3（下期）** | **④ 阶段峰与常驻补齐包**（owner-align 零迁出复用 + DLB `kept` 复用 + 33C 临时表瘦身 + `nParticles_` 标量化 + `sigmaTcRMax_` owned） | **合计 ~15–25 GiB**（分阶段） | **50w + 5000w**（单对同节点） |

### 任务级预算上限与停止线（新规硬约束，用户已确认）
- **每个 Phase 超算预算上限**：单节点编译/50w 验证作业 **≤ 4 次**；双节点 **5000w 同节点配对作业 ≤ 1 次**（若需补 500w 干净计时另行确认）。
- **停止条件**：若同一失败再次出现且无新根因证据，或预算即将用尽，立刻停止自动重试并带已有结果回交用户决策。

---

## 运行补充约束（自首跑起按生效起点追加，严禁借此修改下方已冻结判据）

- **自基线起生效（2026-12-06）**：
  - **远端站点与生产基线（`bjm8`）**：生产目录 `$D=/publicfs01/fs1-m8/home/m8s000774/users/xiao_chen_xiang/611/dsmcFoamPar/v1706/dlb-new`（Section 33 r3 已上线，冻结 `$D/frozen/deploy-sec33-20261206-MWn22S`，权威清单 `published.sha256` 6/6 OK、`published-full.sha256` 42/42 OK，未经部署授权严禁修改）；
  - **远端环境与构建**：使用 `$D/env.sh`、oneAPI `mpirun`（`2021.5.0`）、候选隔离树 `$D/frozen/sec34-20261206/cand`、`wmakeLnInclude -u .`、清理陈旧 `.dep`、`srun -p amd_m8_768 -N 1 -n 32 -W 0`；
  - **正式基准二进制防串版**：正式 500w 基准启动瞬间必须在计算节点核对并记录实际可执行文件与 `libdsmcFoam+.so` 的 `sha256`；
  - **单入口脚本三态幂等**：`manifest.json` 区分 `submitting → submitted → collecting → collected`，归档态 `collected` 与验收结论 `verdict` 分字段记录；具备经验证的幂等 `wait-and-collect` 时，正常长作业走后台脚本 0 模型等待；
  - **仓库红线**：严禁修改 `../OpenFOAM-v1706`、只读参考仓 `/home/superxcx/code/DSMC/dsmcFoam++/hyStrath_xcx`、以及 `$D` 生产目录；严禁 `git commit` / `git push`；replicated mesh 严禁加 `-parallel`。

---

## 1. Phase 1 改动假设与核心机制

### 1.1 实测问题依据
- 在 Job `6210794`（5000w，8×48，Section 33 全开）中，`dsmcVolFields::calculateField()` 在写盘步前构造了 **15 个标量场 + 2 个矢量场（共 21 个标量分量）**的全网格 `volField`（每 rank 长度 `49,472,224 = N + 689,028`），使 8-rank RSS 在构造前后抬升 **`60.75 GiB`**（writer 返回到 `releaseOutputFields()` 后 PSS 降 **`60.70 GiB`**），构成了写盘步峰值 `482.44 GiB` 中最大的一块未优化内存。
- 在 500w 模板（`N = 5,822,470` cells，8 rank）上，按 `8 × 21 × 8 B × N` 估算全网格内部场约 **`7.29 GiB`**，改为每 rank 仅按本 rank `owned` cells 存储后内部场降至 **`0.91 GiB`**，理论净省 **`~6.38 GiB`（约 `0.80 GiB/rank`）**；外推 5000w 理论净省 **`~53.43 GiB`**（`61.06 → 7.63 GiB`）。

### 1.2 核心设计（opt-in 独立开关，默认 `false`）
- **新增独立 `controlDict` 开关（均默认 `false`）**：
  - `dsmcVolFieldsOwnedOutput`：总开关，开启后在 `replicatedMeshWriteMode processor` 且满足安全前提（无 `functionObjects` 依赖全网格输出场、非 `averagingAcrossManyRuns` 跨运行旧全网格读入、非 `overallT()` 常驻外部读者等——具体边界待交叉预审核实）时，不再在 `dsmcVolFields` 中分配 17 个全网格 `volScalarField` / `volVectorField`，改为仅按本 rank `myCells()`（长度 `N_r`）与所需边界 patch 存储派生结果，并在 `writeProcessorOutput()` 中直接填充到 `procMesh` 的 `volField` 写出磁盘，写完即释放！
  - `dsmcVolFieldsOwnedOutputWallOnly`（可选子阶段/试点开关，默认 `false`）：仅先对 5 个壁面场（`q/tau/Cp/Ch/fD`，5000w 内部存储毛量 `20.35 GiB`，内部值恒为 0、仅壁面 patch 有值）走 owned 直写路径，用于先行消融验证边界映射与格式等价。
- **待 Sol 交叉预审重点核实的 5 个关键假设**：
  1. **假设 H1（17 场清单与交叉依赖）**：15 标量 + 2 矢量场在 `dsmcVolFields.C:7132` 与 `:8936–10730` 的完整清单、是否包含 `Tov_`（已知有常驻例外）或其它条件场，以及各场之间是否存在派生计算依赖（如 Ma/p/T 之间的读依赖能否全部在 owned 长度数组上完成一次遍历）。
  2. **假设 H2（processor / cyclic patch 边界值契约）**：`fvFieldDecomposerDecomposeFields.C:75–115` 在旧路径中构造 `processor` / `cyclic` 边界场时，对侧值（`neighbour` cell 值）是从全网格场读的——旧路径中非本 rank owned cell 的全网格值到底是 `0`（因为 `:8936` 只算了 `myCells()`）还是经 `MPI_Allreduce` 同步过的真实值？新路径必须精确复现旧路径的逐字节边界值！
  3. **假设 H3（`resetAtOutput` 与 `averagingAcrossManyRuns` / `functionObjects` / `overallT()`）**：当 `resetAtOutput true` 时累计量在 `:10729` 被清零，新路径必须在清零前完成 owned 派生结果计算并暂存直至 `writeProcessorOutput()` 写出后释放；当存在 `functionObjects`、`averagingAcrossManyRuns` 或非 `processor` 写模式时自动安全回退原全网格路径并记录原因。
  4. **假设 H4（其他注册 `AUTO_WRITE` 场与多 `dsmcField` 实例）**：`dsmcReplicatedMesh.C:602` 从 registry 枚举 `AUTO_WRITE` 场；若 17 场不再注册为全网格 `volField`，其余注册场（如 `dsmcSigmaTcRMax`、其他 field models）仍走原枚举路径正常写出，且不会漏写或重名冲突。
  5. **假设 H5（50w / 500w 模板实际配置）**：确认 50w / 500w 模板是否开启 `Cp/Ch`、`resetAtOutput`、`averagingAcrossManyRuns`、`functionObjects`（若本地只读无法核实远端模板，请标「未验证」并附最小验证方法）。

---

## 2. 可写文件白名单与本期排除项

### 预估可写文件白名单（纯本仓 `hyStrath_dlb`，待预审确认微调）
- `src/lagrangian/dsmc/macroscopicProperties/basic/dsmcField/dsmcField.H`（新增虚接口供 processor writer 枚举/直写 owned 输出场）
- `src/lagrangian/dsmc/macroscopicProperties/derived/combined/dsmcVolFields/dsmcVolFields.{H,C}`
- `src/lagrangian/dsmc/replicatedMesh/dsmcReplicatedMesh.{H,C}`
- `src/lagrangian/dsmc/clouds/dsmcCloud.{H,C}` / `dsmcMemProfile.C`（如补成员级/独立触发信号）
- `applications/solvers/discreteMethods/dsmc/dsmcFoam+/dsmcFoam+.C`（如有必要）
- 如有必要可在 `src/parallel/decompose/decompose/fvFieldDecomposer*` 或 `dsmcVolFields` 内部提供局部场写出辅助函数（绝不碰 `../OpenFOAM-v1706`）。

### 本期排除项（Phase 1 不做）
- 不含 Phase 2（`dsmcParcel` 瘦身）和 Phase 3（补齐包）；
- 不修改 `../OpenFOAM-v1706`；
- 不优化 `gathered` 写模式、非 replicated 模式或启用 `functionObjects` 时的全网格路径（全部安全回退原路径）；
- 不自动部署生产、不执行 `git commit` / `git push`。

---

## 3. 冻结验收判据（计时前冻结；改判据须升 `plan v2`）

### 3.1 正确性承诺（精确不变量 — 逐字节一致）
1. **默认关回退**：`dsmcVolFieldsOwnedOutput false` 时，与 Section 33 生产基线 50w 写出 **100% 逐字节一致**，且新触发计数为 0；
2. **50w 全反例矩阵（8×1，50 步，步 20 写 `constant`、步 30 强制 DLB、步 40 写时间实例、步 50 复用实例再写）**：
   - `dsmcVolFieldsOwnedOutputWallOnly true`（5 壁面场试点）与 `dsmcVolFieldsOwnedOutput true`（全部 17 场）均分别叠加 Section 32+33 全开运行；
   - **全部写出 `processor*/` 文件（所有 17 个宏观场及其 `boundaryField`、网格、粒子）与关闭本开关的同基线 100% 逐字节一致**（覆盖 ASCII、binary、ASCII `.gz` 三种格式及 `resetAtOutput true` / `false` 两种配置）；
   - **合成小网格边界反例**：覆盖真实物理壁面、inlet/outlet、`empty`、空 processor patch、跨 rank processor patch、同/跨 rank `cyclic`/`processorCyclic` patch，验证 17 场内部与全部 `boundaryField` 逐字节一致；
   - **端到端真续算 & 生产 `reconstructPar` 真重构**：验证续算及重构后的全部宏观场与旧路径完全一致；
   - **32C 协同**：全部 8 rank 主网格 `ever_built = 0`；
   - **独立触发信号**：日志明确打印 `sec34_owned_volfields: enabled=1 fields=<n> wallOnly=<0|1> skippedReason=<none|...>`，以及比较器负样本（篡改任一 volField 内部值或 boundaryField 1 字节必须退出非零）。

### 3.2 5000w 真写盘同节点配对验收门槛（2 节点 × 4 rank × 48 线程，40 步 + 步 30 DLB + 步 40 真写盘）
- **前提**：先通过全部求解器正确性检查（`solver_exit=0`、`Total Iterations=40`、`End main`、`stuck=0`、VMA `checkDiffKiB=0`、`8/8 ever_built=0`，沿用 A2 授权的单臂校验落盘后自动清理本次实验目录内新建临时 `processor*/` 防爆配额策略；物理量粒子/总能量差 `< 0.05%`，多线程 48 线程单步 `fastRng` 碰撞数波动单独按历史基线记录、不误判为回归）。
- **内存门槛（同节点配对，`01-sec33-off` [Sec32+33 全开] vs `02-sec34p1-on` [Sec32+33+Phase1]，均带 VMA + 33A 探针）**：
  - 写盘前 `before_owner_align`（`step 40 end`）与写盘峰值阶段 8-rank 总 PSS 较 `off` **净下降 ≥ 45.0 GiB**（理论内部场净省 `53.43 GiB`；单节点硬件 `sacct MaxRSS` 与 10s 节点物理峰同步下降）；
  - 17 个输出场对应的 `ge512MiB` 写盘前构造抬升从 `~57–61 GiB` 显著压降至接近 `~7–8 GiB` 量级。
- **耗时门槛（同一 5000w 同节点配对观测）**：
  - 步 1–39 非写盘总 wall 无退化（增幅 `≤ +0.5%`）；
  - 步 40 `writeProcessorOutput` + 场计算总耗时持平或缩短（无显著退化）。

---

## 4. 待用户最终拍板项（交叉预审收口后再弹卡确认）
1. 是否按交叉预审收口后的 `plan v1` 正式开工 Phase 1；
2. 实施节奏：一次合包做完 `WallOnly`（5 壁面场试点开关）+ 17 场全量（两开关解耦并存，50w 同作业分臂验通 + 5000w 一次配对），还是拆为两轮编译？
3. 5000w 配额策略：是否继续沿用 Section 33 的 A2 授权（单臂校验落盘后自动清理本次 `$R34` 实验目录内新建临时 `processor*/` 大文件）？
