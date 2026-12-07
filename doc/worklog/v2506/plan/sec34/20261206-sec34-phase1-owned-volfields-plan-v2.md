# Section 34（Phase 1）实施计划 v2：17 个宏观输出场改为 owned 存储与 processor 直写

- **计划版本**：`plan v2`（2026-12-06，已吸收 Sol 交叉只读预审 `20261206-sec34-phase1-prereview-sol.md` 全部实锤修订；旧版 `plan v1` 原样保留）
- **专题目录**：`sec34`（Phase 1 / 2 / 3 统一演进）
- **计划状态**：已定稿并获用户全权批准立即开工（2026-12-06：确认 A1 一次合包两开关、A2 5000w 容量放行线 ≥45.0 GiB + 粒子/能量 <0.05% + 48 线程碰撞按历史波动记录且 ≤0.15% + 续用 A2 清理授权[先落盘宏观场逐文件哈希]、A3 按 Recommended 依次推进 Phase 1 → Phase 2 → Phase 3）
- **风险档位**：高风险（涉及 `dsmcVolFields` 派生计算与生命周期、`processor`/`processorCyclic`/物理边界契约、`resetAtOutput` 时序及 `reconstructPar` 兼容）
- **前置只读产物**：
  - Astra 架构分析：`results/sec33-20261206/next-mem-opt-brainstorm-astra.md`
  - Sol 交叉预审：`doc/worklog/v2506/plan/sec34/20261206-sec34-phase1-prereview-sol.md`（0-Token 审计通过，SSH=0）

---

## Section 34 三期总览与任务级预算停止线（用户已确认）

| 阶段 | 范围（全部纯本仓，不改 `../OpenFOAM-v1706`） | 5000w 理论省量（8-rank 合计） | 验收尺度 |
|---|---|---:|---|
| **Phase 1（本期）** | **① `dsmcVolFields` 输出场改 owned 存储 + processor 直写**（含 5 壁面场试点开关 + 全量开关） | **~53.43 GiB** 内部场净差（写前/写盘峰；5 壁面场覆盖 `20.35 GiB` 毛量） | **50w + 5000w**（同节点配对） |
| **Phase 2（下期）** | **②a/b/c `dsmcParcel` 粒子本体无损瘦身 `176→152 B`** | **~10.85 → 32.55 GiB**（稳态+写盘+DLB 全程） | **50w + 5000w** |
| **Phase 3（下期）** | **④ 阶段峰与常驻补齐包**（owner-align 零迁出 / DLB `kept` / 33C 临时表 / `nParticles_` / `sigmaTcRMax_`） | **合计 ~15–25 GiB**（分阶段） | **50w + 5000w** |

### 任务级预算上限与停止线
- **Phase 1 超算预算上限**：单节点编译/50w 验证作业 **≤ 4 次**；双节点 **5000w 同节点配对作业 ≤ 1 次**。
- **停止条件**：若同一失败再次出现且无新根因证据，或预算即将用尽，立刻停止自动重试并带已有结果回交用户决策。

---

## 运行补充约束（按生效起点追加；改判据必须升 `plan v3`）

- **自基线起生效（2026-12-06）**：
  - **远端站点与生产基线（`bjm8`）**：生产目录 `$D=/publicfs01/fs1-m8/home/m8s000774/users/xiao_chen_xiang/611/dsmcFoamPar/v1706/dlb-new`（Section 33 r3 已上线，冻结 `$D/frozen/deploy-sec33-20261206-MWn22S`，权威清单 `published.sha256` 6/6 OK、`published-full.sha256` 42/42 OK，未经部署授权严禁修改）；
  - **远端构建与隔离**：候选树 `$D/frozen/sec34-20261206/cand`，实验根目录 `$R34=/publicfs01/fs1-m8/home/m8s000774/users/xiao_chen_xiang/611/dsmcFoamPar/v1706/sec34-20261206`；计算节点用 `$D/env.sh`、oneAPI `mpirun`（`2021.5.0`）、`wmakeLnInclude -u .`、清陈旧 `.dep`、`srun -p amd_m8_768 -N 1 -n 32 -W 0`；
  - **正式基准二进制防串版**：正式 5000w 基准启动瞬间在计算节点核对并记录实际可执行文件与 `libdsmcFoam+.so` 的 `sha256`；
  - **单入口脚本三态幂等**：`manifest.json` 区分 `submitting → submitted → collecting → collected`，归档态 `collected` 与验收结论 `verdict` 分字段记录；正常长作业在脚本具备经验证幂等 `wait-and-collect` 时走后台 0 模型等待，仅异常/缺字段唤 `askgpt --ssh --luna`（`high`）；
  - **未验证远端事实的开工首步核验**：首个远端作业启动时，只读记录实际 50w/5000w 模板的 `readlink -f`、`sha256sum` 与 `system/{fieldPropertiesDict,controlDict}`、`constant/dsmcProperties`（核实 `resetAtOutput`、`resetAtOutputUntilTime`、`averagingAcrossManyRuns`、`writeFields` 与 `functions` 配置）；
  - **仓库红线**：严禁修改 `../OpenFOAM-v1706`、只读参考仓 `/home/superxcx/code/DSMC/dsmcFoam++/hyStrath_xcx` 或 `$D` 生产目录；严禁 `git commit` / `git push`；replicated mesh 严禁加 `-parallel`。

---

## 1. 核心架构设计（已吸收 Sol 交叉预审全部 6 项修正）

### 1.1 独立开关与优先级（均默认 `false`，零破坏性向后兼容）
- `dsmcVolFieldsOwnedOutput`（全量开关，默认 `false`）：支持全部标准 17 个宏观输出场（15 标量：`dsmcN`、`dsmcNMean`、`rhoN`、`rhoM`、`p`、`Ttra`、`Trot`、`Tvib`、`Telec`、`Tov`、`q`、`tau`、`Cp`、`Ch`、`Ma`；2 矢量：`UMean`、`fD`；其中 `Cp/Ch`、`Trot/Tvib/Telec/Tov` 严格按原构造/写出条件与 `writeFields` 过滤决定实际落盘集合）。
- `dsmcVolFieldsOwnedOutputWallOnly`（5 壁面场试点开关，默认 `false`）：仅将 5 个壁面场（`q`、`tau`、`Cp`、`Ch`、`fD`，5000w 全域内部存储毛量 `20.35 GiB`）转为 owned/零内部场直写，其余 12 场保持原路径。
- **冻结优先级**：若两开关同时设为 `true`，以 `dsmcVolFieldsOwnedOutput`（全量）优先，日志中明确输出 `mode=full|wallOnly|fallback`。

### 1.2 精准复现旧路径的 5 条核心契约（防预审揪出的所有暗雷）
1. **`dsmcN` 与 `processor`/`processorCyclic` 边界源值契约（关键！）**：
   - 内部场严格按 `cellProcAddressing → globalCell → ownedIndex` 复用已有 owned 映射取值（绝不另建全域反查表）；
   - 普通 `processor` patch（`abs(faceProcAddressing)-1` 解码原内部面，正向取 `neighb`、反向取 `own` 即对侧 cell）：
     - 多数 lazy 场原全网格仅写本 rank `myCells()`，对侧为初始零；
     - **`dsmcN` 特例**：旧路径在派生前执行了全网格 `MPI_Allreduce(MPI_SUM)`（对侧可为非零），随后 `densityOnly` 的 `0.001` 下限仅改本 rank owned cell！新路径对 `dsmcN` 只同步/缓存本 rank processor 接口面对侧所需的原始 `dsmcN` 归约值（仅占接口面数 × 8 B，远小于全域 2.91 GiB），精确复现旧路径“归约后、下限修正前”的 processor patch `value`！
   - `processorCyclic` patch（取原边界面自身的 owner cell）：从本 rank owned 结果精确取值；
   - 同 rank `cyclic` patch 与 `empty` patch：复用原生 patch 类型与序列化路径（`cyclic` 不写 `value` 列表，空列表由原生 serializer 编码为 `nonuniform`，100% 保留 patch 字典与精度）。
2. **壁面场依赖与 `uniform/forceMoment_*` 保真**：
   - 严格维持现有派生依赖次序（`UMean → Ttra → p`、`Ttra + UMean → Ma`、四温度 → `Tov`、壁面 `fD → p/tau`、`p → Cp`、`q → Ch`，以及总力与力矩对 `fD` 的读取和归约次序），确保 `uniform/forceMoment_*` 与所有壁面场逐字节一致。
3. **生命周期与 `updateProperties()` / `resetAtOutput` 定格时序**：
   - 在 `calculateFields()` 内（位于 `resetAtOutput` 清零与 `dsmcFieldProperties::updateProperties()` 可能清除 `Cp/Ch` **之前**）完成 owned 内部结果 + 所需物理/接口边界结果的定格暂存；
   - 在 `writeProcessorOutput()` 中逐场构造单个本地 `procMesh` 尺寸的 `volField`（复现原生 patch 映射与序列化）写盘并立即销毁（一次内存中只活 1 个 `1/8` 局部 `volField`）；
   - 写出完成后由现有 `releaseOutputFields()` 释放全部 owned 临时暂存；
   - **无有效样本提前返回分支**：旧代码在构造场后提前返回时 writer 仍可能写出初始 `AUTO_WRITE` 场，新路径严格保持与旧路径一致的写出集合与初值。
4. **安全回退边界（遇到任一条件按实例安全回退原全网格路径并打印 `skippedReason`）**：
   - 非 `replicatedMeshWriteMode processor`（含 `gathered`、非 replicated）；
   - 启用 `functionObjects`（静态配置或运行期存在）；
   - 启用 `averagingAcrossManyRuns` 或显式常驻模式（`!lazyOutputFields_`）；
   - 启用冷门未覆盖测量族：`mfp`/碰撞诊断、`classification`、`errors`、`heatFluxVector`/`pressureTensor`/`shearStressTensor`；
   - **`Tov_` 全局常驻例外**：当 `inverseZvFormulation=2008` 或 `dsmcVolFieldsKeepTovResident=true`（碰撞代码调用 `fields_[0]->overallT(cellI)`）时，仅将 `Tov_` 保留为全局常驻场走原 registry 写出，其余 16 场仍可安全走 owned 路径（或整实例回退，实测验证零风险）。
5. **多场模型与 registry 通道共存去重**：
   - 保留 `dsmcReplicatedMesh.C` 的原 `AUTO_WRITE` registry 枚举通道（保障 `dsmcSigmaTcRMax` 及未迁移的场模型照常写出）；
   - 新增 owned 写出通道按 `dsmcField` 实例提供实际待写字段清单，写前与 registry 写集合按最终对象名核对去重，遇重名冲突立即 `FatalError` 拦截，覆盖多具名 `dsmcVolFields` 实例场景。

---

## 2. 可写文件白名单与本期排除项

### 可写文件白名单（纯本仓 `hyStrath_dlb`，严禁碰 `../OpenFOAM-v1706`）
1. `src/lagrangian/dsmc/macroscopicProperties/basic/dsmcField/dsmcField.H`（及 `.C` 如有默认空实现）
2. `src/lagrangian/dsmc/macroscopicProperties/derived/combined/dsmcVolFields/dsmcVolFields.{H,C}`
3. `src/lagrangian/dsmc/replicatedMesh/dsmcReplicatedMesh.{H,C}`
4. `src/lagrangian/dsmc/clouds/dsmcCloud.{H,C}`、`dsmcMemProfile.C`（独立成员字节账与触发信号）
5. 视复用 mapper 需要：`src/parallel/decompose/decompose/fvFieldDecomposer.{H,C}` / `fvFieldDecomposerDecomposeFields.C`（均属本仓 `libdecompose`，严禁碰 `../OpenFOAM-v1706`）

### 本期排除项
- 不含 Phase 2（`dsmcParcel` 瘦身）和 Phase 3（补齐包）；
- 不修改 `../OpenFOAM-v1706`；
- 不优化冷门测量族、`averagingAcrossManyRuns`、`functionObjects`、`gathered`/非 replicated 模式（全部安全回退）；
- 不自动部署生产，不执行 `git commit` / `git push`。

---

## 3. 冻结验收判据（计时前冻结；改判据须升 `plan v3`）

### 3.1 正确性承诺（精确不变量 — 逐字节一致）
1. **默认关回退**：两开关默认 `false` 时，50w 写出与 Section 33 生产基线 **100% 逐字节一致**，新触发计数全 0；
2. **50w 全反例矩阵（8×1，50 步，步 20 写 `constant`、步 30 强制 DLB、步 40 写时间实例、步 50 复用实例再写）**：
   - 先做 1 组同臂 A/A 确认 50w 8×1 单线程与压缩包基线本身可复现；
   - 分别验 **`WallOnly`（5 壁面场试点）** 与 **`Full`（全量 owned 输出）**（均叠开 Section 32+33）：
     - 旧路径实际写出的全部 `processor*/` 文件集合（含全部实际落盘宏观场及其 `boundaryField`、`dsmcSigmaTcRMax`、网格、粒子）及 `uniform/forceMoment_*` **100% 逐字节一致**；
     - 覆盖 **ASCII / binary / ASCII `.gz`** 三种格式、`resetAtOutput true` 与 `false` 两种配置、`Telec` 启用写出、无有效样本提前返回、多具名 `dsmcVolFields` 实例与重名拦截、以及回退触发验证（如 `functionObjects` 或 `averagingAcrossManyRuns` 开启时准确回退并打印 `skippedReason`）；
   - **合成小网格边界反例**：覆盖物理壁面、inlet/outlet、`empty`、空 processor patch、跨 rank processor patch（含 `dsmcN` 非零对侧与 `densityOnly` 下限）、同/跨 rank `cyclic`/`processorCyclic` patch，验证全部字段内部与 `boundaryField` 逐字节一致；
   - **真续算 & 生产 `reconstructPar` 真重构**：验证续算后与重构后的所有宏观场与旧路径完全一致；
   - **32C 协同**：全部 8 rank 主网格 **`ever_built = 0`**；
   - **独立触发信号 & 负样本门禁**：日志打印 `sec34_owned_volfields: mode=full|wallOnly|fallback fields=<n> bytesSavedEst=<B> skippedReason=<...>`；Sol 比较器须通过 ≥2 个负样本（篡改任一 volField 内部 1 字节 / 篡改 processor patch `value` 1 字节，确认退出非零）。

### 3.2 5000w 真写盘同节点配对验收门槛（2 节点 × 4 rank × 48 线程，40 步 + 步 30 DLB + 步 40 真写盘）
- **前提**：先通过全部求解器正确性检查（`solver_exit=0`、`Total Iterations=40`、`End main`、`stuck=0`、VMA `checkDiffKiB=0`、`8/8 ever_built=0`、生产校验前后 `6/6 + 42/42 OK`、计算节点启动记录可执行文件与 `libdsmcFoam+.so` `sha256`）。
- **物理与统计口径（待用户本次拍板冻结）**：
  - 末步粒子数与总能量相对差 **`< 0.05%`**（硬门槛）；
  - 48 线程 `fastRng` 单步碰撞数历史固有波动 `0.074%–0.080%`：本次冻结为按历史基线独立记录并核对不超出 `0.15%` 异常红线（避免重复触发非代码缺陷的假失败）。
- **内存门槛（同节点配对，`01-sec33-off` [Sec32+33 全开] vs `02-sec34p1-on` [Sec32+33+Phase1]，均带 VMA + 33A 探针）**：
  - **独立成员字节账**：实测输出场构造阶段新增字节由旧臂 `~61 GiB` 降至 `~8–10 GiB` 量级；
  - **同阶段 8-rank PSS 净降（容量放行线）**：写盘前 `before_owner_align`（`step 40 end`）与写盘峰值阶段 8-rank 总 PSS 较 `off` **净下降 ≥ 45.0 GiB**（独立同步报告 `sacct MaxRSS` 与 10s 节点物理峰作佐证，不以匿名桶 `ge512MiB` 绝对值代替成员账）。
- **耗时门槛（同一 5000w 同节点配对观测）**：
  - 步 1–39 非写盘总 wall 无退化（增幅 `≤ +0.5%`）；
  - 步 40 场计算 + `writeProcessorOutput` 总耗时持平或缩短。
- **5000w 配额与校验策略（待用户确认续用 A2）**：
  - 单臂写完先落盘完整 `write-inventory.json`（含全部 16/17 个宏观场文件的逐文件 SHA-256 与大小，不再只记大小），核验落盘后再自动清理本次 `$R34` 实验目录内新建临时 `processor*/` 大文件（绝不触碰任何历史数据、模板或日志）。
