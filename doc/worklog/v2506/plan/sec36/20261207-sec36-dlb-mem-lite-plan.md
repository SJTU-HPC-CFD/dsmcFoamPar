# Section 36 冻结计划：T4a（`globalVWgt` 懒分配）+ T5a 轻量版（单缓冲 `MPI_IN_PLACE` 计数归约）

- **plan 版本**：`v1`（2026-12-07，用户通过决策卡 `dc-20261207-sec36-plan-kickoff` 确认定稿与开工）
- **专题目录**：
  - 计划：`doc/worklog/v2506/plan/sec36/20261207-sec36-dlb-mem-lite-plan.md`
  - 报告：`doc/worklog/v2506/report/sec36/20261207-sec36-dlb-mem-lite-report.md`
  - 原始证据：`worklog/log/sec36/<run-id>/`
  - 补丁与运行管道：`results/sec36-20261207/`
- **隔离工作区**：`.worktrees/sec36`（基于主树当前 Sec35 线上等价源镜像，`.worktrees/` 已写入 `.git/info/exclude`）
- **基线与红线**：
  - 本地仓库：`/home/superxcx/code/OpenFoam/OF-1706/hyStrath_dlb`（`v1706-dlb` @ `221ef1051fb7153095b98e17faeaa7e3b0cfc8d4`，工作树与线上 `$D` Sec35 同步；`dsmcReplicatedMesh.C` SHA-256 与 `results/sec35-20261207/deploy-sec35-20261207/sources.sha256` 一致）
  - 远端超算：`bjm8`
  - 生产目录（本阶段**只读对照，禁止覆盖**；部署留待 Sol 终审后二次拍板）：`/publicfs01/fs1-m8/home/m8s000774/users/xiao_chen_xiang/611/dsmcFoamPar/v1706/dlb-new`（简称 `$D`）
  - 允许写入远端工作区：`$D/frozen/sec36-20261207/`（隔离构建与临时算例，绝不触碰 `$D/frozen/deploy-*` 与只读模板 `50wcell-1500wparticle-scale/template`、`500wcell-1.5yiparticle-scale/template`）
  - 禁改仓库：`/home/superxcx/code/DSMC/dsmcFoam++/hyStrath_xcx`、`../OpenFOAM-v1706`
  - 禁做项：严禁自动 `git commit` / `git push`；严禁在 replicated mesh 算例中加 `-parallel`；**严禁提交任何 5000w 作业**。

---

## 运行补充约束（按实测追加，标明生效起点）
- （自 `run-01` 起生效）本地编译门禁必须先 `source doc/scripts/env.sh` 再执行 `bash doc/scripts/build-dsmcFoam.sh`，并核对 `which dsmcFoam+`、`which dsmcInitialise+`、`which mpirun`。
- （自 `run-01` 起生效）`bjm8` clean 计时臂必须保留 `profileSummary true`，并显式关闭 `profileDetail`、`replicatedMeshDLBProfile`、`replicatedMeshMemProfile`、`replicatedMeshDLBVerifyWeights`、`dsmcParcelArenaCompactVerify`、`replicatedMeshDLBMigrationVerify` 及新增 `sec36_dlb_buffers` 诊断输出（clean 臂零额外打印）。
- （自 `ema-01` 起生效）`dsmcReplicatedMesh.C:5745` 硬编码 `if (currentStep < 30) return;`（早于 `replicatedMeshDLBForceSteps` 判定），因此 `ema-double-dlb` 40 步窗内强制双 DLB 步号采用 `(30 35)`（步 30 触发 EMA 初始化、步 35 触发 EMA 更新，均早于步 40 写盘）。

---

## 1. 背景、预审结论与改动范围

经 `gpt-6.2-astra` 架构分析与 `gpt-6.2-sol` 交叉只读预审（0 源码阻断），确认仅在单文件 `src/lagrangian/dsmc/replicatedMesh/dsmcReplicatedMesh.C` 内实施以下两项低风险快赢：

### 1.1 T5a 轻量版：单缓冲 `MPI_IN_PLACE` 粒子计数归约（`L3584–3697`）
- **现状**：`reassignByParMetisAdaptiveRepart` 同时分配 `localCellParticles(nCells, 0)` 与 `globalCellParticles(nCells, 0)` 两张 `List<idx_t>`，验证后做异地 `MPI_Allreduce`，`localCellParticles` 在归约后再无任何消费者却存活至函数返回。
- **改动**：
  1. 删除 `localCellParticles`，仅保留 `List<idx_t> globalCellParticles(nCells, 0)`（保留全长零初始化以覆盖 `legacy` `nOcc < nCells` 与 0-parcel rank）。
  2. `flatCounts`（`L3601–3608`）与 `legacy cellOccupancy`（`L3612–3619`）均直接写入 `globalCellParticles[cellI]`。
  3. `replicatedMeshDLBVerifyWeights`（`L3627–3675`）在归约前核对 `globalCellParticles[cellI]`，同步更新 `L3653` 报错消息。
  4. 添加编译期精确类型断言 `static_assert(std::is_same<idx_t, int>::value, ...)`（沿用仓内先例）。
  5. 保持原有无条件 collective 序列执行 `MPI_Allreduce(MPI_IN_PLACE, globalCellParticles.data(), nCells, MPI_INT, MPI_SUM, MPI_COMM_WORLD)`。
- **逻辑收益**：每 rank 少分配 `nCells × 4 B`（500w：`−22.21 MiB/rank`、`−177.69 MiB` / 8r；5000w 推算：`−186 MiB/rank`、`−0.75 GiB` / 4r 节点）。

### 1.2 T4a：`globalVWgt` 懒分配与提前释放（`L4503–4560`, `L5101–5120`）
- **现状**：`List<scalar> globalVWgt(nCells, 0.0)` 每 rank 无条件分配并串行重算全表 `pow`/`kR`/`vwgtScale[0]`，但所有读点仅位于 `dlbProfile && myRank_ == 0`（`L4532–4546`、`L5102–5109`），且直到函数返回才释放。
- **改动**：
  1. 将 `globalVWgt` 改为默认空 `List<scalar> globalVWgt;`。
  2. 仅当 `dlbProfile && myRank_ == 0` 时执行 `globalVWgt.setSize(nCells, 0.0)` 与原 `L4504–4521` 重建循环（严格保留 `cellOwner_` 写回前的旧 owner `kR` 语义，保证 `[ParMETIS chain]` 三段输出与线上逐位一致）。
  3. 在 `L5119` 之后、分支之外、`rebuildMyCells()`（`L5129`）之前显式调用 `globalVWgt.clear()` 提前释放。
- **逻辑收益**：默认路径（`dlbProfile=false`）全 rank 0 分配、0 重算（500w：`−44.42 MiB/rank`、`−355.37 MiB` / 8r；5000w 推算：`−373 MiB/rank`、`−1.49 GiB` / 4r 节点）；`dlbProfile=true` 时非根 rank 同样 0 分配、0 重算。

### 1.3 内存公式台账与独立触发信号
- **`memProfileInventory()`（`L13396–13399`）**：保持所有 rank 同步调用相同 `row()` 序列（防 collective 死锁），读取 `replicatedMeshDLBProfile`（默认 `false`）：
  - `globalCellParticles` 记 `nCells × sizeof(idx_t)`（注明 in-place allreduce）；
  - `globalVWgt` 记 `(dlbProfile && myRank_ == 0) ? nCells : 0` × `sizeof(scalar)`（注明 root/dlbProfile only，freed before `rebuildMyCells`）。
- **独立触发信号（防假阳性、clean 臂零打印）**：
  - 在 `L4521–4531` 之间，仅当 `dlbProfile || dsmcMemProfile::observeVma` 开启时，执行全 rank 同步轻量规约（获取 `rootVWgtSize` 与 `nonRootVWgtMaxSize`）并由 rank 0 打印 1 行独立前缀日志：
    `sec36_dlb_buffers: step=<timeIndex> particleAllreduceInPlace=1 localBufRemoved=1 globalCellParticlesSize=<n> rootVWgtSize=<r0> nonRootVWgtMaxSize=<maxNonRoot> dlbProfile=<0|1>`
  - 不修改既有 `Phase C ParMETIS`、`[ParMETIS chain]`、`MemProfile` 或 TSV 格式。

### 1.4 可写文件范围与本期排除项
- **生产源码可写范围**：仅 `src/lagrangian/dsmc/replicatedMesh/dsmcReplicatedMesh.C`（1 个文件）。
- **辅助脚本/单测可写范围**：`results/sec36-20261207/`（补丁、单入口 `jobctl.py`、比较器与负样本自测脚本）。
- **本期明确排除**：T4b 运行期节点字节峰值护栏、T5a 跨消费者分片权重、T5b remap 稀疏重构、任何 5000w 作业、修改 `OpenFOAM-v1706` 或 `liblagrangian+.so`。

---

## 2. 正确性承诺与冻结验收门禁（仅 50w + 500w）

### 2.1 正确性承诺
1. **保持精确不变量**：相同输入、相同 8×1 单线程配置下，DLB 触发步号、变更 cell 数 `nChanged`、`cellOwner` / `cellProcAddressing`、`processor*/` 输出文件集合及全部内容与线上 Sec35 `$D` 逐字节一致；`dlbProfile=true` 下 `[ParMETIS chain]` 三段输出逐字节一致；`stuck = 0`。
2. **保持统计等价（500w 48t `fastRng`）**：8×48 下粒子数/总能量差 `< 0.01%`，碰撞差 `< 0.10%`（与 Sec35 同口径），求解器正常结束且 `stuck = 0`。

### 2.2 逐项门禁
| 阶段 | 算例与配置 | 冻结门禁 |
|---|---|---|
| **M0 本地门禁** | WSL `source doc/scripts/env.sh && bash doc/scripts/build-dsmcFoam.sh` | 编通零错，`which` 指向本 worktree，单文件 diff 双向 `--fuzz=0` 验证，生成补丁 SHA-256 |
| **M1 50w 正确性全矩阵**（`bjm8`，1 作业，隔离候选 vs 线上 Sec35 `$D`） | `8×1` 40 步（步 30 DLB + 写盘） | ① **主臂（`dlbProfile=false`）**：恰 1 次步 30 DLB、`nChanged > 0`、真实迁移 + DLB 后写盘；`cellOwner` 摘要与 `processor*/` 全部文件（含 `cellProcAddressing`）逐字节 0 差异；逐步粒子/碰撞/能量一致，`stuck = 0`。<br>② **诊断/验证/Remap 臂**（`dlbProfile=true` + `VerifyWeights=true` + `Remap`）：`verifyWeights` 通过、`[ParMETIS chain]` 含第 3 行 `after-remap` 与 `$D` 逐字节一致、`sec36_dlb_buffers` 实证 `particleAllreduceInPlace=1` 且 `nonRootVWgtMaxSize=0`。<br>③ **EMA 双 DLB 臂**（`SmoothWeight=true` 触发 2 次 DLB）：与 `$D` 逐字节一致。<br>④ **§45 干预冒烟臂**：命中 intervention 标志且与 `$D` 一致。 |
| **M2 500w 内存观测**（`bjm8`，`2N 8×48`，60 步，步 30 DLB） | Sec35 `$D` vs 候选（开 `replicatedMeshMemProfile true`） | ① **缓冲硬门禁**：`sec36_dlb_buffers` 实证 `particleAllreduceInPlace=1`、`rootVWgtSize=0`、`nonRootVWgtMaxSize=0`（默认 `dlbProfile=false`）；`memProfileInventory` 准确反映 `−22.21 MiB/rank`（T5a）与 `−44.42 MiB/rank`（T4a）。<br>② **OS 实测报告**：配对记录 `DLB: before ParMETIS call` 与 `DLB: after owner-map update + rebuildMyCells + validate` 两埋点逐 rank RSS/PSS 差值，以及独立节点全程 HWM（不混算分区降幅与全程 HWM；若 OS 驻留差落入分配器噪声内如实标明）。 |
| **M3 500w clean 计时**（`bjm8`，同节点 `2N 8×48`，3×3 交错，60 步，步 30 DLB） | Sec35 `$D` vs 候选（仅 `profileSummary true`，关所有 profile/verify/诊断） | `total_loop` 与 `DLB` / `explicit comm` 中位数无退化（不慢于 `+2.0%` 或 A/B 范围重叠）；物理差：粒子/能量 `< 0.01%`、碰撞 `< 0.10%`；`stuck = 0`；clean 臂 0 条 `sec36_dlb_buffers` 打印。 |
| **M4 比较器负样本与只读终审** | 本地 | 比较器至少通过 1 个已知篡改负样本自测；Sol 本地只读 `--review`（0 SSH）裁决，零阻断后提交用户二次拍板生产 `$D` 部署。 |

### 2.3 任务级预算与停止线
- **超算预算上限**：最多 **3 个 Slurm 作业**（1 个隔离构建 + 50w 全矩阵，1–2 个 500w 内存与 3×3 clean 计时；**0 个 5000w 作业**）。
- **停止条件**：同一失败复现且无新证据，或作业数将超 3 个时立即停下回交用户决策。
- **生产上线条件**：M0–M4 全绿、Sol 本地只读终审零阻断，再经用户明确拍板后原子部署至 `$D` 并同步本地主树（仍不自动 `git commit/push`）。
