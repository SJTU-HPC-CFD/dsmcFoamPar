# Section 36 5000w 打包收口验收计划（`plan v1`）

- **日期**：2026-12-07
- **拍板依据**：决策卡 `dc-20261207-sec36-5000w-closure`（纯手动确认：复用 `sec36` 目录、严格对标纯代码增量、预算上限 1 个 5000w 2 节点作业）
- **风险与资源档位**：零代码修改、零重编、零部署，但属高机时/高配额敏感 5000w 2 节点作业（`2N × 384 核`，`-t 02:30:00`），按科学计算高资源实验闭环执行（写测分离 + 单入口幂等 `jobctl.py` + Sol 独立比较器负样本自测 + 后台 0-Token `wait-and-collect` + 跑前跑后生产 `$D` 完整性校验）。

---

## 运行补充约束

- （`自启动起生效`）远端主机限定为 `bjm8`；允许写入的远端工作目录限定为 `/publicfs01/fs1-m8/home/m8s000774/users/xiao_chen_xiang/611/dsmcFoamPar/v1706/sec36-20261207/5000w-closure/<run-id>`；只读生产目录 `$D = /publicfs01/fs1-m8/home/m8s000774/users/xiao_chen_xiang/611/dsmcFoamPar/v1706/dlb-new`、只读模板 `$D/case/ltz-paper/dlb-new/ocm-moss3d/5000wcell-15yiparticle-scale/template` 与只读冻结备份 `$D/frozen/deploy-*` **严禁任何写入或删除**。
- （`自启动起生效`）`replicatedMesh` 运行**严禁加 `-parallel`** 且不执行 `decomposePar`；登录节点仅用于同步与提交作业，求解与盘点全部在计算节点执行。
- （`自启动起生效`）单臂 `processor*/` 写盘核验完成后必须立即在隔离 `<run-id>/<arm>/` 内执行 A2 范围受限自动清理，防止 2 臂同时占满配额；每臂启动前强制校验 `publicfs01` 剩余配额 `>= 180 GiB`（等待 GPFS 异步回收最多 180 s，不足即安全退出不强跑）。

---

## 1. 目标与科学问题

当前 `hyStrath_dlb` 内存优化链路在 `§29–§34` 均已完成 5000w（`48.78M cells / 1.456B particles`，`2 节点 × 4 rank × 48 线程`）同节点实写实测（写盘峰实测 `747.83 → 370.18 GiB`，写前稳态 `349.30 GiB`），唯独最后两轮已上线改动（**Sec35 2A 初始 METIS 仅 r0 建图 + Sec35 2B 恒定 `RWF` 144 B 槽 + Sec36 T4a/T5a-lite**）目前仅有 50w + 500w 实测、5000w 仍为纸面推算。

本计划通过 **1 个 5000w 同节点双臂打包收口作业**，零改码、零重编地直接复用已冻结的 **Sec34 r3** 二进制与现役线上 **Sec36 r2** 二进制，在**完全一致的 Sec32–34 全栈 `controlDict` 配置**下进行同节点真写盘配对实测：
1. 实锤 **Sec35 (2A+2B) + Sec36 (T4a+T5a-lite)** 在 5000w 规模上的真实代码净内存收益（消除全部“纸面推算”）；
2. 产出当前最终上线版（`V-1.13` / `Sec36 r2`）完整的 **5000w 零误差 VMA 内存账本**，与 `6246504`（Sec34 Phase 3）无缝衔接，回填至 `doc/worklog/v2506/report/sec36/` 与 `doc/worklog/v2506/endpoint/` 总结及交接报告。

---

## 2. 隔离身份锁定与双臂配置（零改码、零重编）

### 2.1 双臂固定二进制身份（启动前复制到 `<run-id>/bin-<arm>/` 并在计算节点启动瞬间校验 6/6 SHA-256 + `ldd`）

| 臂名 | 版本 | 二进制只读来源（`bjm8`） | 关键产物期望 SHA-256 |
|---|---|---|---|
| `01-sec34r3` | Sec34 r3 生产基线 | `libdsmcFoam+.so` / `dsmcFoam+` / `dsmcInitialise+` 取自 `$D/frozen/deploy-sec35-20261207-EXQETu/before/platforms/linux64IccDPInt32Opt/`；其余未变 3 项（`liblagrangian+.so` / `libreconstruct.so` / `reconstructPar`）取自 `$D/platforms/linux64IccDPInt32Opt/` | `libdsmcFoam+.so`: `f0cd2c4ea713d22810069329d6cbb051ec1b90df48b23ea1619a179863c87c0b`<br>`dsmcFoam+`: `7a14ce56c2f1f4f71ca8f5cbe8823f4745e1c850cd7231d469f4fdc24473f640`<br>`dsmcInitialise+`: `2425d841f70d543a1dfdcbe345047f17b841e1ba1aa69d4b0253d19c9cfa0ef5` |
| `02-sec36r2` | 当前线上 Sec36 r2 终版 | 全部 6 项只读取自 `$D/platforms/linux64IccDPInt32Opt/` | `libdsmcFoam+.so`: `71127da36c0477a1a7495402f99137902b6c955ac95c3813812e46bc03f06339`<br>`dsmcFoam+`: `de67808466b8742bf90a95f419f0dd5d6ec47450cd4561abff257649d1c140db`<br>`dsmcInitialise+`: `4b794dfd5c56646e555d64b5fd2bd5b316eaad151cfe8b893adefb9eb43c0598` |

未变动公共 3 项 SHA-256（两臂均须校验一致）：
- `liblagrangian+.so`: `488f2e3060b8b709b2f10595e8a5378ac8104c9e39cd4f1c2c4cc19e19a3e255`
- `libreconstruct.so`: `79232ec8166247600649a47bbefdace3dd06b710d0e07b4faa7211f75e293628`
- `reconstructPar`: `cc8d7d2e43a9c1d90e4594a2becc970ad51081554a443f06df928ec5746bd706`

### 2.2 算例、Slurm 与双臂一致的 `controlDict` 配置

- **Slurm 规格**：`#SBATCH -p amd_m8_768 -N 2 -n 384 --ntasks-per-node=192 --exclusive --mem=750G -t 02:30:00`
- **MPI / OpenMP 绑定**（与 `6246504` 一致）：`mpirun -np 8 -ppn 4 -hostfile hosts <isolated_bin>/dsmcFoam+`；`OMP_NUM_THREADS=48 OMP_DYNAMIC=false OMP_PLACES=cores OMP_PROC_BIND=close I_MPI_PIN=on I_MPI_PIN_ORDER=compact I_MPI_PIN_DOMAIN=48 I_MPI_COLL_EXTERNAL=0 I_MPI_DEBUG=4`；`unset NOMEMPROF`。
- **步数与模板**：只读软链复用 `TEMPLATE/constant/polyMesh`，拷贝其余控制字典；`deltaT 5e-6; endTime 0.000205;`（41 步，步 30 强制 DLB，步 40 真写盘，步 41 续跑）；`seedNumber 291901;`。
- **两臂 100% 相同的优化与观测开关**（纯测代码增量，不叠加未在 `6246504` 开启的零代码开关）：
  - 优化栈（全 `true`）：`replicatedMeshShareTetBase`、`replicatedMeshReleaseParmetisGraph`、`dsmcVolFieldsShareOwnedIndex`、`replicatedMeshCellFacesCsr`、`replicatedMeshProcessorStreamCloud`、`replicatedMeshProcessorLocalMesh`、`replicatedMeshProcessorTrim`、`replicatedMeshProcessorReleaseMoveOrdered`、`dsmcVolFieldsOwnedOutput`、`replicatedMeshOutputSkipZeroMigration`、`replicatedMeshProcessorCompactMeshMaps`、`replicatedMeshProcessorUseOwnedCellLookup`、`dsmcConstantNParticlesScalar`；`dsmcVolFieldsOwnedOutputWallOnly false`；`replicatedMeshInitialVolumeWeights false`；`dsmcParcelArenaCompactBetweenBatches false`。
  - 探针与观测：`replicatedMeshMemProfile true; replicatedMeshMemProfileEvery 1; dsmcMemProfileVmaTags true; replicatedMeshProcessorWriteProfile true; replicatedMeshInitialCSRDiagnostics true; collisionOutputGlobalReduce true; replicatedMeshDLBProfile false;`（保持 `replicatedMeshDLBProfile false` 以实测 T4a 生产态 `rootVWgtSize=0` 减量；`dsmcMemProfileVmaTags true` 下 Sec36 r2 自动打印 `sec36_dlb_buffers`）。

---

## 3. 冻结验收判据（提交前冻结）

### 3.1 正确性与身份完整性（必须全部通过）
1. **生产完整性**：跑前跑后校验 `bjm8:$D/frozen/deploy-sec36-20261207-sKIR5R/{published,published-full}.sha256` 均为 `6/6 + 66/66 OK`。
2. **身份锁定与零串版**：两臂在计算节点启动瞬间校验 6/6 二进制 SHA-256 并记录 `ldd` 实际解析的 `libdsmcFoam+.so` 路径；臂 A 必须命中 `bin-sec34r3` 且 `slotBytes=152`，臂 B 必须命中 `bin-sec36r2` 且 `slotBytes=144`。
3. **求解与写盘完整性**：两臂均 `solver_exit == 0`、`Total Iterations = 41`、`End main`、`stuck == 0`、零 `Fatal`/`SIGSEGV`/`NaN`；8 个 `processor*/` 写出完整（17 宏观场 + 9 粒子场 + `forceMoment`）并在核验后安全完成 A2 清理；步 41 续跑 8/8 rank 全部 `source=occ mismatch=0`。
4. **独立触发信号（防假阳性）**：
   - 两臂均命中：`8/8 ever_built=0`、全部 VMA 快照 `checkDiffKiB == 0`、`4a skipped_alloc`（8/8 rank）、`4c-1`/`4c-2 mode=owned`/`4d-1 materialized=0`；
   - 臂 B 独有 3 项必须全部命中：
     - **2A**：`replicatedMeshInitialCSRDiagnostics` 显示 rank 0 `csrBuilt=1` 且 7 个非根 rank `csrBuilt=0`；
     - **2B**：`slotBytes=144 coldAllocs=0`；
     - **Sec36**：`sec36_dlb_buffers: step=30 particleAllreduceInPlace=1 localBufRemoved=1 rootVWgtSize=0 nonRootVWgtMaxSize=0 dlbProfile=0`。
5. **物理量统计等价（48 线程 `fastRng` 单次同节点配对）**：
   - 步 40 / 41 粒子总数相对差 `<= 0.05%`；
   - 总能量相对差 `<= 0.05%`；
   - 累积碰撞数相对差 `<= 0.15%`（若落在 `(0.08%, 0.15%]` 区间，在报告中显式标注并对照历史 48t 噪声范围 `0.05%–0.08%`）。

### 3.2 内存净收益与耗时观测门槛
1. **稳态与写盘全程净省（2B 主导）**：
   - 稳态采样点（步 1 / 20 / 30 末）、写前（`before_owner_align`）及写盘峰值（全部写盘阶段最大值）8-rank 总 PSS 均净降 **`>= 9.0 GiB`**（纸面推算 `~10.8–11.2 GiB`）。
2. **启动 CSR 瞬态净省（2A 主导）**：
   - 以启动 CSR 诊断/采样记录 8-rank 启动期 CSR 瞬态内存对比，实证非根 `7/8` 零建图与实测减量（纸面推算 `~10.5–11.5 GiB`；门槛 `>= 7.5 GiB` 或在臂 A 无 `InitialCSRDiagnostics` 行时，通过 `memProfile` 首步/初始化前节点 RSS 峰值与 `initialPartition` 阶段增量及 `after createField` 账本据实核算）。
3. **DLB 分区期减量（Sec36 主导）**：
   - 确认 `sec36_dlb_buffers` 与 `memProfileInventory` 逻辑减量（`globalCellParticles` `−186.1 MiB/rank`、`globalVWgt` `−372.2 MiB/rank`，合计 `−0.545 GiB/rank` = `−4.36 GiB` / 8r），并记录 `DLB: before ParMETIS`、`after owner-map` 及 `sacct MaxRSS` / 10s 节点物理峰值实测变化。
4. **耗时守护（带探针单次配对，不作 clean 性能宣称）**：
   - 拆报 `real`、`steps_1_39_s`、`step40_write_s`、`dlb_wall_max`、`full_evolve_max`；守护门槛为无异常恶化（`real` 与 `steps_1_39_s` 增幅 `<= +5.0%`）。

---

## 4. 团队分工、可写范围与预算停止线

| 角色 | 职责与可写范围 | 禁做项 |
|---|---|---|
| **Astra（`medium`）** | 编写 `results/sec36-20261207/5000w-closure/jobctl.py`（复用 `results/sec34-20261206/phase3/mem5000w/jobctl.py` 架构，支持 `submit` / `status` / `collect` / 幂等 `wait-and-collect` + `--dry-run` 自检） | 禁止修改任何 C++ 源码、禁止 `--ssh` 提交 5000w 作业、禁止修改 `$D` 或模板 |
| **Sol（`medium` → `low`）** | 1. 独立编写 `results/sec36-20261207/5000w-closure/compare.py` 并通过 **≥5 项负样本自测**（假二进制 SHA、缺 2A/2B/Sec36 触发、`checkDiffKiB!=0`、粒子/能量超阈、稳态减量不足）；<br>2. 运行 `jobctl.py submit` 提交 **1 个** 5000w 作业，拿到 `JobID` 落盘 `manifest.json` 后立即 `handoff`；<br>3. 归档完成后运行 `compare.py` 出具最终 `comparison.json` 与 `measured.txt` | 不得擅自修改 `jobctl.py` 放宽检查、不得重提第 2 个作业 |
| **总指挥（Neon）** | 冻结计划、对每次 `askgpt` 执行 0-Token `--audit-log` 审计、挂单条后台 `jobctl.py wait-and-collect`（0-Token 等作业）、核验后回填 `report/sec36/` 与 `endpoint/` 报告 | 禁止手工循环 SSH 轮询、禁止擅自 `git commit`/`git push` |

- **预算上限与停止条件**：严格上限 **1 个 5000w 2 节点作业**（`-t 02:30:00`）。若遇 `<180 GiB` 配额拦停、SSH 状态未知或作业失败，**立即停止不自动重提**，带完整失败证据回交用户裁决。
- **本期排除项**：不修改 C++ 源码；不重新编译任何二进制；不修改线上 `$D`；不测 `replicatedMeshInitialVolumeWeights` / `dsmcParcelArenaCompactBetweenBatches` 开关变化；不跑 50w / 500w；不执行 `git commit`/`git push`。
