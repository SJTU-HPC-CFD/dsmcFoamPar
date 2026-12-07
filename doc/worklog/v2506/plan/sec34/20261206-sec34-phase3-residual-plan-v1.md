# Section 34（Phase 3）实施计划 v1：阶段峰与常驻补齐包（4a + 4c + 4d-`nParticles`）

- **计划版本**：`plan v1`（2026-12-06）
- **专题目录**：`sec34`
- **计划状态**：待 1 轮 Sol 交叉只读预审收口（用户已预先批准按 Recommended 自动推进 Phase 3）
- **风险档位**：高风险（涉及写盘前 owner-align 零迁出快路与 31A 视图契约、33C 构网/粒子寻址数据结构替换、以及 `nParticles_` 标量存取）
- **前置只读产物**：`doc/worklog/v2506/plan/sec34/20261206-sec34-phase3-arch-astra.md`（GPT‑6.2 Astra `high` 详设，0-Token 审计通过）

---

## 任务级预算上限与停止线（用户已确认）
- **Phase 3 超算预算上限**：单节点编译/50w 验证作业 **≤ 4 次**；双节点 **5000w 同节点配对作业 ≤ 1 次**。
- **停止条件**：若同一失败再次出现且无新根因证据，或预算即将用尽，立刻停止自动重试并带已有结果回交用户决策。

---

## 运行补充约束（按生效起点追加；改判据必须升 `plan v2`）
- **自基线起生效（2026-12-06）**：
  - 远端站点 `bjm8`，只读生产 `$D`（严禁修改，所有作业前后核验生产清单 6/6 + 42/42 OK）；
  - 独立隔离构建树 `$D/frozen/sec34-20261206/cand-p3`（基于 Phase 1 + Phase 2 验收基线叠加或独立消融对照），计算节点启动瞬间记录可执行文件与 `libdsmcFoam+.so` 的 `sha256`；
  - 严禁修改 `../OpenFOAM-v1706`、只读参考仓 `/home/superxcx/code/DSMC/dsmcFoam++/hyStrath_xcx` 或 `$D` 生产目录；严禁 `git commit` / `git push`；replicated mesh 严禁加 `-parallel`。

---

## 1. 本期保留实施的 3 个高 ROI 子项与 2 个延期项

### 1.1 保留并实施（全部独立 opt-in `controlDict` 开关，默认 `false`）

| 子项 | 新增 `controlDict` 开关（默认 `false`） | 核心机制 | 5000w 理论省量（8-rank 合计，不跨阶段相加） |
|---|---|---|---|
| **4a（写盘前零迁出跳过 `kept`）** | `replicatedMeshOutputSkipZeroMigration` | 在 processor 写盘专用的 flat owner-align 中推迟 `kept` 预分配；全局 MPI 归约本次 `int64` 迁出数与不合格 rank 数；当全局零迁出、无 pending、owner 版本不变且所有 rank 均满足 31A occ 完整同序视图条件（无有效 move 表、`hasOccupancyOrderedParcels && occupancyParcelsComplete`、`occ.size==cloud.size`、`appended` 为空）时，直接跳过 pack/收发/`kept` 分配，完整保留 occ 供下一步 31A 消费 | **10.85 GiB**（写盘峰与写后到下次消费之间；回退时为 0） |
| **4c-1（33C 构网紧凑映射）** | `replicatedMeshProcessorCompactMeshMaps` | `dsmcProcessorMeshWriter` 中复用已验真的 `cloud.ownedCellIndex()` 替代 `cellMap`；用全局 point 位图 + 前缀 popcount 替代 `pointMap` 并自然保升序省排序；用全局 face 位图 + 前缀 popcount + Int32 局部排列替代 `faceMap`，消除 3 个 `unordered_map` 逐节点堆分配与 bucket 开销 | 有效载荷净省 **0.924 GiB** + 消除全部 `unordered_map` 堆节点与 bucket 碎片（作用于构网阶段峰，同时省构网时间） |
| **4c-2（粒子写出复用 owned index）** | `replicatedMeshProcessorUseOwnedCellLookup` | `dsmcReplicatedMesh.C:6968` 核对 `cellProcAddressing` 与当前 `myCells_` 逐项相等且索引维度一致后，直接复用已有 `ownedCellIndex` 替代 `globalToLocal` 稠密表（历史非升序 addressing 自动回退旧表并保留错误检测） | **1.454 GiB**（作用于粒子写出阶段） |
| **4d-1（常量步长 `nParticles_` 标量化）** | `dsmcConstantNParticlesScalar` | 在已核实的 Cartesian `dsmcConstantTimeStepModel`（且无按名 registry 消费者或 `functionObjects`）下，以标量存储 `nParticles`，逐 cell/patch 接口直接返标量、显式索取整场时串行按需物化；`noTimeCounter` 循环外选定标量或场视图；`dsmcMemProfile.C` 记录标量或已物化场避免探针触发物化 | **2.949 GiB**（**稳态 + 写盘 + DLB 全程常驻**） |

### 1.2 明确延期项（本期排除，留待后续总结由用户决策）
1. **4b（DLB 迁移 `kept` 复用旧有序表）**：并发 pass 2 不能直接原地写，且 6210794 rank 0 粒子数从 1.40 亿增至 2.37 亿旧容量未必够，转走 occ 后下步 `buildCellOccupancy` 仍会重申请；风险高且仅限稀疏 DLB 瞬态，本期延期。
2. **4d-2（`sigmaTcRMax_` 改 owned，`2.544 GiB`）**：属 `AUTO_WRITE` 可变碰撞状态，牵涉多碰撞模型、processor/cyclic 边界副本语义、诊断陈旧副本读取及续算 `MPI_MAX` 语义，复杂度远高于收益，本期延期。

---

## 2. 可写文件白名单（纯本仓不改 `../OpenFOAM-v1706`）
- 4a：`applications/solvers/discreteMethods/dsmc/dsmcFoam+/dsmcFoam+.C`、`src/lagrangian/dsmc/replicatedMesh/dsmcReplicatedMesh.{H,C}`
- 4c：`src/lagrangian/dsmc/replicatedMesh/dsmcProcessorMeshWriter.C`、`dsmcReplicatedMesh.C`、`dsmcProcessorCloudWriter.{H,C}`
- 4d：`src/lagrangian/dsmc/coordinateSystem/timeStepModel/basic/dsmcTimeStepModel.{H,I.H,C}`、`derived/constantTimeStepModel/dsmcConstantTimeStepModel.C`、`derived/variableTimeStepModel/dsmcVariableTimeStepModel.C`、`src/lagrangian/dsmc/collisionPartnerSelection/derived/noTimeCounter/noTimeCounter.C`、`src/lagrangian/dsmc/clouds/dsmcMemProfile.C`

---

## 3. 冻结验收判据（计时前冻结；改判据须升 `plan v2`）

### 3.1 正确性门禁（精确不变量 — 逐字节一致）
1. **默认全关回退**：4 个新开关全 `false` 时，50w 写出与前序基线 **100% 逐字节一致**且新触发全为 0；
2. **独立触发信号**：
   - `sec34_skip_zero_mig: action=skipped_alloc|fallback globalOut=<n> ineligibleRanks=<k> ...`
   - `sec34_compact_mesh_maps: enabled=1 ...`
   - `sec34_owned_cell_lookup: mode=owned_index|dense_fallback ...`
   - `sec34_const_nparticles: mode=scalar|materialized ...`
3. **分项必测反例（50w + 合成小网格）**：
   - **4a**：全零迁出（确认命中且**写盘后再继续推进至少 2 步**，验证粒子序、线程切分、31A 输入分支与守恒量一致）；单 rank 迁出/双向等量互换（确认安全回退）；空 rank；`migrateInterval>1`；async 开启；DLB 与写盘同一步；appended 非空时回退；
   - **4c**：极不均分区、空分区、非升序历史 addressing（确认 `dense_fallback`）、DLB 后首写与复用写、CSR 开/关、cyclic/`processorCyclic`、faceZone flip、point/cell zones、ASCII/binary/gzip、`reconstructPar` 与续算，100% 逐字节一致；
   - **4d**：常量 cell/patch/整场读一致、VMA 探针开启不触发整场物化、`functionObjects` 或变量步长回退原场、轴对称/球坐标权重不受影响。

### 3.2 5000w 同节点配对验收门槛（2 节点 × 4 rank × 48 线程，40 步 + 步 30 DLB + 步 40 写盘 + **至少再跑 1 步至步 41 验 4a 写后下一步！**）
- **前提**：`solver_exit=0`、`End main`、`stuck=0`、VMA `checkDiffKiB=0`、`8/8 ever_built=0`、生产校验 `6/6 + 42/42 OK`、启动记录两臂 `sha256`、粒子/能量相对差 `< 0.05%`、48 线程碰撞按历史波动记录且 `≤ 0.15%`。
- **分项可观测内存放行线（绝不跨阶段相加）**：
  - **4d 常驻收益**：步 1/20/30/40 非写盘稳态 `nParticles_` 未物化且 8-rank 总 PSS 净省 **`≥ 2.5 GiB`**（理论 `2.949 GiB`）；
  - **4a 写盘峰与写后收益**（若 5000w 步 40 实测 `globalOut == 0` 命中）：`after_owner_align`、`local_mesh_live` 及 `after_output_release` 的 `move_ordered` 保持 `0`、8-rank PSS 净省 **`≥ 10.0 GiB`**（与 4d 叠加后写后净省 `≥ 12.5 GiB`）；若 5000w 实测 `globalOut > 0` 则如实标为「本算例未触发」并分析原因；
  - **4c 构网与粒子段**：分别记录 `local_mesh_live` 构网阶段 PSS 与耗时变化、粒子阶段少 `1.45 GiB` `globalToLocal` 的实测验证；
- **非写盘步与写盘步耗时**：步 1–39 非写盘总 wall 无退化（`≤ +0.5%`），步 40 构网与写盘耗时持平或缩短。
