# Section 34（Phase 3）实施计划 v2：阶段峰与常驻补齐包（4a + 4c + 4d-`nParticles`）

- **计划版本**：`plan v2`（2026-12-06，已完整吸收 Sol 交叉只读预审 `20261206-sec34-phase3-prereview-sol.md` 全部实锤修订；旧版 `plan v1` 原样保留）
- **专题目录**：`sec34`
- **计划状态**：已定稿并按用户全权授权（Recommended）准予在 Phase 2 完成后自动开工
- **风险档位**：高风险（涉及写盘前 owner-align 零迁出快路与 31A 下步视图契约、33C 构网/粒子寻址数据结构替换及 `nParticles_` 标量存取）
- **前置只读产物**：
  - Astra 架构详设：`doc/worklog/v2506/plan/sec34/20261206-sec34-phase3-arch-astra.md`（0-Token 审计通过）
  - Sol 交叉预审：`doc/worklog/v2506/plan/sec34/20261206-sec34-phase3-prereview-sol.md`（0-Token 审计通过）

---

## 任务级预算上限与停止线（用户已确认）
- **Phase 3 超算预算上限**：单节点编译/50w 验证作业 **≤ 4 次**；双节点 **5000w 同节点配对作业 ≤ 1 次**。
- **停止条件**：若同一失败再次出现且无新根因证据，或预算即将用尽，立刻停止自动重试并带已有结果回交用户决策。

---

## 运行补充约束（按生效起点追加；改判据必须升 `plan v3`）
- **自基线起生效（2026-12-06）**：
  - 远端站点 `bjm8`，只读生产 `$D`（严禁修改，所有作业前后核验生产清单 6/6 + 42/42 OK）；
  - 独立隔离构建树 `$D/frozen/sec34-20261206/cand-p3`（基于 Phase 1 + Phase 2 验收基线叠加，计算节点启动瞬间核对并记录可执行文件与 `libdsmcFoam+.so` 的 `sha256`）；
  - 严禁修改 `../OpenFOAM-v1706`、只读参考仓 `/home/superxcx/code/DSMC/dsmcFoam++/hyStrath_xcx` 或 `$D` 生产目录；严禁 `git commit` / `git push`；replicated mesh 严禁加 `-parallel`。

---

## 1. 本期保留实施的 4 个独立开关子项（均默认 `false`）与预审收口契约

1. **4a：`replicatedMeshOutputSkipZeroMigration`（写盘前零迁出跳过 `kept`，`10.85 GiB` 写盘峰与写后）**：
   - 仅限 processor 写盘专用入口（`dsmcFoam+.C:274`），推迟 `kept` 预分配；
   - **覆盖量硬核验（预审修正）**：执行全云逻辑分片扫描并在归约前核验 `nKept + nOut == cloud.size()`（避免 OpenMP 团队缩水遗漏尾段导致假零计数）；无资格 rank 未完整扫描时标为未取得，不混入 `globalOut=0`；
   - **三态归类清晰（预审修正）**：全局 MPI 归约 `globalOut`（`int64`）与 `ineligibleRanks`：① `globalOut==0 && ineligibleRanks==0` → 跳过 pack/收发/`kept`，保留 occ 与 appended 捕获供下一步 31A 消费；② `globalOut==0 && ineligibleRanks>0` → 安全走旧路径并打印精确回退原因；③ `globalOut>0` → 走旧路径；
   - 首次实测须在 owner-align 前逐 rank 打印 4 项视图状态、`occ.size`/`cloud.size`、pending、owner 版本与覆盖量，步 41 打印实际 move 输入与线程分片。
2. **4c-1：`replicatedMeshProcessorCompactMeshMaps`（33C 构网紧凑映射，`0.924 GiB` 载荷差 + 消 `unordered_map` 堆碎片）**：
   - `cellMap` 借已验真的 `cloud.ownedCellIndex()`（缺失时二分升序 `cells`）；`pointMap` 改全局 point 位图 + 前缀 popcount（自然升序省排序）；`faceMap` 改全局 face 位图 + 前缀 popcount + Int32 局部排列（精确恢复原 `faceAddr` 局部序号、`reverseFace`、zone 排序与 `flipMap XOR`）。
3. **4c-2：`replicatedMeshProcessorUseOwnedCellLookup`（粒子写出复用 `ownedCellIndex`，`1.454 GiB` 粒子段）**：
   - **前置校验（预审修正）**：在 `VolumeMaps` 场分解之前校验 `cellProcAddressing` 长度等于 `procMesh.nCells()`、地址在 `[0, mesh.nCells())` 范围内及重复地址报错策略；确认与 `myCells_` 逐项相等且维度匹配后复用 `ownedCellIndex`（合法历史非升序 addressing 自动回退稠密表）。
4. **4d-1：`dsmcConstantNParticlesScalar`（常量步长 `nParticles_` 标量化，`2.949 GiB` 全程常驻）**：
   - 仅限已核实的 Cartesian `dsmcConstantTimeStepModel`；**预审修正**：检测到存在有效 `functionObjects`（如 `mapFields` 按名 `lookupObject` 读 `nParticles`）、可能消费该场的 `libs` 或 `runTimeModifiable true` 时自动回退整场；
   - `noTimeCounter` 循环外选标量或场视图，`dsmcMemProfile.C` 记录标量或已物化场（绝不因探针触发物化）；显式索取整场时在串行入口一次按需物化。
5. **明确延期项（本期不做）**：**4b**（DLB `kept` 复用旧表）与 **4d-2**（`sigmaTcRMax_` 改 owned，`2.544 GiB`），留待总报告由用户评估是否另立专项。

---

## 2. 冻结验收判据（计时前冻结；改判据须升 `plan v3`）

### 2.1 正确性门禁（50w + 合成反例，逐字节一致）
- **默认全关回退**：4 新开关全 `false` 时，50w `8×1` 写出与前序基线 **100% 逐字节一致**且新触发全 0；
- **4a 正向多线程反例（预审修正）**：50w `4×2` 多线程布局（写盘后再多跑 ≥2 步），验证命中 `action=skipped_alloc` 且下一步 `(origProc, origId)` 粒子序、`floor(t·P/T)` 区间与守恒量一致；另测单 rank 迁出、双向等量互换、空 rank、`migrateInterval>1`、appended 非空等全部安全回退；
- **4c 反例**：极不均分区、空分区、非升序历史 addressing（`dense_fallback`）、非法越界/重复 addressing 报错拦截、CSR 开/关、cyclic/`processorCyclic`、faceZone flip、point/cell zones、ASCII/binary/gzip、`reconstructPar` 与续算 100% 逐字节一致；
- **4d 反例**：常量 cell/patch/整场读一致、VMA 探针开启不物化整场、`mapFields` `fields (nParticles)` 触发回退并成功读到该场、变量步长与轴对称/球坐标不受影响。

### 2.2 5000w 同节点配对放行门槛（2 节点 × 4 rank × 48 线程，**`endTime=0.000205` 跑满 41 步**：步 30 DLB、步 40 写盘、步 41 验写后下一步！）
- **前提**：`solver_exit=0`、`Total Iterations = 41`、`End main`、`stuck=0`、VMA `checkDiffKiB=0`、`8/8 ever_built=0`、生产校验 `6/6 + 42/42 OK`、启动记录两臂 `sha256`、粒子/能量相对差 `< 0.05%`、48 线程碰撞 `≤ 0.15%`。
- **分项内存放行线（按同阶段核算，严禁跨阶段相加）**：
  - **4d 常驻收益**：步 1 / 步 20 / 步 39（写场前稳态）`nParticles_` 未物化且 8-rank 总 PSS 净省 **`≥ 2.5 GiB`**；
  - **4a 写盘峰与写后收益**（若步 40 `globalOut==0 && ineligibleRanks==0` 命中）：`after_owner_align`、`local_mesh_live` 及 `after_output_release` 的 `move_ordered == 0`、叠加 4d 后净省 **`≥ 12.5 GiB`**；若步 40 未命中则如实标「已实现、本算例未触发」并记录原因；
  - **4c 构网与粒子段**：分别报告 `local_mesh_live` 构网 PSS/耗时变化与粒子段免分配 `1.454 GiB` 核验。
- **单次配对耗时**：步 1–39 非写盘总 wall 增幅 `≤ +0.5%`，步 40 写盘与构网耗时持平或缩短。
