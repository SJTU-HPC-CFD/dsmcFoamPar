# Section 33 实施计划：processor 写盘内存峰值、写后 `[heap]` 滞留与写盘耗时优化

- **计划日期**：2026-12-06
- **计划状态**：已定稿并获用户批准立即开工（2026-12-06）
- **用户拍板决议**：
  - **实施节奏（A1）**：一步合包实现（`33A + 33B-1 + 33C + 33D` 一次编码、全部独立开关默认 `false`；50w 分开关完整验证 + 5000w 同节点真写盘一次配对省机时）。
  - **5000w 磁盘配额策略（A2）**：明确授权测试脚本在单臂写盘校验并落盘哈希/统计摘要后，自动清理本次 `$R33` 实验内新建的临时 `processor*/` 大文件（绝不触碰任何历史数据、日志与基准模板）。
  - **执行授权（A3）**：定稿并立即开工（远端隔离候选树 `$D/frozen/sec33-20261206/cand` 构建与冒烟，本地主树与生产 `$D` 在终审及部署批准前保持零修改）。
- **风险档位**：高风险（涉及 checkpoint 写出格式契约、子网格拓扑/寻址重构、续算与 `reconstructPar` 兼容性及 5000w 大规模写出）
- **前置只读产物**：
  - Sol 勘察报告：`doc/worklog/v2506/plan/sec33/20261206-sec33-recon-sol.md`（0-Token 审计通过，SSH=0）
  - Astra 架构草稿：`doc/worklog/v2506/plan/sec33/20261206-sec33-arch-astra.md`（0-Token 审计通过，SSH=0）

---

## 运行补充约束（运行中实测踩坑仅追加于此，严禁借此修改下方冻结判据）

- **远端站点与生产基线（`bjm8`）**：
  - 生产目录（**未经用户明确部署授权严禁修改**）：`$D=/publicfs01/fs1-m8/home/m8s000774/users/xiao_chen_xiang/611/dsmcFoamPar/v1706/dlb-new`
  - 当前线上生产版本（Section 32 冻结于 `$D/frozen/deploy-sec32-20261206-9b482E`，`published.sha256` 8/8 OK，`published-full.sha256` 35/35 OK）：
    - `liblagrangian+.so` MD5：`f3f7a09bbf1de1eee29fe75ab0dd6b9b`
    - `libdsmcFoam+.so` MD5：`8ca684d56cdd03200da29ebb8aff50b7`
    - `dsmcFoam+` MD5：`f73134131ab0945a2e58ee1385b5bd01`
    - `dsmcInitialise+` MD5：`7b6f9c377dce3bd4aff9362fc6ad8052`
  - 远端环境脚本为 `$D/env.sh`（非 `doc/scripts/env.sh`），`mpirun` 必须指向 oneAPI `/public1/soft/oneapi/2022.1.0.106/mpi/2021.5.0/bin/mpirun`。
- **隔离构建规范**：
  - 候选树建于独立隔离目录（如 `$D/frozen/sec33-20261206/cand`），实验运行目录建于独立路径 `$R33`（不与 Section 32 混用）；
  - 复制树编译前执行 `wmakeLnInclude -u .`、清理陈旧 `.dep` 文件、核对无孤儿同名头文件；计算节点 `srun -N 1 -n 32` 必须加 `-W 0` 防止早期退出 rank 触发 180s SIGKILL（exit 137）。
- **磁盘配额硬红线（5000w 真写盘专项）**：
  - 5000w 单次完整 `processor*/` 写盘约占 **~150 GB**，用户配额有限（Job `6187418` 中 `02-on` 因同盘双臂并存写盘曾触 `FOAM FATAL IO ERROR`）；
  - 5000w 真写盘实验的输入网格必须只读软链复用，且**严禁在未确认剩余磁盘配额前同时保留多份 5000w `processor*/` 写出目录**（若需配对双臂，提前核查 `lfs quota` / `df`，或按用户确认的串行校验清理策略管理临时 `processor*/` 输出，始终保留所有日志、校验摘要与 `manifest.json`）。
- **`reconstructPar` 二进制口径**：
  - 本仓 `dsmcFoam+` 现有二进制 `positions` 每粒子写 40 B（含 `faceI` 与 `stepFraction`），外部基础 `OpenFOAM-v1706` 自带 `reconstructPar` 仅读 28 B；50w 重构验证必须使用本仓匹配构建的 `reconstructPar`（核验 `which`/`ldd`）。
- **协议修订 R1（2026-12-06，OpenFOAM-v1706 `TimeIO.C:354` 内核行为确认）**：
  - 经 `bjm8` 生产 `libOpenFOAM.so` 与源码核实，OpenFOAM v1706 在 `controlDict` 同时设 `writeFormat binary` + `writeCompression on` 时会自动重置为 `IOstream::UNCOMPRESSED`（`resetting to uncompressed binary`），端到端不会产生 binary `.gz` 文件。
  - 因此 4.1 节第四组（`binary + compressed`）验收拆分为两项更严核验：① 端到端 `controlDict` 测试核验旧/新 solver 均按生产逻辑回退为未压缩 binary 且逐字节一致；② 独立轻量 writer 单元测试显式传入 `IOstream::COMPRESSED`，验证旧/新 writer 解压后逐字节一致并记录压缩包哈希。
- **协议修订 R2（2026-12-06，用户拍板决议）**：
  - 批准补做 r3 精修关闭第 2 轮复审剩余的 2 项低频代码边界（关 33C 续算读已有声明 + 声明晚于旧粒子/全写返回值与 `cloudProperties`/addressing 显式关闭检查），经轻量 50w 定向验证通过后直接原子部署生产并同步本地主树；
  - 批准放行 Job `6210794` 步 40 写前 48 线程 `fastRng` 碰撞数差 `0.07402%` 并沿用 `6210794` 5000w 真写盘实测证据（r1→r2→r3 均不改动步 1–40 推进热路径与写盘主体内存布局，不重跑 90 分钟 5000w）。
- **配额实测基线（2026-12-06）**：`bjm8` GPFS 用户软配额剩余约 **646 GiB**（足以覆盖单臂 ~150 GB 5000w 写盘并按 A2 决议清理临时 `processor*/`）。
- **仓库纪律**：
  - 严禁修改只读参考仓 `/home/superxcx/code/DSMC/dsmcFoam++/hyStrath_xcx` 和外部 `../OpenFOAM-v1706`；
  - 严禁擅自执行 `git commit` / `git push`；replicated mesh 严禁加 `-parallel`。

---

## 1. 问题定义与收益依据

在 5000w 算例（`N=48,783,196` cells、`F=147,292,743` faces、`Q=49,893,484` points、`1.456e9` parcels，2 节点 × 4 rank × 48 线程，步 30 DLB，步 40 processor 写盘）中，Job `6187418/01-off` 实测从 `step 40 end` 到 `step 40 after output release`：
- 释放 17 个输出场使 `ge512MiB` 下降 `−58.17 GiB`，但 **`[heap]` 反暴涨 `+244.82 GiB`（`59.86 → 304.68 GiB`）**、`move_ordered +10.85 GiB`，导致 8-rank 总 PSS 飙升至 **`657.50 GiB`（逼近 2 节点物理内存上限）**；
- 单次步 40 写盘耗时推高整场 `real` 从无写盘的 `1458 s` 至 `2780 s`（写盘本身耗用 **> 1300 s / 20+ 分钟**）。

经 Sol 勘察与 Astra 代码级核实，三大根因全部位于 `hyStrath_dlb` 本仓内（零修改 `OpenFOAM-v1706`）：

| 根因模块 | 当前实现问题 | 5000w 8-rank 阶段内估算量级 | 治理方案 |
|---|---|---|---|
| **粒子写出**（`dsmcReplicatedMesh.C:6831–7226`） | 为 14.56 亿粒子逐个 `new passiveParticle(..., true)` 建临时链表 + 构造全套整批 `IOField` + `vibLevel` 逐粒小块 | 链表 **~130.2 GiB** + 必写字段 **81.4 GiB** + 可选字段 **27.1 GiB** + `vibLevel` 逐粒小块（合计 **210–260+ GiB**） | **33B-1**：逐粒栈对象 + 流式写盘（零临时链表、零全量 `IOField`、100% 字节兼容） |
| **子网格分解写出**（`dsmcReplicatedMesh.C:6589–6712` + `domainDecomposition`） | 每 rank 从磁盘**重读完整 5000w `fvMesh`** + 建完整 `cells()`（抵消 32C）+ 建全部 8 分区 addressing/zone 表（首次 DLB 还可能 bootstrap 跑 2 遍） | 完整网格副本 **~70 GiB** + 完整 `cells()` **17.45 GiB** + 全分区表 **~20.5 GiB**（合计 **~108 GiB**） | **33C**：独立 `dsmcProcessorMeshWriter`，直接复用内存 `mesh_`（含 32C CSR）+ `cellOwner_`/`myCells_`，只提取 `myRank` 单分区 |
| **写后堆滞留与 `moveOrdered`** | 亿级小块 `free()` 后因 glibc main arena 碎片/堆顶钉死滞留 OS；owner-align 交接产生 `moveOrderedParcels_`（`+10.85 GiB`） | 写后 `[heap]` 滞留高达 **`+244.82 GiB`**；`moveOrderedParcels_` 上限 `10.85 GiB` | **33D**：写后且 `releaseOutputFields()` 后提供可选 `malloc_trim(0)`；`moveOrdered` 仅在证明无安全风险时有条件释放 |

> 注：分解器析构后才建输出粒子，各阶段内存不能直接相加作为总峰值，也不可预先承诺确切可回收的写后 GiB；真实写盘峰值、写后 PSS 与写盘耗时以 5000w 同节点配对实测为准。

---

## 2. 分期实施方案与独立开关设计

全部新增 `controlDict` 开关**默认 `false`**（默认关闭时 100% 保持 Section 32 生产行为，零热路径影响）：

| 子阶段 | 新增 `controlDict` 开关（均默认 `false`） | 核心改动内容 | 独立触发信号 |
|---|---|---|---|
| **33A（分段探针）** | `replicatedMeshProcessorWriteProfile` | 复用 `dsmcMemProfile.C` 的 VMA 桶 + 64-bit `malloc_info`（跳过重型逐 face 直方图），在写前 / owner-align 后 / 分解存活与析构后 / volFields 后 / 粒子写前中后 / writer 返回 / releaseOutputFields 后 / trim 后逐 rank 记录 PSS、HWM、allocator 摘要、分段 wall 与 `Nr/Fr/Ir/Qr`/字段标志 | `sec33_write_profile: stage=...` |
| **33B-1（流式粒子写出，首期主力）** | `replicatedMeshProcessorStreamCloud` | 新增 `dsmcProcessorCloudWriter.{H,C}`：单遍预扫校验归属 + 5 标志 `MPI_MAX` + uniform 检测；写 `positions` 时逐粒在栈上构造 `passiveParticle(procMesh, pos, localCell, true)` 调 `write(os, false)` 立即析构（100% 保真 40 B binary / ASCII 布局、定位回退副作用与静态 `particleCount_` ID 递增）；所有必选/可选 `IOField` 及嵌套 `vibLevel` 走固定上限小缓冲流式写入 `OFstream`（精准复现 `UList::writeList` 的 uniform/`N≤10`/binary 单对圆括号协议与 `.gz` 压缩） | `sec33_stream_cloud: enabled=1 parcels=<N> ...` |
| **33C（单 rank 零重读网格提取，二期主力）** | `replicatedMeshProcessorLocalMesh` | 新增 `dsmcProcessorMeshWriter.{H,C}`：借用 `const fvMesh& mesh_`、`cellOwner_`、`myCells_`（绑定 32C 时复用 `cloudCellFaces` CSR，绝不触发主网格 `mesh.cells()`），仅构建并写出 `myRank` 子网格、4 套 `*ProcAddressing`、zones、空/非空 processor 与 cyclic/processorCyclic patch 及 `hexRef8Data`；完整性检查补齐 `pointProcAddressing`；写完后保留重读 `1/8` `procMesh` 复用现有 `fvFieldDecomposer` 写 volFields，并缩小 `fvFieldDecomposer` 作用域在最后一场后立刻释放；在 33C 路径配套修复 `restoreProcessorCheckpoint()` 选择不晚于 checkpoint 的最近有效同实例网格（避免无新 DLB 连续写步选错旧 `constant`） | `sec33_local_mesh: enabled=1 cells=<Nr> faces=<Fr> ...` + `cloudCellFaces::audit ever_built=0` |
| **33D（写后 `malloc_trim` + 条件释放）** | `replicatedMeshProcessorTrim`、`replicatedMeshProcessorReleaseMoveOrdered` | `Trim`：在 `writeProcessorOutput()` 返回且 `releaseOutputFields()` 完成后每 rank 串行调用一次 `malloc_trim(0)`，记录前后 PSS/耗时；`ReleaseMoveOrdered`：仅在满足安全前提（无消费者或存在完整同序替代视图，或零迁移原 occupancy 可保留）时释放，不满足则记录跳过，绝不破坏 31A 下一步行为 | `sec33_post_write_trim: ...`、`sec33_release_move_ordered: action=released\|skipped` |

### 推荐执行节奏（按里程碑合并交付）
- **Milestone 1（33A + 33B-1）**：一次合并编码、构建与 50w 全反例验证（含 ASCII/binary/压缩、空 rank、stuck/tracked、本仓 `reconstructPar`、同 rank 续算、负样本比较器），随后跑 500w/5000w 验证 33B-1 收益与 33A 真实分段账本；
- **Milestone 2（33C + 33D）**：基于 33A 实测分段账本，落地单 rank 零重读网格提取 + 写后 trim/条件释放，完成 50w 全反例验证（含 cyclic、zones、DLB 跨实例续算、32C `ever_built=0`）与 5000w 同节点真写盘完整配对（`off` vs `33B+33C+33D`）+ Sol 两轮本地只读终审。
- *备选加速方案*：若用户同意一次编码合包，也可在 Milestone 1 一次性实现 `33A + 33B-1 + 33C + 33D`（各开关完全解耦），50w 分臂逐一验证（`off` / `33B` / `33C` / `33B+33C+33D`），直接省去一次重编与 5000w 排队周期。

---

## 3. 精确可写文件白名单与本期排除项

### 可写文件白名单（仅限 `hyStrath_dlb` 仓库内）
- **现有文件（6 个）**：
  1. `applications/solvers/discreteMethods/dsmc/dsmcFoam+/dsmcFoam+.C`
  2. `src/lagrangian/dsmc/replicatedMesh/dsmcReplicatedMesh.C`
  3. `src/lagrangian/dsmc/clouds/dsmcCloud.H`
  4. `src/lagrangian/dsmc/clouds/dsmcCloud.C`
  5. `src/lagrangian/dsmc/clouds/dsmcMemProfile.C`
  6. `src/lagrangian/dsmc/Make/files`
- **新增文件（4 个）**：
  7. `src/lagrangian/dsmc/replicatedMesh/dsmcProcessorCloudWriter.H`
  8. `src/lagrangian/dsmc/replicatedMesh/dsmcProcessorCloudWriter.C`
  9. `src/lagrangian/dsmc/replicatedMesh/dsmcProcessorMeshWriter.H`
  10. `src/lagrangian/dsmc/replicatedMesh/dsmcProcessorMeshWriter.C`
- **测试/脚本目录**：仅限新建独立 `results/sec33-20261206/` 与 `worklog/log/sec33-*/`、`doc/worklog/v2506/{plan,report}/sec33/`。
- **严禁触碰**：`applications/utilities/parallelProcessing/decomposePar/domainDecomposition*`（保留作原路径对照）、`src/lagrangian/basic/*` 通用粒子 I/O、外部 `../OpenFOAM-v1706`、只读参考仓 `/home/superxcx/code/DSMC/dsmcFoam++/hyStrath_xcx`、以及 `$D` 生产目录。

### 本期排除项（明确不做）
1. **不做 33B-2（去掉单粒栈构造的零定位直写 `positions`）**：子网格 tet/cells 仅占 1/8 规模，且边界粒子的重定位修正极易破坏逐字节等价；留待 33B-1 + 33C 实测后按需另立子项。
2. **不做 33C 写 volFields 跳过重读 `1/8` `procMesh`**：8 rank 合计仅 ~8–9 GiB，保留重读可 100% 复用 `fvFieldDecomposer` 全部 5 类场与边界映射，风险最低。
3. **不做动网格/pointsInstance≠facesInstance 的 33C 加速**：检测到非静态/异实例网格时自动安全回退原 `domainDecomposition` 路径并记录原因。
4. **不修改 `OpenFOAM-v1706`（即不混入 Section 32D `polyMesh::faces_`）**，不自动部署生产，不执行 `git commit` / `git push`。

---

## 4. 冻结验收判据（计时前冻结，不得事后放宽）

### 4.1 正确性承诺
1. **精确不变量（主判据 — 逐字节一致）**：
   - **默认关回退**：全部新开关默认 `false` 时，与 Section 32 生产基线运行结果完全一致且新触发计数全 0；
   - **33B-1 粒子写出**：同一输入状态，在 **ASCII / binary × 未压缩 / `.gz` 压缩** 四种组合下，所有 `processor*/<time>/lagrangian/dsmc/*` 与 `uniform/.../cloudProperties` 与旧路径 **100% 逐字节一致**（`.gz` 校验解压后逐字节一致，同时记录压缩包校验）；覆盖 `N=0`（空粒子 rank）、`N=1/10/11`（`UList` 短表边界）、uniform/非 uniform、`vibLevel` 空行/全空/多模、单 rank 触发 `stuck`/`tracked` 而其余 rank 未触发、以及跨分块缓冲边界；
   - **33C 单 rank 网格提取**：所有 `processor*/<meshInst>/polyMesh/{points,faces,owner,neighbour,boundary,*ProcAddressing,zones}` 及写出的全部 `volField`（含 `boundaryField`）与旧 `domainDecomposition` 路径 **100% 拓扑与逐字节一致**（若 `owner/neighbour` header note 空格因构造器差异有不同，需提前锁定采用同构造器以保持逐字节一致）；覆盖无邻接空 processor patch、同 rank/跨 rank 双向 cyclic、zones、负 face 翻转、以及 `constant` bootstrap + 首次 DLB + 二次 DLB + 无新 DLB 连续写步；
   - **32C 协同不变量**：同时开启 `32B + 32C + 33C` 执行真实步 20/40 写盘时，主网格全 rank **`ever_built = 0`**（写盘步不击穿 32C 省量）；
   - **端到端真续算 & 真重构**：同 rank 数 `startFrom latestTime` 真实续算（含“DLB 后再连续写步复用实例”场景）步后粒子数、能量、`SigmaTcRMax` 与旧路径一致；用本仓构建的 `reconstructPar` 成功重构网格、场与 cloud，粒子数/ID/字段顺序与旧路径一致。
2. **比较器防假阳性与负样本门禁（Sol `--effort medium` 首次必跑）**：
   - Sol 独立核验计算节点 `which`/`ldd`/二进制 MD5 及全部独立触发信号；
   - 比较器必须通过至少 **2 个已知应失败的负样本**（如篡改 1 个粒子的 1 字节坐标或 1 个 `faceProcAddressing` 符号、篡改 `ever_built=1`）并确认比较器准确报错退出非零。

### 4.2 5000w 真写盘性能与内存验收门槛（2 节点 × 4 rank × 48 线程，步 30 DLB，步 40 真写盘）
- **前提**：先通过全部求解器正确性门禁（`solver_exit=0`、`Total Iterations=40`、`End main`、`stuck=0`、`checkDiffKiB=0`，最终粒子/碰撞/总能量偏差 `< 0.05%`）。
- **内存门槛（`01-off` vs `02-sec33-on`，同节点配对，均叠开 Section 32 已上线开关或与同基线配对）**：
  1. 写盘阶段瞬时峰值 PSS 与 8-rank `MaxRSS` 显著下降（预期降幅 **≥ 100 GiB / 8-rank，即 ≥ 50 GiB/节点**）；
  2. 步 40 `after output release` 写后 8-rank 总 `[heap]` 滞留与总 PSS 较 `off` 显著下降（目标把写后 `[heap]` 从 `~305 GiB` 压回接近写前水平，**净省 ≥ 150 GiB / 8-rank**，杜绝写盘步逼近 768 GiB/节点 OOM 红线）。
- **写盘耗时与非写盘步回归门槛**：
  1. 步 40 `writeProcessorOutput` 耗时显著缩短（无退化，预期大幅提速）；
  2. 非写盘步（`500w` 3×3 clean 计时 `NOMEMPROF=1`，或 5000w 步 1–39 非写步）`total_loop`/`move`/`build_occupancy` 无退化（增幅 `≤ +0.5%`；因非写盘步零执行新逻辑，预期持平）。

---

## 5. 分工、流程与风险控制

- **开发隔离**：在本地仓库用 `.worktrees/sec33`（仅追加 `.worktrees/` 至 `.git/info/exclude`）隔离编码与 diff 审核，或按已验证方式在独立补丁/远端 `$D/frozen/sec33-20261206/cand` 构建验证，保持主 checkout 与生产 `$D` 零污染。
- **团队闭环（`cogpt` V2.10）**：
  - **Astra（`high`）**：编码 + 本地编译门禁 + 单次远端计算节点编译 + 极短 50w 冒烟；
  - **Sol（`--test`：`medium` 建比较器+负样本，常规跑用 `low`）**：50w 全反例矩阵（含 ASCII/binary/压缩/cyclic/续算/本仓 `reconstructPar`）+ 5000w 真写盘提交（拿到 `JobID` 立即 `handoff`）；
  - **Luna（`gpt-6-luna max`）**：沿用同一 `JobID` 接手 5000w 等待与采集归档；
  - **Sol（`--review` / `--recheck`，严格本地 `read-only`）**：最多 2 轮独立终审，通过后再由用户决定是否部署生产。
- **主要剩余风险**：
  1. **5000w 磁盘配额限制**：若用户当前远端剩余配额不足以同时存两臂各 ~150 GB 的 5000w 写盘输出，需在首臂采集完校验指纹并归档后、经用户授权清理其临时 `processor*/` 再跑第二臂（或只校验 `processor0` + 文件大小/校验和后清理大输出）；
  2. **ASCII/binary 格式细节边界**：`UList::writeList` 在 `N=0/1/10/11`、uniform、`.gz` 压缩流分块写无多余括号、`particleCount_` 跨 rank 一致性等细节必须在 50w 单元测试里全覆盖；
  3. **33C cyclic/zones 拓扑细节**：若生产 5000w 算例无 cyclic，仍需在合成小网格上专门构造双向 cyclic + 空 patch + zones 反例防止回归。

---

## 6. 待用户拍板项

1. **分期节奏**：采用 **一步合包实现（33A+33B-1+33C+33D 一次编码，50w 逐开关验证 + 5000w 一次配对省机时）**，还是 **两里程碑拆分（先 33A+33B-1 验完再做 33C+33D）**？
2. **5000w 真写盘基线与配额策略**：5000w 配对采用 **`32B+32C`（写盘旧路径）vs `32B+32C+33B+33C+33D`** 同节点配对；写盘产生的临时 ~150 GB `processor*/` 大文件在单臂写盘与哈希/粒子数校验完成后，是否授权测试脚本自动删除该次实验目录内的临时 `processor*/`（仅删本次 `$R33` 下新建的临时写出，绝不动任何历史文件与日志）以避免重演 `6187418` 的磁盘配额爆盘？
3. **本阶段执行授权**：确认「定稿并立即开工」，还是「继续讨论/修改计划」或「仅定稿 plan（暂不执行）」？
