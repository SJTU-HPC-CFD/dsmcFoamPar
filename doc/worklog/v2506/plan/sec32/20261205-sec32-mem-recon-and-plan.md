# Section 32 内存三方向摸底、32A 扩展定位与分阶段优化计划

- **日期**：2026-12-05
- **状态**：已定稿，批准串联开工（**32A → 32B → 32C**；仅限本仓 `hyStrath_dlb`，32D `OpenFOAM-v1706` 公共库改造不在本期授权内）
- **参考基线**：Section 31 r3 生产基线（`bjm8` `$D/frozen/deploy-unifymove-20261205-sCc58C`，`libdsmcFoam+.so` MD5 `ff976825bfffd0f0de67e2e3ac262635`；本地主 checkout 已 7/7 SHA-256 同步）
- **配套勘察产物**：
  - Sol 三方向源码摸底：`doc/worklog/v2506/plan/sec32/20261205-sec32-recon-sol.md`（0-Token 审计通过：0 SSH、0 写操作）
  - Astra 架构深评与探针设计：`doc/worklog/v2506/plan/sec32/20261205-sec32-arch-astra.md`（0-Token 审计通过：0 SSH、0 写操作）

---

## 运行补充约束（运行后按需追加，严禁改写下方已冻结判据）

- **本地目录**：`/home/superxcx/code/OpenFoam/OF-1706/hyStrath_dlb`（严禁 `git commit` / `git push`；严禁修改只读参考仓 `/home/superxcx/code/DSMC/dsmcFoam++/hyStrath_xcx`）。
- **远端超算边界**：主机 `bjm8`；生产目录 `$D=/publicfs01/fs1-m8/home/m8s000774/users/xiao_chen_xiang/611/dsmcFoamPar/v1706/dlb-new`（未经用户明确部署批准严禁修改）；所有 Section 32 编译与实验必须在独立 work/result 目录执行，严禁覆盖既有基准与日志，严禁复用 `run-id`。
- **5000w 原 30A 账本配置**：2 节点 × 4 rank = 8 rank，**48 OpenMP 线程/rank**（`OMP_NUM_THREADS=48`、`OMP_DYNAMIC=false`，replicated mesh **无 `decomposePar`、无 `-parallel`**，迁移间隔 1，processor 输出，40 步、步 30 强制 DLB）。网格规模：`N=48,783,196` cells、`F=147,292,743` faces、`I=146,603,715` internal faces、`Q=49,893,484` points、`Bf=689,028` boundary faces、`S=5` 组分、`Mv=3` 振动模式。
- **构建脚本边界**：`doc/scripts/build-dsmcFoam.sh` 仅编译本仓 `lagrangian`/`decompose`/`dsmc` 与应用，**不重建**外部 `../OpenFOAM-v1706` 核心库（`OpenFOAM`/`finiteVolume`）。因此 32A/32B/32C 均限定**仅改本仓**；触及公共库仅在 32D 决策门单独审批。
- **`bjm8` 远端构建环境实测约束（2026-12-05）**：远端环境脚本为 `$D/env.sh`（非 `doc/scripts/env.sh`）；须加载 `$D/env.sh`，保留 `WM_PROJECT_DIR` 为集群公共 OpenFOAM 根，将 `WM_PROJECT_USER_DIR` 及 `FOAM_USER_LIBBIN`/`FOAM_USER_APPBIN` 指向独立候选目录 `$R32/cand-<stage>`，并按 `build-dsmcFoam.sh` 目标顺序在计算节点执行 `wmake`；复制骨架后每个待编译目录须先执行 `wmakeLnInclude -u .` 并清理残留 `.dep`（`find Make/linux64IccDPInt32Opt -name '*.dep' -delete`），且须清除候选树中与真实子目录同名的历史孤儿头文件（如 `cand-*/src/lagrangian/dsmc/clouds/dsmcVolFields.H` 会遮蔽 `macroscopicProperties/.../dsmcVolFields.H`，严禁动 `$D` 生产目录），并核实 `lnInclude` 全部指向候选修改版；`srun` 启动单节点构建+冒烟时须加 `-W 0` 禁 180s 提前终止。

---

## 1. 三方向摸底核心发现（5000w 8-rank PSS 剩余 ~117 GiB 拆解）

当前（Section 31 r3 后）5000w 8-rank 总 PSS 为 **401.685 GiB**（步 40），扣除粒子本体 `arena_blocks`（244.074 GiB）与已共享 `shm_mesh`（20.497 GiB，含 7 个已共享数组），剩余非粒子大头集中在 **`[heap]`（49.90 → 59.75 GiB）** 与 **`untagged_anon`（51.58 → 57.32 GiB）**。

| 方向 | 对应账本大头（8-rank PSS） | 源码定位结论（已实测 vs 估算/待 32A 证实） | 预计理论净省上限 | 改仓边界与风险 |
|---|---|---|---:|---|
| **方向 1：静态匿名巨块 & 页共享** | `untagged_anon.ge512MiB`（启动 51.58 → 步 40 44.32 GiB） | • **块 A（17.56 GiB）**：高置信 `polyMesh::faces_` 外层（`16F` 页取整精确吻合，地址夹在 `owner_` 与 `points_` 之间，**待 32A 首址证实**）<br>• **块 C（4.40 GiB）**：高优先 `polyMesh::tetBasePtIsPtr_`（实际按 `4F` 分配，静态只读，**可直接复用 `dsmcMeshPageShare.C`**）<br>• **块 B（13.11 GiB）**：疑为 `cfPtr_` 外层（`16N≈5.82 GiB`）+ `sigmaTcRMax_`/`nParticles_`/`cellOwner_`/`toOwnedCell_` 合并 VMA（**待 32A 逐地址证实**）<br>• **合并余区（~16.56 GiB）**：与 `arena_blocks` 相邻的未标页，首查 `dsmcVolFields` owned 累计（估算 8.91 GiB）及边界面场（估算 2.36 GiB） | **tet 共享：~3.29 GiB**<br>（`faces_`/`cfPtr_` 归入方向 2 统筹） | **仅改本仓**；`tetBasePtIsPtr_` 共享风险最低，复用既有校验与只读映射 |
| **方向 2：`[heap]` + 拓扑嵌套容器** | `[heap]`（启动 49.90 → 步 1 55.33 → 步 30 59.60 → 步 40 59.75 GiB）+ 上述 A/B 外层 23.37 GiB | • **启动 49.90 GiB 几乎零碎片**：`faces_` 与 `cfPtr_` 各自逐元素独立 `new label[]`（每 rank ~1.96 亿次小块），32 B chunk 模型估算占 **46.75 GiB**（**待 32A 流式直方图证实**）<br>• `faces_` + `cfPtr_` 内外层合计占 **~70.1 GiB**；双节点共享 CSR 仅需 **8.05 GiB**（`cellFaces` 2.55 GiB + `facePoints` 5.50 GiB）<br>• **运行期 +9.85 GiB**：原 `mallinfo` 32-bit 溢出，实际活跃/空闲堆分账与分配调用点**待 32A `malloc_info` + 阶段快照证实**<br>• **警示**：`dsmcReplicatedMesh.C:2163` 预热 `mesh.cells()` 不可直接删除（曾致并行 fill `SIGSEGV`）；`LD_PRELOAD` 替换 allocator 会冲击 `dsmcMeshPageShare.C` 的 glibc chunk 头检查且无法消除活小块 | • **`cells_` CSR 撤旧：~15.0 GiB**<br>• **`faces_` CSR 撤旧：~47.1 GiB**<br>（合计约 **62.1 GiB**，均为理论上限，需撤掉旧双份才兑现） | • `cells_`：先本仓影子原型（初期 +2.55 GiB），仅当证明主 mesh 全程不再触发 `cells()` 才撤旧<br>• `faces_`：必须改 `OpenFOAM-v1706` 公共库与全链重编，高风险高成本 |
| **方向 3：场 + 运行期 `128–512 MiB` + `occ_other_cloud`** | `128–512 MiB`（0 → 6.50 GiB）、`16–128 MiB`（0.63 → 6.37 GiB）、`occ_other_cloud`（4.37 GiB） | • `dsmcMigSendBuf_`/`RecvChunks_`/`DeleteBuf_`（单缓冲上限 512 MiB，多缓冲可并存）：步 1–40 增长首要嫌疑，**PSS 待 32A 实测**<br>• ParMETIS 静态图 `xadj/adjncy`（估算 **1.27 GiB**，步 30 后常驻）<br>• `dsmcVolFields::toOwnedCell_`（估算 **1.45 GiB**，与 cloud `dsmcOwnedCellIndex` 重复）<br>• `occupancyCellOffsets_`/`occupancyTotalCounts_`（估算 **2.91 GiB**，混在 `occ_other_cloud`） | • ParMETIS 释放：≤1.27 GiB（稀疏 DLB）<br>• `toOwnedCell_` 复用：≤1.45 GiB<br>• 迁移缓冲回收：**待 32A 实测后定** | **仅改本仓**；需防范回收引起缺页/`build_occupancy` 回退（如 30B 曾出现 +10.54%） |

> **关键修正**：`tetBasePtIsPtr_`（3.29 GiB）+ `cells_` 净省（15.0 GiB）+ `faces_` 净省（47.1 GiB）三项合计理论净省约 **65.4 GiB**（旧表示 73.4 GiB 扣除双节点 CSR 8.05 GiB），其中 `faces_`/`cells_` 内层小块占比仍须 32A 实测确认，且禁止将未实测的容量上限简单相加当作承诺收益。

---

## 2. 分阶段实施路线与分工（高风险科学计算流程）

### 阶段 32A：零求解逻辑改动扩展 30A 只读定位探针（首选第一步）
- **风险档位**：中风险（仅增加只读内存观测与打印，严禁修改任何求解、粒子、物理或分配行为；验证须证明确定性算例与原基线完全一致）。
- **改动假设**：仅修改本仓 6 个文件，可在不触发任何 OpenFOAM lazy 构建的前提下，闭合 51.6 GiB `ge512MiB`、6.50 GiB `128–512 MiB`、16.56 GiB 合并余区及 `[heap]` 49.90→59.75 GiB 的精确成员归属，并将目标 VMA 未归属残差压低（设定观测目标 `< 5%`，按实测如实报告，不作假定）。
- **可写文件白名单（仅本仓 `hyStrath_dlb`，严禁碰 `../OpenFOAM-v1706`）**：
  - `src/lagrangian/dsmc/clouds/dsmcMemProfile.{H,C}`（新增成员交集表、流式 `face`/`cell` 内层 `[heap]` 直方图、`malloc_info(0, fp)` 64-bit XML 汇总）
  - `src/lagrangian/dsmc/clouds/dsmcCloud.C`（阶段采样边界，覆盖步 30 累计迁移后峰值）
  - `src/lagrangian/dsmc/replicatedMesh/dsmcMeshPageShare.C`（导出 7 个已共享数组精确起止与两端私有页边界）
  - `src/lagrangian/dsmc/replicatedMesh/dsmcReplicatedMesh.C`（登记 `cellOwner_`、`dsmcMig*`、`xadj/adjncy` 及 DLB 瞬态 scratch 分配后/释放后峰值）
  - `src/lagrangian/dsmc/macroscopicProperties/derived/combined/dsmcVolFields/dsmcVolFields.C`（登记 `toOwnedCell_`、owned 累计叶数组、边界面场及累计迁移 scratch）
  - `src/lagrangian/basic/Cloud/CloudIO.C`、`src/lagrangian/basic/Cloud/Cloud.C`（仅在既有 `tetBasePtIs()` / `cellTree()` 调用返回后通过 basic 层只读回调旁录首址，严禁新增调用、严禁 basic 反向依赖 DSMC）
- **新增探针桶**：`faces_outer`、`cells_outer`、`tet_base`、`mesh_private_edge[array]`、`sigma_tc_r_max`、`n_particles`、`cell_owner`、`to_owned_cell`、`vol_owned[member]`、`vol_boundary[member]`、`tree_observed[member]`、`mig_send`、`mig_recv`、`mig_delete`、`parmetis_xadj`、`parmetis_adjncy`、`dlb_scratch[phase,member]`；`[heap]` 单列 `face_inner` / `cell_inner` / `other_live_or_free` 子账；保留原 VMA 总账与 `checkDiffKiB = 0` 守恒校核。
- **必须触发的行为与验证闭环**：
  1. **Astra (`high`)**：合并交付 32A 补丁 + 本地/远端 `bjm8` 计算节点编译 + 50w 模板极短冒烟（验证 `checkDiffKiB = 0`、新增桶非空、`malloc_info` 64-bit 解析无溢出、无触发额外 lazy `hasCells()` 改变、确定性不回退）。
  2. **Sol (`--test`, 必要时交接 `Luna max`)**：在 `bjm8` 独立目录运行 5000w（8 rank × 48 线程，复现 `N1-vma` 六里程碑：`after createField`/`step 1 end`/`step 20 end`/`step 30 after DLB`/`step 30 end`/`step 40 end`，共 48 条 + 步 30 DLB）及 1 次真实 processor 写步采集，核对二进制身份与 `checkDiffKiB = 0`，输出完整成员交集表、残差占比与 `[heap]` 分账报告。
- **冻结验收判据（32A）**：
  - 求解器正常结束（`End main`、`stuck = 0`），50w 短冒烟粒子数/碰撞/能量与 Section 31 r3 基线等价（确定性串行单线程逐字节一致）。
  - 全部 8 rank × 全部里程碑 `checkDiffKiB == 0`。
  - 64-bit `malloc_info` 汇总无 32-bit 符号溢出；A/B/C 三块至少拿到明确地址归属，输出精确的未归属残差比率（观测目标 `< 5%`，若超出须明确标出剩余未知块并归因，如实汇报）。
- **本期排除项（32A）**：不修改求解逻辑、不优化任何内存、不修改 `../OpenFOAM-v1706`、不提交干净计时对决。

### 后续优化阶段规划（均以 32A 实测账本为立项前置，每阶段单独审批与独立 A/B）

> **32A 5000w 实测归属闭环结论（JobID `6180079`, `COMPLETED 0:0`, 48/48 `checkDiffKiB=0`, `stuck=0`, `End main`, 存档 `worklog/log/sec32-20261205-5000w/`）**：
> - **`[heap]` 启动 49.85 GiB**：`face_inner`（35.12 GiB，100% 落 `[heap]`）+ `cell_inner`（11.70 GiB，99.999998% 落 `[heap]`）合计 **46.82 GiB（93.9%）**；加 `faces_outer`（17.56 GiB）与 `cells_outer`（5.82 GiB），两拓扑容器合计 **70.19 GiB** 铁证坐实。
> - **块 C（4.401 GiB）**：实测精确命中 `tet_base`（`tetBasePtIsPtr_`）。
> - **128–512 MiB 桶**：`parmetis_adjncy` + `parmetis_xadj` 实测 **0.986 GiB**；`to_owned_cell` 实测 **1.454 GiB**；`mig_send/recv/delete` 合计仅 **0.840 GiB**（因此 **32B 正式剔除 `dsmcMig*` 回收**，避免缺页拖慢步耗时）。
> - **64-bit `malloc_info` 零溢出**：`rest_free` 从启动 **0.024 GiB** 涨至步 30 DLB 后 **13.42 GiB**、步 40 **13.91 GiB**（`dlb_scratch` 瞬态峰值 **19.72 GiB**，总 RSS 峰值 **533.1 GiB**）。
> - **Step 40 写步峰值核实（2026-12-05 订正）**：`step 40 end` 的 `462.47 GiB` PSS 采于 `writeProcessorOutput()` / `releaseOutputFields()` 之前，记录的是 **17 个 full-mesh 输出场同时存活时的写前瞬时峰值（+61.92 GiB）**；原始日志 `solver.stdout:2285` 已证实生产基线在写盘结束后自动调用 `releaseOutputFields()` 将全部 17 项清零（8-rank RSS 从 `798.7 GiB` 降至 `736.2 GiB`，释放 `61.06 GiB`）。因此取消原 32B-4 常驻释放假设，改为在 `releaseOutputFields()` 后补采只读 PSS 观测（写步流式峰值压缩暂不纳入 32B，避免改动复杂写出管线）。

| 阶段 | 内容 | 改仓边界 | 预期净省（已按 32A 校准） | 验收核心门槛 |
|---|---|---|---:|---|
| **32B（低风险速赢，3 个独立开关 + 写后 PSS 观测）** | ① **32B-1**：`tetBasePtIsPtr_` 原址页共享（`replicatedMeshShareTetBase`）；<br>② **32B-2**：ParMETIS `xadj/adjncy` 分区后释放（`replicatedMeshReleaseParmetisGraph`）；<br>③ **32B-3**：`dsmcVolFields::toOwnedCell_` 复用 cloud `dsmcOwnedCellIndex`（`dsmcVolFieldsShareOwnedIndex`）；<br>④ 仅在 `dsmcFoam+.C` `releaseOutputFields()` 后补 1 条只读 VMA 快照（验证写后真实 PSS 回落，不改写出逻辑）；<br>（已按 32A 实测剔除仅 0.84 GiB 的 `dsmcMig*` 回收，并确认基线写后已释放 17 个输出场） | **仅本仓** | • 稳态合计：**~5.7 GiB**（tet ~3.29 + ParMETIS ~0.99 + ownedIdx ~1.45） | 逐开关独立 A/B + 全开组合：确定性/写场逐字节或统计等价 + 500w 3×3 干净计时（`NOMEMPROF=1` 无显著退化）+ 5000w 实测 |
| **32C（`cells_` CSR）** | 先做本仓共享 `cellFaces` CSR 影子原型逐 cell 校验面序；排查并验证主 mesh 能否全程不构建 `cfPtr_`；确认后再撤旧 | **仅本仓** | 影子期 −2.55 GiB；**撤旧后 ~15.0 GiB** | 含并行 fill、越面跟踪、定位回退、DLB、真实 processor 写步、续算全覆盖；若主 mesh 仍无法撤旧则止步原型 |
| **32D（`faces_` CSR 决策门）** | 视 32A 实测内层 `[heap]` 占比重算 ROI，再决定是否维护独立 `OpenFOAM-v1706` 公共库分支改造 `polyMesh::faces_` | **本仓 + `OpenFOAM-v1706` 核心库** | **~47.1 GiB**（理论上限） | 独立 ABI 全链构建 + face 绕序/I/O/重读等价 + LLC/dTLB 热点性能实测 |

---

## 3. 剩余风险与待用户拍板事项

1. **风险提示**：
   - `tetBasePtIsPtr_` 和 `cellTreePtr_` 在 `OpenFOAM-v1706` 里是私有 `autoPtr` 且无 `has*()` 公开检测接口；32A 仅改本仓时通过既有调用旁录首址，因此若公共库内部悄悄建了 `cellTreePtr_`，32A 会将其诚实标为 `unknown`（不越权改公共库）。
   - 方向 3 的缓存回收（尤其是 `dsmcMig*`）在 Section 30B 已有前车之鉴（`clearStorage` 导致 `build_occupancy +10.54%`），必须由 32A 先证实真实闲置 PSS，再独立 A/B 计时。
   - 方向 2 最大红利（`faces_` ~47.1 GiB）跨过了 `OpenFOAM-v1706` 公共库边界，投入和维护成本高，必须在 32A 实测证实 `[heap]` 里 46.8 GiB 确实属于 `faces_`/`cells_` 内层小块后再决策是否立项。
2. **待确认**：是否按推荐顺序先启动 **32A（零逻辑改动扩展定位探针）** 摸清每一 GiB 的精确地址与 `[heap]` 分账？或者是否同步授权 32A 与 32B 的第一步（`tetBasePtIsPtr_` 共享）？
