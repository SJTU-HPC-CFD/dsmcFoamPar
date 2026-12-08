# `hyStrath_dlb` (`dsmcFoam+`) 内存优化工程交接报告（截至 Section 36 r2）

- **交接日期**：2026-12-07
- **配套总结报告**：`doc/worklog/v2506/endpoint/20261207-memory-optimization-summary-report.md`
- **当前总状态**：**Section 29–36 全部目标已完成、原子部署至 `bjm8` 生产 `$D`、部署后独立生产冒烟全绿、5000w 终版同节点打包收口实测已完成（Job `6295073`，彻底补齐 §29–§36 完整 5000w 实测链路）、本地主树已与线上精确同步、全部 5 个历史/临时 worktree 已清理完毕**。无运行中 Slurm 作业，无挂起后台任务。

---

## 1. 立即需关注事项（接手第一优先级）

> **重要提醒：补提交 `V-1.13` 遗漏的 7 个新增源文件**
>
> 当前本地分支 `v1706-dlb` 的最新提交 `99e7ea23`（`V-1.13`）已推送到 `origin/v1706-dlb`，但以下 **7 个新增源文件** 仍处于未跟踪（`??`）状态，尚未进入该提交：
> - `src/lagrangian/basic/Cloud/cloudCellFaces.H`
> - `src/lagrangian/basic/Cloud/cloudTetObservation.H`
> - `src/lagrangian/dsmc/clouds/dsmcOwnedCellIndex.H`
> - `src/lagrangian/dsmc/replicatedMesh/dsmcProcessorCloudWriter.C`
> - `src/lagrangian/dsmc/replicatedMesh/dsmcProcessorCloudWriter.H`
> - `src/lagrangian/dsmc/replicatedMesh/dsmcProcessorMeshWriter.C`
> - `src/lagrangian/dsmc/replicatedMesh/dsmcProcessorMeshWriter.H`
>
> 其中 `src/lagrangian/dsmc/Make/files` 已引用 `dsmcProcessorCloudWriter.C` 与 `dsmcProcessorMeshWriter.C`。若新环境仅从 `99e7ea23` 拉取代码编译将会失败。建议接手后第一时间将这 7 个文件与本目录两份 endpoint 报告补提交并推送：
> ```bash
> cd /home/superxcx/code/OpenFoam/OF-1706/hyStrath_dlb
> git add \
>   src/lagrangian/basic/Cloud/cloudCellFaces.H \
>   src/lagrangian/basic/Cloud/cloudTetObservation.H \
>   src/lagrangian/dsmc/clouds/dsmcOwnedCellIndex.H \
>   src/lagrangian/dsmc/replicatedMesh/dsmcProcessorCloudWriter.C \
>   src/lagrangian/dsmc/replicatedMesh/dsmcProcessorCloudWriter.H \
>   src/lagrangian/dsmc/replicatedMesh/dsmcProcessorMeshWriter.C \
>   src/lagrangian/dsmc/replicatedMesh/dsmcProcessorMeshWriter.H \
>   doc/worklog/v2506/plan/sec36/20261207-sec36-5000w-closure-plan.md \
>   doc/worklog/v2506/report/sec36/20261207-sec36-dlb-mem-lite-report.md \
>   doc/worklog/v2506/todo/memory_opt.md \
>   doc/worklog/v2506/endpoint/20261207-memory-optimization-summary-report.md \
>   doc/worklog/v2506/endpoint/20261207-memory-optimization-handover-report.md
> git commit -m "V-1.13.1: add missing sec32/33 new sources, 5000w closure results, and endpoint reports"
> ```

---

## 2. 权威生产基线、哈希清单与一键回滚

### 2.1 固定路径与只读红线

| 角色 | 路径 | 权限与约束 |
|---|---|---|
| 本地主开发仓库 | `/home/superxcx/code/OpenFoam/OF-1706/hyStrath_dlb` | 工作主树（分支 `v1706-dlb`）；与线上 Sec36 r2 源码逐字节一致 |
| 远端生产 `$D`（`bjm8`） | `/publicfs01/fs1-m8/home/m8s000774/users/xiao_chen_xiang/611/dsmcFoamPar/v1706/dlb-new` | **未经用户显式批准禁止直接改动** |
| 远端只读算例模板 | `50wcell-1500wparticle-scale/template`、`500wcell-1.5yiparticle-scale/template` | **只读，严禁修改** |
| 本地参考代码仓 | `/home/superxcx/code/DSMC/dsmcFoam++/hyStrath_xcx` | **永久只读，严禁修改** |
| 外部 OpenFOAM 基库 | `../OpenFOAM-v1706` | **未经 Track B 明确授权严禁修改** |

### 2.2 线上生产 `$D` 二进制权威校验清单（Section 36 r2，Job `6291254`）

- 权威部署回执：`results/sec36-20261207/deploy-receipt.json`
- 线上完整性清单（位于 `$D/frozen/deploy-sec36-20261207-sKIR5R/`）：
  - `published.sha256`：**6/6 OK**
  - `published-full.sha256`：**66/66 OK**
  - `sources.sha256`：**1/1 OK**（`dsmcReplicatedMesh.C` SHA-256 `fcb90e0a8a3b57e81eba0a660183c8989ccb6ca79f4f8aedb3fc974d302be5f6`）
- 6 项生产二进制精确哈希（`platforms/linux64IccDPInt32Opt/`）：

| 产物 | SHA-256 | MD5 | 最后更新阶段 |
|---|---|---|---|
| `lib/libdsmcFoam+.so` | `71127da36c0477a1a7495402f99137902b6c955ac95c3813812e46bc03f06339` | `c3cfb37a7326ade4eefc50a509774df5` | Sec36 r2 |
| `bin/dsmcFoam+` | `de67808466b8742bf90a95f419f0dd5d6ec47450cd4561abff257649d1c140db` | `b2e7af897ca704ab96c8750ae0d0b2e9` | Sec36 r2 |
| `bin/dsmcInitialise+` | `4b794dfd5c56646e555d64b5fd2bd5b316eaad151cfe8b893adefb9eb43c0598` | `22e42cadaa8d987dfa4cc84cecf67fee` | Sec36 r2 |
| `lib/liblagrangian+.so` | `488f2e3060b8b709b2f10595e8a5378ac8104c9e39cd4f1c2c4cc19e19a3e255` | `f3f7a09bbf1de1eee29fe75ab0dd6b9b` | Sec32 / Sec33 |
| `lib/libreconstruct.so` | `79232ec8166247600649a47bbefdace3dd6b710d0e07b4faa7211f75e293628` | `ab7759360c4714ba64200489653102e0` | Sec33 r3 |
| `bin/reconstructPar` | `cc8d7d2e43a9c1d90e4594a2becc970ad51081554a443f06df928ec5746bd706` | `ddebed049829eeb14ea10dc28922b282` | Sec33 r3 |

### 2.3 一键回滚与冻结链

如线上发现任何回退需求，直接执行对应冻结目录的一键回滚脚本（均已通过幂等 `--self-test`，**严禁删除任何 `$D/frozen/deploy-*` 目录**）：
```bash
# 从 Sec36 r2 回滚至 Sec35（可先 --self-test）
bash $D/frozen/deploy-sec36-20261207-sKIR5R/scripts/rollback-deploy.sh
```
完整历史冻结链（按时间倒序，均完好保留于 `bjm8:$D/frozen/`）：
1. `deploy-sec36-20261207-sKIR5R`（当前线上：T4a + T5a-lite）
2. `deploy-sec35-20261207-EXQETu`（2A 初始 METIS 仅 r0 建图 + 2B 144 B 槽 + `noTimeCounter` 修复）
3. `deploy-sec34-20261207-jtSkEx`（P1 owned 输出 + P2 152 B + P3 4a/4c/4d）
4. `deploy-sec33-20261206-MWn22S`（流式粒子写出 + 单分区构网 + 写后 trim）
5. `deploy-sec32-20261206-9b482E`（32A/32B + 32C 节点共享 `cellFaces` CSR）
6. `deploy-unifymove-20261205-sCc58C`（31A 统一 move/occupancy 视图）
7. `deploy-cumprune-20261205-ltMTB3`（29A `dsmcVolFields` 60/83 累计数组裁剪）

---

## 3. 内存优化 `controlDict` 开关权威手册（源码核对版）

### 3.1 完整开关与编译期常驻特性清单

| 类别 | 精确开关名 / 特性 | 默认值 | 所属阶段 | 作用与说明 |
|---|---|---|---|---|
| **常驻生效（无开关）** | `dsmcParcel` `144 B` 槽位（arena 块 `576 KiB`）+ `ColdData*` + 内联 `vibInline_` + 恒定 `RWF=1.0` | 编译期生效 | §34 P2 / §35 2B | Cartesian 恒权算例 `coldAllocs=0`、120 B flat ABI；轴/球对称若大量 `RWF!=1` 会按需分配 `ColdData` |
| **常驻生效（无开关）** | 初始 METIS 仅 rank 0 建 CSR 图（2A） | 常驻生效 | §35 2A | 7 非根省启动 CSR 峰；`replicatedMeshInitialCSRDiagnostics true` 可打印诊断 |
| **常驻生效（无开关）** | `globalVWgt` 懒分配释放（T4a）+ `MPI_IN_PLACE` 粒子计数归约（T5a-lite） | 常驻生效 | §36 | 仅 `replicatedMeshDLBProfile && r0` 分配 `globalVWgt`；零诊断泄漏 |
| **默认开启** | `dsmcVolFieldsPruneUnusedCumArrays` | `true` | §29 | 裁剪 60/83 未使用累计与临时数组；`migratedArrays 61→21` |
| **默认开启** | `dsmcCloudUnifyMoveOccupancyView` | `true` | §31 | 复用 `occupancyOrderedParcels_`、即时释放 `moveOrderedParcels_`，改善局部性并降 `occ_thread_counts` |
| **默认开启** | `dsmcVolFieldsCellWindow` / `dsmcVolFieldsMigrateAccumulators` | `true` / `true` | §27 / §28 | 重分区历史随单元迁移 + 单元级平均窗口 |
| **按需开启（启动/DLB 削峰）** | `replicatedMeshInitialVolumeWeights` | `false` | §26 / §35 1A | 强烈推荐：按体积加权初始分区，500w 最重 rank HWM `−22%`、`real −9.9%` |
| **按需开启（启动/DLB 削峰）** | `replicatedMeshInitialNodeMemoryBalance` | `false` | §26 / §35 1A | 异构或节点可用内存不均时开启；同构双节点差 `<16 GiB` 落死区无开销 |
| **按需开启（启动/DLB 削峰）** | `dsmcParcelArenaCompactAfterRebalance` | `false` | §22 | DLB 完成后压缩并归还 arena 空块 |
| **按需开启（启动/DLB 削峰）** | `dsmcParcelArenaCompactBetweenBatches` | `false` | §27 / §35 1B | DLB 批间提前压缩；搭配 `replicatedMeshDLBMigrationBatchMB`（默认 `256`，紧裕度可降至 `64`）压平步 30 节点峰 |
| **按需开启（网格/索引共享）** | `replicatedMeshShareMeshPages` | `false` | §22 | 同节点只读网格页共享 |
| **按需开启（网格/索引共享）** | `replicatedMeshShareTetBase` | `false` | §32B | `tetBasePtIsPtr_` 节点只读原址页共享 |
| **按需开启（网格/索引共享）** | `replicatedMeshReleaseParmetisGraph` | `false` | §32B | ParMETIS 分区后释放 `xadj/adjncy` 并按需重建 |
| **按需开启（网格/索引共享）** | `dsmcVolFieldsShareOwnedIndex` | `false` | §32B | `dsmcVolFields` 复用 `dsmcCloud` 的 `dsmcOwnedCellIndex` |
| **按需开启（网格/索引共享）** | `replicatedMeshCellFacesCsr` | `false` | §32C | 节点共享 `cellFaces` CSR 全仓替换 `mesh.cells()`（静态网格 `ever_built=0`） |
| **按需开启（写盘/输出）** | `replicatedMeshProcessorStreamCloud` | `false` | §33B-1 | 64 KiB 流式分块写粒子（零链表、防写盘堆暴涨） |
| **按需开启（写盘/输出）** | `replicatedMeshProcessorLocalMesh` | `false` | §33C | 复用内存网格单 rank 提取子网，写 `uniform/dsmcProcessorMeshInstance` |
| **按需开启（写盘/输出）** | `replicatedMeshProcessorTrim` | `false` | §33D | 写盘释放后串行 `malloc_trim(0)` 归还 `[heap]` |
| **按需开启（写盘/输出）** | `replicatedMeshProcessorReleaseMoveOrdered` | `false` | §33D | 写盘后安全释放失效 `moveOrderedParcels_` |
| **按需开启（写盘/输出）** | `dsmcVolFieldsOwnedOutput` / `dsmcVolFieldsOwnedOutputWallOnly` | `false` / `false` | §34 P1 | 17 宏观输出场 owned 紧凑直写并即时释放（冷门模式自动回退） |
| **按需开启（残余补齐）** | `replicatedMeshOutputSkipZeroMigration` | `false` | §34 P3 (4a) | 写盘前零迁出免重建快路（多线程激活，单线程自动回退） |
| **按需开启（残余补齐）** | `replicatedMeshProcessorCompactMeshMaps` | `false` | §34 P3 (4c-1) | 33C 紧凑位图/popcount 构网（提速 `~25%`） |
| **按需开启（残余补齐）** | `replicatedMeshProcessorUseOwnedCellLookup` | `false` | §34 P3 (4c-2) | 粒子写出复用 `ownedCellIndex` |
| **按需开启（残余补齐）** | `dsmcConstantNParticlesScalar` | `false` | §34 P3 (4d-1) | 常量步长下 `nParticles_` 标量化（免全网格标量场） |
| **诊断探针（生产默认关）** | `dsmcMemProfileVmaTags` / `replicatedMeshProcessorWriteProfile` / `replicatedMeshDLBProfile` | 均为 `false` | §30A / §33A / §36 | 仅排障/内存测量时按需打开；干净性能计时务必设 `export NOMEMPROF=1` |

### 3.2 推荐生产 `controlDict` 配置模板（大规模 500w / 5000w Cartesian 静态网格）

```cpp
// === 1. 启动与 DLB 削峰（零额外代码风险）===
replicatedMeshInitialVolumeWeights          true;
dsmcParcelArenaCompactAfterRebalance        true;
dsmcParcelArenaCompactBetweenBatches        true;
replicatedMeshDLBMigrationBatchMB           256;   // 内存极其紧张时可降至 64

// === 2. 网格与索引节点共享（Sec32）===
replicatedMeshShareMeshPages                true;
replicatedMeshShareTetBase                  true;
replicatedMeshReleaseParmetisGraph          true;
dsmcVolFieldsShareOwnedIndex                true;
replicatedMeshCellFacesCsr                  true;

// === 3. 写盘削峰与防堆滞留（Sec33 + Sec34）===
replicatedMeshWriteMode                     processor;
replicatedMeshProcessorStreamCloud          true;
replicatedMeshProcessorLocalMesh            true;
replicatedMeshProcessorTrim                 true;
replicatedMeshProcessorReleaseMoveOrdered   true;
dsmcVolFieldsOwnedOutput                    true;
replicatedMeshOutputSkipZeroMigration       true;
replicatedMeshProcessorCompactMeshMaps      true;
replicatedMeshProcessorUseOwnedCellLookup   true;
dsmcConstantNParticlesScalar                true;

// === 4. 生产默认与计时口径 ===
fastRng                                     true;
profileSummary                              true;
profileDetail                               false;
replicatedMeshMigrateInterval               1;
// 干净计时务必额外导出环境变量: export NOMEMPROF=1
```

> **特例提示**：
> - 若为**轴对称 / 球对称（变 `RWF`）**算例：上述模板均可使用，但须知 2B 对 `RWF != 1` 粒子会按需分配 `ColdData`（单粒有效内存可能略高于旧 152 B）；已修复 `noTimeCounter.C` 悬垂引用。
> - 若启用**动态网格 / `-AMR`**：不要开启 `replicatedMeshCellFacesCsr`（代码会对 `-AMR + replicatedMesh` 显式报错拦截，对动态网格安全回退）与 `replicatedMeshProcessorLocalMesh`（动态网格自动回退）。

---

## 4. 运维红线与已知边界（必读避坑）

1. **严禁在 `replicatedMesh` 运行命令中加 `-parallel`**：也不应先跑 `decomposePar`（仅标准对照 `mpi8origin` 才用 `decomposePar` + `-parallel`）。
2. **强制 DLB 步号硬约束**：`dsmcReplicatedMesh.C:5745` 在检查 `replicatedMeshDLBForceSteps` 之前有硬判断 `if (currentStep < 30) return;`。因此任何强制 DLB 测试（含双 DLB）都必须设置步号 **`>= 30`**（如 `(30 35)`）。
3. **二进制 ABI 联动重编要求**：§35 2B 改变了 `sizeof(dsmcParcel)`（`152 → 144 B`）并移除了可写 `scalar& RWF()` 引用。今后任何改动 `dsmcParcel.H` 或构建外部插件时，必须全量重编 `libdsmcFoam+.so`、`dsmcFoam+`、`dsmcInitialise+` 及所有直接包含 `dsmcParcel.H` 的工具（如 `dsmcFieldsStrath.C`）。
4. **`NOMEMPROF` 环境变量全 rank 一致性**：既有 `dsmcMemProfile::peak()` 在步 1 即假定全部 MPI rank 对 `NOMEMPROF` 取值一致；请务必通过 `mpirun` 全局导出（不要仅对单个 rank 设 `NOMEMPROF=1`）。
5. **续算与 `uniform/dsmcProcessorMeshInstance`**：Sec33 r3 已闭环“开 33C 写盘 → 关 33C 续算”边界——只要检测到 `uniform/dsmcProcessorMeshInstance` 即按声明恢复，不再误改 `constant/polyMesh`。
6. **生产既有边界（未改动、须知晓）**：
   - `dsmcVolFieldsLazyOutputFields true` 与可选测量开关（`measureHeatFluxShearStress` 等）同开时，存在基线既有 M2 `autoPtr` 未分配边界（§29 已核实非新增回归）；
   - `bjm8` Slurm 批脚本若做日志关键词扫描，注意 OpenFOAM 启动横幅含 `FOAM_SIGFPE`，避免正则误报。
7. **不要轻易调整 `MALLOC_ARENA_MAX`**（§31 实测 `=8` 导致 5000w `real +8.65%` 而仅净省 `0.86 GiB`）及**不要每步清空重建 `occupancyOrderedParcels_`**（§30 实测 `build_occupancy +10.5%`）。

---

## 5. 工作区清理记录与剩余可选清理

### 5.1 本次已完成清理（本地项目已保持干净整洁）
- **无损归档迁移（清理前保护）**：已将此前仅存在于 `.claude/worktrees/project-overview-0c5054` 中的 **11 个 `results/` 子目录**（`accmig-20261204`、`batchcompact-20261204`、`cellwindow-20261204`、`cloudarrays-20261204`、`collfix-20261204`、`cumprune-20261205`、`density-20261204`、`outfields-20261204`、`release5-20261204`、`rtmem-20261205`、`samplecache-20261204`）和 **4 个 `worklog/log/` 子目录**（`cumprune29a-20261205`、`cumprune29a-20261205-r2`、`rt30-20261205`、`um31-20261205-r2-s1`）完整迁移至主树对应目录，**零历史数据丢失**。
- **全部 5 个无用 worktree 已彻底移除**（释放约 `~13.5 GB` 本地磁盘空间）：
  - `.claude/worktrees/beautiful-bell-488603`
  - `.claude/worktrees/blissful-jackson-4ced9a`
  - `.claude/worktrees/project-overview-0c5054`
  - `.worktrees/sec35`
  - `.worktrees/sec36`
- 空目录 `.worktrees/`、`.claude/`、`tmp/` 均已清理；已合入 `HEAD` 的 `claude/beautiful-bell-488603`、`claude/blissful-jackson-4ced9a` 两个本地分支已安全 `git branch -d` 删除。目前 `git worktree list` 仅剩主树本身。

### 5.2 留待用户自主决定的可选清理项（未擅自删除）
1. **未合入历史本地分支引用 `claude/project-overview-0c5054`（`d06a5371`）**：不占工作目录空间，其源码功能均已超集整合进 `V-1.13`（§28–§36）；确认不再需要查阅该历史提交树后，可手动执行 `git branch -D claude/project-overview-0c5054`。
2. **远端 `bjm8:$D/frozen/` 下的临时实验候选树**（如 `sec34-*`、`sec35-*`、`sec36-*` 非 `deploy-*` 目录）：若 `publicfs01` 配额紧张，可经确认后按清单清理非 `deploy-*` 临时目录；**切勿触碰任何 `$D/frozen/deploy-*` 回滚目录**。
3. **本地 `results/`（`~7.6 GB`）与 `worklog/`（`~1.3 GB`）**：均包含完整实验证据且不应提交进 Git（如未来需要可按需冷归档到外部存储）。

---

## 6. 下一阶段（Section 37+）高 ROI 优化路线图

若后续需进一步压低 5000w 内存或冲击亿级网格规模，建议严格按以下性价比顺序立项：

| 优先级 | 方向 | 类别 | 预估收益（5000w） | 改动成本与验证要点 |
|---|---|---|---|---|
| **P0（零代码立即可测）** | **`2r×96t/node` vs `4r×48t/node` 拓扑 A/B** | 零代码配置 | 单节点 `replicatedMesh` 固定副本直接减半（含 `faces_`、共享外围与每 rank 固定开销） | 500w 仅需 1–2 个同节点作业即可测清 96 线程 NUMA/OpenMP 扩展与内存净收益 |
| **P1（纯本仓中改）** | **`occupancyOrderedParcels_` 改为 32 位稳定 arena 槽号** | 纯本仓 | **`−5.42 GiB`**（1.456B 粒子指针 `8 B → 4 B`） | 保持 arena 槽稳定索引，需仔细验证 `compactParcelArena` 搬移映射与热循环解码耗时 |
| **P2（纯本仓大改）** | **去链表独立紧凑 DSMC 粒子记录（进一步跌破 `144 B`）** | 纯本仓 | 每净省 `8 B` 省 **`~10.85 GiB`**（目标 `~120/112 B` 可再省 `32–43 GiB`） | 改动 `Cloud`/`particle` 链表指针及全套遍历器，风险高、需独立设计评审 |
| **P3（Track B 最大单点）** | **`polyMesh::faces_` 节点共享紧凑 CSR（原 32D）** | **需改外部 `../OpenFOAM-v1706`** | **`−47.18 GiB`**（消除 `52.68 GiB` `faces_` 中 `3/4` 同节点冗余） | 必须先获用户批准放开 `../OpenFOAM-v1706` 修改边界；收益最大但涉及公共库构建维护 |
| **按需触发项** | **T4b 影子观测 / T5a 全分片 / T5b 高 `P` 稀疏 remap** | 纯本仓 | 面向异构节点 OOM 或高 MPI rank 数（`P >= 256`）扩展性 | 仅当实际业务出现对应瓶颈信号时触发立项，平时勿提前承担高复杂度 |

---

## 7. 权威文档与证据索引

| 主题 | 文档 / 证据路径 |
|---|---|
| 内存优化演进全账本（§1–§36） | `doc/worklog/v2506/todo/memory_opt.md` |
| Section 32 计划 / 报告 / 回执 | `doc/worklog/v2506/plan/sec32/` · `doc/worklog/v2506/report/sec32/20261206-sec32-mem-opt-report.md` · `results/sec32-20261205/deploy-receipt.json` |
| Section 33 计划 / 报告 / 回执 | `doc/worklog/v2506/plan/sec33/` · `doc/worklog/v2506/report/sec33/20261206-sec33-write-heap-report.md` · `results/sec33-20261206/deploy-receipt.json` |
| Section 34 计划 / 报告 / 回执 / 放行台账 | `doc/worklog/v2506/plan/sec34/` · `doc/worklog/v2506/report/sec34/20261206-sec34-mem-opt-report.md` · `results/sec34-20261206/deploy-receipt.json` · `worklog/log/sec34/r3-closure/user-waivers.json` |
| Section 35 计划 / 报告 / 回执 / 放行台账 | `doc/worklog/v2506/plan/sec35/` · `doc/worklog/v2506/report/sec35/20261207-sec35-mem-opt-report.md` · `results/sec35-20261207/deploy-receipt.json` · `worklog/log/sec35/user-waivers.json` |
| Section 36 计划 / 报告 / 回执 / 放行台账 | `doc/worklog/v2506/plan/sec36/` · `doc/worklog/v2506/report/sec36/20261207-sec36-dlb-mem-lite-report.md` · `results/sec36-20261207/deploy-receipt.json` · `worklog/log/sec36/user-waivers.json` |
| Section 36 5000w 打包收口实测（Job `6295073`） | `doc/worklog/v2506/plan/sec36/20261207-sec36-5000w-closure-plan.md` · `results/sec36-20261207/5000w-closure/{jobctl.py,compare.py}` · `worklog/log/sec36/5000w-closure/s36-5000w-20261207T233539Z-4654ad/{manifest.json,comparison.json,measured.txt}` |
| 仓库运行与协作总规范 | `AGENTS.md` |
