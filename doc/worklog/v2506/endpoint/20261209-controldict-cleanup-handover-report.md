# `hyStrath_dlb` (`dsmcFoam+`) `controlDict` 废弃开关清理工程交接报告（89 键清除，保留 T3）

- **交接日期**：2026-12-09
- **配套总结报告**：[20261209-controldict-cleanup-summary-report.md](./20261209-controldict-cleanup-summary-report.md)
- **当前总状态**：
  - **本地主工作树已合入并验证通过（未提交）**：89 键清理补丁（16 个源码文件，净删 **8,493 行**，保留 T3 5 键 + `WorkFeedbackK` 4 键）已合入 `/home/superxcx/code/OpenFoam/OF-1706/hyStrath_dlb` 主工作树，完成主树 6 目标完整编译、静态 `89/89` 零残留 + `9/9` 保留键校验及 60 步 4-MPI 集成冒烟（与 `run-06-bitexact` 逐位一致）；
  - **`bjm8` 独立集群验证已收口并清理临时目录**：`bjm8-smoke-03`（Job `6418666`，单节点 `m4cm0503.para.bscc`）已完成集群 4 目标编译与 `pal-phd`（16×4，220 步）/ `ocm-moss3d 50w`（8×24，160 步）实机 A/B 短冒烟；获批清理的本地 `.worktrees/controldict-cleanup` 与远端 `$D/frozen/controldict-cleanup-20261209`（`850 MiB`）均已移除且删后 `published.sha256` **6/6 OK**、16/16 `deploy-*` 完整；
  - **远端生产未切换**：`bjm8:$D` 线上仍冻结为 **`V-1.13.2`（`tpds-dlb r2`，Job `6357631`）**，本机无挂起后台任务、无未决决策卡。

---

## 1. 仓库状态与待提交清单（可直接接手）

- **Git 基线**：分支 `v1706-dlb` @ `b3d22930`（与 `origin/v1706-dlb` 对齐），`git worktree list` 仅剩主树。
- **建议纳入下次 `git commit` 的已验证改动**：
  - **16 个已修改源码文件（`M`，`+1,546 / -10,039`，`git diff` SHA-256 与 `candidate.patch` 逐字节一致）**：
    - `src/lagrangian/basic/Cloud/Cloud.C`
    - `src/lagrangian/dsmc/clouds/{dsmcCloud.H,dsmcCloud.C,dsmcLazyZeroBuffer.H,dsmcMemProfile.C}`
    - `src/lagrangian/dsmc/collisionPartnerSelection/derived/noTimeCounter/noTimeCounter.C`
    - `src/lagrangian/dsmc/faceTracker/{dsmcFaceTracker.H,dsmcFaceTracker.C}`
    - `src/lagrangian/dsmc/macroscopicProperties/derived/combined/dsmcVolFields/{dsmcVolFields.H,dsmcVolFields.C}`
    - `src/lagrangian/dsmc/parcels/{dsmcParcel.H,dsmcParcel.C}`
    - `src/lagrangian/dsmc/replicatedMesh/{dsmcMeshPageShare.H,dsmcMeshPageShare.C,dsmcReplicatedMesh.H,dsmcReplicatedMesh.C}`
  - **正式计划、审计与报告文档（`??`）**：
    - `doc/worklog/v2506/plan/controldict-cleanup/20261208-controldict-switch-audit.md`（已从 `endpoint/` 移入本专题计划目录）
    - `doc/worklog/v2506/plan/controldict-cleanup/20261208-controldict-switch-cleanup.md`（`plan v1.3`）
    - `doc/worklog/v2506/report/controldict-cleanup/20261208-controldict-switch-cleanup-report.md`
    - `doc/worklog/v2506/endpoint/20261209-controldict-cleanup-summary-report.md`
    - `doc/worklog/v2506/endpoint/20261209-controldict-cleanup-handover-report.md`
- **切勿误提交的本地未跟踪项**：
  - `?? package/scripts/`、`?? todo.md`（既有本地杂项）；
  - `?? source`（仓库根目录 0 字节空文件，未擅自删除，提交前可由用户手工确认清理）；
  - 本地证据 `worklog/log/controldict-cleanup/` 与控制器脚本 `results/controldict-cleanup-20261209/bjm8_smoke.py` 位于根 `.gitignore` 忽略目录内，仅本地留存。

---

## 2. 权威基线与精确 64 位 SHA-256 校验清单

### 2.1 固定路径与线上生产关系

| 角色 | 路径 | 当前状态与约束 |
|---|---|---|
| 本地主开发仓库 | `/home/superxcx/code/OpenFoam/OF-1706/hyStrath_dlb` | `v1706-dlb` @ `b3d22930` + 16 源码修改（未提交）；本地已编出新 6 目标二进制 |
| 远端生产 `$D`（`bjm8`） | `/publicfs01/fs1-m8/home/m8s000774/users/xiao_chen_xiang/611/dsmcFoamPar/v1706/dlb-new` | **仍为 `V-1.13.2`（`tpds-dlb r2`，Job `6357631`）**，未经用户显式批准禁止直接替换 |
| 远端生产冻结回滚点 | `$D/frozen/deploy-tpds-dlb-20261208-r2-sngFJX` | 删后复核 `published.sha256` 6/6 OK、全部 16 个 `deploy-*` 完整；**永久禁删** |
| 远端只读算例模板 | `$D/case/pal-phd-3.3.1-react/template/mpi16_omp4`<br>`$D/case/ltz-paper/dlb-new/ocm-moss3d/50wcell-1500wparticle-scale/template`<br>`$D/case/ltz-paper/dlb-new/ocm-moss3d/500wcell-1.5yiparticle-scale/template` | **只读，严禁修改** |
| 本地参考代码仓 / 外部基库 | `/home/superxcx/code/DSMC/dsmcFoam++/hyStrath_xcx` · `../OpenFOAM-v1706` | **永久只读，严禁修改** |

### 2.2 构建产物与补丁精确 SHA-256（均逐字符核验）

| 产物 / 文件 | 本地主树当前构建（WSL `icpx`） | `bjm8` `bjm8-smoke-03` 实测候选（已清理） | `bjm8:$D` 线上生产基线（`V-1.13.2` 未变） |
|---|---|---|---|
| `bin/dsmcFoam+` | `02063cba048774c1ede2ace5ca43291a8a1c80bfc0ac8823504e0e7a841c9a1f` | `e4a9927478d9633466fa648a78b61f1dd41a071f0d7430af31f830a6cd3f6904` | `39328fc2ccc01095a5da953c67714f8dba7df73a54196a65c5eddfae437755a0` |
| `bin/dsmcInitialise+` | `03412e4dc3c57a063db853904a7ea9ab9ceed2f84a7404827a7250ecdd29701f` | `84f8a78aef67f06f571862150f58a6c2f909714e05a72385b879a11b9c0154a3` | `abd79f84a5ff339e08ddf9f3ca6ef6b5091fa9fdd91db5ef0f7b2740c756b746` |
| `lib/libdsmcFoam+.so` | `2d3dd6d7e5d132399e23d4a140f14a48c9f14c82160c0bcc390d935d2141392d` | `c7234bb75e4de0842727be966327e7d7540393f83bad8627fe77a1cbf5bc4c80` | `c33e273a3d633cbddede22a2af7feaa319c85b51ace42a67ffbac767c3a346ed` |
| `lib/liblagrangian+.so` | `9832d1960a7e54910ca1ac9947742c0c700935f0bbae5e2f26014b01a6fd12f6` | `323b24f1d522b08311d24fdae9758e0838ee760565b5b4953127a5f206e762e1` | `488f2e3060b8b709b2f10595e8a5378ac8104c9e39cd4f1c2c4cc19e19a3e255` |

- **清理补丁（`worklog/log/controldict-cleanup/run-09-auto-accept/candidate.patch`）**：`6acf3754803795c37bbff1e3a0cdb8c7f512d04bd598075d7e3f4f0f3ca1386b`
- **`bjm8` 单入口验证脚本（`results/controldict-cleanup-20261209/bjm8_smoke.py`）**：`5abb02985368d5c2da0c7ffafb62e674aff89c50d875707773a2329190cb0318`

### 2.3 本地主树 16 个已修改源码文件精确 SHA-256

| 源码文件（仓库相对路径） | 64 位 SHA-256 |
|---|---|
| `src/lagrangian/basic/Cloud/Cloud.C` | `01b216aa8e5ddf30c845a6a4571597e862ef88686bef7279a40bd727d28f9030` |
| `src/lagrangian/dsmc/clouds/dsmcCloud.C` | `97208e67d0995a6ef1816f693a5e2928e119b3584d71256fd8a739c4330d69c1` |
| `src/lagrangian/dsmc/clouds/dsmcCloud.H` | `ea3c166e0986df3b9fe694408fb11ee7393b85e05b8a07fd1411d383923352cc` |
| `src/lagrangian/dsmc/clouds/dsmcLazyZeroBuffer.H` | `f222cebda4ac62cbcfb4d436e09259392651329e319ddef7e5cf7982baf636d2` |
| `src/lagrangian/dsmc/clouds/dsmcMemProfile.C` | `f715db76cee992a72a21bb3c6b394f65bde3b15826dd6e26564091cd68a2b41d` |
| `src/lagrangian/dsmc/collisionPartnerSelection/derived/noTimeCounter/noTimeCounter.C` | `04daf9113d59842dc0e68054f1d6cdf5581c88ef039287601780a8a214a0fc7c` |
| `src/lagrangian/dsmc/faceTracker/dsmcFaceTracker.C` | `0ee5b63f230491d9ed0977879cc6c771d7af0b7d34986e71eadd01fb26df9009` |
| `src/lagrangian/dsmc/faceTracker/dsmcFaceTracker.H` | `7b8c3f9d29963678df0e112fff884562260ccffb58b199fa9b98a4de573666e0` |
| `src/lagrangian/dsmc/macroscopicProperties/derived/combined/dsmcVolFields/dsmcVolFields.C` | `1e25094e984532e162763740969aee45a615f6de8fe055282891d5ad0b959253` |
| `src/lagrangian/dsmc/macroscopicProperties/derived/combined/dsmcVolFields/dsmcVolFields.H` | `9055305b145b81b71ae90900e4f77ecc778b7964c9a8a8622f3fe1857a4131ea` |
| `src/lagrangian/dsmc/parcels/dsmcParcel.C` | `d7480746a099d19803820377e8b819bd99b68f3e71e6ec1415f5009e7b53b59a` |
| `src/lagrangian/dsmc/parcels/dsmcParcel.H` | `8e7fe31e7c9b7963be209034f20414d66fdc1daf5d5af261a429e531c8812cc5` |
| `src/lagrangian/dsmc/replicatedMesh/dsmcMeshPageShare.C` | `0f263b12ce456e0011c87e88cf1eed7a079f3bb7789fb2c288a5c6f6f84eaf46` |
| `src/lagrangian/dsmc/replicatedMesh/dsmcMeshPageShare.H` | `c21c89a5d63458dbe9acc97cac7823bfc8b8e28488a9c0bdb3a2ce079b7f26cb` |
| `src/lagrangian/dsmc/replicatedMesh/dsmcReplicatedMesh.C` | `927a625e5e5df7fb87ae8f49e02df167e3f930fd8b9d2f5453bc6dfdc1c99274` |
| `src/lagrangian/dsmc/replicatedMesh/dsmcReplicatedMesh.H` | `9b5647f061b10019592d63b42424c0a9f0aa9e085764deb627ad1ada0dffd3b3` |

---

## 3. 清理后 `controlDict` 开关变化与模板兼容说明

1. **对现有 `bjm8` 模板 100% 兼容（无需立即改模板）**：
   - OpenFOAM `controlDict` 会静默忽略求解器不再读取的字典键。`pal-phd` 与 `ocm-moss3d` 现有模板中残留的已退役键（如 `replicatedMeshDLBParticleGate false`、`replicatedMeshDLBAdaptiveAlpha false`、`replicatedMeshDLBTrendMode off`、`replicatedMeshNoAlltoall false`、`replicatedMeshProcessorWriteTimeMesh false` 等）均为关闭/默认态，新旧二进制直接跑同一模板无任何报错与行为漂移（已在 `bjm8-smoke-03` 实机验证）。
   - **唯一行为语义变化（有意且匹配生产）**：若某非 `bjm8` 旧算例省略了 `replicatedMeshDLBParticleGate`（旧默认 `true`），新版因已彻底移除粒子门控而等价于 `false`（与 `bjm8` 461/461 份模板完全一致）。
2. **明确保留的关键扩展与生产开关**：
   - **T3 全部 5 键**：`replicatedMeshDLBCellCostMode`、`replicatedMeshDLBCellCostCoeffs`、`replicatedMeshDLBCellCostDumpEvery`、`replicatedMeshDLBCellCostInterveneEvent`、`replicatedMeshDLBCellCostInterveneFile`（`cellCostQ_` 三处候选入口完好）；
   - **`WorkFeedbackK` 4 键**：`replicatedMeshDLBWorkFeedbackK`、`replicatedMeshDLBWorkFeedbackGain`、`replicatedMeshDLBWorkFeedbackKMin`、`replicatedMeshDLBWorkFeedbackKMax`（`ocm-moss3d` 50w/500w/5000w 模板实际开启）；
   - **保留的 6 个诊断/TPDS 钩子**：`replicatedMeshMemProfile*`、`dsmcMemProfileVmaTags`、`replicatedMeshDLBProfile`（快照数固定为 `5`）、`replicatedMeshProcessorWriteProfile`、`replicatedMeshDLBStepTrace`、`replicatedMeshDLBParMetisDump`（`event.meta` 仍写 `smooth 0` 与 `remapPartW 1`）。
3. **现存 `bjm8` 模板僵尸死键登记（留待后续统一整理模板时清理）**：
   - `replicatedMeshDLBCostModel`、`replicatedMeshDLBDualConstraint`、`replicatedMeshSkipZeroMigration`（源码实际读 `replicatedMeshOutputSkipZeroMigration`），以及 `TrendMode=off` 下残留的 `TrendGain`/`TrendResetChangedRatio`。

---

## 4. 运维红线与后续发布 `bjm8` 必查清单

1. **必须同步重建 `liblagrangian+.so`（关键 ABI 变化！）**：
   - 与 `tpds-dlb` 仅改 `src/lagrangian/dsmc` 不同，本轮同步清理了 `src/lagrangian/basic/Cloud/Cloud.C` 的 offload 模板探测与双 move 路径，并改动了 `dsmcParcel.H` / `dsmcCloud.H` / `dsmcReplicatedMesh.H` 成员布局。
   - 任何集群构建或发布**必须按序重编至少 4 个目标**：`src/lagrangian/basic`（`liblagrangian+.so`）→ `src/lagrangian/dsmc`（`libdsmcFoam+.so`）→ `dsmcFoam+` → `dsmcInitialise+`（本地完整 `bash doc/scripts/build-dsmcFoam.sh` 覆盖全部 6 目标）；`reconstructPar` / `libreconstruct.so` 未受影响。
2. **`bjm8` 上线前置条件**：
   - 建议先等当前冻结在 `V-1.13.2` 上的 TPDS 剩余论文实验跑完，或如需提前发布本版至 `bjm8:$D`，发布前须在独立目录补跑 1 次 `500w`（含 `InitialNodeMemoryBalance`、`CellFacesCsr` 与流式写盘）短冒烟，并严格沿用 `flock` + 逐文件 `mv -fT` + 自动回滚发布协议（保留 `$D/frozen/deploy-tpds-dlb-20261208-r2-sngFJX` 作为上一回滚点）。
3. **回归历史 `sec32..36` 单元脚本提醒**：
   - 本轮已清除 8 项单测注入桩与 19 项未用校验探针（如 `InitialNodeMemTest*`、`CellFacesCsrValidate`、`DLBMigrationVerify` 等），历史 `results/sec32..36/` 单元测试脚本依赖这些开关，只适用于 `V-1.13.2`（`b3d22930`）及之前版本，不应用于本清理版。
4. **通用运行红线不变**：
   - `replicatedMesh` 模式严禁加 `-parallel`、严禁 `decomposePar`；clean 计时须设 `replicatedMeshDLBSkipPostDiag true` 与全 rank `export NOMEMPROF=1`；`replicatedMeshDLBAcceptCheck` 保持默认 `false`。

---

## 5. 本轮清理记录与留待用户自主操作项

### 5.1 已完成清理记录（均经用户决策卡授权）
- **本地隔离工作区**：已确认 `.worktrees/controldict-cleanup` 与主树 diff 一致后移除该 worktree 及 `/tmp/` 临时冒烟目录。
- **远端 `bjm8` 临时验证目录**：已由 Sol（`--ssh --test low`，0-Token 审计 0 非零退出、1 次 SSH）删除 `$D/frozen/controldict-cleanup-20261209`（释放 **850 MiB**，退出码 `0`）；删后复核 `published.sha256` **6/6 OK**、16/16 `deploy-*` 完整、`squeue` 无残留作业。

### 5.2 留待用户自主操作项
1. **审核并提交当前工作区变更**：审核 `git diff`（16 个源码文件，净删 8,493 行）及 `doc/worklog/v2506/` 下计划/审计/报告文档后自主执行 `git commit` 与 `git push`（切勿提交 `package/scripts/`、`todo.md` 及根目录下 0 字节空文件 `source`）。
2. **决定 `bjm8` 发布时机**：按 TPDS 实验节奏决定是否维持 `bjm8:$D` 冻结在 `V-1.13.2` 直至论文实验结束，或择期走标准回滚发布流切至本清理版并同步 `sgty`/`sgwz`/`bja9`。

---

## 6. 下一阶段推进路线图

| 优先级 | 方向 | 核心目标与边界说明 |
|---|---|---|
| **P0（立即可做）** | **提交本批 89 键清理至 `v1706-dlb`** | 固化 `-8,493` 行代码减负成果，保持本地与远端仓库同步（不影响 `bjm8:$D` 线上冻结的 `V-1.13.2` 二进制）。 |
| **P1（论文主线）** | **TPDS 稿件 `v0 → v1` 与剩余外部基线实验** | 在冻结的 `bjm8:$D` `V-1.13.2` 上完成外部基线与扩展曲线，参考 `doc/worklog/v2506/endpoint/20261208-dlb-optimization-handover-report.md` §6。 |
| **P2（开关精简二期）** | **固化 ~18 项常用默认值 + 合并 3 个高层总开关 + 清理模板僵尸键** | 论文实验收口后按 `doc/worklog/v2506/plan/controldict-cleanup/20261208-controldict-switch-audit.md` §6.3 实施，将 `pal-phd` / `ocm-moss3d` `controlDict` 压缩至 ~12 行极简形态。 |
| **P3（按需算法深化）** | **T3（单元块实测成本 DLB）** | 本轮已完整保留 T3 5 键与 `cellCostQ_` 三处候选入口，后续随时可在干净代码基线上直接启动。 |

---

## 7. 权威文档与证据索引

| 主题 | 文档 / 证据路径（仓库相对路径） | 备注 |
|---|---|---|
| 221 开关全量审计与 `bjm8` 专项收敛方案 | `doc/worklog/v2506/plan/controldict-cleanup/20261208-controldict-switch-audit.md` | 已从 `endpoint/` 迁入本专题计划目录 |
| 本轮 89 键清理冻结计划（`plan v1.3`） | `doc/worklog/v2506/plan/controldict-cleanup/20261208-controldict-switch-cleanup.md` | 含 Astra 预审 8 条硬约束与 `bjm8` 验证判据 |
| 本轮专题流水与交付报告 | `doc/worklog/v2506/report/controldict-cleanup/20261208-controldict-switch-cleanup-report.md` | 含 `C01–C06` 主张表与全过程核验流水 |
| 本地确定性逐位对照归档（`run-06` & `run-09`） | `worklog/log/controldict-cleanup/run-06-bitexact/` · `worklog/log/controldict-cleanup/run-09-auto-accept/` | 位于忽略目录，含补丁快照、比较器与全 440/4 校验表 |
| `bjm8` 实机短冒烟归档与单入口脚本 | `worklog/log/controldict-cleanup/bjm8-smoke-03/` · `results/controldict-cleanup-20261209/bjm8_smoke.py` | 位于忽略目录，含 Job `6418666` 全量实测证据与 3 负样本比较器 |
| 前序 DLB 优化与内存优化双报告 | `doc/worklog/v2506/endpoint/20261208-dlb-optimization-{summary,handover}-report.md`<br>`doc/worklog/v2506/endpoint/20261207-memory-optimization-{summary,handover}-report.md` | 已入 Git |
| 多集群同步构建指南与仓库总规范 | `doc/worklog/v2506/endpoint/20261208-3clusters-sync-build-guide.md` · `AGENTS.md` | 已入 Git |
