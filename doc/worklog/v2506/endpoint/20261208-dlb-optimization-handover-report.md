# `hyStrath_dlb` (`dsmcFoam+`) 动态负载均衡（DLB）优化工程交接报告（截至 `V-1.13.2` / `tpds-dlb r2`）

- **交接日期**：2026-12-08
- **配套总结报告**：[20261208-dlb-optimization-summary-report.md](./20261208-dlb-optimization-summary-report.md)
- **当前总状态**：
  - **生产发布验收通过（据部署回执 Job `6357631`，发布时点 `2026-12-08T17:01:31Z`）**：`tpds-dlb` 全部 13 个 Slurm 实验作业（含 2 次前置构型失败、1 次求解器 26/26 全成功但末脚本退出、10 个 `COMPLETED 0:0`）均已采集归档；4 文件业务源码（含 `replicatedMeshDLBAcceptCheck` 3 处默认值翻回 `false`）已合入主树、提交并推送至 `origin/v1706-dlb`（`026e62b6` `V-1.13.2`），并经 `flock` + 逐文件 `mv -fT` 替换发布至 `bjm8:$D`（`6/6`、`66/66`、`4/4` 校验与双模式冒烟全绿）；
  - **Sol `v4-frozen` 本地只读二轮复审裁决**：**未通过**（**0 业务源码与已归档实测数据阻断**，仅余测试辅助脚本 `compare.py`/`jobctl.py` 对括号列表内分号与 OpenFOAM 正则引号键的极端合成词法反例防御未闭合）；
  - **本地与远端实时态区分**：本机无挂起后台任务、无未决决策卡；远端 `bjm8` 实时 Slurm 队列、冻结目录实时现存情况及其他三集群实时版本**本地无法核实**，接手后若需远端操作须先在线核查。

---

## 1. 仓库同步与收口状态（可直接接手）

- **Git 远端已同步至 `V-1.13.2`**：分支 `v1706-dlb` 最新提交 **`026e62b6`**（`V-1.13.2: fix DLB AcceptCheck baseline & full cost accounting, default AcceptCheck off, archive tpds-dlb reports`）与本地 `origin/v1706-dlb` 引用一致，包含：
  - 4 个核心业务源码文件（与部署回执 `sources.sha256` 逐字节一致）；
  - `doc/worklog/v2506/plan/tpds-dlb/` 冻结计划与预审记录；
  - `doc/worklog/v2506/report/tpds-dlb/` 正式交付报告及已入 Git 的轻量入论文证据包（`doc/worklog/v2506/report/tpds-dlb/evidence/{patch,50w,500w,500w-nodump,pal-phd,user-waivers.json}`）。
- **本地工作区当前未提交项清单**：
  - `M .gitignore`：将 `results/`、`worklog/` 锚定为 `/results/`、`/worklog/`（避免误忽略 `doc/worklog/` 下正式计划与报告）；
  - `?? doc/worklog/v2506/endpoint/20261208-dlb-optimization-summary-report.md`（本批新报告）；
  - `?? doc/worklog/v2506/endpoint/20261208-dlb-optimization-handover-report.md`（本批新报告）；
  - `M doc/worklog/v2506/endpoint/20261207-memory-optimization-handover-report.md`（顺带修复第 44 行 `libreconstruct.so` 遗漏 1 位 `0` 的 63 位 SHA-256 笔误）；
  - `?? package/scripts/`、`?? todo.md`：本地无关杂项，切勿误提交。
- **新克隆复现边界提醒**：已入 Git 的 `doc/worklog/v2506/report/tpds-dlb/evidence/` 仅是轻量证据包；完整原始 Slurm 日志位于 `worklog/log/tpds-dlb/`，离线重放器（`parmetis_remap_replay.cpp`）、离线评测器（`eval_a060_offline.py`）、作业控制器（`jobctl.py`/`compare.py`）与部署脚本位于 `results/tpds-dlb-20261207/`——后两目录均被根 `.gitignore` 忽略，**新克隆仓库仅靠 Git 内轻量包无法直接重跑完整实验流水线**。
- **多集群同步状态**：据既有记录，仅 `bjm8:$D` 已发布 `V-1.13.2`；其余 3 个集群（`sgty`、`sgwz`、`bja9`）尚未执行同步（其实时线上版本**本地无法核实**），如需同步请遵循 `doc/worklog/v2506/endpoint/20261208-3clusters-sync-build-guide.md`。

---

## 2. 权威生产基线、哈希清单与一键回滚

### 2.1 固定路径与只读红线

| 角色 | 路径 | 权限与约束 |
|---|---|---|
| 本地主开发仓库 | `/home/superxcx/code/OpenFoam/OF-1706/hyStrath_dlb` | 工作主树（`v1706-dlb` @ `026e62b6` `V-1.13.2`）；4 个 DLB 改动源码与回执 `sources.sha256` 一致；本地现存构建 `dsmcFoam+` 哈希为 `459df55e...` |
| 远端生产 `$D`（`bjm8`） | `/publicfs01/fs1-m8/home/m8s000774/users/xiao_chen_xiang/611/dsmcFoamPar/v1706/dlb-new` | **未经用户显式批准禁止直接改动**（实时状态本地无法核实） |
| 论文实测隔离工作树 | `/home/superxcx/code/OpenFoam/OF-1706/hyStrath_dlb/.worktrees/tpds-dlb` | detached `HEAD` @ `2e41f8a5`，含 4 个未提交改动（`M`，diff 匹配论文补丁 `ac1656b5...`，对应远端论文候选 `dsmcFoam+` `1d8fd91e...`）；属**脏工作树**，勿贸然覆盖或强删 |
| 远端只读算例模板（据 `jobctl.py`） | `$D/case/ltz-paper/dlb-new/ocm-moss3d/50wcell-1500wparticle-scale/template`<br>`$D/case/ltz-paper/dlb-new/ocm-moss3d/500wcell-1.5yiparticle-scale/template`<br>`$D/case/pal-phd-3.3.1-react/template/mpi16_omp4` | **只读，严禁修改**（远端实时内容本地无法核实） |
| 本地参考代码仓 | `/home/superxcx/code/DSMC/dsmcFoam++/hyStrath_xcx` | **永久只读，严禁修改** |
| 外部 OpenFOAM 基库 | `../OpenFOAM-v1706` | **未经明确授权严禁修改** |

### 2.2 线上生产 `$D` 二进制与源码权威校验清单（`tpds-dlb r2` / `V-1.13.2`，Job `6357631`）

- **权威部署回执**：`results/tpds-dlb-20261207/deploy-receipt.json`（永久入库副本：`doc/worklog/v2506/report/tpds-dlb/evidence/patch/deploy-receipt-bjm8-20261208.json`）
- **发布时点与机制**：`2026-12-08T17:01:31Z` · 节点 `m4cm0904.para.bscc` · `6357631|COMPLETED|0:0` · 机制为 `flock -xn 9` 互斥锁 + 逐文件 `mv -fT` 替换 + `trap` 失败自动回滚；发布补丁 `doc/worklog/v2506/report/tpds-dlb/evidence/patch/tpds-dlb-prod-defaultoff.patch`（SHA-256 `81aa86fd9e67050e3b620b6a3c706c3633e5059beae4b32d0aa48cc47a778068`）
- **发布时点完整性清单（位于 `$D/frozen/deploy-tpds-dlb-20261208-r2-sngFJX/`）**：
  - `published.sha256`：**6/6 OK**
  - `published-full.sha256`：**66/66 OK**
  - `sources.sha256`：**4/4 OK**
  - 计算节点发布后双模式冒烟：**`smoke[default-off] OK (acc_lines=0)`** & **`smoke[explicit-on] OK (acc_lines=1)`**
- **6 项生产二进制精确哈希（`platforms/linux64IccDPInt32Opt/`，均逐字符核对自部署回执，须与本地构建 `459df55e...`、论文候选 `1d8fd91e...` 区分）**：

| 产物 | SHA-256（64 位） | MD5（32 位） | 最后更新阶段 |
|---|---|---|---|
| `lib/libdsmcFoam+.so` | `c33e273a3d633cbddede22a2af7feaa319c85b51ace42a67ffbac767c3a346ed` | `b4fdb7d18b6e0d3ce7938e3dd60b4978` | **`tpds-dlb r2` (`V-1.13.2`)** |
| `bin/dsmcFoam+` | `39328fc2ccc01095a5da953c67714f8dba7df73a54196a65c5eddfae437755a0` | `59e5cd60fe4acf9344d9cb3fac548be3` | **`tpds-dlb r2` (`V-1.13.2`)** |
| `bin/dsmcInitialise+` | `abd79f84a5ff339e08ddf9f3ca6ef6b5091fa9fdd91db5ef0f7b2740c756b746` | `5ad82a04587d29dd450c36fc2828e664` | **`tpds-dlb r2` (`V-1.13.2`)** |
| `lib/liblagrangian+.so` | `488f2e3060b8b709b2f10595e8a5378ac8104c9e39cd4f1c2c4cc19e19a3e255` | `f3f7a09bbf1de1eee29fe75ab0dd6b9b` | Sec32 / Sec33（未变） |
| `lib/libreconstruct.so` | `79232ec8166247600649a47bbefdace3dd06b710d0e07b4faa7211f75e293628` | `ab7759360c4714ba64200489653102e0` | Sec33 r3（未变） |
| `bin/reconstructPar` | `cc8d7d2e43a9c1d90e4594a2becc970ad51081554a443f06df928ec5746bd706` | `ddebed049829eeb14ea10dc28922b282` | Sec33 r3（未变） |

- **4 项已发布源码精确 SHA-256（本地主树与回执 `sources.sha256` 逐字节一致）**：
  - `src/lagrangian/dsmc/clouds/dsmcCloud.C`：`aa7bf6672eea67eccd442d218f3a1fce3a5dfbec8bbc3b1a416a6b66c1c68b71`
  - `src/lagrangian/dsmc/macroscopicProperties/derived/combined/dsmcVolFields/dsmcVolFields.C`：`abc0fab54bf9f8cd15bf9f4925335ed1c96599709a2c52161d406521b404086e`
  - `src/lagrangian/dsmc/replicatedMesh/dsmcReplicatedMesh.H`：`bea7f3707e006dd867f8b2d10da84180632c694afe2fbc4d766a5e61ffd0f45a`
  - `src/lagrangian/dsmc/replicatedMesh/dsmcReplicatedMesh.C`：`c7e663f01024ddd37d86b48cbb2fa479bf37f8003e18484faa3ebc89a34fa422`

### 2.3 一键回滚与成功生产基线链

如线上发现回退需求，**须先登录 `bjm8` 核对 `$D` 路径、当前线上版本哈希并获得用户明确授权**，随后执行冻结目录的一键回滚脚本（已通过 2 次幂等 `--self-test`；**严禁删除任何 `$D/frozen/deploy-*` 目录**；以下历史目录实时现存状态**本地无法核实**）：
```bash
# 先在 bjm8 确认当前 $D 指向并可加 --self-test 预演，再回滚至 Sec36 r2
bash $D/frozen/deploy-tpds-dlb-20261208-r2-sngFJX/scripts/rollback-deploy.sh
```
**成功生产基线链**（按时间倒序，据既有部署回执）：
1. **`deploy-tpds-dlb-20261208-r2-sngFJX`（当前基线 `V-1.13.2`，Job `6357631`：基线解耦 + 双账本全链成本 + `AcceptCheck` 默认关闭）**
2. `deploy-sec36-20261207-sKIR5R`（T4a + T5a-lite）
3. `deploy-sec35-20261207-EXQETu`（2A 初始 METIS 仅 r0 建图 + 2B 144 B 槽 + `noTimeCounter` 修复）
4. `deploy-sec34-20261207-jtSkEx`（P1 owned 输出 + P2 152 B + P3 4a/4c/4d）
5. `deploy-sec33-20261206-MWn22S`（流式粒子写出 + 单分区构网 + 写后 trim）
6. `deploy-sec32-20261206-9b482E`（32A/32B + 32C 节点共享 `cellFaces` CSR）
7. `deploy-unifymove-20261205-sCc58C`（31A 统一 move/occupancy 视图）
8. `deploy-cumprune-20261205-ltMTB3`（29A `dsmcVolFields` 60/83 累计数组裁剪）

> **另记失败并自动回滚记录**：`deploy-tpds-dlb-20261208-bNi5RD`（`r1`，Job `6357100`）因 50w 模板无 `0/` 目录在末尾冒烟阶段触发 `trap` 自动执行 `rollback-deploy.sh --in-batch`，经独立核验确认 `$D` 100% 无损恢复至 `Sec36 r2`。

---

## 3. 生产常用 DLB 与迁移开关手册（源码核对版）

> 以下全部开关名、默认值与条件逻辑均逐行核对自当前 `V-1.13.2` 源码（主要位于 `src/lagrangian/dsmc/replicatedMesh/dsmcReplicatedMesh.C`，以及 `src/lagrangian/dsmc/clouds/dsmcCloud.C`）。

### 3.1 生产常用 DLB 与迁移开关清单

| 类别 | 精确开关名 | 源码默认值 | 真实逻辑与运维说明 |
|---|---|---|---|
| **复制网格总入口** | `replicatedMesh` | `false`（`dsmcCloud.C:5547`） | **启用复制网格的必要入口**；未激活或 MPI rank `< 2` 时 DLB 直接返回（`R:5718`） |
| **自动 DLB 与触发** | `replicatedMeshAutoDLB` | `false` | 自动 DLB 总开关 |
| **自动 DLB 与触发** | `replicatedMeshDLBImbalanceThreshold` | `1.15` | 负载不均衡度（`max/min`）触发阈值（典型生产 `1.15–1.50`） |
| **自动 DLB 与触发** | `replicatedMeshDLBTriggerMode` | `"cumulative"` | 源码仅特判 `"legacyWindow"`，其余字符串（含 `"sar"`）均静默走累计分支（`R:2812,6022`） |
| **自动 DLB 与触发** | `replicatedMeshSARSteps` | `10`（下限 `1`） | 两个触发模式共同使用的评估步间隔（`R:2809–2810`） |
| **自动 DLB 与触发** | `replicatedMeshDLBSteps` | `50`（下限 `10`） | 约束累计阈值触发的窗口步数（`R:2806–2807`） |
| **自动 DLB 与触发** | `replicatedMeshDLBMinGapSteps` | `0` | 两次自动换主的最小步距 |
| **自动 DLB 与触发** | `replicatedMeshDLBMinRemainingSteps` | `0` | 距结束步数不足该值时不触发（**对 `ForceSteps` 同样生效**，`R:6169–6205`） |
| **自动 DLB 与触发** | `replicatedMeshDLBTriggerWallTime` | `false` | `true` 时度量前一步净墙时 `max(lastStepWallTime_ - lastStepWait_, 0)`；默认 `false` 度量 `Δevolve - Δmigration`（`R:5894–5915`） |
| **自动 DLB 与触发** | `replicatedMeshDLBParticleGate` | `true` | 自然触发粒子数不均衡硬门控，未过门则跳过全局检查；须按算例决定开/关 |
| **自动 DLB 与触发** | `replicatedMeshDLBParticleGateThreshold` | 同 `ImbalanceThreshold` | 粒子门控独立阈值 |
| **自动 DLB 与触发** | `replicatedMeshDLBCheckCollective` | `"allgather"` | 极值收集通信模式（`"allgather"` 或 `"allreduce"`） |
| **自动 DLB 与触发** | `replicatedMeshDLBForceSteps` | `()`（空） | **非空时取代自然触发**（`R:5999`）；仍受 `currentStep >= 30`（`R:5928`）与 `MinRemainingSteps` 限制；自然触发实验须置为空 `( )` |
| **分区与重映射** | `replicatedMeshDLBUbvec` | `1.01` | ParMETIS 容差；推荐 `1.01` |
| **分区与重映射** | `replicatedMeshDLBHybridThreshold` | `1.6` | 失衡超该值时切 `PartKway`；设 `1e9` 强制纯 `AdaptiveRepart` 防空格子倾倒 |
| **分区与重映射** | `replicatedMeshDLBItr` | `100.0` | ParMETIS 迁移-边割权衡因子 `itr` |
| **分区与重映射** | `replicatedMeshDLBVsizeExp` | `0.5` | 顶点迁移体积指数（注：`nProcs == 2` 路径直接使用粒子数，`R:4177–4189`） |
| **分区与重映射** | `replicatedMeshDLBCellWeight` | `0` | 空 cell 基权 `k`（`w = k + N^α`）；需防空格子倾倒时按本算例扫参选定（1200w 为 `15`，`pal-phd` 已测最低为 `5`） |
| **分区与重映射** | `replicatedMeshDLBAlpha` | `1.0` | 粒子数权重指数 |
| **分区与重映射** | `replicatedMeshDLBWeightSumLimit` | `1.0e9` | 32-bit `idx_t` 总权重防溢出缩放上限 |
| **分区与重映射** | `replicatedMeshDLBRemap` | `false` | 生产强烈建议设为 `true`（3 个采样事件实证 100% 恢复 `ParallelReMapGraph` 错位前迁移规模） |
| **分区与重映射** | `replicatedMeshDLBRemapMode` | `"greedyOverlap"` | 当前源码仅实现 `"greedyOverlap"`；传入其他值告警后保留 ParMETIS 原标签（`R:4765–5042`） |
| **分区与重映射** | `replicatedMeshDLBRemapParticleWeight` | `1.0` | `greedyOverlap` 重叠矩阵粒子加权系数（源码默认 `1.0`；历史 1200w 样本实测与 `0` 同解） |
| **徒劳退避** | `replicatedMeshDLBBackOff` | `false` | 连续徒劳达 `FutileRuns` 后装入固定 `SkipChecks` 次跳过窗；失衡超 `ImbalanceThreshold × Escalate` 安全阀提前放行；窗尽后下次自然触发作恢复探针（`R:6227–6254`） |
| **徒劳退避参数** | `replicatedMeshDLBBackOffChangedRatio` / `replicatedMeshDLBBackOffTol` / `replicatedMeshDLBBackOffFutileRuns` / `replicatedMeshDLBBackOffSkipChecks` / `replicatedMeshDLBBackOffEscalate` | `1e-3` / `0.05` / `2` / `6` / `1.5` | 依次为：低换主比例门槛 / 改善容差 / 连续徒劳次数 / 固定跳过检查次数 / 安全阀失衡倍率 |
| **提案接受门（`V-1.13.2` 默认关）** | **`replicatedMeshDLBAcceptCheck`** | **`false`**（`R:2375,3962,6511` 3 处均已翻回 `false`） | 三通道+按 cell 实测残差传递预测门（`a·N + b·β·ΣN² + c·C + resid`）；**演化流切勿默认开启**（`pal-phd` `P-both` 4/4 组连续拒批致 `+23.58%` 饥饿）；仅经当前版本单变量 A/B 验证后按需开启 |
| **双账本成本（`V-1.13.2`）** | **`replicatedMeshDLBAcceptIncludeFullCost`** | **`true`**（`R:2372`） | 纳入 `collState`/`postOcc`/`postCompact`/`accMig` 四项后置开销；**仅当 `stepTrace_ \|\| diagCosts_ \|\| (includeFullCost_ && acceptCheck)` 成立时采集事件账本**，门内有完成样本时才采用历史边际成本（`R:2370–2375,5125–5126`） |
| **接受门参数** | `replicatedMeshDLBAcceptCoeffA` / `replicatedMeshDLBAcceptCoeffB` / `replicatedMeshDLBAcceptCoeffC` / `replicatedMeshDLBAcceptEpsRel` / `replicatedMeshDLBAcceptMaxMigFrac` / `replicatedMeshDLBAcceptMaxMigPartFrac` / `replicatedMeshDLBAcceptPaybackFactor` | `31.6` / `124.0` / `34.0` / `0.01` / `0.3` / `0.15` / `1.0` | 仅显式开启 `AcceptCheck true` 时生效（注：放宽迁移比例不能修复负预测收益拒批，`R:5139–5152`） |
| **迁移与热路径** | `replicatedMeshMigrateInterval` | `1` | 粒子常规迁移步间隔（生产固定 `1`，**勿与 DLB 评估步混为一谈**） |
| **迁移与热路径** | `replicatedMeshMigTakeOrdered` / `replicatedMeshMigReuseBuffers` | `true` / `true` | DLB 编年 §36 零拷贝有序表接管 + 持久迁移缓冲复用 |
| **迁移与热路径** | `replicatedMeshMigBufCapMB` | `1024.0` | 迁移持久缓冲的**逐缓冲**容量上限（MiB，超限 `clearStorage()`，`R:9453–9467`） |
| **迁移与热路径** | `replicatedMeshCollisionStateMigrate` | `true` | 换主时随单元迁移碰撞态（`sigmaTcRMax` 及 `collisionSelectionRemainder_`，`R:11363`） |
| **迁移与热路径** | `replicatedMeshDLBMigrationBatchMB` | `256` | flat DLB 迁移（需 `FlatTransfer` 路径）**每目的 rank、每轮**的 MiB 批大小上限（`R:2737–2752,8704–8715`） |
| **批间压缩** | `dsmcParcelArenaCompactBetweenBatches` | `false`（`dsmcCloud.C:5280`） | DLB 分批迁移批间提前压缩 arena 空块；紧内存时可配 `MigrationBatchMB 64` 压平 DLB 峰 |
| **实验/历史开关** | `replicatedMeshDLBWorkFeedbackK` / `replicatedMeshDLBTrendMode` / `replicatedMeshDLBCellCostMode` / `replicatedMeshDLBSmoothWeight` / `replicatedMeshDLBAdaptiveAlpha` | `false` / `"off"` / `"off"` / `false` / `false` | 历史探索或观测开关，生产保持默认关闭；注：`TrendMode=rankK` 强依赖 `TriggerWallTime=true`，否则自动回退 `"off"`（`R:2505–2509`） |
| **换主诊断与轨迹** | `replicatedMeshDLBSkipPostDiag` | `false` | **重要**：源码 `needPostDiag = dlbProfile \|\| adaptiveAlpha_ \|\| !skipPostDiag`（`R:6506–6525`）；**clean 计时须显式设 `true`** 才跳过换主后诊断与集合通信（即使 `needPostDiag=0`，`AcceptCheck`、有效 `workFeedbackK` 或 `observe` 仍会单独设 `needWorkBaseline=1`） |
| **诊断与转储** | `replicatedMeshDLBProfile` / `replicatedMeshDLBStepTrace` / `replicatedMeshDLBParMetisDump` / `replicatedMeshDLBParMetisDumpMaxEvents` / `replicatedMeshDLBParMetisDumpDir` | `false` / `false` / `false` / `8` / `"parmetisInput"` | 详细日志、步末轨迹与 ParMETIS 原始入参转储（clean 基准测试务必全关） |

### 3.2 推荐生产 `controlDict` 覆盖片段（待按目标算例验证）

> **使用前提**：以下为叠入具体算例 `system/controlDict` 的覆盖片段，必须以 **MPI rank `>= 2`** 且**不加 `-parallel`、不做 `decomposePar`** 的方式启动。若需完整复现 `pal-phd` `P-bo` 实测（采用 `legacyWindow`、`SARSteps=50`、`ParticleGate=false`、`MinRemainingSteps=50`），请直接参考归档实跑字典 `worklog/log/tpds-dlb/j5b-pal-clean-p1-r1/evidence/archive/P-bo-clean-1/controlDict`。

#### 片段 A：通用演化流与 clean 基准生产起点（`V-1.13.2` 推荐起点，需按算例确认 `CellWeight`/`ParticleGate`/触发模式）
```cpp
// === 1. 复制网格入口与生产输出边界（AGENTS.md 默认生产口径）===
replicatedMesh                        true;       // 必填，缺省为 false
replicatedMeshMigrateInterval         1;
replicatedMeshWriteMode               processor;
writeControl                          runTime;
writeInterval                         1.e-3;      // 纯计时闭写盘实验可按需调大

// === 2. 自动 DLB、重映射与退避 ===
replicatedMeshAutoDLB                 true;
replicatedMeshDLBForceSteps           ( );        // 自然触发实验务必清空
replicatedMeshDLBTriggerMode          cumulative; // 或按算例显式选 legacyWindow
replicatedMeshSARSteps                10;         // 评估步间隔（下限 1）
replicatedMeshDLBSteps                50;         // 累计阈值触发步数（下限 10）
replicatedMeshDLBMinGapSteps          50;
replicatedMeshDLBMinRemainingSteps    50;
replicatedMeshDLBImbalanceThreshold   1.15;       // 或按算例设 1.25–1.50
replicatedMeshDLBTriggerWallTime      false;      // 须按算例明确选择墙时/默认指标
replicatedMeshDLBParticleGate         true;       // 须按算例明确开/关（pal-phd P-bo 实跑为 false）
replicatedMeshDLBRemap                true;       // 强烈建议开（仅实现 greedyOverlap）
replicatedMeshDLBHybridThreshold      1e9;        // 强制纯 AdaptiveRepart
replicatedMeshDLBUbvec                1.01;
replicatedMeshDLBCellWeight           0;          // 需防空格子倾倒时按本算例验证后设置（如 5 或 15）
replicatedMeshDLBBackOff              true;

// === 3. 接受门与成本记账（V-1.13.2 默认关闭，不采集事件账本）===
replicatedMeshDLBAcceptCheck          false;
replicatedMeshDLBAcceptIncludeFullCost true;

// === 4. clean 计时与无诊断开销设置（须补 SkipPostDiag=true）===
replicatedMeshDLBSkipPostDiag         true;
replicatedMeshDLBAdaptiveAlpha        false;
replicatedMeshDLBProfile              false;
replicatedMeshDLBStepTrace            false;
replicatedMeshDLBParMetisDump         false;
fastRng                               true;
profileSummary                        true;
profileDetail                         false;
// 干净计时务必全局导出（全 rank 一致）: export NOMEMPROF=1
```

#### 片段 B：高迁移算例显式启用 `AcceptCheck` 评估覆盖（**待在当前 `V-1.13.2` 版本单变量复验**）
在确认同一算例基础配置后，**替换**片段 A 中同名键（**做 A/B 归因时必须固定 `CellWeight`、触发模式、输出、诊断与 `BackOff`，仅切换 `AcceptCheck` 单变量**）：
```cpp
replicatedMeshDLBAcceptCheck          true;       // 替换片段 A 中同名键；自动激活事件账本采集与基线解耦
replicatedMeshDLBAcceptMaxMigPartFrac 0.15;       // 历史预算受限案例曾调至 0.40（dlb_further_opt §39）；不能修复负预测收益拒批
```

---

## 4. 运维红线与已知边界（必读避坑）

1. **严禁在 `replicatedMesh` 运行命令中加 `-parallel`**：也不得执行 `decomposePar`（仅标准对照 `mpi8origin` 使用 `decomposePar` + `-parallel`）。运行前务必核验 `which dsmcFoam+`、`which dsmcInitialise+`、`which mpirun` 来源（禁止混用系统 MPI）及日志中的实际 `MPI ranks` 与 `OpenMP max threads`。
2. **严禁混淆 `replicatedMeshMigrateInterval` 与 DLB 评估/触发步数**：`replicatedMeshMigrateInterval` 固定为 `1`；DLB 评估周期由 `replicatedMeshSARSteps` 控制、累计阈值由 `replicatedMeshDLBSteps` 约束。
3. **强制 DLB 步号硬约束（已核对当前行号）**：`src/lagrangian/dsmc/replicatedMesh/dsmcReplicatedMesh.C:5928` 在检查 `replicatedMeshDLBForceSteps` 前有硬判断 `if (currentStep < 30) return;`，且强制步同样受 `replicatedMeshDLBMinRemainingSteps` 限制；非空 `ForceSteps` 会取代自然触发分支。
4. **不要对演化流盲开 `replicatedMeshDLBAcceptCheck true`**：`pal-phd` 3,000 步 `P-both`（组合开启 `AcceptCheck + BackOff`）相对 `P-off` 退化 `+23.58%`、50w `G3/G4` 亦出现保守误拒；启用前必须在当前版本做同节点单变量 A/B。
5. **clean 计时必须同时关闭换主后诊断**：仅关 `DLBProfile`/`StepTrace`/`ParMetisDump` 不足以消除诊断集合通信，必须同步设置 `replicatedMeshDLBSkipPostDiag true` 与 `replicatedMeshDLBAdaptiveAlpha false`；并确保所有 MPI rank 一致导出 `export NOMEMPROF=1`（严禁仅对单个 rank 设置）。
6. **arena 自旋锁并发红线（`dlb_further_opt` §36.3）**：per-thread 64 槽弹仓的加速依赖极短自旋锁临界区，严禁在锁内加入计数、日志或复杂逻辑（历史曾导致 unpack 回归 `×5.3`）。
7. **通用内存/输出/ABI 运维边界（沿用自 `Sec36` 交接规范）**：
   - `sizeof(dsmcParcel) == 144 B`（`Sec35 2B`）改动后，任何触及 `dsmcParcel.H` 的修改须全量重编 `libdsmcFoam+.so`、`dsmcFoam+`、`dsmcInitialise+` 及直接包含该头文件的工具；
   - `Sec33 r3` 续算依赖 `uniform/dsmcProcessorMeshInstance` 声明恢复分区子网，勿手工覆写 `constant/polyMesh`；
   - `bjm8` Slurm 日志关键字扫描需注意 OpenFOAM 启动横幅自带 `FOAM_SIGFPE`，避免正则误报。
8. **离线重放 ABI 绑定与论文“无法验证”红线**：`parmetis_remap_replay` 必须与目标集群当前 `dsmcFoam+` 链接同一 `libparmetis.so`（`bjm8` 上为 `idx32/real64`，SHA-256 `c46112f2...`）；论文写作严禁越界主张 5 项“无法验证”项（`P-bo` 独立徒劳闭环、**`P-both` 正反馈因果**及相对 `P-acc-only` 净调用降幅、`P-bo vs P-off` 统计等效性、500w 250 步 clean 主动门控提速、500w/`pal-phd` 全局碰撞误差）。

---

## 5. 工作区清理记录与剩余可选清理

### 5.1 本次工作区整理记录（2026-12-08）
- **`.gitignore` 路径锚定修改（已改未提交）**：将 `results/`、`worklog/` 修正为 `/results/`、`/worklog/`，恢复 Git 对 `doc/worklog/v2506/` 下正式计划、报告及轻量证据包的追踪。
- **临时冒烟目录清理核验**：以下 3 个 2026 年 6 月临时目录在当前工作树中已确认不存在（历史清理前占用约 `~2.7 GiB` 及用户当轮删除确认见该轮对话记录，纯仓库本地事后无法独立复核历史体积）：
  - `doc/worklog/v2506/detail_mix/todolist_two_opts_20260625_231600`
  - `doc/worklog/v2506/detail_mix/processor_write_field_filter_smoke_20260622`
  - `doc/worklog/v2506/detail_mix/processor_write_full_20260621`

### 5.2 留待用户自主决定的可选收尾项（未擅自执行）
1. **提交当前待提交变更**：将 `M .gitignore`、`M doc/worklog/v2506/endpoint/20261207-memory-optimization-handover-report.md` 及本批两份 `endpoint` DLB 报告一并提交并推送（避开 `package/scripts/` 和 `todo.md`）。
2. **审慎处理脏隔离工作树 `.worktrees/tpds-dlb`**：该目录目前存在 4 个未提交改动（`M`，普通 `git worktree remove` 会拒绝）。移除前请先确认其 diff 已由 `doc/worklog/v2506/report/tpds-dlb/evidence/patch/tpds-dlb-vs-prod.patch`（`ac1656b5...`）完整备份且无其他待留文件，再显式使用 `git worktree remove --force .worktrees/tpds-dlb`。
3. **按需同步其余 3 个计算集群（`sgty` / `sgwz` / `bja9`）**：按 `doc/worklog/v2506/endpoint/20261208-3clusters-sync-build-guide.md` 执行 `doc/scripts/sync-build-3clusters.sh`；**注意**该指南第 58 行 `-help` 冒烟仅覆盖动态库加载与启动，各集群须分别记录实际构建产物哈希并按需补充最小计算节点冒烟。
4. **本地与远端原始大日志保留**：本地 `results/tpds-dlb-20261207/` 与 `worklog/log/tpds-dlb/` 含全部工具、部署脚本与 13 个作业原始日志，请保留备查；远端 `$D/frozen/` 下**严禁触碰任何 `deploy-*` 回滚冻结目录**。

---

## 6. 下一阶段高 ROI 推进路线图

建议遵循**“先闭环 TPDS 论文硬缺口，再按需立项深水区工程优化”**的顺序推进：

| 优先级 | 方向 | 类别 | 核心目标与预期收益 | 成本、风险与边界说明 |
|---|---|---|---|---|
| **P0（立即推进）** | **TPDS 稿件 `v0 → v1` 改写与证据对齐** | 论文收口 | 将 `memory_opt` §24–§36 内存闭环（5000w 写盘峰 `747.83→359.02 GiB`）与 `tpds-dlb` T1/T2 成果写入 `TPDS_manuscript_draft_v0_20260923.md`，严守 5 项“无法验证”边界 | 低成本、零集群机时；底稿数据已齐备 |
| **P1（论文硬缺口）** | **冻结版 `V-1.13.2` 补齐外部基线与扩展曲线** | 论文实验 | 在统一冻结生产二进制上补齐：① 同硬件**上游原版 `dsmcFoam+`** 与**标准 decomposed MPI** 两类外部基线；② 强/弱扩展曲线；③ 复制内存边界拟合图；④ 实际 rank 数下 `Alltoall/NBX` 对比；⑤ 物理误差定量表（以及按需核验 13M 原始日志与 `migrateInterval` 10 vs 1 复测） | 中等集群机时；须先冻结实验计划与预算再提交。注：`2r×96t` 拓扑与新版 5000w 作业属本轮排除项（历史 `Sec36` 5000w 实测可按口径引用） |
| **P2（多集群运维）** | **同步 `V-1.13.2` 至 `sgty` / `sgwz` / `bja9`** | 生产运维 | 统一四集群生产版本，消除旧版 `AcceptCheck` 默认开启与 `SkipPostDiag` 静默失效隐患 | 低；按各平台记录构建哈希并注意 `-help` 冒烟仅覆盖加载启动 |
| **P3（论文后 / 待验证假设）** | **T3：修通 `cellCostQ_` 清窗/切片与多 rank `weighted` 入口 → 单元块级实测成本 DLB** | 纯本仓中改 | 验证自动实测成本**分区权重**能否兑现 §45.16 单次干预全局最大 rank work `253.07→112.76` 的潜力（注意区分分区权重设计与接受门判据；收益待集群 3+3 同节点 A/B 实测，不预填无依据区间） | 中（3–5 天，改动跨 4 文件；当前多 rank `weighted` 模式会主动报错拦截，`R:2539–2549`） |
| **P4（按需 / 高 `P` 或节点内）** | **T6（高 MPI rank 数通信与 `Allgather` 拆解）与 T7（`unifymove` 后线程尾差摸底）** | 性能深水区 | T6 面向高 MPI rank 数（独立记录 `P` 与每 rank 线程数，以 `P = 256–400` 等作候选测点）；T7 先低成本摸底 `unifymove` 后真实线程尾差再决定是否改造原生块调度 | T6 中–高；T7 摸底成本低，仅实测尾差显著时立项 |

---

## 7. 权威文档与证据索引

| 主题 | 文档 / 证据路径 | 备注 |
|---|---|---|
| 本轮 `tpds-dlb` 冻结计划（`v4-frozen`）与预审 | `doc/worklog/v2506/plan/tpds-dlb/20261207-t1-t2-lightweight-validation-plan.md` · `doc/worklog/v2506/plan/tpds-dlb/20261207-astra-prereview.md` | 已入 Git |
| 本轮 `tpds-dlb` 正式交付报告 | `doc/worklog/v2506/report/tpds-dlb/20261208-t1-t2-lightweight-validation-report.md` | 已入 Git（论文数据完整，个别旧段落留有提交前版本注记） |
| 本轮 `tpds-dlb` 轻量入论文证据包 | `doc/worklog/v2506/report/tpds-dlb/evidence/{patch,50w,500w,500w-nodump,pal-phd,user-waivers.json}` | 已入 Git（仅轻量包，不含工具与完整原始日志） |
| `bjm8:$D` 发布回执（Job `6357631`）与两份补丁 | `doc/worklog/v2506/report/tpds-dlb/evidence/patch/deploy-receipt-bjm8-20261208.json`<br>`doc/worklog/v2506/report/tpds-dlb/evidence/patch/tpds-dlb-prod-defaultoff.patch`<br>`doc/worklog/v2506/report/tpds-dlb/evidence/patch/tpds-dlb-vs-prod.patch` | 已入 Git |
| 本轮完整原始 Slurm 日志与离线/部署工具 | `worklog/log/tpds-dlb/` · `results/tpds-dlb-20261207/` | **位于根 `.gitignore` 忽略目录，仅本地留存** |
| 历史 DLB 结构化总结与编年总账本（§0–§47） | `doc/worklog/v2506/todo/dlb_optimization_report.md` · `doc/worklog/v2506/todo/dlb_further_opt.md` | 已入 Git |
| 历史文献分析、offload 证伪与权重调研 | `doc/worklog/v2506/todo/dlb_from_tpds.md` · `doc/worklog/v2506/todo/dlb_offload.md` · `doc/worklog/v2506/todo/dlb_weighted_partition_survey_20260926.md` | 已入 Git |
| 配套大规模内存优化双报告（截至 `Sec36 r2`） | `doc/worklog/v2506/endpoint/20261207-memory-optimization-summary-report.md` · `doc/worklog/v2506/endpoint/20261207-memory-optimization-handover-report.md` | 已入 Git（已顺带修齐 `libreconstruct.so` 64 位 SHA-256） |
| 论文创新性核查与性能对标口径 | `paper/review/analysis/02_创新性核查.md` · `paper/review/analysis/03_性能对比与对标口径.md` | 论文数据已更新；`03` 第 82 行等局部留有部署前历史版本注记 |
| 多集群同步构建指南与仓库总规范 | `doc/worklog/v2506/endpoint/20261208-3clusters-sync-build-guide.md` · `AGENTS.md` | 已入 Git |
