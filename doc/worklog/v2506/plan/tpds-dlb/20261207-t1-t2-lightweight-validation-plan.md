# TPDS 收口专项（`tpds-dlb`）计划：T1 ParMETIS 重映射离线重放 + T2 两级门控修复与 A060 对照（仅 50w / 500w）

- **plan 版本**：`v4-frozen`（2026-12-08；经用户决策卡 `dc-20261208-tpds-dlb-pal-v4` 正式冻结：采用 **3,000 步 + 4 个并发单节点短作业** [`j5a-pal-trace` + `j5b/c/d-pal-clean-p{1,2,3}`，总预算槽位 `9 → 13`] 补测 `pal-phd` 长稳态 `back-off`，并同步闭合 Sol 二轮复审 2 处测试脚本防御项，0 业务源码改动）
- **风险档位**：**高风险**（触及并行 DLB 判定/成本计时链路与超算 `bjm8` 实测），完整走 `/cogpt` 流程（隔离 worktree + Astra 实施与编译冒烟 + Sol 独立 `--test` 验收 + Sol 本地只读 `--review` 终审）。
- **专题目录（用户已拍板 `tpds-dlb`）**：
  - 计划：`doc/worklog/v2506/plan/tpds-dlb/20261207-t1-t2-lightweight-validation-plan.md`
  - 预审产物：`doc/worklog/v2506/plan/tpds-dlb/20261207-astra-prereview.md`（日志审计 `20261207-235649-2867332-explore-astra.log` PASS，0 SSH / 0 Slurm / 0 非零退出）
  - 报告：`doc/worklog/v2506/report/tpds-dlb/20261207-t1-t2-lightweight-validation-report.md`
  - 原始证据：`worklog/log/tpds-dlb/<run-id>/`（不入 git；进论文的轻量汇总表与 `manifest.json` 同步归档至 `doc/worklog/v2506/report/tpds-dlb/evidence/`）
  - 补丁、重放源码与单入口运行管道：`results/tpds-dlb-20261207/`
- **隔离工作区（待最终拍板开工后再创建）**：`.worktrees/tpds-dlb`（显式基于源码基线 `2e41f8a5` 创建，同时记录当前主树 `HEAD = 5061b9f7`——二者仅差两份 endpoint 文档，源码 0 差异；`.worktrees/` 已在 `.git/info/exclude`）
- **基线与硬红线**：
  - 本地主仓库：`/home/superxcx/code/OpenFoam/OF-1706/hyStrath_dlb`（主树 `v1706-dlb` @ `5061b9f7`；源码基线 `2e41f8a5` 与 `bjm8:$D` `Sec36 r2` 逐字节一致）
  - 远端超算：`bjm8`
  - 生产目录（**全程只读对照，严禁直接修改或覆盖**）：`$D = /publicfs01/fs1-m8/home/m8s000774/users/xiao_chen_xiang/611/dsmcFoamPar/v1706/dlb-new`
  - 允许写入远端工作区：`$D/frozen/tpds-dlb-20261207/`（隔离构建、重放驱动编译与 50w/500w 临时算例；**严禁触碰 `$D/frozen/deploy-*` 与只读模板 `50wcell-1500wparticle-scale/template`、`500wcell-1.5yiparticle-scale/template`**）
  - 永久只读禁改仓库：`/home/superxcx/code/DSMC/dsmcFoam++/hyStrath_xcx`、`../OpenFOAM-v1706`
  - 禁做项：严禁擅自 `git commit` / `git push`；严禁在 `replicatedMesh` 运行中加 `-parallel` 或执行 `decomposePar`；**严禁提交任何 5000w 作业**。

---

## 运行补充约束（按实测追加，标明生效起点）

- （自 `run-01` 起生效，**M0 环境防串版修正**）`doc/scripts/env.sh` 写死主树路径，`build-dsmcFoam.sh` 仅在子 shell 设置构建目录；因此所有候选编译与运行必须通过 `results/tpds-dlb-20261207/` 下的包装脚本在 `source doc/scripts/env.sh` 后**显式重设候选 `FOAM_USER_APPBIN`/`FOAM_USER_LIBBIN`/`PATH`/`LD_LIBRARY_PATH`**，并对 `dsmcFoam+`、`dsmcInitialise+`、`mpirun` 及 `ldd` 加载的 `libdsmcFoam+.so` / `libparmetis.so` / MPI 库做 `realpath` 与 SHA-256 核对，严防“编译候选版却误跑主树二进制”。
- （自 `run-01` 起生效）`dsmcReplicatedMesh.C:5772` 硬编码 `if (currentStep < 30) return;`（早于 `replicatedMeshDLBForceSteps` 与自动触发判定），且非空 `replicatedMeshDLBForceSteps` 会替代自动触发（`R:5843-5866`）；因此 `V1` 确定性验证可用强制事件（步号 `>= 30`），而 `G0–G4` 门控消融**必须清空 force 列表、仅用自然触发事件**。
- （自 `run-01` 起生效）干净性能计时臂必须全 rank 一致导出 `export NOMEMPROF=1`，保留 `profileSummary true`，关闭 `profileDetail`、`replicatedMeshDLBProfile`、`replicatedMeshDLBParMetisDump`、`replicatedMeshDLBStepTrace` 及各类 verify 开关；`StepTrace` 采样与 `clean` 3 次计时严格分离，不混用同一运行。
- （自 `run-01` 起生效）`bjm8` 登录节点仅做同步与提交作业，编译与求解一律在计算节点执行；同时排队作业数不超过 `~6` 个。
- （自 `run-02` 起生效，源自 `j1-build-50w-r1` Job `6328198` 实测）`bjm8` 生产链接的 `libparmetis.so`（`/publicfs01/fs1-m8/home/m8s000774/users/xiao_chen_xiang/software/parmetis/parmetis-install/lib64/libparmetis.so`，SHA-256 `c46112f2d131ea541b48b7203a525991767119981b4cee6ad943e59e92152f4f`）头文件宽度为 **`IDXTYPEWIDTH=32, REALTYPEWIDTH=64`**（与本地 WSL 的 `32/32` 不同）；因此重放器与校验脚本须严格锁死 `IDXTYPEWIDTH == 32`（匹配 `R:3683-3689` `MPI_INT`），同时兼容 `REALTYPEWIDTH ∈ {32, 64}`（`C-iso` PLT 截取的 `graph_t` 字段布局须按 `real_t` 宽度精确对齐并在运行期自检）。
- （自 `run-03` 起生效，经用户决策卡 `dc-20261208-tpds-dlb-budget-r2` 批准）因前 2 个作业（`6328198`、`6334517`）均在 <3 分钟内快速退出且已完成 `bjm8` 候选求解器与 `idx32/real64` 重放器构建，总作业预算上限由 `4` 放宽至 **`5`**，后续依次执行 `j12-50w-all-r2`、`j3-500w-t1-trace`、`j4-500w-clean`（仍为 0 个 5000w 作业），并仅允许对已确认为非零退出的失败 suite 换新 `run_id` 重试。
- （自 `run-04` 起生效，经用户决策卡 `dc-20261208-tpds-dlb-500w-plan` 批准，见 `worklog/log/tpds-dlb/user-waivers.json`）50w `j12-50w-all-r2`（`Job 6338435`）26/26 求解器臂全绿，按实测结案不重跑；500w 收紧为 **250 步**（覆盖第 1/2 次自然触发与 T1 重放）并拆为 **6 个并发 2-node 短作业**（`j3a-500w-g0-trace`、`j3b-500w-g1-t1`、`j3c-500w-g4-trace`、`j4a-500w-clean-p1`、`j4b-500w-clean-p2`、`j4c-500w-clean-p3`，遵守 `bjm8` 同账号同时排队 ≤6 纪律），总预算槽位由 `5` 放宽至 **`9`**，且 500w 作业前置门禁认可 `j12-50w-all-r2` 已核验的候选二进制与 `V1/T1` 结果（不再要求被协议放行的 `gate.json`）。

---

## 1. 背景与目标（紧扣 TPDS 论文缺口 C3(b) 与 C3(c)）

依据已同步 §24–§36 实测成果的 `paper/review/analysis/02_创新性核查.md` 与 `03_性能对比与对标口径.md`，本轮在 50w 与 500w 算例上闭环两项论文核心算法缺口：

1. **T1 → 支撑 C3(b)（ParMETIS 重映射机理拆解与指派/参数对比）**：
   - 定量评估当前连续 `vtxdist` 分布 vs 按 `cellOwner_` 对齐分布（端到端四臂 `A1/A2/B1/B2`），并按拍板结果可选追加**固定同一未重标号 proposal、仅切换基线（连续 `vtxdist` vs 真实 `cellOwner_`）** 的对照以严格剥离 `ParallelReMapGraph` 内部 remap 独自份额；
   - 离线加扫 `S1`（greedy-overlap vs Kuhn–Munkres，同时报保留权重与最大单 rank 收/发量）、`S2`（`itr` 敏感性，仅限真实 `AdaptiveRepart` 事件）与 `S3`（真实 `vsize` 代理，带 64-bit 溢出与 `edge_size_ratio` 检查）。
2. **T2 → 支撑 C3(c)（两级门控两处实锤缺陷修复 + 消融 + A060 离线最优基准）**：
   - 修复 `AcceptCheck` / `workFeedbackK` / `cellCostMode_=="observe"` 的 `wall/wait` 基线受 `needPostDiag` 耦合而静默清空的缺陷；
   - 修复全链 DLB 成本遗漏 4 项后置耗时的问题（严格分清 `AcceptCheck` 门内**接受后新增边际成本**与离线 A060/SAR/Zhai **整次事件关键路径成本**两套账本）；
   - 在 50w 与 500w 上完成受控门控消融（`G0–G4`）及 A060 / SAR / Zhai / 离线 DP 最优对标。

### 本期明确排除项
- **不做** 5000w 作业；
- **不做** 冻结版强/弱扩展曲线与上游/标准分解 MPI 外部基线；
- **不做** `2r×96t` 拓扑点评估；
- **不做** T3（`cellCostQ_` 计时权重重写）、T4b/T5a 全分片/T5b 稀疏 remap、T6/T7；
- **不直接部署生产 `$D`**（验收通过后是否合并/部署留待用户单独拍板）。

---

## 2. 技术方案与源码锚点（已吸收 Astra 预审全部实锤修正）

### 2.1 T1：ParMETIS 同库同事件重映射离线重放（50w + 500w）

#### （1）采样导出钩子（默认 `false`，零线上影响）
- **精准落点（修正 H-A）**：在 `dsmcReplicatedMesh.C` 的 `reassignByParMetisAdaptiveRepart` 中，**位于实际调用分支判定（`usePartKway`）、权重缩放之后，且 `ParMETIS_V3_AdaptiveRepart` / `ParMETIS_V3_PartKway`（`R:4410-4429`）原地改写入参之前**导出；若走 §45 干预分支绕过库，则标为非库事件不混入重放。
- **控制开关**：
  - `replicatedMeshDLBParMetisDump`（默认 `false`）
  - `replicatedMeshDLBParMetisDumpDir`（默认 `"parmetisInput"`）
  - `replicatedMeshDLBParMetisDumpMaxEvents`（默认 `8`）
- **完整头部与瞬时粒子语义（修正 H-A）**：
  - 完整写出 `doc/scripts/parmetis_replay/parmetis_replay.cpp`（`D:74-98`）`0x504D4831` 格式全部字段（含 `usePartKway`、`checkImbalance`、`options[4]`、`step`、`event`、`vtxdist`、`xadj`、`adjncy`、`vwgt`、`vsize`、`part`[当前 `cellOwner_` 切片]、`npart`）；
  - 因 `R:3724-3728` 在权重平滑开启时会原地覆盖 `globalCellParticles`，导出时同时记录平滑开关状态，且当平滑开启时额外将平滑前**真实瞬时每 cell 粒子数**落盘为旁路文件 `r<rank>.raw_npart.bin`（关闭平滑时两者相等），确保迁移粒子数指标严格对应真实粒子而非平滑计数；
  - **路径分流**：仅将 `usePartKway == 0` 的真实 `AdaptiveRepart` 事件纳入同路径 `S2`（`itr`）/ `S3`（`vsize`）扫参；若某事件触发 `usePartKway == 1`，单列记录不混算。
- **远端库与 ABI 实证（修正 H-B/F）**：`J1` 计算节点自动采集并落盘求解器与重放器实际加载的 `libparmetis.so` / `libmetis.so` / `libGKlib.so` / MPI 库 `realpath`、SHA-256、头文件 `IDXTYPEWIDTH`/`REALTYPEWIDTH`（本地核实为 `idx32/real32`）及构建来源追溯信息（确认 `match.c` 修复须查对应构建来源/归档记录，不单凭导出符号；若远端 ABI 非 `idx32` 与 `R:3683-3689` `MPI_INT` 冲突则立即停止）。

#### （2）独立离线重放驱动（`results/tpds-dlb-20261207/parmetis_remap_replay.cpp`）
独立新建驱动（不改动 `doc/scripts/parmetis_replay/parmetis_replay.cpp` 原脚本），`--input` 指向具体事件目录且严格校验 rank 数匹配（`D:281-286`），与求解器链接**同一份 `libparmetis.so`**：

- **严格图同构与安全门禁（修正 H-A）**：
  1. **逐顶点精确同构校验**：按当前 `cellOwner_` 升序重排构造双射置换 $\pi$ 后，通过逆置换 $\pi^{-1}$ **逐顶点比对**邻接多重集（保留 `R:3559-3575` 双向内部面重边，显式核验零自环及无向对称性）、`vwgt`、`vsize`、旧 owner 与瞬时粒子数，并按原图独立重算 `edgecut` 与 ParMETIS 返回值核对；
  2. **空 rank 与返回码门禁**：调用 ParMETIS 前全 rank 一致检查 `min(myN)`、CSR 单调性与端点范围；若存在 `myN == 0`（`L/weird.c:264-281` 拒绝零顶点 rank），整臂标记 `UNEXECUTABLE_EMPTY_RANK` 安全退出防挂起（另用合成单顶点图做同库冒烟验证）；每次库调用后**全 rank 核验返回码 `== METIS_OK`** 才统计指标。
- **核心四臂 + 拍板可选的固定 proposal 对照**：
  1. **`A1`**：原连续 `vtxdist` + `UNCOUPLED`，无外层 remap；
  2. **`A2`**：原连续 `vtxdist` + `UNCOUPLED` + 外层 greedy-overlap remap（`1 + remapPartW * N_c`）；
  3. **`B1`**：按 `cellOwner_` 重排 `vtxdist_owner`（同步测 `B1-coupled` 与 `B1-uncoupled`），无外层 remap；
  4. **`B2`**：按 `cellOwner_` 重排 `vtxdist_owner` + 外层 greedy-overlap remap；
  5. **（拍板项 1 推荐追加）`C-iso` 固定同一未重标号 proposal 剥离对照**：因重排会同时改变 `vtxdist` 分布、顶点编号与多级粗化/划分轨迹（`L/ametis.c:63-88`），且 `ParMETIS_V3_AdaptiveRepart` 会在返回前原地经 `libparmetis__ParallelReMapGraph@plt` 改写 `graph->where`；故仅在**离线重放器 `parmetis_remap_replay` 内**采用只读 PLT 入口钩子（`dlsym(RTLD_NEXT, "libparmetis__ParallelReMapGraph")`）于进入 `ParallelReMapGraph` 前零侵入截取原始 `graph->where`（严禁改 `libparmetis.so` 或求解器），随后原样调用真函数。必须满足三重自检：① `graph->nvtxs == myN` 且 `where[i] ∈ [0, nparts)`；② 真函数返回后 `graph->where` 与公开 `A1.part` 逐元素 100% 一致；③ 本地 4-rank 单测证明开启/关闭只读钩子时 `A1` 返回的 `part` 与 `edgecut` 完全逐位一致（若远端库不经 PLT 调用或自检失败，安全降级标 `C_ISO_TAP_UNAVAILABLE` 并继续输出 `A1/A2/B1/B2`，不伪造数据）。在截取到的原始 `raw_proposal` 上，直接对比 `raw_proposal`（`ParallelReMapGraph` 之前；若本事件满足 `lbavg > ubavg + 0.035` 执行过最粗图 `SerialRemap`，其结果已包含在 `raw_proposal` 中，否则由 `home` 复制经细化而来）→ `A1`（`ParallelReMapGraph` 按 `vtxdist` 重映射之后）→ `A2`（外层按 `cellOwner_` 贪心重映射之后）以及同口径离线双基线匹配，从而严格因果拆清“分布对齐端到端差异（`A1 vs B1`）”与“纯内部 remap 基线错位份额（`C-iso`）”。
- **轻量加扫（仅对真实 `AdaptiveRepart` 事件）**：
  - **`S1`**：在同一 `P×P` 重叠矩阵上对比 **greedy-overlap（PLUM） vs Kuhn–Munkres（精确最大权匹配）**；明确标注 KM 的最优性针对所选重叠权重（保留 cell / 粒子总权），同时单列输出 **最大单 rank 收/发粒子数**（回应 A105）；
  - **`S2`**：`itr ∈ {1, 10, 100, 1000}`（同时在 `A1/A2` 与 `B1/B2` 上跑）；
  - **`S3`**：`vsize = 1`（`vsExp=0`） vs `vsize = max(1, round(N_c^0.5))`（`vsExp=0.5`） vs `vsize_real = max(1, round((144*N_c + 24 + 21*8)/64))`；**每个事件均先用 64-bit 整数核验** `sum(vwgt)`、`sum(vsize)`、有向边权和（`L/graph.c:68-71` `edge_size_ratio` 整数规约）不超 `INT_MAX` 且比值有限正数，再调用库。

---

### 2.2 T2：两级门控缺陷修复 + 门控消融 + A060 离线最优基准（50w + 500w）

#### （1）修复 1：基线采集与 `needPostDiag` 解耦（修正 H-C）
- **定位**：`dsmcReplicatedMesh.C:6320-6508`（消费者核实：`workFeedbackK` `R:3852-3875`、`AcceptCheck` `R:4016`、`cellCostMode_=="observe"` `R:3752-3755, 5352-5364`、`dlbProfile` `R:6354`；注：`trendRankK` 使用自身逐步累加器 `H:559-568`，不依赖 `dsmcLastDLBWallCum_`）。
- **改动**：
  - 独立布尔条件：`needWorkBaseline = needPostDiag || acceptCheckEnabled || workFeedbackKEnabled || (cellCostMode_ == "observe")`；
  - 当 `needWorkBaseline && !needPostDiag` 时，**全 rank 同序**仅执行 `dsmcStepWallCum_` / `dsmcStepWaitCum_` 两次标量 `MPI_Allgather` 并更新 `dsmcLastDLBWallCum_` / `dsmcLastDLBWaitCum_`（成对检查两列表长度均等于 `nProcs_`）；
  - **原样保留** `allMoveT`/`allCollT`/`dsmcLastDLBLabels_`/`postDLBSnapshotCountdown_` 的原 `needPostDiag` 语义（避免误动 `adaptiveAlpha` 与 `offload` `R:12712-12719`）；
  - 每次**进入重分区判定**（含 `AcceptCheck` 拒绝与 `nChanged == 0` 事件，`R:4003-4016, 6317`）均同步推进窗口工作、候选数与步号基线。

#### （2）修复 2：全链 DLB 成本分账记账与防重复计费（修正 H-D + 拍板项 2 & 3）
- **双账本设计（拍板项 2 推荐口径）**：
  - **账本 A（`AcceptCheck` 门内边际接受成本）**：判门时刻（`R:4987`）ParMETIS 提案已生成，拒绝同样付出提案成本；故门内 `paybackOk` 仅比较“**接受提案后将新增的边际执行成本**”：
    $$C_{\mathrm{accept}} = t_{\mathrm{collState}} + t_{\mathrm{particleMig}} + t_{\mathrm{rebuildMyCells}} + t_{\mathrm{postOcc}} + t_{\mathrm{postCompact}} + t_{\mathrm{accMig}}$$
    通过新开关 `replicatedMeshDLBAcceptIncludeFullCost`（默认 `true`；设 `false` 精确退回旧 `tMigLocal` 公式）控制。
  - **账本 B（离线 A060 / SAR / Zhai 整次事件关键路径成本）**：另记每次触发尝试从提案到后处理的完整耗时（**绝不把已包含在 `autoRebalanceRepartWallTime_` 内的 `rebuildMyCells` 重复相加**）：
    - 接受换主事件：$C_{\mathrm{full}} = t_{\mathrm{repart(含提案与rebuild)}} + t_{\mathrm{collState}} + t_{\mathrm{particleMig}} + t_{\mathrm{postOcc}} + t_{\mathrm{postCompact}} + t_{\mathrm{accMig}}$；
    - 被拒绝 / `nChanged == 0` 尝试事件：$C_{\mathrm{attempt}} = t_{\mathrm{repart(仅提案)}}$。
- **事件号绑定与零分母错配（修正 H-D）**：
  - 以 **`(autoRebalanceCount_, ownerVersion_)`** 唯一绑定当前活跃的自动换主事件（排除初始化、resume、手动换主与 `nChanged == 0` 事件）；
  - `dsmcReplicatedMesh.{H,C}` 提供仅更新 `mutable` 计时状态的 **`const` 上报接口**（拍板项 3 推荐方案，无需修改 `dsmcCloud.H:968` 的 `const dsmcReplicatedMesh&` 签名，改动严格收敛在 4 文件内）；
  - `dsmcCloud.C:6903-6940` 在 `autoRebalanceCount() > prevRebalances` 分支内上报本 rank 的 `postOcc`（`L6909`）与 `postCompact`（`L6928`，未启用记 0 并标 `executed=0`）；
  - `dsmcVolFields.C:6435-6635` 在 `initOwnedStorage()` 仅当由当前自动换主 `ownerVersion_` 触发且非首分配/非 resume 时，累加本 rank 实测**本地** `initOwnedStorage` 迁/重分配墙时（**不使用** `V:6627-6629` 已做过 `MPI_Allreduce(MAX)` 的 `migrateWall`，且多实例累加到同一事件；未执行场计算时记 0 并标 `executed=0`）；
  - 在步末统一收口点（`dsmcReplicatedMesh.H:539` 被 `dsmcFoam+.C:456` 调用时）关闭当前活跃事件：对本事件各 rank 的**本地边际总和**执行 1 次 `MPI_Allreduce(..., MPI_MAX)` 累加进 `autoRebalanceFullAcceptCostSum_`（分母严格为**已完成收口的自动换主次数** `completedFullCostEvents_`，分项 MAX 单独记录并展示于 `R:12418-12438` 汇总，且 collective 放在 `myRank_ == 0` 打印判断之前）；未收口前首次 `AcceptCheck` 使用安全回退或显式标记 `zeroSample`；
  - `profileSummary` 与诊断日志同步输出 `repart / collState / particleMig / rebuildMyCells / postOcc / postCompact / accMig` 分项与 `executed` 标记。

#### （3）低侵入步末每 rank 工作轨迹探针（修正 H-E）
- **落点**：挂在现有步末入口 `dsmcReplicatedMesh.H:539`（由 `dsmcFoam+.C:456` 每步调用，**`G0` 关闭 DLB 时同样完整执行，覆盖首末步**），受开关 `replicatedMeshDLBStepTrace`（默认 `false`，clean 臂关闭零开销零通信）控制。
- **输出格式**（`<case>/dlb_step_trace.csv`，全 rank 同序 Gather 后由 rank 0 写出）：
  - 字段：`step, isEventStep, eventType(none|skip_backoff|reject_accept|no_change|rebalanced), nChanged, migParticles, fullEventCostWall, marginalAcceptCostWall, work_r0, work_r1, ..., work_r{P-1}`（每 rank 工作代理严格取本步已配对的 `stepWall - stepWait`）；
  - 显式标记 `isEventStep` 并在事件步把事件耗时与常规计算工作分离，防止离线 A060 / DP 计算时把显式 DLB 成本与当步工作轨迹重复计费。

#### （4）50w + 500w 验证矩阵与 A060 离线最优对照（修正 V1 + H-F）
- **开局先查模板展开值（H-F 最小验证法）**：`J1`/`J3` 计算节点首步先只读转储 50w / 500w 模板展开后的 `controlDict` 参数（步数、触发阈值、检查间隔、粒子门、SAR、最小间隔、压缩与场开关、输入哈希），核验自然触发窗口是否足够覆盖「合格检查 → 自然触发 → 提案 → 拒绝/无变化/换主 → back-off 跳过 → 恢复探针（`backOffRemaining_ == -1`）」完整闭环；若自然触发次数不足，按停止线回交用户决定窗口参数，不擅自加作业或降门槛。
- **50w `V1` 修复回归与负样本矩阵（`bjm8`，`8×1`，强制至少 2 次确实进入 ParMETIS 的事件，选用确认能走齐 `collState/postOcc/postCompact/accMig` 四项的配置）**：
  1. **回退逐字节验证**：`AcceptIncludeFullCost false` + `SkipPostDiag false` + `ParMetisDump false` + `StepTrace false` → 仅对**物理产物**（各输出时刻宏观场、粒子文件、`cellOwner`、`cellProcAddressing`，预先列出清单与哈希）与线上 `Sec36 r2` `$D` 逐字节 `cmp -s = 0`（计时日志单独留存不作逐字节对象）；
  2. **旧版负样本证伪（修正 V1）**：配对跑线上 `$D` 的 `SkipPostDiag=false` vs `SkipPostDiag=true`（固定 `adaptiveAlpha=false`, `dlbProfile=false`），核对至少 2 次进入 ParMETIS 的完成日志中，`$D` 在 `SkipPostDiag=true` 下第 2 次事件**确实缺失 acceptance 判定行**，而候选版在同样 `SkipPostDiag=true` 下输出显式 `needWorkBaseline=1` 并正常打印第 2 次 acceptance 判定行；
  3. **全链四项成本独立信号**：开 `AcceptIncludeFullCost true`，确认日志打印四项后置成本均 `executed=1` 且非零（任一项未触发则标该项未验证），核对全 rank 判门一致（`validateCellOwnerMap` 零分叉、`stuck=0`）。
- **50w `G0–G4` 五臂自然触发消融（`bjm8`，`8×4` 或 `8×8`，清空 force 列表，仅自然触发）**：
  - `G0` 无 DLB、`G1` 纯触发、`G2` 仅 back-off、`G3` 仅 AcceptCheck（全链成本）、`G4` 两级联合；
  - 每臂 **3 次同节点交错 clean 计时（`NOMEMPROF=1`, `StepTrace=false`）** + 每臂 **1 次独立 `StepTrace=true` 采样**；逐臂统计漏斗计数（合格检查 / 自然触发 / 提案 / 拒绝 / 无变化 / 换主 / 跳过 / 恢复探针）。
- **500w 轻量验证（`bjm8`，`2N × 4r × 48t`，清空 force 列表）**：
  - `J3`（采样 + T1 离线重放）：分别跑 `G0`、`G1`、`G4` 各 1 次独立 `StepTrace=true`（其中 `G1`/`G4` 之一同时开 `ParMetisDump=true` 采集真实 500w DLB 事件），并在同一节点完成 500w T1 离线重放（核心四臂 + `C-iso` + `S1/S2/S3`）；
  - `J4`（clean 计时）：同节点交错跑 **`G1` vs `G4` 各 3 次 clean 计时（`NOMEMPROF=1`）**（`G0` 若机时允许补齐 3 次，若受单作业墙钟限制仅 1 次则在报告中明确标为「单次参考、不作方差统计」）。
- **离线基准脚本（`results/tpds-dlb-20261207/eval_a060_offline.py`）**：
  - 使用各臂独立 `dlb_step_trace.csv`（逐 rank 工作轨迹，事件步与常规步分离）及实测整次成本 $C_{\mathrm{full}}$，计算 **A060（Boulmier 2022 式 14）**、**SAR（A100）**、**Zhai（A138 算法 6）** 与 **声明重置模型下的离线 DP 最优触发线**（同时测试完全重置与非完全残余失衡 $u_0>0$ 两套模型）；明确标注 DP 最优值仅对声明的重置模型成立。

---

## 3. 正确性承诺、可写范围、冻结门禁与预算停止线

### 3.1 正确性承诺
1. **精确不变量**：
   - T1：逆置换逐顶点邻接多重集/`vwgt`/`vsize`/owner/瞬时粒子数 0 误差、零自环且对称、原图重算 `edgecut` 一致、全 rank `METIS_OK`；`ParMetisDump false` 物理产物与 `$D` 逐字节一致。
   - T2：回退模式物理产物与 `$D` 逐字节一致；`SkipPostDiag true` 下旧版确实缺失第 2 次 acceptance 行而候选版正常触发；全 rank `paybackOk` 严格一致、`validateCellOwnerMap` 0 报错、`stuck=0`。
2. **统计等价（500w 48t `fastRng`）**：粒子/总能量差 `< 0.01%`，总碰撞数差 `< 0.10%`，`stuck=0`。
3. **有意改变门控行为**：通过独立漏斗计数与分项成本日志证明路径真实触发，如实报告 `min/median/max/range`（收益落入波动带则标「尚不能判定」）。

### 3.2 可写文件范围（严格 ≤4 个业务源码文件）
- `.worktrees/tpds-dlb`：
  1. `src/lagrangian/dsmc/replicatedMesh/dsmcReplicatedMesh.H`
  2. `src/lagrangian/dsmc/replicatedMesh/dsmcReplicatedMesh.C`
  3. `src/lagrangian/dsmc/clouds/dsmcCloud.C`
  4. `src/lagrangian/dsmc/macroscopicProperties/derived/combined/dsmcVolFields/dsmcVolFields.C`
- 脚本与分析：`results/tpds-dlb-20261207/`（包装脚本、`parmetis_remap_replay.cpp`、`eval_a060_offline.py`、`jobctl.py`、`compare.py` 与负样本单测）。

### 3.3 阶段门禁与分工
- **M0（Astra `high`，本地）**：显式基于 `2e41f8a5` 建 `.worktrees/tpds-dlb`；通过候选环境包装脚本完成 WSL 编译与 `realpath` 核对；完成 `parmetis_remap_replay` 与 `eval_a060_offline.py` 合成单测（含图同构篡改负样本、空 rank 防护、单顶点冒烟）。
- **M1（Astra 远端编译冒烟 → Sol `medium` 新建比较器含负样本校验 + `low` 验收，`J1`+`J2`）**：计算节点核验 `libparmetis.so` 路径/哈希/ABI/来源 + 模板参数转储；完成 50w `V1` 矩阵 + 50w T1 采样与离线重放 + 50w `G0–G4` 3×5 clean + 独立 trace。
- **M2（Sol `low` + 后台幂等 `wait-and-collect` 0-Token 等待，`J3`+`J4`）**：500w 独立 trace/dump 采样 + 500w T1 离线重放 + 500w `G1 vs G4`（+`G0`）同节点交错 clean 计时 + A060 离线对标。
- **M3（Sol `--review`，`medium`，严格本地只读 0 SSH）**：仅基于本地 diff 与 `worklog/log/tpds-dlb/` 归档证据终审；进论文数据表同步归档至 `doc/worklog/v2506/report/tpds-dlb/evidence/`。

### 3.4 预算上限与停止线
- **超算预算上限**：经决策卡 `dc-20261208-tpds-dlb-500w-plan`（`plan v3-frozen`）批准放宽至最多 **9 个 Slurm 作业**（已用 3 个：`6328198`、`6334517`、`6338435`；新增 6 个并发 250 步 500w 短作业：`j3a/j3b/j3c` + `j4a/j4b/j4c`；**0 个 5000w 作业**）。
- **强制停止条件**：① 远端 ParMETIS ABI 非 `idx32`；② 同一失败复现且无新证据，或作业数将超过预算上限。触及任一条即刻停下带已有证据回交用户拍板，不私自补作业或降门槛。

---

## 5. `v4` 增补：`pal-phd`（10w 单元）长稳态 `back-off` 受控闭环测试

### 5.1 背景与目标
- 50w（500 步）与 500w（250 步）均为早期瞬态演化窗口，自然触发仅 1–2 次，物理上未进入“连续无效重分区（`futileRuns=2`）→ 跳窗（`skipChecks=6`）→ 恢复探针（`backOffRemaining_==-1`）”稳态阶段。
- 历史记录（`memory_opt.md §27.3`）表明 `bjm8` 既有只读算例模板 `$D/case/pal-phd-3.3.1-react/template/mpi16_omp4`（104,151 单元、`16×4 = 64` 核、`deltaT = 4e-7`，9.6M 粒子）在 `replicatedMeshDLBUbvec 1.01` 下会产生大量连续无效重分区（历史 8,750 步 174 次触发仅 1 次实质换主），是验证 `back-off` 与两级门控稳态防空转收益的理想低成本真实算例。

### 5.2 实验配置与三臂受控矩阵（零业务源码改动，直接复用已验候选二进制 `1d8fd91e...`）
- **基线算例与模板核查**：以 `$D/case/pal-phd-3.3.1-react/template/mpi16_omp4` 为只读输入源（严禁修改原模板；作业首步转储展开后 `controlDict` 并校验模板存在、读入 `startTime/deltaT`，若模板缺失或参数不符立即停机回交）。
- **步数窗口**：动态设定 `endTime = startTime + 3000 * deltaT`（**3,000 步**，`replicatedMeshDLBSteps 50`、`replicatedMeshDLBMinGapSteps 50`、`replicatedMeshDLBMinRemainingSteps 50`、`replicatedMeshDLBUbvec 1.01`、`replicatedMeshDLBRemap true`、`replicatedMeshDLBForceSteps ()`、`writeInterval 10000` 关闭中途写盘噪声；60 个合格检查窗，足以完整覆盖多次徒劳、跳窗与恢复探针）。
- **三臂对照**（同节点顺序交错运行，单节点独享 64 核执行防跨任务干扰）：
  1. **`P-off`（纯触发基线）**：`replicatedMeshDLBBackOff false`，`replicatedMeshDLBAcceptCheck false`；
  2. **`P-bo`（仅 `back-off`）**：`replicatedMeshDLBBackOff true`，`replicatedMeshDLBAcceptCheck false`；
  3. **`P-both`（两级联合全链成本）**：`replicatedMeshDLBBackOff true`，`replicatedMeshDLBAcceptCheck true`，`replicatedMeshDLBAcceptIncludeFullCost true`。
- **样本结构**：
  - **Clean 计时**：3 组同节点交错三臂（共 9 次 `NOMEMPROF=1` clean 运行，轮换启动顺序 `off→bo→both` / `bo→both→off` / `both→off→bo` 防热机漂移），汇总 `min/median/max/range`、实际 ParMETIS 提案数、换主数、跳过数、恢复探针数、DLB 累计墙时与端到端 `real`/`full evolve max`。
  - **独立 Trace + 离线 A060/SAR/Zhai/DP**：每臂 1 次独立 `StepTrace=true`（共 3 次），均关闭 `ParMetisDump`（0 转储开销），本地跑 `eval_a060_offline.py` 输出 3,000 步稳态对标表。
- **同步闭合 Sol 二轮复审 2 处测试脚本防御项**：
  1. `jobctl.py` 禁止离线校准退回任何 `ParMetisDump=true` 的 trace（强制核验校准源 `controlDict` 中 `ParMetisDump=false`，否则硬失败）；
  2. `compare.py` 的 `offline()` 独立从校准 trace 推导 `residual` 并校验冻结 `window=100`、`threshold=0.05`（附负样本自测，篡改 `residual`/`window`/`threshold` 必退出 `1`）。

### 5.3 冻结验收门禁
1. **身份与正确性**：复用已验候选二进制 SHA-256 `1d8fd91e...` / `libdsmcFoam+.so` `73e96965...`；全臂 `Total Iterations = 3000`、`End main`、`stuck = 0`、无 fatal/NaN/FPE；粒子/总能量相对 `P-off` 差 `< 0.05%`（10w 粒子数约 9.6M 较 500w 小 16 倍，蒙特卡洛统计涨落按 $1/\sqrt{N}$ 略宽，同时如实报告实测绝对偏差与碰撞数）；`NOMEMPROF=1` clean 臂 0 诊断泄露。
2. **独立触发信号（核心闭环）**：
   - `P-off` 实测触发次数与无效提案数显著高于 `P-bo`；
   - `P-bo` 必须观测到 **`back-off` 跳过次数 > 0 且恢复探针（`backOffRemaining_ == -1`）> 0**；
   - 如实报告 `P-bo` 与 `P-both` 相对 `P-off` 的 ParMETIS 调用削减率、DLB 累计耗时变化与端到端 `real` 变化（若端到端差值落在重复波动带内如实标明「尚不能判定」，只主张可分辨指标）。
3. **作业拆分与预算（待拍板选定）**：
   - **选项 A（推荐，4 并发 1-node 短作业，总墙钟 ~20–25 分钟，总预算 `9 → 13`）**：`j5a-pal-trace`（3 trace）+ `j5b-pal-clean-p1` + `j5c-pal-clean-p2` + `j5d-pal-clean-p3`（各同节点交错 1 组三臂，单作业 `-t 02:00:00`）；
   - **选项 B（1 个单节点作业，总墙钟 ~70–90 分钟，总预算 `9 → 10`）**：`j5-pal-all` 顺序跑完 3 trace + 9 clean（单作业 `-t 03:30:00`）。
