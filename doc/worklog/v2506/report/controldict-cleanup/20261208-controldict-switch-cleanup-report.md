# `controlDict` 废弃开关直接清除（89 键，保留 T3）｜正式交付报告

- **当前交付结论**：**本地 4 组确定性逐位对照（36/36）与 `bjm8` 实机 `pal-phd` + `ocm-moss3d 50w` 编译及 A/B 短冒烟均已完结且 0 业务源码缺陷**；独立测试严格门禁按字面记录两处非源码差异（本地附加组 `candidate_sigfpe` 因 `WorkFeedbackK` 实时墙钟取整差 1 使被拒提案数不同；`bjm8` 验收指令误按 4-rank 写 `pal` 11 列而非 16-rank 实测 23 列，且 `50w` 原模板未开启 `CellFacesCsr`/流式写盘）。
- **源码与产物基线**：基线 `v1706-dlb` @ `b3d22930`；已按用户拍板（`dc-20261209-controldict-final-merge-v1`）将 89 键清理补丁（16 个源码文件，`+1,546 / -10,039` 行，净删 **8,493 行**死代码，补丁 SHA-256 `6acf3754803795c37bbff1e3a0cdb8c7f512d04bd598075d7e3f4f0f3ca1386b`）合入本地主工作树并完成主树 6 目标构建与集成冒烟（保持未提交状态，线上 `bjm8:$D` `V-1.13.2` 未改动）。

---

## 1. 当前结论表

| 主张 ID | plan 版本 | 基线 run vs 候选 run | 原始证据 / 表 | 结论 |
|---|---|---|---|---|
| `C01` | `plan v1.1` | 主树 `b3d22930` vs `.worktrees/controldict-cleanup` | `worklog/log/controldict-cleanup/run-09-auto-accept/summary.csv`、`build_tail.log` | **通过**：89/89 目标退役键零残留，9/9 保留键（T3 5 键 + `WorkFeedbackK` 4 键）及 T3 三处 Q 入口完好，6/6 构建目标编译 `rc=0`，实盘 SHA-256 与 `ldd` 严格隔离。 |
| `C02` | `plan v1.2` | `run-06-bitexact` baseline vs candidate（4 组 1 线程固定种子 `12345` + `staticFvMesh`） | `worklog/log/controldict-cleanup/run-06-bitexact/summary.csv`、`run-09-auto-accept/run06_caseA_{all440,parmetis}_*.sha256` | **通过**：A/B/C/D 全部 19 对终端采样粒子数、碰撞数、打印总能量与 `stuck=0` 100% 一致；Case A 全部 **440/440 processor 输出文件**、**4/4 ParMETIS 输入文件**、Case B **12/12 T3 文件**、`event.meta` 及默认逐 rank 碰撞明细逐字节一致；A/B `StepTrace` 前 5 离散列精确一致、6 计时列有限非负。 |
| `C03` | `plan v1.2` | `run-09-auto-accept` Case E 同环境配对 baseline vs candidate（105 步非强制多窗 `30/60/90`） | `worklog/log/controldict-cleanup/run-09-auto-accept/summary.csv`、`verdict.md` | **通过**：step 30/60/90 非强制 AutoDLB（覆盖 `ParticleGate` 移除路径）、step 60 & 90 两次 `WorkFeedbackK` 实测更新与两次 `AcceptCheck` 决策（`candDelta`、`beta`、`nChanged`、`migParticles`、`REJECT`）、10 个采样步 11 项终端字段及 `futile count=1` 全部精确一致；2 个负样本均被比较器拒绝。 |
| `C04` | `plan v1.2` | `run-09-auto-accept` Case E 附加组 `candidate_sigfpe`（开启 `FOAM_SIGFPE=true`） | `worklog/log/controldict-cleanup/run-09-auto-accept/verdict.md`、基线反汇编 `0x21b4c8–0x21b4dd` | **安全通过 / 终审未放行项**：基线因 Intel `icpc` 在已删 `particleGate` 分支生成 `cmpnltpd`/`cmpltpd` 读未初始化高 64 位 XMM 栈而在 `FOAM_SIGFPE` 下第 30 步崩溃；候选开启 `FOAM_SIGFPE` 零异常跑完 105 步，10 个物理采样步与基线 100% 一致，但因实时墙钟使 `WorkFeedbackK` rank 3 整数 K 由 `9` 变为 `10`（`vwgt` 增 `19,163`）导致被拒提案数不同，Sol 按严格门禁记为 1 项 `FAIL`（0 源码缺陷）。 |
| `C05` | `plan v1.1` | `run-05-det-equiv` 2 线程 OpenMP 冒烟（8 次运行） | `worklog/log/controldict-cleanup/run-05-det-equiv/`、`run-06-bitexact/verdict.md` | **冒烟通过**：8 次运行全部 `rc=0`、`stuck=0`、`4 MPI × 2 OMP` 拓扑与 `ShareMeshPages`（`fill=publisher` 实替换）/`CellFacesCsr` 触发确认；共享 `rndGen_` 多线程最大绝对粒子差 0.006976%。 |
| `C06` | `plan v1.3` | `bjm8-smoke-03`（Job `6418666`，单节点 `m4cm0503.para.bscc`）`$D` 生产基线 vs `cand` 候选版 | `worklog/log/controldict-cleanup/bjm8-smoke-03/{summary.csv,verdict.md,manifest.json}` | **实机构建与核心对照通过（判据 1/2/4 及发布 6/6 OK 通过；判据 3 按字面报非源码项）**：集群 4 目标编译 `rc=0`、0 引用 `$D/platforms/`；`pal-phd`（16×4，220 步）粒子 `2,870,980→2,870,572`（`-0.0142%`）、能量 `26.2979→26.2983`（`+0.0015%`）、`1,744/1,744` 文件一致，触发 SAR AutoDLB/`ParMetisDump`(`smooth 0`,`remapPartW 1`)/`BackOff`；`50w`（8×24，160 步）粒子 `15,242,324→15,241,732`（`-0.0039%`）、能量 `7439.36→7439.61`（`+0.0035%`）、`408/408` 文件一致，实证触发 `ShareMeshPages`（56 次 `replaced`）、`reactionOccupancyAppend`（160 步 17.5 万粒子）、`ArenaCompact`、`LazySampleCache`、`WorkFeedbackK` 与 SAR AutoDLB。 |

---

## 2. 本轮清除清单与代码减负概览

| 清除分组 | 键数 | 核心清理内容与防踩雷边界 |
|---|---:|---|
| **G1 `offload` / `sampleOffload`** | 14 | 跨 `Cloud.C`（模板探测与双 move 循环）、`dsmcParcel.{H,C}`、`dsmcMemProfile.C`、`dsmcCloud.{H,C}`（双构造器）、`dsmcReplicatedMesh.{H,C}`、`dsmcVolFields.{H,C}` 一次闭合；保留 `StepTrace` 所需 wall/wait 生产者与 owned remainder 其余资格检查。 |
| **G2 `AdaptiveAlpha`** | 6 | 删自适应调节分支；保留显式 `replicatedMeshDLBAlpha` 的 `[0.5, 2.0]` 初始限幅，保持 `needPostDiag` 与 `needWorkBaseline` 独立。 |
| **G3 `TrendRankK`** | 8 | 删趋势预测状态与更新；完整保留 `WorkFeedbackK` 4 键与两条 rank-K 权重路径。 |
| **G4 `SmoothWeight`** | 2 | 删权重平滑；保持 `ParMetisDump` `event.meta` 输出 `smooth 0` 与 `remapPartW 1`。 |
| **G5 废弃迁移/碰撞/重映射/旧步表** | 8 | 删 5 个 `false` 分支、固定 `greedyOverlap` 与 `1.0`、删 `RebalanceSteps`；保留默认碰撞状态迁移、owned-cell 遍历、owner 对齐排除自动 DLB 与 `postParticleCountsGather()`。 |
| **G6 零用旧路径与细分项** | 22 | 删 occupancy 旧试验、`AsyncMigration`/`OverlapBuild` 试验、trim-only、`OwnedOutputWallOnly`、页共享 `"split"`、`WriteTimeMesh`、`profilePost*` 等；保留 `DelayedReceive` 与真实 `asyncMigrationPending_`、反应追加 `0.1` 阈值、`MADV_NOHUGEPAGE`、compact/batch mmap 统计与 `RetainFraction` 及 compact 后 trim、`!functionsNeedResidentFields`、`inverseZvFormulation=="2008"`、`publisher` 页共享、owner 变更时间目录写盘与 `InitialNodeMem` 常量 `3/4`。 |
| **G7 单测注入桩** | 8 | 清除全部 8 项单测注入开关；保留 `noTimeCounter` 默认 `0 + myRank` 逐 rank 行为与正式分批/普通续算回退路径。 |
| **G8 未用诊断/校验/转储探针** | 19 | 清除 19 项未用探针；两端固定 `DLBProfileSteps=5`，保留 `volumeWeights` 自动路径与跨 rank 续算一致性检查。 |
| **G9 `ParticleGate`（v1.1 扩展）** | 2 | 清除 `replicatedMeshDLBParticleGate` 与 `Threshold`（`bjm8` 461/461 字典全 `false`），顺带消除基线 Intel `icpc` `0x21b4c8` `cmpnltpd` `FOAM_SIGFPE` 隐患。 |
| **合计清除** | **89** | **16 个源码文件净删 8,493 行（+1,546 / -10,039）**；明确保留 T3 全部 5 键（`replicatedMeshDLBCellCost*`）与 `WorkFeedbackK` 4 键。 |

---

## 3. 未执行、排除与延期项

| 类别 | 项目 | 证据性质 / 原因 |
|---|---|---|
| **明确保留（按需求）** | T3 `replicatedMeshDLBCellCost*`（5 键及 `cellCostQ_` 三处入口） | 用户明确要求保留，供后续 T3 优化使用（已实测 `observe` 12 文件逐字节一致）。 |
| **明确保留（等价保护）** | `replicatedMeshDLBWorkFeedback*`（4 键） | `bjm8` `ocm-moss3d` 50w/500w/5000w 模板开启，本轮保留以守住行为等价（已实测 step 60/90 实测更新一致）。 |
| **延期（本期排除）** | 固化 18 项常用默认值 & 合并 3 个高层总开关 | 本期仅做废案清除，留待后续独立任务推进，不破坏现有 `bjm8` `controlDict` 契约。 |
| **本期未覆盖（跳过）** | `bjm8` 500w/5000w、多节点 `InitialNodeMemoryBalance`、大内存共享页及干净性能计时 | 按拍板 Q2 仅做本地 WSL 门禁，未动 `bjm8` 冻结生产二进制；上生产前须在 `bjm8` 独立目录补一次 `pal-phd`/`ocm-moss3d` 短冒烟。 |
| **本期未触发（无法验证）** | 非 flat `DelayedReceive` pending、反应追加超限回退、多轮批间 compact、跨 rank restart、`AcceptCheck` 历史后 `ACCEPT` 与实际 `BackOff` 跳检 | 源码已由 Sol 终审逐项核查通过，但本地短算例未命中对应分支。 |

---

## 4. 版本基线、二进制身份与证据入口

- **冻结计划**：`doc/worklog/v2506/plan/controldict-cleanup/20261208-controldict-switch-cleanup.md`（`plan v1.2`）
- **基线产物（主树 `b3d22930`）**：
  - `dsmcFoam+`：`459df55ebc44e766deb5bb763e1ede38c2523a5b70f53596f0c391d1cb01e6fb`
  - `dsmcInitialise+`：`983c350b254afb74ad81f83569c5d03e039457e622cf4483617ad0ab9a9d5ff8`
  - `libdsmcFoam+.so`：`333842b61bbe9e36f590b15e60f847ee32c344f5790c08ff609173b709ae41b5`
- **候选产物（`.worktrees/controldict-cleanup`）**：
  - `dsmcFoam+`：`02063cba048774c1ede2ace5ca43291a8a1c80bfc0ac8823504e0e7a841c9a1f`
  - `dsmcInitialise+`：`03412e4dc3c57a063db853904a7ea9ab9ceed2f84a7404827a7250ecdd29701f`
  - `libdsmcFoam+.so`：`be93ebf226a68c74c258e92869a0c253cf6cb2e4bc3b8e2a2b089dfe8f7a851d`
  - `liblagrangian+.so`：`9832d1960a7e54910ca1ac9947742c0c700935f0bbae5e2f26014b01a6fd12f6`
- **关键归档入口**：
  - 确定性 4 组逐位对照：`worklog/log/controldict-cleanup/run-06-bitexact/{manifest.json,summary.csv,verdict.md,candidate.patch}`
  - 非强制多窗对照与全量 440/4 校验归档：`worklog/log/controldict-cleanup/run-09-auto-accept/{manifest.json,summary.csv,verdict.md,verify_all.py,run06_caseA_all440_*.sha256,run06_caseA_parmetis_*.sha256}`
  - 2 线程 OpenMP 冒烟：`worklog/log/controldict-cleanup/run-05-det-equiv/`

---

## 5. 追加式核验流水

- **2026-12-08｜拍板前只读预审（Astra `medium`）**：拦截 8 处隐蔽耦合/默认翻转暗雷（`AdaptiveAlpha` `[0.5,2.0]` 限幅、`DelayedReceive`/`asyncMigrationPending_`、`0.1` 反应追加阈值、`ArenaStats` 解耦、`NoHugePage=true`、跨 `Cloud.C`/`dsmcParcel`/`dsmcMemProfile` 模板与 ABI 闭合等），全部写入计划第 2 节。
- **2026-12-09｜编码与构建（Astra `high`，2 棒接力）**：第 1 棒清完 71/87 键后触发 512 KiB 输出预算熔断；经用户确认扩入 `ParticleGate` 2 键至 89 键，第 2 棒清完剩余 18 键并实现 6/6 目标零错误编译、89/89 键零残留、9/9 保留键留存、20 步单进程 OpenMP 冒烟通过。
- **2026-12-09｜宿主对照与 Sol 独立测试（`run-03-equiv` → `run-05-det-equiv` → `run-06-bitexact` → `run-09-auto-accept`）**：
  - `run-03-equiv`：暴露时钟随机种子、动态 OpenMP 调度与 `dynamicRefineFvMesh` 屏蔽静态网格快路径问题；
  - `run-05-det-equiv`：切换 `staticFvMesh` + `seedNumber 12345`，确认 `ShareMeshPages`/`CellFacesCsr` 真实触发、2 线程 OpenMP 8 次运行全 `rc=0`、`dsmcInitialise+` 逐粒子一致（`1,306,283 == 1,306,283`）；
  - `run-06-bitexact`：1 线程固定种子实现 4 组 286 项物理/计数/12 T3 文件/440 processor 文件/4 ParMETIS 输入 100% 逐字节一致，仅 `StepTrace` 墙钟列按旧严格口径报 2 项 FAIL；
  - `run-07/08` → `run-09-auto-accept`：定位基线 `0x21b4c8` `icpc` `cmpnltpd` 在 `FOAM_SIGFPE` 下的第 30 步 FPE，补齐 105 步非强制多窗 `Case E`；同环境配对 36/36 全通过（含 2 负样本），附加组 `candidate_sigfpe` 0 异常通过全部物理采样但因墙钟 `K` 整数变化致被拒提案数不同记 1 项 `FAIL`。
- **2026-12-09｜Sol 独立只读终审（2 轮收口）**：
  - 第 1 轮（`--review`）：源码 8 条硬约束 + MPI/OpenMP/内存安全 0 阻断缺陷，仅报 `StepTrace` 墙钟口径与缺少非强制多窗 `AcceptCheck` 两项证据阻断；
  - 第 2 轮（`--recheck`）：确认上轮 2 项阻断均已闭合、0 新增源码回归，因附加组 `candidate_sigfpe` 归档仍记 1 项 `FAIL` 且缺少该附加组逐 rank ParMETIS 输入排除唯一归因，按严格门禁如实收口为「未通过」，交由用户决定合入主树或先推 `bjm8` 独立验证。
- **2026-12-09｜`bjm8` 独立验证目录构建与 `pal-phd` / `50w` A/B 短冒烟（`plan v1.3`）**：
  - 由 Astra 编写单入口可恢复控制器 `results/controldict-cleanup-20261209/bjm8_smoke.py`（严格隔离于 `$D/frozen/controldict-cleanup-20261209/`，支持 `submit`/`status`/`collect`/`wait-and-collect`/`--dry-run`）；
  - `bjm8-smoke-02`（Job `6418079`，节点 `m4cm1102`）：4 目标在计算节点零错误编译通过并校验完 SHA-256 与 6 项动态库；`pal_baseline` 150 步退出 0 但在第 150 步撞上模板 `minRemainingSteps=50` 跳过执行导致脚本中止；
  - `bjm8-smoke-03`（Job `6418666`，节点 `m4cm0503`，3 分 56 秒 `COMPLETED`，`batch_exit=0`）：步数调为 `pal` 220 步 / `50w` 160 步后 4 组全 `exit=0`、`stuck=0`、`published.before/after` 6/6 OK；Sol 独立比较器（含 3 负样本自测）确认判据 1、2、4 与发布校验全部通过，判据 3 仅记两处非源码偏差（`pal` 16 rank 实测 `StepTrace` 23 列 vs 任务指令误写 11 列；`50w` 未改模板默认未开 `CellFacesCsr` 与流式写盘，基线与候选均为 0 次）。
- **2026-12-09｜合入主树、集成验证与清理收口**：按拍板 `dc-20261209-controldict-final-merge-v1` 将补丁合入本地主工作树（`git diff` SHA-256 与补丁逐字节一致），主树 6 目标编译 `rc=0`（`dsmcFoam+` `02063cba...`、`dsmcInitialise+` `03412e4d...`），主树静态复验 89/89 零残留、9/9 保留键完好，60 步 MPI 集成冒烟通过（`1,447,702` 粒子 / `0.001573854135` 总能量 / `stuck=0` / `440` 文件 / `MeshShare_replaced=24`）；已清理本地 `.worktrees/controldict-cleanup` 并由 Sol 清理远端 `$D/frozen/controldict-cleanup-20261209`（释放 `850 MiB`，删后 `published.sha256` 6/6 OK、`deploy-*` 16/16 完整）。
