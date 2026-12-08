# `hyStrath_dlb` (`dsmcFoam+`) 动态负载均衡（DLB）优化总结报告（`dlb_further_opt` §0–§47 及 `tpds-dlb` T1/T2 收口）

- **日期**：2026-12-08
- **审核与验收总状态**：**`bjm8:$D` 生产发布验收通过（据部署回执 Job `6357631`，发布时点 `6/6`、`66/66`、`4/4` 清单及双模式冒烟全绿）；Sol `v4-frozen` 本地只读二轮复审裁决为「未通过」（0 业务源码阻断、0 已归档实测数据阻断，仅余测试辅助脚本 `compare.py`/`jobctl.py` 对括号列表内分号与 OpenFOAM 正则引号键的极端合成词法反例防御未闭合，见 §4）**。
- **适用仓库与版本身份**：
  - **本地主仓库**：`/home/superxcx/code/OpenFoam/OF-1706/hyStrath_dlb`（分支 `v1706-dlb` @ `026e62b6` `V-1.13.2`，与本地 `origin/v1706-dlb` 引用对齐；4 个改动业务源码文件与部署回执 `sources.sha256` 逐字节一致；本地现存构建 `dsmcFoam+` 哈希为 `459df55e...`）；
  - **远端生产 `$D`（`bjm8`）**：`/publicfs01/fs1-m8/home/m8s000774/users/xiao_chen_xiang/611/dsmcFoamPar/v1706/dlb-new`，据发布回执（Job `6357631`，2026-12-08，发布节点 `m4cm0904.para.bscc`）通过 `flock` 互斥锁 + 逐文件 `mv -fT` 替换 + 失败自动回滚发布，冻结目录 `$D/frozen/deploy-tpds-dlb-20261208-r2-sngFJX`，线上核心产物 `dsmcFoam+` `39328fc2...`（远端实时队列与目录现存状态**本地无法核实**）；
  - **论文实测补丁 vs 生产发布补丁区分**：
    - 论文证据补丁：`doc/worklog/v2506/report/tpds-dlb/evidence/patch/tpds-dlb-vs-prod.patch`（SHA-256 `ac1656b5...`，对应隔离树 `.worktrees/tpds-dlb` @ `2e41f8a5` 与远端论文候选 `dsmcFoam+` `1d8fd91e...`，保留原 `replicatedMeshDLBAcceptCheck` 默认 `true`）；
    - 生产发布补丁：`doc/worklog/v2506/report/tpds-dlb/evidence/patch/tpds-dlb-prod-defaultoff.patch`（SHA-256 `81aa86fd...`，按实测风险将 `replicatedMeshDLBAcceptCheck` 全部 3 处默认值显式翻回 `false`）；
  - **本轮红线遵守情况**：`tpds-dlb` 改动严格限定于本仓 4 个源码文件，未触动外部 `../OpenFOAM-v1706` 公共库与本地只读参考仓 `/home/superxcx/code/DSMC/dsmcFoam++/hyStrath_xcx`（全周期远端只读模板完整性**本地无法核实**）。

---

## 1. 核心结论与总体成效

本项目 DLB 优化横跨前期热路径与分区机制攻坚（`dlb_further_opt.md` §0–§47）、大规模启动/分区内存减负（`memory_opt.md` §35–§36），直至面向 IEEE TPDS 投稿的因果归因与两级门控验证闭环（`tpds-dlb` T1/T2，共 13 个 Slurm 作业：含 2 次前置构型失败、1 次求解器 26/26 成功但末脚本因未触及恢复窗退出、及 10 个 `COMPLETED 0:0` 作业），最终围绕 **`replicatedMesh` + ParMETIS + `MPI+OpenMP`** 的四大核心问题——**DLB 自身执行与迁移瓶颈、ParMETIS 重映射暴涨的因果归属、触发/成本记账/接受门控的失真与饥饿风险、以及跨算例与大规模下的可部署默认策略**——形成可验证、可回滚、边界透明的工程与论文双闭环。

### 1.1 关键量化里程碑（严格区分实测口径、历史累计口径与离线对标口径）

> **口径声明**：下表所有数值均直接取自各阶段原始档案或离线评测结果；不同阶段、不同二进制、不同计时量（`total_loop max` / `solver real max` / `full evolve max`）与不同算例的收益**严格分列**，严禁跨阶段相加或将离线模型输出混作实测净加速比。

| 优化阶段 | 核心内容 | 实测规模与基准 | 核心量化成效（标明指标与口径） | 正确性与边界结论 | 上线状态 |
|---|---|---|---|---|---|
| **阶段一：基础修复与热路径闭环（`dlb_further_opt` §0–§15）** | F1–F5（DLB OMP 化、位图化、两次挂死根因修复）；`back-off` 与墙时触发；`post/build` 缓存与 OMP 化；`positiveWeight` + `ubvec=1.01` | 13M/1200w / 100w / 500w（`bjm8` 历史实测） | 13M 级首个 DLB **整步**历史记录从 `2617 s → ~30 s` 量级（论文对标表仍列原日志待核）；同窗 `build −57%`、`post −25%`；粒子零滞后失衡 `1.48 → 1.03` | 历史 1200w 生产配置曾完成 40,000 步长程（不直接继承给当前新版）；建立同 run 反事实与同窗口统计纪律 | **已上线** |
| **阶段二：1200w 分区与迁移攻坚（`dlb_further_opt` §16–§36）** | 真 `AdaptiveRepart` + `k=15` 反空格子倾倒；per-thread **64 槽 arena 弹仓**（将批量加锁频次降至 `1/64`）；**DLB 编年 §36**（零拷贝有序表 & 有界缓冲复用）；提案接受门初版 | 1200w 圆柱绕流（`12×48`，500 步，旧二进制） | **弹仓单项最大收益**：unpack 从 `2310 → 252 ns/parcel`（**提速约 9.2 倍**），deser `159.3 → 29.4 s`，`total_loop max` 降 **25.2%**（`786.2 → 588.1 s`）；横跨配置与二进制的历史累计 `883.8 → 579.6 s`（`−34.4%`，非单一 DLB 净收益）；弹仓后 3×3 `accON 598.10` vs `accOFF 639.13 s`（三次均值 `−6.4%`）；DLB 编年 §36 因配置内散布达 `5.9%`，端到端小收益不可分辨 | 确认 `comm/residual` 主体为 BSP 到达偏斜空闲；`lazyFieldCalculation` 因生产必有场输出已彻底回退删除 | **已上线**（`AcceptCheck` 默认已于 `V-1.13.2` 翻回 `false`） |
| **阶段三：跨算例复验与重路线证伪（`dlb_further_opt` §37–§47 & `offload`）** | `pal-phd` 跨算例复验与 `CellWeight` 扫参；§45.16 单元成本可迁移性单次干预；`move/sample` offload 与 `LB4OMP` 探索 | `pal-phd`（`16×4`） / 500w（`24×8`） | 首次暴露 `AcceptCheck` 迁移预算/预测器在 `pal-phd` 致分支卡死（`AcceptCheck false` 阶段最快 `1319.3 s`，随后 `k=5` 实测 `1250.4 s` 为已测点最低、未作重复统计最优性证明）；`k` 不跨算例迁移（1200w `k=15` vs `pal-phd k=5`）；§45.16 单次干预使全局最大 rank work `253.07 → 112.76`，但 §45.17 静态加权回归；`move offload` P3/P4 净负、`sample offload` S1 乐观池仅 `0.005% gate` 关闭；`LB4OMP` 因 runtime `+4%` 税与噪声回退 | 淘汰高耦合重路线，后续聚焦轻量因果归因与门控闭环 | 有效诊断保留，负收益分支全数回退/关闭 |
| **阶段四：大规模启动与 DLB 内存/通信协同（`memory_opt` §35–§36）** | `InitialVolumeWeights` 体积加权初分区 + 批间压缩；2A 初始 METIS 仅 r0 建 CSR；**内存专项 §36**（T4a `globalVWgt` 懒分配 + T5a-lite `MPI_IN_PLACE` 归约） | 500w（`2N 8×48`，3×3）<br>+ 5000w（`6295073` 叠加 2B 同节点单对） | `InitialVolumeWeights` 压平初填极比（`4.624×→1.004×`），500w 最重 rank HWM `−22.0%`、`real −9.89%`；2A 实省 5000w 启动 CSR `−11.459 GiB`；内存专项 §36 使 500w 3×3 clean `DLB wall max −3.73%`、5000w 叠加 2B 同节点单对 `dlb_wall_max` `57.53 → 55.01 s`（`−4.37%`） | 50w 四臂 416/416 逐字节一致；5000w 物理差 `<0.0011%` | **已上线**（`Sec35` / `Sec36 r2`） |
| **阶段五：`tpds-dlb` T1 重映射因果归因（C3(b)）** | 求解器零侵入转储 ParMETIS 真实入参 + 同库（`libparmetis.so` `idx32/real64`）只读 PLT tap 离线重放（`raw / A1 / A2 / B1 / B2 / C-iso / S1–S3`） | 50w 步 30/35（`6338435`）<br>+ 500w 步 100（`6345487`） | **3/3 采样 `AdaptiveRepart` 事件 `C_ISO_TAP_VERIFIED`**：均 100% 恢复 `raw_proposal` 迁移规模，实证 3 事件的外层 remap 否决收益全源自 ParMETIS `ParallelReMapGraph` 连续 `vtxdist` 覆盖——50w `15,258→379,861→15,258` 与 `1,066→378,854→1,066` 格；500w `933,514→4,418,594→933,514` 格（`−78.9%`）、`39.88M→126.09M→39.88M` 粒（`−68.4%`）、最大单 rank 发 `37.35M→16.55M`（`−55.7%`）；500w `B2` 对应 `B1-coupled`（额外否决 0%，另有不同 `B1-uncoupled`）；KM 与 PLUM greedy 目标值 100% 相同 | 开/关 tap 逐位一致；500w `itr=1` 相对 `itr=1000` 省粒 `13.4%` 但边割恶化 `+27.5%`；S3 公式估算的字节代理 `vsize` 仅改 `A2` 迁移粒子 `−0.27%` | **求解器钩子已合入**（默认关闭 dump）；离线重放器留存于本地忽略目录 `results/tpds-dlb-20261207/` |
| **阶段六：`tpds-dlb` T2 门控双修复、全链成本与 `pal-phd` 3,000 步实证（C3(c)）** | 修复 `SkipPostDiag` 致工作基线静默失效；双账本四项后置成本；50w/500w/`pal-phd` clean+trace+离线 A060/SAR/Zhai/DP；**`AcceptCheck` 默认翻回 `false` 上线** | 50w（500 步 3×5）<br>500w（250 步 3 trace + 3 对 clean）<br>`pal-phd`（`16×4`，3,000 步 3×3 clean + 3 trace） | ① 四项后置成本占比（所采事件**分项 MAX 之和 / 整次 MAX**）：50w `92.5%`（`0.266/0.287 s`），500w 含转储 `30.0%`（`1.804/6.004 s`）、零转储 `30.5%`（`1.745/5.723 s`）；<br>② 50w clean 最慢 rank `real` 中位数：`G0 218.33 s` → `G1 194.69 s`（`−10.8%`）→ `G2 196.61 s`；开启 `AcceptCheck` 退化至 `G3 203.93 s`（vs `G1 +4.75%`）、`G4 202.98 s`（vs `G1 +4.26%`，固定 `back-off=on` 对比 `G2 +3.24%`）；离线对标（给定 `G0` 轨迹与重置模型）：A060/SAR `202.08–206.23 s`、DP `194.68–196.45 s`；<br>③ 500w 3 对 250 步 clean 均 0 提案，本样本未见一致方向（`real` 配对差 `−1.79% ~ +1.24%`）；<br>④ `pal-phd` 3,000 步 clean：`P-bo`（9–10 换主、0 跳过）`solver real max` 中位数 `341.04 s` vs `P-off 342.52 s`（中位数比 `−0.43%`，三对逐对中位数约 `−1.52%`）；`full evolve max` 中位数 `326.01 / 327.22 s`（与给定轨迹零转储残余模型离线 DP `325.37 s`、A060/SAR `350.47 s`、Zhai `345.55 s` 同轴数值对照）；`P-both`（组合开启 `AcceptCheck+BackOff`）4/4 组连续拒绝 6–9 次致换主饥饿，`solver real max` 中位数 `423.28 s`（vs `P-off +23.58%`），同期 `back-off` 触发 27–45 次跳过与 4–7 次恢复探针 | 50w V1 225/225 逐字节一致，旧版反例 0 行 → 候选 1 行；`pal-phd` 12/12 `stuck=0`，最大粒/能差 `0.036634% / 0.024865%`；**据此将 `AcceptCheck` 默认翻回 `false` 上线** | **已合入 `V-1.13.2` 并发布 `bjm8:$D`（Job `6357631`）** |

### 1.2 核心机制突破与工程认知闭环

1. **ParMETIS 外层重映射（`greedyOverlap`）收益的同事件因果定论**：在 50w（步 30/35）与 500w（步 100）共 3 个真实 `AdaptiveRepart` 采样事件中，外层重映射 100% 恢复了进入 `ParallelReMapGraph` 前的 `raw_proposal` 迁移规模，证明其否决收益全部源自抵消 ParMETIS 内部以连续 `vtxdist` 切片为参考标签覆盖非连续 `cellOwner_` 的错位污染；且在 3 事件上 PLUM 贪心与 Kuhn–Munkres 全局最优指派目标值 100% 相同。
2. **双账本完整成本不可省略四项后置重建开销**：以 `(eventNumber_, eventOwnerVersion_)` 精确绑定自动换主事件，在 `dsmcCloud.C`、`dsmcVolFields.C`、`dsmcReplicatedMesh.{H,C}` 间采集并归约 `collState`（碰撞态迁移）、`postOcc`（占用重建）、`postCompact`（arena 压缩）、`accMig`（宏观累计迁移）。按所采事件的**分项 MAX 之和 / 整次 MAX** 计，这四项占 50w `C_full` 的 **92.5%**，在 500w 仍占 **30.0%–30.5%**。
3. **为何必须将 `replicatedMeshDLBAcceptCheck` 默认翻回 `false`**：
   - 修复 `SkipPostDiag` 静默失效并补齐四项后置成本后，当前三通道+按 cell 残差传递的接受门预测器（`a·N + b·β·ΣN² + c·C + resid`）在演化流上暴露系统性风险：50w 瞬态流 `G3`/`G4` 分别较 `G1` 慢 `+4.75%` / `+4.26%`（`G4` 较同 `back-off` 的 `G2` 慢 `+3.24%`）；`pal-phd` 3,000 步 `P-both` 在 4/4 组中因预测负收益（`Wmax_pred_new > Wmax_old`，`gain = −0.40 ~ −63.37 s`，含早期 `migFrac = 0.088–0.139` 提案）连续拒绝 6–9 次，导致换主饥饿（相对 `P-off` 的 `solver real max` `+23.58%`）；
   - 因此生产基线（`V-1.13.2`）采取更稳健默认：**`replicatedMeshDLBAcceptCheck` 默认 `false`**（保留 `replicatedMeshDLBAcceptIncludeFullCost=true` 与修复后的基线解耦），仅在目标算例经当前版本严格单变量 A/B 验证收益且无连续拒批后按需显式开启。
4. **BSP 同步空闲与并发锁是执行层真正主因**：`comm` 与 `residual` 大头本质是工作失衡在集合通信屏障（`sizeX`、`updateParticleCounts`）上的同步空等；per-thread 64 槽弹仓将 48 线程突发分配的全局自旋锁加锁频次压低至 `1/64`，带来执行层最大单项提速（unpack 提速约 9.2 倍、循环降 25.2%）。

---

## 2. 技术体系与四大 DLB 战场演进脉络

### 2.1 观测、重放与离线对标基础设施

- **同 run 反事实与同位口径（`dlb_further_opt` §23 / §31）**：在单次运行内对同一分区并行计算双标签以规避跨运行 `±3%` 噪声；将 `residual` 修正为“各 rank 先减自身四相位再做全局 `MAX` 归约”，消除跨 rank `MAX` 直接相减的假象。
- **T1 同库只读 PLT tap 离线重放器（`parmetis_remap_replay.cpp`，存于本地忽略目录 `results/tpds-dlb-20261207/`）**：配合已合入求解器的 `replicatedMeshDLBParMetisDump` 零侵入导出真实入参，离线链接线上同一 `libparmetis.so`（`idx32/real64`），在进入 `ParallelReMapGraph` 前无侵入截取 `raw_proposal`，定量拆解 `raw / A1 / A2 / B1-coupled / B1-uncoupled / B2 / C-iso / S1(KM) / S2(itr) / S3(byte-proxy vsize)`。
- **T2 步末净本地轨迹与离线评测器（`replicatedMeshDLBStepTrace` + 本地 `results/tpds-dlb-20261207/eval_a060_offline.py`）**：每步末按 rank 扣除 DLB 事件阶段净本地贡献并记录轨迹，配合独立参数推导的离线评测器在“完全重置”与“实测残余失衡 $u_{\text{post}}$”双重置模型下与 A060/SAR、Zhai 阈值法及事后最优 DP 做同轨迹数值对照。

### 2.2 四大核心 DLB 战场突破

1. **战场一：分区算法、权重行为与重映射因果（§15–§23 → T1）**
   - 修复空格子零权重与 `ubvec=1.01`，淘汰 PartKway 混合倾倒，确立纯 `AdaptiveRepart`；
   - 实测 `replicatedMeshDLBCellWeight`（`k`）双支响应曲线并确认其算例相关性（1200w `k=15`，`pal-phd k=5`）；
   - 通过 T1 离线重放完成 3 个真实采样事件的 `greedyOverlap` 重映射 100% 因果定论及 KM/greedy 目标值等价核验。
2. **战场二：触发机制、双缺陷修复与两级门控（§5–§7 / §21 → T2）**
   - 落地前一步净墙时触发度量（`max(wall − wait, 0)`）、最小步距（`MinGapSteps`）、粒子门槛（`ParticleGate`）与徒劳退避（固定跳过 `SkipChecks` 次合格检查 + 失衡超 `ImbalanceThreshold × Escalate` 安全阀提前放行 + 窗口耗尽恢复探针）；
   - **T2 修复 1（常驻生效）**：将 `dsmcLastDLBWallCum_` / `dsmcLastDLBWaitCum_` 窗口基线更新从 `needPostDiag` 解耦，根治关闭换主后诊断（`SkipPostDiag=true`）时 `AcceptCheck` / 有效 `workFeedbackK` / `cellCost observe` 静默失效；
   - **T2 修复 2（`replicatedMeshDLBAcceptIncludeFullCost=true`）**：区分采集门控 `measureEvents_ = stepTrace_ || diagCosts_ || (includeFullCost_ && acceptCheck)`、门内历史边际成本（有完成样本时启用）与离线整次关键路径成本，确保四项后置重建开销完整入账；
   - 基于 50w 与 `pal-phd` 3,000 步实测证据，在 `V-1.13.2` 中将 `replicatedMeshDLBAcceptCheck` 默认值翻回 `false`。
3. **战场三：迁移热路径与分配并发（`dlb_further_opt` §4 / §24–§26 / §36）**
   - F1–F5 修复 DLB 串行热点与两次挂死；
   - per-thread 64 槽 arena 弹仓保住全局 arena 内存边界的同时消除 48 线程突发锁风暴（unpack 提速约 9.2 倍，整步循环降 25.2%）；
   - DLB 编年 §36 实现零拷贝有序表接管（`replicatedMeshMigTakeOrdered`）与有界迁移缓冲复用（`replicatedMeshMigReuseBuffers`），并留下“arena 临界区内严禁加任何工作”的并发铁律。
4. **战场四：大规模启动与 DLB 内存/通信协同（`memory_opt` §35–§36）**
   - `replicatedMeshInitialVolumeWeights` 消除启动期负载极度不均（500w 最重 rank HWM `−22.0%`、`real −9.89%`）；
   - 2A 仅 rank 0 建初始 METIS CSR（5000w 实省 `11.459 GiB`）；
   - 内存专项 §36（T4a + T5a-lite）削减 DLB 分区期冗余分配与归约缓冲（500w 3×3 clean `DLB wall max −3.73%`，5000w 叠加 2B 同节点单对 `dlb_wall_max −4.37%`）。

---

## 3. 已排除、回退、证伪与延期方案复盘（避坑资产）

| 方案 | 最终决策 | 实测 / 架构依据与核心教训 |
|---|---|---|
| **默认启用三通道+残差 `AcceptCheck`** | **默认翻回 `false`（显式可选）** | 50w `G3/G4` 较 `G1` 慢 `+4.75%/+4.26%`；`pal-phd` 3,000 步 `P-both` 4/4 组因负预测收益连续拒批 6–9 次致换主饥饿（`+23.58%`）。且放宽迁移比例不能修复负预测收益。 |
| **`ncon=2` cell 数第二约束（§16/§2.A1）** | **未运行（用户否决）** | 压缩 ParMETIS 自由度且事后分析真实 cell 税仅 `~34 ns/cell`，价值近零。 |
| **碰撞代理第二权重（§9.3）** | **证伪关闭** | 实测 `wall +18 s` 且分布畸变；碰撞热点非 wall 主瓶颈（`~0.03 s/步`）。 |
| **物理权重（`runtime-β` 二次项 / §10 cost model）** | **证伪关闭** | 纯物理 `base=1.1` 致空格子倾倒回归（`4.16M cells`、`1023 s`）；§10 file-static cost model 固定项占 74% 致分区回归 `+51%–+275%`。 |
| **per-rank 反馈 `k` / 趋势 `rankK`（§20 / §44）** | **保留关闭（默认 `false`/`off`）** | 控制器虽收紧 `spread`，但推高缓存与总功（`ΣW_r +11%`、`gate +3.7%`）；§44 趋势 `rankK` 500 步墙钟中性。教训：**总功不是分区不变量**。 |
| **粒子感知 remap（`α=1` 加权 `greedyOverlap`，§23）** | **历史样本零增益（默认键仍为 `1.0`）** | 历史 1200w 8 事件 × 2 run 同 run 反事实逐位相同（`particle reduction = 0.0000`），home-rank overlap 结构主导 argmax；注：源码 `replicatedMeshDLBRemapParticleWeight` 默认值仍保持 `1.0`。 |
| **`lazyFieldCalculation`（§28）** | **已彻底回退删除** | 仅对无计划输出测试配置降 `19.6%`；生产必有计划场输出，默认开启会静默改变语义。 |
| **每步 `move` offload & 跨步 `sample` offload** | **P5 / S1 门控关闭** | `move offload` P3/P4 实测净负；`sample offload` S1 严格块级配对乐观池仅 `~0.005% gate << 3%`。 |
| **`LB4OMP` 接入 `Cloud::move`** | **已外科式回退** | `move −8%~11%` 但替换 runtime 自身引入 `+4%` 税，端到端落入 `0.2%–2.6%` 噪声带。 |
| **T3（`cellCostQ_` 单元块实测成本 DLB）** | **延期（本轮排除，论文后按需）** | 需先修通 `cellCostQ_` 清窗/切片两处通路与多 rank `weighted` 拦截，再做集群 3+3 同节点 A/B 验证（收益待实测，不预估无实测区间）。 |
| **T6（高 MPI rank 数 `P` 通信与 `Allgather` 拆解）与 T7（`unifymove` 后线程尾差摸底）** | **延期（本轮排除，论文后按需）** | T6 以 `P = 256–400` 等高 rank 数为候选测点（须与每 rank 线程数分开记账）；T7 需先低成本测出真实线程尾差再决定是否动原生块调度。 |

---

## 4. 质量保障、协议放行与严守“未验证”红线

1. **正确性与回归防线**：
   - **逐字节回退**：50w V1 `prod-fallback` vs `cand-fallback` 225/225 物理产物 `cmp_exit=0`；
   - **反例与后置成本验收**：同条件配对实证旧 `$D` 开 `SkipPostDiag=true` 致第 2 事件 `AcceptCheck` 静默失效（0 行），候选修复后 `needWorkBaseline=1 needPostDiag=0` 正常输出 1 行，且 4 项后置成本全 `executed=1`；
   - **大规模与长稳态守恒**：50w 26/26 求解器臂、500w 9/9 臂、`pal-phd` 12/12 臂均 `exit=0, stuck=0`；clean 臂均 `NOMEMPROF=1` 0 诊断泄露；末态粒子与总能量偏差均在严格容限内（500w `<0.0018%` / `<0.0037%`，`pal-phd` `0.036634%` / `0.024865%`）。
2. **作业实况与显式协议放行（Zero Silent Waivers）**：
   - 13 个 `tpds-dlb` 作业中，前 2 个（`6328198`、`6334517`）为前置 ABI/探针构型失败，`6338435` 求解器 26/26 全成功但作业末脚本因 50w 未触及恢复窗退出 `FAILED 1:0`，其余 10 个均 `COMPLETED 0:0`；
   - 两项非代码缺陷类口径放行均经用户决策卡签批并固化于 `doc/worklog/v2506/report/tpds-dlb/evidence/user-waivers.json`：
     - `W-50W-G4-WINDOW`：放行 50w `j12-50w-all-r2` 的 `G4` 恢复探针窗检查及 `gate.json` 前置条件（500 步瞬态流自然触发仅 2 次，客观未达退避门槛）；
     - `W-500W-250STEP-PARALLEL6`：放行 500w 步数由 500 步收紧至 250 步并拆为 6 个并发 2 节点作业（设计预算覆盖首/次触发评估；实际 2 个活动 trace 各观测 1 次换主，6 个 clean 臂均 0 提案）。
3. **Sol `v4-frozen` 本地只读终审诚实记账（两轮封顶）**：
   - 全部 4 文件业务源码静态与完整性审查、全部 13 个作业归档证据、离线参数独立重算及 JSON+CSV 同步篡改拦截均已通过；
   - 上轮词法器引号伪注释漏洞已闭合，二轮 `--recheck` 裁决仍为**未通过**——仅余测试辅助脚本（`compare.py`/`jobctl.py`）对“括号列表内分号 + OpenFOAM 正则通配引号键”的极端合成反例防御未闭合（**0 业务源码与归档实测数据阻断**）。
4. **严格不可越界的 5 项“无法验证”边界（论文与对外汇报红线）**：
   - `pal-phd` `P-bo` 独立臂全部 9–10 次换主均有效（0 徒劳事件），其独立徒劳跳窗/恢复探针闭环标「无法验证」（`back-off` 跳窗与恢复探针在 `P-both` 4/4 组完整观测）；
   - `pal-phd` 未单列 `P-acc-only` 对照臂，`P-both` 的正反馈因果及相对关闭 `back-off` 的净调用降幅标「无法验证」；
   - `P-bo` vs `P-off`（3 组配对）的统计等效性标「无法验证」；
   - 500w 三对 250 步 clean 均 0 次自然触发，不可宣称 500w 主动门控 clean 加速比；
   - 500w 全部 9 臂与 `pal-phd` 全部 12 臂因模板跳过全局碰撞归约（`Collision global reduction skipped`），全局碰撞数 `<0.10%` 标「无法验证」。
5. **生产发布与故障自愈双实证（据部署回执）**：
   - `r1`（Job `6357100`）因 50w 模板无 `0/` 目录在冒烟步触发 `trap` 自动回滚，独立复核确认 `$D` 无损回到 `Sec36 r2`；
   - `r2`（Job `6357631`）采用 `flock` + 逐文件 `mv -fT` 替换完成发布，双次回滚 `--self-test`、6/6 核心产物、66/66 全量清单、4/4 源码 SHA-256 及计算节点双模式冒烟（`default-off acc_lines=0`、`explicit-on acc_lines=1`）全绿。

---

## 5. 当前 DLB 体系残余边界与下一阶段方向预览

在当前 **`V-1.13.2`（`tpds-dlb r2`）** 基线下，后续重点清晰分为两层：

1. **论文收口优先（当前主线）**：基于已冻结版本与全量证据改写 `paper/raw/large-scale/TPDS_manuscript_draft_v0_20260923.md`（`v0 → v1`），并补齐 TPDS 硬缺口——同硬件**上游原版 `dsmcFoam+`** 与**标准 decomposed MPI** 两类外部基线、强/弱扩展曲线、复制内存边界拟合图、实际 rank 数下 `Alltoall/NBX` 对比及物理误差定量表（注：`2r×96t` 拓扑与新版 5000w 作业均属本轮排除项；历史 `Sec36` 的 5000w 实测可按对应口径引用）。
2. **后续工程优化（按需、论文后推进）**：按 ROI 依次为——① **T3**（修通 `cellCostQ_` 清窗/切片与多 rank `weighted` 入口，实测验证单元块实测成本分区权重，区分分区权重与接受判据）、② **T7**（先低成本测 `unifymove` 后真实线程尾差）、③ **T6**（面向高 MPI rank 数如 `P = 256–400` 候选测点的每步通信与粒子计数 `Allgather` 拆解）。

> 详细的生产基线哈希清单、一键回滚步骤、源码核对版 `controlDict` 常用开关手册、运维红线与路线图，请见配套交接文档：[20261208-dlb-optimization-handover-report.md](./20261208-dlb-optimization-handover-report.md)。
