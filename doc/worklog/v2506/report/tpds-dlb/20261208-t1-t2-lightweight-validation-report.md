# `tpds-dlb`｜正式交付报告（T1 重映射因果归因 + T2 两级门控修复与离线对标，50w / 500w / `pal-phd`）

- **报告日期**：2026-12-08
- **对应冻结计划**：`doc/worklog/v2506/plan/tpds-dlb/20261207-t1-t2-lightweight-validation-plan.md`（`v4-frozen`）
- **显式协议放行台账**：`worklog/log/tpds-dlb/user-waivers.json`（`W-50W-G4-WINDOW`、`W-500W-250STEP-PARALLEL6`）
- **Sol 本地只读终审状态（`v4-frozen` 两轮封顶）**：**未通过（0 业务源码阻断；全部 50w / 500w / `pal-phd` 13 个作业归档证据、离线模型参数独立重算、JSON+CSV 同步篡改拦截与 4 文件源码完整性均已通过；上轮引号伪注释漏洞已闭合，仅余 `compare.py` / `jobctl.py` 词法器对括号列表内分号与 OpenFOAM 正则引号键的极端合成反例防御未闭合，见 §4）**

---

## 一、总效果及适用版本

- **实测版本与部署版本**：**已按用户指令合入本地主树并发布至 `bjm8` 生产 `$D`（相对论文实测补丁仅多 1 处显式拍板改动：将 `replicatedMeshDLBAcceptCheck` 全部 3 处默认值由 `true` 改为 `false`）**。
  - **论文数据实测版本**：隔离工作区 `.worktrees/tpds-dlb`（基于 `2e41f8a5`，4 文件补丁 `tpds-dlb-vs-prod.patch` SHA-256 `ac1656b57d7abfcbd183c10bb5a598305d04efbe02c20708f2a531f6d60a3ee8`，候选 `dsmcFoam+` `1d8fd91e...`、`libdsmcFoam+.so` `73e96965...`、`libparmetis.so` `c46112f2...` / `idx32/real64`），原工作区保持冻结未改动；
  - **当前主树与 `bjm8` 生产 `$D` 部署版本（Job `6357631`，2026-12-08）**：本地主树 `v1706-dlb`（`HEAD = 5061b9f7`，仅 4 个业务源码文件为未提交工作区修改，未执行 `git commit/push`）与 `bjm8:$D` 逐字节一致，发布补丁 `tpds-dlb-prod-defaultoff.patch` SHA-256 `81aa86fd9e67050e3b620b6a3c706c3633e5059beae4b32d0aa48cc47a778068`，线上核心产物 `dsmcFoam+` `39328fc2...`、`libdsmcFoam+.so` `c33e273a...`、`dsmcInitialise+` `abd79f84...`，已通过双次回滚 `--self-test`、66/66 全量清单与计算节点双模式冒烟（`default-off` `acc_lines=0` + `explicit-on` `acc_lines=1`），一键回滚脚本见 `$D/frozen/deploy-tpds-dlb-20261208-r2-sngFJX/scripts/rollback-deploy.sh`（回执：`doc/worklog/v2506/report/tpds-dlb/evidence/patch/deploy-receipt-bjm8-20261208.json`）。
- **核心成效与必验项计数**：
  - **T1 / C3(b)（通过，限 3 个真实 `AdaptiveRepart` 采样事件）**：50w 步 30 / 步 35 与 500w 步 100 均命中 `C_ISO_TAP_VERIFIED`（开/关只读 PLT tap 逐位一致），**实证 100% 的外层 greedy-overlap remap 否决收益（50w 96.0%–99.7% 单元 / 96.4%–99.7% 粒子；500w 78.9% 单元 / 68.4% 粒子 / 最大单 rank 发 −55.7%）全部源自 ParMETIS 内部 `ParallelReMapGraph` 以连续 `vtxdist` 为基线覆盖原对齐标签**；Kuhn–Munkres 最优指派与 PLUM 贪心在全部 3 事件上目标值 100% 相同；`itr` 与真实字节 `vsize` 敏感性全部量化。
  - **T2 代码修复与全链成本（50w V1 6/6 通过 + 500w 实测通过）**：`prod-fallback` vs `cand-fallback` 225/225 物理产物 `cmp_exit=0`；实证旧生产 `$D` 开 `SkipPostDiag=true` 致第 2 次事件 `AcceptCheck` 静默失效（0 行 acceptance），候选版修复后 `needWorkBaseline=1 needPostDiag=0` 正常生效（1 行）；补齐的四项后置成本（`collState`、`postOcc`、`postCompact`、`accMig`）在 50w 占 `C_full` 的 **92.5%**（`0.266 / 0.287 s`），在 500w 占 **30.0%–30.5%**（`1.804 / 6.004 s`、`1.745 / 5.723 s`）。
  - **T2 门控消融、长稳态 `pal-phd` 与离线 A060/SAR/Zhai/DP（50w + 500w + `pal-phd` 3,000 步）**：
    - **50w（500 步 3×5 clean）**：`G0 218.33 s` → `G1 194.69 s`（−10.8%，2 次换主，贴近事后 DP `194.68–196.45 s` 且优于离线 A060/SAR 13–14 次触发的 `202.08–206.23 s`）→ `G3/G4 203.93 / 202.98 s`（`AcceptCheck` 保守拒绝第 2 次有益重分区）。
    - **`pal-phd`（10.4 万单元，16×4=64 核，3,000 步 3×3 同节点轮换 clean + 3 trace，零转储 `C_full = 0.0970 s`）**：① **`P-bo` 独立运行零误触发**：9–10 次提案全部有效换主、0 跳过，`solver real max` 中位数 `341.04 s` vs `P-off 342.52 s`（**−0.43%**；启动器 `real` `341.60 vs 343.07 s` 同为 **−0.43%**；`full evolve max` `326.01 vs 327.22 s` **−0.37%**），且与 3,000 步零转储离线残余模型事后 DP（3 次，`325.37 s`）基本重合、大幅优于 A060/SAR（44 次过度触发，`350.47 s`）与 Zhai（18 次，`345.55 s`）；② **`P-both` 4/4 组复现 `AcceptCheck` 连续拒绝与 `back-off` 跳窗/恢复探针**：仅换主 1 次后，线性粒子数预测器因估计负收益（`Wmax_pred_new > Wmax_old`，`gain = −0.40 ~ −63.37 s`，含早期 `migFrac = 0.088–0.139` 提案）连续拒绝 **6–9 次**，导致换主饥饿、rank 最大 `real` 中位数退化至 **`423.28 s`（+23.58%；启动器 `real` `423.85 s` +23.55%；`full evolve max` `406.72 s` +24.30%）**；同时 `back-off` 在全部 4 组真实触发 **27–45 次跳过与 4–7 次恢复探针**，拦截了 `P-both` 自身 **79.4%–81.8%** 的自然触发检查（因未设独立 `P-acc-only` 臂，相对关闭 `back-off` 的净调用降幅标「无法验证」）。
  - **原冻结门槛未通过 / 无法验证 vs 协议放行分列**：
    - **经用户协议放行**：`W-50W-G4-WINDOW`（50w 500 步自然触发仅 2 次）与 `W-500W-250STEP-PARALLEL6`（500w 收紧至 250 步、6 并发短作业）。
    - **原冻结门槛未覆盖 / 无法验证**：① `pal-phd` `P-bo` 独立臂因全部 9–10 次重分区均有效、0 徒劳事件，独立徒劳跳过/恢复探针闭环标「无法验证」（`back-off` 跳窗与恢复探针在 `P-both` 4/4 组完整实测观测）；② `pal-phd` 未单列 `P-acc-only` 臂，因此 `P-both` 的正反馈因果与相对关闭 `back-off` 的实际调用降幅标「无法验证」，`P-bo` vs `P-off` 三轮统计等效性亦标「无法验证」；③ 500w 三对 250 步 clean 均 0 次 DLB 提案（仅测零触发路径无开销漂移）；④ 500w 全部 9 臂与 `pal-phd` 全部 12 臂因模板跳过全局碰撞归约（`Collision global reduction skipped`），全局碰撞差 `<0.10%` 标「无法验证」（末态粒子与总能量误差及 `stuck=0` 全部通过）；⑤ Sol `v4` 二轮 `--recheck` 裁决为**未通过**（0 业务源码与归档数据阻断，仅余测试脚本对 OpenFOAM 括号列表内分号与正则引号键的极端合成反例防御）。

### 有效主张总表（一行串三层）

| 主张 ID | plan 版本 | 基线 run vs 候选 run | 原始证据 / 表 | 结论 |
|---|---|---|---|---|
| **C-T1-50w** | `v2-frozen` | `j12-50w-all-r2`（`6338435`）`cand-t1` 步 30/35 同事件四臂 + `C-iso` | `doc/worklog/v2506/report/tpds-dlb/evidence/50w/replay-e{1,2}.{stdout,stderr}` | `raw_proposal`（`15,258 / 1,066` 格）被 `ParallelReMapGraph` 推高至 `A1`（`379,861 / 378,854` 格，暴涨 `24.9× / 355×`），外层 remap（`A2`）100% 恢复原值；对齐 `vtxdist` 后 `B2==B1`（额外否决 0%）；KM==greedy（`14,649,901 / 15,023,064`） |
| **C-T1-500w** | `v3-frozen` | `j3b-500w-g1-t1-r1`（`6345487`）`G1-trace` 步 100 同事件四臂 + `C-iso` | `doc/worklog/v2506/report/tpds-dlb/evidence/500w/replay-e1.{stdout,stderr}` | 5.822M 格 / 162.8M 粒：`raw_proposal`（`933,514` 格 / `39.88M` 粒）被 `ParallelReMapGraph` 推高至 `A1`（`4,418,594` 格 / `126.09M` 粒，最大单 rank 发 `37.35M`），`A2` 100% 恢复原值（最大单 rank 发 `16.55M`，−55.7%）；KM==greedy（`111,992,303`）；真实 `vsize` 代理仅改 `A2` 迁移粒子 −0.27% |
| **C-T2-V1** | `v2-frozen` | `j12-50w-all-r2`（`6338435`）生产 `$D` vs 候选 6 臂 | `doc/worklog/v2506/report/tpds-dlb/evidence/50w/byte-comparison.json`、`worklog/log/tpds-dlb/j12-50w-all-r2/evidence/archive/{prod,cand}-negative/solver.stdout` | 回退 225/225 物理产物 `cmp_exit=0`；旧版 `$D` 开 `SkipPostDiag=true` 致第 2 事件 acceptance 为 0 行，候选版修复后输出 `needWorkBaseline=1 needPostDiag=0` 并正常输出 1 行；四项后置成本全 `executed=1` |
| **C-T2-50w-Abl** | `v2-frozen` | `j12-50w-all-r2`（`6338435`）500 步 3×5 clean + 5 离线 | `doc/worklog/v2506/report/tpds-dlb/evidence/50w/timing.csv`、`G{0..4}-offline.json` | 50w 最慢 rank `real` 中位数：`G0 218.33 s` → `G1 194.69 s`（−10.8%，2 换主，贴近事后 DP `194.68–196.45 s`）→ `G2 196.61 s` → `G3 203.93 s` / `G4 202.98 s`（1 换主 + 1 拒绝，揭示瞬态流默认 `AcceptCheck` 偏保守）；A060/SAR 离线过度触发 13–14 次（`202.08–206.23 s`） |
| **C-T2-500w-Cost** | `v3-frozen` | `j3b`（`6345487`）+ `j3c`（`6345490`）+ `offline-500w-nodump` | `doc/worklog/v2506/report/tpds-dlb/evidence/500w-nodump/G{0,1,4}-offline.json` | 500w 四项后置成本占整次 `C_full` 的 **30.0%–30.5%**（`G4/150` 零转储 `C_full=5.723 s` 中 `collState 0.052 + postOcc 0.085 + postCompact 0.798 + accMig 0.810 = 1.745 s`）；以零转储 `C_full=5.723 s` 校准 `G0` 轨迹（`275.50 s`），A060/SAR 1 次触发预测 `265.61 s`（完全重置）/ `273.01 s`（残余失衡），DP 为 `244.83 / 258.75 s` |
| **C-T2-pal** | `v4-frozen` | `j5a`–`j5d`（`6352706`–`6352709`）16×4 3,000 步 3×3 clean + 3 trace | `doc/worklog/v2506/report/tpds-dlb/evidence/pal-phd/j5{b,c,d}-pal-clean-p{1,2,3}-r1-timing.csv`、`P-{off,bo,both}-trace-{funnel,offline}.json` | `P-off`（9–10 换主，`solver real max` 中位数 `342.52 s`）与 `P-bo`（9–10 换主、0 误跳过、`341.04 s` / −0.43%）均贴近 3,000 步零转储残余模型 DP（`325.37 s` 对比 `evolve 326.01–327.22 s`），优于 A060/SAR（44 次，`350.47 s`）与 Zhai（18 次，`345.55 s`）；`P-both` 4/4 组因线性预测器负收益连续拒绝 6–9 次致换主饥饿（`423.28 s` / +23.58%，启动器 `real` +23.55%），同时 `back-off` 触发 27–45 次跳过与 4–7 次恢复探针，拦截了该臂 79.4%–81.8% 的自然触发检查 |

---

## 二、保留的有效方法及观测收益

| 方法（开关） | 做了什么 | 观测口径与实测变化 |
|---|---|---|
| **T1 离线重放与只读 PLT 截取**（`replicatedMeshDLBParMetisDump`，默认 `false`；离线 `parmetis_remap_replay` `-DTPDS_TAP`） | 零侵入导出真实调用入参并内嵌 `idx32/real{32,64}` 零偏移差 `graph_t` 前缀，在进入 `ParallelReMapGraph` 前截取原始标签，同事件对比 `raw_proposal / A1 / A2 / B1 / B2 / C-iso / S1–S3` | **同事件离线因果剥离（50w 步 30/35 + 500w 步 100，3/3 事件 `C_ISO_TAP_VERIFIED`）**：`ParallelReMapGraph` 基线错位贡献外层 remap 否决收益的 **100%**（50w 换主 `15,258→379,861→15,258` 与 `1,066→378,854→1,066` 格；500w `933,514→4,418,594→933,514` 格、迁移粒子 `39.88M→126.09M→39.88M`、最大单 rank 发 `16.55M→37.35M→16.55M`）；KM 与 greedy 目标值 100% 相同；500w `itr=1` 相对 `1000` 省粒子 13.4% 但边割恶化 +27.5%；真实字节 `vsize` 仅改迁移粒子 −0.27% |
| **T2 修复 1：`AcceptCheck` / `workFeedbackK` / `observe` 基线解耦**（常驻生效） | 将 `dsmcLastDLBWallCum_` / `dsmcLastDLBWaitCum_` 采集条件从 `needPostDiag` 拆出，关闭诊断打印时仍更新窗口基线 | **50w V1 配对反例实测（`8×1` 40 步）**：生产 `$D` 开 `SkipPostDiag=true` 时第 2 事件 acceptance 为 **0 行**（静默失效），候选版 `needWorkBaseline=1 needPostDiag=0` 正常输出 **1 行**；回退配置 225/225 物理产物 `cmp_exit=0` |
| **T2 修复 2：双账本全链 DLB 成本记账**（`replicatedMeshDLBAcceptIncludeFullCost`，默认 `true`） | 以 `(autoRebalanceCount_, ownerVersion_)` 绑定自动换主事件，借 `H/R` `const` 接口精准计入 `collState / postOcc / postCompact / accMig`，分记门内边际成本与离线整次关键路径成本 | **独立事件实测（单次分项 MAX 与整次事件 MAX）**：50w 步 30 四项合计 `0.266 s`（占 `C_full=0.287 s` 的 92.5%）；500w `G1/100` 四项 `1.804 s`（占 `6.004 s` 的 30.0%）、`G4/150` 四项 `1.745 s`（占零转储 `5.723 s` 的 30.5%）；500w 三对零触发 clean 计时中位数差 `+1.085% real / +0.841% full evolve max`（三对正负交错 `−1.79% ~ +1.24%`，无可见开销） |
| **T2 诊断：步末逐 rank 轨迹与离线 A060/SAR/Zhai/DP 对标**（`replicatedMeshDLBStepTrace`，默认 `false`） | 在 `dsmcReplicatedMesh.H:539`（覆盖 `G0` 首末步）按 rank 扣除事件阶段净本地贡献，配合 `eval_a060_offline.py` 跑双重置模型对标 | **诊断项（clean 臂关闭、0 诊断泄露）**：50w `G0` 500 步离线对比 A060/SAR（13–14 次，`202.08–206.23 s`）、Zhai（4 次，`198.66–204.06 s`）、DP（4 次，`194.68–196.45 s`），与实测 clean `G1`（2 次，`194.69 s`）对应；500w 250 步零转储离线 `G0`（`275.50 s`）对比 A060/SAR（1 次，`265.61 / 273.01 s`）、Zhai（1 次，`267.14 / 272.27 s`）、DP（1 次，`244.83 / 258.75 s`）；`pal-phd` 3,000 步零转储离线（`P-bo-trace` `C_full=0.0970 s`、`residual=0.00741 s`）对 `P-off-trace`（`no_trigger=340.22 s`）残余模型给出 A060/SAR 44 次（`350.47 s`）、Zhai 18 次（`345.55 s`）、DP 3 次（`325.37 s`），而实测 `P-off`/`P-bo` `full evolve max` 中位数仅 `327.22 / 326.01 s` |
| **T2 长稳态机制验证：`back-off` 跳窗/恢复探针与 `AcceptCheck` 风险边界**（`pal-phd` 3,000 步，16×4=64 核） | 在 `ubvec=1.01`、每 50 步检查的 60 个窗口内做 `P-off` / `P-bo` / `P-both` 3×3 同节点轮换 clean + 3 trace 对照 | **受控 3×3 实测（12/12 臂 `stuck=0`，最大粒子差 `0.0366%`、能量差 `0.0249%`）**：① `P-bo` 在有效演进流上 9–10 次提案全部有效换主、0 误跳过，`solver real max` 中位数 `341.04 vs 342.52 s`（−0.43%，未检出退化）；② `P-both` 4/4 组暴露线性粒子数 `AcceptCheck` 预测负收益（`gain = −0.40 ~ −63.37 s`）致连续拒绝 6–9 次与换主饥饿（`solver real max` +23.58% / 启动器 `real` +23.55%），同时 `back-off` 在全部 4 组完整触发 27–45 次跳过与 4–7 次恢复探针，拦截了该臂 79.4%–81.8% 的自然触发检查 |

---

## 三、未触发、放弃或延期的方法及原因

| 项目 | 证据性质 | 说明与原因 |
|---|---|---|
| **默认启用刚性 `AcceptCheck`（线性粒子数收益预测）** | **实测负收益（建议演化流默认关闭或仅作显式可选）** | 50w 瞬态流 `G3/G4` 误拒第 2 次有益重分区（+8.3~9.2 s）；`pal-phd` 3,000 步 `P-both` 4/4 组因线性预测器估计 `Wmax_pred_new > Wmax_old`（负 `gain`）连续拒绝 6–9 次致换主饥饿（+23.58% rank 最大 `real`）。本次先按冻结 4 文件补丁留档，是否翻转源码默认开关交用户另案拍板 |
| **`P-bo` 独立徒劳跳过 & `P-both` 相对 `P-acc-only` 净降幅** | **已实现、本实验设计未触发 / 缺单臂（无法验证）** | 50w/500w 短瞬态窗未达徒劳阈值；`pal-phd` `P-bo` 9–10 次换主全部有效（0 徒劳，验证了零误触发但未触发独立跳过）；`P-both` 完整观测到 27–45 次跳过与 4–7 次恢复探针（占该臂触发的 79.4%–81.8%），但因未单列 `P-acc-only` 对照臂，正反馈因果及相对关闭 `back-off` 的净调用降幅诚实标「无法验证」 |
| **500w 主动门控（`G1 vs G4`）clean 加速比** | **已实现、本算例未触发（无法验证）** | 500w 三对 250 步 clean（`j4a/b/c`）共 6 臂均 0 次自然触发，仅验证了零触发路径无开销漂移与粒子/能量守恒，不可作为 500w 主动门控提速证据 |
| **500w 与 `pal-phd` 全局碰撞数 `<0.10%` 统计等价** | **无法验证（模板跳过全局归约）** | 500w 9 臂与 `pal-phd` 12 臂均打印 `Collision global reduction skipped (rank 0 local diagnostics)`；末态粒子（500w `<0.0018%`、`pal-phd` `<0.0367%`）、总能量（500w `<0.0037%`、`pal-phd` `<0.0249%`）与 `stuck=0` 全部通过 |
| **强/弱扩展曲线、外部基线、`2r×96t` 拓扑、5000w 作业** | **本期明确排除 / 延期** | 按用户指令留待后续冻结版统一执行 |
| **测试脚本 `compare.py`/`jobctl.py` 极端合成 `controlDict` 反例防御** | **因 `v4` 二轮复审封顶停下** | 已闭合上轮 2 处脚本防御项（离线模型参数自推导 + 引号伪注释词法扫描），Sol 二轮 `--recheck` 新检出“括号列表内分号 + OpenFOAM 正则通配引号键”的极端合成反例；仅涉测试辅助脚本，0 业务源码与已归档实测数据影响 |

---

## 四、验证例外、版本基线与证据入口

- **验证例外与剩余风险边界**：① 4 文件业务源码静态审查 0 阻断且通过 50w V1 225/225 逐字节回归（本地留存 `cellOwner` 原物与双清单 + 远端 `cmp` 回执），但尚未合并主树或上线 `$D`；② `eval_a060_offline.py` 的 DP 与策略预测耗时仅对声明的重置模型（完全重置 / 实测残余失衡 $u_{\text{post}}$）与给定轨迹成立，`G1`/`G4`/`P-off`/`P-bo`/`P-both` 轨迹含实测换主后负载演化；③ `P-bo` 独立徒劳跳过、`P-both` 相对 `P-acc-only` 的因果归因、`P-bo vs P-off` 三轮统计等效性、500w 主动门控 clean 收益及 500w/`pal-phd` 全局碰撞数均为「无法验证」，严禁在论文中越界主张；④ Sol `v4` 二轮 `--recheck` 状态如实记为**未通过**（0 源码与数据阻断，仅余测试脚本对括号列表分号与正则引号键的极端合成反例）。
- **版本基线与构建身份**：
  - 本地主树与 `bjm8` 生产 `$D`（2026-12-08 发布后最新基线）：`v1706-dlb` @ `5061b9f7` + 4 文件工作区修改（发布补丁 `results/tpds-dlb-20261207/patch/tpds-dlb-prod-defaultoff.patch`，SHA-256 `81aa86fd9e67050e3b620b6a3c706c3633e5059beae4b32d0aa48cc47a778068`，未 `git commit/push`）；`bjm8:$D` 产物 SHA-256：`dsmcFoam+` `39328fc2...`、`libdsmcFoam+.so` `c33e273a...`、`dsmcInitialise+` `abd79f84...`（冻结目录 `$D/frozen/deploy-tpds-dlb-20261208-r2-sngFJX`）；
  - 论文实测隔离工作区：`.worktrees/tpds-dlb`（基于 `2e41f8a5`，4 文件补丁 `results/tpds-dlb-20261207/patch/tpds-dlb-vs-prod.patch`，SHA-256 `ac1656b57d7abfcbd183c10bb5a598305d04efbe02c20708f2a531f6d60a3ee8`，远端候选 `dsmcFoam+` `1d8fd91e...`、`libdsmcFoam+.so` `73e96965...`、`parmetis_remap_replay` `1e8af258...`、`libparmetis.so` `c46112f2...` / `idx32/real64`）。
- **证据与计划入口**：
  - 冻结计划：`doc/worklog/v2506/plan/tpds-dlb/20261207-t1-t2-lightweight-validation-plan.md`（`v4-frozen`）
  - 轻量入论文证据包：`doc/worklog/v2506/report/tpds-dlb/evidence/`（含 `patch/`、`50w/`、`500w/`、`500w-nodump/`、`pal-phd/`、`user-waivers.json`）
  - 完整原始运行日志：`worklog/log/tpds-dlb/`（13 个 Slurm 作业全留档，不删除不覆盖）

---

## 五、运行与核验流水（追加式记录）

| 序号 | Run ID | Suite | JobID | 规模 / 步数 | 归档状态 | 核心观察与核验结论 |
|---:|---|---|---:|---|---|---|
| 1 | `j1-build-50w-r1` | `j1-build-50w` | `6328198` | 50w / 构建 | `collected`（`FAILED 1:0`） | 候选求解器与库编通；捕获 `bjm8` ParMETIS ABI 为 `idx32/real64`（SHA-256 `c46112f2...`）与 50w 模板展开参数；随后修复重放器兼容双宽度 |
| 2 | `j12-50w-all-r1` | `j12-50w-all` | `6334517` | 50w / 40 步 | `collected`（`FAILED 1:0`） | 复用候选求解器成功，`idx32/real64` 重放器编通，`prod-fallback` 40 步跑通；因 GDB 监听函数不匹配致 `no owner arrays captured` 与 `tap_source=unavailable`，随后改用 `cellProcAddressing` 重建并内嵌双宽度 `graph_t` 前缀 |
| 3 | `j12-50w-all-r2` | `j12-50w-all` | `6338435` | 50w / 40+500 步 | `collected`（26/26 求解器臂 `exit=0`，脚本末 `FAILED 1:0`） | V1 6/6 全过（225/225 逐字节、旧版负样本 0 vs 候选 1、4 项成本 `executed=1`）；T1 步 30/35 全过（`C_ISO_TAP_VERIFIED`）；G0–G4 15 clean + 5 trace + 5 离线全完；因 500 步未触发 `back-off` 恢复探针停线，经 `W-50W-G4-WINDOW` 结案 |
| 4 | `j3a-500w-g0-trace-r1` | `j3a-500w-g0-trace` | `6345486` | 500w 2N / 250 步 | `collected`（`COMPLETED 0:0`） | 比较器 `5 pass / 0 fail`；无 DLB 250 步基线轨迹 `no_trigger_wall = 275.497 s`，`stuck=0` |
| 5 | `j3b-500w-g1-t1-r1` | `j3b-500w-g1-t1` | `6345487` | 500w 2N / 250 步 | `collected`（`COMPLETED 0:0`） | 比较器 `7 pass / 0 fail / 1 unverified(碰撞)`；步 100 自然 SAR 触发导出 e1，`C_ISO_TAP_VERIFIED` 47 行全过；四项成本 `1.804 / 6.004 s`（含 256 MB 转储） |
| 6 | `j3c-500w-g4-trace-r1` | `j3c-500w-g4-trace` | `6345490` | 500w 2N / 250 步 | `collected`（`COMPLETED 0:0`） | 比较器 `5 pass / 0 fail / 2 unverified(碰撞+G4恢复探针)`；步 150 自然 SAR 换主 1,335,001 格，零转储 `C_full = 5.723164 s`（四项成本 `1.745 s` 占 30.5%），作为 `offline-500w-nodump` 校准基准 |
| 7 | `j4a-500w-clean-p1-r1` | `j4a-500w-clean-p1` | `6345494` | 500w 2N / 250 步 | `collected`（`COMPLETED 0:0`） | 同节点 `m4cm0701,m4cm1502`（G1→G4）：`334.29 / 328.32 s`（−1.786%），0 提案，粒子差 `0.000848%`，能量差 `0.001317%`，`NOMEMPROF=1` 0 泄露 |
| 8 | `j4b-500w-clean-p2-r1` | `j4b-500w-clean-p2` | `6345507` | 500w 2N / 250 步 | `collected`（`COMPLETED 0:0`） | 同节点 `m4cl0902,m4cl1108`（G4→G1）：`325.50 / 329.55 s`（+1.244%），0 提案，粒子差 `0.000248%`，能量差 `0.001318%`，`NOMEMPROF=1` 0 泄露 |
| 9 | `j4c-500w-clean-p3-r1` | `j4c-500w-clean-p3` | `6345627` | 500w 2N / 250 步 | `collected`（`COMPLETED 0:0`） | 同节点 `m4cm0804,m4cm1106`（G1→G4）：`350.39 / 354.19 s`（+1.085%），0 提案，粒子差 `0.000835%`，能量差 `0.000107%`，`NOMEMPROF=1` 0 泄露 |
| 10 | `offline-500w-nodump` | 本地离线复算 | 本地 | 500w 250 步 3 条 trace | Sol `--recheck` 独立复算通过 | 使用零转储 `G4-trace` `C_full=5.723164 s` 取代旧含转储的 `offline-500w`（`6.004402 s`）；`G0` 残余 A060/SAR 为 `273.005 s`（1 触发），Zhai `272.274 s`（1 触发），DP `258.752 s`（1 触发） |
| 11 | `j5a-pal-trace-r1` | `j5a-pal-trace` | `6352706` | `pal-phd` 1N 16×4 / 3,000 步 | `collected`（`COMPLETED 0:0`） | 节点 `m4cm1501`，比较器 `19 pass / 0 fail / 1 skip / 1 unverified(P-bo 0 跳过)`；`P-off`/`P-bo` 各 9 换主 0 跳过；`P-both` 1 换主 + 9 连续拒绝 + 45 跳过 + 7 恢复探针；零转储校准（`P-bo-trace` `C_full=0.096989 s`、`residual=0.007413 s`）经 Sol 独立复算通过 |
| 12 | `j5b-pal-clean-p1-r1` | `j5b-pal-clean-p1` | `6352707` | `pal-phd` 1N 16×4 / 3,000 步 | `collected`（`COMPLETED 0:0`） | 节点 `m4cm1502`（`P-off → P-bo → P-both`），比较器 `7 pass / 0 fail / 2 unverified(碰撞)`；`solver real max`：`342.52 / 337.32 / 412.93 s`；`P-both` 1 换主 + 6 拒绝 + 27 跳过 + 4 恢复探针；`NOMEMPROF=1` 0 泄露，`stuck=0` |
| 13 | `j5c-pal-clean-p2-r1` | `j5c-pal-clean-p2` | `6352708` | `pal-phd` 1N 16×4 / 3,000 步 | `collected`（`COMPLETED 0:0`） | 节点 `m4cm1601`（`P-bo → P-both → P-off`），比较器 `7 pass / 0 fail / 2 unverified(碰撞)`；`solver real max`：`341.04 / 424.91 / 341.49 s`；`P-both` 1 换主 + 6 拒绝 + 30 跳过 + 5 恢复探针；`NOMEMPROF=1` 0 泄露，`stuck=0` |
| 14 | `j5d-pal-clean-p3-r1` | `j5d-pal-clean-p3` | `6352709` | `pal-phd` 1N 16×4 / 3,000 步 | `collected`（`COMPLETED 0:0`） | 节点 `m4cm0607`（`P-both → P-off → P-bo`），比较器 `7 pass / 0 fail / 2 unverified(碰撞)`；`solver real max`：`423.28 / 349.49 / 344.11 s`；`P-both` 1 换主 + 8 拒绝 + 40 跳过 + 6 恢复探针；`NOMEMPROF=1` 0 泄露，`stuck=0` |
| 15 | `deploy-tpds-dlb-20261208-bNi5RD` | `bjm8` 生产发布 r1 | `6357100` | `bjm8:$D` 编译+发布+冒烟 | `FAILED 1:0`（自动回滚验证通过） | 编译、发布与 66/66 哈希校验均过，末尾冒烟因 50w 模板无 `0/` 目录触发 `trap` 自动执行 `rollback-deploy.sh --in-batch`；Luna 复核 `$D` 100% 无损回到 `Sec36 r2` |
| 16 | `deploy-tpds-dlb-20261208-r2-sngFJX` | `bjm8` 生产发布 r2 | `6357631` | `bjm8:$D` 编译+发布+冒烟 | `COMPLETED 0:0`（已上线验收通过） | 节点 `m4cm0904`，4 文件补丁（`AcceptCheck` 默认 `false`，SHA-256 `81aa86fd...`）干净全量重编发布；双次回滚 `--self-test`、`6/6` 核心产物、`66/66` 全量清单、`4/4` 源码 SHA-256 及部署后双模式冒烟（`smoke[default-off] OK acc_lines=0`、`smoke[explicit-on] OK acc_lines=1`）全绿 |
