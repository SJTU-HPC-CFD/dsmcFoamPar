# Section 36 技术报告：T4a（`globalVWgt` 懒分配）+ T5a 轻量版（单缓冲 `MPI_IN_PLACE` 计数归约）

> **当前状态**：**已上线 `bjm8` 生产 `$D`**（Job `6291254`，`m4cm0603.para.bscc`，回滚目录 `$D/frozen/deploy-sec36-20261207-sKIR5R`）、**部署后独立生产冒烟全绿**（Job `6291675`，`6/6 + 66/66 + 1/1` 清单通过，最终 r2 二进制在 `bjm8` 实测通过）、**本地主树单文件已同步**（`sources.sha256` `1/1 OK`，未执行 `git commit` / `git push`）。

---

## 1. 总效果及适用版本

- **实测版本与待部署版本口径**：
  - `bjm8` 50w/500w 全部 3 个超算作业（`gate-01` Job `6287239`、`ema-01` Job `6288314`、`bench-01` Job `6288599`）实测版本为 **r1 补丁**（`results/sec36-20261207/patch/sec36-vs-prod-r1.patch`，SHA-256 `7ce6d7517286a127bf249869acc39cedda40c41587ed5f1acf4157b5473f9742`）。
  - 最终已上线版本为 **r2 补丁**（`results/sec36-20261207/patch/sec36-vs-prod.patch`，SHA-256 `4891586fd24300fd2ad24d56de750edcf8949b7e56dc78e53452c3d84139f1f4`）；r1→r2 精确增量仅 1 个 hunk（`worklog/log/sec36/r2-local-verify/r1-to-r2.diff`，10 行），将新增诊断行 `sec36_dlb_buffers` 改为全 rank 无条件 3-int `MPI_Reduce`，对 T5a、T4a、`memProfileInventory` 与 `explicit comm` 计时代码**零改动**，已在本机 WSL 4-rank 验证并获 Sol 第 2 轮本地只读复审 **0 阻断通过**；用户已通过决策卡 `dc-20261207-sec36-review-deploy`（登记于 `worklog/log/sec36/user-waivers.json`）按协议放行该版本口径并完成生产 `$D` 原子部署，随后由独立生产冒烟（Job `6291675`）直接在 `bjm8` 实测验通最终 r2 生产二进制。
- **总收益与必验计数**：
  - 单文件（`src/lagrangian/dsmc/replicatedMesh/dsmcReplicatedMesh.C`）实现零悬念内存与 DLB 耗时收益：500w（5,822,470 cells，2N 8×48）DLB 分区期逻辑减量 **`−66.63 MiB/rank`（8r 合计 `−533.06 MiB`；按 5000w 推算 `−0.56 GiB/rank`、`−2.24 GiB` / 4r 节点）**；同节点 OS 实测 `before ParMETIS` 8-rank PSS 净降 **`−169.3 MiB`**，`after owner-map update` 8-rank PSS 净降 **`−224.5 MiB`**，双节点独立 Slurm step cgroup HWM 合计实降 **`−242.3 MiB`**；3×3 clean `DLB wall max` 中位数下降 **`−3.73%`**（`4.907 → 4.724 s`），`total_loop` 与 `explicit comm` 均按原冻结规则通过，48t 物理偏差 `< 0.03%`。
  - **必验计数**：冻结计划 `M0–M4` 必验项 **全部通过**（本地构建与正反向补丁、17/17 比较器正负样本自测、50w 四臂 416/416 文件逐字节一致、500w 内存探针 + 3×3 clean 计时、Sol r2 本地只读复审 0 代码阻断）；版本口径例外（r1 超算证据 + r2 本地复验）已由用户通过 `dc-20261207-sec36-review-deploy` 正式放行，且部署后生产冒烟 Job `6291675` 已直接实测最终上线 r2 二进制通过。

### 当前有效主张表

| 主张ID | plan版本 | 基线 run vs 候选 run | 原始证据/表 | 结论 |
|---|---|---|---|---|
| **C36-01** | plan v1（含 `自 ema-01 起生效` 补充约束） | Sec35 生产 `$D` vs r1 候选（`gate-01` Job `6287239` + `ema-01` Job `6288314`） | `worklog/log/sec36/gate-01/comparison.json`、`worklog/log/sec36/ema-01/comparison.json` | 50w `8×1` 四臂（`main-default`、`profile-verify-remap`、`ema-double-dlb` 步 30/35、`intervention-smoke`）全部 PASS，每臂 416/416 `processor*/` 文件及 `cellOwner` 逐字节一致，`[ParMETIS chain]` 三段逐字节一致，`stuck=0` |
| **C36-02** | plan v1 | Sec35 生产 `$D` vs r1 候选（`bench-01` Job `6288599`，同节点 `m4cl1402`+`m4cm0701` `2N 8×48`） | `worklog/log/sec36/bench-01/comparison.json`、`worklog/log/sec36/bench-01/measured.txt` | 500w `mem-probe` 实证 `particleAllreduceInPlace=1`、`rootVWgtSize=0`、`nonRootVWgtMaxSize=0`；formula 台账 `−22.21` / `−44.42 MiB/rank`；OS 实测 `before ParMETIS` 8r PSS **`−169.3 MiB`**、`after owner-map update` 8r PSS **`−224.5 MiB`**、双节点 step cgroup HWM 合计 **`−242.3 MiB`** |
| **C36-03** | plan v1 | Sec35 生产 `$D` vs r1 候选（`bench-01` Job `6288599`，同节点 3×3 交错 clean） | `worklog/log/sec36/bench-01/evidence/archive/timing.csv`、`worklog/log/sec36/bench-01/comparison.json` | 3×3 clean 0 条诊断泄漏、360 步 `stuck=0`；`DLB wall max` 中位数 **`−3.73%`**（`4.907 → 4.724 s`），`total_loop` `+0.96%`、`real` `+1.02%`、`explicit comm` `+7.01%`（区间 `[0.358, 0.427]` vs `[0.368, 0.458]` 重叠，按冻结判据通过）；物理差：粒子 `<0.001%`、能量 `<0.0012%`、碰撞 `<0.028%` |
| **C36-04** | plan v1 | r1 补丁 vs r2 补丁（本地 WSL 4-rank + Sol `--recheck`） | `worklog/log/sec36/r2-local-verify/r1-to-r2.diff`、`worklog/log/sec36/r2-local-verify-host/` | 诊断规约改为全 rank 无条件 3-int `MPI_Reduce` 关闭首审唯一阻断；WSL `clean-silent` / `profile-on` / `memprofile-vma-on` 均退出 0 达 `End main`；Sol 二轮只读复审 **0 代码阻断通过** |
| **C36-05** | plan v1 | 生产 `$D` 上线后独立冒烟（Job `6291254` 部署 + Job `6291675` 冒烟） | `results/sec36-20261207/deploy-receipt.json`、`worklog/log/sec36/deploy-smoke/result.json` | 原子部署 `6/6 + 66/66 + 1/1` 清单及两次回滚自测全绿；上线后最终 r2 生产二进制 50w `8×1` clean（0 诊断打印、`reconstructPar` 退出 0、末步粒子/碰撞/能量与 Sec35 完全一致）及 `4×2` 诊断/verify 臂（`sec36_dlb_buffers`、三段 chain、inventory 均命中）全部 PASS |
| **C36-06** | `5000w-closure plan v1` | 冻结 `Sec34 r3` vs 线上 `Sec36 r2`（同节点 `m4cl1205+m4cl1402`，Job `6295073`，`s36-5000w-20261207T233539Z-4654ad`） | `worklog/log/sec36/5000w-closure/s36-5000w-20261207T233539Z-4654ad/{manifest.json,comparison.json,measured.txt}` | 5000w 同等 Sec32–34 全栈实测补齐 Sec35(2A+2B)+Sec36 完整链路：2A 启动 CSR 8r RSS 增量 **`−11.459 GiB`**（7/8 非根 `csrBuilt=0`）；2B 稳态步 1/20/30、写前（`349.234→338.099 GiB`）、写峰（`370.190→359.025 GiB`）与写后 trim（`341.278→330.133 GiB`）8r PSS 净降 **`−10.89 ~ −11.17 GiB`**（56/56 VMA `checkDiffKiB=0`）；Sec36+2B DLB `before ParMETIS` / `after owner-map` 8r RSS 降 **`−12.540 / −15.551 GiB`**（inventory 逻辑降 **`4.362 GiB`**）、`dlb_wall_max` **`57.53→55.01 s (−4.37%)`**；10s 双节点同窗峰 `472.54→458.65 GiB`（`−13.88 GiB`）；步 40/41 物理差 `<0.0011%`；注：原冻结 `compare.py` 记 33 PASS / 3 FAIL / 1 UNVERIFIED（均属 `//bin/mpirun` 字面双斜杠、同名日志出现 3 次及 DLB 检查点仅印 RSS 不印 PSS 等纯脚本格式口径，只读复核 6/6 SHA-256 与 `ldd` 全过） |

---

## 2. 保留的有效方法及观测收益

| 方法（生效条件） | 做了什么 | 观测口径与实测变化 |
|---|---|---|
| **T5a 轻量版：单缓冲 `MPI_IN_PLACE` 计数归约**（常驻生效，无开关） | 删除 `localCellParticles`，`flatCounts`/`legacy` 路径与 `verifyWeights` 直接复用 `globalCellParticles`，以 `static_assert(std::is_same<idx_t, int>::value)` 约束宽度并执行无条件 `MPI_Allreduce(MPI_IN_PLACE, ...)` | **同次分阶段观测（500w `bench-01` `mem-probe`）**：formula 台账 `44.42 → 22.21 MiB/rank`（`−22.21 MiB/rank`）；`DLB: before ParMETIS call` 8-rank 实测 RSS `49,281,568 → 49,108,092 KiB`（**`−169.4 MiB`**），PSS `40,048,273 → 39,874,873 KiB`（**`−169.3 MiB`**） |
| **T4a：`globalVWgt` 懒分配与提前释放**（常驻生效；`dlbProfile && myRank_==0` 才分配） | 仅在 `replicatedMeshDLBProfile && myRank_ == 0` 时分配并执行旧 owner `kR`/`pow` 重建，保留 `[ParMETIS chain]` 三段逐位一致，并在 `rebuildMyCells()` 前显式 `clear()` | **同次组合分阶段观测（500w `bench-01` `mem-probe`）**：formula 台账 `44.42 → 0.00 MiB/rank`（`−44.42 MiB/rank`）；叠加 T5a 于 `DLB: after owner-map update + rebuildMyCells + validate` 8-rank 实测 RSS `50,466,084 → 50,236,296 KiB`（**`−224.4 MiB`**），PSS `41,225,077 → 40,995,224 KiB`（**`−224.5 MiB`**）；独立双节点 Slurm step cgroup HWM 合计 **`−242.3 MiB`**（`m4cl1402 −106.6 MiB`、`m4cm0701 −135.6 MiB`；两节点整机采样峰值 `+76,016 / −82,460 KiB` 方向不一）；**3×3 clean 计时**：`DLB wall max` 中位数 `4.906552 → 4.723628 s`（**`−3.728%`**，波动 `1.822 → 0.103 s`） |
| **诊断项：`sec36_dlb_buffers` 与 `memProfileInventory` 更新**（诊断，不计性能收益） | 全 rank 无条件 3-int `MPI_Reduce` 归约诊断开关与 `globalVWgt` 长度，仅当任一 rank 开 `dlbProfile` 或 `observeVma` 时由 root 打印 1 行；clean 臂 0 打印；同步更新 `memProfileInventory` 集体 `row()` | `bench-01` `mem-probe` 命中 `particleAllreduceInPlace=1 localBufRemoved=1 rootVWgtSize=0 nonRootVWgtMaxSize=0`；`clean-3x3` 6 份日志 **0 条打印**；WSL r2 3 组实测一致 |

> 说明：不同阶段（`before ParMETIS`、`after owner-map update`、整机采样与 step cgroup HWM）的峰值差已分列展示，未混加。

---

## 3. 未触发、放弃或延期的方法及原因

- **T4b（运行期节点物理字节峰值护栏）** — **延期**（前期架构只读分析判断）：同构等 rank 节点在 Sec35 批间压缩后 DLB 峰已压至稳态附近；强拦截需精确处理 EMA 覆盖、多 peer 批量缓冲及“旧图同样超限时连续否决反向 OOM”闭环（1–3 周），留待异构节点或首轮迁移逼近限额时先立影子观测。
- **T5a 完整版（跨消费者分片权重去全网 Allreduce）** — **延期**（前期架构只读分析判断）：需改遍 EMA、§45 观测、remap 与验收等全表消费者（1–3 周），而在 `replicatedMesh` 全量网格 + `cellOwner_` + `fullPart` 前提下边际内存有限、稠密网格未必更快。
- **T5b（remap 稀疏重构）** — **延期**（前期架构只读分析判断）：内存与计算复杂度取决于 MPI rank 数 `P`（`8r×48t` 仅 `37 KiB/rank`，`128r×8t` 仅 `1.75 MiB/rank`），且不扫两遍粒子；留待高 `P` 实测匹配成 DLB 主热点时再立项。
- **5000w 实测** — **原 Sec36 上线前按任务约束排除，现已由追加的 5000w 打包收口作业（Job `6295073`，`C36-06`）补齐同节点实测**（取代原纸面推算值，详见 `doc/worklog/v2506/plan/sec36/20261207-sec36-5000w-closure-plan.md` 与下方流水）。

---

## 4. 验证例外、版本基线与证据入口

- **验证例外与剩余风险边界**：
  1. **r1 超算 vs r2 最终上线版本口径（已协议放行 + 生产冒烟补证）**：3 个 50w/500w 对照作业实测的是 r1；r2 仅改动新增诊断行 `MPI_Reduce` 1 个 hunk（10 行），获用户 `dc-20261207-sec36-review-deploy` 放行（`worklog/log/sec36/user-waivers.json`），并在生产部署后由独立冒烟 Job `6291675` 直接在 `bjm8` 实测最终 r2 二进制验通（500w clean 计时未按 r2 重跑）。
  2. **`explicit comm` 中位数波动**：500w 3×3 clean 中 `DLB explicit comm max` 中位数 `0.3697 → 0.3956 s`（`+7.01%` / `+0.026 s`），因 A/B 范围 `[0.358, 0.427]` vs `[0.368, 0.458]` 重叠按冻结规则通过，保留原始事实不隐瞒。
  3. **既有跨 rank `NOMEMPROF` 前提**：WSL `divergent-nomemprof` 实测表明既有 `dsmcMemProfile::peak()` 在步 1 即假设全 rank `observeVma` 一致（属历史代码前提，本期排除项）；r2 仅保证本次新增 `sec36_dlb_buffers` 规约自身绝不引入 collective 分歧（源码复核闭环）。
- **版本基线与权威产物**：
  - 仓库分支与基线：`v1706-dlb` @ `221ef1051fb7153095b98e17faeaa7e3b0cfc8d4`（dirty worktree 已同步至线上 Sec36 r2 生产 `$D`；主树 `dsmcReplicatedMesh.C` SHA-256 `fcb90e0a8a3b57e81eba0a660183c8989ccb6ca79f4f8aedb3fc974d302be5f6`，`sources.sha256` `1/1 OK`；未自动 `git commit/push`）
  - 隔离开发 worktree：`.worktrees/sec36`（保留未删，待用户确认清理）
  - 最终已部署补丁：`results/sec36-20261207/patch/sec36-vs-prod.patch`（r2，SHA-256 `4891586fd24300fd2ad24d56de750edcf8949b7e56dc78e53452c3d84139f1f4`）；首审快照：`results/sec36-20261207/patch/sec36-vs-prod-r1.patch`（`7ce6d751…`）；校验清单：`results/sec36-20261207/patch/patches.sha256`
  - 生产部署回执与一键回滚：`results/sec36-20261207/deploy-receipt.json`、`$D/frozen/deploy-sec36-20261207-sKIR5R/scripts/rollback-deploy.sh`（生产二进制 SHA-256：`libdsmcFoam+.so` `71127da3…`、`dsmcFoam+` `de678084…`、`dsmcInitialise+` `4b794dfd…`；其余 3 项未动与 Sec35 一致）
- **计划与原始证据入口**：
  - 冻结计划：`doc/worklog/v2506/plan/sec36/20261207-sec36-dlb-mem-lite-plan.md`
  - 放行台账与部署冒烟：`worklog/log/sec36/user-waivers.json`、`worklog/log/sec36/deploy-smoke/result.json`
  - 单入口脚本与比较器：`results/sec36-20261207/jobctl.py`、`results/sec36-20261207/compare.py`
  - 本地门禁与 r2 复验：`worklog/log/sec36/local-build/`、`worklog/log/sec36/r2-local-verify/`、`worklog/log/sec36/r2-local-verify-host/`
  - 50w / 500w 原始证据与比较表：`worklog/log/sec36/gate-01/`、`worklog/log/sec36/ema-01/`、`worklog/log/sec36/bench-01/{comparison.json,measured.txt,evidence/archive/timing.csv}`

---

## 5. 追加式运行与核验流水（不可改写历史行）

| 时间 | run-id / 环节 | JobID / 节点 | 补丁版本 | 判定 | 关键事实与证据路径 |
|---|---|---|---|---|---|
| 2026-12-07 | `local-build` (M0) | 本地 WSL | r1 (`7ce6d751…`) | **PASS** | 单文件 diff 正反向 `--fuzz=0` + `cmp` 退出 0；`.worktrees/sec36` 编通；主树源码/库未动 (`worklog/log/sec36/local-build/summary.txt`) |
| 2026-12-07 | `comparator-selftest` (r1 & r2) | 本地 WSL | — | **PASS** | r1: 2/2 正样本 + 9/9 负样本；r2: 3/3 正样本 + 14/14 负样本 (`worklog/log/sec36/comparator-selftest/result-r2.json`) |
| 2026-12-07 | `gate-01` (`gate50w`) | `bjm8` Job `6287239` (1N) | r1 (`7ce6d751…`) | **部分通过（EMA 配置触发失败）** | 隔离构建 cand PASS；`main-default`、`profile-verify-remap`、`intervention-smoke` 三臂 416/416 逐字节一致、`sec36_dlb_buffers` 与三段 chain PASS；`ema-double-dlb` 因 `dsmcReplicatedMesh.C:5745` `currentStep < 30` 硬约束仅触发步 30 (`worklog/log/sec36/gate-01/failure-evidence.json`) |
| 2026-12-07 | `ema-01` (`ema50w`) | `bjm8` Job `6288314` (1N) | r1 (`7ce6d751…`) | **PASS** | 复用 `gate-01` cand 二进制（哈希核验一致），按补充约束改 `(30 35)` 命中步 30（15,258 cell）与步 35（613 cell）双 DLB，40 步物理与 416/416 `processor*/` + 3 份 `cellOwner` 逐字节一致 (`worklog/log/sec36/ema-01/comparison.json`) |
| 2026-12-07 | `bench-01` (`bench500w`) | `bjm8` Job `6288599` (`m4cl1402`+`m4cm0701`) | r1 (`7ce6d751…`) | **PASS** | `mem-probe` 实证 `particleAllreduceInPlace=1`、`rootVWgtSize=0`、`nonRootVWgtMaxSize=0`、`before ParMETIS` 8r PSS `−169.3 MiB`、`after owner-map` `−224.5 MiB`、双节点 step cgroup HWM `−242.3 MiB`；3×3 clean 0 泄漏、`DLB wall max` `−3.73%`、`total_loop` `+0.96%`、`explicit comm` `+7.01%`（区间重叠 PASS）、物理差 `<0.028%` (`worklog/log/sec36/bench-01/comparison.json`) |
| 2026-12-07 | Sol `--review` (r1) | 本地只读 (0 SSH) | r1 (`7ce6d751…`) | **FAIL（1 项挡上线）** | M0–M4 数据全通过；仅 `dsmcReplicatedMesh.C:4528` 诊断 `MPI_Reduce` 用本地开关做进入条件，存在跨 rank 分歧风险 (`~/.askgpt/20261207-135526-2054254-review.log`) |
| 2026-12-07 | `r2-local-verify-host` | 本地 WSL (4×1) | r2 (`4891586f…`) | **PASS（分歧臂记录既有前提）** | r1→r2 仅改诊断规约 10 行为无条件 3-int `MPI_Reduce`；正反向 `--fuzz=0` + 增量编通；`clean-silent` / `profile-on` / `memprofile-vma-on` 均退出 0 达 `End main`；`divergent-nomemprof` 在步 1 超时停于既有 `dsmcMemProfile` 历史前提 (`worklog/log/sec36/r2-local-verify-host/`) |
| 2026-12-07 | Sol `--recheck` (r2) | 本地只读 (0 SSH) | r2 (`4891586f…`) | **PASS（0 代码阻断，待拍板上线口径）** | 确认上轮 collective 阻断已彻底关闭、无新增回归、2,110 路径核对仅 `dsmcReplicatedMesh.C` 一处源码差异；列明 r2 未在 `bjm8` 重跑的版本口径交用户拍板 (`~/.askgpt/20261207-140942-2083288-recheck.log`) |
| 2026-12-07 | `deploy-sec36-20261207` | `bjm8` Job `6291254` (`m4cm0603`) | r2 (`4891586f…`) | **PASS（已上线 `$D`）** | 按 `dc-20261207-sec36-review-deploy` 放行口径执行原子部署；两次回滚自测通过，前/后清单 `6/6 + 66/66 + 1/1` 全绿，新冻结目录 `$D/frozen/deploy-sec36-20261207-sKIR5R` (`results/sec36-20261207/deploy-receipt.json`) |
| 2026-12-07 | `deploy-smoke` | `bjm8` Job `6291675` (1N) | r2 live `$D` | **PASS** | 运行前后 `6/6 + 66/66 + 1/1` 清单与 6 项 SHA-256 一致；`arm_A_clean` (`8×1`, 0 诊断打印、`reconstructPar` 退出 0、物理量与 Sec35 基准完全一致) 与 `arm_B_diag` (`4×2`, `verifyWeights` + `sec36_dlb_buffers` + 三段 chain + inventory 命中) 全绿；批处理脚本误判 `FOAM_SIGFPE` 横幅已复扫确认 0 真异常 (`worklog/log/sec36/deploy-smoke/result.json`) |
| 2026-12-07 | 本地主树同步 | 本地 WSL | r2 live `$D` | **PASS** | 同步 `src/lagrangian/dsmc/replicatedMesh/dsmcReplicatedMesh.C` 至主树，校验 `sources.sha256` `1/1 OK` (`fcb90e0a…`)；未执行 `git commit/push`，只读参考仓与 `../OpenFOAM-v1706` 未动 |
| 2026-12-08 | `s36-5000w-20261207T233539Z-4654ad`（5000w 打包收口） | `bjm8` Job `6295073` (`m4cl1205`+`m4cl1402`, 2N 8×48) | `Sec34 r3` vs live `Sec36 r2` | **作业 `COMPLETED 0:0`；冻结比较器 33 PASS / 3 FAIL / 1 UNVERIFIED（均属脚本格式口径，只读复核全过）** | 零改码同节点实测补齐 Sec35(2A+2B)+Sec36 5000w 完整链路：生产前后 6/6+66/66 OK、两臂 6/6 SHA-256 与 `ldd` 隔离路径只读核验通过、41 步 `stuck=0`、`8/8 ever_built=0`、56/56 VMA `checkDiffKiB=0`；2A 启动 CSR 8r RSS 增量 `13414.0→1680.1 MiB`（**`−11.459 GiB`**，7 非根 `csrBuilt=0`）；2B 稳态步 1/20/30、写前 `349.234→338.099 GiB`、写峰 `370.190→359.025 GiB`、写后 trim `341.278→330.133 GiB`（全程净降 **`−10.89~−11.17 GiB`**）；Sec36+2B DLB `before ParMETIS` `412.71→400.17 GiB`（`−12.54 GiB`）、`after owner-map` `417.70→402.14 GiB`（`−15.55 GiB`）、inventory 降 `4.362 GiB`、`dlb_wall_max` `57.53→55.01 s (−4.37%)`；10s 同窗双节点峰 `472.54→458.65 GiB`（`−13.88 GiB`）；步 40/41 物理差 `<0.0011%`、`real +0.87%`（`worklog/log/sec36/5000w-closure/s36-5000w-20261207T233539Z-4654ad/{comparison.json,measured.txt}`） |
