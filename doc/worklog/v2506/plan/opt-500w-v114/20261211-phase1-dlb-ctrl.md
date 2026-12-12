# `opt-500w-v114` Phase 1｜DLB 控制回路优化计划（`backOff` 状态机修复 + `WorkFeedbackK` 去静差）

- **Plan 版本**：`v1.1-frozen`（经用户决策卡 `dc-20261211-optp1gate` 升版冻结；保留 `local-verify-01` 指向旧版 `v1.0-frozen` 不追溯改判；本版明文修订 3 项门禁口径边界：P0 改诊断观测、本地 1.95M 小算例能量容差 `<0.05%`、`500w` 继续严守 `<0.02%`、注明 50 帧 `nTerminalOutputs=10` 采样边界）
- **专题目录**：`doc/worklog/v2506/{plan,report}/opt-500w-v114/`，`worklog/log/opt-500w-v114/`
- **开发隔离**：在 `.worktrees/opt-500w-v114` 隔离开发与本地验证（`.worktrees/` 仅记入 `.git/info/exclude`），保持主 checkout 洁净
- **Git 基线**：分支 `v1706-dlb` @ `a606c70e`（已由 Sol 核实与 `V-1.13.5` `683798b6` 在 `src/`、`applications/` 零差异）
- **风险档位**：高风险任务（触及核心并行重分区权重与触发状态机，且改 `dsmcReplicatedMesh.H` 须完整 8+1 目标编译与候选动态库隔离校验）
- **预审与勘察档案**：
  - Astra 只读摸底：`doc/worklog/v2506/plan/opt-500w-v114/20261211-phase1-astra-explore.md`（0-Token 审计 `0` 错 `0` SSH）
  - Sol 交叉只读预审：`doc/worklog/v2506/plan/opt-500w-v114/20261211-phase1-sol-prereview.md`（0-Token 审计 `0` 错 `0` SSH）

---

## 运行补充约束（含生效起点）

- **自 `run-01` 起生效（继承 `doc/ops/sites/bjm8.md`、`doc/ops/baseline.md` 与 Sol 预审门禁）**：
  1. **头文件全编与 6 件+附加依赖校验**：本阶段修改 `dsmcReplicatedMesh.H`，本地与 `bjm8` 均须按 `baseline.md` 8 目标依赖顺序编译（含 `libreconstruct.so` 与 `reconstructPar`）；worktree 内须基于 `doc/scripts/env-worktree.sh` 完成全部 8 目标编译（注意 `build-worktree.sh` 仅含 6 目标，须补编 `reconstruct` 两目标）并过 6/6 `ldd` + 3/3 绝对路径 `-help rc=0` + `VERIFY_OK`。另经 Sol 检出 `src/functionObjects/lagrangian`（`liblagrangianFunctionObjects.so`）也包含 `dsmcCloud.H -> dsmcReplicatedMesh.H`：检查实验 `libs` 与运行进程映射，若加载该库则一并纳入候选重编与加载校验。
  2. **`bjm8` 主机、候选二进制加载隔离（上机硬门禁）与禁动目录**：
     - 允许访问主机：`bjm8`（兼容短主机名 `ln201` 与 `ln201.para.bscc`）；
     - 候选隔离目录：`$D/frozen/cand-v114p1-20261211/`（`$D=/publicfs01/fs1-m8/home/m8s000774/users/xiao_chen_xiang/611/dsmcFoamPar/v1706/dlb-new`）；
     - 独立运行目录：`$D/case/ltz-paper/runs/opt-500w-v114-p1-<run-id>/`；
     - **候选库加载硬门禁（防串库假阳性）**：`B0` 与 `C1` 在同作业内分臂独立构造环境；`C1` 臂在 `set +e; source $D/env.sh; set -e` 之后**必须显式覆写** `WM_PROJECT_USER_DIR=$CAND`、`FOAM_USER_APPBIN=$CAND/platforms/linux64IccDPInt32Opt/bin`、`FOAM_USER_LIBBIN=$CAND/platforms/linux64IccDPInt32Opt/lib` 并将 `$CAND/platforms/linux64IccDPInt32Opt/lib` 置于 `LD_LIBRARY_PATH` 最前；每臂启动前用目标绝对路径执行 `ldd` 断言 `libdsmcFoam+.so` / `liblagrangian+.so` / `libreconstruct.so` 解析到本臂对应根目录并记录 SHA-256，运行中在两节点各抽 1 个 rank 核对 `/proc/<pid>/exe` 与 `/proc/<pid>/maps`；
     - **严禁触碰**：只读 `base/dsmcFoamPar-1706-dlb`、`template/`、既有 `frozen/deploy-*`（`deploy-v1135-20261210`、`deploy-v1134-20261210`），且**验证阶段严禁覆写线上 `$D`**。
  3. **`bjm8` 计算节点脚本纪律**：Py3.6 禁 `subprocess(..., text=True)`（用 `universal_newlines=True`）；`OMP_DISPLAY_AFFINITY` 允许与主核一致的 `tid=0 team=1` 并严验完整 `team==NTHREADS`；多臂作业逐臂落 `verify.exit` 与逐臂 `memory.current` 峰值，`while read` 调 `mpirun` 用 fd `3<` 与 `< /dev/null`。
  4. **500 步 `500w` 终点与字典锁死**：`500w` 基准 `deltaT 5e-6`，500 步严格取 `endTime 0.0025`（锁定 `replicatedMeshDLBTriggerMode legacyWindow`、`dlbSteps 100`、`SARSteps 25`、`minGapSteps 50`、`minRemainingSteps 50`、`itr 1000`、`AcceptCheck false`、`forced ()`、`CellWeight 10`、`Alpha 1`）；归档全部臂有效字典、启动摘要与逐事件日志，严禁拿历史 1000 步前缀替代 500 步基线。

---

## 1. 根因总结与总体分期定位

本专题 `opt-500w-v114` 分期推进 `500w` 优化：**Phase 1（本计划）**聚焦 DLB 控制回路治本；**Phase 2（本期排除）**聚焦迁移串行段 / M6 锁解耦与 `build_occ` 跨 CCX 扩展性；**Phase 3（延期评估）**视前两期实测再评估 `move`。

Phase 1 解决两层实锤问题（`V-1.13.5` `Job 6482796` 与源码核查）：
1. **`backOff` 状态机缺陷**（`C:647–650, 2020–2048, 5292–5432`）：`lastExecImbalance_` 初态 `0` 导致首轮误记 `futileCount_=1`；跳窗期间重复评价同一次历史；`forced` 的 `-1` 被写成 `1` 污染基线；强 `&&` 判据（`changedRatio < 0.1% && drop < 0.05`）与 `changedRatio >= 0.1%` 清零机制放跑边界微抖（`0.3%–1.1%`）与大震荡（`22.2%`）。
2. **`WorkFeedbackK` 双重静差根因**（`C:3224–3271, 3454–3467`）：无记忆纯比例 P 控制存在稳态静差；且 `C:3466` 为 **`vwgt[i] = idx_t(kR) + positiveWeight(w)`** 加法截断形式，在 `500w`（均 ~40 粒子/单元，密集激波区 100–300 粒子/单元）上几乎失去调节杠杆（`kR: 10→11` 在 200 粒子单元仅改 `+0.48%`，即使拉满 `KMax=20` 也仅 `+4.8%`），导致 `48x8` 9 次 DLB 后 `loadImbalance` 仍卡在 `1.45–1.52`、`ext-check` 同步等待达 `232.3 s`。

---

## 2. 技术设计方案（已吸收 Sol 预审全部修订）

### 2.1 Phase 1A：`backOff` 状态机修复与 `imbalance` 模式

1. **向后兼容配置键**（均带 `replicatedMeshDLB` 前缀）：
   - 保留现有键及源码默认值不变：`BackOff=false`、`BackOffChangedRatio=1e-3`、`BackOffTol=0.05`、`BackOffFutileRuns=2`、`BackOffSkipChecks=6`（读取 `<=0` 沿用现有 `max(..., 1)` 钳至 `1`）、`BackOffEscalate=1.5`；
   - 新增 `replicatedMeshDLBBackOffCriterion`（默认 `legacy`，新模式 `imbalance`，非法值 `FatalError`）：
     - `legacy`：保留旧双条件与按 `changedRatio` 清零，仅修初态 `lastExecImbalance_ > 0` 保护与 `forced` 不污染基线；
     - `imbalance`：以 `loadImbalance` 改善不足为核心（`changedRatio` 仅作诊断、不再拦截或清零 `futileCount_`），跳窗内冻结计数不重复评价。
2. **`imbalance` 模式状态转移（明确边界）**：
   - 保留原优先级顺序：`minGap`（仅实际换主更新）→ 触发资格（`legacyWindow` 下每 `sarSteps_` 采样且进入 backOff 前已清 `productiveTime_`，故 `SkipChecks` 计的是**合格触发次数**而非原始步数）→ `near-end`（`remainingSteps < minRemainingSteps`，拦截但不消耗退避状态）→ `backOff`；`forced` 独占路径不走自动退避，执行后置 `lastExecImbalance_ = 0, futileCount_ = 0`。
   - **单一状态转移函数（仅在 rank 0 计算）**：
     - `backOffRemaining_ > 0`（跳窗中）：若 `checkImbalance >= imbalanceThreshold * backOffEscalate`（等号放行），置 `backOffRemaining_ = 0, futileCount_ = 0` 并执行；否则 `skip`，`backOffRemaining_--`，若归零则置 `-1`（下次合格触发必探针），冻结 `futileCount_` 与 `lastExecImbalance_`；
     - `backOffRemaining_ == -1`（探针步）：置 `backOffRemaining_ = 0, futileCount_ = 0` 并强制执行（保留探针触发前的正 `I`，本次不再装窗）；
     - `backOffRemaining_ == 0`（空闲态）：若 `lastExecImbalance_ > 0`，当 `checkImbalance >= lastExecImbalance_ - backOffTol` 时 `futileCount_++`，否则 `futileCount_ = 0`；无历史维持 `0`。若 `futileCount_ >= backOffFutileRuns` 且未命中 `escalate` 阀，装窗：`backOffRemaining_ = (backOffSkipChecks <= 1 ? -1 : backOffSkipChecks - 1)`（装窗当次即第 1 次 skip），返回 `skip`；否则执行。
   - **执行返回记录**：自动尝试无论 `AcceptedChanged`、`AcceptedNoChange` 或 `AcceptCheck Rejected`，均记录触发前正值 `lastExecImbalance_ = max(checkImbalance, 1.0)`、更新 `lastExecChangedRatio_` 并重开采样窗；`imbalance` 模式下不按 `changedRatio` 清零 `futileCount_`。
3. **MPI 强一致决策点（解决 Sol 反例 3）**：
   - 将 rank-0 退避判定与单次固定结构 `MPI_Bcast`（广播 `{execAction, backOffRemaining_, futileCount_, lastExecImbalance_}`）放在**所有 rank 共同到达的决策分支**（取代可能分叉的提前 `return`，且不再允许旧全局 `OR` 把 `skip` 误提升回 `execute`）；广播耗时计入现有通信/检查计时，保证零卡死、全 rank 状态逐位一致。

### 2.2 Phase 1B：`WorkFeedbackK` 总权重乘性积分（`integralScale`）

1. **配置键与校验**（均带 `replicatedMeshDLB` 前缀）：
   - `WorkFeedbackMode`：默认 `proportional`（100% 保持既有行为），新模式 `integralScale`（非法值 `FatalError`）；
   - `WorkFeedbackIntegralAlpha`（默认 `0.5`，校验有限且 `(0, 1]`）；
   - `WorkFeedbackIntegralGamma`（默认 `1.0`，校验有限且 `(0, 1]`）；
   - `WorkFeedbackDeadband`（默认 `0.02`，校验有限且 `[0, 1)`）；
   - `WorkFeedbackMaxStepFactor`（默认 `1.25`，校验有限且 `>= 1.0`）；
   - `WorkFeedbackScaleMin` / `WorkFeedbackScaleMax`（默认 `0.35` / `3.0`，校验有限且 `0 < Min <= 1.0 <= Max`）；
   - 校验 `dlbCellWeightK >= 0` 且有限（`k0 == 0` 在 `integralScale` 下明确为允许的纯粒子项乘性缩放，空 cell 权重为 `0`；全零总权重时防御性回退为均匀权重 `1`）。
2. **严格满足三项约束的 1D 投影更新律（解决 Sol 反例 2）**：
   - 持久状态 `List<scalar> workFeedbackLogScale_`（初始化 `0.0`，即 `m_r = 1.0`；对象新建/重启/rank 数变化冷启动）。
   - 有基线且 `wMean > SMALL` 时，各 rank 基于同一 `Allgather` `wR` 按固定 rank 顺序确定性计算：
     1. 对每 rank `r`：`ratio = max(W_r / W̄, 0.1)`；若 `|ratio - 1.0| <= deadband` 则 `u_r = 0`，否则 `u_r = alpha * log(ratio)`；`xRaw_r = gamma * xOld_r + u_r`；
     2. 为每 rank 构造精确可行盒 `[L_r, U_r]`：
        - `L_r = max(log(scaleMin), xOld_r - log(maxStepFactor))`
        - `U_r = min(log(scaleMax), xOld_r + log(maxStepFactor))`
     3. **单调二分零均值投影**：若全员在死区且 `gamma == 1.0`（即 `xRaw == xOld`），直接快路径 `xTrial = xOld`（逐位零扰动）；否则求标量平移 `c*` 使按固定 rank 顺序 `r = 0..nProcs_-1` 累加的 `f(c) = sum_r clamp(xRaw_r - c, L_r, U_r)` 归零（因 `xOld` 已满足盒界且近零均值，取区间 `[min_r(xRaw_r - U_r), max_r(xRaw_r - L_r)]` 必含零点，执行 60 步二分或在 `|f(c)| <= 1e-14 * nProcs_` 时早退）；令 `xTrial_r = clamp(xRaw_r - c*, L_r, U_r)`、`mTrial_r = exp(xTrial_r)`。
     4. **数学保证（IEEE-754 双精度口径）**：最终 `xTrial` **同时且严格满足** ① 全局盒界 `[scaleMin, scaleMax]`；② 相对 `xOld` 的单事件倍率严格 `<= maxStepFactor`（杜绝 `1.35 > 1.25` 泄漏）；③ 浮点零均值 `|mean(xTrial)| <= 1e-12`（按固定 rank 顺序 `r = 0..nProcs_-1` 求和，杜绝漂移与积分饱和）；④ 全员在死区且 `gamma == 1.0` 时快路径逐位零扰动。
3. **总权重公式、共享辅助函数与提交/回滚（解决 Sol 反例 1）**：
   - 提取共享静态/成员权重辅助函数 `computeCellVertexWeight(...)`，同时供 ParMETIS `vwgt` 与 profile 诊断重建（`C:3894–3919`）调用：
     - `proportional` 模式保持 `idx_t(kR) + positiveWeight(w)` 逐位不变；
     - `integralScale` 模式计算 `positiveWeight(m_owner * (scalar(dlbCellWeightK) + w))`，随后经过既有全局和缩放 `globalWeightSums` / `scaleIdxWeight`（并防御全零总权重）；`cellCostMode_ == "weighted"` 保持独立分支不变。
   - 私有 `reassignByParMetisAdaptiveRepart` 扩展回传 `ProposalOutcome`（`AcceptedChanged`、`AcceptedNoChange`、`Rejected`）：`AcceptedChanged` 与 `AcceptedNoChange` 提交 `workFeedbackLogScale_ = xTrial`，`Rejected` 回滚不提交；`skip` / 无基线保持原值。
4. **日志分离（解决 Sol 反例 4）**：
   - 既有 `Phase C ParMETIS work-feedback k:` 仅在 `proportional` 模式下打印（原格式零改动，不误导旧解析器）；
   - `integralScale` 模式新增独立前缀 `Phase C ParMETIS work-feedback m:`（逐 rank 已应用/试值倍率），且在所有自动检查触发/跳窗/探针事件打印 rank-0 单行结构化事件 `Phase C DLB-CTRL:`（记录 `step, windowSteps, mode, backOffCriterion, reason, action, lastI, I, futile, rem, nChanged, outcome, mMin, mMax, deadbandRanks, clampedRanks, maxWorkRank, minWorkRank`）；启动摘要打印完整模式与超参。

---

## 3. 科学计算 5 字段派活与验收契约

- **改动假设**：修复 `backOff` 状态机缺陷 + 将 `WorkFeedbackK` 升级为总权重乘性积分 `integralScale`（配 1D 投影三约束），可消除 `500w` 密集区加法杠杆不足与比例静差，在 500 步内压低 `48x8`（及 `16x24` / `8x48`）后期 `loadImbalance` 与墙钟耗时，且不误杀成长期、零物理精度损失；不改浮点/编译选项。
- **参考基线**：
  - Git：`v1706-dlb` @ `a606c70e`；仅改 `dsmcReplicatedMesh.{H,C}` + 新增专题回归与 `bjm8` 单入口控制脚本；
  - 本地编译：worktree 内加载 `doc/scripts/env-worktree.sh` 按 8 目标全编（`lagrangian/basic → decompose → reconstruct → molecularDynamics/general → dsmc → dsmcFoam+ → dsmcInitialise+ → reconstructPar`）并过 6/6 `ldd` + 3/3 `-help` + SHA 校验；
  - 本地回归算例：300 步物理基准复用 `run/zb-cylinder-react-validate`（与 `mig-extcheck-fix` `T1` 同源）；合成多 rank 回归基于独立临时副本（`L2–L5`）；
  - `bjm8` 500 步对照：同 2 节点独占作业（`amd_m8_768`, 384 核）内 **6 臂单次配对 A/B（不重复）**——`B0`（线上冻结 `deploy-v1135-20261210` 二进制 + `proportional + backOff=false`） vs `C1`（候选 `cand-v114p1-20261211` 二进制 + `integralScale + backOff=true(imbalance)`），覆盖 **`48x8`（omp8）、`16x24`（omp24）、`8x48`（omp48）** 三档。
- **正确性承诺（`v1.1-frozen` 修订口径）**：
  - **精确不变量**：`stuck_max == 0`（覆盖 `nTerminalOutputs=10` 全部 50 帧采样，已知边界为未打印步间 `stuck`）、全 rank 退避与积分状态 MPI 一致、旧配置（`proportional + legacy + backOff=false`）行为与 `V-1.13.5` 等价；`§35 P0` 对账差记为诊断观测字段（Phase 1 未改任何迁移计时代码，批量迁移与同步对照下 `B0` 自身存在既有多毫秒至秒级对账差，故不作一票否决硬门禁）；
  - **观测物理偏差门禁**：`bjm8` `500w`（197M 粒子）逐档 `|C1 - B0| / |B0|` 严守 **总粒子 `< 0.05%`、总能量 `< 0.02%`、末步与 50 帧累计碰撞 `< 0.20%`**（已知边界为 50 帧内精确正负抵消）；本地 1.95M 粒子 `L1` 能量容差按同配置 `B0` 3 次重复实测极差（`0.03190%`）定为 `< 0.05%`（注：单次配对报告观测偏差，不宣称为多重复统计等价证明）；
  - **本期排除项**：Phase 2/3、修改 `AcceptCheck` 公式、`5000w` 算例、覆写 `bjm8` 线上 `$D`；若 500 步窗口内自然轨迹未触发 `backOff` 装窗，如实记「500 步窗口零误杀、退避装窗未观测（由本地 L3/L4 全覆盖）」，不改冻结判据强造命中。
- **必须触发的行为与验证矩阵**：
  - **本地 WSL（Sol `--effort medium --test` + 1 个比较器负样本）**：
    - `L1`：`zb-cylinder-react-validate` 300 步物理与旧默认兼容回归；
    - `L2`：初态保护（`FutileRuns=1` 低于 `escalate` 首次必执行且 `futile=0`，覆盖 `imbalance` 与 `legacy`）；
    - `L3`：`imbalance` 拦停 `changedRatio > 0.1%` 震荡 + `SkipChecks=1/2` 装窗后恰有 1 次探针（且独立对比 `legacy` 不拦）；
    - `L4`：`escalate` 等号立即解除、`minGap`/`near-end` 冻结不消耗退避、`forced` 清空基线、MPI 多 rank 零分叉；
    - `L5`：`integralScale` 1D 投影三约束单测（含 Sol 反例 `[1.9,0.7,0.7,0.7]` 严验证 `maxStep <= 1.25` 与零均值）、空 cell / `k0=0` / 单粒子 / 全局缩放边界、负载反转回调与迁移后再定价、`AcceptedChanged`/`AcceptedNoChange` 提交 vs `AcceptCheck Rejected` 回滚；
    - `L6`：用既有日志解析脚本回放历史样本、`k0=0`、skip、拒收四类日志，确认 0 破坏。
  - **`bjm8` 上机门禁与 500 步三档配对**：
    - 编译验证：8 目标（及若使用则加 `liblagrangianFunctionObjects.so`）6/6 `ldd` + 3/3 `-help` + SHA-256；
    - 运行隔离验证：每臂记录 `FOAM_USER_APPBIN`/`FOAM_USER_LIBBIN`/`LD_LIBRARY_PATH`、`ldd` 解析路径与 SHA、两节点各 1 rank `/proc/<pid>/exe` & `/proc/<pid>/maps`（证明 `C1` 真加载候选 `libdsmcFoam+.so` 而非 `$D` 旧库）；
    - 触发信号：`Phase C DLB-CTRL:` 与 `work-feedback m:` 完整落盘，归档 `Iteration 10`/`490` 计时与 `Total Iterations=500`。
- **性能口径与预算上限**：
  - 同作业单次配对（不重复）比较 `48x8 / 16x24 / 8x48` 三档 `clock 10→490`、`total_loop_max_s`、各分阶段耗时、`loadImbalance` 曲线与逐臂 `memory.current` 峰值；双因素同时切换归因于 Phase 1 组合；
  - **预算上限**：`bjm8` 封顶 **1 次 16 核隔离编译作业 + 1 次 2 节点 500 步 6 臂作业（异常修复最多再补 1 次，总计 ≤ 4 节点时）**；若出现发散或同一失败无新证据复现，立刻停下交用户裁决。
