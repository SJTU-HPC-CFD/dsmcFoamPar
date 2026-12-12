**建议 Phase 1 采用两项可独立启用的改动**：backOff 按相邻两次有效观测的 `loadImbalance` 改善量判定，且每次已执行 DLB 只评价一次；WorkFeedbackK 保留现有 `vwgt` 路径，增加按物理 rank 保存的有界乘性积分。500 步三档可以比较早期响应和实际省下的分区调用，但现有轨迹不足以在三档都证明稳态收敛或退避生效。

以下 `C`、`H` 分别指 [src/lagrangian/dsmc/replicatedMesh/dsmcReplicatedMesh.C](src/lagrangian/dsmc/replicatedMesh/dsmcReplicatedMesh.C) 和 [同目录 dsmcReplicatedMesh.H](src/lagrangian/dsmc/replicatedMesh/dsmcReplicatedMesh.H)。本次仅做只读勘察，未修改文件、编译或运行算例。

## 1. backOff 的根因、状态转移与兼容

**首次误计可以由求解器源码直接复现。** 每步入口在 `src/lagrangian/dsmc/clouds/dsmcCloud.C:4591`。构造时 `remaining/count/lastChanged/lastImbalance` 全为零（`C:647–650`）。`autoRebalance()` 通过启用条件和 30 步门槛后，自动路径用全局 `maxT/minT` 得到正的 `checkImbalance`（`C:4860–4869,5067–5075,5134–5142,5192–5204`）。首次合格触发若启用 backOff 且采用默认参数，`0 < 0.001` 和 `checkImbalance >= 0 - 0.05` 同时成立，`count` 当场由 0 变 1（`C:5296–5301`）。默认 `FutileRuns=2` 时仍会执行；若配成 1，首次就可能跳过，除非触发 escalate。这个初态缺陷与作业环境、日志解析无关；它是否影响了历史 bjm8 作业，还取决于当时是否开启 backOff。

| 状态 | 当前全部写点及含义 | 推荐的新 `imbalance` 模式 |
|---|---|---|
| `lastExecImbalance_`、`lastExecChangedRatio_` | `C:649–650` 初始化；仅在分区函数返回后写入触发前的 `max(checkImbalance,1)` 和实际 `nChanged/nCells`（`C:5414–5422`）。拒收也经过此处，forced 的 `-1` 会被写成 `1`。 | 保留 `0` 表示无有效历史。自动尝试记录正的触发前值；forced 使比较历史失效并清计数。`changedRatio` 继续记录。 |
| `futileCount_` | `C:648` 初始化；`C:5301` 每个合格触发递增或清零，**跳过期间也会重复评价同一次尝试**；`C:5429–5431` 在所有权变化够大时再次清零。 | 空闲态且有历史时才评价：`I >= lastI - tol` 递增，否则清零；无历史维持 0。取消按 `changedRatio` 清零。进入跳过窗口后冻结计数，直到探针或 override 执行，重新开始一轮评价。 |
| `backOffRemaining_` | `C:647,5309–5312,5328–5334,5346,5422` 覆盖初始化、装窗、递减、到期置 `-1`、恶化解除、执行后回零。 | 保留 `0` 空闲、正数跳过、`-1` 下次合格触发必探针。装窗当次算第一次跳过；探针或 override 本次不再装窗，执行后以此次 `I` 为新基线。 |

**触发顺序须保留。** `MinGapSteps` 从上次**实际换主**计时，初次豁免；只有实际换主才更新步号和 rebalance 数（`C:4873–4884,5530–5531`）。SAR 和阈值均受 min-gap 约束；非 `legacyWindow` 路径的阈值还要求已有实际换主且 `ndecps_ >= dlbSteps_`，SAR 可以更早触发。两种模式的采样复位时机也不同（`C:5162–5187,5190–5228,5246–5249`）。near-end 先于 backOff，条件为 `remainingSteps < minRemainingSteps`；它可拦截 forced、探针和恶化解除，不应消耗退避状态。escalate 是合格触发上的**绝对水平** `I >= imbalanceThreshold × escalate`，等号即放行；它不会越过 cooldown 或 near-end。forced 列表走独立路径，`checkImbalance=-1`，不能用来测试自动退避（`C:5075–5086,5107–5130,5251–5296,5314–5347`）。

**拒收属于一次已付分区代价的尝试。** AcceptCheck 默认关，开启时结合预测最大工作量、迁移预算和全局最坏回本成本决定接受；拒收保留 owner，`nChanged=0`（`C:3292–3296,4406–4459,4482–4504`）。建议仍记录本次触发前 `I`、照常重开采样窗，在下一次有效观测评价效果。现有执行尾部会重置 SAR 并更新工作基线，skip 则提前返回（`C:5392–5397,5540–5551,5573–5577,5680`）。

**兼容方案。** 以下键共用前缀 `replicatedMeshDLB`。保留 `BackOff=false`、`BackOffChangedRatio=1e-3`、`BackOffTol=0.05`、`BackOffFutileRuns=2`、`BackOffSkipChecks=6`、`BackOffEscalate=1.5`（`C:2020–2047`）。新增 `BackOffCriterion=legacy`，专题显式选 `imbalance`。`legacy` 保留原双条件和按换主率清零，仅修首次无历史误计；`imbalance` 下旧键仍可读取，换主率只作诊断。这样已有显式配置不会静默改变意义。题中的 `futileLimit` 对应现有 `BackOffFutileRuns`，无需再设同义键。

**MPI 一致性。** 现有 extrema 来自 Allreduce 或 Allgather，门后还有一次触发标志全局 OR（`C:4885–4926,5350–5385`）。OR 只能统一执行，不能修复已经分叉的计数。建议在新模式中让 rank 0 用全局 `I` 作状态转移，广播动作及 `count/remaining/lastI`；所有 rank 在同一全局采样分支进入集合调用，统一决定是否进入 ParMETIS。回归时校验各 rank 的状态和 owner 版本。

## 2. WorkFeedbackK 的静差与方案选择

当前每次分区都重新分配局部 `workFeedbackKR`。有工作基线时，收集各 rank 的累计 wall 和 wait，计算窗口 `Wᵣ=max(Δwallᵣ−Δwaitᵣ,0)`，再取 `kᵣ=clip(k₀[1+gain(Wᵣ/W̄−1)])`；没有基线时使用 `k₀`。默认 `WorkFeedbackK=false`、`CellWeight=0`、`Gain=2`、`KMin=8`、`KMax=25`（`C:2050–2057,3208–3271`）。这是无跨事件记忆的比例控制。如果均衡需要长期维持异于 `k₀` 的价格，误差趋零时该价格也会被拉回，因而允许非零静差。另须核对触发量的口径：`TriggerWallTime=false` 默认取 evolve 增量减 migration 增量，开启时才取逐步 wall−wait；反馈始终取窗口 wall−wait，两者不必相等（`C:2015–2017,5042–5061`）。

分区器实际收到单约束、按**当前 owner** 取价的 `vwgt=idx_t(kᵣ)+positiveWeight(N^dlbAlpha)`。正 `k` 向下截断，粒子项有零值、取整和封顶，必要时总权重再缩放。`weighted` 分支直接使用 cell 模型，会绕开 `kᵣ`（`C:3135–3154,3429–3466,3630–3649`）。`tpwgts` 当前均分，`ubvec` 默认 1.01，约束的是代理权重；`AdaptiveRepart` 还接收 `vsize` 和 `itr`（默认 100），`PartKway` 不接收这两项，默认在 `I>1.6` 时切换（`C:3480–3509,3698–3705,3809–3825`）。即使代理权重达到目标，也没有等价的实测 `I` 上界。

**证据边界。** 48×8 的历史记录有 10 条触发、9 次实际换主、8 行反馈 `k`；最后一行 r2/r7 为 7.80/7.75，r38/r47 为 11.20/11.07。前两值低于源码默认下限 8，不能用全套源码默认值还原实跑。CSV 证明了后段平台及 rank 价格差异，不能单独区分比例静差、整数分辨率、迁移代价、区块重标号和节点差异各占多少。三档 pin、SHA 检查均为 PASS，仍需实跑字典及逐事件 `work → 分区 → 实测` 配对才能归因。[历史 CSV 第 2、3、6 行](doc/worklog/v2506/report/mig-extcheck-fix/evidence/bjm8-sweep-r2-summary.csv)

| 备选 | 单元迁移后的数学行为 | 速度、风险和适用边界 |
|---|---|---|
| **A．按 rank 积分，作用于 `vwgt`，推荐先做** | 用无量纲状态 `xᵣ=log(kᵣ/k₀)`，更新 `x′ᵣ=γxᵣ+α log(Wᵣ/W̄)`。旧 owner 的价格用于本次 proposal；迁入单元在下一事件按新 owner 重新定价。状态留在物理 rank。 | 连续同号小误差可累积跨过整数档。若重负载随单元迁走，旧 rank 残留积分会导致反向过调；需限制单次变化并观察换向。直接对有量纲 `k` 取 `k^γ`，在比例为 1 时会向 1 漂移。即使用归一式，`γ<1` 的非零平衡状态仍需残差维持，不能宣称严格去静差。 |
| **B．按目标 rank 积分，作用于 `tpwgts`** | 保持 cell 代理权重固定，用 `t′ᵣ ∝ tᵣ·exp(−α log(Wᵣ/W̄))`，约束各份额为正、有界且总和为 1。重 rank 下调目标份额，命令直接作用于目的分区。两种现有 API 都传入 `tpwgts`。 | 避开 `idx_t(k)` 截断，持续的物理 rank 速度差可以更直接补偿。但 greedyOverlap 可把原始 part 标签映射给另一物理 rank（`C:4257–4259,4294–4306`），导致纠偏落错 rank。需限定可交换的等份额标签或固定物理标签，并重新验证迁移成本。作为 A 无法跨档或明确存在 rank 容量差时的备选。 |

**A 的拟议初值和提交规则。** 新增 `WorkFeedbackMode=proportional` 保持旧字典行为，专题显式选 `integral`；沿用现有 `KMin/KMax` 和实跑的正 `CellWeight`，新模式启动校验 `0<KMin≤k₀≤KMax`。建议初值 `α=0.5`、`γ=1.0`、相对死区 2%、单事件最大倍率 1.20；另可试 `γ=0.95` 检验泄漏与残差的取舍。这些是待验证超参。死区内保持、死区外在 log 域限步再夹到上下界，仅保存夹紧后的状态以免积分饱和。首次无基线、窗口无有效工作、skip 时保持；有效窗口在各 rank 使用同一份 Allgather 向量按固定 rank 顺序计算试值。实际换主才提交，拒收回滚；**合法无换主若也一律回滚，亚整数误差可能永远跨不过一档**，应区分拒收与自然 `no_change`，后者允许提交有界试值。现有返回值单靠 `nChanged=0` 无法区分两者，宜在私有调用接口回传 proposal 结果（`H:246`, `C:4482–4504,5414`）。对象新建、重启或 rank 布局改变时冷启动。无需增加 cell 级状态；跟随 cell 搬迁的持久成本估计属于另一套模型，超出本阶段。

## 3. 500 步能验证什么

下表是历史 **1000 步作业的前缀**，数值为触发时、执行前的 `I`。把作业终点改成 500 会改变 near-end 决策，因此不能直接把前缀当作 500 步验收基线。[CSV 第 2、3、6 行](doc/worklog/v2506/report/mig-extcheck-fix/evidence/bjm8-sweep-r2-summary.csv)

| 布局 | 前五个触发步 | 对应 `loadImbalance` | 按新判据回看，`tol=.05, FutileRuns=2` |
|---|---|---|---|
| 48×8 | 75、175、275、375、475 | 2.683、3.824、1.709、1.734、1.525 | 两次恶化均被下一次明显改善隔开，未形成连续两次无改善。 |
| 24×16 | 100、200、300、400、500 | 2.810、2.228、1.421、1.341、1.263 | 四次相邻改善均超过 .05；此窗口没有自然止损样本。 |
| 8×48 | 100、200、300、400、500 | 1.801、1.653、1.347、1.327、1.301 | 最后两次改善仅 .020、.026；若前序尝试均执行，最早到 500 才可装窗，且可能先遭 near-end 拦截。 |

首次执行建立工作基线，第二次才可能产生反馈，第三次触发才可能观察第一轮反馈的效果。48×8 在 475 步后的尾窗最多 25 步，其他两档第 500 步动作没有后续观察窗。`dlbSteps_` 是阈值触发资格之一，`SkipChecks` 数的是**合格触发**，两者都不能直接换算成固定跳过步数（`C:5162–5167,5192–5194,5296–5334`）。因此：

- **bjm8 三档**各做同终点、同初态、同绑核与字典的配对对照。用旧反馈/新积分 × 旧退避/新退避四臂区分主效应和交互，记录各臂 backOff 总开关。比较相同步窗的实测 `I`、最大 rank 工作、实际调用数、迁移与分区耗时；即使未触发也记录采样，避免只比较幸存触发。500 步能够显示响应方向；没有连续平台、探针或足够尾窗时，对相应结论记“未观测”。不调整冻结判据来制造命中。
- **日志**保留现有 `triggered`、`work-feedback k:`、`acceptance:` 行及格式。新增独立前缀、rank 0 单行事件日志，记录 `step/windowSteps/metric/reason/action/lastI/I/count/remaining/nChanged/proposalOutcome`；反馈另记 `kOld/kTrial/kApplied/intK`、死区和限幅 rank 数、最大最小工作对应 rank。可复用已有分区前后 `vwgt` 诊断（`C:3897–3913,3979–3981,4522`）。用这些字段分开计数“提出触发、实际调用、接受换主”，避免把九次换主解读成九次反馈。
- **WSL 最小专项回归**复用既有不均衡小算例与物理回归入口。① 首次自动触发，`FutileRuns=1`、低于 escalate，断言执行且计数为 0。② 连续两次改善不足、其中一次换主率明显超过 0.1%，断言仍装窗，跳满指定次数后恰有一次探针。③ 跳过期间覆盖 escalate 等号立即解除，并分别覆盖 min-gap、near-end 和 forced 的优先级。④ 给定两 rank 工作序列，验证同号误差跨整数档、死区保持、误差反转后回调、上下限无隐藏积分；在小网格实际换主后核对按新 owner 取价。⑤ 分别覆盖 AcceptCheck 拒收、自然零变化和实际换主的提交语义，并核对所有 rank 状态一致。确定性状态转移可用固定输入回放，MPI 小算例验证真实集合调用。正式三档保留原周期；缩短窗口仅用于专项回归。

**预计只需改两个源码文件**：`H:200–226,246` 增加模式、每对象 rank 积分状态和私有返回信息；`C:647–650,2020–2057,3208–3271,4482–4504,5296–5347,5414–5432` 实现配置、状态转移、提交和诊断。选用每对象持久状态意味着本方案**必须改 `.H`**。三档参数写入各自独立实验目录的 `system/controlDict`。按项目基线依次编 `lagrangian/basic → decompose → reconstruct 库 → molecularDynamics/general → dsmc → dsmcFoam+ → dsmcInitialise+ → reconstructPar`，本地入口带 `--with-reconstruct` 并验六件产物；replicatedMesh 小回归按站点入口运行，线程数与绑核域宽度一致。[doc/ops/baseline.md:7–9](doc/ops/baseline.md#L7)