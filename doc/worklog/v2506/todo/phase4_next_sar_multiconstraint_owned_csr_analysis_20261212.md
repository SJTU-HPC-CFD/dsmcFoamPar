# Phase 4 后续优化方向深度分析：基线重排、完整事件 SAR、多约束阶段划分与 Owned-cell CSR

- **日期**：2026-12-12
- **状态**：只读架构分析与待办备忘（未改动源码，未立项，未提交作业）
- **基线说明**：
  - 主树 `HEAD = bca0e923`（对应 `bjm8` 生产 `V-1.14`）：**不含** Phase 4 Wave 1/2。
  - 隔离树 `.worktrees/opt-500w-v114`（累计补丁 SHA-256 `05472c8e9854803ea99858794cafd1b3482b11a2994b8e71f1457273998a402a`）：**已含** Phase 4 Wave 1（`N1–N5 + D1`）与 Wave 2（`M1/M2 + F1/F2 + D1`）。
  - 下文全部源码行号均相对于隔离树 `.worktrees/opt-500w-v114/`；实测数据取自 Wave 1/2 正式归档报告及 `doc/worklog/v2506/report/opt-500w-v114/evidence/bjm8-p4-p2-diagnostics.csv`。
  - 缩写约定：`R` = `src/lagrangian/dsmc/replicatedMesh/dsmcReplicatedMesh.C`，`RH` = `dsmcReplicatedMesh.H`，`C` = `src/lagrangian/dsmc/clouds/dsmcCloud.C`，`CH` = `dsmcCloud.H`，`CI` = `dsmcCloudI.H`，`F` = `src/lagrangian/dsmc/macroscopicProperties/derived/combined/dsmcVolFields/dsmcVolFields.C`，`N` = `src/lagrangian/dsmc/collisionPartnerSelection/derived/noTimeCounter/noTimeCounter.C`，`I` = `src/lagrangian/dsmc/boundaries/derived/generalBoundaries/dsmcFreeStreamInflowPatch/dsmcFreeStreamInflowPatch.C`，`P` = `src/lagrangian/dsmc/clouds/dsmcMemProfile.C`，`S` = `applications/solvers/discreteMethods/dsmc/dsmcFoam+/dsmcFoam+.C`。

---

## 0. 最终收口共识与实施排序（2026-12-12 终版更新）

1. **500w 最终决策：立即冻结 Wave 1+2 求解器方案，新增优化包 = 0**。
   - **明确排除项**：不做多约束 DLB（ParMETIS `ncon > 1`）；不做 SAR 算法创新与三阶段沉没成本 `AcceptCheck`（历史 §21/§31/§33/§41 已完整实现并实测，因预算拒绝型死锁已主动定为 `AcceptCheck false`）；不做常规计数 `Iallgather Wait` 重叠（`N1` 后常规 `countWait = 0 s`）与全面异步迁移。
   - 当前在 500w 上要拿到 ≥5% 端到端收益（`8×64` 需净省 `12.15 s`、`16×32` 需净省 `11.20 s`），暂无低风险、高把握的单点小改；最大风险反而是 `64×8`/`32×16` 主力档缺 Wave 1+2 实测与节点级 cgroup v1 内存证据缺失。
2. **三条关键事实纠偏与边界**：
   - **SAR 双向误差与历史 `AcceptCheck` 核实**：① 当前实现存在 `tdecps_` 永久累计（压制）与 `cumulative` 不清 `productiveTime_`（重叠正向漂移）双向抵消；② 此前误判 `autoRebalanceFullAcceptCostSum_ += peaks[0]` 为取值 Bug，经核对 `R:4603–4604`（主树 `L4603–4604`）确认它本就是喂给 §21 `AcceptCheck` 的增量回本门槛 `gateCost`（剥离已发生的 ParMETIS 沉没成本），逻辑无误、仅命名易误读；③ 站在 IEEE TPDS 视角，经典 SAR 原论文（Nicol & Saltz）本就是单次成本 + 非重叠窗口 + 无超参，极简 SAR 不足作为独立创新点，仅保留作 1000+ 步长程实测出现压制时的轻量卫生修补。
   - **500w 累计阶段错位极小**：由 Wave 2 实测 `PD-next2` 算出，$\Gamma_{AB} = \max_r A_r + \max_r B_r - \max_r(A_r+B_r)$ 在 `16×32` 为 **`0.00 s`**（A、B 最慢同为 `r13`），在 `8×64` 仅 **`4.80 s`**；不立项多约束 DLB。
   - **Owned-cell CSR 仅作 5000w 按需容量兜底**：`migrateInterval != 1` 时确实存在非 owned 粒子；`dsmcVolFields` 存在 `G+1` 双端隐式契约（单独缩短 `offsets` 会空指针崩溃）；5000w 必须先拿收口版原版摸底真实节点 RSS，仅当超限且主因在 occupancy 时才启动 Stage 1，过门即停。
3. **最终执行顺序（详见 §6）**：
   - **500w**：修 cgroup v1 采集脚本 → 用隔离候选完成 `64×8 / 32×16 / 16×32 / 8×64` 四档同版本闭环与内存门禁 → 人工审阅补丁合入主树与生产 → 转入正式论文多重复实验（仅当主力档补测暴露出明确、可复现、端到端 ≥5% 局部热点时破例评估 1 个小包）。
   - **5000w**：原版先摸底（4 类硬证据）→ 容量不足再按需做 CSR Stage 1（过门即停）或直击真凶数组 → 仅在 1000+ 步实测出现可归因压制时修 `tdecps_`。

---

## 1. 原 8 项优先级总表 vs 隔离树现状对账

> 【说明】隔离树多项优化开关默认关闭（见 `C:1384–1389`、`F:3308–3314`），需显式配置启用；以下实测收益仅覆盖 `8×64` 与 `16×32`，`64×8` 与 `32×16` 均**待实测**。

| 原优先级 | 专题 | 核验结论 | 隔离树现状与新优先级 |
|---|---|---|---|
| P0 | 精确性能拆账 | **部分证实** | 已有 D1 三段极值、事件成本与 trace（`C:6046,6306,6641–6651`，`R:5191–5245,8144–8146`）；仅缺**逐步关键路径归因**（分离 `extCheck` 到达偏斜与纯 MPI）。保留 **P0（轻量补齐）**。 |
| P1 | 入口粒子生成并行化 | **部分证实** | `N2` 已将 `inflow_plan_s` 均值由 `11.99→4.80 s`（`8×64`）/ `10.92→3.81 s`（`16×32`），仅剩外层面计划与 RNG 串行残余（`I:242–247,562–604,687–725,768–803`）。降至 **P2**。 |
| P1 | 直通场采样优化 | **部分证实** | `F1/F2` + `N3` 已将 `post max` 降 `15%–27%`、`field_direct` 线程尾差 `1.85×→1.34×`（`8×64`）（`F:1066–1068,3308–3314,6772,7539,7791–7796,8329–8354`）。`64×8`/`32×16` **待补测**；残余优化降 **P2**。 |
| P1 | DLB 初始划分与局部成本 | **证实，需修正基线** | 已有体积/边界因子、`integralScale` 反馈与 $AN+BN^2+CQ+D$ 接口（`R:1284–1315,1477–1479,3563–3572,3817–3866`）；缺口在于阶段感知目标与解耦互斥约束。升至 **P1 首位**。 |
| P2 | MPI 接收解包与计数重叠 | **部分证实 / 重叠推翻** | `N5` 已有批量 ID 与并行解包（`R:8750–8816`），但 `midMig` 仍有 `15.0 / 8.2 s` 极差（需分清粒子量 vs 单粒子耗时，降 **P1/P2**）；`deferRegularCounts()` 早已实现（`R:9831–9849`，`C:5317–5349`），且 `N1` 已将常规 `countWait` 压至 **`0 s`**（`R:8925–8931,9882–9886`），**计数重叠退出主线**。 |
| P2 | SAR 成本与触发策略 | **证实（不作论文算法创新）** | 存在 `tdecps_` 永久累加与 `cumulative` 重叠累加双重偏差（`R:5622–5724,5952–5972`）；历史 §21/§41 已实测并关闭 `AcceptCheck`（预算拒绝死锁）；`FullAccept += peaks[0]` 实为供 `AcceptCheck` 使用的 `marginal` 增量成本（非逻辑 Bug）。**仅留作 1000+ 步按需卫生修补**。 |
| P2 | `infoMeasurements` 优化 | **证实** | `CI:358–382` 仍全网格静态分块，`C:6806–6831` 有 1 次粒子数 Allreduce + 6 次标量 `reduce()`；但仅输出步触发且 `S:276–283` 已有现成 `infoWall` 计时。先查日志 `infoWall` 再决定，维持 **P2**。 |
| P3 | Owned-cell occupancy | **部分证实** | `N4` 仅并行化分类双扫描（`n4Scan = 0.21–0.76 s` 不代表全扫归零），主路径仍留至少 5 次 $O(G)$ 遍历（`C:1685–1901`）。500w 保持 **P3**，5000w 升为 **长期架构 P1**。 |

> **关于 `extCheck`（`36.59 s` @ `8×64` / `47.34 s` @ `16×32`）的结论**：`R:7949–7984` 每步对 1 个整数做 `MPI_Allreduce(MAX)` 协商 flat/extended 协议，隔离树已有 `replicatedMeshMigOverlapExtCheck`（`R:99,8124–8136,8235–8256`）。该 36–47 s 等待大概率以 `preBarrierA` 跨 rank 到达偏斜为主（具体到达偏斜 vs MPI 固有开销占比**待逐步诊断拆账**）；即使移除 `extCheck`（例如评估静态可证明全程 flat 模式），到达偏斜仍可能转移至随后的 `sizeExchange`。现阶段**不推荐**全面异步迁移。

---

## 2. 专题一：SAR 成本模型与历史 `AcceptCheck` 复盘（归档参考，仅 1000+ 步按需卫生修补）

### 2.1 双重累计误差的源码事实与数学证明

**【源码事实】**
- 入口与默认模式：`legacyWindow`（`R:5605–5663`）在评估后清零 `productiveTime_`；默认 `cumulative`（`R:2528–2529,5665–5724`）评估后**仅清 `sarEvalSteps_`、保留 `productiveTime_`**，且阈值触发额外要求 `autoRebalanceCount_ > 0`。
- 成本累加与重置：`R:5931–5972` 每次执行尝试（包括拒绝和无变化尝试）都执行 `tdecps_ += globalDecWall`，随后重置 `tidl_`、`nEvalPeriods_`、`sar_`、`productiveTime_`，**不重置 `tdecps_`**。

**【数学推导】**
记第 $j$ 个非重叠窗口各 rank 的生产时间向量为 $X_j$，极差算子 $D(X) = \max_r X_r - \min_r X_r$，历次 DLB 尝试成本为 $c_1,\dots,c_m$，目标单次参考成本为 $C_*$。当前第 $k$ 次有效评估的均值指标与目标非重叠指标 $W_k^* = \frac{\sum_{j=1}^k D(X_j) + C_*}{k}$ 之差为：

$$W_k^{\mathrm{cum}} - W_k^* = \frac{\sum_{i=1}^m c_i - C_*}{k} + \frac{1}{k}\sum_{j=1}^k \left[D\!\left(\sum_{\ell=1}^j X_\ell\right) - D(X_j)\right]$$

- **第一项（历史成本记忆）**：随 $m$ 增大持续抑制 SAR。
- **第二项（窗口重叠累加）**：若最慢/最快 rank 固定，可化为 $E_{\mathrm{overlap}} = \frac{1}{k}\sum_{j=1}^k (k-j)D(X_j)$，最早窗口被重复计入 $k$ 次。
- **为什么单改 `tdecps_ =` 会反噬**：设每窗极差稳定为 $d > 0$ 且极值 rank 固定：
  - 当前 `cumulative`：$W_k^{\mathrm{cum}} = \frac{k+1}{2}d + \frac{C}{k}$，差分 $\Delta W_k^{\mathrm{cum}} = \frac{d}{2} - \frac{C}{k(k-1)}$，当 $k(k-1) > \frac{2C}{d}$ 即转正触发；
  - 理想非重叠窗口：$W_k^* = d + \frac{C}{k}$，差分 $\Delta W_k^* = -\frac{C}{k(k-1)} < 0$，稳定失衡不会因重复计数自动转正。
  - **结论**：原实现两项偏差方向相反、存在脆弱抵消；若只将 $C$ 替换为最近一次成本（尤其在廉价无变化尝试后），重叠正向漂移 $\frac{d}{2}$ 失去抑制，存在过触发/震荡风险。

### 2.2 完整事件成本的准确口径与源码 Bug

**【源码事实】** `R:5191–5208` 定义 $M = \sum_{j=\mathrm{collState}}^{\mathrm{accMig}} \mathrm{eventCosts}_j$，$F = \mathrm{eventCosts}_{\mathrm{repart}} + M - \mathrm{eventCosts}_{\mathrm{rebuildCells}}$（对各 rank 本地和取 `MPI_MAX`）：

| 子项 | 源码位置 | `globalDecWall` | `marginal` | `full` |
|---|---|:---:|:---:|:---:|
| 旧碰撞状态归属快照 | `R:5832–5842` | ✓ | — | ✓ |
| 建图、反馈、权重、ParMETIS、提案处理 | `R:5844–5867` | ✓ | — | ✓ |
| `rebuildMyCells` | `R:4935–4936,5896` | ✓ | ✓ | ✓（已去重） |
| 碰撞状态迁移 | `R:5875–5882` | ✓ | ✓ | ✓ |
| 粒子迁移 & `updateParticleCounts` | `R:5885–5895` | ✓ | ✓ | ✓ |
| 换主后 `buildCellOccupancy` | `C:5459–5472` | **—** | ✓ | ✓ |
| 换主后 arena `compact` | `C:5488–5489` | **—** | ✓ | ✓ |
| 累计场迁移 `accMig` | `RH:49,R:5197–5214` | **待核实调用点** | 有上报则计 | 有上报则计 |

- **历史 `AcceptCheck` 与 `FullAccept` 命名更正（已核对主树 `L4585–4659` 与 `dlb_further_opt.md` §21/§41）**：
  - `R:5200–5212`（主树 `L4963–4984`）中 `autoRebalanceFullAcceptCostSum_ += peaks[0]` 累加的是 `marginal` 而非 `full`；但核对 `L4603–4604` 确认，该字段本就是喂给 §21 `replicatedMeshDLBAcceptCheck` 当候选增量回本门槛 `gateCost` 使用的（ParMETIS 已发生属于沉没成本，候选验收只计增量迁移+重建成本），**逻辑符合原意，并非取值 Bug，只是变量命名带 `FullAccept` 容易误读**。
  - **历史已验证结论**：三阶段决策（`replicatedMeshDLBMinRemainingSteps` 尾部护栏 + `replicatedMeshDLBAcceptCheck` 候选增量回本判据与全局 `MPI_Allreduce(MAX)` 一致性保护 + 执行后统计）已在 §21/§31/§33 完整实现并实测；后在 §41（`dlb_further_opt.md:L5384–5405`）发现大迁徙工况下存在**“预算拒绝”型死锁**，已主动将生产基线定回 `AcceptCheck false`。**后续严禁重复立项三阶段候选拒绝门。**
- **TPDS 学术定位与工程收口**：Nicol & Saltz 原始 SAR 本身即单次成本 + 非重叠窗口 + 无超参，且源码 `R:5445–5459` 用 `max-min` 区别于原论文 `max-mean`。继续在 SAR 上堆叠 EMA $\alpha$、限幅、$\eta$、$\rho$ 等参数不仅易调崩，也无法成为 TPDS 独立创新点。**最终原则**：500w 不动 SAR；仅当 1000+ 步长跑实测出现可归因于 `tdecps_` 永久累加的压制或异常时，做零新增超参的最小卫生修补（清除永久累计、保持与硬阈值清晰分工）。
- **独立控制结算口径（若后续需长程修补参考）**：在 `RH:439` 建立不依赖诊断开关的 `pendingControlEvent`，在所有 rank 一致点做 1 次 `MPI_MAX`（严禁各子项独立峰值相加）：

$$C_e = \max_r \left(T^{\mathrm{localDec}}_{e,r} + T^{\mathrm{occ}}_{e,r} + T^{\mathrm{compact}}_{e,r} + T^{\mathrm{acc,outside}}_{e,r}\right)$$

### 2.3 推荐控制公式、协同规则与 4 臂消融

- **非重叠窗口递推**：每窗仅消费一次增量 $X_{r,k} = \sum_{t\in W_k} p_{r,t}$，$D_k = \max_r X_{r,k} - \min_r X_{r,k}$；窗口不等长时按总步数归一化：

$$S_k = S_{k-1} + D_k,\qquad W_k = \frac{S_k + \widehat C_m}{\sum_{j=1}^k L_j},\qquad \mathrm{SAR}_k = W_k - W_{k-1}$$

- **完整事件限幅 EMA**（仅由真实换主事件更新；拒绝/无变化尝试单独记账，不得覆盖 $\widehat C_m$）：

$$C'_m = \mathrm{clip}\!\left(C_m,\, 0.5\widehat C_{m-1},\, 2\widehat C_{m-1}\right),\qquad \widehat C_m = (1-\alpha)\widehat C_{m-1} + \alpha C'_m \quad (\alpha \in [0.25, 0.5])$$

- **末尾经济性保护（先影子记录再启用）**：估算单步可回收上界 $g_k^{\mathrm{upper}} = (\max_r X_{r,k} - \mathrm{mean}_r X_{r,k})/L_k$ 与历史回收率 $\eta$，要求 $H_{\mathrm{remain}} \ge H_{\min}$ 且 $H_{\mathrm{remain}}\eta g_k^{\mathrm{upper}} > (1+\rho)\widehat C_m$（例：500 步第 400 步仅剩 100 步，若净损失 9 s 则需每步多省 `90 ms` 才回本）。
- **协同边界与风险**：`WorkFeedbackK` 独立累计、不得随 SAR 窗口清零；`backOff` 跳过不伪造执行成本；**重点风险**：非重叠 SAR 在稳定失衡下可能出现**首次触发死区**（默认 `cumulative` 首次成功换主前禁用阈值触发），首轮消融必须显式观测首次触发行为。

| 消融臂 | 窗口模式 | 成本口径 | 验证目的（固定 `PD-next2` 其余配置） |
|---|---|---|---|
| **S0** | 当前 `cumulative` | 永久累计 `globalDecWall` | 原基线 |
| **S1** | 当前 `cumulative` | 最近一次 `globalDecWall` | 单因素检验去历史累加的反噬 |
| **S2** | 非重叠窗口 | 最近一次 `globalDecWall` | 隔离窗口重叠效应 |
| **S3** | 非重叠窗口 | 完整事件限幅 EMA | 推荐联合方案（同步记录最近 full 影子决策） |

- **步长与拓扑**：500 步优先 `16×32` 验证尾段第 400 步负收益（再扩 `8×64`）；`1000+` 步验证历史成本压制是否消除与长程壁钟收益。

---

## 3. 专题二：多约束阶段划分（ParMETIS `ncon > 1`）评估【已决定当前不实施，仅归档备查】

### 3.1 关键路径错位模型与 Wave 2 实测验证

存在步内硬同步屏障时，简化关键路径为 $T_{\mathrm{step}} \approx \max_r A_r + \max_r M_r + \max_r B_r + T_{\mathrm{other}}$（$A$ = `preBarrierA` 移动/入口/壁面，$M$ = `midMig` 迁移，$B$ = `postBarrier` 碰撞/采样）。定义阶段错位惩罚：

$$\Gamma_{AB} = \max_r A_r + \max_r B_r - \max_r(A_r + B_r),\qquad \Gamma_{AMB} = \max_r A_r + \max_r M_r + \max_r B_r - \max_r(A_r + M_r + B_r)$$

**【实测数据】** 基于 `evidence/bjm8-p4-p2-diagnostics.csv`（500w，500 步，`PD-next2`）精确计算：

| 档位 | $\max A$（rank） | $\max B$（rank） | $\max(A+B)$（rank） | **累计 $\Gamma_{AB}$** | $\max M$（rank） | **累计 $\Gamma_{AMB}$** |
|---|---:|---:|---:|---:|---:|---:|
| **`8×64`** | `125.44 s` (`r1`) | `57.23 s` (`r0`) | `177.87 s` (`r5`) | **`4.80 s`** | `28.84 s` (`r7`) | **`17.68 s`** |
| **`16×32`** | `110.77 s` (`r13`) | `54.86 s` (`r13`) | `165.64 s` (`r13`) | **`0.00 s`** | `21.88 s` (`r5`) | **`4.04 s`** |

- **判断**：500 步累计可能掩盖窗口级慢 rank 轮换（窗口级 $\Gamma_{AB}$ 未实测），但现有证据表明 500w 上 A、B 累计错位极小（`16×32` 为 `0.00 s`、`8×64` 仅 `4.80 s`）。**本轮已最终决定不立项多约束 DLB**；下方设计仅作长期技术备查。

### 3.2 现有 ParMETIS 接入点与方案 A / B 设计

**【源码事实】**
- 初始 METIS（`R:1530–1541`）、动态 `PartKway`（`R:4215–4220`）与 `AdaptiveRepart`（`R:4225–4231`）当前均为 `ncon=1`、`wgtflag=2`、`adjwgt=NULL`、`tpwgts=1/P`、`ubvec=1.01`、`itr=100`、`seed=42`；`R:3911–3932` 中 $>2$ rank 默认 `vsize ∝ N^{0.5}`；`R:3935–4084` 已具备按维度累计、缩放与溢出检查底座。
- **互斥提醒（`R:3563–3567`）**：动态边界因子当前要求 `integralScale` 且**排除 `weighted` 模式**，叠加前须解耦。

**【设计对比】**
- **方案 A（阶段感知单约束，`ncon=1`，短期首选）**：构造归一化单元代理 $w_i = \lambda_A \frac{a_i}{\bar a} + \lambda_B \frac{b_i}{\bar b}$（首轮冻结 `0.7/0.3` 对照，禁止与 SAR 同时动态漂移），区分于历史已证伪的均匀 A/L 权重。
- **方案 B（双约束 ParMETIS，`ncon=2`，长程/强异质/5000w）**：仅改动态 DLB，保持 `vwgt[2*i]` / `vwgt[2*i+1]` 连续排布：
  - **单元级低开销代理（系数待标定）**：
    - 约束 A（移动+壁面+入口）：$a_0 + a_1 N_i^\alpha + a_2 N_i f_i^{\mathrm{wall}} + a_3 J_i$（$J_i$ 为静态入口面积×通量代理，初始化计算）；
    - 约束 B（碰撞+采样）：$b_0 + b_1 N_i + b_2 Q_i + b_3 N_i$（优先复用有效 `cellCostQ_`，核实图分片 rank 与物理 owner 分发一致性；无可靠 $Q_i$ 时可用有界 $N_i(N_i-1)/V_i$，严禁无界 $N_i^2$）。
  - **二维 `WorkFeedbackK`**：沿用 `R:3622–3624` 积分投影扩展至 `[rank][phase]`：$e_{rc} = T_{rc}/\bar T_c - 1$，$x'_{rc} = \mathrm{project}((1-\gamma)x_{rc} + \alpha_c\,\mathrm{deadband}(e_{rc}))$，$w_{ic} = u_{ic}\exp(x'_{\mathrm{owner}(i),c})$；仅采有效工作（剔除等待/DLB/诊断）；初版保持 `tpwgts = 1/P`（禁同时调权重与 `tpwgts` 双重纠偏）。
  - **全维度安全量化**（复用并扩展 `R:3935–4084`）：$q_{ic} = 1 + \lfloor\frac{(B-V)u_{ic}}{\sum_j u_{jc}}\rfloor$，保证 $1 \le q_{ic}$ 且 $\sum_i q_{ic} \le B$，逐维检查 NaN、负值、全零、单点可行性 $\max_i w_{ic} \le ub_c\sum_j w_{jc}/P$。
- **ParMETIS 多约束实战红线**：
  1. `ubvec` 从 `1.01` 放宽至 `[1.05, 1.05]` / `[1.05, 1.08]`；
  2. 入口/壁面极稀疏，**绝不单独设为硬约束**，须作 A 维增量；
  3. **暂不做 `ncon=3` 控迁移**：迁移量由 `vsize = v_0 + v_p N_i + v_f F_i`（含碰撞/累计场）+ `itr`（以 `10/100/1000` 探索，标定严禁代入含等待的 `extCheck`）+ 候选验收控制；第 3 维仅留给已证实独立的内存瓶颈；
  4. 核对 `PartKway`（无 `vsize/itr`）、提案评分、owner 后处理与 dump/replay 是否隐含 `ncon=1`。

### 3.3 专题一/二备查实施顺序（当前已搁置，执行口径以 §6 为准）

| 阶段 | 内容 | 推进门控 |
|---|---|---|
| **P0** | 明确区分 `marginal`（供 §21 `AcceptCheck`）与完整事件成本（独立结算），增加影子 SAR 与窗口级 $\Gamma_{AB}$ | 成本闭合、诊断开关不影响控制 |
| **P1** | 零新增超参极简 SAR 对照（仅在 1000+ 步出现压制时启用） | 长程触发稳定性 |
| **P2** | 固定 SAR，对照原权重 vs 方案 A（阶段感知单约束） | A 阶段峰值、总墙钟、迁移代价 |
| **P3** | 固定 SAR，对照方案 A vs 方案 B（`ncon=2`，当前明确排除） | 仅在窗口级 $\Gamma_{AB}$ 持续显著且净收益为正时重估 |

- **实施前必核 6 项**：`accMig` 真实生产者与时序；`R:2204` 开关与 `finishDLBStep` 相对 `accMig` 顺序；上一步 wall 采样是否把 DLB 本身计入 productive/`WorkFeedbackK`；`cellCostQ_` 跨 rank 一致性；提案验收/后处理是否隐含 `ncon=1`；窗口级 A/B 慢 rank 错位程度。

---

## 4. 专题三：Owned-cell CSR 全链路架构设计（面向 5000w）

### 4.1 消费者清点与三条硬源码约束

**【源码事实】** 定向检索 `.worktrees/opt-500w-v114/src/lagrangian/dsmc/` 命中 56 个源码文件：
- **明确依赖 `offsets.size() == G+1` 的契约点**：`CI:359`（`infoMeasurements`）、`C:2632,5393`（反应 append 校验）、`F:1733`（扁平视图判定）、`M:3376`（DLB 统计），以及构造端 `C:1848,1998,2048`。（注：`M:2150` 的 `cellFaceOffsets_` 属网格拓扑，不可缩短。）
- **三大决定架构的发现**：
  1. **非 owned 粒子确实存在**：`C:3607–3610` 明确当 `replicatedMeshMigrateInterval != 1` 时碰撞前可能含非 owned 粒子；入口/壁面/电子/控制器处亦可能出现。不可仅凭 `migrateInterval == 1` 无条件硬切，计数阶段必须逐粒校验 `globalToLocal[g] == -1` 并安全回退兼容路径（严禁静默丢弃或折叠至 local 0）。
  2. **`dsmcVolFields` 双端空指针红线**：`F:7775,7833` 在扁平视图有效时传空旧容器指针，而 `F:1730–1737` 用 `G+1` 判定扁平布局——**单独改短 `offsets` 会直接触发 `F:1827,2409,2717` 空指针访问**。调用端、接收端与分段器必须通过统一的只读 `OccupancyView` 同批切换。
  3. **既有共享底座可复用**：`C:3649–3651,3676–3677`、`M:6612,6629,6724`、`F:3360` 已有 `ownedCellIndex_`、owned remainder 压缩与 `ownerVersion` 失效机制，优先复用避免新增多份 `4G` 映射。
- **消费者分类**：
  - **① 顺序遍历（天然适配 local CSR）**：`noTimeCounter` 两套路径（`N:459–774,955–1225`）、`infoMeasurements`（`CI:353–380`）、`dsmcVolFields` direct/shared 缓存（`F:1697–1850,2356–2824,7539–7838`）、`M:3375–3518` 统计，以及衍生碰撞/QK 反应/球柱坐标系等旧容器消费者（注意部分旧碰撞模型按值复制整张 `List<DynamicList<...>>`）。
  - **② 按全局 cell 随机访问/可变操作**：`reactionOccupancyAppend`（`C:2194–2716`）、旧容器按需物化与可变插删（`CI:117–124`、`C:2725–3092,3747–3818,7846–7882`）。

### 4.2 数据结构选型（先 A 后 B）与构建流水线

- **当前每步固定全局扫描**：`C:1691–1892` 至少 5 轮 $O(G)$ 扫描，逻辑流量 **`28 B/G-cell`**（`reuseCursor=true`；`false` 为 `32 B/G-cell`），叠加每线程逻辑长度 $G$ 的 `dsmcLazyZeroLabelArray`（`C:1559–1583`）、反应后派生列表全局扫（`C:2480–2528`）与旧容器物化（`C:2734–2749`）。
- **方案对比（推荐先 A 后 B）**：
  - **方案 A（共享 `globalToLocal[G]` + 局部 CSR `O+1`）**：最坏 $O(1)$ 单次随机读，复用已有 owned index 时新增映射接近零；换主重建 $O(G)$（仅换主事件发生，非每步）。
  - **方案 B（256-cell 稀疏位图 / 紧凑哈希）**：5000w `64×8` 相对独立 A 映射才再省 `192 MB/rank`（`6.15 GB/node`），但热路径分支和换主目录重建复杂度显著更高；待映射成实测瓶颈后再考虑。
- **推荐布局与不变量**：
  - 保留粒子 `cell()`、网格、RNG、迁移消息和写盘全部使用 global ID；内部 `OwnedOccupancy` 维护 `index`（只读共享，含 `ownerVersion`）、`generation`（应对反应追加/删除/compact 导致的指针失效）、升序 `localToGlobal[O]`、复用 `countsOrCursor[O]`、`offsets[O+1]`、线程私有 `sliceCounts[O]` + `touched`、`activeLocal`/`collisionLocal`/`ordered`。
  - 统一对外只读 `OccupancyView`（`valid()` / `complete()` / `ownerVersion()` / `rangeGlobal(g)` / `rangeLocal(l)` / `activeGlobalCells()` / `ownedCollisionGlobalCells()` / `orderedParcels()`），禁止在旧 `occupancyCellOffsets()` 签名下静默返回局部长度。
  - **并发防回退**：保留既有 slice + 稀疏 `touched` 归并 + 顺序扫描 $O$，不引入每步 $T\times O$ 归约、不启用已证伪的 `§46.5` 并行分类与 `P2-6` tiled shift；空 rank 保持 `offsets = {0}` 并照常参与 MPI collective；非 `replicatedMesh` 原样保留旧路径。

### 4.3 500w vs 5000w 量化账目（【估算】）

> 统一假设：2 节点 512 核（m83 单节点上限按 `2764 MiB × 256 ≈ 691 GiB / 742 GB`），均衡分布 $O = G/R$，`500w` $G = 5.82\times 10^6$，`5000w` $G = 5\times 10^7$，`int32 = 4 B`，`reuseCursor = true`，不含反应 rebuild/DLB 临时缓冲；原实现线程计数为 lazy-zero，逻辑容量不等于实际 RSS。

| 规模与配比 | 平均 owned/rank | 每步固定扫描流量（全作业）<br>原 $28GR$ → A $28G$（GB/step） | 核心数组逻辑容量（每节点）<br>原 $\frac{R}{2}(8G+4TG)$ → A $\frac{R}{2}[4G+(12+4T)O]$（GB/node） | 备注（映射读取交叉点 / 线程计数） |
|---|---:|---:|---:|---|
| 500w · `64×8` | 90,938 | `10.429 → 0.163`（省 10.27） | `7.450 → 0.873`（独立映射占 0.745） | $P/G < 220.5$ |
| 500w · `32×16` | 181,875 | `5.215 → 0.163`（省 5.05） | `6.705 → 0.594`（独立映射占 0.372） | $P/G < 108.5$ |
| 500w · `16×32` | 363,750 | `2.607 → 0.163`（省 2.44） | `6.332 → 0.594`（独立映射占 0.186） | $P/G < 52.5$ |
| 500w · `8×64` | 727,500 | `1.304 → 0.163`（省 1.14） | `6.146 → 0.873`（独立映射占 0.093） | $P/G < 24.5$ |
| **5000w · `64×8`** | 781,250 | **`89.600 → 1.400`（省 88.20）** | **`64.000 → 7.500`**（独立映射占 6.400） | 单线程计数 3.1 MB（25 MB/rank） |
| **5000w · `32×16`** | 1,562,500 | **`44.800 → 1.400`（省 43.40）** | **`57.600 → 5.100`**（独立映射占 3.200） | — |
| **5000w · `16×32`** | 3,125,000 | **`22.400 → 1.400`（省 21.00）** | **`54.400 → 5.100`**（独立映射占 1.600） | — |
| **5000w · `8×64`** | 6,250,000 | **`11.200 → 1.400`（省 9.80）** | **`52.800 → 7.500`**（独立映射占 0.800） | **每 rank 线程计数仍达 1.6 GB**，必保 lazy/first-touch |

> **关键警示**：计数与 scatter 各查一次全局映射会新增约 $8P$ 字节随机读，固定扫描减少 $R$ 倍**不能**直接等同于 build 加速 $R$ 倍；仅比逻辑流量时交叉点为 $P/G < 3.5(R-1)$。

### 4.4 隔壁 $O(G)$ 稠密数组盘点（5000w `64×8` 容量估算）

> 以下存在配置互斥、延迟分配、共享与临时生命周期，**不得直接相加当作实际 RSS**。

| 对象 | 源码位置 | 5000w、`64×8` 每节点估算 | 说明 |
|---|---|---:|---|
| `fvMesh` 复制网格本体 | 上游只读 | **每 100 B/cell = 160 GB/node** | 决定复制网格模式下 5000w 物理上限 |
| 旧 `cellOccupancy_` 物化容器 | `C:2734–2741` | `38.4 GB/node`（按 24 B 槽头） | 任意未改消费者触发即爆炸 |
| `cellMeasurements` 双 `scalar64` | `cellMeasurements.C:72–97` | `25.6 GB/node` | 步末清理需核实 |
| `cellCostQ_` + touched mask | `M:2370–2371,4983` | `14.4 GB/node`（8+1 B） | 可稀疏化 |
| `dsmcVolFields` 采样缓存与累计场 | `F:1253,1724,1789,7393,7726` | **每个 `scalar64` 数组 `12.8 GB/node`** | 优先复用 `F:5154,5238,6641` owned 写出 |
| `sigmaTcRMax_` / collision remainder | `C:3567–3651,4431–4920` | 各 `12.8 GB/node` | remainder 已有部分压缩 |
| `cellOwner_` / `nCandidates` / `cellFaceOffsets_` / 临时索引 | `M:697,2150,6629,6724`、`N:442` | 各 `6.4 GB/node` | 临时索引可共享 |

### 4.5 三阶段实施路线与前置核查

| 阶段 | 目标与改动范围 | 独立验证与红线 |
|---|---|---|
| **Stage 1：最小可行 Owned CSR** | 改 `CH`、`C`、`CI`、`P`、`N`（两套 NTC）、`F`（direct/shared 视图与分段）、`M`（统计与换主版本）。主路径消除 5 轮 $O(G)$ 扫描，非支持组合或检测到非 owned 粒子安全回退 legacy。 | 对照每 global cell 粒子数与顺序、空 rank、换主、非 replicated 回归。**红线**：严禁只改 `C/CH` 不同步改 `F` 双端契约。 |
| **Stage 2：全消费者切换** | 迁移 4.1 节所列剩余碰撞/QK/坐标系/边界/控制器；局部化 `reactionOccupancyAppend`（`C:2318–2528`）；彻底消灭旧容器隐式物化与 `38.4 GB/node` 风险。 | 反应多 cell/同 cell 多追加/尾单元/late invalidation/控制器增删/重启/DLB+F1F2。**红线**：保留 RNG 顺序、空单元副作用与输出契约。 |
| **Stage 3：5000w 稠密数组瘦身** | P0：`F` 累计场与 `C/N` 碰撞状态 owned 化；P1：`M` 共享索引与成本表稀疏化、`cellMeasurements`/`boundaryMeasurements`/`dsmcFaceTracker` 清理核实；P2：DSMC 几何缓存与 `P` 四点峰值监测。 | 不动只读上游 `fvMesh`；用 `dsmcMemProfile` 实测初始化、稳态、换主、写盘真实 RSS。 |

- **实施前必核 6 项**：现有 `ownedCellIndex_` 精确表示与借用生命周期；各构建点实测非 owned 粒子数；500w/5000w 实际 $P$ 与线程 touched 密度；`F1/F2` 与共享缓存组合入口；lazy-zero 实际驻留页数与 `fvMesh` 单单元常驻字节；WIP 模型编译启用状态与空 cell 副作用。

---

## 5. 保留的通用待核实项

- **`64×8` 与 `32×16` 在 Phase 4 Wave 1+2 后的实机表现全部待补测**（零求解器改动，可能改变 500w 主力配比与热点排序）。
- **Wave 2 `M1/M2` 的节点级 cgroup v1 内存门禁尚未闭合**（须修复 `memory.usage_in_bytes` / `memory.current` 双分支并加求解前首样本 fail-fast）。
- 所有后续验证均沿用冻结正确性门禁，未过门禁不出性能结论；`ClockTime 10→490` 与 500 步累计阶段计时窗口不同，不得直接相减或相加估算整机收益。

---

## 6. 最终收口路线与 Stop-Tuning 止损线

### 6.1 500w 收口路线（零新增求解器代码）

| 顺序 | 工作内容 | 出口条件 |
|---|---|---|
| ① | 补齐 `bjm8` 采集脚本 cgroup v1（`memory.usage_in_bytes`）/ v2 双分支与首样本 fail-fast | 节点级内存证据有效且通过双路径离线自测 |
| ② | 用隔离候选 `cand-v114p4s-20261212` 补齐 `64×8`、`32×16`、`16×32`、`8×64` 四档闭环 | 四档耗时、冻结正确性与节点级内存完整可比 |
| ③ | 核对主力档 `64×8` / `32×16` 与历史对应基线 | 无未解释的主力档性能回退 |
| ④ | 人工审阅补丁 → 按流程合入主树与生产复验 | 主树、构建产物、运行身份一致 |
| ⑤ | 冻结版本启动正式论文多重复实验 | 固定论文版本与实验配置 |

> **唯一例外**：仅当主力档补测暴露出**明确、可复现、可独立归因且预计端到端收益 ≥5%** 的局部热点时，才破例评估 1 个针对性小包；现阶段不预立项、不写新求解器代码。

### 6.2 5000w 极简三步路线（实测驱动、过门即停）

1. **Step 1 — 原版摸底**：直接拿收口版在目标资源上分段跑 5000w（初始化+首个完整求解周期 → 覆盖换主/迁移/采样峰值事件 → 过容量门禁后延至 1000+ 步），必须留齐 **4 类证据**：节点峰值内存、稳态内存趋势、峰值对应事件、端到端步耗时。
2. **Step 2 — 按实测决定是否启动 CSR（过门即停）**：
   - 原版满足节点内存门禁且稳态不涨 → **彻底不做 CSR**；
   - 超限主因在 occupancy，且满足 $\text{保守可回收节点内存} \ge \text{实测峰值} - \text{允许峰值}$（计入新增映射与构建期临时驻留）→ **仅做 Stage 1，过门即停**；
   - 超限主因在换主瞬态双份驻留或隔壁稠密数组 → 直击对应真凶，不做全链路大重构。
3. **Step 3 — 长跑卫生按需修补**：`tdecps_` 仅在 1000+ 步实测出现可归因的压制或异常时才做最小修补；短跑容量足、长跑稳、正确性过即直接进正式扩展实验。

### 6.3 停止调优止损线（Stop-Tuning Criterion）

同时满足以下 5 条即**停止代码调优、锁定版本转入正式论文实验**（正式实验期只允许修正确性错误、容量阻断、稳定性故障或实验有效性问题）：
1. 既有冻结正确性门禁全部通过；
2. 四档主力性能证据齐备，无未解释的主力档回退；
3. 节点级 cgroup 内存证据满足既定门禁；
4. 不存在可信、独立、低风险、端到端 ≥5% 的新单点优化机会；
5. 5000w 容量与目标步数稳定性通过。
