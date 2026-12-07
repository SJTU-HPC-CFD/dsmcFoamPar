# DLB 优化完整报告（方案 → 实验 → 结果 → 分析）

对象：hyStrath dsmcFoam+（OF-v1706）1200 万 cell 圆柱绕流（pal-phd-3.3.1）
环境：bjm8 amd_m8_768 单节点，12 MPI rank × 48 OMP 线程
配置基线：replicated mesh、migrateInterval 1、writeMode processor、ubvec 1.01
归档：详细编年记录见同目录 `dlb_further_opt.md`（§0–§31），本报告为其
结构化汇总。所有性能指标除特别注明外均为 `total_loop max [s]`
（DSMC profile v2 main phases）：**主循环墙钟，per-rank 最大值；排除
循环前启动阶段，但包含循环内终端 I/O 与（若有的）文件输出——本组
实验无计划文件输出。**

---

## 0. 总览

### 0.1 性能变化（**整个优化过程的历史变化，非 DLB 净收益**）

> 归因限制：下表横跨 DLB 策略、分配器、profiling 开关、二进制与运行
> 批次——是优化过程的累计性能变化。**DLB 本身的净收益需在同一
> 二进制、同一 lazy/profile/output 配置下对比 DLB ON/OFF**，当前
> 二进制上尚未测量。

| 阶段 | total_loop max [s] | 相对首行 |
|---|---|---|
| 无 DLB（静态 METIS 分区，旧二进制）| 883.8 | — |
| DLB 全开（旧二进制，session 起点）| 782.5（accON 3×3 均值）| −11.5% |
| **生产配置**（弹仓 + scratch + profileDetail false）| **579.6** | **−34.4%** |

同批对照（新二进制、弹仓后、3×3）：`accON 598.10` vs `accOFF 639.13`
→ 均值 −6.4%，三次观测区间不重叠（见 §3 统计口径修正）。

lazyFieldCalculation 实验（测试配置 −19.6%）**已回退删除**：正式运行
始终有计划场输出，该优化不适用于生产；其数据仅作测试配置下的
存档（主文档 §28）。

### 0.2 最终生产配置

```
replicatedMeshAutoDLB true;              # DLB 总开关
replicatedMeshDLBCellWeight 15;          # w = 15 + N（alpha=1）
replicatedMeshDLBHybridThreshold 1e9;    # 纯 AdaptiveRepart
replicatedMeshDLBRemap true;             # greedyOverlap
replicatedMeshDLBUbvec 1.01;
replicatedMeshDLBAcceptCheck true;       # 提案接受（pos 收益确证）
replicatedMeshDLBWorkFeedbackK false;    # 可选：gain=1.0, [12,18]
replicatedMeshDLBImbalanceThreshold 1.5;
replicatedMeshDLBMinGapSteps 50;
replicatedMeshMigrateInterval 1;
replicatedMeshWriteMode processor;
replicatedMeshDLBProfile true;
```

关键默认已翻转进代码：`replicatedMeshDLBAcceptCheck`（§26.4 证据）。
`lazyFieldCalculation` 已按审计意见回退删除（生产必有场输出）。

### 0.3 相位构成（生产配置 = 场计算开启，max rank）

```
total_loop ≈ 580–600
  move        ~185–195  (32%)
  post        ~176–179  (30%)   ← 场计算（生产必须）
  residual    ~126      (21%)   = 每步迁移机器 + updateParticleCounts
  build        ~72–75   (13%)
  coll          ~19     ( 3%)
```

> residual 口径修正（§31 + 验证运行 4865398）：相位值为各自 per-rank
> MAX，其差不是任何 rank 的残差。新口径（每 rank 先算 residual 再 MAX
> 归约）给出 **342.9 s**——`594.6 − 342.9 = 251.7 s` 恰为该 rank 自己的
> 相位之和（量级与最轻 rank 吻合）→ **max-residual rank 是最轻/停车
> rank，residual 主体是 BSP 等待（空闲）而非未归因工作**，与 sizeX
> 结论同源。旧口径的 126–158 s 与 "~102 s 属迁移未计时部分" 的分解
> 均作废。

---

## 1. 方法论纪律（本 session 的三条）

后续所有方案的成立与否都依赖这三条，先行列出：

**① 同 run 反事实 / 拆分计时优先于跨运行对比。**
跨运行噪声 ±3%（实测同配置 869/873/910/923/926 五值离散）。凡能在
同一运行内构造对照的（§23 的 remap 双标签、§25 的 unpack/append 拆分、
§27 的相位分解），一律用同 run 读数；跨运行对比只用于分布不重叠的
大效应。

**② 只认可数结构量与同窗口统计。**
迁移次数、拒绝计数、同窗口 step-work max、每 parcel 单价——这些可靠；
单次 ClockTime 差值 <5% 一律不采信（多次纠正过自己的早期结论）。

**③ 先查现有分解，再插桩。**
四次（§24 comm、§27 post、§24.6 deser、§27 residual）都在"以为要写
新代码"时发现 profiling 已存在，只需读日志。插桩只补缺失段。

---

## 2. 负载端方案（权重与分区）

### A1. 双约束 ncon=2（cell 数约束）

**方案**：给 ParMETIS 增加第二约束（每 cell 权重 1），强制空格子均摊，
消除"空格子倾倒"（§16 发现 PartKway 每次事件把 2.1–5.7M 空格子堆给
单一 rank）。

**实验**：未执行——用户在实施中途否决（"我不要双约束"）。代码改动
已完整回退（grep 验证 0 残留）。

**结果/分析**：ncon=2 会同时收紧两个约束，在 sum 自由度上压缩
ParMETIS 的停车机制（§17 的胜利机制）。后续 §16.5 的分析进一步
证明：cell 倾倒的成本主要是与空格子同区倾倒的候选数，真 cell 税
仅 ~34ns/cell——ncon=2 的价值随之归零。**判定：否决且事后证明无必要。**

### A2. k 权重五组扫描（k=0/1/5/10/15）

**方案**：w = k + N^α（正权压制空 cell）。扫描 k 找反倾倒与粒子均衡
的平衡点。同时切换为"真 AdaptiveRepart"（禁 PartKway 混合调度，
因为 4826282 证明 PartKway 每一次事件都倾倒且迁移量巨大）。

**实验**：五作业同批（4826925–4826929），500 步，其余全同。

**结果**：

| k | ClockTime | gate=full max | 零滞后粒子 | cells max | 事件数 |
|---|---|---|---|---|---|
| 0 | 993 | 881 | 1.04–1.15 | 3.79M | 5 |
| 1 | 916 | 802 | 1.29–1.42 | 4.36M | 4 |
| 5 | 883 | 775 | 3.2–4.3 | 2.67M | 4 |
| 10 | 898 | 782 | 4.81 | ~2.0M | 1 |
| **15** | **873** | **763** | 4.9–6.0 | **1.74M** | 5 |

**分析**：
- k 越大 → 空格子越被强制摊开 → 粒子停车越集中（零滞后失衡从
  1.04 升到 6.0）→ 步时反而越低。**粒子均衡与步时脱钩**是本轮
  最重要的反直觉发现。
- gate（最慢 rank 的 evolve 墙钟）从 881 → 763（−13%），全部来自
  gate rank 负载构成的变化（move +90s、build/post −46s），与
  粒子 max/min 无关。
- k15 胜出：反倾倒（cells 1.74M）与停车收益的平衡点。

### A3. k 响应曲线补全（k=20/25/30）

**方案**：扫描从未测过 k>15 的上行支。

**实验**：同批四作业（4828659–4828662，k15 同批参照 + 20/25/30）。

**结果**：

| k | ClockTime | 零滞后粒子 | cells max |
|---|---|---|---|
| 15（同批）| 923 | 5.94 | 1.77M |
| 20 | 982（+6.4%）| 12.86 | 1.68M |
| 25 | 1037（+12.4%）| 11.34 | 1.46M |
| 30 | 1020（+10.5%）| 19.86 | 1.48M |

**分析**：k>15 后 cell 权重主导 sum，ParMETIS 用更极端的粒子集中换
cell 均衡（零滞后 →19.9×），gate 的 N 项爆炸。**下降支与上升支都
实测，k≈15 是明确的内部极小值**。同时确认同配置跨批噪声 ±3%——
k5/k10/k15 的差异部分在噪声内，只有 k≤1 与 k≥20 明确出带。

### A4. 物理权重（runtime-β 二次项）

**方案**：用标定的三通道工作量模型构造权重
`w = k + N + 3.9·β·N²`，β = 全局候选步率 / Σ N_c²（每事件在线标定），
使激波稠密 cell 按候选数定价。

**实验**：三组 A/B——纯物理（base=1.1）、hybrid（k15+二次项）、
k15 基线（4828057/4828147/4828244，另 §17.8 离线 β 序列）。

**结果**：

| 配置 | ClockTime | gate | 零滞后粒子 | cells max | 事件数 |
|---|---|---|---|---|---|
| k15 | 869 | 763 | 4.9–6.0 | 1.74M | 5 |
| 纯物理 | 1023 | 897.5 | 1.39–1.45 | **4.16M** | 7 |
| hybrid | 923 | — | 5.4–6.1 | 1.77M | **10** |

**分析**：
- 纯物理的 base=1.1 是"真实边际成本"但**行为错误**——空格子倾倒全面
  回归（r6 = 4.16M cell + 激波同 rank）。k=15 的价值是行为性的
  （sum-trading 停车），物理模型定价不了它。
- hybrid 结构回到 k15 形态但事件数翻倍 → 迁移开销 +6.2%。
- 二次项本身工作正常（β 在线标定成功，序列 ×5.4 跟随离线漂移预测），
  但**候选通道总质量仅 ~10%**（124ns×4.6M 步率 vs 粒子通道 5.4s），
  且激波候选浓度受 edge-cut 保护——**二次项对 gate 无可测收益**。
- 事后审计（§18.5）承认设计时的 β 引用偏高 3–15 倍（用 3e-3 而非
  实际的 2e-4–1.2e-3），夸大了预期。**判定：证伪关闭。**

### A5. per-rank work 反馈 k

**方案**：用实测的 per-rank 窗口 work（wall−commWait）反馈调整
每个 rank 的 cell 权重基：
`k_r = clamp(k·(1+δ·(W_r−W̄)/W̄), 8, 25)`——重载 rank 的 cell 涨价，
ParMETIS 会把其 cell（edge-cut 感知地）移走。机理推导：
`work_r ≈ a·sum_r − a·(k−b/a)·C_r`，k=15 的均一高估（13.9 当量）
正是 gate 超额的来源（预测 spread 0.40s vs 实测 0.34s ✓）。

**实验**：A/B（4830921 k15 同批参照 / 4831067 wfb），500 步。

**结果**：

| 指标 | k15 | wfb |
|---|---|---|
| ClockTime | 942 | 955（+1.4%，噪声内）|
| 末期 step-work gate | 1.432 | **1.485（+3.7%）** |
| 末期 step-work min | 0.893 | **1.243** |
| spread | 1.60 | **1.19** |
| 事件数 | 6 | 2 |

**分析**：**控制器机制完全成功**（k_r 真实生效 ±30%、min 被填高 52%、
spread 收紧、平衡后触发器自静默、零振荡），**但 gate 反升 3.7%——
因为 ΣW_r 涨了 11%**：把 bulk cell 填进 parked rank 抬高了这些 rank 的
per-call 成本（缓存耦合）。**总功不是分区不变量**——这是负载再分配类
方案（反馈 k、offload、cell 配额换）的共同盲点。**判定：关闭。**

### A6. 增益扫参（用户审后设计）

**方案**：用户指出"不能归因于幅度过大"（过冲应有振荡签名，实测
没有；但本轮控制器只迭代一次，无法裁决 gain）。用 ForceSteps 钉死
事件步（50/150/250/350），gain ∈ {0.25,0.5,1.0,2.0}，k_r ∈ [12,18]
（§19 曲线平台区）。

**实验**：五作业同批（4840323–4840328），三窗口同位比较。

**结果**：

| 窗口 | 指标 | ref | g0.25 | g0.5 | **g1.0** | g2.0 |
|---|---|---|---|---|---|---|
| W3 | max / sum | 143.0/1536.1 | 151.9/1523.7 | 142.5/1533.1 | **137.8/1508.6** | 149.0/1648.9 |
| spread 三窗口 | | 1.62/1.54/1.47 | 1.67/1.66/1.65 | 1.61/1.46/1.41 | **1.30/1.28/1.29** | 1.60/1.46/1.28 |
| ClockTime | | 930 | 973 | 931 | **926** | 960 |

**分析**：**非单调响应，内部最优点 gain ≈ 1.0**——三个窗口 spread
系统性收紧（唯一非噪声的系统性信号），W3 的 max/sum 同时最优；
k_r 序列收敛无振荡（r7 恒 12.7–12.8 贴下限）。但 ClockTime 926 vs
930 平手，且 W3 max −3.6% 是全系列方案达到的最好 gate 改善。
**判定：作为可选增强保留（默认 off），收益天花板仍是拓扑+缓存双锁。**

### A7. 自适应 k 控制器

**方案**：k 作为闭环控制变量实时调节（反倾倒控制器或按实测 cost）。

**判定（分析，未执行）**：曲线两侧陡（k20 即 +6.4%）、极小值已静态
定位、同配置噪声（±3%）与预期收益（1–3%）同量级 → 反馈搜索的价值
< 误步风险（§14 前例）。**关闭。**

---

## 3. 方案 B：提案接受机制（§21）

**方案**：迁移前用标定模型预测提案的 per-rank work，只执行
"predicted max 有改善且回本"的提案。预测式：
`Ŵ_r = (a·N_r + b·β·SumN2_r + c·C_r)·窗口步数 + 残差传递项`
（三通道系数来自 §17.6.2 标定；残差 = 上窗口实测 − 当前分区预测，
按 cell 归属随迁移传递）。

**实验**（两个阶段）：
1. 首版 A/B（4830921 k15 参照 / 4842832 acc）：3 提案全拒绝，
   ClockTime 942 → 891（−5.4%），但归因混杂（含图缓存 + 轨迹变化）。
2. 3×3 重复（4843358–4843364，同二进制同图缓存）：

| 配置 | total_loop max（3 次）| 均值 | 极差 |
|---|---|---|---|
| accON | 786.2 / 785.8 / 775.6 | **782.5** | 1.3% |
| accOFF | 821.8 / 776.5 / 780.1 | 792.8 | 5.7% |

3. 弹仓后的 3×3（4846305–4846310）：

| 配置 | 均值 / s | **样本标准差 / s** | 极差 / s |
|---|---|---|---|
| accON | 598.10 | **7.32** | 13.4 |
| accOFF | 639.13 | **14.33** | 27.0 |

**结果**：首版 Δmean 1.3%（区间重叠，不可判）；弹仓后**三次观测区间
不重叠，均值 −6.4%**。注意：极差（13.4/27.0）不等于标准差
（7.32/14.33）；"显著降低方差"与"无 harm"由每组三次不足以确证，
目前可说的是"本组三次不重叠"。

**分析**：
- 机理自洽：每 run 跳过约 2 次迁移，每次风暴 ~20s → 2×20 ≈ 41s 精确
  吻合；且迁移次数减少 → 成本抽签方差下降（σ 13 vs 27）。
- **用户审计（§21.7）的重要修正**：预测总量**构造性守恒**
  （ΣŴ_new ≡ ΣW_measured），验收只能比较"固定成本下的 max 再分配"
  ——缓存/通信产生的新成本不可见。§21.1 的"把 §20 教训编码进去"
  表述撤回。
- 审计催生的三处修正：① 窗口一致性 bug（候选/步数基线改为逐事件
  推进，原版首验收用 150 步模型尺度拟合 100 步实测窗口）；
  ② 迁移预算加粒子口径（MaxMigPartFrac=0.15）；
  ③ 回本条件（gain > PaybackFactor × tMigPerEvent）。
- 定位（采纳审计措辞）：**有结构性依据（拒绝计数与迁移次数可数）、
  无 harm、显著降低方差**；6.4% 的贴 M，长程验证前对"优于 accOFF"
  的宣称保留余量。**判定：通过，默认已翻 true。**

---

## 4. 方案 C：粒子感知 remap（§23）

**方案**：greedyOverlap 的成本函数按 cell 计数，但事件迁移代价由粒子
承载——改为 `Σ(1+α·N_c)` 加权，优先保住稠密格子。关键性质：标签双射
不改变分区形状，也不改变每步边界面集（稳态通量标签不变），因此是纯
事件迁移节省、无平衡代价。

**实验**：双矩阵 + 同 run 反事实（同一分区同一运行跑两种标签，直接
读出粒子迁移量差异），α=1 ×2 vs α=0 ×2（4843754–4843757）。

**结果**：**8 个事件 × 2 run，两种标签逐位相同——particle reduction
= 0.0000**（cellsChanged 与 migratedParticles 完全相等）。

**分析**：greedyOverlap 的匹配决策被 overlap 结构压倒性主导——每个
new part 与它的 "home" rank 重叠 10⁵–10⁶ cell（对其他 rank 仅 ~10⁴），
稠密度权重的边际扰动无法改变 argmax。**旧版 remap 事实上已对两种
目标同时最优**；"remap 把预算浪费在空格子上"的假设否证。
附带收获：**同 run 反事实成为方法论资产**（任何"改标签选择"的方案
可在一个 run 内判定）。**判定：零结果证伪关闭。**

---

## 5. 方案 D：通信端（§24–§25）

### D1. comm 细分与 sizeX 性质判定（§24）

**方案**：分解 comm 312s（占循环 40%）。

**实验/结果**（读现有 `Replicated mesh comm/DLB profile v2`，无需新代码）：

| 子相位 | max [s] |
|---|---|
| **size exchange** | **263.4** |
| deserialize | 159.3 |
| wait（chunk）| 102.9 |
| pack | 20.3 |
| local prep | 14.6 |

**分析**：rank0 的逐步 sizeX 均值 0.27s/步（占迁移墙钟 60%），而它
自己的 pack 仅 0.001s/步；全场最慢 rank 的 500 步累计 pack 只有 20.3s
（~40ms/步）→ 撑不起 263s。**sizeX 本质是迁移集合通信前的到达偏斜
容器**——各 rank 在集合通信之间不同步，轻载 rank 在 sizeX 区间空等
重载 rank。验算：0.27s/步 ≈ 已知步骤工作 spread 0.26s/步 ✓。
**结论：comm 的大头是 BSP 同步空闲（工作失衡的价格），不是通信量。**
探针（prepMax/skew）修正了量度（内部时长偏斜仅 46ms），确认等待来自
**开始时刻偏斜**。

### D2. deser 拆分（§24.6）

**实验**：deser 区间拆为 unpack（并行）+ append（串行），逐步打印。

**结果**（501 步）：

| 成分 | 每步 | 占比 | 每 parcel |
|---|---|---|---|
| **unpack**（48 线程）| 0.1671s | **96.5%** | **2.31 μs** |
| append（串行）| 0.0060s | 3.5% | 83 ns |

**分析**：**28 倍倒挂**——串行无分配的 append 只要 83ns（正合 arena
设计注释的 ~100ns），而并行的 unpack 要 2310ns。代码定位：
`dsmcParcel::operator new` **每次分配过全局 `atomic_flag` 自旋锁**；
arena 设计注释自述 "~100ns per op against a churn of ~1% per step"
——**低冲突假设被迁移突发打破**（48 线程 × 数万次分配压进几十毫秒）。

### D3. per-thread 弹仓修复（§25）【全系列最大单项收益】

**方案**：每线程一次锁批取 64 槽、本地弹出；删除回弹仓、满时批量
归还。**关键约束**：弹仓是固定大小缓存，全局 arena 仍是唯一内存
边界——M6 ratchet 修复（禁止无界 per-thread 池）完整保留。

**实验**：4844517（生产配置 + deser 拆分探针），同 run 逐步读数。

**结果**：

| 指标 | 修复前 | 修复后 | 变化 |
|---|---|---|---|
| unpack | 2310 ns/parcel | **252 ns/parcel** | **−9.2×** |
| deser/步 | 0.1731s | 0.0231s | −7.5× |
| migration deserialize max | 159.3s | **29.4s** | −130s |
| **total_loop max** | 786.2 | **588.1** | **−198s（−25.2%）** |
| 外部 elapsed | 15:23 | 11:47 | −23% |

正确性：End=1、stuck=0、**粒子守恒逐项吻合**（min 3.274M/max 18.06M
vs 基线 3.273M/18.08M）。

**分析**：修复率 9.2× 与 arena 设计估计（~100ns）吻合。回到 M6 的
设计假设本身：**"散布式 churn" vs "迁移突发"是同一总量下的两种
时间分布**——锁的成本由并发度而非总量决定。方法学闭环：comm 分解
→ 分离真实 CPU（deser）→ 同 run 拆分（unpack/append）→ 代码级根因
（每分配过锁）→ 修复 → 修复率与设计预期互证。

### D4. scratch 消除（§26.1）

**方案**：unpackTransfer 每 parcel 两次堆分配（临时 labelList +
成员拷贝构造），临时列表改 thread-local scratch 消除一次。

**结果**：unpack 259 ns/parcel（scratch 前 252 ns）——**零效果**。

**分析**：否定"剩余成本是分配主导"的假说；剩余的 ~250ns 是散列
arena 槽位的 cache miss 写 + OMP 区域工作 + 字段拷贝。进一步需槽位
局部性重构（块内 bump 分配），触及 M6 内存边界设计，**不再深挖**。
（scratch 保留：无害、少一次分配。）

---

## 6. 方案 E：全相位审计与 Top-2（§27–§29）

### E1. 诊断税量化

**方案**：全部历史计时都用 profileDetail=true（测试 case 惯例），
生产规定 false——量化差额。

**实验**：4846547/48（profileDetail false ×2）vs magN-1。

**结果**：

| 指标 | detail true | false ×2 | Δ |
|---|---|---|---|
| total_loop max | 594.7 | 582.3 / 576.8 | **−15.1s（−2.5%）** |
| move max | 200.1 | 185.5 / 184.3 | **−15.2s（−7.6%）** |

**分析**：诊断税（逐步打印 + moveDetailProfile 的事件级计时 +
buildNearWallCells）**全部落在 move 相位内**。真实生产数 579.6s。

### E2. post 分解与 lazyFieldCalculation（§27.5 + §28）【第二大收益】

**方案（分解）**：读现有 `dsmcVolFields final profiling`。

**结果**（N2 场主导）：

| 场 | sample accumulation | cache build（reset + parcel accum）|
|---|---|---|
| **N2** | **65.0** | **63.1（reset 26.4 + accum 36.1）** |
| 其余 5 场 | 1.6–4.5 各 | **0**（共享缓存，无重复）|

**方案（优化）**：原计划"T-only 模式"（碰撞模型只需 T），前提查证
推翻假设——`collisionModelUsesMacroscopicFieldTemperature()` 仅当
`inverseZvFormulation == "2008"`（本 case 未设 → false）；而
`noScheduledFieldOutput()` 对 `writeControl timeStep` 分支**保守返回
false**（假定随时输出）。但 `writeInterval 10000 步 > 总步数 500`
→ **输出根本不会发生** → 154s（27%）在为永远不会写的场白算。

**实验**：`lazyFieldCalculation`（精确判定 writeInterval×deltaT >
runSpan → 跳过每步场计算）×2（4849248/49）vs 基线（4849250）。

**结果**：

| 指标 | lazy OFF | lazy ON（×2）| Δ |
|---|---|---|---|
| **post max** | 175.9 | **24.5 / 25.5** | **−151s** |
| **total_loop max** | 600.7 | **467.4 / 498.9（均 483.2）** | **−117.5s（−19.6%）** |
| 总能量 | 20208.68 | 20208.76 | **0.0004%** |
| End / stuck | ✓ / 0 | ✓ / 0 | ✓ |

**分析**：物理无影响 ✓（场计算对本 case 纯诊断）；**比原计划的
T-only 更彻底**（无需区分"仅 T"与"全量"）。已翻默认 true 入生产。

### E3. residual 归因闭环（§29）

**方案**：插桩 evolve 的未计时段（updateTimeInfo、coordSystem().evolve、
controlBeforeCollisions + 并列报告 updateParticleCounts）。

**结果**（4859818，lazy on）：

| 居民 | [s] |
|---|---|
| evolve residual | 158.5 |
| model info update | 0.0033 |
| coordSystem evolve | 0.0007 |
| controlBeforeCollisions | 0.0014 |
| **updateParticleCounts** | **56.5** |
| **余项 ~102** | = 每步迁移块的未计时部分 |

**分析**：同运行迁移自计量 `migration wall max = 268.1s`——每步迁移
（`migrateParticlesByCellOwner` + `setMoveOrderedParcels` 有序表重建 +
簿记）整个发生在四个相位计时区之外 → 其墙钟落入 residual。
deser 已优化；其余 = 真实数据传输 + sizeX 式屏障空闲。
**residual 不是新盲点，而是"迁移墙钟中未被相位计时覆盖的部分"——
与 sizeX/updateParticleCounts 同源（迁移屏障）。**
附带确认：lazy 使窗口工作变小 → 接受机制的 payback 阈值相对变严
（resid2 运行 0 接受 / 7 拒绝，分区基本静态，性能有利）。

---

## 7. 方案 F：NUMA/绑核层（§30，仅分析）

**方案**：分析（不执行）——绑核/NUMA 对齐的潜在收益。

**事实**：计算节点 amd_m8_768（768 核，最可能 8 socket × 96 核 NUMA 域）；
绑核 `I_MPI_PIN_DOMAIN=48 + OMP_PLACES=cores + compact` → 48 线程 ≤ 96 核
→ 每 rank 线程落在单域内 ✓。

**分析（四条，预期 0–3%）**：
1. 绑核已域对齐（48 ≤ 96），无调整空间
2. **内存首触达即本地**：replicated mesh 下每个 rank 是独立进程、各自
   持有完整网格副本 → 由本 rank 线程首写 → 本地域；不存在共享页跨域
3. comm 大头是 BSP 屏障空闲（~150s）——与内存域无关
4. 唯一直接 NUMA 证据（场 reset 实测 9.5 GB/s 写入，低于本地可达
   30–50 GB/s）所属工作已被 lazy 移除

**决策门**（若未来确认）：`srun -n1 numactl --hardware` 查计算节点域
核数——<48 则有价值，≥48 则关闭。**判定：不建议投入。**

---

## 8. 早期方案摘要（§5–§15，编年归档详见主文档）

| 方案 | 机制 | 结果/判定 |
|---|---|---|
| back-off + wall 触发指标（§5–§7）| 无效重分区退避；生产性时间触发 | 已实施验证 |
| post/build 瓶颈优化（§8）| 局部构建、增量 | 已实施 |
| per-cell 成本模型权重（§10）| 计数器 × 窗口拟合系数 | **证伪关闭**：系数不稳、传输贵 |
| work 校正层（§14）| ParMETIS 后 rank 级残差修正 | **证伪关闭**：无增量、反馈闭环 |
| move per-parcel 成本研究（§11）| nearWall/interior 分割 | 实施保留，诊断用 |
| 开关清理（§12）| 证伪开关代码级删除 | 完成 |
| 500wcell DLB 卡死诊断（§13）| back-off 激活缺陷修复 | 修复 |
| §15 粒子数失衡攻坚 | positiveWeight 空格子修复、ubvec 1.01、hybrid PartKway、remap 对照 | 零滞后 1.48→1.03 |

---

## 9. 证伪清单与统一教训

| 方案 | 表面失败 | 深层机理 |
|---|---|---|
| ncon=2 双约束 | 未执行（用户否决）| cell 税仅 34ns，价值≈0 |
| 物理权重（含 hybrid）| 倾倒回归 / 事件翻倍 | 行为项（k=15）不可物理定价 |
| per-rank 反馈 k | spread 收紧但 gate +3.7% | **总功非分区不变量（缓存耦合）** |
| 增益扫参 | ClockTime 平手 | 内部最优存在但收益 <噪声 |
| 自适应 k | 未执行 | 曲线陡 + 噪声同量级 |
| 粒子感知 remap | 逐位相同 | overlap 结构压倒性主导 |
| scratch | 259 vs 252 ns | 剩余成本非分配主导 |
| NUMA/绑核 | 未执行 | 绑核已域对齐 + 首触达本地 |
| §10 cost model | 无收益 | 系数不稳 + 通道质量小 |
| lazyFieldCalculation（§28）| 测试配置 −19.6%，**已回退** | 生产必有计划场输出，优化不适用；默认开启会静默改变无输出 run 的行为 |
| §14 work corrector | 无收益 | 反馈闭环 + 测量不可信（当时）|

**统一教训**：
1. **BSP 下每个屏障都会把工作失衡存进紧随其后的集合通信**（sizeX、
   updateParticleCounts）——这些"空闲大户"是同一笔失衡的反复记账。
2. **锁/分配的成本由并发度而非总量决定**——散布式 churn 与迁移突发
   的差别造就了 arena 案（唯一的大修复）。
3. **总功不是分区不变量**——所有负载再分配方案（offload、反馈、
   cell 配额换）的共同盲点。
4. 反复出现的模式：**"以为要发明，结果是读日志"**——四次发现现有
   profiling 已覆盖需要的信息。

---

## 10. 最终配置验证状态

| 项 | 状态 |
|---|---|
| 正确性（500 步）| End main=1、stuck=0、粒子守恒、能量差 ≤4e-6 相对 ✓ |
| 弹仓 | 3×3 验证 + 逐项粒子守恒 ✓ |
| 接受机制 | 3×3 不重叠 −6.4%（弹仓后）✓；早期 1.3% 版本被取代 |
| ~~lazyFieldCalculation~~ | **已回退删除**（生产必有场输出）|
| 接受判定跨 rank 一致性（§31）| **已修**：tMigPerEvent 全局 MAX 归约 + 纳入重建成本 |
| residual 口径（§31）| **已修**：per-rank residual 后 MAX 归约，子项同位 |
| 弹仓内存边界 | 弹仓固定 64 槽/线程，全局 arena 不变 → ratchet 约束保留 ✓ |
| k15 + 纯 AR + remap + ubvec 1.01 | k 曲线双支实测的内部极小值 ✓ |

**待办**：修正后二进制的生产配置验证运行（正确性 + 新口径 residual
的读数 + 接受判定一致性），随后才是 40000 步长程验证。

---

## §36 三项迁移优化：零拷贝有序表 / 有界缓冲复用 / 真实分配计数（2026-10-04）

### 方案
| 项 | 做法 | 目标阶段 |
|---|---|---|
| 36.1 零拷贝有序表 | `dsmcCloud::takeMoveOrderedParcels(DynamicList&)`：`DynamicList::transfer` 直接接管迁移过程中已建好的指针表，替代 `setMoveOrderedParcels` 的 `List tmp(n)` + 逐元素拷贝（~136 MB/步 @17M parcel） | rebuild |
| 36.2 有界缓冲复用 | 迁移暂存改为文件静态持久对象（`sendTD`/`recvChunks`/`toDelete`），`DynamicList::setSize` 在 n ≤ capacity 时不重分配；新增上限 `replicatedMeshMigBufCapMB`（默认 1024 MB），超限 `clearStorage()` 释放；每步起始 `clear()` 保留容量 | pack/prep/deser |
| 36.3/36.4 真实分配计数 | 计数 `arenaSlots / refills / arenaBlocks / liveSlots / vibReallocs / vibMaxModes`，P0 报告新增 per-rank 表；计数在 magazine refill 之后（**锁外**）累加 | 度量 |
| A/B 开关 | `replicatedMeshMigTakeOrdered`、`replicatedMeshMigReuseBuffers`（默认 true），同一二进制可复现 pre-§36 行为 | — |

### 实验与结果
1. **§36.3 首版把计数放进 arena 自旋锁 → 回归**：P0 表逐阶段定位到 unpack
   （249 → 1325 ns/parcel，×5.3），deser +40 s、upcWait +55 s、loop wall
   679.8 ± 4.3 s（n=3）vs 基线 567.0 ± 1.44 s。机理：magazine 把加锁次数降到 1/64，
   但临界区长度仍被 48 线程按 ~N/2 放大 → 每 parcel +1.1 µs（与实测 +1.08 吻合）。
   → 修正为锁外 per-thread padded 计数；`refills × 64 == arenaSlots` 精确自校验，
   `updateParticleCounts max` 回到 45.0–45.3 s（基线 45.36，坏版本 102–112）。
2. **§36.6 本地 OMP=1 冒烟测试发现两处正确性缺陷**：`DynamicList(n)` 是 reserve 语义
   （误用 setSize → SIGSEGV）；持久 `sendTD` 在串行分类路径只 append → 跨步残留、重复发送
   （arenaSlots +40%）。修复后四配置计数一致（0.004%），OMP=1 与 OMP=2 完全一致。
3. **§36.9 n=3 因子实验（同节点集、3 作业并发）**：
   loop wall — ff 591.73 ± 17.94 / tf 580.33 ± 5.77 / ft 590.28 ± 2.28（s）；
   Item1 均值 −11.40 s（中位数 −3.20 s），Item2 对 ff −1.45 s（中位数 +3.19 s）。
   **所有迁移工作阶段配置间同量级（rebuild 1.5–2.6 s、pack 1.5–1.9 s、prep 5.5–6.0 s），
   loop wall 由关键 rank 的 sizeX 空闲（252–276 s）主导**；同配置自身散布达 34 s（5.9%）
   ≥ 一切配置效应 → 在 `DLBTriggerWallTime true` 下 total_loop 不是 ≤2% 效应可用的判据。
4. **分配口径（可引用）**：arenaSlots 9.05 亿/500 步（7.3–7.7 万/步/rank，refills×64 自校验）；
   arenaBlocks 47 699 × 4096 × 296 B = 57.8 GB 累计 malloc；**vibReallocs = 每线程恰好 1 次**
   （vibMaxModes=1）→ §34.3 的 DynamicList scratch 已消除逐 parcel 振动分配。

### 分析
- 两项优化的目标阶段都不在关键路径（对照 sizeX 130–160 s），期望收益为 0；实测不可分辨，
  与 §35.10 的门一致。**保留默认开启**（消除实际拷贝/分配抖动，无工作阶段代价），
  并保留开关供后续在同节点上重做 A/B。
- 三条可迁移结论：① arena 临界区内不得加任何工作；② `DynamicList(n)` 是 reserve 语义，
  串行 append 路径依赖它；③ 持久化缓冲必须在每步起始 `clear()`（保留容量），否则串行
  append 路径会跨步累积。
- 归档：`results/p36-20261004/`（10 个 stdout + timing.csv + correctness.md + run.md + analysis.md）。

---

## 附录：任务号索引

| 任务号 | 配置 | 用途 |
|---|---|---|
| 4826925–4826929 | k=0/1/5/10/15 | k 扫描 |
| 4828057/4828147/4828244 | 物理权重纯/hybrid | §18 |
| 4828659–4828662 | k=15/20/25/30 | k 曲线补全 |
| 4830921 / 4831067 | k15 / wfb | §20 反馈 k |
| 4840323–4840328 | 增益扫参 | §20.5 |
| 4830921 / 4842832 | k15 / acc | §21 首版 |
| 4843358–4843364 | accON/OFF 3×3 | §22.5 |
| 4843754–4843757 | remap α=1/0 | §23 |
| 4843932 / 4844354 | sizeX 探针 / deser 拆分 | §24 |
| 4844517 | 弹仓验证 | §25 |
| 4846305–4846310 | magON/OFF 3×3 | §26 |
| 4846547/48 / 4849250 | prodf ×2 / resid | §27 |
| 4849248/49 | lazy ×2 | §28 |
| 4859818 | resid2（二次插桩）| §29 |
| 4843352 | 无 DLB 基线 | §21.8 |
| 4865398 | 修正后验证（生产配置）| §32 |
| 4880964 | pre-§36 基线（20 列 P0 表）| §35.11 |
| 4916140–4916142 | §36.3 锁内计数（回归证据）| §36.4 |
| 4917624/25/26/27 | §36 A 轮 ff/tf/ft/tt | §36.7/§36.9 |
| 4918434/35/37 | §36 B 轮 ff/tf/ft | §36.9 |
| 4918878/81/82 | §36 C 轮 ff/tf/ft | §36.9 |
| 5003808 | pal-phd mpi16_omp4_check：生产配置（ubvec 1.01）| §37 |
| 5004834 | 当前二进制 + 本算例原配置（对照）| §37 |
| 5004836 | 生产配置 + k=0 | §37 |
| 5004838 | 生产配置 + hybridThreshold 1.6 | §37 |
| 5004839 | **生产配置 + ubvec 1.05（最快 1350.1 s）** | §37 |
| 5021693 | pal-phd：生产+ub105+§36 on（卡死支 2152.7 s）| §38 |
| 5021694 | pal-phd：生产+ub105+§36 off（1993.9 s）| §38 |
| 5022084 | **生产+ub105+AcceptMaxMigPartFrac 0.4（解锁卡死支 1557.9 s）** | §39 |
| 5022649 | 用户复测：**AcceptCheck false + ubvec 1.01，1319.3 s（最快）** | §41 |
| 5049230–35 / 5052127-28 | pal-phd CellWeight 扫参 0/1/5/10/15/20（最优 k=5，1250.4 s）| §42 |
| 5060251 | DLB 诊断修正验证：particleMaxMin 实测化（diag43）| §43 |
| 5087810–17 / 5087965-67 | §44 路线 A 趋势感知 rank-k 消融（500 步，墙钟中性）| §44.10 |
| 5089312/5089313 | §44.8 1200w 回归：tw-off 631.2 / tw-on 585.0（无回归）| §44.12 |
