# 带权重的图划分方案调研(hyStrath_dlb DLB 语境)— 2026-09-26

> **动机**:在 `dlb_further_opt.md` §9–§15(双约束 / adaptive alpha / cost model /
> work-scale / hybrid 模式 / remap 归因)系列 A/B 之后,系统梳理"带权重的图
> 划分"方案版图,回答三个问题:
> 1. 现役方案(ParMETIS AdaptiveRepart/PartKway + greedyOverlap remap + N^α
>    顶点权重)在文献版图中处于什么位置;
> 2. 还有哪些**未试过**的带权杠杆,预期收益/成本如何;
> 3. 哪些方向已被本仓库数据证伪,不应重试。
>
> **资料可信度声明**:本仓库事实均给出代码行号;外部库的版本号/许可**未能
> 在线核实**(GitHub 拉取超时),按模型既有知识(截至 2026-09)整理,
> 采用前请以官方发布为准。

---

## 0. 结论速览

1. **现役栈本身就是文献中主流的"带权自适应重划分"完整方案**(分布式多级
   划分器 + 迁移代价定价 + 划分后 rank 重映射 + 触发/退避控制环)。§9–§15
   的 12 组 A/B 已经证明:**瓶颈不在划分器算法,在权重语义与"紧凑激波 +
   空间连续性"的几何-物理极限**。换划分器(Mt-KaHyPar/KaHIP/Scotch)不解决
   均衡问题,只能解决划分器本身的速度/切质量。
2. **本次调研新发现的未启用杠杆(成本最低)**:
   - `adjwgt`(per-face 粒子和)**已构建但从未传入 ParMETIS**
     (`wgtflag=2` + 两处调用 adjwgt 均传 nullptr,见 §1.4)——启用它、或
     换成真实跨面粒子通量,是零结构改动的边权实验;
   - footprint 第二约束(ncon=2 的第二维从已证伪的碰撞计数换成
     cell 数/活跃 cell 数)——针对 post/build 相位的 cell 数失衡
     (§6.3/§8.7 记录的 1.28×/3.7×),**未测过**;
   - `replicatedMeshDLBItr`(redist 因子)与 `VsizeExp` 两个迁移定价参数
     没有扫参记录(仅 zb case 出现过 VsizeExp 0 配置)。
3. **已被本仓库数据证伪、不建议重试**:碰撞计数类权重(单维或第二约束)、
   fit 型复合权重(cost model,act 固定项教训)、rank 级 work 重加权
   (work-scale,corrector 亦然)、remap-off、激进触发节奏(DLBSteps 25)。
4. **突破 cell 粒度天花板的路线不在图划分范畴内**:ghost/借调(粒子级工作
   共享)与网格加密/AMR(细化不可分原子)——§15.12 已确认,本调研仅从
   文献角度补充佐证(紧凑高密度区的连续性论证,§4.6)。

### 方案总表(对本项目的判定)

| 方案/库 | 并行性 | 带权支持 | 增量重划分 | 集成成本 | 对本项目判定 |
|---|---|---|---|---|---|
| ParMETIS 4.0.x(现役) | 分布式 MPI | vwgt/adjwgt/vsize/ncon/ubvec | AdaptiveRepart/RefineKway | 已集成 | **保持现役**;未用杠杆见 §5-R0 |
| METIS(串行) | 串行 | vwgt/adjwgt/ncon | 无 | 零(已依赖) | 复杂度上限小 case 可用;13M 串行偏慢 |
| Scotch/PT-Scotch 6.0.3 | PT-Scotch 分布式 | 顶点/边权 + 目标架构映射 | 双部图重映射(以旧划分+迁移代价为输入) | 低(树内已有 libscotch/libptscotch) | R2 备选:remap 环节替代品;收益存疑(§3.3) |
| KaHIP(KaFFPa/ParHiP) | 串行/分布式 | vwgt/adjwgt + ε 不均衡参数 | 无原生 remap | 中(新依赖) | 切质量备选;均衡问题不在切质量 |
| KaMinPar/dKaMinPar | 共享内存/分布式 | 带权 | 无 | 中 | 划分器提速候选(R3) |
| Mt-KaHyPar | 共享内存(TBB) | 图+超图,带权,ε | 无原生 remap | 中 | 同上;13M 秒级划分,提频 DLB 时有意义 |
| Zoltan/PHG、RCB、MultiJagged | 分布式 | 带权 | 部分具备 | 高(Trilinos 依赖) | 不建议引入 |
| 超图划分(PaToH/hMETIS/KaHyPar) | 混合 | pin 权重 | — | 高 | 通信量非瓶颈(§3.4),不建议 |
| 加权 Hilbert SFC | 免库、确定性 | 天然带权 | 每次全量但迁移局部 | 低(自实现 ~百行) | R1 对照组:量化 ParMETIS 切质量买到什么 |
| KM/匈牙利 remap | nProcs² 代价矩阵 | — | 是(映射层) | 低(已在 todolist 设计) | R2:greedyOverlap 的最优替代(§3.7) |
| OF decompositionMethods(metisDecomp 等) | 视方法 | cellWeights/pointWeights | 无 | — | replicated 路径不经此体系,仅参考 |

---

## 1. 问题定义与现役方案定位

### 1.1 标准问题

带权图划分:G=(V,E),顶点权 w(v)≥0、边权 c(e)≥0,求映射 π:V→{1..k}:

```text
minimize   Σ_{e=(u,v)} c(e)·[π(u)≠π(v)]            (切边/通信代价)
subject to ∀块 B: Σ_{v∈B} w(v) ≤ ubvec · (Σw)/k      (负载均衡约束)
```

扩展维度:多约束(w:V→R^d,每维独立 ubvec,ncon=d);**增量重划分**
(repartitioning)目标变为

```text
minimize  edgecut(π_new) + redist · Σ_{π_new(v)≠π_old(v)} vsize(v)
```

即 ParMETIS AdaptiveRepart 的目标:均衡与切边之外,显式定价"迁移代价"
(vsize)。这正对应 DSMC DLB 的真实成本结构(迁移 parcels + 界面膨胀)。

### 1.2 本项目映射

- 顶点 = cell,边 = 内部 face 邻接(全局 CSR,按 cell 连续区间分布,
  `vtxdist`);part = rank(经 UNCOUPLED + remap 两级映射)。
- 顶点权 = 每 cell 粒子数代理 `w = N^α`(α 默认 1);
- "迁移代价" vsize = 搬走 cell c 需要迁移的 ~N(c) 个 parcels;
- 边权 = 跨 face 的通信/迁移代价(见 §1.4:已构建未启用);
- 均衡目标 = 各 rank 的 Σw(≈粒子数),触发指标 = per-rank step
  wall/work(§5.6 口径)。

### 1.3 现役实现盘点(行号级)

| 环节 | 实现 | 位置 |
|---|---|---|
| 初始划分 | `computeCellOwnerScotch()`(METIS PartKway,无权) | dsmcReplicatedMesh.H:240 |
| 全局每 cell 粒子数 | occupancy → Allreduce(13M 时 52 MB) | dlb_further_opt.md §1.1 |
| 顶点权重 | `vwgt = N^α`,`positiveWeight` 截断到 [1, 上限] | dsmcReplicatedMesh.C:1620-1630 |
| 边权重 | `adjwgt = N(own)+N(nei)`(per-face 粒子和) | dsmcReplicatedMesh.C:1632-1652 |
| vsize | 2 rank:N;≥3 rank:`N^vsExp`(默认 0.5;0=自由迁移) | dsmcReplicatedMesh.C:1686-1711 |
| 主调用 | AdaptiveRepart(itr=redist 因子,UNCOUPLED);**hybrid**:checkImbalance>1.6 → PartKway(硬 ubvec,无 vsize) | dsmcReplicatedMesh.C:1730-1764;comm_further_opt.md §7 |
| remap | greedyOverlap(贪心 1:1,overlap 矩阵最大化) | dsmcReplicatedMesh.C:1829-1998 |
| 触发/退避 | wall/work 口径 + back-off + escalate 安全阀 | §5.3/§5.6(dlb_further_opt.md) |
| 划分后校验 | checksum + MIN/MAX Allreduce(F4)、位图去重(F5) | dsmcReplicatedMesh.C:487-638 |

### 1.4 关键发现:边权 adjwgt 已构建但未生效

两处 ParMETIS 调用均传 `adjwgt = nullptr`,且 `wgtflag = 2`(仅顶点权):

- PartKway:`dsmcReplicatedMesh.C:1746-1752`(第 5 实参 nullptr);
- AdaptiveRepart:`dsmcReplicatedMesh.C:1756-1763`(第 6 实参 nullptr);
- `wgtflag = 2`:`dsmcReplicatedMesh.C:1617-1618`。

含义:**当前切边目标实际是无权的 face 计数**;`dsmcReplicatedMesh.C:1632-1652`
辛苦构建的 per-face 粒子和权重从未参与划分。启用 = 改 wgtflag→3 并把数组
传入(零结构改动);升级版 = 用真实跨面粒子通量(dsmcFaceTracker
`parcelIdFlux_` 已有)或其窗口 EMA 替代静态 `N(own)+N(nei)`。注意语义差异:
粒子和对"切在哪里"定价(静态代理),通量对"切了多少流"定价(动态实测)。

---

## 2. 本仓库已有的权重实验档案(A/B 证据链)

任何新方案必须先过这张表——**同一类想法多数已被系统证伪**:

| # | 方案 | 结果 | 根因 | 状态(代码) |
|---|---|---|---|---|
| 1 | 双约束 ncon=2(第二维 = 碰撞 N(N-1)) | wall +18s,热点分裂,cell 分布畸变(4750453) | 第二维与 N 强相关且噪声大 | 已删除(§12.2) |
| 2 | adaptive alpha(动态 N^α 刚度) | 中性,短窗未激活 | — | 保留开关(布局风险,§12.2) |
| 3 | cost model 拟合权重(分相系数×计数) | 分区质量回归 +51%→+275%(4768139) | act 固定项占权重 74%,稀释 N 信号 | 已删除(§10.9.1/§12.2) |
| 4 | 归一化修复(mean-anchor + P99 cap) | 仅 ~10% 改善,仍回归 | 归一化不是主因,固定项才是 | 已删除 |
| 5 | work-scale(vwgt = N^α × k(owner)) | span=0.2 无收益;span=2.0 max/min −15% 但 ClockTime 持平;span≥4 恶化 | "被看见,不被消除"——成本差跟着 cell 走 | 已回退(§14.11-14.14) |
| 6 | work corrector(ParMETIS 后置转移) | 高密度形态 +7%;低密度形态负收益 | 界面成本吃掉转移收益 | 已回退(§14.8-14.10) |
| 7 | remap off 对照 | 接受 92% 换主后 max/min 仍 1.71,migration +168% | AdaptiveRepart 的"均衡"本身在真实粒子分布上不成立(UNCOUPLED 重编号) | remap ON 确认为生产配置(§15.11) |
| 8 | 激进触发(DLBSteps 25 + threshold 1.2) | 瞬时失衡 1.65→1.33,但 ClockTime +3% | 高频 DLB 开销 > 均衡收益(500 步窗) | 不采纳(§15.7) |
| 9 | hybrid PartKway(checkImbalance>1.6) | 零滞后 max/min 1.48→1.26,ClockTime +10% | 均衡改善被全量重划迁移成本大部分抵消 | **已实施**,阈值 1.6 默认(§15.13) |
| 10 | collision-aware DLB | 碰撞热点墙钟代价仅 ~0.02 s/步 | 非 wall 瓶颈 | 降级关闭(§7.6/§9.3) |

**三形态对照**(决定任何权重方案的收益上限):

| case 形态 | 失衡主因 | per-parcel 成本差 | DLB 可达地板 |
|---|---|---|---|
| 20wcell-2000w(高密度 193/cell) | 粒子数残差 + per-parcel 差 | **1.57×**(interior trackToFace 访存,与密度负相关,§11.6) | work max/min ~1.9(物理地板) |
| 500wcell(低密度 17/cell) | per-parcel 差为主 | w/N 1.19-1.65 | corrector/weight 负收益(§14.10-14.13) |
| 1200w-rcj(紧凑激波 5-10× 密度对比) | **密度场空间积分**(纯分配问题) | 仅 1.055(§15.1) | post-DLB 1.65-2.24;任何 cell 级干预无效(§15.12) |

结论:**权重方案的收益强依赖 case 形态**。1200w 形态下权重已"正确"
(N^1 语义 = 粒子数),失败原因是几何;20w/500w 形态下权重改进空间被
per-parcel 成本差的不可迁移性封顶。

---

## 3. 带权图划分方案族谱

### 3.1 多级 k-way 图划分(METIS/ParMETIS)— 现役

多级范式(匹配粗化 → 粗图初始划分 → 逐层细化)是 30 年来的主流
(Karypis & Kumar 1998)。ParMETIS 4.0.x 提供 PartKway(硬均衡)/
RefineKway(细化现有划分)/AdaptiveRepart(均衡+迁移定价)/PartGeom
(坐标几何)四族入口 + UNCOUPLED 映射解耦,覆盖了 DLB 场景的完整需求。
**本项目已使用其中最合适的组合**(hybrid PartKway/AdaptiveRepart + UNCOUPLED
+ remap),该范式内的剩余自由度只有权重向量与参数(§4)。

### 3.2 现代划分器:KaHIP / KaMinPar / Mt-KaHyPar

- **KaHIP**(卡尔斯鲁厄,MIT 许可):KaFFPa 用更强的局部搜索(size-constrained
  label propagation、流式细化),同 ε 下切质量通常优于 ParMETIS 数个百分
  点;ParHiP 提供分布式版本;KaBaPE 支持在粗化后放宽 k。无原生
  "迁移代价定价"重划分入口。
- **KaMinPar / dKaMinPar**(近线性时间 k-way):主打速度,质量与 KaFFPa
  可比;分布式版 dKaMinPar(2024)适合超大图。
- **Mt-KaHyPar**(共享内存 TBB,MIT):n-level 超图/图划分,质量接近
  KaHyPar、速度接近 ParMETIS,百万-上亿顶点规模秒级。
- **对本项目判定**:三者解决的是"切质量"与"划分器速度"。§15 已证明本
  问题不在切质量(ParMETIS 的均衡解本身能落地,§15.11);划分器速度仅
  在"提频 DLB"路线(§15.8 T1 类)中才有价值,而该路线已被 500 步 A/B
  判负。**仅当 13M+ case 需要更频繁 rebalance 时,划分子模块换
  Mt-KaHyPar/KaMinPar 才有净收益空间**——列为 R3 观察,不建议主动投入。

### 3.3 Scotch / PT-Scotch

- 树内已有 scotch 6.0.3(ThirdParty-v1706,libscotch/libptscotch),基础树
  scotchDecomp 可用(仅 pointWeights,gather-to-master 串行)。
- 能力:多级划分 + **目标架构映射**(torus/mesh/cluster 等异构拓扑)、
  策略字符串驱动;PT-Scotch 分布式;官方文档提供面向动态负载的重映射
  用法(以旧划分为输入、双部图最小化迁移)——与 AdaptiveRepart 同类。
- 判定:**R2 备选而非必需**。潜在差异化价值在架构映射(未来 NUMA/异构
  感知划分),当前硬件形态下无对应瓶颈。若做,成本最低的试验是
  "remap 环节用 PT-Scotch 重映射替代 greedyOverlap",但 §15.11 已证明
  remap 层不是均衡天花板,预期收益低。

### 3.4 超图划分(PaToH / hMETIS / KaHyPar / Zoltan-PHG)

- 原理:每 cell 一个超边(pins = 其面邻接 cell),κ1 连通度度量精确计
  数通信量;边切模型会低估多 rank 共享面(本项目 12-36 rank,影响小)
  与 halo 双计数。
- 判定:**不建议**。理由:(a) 迁移 wall 由集合点 skew 主导而非数据量
  (2619 s size-exchange 仅 24×24 int,§6.2 实测);(b) 超图构建在
  13M cell / 每 rank 全图复制形态下内存与构建成本高;(c) 通信量结构
  未呈现"共享面多 rank"问题。κ1 的理论优势在此场景无处兑现。

### 3.5 几何/空间填充曲线:加权 Hilbert SFC(R1 推荐:对照组)

- 原理:按 cell 质心 Hilbert 键排序,沿排序序列按**累积权重前缀**切 k
  段。天然带权、免库、确定性(所有 rank 独立计算同一结果,零划分通信)、
  O(N log N)。SPARTA/LAMMPS 的 loadbalance/fix balance 是粒子代码的
  成熟先例(其正交加权中位数切分与本思路同族)。
- 弱点:切质量差于多级划分(界面长、halo 多);对 1200w 紧凑激波形态
  **同样受空间连续性约束**(§4.6),均衡上限与 ParMETIS 相同。
- 判定:**R1,作为对照实验而非生产替代**。价值:
  1. 量化"ParMETIS 的切质量在本 case 到底买到什么"(SFC 均衡能力 ≈
     ParMETIS 理想均衡,若两者 wall 相当,说明界面成本主导、hybrid
     PartKway 的 +10% 可归因于迁移而非均衡);
  2. 为初始划分提供免 METIS 依赖的确定性选项;
  3. 实现成本低(全局权重向量已 Allreduce,排序 + 前缀切分 ~百行),
     且 remap/greedyOverlap/迁移链路完全复用。

### 3.6 局部/扩散重平衡(diffusive rebalancing)

- 原理:不重划全局,在失衡 rank 的边界邻域做低密度 cell 转移(热扩散
  式);Scotch 策略串与文献(Schloegel 等 diffusion 方案)均属此族。
- 判定:**已被本仓库等价实现并收口**——§14 work corrector 就是边界低
  密度贪心转移,+7%(高密度)/负(低密度),已回退。文献结论与本仓
  库实测一致:扩散式方法只吃"边界附近"的失衡,对紧凑内部热点无效。

### 3.7 划分后 rank 映射:greedyOverlap vs KM/匈牙利

- greedyOverlap 是贪心 1:1 匹配(overlap 矩阵最大优先),非最优;
  KM/匈牙利算法给出**最优** 1:1 指派(最小化 Σ 搬迁 cell 数),
  O(n³) 对 nProcs≤192 可忽略。
- `dsmcFoam_todolist.md` 已有完整设计(Qiu et al. 2022 思路:
  cell/particle 双代价矩阵 × greedy/hungarian 四象限),
  `replicatedMeshDLBRemapMode` 开关位已留,`hungarian` 分支未落地。
- 判定:**R2,低风险补全**。注意 §15.11 的证据边界:remap 层不是均衡
  天花板,KM 的收益上限 = greedy 与最优指派的差(remap 否决率高的窗
  里差值可能可观,但均衡水平不变)。适合作为"顺手补全"而非专项。

### 3.8 OpenFOAM 生态对照(参考设计)

- 基础树(OpenFOAM-v1706,只读):`metisDecomp` 支持 cellWeights、
  `scotchDecomp` 仅 pointWeights、`multiLevelDecomp` 透传 pointWeights
  (行号见调研盘点记录);本仓库 libmetisDecomp 未构建。
- 本仓库 `decomposeDSMCLoadBalancePar` 支持 `weightField`(volScalarField
  → cellWeights)——即"场驱动权重"的既有先例,但该遗留 DLB 依赖
  reconstruct→re-decompose→restart,已被 replicated 路线替代。
- 新版 OpenFOAM(v2012+)的 `dynamicFvMesh` loadBalance mover +
  `cellWeightFunctionObject`(从场生成权重喂给分解)是同一思想的官方化,
  可作接口设计参考,不需要移植。

---

## 4. 权重设计:通用原理对照本仓库教训

### 4.1 顶点权重:只放"可迁移增量"

§10.9.1 的核心教训值得上升为原则:**权重语义应只保留随 cell 归属迁移
的负载增量;所有 rank 的公共底数(固定项)进权重只会稀释信号**。
- 好的权重项:N(粒子增量)、N/ℓ(track 增量,但 §11.3 证明该 case 无
  空间信号)、cand(碰撞增量,但非瓶颈 §9.3);
- 坏的权重项:active-cell 常数项(74% 主导)、任何"每 cell 固定成本"。
- 条件化:分位数 cap(P99)/log1p 是文献常规手段,本仓库已试(P99 +
  mean-anchor)——在固定项剔除**之前**做条件化无效;若重启 cost model
  (§14.14 的 TPDS 语境),顺序必须是:剔除固定项 → 条件化 → 单独 A/B。
- 时间平滑:EMA 防单窗涨落(work-scale 已内嵌,机制健康);权重陈旧
  (滞后一窗)由 back-off/escalate 兜底,已闭环。

### 4.2 边权重:从静态代理到实测通量

- 现状:构建了 `N(own)+N(nei)` 但未传入(§1.4);切目标实为无权 face 计数。
- 启用静态粒子和:最便宜的 A/B(wgtflag=3 + 传数组)。预期:切边定价与
  迁移量相关性提高;但注意 §6.2 结论——迁移成本主体是 skew 等待,切边
  改善的墙钟兑现有限,主看 comm total/migration wall。
- 实测通量版:dsmcFaceTracker `parcelIdFlux_`(per-face per-typeId)聚合
  为 per-face 跨越数,窗口 EMA 后映射到 adjwgt。**无先例、无 A/B 档案**,
  是本调研中唯一"文献常规 + 仓库未试"的边权杠杆;插桩数据已存在,
  成本主要是聚合与映射管线。
- 判定顺序:先启用静态粒子和(纯开关级),有信号再上通量版。

### 4.3 vsize 与 itr(迁移定价参数)— 未扫参

- `replicatedMeshDLBVsizeExp`(默认 0.5;zb case 曾配 0=自由迁移)与
  `replicatedMeshDLBItr`(默认 100;zb 配 1000)控制 AdaptiveRepart 的
  "均衡 vs 少迁移"权衡,**本仓库没有两者的系统扫参记录**。
- 意义:§15.11 显示 AdaptiveRepart 均衡能力弱(UNCOUPLED 细化本质),
  itr 偏大 = 更迁就旧划分 = 均衡更差;§15.13 的 hybrid 部分补偿了这一点。
  扫参(如 itr ∈ {1, 10, 100} × vsExp ∈ {0, 0.5, 1})是纯配置实验,
  可与 R0 一起做。

### 4.4 多约束(ncon=2):维度选择是成败关键

- 已证伪:第二维 = 碰撞计数(与 N 强相关 → 分布畸变,§9.3)。
- **未测**:第二维 = cell 数/活跃 cell 数(footprint)。依据:post/build
  相位成本 ∝ owned cell 数(含空 cell),§6.3/§8.7 记录 post 1.28×、
  build 3.7× 的 cell 数失衡是"粒子数权重看不见"的独立维度。与已证伪
  方案的本质区别:[N, 1] 两维**几何上正交**(粒子集中 vs cell 数),
  而 [N, N(N-1)] 近似共线。
- 风险:两维目标冲突时 ubvec 分配敏感(第二维 ubvec 需放宽,如 1.3-1.5);
  P0-P2 已把 post/build 压掉 25-57%,残余收益要按"post max/1.28"折算,
  预期中等偏小。列为 R2。

### 4.5 紧凑高密度区的连续性极限(文献佐证 §15.12)

均衡要求激波区只分到少量 cell,但激波空间紧凑、cell 密度不均,把激波
工作摊到 12 个 rank 必然以长界面为代价——这是"连通性/空间连续性"约束
的教科书情形,任何划分算法(多级/SFC/扩散/超图)在此形态下的均衡上限
同阶。文献出路的两个方向与 §15.12 一致:
1. **细化不可分原子**(AMR/网格加密,case 自由度);
2. **绕过 cell 所有权的工作共享**(ghost/借调,重构级)。
图划分域内的改进(更好的权重、更多的约束、更快的划分器)都只能重排,
不能消除。

---

## 5. 推荐路线(按成本/预期收益排序)

### R0(现役框架内,配置/百行级)——建议下一轮 DLB 实验包

| 项 | 改动 | 预期 | 风险 |
|---|---|---|---|
| R0-1 启用 adjwgt(wgtflag=3,粒子和) | ~5 行 | 切边定价对齐迁移量;comm total 可测变化 | 低(AdaptiveRepart/PartKway 各一) |
| R0-2 itr/VsizeExp 扫参 | 0 行(纯配置) | 定位"均衡-迁移"权衡最优点 | 零(独立结果目录) |
| R0-3 footprint 第二约束(ncon=2,[N,1],ubvec2≈1.3) | ~40 行(第二维 vwgt=1 分支,复用已删除的双约束骨架) | post/build 相位 cell 数失衡改善 | 中(§9.3 前车之鉴:ubvec 敏感) |

验收(AGENTS §6/§7):zb mpi4omp2 300 步门检查 → 100w/dlbopt 500 步 A/B
(主指标 per-rank step work max/min、comm total、migration wall、
ClockTime;≥3 次重复)→ 有信号再上 1200w/500w 长窗。

### R1(对照组,~百行)——加权 Hilbert SFC 划分器

自实现(排序 + 前缀切分),接现有 remap/迁移链路;与 ParMETIS 同权重
(N^1)A/B。产出 = "ParMETIS 切质量价值"的定量参照 + 免依赖确定性
初始划分选项。预期不优于 ParMETIS,但对照组价值高、成本低。

### R2(按需)

- KM/匈牙利 remap 落地(todolist 设计已备;`hungarian` 分支);
- PT-Scotch 重映射对照(树内已有库);
- 边权通量化(face tracker 聚合,依赖 R0-1 的结果判断是否值得)。

### R3(观察,不主动投入)

- Mt-KaHyPar/KaMinPar 替换划分器本体:仅当出现"需要显著提高 rebalance
  频率且划分器墙时成为主要开销"的场景(当前 ParMETIS 15-30 s/次 +
  back-off 已够用);
- TPDS 语境重启 cost model:按 §14.14 约定,从 git 历史重建,先剔除
  act 固定项、再条件化、单独 A/B(顺序不可颠倒,§10.9.1 教训)。

### 明确不建议

- 重新引入碰撞计数类权重(单维/约束/拟合,三路已证伪);
- Zoltan/Trilinos、PaToH/hMETIs 等新重型依赖(κ1 优势无处兑现);
- remap off、激进触发节奏(§15 实测判负);
- 任何"用划分方案消除 1200w 紧凑激波失衡"的尝试(§15.12 几何极限)。

---

## 6. 实验协议(对齐 AGENTS §6/§7)

- 每项 R0/R1/R2 改动 = 独立开关(默认 false/默认值不变),A/B 同 case
  同配置,≥3 次重复,独立结果目录(run.log/environment/controlDict/
  solver.stdout/timing.csv/correctness.md);
- 正确性门:Total Iterations/End main、无 fatal/NaN/abort、stuck=0、
  碰撞非零(NoColl=0 防假阳性)、末态 particles/energy 基线噪声带;
- replicated/mixed 日志必检(§4.5 口径);
- 性能归因:**严禁只看总 wall**——按相位 max(move/coll/build/post/
  comm/DLB)与 per-rank step work max/min、remap 否决率表、零滞后
  post-DLB 粒子表(§15.4 观测设施)逐项归因;
- 权重类改动必须同时记录权重分布统计(mean/P99/max、活跃 cell 数),
  以便复现 §10.8.6 类"权重形态"问题。

## 7. 参考资料

**本仓库档案**(结论依据,均为一手 A/B 数据):
- `doc/worklog/v2506/todo/dlb_further_opt.md`(§5 触发/退避、§9-§10 权重
  证伪、§11 机理、§13 back-off 修复、§14 work 信息进 DLB 两路线、§15
  紧凑激波极限与 hybrid 模式)
- `doc/worklog/v2506/todo/comm_further_opt.md`(§7 hybrid 模式)
- `doc/worklog/v2506/todo/dsmcFoam_todolist.md`(Repart + KM remap 设计)
- `doc/worklog/v2506/todo/fromoldsmooth_wall_anomaly_dlb_20260924.md`
  (DLB 迁移与壁面累计器)
- `doc/worklog/v2506/detail_mix/zb_mpi8_dlb_strategy_matrix_20260613/`
  (DLB 策略矩阵实测)
- `doc/worklog/v2506/v2506/dsmcFoam_plus_mpi_replicated_mesh_dlb_technical_report_20260608.md`
  (replicated DLB 总报告)

**外部文献/库**(版本信息未在线核实,以官方发布为准):
- Karypis & Kumar, *A Fast and High Quality Multilevel Scheme for
  Partitioning Irregular Graphs*(METIS 范式);METIS/ParMETIS 手册
  (glaros.dtc.umn.edu)。
- Scotch/PT-Scotch 用户指南(Pellegrini;含动态负载重映射与目标架构
  映射);gitlab.inria.fr/scotch/scotch。
- Sanders & Schulz(KaHIP);Gottesbüren 等(KaMinPar/dKaMinPar、
  Mt-KaHyPar);github.com/KaHIP、github.com/kahypar/mt-kahypar。
- Catalyürek & Aykanat(超图划分/κ1 度量,PaToH);hMETIS 手册。
- Zoltan/PHG(Devine et al., Sandia)。
- SPARTA `loadbalance` 命令文档、LAMMPS `fix balance`(粒子代码带权
  重平衡先例)。
- OpenFOAM v2012+ `cellWeightFunctionObject` 与 loadBalance mover
  (场驱动权重的官方参考设计)。
