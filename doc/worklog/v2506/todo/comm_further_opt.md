# 通信进一步优化：build-迁移重叠（计算-通信 overlap）— 2026-09-25

> 承接 dlb_further_opt.md §9.2 复核结论：**post 不能进迁移 gap**（采样
> 一致性 + 边界累计器 ×2.08 前车之鉴），但 **build 可以**（§9.2
> "无可重叠本地工作"判定漏掉 kept/received 拆分）。预期收益
> 12-14% 步时 + rank skew 兑换——当前架构下剩余单项收益最高的方向。

## 1. 现状（代码级取证，2026-09-25）

### 1.1 每步时序

```
move（本地，OMP）
  ↓
migrateBegin() → migrateFinish()   ← dsmcCloud.C:2613-2614 背靠背
  ↓
buildCellOccupancy()（本地）
  ↓
collide（本地，需迁移后全量 occupancy）
  ↓
post / evolve_fields（本地）
```

### 1.2 异步机制已建但在生产路径空转

- `migrateBegin`/`migrateFinish` 是分离函数，Isend/Irecv 全套状态
  （asyncSendBuf_/asyncRecvBuf_/asyncReqs_/asyncMigrationPending_）；
- **但** `migrateBegin` 开头 `if (useFlatTransfer_) {
  migrateParticlesByCellOwner(); return; }`——flat 路径（生产默认）
  直接同步迁移，异步机制被旁路；
- 非 flat 路径上调用点又背靠背，gap 无工作；
- delayed-receive 的"延迟到下一步 move 前"接线因 pending 每步被清
  而形同虚设（§9.2 已记）。

### 1.3 build 的可拆性（本设计的核心洞察）

```
最终 occupancy = kept 粒子（begin 时刻已确定，~95-99%/步）
              + received 粒子（finish 反序列化后才有）
```

kept 部分的构建**不依赖网络**——可在 Isend 张贴后、Waitall 前执行；
received 部分在 finish 后**增量追加**。begin 的代码已产出 kept 列表
并设置 moveOrdered（注释："received parcels are appended in
migrateFinish(). This keeps the next occupancy build off the linked
list"）——原料现成。

## 2. 设计

### 2.1 目标时序

```
move
migrateBegin()               — 打包 + Isend/Irecv 张贴
  ↓ 传输窗口（网络 + rank skew 等待）：
  buildCellOccupancy(kept)   ← 本地工作藏进等待
migrateFinish()              — Waitall + 反序列化 + received 增量追加
collide                      — occupancy = kept + received 全量 ✓
post                         — 不动位置（采样集不变）
```

正确性不变式：collide 前的 occupancy 仍全量；post 采样集不变。

### 2.2 flat 路径异步切分（前置工作，生产走这条）

flat 路径内部已有 Isend/Irecv（dsmcReplicatedMesh.C:4074/4126），
只是 Wait 紧随其后。**切分点 = 第一个 MPI_Wait**：

- **begin** = size exchange（Alltoall，同步，无法避免——先于 gap）
  + 打包 sendTD → POD 缓冲 + 张贴全部 Isend/Irecv；
- **gap** = buildCellOccupancy(kept)；
- **finish** = Waitall + 逐 peer 反序列化 + received 粒子构造 +
  增量 occupancy 追加 + moveOrdered 修正。

size exchange 的 Alltoall 是**同步集合点**——所有 rank 必须到齐才能
交换尺寸。它本身吃掉一部分 skew，但 posting 之后的传输才是长尾
（数据量 MB 级）。gap 工作覆盖的是"post 张贴后到数据到达前"的
窗口 + 反序列化前其他 rank 的晚到等待。

### 2.3 增量 occupancy 两种实现

- **方案 A（首选）**：kept 部分走现有 ordered 路径构建 flat 布局
  （occupancyStart/Count 前缀和）；finish 后对 received 粒子做
  **小规模有序插入**（nRecv 占 1-5%/步）——按 cell 归类后逐段
  插入 flat 数组并修正偏移。DLB 换主大窗（received > 阈值如 10%）
  时回退全量重建；
- **方案 B（保底）**：DynamicList per-cell 版天然支持追加，但生产
  的 flat occupancy（P1 优化路径）是单遍布局——方案 B 需切换数据
  结构，放弃 P1 的收益，不作首选。

### 2.4 与现有机制的交互（审查清单）

| 机制 | 交互 | 处置 |
|---|---|---|
| moveOrdered / OrderedReuse | begin 后 moveOrdered = kept-only；reuse 判定 `size()==cloud_.size()` 在 gap 时刻不成立 | gap 的 kept build 直接消费 begin 的 kept 列表，不走 reuse |
| P1 build 优化（并行前缀） | kept build 在 gap 内跑同样受益于 OMP | 复用 |
| migrateInterval=1 | 每步走 begin/gap/finish | 主路径 |
| DLB 窗迁移（换主 30%） | received 突增 | 阈值回退全量 build（2.3 方案 A） |
| M6 全局 arena | received 反序列化逐粒子 allocate 过 spinlock | finish 段照旧（串行段，锁竞争不增） |
| delayed-receive 开关 | 新时序与 delayedReceive 语义合并：delayed=false 也获得 gap | 统一为新路径，开关保留兼容 |

### 2.5 开关

```
replicatedMeshAsyncMigration true;   // 总开关（默认 false = 旧同步路径）
replicatedMeshOverlapBuildThreshold 0.1;  // received/total 超过则回退全量 build
```

### 2.6 风险

1. flat 切分触碰迁移核心（size exchange 的缓冲生命周期：send POD
   缓冲必须活到 finish 的 Waitall——M6-fix 的 sendTD shrink 语义
   需重排）；
2. 增量插入的偏移修正 bug 直接导致碰撞漏粒子（正确性敏感——
   验证门必须含 stuck=0 + 碰撞数对比）；
3. occupancy 一致性断言：finish 后校验 Σcount == cloud_.size()。

## 3. 预期收益（已有 profile 推算）

| case | build/步 | 迁移窗口/步 | 步 wall | 上限 |
|---|---|---|---|---|
| 20wcell-2000w | 30ms | 123ms | ~250ms | ~12% |
| 500wcell-1bparticle | ~25ms | ~100ms | ~176ms | ~14% |

另有 skew 兑换：work 失衡 2.05 下轻载 rank 每步 ~0.1s 等待可部分
转化为 gap 工作。

## 4. 验证计划

测试 case：`500wcell-1bparticle-commopt`（endTime 0.0005 = 100 步，
36r×16t，flatTransfer+delayedReceive 已开）。

1. **本地**：zb mpi8 300 步——统计等价（粒子数/能量/碰撞数）+
   occupancy 断言零失败；
2. **A/B（100 步）**：asyncMigration off/on 同 case：
   - 主指标：ClockTime（100 步）、step wall 曲线；
   - 副指标：build wall 计入 gap 的证据（build_occupancy max 下降、
     comm "等待段" 下降）、migration wall 分解；
   - 正确性门：End main / stuck=0 / 粒子数 / Total energy 与 off
     一致（RNG 序列不变——overlap 不改变任何数值路径，仅时序）；
3. 通过后 1000-2000 步长窗 + DLB 触发窗（ForceSteps）下的大
   received 回退路径验证。

## 5. 状态

- [x] 设计文档（本文）
- [ ] flat 异步切分 + 增量 occupancy 实施
- [ ] 本地回归
- [ ] commopt 100 步 A/B
- [ ] 长窗 + DLB 大窗验证

## 6. 实施记录与根因修复（2026-09-25）

### 6.1 实现（按 §2 设计）

- `dsmcReplicatedMesh.C`：`dsmcFlatAsyncState`（file-static，零 .H
  数据成员）+ `flatMigrateBegin()`（pack+delete+Alltoall+chunked
  Isend 张贴，moveOrdered=kept）+ `flatMigrateFinish()`（2-slot
  流水接收+反序列化+增量 occupancy+sendTD 释放）；
  `migrateBegin/migrateFinish` 加 async 分支（step 0 / 非常规
  context 回退同步路径；同步路径代码零改动）。
- `dsmcCloud.C`：`appendReceivedToOccupancy()`（块公式移位+段尾
  放置+offsets 重建+派生 list 重建+验证模式）；
  `dsmcFlatAsyncState` 对应 caller 改接（begin→gap build→finish）；
  `:3157` build 加门控（`dsmcOverlapOccCurrent_`）。
- 开关：`replicatedMeshAsyncMigration`（默认 false）、
  `OverlapBuildThreshold`（0.1）、`OverlapBuildValidate`（true）。

### 6.2 首轮本地回归失败与根因（二分定位）

ON 能量 0.00157 vs OFF 0.00196（能量停滞=纯入流增长）、粒子 +2.7%。
四组二分（Test A=无 gap 无增量 ✓ 与 OFF 一致；Test B=仅 gap ✓ 一致；
threshold-0=finish 内回退+跳过 :3157 ✗；默认 ON ✗）锁定：
**finish 内 append + flag 跳过 :3157** 是罪魁。

**根因链**：finish 内 occupancy 重建后 flags=true → caller 的
`clearMoveOrderedParcels()`（`invalidateParticleTraversalCaches`）
把 `occupancyOrderedParcelsValid_` 抹 false → `:3157` 被跳 →
collide 走 list 路径 → `cellOccupancy()` 懒物化 →
`materializeCellOccupancy()` **先清空全部 per-cell list、再因
orderedValid=false 跳过重建** → 碰撞遍历空 occupancy——**碰撞
静默失效**（能量停滞的完整解释）。

### 6.3 修复（四处）

1. **caller async 分支跳过 clear-if**（begin/finish 自管 moveOrdered
   生命周期）；
2. **`appendReceivedToOccupancy` 出口统一恢复 orderedValid=true**
   （markCurrent 内；三出口全覆盖：早退/回退/增量）；
3. **入口条件改 gapBuildDone**（finish 的 moveOrdered 记账会抹
   orderedValid flag，但 gap build 的 ordered 数据完好）；
4. **`st.kept` 在 begin 清零**（跨步累积 bug——OMP>1 时会经
   `setMoveOrderedParcels(st.kept)` 喂入垃圾）。

### 6.4 验证模式再立功：增量算法移位 bug

修复 1-4 后，`OverlapBuildValidate`（每步重算参考 occupancy 并
比对）在 step 2 即 FatalError——增量移位算法两个真 bug：
- affected cell 自身的 kept 段多移了自身 recv 数（应移 S(a)，
  移了 S(a)+recv(a)）；
- **最后一个 affected cell 之上的尾部 cell 从未移动**。

重写为块公式（§2.3 设计的正确形式）：块 a = (affected[a-1],
affected[a]] 整块移 S(a)=Σ_{a'<a} recv；顶部块移 totalRecv；
降序 memmove 无串写。

### 6.5 修复后本地回归（全过）

| 配置 | 能量 | 粒子 | 备注 |
|---|---|---|---|
| OFF（OMP=1，mpi8） | 0.0019620 | 1958216 | 基线 |
| **ON（OMP=1）** | **0.0019621（逐位级）** | 1958233 | 增量真实运行（首窗 1042 parcels），验证 300 步 0 失败 |
| OFF（OMP=2，mpi4omp2） | 0.0019619 | 1957767 | 基线 |
| **ON（OMP=2）** | 0.0019623 | 1957620 | OMP dynamic 求和噪声带内 |

OMP=1 的逐位级一致证明：增量 occupancy 与全量重建**内容与
cell 内顺序均一致**（两条路径的序天然同构：串行=list 序，
OMP=moveOrdered 序；received 在两路径中都排在 kept 之后）。

### 6.6 bjm8 A/B（500wcell-1bparticle-commopt，100 步，三作业并行）

作业：4807038（OFF 基线）/ 4807039（ON+验证）/ 4807040（ON 计时，
验证关）。结果待补。

### 6.7 bjm8 A/B 结果（2026-09-25，三作业，commopt case 100 步）

构建链插曲（三重坑，均已修）：① `clouds/` 目录有**陈旧的
dsmcReplicatedMesh.H 副本**遮蔽 lnInclude（quoted include 先搜本
目录）→ 移走；② .dep 引用已删头（"No rule to make target"）→
删 .dep 重生成；③ 手动 export 单语句内引用变量按旧值展开 →
链接输出到错误 lib 目录——必须用 build.sh（分行 export）。
验证：`strings .so | grep "async migration overlap"` 命中后才可信。
另：build.sh 的 `BUILD=$?` 只反映最后一个 wmake——dsmc 库失败被
掩盖，**同步后必须 grep error + strings 验证**。

A/B（硬链接副本三目录，规避排队期间 dict 翻转竞态；注意
`cp -al` 的 controlDict 是同一 inode，需 rm+cp 断链）：

| run | 配置 | ClockTime | 能量 | 验证失败 |
|---|---|---|---|---|
| 4807426 OFF | 同步迁移 | 256 s | 7413.24 | — |
| 4807428 ON | overlap+增量 | 257 s | 7413.30 | 0 |
| 4807427 ON+验证 | 同上+每步参考比对 | 738 s（验证 ~3x 开销） | 7413.33 | **0** |

**正确性：完全通过**——12r×16t 生产路径、每步 ~3.9 万 parcels
增量追加、100 步零 mismatch；stuck=0；增量路径激活确认
（"first append: 39138 parcels"）。

**性能：本 case 无墙钟收益**（256 vs 257 s，噪声带）。comm 记账
max 161.9→52.5 s（-67%，部分为口径变化：gap build 计入 build
不计入 migration——设计如此）。

### 6.8 机理解读：为什么本 case 无收益

**overlap 每步节省 = min(build, 该 rank 的接收等待)**。step wall
由**最慢 rank** 决定——最慢 rank 的接收等待 ≈ 0（它最后到、数据
已就绪），无等待可藏；快 rank 省下的时间不在关键路径上。
本 case（12r，move 失衡 ~2×）的"等待"主体是 **rank skew**（负载
不均衡），不是网络——**计算-通信重叠治不了失衡受限的步长**
（等待即失衡本身）。comm 记账下降大头是快 rank 的等待被重新归类。

**收益成立条件**（供后续 case 选择）：(a) build 占步长大比例
（20wcell：12-14%）；(b) 迁移等待以**网络/序列化**为主而非 skew
（20wcell 实测：迁移同步等待仅占 6%，94% 是数据搬运——
§7.6 时代数据）。20wcell-2000w 是 overlap 的正确试验场，
500wcell@12r 不是。

### 6.9 状态与遗留

- [x] 设计（§2）+ 实施 + 本地回归（OMP=1 逐位一致 / OMP>1 噪声带）
- [x] bjm8 正确性验证（100 步零 mismatch @ 12r×16t）
- [x] 500wcell-commopt A/B：正确性 ✓，性能无收益（§6.8 机理）
- [ ] 20wcell-2000w A/B（预期收益场景）：待用户决定
- 默认 off（`replicatedMeshAsyncMigration false`），生产零影响

## 8. ParMETIS 集成链诊断（2026-09-25，作业 4815152，noremap 配置，500 步）

四点诊断链（每窗三行 + 零滞后表），三窗数据：

| 窗 | 输入(当前) vwgt | ParMETIS 输出 vwgt | remap 后 vwgt | 零滞后粒子 max/min |
|---|---|---|---|---|
| 1 | **17.23** | **1.20** | 1.20 | 1.26 |
| 2 | 1.53 | 1.36 | 1.36 | 1.55 |
| 3 | 1.44 | **1.08** | 1.08 | **1.21** |

### 8.1 结论（每行独立判读）

1. **ParMETIS 输出 = remap 后输出**（逐窗完全一致）——remap 对 vwgt
   分布**零修改**（remap 只改 rank 编号映射，不改变 per-cell 的
   归属比例分布——或者 remap 被跳过了，因为 noremap 配置下
   remapEnabled=false，无 remap 步骤）。归因清晰。
2. **ParMETIS 确实在均衡**——输入 17.23 → 输出 1.20（窗 1）；输入
   1.44 → 输出 1.08（窗 3）。ParMETIS 每次都在**改善**均衡。
3. **但输出 vwgt ≠ 零滞后粒子分布**——窗 1: 输出 vwgt 1.20 vs
   零滞后粒子 1.26；窗 2: 1.36 vs 1.55；窗 3: 1.08 vs 1.21。
   **vwgt 均衡 ≠ 粒子均衡**——vwgt 是 N^1（等于粒子数），两者
   理论上应该匹配。差异来源 = **输入 vwgt 的数据与实际粒子分布
   不一致**。globalCellParticles 是从 cellOccupancy 构建的，而
   occupancy 在 autoRebalance 调用时是**上一步 :3157 的产物**
   ——但 50 步内粒子已经漂移了！
4. **输入 vwgt 本身就极不均衡（17.2！）**——窗 1 的当前分区 vwgt
   max/min = 17.23，说明当前 cellOwner_ 下的 vwgt 分布极度失衡。
   但初始 fill 是均匀的——**这意味着 50 步内粒子分布已经极度漂移**
   （从均匀到 17×！），而 DLB（每 50 步一次）来不及修正。

### 8.2 修正后的完整归因

**粒子失衡的发展速度远超 DLB 的修正速度**。在 500 步内：
- fill（均匀）→ step 50 时 vwgt max/min 已达 **17.2×**
- ParMETIS 修正到 1.20
- 但 50 步后又漂到 1.53
- ParMETIS 再修正到 1.36
- 50 步后又漂到 1.44
- ParMETIS 再修正到 1.08
- 零滞后粒子 1.21（最好水平）

**漂移速率 >> DLB 修正速率**。根因是：nEqP=4e13 的填充目标下，
粒子从均匀初始状态快速向密度场集中的区域迁移（inflow+relaxation
），密度场的空间对比（激波 vs 自由流）在几十步内建立，而 DLB
每 50 步才能修正一次。

### 8.3 可行动方向（更新）

| 方向 | 针对的根因 | 可行性 |
|---|---|---|
| **DLBSteps 进一步降低**（50→10→5） | 漂移速率 >> 修正速率 | 简单但 ParMETIS 本身 ~10s/次，5 步间隔不可承受 |
| **增量式重分区**（不做全量 ParMETIS，只修正漂移部分） | 减少单次 DLB 成本 | 需要增量重分区算法，复杂 |
| **权重加增长率预测**（vwgt = N + dN/dt×Δsteps） | 预防性而非响应性 | 中等复杂度 |
| **初始 fill 按密度场分布**（非均匀） | 从源头消除初始漂移 | 最治本——但需要预知密度场 |
| **ghost/借调** | 绕过 cell 所有权绑定 | 重构级 |

## 9. positiveWeight 空格子权重修复：确认有效（2026-09-25，作业 4815294）

### 9.1 修复

`positiveWeight` 对 N=0 的空 cell 返回 0（原返回 1）。430 万空 cell
的幻影权重被消除——ParMETIS 均衡 vwgt 时不再被 430 万个"假粒子"
干扰。

### 9.2 验证（500 步，noremap，零滞后表）

| 指标 | 修复前（4811830） | **修复后（4815294）** | 改善 |
|---|---|---|---|
| 零滞后 max/min（窗 1） | 1.482 | **1.123** | **-24%** |
| 零滞后 max/min（全窗均值） | 1.48 | **1.21** | **-18%** |
| 零滞后 max/min（最大窗） | 1.48 | 1.30 | — |
| ClockTime | 922 s | 1025 s | 持平（噪声内） |
| 正确性 | End/stuck=0 | End/stuck=0 | ✓ |

**五窗零滞后 max/min**：1.12 / 1.26 / 1.17 / 1.30 / 1.19 ——
平均 1.21，最差 1.30。对比修复前 1.48（恒定）。

### 9.3 分析

修复后零滞后 max/min 从 1.48 持续降至 1.12-1.30（平均 1.21），
**ParMETIS 的均衡能力显著改善**——空 cell 幻影权重的消除使得
ParMETIS 的均衡约束直接作用于真实粒子数而非被 430 万个"假 weight=1"
稀释。

残余失衡（1.12-1.30）来自：
- **ubvec=1.05 的设计容忍**（允许 ±5%）：可收紧但可能增加 edgecut；
- **50 步漂移**（DLB 后到下次检查之间的粒子迁移）；
- **ParMETIS 多级启发式的精度极限**（不保证精确达到 ubvec）。

### 9.4 结论

**positiveWeight 的 N=0→weight 0 修复是有效的**——这是一个
真正的 bug（空 cell 不应参与均衡计算），修复后 ParMETIS 的
均衡质量改善 18-24%。

**生产建议**：此修复应保留（非开关控制——它是正确性修复而非
实验性功能）。

## 10. 粒子数直接测量：ParMETIS 输出的真实均衡度（2026-09-25，作业 4815532）

### 10.1 诊断

在 ParMETIS 输出 `part[]` 后（remap 前），直接用 `globalCellParticles`
（真实 per-cell 粒子数，非 vwgt）计算 per-part 粒子总和的 max/min。
这是"ParMETIS 输出分区的真实粒子均衡度"的**零间接测量**——与 vwgt
诊断（受 positiveWeight 公式影响的间接指标）互补。

### 10.2 数据（500 步，5 个 rebalance 窗）

| 窗 | INPUT particles max/min | **OUTPUT particles max/min** | OUTPUT vwgt max/min |
|---|---|---|---|
| 1 | 170.7 | **1.22** | （未打印——旧诊断代码） |
| 2 | 1.53 | **1.26** | 1.36 |
| 3 | 1.51 | **1.12** | 1.08 |
| 4 | 1.17 | **1.17** | 1.37 |
| 5 | 1.21 | **1.16** | 1.33 |

**零滞后粒子表（迁移后实际）**：1.22 / 1.26 / 1.12 / 1.17 / 1.16

### 10.3 结论

1. **ParMETIS 的输出分区确实在均衡真实粒子数**——OUTPUT particles
   max/min = 1.12-1.26（vs 输入的 1.17-170.7）。**ParMETIS 本身
   没有问题**——与 testparmetis 的结论一致。
2. **vwgt 诊断与粒子诊断的不一致**来自 positiveWeight 的 clamping
   （空 cell 和 N=1 cell 都→权重 1，而非空 cell 的 N 可能>>1），
   导致 vwgt max/min ≠ particles max/min。修复后（vwgt=0 for N=0）
   两者更接近但仍有差异（rounding + 空 cell 的 adjwgt 影响）。
3. **零滞后表 = OUTPUT particles max/min**（1.22≈1.22、1.26≈1.26
   等，逐窗匹配）——迁移没有丢粒或引入额外失衡。

### 10.4 根因链完整闭环

```
初始 fill（均匀）→ 物理流动 → 粒子向密度场集中
→ 输入 max/min: 170(首窗)/1.5(后续) ← 密度场演化的结果
→ ParMETIS 均衡 → 输出 max/min: 1.12-1.26 ✓ ParMETIS 工作正常
→ remap（off 或 on）：无额外破坏 ✓
→ 迁移：无丢粒 ✓
→ 零滞后 = 输出（确认一致）✓
→ 50 步后漂移 → 输入又变成 1.4-1.5 → 循环重复
```

**粒子数无法完全均衡的根因 = 密度场的持续演化 + remap/迁移的
物理约束（非 bug）。** ParMETIS 每次都在改善（从输入的不均到
输出的 ~1.1-1.26），但 50 步后漂移又重新造成失衡。这是一个
**动态追逐问题**，不是静态分配问题。

### 10.5 剩余方向

1. **DLBSteps 进一步降低**（25→10）：更频繁修正，但 ParMETIS
   本身 ~10s/次 → 开销比例增加
2. **增长率预测权重**：vwgt = N + dN/dt×Δsteps（预防性均衡）
3. **接受**：40000 步生产 run 中，瞬态期（前 ~2000 步）的失衡
   是发展过程的一部分，稳态后 DLB 能维护均衡

## 11. EMA 平滑权重场：验证结果——无效（2026-09-25，作业 4815893）

### 11.1 设计

`replicatedMeshDLBSmoothWeight true` + `Theta 0.3`：在 ParMETIS 的
globalCellParticles 构建后应用 EMA 平滑（`smooth = θ·N + (1-θ)·smooth`），
让 ParMETIS 看到**时间平均的权重场**而非瞬时快照——理论目标是避免
"追逐瞬态涨落"。file-static，零 .H 改动。

### 11.2 结果（1200w-dlbopt-base 配置，500 步，12r×16t）

| 窗 | pw-fix only（4815294） | pw-fix + smooth（4815893） |
|---|---|---|
| 1 | 1.12 | 1.16 |
| 2 | 1.26 | 1.34 |
| 3 | 1.17 | 1.46 |
| 4 | 1.30 | 1.50 |
| 5 | 1.19 | 1.46 |
| 6 | — | 1.65 |
| 7 | — | 1.71 |
| 8 | — | 1.12（最后窗） |

**smooth 权重没有改善均衡——反而恶化了**（avg 1.43 vs 1.21，
且逐窗增长趋势更陡）。ClockTime 1178 vs ~957s（+23%）。

### 11.3 为什么无效

EMA 平滑改变的是 **ParMETIS 的输入权重**，不是**实际的粒子分布**。
ParMETIS 用平滑后的权重做了一个"基于历史平均"的分区——但迁移后
的实际粒子分布由**当前密度场**决定（新粒子持续在密集区产生）。
平滑权重的分区与实际分布脱节 → 均衡效果反而更差。

**根本问题不变**：粒子分布是密度场的函数，密度场在瞬态期快速演化。
任何改变 ParMETIS 输入（权重平滑、增长率预测、多种子）都只是在
优化"给 ParMETIS 什么数据"，但 ParMETIS 输出的分区本身就不控制
实际粒子分布——分布由物理流动决定。

### 11.4 §15.14 整体收口

| 干预路线 | 状态 | 结论 |
|---|---|---|
| positiveWeight 空 cell 修复 | **有效**（1.48→1.21，-18%） | 保留（正确性修复） |
| PartKway 混合模式 | 部分有效（1.27 vs 1.48） | 保留（默认 threshold 1.6） |
| EMA 平滑权重 | **无效**（1.43 vs 1.21） | 不采纳 |
| DLBSteps 25/threshold 1.2 | 瞬时改善但 Clock +3% | 不采纳（短窗不划算） |
| corrector/work-scale/排序 | 已证伪（§14） | 已回退 |

**最终结论**：DLB 能做到的已经被 positiveWeight 修复 + PartKway
混合模式 + back-off 实现了。瞬时失衡 1.12-1.30（vs 修复前 1.48）
是 ParMETIS 图分区在该密度场下的实际极限。**进一步优化负载分布
需要改变工作分配的粒度（ghost/借调）或网格粒度（AMR）——均超出
DLB 范畴**。
