# Replicated-mesh DSMC offload：move 实验与跨步 post 详细计划

move 路线状态：**P0–P5 全部执行完毕并判定（2026-10-11，§7/§8）**：P0/P1/P2
通过；P3/P4 实测净负；P5 按预登记门槛关闭、负结果归档。首版方案
为贪心整体分配的多对并发（§4.1/§4.2）。记录日期：2026-10-11。
§0–§8 记录本步将部分粒子的 **move 计算临时交给其他 MPI rank**；cell owner、
ParMETIS 分区和碰撞归属不因 offload 改变。不能把历史的 cell 迁移、
collision offload 或 `sizeX` 等待直接当成 move offload 的实测收益。

路线索引（2026-10-13，§10.16 补证完成后更新）：**§9 保留 Q0/Q1 停止记录；§10 的 S1 补证已完成（D0–D3，见 §10.16 与 results/sample-offload-audit-20261013/S1_reaudit_gate.md）——按评审四项方法论要求的干净块级配对实测：可部署口径乐观池 ≈ 0.005% gate << 3%，路线在 S1 门关闭（终版）。历史判定 §10.13–10.15 的数字效力见 §10.17。** S2–S6 关闭。

配对副本维护成本审计（2026-10-19）：**§11 是新实验计划，尚未实施或运行。只维护一小块 donor→helper 的当步输入副本，不执行 extra。** 先测 donor 与整步新增成本、helper 完成本地 move 时的副本可用性；不以本计划撤销 §8/§10 的既有停止判定。

## 0. 实验对象、依据与目标

首个测试算例固定为：

```text
/publicfs01/fs1-m8/home/m8s000774/users/xiao_chen_xiang/611/dsmcFoamPar/v1706/dlb-new/case/ltz-paper/ocm-moss3d/500wcell/m24o8
```

本机当前未挂载 `/publicfs01`。**实施前必须在目标集群现场读取**该目录的
`controlDict`、网格、启动脚本、checkpoint、当前日志、二进制与 MPI/OMP 环境；
本地 `results/500wcell-m24o8-20261008/` 只能用于设计参考，不能代替上述输入。
`m24o8` 目录名也不能代替实际进程/线程数证明；核验运行日志及启动命令，
确认 replicated-mesh 模式没有 `decomposePar` 或 `-parallel`。
按仓库 `AGENTS.md` 保存独立实验目录及完整正确性/性能证据。参考仓库
`/home/superxcx/code/DSMC/dsmcFoam++/hyStrath_xcx` 保持只读。

目标是减少**每步全局关键路径**和完整运行的 `total_loop max`，而非仅降低供方
`move` 墙钟、提高受方占用率或减少 `sizeX` 单项。需要同时比较：

- 同一步的 donor/helper move 完成时间和迁移尺寸交换到达时间；
- 所选任务的真实 move 工作、offload 额外通信/内存工作，以及 helper 是否成为新瓶颈；
- occupancy、collision、post、DLB 和输出受新粒子顺序/通信时序影响后的端到端时间。

当前源码依据：

| 位置 | 已确认事实及其含义 |
|---|---|
| `src/lagrangian/dsmc/clouds/dsmcCloud.C::evolve_moveAndCollide` | `controlBeforeMove` 后执行整批 `Cloud<dsmcParcel>::move`，然后常规迁移、occupancy、collision；现有迁移发包太晚，不能直接承担早期任务派发。 |
| `src/lagrangian/dsmc/replicatedMesh/dsmcReplicatedMesh.C::flatMigrateBegin` | 常规迁移在 move 后分类/打包，再做阻塞 `MPI_Alltoall` 尺寸交换；异步迁移的现有重叠窗口主要是其后的 kept-particle occupancy 构建。 |
| `src/lagrangian/dsmc/parcels/dsmcParcel.C::move` | `trackToFace` 之外可能触发 tracker、壁面/周期边界模型、RNG、粒子删除或滞留；不能只搬运位置与速度。 |
| `src/lagrangian/dsmc/clouds/dsmcCloud.C::buildNearWallCells` | 现有 near-wall 位图仅标记接触边界面的 cell，且包含全部边界 patch；不是一步轨迹不触壁的证明。 |
| `src/lagrangian/dsmc/parcels/dsmcParcel.H::TransferData` | 现有迁移 POD 没有明确承载 offload 任务身份、完成状态及全部追踪辅助状态；新协议需先审计，不能直接复用并宣称完备。 |

`dlb_further_opt.md` §35.9 的 500 步迁移分解表明，轻 rank 上的大额
`sizeX` 主要是等待其他 rank 到达集合通信，说明有潜在空闲窗口；该数据是
**累计值**，不能证明每步都有可用空闲，也不能把累计 `sizeX` 与累计 move
最大值相加当作可节省时间。§45.16 的 checkpoint 分叉证明所选 cell 的成本
随 owner 转移，但那是 **DLB cell 迁移**，并未验证每步 move offload；
§45.17 的静态 per-cell 权重负收益也不直接裁决本方案。

## 1. 时序：必须把任务派发前移到 move 之前

拟议的首版时序如下：

```text
本步 beforeMove 控制/边界操作、必要的初始分布和 electron 处理完成
  → 用当前粒子快照挑选安全任务；核实本步 owner/mesh 版本
  → donor 发送任务头与粒子状态；helper 预先发布接收
  → 各 rank 执行自身保留的 move（OMP 线程数不变）
  → helper 本地 move 结束后，用其空闲 OMP team 执行已收到的任务
  → helper 按结果 cell 的当前 owner 归并完成粒子：本地保留或直接发最终 owner
  → 所有本步任务完成，进入常规迁移的分类/尺寸交换/传输
  → 粒子计数、occupancy、coordSystem、collision、post
```

这不是“把 offload 粒子附在 move 后常规迁移包上”：任务**输入**必须在
donor 完成整批 move 前到达 helper，因而至少需要一个前置传输阶段；
任务**结果**若赶上常规迁移打包，可按最终 owner 汇入该次迁移，避免先退回
donor 再做第二跳。合并消息不消除多传的粒子字节和打包/解包成本。
如果结果在尺寸交换后才准备好，必须新增完成同步/返回阶段，通常会抹掉收益。

`MPI_Isend/Irecv` 不等于在 OMP move 期间保证网络前进。现有 `Cloud::move`
是一个完整 OMP 循环，无法由主线程在中途自动轮询；helper 主线程一旦进入
阻塞 `MPI_Alltoall` 也不会自动执行粒子 move。优先验证“helper 完成自身 move
后、进入尺寸交换前处理任务”的方案。实际 MPI 若不能在两侧本地 move 期间
及时推进大消息，需比较以下路径，并把改变计入实验：

1. 前置同步派发：先完成收发，再做本地 move；协议/正确性原型，通常不是生产性能候选。
2. 前置非阻塞派发 + helper 本地 move 后 `MPI_Wait/Test`，检验实际到达时间。
3. 只有路径 2 的进展不足且预计收益仍够大，才评估分块 move + 主线程间歇
   `MPI_Test`，或经过 `MPI_Query_thread` 核实支持后使用受控通信线程。
   MPI 调用方与 OMP 主/工作线程的约束必须明确，禁止未验证的跨线程 MPI。

以单 donor/helper、等速、无开销为例，原 move 时长分别为 `M_d`、`M_h`，
转移工作量 `x` 后的瓶颈是 `max(M_d-x, M_h+x)`，所以理想转移量约为
`(M_d-M_h)/2`，而非把全部差值交给 helper。真实模型需测得 helper 上
任务运行时长 `x_h` 和所有同步/传输开销 `H`：

```text
预计本步新 gate ≈ max(M_d - x_d + H_d,
                      M_h + x_h + H_h,
                      其他 rank 的完成时间) + 额外全局同步
```

此式只是 move/迁移前段的筛选模型；最终以逐步完整迭代 gate 和 `total_loop`
为准。特别注意，迁移中的 `sizeX` 变短通常是 move 到达偏斜变小的**同一笔**
收益，不能再把“节省 move”和“节省 sizeX”相加。

## 2. 选任务：以“可转移 move 时间 / 字节 / 风险”取代密度判断

单纯按高密度挑选：`N` 大但每粒子追踪简单时，传输量和 helper 工作都大，
收益可能很小。单纯按低密度挑选：复杂几何可能使每粒子很贵，但批次总工作
太少，无法摊薄收发、索引和缓存成本。首版任务单位为**起始 cell 的紧凑块**，
再在块内逐粒子筛选；同一个 cell 的粒子可以拆分，物理上不要求整 cell
offload，因为 collision 在全部 move 完成并归属到位后才发生。

预测应以**派发前起始 cell/块**归因一次完整粒子 move 成本，而不是仅把
`trackToFace` 次数记在轨迹途经的 cell。可先从最近几个非 DLB/非输出步
收集轻量计数：起始粒子数 `P_b`、总追踪调用/穿面数 `T_b`、物理边界事件
`B_b`，辅以少量按“密度 × 几何 × 距边界”分层抽取的块级计时。
不在每粒子热循环读时钟；不分配 `nThreads × nCells` 稠密数组。
当前 §45 的 per-cell P/Q 数据服务于总体成本预测，尚不能直接给出
“可远程执行的纯 move 成本”；collision candidates `Q` 也不能直接替代 `T`。

对候选块 `b` 估计：

```text
saved_donor(b)  = donor 上可移走的 move 时间
helper_work(b)  = helper 上预计新增的 move 时间（允许与 donor 不同）
extra_bytes(b)  = 前置任务字节 + 结果字节 - 被替代的常规迁移字节
overhead(b)     = 扫描/打包 + 收发进展 + 解包/分配 + 结果归并 + 缓存代价
score(b)        = 预计完整 gate 下降量；必须同时满足安全性与容量约束
```

先用实测的**逐步 move 完成时间**识别 donor/helper；现有 `Phase C per-rank
step work = step wall - collective wait` 还含 build、collision、post，
不能把最低 work rank 固定当成 move helper，也不能固定选择 r23。目标 rank
优先考虑有空闲核心和低传输成本的同节点候选，但如果同节点没有真实 slack，
应允许跨节点或本步不 offload。任务预算按预测 gate 寻找，不预设“转移
全部差值”；单批的粒子数、字节数和预计 helper 时间均设置上限，前几步保守。

## 3. 连续内部区域与壁面排除

空间连续性是**局部性/打包优化目标，不是 ownership 正确性约束**。
在 donor 的 cell 邻接图上先构造可选内部 cell 集，再从高评分种子沿邻接
扩展成小而紧凑的连通块；扩展受预测工作、粒子数、字节预算、边界面积/
体积比和 helper 容量限制。块过大可能把瓶颈转给 helper，块过碎则导致
索引、包头和缓存开销过高。由于几何在 replicated mesh 中可用，轨迹跨
rank owner 边界不要求中途返回 donor；结果只需送达最终 owner。

“起始 cell 不贴墙”不足以排除壁面作用。首版安全子集须同时满足：

1. 粒子为 free，非 stuck、非需要 `newParcel` 抽样的粒子；如果 tracker
   或其它 move-side model 会产生本地统计副作用，先排除相应粒子/配置。
2. 从网格边界 patch 类型建立**物理壁面/入口/出口/周期等有副作用边界**
   的距离或可达性信息；现有一层 `nearWallCells` 仅可作粗筛。
3. 对每个粒子使用本步 `|U| × 保守 Δt 上界` 加几何余量判断轨迹是否
   可能触及这些边界。可变 cell `deltaT`、非笛卡尔/移动网格或不确定模型
   下若不能给出可靠上界，禁止该粒子进入首版 offload。
4. 粒子在安全块外、但仍位于内部网格时，helper 可以继续追踪；不要求
   轨迹始终留在块内。若实际触发了未支持的边界/模型事件，调试原型应
   **报错并保留诊断**，不能在已经产生副作用后静默重算或丢弃结果。

这个限制有可能筛掉真正最贵的近壁工作。因此 P1 必须报告“安全子集覆盖
donor 超额 move 时间的比例”；比例不够，就停止，而不是放宽筛选后直接
把壁面模型搬到 helper。后续若要支持壁面，需要单独设计模型状态、壁面
通量统计、RNG、吸附/脱附和 parcel 增删的归属与归并协议。

## 4. 临时所有权、通信与状态协议

offload 不改变 `cellOwner`。选中粒子在本步只能被**一个** rank move：
donor 保留可核对的任务 ID/槽位，不能再进入本地 move；helper 使用同一
网格全局索引追踪一次，按完成时 cell owner 直接提交结果。提交后的
donor 副本必须删除/失效；所有结果必须在本步 occupancy 和 collision 前
进入最终 owner 的 cloud。不能以“已发送任务数”替代“已提交结果数”。

协议设计前审计并列出 `TransferData` 与完整 parcel 的状态差异，包括
`stepFraction`、新粒子标记、tracked/stuck 状态、原始 ID、RWF、振动能级、
局部时间步和可变边界模型状态。首版可以明确禁止不支持的状态，但任务
包应带 `step`、mesh/owner epoch、donor/helper、任务 ID、粒子序号和
payload 版本，支持计数与去重。任务消息与常规迁移使用独立 tag 或
communicator；发送缓冲在请求完成前不得复用。按现有有界 chunk 机制
控制消息和峰值内存，不引入整网格 × rank 的额外粒子缓冲。

当前 OMP move 维护 `moveOrderedParcels`、线程偏移和 append capture。
在入口删除粒子可能使有序表失效，在热循环逐粒子查哈希也可能抵消收益。
先比较“预过滤本地指针表”与“紧凑 skip 位图/连续段”两种方法，记录
有序表重建、occupancy 增量更新和实际分配成本。受方在完成自身 OMP
move 后复用原 OMP team 执行任务，不靠超卖额外 CPU 核来制造虚假收益。

DLB、手工 reassign、AMR、restart 之后必须令旧任务计划失效，并在新
owner/mesh epoch 上重建。**首版执行目标改为每步多对并发的单向、互不
重叠 donor/helper 配对**：每个 rank 每步最多参与一对，只承担 donor、
helper 或 idle 中一种角色；一对内可有多个有界 chunk。不允许同一步
收任务后再次转交，不允许双向交换或环状依赖。P2 先用单对验证协议，
再扩展到固定多对；单对是调试规模，不是生产调度上限。事件步在完成
专门正确性验证前禁用 offload，已派发任务必须完成且提交，不能在半步
途中“回退到本地 move”。

### 4.1 贪心整体分配（首版规划器）

规划器使用上一有效窗口的逐 rank move 完成时间预测、本步安全粒子
快照和通信/内存预算，生成本步统一配对表。`cellOwner` 不变；历史
sizeX 等待仅作 slack 的辅助证据，不能直接作为可转移计算时间。

1. **收集摘要**：各 rank 提供预计本地 move 完成时间 `A_r`、可转移的
   安全块及 donor 成本、helper 执行成本预测、可用缓冲字节、节点身份
   和 epoch。全局只交换有界摘要，不汇集粒子状态或整网格数组。
2. **构造候选**：按 `A_r` 降序考虑未配对 donor，对未配对 helper
   枚举可行安全块/粒子前缀。同节点且预计开销低的候选优先；跨节点
   只有对应通信成本已测且预计收益为正时才进入候选集。
3. **联合选任务量与对端**：对候选 `(d,h,b)` 更新预测完成时间：
   `A'_d = A_d - x_d(b) + H_d(b)`，
   `A'_h = max(A_h, taskReady(b)) + x_h(b) + H_h(b)`。
   `H` 包含打包、接收进展、分配、结果归并及规划/通信开销；不能把
   原有同步等待当成 helper 计算工作再加一次。等速无开销时可从
   `x≈(A_d-A_h)/2` 起步，再按块粒度、实际速度比和预算截断，禁止
   直接转移整个差值。
4. **贪心更新全局计划**：比较加入候选后的全部 rank 预测完成时间，
   优先选择使降序完成时间向量按字典序下降的候选（先降最高值，再降
   次高值）。这允许多个并列热点逐对被削减：第一对可能尚未改变
   全局最大值，不能因此立即停止。相同评分按额外字节、rank ID、块 ID
   确定性打破平局。接纳后更新预算、标记双方已使用，再选择下一对。
5. **整批接受或不派发**：达到配对数/节点字节/内存预算或无可行候选
   时停止构造。对整份计划重新估计完整 step gate，计入共享带宽争用、
   最终 owner 接收压力和后续相位影响；只有整批净收益超过预设的预测
   误差余量且全部约束满足时才派发，否则本步不 offload。不得靠挑选
   单对的局部收益代替整批判断。这里的派发阈值与 P5 的 3% 实测门槛
   分别记录，不混用。

首版由一个协调 rank 汇总摘要并广播计划；只有计划内 rank 通信和执行
任务，所有 rank 使用相同 step/epoch/plan ID。协调与广播开销必须计入
端到端结果。最大配对数为 `floor(nRanks/2)`，另设更小的可配置上限；
不预设必须为 4–6 对，不保证贪心达到全局最优。初期从 2 对逐步放大，
实际时长用于校正下一窗口预测，持续偏差或无收益时关闭派发。

### 4.2 多对并发的协议与验收约束

- 每个粒子只出现在一个任务中；任务 ID 包含 plan ID、pair ID 和 chunk
  序号，并与 §4 的 step/epoch/粒子序号共同去重。
- 计划发布后接收方先发布接收；各对独立推进，不按对串行等待。每 rank
  和每节点同时设置在途字节/请求数上限，限制多对竞争带宽与峰值内存。
- helper 的结果可到达任意最终 owner，最终 owner 可能同时接收多对结果；
  “配对互不重叠”只约束 move 执行角色，不能据此假定结果接收无汇聚。
- 在 occupancy/collision 前验证每对、每 rank 和全局的发送、接收、完成、
  提交计数闭合；零任务 rank 也必须遵守统一完成协议，不能提前进入与
  其他 rank 顺序不一致的集合通信。
- 覆盖并列热点、奇数 rank、零安全任务、不同 helper 速度、预算耗尽、
  消息乱序、多个结果汇聚同一 owner 及 epoch 失效。单对无收益不构成
  多对路线的停止证据；最终仍按完整运行的正确性与 P5 性能门判定。

## 5. 执行阶段、通过门与停止条件

| 阶段 | 工作与产出 | 前进门；不满足则停止或回退 |
|---|---|---|
| P0：冻结输入、基线时序 | 在指定 `/publicfs01` case 现场记录源码/二进制哈希、controlDict、网格、checkpoint、命令、rank/OMP、绑核、节点、MPI 来源；至少三次有效无 offload 基线。增加少量时间戳探针，按步采集 move 开始/结束、常规迁移尺寸交换进入/离开、occupancy/coll/post、全步 gate，并以探针 off/on 对照量化其开销。 | 先通过 `End main`、粒子/能量/碰撞/零 stuck 等本 case 正确性边界；若缺控制或进程环境证据，不提出性能结论。 |
| P1：observe-only 任务可行性 | 不改变物理执行，仅统计安全内部粒子、起始块 `P/T/B`、连通块尺寸、候选字节、donor/helper 真实逐步 slack；独立微基准测任务与结果包的打包、收发进展、解包。输出逐步反事实 gate 上界。 | 观察开销目标 ≤1% `total_loop`（若噪声遮蔽则增加重复）；若扣除最低可测开销后的**乐观端到端收益上界 ≤3%**，或安全工作不足，停止 offload 路线。 |
| P2：协议正确性原型 | 先单 donor/helper、一个固定内部连通块、一个指定步骤，再验证固定两对及多对结果汇聚；可先同步派发以排除异步时序因素。同 checkpoint 分叉，比对本步 move 后、collision 前的每粒子状态与 ID，验证粒子数/owner/occupancy/任务计数。 | 无丢失、重复、未完成任务、越界 cell/`stepFraction`，未支持边界命中为 0；发送=接收=提交计数闭合。失败只修协议，不进入性能阶段。 |
| P3：前置派发与结果并入常规迁移 | 以固定多对单向小批执行，分别测前置同步、非阻塞早派发和必要的进展策略；结果尽量按最终 owner 并入常规迁移。记录每步 helper 任务 ready/finish 时刻和 donor 被阻塞时长。 | 至少确认在目标 MPI/OMP 环境中任务能在原本空闲窗口内及时完成；`sizeX` 减少不是后续新 wait 增加所抵消，且无新死锁/内存峰值不可控。 |
| P4：动态挑选与多对并发 | 按 §4.1 用上一窗口预测 + 本步安全粒子快照贪心生成互斥多对计划，整批评估 gate 收益后有界派发；实际计时更新模型。比较无 offload、observe-only、固定块、动态块；先冻结 DLB 事件/owner map 作机制实验，再回到原生产 DLB 规则。 | 每步不产生系统性瓶颈转移；若动态策略优于固定块的证据不足，保留更简单版本或关闭。 |
| P5：正式 A/B 与归档 | 相同源码/二进制、物理输入、RNG、rank/OMP 和节点族；各臂至少三次、交错执行完整 500-step 测试，必要时延长到生产窗口。归档全部 stdout、配置、checkpoint 来源和逐步 CSV。 | 正确性门全通过；`total_loop max` 中位数改善至少 3% 且超过同配置噪声，配对结果方向一致，无最差运行明显回归；否则默认关闭，保留负结果。 |

P1 的 `≤1%`、`>3%` 和 P5 的 `≥3%` 是**预登记工程门槛**，不是已测效果。
若同节点重复的散布仍覆盖估计收益，增加重复次数，不挑最快一次宣布成功。
P2 的同步版本只验证语义，其计时不能代表最终异步方案。
P2 单对正确性通过后必须补固定多对验证，才进入 P3/P4；原有 P1/P5
门槛不因多对修订而降低，尚不确定的观测开销需通过追加对照核实。

## 6. 具体采样、对照和归档要求

逐步 CSV 至少包含：`step,rank,donor/helper,ownerEpoch,meshEpoch,localMoveStart,
localMoveEnd,taskSendStart/End,taskReady,helperComputeStart/End,resultReady,
regularMigEnter,sizeXEnd,migEnd,occupancyEnd,collEnd,stepEnd,selectedParcels,
selectedCells,trackCalls,wallRejects,taskBytes,resultBytes,finalOwnerCounts,
pack/unpack/allocateWall,taskWait,peakRSS`。区分本地计算、MPI 中等待、
通信进展、全局关键路径；多对还需记录 `planId,pairId,chunkId,
plannerWall,planBroadcastWall,predictedGateBefore/After,actualPairFinish,
inflightBytes,nodeTaskBytes,rejectReason`，并保存完整配对表。
`max_r(sum_s T_rs)`、`sum_s(max_r T_rs)` 与
外部真实 wall 不互相替代。将 offload 数据量与原常规迁移字节分别统计。

正确性检查分两层：

- 单步、禁碰撞/禁 DLB 的协议试验：核对完成后同一批粒子的 cell、位置、
  速度、能级、RWF、`stepFraction` 和 ID；仅在可证明无 RNG/边界副作用时
  要求逐位相同。当前序列化若不足，先补协议而非降低检查标准。
- 完整生产路径：正常 `End main`、无 fatal/NaN/MPI abort，粒子无丢重、
  stuck 与基线一致，碰撞、总能量、温度、密度与基线统计可比；并确认实际
  rank/线程数。offload 改变粒子顺序可能改变随机碰撞轨迹，不能单用
  “最终文件逐位不同”判错，也不能因此免除物理量比较。

在指定 case 旁创建**新的唯一实验目录**，不得覆盖当前 case、旧日志、
checkpoint 或备份。每个臂保存 `run.log`、`environment.txt`、源码与
二进制哈希、`controlDict`、网格/checkpoint 清单、启动命令、`solver.stdout`、
逐步 `timing.csv`、`correctness.md` 和结果对照表。若复用 §45 的 processor
checkpoint 分叉方法，仅复制必需的同一个 checkpoint；实施前核对恢复
一致性与磁盘配额，避免 §45.16 曾遇到的 latestTime/instance 错位。
不得从本地旧结果推定目标 `/publicfs01` case 的当前运行参数。

**当前决策**：先做 P0/P1。只有安全内部 move 工作在逐步关键路径上
足够大、任务能提前到达、额外字节/分配可控，才值得改动求解器实现
P2–P5。近壁模型远程执行、多路动态 work stealing 和持续跨步任务队列
均不属于首版范围。

## 7. P0/P1 实施记录与门槛判定（2026-10-11，已完成）

状态更新：**P0/P1 已实施、已运行、已判定**。完整证据归档
`results/500wcell-m24o8-offload-p0p1-20261011/`（README / correctness /
P0P1_analysis + fetched 逐步 per-rank CSV 与微基准 CSV）；分析可由
`doc/scripts/offload_analyze.py` 复现。

### 7.1 实施

- build67e = build66 生产源码 + §47.6（remap 诊断扫描 OMP 化，首次
  生效）+ 本节探针：`offloadProbe`（P0 每步时间戳，per-rank CSV）、
  `offloadObserve`（P1 观察计数）、`offloadObserveDistMap`（清障图
  bisect 开关），controlDict 门控、默认全关。六个源文件：
  dsmcParcel.{C,H}（trackingData 计数）、Cloud.C（SFINAE 钩子，双 OMP
  路径）、dsmcCloud.{C,H}（时间戳/清障图/落盘）、
  dsmcReplicatedMesh.{C,H}（sizeX 时间戳外送）。
- 探针改 per-rank 文件的原因：复现环境 per-rank Info 不进作业 stdout
  （仅 OF master 可达），经验证后弃用 stdout 方案。
- 微基准 `doc/scripts/offload_bench.c`（独立 MPI+OMP，不依赖 OF）。
- 运行：单二进制三配置交错，9×500 步臂 + 2 smoke + 微基准
  （作业 5106794–5106804、5106677；节点与状态见 README 表）。
  build67h（.so 788cf6af…）= 67e + 连通分量统计打印，补 P1
  "连通块尺寸"交付项（off0smoke 5107209 复核：**clearance>0 区为
  单一连通分量 5,446,377 cells，93.5% 全网格，无碎片化**）。

### 7.2 判定（详见 P0P1_analysis.md）

1. 正确性：全臂 End main、stuck=0、无 fatal，E_final 带内
   （8050.6–8053.7，散布 0.038%）——探针对物理零影响。
2. 观察开销：**同节点运行间散布 1.8%**（base1/base2b 同在 m4cl0204）
   叠加节点族散布 ±1.4%，≤1% 门槛无法配对证伪——判"噪声受限通过
   （weak pass）"；组件级上界 ≈0.5%。
3. 结构发现：步屏障吸收到达偏斜（稳态 Δstep1 极差 34ms）；donor
   move≈1.05s 且第 2 名差 <15ms（热 rank 成对打平）；donor 安全工作
   占比 80–83%；helper 窗口 0.56–0.59s；候选任务区为单一连通分量
   5.45M cells（93.5% 网格，无碎片化）。
4. 反事实 gate 上界（尾段中位）：v1 单对 0.2–0.8%（**否决 §4 首版
   单对设计**）；理想 move 全平摊 6.5–11.4%；安全折算 7.1–9.7%
   （**>3%，P1 停止条件未触发**）。
5. 微基准：pack ≈20GB/s、unpack ≈5–12GB/s；**该 MPI 在 OMP 计算期间
   不自主推进**（不轮询时 0.2MB 也延迟到 spin 结束）→ §1 路径 3
   （分块 move + 间歇 MPI_Test）为必选。任务腿 ≈41ms/150ms 增益
   （税 ≈27%，结果腿并入常规迁移未计）→ **净上界估计 ≈4–6%**。
6. **附带发现**：首次 base2（5106799，m4cl0501，探针全关）在
   step≈300 的一次 ParMETIS DLB 重平衡内挂起 27 分钟——生产 DLB
   路径偶发挂起的独立证据（dlb-dead-lock 家族），日志已归档，
   未在本轮定性，列为独立缺陷线索。

### 7.3 首版约束修订：贪心整体分配、多对并发（用户已指定）

用户要求先将“首版单对”修订为多对并发，并提出采用贪心算法整体分配。
本次已据此更新 §4.1/§4.2、P2–P4 阶段及采样要求：生产候选允许同一步
多个互不重叠的单向配对，P2 保留单对作为协议调试入口，再验证固定多对。
原“是否允许多对”的决策点已解除；本次变更为设计文档修订，未新增
求解器实现、部署或性能实验。

并列热点可能使单次配对的全局最大完成时间不变，因此贪心构造采用
降序完成时间向量逐级改善，最终按整批净 gate 收益接受或拒绝。此前
§7.2 的单对/理想平摊数字仅为旧模型分析记录，不证明多对必要性、贪心
最优性或实际收益；4–6 对不是固定配置，P1/P5 实测门槛仍须满足。

### 7.4 本轮顺手修复的既有缺陷

- `printProfileSummary` 在无 replicated-mesh 的纯 OMP 算例上解引用
  空 `replicatedMesh_`（§28 引入，本地复现，已加守卫）。
- 构建部署：tar 包未排除 `Make/linux*`/`lnInclude` 导致远端 make
  被本地 .dep 绝对路径污染（`tar.sh` 已修复，远端全量干净重建）。
- 微基准首版 peer 配对缺陷（两参与方同 peer → 自发自收死锁）已修复。

## 8. P2–P5 实施记录与路线关闭（2026-10-11，已完成）

**P2 通过**（见 `results/offload-p2-20261011/P2_gate.md`）：单对同步
原型，计数闭合（发送=接收=提交=1,439,309）、执行违规 0、1,422,732
个共同粒子 move 后状态**字段级逐位一致**（差异仅结构体填充字节的
分配器残留）。

**P3 机制确认但净负**（`results/offload-p3p4-20261011/P3P4_gate.md`）：
fixedPairs 2/4 对各 500 步——无死锁/计数闭合/任务在空闲窗口完成
（机制门通过），但 total_loop **+16%**：donor 派发 0.87s/步（链表
扫描 390ns/粒子）超过 donor move 节省（72ns/粒子×2.24M=0.16s）。

**P4 成本自限贪心**：规划器纳入派发速率 EMA（netRate≤0 自动放弃）
+ 有序数组扫描 + CSV 缓冲化 → 500 步仅 18 次派发，total_loop
859.8s，比基线中位 +2.1%（±1.8% 同节点运行间噪声带内）。

**P5 关闭**：实测每粒子账本 = 节省 72ns vs（派发 30–90ns + 任务
字节税 ≈46%）→ 净增益上界 ≈ 转移盈余的 ~12%，对应全局 **1–2%，
低于 3% 预登记门槛**；P4b 实测与之一致。按 §46.5 先例（负方向
重复 A/B 无信息量）不做 3+3 形式 A/B，**默认关闭、负结果归档**。

### 8.1 机制结论（对照 §0 目标）

1. 协议与正确性可达（P2 逐位一致），但**经济性不可达**：任务字节
   /粒子（120B）相对每粒子 move 工作（~70ns）过重，字节税 ≈46%，
   加上派发与 helper 到达延迟，任何配对数的净收益 ≤1–2% < 3%。
2. P1 乐观上界（7.1–9.7%）坍缩的原因：§2 的 overhead(b) 中
   "扫描/打包"项在 P1 时无实测值；P3/P4 补上后上界崩塌。这验证了
   分阶段门槛设计的价值——P1 的"未触发停止"是当时证据下的正确
   判定，P3/P4 的实测才是裁决。
3. 关键单点：**helper 侧执行近乎免费（0.36s/1.4M 粒子，空闲窗口
   内），全部成本在 donor 派发与任务字节**——若未来粒子状态携带
   字节大幅缩小（如 float 位置 + 状态压缩）或互连带宽提升一个
   量级，可凭本实现（树内保留，默认关）重启验证。

### 8.2 交付物

- 实现：dsmcReplicatedMesh.{C,H}（规划/派发/执行/插入/checksum/
  CSV，全部 offload* 键门控、默认关）、dsmcCloud 钩子三处、
  build68–69c。
- 归档：`results/offload-p2-20261011/`（P2）、
  `results/offload-p3p4-20261011/`（P3/P4 + P5 判定）。
- 顺手修复：printProfileSummary 空 autoPtr 解引用（§28 既有缺陷）、
  tar.sh Make/lnInclude 排除、本地 src/lagrangian/applications 毒
  目录清除、微基准 peer 配对。


## 9. 跨步 post 通信重叠与可选远程卸载计划（2026-10-12）——**Q0/Q1 已执行：L、R 均在 Q1 门关闭（见 §9.11）**

### 9.1 目标、范围与证据边界

用户提出：第 n 步 post 的部分工作可以延后，在第 n+1 步 move 后的迁移通信期间执行，将额外开销隐藏进原有等待。这是本节的核心假设，不能用同一步的执行顺序否定它。

目标是保持采样时刻、物理反馈、输出内容和时间平均语义，减少端到端关键路径。分两条递进路线：

- **L：本地跨步重叠**。本 rank 在下一步通信窗口处理自己的上一轮统计，不增加远程任务传输。
- **R：远程 post offload**。只有 L 后仍存在可利用的 rank 间空闲差异，才将统计任务交给 helper。远程卸载必须与 L 比较增量收益，不能只与原始基线比较。

测试对象沿用 §0 的 `/publicfs01/.../500wcell/m24o8` 完整路径。执行前现场重新冻结实际配置、输入、二进制和环境；目录名不能证明 rank/thread 数。move offload 在本路线基线与首版实现中关闭，避免混合归因。此次仅写计划，未新增求解器能力，也未开展性能实验。

2026-10-12 当前源码依据：

| 入口 | 已确认行为 | 对计划的约束 |
|---|---|---|
| `src/lagrangian/dsmc/clouds/dsmcCloud.C::evolve()` | move/collision 后调用 `evolve_fields()` | 必须拆函数内部工作，不能只移动整个调用 |
| `evolve_moveAndCollide()` 的 asyncOverlap 分支 | `migrateBegin → buildCellOccupancy → migrateFinish` | occupancy 已在使用通信窗口，只能预算剩余空闲 |
| `evolve_fields()` | reactions 输出、字段计算/写出、controllers/boundaries 更新、测量清理 | post 不全部是可延后的纯统计 |
| `collisionModelUsesMacroscopicFieldTemperature()` | 检查 `inverseZvFormulation == "2008"` | 这是一个已知反馈入口，不是完整依赖白名单 |
| `dsmcVolFields.C::calculateField()` | 采样缓存、combine、累计、碰撞/边界测量、输出路径混在一个函数中 | 拆分时必须冻结样本、测量和时刻上下文 |
| `calculateField()` 输出分支 | 使用当前 outputTime、owner map 和累计量，可能执行归约 | 输出保留同步语义，不能在任意 rank 的任务回调中调用 |

`dlb_further_opt.md` §46 的 100 步记录中 field calculate 为 20.56 s、full evolve 为 141.75 s，只能证明值得细分测量，不能把 14.5% 直接当成可回收收益。§47 已有 OMP 调度探索；共享采样缓存、owned-cell 循环也已存在，不作为本计划新增收益。

### 9.2 拆分边界与结果期限

实施第一项交付是依赖表：逐字段记录读取数据、写入对象、下次消费者、MPI 调用、累计/重置规则，覆盖实际启用的所有 field/controller/boundary 模型。不认识的模型或依赖默认走同步路径。

| 子工作 | 首版位置 | 原因/完成期限 |
|---|---|---|
| 粒子遍历、物种矩/采样缓存构建 | 第 n 步原位置 | 下一步 move 会修改/删除/迁移 parcel，不能延后读取原粒子 |
| cell/物种 combine、累计增量 | 可候选延后 | 从不可变样本读取，保持每个 cell 的样本提交顺序 |
| 纯诊断派生量 | 可候选延后 | 输出前必须完成；不得隐式影响下一步求解 |
| 碰撞使用的宏观温度 | 首版同步 | 后续证明完整消费者仅在 collision 后，可研究下一步 collision 前回填；首版不承担该变更 |
| controller/boundary/reaction 状态更新 | 同步 | 未完成依赖审计前不得延后 |
| boundary/cell/tracking 测量清理 | 原时刻同步 | 先复制候选任务需要的测量，再清理，防止下一步覆盖/混入 |
| 输出计算、全局归约、写盘 | 首版同步 | 输出前 drain；不跨 outputTime，不改变目录时间或重启状态 |

首版只支持明确列出的 `dsmcVolFields` 纯诊断子路径。不直接调用完整 `calculateField()` 作为异步任务；其中读取可变 `Time`、`cloud`、measurements 或执行 collective 的代码必须隔离。

### 9.3 时序与本地重叠设计

```text
第 n 步 collision 完成
  → 原时刻采样与必要反馈/边界处理
  → freeze(sample n)，生成有界不可变统计任务
  → 原时刻清理测量（任务依赖已保存）
  → 若输出/结束/状态变更边界：立即 drain，仍按原时刻输出

第 n+1 步
  → 原有 move
  → migrateBegin：打包、发起原迁移请求
  → 原有 kept-particle occupancy 重建
  → progressAndRunPost：轮询迁移，按小块执行 sample n 任务
  → migrateFinish：完成原迁移及接收粒子插入
  → 确保 sample n 已提交；未完成部分同步做完
  → 原有 collision、采样 n+1
```

这是保守首版顺序：不抢占现有 occupancy 重叠，不延后 posting 正常迁移请求；首版每步最多遗留一轮样本，并在下一步 collision 前完成，以限制内存和生命周期复杂度。它不意味着所有生产模式都有足够窗口。

实现前必须拆清 `migrateBegin/Finish` 内部阶段：尺寸交换、payload 请求何时提交、哪部分仍为阻塞、何时开始解包。拟新增的 progress 接口只能检查/推进请求，不得提前释放发送缓存、重排粒子插入或重复 finalize。若等待主要发生在 `migrateBegin` 内的尺寸交换，仅在函数返回后加钩子可能无效；先报告这个事实，再设计尺寸请求 outstanding 时的合法执行点，不盲目搬移 collective。

单主线程调度：MPI 调用由原 MPI 主线程执行；统计工作按 cell 块启动/执行 OMP，块间返回主线程 `MPI_Test*`。不在普通 OMP worker 中调用 MPI，不默认要求 `MPI_THREAD_MULTIPLE`，不新增后台通信线程。块长以任务执行时间标定，短块提高进展、长块减少调度开销；扫描少量候选后冻结，避免大范围参数搜索。

通信完成就停止领取新任务，先完成在途统计块，再回到迁移 finalize。记录这种非抢占块导致的额外延迟。剩余任务在规定期限同步完成，不能丢样本。若 async migration 不可用、迁移间隔非 1 或无 pending 请求，首版回退原时刻同步计算，不为制造窗口修改迁移周期。

### 9.4 快照、状态机与内存预算

拟设计统计任务上下文（名称仅为设计，不是已存在 API）：

- `sampleStep/sampleTime/deltaT`、field 配置版本、物种映射、采样间隔和窗口编号。
- `ownerEpoch`、全局 cell ID；不能只保留会被 DLB 重排的 owned-local index。
- 必需的 cell/物种原始矩、碰撞测量及必要几何/权重。只包含候选内核实际读取的数据，列出完整 schema 后再估算字节。
- 第 n 步对应的采样计数、平均分母和 reset 策略；不得在执行时读取第 n+1 步 `Time` 来代替。
- buffer 所有权、引用计数或明确生命周期；所有非阻塞请求完成前禁止覆盖、resize 或释放 header/payload。

采用两个可复用缓冲区和有界任务队列，状态为：

```text
FREE → FROZEN → READY → RUNNING → COMPLETED → COMMITTED → FREE
```

R 路线另有 IN_FLIGHT 状态及 task ID。每个样本块必须且只能提交一次；只有提交完成且相关 MPI 请求结束才可回收。局部未派发任务可直接本地执行，远程已派发任务不得无协议地再次本地执行。

先测 `active cells × species × scalars × sizeof(scalar)` 以及索引、缓存、输出临时量的峰值；不能假设“统计量一定比粒子包小”。设置每 rank 字节上限和任务数量上限，超预算在 freeze 前选择同步路径。尽可能从现有采样过程直接写入快照以避免额外全场复制，但只有同步拆分验证后才做融合。首版不保存粒子指针，不复制整份 parcel cloud。

空 cell 的零贡献、瞬时字段清零以及历史累计非零 cell 必须分别处理，不能只迭代当前 active cells 就遗漏历史值。多字段共享快照避免破坏现有 shared sample cache 的复用；禁止每个 field 各自重新遍历粒子。

### 9.5 DLB、输出、重启与异常边界

- **DLB**：在任何 owner map/owned storage 变更前 drain 旧 epoch 任务并完成提交。首版保持已有历史累计处理规则，不新增统计所有权迁移。不允许旧任务用新 owned index 写入。
- **输出**：第 n 步为 outputTime 时，本步快照本步完成，统一进入原输出归约/写盘。所有 rank 使用一致 collective 顺序。不能让输出落到 n+1 时间目录。
- **重启与结束**：保存 checkpoint、重置平均窗口、最终输出及 `End main` 前 drain；首步无历史任务，尾步显式冲刷流水线，计时必须包含尾部成本。
- **运行时配置变更**：field/species/采样间隔/平均规则变化前 drain 并提升配置版本；不兼容模型自动回退，打印一次原因。
- **错误处理**：MPI 或 schema/epoch 错误按现有错误路径显式终止，不能静默漏样本或超时后重复提交。非故障预算不足则同步回退，回退次数与耗时进入 profile。

### 9.6 R 路线：远程任务、选取与通信时机

R 只在 L 之后评估。任务单位是固定大小的 cell 块及其物种统计，不是粒子。优先选择“处理时间/输入输出字节”高且能改善关键路径的块；密度仅可作为预测特征，不能直接等同于收益。按全局 cell ID 或已有空间块保持局部性即可；不需要沿用 move 的壁面排除和轨迹连通性要求。首版仍排除 boundary 统计，因为其依赖未经拆分，并非内部 cell 必须组成连通域。

首个远程协议采用固定一对、固定 cell 块的同步基准，再启用异步和固定多对。任务执行为无 MPI、无 RNG、无 cloud 修改的内核，helper 只输出累计增量/派生结果；累计状态仍由 owner 管理，按样本顺序提交。这会产生回传成本，但避免同时引入独立统计所有权。结果常驻 helper、helper 写盘仅作为后续独立方案，不进入首版。

任务 header 包含版本、task ID、sample/field/window/epoch、块 ID、长度和校验信息；双向记录发送/接收/执行/提交计数。使用专用通信上下文或经核验无冲突的 tag，约束 MPI_TAG_UB、最大 count、分块和 tag 复用。header/payload 都由持久缓冲持有。任务内禁止 OpenFOAM 全局 collective，结果提交不依赖 helper 持有 owner 的 cloud 状态。

比较两种时机，不预设“合并通信一定最佳”：

1. **提前派发**：n 步 freeze 后预发任务、预贴接收，helper 在 n+1 的合法窗口执行。可利用 helper 等待慢 rank 的阶段，但 payload 在 move 期间的进展必须实测，不能依赖历史环境不存在的自主 MPI 进展。
2. **随 n+1 迁移窗口派发**：发送时间较晚，可能节省部分消息管理开销，但会错过早到 helper 的等待。首版使用独立通道；只有请求数量确认为瓶颈后，才研究与迁移消息合包。

首版不改变正常粒子迁移的路由、尺寸交换参与集合或完成条件。helper 优先保证自己的迁移 progress/必要物理步骤，任务分块且受预算约束。派发后必须计入结果返回期限；超出预测的任务仍正常完成并提交，下一个窗口降低或关闭派发，不能取消后遗忘结果。

动态规划器在固定协议证明有收益后才加入：用近期每类块 cost、字节成本、helper 到达时刻和剩余 slack 预测整个批次完成时间；覆盖并列热点，拒绝只是交换最慢 rank 的方案。计划低频更新，不每步新增全局 allgather；配置上限、误差余量和 back-off，首版不用 PID。

### 9.7 测量模型与必要探针

post 延后后，原 `profilePostFieldsWall` 可能降低而 migration wall 上升，仅看阶段名称会产生虚假收益。必须同时保留按执行区间的墙钟和按工作归属的累计时间，明确重叠区间不可重复相加。

每 rank 按步记录或缓冲汇总：

- step/move 起止；尺寸请求发起/完成；payload 发起/检测完成；occupancy、解包和 collision 起止。
- post 采样、freeze/copy、combine、累计、派生、boundary、清理、输出子项；区分计算发生在哪一步与样本属于哪一步。
- 原剩余等待、通信窗口中完成的 post、同步尾部、轮询次数/时间、最大任务块时间、接收已完成后被任务推迟的 finalize 时间。
- R 的 dispatch、额外字节、任务/结果 ready、helper 执行、提交、排队、回退和高水位内存；原迁移与 offload 字节分开统计。
- DLB/输出事件、ownerEpoch、每步 gate、完整 `total_loop` 与外部 real/user/sys。

跨 rank 比较绝对时间前核验时钟偏移；未校准时用本地持续时间和消息因果关系重建，不能直接相减不同进程的 steady clock 时间戳。探针不逐 cell 读时钟，不逐任务同步写 CSV，不为测量引入每步 barrier。短程详细 profile 与正式轻量 profile 分开。

L 的局部理想模型为 `gain ≈ min(P, W) - S`：P 是可延后的本地计算，W 是已有 occupancy 重叠后且确实可推进的剩余等待，S 是快照/调度/轮询新增成本。它不是全局预测；正式模型必须按 rank 重建关键路径并纳入通信/内存竞争。R 进一步扣除 dispatch、任务与结果通信、helper 延迟和 owner 提交成本，不把相同的 slack 分配给多个任务或同时记给 occupancy。

重点区分：等待迟到 rank、网络传输、打包/解包 CPU 工作。慢 rank 提前进入下一步会改变原等待长度，因此旧日志 W 只能作反事实估计，需上线机制实验复测。即使该窗口无收益，不能据此声称所有异步 post 均不可行。

### 9.8 实施阶段与通过门

| 阶段 | 实施与交付 | 通过门/停止条件 |
|---|---|---|
| Q0：现场基线与依赖审计 | 冻结 §0 case；归档实际模型/controls；生成字段依赖表与通信时序图；同配置至少 3 次基线，短程探针开/关 | 正确性合格；探针目标 ≤1%，噪声遮蔽则不宣布达到；明确可延后内核及真实窗口 |
| Q1：成本上界 | 分解 post，测快照字节/时间、块内核、MPI progress；用逐 rank 时序估计 L/R 乐观净收益 | 若某路线乐观端到端上界 ≤3%，关闭该路线；L 不通过不自动否定 R，R 须有独立可测上界 |
| Q2：同步拆分 | 提取 sample/freeze/compute/commit，仍在原位置同步完成；构建小规模样本回放对照 | 样本/累计/输出语义一致；无重复扫描回归；记录拆分与快照本身成本，不允许以统计噪声掩盖确定差异 |
| Q3：L 原型 | 双缓冲、下一步合法进展点、分块执行、边界 drain；先固定 DLB 状态做机制测试，再恢复生产规则 | 无滞留任务/错时输出；MPI 有实际推进；全步改善而非单项转移；预算超限正确回退 |
| Q4：L 正式 A/B | 同二进制 off/local 两臂，交错至少 3+3，固定节点资源/绑核/输入；包含正常 DLB、输出、尾部 drain | 正确性先通过；端到端中位改善 >3% 且超出实测噪声，才作为生产候选 |
| Q5：R 可选原型 | 固定一对同步验证，再异步/固定多对；回传增量 owner 提交，独立测字节和成本 | 对 L 有可测增量；若派发/回传已经耗尽乐观预算，停止，不直接上动态规划 |
| Q6：R 动态及正式对照 | 有界成本预测、批次 gate、固定与动态对照；off/local/remote 各至少 3 次 | R 相对 L 的端到端改善也须 >3% 且超噪声；否则选 L 或全部关闭 |

3% 是本轮预登记工程门槛，非理论极限。负结果可以在成本门明确失败后停止昂贵正式测试，但不能称未执行的 3+3 已通过。门槛受噪声遮蔽时标记不确定；只在预计有信息增益时增加重复。

### 9.9 正确性矩阵与证据

必须覆盖：无输出的短程、至少一次实际输出、非 1 采样间隔、多物种/mixture、空 cell/历史非零 cell、平均窗口 reset 开/关、DLB 发生前后、正常结束尾步 drain、checkpoint 重启。实际未支持的宏观温度反馈模型需验证同步回退；独立小例验证首步无任务和内存预算回退。R 另测无任务 rank、多对、消息分块和变长 payload。

Q2 使用同一冻结快照回放同步与任务内核，按 cell/物种/字段比较原始矩、累计量、分母、瞬时场和输出值。运算顺序相同时要求逐位一致；若并行归约改变顺序，预先登记绝对/相对容差并解释误差来源，不能只比总能量。物理粒子/RNG 路径原则上不变；固定 ownership/调度下若粒子轨迹变化，先排查意外反馈。

正常生产 DLB 可能因 wall-time trigger 变化而改变事件与随机轨迹：机制正确性测试冻结事件或 owner map，生产验收恢复原规则并记录事件差异。不得把这种差异误判为可忽略，也不得要求不同分区的随机运行机械逐位一致。

每臂检查 `Total Iterations = 实际设定值`、`End main`、真实 rank/OMP、零 stuck、非零粒子、无 fatal/NaN/MPI abort，比较粒子数、碰撞、能量、密度与温度。300 步验证集按 AGENTS 的 300 步要求；本目标 500 步等正式设置按冻结控制文件核验，不伪造统一迭代数。

### 9.10 拟修改位置、配置与归档

拟修改位置（实现前再核对源码）：

- `dsmcCloud.{C,H}`：post 生命周期、同步边界、阶段计时；不把任意 field 当作可延后任务。
- `dsmcVolFields.{C,H}` 及宏观场管理接口：从现有逻辑提取纯统计内核、快照 schema、提交与同步 fallback；必要时新增默认同步的能力查询接口。
- `dsmcReplicatedMesh.{C,H}`：迁移 progress 调度钩子；R 阶段才加入独立任务协议，不复用 move offload 的粒子删除/插入语义。
- `doc/scripts/`：短程回放/时序分析与归档脚本；不新增默认逐粒子计时。

拟配置均为待实现接口：`postOverlapMode off|local|remote`（默认 off）、`postOverlapObserve`、`postOverlapMaxBytes`、`postOverlapChunkCells`，R 再增加固定配对/预算配置。具体数值由 Q0/Q1 确定并在正式试验前冻结；不把这些键写入生产 controlDict 冒充已有功能。保留现有 `profileSummary true; profileDetail false; fastRng true;` 和生产迁移/输出语义。

每次实验使用独立 `results/post-overlap-YYYYMMDD/<stage>/<arm>/<repeat>/`，保存源码 diff/提交与二进制哈希、网格与 checkpoint 身份、全部 controls、启动脚本/命令、环境与 MPI 来源、节点/绑核、完整 stdout、外部时间、探针 CSV、任务计数、峰值内存、correctness.md、timing.csv 和阶段 gate。远端原始目录与本地归档一一对应，不覆盖 §7/§8 的 move 结果。

收尾选择只有三种：L 通过则保留 L；R 对 L 有充分增量则采用 R；两者均未通过则默认关闭并归档负结果。交付报告明确已实现/已测/未测、可支持字段、依赖限制、全步收益和额外内存，不以 helper 利用率或 post 单项下降代替端到端结果。

### 9.11 Q0/Q1 实施记录与路线关闭（2026-10-12，已完成）

**Q0 完成**（`results/post-overlap-20261012/Q0Q1_gate.md`）：
- 现场冻结：m24o8 单一 dsmcVolFields mixture 场（write，500 步内无
  outputTime → 无写盘/无 collective/无 reset）；尺寸交换为阻塞
  MPI_Alltoall（OverlapSizeExchange 缺省 false）——§9.3 预警的
  "等待主要在集合通信内部"事实成立。
- 依赖审计：post 各子阶段**纯本地、零 collective**；Tov_ 宏观温度
  反馈在本配置失效（恒 0 → collision 走回退分支），延后派生无行为
  差异；延后批次在 n+1 迁移窗口（步首）执行、早于 n+1 采样重建
  （步尾）——**单缓冲即可，额外内存 ≈0**（§9.4 的双缓冲在本配置
  非必要）；cellMeas/boundaryMeas clean 须随延后任务顺延。
- Q0d 基线 3+1：862.13/828.49/862.63（散布 4.2%，噪声带再确认）+
  offQ0det（profileDetail，836.89）。

**Q1 完成——L、R 均关闭**：post 子阶段实测分解（500 步 max）=
sample 65.14s（粒子绑定，§9.2 排除）+ combine 1.50 + cellReduce 0.45
+ boundary 8.95（可延后池 **P=10.9s ≈ 0.022s/步 ≈ gate 1.3%**）+
clean 14.58（tracking 语义绑定，§9.2 排除）。gain ≈ min(P,W)−S ≈
1.2% ≤ 3% → **L 关闭**；R 池与 L 相同再扣通信 → **R 关闭**；
Q2–Q6 不启动。

动机假设定量不成立的原因：post 143s 中可延后部分仅 7.6%——§9.2
拆分边界（粒子绑定与测量语义绑定必须原时刻）恰好把大头排除。
若未来字段配置使 combine/派生占比大幅上升，可按本报告方法重测 P。

**本路线总收尾（三种选择之一）**：L 未通过、R 未通过 → **默认关闭、
负结果归档**。无求解器行为变更（本路线未改动任何生产代码路径，
仅新增只读审计与测量运行）。


## 10. 从零评估 offload：完整任务生命周期与只读粒子采样（2026-10-12）——**S0/S1 已执行；评审四项补齐后的干净口径实测：路线在 S1 门关闭（见 §10.13 修订版 3）**

### 10.1 问题定义与历史结论的适用范围

目标：把位于全局关键路径上的工作转移到其他 rank 的可用计算时段，在结果消费者的期限前提交，降低完整运行时间。任务可以在通信窗口之前派发、执行和回传；move—occupancy 之间只是可能的汇合/等待位置，不是唯一执行窗口，也不是所有任务统一的完成期限。

§8 保留 move 原型的负结果；§9 保留其后处理子集的审计与停止记录。新路线重新纳入 sample：原粒子会被下一步修改，只能证明不能晚读原数据，不能证明不能通过只读快照卸载采样。未获得新增证据前，不撤销旧原型的停止决定，也不把新设计表述为已有效。

实施前补齐 §9 的证据口径：

1. 当前 `dsmcVolFields` final profiling 只在 `isOutputRank()` 打印本地累计值。除非能提供相应版本归约/逐 rank 汇总证据，65.14/1.50/0.45/8.95 s 不得标为全 rank max。
2. 统一运行、rank 和时间范围后解释 post 143.27 s 与列出子项约 90.6 s 的差额；识别嵌套计时，不能直接把不同 rank 的最大值相加。
3. boundary 测量在下一步 move 的壁面处理中继续更新，不能简单把原数据及 clean 一起留到 move 后；需要先保存旧测量并原时刻清理，或使用独立缓冲。
4. §9 的 2 ms/步调度成本为估计，非本轮实测。其窗口/候选池判断不作为新路线的严格全局上界。

此次交付仅为计划。测试算例仍为 §0 指定的完整 `/publicfs01/fs1-m8/home/m8s000774/users/xiao_chen_xiang/611/dsmcFoamPar/v1706/dlb-new/case/ltz-paper/ocm-moss3d/500wcell/m24o8`；执行前读取现场 controls、网格、模型、checkpoint、二进制和启动环境。旧结果仅作背景，参考仓库只读，所有新结果独立归档。

### 10.2 建立任务依赖表，不按函数名划定卸载边界

每个任务记录：输入就绪时刻 r、输入原存储失效时刻 u、输出消费者期限 d、读写集合、字节数、计算成本、是否有 MPI/RNG/粒子增删、是否需有序提交。先按实际启用模型完成读写审计；未知依赖同步回退。

| 工作 | 输入就绪 | 首要期限/约束 | 首轮处置 |
|---|---|---|---|
| move | 控制/注入等前置处理完成 | 本步路由、occupancy 与碰撞需要正确粒子位置 | 保留历史原型，不重启全面实现 |
| collision | 完整 cell 粒子和碰撞前控制就绪 | 后续物理操作、采样及下一次 move 需要新状态 | 审计候选，首轮不实现反应/RNG 迁移 |
| 粒子体积采样 | 原采样位置的粒子状态就绪 | 对应宏观字段消费者、输出、累计窗口边界 | **主候选：只读快照，helper 返回统计矩** |
| combine/累计/派生 | 原始统计矩就绪 | 字段消费者或输出 | 本地延迟与远程路线的对照候选 |
| boundary 统计 | 本步测量完整 | 清零/下一步写入前保存，输出前提交 | 独立同步路径，首版不卸载 |
| occupancy/清零 | 本地存储状态就绪 | 后续本地消费者 | 优先原地优化，不默认远程搬运 |

当前源码在 collision 后还可能执行反应 occupancy 重建、控制器、DLB，再进入 `evolve_fields()`。首版快照取在原采样入口，不提前到“碰撞刚结束”，避免采到错误阶段。检查 `updateTimeInfo()`、采样间隔、field 名称/物种集合与宏观反馈读取路径，不只检查 `inverseZvFormulation` 单一开关。

### 10.3 首版范围与明确不变量

首版实现仅支持经审计的体积统计内核，先对现场单 mixture 场工作；不改物理 parcel、cellOwner、RNG、粒子顺序和 boundary/controller 更新顺序。不少采样、不降低频率、不降低精度、不调整物理参数。

owner 保存真实粒子，helper 只持不可变统计任务。选中 cell 的本地采样被替换一次，未选中 cell 按原路径执行；结果提交到相同语义的采样缓存，再使用现有 combine/累计路径。一个 cell 的粒子在首版不拆到多个 helper，以保持原 cell 内累计顺序并降低结果合并复杂度。

正式加速前保留 shadow 模式：同一快照本地/远程分别计算，只比较结果，远程结果不用于生产状态。shadow 重复工作产生的计时不得作为性能数据。

### 10.4 三臂方案与时序

| 臂 | 执行方式 | 用途 |
|---|---|---|
| A：原始同步 | 原位置本地采样和统计 | 正确性与性能基线 |
| B：本地延迟 | 同样的快照，本 rank 在合法空闲段采样，截止前提交 | 分离快照成本与跨步调度收益 |
| C：远程卸载 | 快照发送 helper，返回 cell/物种统计矩 | 检验转移计算位置的净价值 |

B 不通过不自动阻止 C：关键 rank 本地没有空闲，其他 rank 可能有空闲。C 同时与 A、可用的 B 比较；不要求先实现 B 全套生产调度才能做 C 的成本实验。

```text
第 n 步原采样入口（已完成本步物理前置工作）
  owner：选择固定 cell 块 → 提取快照 → 发起任务发送
         → 处理未卸载采样及其他可独立工作
  helper：预贴接收 → 数据就绪且资源可用 → 分块计算 → 发起结果回传

第 n+1 步
  owner/helper：各自推进必要工作，不无条件优先 offload
  move 后：及时发起原迁移请求
           → 同时推进原迁移、任务与结果请求
           → 截止前提交 sample n（剩余任务不得丢弃）
           → 原后续物理流程
```

首版为限制复杂度，人为约定 sample n 在 n+1 collision 前提交，并最多在途一轮样本；输出步本步完成，下一步 move 消费的反馈字段本步完成或回退。这是保守实现期限，不宣称所有统计都必须该时刻完成。以后如放宽期限，必须独立验证累计顺序、输出和队列稳定性。

snapshot 完成后才能让原粒子进入下一步修改；不得保存原 parcel 指针给 helper 或延迟本地内核。边界/碰撞测量沿原路径及时处理并清理，不通过延迟整个 `evolve_fields()` 实现本方案。

### 10.5 数据格式与采样内核

先从实际内核读集合生成 schema，再写协议。候选属性包含 cell ID（可放块头）、typeId、U、ERot、振动态、电子态、classification，以及实际分支读取的权重/其他属性。物种质量、自由度等常量可在 helper 持久缓存，但必须带配置版本核验。禁止假设完整 parcel 包是最小格式，也禁止凭经验删掉字段。

块头包含 schemaVersion、taskId、sampleStep/time、ownerEpoch、fieldConfigVersion、cell ID 列表、每 cell 粒子数、数据长度。振动态等变长数据使用显式长度/offset；检查范围和乘法溢出。采用标量/整数数组或明确布局，不传 C++ 对象原始内存及其填充字节，不缩为 float。

helper 调用无 MPI、无 RNG、无 cloud 可变状态访问的纯统计内核，按 cell 并行，cell 内按冻结顺序累计。返回选中 cell/物种的所有必要统计矩；输出大小须按实际 schema 测量，不能声称一定远小于输入。对于高粒子密度 cell，逐 cell 聚合可能摊薄回传成本；输入传输仍随粒子数增长。

owner 将返回矩写入本轮缓存的指定位置，确保旧缓存已按规则清理；每块只提交一次。完成整个 field 样本后，再一次性更新采样计数及累计分母。多字段缓存复用、空 cell 清零和历史非零累计需保留，不为每个 field 重建一遍快照。

同时评估两种打包：当前布局下逐粒子提取；利用已有 occupancy 有序访问提取。先测打包是否几乎等价于原采样的内存成本，再决定是否做 SoA/融合等额外改造，不将未实现的“零复制”计入收益。

### 10.6 选择任务与 helper 的准则

首轮固定 cell 块、固定配对、固定卸载粒子预算。测量低/中/高粒子密度、不同内部态需求的块，记录实际耗时和字节；不能只选择对方案最有利的极少数样本。

候选优先级依据实测的替代采样时间、打包时间、返回大小及提交时间。粒子数和密度只是成本特征。空间连续性用于改善局部性，不作为正确性条件；只读体积采样没有轨迹穿壁问题。边界通量任务独立排除，不能由“近壁 cell”标签代替完整读写审计。

helper 的空闲按时间区间及 CPU/内存资源定义，不按累计 step work 小就永远视为空闲。区分本节点带宽争用、跨节点网络成本与 rank 到达偏斜。首版不占用额外未分配核心，不在 helper 忙于关键 move 时强制抢占全部 OMP 线程。

固定原型有效后才增加低频成本预测与有界多对：同时处理并列热点，批次判断最大完成时间；拒绝仅交换最慢 rank 的计划。计划可利用既有低频统计，不每步增加一个全局 barrier/allgather，不先上 PID。

### 10.7 MPI 进展、通信与调度

检查现场 `MPI_Init_thread`/实际 thread level；首版所有 MPI 调用仍由原主线程执行，OMP worker 只计算。预贴接收，任务和结果使用独立通信上下文或已核验的 tag；限制 count、tag 回绕与最大块长。

采用主线程小块调度：处理一块采样 → 返回主线程检查迁移/任务/结果请求 → 再决定领取任务。MPI 非阻塞调用不等于自主进展；先实测当前 MPI 在 OMP 执行期间的行为。块越大可能延迟正常迁移，块越小有额外 parallel-region/轮询开销，应测少量代表粒度后冻结。

若 helper 正阻塞在 Alltoall/Wait 中，不能直接执行任务；需要在适当路径使用非阻塞请求并安排进展。当前已有 overlapSizeExchange 开关，先核对真实实现与现场关闭原因，不能把所有变化称为从零新增 Ialltoall。collective 调用顺序必须全 rank 一致，任务回调不得发起任意全局 collective。

任务执行可早于迁移窗口；通信汇合不人为推迟原迁移 posting。分别记录结果就绪时间和实际消费时间：若结果已就绪，wait 接近零；若原迁移完成后仍等任务，超出的时间是新增关键路径，不能记作免费隐藏。

header、payload、结果缓冲直到相关请求完成才可复用，禁止栈上临时 header 异步发送后返回。发送完成只说明缓冲可复用，不等于 helper 已提交结果。首版不将任务字节塞进原粒子迁移包；消息合并留待请求管理成本确认为瓶颈后独立评估。

### 10.8 状态、内存和边界处理

状态：FREE → FROZEN → SENT/LOCAL_READY → RUNNING → RESULT_READY → COMMITTED → FREE。taskId 联合样本、owner、epoch、块编号唯一；发送/接收/执行/提交账本闭合，不同 epoch 不混用 local cell index。

每 rank 限制在途字节、块数和样本轮数。内存预算包括快照、接收包、输出矩、MPI 在途缓冲及已有采样缓存，报告峰值 RSS。超预算在派发前同步执行；任务一旦派发，不能超时后无协议地本地重算再重复提交。MPI/长度/epoch 错误显式终止，不能静默丢样本。

DLB/owned storage 改变前 drain 旧任务；首版不迁移待提交统计任务。输出、平均窗口 reset、checkpoint、配置更新、结束前统一提交，所有 rank 保持相同输出 collective 顺序。物种/场配置变化提升版本。首步无前轮任务，尾步显式 drain 并计入总时间。正常大小任务变慢时完成本轮、下轮 back-off，不无限排队。

宏观反馈模型必须建立消费者表。不要以旧配置“温度恒零”作为一般豁免；不支持的反馈或动态配置自动同步回退并记录原因。

### 10.9 成本模型与测量账本

一个块在 owner 上的直接节省估计：

`G_owner = T_replaced_sample − T_extract_pack − T_submit − T_new_blocking`。

该式不等于全局收益。还需按 r/u/d 重建 helper 的既有任务、任务到达、计算、回传时间，并计算全部 rank 的最大完成时间。与本地 B 的比较还要扣掉 B 本来已隐藏的计算。

按任务记录输入/输出字节、提取/打包、通信 ready、helper 排队/计算、回传、提交、截止违约、owner 等待；按步记录原迁移 size/payload/解包、occupancy、sample、combine、boundary、clean、输出、DLB 和 step gate。区分 inclusive/exclusive 计时、样本步与执行步，重叠区间不能累加成整步。

跨 rank steady clock 原点不可直接相减；使用校准并报告偏差，或用本地持续时间和消息因果约束重建。不得为计时每步加 barrier。短程细探针与正式轻量统计分开，日志缓冲输出，不在粒子热循环逐粒子读钟。

当前子阶段计时需增加逐 rank 可核验汇总，先补齐 §10.1 差额。考虑卸载后原来的等待窗口会改变，旧 W 只能作预测特征，不是固定免费预算。最终以完整 total_loop、外部 real 和正确性为准。

### 10.10 分阶段实施、产物与停止条件

| 阶段 | 内容与交付 | 门槛 |
|---|---|---|
| S0：证据与依赖 | 现场冻结；逐 rank profile；读写/期限表；统一 §9 计时；至少三次有效基线 | 证据不足不报上界；探针目标开销 ≤1%，噪声遮蔽标不确定 |
| S1：真实块成本 | 从实际采样入口冻结代表块；回放原内核、专用打包、helper 内核、提交；测输入输出传输与进展 | 若可用任务集合的乐观端到端上界 ≤3%，停止相应路线；不靠手估字节/带宽作最终裁决 |
| S2：同步拆分与 shadow | 同步提取纯内核；固定一对远程 shadow；现场小例与实际样本逐字段比对 | 粒子/RNG 不变、统计闭合、任务零重复；拆分成本完整记录 |
| S3：B/C 固定原型 | B 本地延迟与 C 固定一对；原 owner 跳过被替代采样；所有 drain/回退实现 | 真正替代工作、任务按期；不以 helper 忙碌或 post 单项下降作通过 |
| S4：固定多对 | 基于测量处理并列热点，少量粒度/比例候选，冻结参数 | 净关键路径改善，helper 不成为新瓶颈；成本失败则停止动态开发 |
| S5：生产 A/B | A/B/C 有效臂交错至少各三次；同资源、controls、初态；恢复真实 DLB/输出 | 正确性先过；候选对 A 中位改善 >3% 且超出配对散布；C 若不优于更简单的 B 则选 B |
| S6：可选动态 | 只有固定方案有效才加入低频配对/预算更新，与固定方案对照 | 无稳定增量则保留固定方案，不为动态而动态 |

3% 是本轮工程门槛，不是物理极限。至少三次重复不足以自动证明显著性；节点/运行散布更大时配对并增加有信息价值的重复。明确的负成本门可提前结束，注明未做后续正式 A/B。参数调优与最终验证使用独立运行，禁止挑最快一次汇报。

### 10.11 正确性验证矩阵

同一冻结输入回放：原采样与纯内核/远程内核逐 cell、逐物种比较全部返回矩。首版保持 cell 内顺序，目标逐位一致；若不可避免改变归约顺序，事先定义绝对/相对容差及守恒量，解释误差来源，不用总能量一致代替逐字段检查。

端到端覆盖单/多物种与 mixture、空 cell、历史非零累计、内部态、不同 sampleInterval、输出和 reset、DLB 前后、首尾 drain、checkpoint 重启、预算回退、无任务 rank、变长振动态与分块消息。输出无任务污染、没有少样本/重复样本，累计分母和物理时间一致。

固定 ownership/事件的机制实验中，纯诊断卸载不应改变粒子、RNG 或碰撞轨迹。生产 wall-trigger DLB 可能随时序变化，需单独记录其事件差异，并做能量、碰撞、粒子、密度/温度可比性检查；不能混同机制正确性与生产统计正确性。

按 AGENTS 核验本仓库二进制、MPI 来源、实际 24×8 或冻结后的设置、无 -parallel、Total Iterations 与 controls 一致、End main、零 stuck、无 fatal/NaN/abort。性能窗口包含真实输出或另附有输出的生产验证；不能从 500 步无输出直接推广至带输出长跑。

### 10.12 实现位置、配置和交付物

拟修改 `dsmcVolFields.{C,H}`：可回放采样内核、schema、受控跳过本地块与结果提交；宏观场管理接口：支持能力/反馈期限检查；`dsmcCloud.{C,H}`：调度与 drain 边界；`dsmcReplicatedMesh.{C,H}`：合法 progress 钩子及独立任务通道。不复用 move offload 的粒子删除/插入动作。

拟配置 `sampleOffloadMode off|shadow|local|remote`（默认 off）、最大在途字节/块数、固定 pair/块列表与粒度。均为待实现名称，不写入生产 controls 冒充已有功能。move offload 关闭；保持 fastRng、迁移周期、采样频率、生产输出设置不变。首版不开长期后台线程或额外进程。

归档 `results/sample-offload-YYYYMMDD/<stage>/<arm>/<repeat>/`：源码版本/diff、二进制哈希、全部 controls/fieldProperties、网格/checkpoint 身份、命令/环境/节点/绑核、完整 stdout、real/user/sys、per-rank 和任务 CSV、峰值内存、样本 schema、逐字段正确性报告、成本表和 gate。不覆盖 move/post 旧记录，失败日志保留。

交付结论限定到被验证的任务、模型和运行环境：通过则报告端到端净收益及额外内存；未通过则给出是打包、带宽、缺少 helper 时间、关键路径未改善还是正确性依赖导致停止。只有新证据支持才推进 collision/move 或常驻统计服务等更大重构。

### 10.13 S0/S1 实施记录与路线关闭（2026-10-12，已完成）

**S0 完成**（`results/sample-offload-20261012/S0S1_gate.md`）：
- §10.1.1 修正：final profiling 增加 max+argmax 归约（MPI_MAXLOC，
  全员参与、output rank 打印）。**此前引用的 65.14s 是输出 rank
  本地值，全 rank max = 121.18s @r18**；combine/reduce/boundary 的
  argmax 分布在不同 rank——§10.1.2 的"143.27s vs 子项 90.6s"差额
  主要是 rank 混用与未计入内层工作，已解释。
- §10.1.3 落表：boundary 累加的输入在 n+1 move 壁面处理更新（u），
  延后需 38MB 快照；cellReduce 的输入在 n+1 collision 覆写，期限为
  n+1 collision 前。§10.2 r/u/d 依赖表见 gate 报告。
- 基线沿用 Q0 offQ0b1-3（862.1/828.5/862.6，build69c）。

**S1 完成——关闭**：sample 入口探针（sampleOffloadProbe，step 250，
同枚举同同步长对照，56B 记录 §10.5 候选 schema）实测：
**快照提取+打包 28.7ns/粒子 vs 被替代采样累加 14.6ns/粒子（2.0×）**。
§10.9 账本：G_owner = 0.213 − 0.225 − T_submit ≈ **负值**——owner 在
计入任何通信前已净负（采样本身是对同一粒子集的最小单遍累加，快照
必须多写 ~56B/粒子）。非采样子池 per-rank max 18.06s @r23（最轻
rank）≈ gate 2.1%，扣快照成本后 ≈0.5–1%。**乐观端到端上界 <3% →
L（本地延迟）与 C（远程卸载）同源同池，一并关闭；S2–S6 不启动。**

判定为实测：extract/accumulate 比来自同机同枚举对照，传输率来自
同集群 offload_bench 基准（非手估）。适用范围与重启条件见
S0S1_gate.md（采样内核变重或记录格式/带宽量级变化时重测）。

**路线总收尾**：§1–§10 三条卸载/重叠路线（move offload、post 跨步
重叠、采样快照卸载）全部按预登记门槛实测关闭，负结果归档；
`offloadEnable`/`sampleOffloadProbe` 缺省关闭，生产行为不变。

### 10.14 S1 判定修订（2026-10-12，评审重析后路线重新开放）

评审正确指出初判的三处方法学缺陷：①rank 混用（extract 取 max、
accumulate 取输出 rank 本地值）；②计时区内含首次分配与 checksum；
③单步、无分块、记录大小未明示。按"同 rank、同一步配对"重析 v1
24-rank 全量 CSV：**重载 rank（r18，sample max）的 extract 25.2ns/p
< 其 accumulate 41.0ns/p（0.61×）——owner 净 +0.09~0.15s/步**；轻
rank 相反（r0 为 1.99×）。原"owner 净负"是 rank 混用伪影，撤销。

探针修正（v2→v3）：预分配缓冲（首步分配 0.5ms、计时区外）、
checksum 移出计时、记录 64B 明示、8 连续块、多步触发。三次插桩
崩溃的教训入档：ordered 视图有效性标志可能跨越 DLB/迁移路径失效
（v2 在 21/24 rank 读到垃圾指针）、cellOccupancy 路径仍未定因崩溃
（v4）、capPerThread 曾误用加权 nParticles——in-solver 探针稳健化
列为 S2 前置。

**修订后 S1 判定：不关闭（乐观上界 ≈5–15%，重载 rank 净正 +
并列热点多点卸载）→ 进入 S2（同步拆分 + shadow）。** S2/S3 的
实测将消除剩余不确定性（extract 干净口径、传输争用、调度/drain）。

### 10.15 修订版 3（终版）：评审四项补齐后的干净实测与关闭（2026-10-12）

评审四项全部满足（build75d，job 5123631）：①24 rank CSV 同 rank
同步配对；②预分配缓冲（分配 0.14ms 单列）+ checksum 出计时；
③记录 64B 与字段范围明示；④4 代表步（48/100/250/400，跨 DLB）
× 8 固定块，打包/采样/分配分列。

干净口径实测：extract 18.3–26.8 ns/粒子 vs accumulate 13.2–37.2
ns/粒子，**比中位 1.13**；**结构与粒子数负相关——重载（关键路径
候选）rank 比为 1.2–1.4（净负 −0.11~−0.20 s/步），轻 rank 才净正
但不关键**。G_owner < 0 → 乐观端到端上界 ≤ 0 < 3% → **L、C 关闭，
S2–S6 不启动（终版）**。

物理根源：采样是对同一粒子集的最小单遍处理，只读快照必须多写
64B/粒子——提取天然贵 13–40%（秩相关来自 cache 局部性）。修订版 2
的"重载 rank 净正"源于单步离群 accum（41ns/p）与污染 extract；
多步均值下不成立。探针工程记录（6 轮迭代：堆损坏=并行区内 realloc
悬空、cellOccupancy 惰性物化含陈旧悬空指针、List/std::vector 混用
二义性）——**任何卸载实现的派发点必须在 cache build 的枚举点**
（唯一新鲜保证位置），该结论本身是 S2 类方案的重要约束。

修订版 2 的"路线开放"判定撤销；原修订版 1 关闭判定在干净口径下
重新成立且证据更强。


### 10.16 S1 补证与重新判定详细计划（2026-10-13，待实施）

#### 10.16.1 当前状态与本轮目标

保留 §10.13–10.15 及原 gate 报告作为历史记录。本轮只修正成本测量、核验关键路径并重新作出 S1 判定，不直接启动完整 offload，也不把旧结果自动改判为可加速。生产开关继续默认关闭，S2–S6 暂停。

当前源码与本地 `probe_v8` 的复核发现：

- `extractWall` 从缓冲准备前开始，到八块打包与 checksum 全部结束才停止；`blockExtract` 也在 checksum 后记录。注释“checksum 在计时区外”与实际控制流不符。
- CSV 已有 24 rank × 4 步同 rank 配对，ratio 中位 1.1336 可以复现，但不能称为排除 checksum 后的净打包成本。
- r1/r12/r0/r9/r2 的差额 −0.205/−0.196/−0.178/−0.179/−0.112 s 是四步之和；每步均值约 −0.0512/−0.0490/−0.0444/−0.0447/−0.0279 s。r18 每步均值约 +0.0310 s。这些均是旧探针口径，不是生产收益。
- 粒子数多、采样时间长、全步关键 rank 是三个不同概念；不能据粒子数排除 r18 等正差额 rank。
- 当前 CSV 未保存块级 extract 和对应块级 accumulate，无法裁决选择性卸载；全 rank 中位比值不能代替可选任务集合的收益分析。

首先冻结现场 build75d 的真实源码、编译选项和库哈希，与当前源码对照。若远端另有真正移出 checksum 的版本，以匹配源码/二进制/原始日志的证据为准，不凭注释或版本名认定。

本轮回答两个问题：①实际候选块的必要打包成本是否低于被替代采样；②正差额块是否能改善整个任务依赖图的关键路径。只有这两个问题回答后才决定关闭或进入 S2。

#### 10.16.2 D0：原始证据、单位和字段审计

建立独立 `results/sample-offload-audit-YYYYMMDD/`，保留旧 probe_v1/v7/v8、作业日志和报告，不覆盖。编写可复现分析脚本，输入 CSV 必须显式指定 schema/版本，不按文件名猜列义。

输出 `legacy_reanalysis.csv`：rank、step、nParcels、extract_s、accumulate_s、difference_s、ratio。汇总同时标明 sum_over_measured_steps、mean_per_measured_step、median，不再把四步 sum 写成每步值。检查 24×4 唯一键、无缺项/重复、时间非负、粒子数范围合理。

核验 64B 格式实际 `sizeof`、成员 offset 与字段范围，区分记录字节、有效载荷、输入包、输出矩和峰值缓冲。现有 vib[4]、缺失电子态/classification 等必须与实际内核分支比对：若不是语义完整格式，标作部分属性提取微基准，不得作为完整 offload 性能通过证据。正式候选采用完整格式；如保留旧 64B 格式作对照，分别命名并分别计时。

#### 10.16.3 D1：计时边界与缓冲修正

把计时拆成互不混淆的层次：

| 指标 | 覆盖内容 | 不包含内容 |
|---|---|---|
| buffer_prepare_s | 容量规划、分配、首次触页/初始化 | 属性提取、checksum |
| pack_kernel_s | 固定块属性读取、格式写入、必要长度更新 | 分配、校验、文件输出 |
| pack_dispatch_s | 生产候选实际需要的线程启动、同步和打包 | checksum、实验专用验证 |
| checksum_s | 仅校验 | 不并入生产打包成本 |
| submit_s | 结果布局写入、必要合并 | helper 计算和网络等待 |

pack_kernel 用来解释成本，判定净收益采用可部署的 pack_dispatch，不能把所有 OMP/barrier 管理成本都剔除后报告生产收益。一次性分配与复用稳态分别列出；正式端到端仍包括初始化及末尾释放。

实现要求：

1. 缓冲外层和容量在并行区外确定；每线程独占缓冲。根据实际 cell 块的 parcel 计数设容量，禁止使用物理加权粒子数。热循环禁止 realloc；容量不足在计时前扩容并单列成本。
2. 打包结束立即固定 `packEnd`，之后才校验。checksum 必须使用有效数据长度；不校验未初始化的结构体 padding，避免把随机填充字节当正确性证据。
3. checksum 优先在整批测量结束后统一做；若必须逐块做，记录其对下一块缓存的影响并在对照臂匹配。不可仅把时间扣掉就假设没有缓存扰动。
4. 块级记录缓存在内存，所有计时结束后落盘；无逐粒子时钟，无每块 MPI barrier。主线程汇总各线程有效工作和完成时间，明确隐式 barrier 包含在哪个指标中。
5. 保留默认关闭行为；探针启动、触发、doProfile/buildProfile 的有效性明确检查。探针关闭时不能因 probeSteps 配置残留仍执行。

先做短程测试证明边界：日志应能列出 prepare/pack/checksum/total，允许有已说明的固定管理残差；代码审查检查结束时间戳确实位于 checksum 之前，不靠注释判断。

#### 10.16.4 D2：同 rank、同步、同块的配对实验

在采样构建时的有效枚举位置生成稳定块描述，包含 ownerEpoch、cell ID 清单、每 cell parcel 数、物种组成和输入签名。沿用八块仅作起点，块边界在该次配对内保持一致；DLB 后 epoch 与块签名改变必须另行记录，不能只凭 blockId 认定同一空间块。

对每个块测原语义的 accumulate 和候选 extract：两者读取同一粒子状态，线程数、绑核、调度与粒子过滤一致。比较返回的实际处理计数和 cell/物种覆盖范围。不得把整 rank accumulate 除以粒子数再乘块大小，冒充块级实测。

避免双重采样污染：生产累计只执行/提交一次；实验回放写独立 scratch 输出，回放前归零放在计时外并单列。scratch 内核必须先与原内核同输入逐字段比对，不能为回放删减昂贵分支。另测实际生产 accumulate，估计 scratch 布局与缓存差异，不将回放自动视为完全等价。

缓存顺序控制：同输入按 A→E 与 E→A 两种顺序交错回放，其中 A=accumulate、E=extract；记录 warm-up，分别报告两种顺序。不能只在原 accumulate 刚结束、粒子刚热起来时测 extract，亦不能只在 checksum 扫完之后测下一块。若顺序影响足以改变门判定，报告不确定并补代表性生产时序测量，不人为清缓存制造“公平”。

采样点先保留 48/100/250/400，覆盖实际 DLB 前后，并记录事件位置；必要时围绕关键事件增补短窗口。选择低/中/高密度、不同物种/内部态块，避免只报告最有利块。至少三次独立的相同配置测量运行，保留全部样本；相同运行内部回放次数不算独立重复。

CSV 最低列：run/build/rank/node/step/epoch/blockId/order、nCells/nParcels/speciesSummary/inputHash、recordBytes/inputBytes/outputBytes、prepare_s/pack_kernel_s/pack_dispatch_s/accumulate_s/checksum_s/submit_s、threads/schedule、validationStatus。所有时间单位 s，派生 ns/parcel 由脚本计算，nParcels=0 时不计算比值。

#### 10.16.5 D3：关键路径与选择性卸载上界

同时采集全部 24 rank 的代表窗口时序：step、move、原迁移 posting/size/payload/完成、occupancy、collision、采样、post 结束，以及 DLB/输出事件。沿用原合法调用路径；不能通过额外全局 barrier 改造待测时间线。跨 rank 时间校准并报告误差，或只使用本地持续时间与消息因果关系。

分别列出粒子最多、采样最慢、必要工作最多、迁移最晚到达、关键路径贡献最大的 rank；不得互相替代。r18 及其他正差额块必须纳入分析，不能因为粒子少就排除。

先构造不含通信/提交的乐观任务池，逐块取 `max(accumulate − pack_dispatch, 0)`，只用于筛选上界。再加入 helper 输入就绪、资源可用、计算、回传和 owner 提交期限，估计全局最大完成时间。多对任务共享同一 helper 或网络预算时不得重复使用其 slack；并列热点必须一起考虑。冻结旧等待窗口的简单减法标为启发式估计，不能称为严格上界。

即使某 rank 全量打包亏损，也要检查它是否存在正差额子块；只有覆盖候选块后，才允许对选择性卸载作停止判断。不同阶段的收益可能相加或相互重叠，不能用 `max(采样池, 后处理池)` 自动作为联合上界；需要说明依赖和资源冲突。

若连零通信、理想 helper 的端到端乐观改善都达不到 3%，可停止该任务集合。若超过 3%，只表示进入 S2 有依据，不表示已有可部署加速。正差额主要在非关键 rank 时，提供实际 gate 分析证明其不改善总时间。

#### 10.16.6 D4：最低必要传输与提交成本

只有 D3 保留正预算时才补此阶段。用真实候选完整 schema 和真实块大小，测同节点/跨节点的输入传输、结果回传、owner 提交及 MPI 进展；使用与目标作业一致的核数、绑核和 MPI，不套用旧 120–160B 记录基准作为最终证据。

分开报告孤立传输与和正常迁移并发传输，后者才反映争用。结果矩大小实测，不预设“结果很小”。任务提前派发、helper 有空执行、结果在截止前提交；不把 Wait 被放在迁移函数内当作成功隐藏。

本阶段仅固定小规模成本基准，不新增动态配对或完整物理协议。若预算耗尽，停止；若预算仍明显为正，再按 §10.10 S2 实施同步拆分与 shadow。

#### 10.16.7 安全枚举与正确性边界

在已有 cache build 枚举点验证 occupancy 视图生命周期、cell offsets 单调性/范围、实际 parcel 计数和 epoch。禁止复用跨 DLB 的裸粒子指针。未来其他派发点并非理论上禁止，但必须重新建立等价有效性保证，不能称当前位置是唯一可能实现位置。

先短程覆盖至少一次 DLB，再执行完整配置采样。探针不修改 RNG、真实 parcel、累计样本数、boundary/cell 测量清理顺序。off/on 对照核验物理粒子、碰撞、能量、字段和正常结束；计时触发 DLB 的运行记录事件差异，另以固定事件机制实验区分探针对物理的直接影响。

校验失败、容量越界、计数不闭合、NaN 或悬空视图时立即停止性能结论，保留失败证据。不能用“任务结果只做探针”豁免内存安全。OMP 纯计算、MPI 由允许的主线程调用，所有 collective 全员顺序一致。

#### 10.16.8 判定门、交付与停止规则

| 阶段 | 必交付 | 下一步条件 |
|---|---|---|
| D0 | 源码/二进制匹配、旧 CSV 重算、单位与 schema 表 | 数字可复现，不再混 rank/sum/mean |
| D1 | 计时边界源码审查、分项时间、短程正确性 | checksum/分配明确分离，生产必要成本仍计入 |
| D2 | 全 rank 多步块级配对、顺序对照、至少三次独立测量 | 无数据缺项、内核语义正确、扰动已量化 |
| D3 | 所有正差额块与关键路径分析、理想预算 | 乐观改善 >3% 才继续；无法可靠界定则标不确定 |
| D4 | 实际字节/通信/提交成本与争用实验 | 扣除必要成本后仍有余量才进入 S2 |

判定仅三种：①候选集合成本或全局预算明确失败，关闭对应路线；②预算为正，进入 S2，禁止宣称已经加速；③证据不足/噪声跨过门槛，保持暂停并列出缺口。3% 是工程门槛，不是算法极限。D2 的单次探针均值不能替代 S5 正式端到端至少三次 A/B。

避免无限补证：本轮优先完成 D0–D3；只有 D3 留下正预算才做 D4。若成本测量的缓存/顺序效应仍大到无法判断，明确停止投入为工程选择，不包装成收益严格为零。

独立目录保存完整 controls/fieldProperties、网格/checkpoint 身份、源码 diff/二进制哈希、环境与实际 rank/OMP/绑核、全部 stdout、作业号、原始 CSV、分析脚本、schema.md、correctness.md、timing.csv 和 `S1_reaudit_gate.md`。正式基线用同修正二进制、probe off；build69c 旧基线仅作历史参考。遵守 AGENTS 的环境、正确性和独立结果目录要求，不改参考仓库。

本轮完成后在 §10 新增结果节，注明哪些历史数字失效、实测范围与未完成项；同步更新文首状态索引。不得删去失败实验，也不得把尚未执行的 D0–D4 写为已完成。

### 10.17 S1 补证结果与终版判定（2026-10-13，D0–D3 完成）

**D0**：`results/sample-offload-audit-20261013/`（legacy/ 保留全部旧
数据；analyze_legacy.py 显式 schema；legacy_reanalysis.csv 96 行
24×4 零缺项；schema.md——64B = 60B 有效 + 4B pad，覆盖近完整，
缺 per-cell 权重 → v8 标为部分属性提取微基准）。§10.16.1 四点复核
全部确认：extractWall 含 checksum、四步和曾被当每步值、r18 正差额
证实（+0.031s/步）、ratio 1.1336 可复现。

**D1**：探针重构（build76c/77）——五层计时（buffer_prepare 含首触
页 / pack_kernel / checksum 有效 60B / pack_dispatch / accumulate
scratch）；probeOn 门修复（此前 probeSteps 残留致 r1 每步触发 264
次）；外层缓冲区外预构造（v6 堆损坏根因 = 区内 realloc 悬空
bufPtr）。探针位于 build 枚举点（唯一新鲜保证位置，v2–v5 的教训
固化为设计约束）。

**D2**：三次独立运行（r1 每步 264 次、r2 数据误删、r3 完整 96 键
× 8 块）。r3 配对实测（768 块，排除 n≤100）：

| 口径 | 中位 ns/粒子 |
|---|---:|
| pack_kernel（打包本体，含 barrier） | 13.8 |
| accumulate（被替代采样，同块同输入） | 13.7 |
| checksum（独立） | 3.3 |
| 可部署 dispatch 下界（pk+ck） | 17.2 |

**pack/accum 比 = 0.96（中位），顺序效应无（A→E 13.8 vs E→A 14.1）**。
修订版 1 的 1.13×（rank 混用+checksum 未剔+未按块配对）与修订版 2
的 0.61×（单步离群 accum 41ns/p + extract 污染）均被本口径取代。

**D3**：逐块净额（最乐观可部署口径 acc − (pk+ck)，零 MPI/零传输/
零回传/零提交）：**正差额块 40/768，乐观池 = 0.0433s/500 步 ≈
gate 的 0.005% << 3% → 关闭**。最好块 r10 +0.0107s（单块单步）；
中位块净 −3.7ns/p。正差额块的 rank 分布与 Phase C 关键 rank 不重合。
D4 按停止规则跳过。

**终版判定：关闭。** 失效数字：§10.13 的 1.13×/净负 与 §10.14 的
0.61×/净正/进入 S2——均被 D2/D3 块级配对口径取代。仍有效：121.2s
@r18（max 归约）、post 分解、§9 Q0/Q1。重启条件不变（采样内核变重
/记录压缩/带宽量级变化）。工程资产：build 枚举点探针方法（块级配
对 + 五层计时 + 交叉验证）可复用于任何未来候选。

### 10.18 归档清单补全（2026-10-13，第二次评审后）

数据事故与恢复：D2r1/r2 的块级 CSV 因 run 前清理被删且不可恢复；
用 build77 同配置补跑 runA（5127463）与 runB（5127538）并逐次取回
（不清理远端），run3（5127346）行按 jobId 从远端过滤恢复。三次独立
同配置保留样本（96 键×768 块）pk/acc 中位 0.985/0.960/0.964 相互
印证，D3 关闭判定稳健。归档清单（controls/logs/binary_hashes/
environment/correctness/timing.csv 2304 块行）补全于
results/sample-offload-audit-20261013/；数据事故记录于
d2_runs.invalid/（不删除）。详见 S1_reaudit_gate.md 归档清单节。

## 11. 小块配对副本维护成本实验计划（2026-10-19，未实施）

### 11.1 问题、假设与范围

本轮只回答：**不分担任何计算，仅持续维护一个重载 donor 的少量当步粒子输入副本，donor 自身和全体 rank 的整步分别多花多少时间？副本能否在 helper 完成本地 move 时就绪？**

待检验假设 H1：固定一对 rank、预分配小缓冲区、在 move 前发起副本传输，可以把部分传输与原有 move 重叠，并把副本维护的额外成本控制在后续可能利用的负载余量以内。这里没有预设 H1 成立。

本轮硬边界：

- donor 仍完成全部原有 move；helper 仍只执行本地物理工作。禁止执行 extra、抢任务、删除 donor 粒子、结果回传或 owner 修改。
- 副本是只读输入缓存，不加入 Cloud、occupancy、真实粒子统计、碰撞或采样；不消费物理 RNG。
- 只固定一对 donor/helper，不逐步全局寻找 max/min、不引入每步全局调度集合通信。
- 每步从当前有效状态重新生成副本；不把上一步的陈旧粒子状态称为当步可用备份。
- 本轮不改 ParMETIS 权重、不改 move 调度策略、不启用历史 move/post offload，不同时接入 LB4OMP。
- 只完成维护成本审计，不承诺优化加速。即使成本低、传输及时，也不能直接宣布完整 offload 有收益。

Material Passport：Origin Skill = academic-research-suite / experiment-agent；Origin Mode = plan；Origin Date = 2026-10-19；Verification Status = UNVERIFIED（计划未执行）；Version Label = paired_replica_maintenance_v1。

### 11.2 当前源码依据与本轮必须避免的误判

计划以当前源码为准，实施时重新核对符号和调用顺序，不能只按历史行号打补丁：

| 当前位置 | 本轮约束 |
|---|---|
| `dsmcCloud.C::moveAndCollide()` 中 beforeMove 控制、pending 接收、electron 处理及 move 调用 | 快照必须晚于这些当步输入修改，早于候选粒子的本步推进 |
| `src/lagrangian/basic/Cloud/Cloud.C` 的有效 `particles` 枚举及主 move 并行循环 | 优先复用已校验、包含新增粒子的当步枚举；不能在入口盲用旧 ordered list |
| 既有 `offloadDispatch()` 位于外层 move 计时之前 | 仅比较现有 `profileMoveWall_` 会漏掉维护成本，必须增加完整包围计时 |
| `migrateBegin()` 的 size exchange 及后续 payload 通信 | 副本使用独立匹配域；第一版在常规 size exchange 前完成副本 join，避免悬挂请求跨入后续流程 |
| `dsmcParcel::TransferData`、`packTransfer()` | 不能默认它是任意 parcel 的完整可恢复状态；当前固定振动数组容量等限制要显式检查 |

沿用旧 dispatch 的“发送并移除粒子”会改变物理路径，不能用于这个实验。旧选择器的 ordered-list 扫描及回退全 Cloud 扫描，也不能原样复制为新选择器；新副本内必须保证粒子不重复。

第一版的产物是**字段完整、版本明确的 packed 输入副本**。它不在 helper 上创建真实 parcel 对象。因此未测对象重建、任务认领、真正 move、结果合并等成本，后续任何收益估计必须把这些缺项列出。

### 11.3 算例、配对与实验窗口

首测算例沿用 §0：

```text
/publicfs01/fs1-m8/home/m8s000774/users/xiao_chen_xiang/611/dsmcFoamPar/v1706/dlb-new/case/ltz-paper/ocm-moss3d/500wcell/m24o8
```

实施前现场冻结源码差异、二进制 hash、controlDict、checkpoint、网格、MPI/OMP 环境和绑定。目录名不作为实际 rank/thread 数的证据。性能测试使用 `profileSummary true; profileDetail false;`，replicated 模式不加 `-parallel`，二进制和 MPI 来源符合 AGENTS。

配对只由独立基线窗口确定一次：

1. donor 从持续位于 move→migration 到达关键路径的重载 rank 中选取，结合真实 move 耗时和已有等待证据；不能按含同步等待的 full wall 最大值直接选。
2. helper 从稳定较早完成本地 move 的 rank 中选择；记录两者节点、NUMA、CPU/OMP 绑定与 MPI 映射。允许物理场不相邻，不要求是空间邻居。
3. 选定 rank ID 后写入所有组的 manifest；重复实验中不重新挑选“最有利的一对”。若负载排序反转，记录该事实，不静默换对。
4. 优先从同一个已 DLB 的 checkpoint 开始固定窗口；主试验关闭所有组的自动 DLB，或使用完全一致的预定 DLB 时刻。不得让 wall-time trigger 因探针成本产生不同重分区轨迹。这样的结果只对该固定窗口有效。
5. 若没有合适 checkpoint，保留共同预热/初始化过程，成本单独列出，同时保留包含它们的端到端时间。不得为使数据好看而事后截去昂贵步骤。

生产 auto-DLB 下的长期影响是后续验证，不混入第一轮维护成本归因。

### 11.4 副本大小、区域和选择方式

先只测 **1 MiB 实际消息预算**；通过短验证后进行正式重复。若该点有继续测量价值，再条件式扩至 4 MiB，最多 16 MiB。以上是拟定探测点，不是当前已有配置或已验证最优值。

- 预算含消息头和所有记录，使用真实 `sizeof`/序列化长度换算容量，并同时限制为 donor 当步粒子数的 1% 以内；实际容量取两个上限中更小者。
- 从 donor 当前拥有的一个固定紧凑 cell 候选区选取，优先使用已有的远离物理壁面/复杂边界的合法性信息。候选区 manifest 固定 cell ID、种子和选择版本，不根据每次性能结果换区域。
- 第一版复制该候选区内的**有限粒子 batch**，允许在粒子预算处截断。因此它不是整个 cell 的完整副本，也不适用于声称完整 cell 碰撞可执行。move 的输入粒子可单独标识。
- 排除本轮 schema 不支持的 stuck、新生或特殊状态。具体条件以当前 tracker 和 parcel 字段为准；已有 clearance 判据只能作为候选过滤，不能替代边界可执行性证明。
- 候选不足就发送实际数量，必要时发送零记录头；不能扩成全域搜索或悄悄提高上限。记录候选数、选中数、过滤原因、发送字节和 donor 粒子占比。
- 优先在当步有效 `particles` 枚举可用后只读选择，避免另外建立 occupancy、遍历链表或重新排序。若仍需扫描整个 pointer 数组，必须把扫描元素数与时间记账，不能称为零扫描成本。
- 选择的基本实现应清楚且可计量；若采用计数、选择、打包多遍遍历，分别记录。不得以复杂增量索引把新维护成本移出计时口径。
- 不为了使未来 extra 更容易而改变 donor 的原有执行顺序。本轮不会证明这些输入对应的工作在 helper 空闲时仍未执行。

每步完整刷新这一个 batch，缓冲内存可复用，内容不能复用为过期物理状态。静态 mesh 已存在于 replicated 路径不等于所有动态粒子状态已复制；helper 的实际可用几何/局部映射也要列入未来执行前检查。

### 11.5 当步时序与通信协议

```text
所有 rank：原有 beforeMove / pending 接收 / 其他当步输入更新
           原有有效粒子枚举完成，尚未推进这些粒子

donor：    选择 → 只读 pack → Isend 当步副本 ──→ 完整执行原有 move
helper：   预贴 Irecv ───────────────────────→ 完整执行本地 move
其他 rank：                                     原有 move

move 返回、常规 migration size exchange 尚未开始：
  helper：MPI_Test 记录副本是否就绪 → 必要时 Wait → 校验头并存入 shadow buffer
  donor： 完成对应发送请求，记录剩余等待
  所有 rank：原有 migrateBegin → occupancy gap → migrateFinish → coll/post

步末 / DLB 后：旧副本失效；下一步重新取得当前有效输入
```

实现要求：

1. 用独立 communicator（初始化时统一创建一次）或严格不冲突的 tags 匹配副本消息；不并入正常迁移粒子分类、不改变 owner。所有错误路径必须安全处理请求。
2. 固定容量接收缓冲在 helper move 前贴出。优先一个有明确头部的有界消息，发送实际长度；不要“先等 header，move 结束后才贴 payload Irecv”，否则无法审计预传输是否有效。长度和 MPI count 均检查溢出。
3. 消息包含 schema/version、timeIndex、owner epoch、pair ID、block ID、记录数、字节数、状态。epoch 在 ownership 变化后更新，过期或错步消息显式报错。
4. 记录采用当步唯一序号，不传进程指针，不假定当前 parcel 已有跨 rank 永久唯一 ID。每次发送的序号不重复，header 的 count 与有效载荷一致。
5. 粒子字段必须覆盖所声称支持的完整 move 输入。`TransferData` 未覆盖的状态应补充 schema 或显式拒绝；例如振动模态超过现有固定容量时禁止静默截断。
6. send buffer 从 Isend 至完成保持不变；helper buffer 从 receive 完成至验证结束保持不变。预分配和 first-touch 单独计时，稳态结果之外仍计入端到端成本。
7. count=0 仍发送有 epoch 的空记录头，使两端状态机一致。首次初始化、ownership 变化、候选失效均有明确状态，不靠一端自行跳过造成死锁。
8. 本轮所有副本请求在进入普通 migration 前完成；不跨到 coll、DLB 或下一步。这个 join 位于 move→occupancy 的通信入口，新增等待仍可能暴露在关键路径上。
9. 只从既有合法 MPI 调用线程调用 MPI；记录 `MPI_Query_thread`、MPI 版本和 progress 设置。不默认后台进展，不新增通信线程或 per-particle MPI polling。
10. helper 在本地 move 结束时的 `MPI_Test` 只说明此时可观察的完成状态，不给出精确网络到达时间；即使返回完成，也不能证明传输完全免费。

不新增每步 barrier/Allreduce。配对只有一条 donor→helper 数据依赖，不让 helper 的等待反向阻塞 donor 发起消息；两端调用点必须覆盖相同的 iteration 集。

### 11.6 对照组与开关

所有正式对照使用同一个 instrumented binary、同一组公共轻量计时、相同日志策略：

| 组别 | 本地选择/打包 | 副本网络传输 | helper 持有副本 | extra | 目的 |
|---|---|---|---|---|---|
| A0：off | 无 | 无 | 无 | 无 | 新二进制的无副本基线 |
| A1：pack | 有 | 无 | 无 | 无 | donor 选择、pack、内存扰动成本 |
| A2：copy | 与 A1 同规则 | 有 | 有 | 无 | 完整小块维护成本 |

另外用原始冻结 binary 对比 A0，审计空分支和公共计时的侵入性；若差异不可忽略，先修正仪器或将其作为独立成本报告。A0 不应创建副本 communicator、分配 shadow 大缓冲、扫描候选或发零消息。

`A1−A0` 表示本地维护及其连带影响；`A2−A1` 表示加入传输/接收后的增量，**不能严格等同于纯网络时间**，因为缓存、内存带宽和 MPI 进展可能交互。`A2−A0` 才是主要成本结果。

拟定、尚未实现的控制项：`pairedReplicaProbeMode off|pack|copy`、固定 donor/helper ID、cell manifest、消息预算和 validation 开关。默认 off；旧 offload 开关显式关闭。实施时给所有拟定键加输入合法性检查，不把本文示意键当作当前生产配置。

### 11.7 计时定义：donor 与整步分别怎么测

使用单 rank 单调时钟做本地持续时间；所有组共用相同位置的时间戳。不直接相减不同 rank 的原始时间戳，不用未校准的跨节点时钟画精确到达时序。

| 指标 | 定义与用途 |
|---|---|
| `enumerate_s` | 原有当步有效粒子枚举耗时，防止额外准备藏在既有 build 里 |
| `select_s / pack_s / post_send_s` | 候选扫描选择、记录复制、发起发送各自耗时 |
| `move_s` | 原有本地实际 move 区间；可能受副本争用影响 |
| `precomm_s` | 从公共 move 阶段入口至本地 move 返回，包住枚举、全部新增准备和 move |
| `replica_join_s` | move 后副本 Test/Wait、头解析和必要提交；donor/helper 分别报告 |
| `stage_s` | 同一公共入口至副本 join 结束；A0 在对应位置记结束，不是各分项最大值相加 |
| `ready_at_move_end` | helper 首次 Test 的布尔结果，连同剩余 wait 分布报告 |
| `step_s` | 原有完整 evolve 入口至出口，记录所有 rank，不只 donor |
| `migration / occupancy / coll / post` | 沿用既有分项，检查干扰是否转移到常规通信或后续计算 |
| `run_wall` | 求解循环统一口径 wall、各 rank 累计 full 和外部 real；包含启动/分配的端到端另列 |

外层计时必须从新增选择/打包之前开始。不能因为旧 move timer 不含 dispatch，就把新增 pack 藏到“其他”后宣布 donor 不变。

对每次独立 run，先计算窗口内 donor 的 `precomm_s` 和 `stage_s` 均值、p50、p95，再做匹配 run 的 A2−A0 差值，同时报告秒/步和百分比。主要输出：

```text
Δdonor_precomm = mean(precomm_A2, donor) − mean(precomm_A0, donor)
Δdonor_stage   = mean(stage_A2, donor)   − mean(stage_A0, donor)
Δrun_wall     = run_wall_A2 − run_wall_A0
整步平均增量  = Δsolver_loop_wall / measured_steps
相对端到端增量 = run_wall_A2 / run_wall_A0 − 1
```

离线按 iteration 对齐各 rank 的 step 时长并观察最大值/关键 rank 变化，作为诊断；局部时长的逐步 max 不自动等于全局真实步长，也不能代替求解循环 wall。单次消息 wait 下降同样不能代替端到端改进。

逐步记录先缓存在内存，窗口末/运行末输出；不逐步打印、不新增全局统计集合通信。两组公共记录开销一致，新功能必需的维护成本不扣除。校验 hash 的额外代价放在独立 validation run，性能组只保留必要协议校验。

CSV 至少包含 run/build/control ID、rank/role、iteration/epoch、候选/扫描/选中计数、字节数、各阶段持续时间、ready 标志、请求完成状态、DLB/输出/初始化事件。报告异常步而不静默删除；稳态与含事件总量分别展示。

### 11.8 正确性和通信闭环

短验证必须先于正式性能实验：

- 静态检查新路径没有 `addParticle/deleteParticle`、粒子状态写入、RNG 调用、owner/真实 occupancy 修改，也没有对副本执行 move/coll/post。
- 用字段级 hash 校验 donor 快照与 helper 收到的副本，覆盖位置、速度、内能、振动等所有有效字段；不能 hash 未初始化 padding，也不能直接复用缺字段的旧 checksum。
- 检查 count/字节/epoch/唯一序号以及支持状态，空 batch、非满 batch、达到上限和 ownership 变化各有短验证。通信完成前不得释放或改写缓冲。
- 确认副本不进入真实粒子数；donor/cloud 的粒子数、状态修改来源保持原有物理链路。schema 不支持的输入明确失败或按预定义规则跳过并计数，不能静默截断。
- 所有模式正常结束，迭代数、rank/thread 数正确；无 fatal/NaN/MPI abort，stuck=0。粒子数、碰撞、能量、温度、密度与同输入 A0 对比，容差先按基线重复波动登记。
- 在可重复的固定调度小验证中做更强的物理输出一致性检查；生产动态调度若不能保证逐位一致，不把合理的随机轨迹差异直接当错误，也不以此豁免系统偏差。
- A1/A2 结束时两端所有请求完成；候选失效不能留下等待。副本内存有上限，计入 RSS/峰值缓冲，记录初次分配与 first-touch。

本轮“正确”仅说明维护副本没有破坏求解和副本传输一致，不意味着 extra 的唯一执行、边界处理、反应状态恢复或结果回写已经验证。

### 11.9 实施顺序和实验数量

| 阶段 | 具体工作 | 进入下一阶段的条件 |
|---|---|---|
| R0：冻结与选对 | 读取现场输入/当前源码，冻结 binary 和既有改动；基线确定固定 pair、候选区、窗口 | 可复现、无设置歧义；不从当前贴出的旧日志猜 rank ID |
| R1：最小探针 | 独立 shadow context，加入 off/pack/copy 和公共计时，默认 off | off 不扫描/通信；不调用旧删除粒子的 dispatch |
| R2：短验证 | A0/A1/A2，先 1 MiB；独立开启字段校验和少量详细日志 | §11.8 全部通过，未执行 extra |
| R3：正式重复 | 固定 1 MiB、相同输入的 A0/A1/A2 各至少 3 次 | 原始日志、controls、环境、正确性和 CSV 齐全 |
| R4：条件扩展 | 若有必要才测 4/16 MiB，或另测不同节点配对 | 每个新条件重新做至少 3 次匹配 A0/A2；不混入原样本 |
| R5：成本判定 | donor、helper readiness、整步和内存结果联合报告 | 写出可确认的成本/不确定性，明确是否值得下一项机制验证 |

R3 默认沿用 500 步窗口；若现场基线要求不同长度，先冻结再跑所有组。九次正式运行交错顺序建议为 A0/A1/A2、A1/A2/A0、A2/A0/A1，尽量在同一资源分配、相同节点和绑定下顺序执行，不并发争抢节点。

独立 run 才是重复统计单位，500 个 timestep 不是 500 次独立重复。至少给出配对差值、中位数、范围/离散度和每次原始值；三次样本不足以支撑微小差异时，报告未分辨，不能宣布零成本。只有新变化或噪声问题需要时才增加重复。

不预设历史 72 ns/parcel 等值等于当前可卸载计算成本。不在本轮额外引入逐粒子计时来“证明收益”。如果当前可用记录不足以估计候选任务计算量，就只提交维护成本，不编造回本上限。

### 11.10 判断与停止规则

第一轮的成功是**获得可信成本数据**，不是 A2 跑得比 A0 快。A2 没有减少任何物理计算，出现偶发加速必须结合重复噪声及运行时干扰解释。

1. 正确性、epoch、请求或资源边界失败：立即停止性能结论，保留现场和日志；先修问题。
2. donor 的 `precomm` 增量明显，而 join 很短：说明传输等待可能重叠，但选择/pack 或内存争用仍在 donor 路径，不能说维护免费。
3. helper move 结束多数时候未收到数据，且残余 wait 明显：当前预传输没有实现预期就绪时序。先定位接收贴出、MPI 进展、donor 准备或网络成本，不直接进入 extra。
4. 即使 ready 比例很高，也要结合 donor 和整步增量判断；副本可能已就绪，但 donor 已做完对应 batch，或将来的认领/提交会引入额外同步。
5. 若增量与重复波动同量级，结论写“当前分辨率下未确认增量”，同时给出观测区间；不能写“开销为零/完全隐藏”。
6. 若在当前小块上就有显著整步代价，且当前可证实的任务节省上界不能覆盖它，停止该配对/大小/实现的扩展。若没有任务节省上界，只能判维护昂贵，不能据此否定所有复制方案。
7. 若维护成本小且输入及时，本轮只能支持进入“任务是否仍可认领、可执行收益是否覆盖剩余成本”的下一项设计审计；不自动开启 extra 实现。

后续若继续沿用此前 **3% 端到端净收益目标**，预算关系应为：

```text
候选计算可减少的关键路径时间
  > 副本维护新增关键路径成本
    + 尚未测量的认领/执行准备/结果提交成本
    + 0.03 × 基线求解循环 wall
```

各项必须同窗口、同关键路径口径；不能把多 rank 的空闲时间求和当收益池，也不能把孤立 pack/wait 分项直接相加当整步成本。完整 extra 的交互可能改变重叠关系，因此这只是后续预算约束，不是本轮实测加速公式。

不要把“1 MiB 太小、能卸载的计算不足 3%”误判为所有配对复制无效；也不要把“小副本成本低”线性外推到全 donor 复制。停止判定明确写适用范围。

### 11.11 代码落点与归档内容（待实施）

拟定代码落点：

- `dsmcReplicatedMesh.{H,C}`：独立 paired shadow context、缓冲和请求生命周期；不复用会改变真实粒子集合的 offload 执行路径。
- `dsmcCloud.{H,C}`：模式入口、当步协议状态、公共包围计时、move 后 join；确认初始化/异常分支覆盖。
- `Cloud.C`：如必须接入有效 particles 枚举，采用对其他 Cloud 类型默认无操作的窄 hook，保持原调度、粒子顺序和新增粒子处理；不要复制整段 move 循环。
- parcel 序列化：验证支持字段与边界，采用独立版本记录；不顺手改变正常迁移协议和物理 parcel 布局。
- 分析脚本：按 run/pair/iteration 离线汇总，不从打印日志的少量片段推算整步性能。

新建独立结果目录，例如 `results/paired-replica-maintenance-<timestamp>-<build>/`；每个 mode/size/repetition 使用独立子目录，不覆盖 §7–§10 或现场有效结果。至少保存：

```text
plan.md / manifest.json                  # 预登记 pair、区域、大小、窗口和判据
source.diff / source_revision.txt        # 包含工作树差异，不能只记录 HEAD
binary_hashes.txt / environment.txt      # MPI、线程、CPU/NUMA、progress 与绑定
controlDict / launch_command.txt         # 另存必要 case/checkpoint/mesh 身份
solver.stdout / run.log / timing.csv
replica_probe_rank*.csv / correctness.md
summary.csv / cost_gate.md               # 各次原始结果、配对差值和适用范围
```

最终汇总表必须直接回答：1 MiB 实际复制了多少粒子/字节；donor 的 precomm/stage 各增加多少 ms/步；整步和端到端各增加多少；helper 的及时就绪比例及残余 wait；常规 migration/occupancy/post 是否被扰动；内存成本与未计入的未来执行成本。

**本节交付为计划，未修改求解器、未生成性能数据、未开启 extra，也未撤销既有 offload 负结果。下一项工程工作是 R0–R2 的最小副本探针及正确性验证。**

## 11.12 §11 实施结果（2026-10-19，R0–R3 完成，R4 进行中）

归档：`results/paired-replica-maintenance-20261019/`
（预登记 `plan.md` / `manifest.json`；完整表 `r3_formal/tables.md`、
`summary.csv`、`pair.csv`；判定 `cost_gate.md`；R2 证据
`r2_validation/`）。

### 实现（build82）

- `dsmcReplicatedMesh.{H,C}`：独立 shadow context；`off|pack|copy` 三模式；
  固定 donor/helper；冻结 2048-cell 候选区（最大 clearance 种子 + 最近距离，
  manifest 记录 `clearanceBased`）；单条有界消息（80 B 头 + n×128 B 记录，
  tag 5000）；步内唯一序号 `step*1e6+i`；owner epoch = `autoRebalanceCount()`；
  头/序号/hash 校验；空批仍发头；所有请求在常规 migration 前 join。
- `dsmcCloud.{H,C}`：7 个公共计时/入口钩子（step、move 段、begin、move
  begin/end、join、step end），A0 只记公共计时；A0 不建 manifest、不分配、
  不扫描、不通信。
- 选择：对 cloud 链表一次只读遍历（每粒子一次、无重复）；条件 = 非 stuck、
  cell ∈ 区域、非新生、振动模态 ≤ maxVibModes（超出拒绝并计数）、
  clearance² > 4|U|²dt²；超容量截断计数。**未使用 ordered/occupancy 快路径**
  （该快照点无法证明当步新鲜，§10 有陈旧指针事故），故 select 成本含
  全 cloud 扫描——这是本轮被测成本，不是隐藏项。
- 静态检查：区域内 `deleteParcel/addParticle/unpackTransfer/cellOwner_/
  buildCellOccupancy/RNG/集合通信` 零命中；只有 Isend/Irecv/Test/Wait/
  Get_count 与一次性环境查询。

### R2 短验证（m24o8 40 步 + 本地 zb 协议用例）

4 组（off/pack/copy/off 重复）全部 40 步 End main、stuck=0、fatal=0；
copy 组 `nSel==nRecv` 40/40、字段 hash `valOK=40/40`、`valErr=0`、
`nCellOwned=2048`；A0 无 manifest/无分配。本地 2-rank zb 用例覆盖
空批（maxRecords=0，仅头发送）、非满（=1）、满 cap（4096 B→31 条，截断计数）、
强制 DLB ownership 变化（epoch 0→1、区域 2048→116 owned、两端 valErr=0）；
manifest 在 6 次运行中逐字节一致（未被结果反向挑选）。

### R3 正式 500 步（24×8，1 节点，autoDLB off，3 次交错）

| 组 | REAL 均值 [s] | 范围 | donor precomm [s] | select [ms] | donor step [s] |
|---|---:|---|---:|---:|---:|
| A0 off | 1069.66 | 1065.63–1076.59 | 0.373 | 0 | 1.9285 |
| A1 pack | 1069.02 | 1067.31–1070.16 | 0.758 | 391.3 | 1.9272 |
| A2 copy | 1069.79 | 1064.72–1073.95 | 0.762 | 390.7 | 1.9267 |
| B0 冻结 build80 | 1067.34 | n=1 | — | — | — |

- **Δdonor_precomm = +385 ms（A1，+104%）/+389 ms（A2，+104%）**；分解：
  select 99.8%、pack 0.76 ms（8191 条×128 B）、postSend 0.026 ms、
  donor sendWait ≤0.7 ms。选择速率 ≈132 ns/粒子（2.97e6 粒子/步），
  随粒子数线性增长（220 ms@2.11e6 → 519 ms@3.90e6）。
- **helper r23：副本在本地 move 结束时 0/401 步就绪**，残余 wait
  536–542 ms（p95 692–694 ms），join ≈ wait；`nSel==nRecv=8191`、
  `nBytes=1,048,528` 完全一致，`valErr=0`。根因是 donor 的选择在发送之前
  且远长于 helper 的 43 ms move，不是网络。
- **整步/端到端：A2−A0 = +0.13 s（+0.01%）**，配对 −2.64…+3.95 s
  （−0.25%…+0.37%），与 A0 三次重复带宽 1.03% 同量级 → 当前分辨率下
  未确认增量；donor `step_s` −1.8 ms。B0−A0 = −0.22%：instrumentation
  非侵入。
- 干扰：24 rank 的逐 rank `step_s` 只有运行级 −5.5 ms 统一偏移；
  唯一显著逐 rank 变化是 donor 的 precomm；migration/occupancy/coll/post
  运行级最大值未见系统性移动。
- 内存：donor 1,048,528 B + helper 2,096,976 B = 3.0 MiB；一次性 bootstrap
  （clearance Dijkstra + 区域 + first-touch）3.64–3.66 s（仅 donor、第 1 步）。
- **配对事实记录（不换对）**：R0 基线（autoDLB on）中 r19 move 最高；
  本固定窗口（autoDLB off）中 r19 按 move 为 19/24（2.97e6 粒子，
  最重 rank 1.33e7），其 0.8 s precomm 余量吸收了全部维护成本。

### 判定（§11.10）

规则 2（precomm 增量明显、join 短）、规则 3（helper 未就绪、残余 wait 明显）、
规则 5（增量与重复波动同量级，未确认）同时成立。**1 MiB 传输本身便宜
（pack+post+send ≈0.8 ms），成本由选择支配；本轮不进入 extra 实现，
不扩展 4/16 MiB 或多对并发**；结论只否定"当前选择实现 + 本配对 + 1 MiB"
的维护成本，不否定所有复制方案。若未来能把选择降到与区域成正比
（需可证明新鲜的当步枚举），维护成本量级才会改变——这是下一步设计问题，
本轮未测量。

### R4 补充条件：关键路径 donor（作业 5198210，200 步）

事后追加的独立条件（plan.md §7b）：donor=0（全场最重 rank，1.23e7 粒子，
precomm 0.98 s、step 1.80 s 均最高）、helper=23、0→200 步、autoDLB off。
D0（off）×3、D2（copy）×3、D1（pack）×1，同分配顺序执行（m4cm0803）。

| 组 | REAL 均值 [s] | loop wall [s] | donor precomm [s] | select [ms] | donor step [s] |
|---|---:|---:|---:|---:|---:|
| D0 off | 421.94（421.02–423.40） | 365.7 | 0.986 | 0 | 1.806 |
| D2 copy | 643.37（641.42–645.03） | 586.4 | 2.474 | 1539.6 | 3.026 |
| D1 pack | 643.80（n=1） | 588.9 | 2.470 | 1534.6 | 3.043 |

配对差值：**Δprecomm +1482…+1492 ms（+150…+152%）、Δdonor_step
+1216…+1225 ms、ΔREAL +220…+223 s（+52.2…+52.9%）、Δloop +219…+221 s
（+60…+61%）**。D1 与 D2 等价 → 代价 100% 来自选择，与消息无关。
helper 仍 0/200 步就绪，残余 wait 1778–1801 ms；7 次运行 200 步 End main、
stuck=0、valErr=0。

**折算 500 步 ≈ +610 s，而 3% 预算约 30 s → 约为门限的 20 倍。**
按 §11.10 规则 6：停止该配对/大小/实现的扩展，不进入 extra。若未来重启，
须先把选择从 O(全 cloud)（125–132 ns/粒子）降到与候选区成正比
（需可证明新鲜的当步枚举），再重测维护成本与就绪性。

### §11 代码回退（2026-10-19，用户裁定）

按用户指示回退本轮代码：`dsmcReplicatedMesh.{H,C}` 的 §11 成员/实现/
哈希助手、`dsmcCloud.{H,C}` 的 `pairedReplicaEnsureClearance` 与 7 个钩子
全部移除（含为探针加的 `<cstdio>/<vector>/<omp.h>` 包含）。验证：
`grep -rn pairedReplica src/ applications/` = 0；符号/字符串 = 0；
远端重编 build84 的 `.so`/二进制与冻结 build80 **逐字节一致**
（`54ffe1c1…` / `986e530f…`）；同源重编确定性已验证；本地 zb 冒烟在
controlDict 保留 `pairedReplicaProbeMode copy` 时正常 20 步 End main
且不生成任何探针文件（回退版不读这些键）。build82（数据产出二进制）
冻结于 `$D/frozen/build82-paired-replica-20261019/`，本归档全部保留；
详见 `results/paired-replica-maintenance-20261019/revert_record.md`。
