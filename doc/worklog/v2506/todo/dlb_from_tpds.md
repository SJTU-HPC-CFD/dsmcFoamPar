# TPDS 相关文献对 hyStrath_dlb 的启发

> 范围：`paper/literature/relative/TPDS/` 中现有六份 PDF，结合当前 DLB、OMP、迁移和采样工作记录。
> 性质：文献分析与后续决策备忘；本文不新增实现、不宣布新的性能结果，也不因文献提供了相似方法而自动重启 offload。
> 证据分层：**文献事实**来自所列 PDF；**项目现状**来自注明的源码或工作记录；**建议/推论**均为待验证判断。历史实验不等于当前工作树或当前部署二进制的性能。

## 1. 阅读范围与核心判断

这六篇工作最有价值的启发，不是再换一个划分器或增加一种反馈公式，而是重新界定优化目标：**降低完整时间步和完整运行的关键路径，同时计入调度、迁移、数据访问及验证成本。**

它们分别从六个角度提供依据：

| 编号 | 工作 | 对本项目最直接的启发 | 不应作出的推断 |
|---|---|---|---|
| T1 | Watts，A Practical Approach to Dynamic Load Balancing | 将负载估计、触发、任务选择和实际迁移分开；识别多阶段负载失配 | 早期 DSMC 获益大，因此当前继续调权必然获益 |
| T2 | Parallel Particle-to-Grid Interpolation | 复制、同步、归约和局部性必须一起计算；尽量复用已读入的数据 | 全复制一定快，或者稀疏化一定快 |
| T3 | LB4OMP | 用线程级调度吸收细粒度波动，调度粒度必须计入开销 | 动态调度或更复杂的自适应算法一定胜过 static |
| T4 | VPIC 2.0 | 数据布局和并发更新机制应匹配具体内核与硬件 | Kokkos/SoA 能直接解决本项目的所有瓶颈 |
| T5 | Replication-Based Load Balancing | 调度信息的时效性和调度决策本身的延迟也是成本 | 任务副本机制等价于 replicated mesh，或复制 DSMC 状态即可安全加速 |
| T6 | SunwayLB | 分层局部性、合法的内核融合与通信重叠应服务于实际依赖链 | LBM 的融合和通信隐藏可以原样移植到 DSMC |

本文页码均为 **PDF 从 1 开始的物理页码**，不是页面上印刷的页码。

版本须区分：T1 本地文件是 **1995 年学位论文**，不是文件名前缀所示的 1998 年 TPDS 期刊终版；T3、T4 是 2021 年作者预印本，对应目录中记录的 2022 年期刊论文。T2 带仓储封面，页码与期刊排版不同。T5、T6 已有全文，目录 README 中“未能下载”的两项状态已经过时。本文引用实际 PDF 内容，不将 README 的推荐意见视为研究证据。

## 2. T1：A Practical Approach to Dynamic Load Balancing

### 2.1 文献做了什么

Watts 将 DLB 拆成负载评估、判断是否值得重平衡、计算转移量、选择任务、实际迁移等环节。解析估计可以响应工作量变化，但机器、缓存等因素会使解析复杂度偏离实测成本；实测负载也有测量开销和历史滞后问题。参见 PDF 第 11–14 页。

任务选择不仅看负载，还要考虑通信局部性、任务粒度及状态迁移的复杂性。其实现还区分轻量任务标记的调度和实际任务状态搬运：规划阶段移动标记，最终从原位置向最终目标搬运实际数据，避免每轮规划都搬运大状态。参见第 20–23、37 页。

本地论文包含 DSMC 应用实验，也用 PIC 的 particle push / field solve 说明：两个阶段的负载分布不同，只均衡它们的总和，并不等于均衡每个阶段；结论提出将标量负载推广为向量的研究方向。参见第 39–45、53–54 页。文中将其特定 DSMC 应用描述为单阶段，不应据此将本项目的 move、迁移、occupancy、coll、post 视为一个无内部依赖的任务。

### 2.2 对本项目的启发

**第一，区分“划分平衡”与“执行平衡”。** `N`、`N²`、候选数或 cell 数只是成本代理。ParMETIS 给定权重上的均衡，不等于实际 move、build 和 post 同时均衡。此文能够解释为什么需要实测，而不能替代本项目的阶段计时和因果实验。

**第二，DLB 目标应包含回本时间。** 设下一次明显负载变化前还有 H 步，重平衡预计每步减少关键路径 ΔT，则本项目可采用以下决策框架：

```text
预计净收益 = Σ[t=1..H] ΔT_step(t) − C_DLB增量
C_DLB增量 = 测量与规划 + owner/halo重建 + 迁移 + 额外恢复成本
```

这是本文的项目化推论，不是该论文的原公式。各项必须使用互不重叠的计时边界；若迁移计时已经包含解包和重建，就不能再相加。正常每步通信的变化应进入 ΔT_step，不能只计 DLB 当次的字节数。

**第三，可以借鉴“先规划、后一次搬运”，但不要增加实际搬运轮次。** 若以后评估事件级 cell 调整，先在 owner map 和轻量统计上求候选，确定最终 owner，再复用已有迁移路径提交。连续区域、界面增长、粒子状态及附属 cell 状态均应进入候选成本。

### 2.3 本项目已经做过什么

- [dlb_further_opt.md](dlb_further_opt.md) §45 已完成 per-cell 成本插桩、预测验证、checkpoint 分叉干预和 weighted 集成，不能将“用实测成本替代粒子数”当作尚未尝试的新点。
- §45.16 的单次干预记录支持特定窗口下成本具有可迁移性；不代表持续运行收益已经成立。
- §45.17 的 weighted 组比生产组慢约 19.2%，但两组同时存在 feedback 开关差异，不能把全部退化唯一归因于某一个权重项。
- 双约束 `ncon=2` 已有负结果记录。论文的“向量负载”启发不能直接等同于“重新开启 ncon=2 就会解决问题”。

### 2.4 值得保留的方向及边界

优先保留 **事件级候选评价和净收益核算**，而不是继续无边界扫权重。只有现有阶段日志显示足够大的、持续的关键路径差额，才值得用已有 checkpoint 干预入口补一次针对性的因果试验。

T1 也是重要的相关工作：本项目不能主张首次把 DLB 用于 DSMC。若论文正式引用 1998 年期刊版本，应核对该版本正文，不能把本地学位论文中的页码、实验或措辞直接归给期刊终版。

## 3. T2：Optimization of Parallel Particle-to-Grid Interpolation on Leading Multicore Platforms

### 3.1 文献做了什么

该文研究粒子向网格累加时的并发更新，比较同步、部分复制、动态复制和全复制等方案。复制可以减少锁竞争，但会增加内存和后续归约；动态复制适应非均匀分布，却引入间接寻址和稀疏归约。参见 PDF 第 14–16 页。

文中结合粒子排序、数据布局、NUMA 分配和循环融合优化。GTC 的两个粒子遍历——定位目标网格与累加贡献——被融合，以减少重复读取粒子数据。参见第 18–19 页。实验讨论表明，不同复制策略的优势依赖问题规模、粒子密度和机器，归约本身可能成为瓶颈。参见第 21–25 页。

### 3.2 对本项目的启发

**第一，replicated mesh 不是免费的并行抽象。** 需要分别核算只读几何、可变 cell 字段、线程私有累加、归约缓冲区以及粒子对象，不能把所有“复制”混成一类。线程私有数据若按全网格分配，其占用和清理成本可能随线程数增加；但是否值得改成稀疏结构必须实测。

**第二，post 的优化机会更可能来自少读少写，而不是把同样的数据打包给另一 rank。** 如果计算只是读取粒子属性并累计少量矩，远程打包本身也要访问这些属性。应先问：已有 cache 是否能被更多消费者复用、同一 cell 的相同统计量是否被重复读取或派生。

**第三，粒子数平衡之外还需要观察数据 footprint。** 两个 rank 的粒子数相近，涉及的 cell 数、字段数、活跃类型和访问顺序仍可能不同。cell 数可以是 footprint 的代理，但“cell 更多”并不证明“cell 更小”，也不自动证明每粒子 tracking 次数更高。

### 3.3 本项目已经做过什么

- [dlb_further_opt.md](dlb_further_opt.md) §8 已有 shared sampling cache、容量保留、touched 清理及多项 OMP 优化，这些不能再次列为新增收益。
- §8 后续审计已提出 **post-entry fusion**，并因跨 field entry 的语义及架构改动而缓行；因此融合是保留候选，不是本文新发现。
- §46.5 的 occupancy reduce 稀疏化/并行化实验出现同步和争用负收益，相关重构已经回退。论文的动态复制并不能推翻这个本项目证据。

### 3.4 可迁移方案与约束

若以后确认多个兼容 field entry 的重复读取仍占据足够关键路径，可先评估 **同一 cell 块内复用采样 cache，批量派生兼容输出**。比较总内存访问量与总时间，不只比较循环次数。

必须逐项保持 `typeIds`、采样开关、累计窗口、`resetAtOutput`、输出白名单、空 cell 清理及边界场语义。不能为了融合让不同时间窗口的量共用一个累计器。

PIC 的网格散射累加与 DSMC 的 cell 内碰撞并非同一依赖结构。此文支持复制/归约/局部性的分析方法，不支持直接移植其网格更新算法。

## 4. T3：LB4OMP: A Dynamic Load Balancing Library for Multithreaded Applications

### 4.1 文献做了什么

LB4OMP 基于 LLVM OpenMP runtime 实现多种动态和自适应循环调度策略。不同方法通过改变 chunk 大小和分配方式，平衡线程执行差异与领取任务的开销；自适应方法利用运行中的时间信息调整分配。参见 PDF 第 1–3、6–10 页。

一个直接相关的细节是 mAF：相比只利用迭代执行时间的 AF，它还考虑调度开销。其含义不是越细越好，而是需要共同估计工作量、分配开销和剩余不均衡。参见第 10 页。

### 4.2 对本项目的启发

**MPI DLB 和 OMP 调度可以承担不同时间尺度的任务。** MPI owner 调整需要搬运状态，适合处理持续的空间失衡；同一 rank 内的线程共享地址空间，更适合吸收较细的循环工作量差异。该分层是本文对项目的设计推论，不表示现有混合配置已经达到最优。

**“给慢线程少分一点”比“按 rank 时间整体放大 cell 权重”更接近局部可观测的控制。** 在线程循环中可以直接观察某批任务的执行和领取成本；rank 级时间则混有内存、等待、迁移、阶段构成等因素。两者不能直接互相类比，更不能据此证明 PID 调权必然有效。

**对连续内存循环，chunk 的局部性成本值得单独检验。** `static`、`guided`、`dynamic` 的差异不仅是尾部负载，还包括派发次数、连续访问、线程间共享和 NUMA 行为。

### 4.3 当前源码与已有结果

当前 [dsmcVolFields.C](../../../../src/lagrangian/dsmc/macroscopicProperties/derived/combined/dsmcVolFields/dsmcVolFields.C) 的可配 combine/reduction 路径调用 `omp_set_schedule(fSched, 1)` 后使用 `schedule(runtime)`，支持 static/guided/dynamic，默认 guided。cache 重建与部分专用路径仍有 static 循环，不能宣称全部采样路径已经动态调度。

[dlb_further_opt.md](dlb_further_opt.md) §47.5 的 100 步实验中，guided 均值比 static 约低 2%，但节点未配对，差异也低于该项目采用的 3% 工程门槛。因此它是正向迹象，不是确定性能结论。

### 4.4 可迁移方案与约束

若继续线程调度工作，首先利用已有控制项完成同节点配对；确有足够尾部差异时，再增加 **有限的 chunk 对照**，而不是接入整套调度库或同时改变 MPI 划分。

特别注意：当前 `static,1` 是循环分配单个迭代，并不等价于不指定 chunk 的连续 static 分块；guided 中的 1 表示其最小块参数，不能解释为始终每次领取一个 cell。后续比较应把实际语义写清楚。

### 4.5 LB4OMP 接入 move 模块的实测结果（2026-10-19）

按本文 T3 的可迁移方案执行：LB4OMP v1.0（f136ada8…，icx 2022.0 构建，
libomp.so + libiomp5 别名，LD_LIBRARY_PATH 优先替换，禁止混载）接入
`Cloud<dsmcParcel>::move` 的两处 OMP 路径。`openmpMoveSchedule` 直接
接受技术名（faca/fac2/fac2a/bold/awf_b/c/d/e/af → 扩展枚举），
`dsmcCloud` 白名单同步扩展（fsc/tap/fac/wf/af_a 需 KMP_PROFILE_DATA，
不入白名单）；一次性生效校验打印 set kind 与 runtime 回报（v1.0
get_schedule 回报 +1，set 侧正确性由 profiling-依赖技术判别）。

机制实验（100 步、关 DLB、固定 METIS、24×8，A/B/C 同节点 m4cl0306）：

| 臂 | total_loop | move max |
|---|---:|---:|
| A Intel+dynamic,8 | 169.84 | 92.65 |
| B LB4OMP+dynamic,8 | 176.55（runtime +3.95%） | 93.34 |
| C LB4OMP+fac2 | **164.29（vs A −3.27%，vs B −6.94%）** | **82.12（−11.4%）** |
| D awf_b / E af / F awf_c（跨节点） | 163.57 / 167.26 / 168.12 | 82.12 / 81.56 / 86.75 |

生产 500 步（真实 DLB）九跑同族配对：m4cl 上 awf_b move −8.1%、
total −3.5%（n=1）；m4cm 上 fac2 move 中位 −9.7%、total −2.2%。
全部 End main、stuck=0、E 带内（8049.9–8053.6）。

结论：**技术收益真实（move −8~11%），但 LB4OMP runtime 对标准
dynamic 有 +4% 代价，必须与技术收益合并记账**；fac2/awf_b 净正，
单独替换 runtime 为负。严格生产结论需固定节点 3+3 配对补测。
归档：`results/lb4omp-move-20261019/`（README、九个臂的
controlDict/slurm、build79 累计 diff）。

**回退（2026-10-19，用户裁定）**：端到端幅度在噪声带内（同配置同族
散布 0.2–2.6%、move max 同族达 5.3%，move 增益仅 ~53% 传导到
total_loop），不采纳：Cloud.C/dsmcCloud.C 的 LB4OMP hunk 已外科式
移除（保留其他未提交工作），build80 重编部署（.so 54ffe1c1…）；
九臂配置恢复 dynamic 并移除 runtime 置换（日志保留）；回退版对
fac2 恢复打印 Unknown→static。LB4OMP runtime 构建与实验归档保留，
重启条件见归档 README。

可测试“连续 cell 块 + 已知成本估计”的调度，但只能在已有信息便宜、线程尾部确实限制时间时继续。调度均匀而内存带宽已经饱和时，加复杂策略可能无益。

LB4OMP 使用的 runtime 与本项目 oneAPI/OpenFOAM 环境不同，不能假定直接替换即可兼容；本轮不建议为此更换 OpenMP runtime。论文没有证明某一种策略在本项目最好。

## 5. T4：VPIC 2.0: Next Generation Particle-in-Cell Simulations

### 5.1 文献做了什么

VPIC 2.0 将粒子与场结构映射到 Kokkos 的数据和执行抽象，并讨论 AoS/SoA、粒子排序以及 CPU/GPU 不同的更新方式。数据布局和访问方式随硬件、内核而变化，不是统一采用一个布局就能获得最优性能。参见 PDF 第 4–6 页。

文中使用 ScatterView 处理并发累加：其 CPU 和 GPU 路径采用不同的复制/原子更新策略；针对 GPU 还调整粒子排序和团队归约等实现。参见第 6 页。后续性能研究覆盖多种平台，参见第 7–10 页。

### 5.2 对本项目的启发

**第一，区分逻辑分区和物理存储。** cell owner 决定 MPI 归属，不能保证本地粒子对象在内存中连续；按 cell 排列的指针也不等价于粒子属性本体连续。DLB 迁移后的存储顺序和分配行为值得作为局部性因素观察。

**第二，move、collision、sampling 可能偏好不同布局。** move 需要粒子位置、速度、拓扑和边界状态，sampling 可能只读一部分属性。仅因为采样适合紧凑属性数组，就整体改造粒子类，成本和风险可能大于收益。

**第三，迁移格式与计算布局可以分别优化。** 网络连续缓冲区解决传输聚合，不自动解决解包后的对象分配和局部性。端到端评估应覆盖 pack、buffer 准备、传输、解包/插入、occupancy 更新及迁移后的实际计算，而不是只看 MPI payload 时间。

### 5.3 与现有工作的关系

本项目已进行了迁移打包、通信和重建方面的多轮优化。文献提供的是进一步检查 **数据搬运次数、布局和本地消费者** 的角度，不能把它转述成“当前迁移仍可获得 VPIC 同量级加速”。

对 post/offload 而言，需要先确认已有 sampling cache 能否直接复用。为远程卸载新建一份 SoA snapshot，本身可能增加完整粒子扫描；VPIC 的布局论据不能将该成本消去。

### 5.4 可保留的方向及边界

若现有 profile 指向本地访存，优先评估小范围、可复用的属性视图或块内重排，并将视图构建和失效成本完整计入。跨 move、DLB、粒子新增/删除后的有效期必须明确。

本轮不建议全仓 Kokkos 化、全局 AoS→SoA 重写或 GPU 移植。这些是独立项目，不能作为当前 DLB 收尾所必需的工作。VPIC 为 PIC 电磁粒子程序，其动力学、数据结构和精度选择不能直接充当 DSMC 正确性依据。

## 6. T5：Replication-Based Load Balancing

### 6.1 文献做了什么

该文面向服务器任务队列，将一个任务的副本提交到多个服务器；某副本到达队首并开始处理时，通知其他服务器删除其副本。研究关注队列等待、任务长度分布以及取消信号延迟。参见 PDF 第 1–3、6、9–13 页。

论文希望减少任务到达时为了决策而查询负载的开销。这不等于系统没有通信：副本提交、取消信号和延迟造成的冗余处理仍须考虑。

### 6.2 对本项目的启发

**第一，负载信息会过期。** DLB 观测窗口、分区计算和实际迁移之间有延迟；“上一个窗口最闲”的 rank 不保证提交任务时仍然最闲。此前 rank 反馈或趋势预测的有效性要看时间尺度，不能由一次重/轻排序直接推导稳定收敛。

**第二，调度决策应尽量便宜。** 若每次派发都增加全局查询、预测和协商，控制面可能抵消计算收益。已有历史统计和粗粒度决策值得优先考虑，但必须同时报告预测误差，不能因省去查询而假设状态准确。

**第三，replication 有三种不同含义，论文中必须明确。**

| 机制 | 复制的对象 | 本项目的关系 |
|---|---|---|
| replicated mesh | 网格几何/拓扑等数据；可变状态仍需 ownership 规则 | 本项目架构 |
| 线程私有累加副本 | 局部累计量，最后归约 | 与 T2/T4 的并行内核相关 |
| 任务副本 | 同一请求的多个排队或执行候选 | T5 的服务器机制，不是本项目现有算法 |

### 6.3 为什么不据此重启 offload

DSMC move、碰撞和采样具有粒子状态、随机数、累计量及提交次序。重复执行并选择一个结果，需要唯一提交、取消、状态一致性和重复统计防护；对于有副作用的任务，取消队列副本并不能自动撤销已经发生的修改。

[dlb_offload.md](dlb_offload.md) 已有任务切分、打包、通信预算及补证记录。本项目应保留其工程收尾决定；T5 仅提供理解调度延迟的框架，不足以构成重启依据。

本文也不把 offload 日志中某个探针净额直接当作所有方案的严格上界。若以后有新硬件、新内核或可复用输入视图，应重新核对真实采样语义、必要成本、采样步数及关键路径；这属于触发条件变化后的新决策，不是当前任务的新增实验。

## 7. T6：SunwayLB

### 7.1 文献做了什么

该文围绕 LBM 在 Sunway 等异构系统上的执行，设计 MPI、核组和计算核层级的数据划分，结合局部存储、相邻核数据共享和连续访问减少数据搬运。参见 PDF 第 5–7 页及图 5。

其优化还包括内核融合，以及内部区域计算与 halo exchange 的流水重叠：计算不依赖尚未完成的 halo 数据的内部区域，交换完成后处理相应区域。参见第 7–8 页及图 6、图 8。这些策略依赖该 LBM 数据布局、邻域关系和异构执行资源。

### 7.2 对本项目的启发

**第一，“把 wait 放进通信区域”不是隐藏成本的充分条件。** 真正需要的是：输入已就绪、执行资源可用、通信能取得进展，并且结果在消费者的截止时间前返回。额外任务与主路径若争用带宽、核或网络，原等待窗口也可能随之变化。

**第二，区分既有通信的重叠与为任务新增通信。** SunwayLB 的内部区域工作与既有 halo 交换具有明确依赖关系；跨 rank offload 额外产生输入发送、结果回传和提交，不能仅因也用了非阻塞调用就认为两者等价。

**第三，融合的收益来自减少中间读写和启动成本，但必须保持依赖。** 本项目更适合先评估同一 rank 内兼容 post 派生的局部复用；不能直接融合 move 与 collision，跨过粒子归属完成和 occupancy 有效性要求。

### 7.3 本项目可借鉴的具体方式

对已有迁移 overlap，用时间线区分“可独立工作”“数据就绪”“MPI posting/progress”“最后完成”和“消费者开始”。证明重叠应看总步时或关键路径缩短，而不是某个 `wait` 单项下降。

对本地 post 融合，沿用 T2 的兼容 entry 检查，先找同一数据块的重复读取。若主瓶颈已经是一次必要的内存扫描，增加融合层可能没有足够空间。

### 7.4 适用边界

LBM 的固定离散分布函数更新不是 DSMC 的随机配对碰撞；论文中的 collision 融合/隐藏不能解释为本项目 coll 也可被免费隐藏。Sunway 的显式局部存储和核间通信特征，也不能直接转化为当前 CPU 集群的预期加速比。

## 8. 综合：如何改变当前优化判断

### 8.1 将多阶段现象转为可检验的关键路径问题

设 w[r,s] 是 rank r 在阶段 s 的必要计算时间。在所有 rank 严格按阶段同步、且暂不计通信等其他成本的理想模型中：

```text
必要计算完成时间 = Σ_s max_r w[r,s]
仅看每个rank总工作量 = max_r Σ_s w[r,s]
前者不小于后者。
```

这是用于说明阶段失配的模型，不是当前求解器精确时间公式。当前异步迁移、OMP 和通信进展必须按真实依赖关系分析，不能把各阶段累计最大值直接相加后当作完整运行时间。

因此，粒子数、work、wall、wait 需要分别回答不同问题：

- 粒子数均衡：说明某种数据量均衡。
- work 均衡：依赖 work 的实际计时范围，不一定覆盖所有必要路径。
- wall 接近：可能只是 rank 等待同一个完成条件，不证明计算已均衡。
- wait 较大：可能有可利用空隙，也可能只是上游依赖或资源瓶颈的表现。

碰撞候选数与 work 相关，不能证明全部失衡由碰撞导致；末步粒子数也不能直接用于归一化整段 500 步累计 move 时间。文献启发必须建立在这些口径正确的基础上。

### 8.2 目前的工程优先级

| 优先级 | 工作 | 文献依据 | 当前状态与继续条件 |
|---|---|---|---|
| P0 | 对齐阶段口径、已有日志与源码；分解真正限制步时的部分 | T1、T6 | 先用已有记录；无明显预算就收尾，不为诊断无限加实验 |
| P1 | 已有 OMP 调度的同节点配对；有尾部差额再评估有限 chunk 选择 | T3 | §47 已有实现；约 2% 迹象需排除节点混杂，不另起大规模算法搜索 |
| P2 | 兼容 post entry 的数据复用/融合预算 | T2、T4、T6 | 已登记缓行；先确认重复访存仍在关键路径，再决定是否独立立项 |
| 条件候选 | 基于实测成本的事件级轻量规划、一次迁移 | T1 | 复用 §45 干预入口；必须计入持续收益、反馈交互和完整迁移成本 |
| 保持停止/延期 | occupancy reduce 稀疏化、持续静态 weighted 替换、远程 offload、runtime/全局布局重写 | 项目结果及 T2–T6 的适用边界 | 不因文献相似性推翻已有门控；需新的、明确的触发证据 |

这是研究优先级，不是本轮承诺执行的实验清单。当前请求仅落地本文。

### 8.3 若未来继续，只做有明确判别力的实验

1. 冻结源码、二进制、网格/checkpoint、controls、MPI/OMP 数和绑核，使用独立结果目录保存完整日志。
2. 一次改变一个因素；调度实验先固定 owner/DLB 事件来解释机制，再用生产 DLB 验证整体效果。两类结果分开报告。
3. 至少三次同节点或配对的 A/B，记录个体值和离散程度，不能将一次较快或不同节点的均值差视为确定加速。
4. 首先通过 AGENTS 正确性要求，并对采样优化额外核对逐字段/逐 cell、累计窗口和输出时序。
5. 同时报告外部 real、full evolve、相关阶段、正常通信和 DLB 事件成本；不能用某阶段降幅替代总运行收益。
6. 若沿用 3% 门槛，应明确它是本项目的工程投入门槛，不是文献定理，也不是所有 offload 的理论极限。

## 9. 对论文组织和贡献表述的启发

相关工作应按问题组织，而不是仅按“同为粒子程序”罗列引用：

- **DLB 的成本和阶段模型**：T1；对照本项目非均匀 cell/粒子成本、反馈与迁移回本问题。
- **线程内负载与局部性**：T2、T3、T4；对照 OMP 调度、复制/归约、采样 cache 和存储访问。
- **异构 CFD 的依赖与通信重叠**：T6；对照本项目合法 overlap 的边界，不比较不可比的绝对速度。
- **任务复制与状态所有权的区别**：仅在讨论该概念时引 T5，解释 replicated mesh 并非冗余执行。

本项目更值得论证的是：在实际非均匀 DSMC 工作负载下，如何使 owner 划分、线程执行、粒子迁移和采样消费协同，并用正确性及受控实验说明哪些优化有效、何时失效。是否构成论文创新还需结合完整实现、可复现实验及更广的相关工作审查；这六篇文献不能单独证明新颖性或投稿适配性。

负结果可用于界定方法边界，但只写到证据支持的范围：weighted 生产配置组合未获益、稀疏 reduce 在已测条件下退化、当前 offload 投入停止。不能扩大为“实测权重没有价值”“动态调度一定有效”或“offload 理论上不可能获益”。

## 10. 来源索引

下列 DOI/期刊对应关系沿用本地目录记录；本文的方法结论以实际阅读的 PDF 为依据。正式论文参考文献提交前仍应核对出版终版及完整书目信息。

- **T1** Jerrell Watts. *A Practical Approach to Dynamic Load Balancing*. Caltech 硕士论文，1995。[本地 PDF](../../../../paper/literature/relative/TPDS/A-TPDS-1998-watts-thesis-practical-approach-dynamic-load-balancing.pdf)。重点：第 11–14、20–23、37、39–45、53–54 页。对应期刊记录为 Watts 与 Taylor，TPDS 1998，DOI `10.1109/71.674316`；本文没有把学位论文页码作为期刊页码。
- **T2** K. Madduri 等. *Optimization of Parallel Particle-to-Grid Interpolation on Leading Multicore Platforms*. TPDS 2012，DOI `10.1109/TPDS.2012.28`。[本地 PDF](../../../../paper/literature/relative/TPDS/A-TPDS-2012-parallel-particle-to-grid-interpolation.pdf)。重点：第 14–19、21–25 页。
- **T3** Jonas H. Müller Korndörfer、Ahmed Eleliemy、Ali Mohammed、Florina M. Ciorba. *LB4OMP: A Dynamic Load Balancing Library for Multithreaded Applications*. 本地为 arXiv 2021 预印本；期刊 TPDS 33(4):830–841，2022，正确 DOI `10.1109/TPDS.2021.3107775`（2026-10-19 依据官方仓库和 Crossref 更正原目录错误 DOI）。[本地 PDF](../../../../paper/literature/relative/TPDS/A-TPDS-2022-LB4OMP-dynamic-load-balancing-library.pdf)。重点：第 1–3、6–12 页。
- **T4** Robert Bird 等. *VPIC 2.0: Next Generation Particle-in-Cell Simulations*. 本地为 arXiv 2021 预印本；目录记录期刊 TPDS 2022，DOI `10.1109/TPDS.2021.3084795`。[本地 PDF](../../../../paper/literature/relative/TPDS/A-TPDS-2022-VPIC2.0-particle-in-cell.pdf)。重点：第 4–10 页。
- **T5** Amir Nahir、Ariel Orda、Danny Raz. *Replication-Based Load Balancing*. TPDS 27(2)，2016，DOI `10.1109/TPDS.2015.2400456`。[本地 PDF](../../../../paper/literature/relative/TPDS/Replication-Based_Load_Balancing.pdf)。重点：第 1–3、6、9–13 页。
- **T6** Zhao Liu 等. *SunwayLB: Enabling Extreme-Scale Lattice Boltzmann Method Based Computing Fluid Dynamics Simulations on Advanced Heterogeneous Supercomputers*. TPDS 35(2)，2024，DOI `10.1109/TPDS.2023.3343706`。[本地 PDF](../../../../paper/literature/relative/TPDS/SunwayLB_Enabling_Extreme-Scale_Lattice_Boltzmann_Method_Based_Computing_Fluid_Dynamics_Simulations_on_Advanced_Heterogeneous_Supercomputers.pdf)。重点：第 5–8 页。

项目对应材料：[dlb_further_opt.md](dlb_further_opt.md) §8、§45–47；[dlb_offload.md](dlb_offload.md) §9–10；当前 `dsmcVolFields.C` 的采样调度路径。本文只复核相关局部源码和记录，不将历史 build 编号表述为当前生产部署版本。

## 11. P2 复核：重复访存是否仍在关键路径（2026-10-19）

### 11.1 结论与适用配置

**重复逻辑访问仍存在，但现有证据不足以确认它仍是值得架构重构的关键路径瓶颈。必须分开两个配置：**

| 配置 | 核对结果 | P2 判定 |
|---|---|---|
| 500wcell/m24o8 最近 offload 审计配置 | 只有一个 mixture entry；没有跨 field entry 的重复遍历。单场 combine→reduce 仍有写后再读 | 跨 entry 融合不适用；单场融合优先级低 |
| 当前仓库 orion105km 与 results/1200wcell | 五个 species entry 加 mixture，共六个 entry；各自执行 combine、reduce、boundary | 重复访问已确认；当前六场配置的关键路径收益未证实，保留条件候选 |

本节是当前源码和已有完整日志的静态/离线复核，没有编译、提交集群作业或运行新的求解器实验。不能将单场结果扩展为六场收益上界，也不能将旧六场估计直接用于当前 m24o8。

### 11.2 调用链与重复访问

调用链：`dsmcCloud::evolve()` → `evolve_fields()` → `dsmcFieldProperties::calculateFields()` 中逐 entry 调用 `calculateField()`。当前 `dsmcCloud.C:3185–3202,3808–3848` 确认它们在同一 rank 中按序执行；这只说明工作在执行路径上，不等于其决定全局完成时刻。

下表行号对应本次保存哈希的 [dsmcVolFields.C](../../../../src/lagrangian/dsmc/macroscopicProperties/derived/combined/dsmcVolFields/dsmcVolFields.C)。

| 位置 | 源码事实 | 可复用部分与必要工作 |
|---|---|---|
| shared cache，718、1089、4164 行附近 | 同一 cloud/time、网格/类型数和能力满足时，built 缓存直接复用 | 六场不等于六遍粒子采样；能力升级或不同采样需求可能重建，需要按配置核对 |
| calculateField 入口，4009–4037 | 每 entry 检查 boundary/owned 版本，随后完整清零 `dsmcN_`；清零在 sample 子计时之外 | 六个独立瞬时输出字段均有写入需求，不能把六次清零全部视为冗余；owner 变更后旧值清理有正确性作用 |
| combine，4224–4481 | 每 entry 遍历 owned cells，从 shared cache 读取数据并更新自身累计器 | cell 枚举和部分 cache 输入可复用，各 entry 输出/累计存储仍须维护 |
| species 与 mixture，4291–4406 | species entry 读取自身矩；mixture 已读 total cache，但仍读取逐 species 的 N、linearKE、振动矩等 | 有部分输入的跨消费者重复；mixture 并非再次求和所有基础矩 |
| combine→reduce，4443–4575 | combine 更新 dsmcNCum/nCum/mCum/momentumCum/linearKECum，下一 owned-cell 循环再读取、派生宏观量 | 单场也有写后再读，可考察同 cell 内合并；累计更新和派生输出不可删除，不能把两段全部耗时当作节省 |
| boundary，4580–4660 | 每 entry 按 species/patch/face 累加；species 与 mixture 消费相同 species 边界源量 | 可复用源读取，仍须写两份累计量；壁面 hit 归属 move 执行 rank，不能简单仅遍历 owned faces |
| owner 变更，3001 行起 | initOwnedStorage 稳态按版本快速返回；DLB 后重建映射并重启累计窗口 | 部分元数据可能跨 entry 重复，但属于事件成本，不能算作每步扫描 |

需要特别区分：

- **重复 C++ 数组访问不等于重复 DRAM 流量。** 缓存命中和实际内存流量需要计数器或受控实验；本次没有这些证据，不能宣称已确认带宽瓶颈。
- **顺序执行不等于可回收的关键路径。** 缩短轻载 rank 的计算可能只增加它下一次通信等待；必须有阶段依赖或 A/B 证据。

### 11.3 配置、源码身份与计时口径

- 可用细分计时来自 [sample-offload-audit-20261013](../../../../results/sample-offload-audit-20261013/S1_reaudit_gate.md) 的三个 build77 保留运行：5127346、5127463、5127538。它们为 24 MPI × 8 OMP、500 步、单 mixture、四个探针步，属于诊断运行，不是本轮 probe-off 生产 A/B。
- 三份 stdout 均只创建一个 dsmcVolFields，并有 500 iterations 与 End main。原实验环境/controls/正确性材料保留在原目录。
- 当前 `dsmcVolFields.C` MD5 为 `fe363457b3f288ff5b3ad6c57feb2be4`，H 为 `adb1e1e82a3892370969e2f60e571a8b`，均与原归档一致。这支持局部计时路径的源码对应，不代表整个工作树和远端构建完全一致。
- [orion105km 的字段配置](../../../../run/hyStrath/dsmcFoam+/xcx_test/orion105km/system/fieldPropertiesDict) 有六个有效 entry，均开启 measureMeanFreePath；[1200w 字段配置](../../../../results/1200wcell/system/fieldPropertiesDict) 也有六个有效 entry。已剔除注释再计数。
- orion105km 当前 writeControl=runTime、writeInterval=7.0e-3，不同于上述 500 步无场输出的探针窗口。不能用该窗口 output=0 排除真实生产中的输出派生成本。

### 11.4 从原始 stdout 重算的结果

单位 s，完整 500 步累计；C 为 field combine，R 为 cell reduction。

| 作业 | full evolve max | C max / rank | R max / rank | (C max + R max) / full | max_r(C+R+boundary) / full |
|---|---:|---|---|---:|---:|
| 5127346 | 844.90 | 5.388 / r12 | 1.703 / r12 | 0.84% | 1.88% |
| 5127463 | 795.45 | 8.090 / r3 | 2.050 / r23 | 1.27% | 2.62% |
| 5127538 | 807.80 | 6.276 / r22 | 2.092 / r22 | 1.04% | 2.19% |

必须保留以下解释边界：

1. `max_r Σ_t C[r,t] + max_r Σ_t R[r,t]` 是单 rank 累计 C+R 的宽松包络，不是 `Σ_t max_r(C[r,t]+R[r,t])`，也不是全局收益的严格上界。跨步关键 rank 可能变化。
2. 最后一列先在同 rank 求和再取 max，但仍是累计池，不是逐步关键路径节省。boundary 中有必要统计工作，不能全部删除。
3. full-evolve 累计 argmax 分别为 r17、r4、r19，与 C 的 argmax 不同。这说明累计热点不同，不能证明 C/R 每步都不在关键路径。
4. sample max 分别为 119.44、131.17、140.75 s，parcel accumulation max 为 103.98、114.22、126.05 s。主要采样成本在单次 cache 构建/粒子累加一侧，不能称作跨 entry 重复工作。
5. sample accumulation 包含 cache build 和 combine，不能三者相加。probe 在 cache build 内，诊断计时也受其影响。

这些数据支持**单场 combine/reduce 融合缺乏强工程投入理由**，但不足以证明所有本地融合的端到端收益严格小于 3%。

### 11.5 六场关键路径的证据缺口

本地 `results/1200w-t44reg-20261010/5089312.out`、`5089313.out` 确实创建六个场，但没有 dsmcVolFields 细分 profile。其 `post field calculate = 0` 不表示计算未执行：当前 cloud 源码只在 profileSummary && profileDetail 为真时累计该细项。`results/p36-20261004` 的冻结配置明确关闭 profileDetail，同样不能用于细分归因。

本次在 results/ 的常见 .out/.log/log.* 中找到的 dsmcVolFields final profiling 均属于单 mixture 的 offload 审计。没有找到与当前六场配置匹配、覆盖入口清零、各 entry 消费和输出分支的完整细分时间线。

现有计时还有三个限制：

- boundary/owned 版本更新、DLB 后 initOwnedStorage、dsmcN 全量清零均在 sample/combine/reduce 子计时之前，不能因 C+R 小就断言这些成本小。
- final profiling 在 calculateField 末尾做全局归约，等待会计入外层 field calculate/post，但不在已打印的样本子项中；不能把外层差额全归为重复访存。
- 累计 max/argmax 缺少同 rank、同一步的 entry 分项和下一次通信到达关系，不能重建实际可省关键路径。

所以，旧 §8 中“融合可省约 2/3 combine/reduction、约 10 s”仅保留为当时设计估计，**本次不将其确认或更新为当前实测收益**。

### 11.6 P2 决策与最小补证

**不直接实施 post-entry 架构重构。单场配置无需跨场融合；六场配置保留候选，原因是收益证据未闭合，而非重复访问不存在。**

若下一次六场运行顺带补证：

1. 冻结六场配置与二进制，sampleOffloadProbe=false；覆盖普通步、DLB 步及至少一次真实输出。短窗详细诊断与正式轻量 profile 分开。
2. 复用现有 profilePostDetail，补入口清零/owner 重建计时；记录每 rank、每 entry、代表步的 cache reset/build、combine、reduce、boundary 和总 post。诊断归约与日志写出移出被测区间，量化探针开销。
3. 用同 rank 的 post 结束、下一步迁移 posting/size-exchange 完成及消息因果关系判断预算；不直接相减未经校准的跨 rank steady-clock 时间戳。
4. 核算共享输入读流量与必要输出写流量；若要宣称带宽瓶颈，再补适用的内存/缓存计数器。不得把所有累计器写入算成融合可删除字节。
5. 只有关键路径预算足够，才考虑最小本地融合原型。保持独立累计窗口与输出语义，正确性通过后再做至少三次固定配置 A/B。

复核产物见 [独立审计目录](../../../../results/p2-post-reuse-audit-20261019/README.md)：提取脚本、原始日志引用、timing.csv 和源码/配置/日志哈希。本轮没有修改求解器、生产配置或已有实验结果。

## 12. LB4OMP 能否直接接入（2026-10-19，已做隔离兼容性验证）

**可以低侵入接入做实验，但当前代码不支持零修改、仅换库就启用新策略。此前将 LLVM runtime 与 Intel 编译器简单视为不兼容是不准确的：本地论文 §3.3 和官方源码提供 Intel ABI 接入路径，本轮也完成了实际验证。**

### 12.1 实测到哪一步

官方 v1.0 固定 commit f136ada8e43cede0da77b60cfc03c34477e7f1a7，使用本地 icx/icpx 2025.2 构建。在保留失败记录后，开启上游代码依赖的 OMPT 选项，并对隔离第三方副本做五处 atomic 直接初始化修正，成功生成 libomp.so。没有替换生产 runtime。

四线程功能 smoke 的 guided、FAC2、AWF-B、AF-A 均通过逐迭代访问和结果校验；现有求解器的动态符号解析通过。仅代表 runtime/ABI 初步可用，**没有执行 DSMC 性能试验，不代表当前混合运行正确性或加速已经成立**。本地与集群工具链版本不同，还需目标环境验证。

### 12.2 当前接入障碍

| 目标 | 当前实现 | 最小接入要求 |
|---|---|---|
| move，Cloud.C:880/1273 附近 | runtime loop 前强制 omp_set_schedule | 增加隔离测试模式，允许使用预先保存的 LB4OMP 调度值；不能继续覆盖为原三种策略 |
| sampling cache，dsmcVolFields.C:1566/1799 | 主粒子循环显式 static | 仅目标循环改为可选择的 runtime 路径；原默认保持 |
| combine/reduce，4251/4514 | runtime，但 worker 内强制重新设置 | 新模式避免覆盖，且防止前面 move 对继承 ICV 的影响 |
| collision，noTimeCounter.C:731–751 | static/guided/dynamic 三个显式分支 | 增加 runtime 测试分支；评估线程 RNG 分配影响 |

实测反例：OMP_SCHEDULE=fac2 时初始 schedule=107，一旦调用 omp_set_schedule(guided,1)，执行值变成 3。因而“成功加载 LB4OMP”不等于“目标循环使用了 LB4OMP 新调度”。

接入应在任何 move/post 覆盖前读取并保存目标调度；只对选中的循环应用，并避免污染其他区域。仅删除某处 omp_set_schedule 仍可能继承前面阶段留下的原策略。不能直接把现有字典值填成 fac2：当前字段调度参数校验只接受 static/guided/dynamic。

### 12.3 建议测试顺序

优先 sampling cache 主循环，原因是前述 profile 显示它比 combine/reduce 更重，且以 cell 为迭代单位可保持 cell 内累加顺序。是否有线程尾部失衡仍需测量，不能由 rank 间差异推断；带宽饱和时复杂调度可能退化。随后再考虑 move，collision 后置。move/collision 的线程 RNG 上下文会随调度变化，物理验证应使用合理统计口径，不能要求错误的逐轨迹相等。

对同一改造二进制设置三层对照：A 原 runtime/原调度；B LB4OMP/同一原调度；C LB4OMP/FAC2、AWF-B 或 AF-A。先分清替换 runtime 的成本与调度算法收益，再进行固定配置的重复全运行测试。测试第一步只开放一个热点循环，不全仓 schedule(runtime)，不在首轮引入 RL 或需要额外 profiling 数据的策略。

若目标为 MPI rank 之间的失衡，LB4OMP 不能直接搬运其他 rank 的工作。它的直接作用域是每个进程内的线程循环；是否改善 rank 完成时间取决于该 rank 内原本是否存在可回收的线程尾部。

编译命令、补丁、原始失败日志、smoke 与动态链接检查均保存在 [LB4OMP 接入审计目录](../../../../results/lb4omp-integration-audit-20261019/README.md)。本轮没有改求解器源码或生产配置，应用层目标循环接入与真实算例性能验证尚未进行。
