**Job 6490034 能把退化定位到求解器的 move 计时段，但还不能把增加的 50.70 s 归因于跨 CCX 的 L3 miss、线程尾延迟或边界锁中的某一项。** 四个 C2 配置固定了总核数，同时改变了每 rank 粒子数、MPI 分区和 OpenMP 团队大小。源码中最值得优先验证的两个机制是 **按 cell 分组的粒子指针如何分给线程**，以及 **删除边界和漫反射壁面共用一把 rank 内的锁**。后者已有本算例实际加载模型的直接证据。

### 1. 计时边界与已排除的解释

以下 `D/` 代表 `.worktrees/opt-500w-v114/src/lagrangian/dsmc/`，`S/` 代表同一 worktree 的 `applications/solvers/discreteMethods/dsmc/dsmcFoam+/`。`L` 为 `worklog/log/opt-500w-v114/scripts/bjm8-run-m83-r2/collected/8x64-C2/solver.stdout`。

| 区段 | 精确边界与归属 |
|---|---|
| move 之前 | `D/clouds/dsmcCloud.C:4478–4491` 构造外层 `trackingData`、开启新增粒子捕获、执行 controller 和 boundary 的 `controlBeforeMove()`。后者调用 general boundary；本例自由流入口先按 owner 过滤面，再 `addNewParcel`。**注入和分配在计时外，新粒子的首次跟踪在计时内。** 见 `D/boundaries/basic/dsmcBoundaries/dsmcBoundaries.C:590–594`、`D/boundaries/derived/generalBoundaries/dsmcFreeStreamInflowPatch/dsmcFreeStreamInflowPatch.C:149–163,372`。初始分发、上一轮延迟接收收尾、电子移除及网格预热也在起表前，见 `D/clouds/dsmcCloud.C:4493–4555,4571–4579`。 |
| move 内 | `D/clouds/dsmcCloud.C:4579–4590` 起表，调用 `Cloud<dsmcParcel>::move(td, deltaTValue())`，随后 `endMoveAppendCapture()`，累加到 **`profileMoveWall_`**。末尾 capture 只更新深度和布尔值，没有合并数组，见 `:5087–5095`。基类调用内发生的输入准备、跟踪、边界回调和容器收尾都由这只表支付。 |
| move 之后 | replicated-mesh 的本步 owner 迁移在 `D/clouds/dsmcCloud.C:4595–4618` 起才执行；occupancy、collision 另计。日志里的 migration unpack、arena allocation 总量不能直接解释 move 增量。 |
| post | `D/clouds/dsmcCloud.C:4838–4842,4943–4946` 是完整 `evolve_fields()` 墙钟。依次包含 reaction 输出 `:4865`，条件执行的 field calculate/write `:4868–4882`，controller 与 boundary 的计算和输出、boundary measurement 输出 `:4889–4899`，以及 tracking、boundary、cell measurement 清理 `:4906–4929`；还包含其间启用的诊断。求解器外层 `runTime.write()` 在 `S/dsmcFoam+.C:321,375`，另属一段。 |

**测试脚本与作业环境。** `L:5081–5100` 由求解器直接打印 500 步的 move `146.4403138 s` 和 post `34.4996052 s`，与 CSV 相符，可排除这两个数来自脚本错列。`L:526` 起的 affinity 记录中，8 个进程各有 64 个线程、各绑 64 个不同的单 CPU；每节点 4 个进程合计覆盖 256 个不同 CPU。`L:5130–5133` 也报告团队 64、move `static, chunk 64`。这排除了该次绑核采样中的线程挤在同一逻辑 CPU，但没有测量页放置、内存带宽或 L3 miss。

**“42%”的口径。** `95.74 / 229.59 = 41.7%` 可表述为 64×8 的 *move max / full evolve max*。这两项都是先在各 rank 累加、再分别取最大值，见 `D/clouds/dsmcCloud.C:5436–5472`；最大值可能来自不同 rank。`clk10→490=228 s` 则是另一个时间窗口。Phase 3 拆账应保留 **move 最大的那个 rank 的完整分项**，否则各分项最大值无法相加解释 50.70 s。

### 2. 热路径审计

| 问题 | 源码与本次证据 |
|---|---|
| 粒子顺序 | occupancy 先构造 cell 前缀偏移，再按 `pPtr->cell()` 把**指针**写入对应 cell 段，见 `D/clouds/dsmcCloud.C:1258–1267,1275–1304,1307–1339`。`L:5063` 报 `occInputs=4000`，等于 8 ranks × 500 步；计数按 rank 求和，见 `D/clouds/dsmcCloud.C:5314–5322`。因此 8×64 有很强的 occupancy 视图复用证据。这个视图按 cell 编号分组，parcel 本体仍通过指针访问，cell 编号相邻也不保证几何相邻。另有按 cloud 迭代顺序建 move 列表的路径 `:5003–5026`，不能把所有名为 ordered 的列表都当成空间排序。 |
| 调度与跨 CCX | `D/clouds/dsmcCloud.C:3710–3716,3948–3957` 读取 schedule 和 chunk、将 chunk 限制为至少 1，并校验 `static/dynamic/guided`。`D/replicatedMesh/dsmcReplicatedMesh.C:7647` 检查 ordered-reuse 键，但属于**输出时 owner 对齐**。真正消费这些参数的 `Cloud<dsmcParcel>::move` 与 `trackToFace` 底层实现位于本次只读范围之外；调用、头文件与构建入口见 `D/clouds/dsmcCloud.C:4582`、`D/clouds/dsmcCloud.H:39`、`S/Make/options:12–13,30–31`。因此尚不能认定复用快路径执行 `omp for schedule(static,64)`。即使确实执行，轮转单位也是连续 64 个粒子索引；一个 cell 是否跨块、跨几个 CCX 还取决于其占据量、起始偏移和实际线程映射。 |
| 单粒子跟踪 | `D/parcels/dsmcParcel.C:1487–1519` 重置保留/转移标志，取坐标系、维度、tracker 和时间步模式，仅对新粒子抽随机数初始化 `stepFraction`。`:1529–1559` 按剩余时间循环，必要时约束低维位置/速度，调用 `trackToFace`，更新 cell 时间步和 `stepFraction`。因此相同粒子数可以对应不同的跟踪迭代数；仅凭激波区密度不能推出线程失衡。`:1568–1602,1608–1633,1637–1689` 分派 tracker、processor、cyclic、wall、普通 patch 和 stuck 解吸。精确的 tet/face 几何读取次数与底层 atomic 尚未核实。 |
| 边界锁与 RNG | `D/parcels/dsmcParcel.C:1390–1429` 对 cyclic 和普通 patch 使用同名 `critical(dsmcMoveBoundary)`；不同面、不同 patch 模型也会互斥。`L:283–286` 显示两个 deletion patch、一个 diffuse wall 和自由流入口。diffuse wall 在前后测量之间反射，并使用 cloud RNG，见 `D/boundaries/derived/patchBoundaries/dsmcDiffuseWallPatch/dsmcDiffuseWallPatch.C:102–108,206–216`；测量还在模型成员 `preIE_` 暂存碰撞前状态，见 `D/boundaries/basic/dsmcPatchBoundary/dsmcPatchBoundary.C:354,475`。直接拆成每面锁会引入竞态。`fastRng` 能绕开新粒子首步抽样的 RNG 锁，前提是工作线程的 `td.fastRng` 已启用；它不能消除 diffuse wall 的锁。见 `D/parcels/dsmcParcel.C:1345–1368,1507–1514`。 |
| 哪些共享写值得追 | face tracker 有独立 `critical(dsmcMoveTracker)`，但仅在 `trackerActive` 时进入；激活条件是配置了 `dsmcFluxSurface`，本日志只见 `dsmcVolFields`，优先级低。见 `D/parcels/dsmcParcel.C:1371–1387,1568–1573`、`D/clouds/dsmcCloud.C:3063–3084`、`L:271`。`trackingData` 派生部分只有 `moveRng` 和 `fastRng`，见 `D/parcels/dsmcParcel.H:1211–1231`。并行新增指针有条件 critical，见 `D/clouds/dsmcCloud.C:5098–5116`；本例入口调用在表外。M6 常规分配/释放走有界线程 magazine，批量补充/归还才取 arena 锁，stuck 对象另有 mutex，见 `D/parcels/dsmcParcel.C:2467,2478,2536–2569,2587–2607`。现有证据没有给出 move 内删除列表布局、串行摘链占比、每粒子原子统计或 false sharing 的实测值。 |

### 3. Phase 3 草案，按验证收益与实施成本排序

| 顺序 | 精准改法、内存与放行条件 |
|---|---|
| **1．先拆账，代码诊断** | 建议新增默认 `false` 的 `profileMoveBreakdown`。在 `D/clouds/dsmcCloud.C:4579–4589` 保留原总表；在基类 move 实现内对输入选择/准备、并行跟踪、删除/压紧和输出视图合并分别起止计时。记录实际调度分支、chunk、主视图和 appended 数；线程在进入末端 barrier **之前**记录完成时间、粒子数、跟踪迭代数、patch 命中数。对 `D/parcels/dsmcParcel.C:1425` 的锁等待与持有时间稀疏采样，并分 deletion/diffuse。每线程一个缓存行隔离的统计槽，`O(T)`，步末归并，不逐粒子读时钟、不改变 RNG 或遍历次序。首轮只做 64×8-C2 和 8×64-C2 配对诊断，各保留未插桩对照；若插桩本身明显改变墙钟，降低采样率。**基类实现的定向只读核查，是精确落点的前置条件。** |
| **2．纯配置调度 A/B** | 先确认 ordered-reuse 热分支实际消费配置，再在同一布局、绑核和输入下比较 `static,64` 与 `static,512`；若线程到达时间明显分散，再加 `guided,64`。配置外不改文件，新增网格内存为零。若改键未改变实际分工，立即停止这项实验。若 guided 缩短尾部且降低总 move，支持负载失衡；若大静态块降低单位跟踪成本、尾部近似不变，同时每次跟踪的 L3 miss 或内存流量下降，才支持局部性解释。调度可改变线程 RNG 消费顺序，按冻结的统计等价判据验收。 |
| **3．优先代码候选：精确删除模型免边界锁** | 仅当 deletion 命中导致可观锁等待时实施。`D/boundaries/derived/patchBoundaries/dsmcDeletionPatch/dsmcDeletionPatch.C:140–156` 的有效操作只有 `porousMeas().deletionInteraction(...)` 和 `td.keepParticle=false`；本例选择 `dsmcNoPorousMediumMeasurements`（`L:256`），继承的删除回调为空，见 `D/porousMeasurements/basic/porousMeasurements.H:158`、`D/porousMeasurements/derived/no/dsmcNoPorousMediumMeasurements.H:52–67`。建议在 `D/parcels/dsmcParcel.C:1411–1429` 为**精确匹配这两个运行时类型**的组合增加默认 `false` 快路径，仍调用原 `controlParticle`，只绕过外层锁。资格在模型配置时缓存，每 patch 至多一位，模型重读时刷新；不在每次命中时查字典。其余模型沿用原锁。逐项核对删除数、幸存者、通量及冻结物理门禁。若将来该回调增加共享副作用，免锁资格须同步撤销。 |
| **4．备选架构：沿现有 occupancy 视图做连续分片** | 仅当第 1、2 项确认当前分工破坏局部性、调 chunk 又不足时实施。新增默认 `false` 开关；在基类 move 的 occupancy 快路径把**已有指针数组**切为连续索引段，按实测绑核映射让同一 CCX 处理相邻区间；仅在低代价处将切点移到 cell 边界。大 cell 允许切分，避免一个重 cell 拖住整组。沿用原 appended、删除及 fallback 语义，不重排 parcel 本体。新增 `O(T)` 个端点，不建每线程 cell 表、不复制粒子数组。若原快路径已做等价连续分片，则取消该项。验收须包括 appended 和删除同时发生、空 rank、实际团队缩小，以及每粒子恰处理一次。 |

**推荐先做 1、2，再按证据在 3、4 中选一项。** 第 3 项的适用模型已在日志中确认，改动面较小；第 4 项可能覆盖更多内部粒子，但对实际分片、绑核和 cell 编号局部性更敏感。建议改动清单为诊断汇总 `D/clouds/dsmcCloud.C`、边界采样或免锁分派 `D/parcels/dsmcParcel.C`，以及需另行核准路径的 `Cloud<dsmcParcel>::move` 实现；若模型资格缓存需要随对象持有，再最小化增加声明。所有新增开关默认 `false`，四项均无网格级每线程内存增量。

**post 列入 Phase 3B。** 它从 46.35 s 降到 34.50 s。虽然 move 写入的壁面测量会在 post 输出或清理，两者共享数据对象并不足以证明共享瓶颈。`L:5117–5130` 的 post 子项为零，而 `D/clouds/dsmcCloud.C:4842` 明确要求 `profileSummary_ && profileDetail_` 才累计分项。一次独立诊断可临时启用现有 detail，保持生产默认关闭。先辨明 field calculate/write 与三种 clean 的比例，再决定是否优化。

本次严格只读，未改文件、未运行作业。当前缺口集中在 **`Cloud::move` 的实际 OpenMP 分支和 `trackToFace` 底层实现**；在取得这两个落点及两端布局的轻量拆账前，50.70 s 应保留为尚未分摊的求解器实测增量。