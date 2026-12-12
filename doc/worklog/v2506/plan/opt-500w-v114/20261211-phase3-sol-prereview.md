# Phase 3 v1.0-draft 只读预审

**结论：P3-0 可先开工。P3-1 需修订缩队与审计契约，P3-2 需重写缓冲交接方案，P3-3 需限定资格有效期。Stage 3A 当前矩阵只能筛选组合，不能验收单项收益。** 本轮只读定向核查，未修改文件，未执行 SSH、构建或算例。

下文 `src/…` 相对于 `.worktrees/opt-500w-v114/`，两份计划的简称相对于 `doc/worklog/v2506/plan/opt-500w-v114/`。

## 1. 实际调用链与关键入口

| 入口 | 实际路径与边界 |
|---|---|
| Move 总表与迁移 | `evolve_moveAndCollide()` 在入口注入和网格预热后起表，调用 `Cloud<dsmcParcel>::move()`，结束 append capture，再累计 `profileMoveWall_`。随后按迁移周期进入 owner migration，再建 occupancy。`src/lagrangian/dsmc/clouds/dsmcCloud.C:4478–4491`、`:4571–4637` |
| OpenMP 输入与收尾 | 请求线程数和粒子数均大于 1 才走 OpenMP。无 processor-patch 传输分支按 occupancy → cloud ordered → 链表快照选输入，执行 `schedule(runtime)` 跟踪。零删除可直接发布原顺序，有删除则计数、稳定填表、串行摘链、发布幸存者。`src/lagrangian/basic/Cloud/Cloud.C:688–693`、`:732–746`、`:1101–1187`、`:1220–1423` |
| 边界删除 | `dsmcParcel::move()` → `trackToFace()` → 五参 `hitPatch()` 返回 `false` → 两参普通 `hitPatch()` 或 `hitWallPatch()` → `controlPatchBoundaryThreadSafe()` → 模型回调。`move()` 返回 `td.keepParticle`，Cloud 在并行区结束后摘链。`src/lagrangian/dsmc/parcels/dsmcParcel.C:1549`、`:1633–1689`、`:1411–1433`；`src/lagrangian/basic/particle/particleTemplates.C:1228–1302`；`src/lagrangian/basic/Cloud/Cloud.C:1259–1273`、`:1412–1415` |
| 迁移交接 | `migrateParticlesByCellOwner()` → `migrateByOwner()`。常规 flat 路径读取 ordered、另建 `kept`、追加接收粒子、校验其大小，最后将 `kept` 交给 cloud。stream、延迟接收和 DLB batched 有独立分支。`src/lagrangian/dsmc/replicatedMesh/dsmcReplicatedMesh.C:7727–7758`、`:7816–7846`、`:8299–8353`、`:8394–8444`、`:8841–8847`、`:8908–8915`、`:9150–9159` |

## 2. 高危反例与计划修订

### 1. P3-2 缓冲所有权与内存账【阻断】

- **主张** — 草稿 §2.3 用 `survivingBuf` 与 `moveOrderedParcels_` 交换，并借迁移 `take` 闭环，预计峰值净增量 `<= 0`。**证据** — `takeMoveOrderedParcels(kept)` 的方向是 **`kept` → cloud**，donor 被取空。flat 路径在读取 cloud ordered 前就另外构造 `kept(cloud_.size())`。迁移返回时，成功路径的 ordered 已填好。真正使下一步 ordered 为空的是统一视图的 occupancy rebuild，它调用 `releaseMoveOrderedParcelsKeepOccupancy()`。P2-1 的 `noShrink` 分支把容量有界的 donor 底层交给 `List`，没有给下一轮 move 提供可查询、可复用的容量契约。`src/lagrangian/dsmc/replicatedMesh/dsmcReplicatedMesh.C:7816–7846`、`:8428–8444`；`src/lagrangian/dsmc/clouds/dsmcCloud.C:84–98`、`:819–825`、`:1331–1339`、`:5181–5214`。**影响** — 仅做 swap 时，统一视图下一步通常没有旧 ordered 可换回 scratch，幸存者大表仍可能重分配。若另行保留 scratch 而迁移仍新建 `kept`，三份指针表可在迁移阶段并存，另有可能仍分配着的 occupancy 表。**修订** — 执行下面的单缓冲交接，删除“零 `mmap`/`munmap`、零 shootdown、峰值净增量 `<= 0`”承诺。

- **可落地的无额外整表滞留方案** — 首版限定常规 flat + indexed 路径。cloud 持有唯一一份有容量元数据的 move 输出表。move 输入为 occupancy 或链表快照时，向独立输出表填充。输入为 `usingCloudOrdered` 时，等跟踪结束，再在互不相交的逻辑切片内从前往后稳定压紧，另记删除指针。全体结束后按切片升序用 `memmove` 合并，最后串行摘链并发布。每片只写自己的片内前缀，合并的目标末端不会越过下一片源首，保留幸存顺序。迁移复用同一分配：分类先完成，pack 阶段按片保留本地粒子并收集出站指针，合并后由局部 `kept` 独占该分配，原有借用视图全部结束后才摘链、扩容和追加接收。最终按 `kept.size() == cloud_.size()` 校验后交回 cloud。对仍需释放 ordered 的统一视图，按现有策略在 occupancy 构建后释放；这条路径可减少同一步的整表分配，**下一步仍可能分配**。需要跨步保留时单独立项核算，stream、async、DLB batched 与不满足前置条件的分支首版走原路径。`src/lagrangian/basic/Cloud/Cloud.C:1155–1187`、`:1317–1423`；`src/lagrangian/dsmc/replicatedMesh/dsmcReplicatedMesh.C:7915–8007`、`:8082–8100`、`:8198–8199`、`:8394–8444`；`src/lagrangian/dsmc/clouds/dsmcCloud.C:3373–3382`。合并成本需单测。大批删除的指针表单独设保留上限，空 rank 清理不能依赖 OpenMP 分支命中。

- **内存验收** — 按草稿粒子数及 8 B 指针，每多保留一份足额表，`8×64` 为 **177.8 MiB/rank、约 711 MiB/节点**，`64×8` 为 **22.1 MiB/rank、约 708 MiB/节点**。采用草稿取整值则为 `4×186 = 744 MiB` 和 `32×23 = 736 MiB`。约 6 GiB/节点对应 `64×8` 的全部 32 个 rank **各自**高水位滞留 186 MiB，需有各 rank 容量证据。另保留一份 flag 表，按上述粒子数约 **89 MiB/节点**。这些是容量账；净 RSS 峰值取决于各表同时驻留和基线峰值。按 rank 记录实际 size、capacity 与分配/释放，在 move、迁移接收增长、occupancy 构建前后对齐采样，以同口径节点峰值检查 `+5%`。草稿的每步必删、缺页次数、`mmap_sem` 争用和 shootdown 次数均为**待核实**。`20261211-phase3-move-opt.md:30–45`、`:112`；`src/lagrangian/basic/Cloud/Cloud.C:1211–1215`、`:1385–1423`；`src/lagrangian/dsmc/replicatedMesh/dsmcReplicatedMesh.C:8198–8199`。

- **跳过填 `1`** — 现有 `omp for` 正常结束时每个索引都写 `0/1`，缩队仍覆盖循环。零删除早退不读 flags，空 rank 和单粒子绕过该分支。**修订** — 新调度只有在索引全覆盖、输入指针唯一、并行区完整结束后才允许读未预填的 buffer。任何跟踪异常都不得带部分结果进入压紧或重跑已移动粒子。有删除时检查 `sum(deleteCounts) == deletedParticleCount` 和 `survivors + deletes == N`。M2 可在首次跟踪前用仅测试启用的逐索引占位抓重访，结束后查遗漏，再比对稳定幸存序列与 `IDLList` 大小。`src/lagrangian/basic/Cloud/Cloud.C:732–746`、`:1236–1285`、`:1317–1382`。

### 2. P3-1 调度与审计【修订后开工】

- **主张** — 草稿 §2.2 让 `blockStatic` 按 `tid` 直接取 `threadOffsets`，并承诺与压紧 100% 同域。**证据** — offsets 按请求的 `moveThreads` 构造，也可能来自前一步幸存数前缀。当前跟踪交给 `omp for`，后两段另开并行区，遍历全部逻辑切片。因此 `team < moveThreads` 时，直接按 `tid` 取一片会漏掉后段，独立并行区也不保证绑到相同线程。**修订** — 首版用 `omp for schedule(static)` 调度全部逻辑切片，或按 `s = tid; s < nSlices; s += team` 完整覆盖。验证 offsets 从 `0` 单调至 `N`，允许空片。把 cache-line 边界共享和跨并行区同域交给实测。`src/lagrangian/basic/Cloud/Cloud.C:1165–1207`、`:1236–1252`、`:1320–1329`、`:1388–1397`。

- **主张** — `ccxGuided` 的组内领活足以平衡激波区。**影响** — 当重负载集中在一组，跟踪墙钟受 `max(组工作量 / 组实际线程数)` 限制，其余组无法帮忙。八个等宽组的极端情形下，这个下界可达全队理想分摊的八倍。粒子数只决定索引范围，实际工作还取决于跟踪迭代和边界命中。**修订** — 依据实际团队和已验证的线程→CCX 映射分组，容许尾组和 `N < team`，映射未知时回退。每组游标在并行同步后发布，使用宽整数和有上界的 `compare_exchange_weak(..., memory_order_relaxed)` 只做区间认领，结果由并行结束同步发布。固定 chunk 属动态领活，保留 `Guided` 命名时需定义递减规则。先跑 `static,64` 对 `static,512`，再用 `guided,64` 区分局部性与尾延迟。记录组级迭代数、完成时间和 `track` 墙钟。线程分工变化也会改变 RNG 消费，物理验收沿用冻结统计门禁。`src/lagrangian/basic/Cloud/Cloud.C:1220–1263`；`src/lagrangian/dsmc/parcels/dsmcParcel.C:1507–1514`、`:1529–1602`；`20261211-phase3-astra-explore.md:22–25`、`:33–35`。

- **审计修订** — `sec34_p3_dispatch` 只在特定输出审计步触发，公式只适用于 legacy 的显式 chunk static。当前代码打印 `visits`，但未验证汇总，更无法凭总数排除“一漏一重”。新模式分开记录请求线程、实际 team、逻辑切片和实际组范围；保留 legacy 专属公式并分别校验 schedule kind、modifier、chunk。M2 必须**实际观察到**缩队，包含 `team=1/3/9`、`1<N<team` 以及热点集中于单组的反例。Intel `icpc` oneAPI 2022.1 与本地 GCC 的编译、运行时 schedule 枚举和实际分组行为均**未验证**。`src/lagrangian/basic/Cloud/Cloud.C:58–72`、`:1231–1283`。

### 3. P3-3 精确删除免锁【有条件成立】

- **主张与证据** — 草稿 §2.4 的精确类型组合成立。实际回调读取 `patchId_`，调用 `porousMeas().deletionInteraction()`，再写线程私有 `td.keepParticle=false`。物种条件、通量统计和反射均为注释。精确的 `dsmcNoPorousMediumMeasurements` 继承空实现，因此该回调链无共享写、RNG 或统计修改。两个基类均为多态，对对象引用做 `typeid` 精确比较会拒绝所有派生动态类型。外围跟踪仍可能使用新粒子 RNG、face tracker 和其它边界锁。`src/lagrangian/dsmc/boundaries/derived/patchBoundaries/dsmcDeletionPatch/dsmcDeletionPatch.C:140–172`；`src/lagrangian/dsmc/boundaries/basic/dsmcPatchBoundary/dsmcPatchBoundary.C:531–534`、`.H:171`；`src/lagrangian/dsmc/porousMeasurements/basic/porousMeasurements.H:121`、`:158`；`src/lagrangian/dsmc/porousMeasurements/derived/no/dsmcNoPorousMediumMeasurements.H:52–67`、`:94–116`。
- **影响与修订** — 现有输出阶段 reload 对原模型调用 `updateProperties()`，所见路径没有替换动态类型，但启动时永久缓存无法覆盖模型替换或重排。同一 `modelI` 可能指向不同对象。开关启用时，在 `controlBeforeMove()` 之后、进入跟踪前由主线程按当前模型表与 porous 对象重算资格，跟踪期间只读，结束后撤销。资格缺失走原锁，命中仍调用原 `controlParticle()`。测试 exact/exact 命中、两侧各自的派生负样本、属性 reload 及同索引替换后的资格失效。固定快照比对删除 ID、幸存顺序与通量；远端模型配置、命中率和 RTTI 构建状态均**未验证**。`src/lagrangian/dsmc/boundaries/basic/dsmcBoundaries/dsmcBoundaries.C:842–855`；`src/lagrangian/dsmc/clouds/dsmcCloud.C:4489–4491`、`:4579–4589`、`:4893–4895`；`src/lagrangian/dsmc/parcels/dsmcParcel.C:1390–1433`。

### 4. P3-0 拆账与插桩扰动【可先实施】

- **主张** — 草稿 §2.1 的四项可以解释总表差值。**证据与影响** — 零删除仍可能复制并发布 ordered；总表还包含模板前导、capture 收尾及 debug 路径。各分项 rank-max 也可能来自不同 rank。**修订** — `prep` 覆盖输入及 flag 准备，`track` 覆盖完整并行区，`compact` 覆盖计数、前缀、分配和填表，`serialDel` 单计摘链。另列 `publish` 含零删 copy 和有删 transfer，并输出 `residual`。保留累计 move 最大 rank 的整行与同窗总表，逐步最大值作为单独指标。诊断开时在线程到达末端 barrier **前**写私有完成时间，所有线程同步后再读 flags。`src/lagrangian/basic/Cloud/Cloud.C:1101–1236`、`:1246–1435`；`src/lagrangian/dsmc/clouds/dsmcCloud.C:4579–4590`、`:5460–5472`。
- **边界锁修订** — cyclic 与普通 patch 共用同名 `critical`。每次命中读钟会增加持锁服务时间，64 线程下会放大排队。仅诊断臂按线程错相、分模型稀疏采样，记录入锁前、入锁后、释放前的时间及样本数。统计槽按缓存行隔离，不用共享热计数器；记录的累计线程等待只作竞争指标，不与 `track` 墙钟相加。用同布局 `C2-clean` 的诊断开/关实测扰动后冻结采样率。关闭时无新增读钟、计数和打印。`src/lagrangian/dsmc/parcels/dsmcParcel.C:1398–1429`；`20261211-phase3-astra-explore.md:32`。

### 5. Stage 3A 单项收益【矩阵须改】

- **主张** — 草稿 §3 用插桩版 `C2-clean` 对全开 `C3`，筛出净收益。**证据与影响** — 三项分别改变跟踪分工、容器收尾与回调串行化，均落在同一 `profileMoveWall_` 内。一项的回退可被其它项抵消，插桩差值也混入净收益。`src/lagrangian/basic/Cloud/Cloud.C:1236–1285`、`:1317–1423`；`src/lagrangian/dsmc/parcels/dsmcParcel.C:1419–1433`；`20261211-phase3-move-opt.md:101–108`。
- **修订** — 两端均用同一二进制、输入、绑核和统计窗口。诊断配对为 `C2-clean` 的开/关。净收益臂全部关诊断，先跑 `C2-clean`、`P3-1 blockStatic` 单开、`P3-1 ccxGuided` 单开、`P3-2` 单开、`P3-3` 单开，再跑通过门禁的组合。若要主张某项在组合中仍有边际收益，再做组合逐项关闭。按草稿历史窗口估算，七臂 × 两端约 **68 分钟纯窗口**，尚未计启动。保留 25 分钟上限时，3A 用同一可重放的短窗筛选，3B 才做正式 500 步验收。3B 要声称四档 clean 净收益，就需四档匹配的 `C2-clean`，历史 `C2` 仅作参考。停止线用实测净收益和扰动判定，避免把彼此重叠的等待与墙钟相加。`20261211-phase3-move-opt.md:8–9`、`:30–35`、`:101–121`。

## 3. 改动范围、构建与门禁

- **文件范围** — P3-0/1 和 P3-2 move 部分落在 `src/lagrangian/basic/Cloud/Cloud.C:1101–1437`，配置、统计与生命周期落在 `src/lagrangian/dsmc/clouds/dsmcCloud.C:4376–4393`、`:4579–4590`、`:5034–5214`，P3-0/3 边界分派落在 `src/lagrangian/dsmc/parcels/dsmcParcel.C:1390–1433`。P3-0 优先用 `.C` 内作用域状态，进入并行区前解析配置，worker 只用已绑定上下文；跨编译单元需要钩子时，仅增 `dsmcCloud.H` 声明。P3-2 要改迁移闭环，需在冻结稿显式补入当前白名单缺少的 `src/lagrangian/dsmc/replicatedMesh/dsmcReplicatedMesh.C:7816–8444`。模板由 `Cloud.H` 在 `NoRepository` 条件下包含，减少 `.H` 改动可控制开发重编面，正式构建仍走八目标门禁。`src/lagrangian/basic/Cloud/Cloud.H:416–418`；`20261211-phase3-move-opt.md:21`、`:57`、`:100`。
- **已有基线** — 草稿记录 `a606c70e + phase2-review1.patch`、Job `6490034` 的历史 C2，以及 Job `6492211` 的 `base-512x1`。历史 C2 的 `move max` 按 `64×8 / 32×16 / 16×32 / 8×64` 为 `95.74 / 114.70 / 128.09 / 146.44 s`。正式配对基线 `C2-clean` 为 Phase 1 + `P2-1`–`P2-5` 开、`P2-6` 关。上述作业、补丁 SHA 和远端证据本轮**未验证**。`20261211-phase3-move-opt.md:5–9`、`:28–35`。
- **构建与测试** — 计划已列 WSL 八目标全编、独立 `--test`、M1 `zb-cylinder-react-validate` `2r×4t` 300 步、M2 `2/4 ranks × 1/3/4/8/9 threads`，以及 bjm8 隔离候选的 `ldd`/SHA、绝对路径 `-help`、`/proc/exe` 与 maps 校验。两份计划未给出八目标构建和 `--test` 的完整可执行命令，**待核实**站点唯一入口后补齐；当前明确出现的 `srun --overlap` 仅属冻结 base 对照。`replicatedMesh` 禁用 `decomposePar` 与 `-parallel`，`openmpThreads`、`OMP_NUM_THREADS` 和 rank 绑核域宽度须一致，`profileDetail` 保持默认关闭。沿用计划的 `stuck_max==0`、粒子/能量/碰撞门禁及对应基线峰值 `+5%` 内存门禁。`20261211-phase3-move-opt.md:19–22`、`:109–121`。

## 4. 冻结前待核实

- **待核实（运行证据未验证）** — 两端 `C2-clean` 的实际开关、每步删除数、输入来源、ordered/`kept` 容量高水位、节点内存基线、page size、缺页与 TLB 事件。`50.70 s` 是历史两档 rank-max 差值，目前没有各优化项的归因证据。`20261211-phase3-move-opt.md:28–49`；`20261211-phase3-astra-explore.md:14–16`。
- **待核实（工具链与拓扑未验证）** — 两套编译器与 OpenMP runtime、每个实际团队的线程→CCX 映射、`team < moveThreads` 的真实命中、激波负载在分片间的分布，以及稀疏采样的扰动。`src/lagrangian/basic/Cloud/Cloud.C:1229–1283`；`20261211-phase3-astra-explore.md:14`、`:22–25`。