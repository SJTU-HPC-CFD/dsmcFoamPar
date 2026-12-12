**Phase 2 建议先做两处改动：迁移末尾消除 `kept` 的隐式整表复制，反应追加时跳过成员未变化的派生表重建。** 两处都有源码和 Job 6487216 的直接证据，均可在 `.C` 内实施、独立回退。随后做 `classify` 局部计数和 occupancy 游标复用。M6 全局自旋锁确实存在，但现有数据没有测出锁等待占 `unpack` 的比例，不宜先换 allocator。

下文源码以 `.worktrees/opt-500w-v114/` 为根。为压缩路径，`M`、`C`、`P` 分别代表 `src/lagrangian/dsmc/replicatedMesh/dsmcReplicatedMesh.C`、`src/lagrangian/dsmc/clouds/dsmcCloud.C`、`src/lagrangian/dsmc/parcels/dsmcParcel.C`。`J` 代表主树 `worklog/log/opt-500w-v114/scripts/bjm8-run/collected/`。本次仅作本地只读勘察，未改文件、编译、运行或 SSH。

## 1. 先校正归因口径

- **求解路径已确认。** C1 实配开启 flat transfer、每步迁移、take ordered、buffer reuse、reaction append 和统一 occupancy 视图。虽然 `replicatedMeshDelayedReceive=true`，flat 模式的 `migrateBegin()` 直接调用同步迁移，8x48 实测 async calls 为 0。MPI 收包按源、按 chunk 顺序完成，两个槽位复用。位置为 `J/8x48-C1/system/controlDict:75–80,116–120,136–160,169–170`，`C:4450–4492`，`M:8153–8217,8274–8314,8811–8819`，`J/8x48-C1/solver.stdout:4130–4139`。
- **§35 P0 不是纯常规迁移样本。** 8x48 表头为 504 次调用，其中三次 DLB 实走 batched。batched 的 unpack、append、粒子数进入同一组累计器，但其尾部重建没有同样计入 `rebuild*`。r7 的 23.39、14.98 秒可作为优化常规分支的上界；不能全部归给常规分支。`unpack+append` 已包含在 `deser`，`rebuild` 已包含在 `post`。位置为 `M:7386–7418,7518–7555,7704–7726,9903–9935`，`J/8x48-C1/solver.stdout:1732,2588,3399,4110–4120`。
- **rank 工作量变化有直接证据。** 同是 r1，48x8 发 28.18M、prep 3.20 秒，约 **114 ns/发出粒子**；8x48 发 133.19M、prep 15.32 秒，约 **115 ns/粒子**。该口径混有 DLB 流量，但已足以说明，仅凭 15.3 秒不能判定释放锁随线程数恶化。反过来，48x8 r0 收 39.23M，unpack/append 约 135/85 ns 每粒子；8x48 r7 收 124.29M，约 188/121 ns。接收侧既有流量放大，也有单位成本上升，仍需拆构造、锁、扩容和链表写入。位置为 `J/48x8-C1/solver.stdout:9130–9133`，`J/8x48-C1/solver.stdout:4111–4119`。
- **脚本和环境可排除的范围。** 六臂求解均完成 500 步，已核候选库映射。作业返回 1 来自 8x48-B0 日志交错导致的校验脚本解析失败；8x48-C1 自身 `verify.exit=0`。8x48 保存了 `I_MPI_PIN_DOMAIN=48`、`OMP_DYNAMIC=false`、`OMP_PROC_BIND=close` 和实际 48 人线程组记录。站点每 NUMA 有 96 核，每 CCX 有 8 核；跨六个 CCX 本身不能证明跨 NUMA 访存。位置为 `doc/worklog/v2506/report/opt-500w-v114/20261211-phase1-dlb-ctrl-report.md:10–16,58–63`，`J/8x48-C1/environment.txt:5–16`，`J/8x48-C1/solver.stdout:3452–3457`，`doc/ops/sites/bjm8.md:7,45`。

## 2. Block 2A · 五项迁移热点

下表秒数是 **8x48、500 步、指定热点 rank 的条件估算**。为使估算可证伪，列出假定消除的阶段占比。实际收益可为零，甚至倒退；跨 rank 极值、父子计时和通信等待不能相加预测 `clock 10→490`。

| 热点 | 当前执行与直接证据 | 建议、收益边界与主要风险 |
|---|---|---|
| **rebuild***，r1 14.38 s | `M:8321–8350` 在粒子数 gather 已 post 后，串行调用 `takeMoveOrderedParcels`。`C:5019–5050` 的接收方是普通 `List`。本地 v1706 的 `List::transfer(DynamicList&)` **先 `shrink()`**；当 `capacity>size`，实际发生 `new[]`、复制有效指针、释放旧数组，然后才窃取存储。余下仅 O(T) offsets 和有效位。没有 arena 锁。 | **首做。** 在调用点记录 `capacity/size`、预计复制字节和 transfer 时间。对一次性交接的指针表使用 `List&` 重载窃取已寻址区，再对已置空的 donor 执行 `clearStorage()` 归零容量；可将该逻辑封装在现有 `take` 内。限制允许保留的 slack，超预算走旧路径。保持 offsets、失效位和 gather 时序。若复制占 50–80%，r1 可省 **7.2–11.5 s**，阶段上界 14.38 s。不得只做强转后留下有容量、无存储的 donor。 |
| **append***，r7 14.98 s | `M:8248–8267` 串行执行基类 `addParticle` 和 `kept.append`。基类仅做 intrusive list append；每粒子写尾节点、新节点、共享尾和长度，不分配链表节点。`kept` 在 `M:7786` 以迁移前 cloud 大小预留，净接收 rank 可能因少量越界增长而复制整张指针表。没有逐粒子 arena 锁；主线程回写由 worker 构造的节点，可能有跨 CCX 缓存转移。 | **与 rebuild 分开消融。** `Alltoall` 后用 64 位累计已校验的入站数，检查 `label` 上界。若最终长度超过容量，一次精确扩容；随后设逻辑长度。worker 直接写 `kept[旧尾+chunk偏移+j]`，主线程从该区按原序挂链，可省 `received[]` 中转。若扩容与指针追加占 20–40%，r7 可省 **3.0–6.0 s**；串行链接仍在。外部 `DLListBase` 的首尾和长度私有，现有接口不能把多条私链 O(1) 并入非空 cloud；本轮不把“无锁拼接”计作收益。 |
| **prep**，r1 15.32 s | `M:8020–8039,8391–8396` 含 size 数组和逐粒子 `deleteParcel`，止于 `MPI_Alltoall` 前。`C:5090–5095,3281–3285,3246–3255` 显示每粒子均摘链、析构并失效 traversal caches。全部串行；摘链要改邻居，归还槽位才涉及批量 arena 锁。 | **先批量失效，后评估拆析构。** 非空批第一项走现有删除路径完成失效，余项走同一基类删除，前提是中间无 cache 读者。若重复 bookkeeping 占 5–15%，省 **0.8–2.3 s**。若测得析构/归还主导，再试“主线程按原序摘链，worker 只析构已摘节点，join 后接收”。不能并行 `remove` 相邻节点。后者会改变空闲槽回收顺序，还须覆盖 cold payload、压缩与重复释放。 |
| **classify**，r7 15.97 s | `M:7722–7726,7786–7916,8012–8018`。包含本地 extended 检查、scratch 准备、并行 owner 计数和串行 `T×R` 前缀，扣除 ext Allreduce。`M:7833–7858` 已按逻辑 slice 并行；循环内逐粒子更新相邻的 kept/delete 计数，存在伪共享条件。每步还分配多张 label 小表。`M:7918–7963` 第二遍已有并行 pack。冷数据存在时的本地链表检查见 `M:7573–7594`。 | **低风险。** 直接取本 slice 的 `destinationCounts[myRank_]` 作 kept 数，以 slice 长度减它得到 delete 数，消除两处逐粒子共享行写。保留现有 slice 顺序、非整除边界、目的 rank 前缀和 fill-end 断言。再按证据决定是否平铺并对齐计数行。若命中 10–25%，省 **1.6–4.0 s**。应单记本地 ext 扫描；不能把它算成直方图收益。 |
| **unpack***，r7 23.39 s | `M:8213–8252` 对每个常规 chunk 起 `omp parallel for static`，小 chunk 也起队。`P:2089–2125` 校验 POD 后 `new dsmcParcel`。除 M6 批量锁外，构造链还有**每粒子一次共享 ID 原子自增**。位置为 `src/lagrangian/dsmc/parcels/dsmcParcelI.H:213–236`，`src/lagrangian/basic/particle/particle.C:71–91`，`src/lagrangian/basic/particle/particleI.H:607–624`。 | **先诊断。** 按 chunk 尺寸分桶，采样 refill 等待/持锁、增块、构造、线程组开销。低风险先试小 chunk 串行或缩小 team；batched 已有 `n>4096` 分流，可作对照，见 `M:7389–7409`。若可消除时间占 10–30%，省 **2.3–7.0 s**；没有锁等待数据前，给“换池”的可确认收益为 **0 s**。ID 分段预留须另审唯一性、32 位溢出和轨迹语义。 |

**容器证据。** 上述隐式复制和链表约束可直接复核于主仓相邻只读依赖 `../OpenFOAM-v1706/src/OpenFOAM/containers/Lists/List/List.C:283–324,344–363`、`Lists/DynamicList/DynamicListI.H:141–180,186–205,255–277`（同一 `containers/` 前缀）、`LinkedLists/linkTypes/DLListBase/DLListBase.H:74–82,150–178` 和 `DLListBase.C:73–90,199–227`。项目调用入口为 `src/lagrangian/basic/Cloud/Cloud.C:646–656`。正式候选构建时核对实际采用的 v1706 模板版本；测一次 donor 地址、容量和接收方地址即可验证是否发生复制。

**M6 的架构选择。** 当前每线程已有分配、释放两只 64 槽 magazine；分配侧空时持全进程 `atomic_flag` 连取 64 槽，释放侧已满时连同当前指针回池。空闲链耗尽时，持锁线程还会申请并串写 4096 槽新块，形成首次触页。普通槽反复回池，不能等价为每粒子一次 libc `malloc/free`；非默认 RWF、溢出 vibrational 状态等可能另分配 cold 数据。8x48 全进程累计 17.46M refills，r7 为 2.40M，`vibReallocs=0`；这是进程累计次数，不能换算出迁移锁等待秒数。见 `P:47–81,261–307,1257–1323,2520–2572,2581–2607`，`src/lagrangian/dsmc/parcels/dsmcParcelI.H:612–622,820–846`，`J/8x48-C1/solver.stdout:4149–4159`。

推荐保留**单一块所有者＋有界线程缓存**。若证实争用，备选是在同一 arena 下批量移交有界空闲槽链或 slab，让 worker 在锁外消费，缺额归还公共池。比永久 thread-local arena 更容易维持跨线程释放和统一压缩。按实测 `589824/4096=144 B/槽`，双 magazine 从 64 扩到 128，即使只增加这一档，也可能多滞留 **18 KiB/线程、0.84 MiB/48t rank、3.38 MiB/节点**的槽容量，另加指针元数据。调大批次还会拉长单次持锁时间。永久私池会累积各线程历史峰值；任何分片实现都须在 trim、compact 前排空全部缓存并核对 `inUse`，见 `P:1298–1308,2221–2258` 和 `M:7447–7486`。本轮延后。

## 3. Block 2B · `build_occupancy` 的 20.33 秒增量来自哪里

| 每阶段 rank-max，秒 | 48x8-C1 | 16x24-C1 | 8x48-C1 |
|---|---:|---:|---:|
| build_occupancy | 21.59 | 29.30 | 41.92 |
| reset / count | 0.30 / 6.15 | 0.62 / 6.41 | 0.59 / 6.68 |
| reduce / fill | 3.08 / 9.76 | 3.97 / 10.31 | 5.27 / 14.53 |
| **反应追加，已含在总项内** | **3.33** | **7.29** | **14.02** |
| 其中 shift / derived | 0.84 / 2.32 | 4.20 / 3.11 | 11.29 / 4.08 |

证据为 `J/48x8-C1/solver.stdout:9041–9052`、`J/16x24-C1/solver.stdout:6016–6027`、`J/8x48-C1/solver.stdout:4061–4072`。**反应追加的最大值增加 10.69 秒，完整重建的 fill 增加 4.78 秒，count 仅增加 0.53 秒。** 各项最大值可能落在不同 rank，不能作为总增量的精确加法分解。三档反应新增粒子总量均约 935 万，但 rank 数从 48 减至 8；每 rank 的旧粒子表、移动字节和工作分布同时变化。这组对照不能单独识别 CCX 因果效应。

**完整重建的循环与同步。**

| 位置 | 实际执行 |
|---|---|
| `C:724–847` | 作废旧有效位；优先取 move ordered 和可选 appended 后缀，其次转移完整 occupancy，最后才串行遍历 IDLList 收集指针；生成逻辑 slice。三档 ordered/fallback 分别为 504/2、504/2、503/2。 |
| `C:849–937` | 独立 OMP reset 区。每逻辑线程持一张全网格索引的 lazy-zero 表。首次建表、尺寸变化重建；无 move-ordered 输入或 owner 版本变化时 `zeroAll()`，通常只清上次 active cells。随后清 active list，并调用 `setCapacity`。v1706 的 `setCapacity` 会调用普通 `List::setSize`；清成逻辑长度 0 后再次设正容量，可能重新分配。reset 实测不足 0.7 秒。 |
| `C:939–1001` | 独立 OMP count 区。每线程扫描自己的主 slice，再扫 appended slice；有效 cell 的私有计数首次从 0 变 1 时加入 active list。此处没有逐粒子 atomic。 |
| `C:1003–1103` | 持久 `totalCounts` 先由 OMP **全网格**清零，隐式 barrier 后按线程 active list 对同一全局 cell 做 atomic merge。退出并行区，再串行扫全网格两遍，先数再填 active/collision，最后串行筛 owned collision。共享 cell 的原子竞争、邻近 cell 的缓存行争用均可能存在。源码还记录了旧“稀疏清零＋并行分类”试验从 1.20 退到 2.75 秒/100 步，不能原样重推。 |
| `C:1105–1172` | 全网格前缀**已经并行**：各块求和、`single` 串行扫 O(T) 个块、各块写 offsets，中间有 barrier。随后调整粒子指针表，**每次复制整张** `nextCellOffsets`；主线程依次遍历每个逻辑线程的 active list，把其私有 count 改成该线程在 cell 内的写起点。这一段既串行，又会写 worker 首次触及的页。 |
| `C:1174–1239` | 再起 OMP 区，依原 slice 顺序用私有游标 scatter；主段先于该 slice 的 appended 段，同 cell 输出区间互斥。join 后发布有效位，统一视图释放 move 表。现有 count/fill 直接以实际 `tid` 对一个逻辑 slice，缩队时有漏 slice 风险；新实现应按逻辑 slice 派工。 |
| `C:1243–1279,1281–1389` | 多线程空 rank 单独清零 offsets 和派生表；单线程路径逐 cell 清 legacy 表、串行遍历 cloud、计算前缀、两遍生成 active/collision、筛 owned 并填平面表。OMP=1 必须保留这条入口。 |

**反应追加是另一条热路径。** `C:1835–1906,1937–1955` 明确把成功追加计入 `build_occupancy`。`C:1463–1525` 先校验 cell/owner 和追加比例；`C:1528–1595` 排序受影响 cell、统计计数、保存旧边界；`C:1597–1677` 扩容，从高地址向低地址依次 `memmove` 旧段，再按收到的原序插入新指针；`C:1680–1710` 更新 offsets，可按受影响段并行；`C:1714–1789` 串行全域两扫、筛 owned，必要时更新已物化 cell 表。**日志的 `shift` 同时含 resize、搬移和新指针定位/写入**，不能把 11.29 秒全部归给 `memmove`。见 `C:1792–1804`。

**推荐依次实现三项。**

1. **跳过无成员变化的 derived 重建，优先级最高。** 当进入追加前派生表有效、owner 版本相同，且每个 affected cell 追加前已有至少两个粒子，三张 active/collision/owned collision 表的成员和顺序均不变。沿用现成的 `nKeptZero/nKeptOne`，仅跳过 `C:1714–1768`，继续更新 offsets 和 materialized 表。条件不能证明时执行原路径。三个 C1 的两项计数均为 **0**；8x48 的 4.08 秒 derived 是直接可检验的机会，按消除 75–95% 估 **3.1–3.9 s**，48x8 对应 **1.7–2.2 s**。条件应限于已有有效快照的反应调用，勿泛化给共享 append 函数的其他调用者。
2. **复用全局计数作 fill 游标。** 在各前缀块最后一次读取 `totalCounts[i]` 后，将该元素改写为 cell 起点；后续按原线程序消费它，去掉 `C:1156` 的全表分配与复制。前提是保存当前 count 后再覆盖，并保留 `occupancyCellOffsets_` 给全部消费者。下一轮在 `C:1020–1028` 已全清。另将 count/fill 改为覆盖所有逻辑 slice 的 `omp for`。先不改变 cell 内顺序和 atomic merge。若省 fill 的 10–20%，8x48 约 **1.5–2.9 s**；同时少一张 **22.21 MiB/rank** 临时表。
3. **对 11.29 秒 shift 做有界试验。** 先拆分扩容复制、实际移动字节、插入定位三项。若搬移主导，保留老表，按**源下标从高到低**分 tile，每 rank 共用一块如 4 MiB 的 scratch。一个 tile 内先并行读到 scratch，barrier 后按已算偏移写互斥目标区，再 barrier 进入下一低位 tile；全部旧段就位后按原序填新粒子。小移动沿用串行路径。直接对重叠段做 `omp for memmove` 会覆盖尚未读取的源。若净省 shift 的 25–50%，8x48 约 **2.8–5.6 s**；48x8 原项仅 0.84 秒，应按字节阈值旁路。此项作为第二批消融，不能凭 8x48 外推其余两档。

**内存边界。** 实际网格是 **5,822,470 cells**，`label=32`，依据 `J/8x48-C1/solver.stdout:9,509–520`。新增一张稠密 `label[nCells]` 成本为 **22.21 MiB/线程**；8/24/48t 分别为 **177.7/533.1/1066.1 MiB/rank**。每节点均为 192 个 worker，全部触页即 **4.16 GiB/节点**；网格增至当前十倍即 **41.6 GiB/节点**。现存 lazy 表是虚拟预留、按触页驻留，不能把虚拟容量直接加到 RSS。首批方案新增的网格级每线程缓冲为 **0**。4 MiB 的 tile 为 **每 rank 共用**，三档分别增加至多 **96/32/16 MiB 每节点**，不会随网格十倍增长。建议延后 owned-only CSR：公共 accessor 直接以全局 cell 查相邻 offsets，普通路径还支持 foreign、空 rank 和 DLB 前后状态，单把循环换成 `ownedCells` 会留下错误区间。见 `src/lagrangian/dsmc/clouds/dsmcCloud.H:221–239,1333–1373`。

## 4. 实施顺序、改动面与验收

| 顺序 | 交付与独立 A/B 开关建议 | 文件 |
|---|---|---|
| **P0 必做** | 默认关闭的采样诊断。按 regular/batched/output、rank、chunk 尺寸区分。记录 shrink 次数/字节、kept 扩容、摘链与释放、refill 等待与持锁、反应搬移字节。锁统计用线程私有累计，在区外汇总；正式计时保持 `profileDetail false`。 | `M`、`C`；测 arena 内部才改 `P`。 |
| **P1 必做** | `replicatedMeshMigTakeNoShrink`、`reactionOccupancySkipStableDerived`，分别与 C1 单独对照。原 `replicatedMeshMigTakeOrdered`、`reactionOccupancyAppend` 继续作上层开关。 | `C`，若将无 shrink 限定于普通迁移调用则同时改 `M`。 |
| **P2 必做** | `replicatedMeshMigLocalClassifyCounts`、`dsmcOccupancyReuseCountCursor`。两项都不增加网格级 scratch。 | `M`、`C`。 |
| **P3 依 P0 结果** | 依次试 `replicatedMeshMigIndexedReceive`、`reactionOccupancyTiledShift`、批量 cache 失效、小 chunk 缩队。真实 unlink 后并行析构、分片 slab、ID 批量预留、owned-only CSR 延后。 | 前四项可限于 `M`、`C`；allocator 备选才涉及 `src/lagrangian/dsmc/parcels/dsmcParcel.{C,H}`，ID 接口还涉及 `src/lagrangian/basic/particle/particle.{H,C}` 或 `particleI.H`。 |

以上开关均为**建议新增、默认关闭**。首批可利用现有参数、函数体和调用上下文，不必改变 `dsmcCloud.H`、`dsmcReplicatedMesh.H` 或类布局。若为跨步 scratch、owner epoch 或新接口引入成员，则把对应 `.H` 明列入改动面；按既有顺序全编 8 目标，核 6 件产物、3 个绝对路径 `-help`、SHA 和加载路径，实际加载 `liblagrangianFunctionObjects.so` 时一并重编。冻结入口见 `doc/worklog/v2506/plan/opt-500w-v114/20261211-phase1-dlb-ctrl.md:17–25,91–98`。

**WSL 专项与 bjm8 验收设计。**

- **顺序与守恒。** 以已有 `zb-cylinder-react-validate` 的独立算例副本跑 2/4 MPI ranks × OMP 1/2/4/8，三处线程配置与绑核域宽一致。已有 smoke 将三者锁为 1，只能复用入口，不能用其现有结果证明多线程正确。覆盖 0、1、`T−1/T/T+1` 粒子、空 rank、非整除 slice、双槽多 chunk、单向大流量和反复往返。每个迁移边界比较发收全局相等、每个有效载荷恰好一次、owner 正确、链表正反遍历与 `size()` 一致。固定输入下逐 cell 比较指针所代表的粒子序列、active/collision/owned 列表和 offsets 哨兵。跨进程比较用测试有效载荷标记；flat POD 不保留原 `origProc/origId`。见 `worklog/log/opt-500w-v114/scripts/smoke.sh:9–33`，`P:2080–2085`。
- **竞态与生命周期。** 对同一输入复跑，覆盖反应前 `0→1`、`0→多`、`1→2`、`≥2→更多`、末 cell、已物化 occupancy、电子种类 fallback、追加超阈值、控制器晚失效。插入 DLB 换主、batch 间 compact、输出及重启，检查旧指针、双删和遗漏 slice。对逻辑 slice 专门模拟实际 team 较小；以 ASan/UBSan 查越界和 UAF，以支持 OpenMP 的竞态工具或独立内核压力测试核共享写。`J/8x48-C1/solver.stdout:4072` 显示已有生产日志的详细 append 校验次数为 **0**，不能代替这些用例。
- **内存上限。** WSL 对 scratch 单独断言 `≤4 MiB/rank`，对 no-shrink 另设并记录允许滞留的 slack 字节，超出走原路；重复 DLB/compact 后检查槽数和 RSS 有无持续上升。bjm8 三档 C1 对照为 **59.40/34.96/24.53 GiB/节点**，实际采集取逐臂 `memory.current` 样本最大值，可能漏掉短暂双表峰。候选同时报两节点采样值、应用内瞬时新旧数组字节和 allocator 高水位；5000w 只做尺寸、溢出和上界推算。见 `worklog/log/opt-500w-v114/scripts/bjm8_p1_ctl.py:647–649`。
- **性能归因与冻结判据。** 先在 WSL 做同一输入、同一 owner 的单项消融，再在 bjm8 同节点以 **Phase 1 C1** 对 Phase 2 候选跑三档 500 步，保留原 DLB 参数、MPI 次序及站点入口。按 rank 报 ns/粒子、复制/搬移字节、锁等待、DLB 轨迹，最终看 `clock 10→490` 和整步 wall；若要证明 CCX 因果，另以固定 rank 工作集和线程数比较同 NUMA 内不同 L3 放置。物理验收沿用已冻结口径：500w 粒子 `<0.05%`、能量 `<0.02%`、末步及 50 帧累计碰撞 `<0.20%`，50 帧 `stuck_max=0`；本地 1.95M 能量 `<0.05%`。§35 P0 对账差继续作诊断。**上述分项省秒数和 scratch 设计预算均未实测，不替代冻结判据。**