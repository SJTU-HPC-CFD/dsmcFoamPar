# Phase 2 只读交叉预审

**结论：P2-1、P2-3 的核心等价性成立。P2-2、P2-4、P2-5 应补齐下列实现条件和验收反例后再冻结。P2-6 保留为独立消融项。** 本轮仅核对本地计划、源码及既有日志，未修改文件、构建、运行求解或执行 SSH。

源码行号相对于 `.worktrees/opt-500w-v114/src/lagrangian/`，容器行号相对于 `../OpenFOAM-v1706/src/OpenFOAM/containers/Lists/`。下文“计划”指 [Phase 2 草稿](/home/superxcx/code/OpenFoam/OF-1706/hyStrath_dlb/doc/worklog/v2506/plan/opt-500w-v114/20261211-phase2-mig-occ-opt.md)。

## 1. 实际调用链

| 路径 | 入口与分流 |
|---|---|
| 常规迁移 | `evolve()` 在 move 后按迁移周期调用 `migrateParticlesByCellOwner()`，或走 `migrateBegin()` / `migrateFinish()`。启用 flat 时，`migrateBegin()` 也转入同步 `migrateByOwner()`。经 extended 检查后才进入常规 flat，完成分类、打包、删除、`Alltoall`、按源和 chunk 解包挂链、粒子数 gather、接管有序表。`dsmc/clouds/dsmcCloud.C:4450–4491`、`dsmc/replicatedMesh/dsmcReplicatedMesh.C:7699–7729,7833–8049,8169–8350,8811–8819` |
| DLB 与流式迁移 | DLB 换主后设置迁移上下文。满足 flat、多 rank 和批量预算条件时，提前分流至 batched，其尾部也调用 `takeMoveOrderedParcels()`。常规流式回退读取 framed stream，尾部调用 `setMoveOrderedParcels()`。`dsmc/replicatedMesh/dsmcReplicatedMesh.C:5606–5627,7386–7439,7518–7534,7707–7724,8483–8495,8715–8751` |
| Occupancy 重建与反应追加 | 常规迁移后执行 `buildCellOccupancy()`。碰撞前保存 flat 快照状态，碰撞后有反应才调用 `updateOccupancyAfterReactions()`，通过 guard 后用追加后缀更新。控制器使成功追加的视图再次失效时重建。常规步的 DLB 在这之后，换主后再次重建。`dsmc/clouds/dsmcCloud.C:4487–4491,4521–4562,4586–4604` |

## 2. 六项反例与开工条件

### P2-1 · `replicatedMeshMigTakeNoShrink` — 容器语义通过

- **计划主张与证据**（计划 L44–47）。目标 `List::size()` **等于 donor 的逻辑长度**。`DynamicList(n)` 分配 `n` 槽后把基类长度置零，`setCapacity()` 分配后恢复逻辑长度，`setSize()` 最终写入逻辑长度。`List::transfer(List&)` 释放目标旧数组，接管 donor 的 `size_` 和 `v_`，再把 donor 两者置为 `0/nullptr`。随后 `clearStorage()` 在空指针上执行 `List::clear()` 并归零 `capacity_`，因此没有二次释放，目标遍历也不会进入 slack。普通 `List` 析构只释放指针数组，粒子仍由 cloud 链表持有。`DynamicList/DynamicListI.H:35–46,140–159,185–205,254–275`、`List/ListI.H:124–134,163–174`、`List/List.C:270–276,343–362`。
- **影响与修法**。显式选择基类重载，紧接着 `clearStorage()`，期间不读取或复用 donor。slack 护栏用宽整数算字节。验收覆盖 `size=0<capacity`、`size<capacity`、护栏回退及 donor 清空后再分配，并确认目标末切片等于接管前逻辑长度。改在公共 `take` 内会同时命中常规 flat 和 batched，两条路径各记命中和滞留字节。`dsmc/clouds/dsmcCloud.C:5019–5050`、`dsmc/replicatedMesh/dsmcReplicatedMesh.C:7520–7528,8331–8341`。

### P2-2 · `reactionOccupancySkipStableDerived` — 只跳三张表，明确快照时点

- **计划主张与证据**（计划 L49–55）。当输入合法、旧快照完整、owner 未变且所有受影响 cell 已有至少两个粒子时，`count>0`、`count>1` 和 owner 筛选结果均不变，三张升序表可以复用。`C:1714–1768` 只修改这三张表。offsets 含末尾哨兵必须继续更新。已物化表继续更新受影响 cell，未物化表通过 getter 懒构建。当前类型没有 `cellOccupancyActiveValid_`，实际状态由 flat 有效位、完整性和物化位表示。`occupancyCountsOwnerVersion_` 服务于线程计数表复位，下一次重建仍按上一次 build 的 active 集清理。`dsmc/clouds/dsmcCloud.C:871–931,1571–1595,1680–1789,1963–2001`、`dsmc/clouds/dsmcCloud.H:220–247`、`dsmc/clouds/dsmcCloudI.H:116–125`。
- **反例与修法**。若追加前就地检查 `occupancyOrderedParcelsValid_`，正常新增粒子已经清掉该位，优化会一直旁路。以**碰撞前**快照为准，保留现有结构 guard，并约束只从反应调用启用。owner 变化即使发生在未受影响的 collision cell，也足以让 `ownedCollisionCells` 过时。现有 DLB 先写 owner、后递增计数，单读 `rebalanceCount + autoRebalanceCount` 无法证明任意调用点的 owner 稳定。当前 `evolve()` 中反应追加早于 DLB，冻结此调用范围即可。非法 cell 或外来 owner 继续 fatal，超过 10% 的追加在写表前返回 `false` 并由调用方全重建。保留零新增、含 `e-`、guard 失败、晚失效回退，以及成功后的有效位和追加后缀处理。`dsmc/clouds/dsmcCloud.C:1465–1525,1856–1912,1952–1955,3259–3276,4521–4562,4586–4604`、`dsmc/replicatedMesh/dsmcReplicatedMesh.C:4633–4646,5690–5698`。

### P2-3 · `replicatedMeshMigLocalClassifyCounts` — 合法输入下恒等

- **计划主张与证据**（计划 L58–60）。每个 slice 元素无条件给一个目的 rank 加一，随后只进入本地保留或远端删除之一。循环内没有 `stuck`、跳过项或待删除标志过滤，因此 `kept=destinationCounts[myRank_]`、`deleted=end-begin-kept` 恒成立。move 淘汰的粒子在交接 surviving view 前已摘除。需迁移的 stuck、tracked 或超限振动态粒子由 extended 检查分流。`dsmc/replicatedMesh/dsmcReplicatedMesh.C:7573–7594,7827–7858,7918–7961`、`basic/Cloud/Cloud.C:1400–1421`、`dsmc/parcels/dsmcParcel.H:1358–1361`。
- **影响与修法**。非法 cell 或 owner 会在原实现索引时越界，无法作为两个计数分叉的合法反例。可按计划派生计数，保留 pack 的三类终点断言。负样本若要求明确报错，把 cell 检查放在**第一次** owner 索引前，包括可能先执行的 cold/extended 扫描。已有 DLB owner-map 校验可覆盖换主出的坏 owner，但无法校验粒子的 cell。`dsmc/replicatedMesh/dsmcReplicatedMesh.C:1734–1757,4689,7581,7843–7847,7947–7959`。

### P2-4 · `dsmcOccupancyReuseCountCursor` — 可原位复用，必须按逻辑 slice 验收

- **计划主张与证据**（计划 L63–69）。两遍派生表和块求和均先消费 `totalCounts`。最后一次读计数在第二遍前缀扫描。先保存 `count`，以累计值 `acc` 写该 cell 的 cursor，再推进 `acc` 并写 `offsets[i+1]`。后续串行扫描读取的是**私有 slice 计数**，只需以复用后的全局数组代替 `nextCellOffsets` 作游标。下一次线程重建会全清该数组。`dsmc/clouds/dsmcCloud.C:1014–1040,1045–1096,1112–1172`。
- **反例与修法**。旧 count、fill 是独立 OpenMP 区且以实际 `tid` 只处理一个 slice。请求 4、count 实得 2、fill 实得 4 时，后两个 slice 会用未经分配的游标写入，可能覆盖前段或越界。新实现必须让 reset、count、游标分配和 fill 全部以逻辑 slice 为下标。count/fill 都用 worksharing 覆盖全部 slice，串行游标分配按 slice 升序，每个 slice 仍先写主段、再写追加段。这样保持满队旧序。缩队样本用**串行逻辑切片参考序列**验收，核对逐 cell 序列和 offsets 首尾，覆盖 count/fill 实际队宽不同的情况。`dsmc/clouds/dsmcCloud.C:883–928,942–999,1158–1229`。

### P2-5 · `replicatedMeshMigIndexedReceive` 与批量失效 — 两处边界须写进计划

- **索引接收**（计划 L71–75）。`Alltoall` 返回的是 `uint64_t` **字节数**。`setCapacity()` 保留旧逻辑长度，直接写 `kept[oldSize+j]` 会在 `FULLDEBUG` 越界。沿用实际接收的源集合，先校验字节整除，再以宽整数有界累计记录数并检查 `label` 上界。在首个数据请求前至多精确扩容一次。每个非空 chunk 由主线程记录已提交尾部并 `setSize(base+nChunk)`，worker 只写该段，join 后按原序挂链。`base` 跨源单调推进，接收完成后核对已提交总数、`kept.size()` 与 cloud 大小。源码本身跳过自发及零字节源，双槽按源内 posting 顺序消费，无需为零 chunk 暴露新槽。MPI/解包 fatal 保持终止语义，不能从部分写入的 chunk 切换到旧路径续收。`dsmc/replicatedMesh/dsmcReplicatedMesh.C:8020–8049,8094–8116,8169–8302,8321–8347`、`DynamicList/DynamicListI.H:140–159,185–205`、`UList/UListI.H:95–109,165–172`、`dsmc/parcels/dsmcParcel.C:2089–2110`。
- **批量失效**（计划 L75）。已追到实际编译的 worktree 基类。`deleteParcel` 判空后调用 `deleteParticle`，基类只摘链并析构。链表摘除只更新链和长度，粒子析构、cold 数据销毁及 arena 归还链路均无 traversal cache 读者。常规 flat 的连续循环可在**首个非空项**走原删除接口，其余按原序调用基类删除，空批不触发。该结论限于这段循环。Batched 在轮间会拿 `kept` 和未删尾部执行 compact，提前暴露未来轮的未初始化槽会破坏活指针清单。流式路径的入站字节也不能按 POD 记录数换算。首批将两项限制在常规 flat 分支。`dsmc/clouds/dsmcCloud.C:3246–3256,3281–3284,5090–5096`、`basic/Cloud/Cloud.C:645–656`、`dsmc/parcels/dsmcParcel.H:1250–1261,1358`、`dsmc/parcels/dsmcParcel.C:138–142,2581–2607`、`dsmc/replicatedMesh/dsmcReplicatedMesh.C:7427–7478,8038,8720–8735`。

### P2-6 · `reactionOccupancyTiledShift` 与 ABI — 可纯 `.C`，需选定状态归属

- **搬移反例与修法**（计划 L80–83）。同一右移区间中，低 tile 提前写回可以覆盖高 tile 尚未读取的源。旧实现以非负累计偏移从高到低搬移。保留这一顺序，按等偏移区段切片，或在跨段 tile 中保留每个子段的目标映射。`resize` 在启队前结束。一个 team 走统一的 tile 循环，每个 worker 都到达读完和写完两道同步点，空子区间也参加同步。以 worksharing 按实际队宽分配，join 后才按原序插入新粒子。`dsmc/clouds/dsmcCloud.C:1571–1577,1599–1676`。
- **scratch 与开关**。函数内可变 `static` 会被所有 cloud 共用，本项目已有的文件级反应开关和 `e-` 标志也会让首个 cloud 决定后续实例的行为，且追加计时状态可相互覆盖。P2-6 可用单次调用的堆 scratch，由调用线程分配、team 共享，故无需改 `.H`。当前求解器每进程单 cloud，若将并发多 cloud 纳入契约，需同时处理既有反应状态，并以 rank 级额度或并发旁路维持 4 MiB/rank。P2-1、2、4、6 的开关在 cloud 侧，P2-3、5 在 mesh 侧。**六项均无条件要求改 `.H` 的情形不存在。** 若要求启动读一次，可在 `.C` 按实例缓存，随构造/析构注册回收，在串行入口取状态后传给 worker。入口每次读一次字典虽避开内循环，仍是逐调用查字典。若选择直接成员缓存或跨步复用的成员 scratch，就分别修改 `dsmcCloud.H`、`dsmcReplicatedMesh.H`，触发 8 目标全编。开工前明确开关是启动快照还是支持热更新。`dsmc/clouds/dsmcCloud.C:1394–1440,1809–1825,3546,4063,4247–4248`、`dsmc/replicatedMesh/dsmcReplicatedMesh.C:558–561,662–669,2276–2284`、`doc/ops/baseline.md:7–9`。

## 3. 改动范围、构建和验收

- **文件范围**。业务首批限 `dsmc/clouds/dsmcCloud.C`、`dsmc/replicatedMesh/dsmcReplicatedMesh.C`。另按计划修候选控制器的 `other_residual` 断行解析，并用交错日志和缺失数值负样本验证。现存控制器硬编码 Phase 1 候选与运行目录，Phase 2 入口须先改身份。若入口变更，同步站点卡与路由表。`worklog/log/opt-500w-v114/scripts/bjm8_p1_ctl.py:24–35,303–305,350–358,1059–1069`、`doc/ops/sites/index.md:8–12`。
- **WSL 门禁**。在隔离 worktree 使用 `bash doc/scripts/build-worktree.sh -j 8` 和 `source doc/scripts/env-worktree.sh`。现有专题全编入口为仓根下 `bash worklog/log/opt-500w-v114/scripts/local_build.sh pre`、`bash worklog/log/opt-500w-v114/scripts/local_build.sh post`，按依赖顺序覆盖 8 目标及 6 件 `ldd`、SHA、3 个绝对路径 `-help`。若运行加载 `liblagrangianFunctionObjects.so` 且改了相关头文件，一并重编和核实映射。现有 `smoke.sh` 只覆盖 2 rank × 1 线程、40 步。M1–M4 用独立副本，核心求解命令为 `mpirun -np <2或4> "$FOAM_USER_APPBIN/dsmcFoam+"`。三处线程/绑核宽度一致，replicated mesh 禁用 `decomposePar` 和 `-parallel`。解析器离线入口是 `python3 worklog/log/opt-500w-v114/scripts/bjm8_p1_ctl.py --self-test`。`doc/ops/sites/local-wsl.md:11–15,23–27,35–42`、`worklog/log/opt-500w-v114/scripts/local_build.sh:5–36`、`worklog/log/opt-500w-v114/scripts/smoke.sh:9–40`、`doc/worklog/v2506/plan/opt-500w-v114/20261211-phase1-dlb-ctrl.md:17`。
- **已有基线与上机门禁**。已核 worktree `HEAD=a606c70e`，`src/`、`applications/` 相对 HEAD 的 diff SHA-256 与 Phase 1 补丁一致。`bjm8` C1 构建 Job `6487092`，500 步 Job `6487216`。`48x8 / 16x24 / 8x48` 的 `clock 10→490` 为 `342 / 420 / 493 s`，采样峰值 `59.40 / 34.96 / 24.53 GiB/节点`。C2 走站点卡的 16 核计算节点隔离候选构建与两节点独占 `mpirun` 入口，核启动 `ldd`、双节点 `/proc` 映射和逐臂退出码。先过精确守恒、顺序及分支命中，再比较性能。500w 门槛为粒子 `<0.05%`、能量 `<0.02%`、末步与 50 帧累计碰撞 `<0.20%`、50 帧 `stuck_max=0`，内存不超过对应 C1 `+5%`。`doc/ops/sites/bjm8.md:14–18,36–49`、`doc/worklog/v2506/report/opt-500w-v114/20261211-phase1-dlb-ctrl-report.md:10–15,35–44,58–63`、计划 L93–107。

## 4. 待核实

- **待核实** P2-1 实际 `capacity-size` 分布及滞留字节、P2-5 净接收扩容与多源双槽覆盖、P2-6 各档实际搬移字节和 scratch 高水位。Astra 的档位耗时不能证明 `48x8` 会低于 tile 阈值。`doc/worklog/v2506/plan/opt-500w-v114/20261211-phase2-astra-explore.md:54–62`。
- **待核实** M3 是否真的命中已物化分支。普通反应新增会清 `cellOccupancyMaterialized_`，所以仅在碰撞前调用 getter 不足以覆盖该分支。用定向样本验证已物化更新和未物化后懒构建，并覆盖 `0→1`、`1→2`、`≥2→更多`、末 cell、阈值及含 `e-` 回退。`dsmc/clouds/dsmcCloud.C:1772–1789,1963–2001,3259–3276`。
- **待核实** 六项独立消融和组合收益。既有 `§35 P0` 汇总混有 batched，`unpack/append` 属于 `deser`，反应 `shift` 含扩容和插入。验收应按实际路径打命中及搬移计数。计划中的 `~15–30 s` 保留为待测假设。`dsmc/replicatedMesh/dsmcReplicatedMesh.C:7536–7549,8248–8272`、`dsmc/clouds/dsmcCloud.C:1792–1799`。