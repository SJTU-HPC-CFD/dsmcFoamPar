会话ID: 01a25121-f49c-7800-8481-e3ef73c2991d（临时会话，未落盘，不可 --resume）
过程日志: /home/superxcx/.askgpt/20261207-073149-1478776-explore-astra.log
----- GPT 的汇报 -----
**建议先做 500w 的等权／体积加权 A/B，再独立做批间压缩 A/B。代码改动先做 2A，再做 2B。** 两个会影响决策的核查结果是：旧 500w 五轮迁移中确有发送 rank 执行压缩；当前 `radialWeight` 写出条件会漏掉“存在小于 1 的权重、全云又没有大于 1 的权重”的续算场景。

以下是本地只读勘察。未改文件，未运行 SSH、编译或算例。5000w 仅按已有文档做容量换算。下文 `D/` 指 `src/lagrangian/dsmc/`，`R` 指 `D/replicatedMesh/dsmcReplicatedMesh.C`，`C` 指 `D/clouds/dsmcCloud.C`，`P` 指 `D/parcels/dsmcParcel.C`，`W` 指 `doc/worklog/v2506/todo/memory_opt.md`，`H` 指 `.claude/worktrees/project-overview-0c5054/results/`。

## 第一批 · 500w 零代码配置

### 1. 初始分区

| 检查项 | 源码结论 |
|---|---|
| 入口与默认值 | in-solver fill 先 `initialize()`，再按 owner 填粒。`replicatedMeshDecompMethod` 源码默认 `block`，归档的 500w 模板为 `metis`。`replicatedMeshInitialVolumeWeights`、`replicatedMeshInitialNodeMemoryBalance` 均默认 `false`。多 rank 下体积权重要求 `metis`，节点均衡又要求体积权重；单 rank 开节点均衡直接报错，单开体积权重则走单 rank 提前返回。`C:5434,5452`，`R:1396,1402,1413,2233,2247,2312`，`H/memtest-20261125/template_copies/controlDict.template:75`。 |
| 只开 VolumeWeights | r0 验证每格体积有限且为正，按原 cell 顺序生成 `1+floor((Vᵢ/ΣV)×(INT32_MAX−Ncell))` 的 `idx_t` 顶点权重。METIS 固定 seed 42，等目标份额，广播 owner。自动打印 `Initial METIS: volumeWeights=… edgecut=… weightSum=… wall=…` 和逐 rank 的 `cells/volumeFraction/weight`。无节点内存采样。`R:1583,1592,1615,1653,1822,1845,1853,1880`。 |
| NodeMemoryBalance 的完整参数 | 字典前缀为 **`replicatedMeshInitialNodeMem`**，后缀及默认值为 `BytesPerParcel=200`、`BytesPerCell=950`、`ToleranceGiB=4`、`MaxMetisCalls=3`、`MinImbalanceGiB=16`、`MaxShift=0.15`、`Particles=0`、`TestRanksPerNode=0`、`TestAvailableGiB` 缺省为空。`nmTestAvailGiB` 是局部变量名。字典检查包括 `MaxMetisCalls∈[1,10]`、`0<MaxShift<1`、正的粒子系数及非负的 cell 系数。`R:1425,1436,1452,1461`。 |
| 节点判定 | 所有 rank 过 barrier、读 `/proc/meminfo`、两次 Gather。r0 按主机分组，各节点取该节点 rank 样本中最小的 `MemAvailable`；测试数组按节点覆盖使用值，长度必须等于节点数，值有限且非负。粒子数优先取显式 `Particles`，其次取已有全云，再尝试由 meshFill 的 `ΣnV/nParticles(cell)` 预测。单节点或粒子数未知也会 no-op。`R:986,992,1013,1077,1125,1146,1156,1191,1221,1231,1533,1555,1560`。 |
| 死区与激活 | 对两个各 4 rank 的节点，实测差 **严格 `<16 GiB`** 时 `decision: inactive`，打印 `METIS called without tpwgts`，分区与只开体积权重相同。仍有测量、预测和日志开销。激活后首轮按粒子项给份额，默认每节点限于 `0.425…0.575`；后续按 `Fₙ=Aₙ−cPₙ−dCₙ` 修正，选预测剩余内存差最小的一轮。`MaxMetisCalls=1` 时 cell 项只进报告。`D/replicatedMesh/dsmcInitialNodeMemBalance.H:194,199,209`，`R:1207,1248,1265,1295,1680,1782,1810`。 |

**生产 A/B 先测 VolumeWeights。** 对均一密度、恒定每模拟粒子分子数的 meshFill，平衡体积有直接依据。旧 500w 同模板 **4×8** 启动实验中，最重 rank 初填从 5,043 万降到 3,641 万，首步最高 RSS 从 24,899 降到 20,838 MiB。这个结果支持重测，不能外推成 r3 **8×48** 的收益。两臂均开 `replicatedMeshInitialVolumeDiagnostics`，记录 owner、初填及步 1–29 的逐 rank 粒子/RSS、步 30 迁移和节点峰。换分区会改变按 rank/cell 取种子的填充历程，使用既有物理比较口径。`W:1330,1335,1340,2288`，`R:1583,1845`。

再加一臂 **VolumeWeights + NodeMemoryBalance，真实采样**，验证 `measured/used`、`decision` 和 owner。干净、同构并不能保证实测差小于 16 GiB。建议在 **50w** 补一组 `replicatedMeshInitialNodeMemTestAvailableGiB (128 148)` 走 ACTIVE 分支，真实双节点保留 `TestRanksPerNode=0`；若冒烟只有一台主机，可显式构造两个虚拟节点。模拟值只改变模型输入，可验证目标方向、上限和 chosen call，不能作为真实压舱削峰证据。500w 首轮无需为模拟值另开三次性能重复。`R:1156,1191,1254,1536,1782`。

**200/950 暂不改。** 200 是旧版首步 HWM 的经验边际斜率，包含槽外成本；152 是 r3 的对象尺寸。950 是每个 **owned cell** 的模型系数，旧记录甚至给过 500w 约 1300。r3 的 owned volFields 改变了内存归属及写盘生命周期。若 `c` 偏大，未限幅时给内存较宽裕节点的偏移偏小；`d` 偏大则会在后续迭代过度惩罚 owned cells 多的节点。死区内二者均不改变 owner，触及 `MaxShift` 也会掩盖系数差异。应以 r3 **初填／首步** 逐 rank 的粒子数、owned cells 和增量 RSS 拟合，再评估系数；不能直接令 `c=152`，也不能从写盘降幅推出新 `d`。`W:2282,2324,2362,3087,3090`，`R:1207,1265,1765`。

### 2. 批间压缩

**旧五轮日志中的 0 是 rank 0 的局部计数。** Job `6141125` 的 N1 臂用了默认压缩阈值：r0 发出 3,839,343 粒、收到 10,584,994 粒，作为净接收方从未进入压缩；同次 r2、r7 **各执行两次**，分别归还 2.23、1.86 GiB。N2、N3 同样各有四次。旧试验的实际结果是节点峰仅降约 0.5 GiB，DLB wall 从 3.76 增至 4.48 s。若所指是另一份 r3 stdout，仅凭其中 `rank 0 between-batch compactions 0` 无法判定全局事件数。`H/batchcompact-20261204/scripts/suite-batchcompact.slurm:10,165`，`H/batchcompact-20261204/data/big/mem-500w.md:155,157,189,221`，`W:2551`，`R:7832,8236,8301`。

触发条件可以逐 rank 核算。设 `K=arenaSlotCapacity`，`F=arenaFreeSlotsApprox`，`U=K−F`，`I=此 rank 后续轮仍待接收粒子数`，则

\[
E=F-\lceil \mathrm{TrimRetainFraction}\,U\rceil-I,\qquad
E\ge\max\!\left(4096,\left\lfloor\frac{\mathrm{MinFreeMB}\,2^{20}}{\mathrm{sizeof(parcel)}}\right\rfloor,\mathrm{MinFreeFraction}\,K\right).
\]

还要求处于 DLB batched 路径、净发送、当前轮不是最后一轮；通过此式后仍须有可释放的 mmap 块，满足搬移上限、VMA 限制、无 pending async、缓存视图已失效且 spans 覆盖 live cloud。`C:3739,3757,3841,3855,3945,3964`，`P:213,826,975,995`，`R:7832,8108,8453`。

500w 约 1.458 亿活粒，均分约 **1,823 万/rank**；按 4096 槽约 4,450 块。历史重 rank 约 **3,760 万粒、9,200 块**。r3 的 256 MiB 门槛是 **1,766,022 槽**；当容量接近上述两档时，12.5% 门槛分别约 **228 万、471 万槽**，还要先扣 5% 在用槽和后续收量。总粒数或批次数均不足以倒推出某一轮的 `E`。`W:993,1003`，`P:109,213`，`C:3748,3765,5242,5314`。

| 500w 配置 | 批间开关 | 每目的地每轮 MiB | MinFreeFraction / MinFreeMB / MaxMoveMB | 用途 |
|---|---:|---:|---|---|
| A / B | off / on | 256 / 256 | `0.125 / 256 / 2048` | r3 默认阈值单变量比较；历史已有发送方触发证据。 |
| A′ / B′ | off / on | 64 / 64 | `0.025 / 32 / 256` | 缩比功能和代价对照。flat 每目的地每轮最多 559,240 粒，32 MiB 约 22.1 万槽，256 MiB 可搬约 176.6 万粒/事件。两臂同步改 batch 才能分离增加通信轮数的代价。 |

实际键为 **`replicatedMeshDLBMigrationBatchMB`**，默认 256、限于 `[0,1024]`；题中的 `replicatedMeshDlbMigrateBatchMB` 不参与读取。共同固定 `replicatedMeshFlatTransfer true`、`replicatedMeshAutoDLB true`、`replicatedMeshDLBForceSteps (30)`、60 步、`replicatedMeshDLBMinRemainingSteps 10`、8×48。`replicatedMeshDLBMigrationBatchRecordsTest` 默认 0，非零可覆盖 flat 每轮记录数。批间键前缀为 `dsmcParcelArenaCompactBetweenBatches`；它默认关，开启即可启用 mmap。`dsmcParcelArenaCompactAfterRebalance` 默认关，历史对照显式开；建议两臂均显式开、共同保留 `dsmcParcelArenaTrimRetainFraction 0.05`。轮末重建 occupancy 后的压缩会与批间压缩争用同一批可归还块，需分别记账。`R:2614,2686,2701,2788,5815,7589,7716`，`C:5236,5252,5277,5327,6903,6926`，`H/batchcompact-20261204/scripts/suite-batchcompact.slurm:140`。

**没有只凭字典就保证 `>0` 的参数组。** 强制步 30 不能保证指定 rank 的迁出量、下一轮收量或可归还的块。功能臂用 `dsmcParcelArenaCompactVerify true`、`replicatedMeshDLBMigrationVerify true`，收集全部 rank 的 stderr，要求 `Σevents>0`，并交叉核对 `ran=1`、`bytesReturned>0`、`listOk=holdersOk=1`；要验证活指针重映射，再核对 `moved>0`。若为零，先核对开关生效、`rounds`、各净发送方 `out/in` 和 `skip`，再用缩比臂。无事件的一跑不能计为已验证压缩。4a 是输出前零迁移快路，4c 是 processor 写网格／寻址，4d 是恒定 `nParticles` 表示，都没有取代步 30 的 batched 入口。各臂固定相同 P3 开关，压缩实验也固定初始分区；同时打开 VolumeWeights 可能减少原来的净发送量。`R:8110,8142,8236,8326,8453`，`C:3815,3899,4165`，`W:3091`。

## 第二批 · 本仓代码方案

### 2A. 初始 METIS 仅 r0 建图

**推荐只移动四个 CSR 数组的分配和填充，保留每 rank 的 `part` 和原广播。** 无须增加长期运行开关，可用 r3 与候选两个构建做 A/B。备选是直接广播到 `cellOwner_`，还可少一份 `4N`，但会合并 METIS 输出与持久 owner 的生命周期，并扩大失败路径和 ABI 假设；本轮先不合并。`R:788,1485,1502,1577,1880`。

设 `N=nCells`、`F=nInternalFaces`。下表为**每个非根 rank** 的数组载荷，单位 MiB。500w 历史网格 `N=5,822,470、F=17,436,837`；5000w 列由已有面数和边界面数换算，仅作纸面量级。`H/mesh-renumber-20261118/worklog.md:62`，`doc/worklog/v2506/plan/sec34/20261206-sec34-phase3-arch-astra.md:31,54`。

| 数组及位置 | 元素、字节公式 | 500w / 5000w | 候选生命周期 |
|---|---|---:|---|
| `cellDeg`，`R:1502` | `label`，`4N` | 22.21 / 186.09 | r0 统计度数，前缀和完成即可释放 |
| `xadj`，`R:1508` | `idx_t`，`4(N+1)` | 22.21 / 186.09 | r0 保留到最后一次 METIS 调用 |
| `adjncy`，`R:1513` | `idx_t`，`8F` | 133.03 / 1118.50 | 同上，保持内部面顺序与双向插入顺序 |
| `off`，`R:1514` | `label`，`4N` | 22.21 / 186.09 | r0 填完邻接即可释放 |
| **四项合计** | **`12N+8F+4`** | **199.67 / 1676.78** | **7 个非根合计 1.365 / 11.462 GiB 启动瞬态** |
| `part`，`R:1577,1880` | `idx_t`，`4N` | 22.21 / 186.09 | **节省 0**；全 rank 保持有效接收缓冲，复制到 `cellOwner_` 后释放 |

容易重复计入的对象：

- `faceOwner/faceNei` 是引用。所谓 `vwgt` 在本函数实际叫 `weights`，`List<idx_t>`、`4N`，原本就只在 r0 按需分配；所谓 `cellVol` 是指向 `mesh_.cellVolumes()` 的指针，可能物化 `8N` 的 mesh 缓存，未创建同名临时副本。两者的非根节省均为零。`R:1498,1588,1592,1611,1659`。
- 节点模型的 `cellExpected` 是 r0 可选 `vector<double>`、`8N`，显式给 `Particles` 时不建；`partNow` 是每次评估的 `List<idx_t>`、`4N`，`iterParts` 保留各成功轮的 `4N` 快照直到选出最佳轮。另有逐 rank 的 `tp/w`、`cellCounts/rankVolumes/rankWeights`，逐节点的 `cells/vol/parcels`、shares 和迭代记录，及 Gather 的 `64R` 字符、`2R` 个 `long long` 根接收缓冲。这些都不属四数组收益。METIS 内部工作区也仍在 r0。`R:958,996,1077,1318,1553,1688,1710,1723,1770,1810,1835`。

**collective 顺序是主要实现风险。**

1. 所有 rank 同读配置、检查范围。仅 r0 分配并填 CSR。保留 `R:1524` 的 `dsmcMemProfile::mark` 在 root 分支**外**；启用 profile 时它内部调用 `MPI_Allgather`，移入 r0 会死锁。早先 mesh 页共享的 `MPI_Comm_split_type` 和可选 CSR 验证 `Allreduce` 也保持原调用位置。`D/clouds/dsmcMemProfile.H:32`，`D/clouds/dsmcMemProfile.C:140`，`D/replicatedMesh/dsmcMeshPageShare.C:326`，`R:2291,2298`。
2. NodeMemoryBalance 开启时，全 rank 同序执行 `Barrier → Gather(host) → Gather(mem)`；只有 r0 读取聚合数组、运行预测与一次或多次 METIS。节点模型本身没有 `Allgather` 或 `Comm_split`。保留 r0 的本地 `IFstream` 读法，引入注册 `IOdictionary` 会带入 Pstream 通信。最后全 rank `Bcast(status)`，成功后 `Bcast(part)`，失败走一致错误路径。`R:1034,1533,1555,1560,1580,1684,1865,1880,1890`。
3. **逐位一致须控制输入。** 旧实现在各 rank 的 CSR 驻留后采 `MemAvailable`，新实现会改变这次采样。即使算法相同，真实 ACTIVE 两跑也可能得到不同 `tpwgts`。证明等价应用等权、VolumeWeights、死区、**固定 `TestAvailableGiB` 的 ACTIVE** 四臂，逐 cell 比较完整 `part` 字节，附每 rank owner 哈希；实测采样另验 `measured/used` 和决策。诊断输出逐 rank 的 `csrBuilt` 和实际数组长度，预期 r0 有图、七个非根为零。同步修正当前写死 “every rank” 的集体内存账，每 rank 仍须调用每一行。`R:1524,1548,1655,1880,13356,13369`。
4. 只覆盖初始 `metis`。`scotch` 有独立 `pointField(N)` 和 decomposer；`skew`、`block` 有独立公式；初始方法填 `parmetis` 会落入当前兜底 block，真正的 ParMETIS 是后续 DLB。**生产代码改动清单仅 `D/replicatedMesh/dsmcReplicatedMesh.C`**，另加初分区夹具。`R:1892,1906,1922,4396,4406`。

### 2B. 将恒定 RWF 移出普通槽

**推荐 `ColdData::rwf` 默认 `1.0`，普通槽保留现有 `cold_` 指针。** `RWF()` 改为唯一的 `scalar RWF() const`，按值返回；写入统一为 `setRWF(scalar)`。无 cold 时读 1，写 1 不分配；写非 1 时才 `ensureCold()`。有 cold 时直接读其 `rwf`，即使它因 tracked/stuck/vib/wide 而存在且 `rwf==1` 也无歧义。恢复到 1 时，只有其他冷载荷也全部为空才释放。无需标志位、NaN 或 sentinel。必须同时更新 `ColdData` 拷贝构造和 `releaseEmptyCold()`，否则一次振动或整数状态收缩就可能丢失非单位 RWF。独立侧表需要维护删除、clone 和 arena 搬址，当前缺少值得承担这一成本的证据。`D/parcels/dsmcParcel.H:1363,1373,1450,1988`，`P:116,122,139`。

LP64/DP/Int32 下布局为 `particle[0,88)`、`U[88,112)`、`ERot[112,120)`、四个 `int16_t[120,128)`、`cold_[128,136)`、`vibInline_[136,144)`。断言 `sizeof(dsmcParcel)==144`、`alignof==8`、`sizeof(TransferData)==120`；4096 槽块为 **589,824 B**。500w 以 1.458 亿活粒计，普通槽毛省 **1.086 GiB/作业**。大量非单位 RWF 会新增冷分配，净 RSS 可能反升；还会触发迁移前 `hasColdParcels()` 的资格扫描，应单列轴／球对称时间与 cold 数。`P:109,137,213`，`C:5567`，`R:8309`。

**调用点核查。** 在 `src/lagrangian/dsmc/` 与 `applications/` 的源文件中，剔除注释、声明、定义及坐标系的 `RWF(cell)` 后，粒子零参数 accessor 有 **37 个调用点，35 读、2 写，分布于 12 个文件**；`applications/` 直接调用 0，现有 `setRWF()` 调用 0。当前 const 重载实际返回 **`const scalar&`**，另有 `scalar&` 重载；非 const 粒子上的普通读也能选中后者，不能让可写重载隐式分配。`D/parcels/dsmcParcel.H:1521,1581`，`D/parcels/dsmcParcelI.H:515,613`。

| 类别 | 精确位置，均相对 `D/` |
|---|---|
| 2 写，另有 10 个同文件读 | `coordinateSystem/derived/axisymmetric/dsmcAxisymmetric.C:66` 写，`:60,88,122,154,186` 读；`coordinateSystem/derived/spherical/dsmcSpherical.C:66` 写，`:60,86,120,150,182` 读。 |
| 边界与面通量，13 读 | `boundaries/basic/dsmcPatchBoundary/dsmcPatchBoundary.C:293,392,471`；`boundaries/derived/patchBoundaries/dsmcAbsorbingWallPatch/dsmcAbsorbingWallPatch.C:171`；同目录 `dsmcStickingWallPatch/dsmcStickingWallPatch.C:205,209,231,270,311,371,375,396`；`faceTracker/dsmcFaceTracker.C:175`。 |
| cloud 与反应，4 读 | `clouds/dsmcCloud.C:295,4546`；`reactions/derived/dissociationQK/dissociationQK.C:367`；`reactions/derived/ionisationQK/ionisationQK.C:312`。 |
| 写出、判定及诊断，8 读 | `parcels/dsmcParcelIO.C:657,764,784`；`replicatedMesh/dsmcProcessorCloudWriter.C:36`；`replicatedMesh/dsmcReplicatedMesh.C:6646,7109,7379,12434`。 |

**绕过 accessor 的直接成员使用也要迁完。** 热成员声明、copy/assign 在 `D/parcels/dsmcParcel.H:1356,1458,1994`；带值／默认构造与两个 getter 在 `D/parcels/dsmcParcelI.H:228,250,517,615`；流构造、ASCII/binary、完整／过滤字段读在 `D/parcels/dsmcParcelIO.C:42,61,76,292,569`；extended pack、flat pack、传输比对在 `P:2028,2282,2396`。构造显式传入粒子权重；不能改为每次读取当前位置的 `RWF(cell)`，移动期间物理语义要求保留步初粒子的权重。`C:4733,4761,4805,4835,6514,6806`。

| 边界 | 保留的契约与风险 |
|---|---|
| 初填、注入、反应、复制 | `dsmcInitialise+` 通过 cloud 初始化，in-solver fill 有独立入口；meshFill 和 inlet 从 cell 取权重再建粒，反应从母粒取值，轴／球对称会显式改权并复制。普通 cyclic 穿越／反射须保留原值，吸附、解吸须让 stuck 与 RWF 共存。clone、copy、assign 和 arena 搬粒都验证深拷贝及源先析构。`applications/utilities/preProcessing/dsmc/dsmcInitialise+/dsmcInitialise+.C:60`，`C:5430,5452`，`D/initialiseDsmcParcels/derived/dsmcMeshFill/dsmcMeshFill.C:202,418`，`D/boundaries/derived/generalBoundaries/dsmcFreeStreamInflowPatch/dsmcFreeStreamInflowPatch.C:370`，`D/boundaries/derived/cyclicBoundaries/dsmcReflectiveParticleMembranePatch/dsmcReflectiveParticleMembranePatch.C:275`，`D/parcels/dsmcParcel.H:1445,1464,1991`。 |
| 磁盘、restart | r3 的 parcel ASCII/binary 均逐成员编解码，顺序为 `U,RWF,ERot,…`；binary 已修正历史 raw-block 偏移错误。用局部 `scalar` 读入再 setter，保留原顺序、字段宽度和各自尾部顺序。完整读、filtered read、processor restart 的 `radialWeight` 缺失默认 1，存在则按原索引恢复。**三个现有写判据分别是 `gMax(RWF)>1`、`RWF[i]>1`、`p.RWF()>1`**；若合法输入包含 `0.75` 且没有 `>1`，r3 会省略字段，重启变 1。建议将三入口统一为“任一粒子不等于 1”，保留全 rank 归约和全 1 时原输出。该边界用有明确期望值的独立回归；旧版已漏写的文件无法还原。`D/parcels/dsmcParcelIO.C:61,75,129,407,569,695,764,778`，`R:3164,3378,6681,7109,7140,7267`。 |
| MPI flat / extended / gather | **保留 flat 120 B 及其中 8 B RWF**。非单位值本身仍可 flat；现有资格是无 tracked、free、振动模态数 ≤4。`needsExtendedTransfer()` 在有 cold 时只检查相关迁出粒子，随后全局 `Allreduce`；不能用 `cold_!=nullptr` 直接判 extended。extended 定长头也已有 RWF，构造解包恢复。实际集中写函数名是 `gatherParcelsToRank0()`，检查所有非根 donor；同时覆盖普通、async、batched、gather 和非 flat stream。`D/parcels/dsmcParcel.H:1472,1777`，`P:112,1976,2028,2184,2282,2546`，`R:7579,8306,8467,10494,11598,11604,11739,11760`。 |

**2B 改动文件清单**为 `D/parcels/dsmcParcel.{H,C}`、`dsmcParcelI.H`、`dsmcParcelIO.C`、轴／球对称两个 `.C`，以及统一写出条件的 `D/replicatedMesh/dsmcReplicatedMesh.C`。`dsmcProcessorCloudWriter.C:36` 已经调用 getter，核验其字节输出即可。夹具从 `results/sec34-20261206/phase2/validation/sol_p2_unit.C:19,166,243,483` 派生，保留原 152 B 冻结夹具。类布局与 writable-reference API 均改变，候选需隔离重编本仓库、求解器、初始化器和夹具，并核实实际加载库。`doc/worklog/v2506/plan/sec34/20261206-sec34-phase2-parcel-compact-plan-v2.md:22`。

### 验收与归因

| 层级 | 本轮执行口径 |
|---|---|
| 单测 | 2A 对旧／新完整 `part` 做逐字节比较；覆盖 profile 开关、两种权重、实测死区／固定 ACTIVE、错误状态广播及非 METIS 分支。2B 覆盖 `1→非1→1`、略偏离 1 的双精度值、`<1` 单独存在、cold 共存与释放、copy/clone/self-assign、源先析构、多线程解包、flat 120 B／extended、ASCII／binary、压缩确实搬粒后的顺序与内容。复用原振动、整数逃逸和截断负样本。`R:1865,1880`，`P:109,139,2396`，上述 Phase 2 计划 `:61–67`。 |
| 50w | 同种子 291901、8×1、50 步、步 30 DLB、步 20/40/50 写出。代码等价臂对全部物理历史与 `processor*/` 文件逐字节比较；ASCII/binary 各做旧→新、新→旧、新→新，检查实际继续演化。增加轴对称、球对称、cell-wise 非单位、全 `≤1`、注入／反应、processor／gather、flat／extended、P3 与双压缩功能矩阵。`<1` 漏写专项独立核对权重真值，保留标准算例的逐字节门槛。上述计划 `:66–69`，`W:3104–3106`。 |
| 500w 内存 | 只从指定 `500wcell-1.5yiparticle-scale/template` 建独立结果目录。两节点各 4 rank×48 线程，记录实际输入、绑定、二进制／库哈希。内存臂分段看启动 CSR、初填、步 1–29、步 30、写盘；同时记录逐 rank RSS/HWM、同刻每节点 rank RSS 和、节点 `MemTotal−MemAvailable`。2A 对启动窗口，2B 对 `live×8`、槽容量、cold 数与稳态 PSS，批压缩对 `Σevents/bytesReturned`、节点峰及 `dlb_wall`。短 DLB 峰可沿用 0.25 s rank 采样。`H/batchcompact-20261204/data/big/mem-500w.md:5,12,19,30`，`C:3815,5567`。 |
| 500w clean 计时 | 代码消融可用 **r3、仅 2A、仅 2B** 三臂，各三趟同节点交错。配置 A/B 则每臂至少三趟，固定初始分区和迁移批量。沿用 `NOMEMPROF=1`、60 步、步 30 强制 DLB；verify 与密集采样放在独立功能／内存臂。保存每趟及中位数的 `real/user/sys`、`total_loop/full evolve`、`move/build_occupancy/coll/post`、通信、迁移和 DLB wall，并按实际换 owner 数／迁移量解释差异。每趟确认 rank/thread、正常结束、无异常、stuck、粒子／碰撞／能量及温度密度。冻结门槛照旧，容量公式、模拟内存和一次快慢均不充当验收结果。`W:2551,3006`，`R:8294`。 |
