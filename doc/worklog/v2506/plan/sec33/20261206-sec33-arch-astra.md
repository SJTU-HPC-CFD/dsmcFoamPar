# Section 33 冻结方案建议

**推荐顺序为 33A 小规模校准 → 33B 粒子流式写出 → 33C 单 rank 网格提取 → 33D 有条件释放。** 33B 首版采用逐粒栈对象，能够同时消除整条 `passiveParticle` 链表和整批粒子字段，并保留旧定位行为。去掉子网格定位应作为 33B 的独立子阶段。33C 首版保留写后重读本 rank 子网格及现有 `fvFieldDecomposer`。

以下路径前缀沿用勘察报告。`R` 为 `src/lagrangian/dsmc/replicatedMesh`，`C` 为 `src/lagrangian/dsmc/clouds`，`L` 为 `src/lagrangian/basic`，`D` 为 `applications/utilities/parallelProcessing/decomposePar`，`S` 为 `applications/solvers/discreteMethods/dsmc/dsmcFoam+`，`OF` 为只读的 `../OpenFOAM-v1706`。

## 证据与归因边界

Job `6187418/01-off` 的 8 个 rank 在步 40 结束至输出场释放后，总 PSS 从 **462.89 增至 657.50 GiB**，其中 `[heap] +244.82 GiB`、`move_ordered +10.85 GiB`、`ge512MiB −58.17 GiB`。这是两个时点的差，写盘瞬时峰值尚未测得。`02-on` 则在三个 rank 写 `constant/polyMesh/points` 时由求解器报 `FOAM FATAL IO ERROR`，脚本传播退出码，缺写后样本。归档不足以判定底层文件系统、配额或内存是此次 I/O 失败的原因。见 `worklog/log/sec32b-mem-5000w-20261206T081610Z/detailed-summary.md:12`、`:20`，同目录 `failure-triage.md:3`。

下表为 **5000w、8 rank 合计**。分解器析构后才建输出粒子，阶段分配量不能相加预测全程峰值，也不能直接抵扣写后 `[heap]`。

| 阶段 | 可据源码估算的阶段内收益 | 写后滞留与耗时预期 |
|---|---|---|
| 33A | 无优化收益，测量本身有成本 | 分开记录探针耗时，正式计时关闭 |
| 33B | 避免约 **130.20 GiB** 节点 chunk；必写字段 **81.38 GiB**，另加振动行小块；三个数值选项全开再加 **27.13 GiB**。`110–150+ GiB` 取决于实际标志和振动行分布 | 减少亿级分配、拷贝、析构；严格定位版仍付逐粒查 tet 成本。写后可回收量、I/O 提速比例待测 |
| 33C | 每次建网格避免约 **70 GiB 量级**完整网格副本、约 **17.45 GiB** 完整 `cells()`；旧全分区 addressing ≥**7.33 GiB**，全尺寸 zone/lookup **13.21 GiB**，须扣除替代的本地表 | 省完整网格重读及七个无关分区的构表。首次 bootstrap、DLB 后重写受益最大；复用既有实例的写步没有这部分收益 |
| 33D | 有安全释放条件时，指针 payload 上限 **10.85 GiB**；释放发生在写后时，对已经发生的写峰无收益 | `malloc_trim` 仅可能归还空闲驻留页。释放量及下一步缺页、重建耗时均待测 |

估算依据为 `doc/worklog/v2506/plan/sec33/20261206-sec33-recon-sol.md:22` 至 `:39`。报告中的 32C 大规模成功样本跳过了步 40 写盘，不能充当 33 的写盘基线。

## 33B · 粒子输出

### Positions 有三个独立的兼容契约

1. **记录布局。** 本仓 `IOPosition` 写 `N\n(\n`，每粒调用 `p.write(os,false)` 再换行，最后 `)\n`。ASCII 每粒是 `(x y z) localCell`。binary 每粒是一个独立、有圆括号定界的原生块，DP/Int32 下顺序为 `position[3]` 24 B、`cellI` 4 B、`faceI` 4 B、`stepFraction` 8 B，共 **40 B payload**。旧临时粒子的后两项固定为 **`-1`、`+0.0`**。`tetFaceI/tetPtI` 均未落盘，原 parcel 的 `face()` 和 `stepFraction()` 也不应复制。见 `L/IOPosition/IOPosition.C:51`、`:65`，`L/particle/particleIO.C:78`、`:96`、`:134`，`L/particle/particle.C:75`。
2. **定位副作用。** 旧 `passiveParticle(procMesh,pos,localCell,true)` 实际调用 `initCellFacePtOrDeleteLostParticle()`。首个 cell 查 tet 失败会重新定位，可能换 cell、向 cell centre 移动并改写 position，亦可能返回 lost；该构造函数忽略这个布尔返回值。直接写原坐标和映射 cell 在正常命中时可逐字节相同，边界回退时 **ASCII 和 binary 都可能不同**。本仓 restore 用 `cellProcAddressing[localCell]` 和坐标在主网格重找 tet，失败即 fatal。本仓重构映射粒子只使用 `cellMap` 和坐标，但其读 cloud 过程还会在子网格重新定位并可能删除 lost 粒子。见 `R/dsmcReplicatedMesh.C:7050`、`:3196`，`L/particle/particleI.H:856`、`:905`、`:930`、`:978`，`L/Cloud/CloudIO.C:149`、`:179`，`src/parallel/reconstruct/reconstruct/reconstructLagrangianPositions.C:50`。
3. **ID 计数器。** 两个 parcel 类继承 `particle` 的静态 `particleCount_`。每个旧临时对象均经 `getNewParticleID()` 自增一次，之后 writer 才 Allgather 并写 `cloudProperties`，restore 再把该值装回。删构造会改变 checkpoint 和后续新生粒子 ID，即使逐粒 `origId` 文件完全相同。严格版自然保留该副作用；直接版须在相同逻辑位置每粒恰好消费一次 ID，回退路径避免重复消费，保留 Int32 溢出告警语义。见 `L/particle/particle.C:38`、`:91`，`L/particle/particleI.H:607`，`R/dsmcReplicatedMesh.C:7138`、`:3304`。

**还须冻结实际重构器。** 本地只读 ELF 核查发现，本仓目标 `platforms/linux64IccDPInt32Opt/bin/reconstructPar` 当前缺失；相邻基础版可执行文件依赖 `liblagrangian.so`，其 `particle::sizeofPosition_` 实值为 `0x1c`，即 **28 B**。基础版 binary reader 每粒只读这 28 B；本仓旧 writer 已经写 40 B。保留旧 binary 字节与让这个原版 reader 直接读通是两个互不相容的要求。应先分别对旧 writer 跑原版及本仓匹配版；需要保留 40 B 并重构时，使用仓内已有 `libreconstruct` 和 `reconstructPar` 构建入口，归档实际 `which/ldd`。原版失败需登记基线，不能用 ASCII 通过代替 binary 验收。见 `OF/src/lagrangian/basic/particle/particleIO.C:34`、`:81`，`applications/utilities/parallelProcessing/reconstructPar/Make/options:9`，`src/parallel/reconstruct/reconstruct/Make/options:4`，`doc/scripts/env.sh:15`。

**B1 推荐实现。** 每次仅在栈上构造一个 `passiveParticle(...,true)`，直接 `write(os,false)`，立即析构。无需 `passiveParticleCloud`，保留子网格既有 patch 检查、需要的 tet 初始化时序及旧错误行为。此版消除链表和大字段，仍可能建立**子网格**的 `cells()/tetBasePtIs()`。旧空 cloud 构造也会预热 tet，见 `L/Cloud/Cloud.C:660`。

**B2 可选实现。** 要同时做到零子网格缓存和精确输出，需要证明旧首次 `findTet(localCell,pos)` 会成功。可在**实际重读精度**的子网格坐标上，用局部面序、翻面后的顶点序、相同 centre 算法及 `tet.inside()` 做命中证明。对于 base point 不确定的面，可要求每个可能的有效 base 都存在包含该点的三角锥。只有证明成立才直接发出 40 B；其余交回 B1。全程零缓存仅对全部命中且无需预热的已验证路径成立。若要求任意网格均零缓存，还要精确实现局部 base 选择、coupled 同步及旧 `locate`、修正、lost 分支，暂不纳入首版。不能由主网格的 tet 标签直接推出该证明。见 `L/particle/particle.C:195`，`OF/src/OpenFOAM/meshes/polyMesh/polyMeshTetDecomposition/polyMeshTetDecomposition.C:205`、`:693`。

### IOField 流式协议

- **预扫与顺序。** 沿 `cloud_` 链表校验归属、计算 `N`，保留五标志 `MPI_MAX`。判据原样使用 `RWF>1`、`ERot>0`、`ELevel>0`、`isStuck()`、`isTracked()`。同步统计振动行数、元素数，并用旧类型的 `!=` 判定各连续字段的 ASCII uniform 性。所有文件严格沿同一链表序输出。按字段或有限字段组顺写，缓冲按固定字节数封顶，字节乘积与偏移用 64 位。见 `R/dsmcReplicatedMesh.C:6844`、`:6872`、`:6903`、`:7044`。
- **文件外壳。** 复用同一 processor `Time`、region、`lagrangian/<cloud>`、`IOobject::writeHeader`、`writeEndDivider` 和 `OFstream`。positions 的 class 取 `Cloud<passiveParticle>::typeName`，字段取各自 `IOField<T>::typeName`，保留 version、arch、location、object、精度、压缩和流错误检查。`cloudProperties` 沿用原 `IOdictionary`、强制 ASCII、按各 rank 创建计数写出。见 `L/IOPosition/IOPosition.H:65`，`L/Cloud/CloudIO.C:577`，`R/dsmcReplicatedMesh.C:7124`、`:7161`，`OF/src/OpenFOAM/db/regIOobject/regIOobjectWrite.C:119`。
- **List 正文。** `IOField` 经 `Field → List → UList::writeList(os,10)`。ASCII 连续类型且 `N>1` 全等写 `N{first}`；否则 `N≤10` 连续类型或任意 `N≤1` 写 `N(e0 e1 …)`；其余写 `\nN\n(\n`、每项加 `\n`、结尾 `)\n`。binary 连续类型写 `\nN\n`，`N>0` 时在**一对**圆括号之间分块写原生 payload。不能每块调用 `os.write(buf,n)`，它会为每块另加括号；应对同一 `OFstream` 的底层流分块写、检查状态，压缩时仍走该压缩流。`N=0` 时 binary 连续列表无括号。见 `OF/src/OpenFOAM/db/IOobjects/IOField/IOField.C:141`，`OF/src/OpenFOAM/containers/Lists/UList/UListIO.C:80`、`:143`、`:161`，`OF/src/OpenFOAM/db/IOstreams/Sstreams/OSstream.C:218`。
- **嵌套列表与可选值。** 必写 `U/typeId/newParcel/classification/origProcId/origId/vibLevel`。`vibLevel` 是 `IOField<labelField>`，外层非连续，两种格式均走列表语法，每行直接写 `p.vibLevel()` 的 `UList<label>` 视图，内层再按当前格式编码；包含空行、全空行及外层零行。stuck 全局开启就写 `stuckToWall/wallTemperature/wallVectors`，非 stuck 行复用长度 4 的零标量、零向量行。tracked 开启就写 `isTracked/inPatchId/tracerInitialTime/tracerInitialPosition/tracerCurrentPosition/tracerDistanceTravelled`，非 tracked 行依次取 `0/-1/0/零向量/零向量/零向量`。空 rank 跳过 positions，仍参加 collectives 并写必选及全局启用字段的零长文件。见 `R/dsmcReplicatedMesh.C:6927`、`:7082`、`:7097`、`:7172`，`src/lagrangian/dsmc/parcels/dsmcParcelI.H:585`。
- **字节验收。** 同 ABI、同精度、同 header 下，B1 可把未压缩文件逐字节相同作为实现目标。`.gz` 同时记录压缩文件和解压后字节比较；若冻结判据比较文件本体，仍按本体判定。每个文件检查打开、写入及收尾错误，失败样本不能进入性能统计。

## 33C · 仅提取 `myRank` 网格

**推荐采用仓内独立提取器，借用 `const fvMesh& mesh_`、`cellOwner_` 和当前 `myCells_`。** 现有 `domainDecomposition` 继承 `fvMesh`，构造即读网格，`setCellToProc` 又复制 owner；`setProcessorMeshWriteProc(myRank_)` 只缩小最终写出范围。仅给旧 `writeDecomposition()` 加 rank 过滤无法解决前两项。新路径保留 rank 数及 owner 范围校验。`myCells_` 已按全局 cell 升序填写。见 `D/domainDecomposition.H:55`，`D/domainDecomposition.C:79`、`:144`，`R/dsmcReplicatedMesh.C:1847`、`:6640`。

| 对象 | 单 rank 输出必须保持的顺序与语义 |
|---|---|
| cell、face、point | `cellProcAddressing` 按全局 cell 升序。先按全局面序取两侧均属本 rank 的内部面，再按原 patch 序和 patch 内面序取物理面、同 rank cyclic，最后拼接口段。切开的内部面在原 owner 侧记 `+(f+1)`，原 neighbour 侧记 `−(f+1)` 并用旧 `reverseFace()`；本地边界 owner 取留下的 cell。内部 owner/neighbour 按旧本地 cell 顺序，neighbour 只含内部面。仅标记已选面引用的点，按全局点号升序给本地点号。见 `D/domainDecompositionMesh.C:48`、`:125`、`:155`、`:224`、`:483`，`D/domainDecomposition.C:352`。 |
| patch、cyclic | 原 patch 全部按原编号 clone，大小允许为零。然后邻 rank 升序，排除自身；无接口邻居也发 size 0 的普通 processor patch。有接口时按**实际 subPatchIDs** 发段，不能强行给纯 cyclic 邻居前置普通段。内部切面段 ID 为 `−1`；跨 rank cyclic 各侧取自己的正面号，四遍执行顺序是 **owner `<`、非 owner `<`、非 owner `>`、owner `>`**，以代码为准。`processorCyclic` 保留原 patch 名、transform、起点与长度。见 `D/domainDecompositionMesh.C:281`、`:303`、`:329`、`:375`，`D/domainDecompositionTemplates.C:77`、`:96`，`D/domainDecomposition.C:553`、`:582`。 |
| zones、寻址 | 各原 zone 保留名称、类型、次序、空 zone 和重叠成员；各 zone 内按本地编号序，`faceFlip=原flip XOR (faceAddr<0)`。可逐 zone 映射再按本地号排序，避免按全网格建三套 zone 表。输出 `point/face/cell/boundaryProcAddressing`，原 patch 的 boundary 映射为 identity，新增每个 processor 类 patch 均为 `−1`。保留旧 `writeDecomposition(false)` 的 sets 和可选 `hexRef8Data` 行为。见 `D/domainDecomposition.C:229`、`:284`、`:653`、`:743`、`:817`、`:960`、`:1033`、`:1078`。 |
| 主网格和实例 | 直接按 `faceOwner/faceNeighbour` 生成本地拓扑。有 32C 绑定时可用 `cloudCellFaces::faces(mesh_,c)` 取本地候选面再恢复旧序；无绑定时扫描 owner/neighbour，避免 accessor 回退到主网格 `cells()`。首版可仅为本地 cell 生成小 `cellList` 并复用旧 `polyMesh` 构造、header note 和 patch/zone 写法。直接用 owner/neighbour 构造也可行，但两个构造器连 owner/neighbour 的 `note` 空格都不同，须单验字节。见 `R/dsmcReplicatedMesh.C:2167`、`:2196`，`D/domainDecomposition.C:396`、`:489`，`OF/src/OpenFOAM/meshes/polyMesh/polyMeshInitMesh.C:96`、`:166`。 |

**实例和恢复必须配对。** 沿用 `ownerVersion`、首次时间网格前的 `constant` bootstrap、版本不变复用实例，以及旧点精度至少 10 的行为。若 points/faces 实例不同，应分别取得拓扑时点和当前坐标；可先限制优化分支为已核实的静态同实例网格，其余由原路径处理并记录。完整性检查目前漏检 `pointProcAddressing`；新路径应覆盖四套寻址及网格文件，全部成功后才提交版本标记。`restoreProcessorCheckpoint()` 当前只试“本输出时间、constant”，可能在“DLB 产生时间实例 → 后续写步复用该实例”时选错 owner。建议在 33C 开关内让 restore 解析**不晚于 checkpoint 的最近有效网格实例**，四套寻址和网格必须同实例，并跨 rank 核验；遇到残缺新实例应报错，不能悄然退回旧分区。见 `R/dsmcReplicatedMesh.C:2822`、`:6589`、`:6623`、`:6677`，`D/domainDecomposition.C:879`、`:894`。

**保留重读本地 `procMesh`。** 平衡时每 rank 约读 `1/8` 网格，8 rank 合计约一份全网格加重复接口。按报告的 quad/chunk 假设，基础几何约 **8–9 GiB 合计**，另加寻址 `4Σ(Nr+Fr+nPatchr)`、processor 接口 mapper 约 `48 B/面` 和当前一个 volField；实际比例取决于分区。首版让 `face/boundaryProcAddressing` 和 `fvFieldDecomposer` 在最后一个 volField 后退出作用域，只保留粒子定位需要的网格与 cell 映射。这样保住已有五类 `AUTO_WRITE` volField、边界映射和磁盘坐标精度。待 33A 证明重读显著，再考虑直传内存子网格；特别要测 ASCII points 舍入对 B1 定位的影响。见 `R/dsmcReplicatedMesh.C:6720`、`:6752`、`:6797`，`src/parallel/decompose/decompose/fvFieldDecomposer.C:47`、`:95`。

## 33A 与 33D

**33A 先做 50w。** 用它校准阶段、格式和探针扰动，然后把稀疏探针带进第一次 **5000w 旧/新配对**。50w 不能外推 glibc arena、碎片或驻留比例。若能取得 6187418 原始逐 rank allocator 表则先复用；若优化后仍有大额未闭合项，或配对没有取得旧路径的释放前样本，再跑独立 5000w 诊断。

- 每 rank 记录写前、owner-align 后、每轮 bootstrap/output **分解临时对象存活时及析构后**、volFields 结束、旧粒子对象与数组填满时或新流写结束时、writer 返回、field release 后；33D 再加释放/trim 后及下一步。轻点读时间、RSS/HWM；少数重点击 `[heap]`/总 PSS、`move_ordered`、匿名大映射和 allocator。各 rank 局部记录，事后按阶段汇合，避免在只有部分 rank 执行的分支内插 collective。
- 复用 `C/dsmcMemProfile.C:261`、`:1313`、`:1322`、`:1515` 的 64-bit `malloc_info`，分别存 main、threads、global 的 `system_current/fast/rest`；global 已含前两者。`system−fast−rest` 仅作 allocator 占用近似，与 PSS 分列。原始逐 rank 表归档；重采样跳过逐 face 直方图等昂贵遍历。记录 `Nr/Fr/Ir/Qr`、字段标志、振动长度、定位回退数、文件字节及分段 wall。累计 HWM、各 rank 峰之和与同一阶段的合计 PSS 分开呈现。

**33D 不宜无条件清 `moveOrderedParcels_`。** owner-align 的 `takeMoveOrderedParcels(kept)` 交接后明确令 `moveOrderedParcelsValid_=true`、`occupancyParcelsComplete_=false`。31A 下一步优先使用完整 occupancy，否则可复用 move-ordered，再否则按 cloud 链表重新建立指针数组。通用 `clearMoveOrderedParcels()` 还会使 occupancy、appended 和 offsets 失效；链表回退可能改变线程处理顺序及随机轨迹。写后同一步仍有 `loadBalanceCheck()`。因此首版保留该数组；释放开关仅在证明后续无消费者，或证明已有完整、同序、同线程切分且涵盖 appended 的替代视图时生效。否则记录跳过。零迁移时可进一步验证原 occupancy 能否原样保留，避免 `kept` 交接；发生收发时不能套用这个结论。见 `R/dsmcReplicatedMesh.C:8021`、`:8656`，`C/dsmcCloud.C:7310`，`C/dsmcCloud.H:1409`，`L/Cloud/Cloud.C:359`、`:1251`、`:1292`，`S/dsmcFoam+.C:425`。

**`malloc_trim(0)` 单独开关。** 在函数右花括号前调用时，函数作用域的对象尚存。推荐实际调用点放在 processor writer 返回且 `releaseOutputFields()` 完成后，于每 rank 串行调用一次；记录前后 PSS、allocator、耗时及随后若干步缺页和 wall。glibc 支持时启用，返回值不能换算成 GiB。其收益受碎片和仍存活对象限制，代价可能是 arena 锁等待及重新触页。见 `S/dsmcFoam+.C:282`、`:380`，`R/dsmcReplicatedMesh.C:7208`。

## 开关、白名单与冻结验证

以下均为**拟新增、默认 `false`** 的 `controlDict` 项。`replicatedMeshProcessorWriteProfile` 控制 33A；`replicatedMeshProcessorStreamCloud` 控制 B1；`replicatedMeshProcessorDirectPositions` 仅在流式 writer 中启用经验证的 B2；`replicatedMeshProcessorLocalMesh` 控制 33C；`replicatedMeshProcessorReleaseMoveOrdered` 和 `replicatedMeshProcessorTrim` 分别控制两项 33D。保留原 `replicatedMeshProcessorWriteCloud`、32C 和 31A 的既有语义。性能 A/B 每次只改变待测项。

**建议实现白名单**（前缀按文首展开）。现有文件限 `S/dsmcFoam+.C`、`R/dsmcReplicatedMesh.C`、`C/dsmcCloud.H`、`C/dsmcCloud.C`、`C/dsmcMemProfile.C`、`src/lagrangian/dsmc/Make/files`。新增文件限 `R/dsmcProcessorCloudWriter.H`、`R/dsmcProcessorCloudWriter.C`、`R/dsmcProcessorMeshWriter.H`、`R/dsmcProcessorMeshWriter.C`。`D/domainDecomposition*`、通用粒子 I/O、两套 reconstruct 源码及 `OF` 仅作对照；使用现有仓内重构器构建入口。实验仅在新建独立结果目录写输入副本、日志和结果。

| 必测反例 | 核验内容 |
|---|---|
| ASCII / binary × 压缩开关 | 旧新同一输入逐文件比较；`N=0/1/10/11`、uniform/非 uniform、嵌套空行/多模、二进制跨缓冲及单字段超过 2 GiB；独立检查压缩收尾、字段长度、行序与 header。 |
| 粒子几何与 ID | 内部、切分面、共享边、翘曲面、重新定位和位置修正；逐粒比 positions、`origProcId/origId`、`cloudProperties` 及写后新生 ID。一个 rank 触发 stuck/tracked，其余 rank 无触发或无粒子。 |
| 子网格 | 区分空粒子 rank 与零 cell 分区；无邻接空 patch、仅 cyclic 邻居、同 rank cyclic、跨 rank 双向 cyclic、重叠/空 zones、负 face 的 flip、可选 refinement 数据；逐项比较拓扑、四套寻址及所有 volField 边界。开 32C 检查主网格各 rank 的写前后 `hasCells/ever_built`。 |
| DLB、续算、重构 | `constant` 首写、首次写前已 DLB 的双实例、第二次 DLB、无新 DLB 的后续 checkpoint、残缺寻址；同 rank 数 `latestTime` 真续算。用已记录依赖的重构器实际重构 mesh、场及 cloud；验证粒子数、ID、字段顺序、`SigmaTcRMax` 和下一写步。 |
| 性能与停留 | 50w 正确性沿用冻结判据；5000w 重放已归档的 **2 节点、8 rank × 48 线程、步 30 DLB、步 40 真写盘**。分别测首写/复用、owner-align、网格、volFields、粒子、release/trim、下一步及外部总时；固定配置至少三次，先过既有求解器正确性检查，再作耗时结论。 |

本次仅做定向源码和 ELF 只读核查，未修改文件、构建或运行算例。**可冻结的是 B1 的兼容路径、C 的单分区提取契约及测量方法。** B2 的全覆盖零缓存、33D 的安全释放覆盖率、实际写峰与写后可回收 GiB，均应留给上述对照实验判定。