**建议保留并实施 4a、4c 和 4d 的 `nParticles` 标量化。延期 4b 和 4d 的 `sigmaTcRMax` owned 化。** 4a 的写盘前后差额有直接证据，4c 有两笔可独立核算的容量，`nParticles` 有明确的常量模型边界。三者应分别开关、分别计量。下文 `D/` 表示 `src/lagrangian/dsmc/`，`R` 表示 `D/replicatedMesh/dsmcReplicatedMesh.C`，`L` 表示 6210794 新臂的 `worklog/log/sec33-20261206-5000w/collect-complete/02-sec33-all/solver.stdout`。

### 4a · 保留。第 40 步按源码应为零迁出，历史日志没有记录该次全局实数

**可以排除异步遗留。** 该臂 `controlDict:75–84` 是 flat transfer、delayed receive、`migrateInterval=1`，强制 DLB 在步 30。`dsmcCloud.C:6201` 先执行 `evolve_moveAndCollide()`；每步 **move 后、碰撞前** 在 `:6628` 进入迁移。该配置经 `:6669` 的 `migrateBegin/Finish`，flat begin 在 `R:10121–10134` 走同步迁移，finish 无 pending 即返回。真正的 overlap 若启用，也在 `dsmcCloud.C:6660–6666` 的 gap build 后 finish；此外 `:6866` 和 `dsmcFoam+.C:229–247` 都检查 pending。日志 `L:2741` 明记 **0 async calls**。写盘前 `dsmcFoam+.C:271` 是探针，`:274` 才是第二次 owner-align。

**该算例的源码推断是零。** 步 40 没有换 owner；Cartesian `evolve()` 为空，实际入口边界在 move 前注入，碰撞前后钩子为空。该臂的解离产物继承母粒子 `p.cell()`，`addNewParcel` 还先拒绝非本 rank 的有效 cell，使用的粒子构造器保留传入 cell。正常路径从规则迁移结束到写盘没有产生 foreign parcel 的来源。依据为 `L:234–279`、`D/coordinateSystem/derived/Cartesian/dsmcCartesian.C:78`、`D/boundaries/derived/generalBoundaries/dsmcFreeStreamInflowPatch/dsmcFreeStreamInflowPatch.C:91,392,397`、`D/reactions/derived/dissociationQK/dissociationQK.C:363`、`D/clouds/dsmcCloud.C:4739`、`src/lagrangian/basic/particle/particle.C:54`。

**实际计数只能标“未直接测得”。** 我逐 rank 核对了 `sec33-write-rank[0–7].tsv:20,40`，八个 rank 的粒子数各自前后相等，但等量互换也满足这一观测。`L:2721` 是 **43 次调用累计**；该次全局迁出数的打印受 `profileDetail` 控制，当时为 false。写盘探针的 `valid=1` 表示采样有效，`L:2618` 的 `valid=1` 才表示写后 move 表有效。两者都不能证明写前 occupancy 完整。见 `R:8941–8964`、`D/clouds/dsmcCloud.H:1536`、`D/clouds/dsmcMemProfile.C:1447`。

**推荐实现**是在 flat processor-output 路径复用现有分类计数，将 `R:8185` 的 `kept` 预分配推迟到决定走旧路径之后。所有 rank 按同一顺序做一次 collective，归约本次 `int64` 迁出数和不合格 rank 数。仅在两者均为零时跳过 pack、收发和 `kept`。首次实现只接纳以下明确可证的同序视图：

- processor 写盘专用调用，owner 版本在检查到使用之间不变，无 pending；OMP move 开启、线程数大于 1、`openmpMoveOrderedReuse` 和 `unifyMoveOccupancyView` 均开启。
- 旧迁移会选中 **occ 输入**：无有效 move 表，`hasOccupancyOrderedParcels()`、`occupancyParcelsComplete()` 均真，occ 长度等于 cloud 长度，当前 appended 为空。分类必须覆盖全云；任何 rank 无法证明完整性，全体走旧路径。`R:7432,8252,8276,8360`。
- 命中后保留 occ、complete 和 appended 捕获语义，避免调用同时失效两类视图的 `clearMoveOrderedParcels()`。零迁出时旧 `kept` 就是 occ 原顺序；下一步有新入流时，31A 按“原 occ + 新 appended”取数，用同一 `floor(t·P/T)` 分线程。保留 counts gather 与外层 `updateParticleCounts()`、candidate gather、迁移统计和探针收尾，输出本次 `globalOut` 与命中原因。`src/lagrangian/basic/Cloud/Cloud.C:360,1251,1308`、`D/clouds/dsmcCloud.C:7324`、`R:8812,8878,8937`。

步 40 的 `P=1,456,263,944`，命中时少一张 **11,650,111,552 B = 10.85001 GiB** 活指针表；回退为零。下一步无删除时，31A 仍可能在 move 阶段复制一张表，因此这笔收益归于**写盘峰和写后到下一次消费之间**。`L:2418–2420`、`src/lagrangian/basic/Cloud/Cloud.C:1403`。

### 4b · 延期。可做独占转移，但不能把现有并行 pass 2 直接改成原地写

`R:7495–7528` 有四种源，6210794 的 rank 0 报 **mode 4、75 轮**。pass 1 已取得每线程目的计数，`R:7580` 取得收量，`:7615` 按 **`nKept+nRecvTotal`** 精确预留新表。`R:7642–7656` 的并行读写目前依赖源、目标分离。若直接令 `kept` 指向源表，后一个线程可能覆盖前一个线程尚未读完的元素。另一个限制是 occ 为 `DynamicList`，move 为 `List`，两者可用容量不能按同一方式推断。`D/clouds/dsmcCloud.H:244,296`。

若重启，只建议先支持 **mode 4、同步、独占、容量足够、允许 take**。先完成 `outList` 分类，再逐线程在各自源区间内稳定压紧，屏障后按区间升序重叠安全地拼接；随后维持原来的轮次、源 rank、记录顺序追加接收。容量不足的净接收 rank、mode 2 的 appended 尾、无序源及 async 均走原实现。批间 compaction 必须在收发完成并删除本轮出粒子之后，只重映射**当前 kept 活前缀 + 各 `outList[cursor:]` 未发送尾段**，两者并集恰好等于活云；旧 cloud 视图必须失效，历史别名不能再读。`R:7857,7870,7910,8051`、`D/clouds/dsmcCloud.C:3709,3843`。

32A 的 **10.84262 GiB** 是该采样点的 `kept` 容量；同点还有 `outList 3.55332`、send/recv 各 `2.66265 GiB`。6210794 的 rank 0 从约 **1.40 亿增至 2.37 亿**，现有日志未证明各 rank 旧容量都能容纳终态。转走 occ 后，下一次 `buildCellOccupancy()` 还会重新申请 occ。建议待取得逐 rank 的源容量、终态长度及重建峰后再立项，本期不计入收益。`L:2034–2042`、`D/clouds/dsmcCloud.C:1546`、`worklog/log/sec32-20261205-5000w/summary.md:57`。

### 4c · 保留。构网压表与粒子寻址分开实施

**构网推荐“位图前缀 + face 排列”**。`dsmcProcessorMeshWriter.C:223` 已逐 cell 验证 `cells` 等于该 rank 的升序 owned 集。`cellMap` 可借已验真的 `cloud.ownedCellIndex()`；索引缺失时可二分升序 `cells`。点用全局 point 位图标记、前缀 popcount 编号，按置位顺序输出 `pointAddr`，自然维持现有升序并消除排序。面必须额外保存 `按全局 face 排名 → 原 faceAddr 局部序号` 的 Int32 排列，因为 `faceAddr` 含内部面、物理 patch、分 peer 接口及正负方向。保留 `reverseFace`、zone 成员局部排序和 `flipMap XOR 负号`；位图按 `abs(address)-1` 查面。`D/replicatedMesh/dsmcProcessorMeshWriter.C:177,236,289,313,317,376`、`D/clouds/dsmcOwnedCellIndex.H:45,121`。

按 `L:936–941` 和八个 `sec33-write-rank*.tsv:60`，`N=48,783,196`、`Q=49,893,484`、`F=147,292,743`，`ΣQr=50,575,819`、`ΣFr=147,964,174`。以现有 **16 B/64 项**索引布局、复用 cell index 计算，八 rank 一次构网的数组账为：

| 项 | 字节 |
|---|---:|
| 旧三个 hash 仅 key/value 有效载荷 `8(N+ΣQr+ΣFr)` | 1,978,585,512 |
| 新 point 位图与前缀 `8×16×ceil(Q/64)` | 99,787,008 |
| 新 face 位图与前缀 `8×16×ceil(F/64)` | 294,585,600 |
| face 局部排列 `4ΣFr` | 591,856,696 |
| **有效载荷差** | **992,356,208 B = 0.92420 GiB** |

旧 hash 另有节点、bucket、对齐和分配器开销，须实测；新数组应精确预留。**30.10 GiB 是整个构网阶段 PSS 增量**，其中还活着本地点、面、cell、寻址和 `polyMesh`。只给 hash 加 `reserve` 更容易实施，但 face/cell 已经 reserve，且点节点分配与排序仍在。两次 `local_mesh_live` 的阶段最大时间为 **38.01 s、39.25 s**，包含构网和写出。源码能确定消除了点排序及逐节点 hash 分配，不能给出构网加速比。应分测标记、编号、重映射、zone 和 I/O。`dsmcProcessorMeshWriter.C:290,299,339,405–412`、`worklog/log/sec33-20261206-5000w/summary-complete.csv:268,300`。

**粒子写出可独立先落地。** 在 `R:6968` 构造一个只读 cell 查询视图，核对 `cellProcAddressing` 与当前 `myCells_` **逐项相等**、索引维度正确且 `index(cells[i])==i`，再借已有 owned index。合法的历史非升序 addressing 继续用旧 dense 映射；非法地址保留错误检测。预检、流式 `positions` 和传统粒子写出三个消费者共用同一查询。命中时精确少 **1,561,062,272 B = 1.45385 GiB**，只发生在粒子阶段。保留 bootstrap、时间实例和 `procMesh` 重读。`R:6811,6864,6993,7118,7246`、`D/replicatedMesh/dsmcProcessorCloudWriter.C:148–164`。

### 4d · 实施 `nParticles`，延期 `sigmaTcRMax`

**`nParticles` 建议用标量加可选持久整场。** 基类构造当前立即注册 `NO_READ/NO_WRITE` 场，随后把每个 internal 与 patch face 都赋成同值；常量模型 `update()` 为空。给基类增加由常量派生构造器显式传入的标量模式，存 `scalar` 和可选场。逐 cell、逐 patch 的 const/non-const 四个重载直接读标量；显式索取整场时按原名称、维度、边界和注册语义一次物化，持有至模型析构。首次物化在串行入口完成。首版限定已核实的 Cartesian 常量模式；有按名 registry 消费者或 functionObjects 时提前使用原场，避免按名查询绕过 accessor。`D/coordinateSystem/timeStepModel/basic/dsmcTimeStepModel.C:46,74`、同目录 `dsmcTimeStepModelI.H:78–112`、`D/coordinateSystem/basic/dsmcCoordinateSystem.C:61`。

有两个会立即吃掉收益的读者：

- `noTimeCounter.C:487,993` 两条路径缓存整场，实际只在 `:598,1096` 读取一个 cell。循环外选一次“常量值或原场”视图，保留旧模式和径向加权语义。`dsmcMemProfile.C:1572` 也会索取整场，须改成记录标量或**已物化**场，防止探针本身恢复 2.95 GiB。
- `dsmcCloudI.H:70–88` 已转发三种接口；`dsmcVolFields.C:7953,7986,8074,8428,9683` 用 cell 值，`:9854` 用 patch 值，可直接受益。变量步长模型则会改 internal、patch、`writeOpt`，还能从文件读回；它始终持有原场。见 `D/coordinateSystem/timeStepModel/derived/variableTimeStepModel/dsmcVariableTimeStepModel.C:65,83,90,151,174`。

八 rank 未物化时移除场数组 **`8×8×(48,783,196+689,028) = 3,166,222,336 B = 2.94877 GiB`**。这是数组毛差，替代标量和对象元数据另计；某 rank 持久物化后，该 rank 的场数组收益归零。6210794 的模型和场长有 `L:234–236,940–941` 佐证。

**`sigmaTcRMax` 延期的决定因素是非 owned 值仍可见。** 其内部净表示差确为 **`7×8×N = 2,731,858,976 B = 2.54424 GiB`**。但它是 registered `AUTO_WRITE` 的可变碰撞状态。四个初始化器写入整场或选定 cell；生产编译的 NTC、subcycled、adaptive-subcelling 读取并抬高最大值、校正边界。源码树中 noRepeat 与 porous NTC 也有读写，当前 `Make/files:74–77` 未列入这两者。`D/clouds/dsmcCloud.C:5173,5736`、`D/Make/files:31–34`、`noTimeCounter.C:707,1208`。

未来若实施，应沿用 24 B collision-state record，由旧 owned index 取离开/保留 cell 的值，按新 `myCells_` 合并来件后一次发布新表和索引；诊断模式当前还会读取**新 owner 原本的陈旧副本**。processor 输出的物理 patch、processor/cyclic 对侧取值同样受现有副本语义影响。续算目前校验每个 global cell 恰有一个 owner，按磁盘 addressing 散射后做零底 `MPI_MAX`，再校正边界。直接改成“只读本地 processorSigma”需要证明与上述恢复语义等价。没有兼容写盘、重构、诊断和续算证据前，这 2.54 GiB 不值得与低风险项同批实施。`R:3016–3077,6922,10780,10984,11030`、`src/parallel/decompose/decompose/fvFieldDecomposerDecomposeFields.C:95,104,121`。

### 独立开关与可写文件白名单

建议以下 `controlDict` 布尔键**全部默认 false**。4c 拆成两个开关可直接区分两段收益；延期项只预留名称，不在本期挂空开关。

| 子项 | 建议开关 | 本期可写文件，均相对仓库根 |
|---|---|---|
| 4a | `replicatedMeshOutputSkipZeroMigration` | `applications/solvers/discreteMethods/dsmc/dsmcFoam+/dsmcFoam+.C`、`D/replicatedMesh/dsmcReplicatedMesh.{H,C}`。使用写盘专用入口，保留现有迁移接口 |
| 4c 构网 | `replicatedMeshProcessorCompactMeshMaps` | `D/replicatedMesh/dsmcProcessorMeshWriter.C` |
| 4c 粒子 | `replicatedMeshProcessorUseOwnedCellLookup` | `D/replicatedMesh/dsmcReplicatedMesh.C`、`D/replicatedMesh/dsmcProcessorCloudWriter.{H,C}` |
| 4d 常量 | `dsmcConstantNParticlesScalar` | `D/coordinateSystem/timeStepModel/basic/dsmcTimeStepModel.{H,C}`、同目录 `dsmcTimeStepModelI.H`、`D/coordinateSystem/timeStepModel/derived/constantTimeStepModel/dsmcConstantTimeStepModel.C`、`D/coordinateSystem/timeStepModel/derived/variableTimeStepModel/dsmcVariableTimeStepModel.C`、`D/collisionPartnerSelection/derived/noTimeCounter/noTimeCounter.C`、`D/clouds/dsmcMemProfile.C` |
| 4b、4d sigma | `replicatedMeshDLBReuseOrderedKept`、`replicatedMeshOwnedSigmaTcRMax` | 延期，本期白名单为空 |

### 必测反例

- **4a**：全零；仅一个 rank 有迁出、另一 rank 只接收；双向等量互换；空 rank；`migrateInterval>1`；async 开启；DLB 与写盘同一步；反应或控制器使 occ 失效、appended 非空。输出后至少再跑一步，比较粒子顺序、线程切分、31A 输入分支和守恒量。只在步 40 退出测不到下一步回归。
- **4c**：极不均分区、空分区、非升序历史 addressing、DLB 后首写及重复写；CSR 开/关、内部面双侧、cyclic/processorCyclic、faceZone flip、point/cell zones、refinement。比较四份 addressing、mesh、粒子位置与顺序，覆盖旧 writer/stream writer、ASCII/binary/gzip、`reconstructPar` 和 processor 续算。
- **4d**：常量 cell/patch/整场读一致；探针开启仍无整场分配；按名消费、变量步长从文件读入及 `AUTO_WRITE`、轴对称/球坐标权重。将来重启 sigma 时，加测 owner 往返、陈旧副本诊断、接口对侧值及 checkpoint 连续运行对照。
- **证据口径**：分别记录 writer 入口、两次构网、粒子阶段、写后、下一步 move 及 DLB 重建的八 rank PSS 和容量。同配置 A/B 重复后再报告提速，跨阶段收益不相加。6210794 原脚本误匹配 `sigFpe`；该历史作业独立核验的碰撞差 **0.07401878%** 仍超过其冻结的 **<0.05%**。本次仅作只读设计，无文件改动、重跑或验收判据变更。`worklog/log/sec33-20261206-5000w/detailed-summary.md:33,43`。