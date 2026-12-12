**建议 Wave B 首版只放行精确类型 `dsmcDiffuseWallPatch`，采用方案 C 的分面条带锁实现。** 反射、随机采样和通量计算在线程内完成，每次撞击只用一次短条带锁提交测量。这个方案满足冻结的“新增每线程网格缓冲 `== 0`”，也能同时服务 `64×8` 和 `8×64`。有两个必须先解决的竞态：**可写测量访问器隐式修改三个全 rank 列表，带 `Random&` 参数的电子能级采样仍会访问 cloud RNG。** 仅移除 `dsmcMoveBoundary` 会同时引入内存和物理错误。

以下源码位置相对当前工作树。`D` 表示 `src/lagrangian/dsmc`，`L` 表示 `src/lagrangian/basic`，`P` 表示 `D/boundaries/derived/patchBoundaries`。报告、日志及本地算例相对主 checkout。本次只读，未修改文件、编译、运行作业或 SSH。

## 1. 进锁路径与算例归因

`D/parcels/dsmcParcel.C:1573` 调用 DSMC 版 `trackToFace(..., true)`。实际分派在 `L/particle/particleTemplates.C:1230–1301`；另一版通用分派在同文件 `:644–715`。五参数 `dsmcParcel::hitPatch` 在 `D/parcels/dsmcParcel.C:1661–1671` 恒返回 `false`，让类型分派继续。**整份 parcel 源只有一个 `critical(dsmcMoveBoundary)`，位于 `:1399`**；进入条件是启用 OpenMP move 且已经处于并行区，见 `:1339`。

| 命中路径 | 当前并行 move 行为 |
|---|---|
| `wallPolyPatch`、普通 `polyPatch` 兜底 | `hitWallPatch` / 两参数 `hitPatch` 经 `patchToModelIds` 调 `controlPatchBoundaryThreadSafe`。普通壁面模型进 `other`；精确 deletion 进 `deletion`，满足 P3-3 才旁路。`D/parcels/dsmcParcel.C:1431–1457,1684–1713` |
| 已黏附粒子的解吸尝试 | 由保存的 patch 索引再次调用同一 wrapper，也能进 `other`。`D/parcels/dsmcParcel.C:1630–1653` |
| `processor` | 回调仅置 `td.switchProcessor=true`；跟踪后还有一次 processor 判定。这两个动作均不取边界锁。`D/parcels/dsmcParcel.C:1603–1606,1674–1681` |
| `wedge`、`symmetryPlane`、`symmetry` | 继承 `particle` 的法向反射，仅变换粒子属性，无边界锁。`L/particle/particleTemplates.C:1612,1636,1650`，`D/parcels/dsmcParcel.C:1717` |
| `cyclic`、`cyclicAMI` | 基类几何回调本身无边界锁；随后若 `onBoundary && keepParticle` 且查到 cyclic 模型，`controlMol` 用 `model=-1` 取同一把锁，计入 `other`。`L/particle/particleTemplates.C:1664,1712`，`D/parcels/dsmcParcel.C:1412–1428,1599–1625` |
| 面通量 tracker、入射步分数 RNG | 各有独立同步路径 `dsmcMoveTracker`、`dsmcMoveRandom`；不计入边界锁。`D/parcels/dsmcParcel.C:1345–1387,1536,1593–1596` |

`other` 的实际判定是 `model < 0 || !exactDeletion`，包含 deletion 派生类和 cyclic 回调，不能跨算例直接解释成 diffuse。`D/clouds/dsmcCloud.C:103–124,208–221`。

- **500w 实测模型已确认。** `worklog/log/opt-500w-v114/scripts/bjm8-run-p3-s3a-m83/collected/8x64-C2-diag/solver.stdout:236–264,284–289` 显示恒定步长、`dsmcNoPorousMediumMeasurements`、两个 deletion、一个 diffuse、一个 general freestream，以及 `N2/O2/NO/N/O` 五种粒子。报告中最慢 `64×8` rank 无删除、有 10.51M 次壁面命中，同作业改变调度又使 `8×64` 的 move 从 71.60 降至 51.14 s。直接计数、调用链和配对结果共同支持求解器锁竞争；`compact` 的全 rank 最大值只有 0.78 s。`doc/worklog/v2506/report/opt-500w-v114/20261211-phase3-move-stage3a-report.md:35–47,75–100`。
- **一个计时口径应纠正。** 3,898.62 thread·s 是先在线程内按 stride 外推、再对全部 rank 求和。除以 64 得到的 60.92 s 不能解释为整作业每个线程的平均等待；按 512 个配置线程均摊是 **7.61 s/线程**。同理，19–20 s 热 rank 持锁及 500 步约 40 s 是按命中量估算的串行成本，不能直接当作可兑现的 wall-clock 收益。这个口径修正不改变 Stage 3A 的瓶颈结论。`D/clouds/dsmcCloud.C:132–159`。
- **本地 1.95M 算例也命中同一模型。** 实际目录是 `run/hyStrath/dsmcFoam+/xcx_test/zb-cylinder-react-validate/mpi2omp4`。其 `system/boundariesDict:53–93,98–100` 配置 inlet/outlet deletion、静止 `BCWall` diffuse、297.5 K、空 cyclic 列表；`constant/polyMesh/boundary:12–33` 显示 **400 个壁面**，另有 30,600 个 symmetry 面。两者不能合并计入壁面缓冲。

## 2. 精确 diffuse 的线程安全审计

| 调用链 | 共享状态与处理要求 |
|---|---|
| 入射测量 → 反射 → 出射测量 | `P/dsmcDiffuseWallPatch/dsmcDiffuseWallPatch.C:206–216`。基类成员 `dsmcPatchBoundary::preIE_`、`preIMom_` 在 `D/boundaries/basic/dsmcPatchBoundary/dsmcPatchBoundary.H:114–118` 声明，基类 `.C:354–358` 写、`:474–484` 读。两个线程即便撞不同面也能串用入射量；快路径必须把二者放在**同一次撞击的栈对象**中。保留旧成员及旧接口供原模型使用。 |
| 构造壁面坐标系 | 基类 `.C:220–263` 从 `p.normal()` 建基；近法向入射时还会用 `cloud_.rndGen()` 抽三个均匀数并修改 `p.U()`。入射能量、动量必须在扰动前保存。完全轴对齐且切向分量恒为零时，现有乘法扰动可能一直不能退出，应单列退化测试，避免悄悄改变反射律。 |
| 平动、内能及壁速 | `P/dsmcDiffuseWallPatch/dsmcDiffuseWallPatch.C:74–135,139–145` 使用深度温度、两个切向 `GaussNormal<scalar>()`、一个法向均匀数，然后采样转动、振动、电子能级并加壁速。`velocity_`、`temperature_`、`formationLevelTemperature_`、`depthAxis_`、`maxDepth_`、`lengthPatch_` 在撞击期间只读；参数更新在 `.C:49–64,165–185,228–235`。`U_`、`ERot_`、振动和电子态属于当前 parcel；溢出 cold 数据的共享计数已用 atomic。`D/parcels/dsmcParcelI.H:626–635,820–846`，`D/parcels/dsmcParcel.C:101–141`。 |
| RNG 的隐式回退 | 共享对象是 `dsmcCloud::rndGen_`，见 `D/clouds/dsmcCloud.H:300`。其 `Random::buffer_`、`hasGaussSample_`、`gaussSample_` 会改变，见主仓相邻 `../OpenFOAM-v1706/src/OpenFOAM/primitives/random/Random/Random.C:33–48,106–128`。cloud 无参能量采样在 `D/clouds/dsmcCloud.C:6526–6665`；带 `Random&` 的转动、振动版本使用传入对象，但**电子版本 `:6818` 调 `randomLabel(0,jMax)`，最终在 `:6310` 读写 `rndGen_`**。电子态提议整数与接受判定都必须走私有流。 |
| 已有 move RNG | `td.fastRng` 是开关，生成器是 `td.moveRng`，见 `D/parcels/dsmcParcel.H:1221–1230`。两处并行跟踪均构造线程私有 `localTd`，用 `fastRng` 配置、`Pstream::myProcNo()`、线程号和 `timeIndex` 播种。`L/Cloud/Cloud.C:226–241,262–278,909–916,1310–1312`。`D/dsmcFastRng.H:83–119,133–145` 提供 uniform 和整数，**没有 Gaussian**。现有 diffuse 根本没用 `td`。replicatedMesh 使用 raw MPI，直接挪用该播种公式前，必须验证各 rank 和同一步重复 tracking pass 的流不会重合。 |
| 每个面上的测量 | 实际类名为 `Foam::boundaryMeasurements`。除下节列出的数值字段外，**每一个可写 accessor** 都先调用 `markTouched`；它读 `cleanStamp_`，首次命中写 `touchedStamp_[s][p][f]` 并依次 append `touchedSpecies_`、`touchedPatches_`、`touchedFaces_`。不同面照样争写同一组 `DynamicList`，扩容也会竞争。`D/boundaryMeasurements/boundaryMeasurements.H:105–109`、`boundaryMeasurementsI.H:243–255,267–436`。 |
| porous、表面反应与模型派生 | 精确 diffuse 末尾只调 `porousMeas().diffuseInteraction(p)`，no-porous 实现为空，见 `D/porousMeasurements/derived/no/dsmcNoPorousMediumMeasurements.C:91`。精确 diffuse 没有吸附、催化和解吸调用。派生类会复用同一反射函数，例如 `P/mixed/dsmcFullyCatalyticDiffuseWallPatch/dsmcFullyCatalyticDiffuseWallPatch.C:104–121` 传 `heatOfReaction_`，`mixed/dsmcStickingDiffuseWallPatch/...C:96–146` 有黏附分支，`mixed/dsmcAbsorbingDiffuseWallPatch/...C:103–139` 有吸收分支。`global` porous 还会更新 tracked parcel，见 `D/porousMeasurements/derived/global/dsmcGlobalPorousMediumMeasurements.C:370–378`。 |
| 几何与权重 | 原测量用当前 parcel 的 `RWF`、当前 cell 的 `deltaT`、patch 面积与该面的 `nParticles`。两索引 `nParticles` 读取已有 field 或常数，不触发全场物化。`D/boundaries/basic/dsmcPatchBoundary/dsmcPatchBoundary.C:271–293,460–484`，`D/coordinateSystem/timeStepModel/basic/dsmcTimeStepModelI.H:90–114`。现有 mesh 预热显式覆盖 tetra、cell 和 patch faceCells；新快路径开并行区前应确认 `faceAreas()` 已物化，网格变化后重验。`L/Cloud/Cloud.C:670–689`。 |

**首版白名单只取 exact diffuse + exact no-porous。** 以当前 move 快照中的实际对象做双 `typeid`，并检查 patch 映射、可用测量存储、已审计的时间步模型及私有 RNG。若不能证明同一目标面在该 move 内全部由一致的写协议处理，整步回退。`D/Make/files:99–139` 给出了编入库的 patch 系列，也能区分已注释的型号。精确 specular 的反射很简单，但仍有前后测量及 porous 回调；实际混合类叫 **`dsmcDiffuseSpecularWallPatch`**，还用 cloud RNG 选择分支。两者在目标算例均无命中证据，首版排除；树内构建清单也没有题举的 `dsmcMaxwellianThermalPatch`。`P/dsmcSpecularWallPatch/dsmcSpecularWallPatch.C:47–61,101–111`，`P/mixed/dsmcDiffuseSpecularWallPatch/dsmcDiffuseSpecularWallPatch.C:95–114`。

## 3. 每击写入、生命周期与方案取舍

以下表中省略成员统一前缀 `species` 和后缀 `BF_`。入射、出射各自使用该侧的速度与内部状态，不能用同一个权重代替。直接证据在 `D/boundaries/basic/dsmcPatchBoundary/dsmcPatchBoundary.C:295–358,394–484`。

| 字段 | 每次完整 diffuse 撞击 |
|---|---|
| `RhoN, RhoM, LinearKE, Mcc, Erot, ZetaRot, Evib, Eelec` | 8 个标量，前后各写一次 |
| `RhoNInt, RhoNElec` | 分别在转动自由度 `>0`、电子能级数 `>1` 时，前后各写一次 |
| `Momentum`、`EvibMod` | 1 个向量及每个振动模态 1 个标量，前后各写一次 |
| `q, fD` | 热流标量与力密度向量，仅出射后各写一次 |
| `UMean` | 已分配向量字段，本调用链写入数为零 |

令 `r,e` 为上面两个条件的 0/1 指示量，`m` 为该物种的振动模态数。**每击执行 `17+2r+2e+2m` 次标量 `+=`、3 次向量 `+=`，展开为 `26+2r+2e+2m` 次分量加法。** 每个物种、面上可被此路径触达的完整字段集合为 11 个固定标量、2 个向量及 `m` 个模态标量，等价 `17+m` 个 double。

**测量是每击写入。** 基类默认关闭测量，但 exact diffuse 构造器硬设 `measurePropertiesAtWall_=true`；`writeInTimeDir_=false` 和 `writeInCase_=false` 不会关闭撞击测量。`evolve()` 先 move/collide 再 `evolve_fields()`；后者按输出需求决定是否计算宏观场，然后调用边界输出并清理本步 touched keys。宏观场还有自身的 `sampleInterval_` 和 `outputTime()`。Stage 3A 的 `writeInterval=10000` 同样执行了这些撞击写入。因此 Wave B 不能通过检查写盘步来省略物理累加。`P/dsmcDiffuseWallPatch/dsmcDiffuseWallPatch.C:163–165`，`D/clouds/dsmcCloud.C:4581–4591,5060–5073,5085–5109`，`D/boundaryMeasurements/boundaryMeasurements.C:341–359,374–411`。

**容量按 DP/Int32、十进制 MB 估算。** 现有存储是 `[species][patch][patchFace]`，模态场是 `[species][mode][patch][patchFace]`。`reset()` 按**全部 patch 的全部面**分配，replicatedMesh 的每个 rank 都有该网格；不能把全场面数简单除以 rank 数。下表只计算指定壁面部分。用本地五组分的 `Σm=3` 作容量示例，500w 日志已证明五组分，50k/500k 是题设情景，未将它们当成实测面数。`D/boundaryMeasurements/boundaryMeasurements.H:75–109`、`.C:415–491,501–512`；本地 `constant/dsmcProperties:50–112`。

| 单 rank、单份有效载荷 | 50k 壁面 | 500k 壁面 |
|---|---:|---:|
| diffuse 写集 `8F(17S+Σm)` | 35.2 MB | 352 MB |
| 现有全部 species 数值场，含 `UMean`，`8F(20S+Σm)` | 41.2 MB | 412 MB |
| 现有 `touchedStamp_`，`4SF` | 1.0 MB | 10 MB |
| 非 species 的 stuck、absorbed、边界 T/U，`48F` | 2.4 MB | 24 MB |

以上未计列表头、分配器和 touched 三列动态容量；三列有效数据另为 `12U` 字节，`U` 是本步唯一 `(species,patch,face)` 数。

| 方案 | 容量、竞争与复现性 | 取舍 |
|---|---|---|
| **A　线程稠密副本** | 每线程 35.2 / 352 MB。若每 rank 分配完整活跃 patch，500w `64×8 / 8×64` 分别新增 **0.282 / 2.253 GB/rank**，全作业均约 18.0 GB；5000w `8×32 / 16×16` 分别 **11.264 / 5.632 GB/rank**，全作业均约 90.1 GB。固定线程顺序归约较易复核，但 guided 会改变输入分组，末端还需扫表。按需分配可减少实际占用。 | 违反冻结的每线程网格缓冲门禁，排除。 |
| **B　线程稀疏缓冲** | 逐事件约 `8(17+m)` 字节数值加 key、对齐；按 160 B/击举例，最热 rank 的 `23.59M/250` 平均约 **15.1 MB/步**，实际峰值待测。按唯一键聚合可降到 `O(ΣU_thread)`，同一键可能每线程各存一份；哈希扩容、排序和串行合并带来尾部成本。固定事件序列可重放，固定线程归约顺序仍不足以保证 guided 整场位级复现。 | 备选为**固定容量的事件块**；需有无丢失的满块提交协议。随面数增长的私有表不宜按“稀疏”豁免门禁。 |
| **C　直接提交到 rank 测量场** | 逐分量 atomic 每击需 `26+2r+2e+2m` 次，热点面和相邻面都可能发生 cache-line 争用，另须解决 touched。条带锁可把一次撞击的全部字段放进一次短临界区，反射、随机数与指数运算留在线程内。浮点加法次序由到达顺序决定。 | **推荐条带版**。核实热点分布与 ICC 实际生成代码后，再决定是否值得单独试逐分量 atomic。 |

推荐 C 的具体内存模型是**每 rank** 256 个按 cache line 分隔的锁，加每个合格 `(species,face)` 一位 dirty bitmap。按 64 B/锁，主体约 **48 kB/rank（50k）或 329 kB/rank（500k）**。按所有 rank 都分配，500w `64×8 / 8×64` 全作业约 **3.05 / 0.38 MB**；5000w `8×32 / 16×16` 约 **2.63 / 5.26 MB**。另有分片取整、小量线程 RNG/栈、按模态数的临时量及已有 touched 列表容量。这是新增结构的量级，**进程峰值仍以双节点 cgroup 验收**。256 是待测起点；单一极热面仍会串行提交。

ICC oneAPI 2022.1 的比较应使用站点实际 `icpc -qopenmp` 构建。OpenMP `atomic update` 要求内建标量左值，不能把 `Foam::vector +=` 或带 `markTouched` 副作用的 accessor 当成一个原子事务。若做 atomic 对照，应先取无副作用的 `scalar&`，向量逐分量更新。在同面、相邻面、分散面三个分布上查汇编与吞吐；本次没有该站点的指令或 CAS 重试实测。[OpenMP atomic 规范 §2.17.7](https://www.openmp.org/spec-html/5.0/openmpsu95.html)

## 4. 最小改动与不变量

**拟新增 `openmpMoveLockFreeDiffuseWall`，默认 `false`。** 开关关闭时走现有函数和原 RNG，不额外分配锁、bitmap、模型快照或 RNG 池。名称中的 `LockFree` 表示绕过 rank 全局边界锁；推荐实现仍有短条带锁。

| 拟改文件 | 改动 |
|---|---|
| `D/clouds/dsmcCloud.H`、`.C` | 在已有 `MovePhase3` 私有实现中持有按需状态、实际 rank 的独立壁面 RNG 流、模型资格及 `lockFreeWallHits`。扩展现有 move 快照与报告。`D/clouds/dsmcCloud.C:62–124,145–159,4754–4777` |
| `D/parcels/dsmcParcel.C` | 在 `:1443–1453` 的 P3-3 分派旁增加 exact diffuse 快路径。两项资格独立，fallback 继续使用原 critical。 |
| `P/dsmcDiffuseWallPatch/dsmcDiffuseWallPatch.H`、`.C`；`D/boundaries/basic/dsmcPatchBoundary/dsmcPatchBoundary.H`、`.C` | 增加非虚快入口；抽出可共享的前后测量公式，入射快照归本次撞击所有。向建基和反射显式注入私有 RNG；保留原有虚函数、成员布局、默认参数和派生类入口。 |
| `D/boundaryMeasurements/boundaryMeasurements.H`、`.C` | 增加无隐式 `markTouched` 的整击提交入口及串行登记入口；保留既有 `boundaryMeasurementsI.H` 访问器契约。条带与 bitmap 可放在 `MovePhase3`，避免扩大每个测量对象。 |
| `D/clouds/dsmcCloud.C` 内的能量采样实现 | 共用原转动、振动、电子采样公式，快版本显式传 uniform、Gaussian 对和闭区间整数提议；覆盖 `:6660,6818` 的隐藏回退。可在实现内部用轻量 RNG 适配器复用 `dsmcFastRng`，无需改变 parcel、`trackingData` 或 MPI 记录布局。 |

实现时有四项关键约束。

1. **测量提交与清零闭环。** 先算好 pre/post，然后持一把条带锁，按原有前后次序更新原 SoA 数组，并置该条带私有字区内的 dirty bit。两个不同锁绝不能修改同一个 bitmap 机器字。快线程不碰三个旧 touched 列表；`Cloud::move` 全部线程退出后，主线程枚举置位键，用原 `markTouched` 去重登记并清位。这样旧 patch 即使在另一面 append 也安全。遇到可能跨 patch 写同一目标的未审计回调，整步禁用。全程无嵌套锁，也无需新增 MPI 通信。
2. **随机流与物理。** 只在开关开启时为每个实际 worker 建立独立 wall 流，以真实 replicated rank、线程和步确定种子域；同一步多次进入跟踪区应续流。Gaussian 对、切向退化扰动、法向采样、三个内能通道均从该流取数，并处理 uniform 的零端点。保持深度温度和壁速，以 `p.RWF()*dtModel.nParticles(patch,face)/(deltaT*area)` 计算交换；保留切向 `Momentum` 与完整 `fD` 的区别。热壁可以与气体交换能量，守恒对账应包括壁面项。
3. **热重读和 DLB。** 每个 move 前重建资格，禁止跨 mesh reset 保存 model/field/face 指针。网格或 patch 尺寸变化在串行阶段重配；DLB 改 owner 后继续按本 rank 本次实际撞击登记。现有 `controlDict_` 是构造时字典副本，`MovePhase3` 也在构造时读开关；若承诺热切换，必须在 move 安全点从当期 `Time::controlDict()` 重读，并在上次提交完成后切换。边界模型的属性更新与 mesh reset 分别见 `D/boundaries/basic/dsmcBoundaries/dsmcBoundaries.C:555,854`、`D/clouds/dsmcCloud.C:3219,3844,4149`。
4. **诊断和输出。** 把串行 dirty 发布计入现有 `publish` 与 `move_total`，保住 P3-0 拆账。`profileMoveBreakdown=false` 时只累计命中，不读钟。**仅开 Wave B 时应归零的是目标算例的 `boundary other`；约 178.6M 次 deletion 仍会计入 `lockBoundaryHits`。** 两个精确旁路都开启时才预期总数接近零。`lockFreeWallHits` 按 rank 输出；条带等待如需诊断应另列。宏观场照旧读原数组：`D/macroscopicProperties/derived/combined/dsmcVolFields/dsmcVolFields.C:7180,8088–8110,8150,9319–9334` 分别覆盖采样、密度/热流/力、输出时机及压力/剪切投影。`rhoNBF_` 是中间累计场。

## 5. 验证矩阵与预算

**本地先过三层验证。**

1. 沿用 `worklog/log/opt-500w-v114/scripts/local_build.sh:12–28` 的 `pre`、`post` 八目标，核验 6 件 SHA/`ldd` 和 3 个绝对路径 `-help`；继续运行既有 `test_p3_kernels.py` 的生产源码夹具。保持 parcel 144 B、flat transfer 120 B 静态断言。`D/parcels/dsmcParcel.C:101–104`。
2. 在真实反射和测量内核注入**相同随机输入带**。单线程逐击精确对账 parcel、所有标量/向量/模态、touched keys、清零后的下一步；多线程用同面、相邻面、不同面和不同物种夹具，精确核对整数计数，用可精确表示的增量验证无丢加，再对真实浮点通量核对舍入误差。覆盖多电子能级、零/多振动模、移动壁、非单位 RWF、空 rank、缩队、同一步二次进区。核对逐面 `q A Δt`、`fD A Δt` 与入出射加权能量、动量差。另测跨 rank 不同流、同配置可重放，以及两侧派生类、吸附/催化、porous 替换、同索引 reload 和 DLB 后的资格撤销。单线程精确对账用固定随机带；切换随机流的整场结果按冻结统计门禁验收。
3. `1.95M / 2r×4t / 300步` 做同配置 off/on，加一组 Wave B+P3-3 诊断。验 `lockFreeWallHits>0`、目标 `other=0`、组合臂总边界锁归零或逐项解释剩余回调；再做一次启用壁面输出的小回归，实际读取 `q/fD/p/tau/rhoN`。沿用 M1 能量 `<0.05%`、累计碰撞 `<0.20%`、单步碰撞 `<1.0%` 和原有精确不变量。冻结依据为 `doc/worklog/v2506/plan/opt-500w-v114/20261211-phase3-move-opt.md:94–104`。

**bjm8 建议四档各三臂，共 12 臂，每臂 500 步。** 第三臂只改一个开关，使 `guided,64` 的既得收益与拆锁收益可以分别归因。

| 每个布局均运行 | 调度 | Wave B | 比较用途 |
|---|---|---:|---|
| 同窗 `C2-clean` | `static,64` | 关 | 冻结物理/内存参考，接回 Phase 2 |
| `G` | `guided,64` | 关 | `G − C2-clean` 衡量调度 |
| `G+W` | `guided,64` | 开 | `G+W − G` 衡量壁面改动，`G+W − C2-clean` 衡量组合收益 |

- 布局为 **`64×8 / 32×16 / 16×32 / 8×64`**，同两节点独占、配对交错顺序、同输入和 DLB 参数。正式计时统一 P3-3 关闭、`profileDetail=false`；P3-0 和 P3-3 联开定位可另用短诊断，不混入 500 步计时。`openmpThreads`、`OMP_NUM_THREADS`、绑核域宽度三者相同。走 `doc/ops/sites/index.md:10–13` 的 bjm8 候选构建/运行入口，计算节点构建，replicatedMesh 直接启动，不做分解或传 `-parallel`。
- 每臂保留 50 帧。相对**同窗同布局 `C2-clean` 及冻结 `base-512x1`**，要求 `ΔN<0.05%`、`ΔE<0.02%`、`ΔC500<0.20%`、`Δ累计采样碰撞<0.20%`、全部采样 `stuck_max=0`；新增每线程网格缓冲 `==0`、双节点内存峰值 `≤1.05×C2-clean`。P0 维持既定诊断态。性能报 `clk 10→490`、`clk500`、solver real、最慢 rank move、通信、DLB 次数和各节点峰值。Phase 2 同布局 C2 的 `clk 10→490` 依次为 **228/256/292/357 s**，冻结 base 为 **790 s**；保留历史作业和 MPI provider 差异。`doc/worklog/v2506/report/opt-500w-v114/evidence/bjm8-m83-6arm-summary.csv:3–7`。
- **预算估算。** 四档历史 solver real 合计 `265.22+291.15+332.01+413.82=1302.20 s`。按三组均用历史耗时估算，12 臂纯求解约 **65.1 分钟、2.17 节点时**；含启动、回收、监控余量，运行预留 **2.6–2.8 节点时**。另按单节点隔离构建 25 分钟上限预留 **0.42 节点时**，合计约 **3.0–3.2 节点时**。引用已有 base，无须重跑。这是 Wave B 草案预算，不沿用 Stage 3A 单轮额度。

**仍待实测的三个量**是目标网格真实壁面数与模态表、每步唯一命中键及最热面集中度、ICC 下条带提交与 dirty 发布的实际代价。它们决定 5000w 的扩展性和最终净收益。当前证据已足以选择首版架构，还不足以给出 500 步加速比。