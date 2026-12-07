**建议把 152 B 定为一个发布目标，按 2a → 2b → 2c 分三个可独立验证的提交。** 三项共用一个 `cold_`，无需为逃逸态再付每粒一个指针。最值得拆开验证的是 **2b 的跨 rank 传输**。本仓当前在物种初始化、粒子 setter、flat 记录和 non-flat 读取端分别限制四模态。只改粒子数组，即使 `sizeof` 达到 152，也不能宣称第五模态可迁移、可续算。

本次严格只读，未修改文件、编译或运行算例。下文的 **176 B 是已有实测，152 B 是待编译验证的设计值，32.55 GiB 是按活粒子计算的毛值**。调用点统计以本仓当前 `src/`、`applications/` 为准，区分有效代码、未列入构建的源码与注释，排除 `lnInclude`、历史副本和结果快照。下文 `D/` 代表 `src/lagrangian/dsmc/`。

## 1. 布局与冷态所有权

| 提交 | 偏移 128 B 以后的布局 | 槽宽 | 4096 槽块 | 累计理论毛省 |
|---|---|---:|---:|---:|
| A 基线 | 四个 `label`、两个指针、四个 `label` 振动槽 | 176 B | 720896 B | — |
| 2a | 四个 `label`、`cold_`、四个 `label` 振动槽 | 168 B | 688128 B | 10.85 GiB |
| 2b | 四个 `label`、`cold_`、四个 `uint16_t` 振动槽 | 160 B | 655360 B | 21.70 GiB |
| 2c / B | 四个 `int16_t` 位于 128，`cold_` 位于 136，振动槽位于 144 | **152 B** | **622592 B** | **32.55 GiB** |

分母是 5000w 算例已有末步的 **1,456,265,427 个实际粒子**。基类占 88 B，`U/RWF/ERot` 将偏移推进至 128。旧 arena 实际 PSS 为 244.43 GiB，`176P` 为 238.70 GiB，两者已有容量与触页差异。因此三阶段都享有较短槽距，但稳态、写盘峰和 DLB 峰要分别对账。依据为 `results/sec33-20261206/next-mem-opt-brainstorm-astra.md:26`、`:39`，生产槽宽日志 `worklog/log/sec33-20261206-5000w/collect-complete/02-sec33-all/solver.stdout:916`，arena 步长及块数 `D/parcels/dsmcParcel.C:140`、`:147`、`:224`。

**2a 推荐普通 `new/delete` 管理 `ColdData`。** `cold_ == nullptr` 是普通粒子；冷对象内分别持有可选的 `TrackedParcel`、`StuckParcel`、振动溢出 `labelList` 和四个宽整数的存储。tracked 与 stuck 可以同时存在。用 RAII 持有子对象，继续让 `StuckParcel` 走已有专用分配器。只因宽整数逃逸而建立冷对象时，不能顺带构造墙面数组或 120 B 的 tracer。专建全局冷池是备选，只有冷分配频率和分配器开销实测足以抵消共享锁及池块滞留时才值得采用。

- **读写语义。** 保留 `tracked()/stuck()/setTracked()/setStuck()/delete…()` 对外接口。`isStuck()` 看 stuck 子对象，`isTracked()` 看 tracer 标志。const `tracked()` 在没有 tracer 时返回现有静态默认对象；非 const `tracked()` 此时继续报错。必须区分“未分配 tracer”“已分配默认 tracer”“标志为假但内容非默认”。删除一个子态只释放这一项，最后一项消失才回收 `cold_`。见 `D/parcels/dsmcParcel.H:839`、`:1535`，`D/parcels/dsmcParcelI.H:529`、`:551`、`:627`。
- **构造、赋值、析构。** 各构造入口先建立有效空态，再通过 setter 编码。拷贝构造深拷贝全部存在的子对象及两个墙面 `Field`。赋值先判自赋值、准备好新冷态，再提交基类及派生字段并释放旧态；替换 setter 同样先复制可能来自原对象的参数。析构只释放本粒子拥有的冷对象。这里有一处可直接修的现有问题：`operator=` 的 stuck 分支会覆盖目标旧指针，源为 free 时直接置空，stuck 自赋值还会先改掉自己的源。见 `D/parcels/dsmcParcel.H:1441`、`:1473`、`:1991`、`:2021`，`D/parcels/dsmcParcelI.H:642`、`:763`。
- **Compaction。** 普通和 batched 两条路径均为目标槽 placement copy → 重接链表及指针表 → 显式析构旧对象。保留这套次序。整粒 `memcpy/memmove` 会复制拥有权和链表状态，不安全。验证哈希应按解码后的 `label` 顺序逐项混入，并覆盖标志为假的非默认 tracer，现有哈希仅在 `isTracked()` 为真时读 tracer 内容。见 `D/clouds/dsmcCloud.C:289`、`:322`、`:347`、`:3477`、`:3496`、`:3609`、`:4047`、`:4125`。
- **双锁已修。** `StuckParcel::operator new/delete` 都锁同一个 `stuckParcelMutex()`。保留该锁和 `stuckArenaInUse()` 的统计含义，增加并发吸附/解吸回归即可。见 `D/parcels/dsmcParcel.C:2796`、`:2818`、`:2829`、`:2834`。

冷态写调用还覆盖 `D/clouds/dsmcCloud.C:4843` 的建粒，`dsmcStickingWallPatch.C:177,179,181,275` 的墙场别名和解吸，`dsmcReflectiveParticleMembranePatch.C:292,294,337,357`，`dsmcInstantaneousPorousMediumMeasurements.C:120,149,151,174,176,196,198`，`dsmcGlobalPorousMediumMeasurements.C:60,122,132,155,164,364,376,402`，以及 `dsmcAxisymmetric.C:205`、`dsmcSpherical.C:201` 对墙能量、动量的原位缩放。上述业务代码可继续使用原接口。迁移自检和 processor 恢复也会写冷态，见 `D/replicatedMesh/dsmcReplicatedMesh.C:480`、`:497`、`:3332`、`:3341`、`:3349`。

## 2. 振动编码与调用点

**推荐四个 `uint16_t`，不需要另存长度。** 内联量子数 `0…65534`，尾部以 `0xffff` 补齐；四个 `0xffff` 表示空，四个有效值表示满。用有效内联序列永远不会产生的组合 `{0xffff,0,0xffff,0xffff}` 表示整行逃逸。出现量子数 `≥65535` 或第五模态，将**整行原始非负 `label`** 存入 `cold_->vibOverflow`。先完成新表示，再切换标记。整行替换、缩短或单项改写后可重新内联。这样 `[0]`、`[]`、`[65534]`、`[65535]` 各有唯一解释，负量子数仍走现有错误语义。

接口采用 **只读 `vibLevel()` 视图 + 显式写入**。视图只提供 `size()` 和按值返回 `label` 的 `operator[]`，不能隐式转换为 `UList<label>`，也不提供 `data()/cdata()`。热循环可在局部视图建立时选定内联或宽数组，视图不得跨同一粒子的修改保存。增加 `setVibLevel(m,value)`、`fillVibLevels(value)`；保留现有 `setVibLevel(const UList<label>&)` 和 `setVibLevelSize(n,fill)`。后者须保留旧前缀、只填新增项。`eVib/eVib_tot` 增加只读视图重载，共用原求和次序；真正需要连续 `label` 的建粒、I/O 边界才解码到调用方缓冲。禁止用共享临时数组伪造可写 `UList`。见 `D/parcels/dsmcParcelI.H:429`、`:443`、`:585`、`:790`、`:796`、`:821`。

**无参 `vibLevel()` 共 87 处、36 文件。** 其中有效调用 **63 处、19 文件**，含 **60 读、2 单项写、1 整行填零**；另有声明/定义 4 处、未纳入当前构建的代码 11 处、行注释 9 处。下表列完 63 个有效调用，文件名在对应 DSMC 模块内唯一。

| 用途 | 文件及行号 |
|---|---|
| 碰撞 | `LarsenBorgnakkeVariableHardSphere.C:208,221,225,238`；`LarsenBorgnakkeVariableSoftSphere.C:209,222,226,239`。其中 `221/222` 是仅有的两处单模态写，改 setter，保留采样次数与读回顺序。 |
| 反应 | `chargeExchangeQK.C:348,350`；`dissociationQK.C:217,317,324`；`exchangeQK.C:221,258,263,313`；`associativeIonisationQK.C:414,423,651,660`；`ionisationQK.C:277,296`。最后的 `296` 是**保持原长度、全置零**，不能改成清空或 resize。 |
| 边界 | `dsmcPatchBoundary.C:336,342,346,435,441,445`；`dsmcDiffuseWallHeatFluxPatch.C:114,116,188,190`；`dsmcFixedHeatFluxFieldPatch.C:226,293`；`dsmcStickingWallPatch.C:206,353,359,363`。均为只读。 |
| 采样与能量 | `dsmcCloudI.H:394,443,485`；`dsmcVolFields.C:1981,2411,2797,3089,3145,3150`。后者四处显式 `UList` 要改视图。另有 `dsmcVolFields.C:94,3025,3094,3146` 的四槽诊断记录/累加器，第五模态必须覆盖诊断输出。 |
| 建粒 | `dsmcAxisymmetric.C:97,131,163,195`；`dsmcSpherical.C:95,129,159,191`。这八处给 `addNewParcel/addNewStuckParcel` 传连续入参。可在调用边界用四个栈上 `label`，超长行借用只读溢出存储，消费方在调用内复制。 |
| 哈希、写盘 | `dsmcCloud.C:322`；`dsmcParcelIO.C:666,779,802`；`dsmcReplicatedMesh.C:6585,7260`；`dsmcProcessorCloudWriter.C:177`。流式 writer 每次只解一行，继续交给现有 OpenFOAM `label` 列表序列化器，保留 ASCII、binary 和 uniform 表示。 |

另有 **6 个现有整行 setter 调用**，位于 `dsmcDiffuseWallHeatFluxPatch.C:182`、`dsmcDiffuseWallPatch.C:115`、`dsmcDiffuseWallClassificationPatch.C:148`、`dsmcFixedHeatFluxFieldPatch.C:286`、`dsmcCLLWallBirdFieldPatch.C:298`、`dsmcCLLWallFieldPatch.C:284`。**9 个反应 resize** 位于 `chargeExchangeQK.C:381,395`、`dissociationQK.C:346`、`exchangeQK.C:323,336`、`associativeIonisationQK.C:599,613,703,710`。保留这两个 API 可直接承接。

未编译项中，`WIP_dsmcFixedHeatFluxWallPatch`、`WIP_dsmcRadiationWallPatch`、`WIP_dsmcRadiationWallFieldPatch` 仍取 `labelList&` 并整行赋值；余下是 `dsmcStandardFields`、WIP 的 `dsmcBinsMethod`、`dsmcZone`、`dsmcZoneBounded`、`dsmcVibrationalDegreesOfFreedomZone`、`dsmcVibrationalQuantumLevelDistribution` 的旧读法。它们应列入重启这些模块时的迁移清单。当前构建边界见 `D/Make/files:114`、`:119`、`:123`、`:163`、`:184`。

## 3. 四个整数的值域与写引用

四个 getter 均改为**按值返回 `label`**，增加 `setELevel/setTypeId/setNewParcel/setClassification`。每个 16 位槽独立使用 `INT16_MIN` 作哨兵；`[-32767,32767]` 直接存，其余值连同真正的 `-32768` 存入对应的冷区 `label`。先以原宽度判断，再窄化。四个槽本身标识哪些宽值有效，覆盖回普通值时只撤销该项。这样可逐值往返 `INT32_MIN…INT32_MAX`。物理索引的有效性仍由使用者按物种和网格判断。

| 字段 | 源码能证明的值域 | 有效写点 |
|---|---|---|
| `newParcel` | 默认 `-1`，注入时可为 patch ID，首次 move 后重置。见 `D/parcels/dsmcParcel.H:1351`、`dsmcFreeStreamInflowPatch.C:368`。 | `dsmcParcel.C:1538` |
| `typeId` | 活粒子用 `typeIdList` 下标，空构造为 `-1`；物种表由字典读取，未见 16 位上限。见 `dsmcCloud.C:4982`、`dsmcParcelI.H:262`。 | `dsmcFullyCatalyticDiffuseWallPatch.C:116`；以及下列五个反应文件。 |
| `ELevel` | 活粒子的电子能级是该物种能量表下标，`nElectronicLevels` 是 `label`，检查表长一致性。见 `dsmcParcelI.H:83,139,148`。 | 下列五个反应文件；另有三个可写别名。 |
| `classification` | 实际使用 `0/1/2`，另有 `+2000/-2000` 的临时克隆标志。checkpoint 也能读入完整 `label`。 | `dsmcDiffuseWallClassificationPatch.C:153`；`VariableHardSphere.C:237,242,247,252`；`VariableSoftSphere.C:169,174,179,184`；`dsmcCloud.C:10465,10468,10479`。 |

五个反应文件的 `typeId/ELevel` 写点为 `ionisationQK.C:295,298`，`dissociationQK.C:345,352`，`chargeExchangeQK.C:378,389,392,403`，`exchangeQK.C:321,331,334,344`，`associativeIonisationQK.C:596,607,610,614,700,704,707,711`。

**合计 34 处直接赋值或复合赋值，分布于 11 个有效文件；另有 3 个有效文件先取可写 `label&`，合计 14 文件。** 三个别名为 `LarsenBorgnakkeVariableHardSphere.C:173→187`、`LarsenBorgnakkeVariableSoftSphere.C:174→188`、`dsmcDiffuseWallPatch.C:85→118`。改为局部 `label` 加一次 setter，使用抽样结果更新能量时复用局部值。WIP `dsmcFixedHeatFluxWallPatch.C:159→224` 另计。现有只读 `const label&` 直接绑定按值 getter 的局部临时对象可编译；全量重编仍须检查隐式传给可写形参的调用。IO 中直接写成员的入口也必须改，尤其是 `D/parcels/dsmcParcelIO.C:71`、`:85`、`:297`、`:576`。

## 4. 迁移、写盘与兼容边界

**推荐保留普通粒子的 flat `TransferData`，只给超出其表达能力的记录增加变长通路。** 现有四个整数及 `vibLevel[4]` 已经是全宽 `label`。因此 `newParcel=70000` 或单模态量子数 `65535` 即使在粒子内逃逸，仍可原样走 flat；发送端调用 getter，接收端经构造/setter 重新选表示即可。根据 `cold_ != nullptr` 一律改走慢路，会错分这两种粒子。定义见 `D/parcels/dsmcParcel.H:1773`，实际 pack/unpack 在 `D/parcels/dsmcParcel.C:2163`、`:2441`。

1. **集中判定 `canPackFlat()`。** 四模态以内且无需携带墙面或 tracer 状态时走旧格式。现有判断仅查 `tracked().tracked()`，会放过标志为假但字段非默认的 tracer。若要连“已分配默认 tracer 可被非 const 访问”也跨迁移保留，应以 tracer 子对象存在为准，并在扩展记录显式编码 `hasTracked/hasStuck`。旧 non-flat v1 会按 `isDefault()` 折叠 tracer，且用 `nWallPoints>0` 重建 stuck，单靠它不能表达所有存在性组合。见 `D/parcels/dsmcParcel.C:1973`、`:1995`、`:2149`、`:2169`、`:2178`。
2. **变长通路保序。** 可按 peer/chunk 传固定记录和稀疏扩展记录，扩展项带原序号、版本、字节长度，接收方按序号恢复后再 append。扩展记录复用已有 non-flat 的基类、墙场、完整 tracer 和全宽振动字段。读端先用宽整数检查长度、模态数、墙数组长度、剩余帧字节，再分配；保留截断、尾标记及重复/缺失序号检查。发送缓冲活到 MPI 完成，异步及双缓冲路径遵守同一规则。空扩展批应保有旧 flat 快路。现有帧入口 `D/replicatedMesh/dsmcReplicatedMesh.C:422`、`:548`；必须覆盖 batched DLB `:7776/:7845`、常规 `:8363/:8711`、异步 `:9603/:9897`、聚集 `:11222/:11350`。offload 选择与裸 TD dump 在 `:12449/:12502/:12788`，可让不能 flat 的粒子留在 donor 正常 move，验证不漏算、不重复算。
3. **备选是整批回退 non-flat。** 收发双方在发包前一致选择协议，整批保留原序，直接复用 framing。实现和排错成本较低，但一个稀有粒子可能放大整批序列化、同步和缓冲成本。可用作小规模正确性参照。两种方案都要保留直接对不支持状态调用旧 `packTransfer` 的失败保护。
4. **第五模态有四层门禁。** 物种字典 `D/parcels/dsmcParcelI.H:104`，整行/resize `:799/:823`，non-flat 帧 `D/parcels/dsmcParcel.C:2054`，flat `:2185/:2449`。将“内联容量”和“flat 容量”各自固定为 4，物种表仍检查 `thetaV/Zref/TrefZv` 长度。诊断采样 `dsmcVolFields.C:94,3094,3146` 要么完整处理长行，要么对该诊断走通用路径。第五模态是相对 A 的新增能力，只可在 B 的扩展测试中验证；旧格式拒绝非法 flat 记录的负例仍应通过。
5. **checkpoint 有一个必须写进 Plan 的限制。** 普通四整数和振动列表沿用旧 `label` 字段，processor 写盘通过 `passiveParticle::write(os,false)` 保持 `positions`；ASCII 与 binary parcel stream 的字段次序分别沿用各自旧次序。现有 processor writer 只输出部分 tracer 字段，恢复也只消费这些字段，`storePositions/MSD` 和标志为假但非默认的 tracer 没有完整的磁盘表示。普通 parcel stream 还用 `wallTemperature()[0] != 0` 判断是否重建 stuck。因此可冻结“旧 checkpoint 逐字段兼容”和“迁移完整冷态往返”；若要求**任意冷态**在 processor 续算后也全字段相等，需要另行冻结稀疏扩展 checkpoint 的格式与兼容范围。不能用改变既有文件集合或放宽比较器来通过原门禁。见 `D/replicatedMesh/dsmcProcessorCloudWriter.C:22`、`:38`、`:156`、`:177`，`D/replicatedMesh/dsmcReplicatedMesh.C:3310`、`:3339`，`D/parcels/dsmcParcelIO.C:97`、`:102`、`:679`、`:767`、`:790`。

## 5. 改动清单、构建与验收

按上述**保留只读视图和现有整行 setter、在坐标系调用边界解码**的设计，生产源码改动清单如下。`X/X.C` 表示目录名与实现文件同名。

| 相对 `D/` 的路径 | 文件 |
|---|---|
| `parcels/` | `dsmcParcel.H`、`dsmcParcelI.H`、`dsmcParcel.C`、`dsmcParcelIO.C` |
| `clouds/`、`replicatedMesh/` | `clouds/dsmcCloud.C`、`replicatedMesh/dsmcReplicatedMesh.C`、`replicatedMesh/dsmcProcessorCloudWriter.C`；推荐把异步扩展缓冲的所有权声明放在 `replicatedMesh/dsmcReplicatedMesh.H` |
| `collisions/derived/X/X.C` | `VariableHardSphere`、`VariableSoftSphere`、`LarsenBorgnakkeVariableHardSphere`、`LarsenBorgnakkeVariableSoftSphere` |
| `reactions/derived/X/X.C` | `chargeExchangeQK`、`dissociationQK`、`exchangeQK`、`associativeIonisationQK`、`ionisationQK` |
| `boundaries/derived/patchBoundaries/X/X.C` | `dsmcDiffuseWallPatch`、`dsmcDiffuseWallClassificationPatch`；另有 `mixed/dsmcFullyCatalyticDiffuseWallPatch/dsmcFullyCatalyticDiffuseWallPatch.C` |
| 坐标系、采样 | `coordinateSystem/derived/axisymmetric/dsmcAxisymmetric.C`、`coordinateSystem/derived/spherical/dsmcSpherical.C`、`macroscopicProperties/derived/combined/dsmcVolFields/dsmcVolFields.C` |

共 **22 个实现/内联/类定义文件，加 1 个通信状态头文件**。测试夹具和构建隔离配置另计。无需修改 `../OpenFOAM-v1706`。保留只读视图和能量重载后，表中未列的只读消费者仍参加编译门禁。

**A/B 构建。** 从同一冻结源快照派生隔离构建目录，A 保持原始 176 B，B 使用完整 152 B；两臂的 Phase 1 状态相同。如需同源归因，用所有翻译单元一致可见的编译配置选择 `176/168/160/152`，不在 `controlDict` 切布局。隔离 `Make/$WM_OPTIONS`、`lnInclude`、`platforms`、库及可执行文件，按完整构建入口重编 `libdsmcFoam+`、`dsmcFoam+`、`dsmcInitialise+` 及夹具。`doc/scripts/build-dsmcFoam.sh:7`、`:15` 会按脚本位置重新确定输出根，仅改外部 `FOAM_USER_LIBBIN` 不足以隔离。运行前保留两臂 `which`、`ldd`、hash、MPI 来源、rank/thread 与 pinning。

在目标 LP64/DP/Int32 配置断言 `sizeof(label)==4`、`sizeof(particle)==88`、`sizeof(dsmcParcel)==所选布局`、`alignof(dsmcParcel)==8`；B 必须得到 **152、8、622592**。检查首槽和末槽对齐。`positions` 的 binary 记录是 `24+4+4+8=40 B`，由基类 `write(false)` 独立决定，应做旧新 payload 字节对比；完整粒子流另测。见 `src/lagrangian/basic/particle/particleIO.C:82`、`:136`。

**性能判断。** 槽距减少 13.64%，连续块可降低 cache/TLB 工作集；碰撞访问还经过粒子指针，不能按槽宽比例预报提速。四整数热读增加符号扩展及哨兵判断，振动访问增加表示判断和零扩展；最高风险是每次 `[m]` 重扫长度、每次碰撞构造 `labelList`、或每个普通粒子探测冷对象内容。按 cell 局部缓存只读视图，保持求和与 RNG 次序。配对报告 `move/coll/build_occupancy/post/full evolve/comm/migration`、rank 极差、逃逸粒子数及冷态字节；同阶段报告 arena 块数、槽容量、8-rank PSS、最重 rank/节点峰和 compaction 期间冷对象双份开销。指令数、分支失误、L1/LLC miss 可用于解释结果。

**冻结前必测反例：**

- **编码边界。** 振动长度 `0/1/4/5`，全零、尾零、`65534/65535/INT32_MAX`，负量子数，保持前缀的增缩、填零和逃逸回内联。四整数分别及同时测试 `INT32_MIN/-32768/-32767/-1/0/32767/32768/INT32_MAX`。极端物种号、能级先做存储与 I/O 测试；进入物理循环的夹具必须配足合法属性表。
- **组合所有权。** 同一粒子同时具有 stuck、tracked、五模态、高量子数、大 `newParcel`，再分别测试默认 tracer 和假标志非默认 tracer。覆盖 clone、自赋值、冷热双向赋值、删除单项、源先析构、并发吸附/解吸，以及普通与 batched compaction。核对深拷贝独立性、粒序、指针转发、墙数组、完整 tracer 与 arena 在用数。
- **通信与恢复。** 同一批混排普通和扩展粒子，覆盖空 peer、跨 chunk、异步、DLB、写盘 owner-align；比较逐字段与逐序号结果。故意截断帧、篡改长度和扩展序号，确认检测失败。旧支持域做 A→B、B→A、B→B 的 ASCII/binary checkpoint 续算及 `positions` 字节比对；第五模态做 B→B，并明确旧版读取结果。用第五模态**非零**的夹具检出四槽采样截断。
- **已有验收原样执行。** 对照 `doc/worklog/v2506/todo/memory_opt.md:1584` 的 V1–V6，以及 `doc/worklog/v2506/plan/sec34/20261206-sec34-phase1-owned-volfields-plan-v2.md:90` 的适用冻结项。原 `mpi4omp2` 300 步、强制 DLB、粒子/碰撞/能量/场校验、同节点交错重复、阶段日志和文件比较继续使用。生产 free-particle 算例的 `stuck=0` 与专用吸附反例各自验收。**32.55 GiB 只进入理论成员账；Phase 2 的实测净收益须由配对数据给出。**