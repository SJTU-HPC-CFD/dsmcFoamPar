**预审结论：建议升为 Plan v2 后再拍板。** 6210794 实际构造了 17 个宏观场，落盘的是 **16 个宏观场加 `dsmcSigmaTcRMax`**。普通 processor patch 和 `processorCyclic` 的取值规则不同，`dsmcN` 还需要复现写盘前的全局归约。五壁面场仍适合作为试点，但必须保留壁压、剪切、热流系数和力矩的依赖。

下文行号均对应仓库相对路径，长路径使用以下前缀。

| 简写 | 相对路径前缀 |
|---|---|
| `V/` | `src/lagrangian/dsmc/macroscopicProperties/derived/combined/dsmcVolFields/` |
| `B/` | `src/lagrangian/dsmc/macroscopicProperties/basic/` |
| `C/` | `src/lagrangian/dsmc/clouds/` |
| `R/` | `src/lagrangian/dsmc/replicatedMesh/` |
| `D/` | `src/parallel/decompose/decompose/` |
| `S/` | `applications/solvers/discreteMethods/dsmc/dsmcFoam+/` |
| `L/` | `worklog/log/sec33-20261206-5000w/collect-complete/` |
| `A/` | `L/02-sec33-all/` |
| `Plan` | `doc/worklog/v2506/plan/sec34/20261206-sec34-phase1-owned-volfields-plan-v1.md` |

## 【必须修正进 Plan 的实锤缺陷】

- **H1｜按构造清单核内存，按实际文件清单验收。** 6210794 构造的 15 标量是 `dsmcN`、`dsmcNMean`、`rhoN`、`rhoM`、`p`、`Ttra`、`Trot`、`Tvib`、`Telec`、`Tov`、`q`、`tau`、`Cp`、`Ch`、`Ma`，2 矢量是 `UMean`、`fD`。其中 `Cp/Ch` 条件构造，`Trot/Tvib/Telec/Tov` 的写出各有条件，`writeFields` 还能进一步过滤。日志中的 `scalar=15, vector=2` 是 **registry 总写出数**。文件清单有 `dsmcSigmaTcRMax` 和两个壁面系数，缺 `Telecmixture`。因此 Plan 第 79–80 行应比较旧路径**实际文件集合和内容**，并另测启用 `Telec` 写出的算例。证据 `V/dsmcVolFields.C:7164,7563,10489,10646,11691`，`A/solver.stdout:2268,2281,2291,2299,2443`，`L/02-sec33-all-write-inventory.json:3,27,109`。
- **H1｜先固定受支持的字段族与计算次序。** species 数据在单实例内是累计量和派生临时量，每个 species 单独输出可由另一个具名模型实例配置。`mfp/碰撞诊断`、`classification`、`errors`、`heatFluxVector/pressureTensor/shearStressTensor` 在头文件中有成员，6210794 对应清单为空。当前 `constructOutputFields()` 没有为这些字段族建场，但派生分支会直接解引用，例如 `pressureTensor_()`，`measuredCollisionRate_` 另在 `resetField()` 的一条分支分配。首期应将这些测量开关列出并回退，同时记录其旧路径可运行性**待核实**。派生已有 `UMean → Ttra → p`、`Ttra + UMean → Ma`、四种温度 → `Tov`，还有边界跨场读。保持原有遍历、表达式、累加和求值顺序，浮点比特相同仍须实测。证据 `V/dsmcVolFields.H:79,112,116`，`V/dsmcVolFields.C:7219,9247,9344,9418,9428,9541,9573,11186`。
- **H2｜processor patch 必须复现旧源值。** 内部场按 `cellProcAddressing` 取值。普通 processor patch 以 `abs(faceProcAddressing)-1` 解码原内部面，正向取 `neighb`，反向取 `own`，两者指向对侧 cell。`processorCyclic` 对原边界面取该**原面自身的 owner cell**。两支都从本 rank 持有的原全网格 `primitiveField()` 构造 `value`，写出路径没有调用 `patchNeighbourField()`。全新 lazy 场只给 owned cell 写派生值，普通 processor patch 对多数场因此取初始零；**`dsmcN` 在派生前做了原始全网格 `MPI_Allreduce(MPI_SUM)`，对侧可为非零**，且 `densityOnly` 的 `0.001` 下限随后只改本 rank 的 owned cell。开工前须明确 `dsmcN` 如何保留这个归约后、owned 修正前的对侧语义。常驻场在 DLB 后也可能保留旧值，不能套用 lazy 场的零值规则。证据 `D/fvFieldDecomposerDecomposeFields.C:75,90,104,121`，`D/fvFieldDecomposer.C:62,71,89`，`V/dsmcVolFields.C:134,7860,8923,9120,9300`。
- **H2/H4｜物理 patch 的分配长度、计算范围和写出顺序是三件事。** 原场及边界累计数组按原 patch 全长分配，processor 模式下壁面和普通物理边界只算 `ownedBoundaryFaces_`，以原 patch face 下标访问。writer 用 `boundaryProcAddressing` 和 `faceProcAddressing` 映射到本地 patch 顺序。同 rank cyclic 走原 patch mapper，派生循环跳过 cyclic 和 `empty`。五壁面场内部零值成立，但壁面存在 `fD → p/tau`、`p → Cp`、`q → Ch`，总力与力矩还读 `fD`。试点必须保持这些读者与归约顺序，另验 `uniform/forceMoment_*`。用原生 patch 类型和同一序列化路径保留 patch 字典、精度和列表顺序。普通 processor 与 `processorCyclic` 继承的 writer 会写 `value`，同 rank cyclic 的 writer 不写该列表，空列表由原生 serializer 编为 `nonuniform`。证据 `V/dsmcVolFields.C:7458,7760,9807,9857,10071,10118,10215,10243`，`D/fvFieldDecomposer.C:39,145`，`R/dsmcReplicatedMesh.C:625`，`../OpenFOAM-v1706/src/finiteVolume/fields/fvPatchFields/basic/coupled/coupledFvPatchField.C:211`，`../OpenFOAM-v1706/src/finiteVolume/fields/fvPatchFields/constraint/cyclic/cyclicFvPatchField.C:220`，`../OpenFOAM-v1706/src/OpenFOAM/fields/Fields/Field/Field.C:727`。
- **H3｜按真实调用链定义暂存与回退。**
  1. `system/fieldPropertiesDict` 的 `dsmcFields` 经 `dsmcField::New()` 建多个实例，cloud 构造阶段调用 `createFields()`。本仓管理类是 `dsmcFieldProperties`。证据 `B/dsmcFieldProperties/dsmcFieldProperties.C:73,100,127`，`B/dsmcField/dsmcField.C:65`，`C/dsmcCloud.C:5530`。
  2. `dsmcFoam+ → dsmc.evolve() → evolve_fields() → calculateFields() → writeFields()`。`dsmcVolFields::writeField()` 为空，但管理器随后在输出步执行 `updateProperties()`，它可能在 processor writer 之前清除 `Cp/Ch`。证据 `S/dsmcFoam+.C:212`，`C/dsmcCloud.C:6201,7023`，`B/dsmcFieldProperties/dsmcFieldProperties.C:150,189,195`，`V/dsmcVolFields.C:11384,11675`。
  3. 回到 solver 后执行 owner-align、`writeProcessorOutput()`、逐实例 `releaseOutputFields()`，再采样释放后 PSS 和 trim。writer 按当前 owner 版本新建或复用 processor 网格和三套 addressing，先写 volFields，后写粒子。证据 `S/dsmcFoam+.C:259,271,285,381,395`，`R/dsmcReplicatedMesh.C:6699,6811,6890,6922,6952`。
  
  **影响：** `resetAtOutput=true` 要在清零前定格结果，并覆盖 `resetAtOutputUntilTime`；`false` 要保留累计量快照、归约和恢复顺序，结果不可延迟从恢复后的累计量读取。`averagingAcrossManyRuns` 已支持每 rank 的 owned resume 文件，首期整体回退属于范围取舍。`functionObjects` 须覆盖静态配置及运行期出现，显式 resident 模式同样回退。`inverseZvFormulation=2008` 或 `dsmcVolFieldsKeepTovResident=true` 时保护全局 cell 索引的 `Tov`，已知读链是碰撞代码 → `fields_[0]->overallT(cellI)`。另加**无有效样本**用例，旧代码在构造后提前返回，writer 仍可能写初始 `AUTO_WRITE` 场。证据 `B/dsmcField/dsmcField.C:122,139`，`V/dsmcVolFields.C:73,7064,7653,7718,7807,7865,8909,9004,10729,10891`，`C/dsmcCloud.C:7141,9121`，`B/dsmcFieldProperties/dsmcFieldProperties.C:235`，`V/dsmcVolFields.H:597`。
- **H4｜保留 registry 通道，并在写入前校验名称集合。** 现有 writer 枚举五类 volField 的 `AUTO_WRITE`，`dsmcSigmaTcRMax` 由 cloud 注册，参与续算。新增 owned 通道应按实例提供有效字段，并与实际 registry 写集合按最终对象名去重，覆盖两个不同 `fieldName` 及重名反例。校验 `cellProcAddressing → globalCell → ownedIndex` 和 owner 版本，尤其是 DLB 后首写及复用；复用已有索引，避免另建全域反查表。证据 `C/dsmcCloud.C:5173`，`R/dsmcReplicatedMesh.C:602,3038,6890,6923`，`V/dsmcVolFields.C:7145,7770`，`V/dsmcVolFields.H:424`。

## 【需交用户拍板的真实取舍】

- **H5｜45.0 GiB 是容量门槛，成员省量需要独立验收。** 6210794 的 `before_owner_align` 为 **441.50 GiB**，第二次 `local_mesh_live` 为 **482.44 GiB**。沿用门槛，对应候选约需低于 **396.50 / 437.44 GiB**。`61.06 → 7.63 GiB` 已扣 owned 内部数组，理论净省 **53.43 GiB**，比门槛多 **8.43 GiB**。边界、当前写场的局部副本和 allocator 留存会吃掉余量，33C 的两次临时峰及峰位迁移会影响作业峰判定。`ge512MiB` 是按 VMA 大小分桶，历史 **57.45 GiB** 来自 writer 返回到释放后的差，不能用它要求候选出现 `7–8 GiB`。建议由用户确认 45 GiB 继续作为容量放行线，同时独立报字段字节账、同阶段 PSS 差和写盘窗口最大值。`sacct MaxRSS` 与 10 秒节点峰作为佐证。证据 `Plan:85,88,89`，`R/dsmcProcessorMeshWriter.C:411`，`R/dsmcReplicatedMesh.C:6811`，`worklog/log/sec33-20261206-5000w/summary-complete.csv:222,254,286,382,398`，`results/sec33-20261206/next-mem-opt-brainstorm-astra.md:67,83`。
- **实施节奏与配额。** 建议先通过五壁面场的字节门禁，再扩全量；用户需拍板是否拆成两轮编译，以及 5000w 是否续用 A2 清理授权。如续用，须先落盘本期约定的校验结果，历史 inventory 对普通 volField 只记大小，无法支撑字节验收。两开关同时开启的优先级也应冻结。证据 `Plan:20,76,98,99`，`L/mem5000w_jobctl.py:234,254,265`。
- **碰撞门槛属于验收变更。** 6210794 两臂正常结束且 stuck 为 0，末步碰撞差 **0.07401878%**，历史 `<0.05%` 判据失败。Plan v1 改为单独记录 48 线程波动，须明确由用户确认是否采用。50w 的全目录字节比较可先做同臂 A/A，确认粒子轨迹和压缩文件本身可重复，再解释 A/B 字节差。证据 `Plan:79,86`，`worklog/log/sec33-20261206-5000w/detailed-summary.md:9,35,39,41`。

## 【未验证远端事实与最小验证办法】

- **6210794 历史实参。** 本地证实是一个 `mixture` 模型、`Tov` 按需、`Cp/Ch` 均构造并写出、`functions {}`、processor 模式、ASCII 精度 10。**`resetAtOutput` 待核实**。日志没有 `averagingAcrossManyRuns=true` 会输出的两类提示，支持其未启用，但**原始配置待核实**。归档脚本未收 `system/fieldPropertiesDict`。最小办法是只读取得该作业实际 case 的 `system/fieldPropertiesDict` 及 include，核对该模型的 `timeProperties.resetAtOutput`、`resetAtOutputUntilTime` 和 `averagingAcrossManyRuns`。证据 `A/solver.stdout:711,727,2280,2443`，`A/system/controlDict:40,46,60,108,111`，`V/dsmcVolFields.C:7653`，`L/mem5000w_jobctl.py:560,565`。
- **现用远端 50w、5000w 模板均未验证。** Plan 第 51 行写的是 `50w / 500w`，正式配对写的是 `5000w`，须明确各自用途和模板。最小只读核验是在 `bjm8` 对实际模板及脚本生成的最终 case 记录 `readlink -f`、`sha256sum`，定向读取 `system/{fieldPropertiesDict,controlDict}`、`constant/dsmcProperties` 和 include，逐实例确认模型名、`fieldName`、`writeFields`、测量开关、reset/averaging、`functions`、驻留与碰撞配置。首个 50w 旧路径输出再核对实际字段名与 patch 类型。证据 `Plan:40,51,77,85`，`L/mem5000w_jobctl.py:21,208,218`。

## 【可直接保留的合理设计】

- **默认关闭、仅 processor 模式启用，先五壁面场再扩。** 五场全域内部存储毛量约 **20.35 GiB**，适合在 writer 构造局部零内部场，并一次只物化一个局部 `volField`。业务改动集中在 `V/dsmcVolFields.{H,C}`、`B/dsmcField/dsmcField.H`、`R/dsmcReplicatedMesh.C`，以及复用 mapper 所需的本仓 `D/fvFieldDecomposer*`。只有增加采样点时才扩大到 solver 或内存探针。证据 `Plan:42,57`，`V/dsmcVolFields.C:7174,10071`，`R/dsmcReplicatedMesh.C:625,6903`。
- **保留本地构建和分级验收入口。** `source doc/scripts/env.sh` 后用 `bash doc/scripts/build-dsmcFoam.sh`，用 `which dsmcFoam+`、`which dsmcInitialise+`、`which mpirun` 核对来源。replicated 50w 采用 `OMP_NUM_THREADS=1 OMP_DYNAMIC=false mpirun -np 8 dsmcFoam+`，省略 `decomposePar` 和 `-parallel`。保留三种写盘格式、两种 reset、DLB 后首写和复用、真续算、生产 `reconstructPar`、比较器负样本及 32C `8/8 ever_built=0`。6210794 的归档命令是 `mpirun -np 8 -ppn 4 -hostfile … dsmcFoam+`，日志确认 48 线程和 40 步正常结束。该作业可作内存参考，Phase 1 仍需自己的同节点对照。证据 `AGENTS.md:37,95`，`doc/scripts/build-dsmcFoam.sh:49`，`Plan:77,85`，`A/command.json:7`，`A/solver.stdout:654,2716,2867`。

本轮仅做本地只读核查，未改文件、编译、运行算例或访问远端。