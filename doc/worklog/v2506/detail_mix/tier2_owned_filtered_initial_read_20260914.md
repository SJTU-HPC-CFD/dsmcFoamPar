# Tier-2 构造期 owned-filtered 初始读取 — 实施记录 2026-09-14

计划来源：`doc/worklog/v2506/dsmcFoam_todolist.md` Tier-2 条目
（构造期按 cellOwner 过滤初始 cloud，读取时过滤）。

## 实现（5 个文件）

| 文件 | 改动 |
|---|---|
| `src/lagrangian/basic/IOPosition/IOPosition.H/.C` | 新增 `readDataFiltered(c, checkClass, cellOwner, filterRank, keep, nFull)`：镜像 readData 的两种格式分支，逐条目经原 stream 构造（cell/tet 语义与未过滤完全一致）后按 `cellOwner[cell]==filterRank` 决定 append 或立即 delete；记录 kept 文件索引与总条目数 |
| `src/lagrangian/basic/Cloud/Cloud.H` | IO 构造器加第 4 参 `readPositions`（默认 true，延迟读取用）；新成员 `initialReadKeep_/initialReadNFull_` + accessors；公有 `readCloudFiltered(cellOwner, filterRank)` 与私有 `initCloudPostRead()`（tetBasePtIs + lost-particle 清理，从 initCloud 提取共用） |
| `src/lagrangian/basic/Cloud/CloudIO.C` | IO 构造器支持延迟读取；`readCloudFiltered` = readCloudUniformProperties + readDataFiltered(checkClass=**false**) + initCloudPostRead |
| `src/lagrangian/dsmc/parcels/dsmcParcel.H/.IO.C` | 新增静态 `readFieldsFiltered(c, keep, nFull)`：全部 bulk 字段（U/RWF/ERot/ELevel/typeId/newParcel/classification/stuck/wallTemperature/wallVectors/isTracked/inPatchId/tracer*/vibLevel + origProcId/origId）整场读入后按 keep 重映射再赋值；尺寸校验 = nFull 或 keep.size() |
| `src/lagrangian/dsmc/clouds/dsmcCloud.C` | 文件级 helper `dsmcFilteredInitialRead(mesh, cloudName)`（replicatedMesh + 新开关 `replicatedMeshFilterInitialRead` 默认 false + 非 latestTime + positions 文件存在）；构造器 1 init list 传 `readPositions=!filter`；body 过滤分支：**replicatedMesh_.reset+initialize() 前移**（一次 METIS）→ readCloudFiltered → readFieldsFiltered → 诊断 Info；尾部 replicatedMesh 块改条件初始化 |

语义保持：

- 过滤构造与未过滤构造走**同一 stream ctor**（cell/tet 赋值逐位一致），
  非 owned 粒子构造后立即释放；
- lost-particle 清理、tetBasePtIs、cloudProperties 读取与 initCloud 相同；
- 首步 evolve 的 `distributeInitialParticles()` 保留作兜底（过滤后
  deleted=0，与 rank 读取数首尾自洽）；
- checkpoint restart / latestTime / 非 replicated / 真单 rank 路径
  全部不受影响（helper 排除 latestTime；单 rank 时 cellOwner 全 0 ==
  myRank，过滤全保留等价无害）。

## 调试历程中的三个坑（教训）

1. **`regIOobject::readData` 默认 `return false`**：GeometricField 未重载
   readData，`field.read()` 静默什么都不做（sigmaTcRMax 修复中先踩过）。
2. **裸 `typeName` 的名字查找**：IOPosition::readDataFiltered 内
   `readStream(checkClass ? typeName : "")` 的 `typeName` 解析到**继承的
   `regIOobject::typeName()`**（="regIOobject"）而非 positions header 的
   "Cloud" → `unexpected class name Cloud expected regIOobject` FATAL。
   修复：readCloudFiltered 传 checkClass=false（与 dsmcCloud 原路径
   initCloud(false) 一致，跳过 class 校验）。
3. **不带 -parallel 时 `Pstream::nProcs()` 在构造期 = 1**：replicated
   mesh 的 MPI 在 `dsmcReplicatedMesh::initialize()` 内才手动
   `UPstream::init`（该函数 `if (!mpiInit)` 兜底即为此设计）。helper 的
   nProcs>=2 条件在构造期恒假导致过滤永不激活——已删除该条件（单 rank
   时过滤全保留，语义等价）。定位手段：early-return 分支编号 + 写文件
   诊断（8×"#4 nProcs<2" 一锤定音）。

## 本地回归（zb-cylinder-react-validate/mpi4omp2，300 步）

| run | 开关 | 结果 |
|---|---|---|
| tier2-final-off | false（默认） | End main；particles **1,958,118**；energy 1.96261e-3；NoColl=0；stuck=0 |
| tier2-final-on | true | **kept 201681 / 1306745（skipped 1105064）**；End main；particles **1,958,118**；energy 1.96247e-3；NoColl=0；stuck=0 |

ON/OFF 末态粒子数逐位一致（同种子同轨迹），能量差 7e-7 为 OMP dynamic
调度的浮点求和噪声；两 run 均与 6/25 历史基线（1,957,715/1.96191e-3）
在噪声带内一致。

内存验证（构造期）：本地 case 仅 1.3M 粒子，kept 比例 15.4% 的物化减量
已由日志确认；**大 case 的内存收益待超算 800w-rcj 复测**（基线
MaxRSS 350.56 GB/rank @ m12o48，目标 < 120 GB；见 todolist 验收标准）。

## 超算同步清单

```
src/lagrangian/basic/IOPosition/IOPosition.H
src/lagrangian/basic/IOPosition/IOPosition.C
src/lagrangian/basic/Cloud/Cloud.H
src/lagrangian/basic/Cloud/CloudIO.C
src/lagrangian/basic/Cloud/Cloud.C
src/lagrangian/dsmc/parcels/dsmcParcel.H
src/lagrangian/dsmc/parcels/dsmcParcelIO.C
src/lagrangian/dsmc/clouds/dsmcCloud.C
```

重建后：mpi16_omp4_check 短验证（sigmaTcRMax 修复 + 碰撞恢复）→
800w-rcj 加 `replicatedMeshFilterInitialRead true;` 复测 MaxRSS。
