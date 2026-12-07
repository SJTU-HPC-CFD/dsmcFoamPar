# Section 34（Phase 2）实施计划 v1：`dsmcParcel` 粒子本体无损瘦身（`176 → 152 B`）

- **计划版本**：`plan v1`（2026-12-06）
- **专题目录**：`sec34`（Phase 1 基础上演进；Phase 2 独立消融验收后再叠入合龙）
- **计划状态**：待 1 轮 Sol 交叉只读预审收口（用户已预先批准按 Recommended 自动推进 Phase 2；严禁在预审收口前修改业务源码或交作业）
- **风险档位**：高风险（修改核心粒子对象内存布局 `sizeof(dsmcParcel)`、冷态所有权、振动/整数编解码、碰撞/反应调用点、迁移打包与 compaction）
- **前置只读产物**：`doc/worklog/v2506/plan/sec34/20261206-sec34-phase2-arch-astra.md`（GPT‑6.2 Astra `high` 详设，0-Token 审计通过）

---

## 任务级预算上限与停止线（用户已确认）
- **Phase 2 超算预算上限**：单节点编译/50w 验证作业 **≤ 4 次**；双节点 **5000w 同节点配对作业 ≤ 1 次**（若需补 500w 干净计时另行确认）。
- **停止条件**：若同一失败再次出现且无新根因证据，或预算即将用尽，立刻停止自动重试并带已有结果回交用户决策。

---

## 运行补充约束（按生效起点追加；改判据必须升 `plan v2`）
- **自基线起生效（2026-12-06）**：
  - 远端站点 `bjm8`，只读生产 `$D`（Section 33 r3 冻结清单 6/6 + 42/42 OK，严禁修改）；
  - 因 `sizeof(dsmcParcel)` 是编译期类布局（不能用 `controlDict` 在同一二进制内切换 176 B / 152 B），Phase 2 须在独立隔离构建树 `$D/frozen/sec34-20261206/cand-p2` 编译（与 Phase 1 / 生产基线物理隔离），计算节点启动瞬间核对并记录两臂可执行文件与 `libdsmcFoam+.so` 的 `sha256`；
  - 严禁修改 `../OpenFOAM-v1706`、只读参考仓 `/home/superxcx/code/DSMC/dsmcFoam++/hyStrath_xcx` 或 `$D` 生产目录；严禁 `git commit` / `git push`；replicated mesh 严禁加 `-parallel`。

---

## 1. Phase 2 改动假设与 3 步无损瘦身设计（`176 → 152 B`）

### 1.1 布局演进（LP64 / DP / Int32，`sizeof(particle) = 88 B` 与 binary `positions` 40 B 完全不动）

| 阶段 | 偏移 `128 B` 之后布局 | `sizeof(dsmcParcel)` | `alignof` | 4096 槽块字节 | 5000w（`1.456e9` 活粒）理论毛省 |
|---|---|---:|---:|---:|---:|
| 基线 | 4×`label` (16 B) + `tracked_` (8 B) + `stuck_` (8 B) + `vibLevel_[4]` (16 B) | `176 B` | `8` | `720,896 B` | — |
| **2a（冷指针合一）** | 4×`label` (16 B) + `cold_` (8 B) + `vibLevel_[4]` (16 B) | `168 B` | `8` | `688,128 B` | **10.85 GiB** |
| **2b（振动态常见态内联）** | 4×`label` (16 B) + `cold_` (8 B) + `uint16_t vibInline_[4]` (8 B) | `160 B` | `8` | `655,360 B` | **21.70 GiB** |
| **2c（四整数 16 位压缩）** | 4×`int16_t` (8 B) @128 + `cold_` (8 B) @136 + `uint16_t vibInline_[4]` (8 B) @144 | **`152 B`** | **`8`** | **`622,592 B`** | **32.55 GiB** |

> 32.55 GiB 为按 1,456,265,427 个活粒子计算的理论毛差，实际 5000w 净收益受 arena 块余量与触页影响，以同节点配对实测为准。

### 1.2 关键机制
1. **2a（统一 `ColdData` 所有权）**：
   - `cold_ == nullptr` 为普通粒子（零冷态分配）；`ColdData` 由普通 `new/delete` 管理，独立持有可选 `TrackedParcel`、`StuckParcel`（沿用已有统一互斥锁专用分配器）、振动溢出 `labelList` 与 4 个宽整数逃逸存储；
   - 支持 `stuck`、`tracked` 与逃逸态任意同时共存；删除单项仅释放该项，全部清空才释放 `cold_`；同步顺手修复既有 `operator=` 中 `stuck` 指针覆盖与自赋值隐患；
   - 普通与 batched arena compaction 保持 placement copy → 重接链表与指针表 → 显式析构旧对象，严禁 `memcpy/memmove`；验证哈希覆盖解码后全部字段及假标志非默认 tracer。
2. **2b（振动态 8 B 内联 + 冷区逃逸）**：
   - 4 个 `uint16_t` 槽存常见 ≤4 模态、量子数 ∈ `[0, 65534]`（长度用 `0xFFFF` 或独立位数标记无歧义编码，具体零开销编码方案见架构稿并由预审核实）；超过 4 模态、出现负量子数或量子数 `≥ 65535` 自动逃逸至 `cold_->vibOverflow`；
   - 保留整行 setter 与 9 处反应 resize 接口，仅将 2 处单模态写（`LarsenBorgnakkeVariableHardSphere/SoftSphere`）与 1 处整行填零（`ionisationQK.C:296`，必须保持原长度全置零！）改为显式 setter；只读热路径提供轻量只读视图避免每次构造 `labelList`。
3. **2c（4 派生整数 16 位压缩 + 逃逸）**：
   - `ELevel`、`typeId`、`newParcel`、`classification` 改为 4×`int16_t`，每个槽独立以 `INT16_MIN (-32768)` 为哨兵：`[-32767, 32767]` 内联存储，超出范围（含 `-32768` 本体）落 `cold_` 宽整数存储，完整无损往返 `INT32_MIN..INT32_MAX`；
   - 4 个 getter 改为按值返回 `label`，增加 `setELevel/setTypeId/setNewParcel/setClassification`，迁移 14 个有效文件中的 34 处赋值与 3 处可写引用别名（`LarsenBorgnakkeVariableHardSphere/SoftSphere`、`dsmcDiffuseWallPatch`）及 `dsmcParcelIO.C` 直接读入点。
4. **跨 rank 迁移与 checkpoint 兼容边界**：
   - 保留现有 flat `TransferData`（其四整数与 `vibLevel[4]` 原本就是全宽 `label`，故 4 模态内高量子数与宽 `newParcel` 仍走 flat 快路）；
   - 集中判定 `canPackFlat()`（≤4 模态且无 `stuck`/非默认 `tracked`），对极少数不可 flat 粒子（如第 5 模态或带冷态）保持现有安全保护或稀疏变长扩展通路；
   - 冻结旧支持域（≤4 模态、自由粒子）checkpoint 逐字节兼容（`positions` 保持 40 B binary）。

---

## 2. 可写文件白名单（共 22 实现/内联/头文件 + 1 通信头文件，纯本仓不改 `../OpenFOAM-v1706`）
- `src/lagrangian/dsmc/parcels/dsmcParcel.{H,I.H,C,IO.C}`
- `src/lagrangian/dsmc/clouds/dsmcCloud.C`、`replicatedMesh/dsmcReplicatedMesh.{H,C}`、`replicatedMesh/dsmcProcessorCloudWriter.C`
- 4 个碰撞模型：`VariableHardSphere.C`、`VariableSoftSphere.C`、`LarsenBorgnakkeVariableHardSphere.C`、`LarsenBorgnakkeVariableSoftSphere.C`
- 5 个反应模型：`chargeExchangeQK.C`、`dissociationQK.C`、`exchangeQK.C`、`associativeIonisationQK.C`、`ionisationQK.C`
- 3 个边界模型：`dsmcDiffuseWallPatch.C`、`dsmcDiffuseWallClassificationPatch.C`、`dsmcFullyCatalyticDiffuseWallPatch.C`
- 3 个坐标系/采样文件：`dsmcAxisymmetric.C`、`dsmcSpherical.C`、`dsmcVolFields.C`
- **本期排除项**：不改 `../OpenFOAM-v1706`、不改 `src/lagrangian/basic/`（保留 `particle` 88 B 与 `IDLList`）、不重启未编译的 `WIP_*` 模块（仅留清单）、不改动既有 processor checkpoint 磁盘文件集合。

---

## 3. 冻结验收判据（计时前冻结；改判据须升 `plan v2`）

### 3.1 正确性承诺（精确不变量 + 单线程逐字节一致）
1. **编译期布局与独立信号**：
   - `static_assert(sizeof(label)==4 && sizeof(particle)==88 && sizeof(dsmcParcel)==152 && alignof(dsmcParcel)==8)`；
   - 启动日志实测打印 `slot 152 B`、`4096 slots = 622592 B` 与 `sec34_parcel_compact: slotBytes=152 coldAllocs=...`。
2. **编码与所有权单元测试（全部必过）**：
   - 振动态长度 `0/1/4/5`、全零/尾零、`65534/65535/INT32_MAX`、负量子数、保持前缀增缩与逃逸回内联；
   - 4 整数分别及同时测试 `INT32_MIN / -32768 / -32767 / -1 / 0 / 32767 / 32768 / INT32_MAX`；
   - 组合所有权：同一粒子同时 `stuck + tracked + 5 模态 + 高量子数 + 大 newParcel`，覆盖 clone、自赋值、冷热双向赋值、删单项、源先析构、并发吸附/解吸、普通与 batched compaction（核对深拷贝独立性、粒序与 arena 在用数）。
3. **50w 端到端单线程（8×1，50 步 + 步 30 DLB + 步 20/40/50 写盘）与双向 checkpoint 互操作**：
   - 176 B 基线 vs 152 B 候选（同种子 291901、8×1，同开 Phase 1 / Sec32+33）：全部 50 步物理历史（粒子/stuck/碰撞/能量）与全部落盘 `processor*/` 文件（含 ASCII/binary `positions` 40 B 与 `vibLevel`）**100% 逐字节一致**；
   - **跨布局续算互操作**：A(176 B) 写 → B(152 B) 读续算、B(152 B) 写 → A(176 B) 读续算、B→B 续算均正常退出 0 且物理一致；
   - 保留 `dsmcParcelArenaCompactVerify true`、`verifyFlatOccupancy`、`replicatedMeshDLBMigrationVerify true` 全程 0 违规。

### 3.2 5000w 同节点配对验收门槛（2 节点 × 4 rank × 48 线程，40 步 + 步 30 DLB + 步 40 写盘）
- **前提**：通过全部求解器正确性检查（`solver_exit=0`、`Total Iterations=40`、`End main`、`stuck=0`、VMA `checkDiffKiB=0`、8/8 `ever_built=0`、启动记录两臂可执行文件与 `libdsmcFoam+.so` `sha256`、粒子/能量相对差 `< 0.05%`、48 线程碰撞按历史波动记录且 `≤ 0.15%`）。
- **内存门槛（同节点配对，同开 Sec32+33[+Phase1]，仅 A=176 B vs B=152 B）**：
  - 非写盘稳态（步 1/20/30/40 步末 `arena_blocks` 与 8-rank 总 PSS）、写盘峰值与写后总 PSS **均净下降 ≥ 28.0 GiB**（理论 `1.456e9 × 24 B = 32.55 GiB`；单节点 `sacct MaxRSS` 同步下降 ≥ 14 GiB/node）。
- **性能门槛（同节点配对步 1–39 非写盘总 wall 与 `move`/`coll`/`build_occupancy`）**：
  - 步 1–39 非写盘总 wall 与 `coll` 均无明显退化（增幅 `≤ +1.5%`，预期因 152 B 缓存更紧凑持平或微提速；若 `coll` 出现 > +1.5% 退化须定位热循环解码开销）。
