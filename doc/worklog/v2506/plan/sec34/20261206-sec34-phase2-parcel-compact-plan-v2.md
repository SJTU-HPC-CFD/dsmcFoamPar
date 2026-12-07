# Section 34（Phase 2）实施计划 v2：`dsmcParcel` 粒子本体无损瘦身（`176 → 152 B`）

- **计划版本**：`plan v2`（2026-12-06，已完整吸收 Sol 交叉只读预审 `20261206-sec34-phase2-prereview-sol.md` 全部实锤修正；旧版 `plan v1` 原样保留）
- **专题目录**：`sec34`
- **计划状态**：已定稿并按用户全权授权（Recommended）准予在 Phase 1 完成后自动开工（严禁在 Phase 1 验收前混改同一候选树）
- **风险档位**：高风险（修改 `sizeof(dsmcParcel)` 布局与 ABI、冷态所有权、振动/整数编解码、并行迁移竞态修复、offload 与 compaction）
- **前置只读产物**：
  - Astra 架构详设：`doc/worklog/v2506/plan/sec34/20261206-sec34-phase2-arch-astra.md`（0-Token 审计通过）
  - Sol 交叉预审：`doc/worklog/v2506/plan/sec34/20261206-sec34-phase2-prereview-sol.md`（0-Token 审计通过）

---

## 任务级预算上限与停止线（用户已确认）
- **Phase 2 超算预算上限**：单节点编译/50w 验证作业 **≤ 4 次**；双节点 **5000w 同节点配对作业 ≤ 1 次**。
- **停止条件**：若同一失败再次出现且无新根因证据，或预算即将用尽，立刻停止自动重试并带已有结果回交用户决策。

---

## 运行补充约束（按生效起点追加；改判据必须升 `plan v3`）
- **自基线起生效（2026-12-06）**：
  - 远端站点 `bjm8`，只读生产 `$D`（严禁修改，所有作业前后核验生产清单 6/6 + 42/42 OK）；
  - 独立隔离构建树 `$D/frozen/sec34-20261206/cand-p2`（基于 Phase 1 通过验收的基线树叠加，或在独立目录与同源 A=176 B 对照构建），编译前刷新 `wmakeLnInclude -u .`、清旧 `.dep`、全量重编 `libdsmcFoam+`、`dsmcFoam+`、`dsmcInitialise+` 与夹具（避免 ABI 错配，绝不直接调写死路径的 `build-dsmcFoam-beijing.sh`）；计算节点启动瞬间记录两臂可执行文件与 `libdsmcFoam+.so` 的 `sha256`；
  - 严禁修改 `../OpenFOAM-v1706`、只读参考仓 `/home/superxcx/code/DSMC/dsmcFoam++/hyStrath_xcx` 或 `$D` 生产目录；严禁 `git commit` / `git push`；replicated mesh 严禁加 `-parallel`。

---

## 1. 冻结架构设计（已吸收 Sol 交叉预审全部 7 项实锤修订）

### 1.1 精确内存布局（LP64 / DP / Int32，`sizeof(particle)=88 B` 与 binary `positions` 40 B 完全不动）
- **偏移 `0–127`**：`particle` (88 B) + `U_` (24 B) + `RWF_` (8 B) + `ERot_` (8 B)，完全不变；
- **偏移 `128–151`**：`4 × int16_t` (`ELevel_`, `typeId_`, `newParcel_`, `classification_`, 8 B) @128 + `ColdData* cold_` (8 B) @136 + `uint16_t vibInline_[4]` (8 B) @144；
- **编译期硬断言**：`static_assert(sizeof(label)==4 && sizeof(particle)==88 && sizeof(dsmcParcel)==152 && alignof(dsmcParcel)==8)`，4096 槽块精确从 **`720,896 B`（176 页）降至 `622,592 B`（152 页）**（相同块数每块省 `96 KiB`；5000w `1.456e9` 活粒子理论毛差 **`32.55 GiB`**）。

### 1.2 无歧义编解码与所有权契约（已通过 Sol 反例核查）
1. **8 B 振动态编码（2b）**：
   - 尾部以 `0xFFFF` 填充；保留逃逸哨兵 `{0xFFFF, 0x0000, 0xFFFF, 0xFFFF}`（匹配时走 `cold_->vibOverflow`），合法内联行中首个 `0xFFFF` 后只能全为 `0xFFFF`，故 `[] = {FFFF,FFFF,FFFF,FFFF}`、`[0] = {0,FFFF,FFFF,FFFF}`、满 4 槽（每项 `0..65534`）与逃逸码完全无重叠；
   - **负量子数语义（预审修正）**：延续既有整行 setter / resize 的报错行为（**负量子数是必须报错的失败用例，不走逃逸**）；仅长度 `≥5` 或合法量子数 `≥65535` 进入 `cold_->vibOverflow`；
   - `ionisationQK.C:296` 改为调用保持原长度的 `fillVibLevels(0)`；仅迁移 2 处单模态写为 setter，热循环提供轻量只读视图避免每次构造 `labelList`。
2. **4 整数 16 位编码（2c）**：
   - 四个槽独立使用 `INT16_MIN (-32768)` 为哨兵：`[-32767, 32767]` 内联存储，其余合法 `int32`（含 `-32768` 本体）落 `cold_` 宽整数槽，无损往返 `INT32_MIN..INT32_MAX`（范围判定在窄化前执行）；
   - 所有 IO 读入点（`dsmcParcelIO.C:71,85,297,576,767,790`）、non-flat 序列化（`dsmcParcel.C:1965,2020,2317`）与迁移比较器均先用全宽 `label` 读取再调 setter，打包/比较/写盘一律读解码值，绝不暴露窄槽哨兵。
3. **统一 `ColdData` 所有权与并发安全（2a）**：
   - `cold_ == nullptr` 为普通粒子；`ColdData` 由普通 `new/delete` 管理，RAII 独立持有可选 `TrackedParcel`、`StuckParcel`（沿用已有统一互斥锁专用分配器）、`vibOverflow` 与 4 宽整数；同步修复既有 `operator=` / `setStuck` 指针覆盖与自赋值隐患；
   - 普通与 batched compaction 沿用 placement copy → 重接链表与指针表 → 显式析构，验证哈希覆盖 tracer 存在性、标志、全字段与解码后振动序列；`coldAllocs` / 活跃冷对象计数使用原子或线程归约。
4. **并行迁移竞态修复 + 冻结迁移支持域 + Offload 守卫（预审核心修正）**：
   - **修复并行竞态**：将 `unpackTransfer()` 中无同步更新共享 `dsmcVibMaxModes_` 及 transfer verify 共享检查计数改为线程局部归约或原子更新；
   - **冻结迁移支持域（消除二选一模糊）**：保留现有 120 B flat `TransferData` 快路（`≤4` 模态且无 `stuck`、无已分配 `tracked` 子对象——含 `newParcel=70000` 或单模态 `65535` 均可走 flat）；对超出 flat 能力的特殊粒子（`stuck`、存在 `tracked` 子对象、或 `≥5` 模态），明确走**带版本/存在位/长度校验的稀疏变长扩展通路**（或若在单阶段内先保旧域则显式检查 `canPackFlat()` 报错，**本计划冻结采用：常规/async/batched 迁移统一按 `canPackFlat()` 判定，非 flat 粒子走带存在位与全宽字段的扩展帧，且所有参与 rank 在进入不同 MPI 序列前一致决策**）；
   - **Offload 守卫**：`dsmcReplicatedMesh.C:12449,12467` 两个 offload 选择分支在入选前均检查 `canPackFlat()`，不满足的粒子留在 donor 正常 move 一次（不漏算不重算）；
   - **Checkpoint 跨布局兼容边界**：限定在旧磁盘格式可表示域（≤4 模态自由粒子），A(176 B)↔B(152 B) 双向 ASCII/binary 续算逐字段兼容，`positions` 保持 40 B binary；完整冷态往返由迁移单测独立验收。

---

## 2. 可写文件白名单（22 源码文件 + 1 通信头，纯本仓不改 `../OpenFOAM-v1706`）
同 `plan v1`（`parcels/` 4 文件、`clouds/dsmcCloud.C`、`replicatedMesh/dsmcReplicatedMesh.{H,C}`、`dsmcProcessorCloudWriter.C`、4 碰撞 + 5 反应 + 3 边界 + 2 坐标系 + `dsmcVolFields.C`），不改 `src/lagrangian/basic/` 与 `../OpenFOAM-v1706`，不重启未编译 `WIP_*` 模块。

---

## 3. 冻结验收判据（计时前冻结；改判据须升 `plan v3`）

### 3.1 正确性门禁
1. **编译期断言与触发信号**：`sizeof(dsmcParcel)==152`、`alignof==8`、启动日志打印 `slot 152 B`、`4096 slots = 622592 B`、`sec34_parcel_compact: slotBytes=152 coldAllocs=...`。
2. **编码、所有权与并发竞态单测**：
   - 振动长度 `0..5`、尾零、`65534/65535/INT32_MAX`、增缩与填零回内联，以及**负量子数准确报错**；
   - 4 整数全范围 `INT32_MIN/-32768/-32767/-1/0/32767/32768/INT32_MAX` 往返；
   - 4 类冷态共存、深拷贝源先析构、重复替换、自赋值、并发吸附/解吸、并行 OpenMP 混合模态解包 + transfer verify 零竞态；
   - 显式开启普通压缩 + 批间压缩 + `CompactVerify` 验证**确实搬粒**且哈希全过；
   - 混合批次（普通 + 扩展粒子）跨 rank 迁移与 offload 跳过校验（含截断/篡改负样本）。
3. **50w 端到端单线程（8×1，50 步 + 步 30 DLB + 步 20/40/50 写盘）与双向续算**：
   - 176 B vs 152 B（同种子 291901、同开 Sec32+33+Phase1）：全部 50 步物理历史与落盘 `processor*/` 文件 **100% 逐字节一致**，ASCII/binary A→B、B→A、B→B 续算均退出 0 且物理一致，8/8 `ever_built=0`。

### 3.2 5000w 同节点配对放行门槛（单次同节点配对，2 节点 × 4 rank × 48 线程，40 步 + 步 30 DLB + 步 40 写盘）
- **前提**：`solver_exit=0`、`Total Iterations=40`、`End main`、`stuck=0`、VMA `checkDiffKiB=0`、`8/8 ever_built=0`、生产校验前后 `6/6 + 42/42 OK`、启动记录两臂 `sha256`、粒子/能量相对差 `< 0.05%`、48 线程碰撞按历史波动记录且 `≤ 0.15%`。
- **内存放行线（分别报告 `before_owner_align`、写盘峰值、writer 返回、释放后/trim 后各点 `arena_blocks` PSS、`blockCount×slotBytes`、活粒/空槽及 8-rank 总 PSS）**：
  - 稳态（步 1/20/30/40 `before_owner_align`）、写盘峰值与写后总 PSS **均净下降 ≥ 28.0 GiB**（同步报告 10s 节点物理峰与 `sacct MaxRSS` 作佐证，每节点预期降 `≥ 14 GiB`）。
- **单次配对耗时放行线**：
  - 步 1–39 非写盘总 wall 与 `coll` 增幅均 **`≤ +1.5%`**（如实标注为单次同节点放行观测，不代替三次重复性能主张）。
