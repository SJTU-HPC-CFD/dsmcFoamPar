# `opt-500w-v114` Phase 2｜迁移热路径与 `build_occupancy` 扩展性优化计划

- **Plan 版本**：`v2.0-frozen`（于 `2026-12-11` 经用户决策卡 `dc-20261211-m83p2go` 升版冻结；保留 `v1.0-frozen` 本地实现与 2 轮源码复审基线，**不改已通过 2 轮只读终审、0 源码阻断的 Phase 1+2 业务源码**，仅将 `bjm8` 编译与 500 步实测切换至 `amd_9755-m83` 分区 2 节点 512 核 6 臂单轮矩阵：`C2`×`64r×8t / 32r×16t / 16r×32t / 8r×64t` + `C1`×`64r×8t` + `base`×`512r×1t`）
- **专题目录**：`doc/worklog/v2506/{plan,report}/opt-500w-v114/`，`worklog/log/opt-500w-v114/`
- **开发隔离**：直接复用既有隔离工作区 `.worktrees/opt-500w-v114`（建立在 Phase 1 补丁 `phase1-review1.patch` 之上），保持主 checkout 与 `bjm8` 线上 `$D`（`deploy-v1135-20261210`）洁净未动
- **前置基线**：
  - Git 基线：`v1706-dlb` @ `a606c70e` + Phase 1 补丁快照 `doc/worklog/v2506/report/opt-500w-v114/evidence/phase1-review1.patch`（SHA-256 `2ebb35d8...`）
  - `bjm8` 对比基线：`cand-v114p1-20261211`（Job `6487092`，Phase 1 `C1`；500 步 6 臂数据见 Job `6487216`）与线上 `$D`（`deploy-v1135-20261210`，`B0`）
- **风险档位**：高风险任务（涉及粒子指针生命周期、OpenMP 多线程读写与 occupancy 重建/追加路径）
- **前期只读勘察与预审档案**：
  - Astra 摸底：`doc/worklog/v2506/plan/opt-500w-v114/20261211-phase2-astra-explore.md`（0-Token 审计 `SSH=0`）
  - Sol 预审：`doc/worklog/v2506/plan/opt-500w-v114/20261211-phase2-sol-prereview.md`（0-Token 审计 `SSH=0`）

---

## 运行补充约束（含生效起点）

- **自 `run-01` 起生效（继承 Phase 1 全部 `bjm8` 约束 + Sol 预审修订）**：
  1. **纯 `.C` 实现与启动快照开关策略**：经 Sol 预审确认，全部 6 项优化（`P2-1`–`P2-6`）均**无需修改任何 `.H` 文件或类布局**（业务源码仅改 `dsmcCloud.C`、`dsmcReplicatedMesh.C`）；所有新增开关均为**启动快照语义**（在 `.C` 内按实例在构造时缓存读取、析构时清理注册，热路径零字典查找），全部默认 `false` 保持向后兼容。本地使用既有专题入口 `bash worklog/log/opt-500w-v114/scripts/local_build.sh pre` / `post` 验证 6 件 `ldd`、3 个绝对路径 `-help` 与 SHA。
  2. **`bjm8` 隔离边界与断行解析修复**：
     - 新建独立控制器 `worklog/log/opt-500w-v114/scripts/bjm8_p2_ctl.py`（不破坏已归档的 `bjm8_p1_ctl.py`），目标隔离候选目录为 `$D/frozen/cand-v114p2-20261211/`，独立运行目录为 `$D/case/ltz-paper/runs/opt-500w-v114-p2-20261211/`（**严禁覆写 `cand-v114p1-20261211`、`deploy-*` 或线上 `$D`**）；
     - 同步修复 `other_residual max [s] =` 跨 rank stdout 交错断行解析问题（支持跳过插队的 `sec34_p3_4d1` / `sec32c_` 行读取下一行数值，并在 `--self-test` 中用 Job `6487216` `8x48-B0` 真实交错日志与缺失数值负样本双向验证）；
     - `C1` 与 `C2`（或 `B0` 与 `C2`）在同 2 节点独占作业内各臂独立覆写 `WM_PROJECT_USER_DIR` / `FOAM_USER_APPBIN` / `FOAM_USER_LIBBIN` / `LD_LIBRARY_PATH`，运行前 `ldd` + 双节点 `/proc/<pid>/exe` & `/proc/<pid>/maps` 实证零串库。
  3. **内存上限硬红线**：本阶段**严禁新增任何网格级每线程缓冲**（`5,822,470 cells × 4 B = 22.21 MiB/线程`）；`P2-4` 净减少 `22.21 MiB/rank` 临时表，`P2-6` 仅使用单次调用堆分配的 `<= 4 MiB/rank` 共享 scratch；`bjm8` 同配比 `C2` `cgroup memory.current` 峰值不得超过对应 `C1` 臂 `+5%`（`64r×8t` 实测对照），其余三档监控不接近 `amd_9755-m83` 整节点可用限额（`256 × 2764M ≈ 691 GiB`）。
- **自 `plan v2.0-frozen` / `amd_9755-m83` 运行起生效（新增分区迁移与门禁细化约束）**：
  4. **`amd_9755-m83` 2 节点 512 核拓扑与编译/运行边界**：
     - 硬件实测（Job `6487577`, `m3cq0105`）：双路 EPYC 9Y25，**256 核/节点**（NUMA `0-127`, `128-255`）、**32 CCX × 8 核**、`mlx5_0`、`DefMemPerCPU=2700M` / `MaxMemPerCPU=2764M`；既有 `$D` 与 `cand-v114p1-20261211` 二进制可直接复用；
     - `cand-v114p2-20261211` 隔离编译在 `amd_9755-m83` 执行（`-p amd_9755-m83 -N 1 -n 16`, `WM_NCOMPPROCS=6`，6/6 `ldd` + 3/3 绝对路径 `-help` + 6/6 SHA 逐件核验并确认 `libdsmcFoam+.so` 与 `cand-v114p1` 不同，纯 `.C` 改动允许其余 5 件相同）；
     - 2 节点 512 核 500 步 6 臂作业申请 `-p amd_9755-m83 -N 2 --ntasks-per-node=256 --exclusive`（`--time` 按实机分区 `MaxTime` 校验不越限），使用独立远端目录 `$D/case/ltz-paper/runs/opt-500w-v114-p2-m83-20261211/`；
     - 作业开头先跑一次轻量 2 节点跨节点 `mlx5_0` MPI 握手冒烟（验证 2 节点 `mpirun` 与双节点启动正常）后再依次运行 6 臂；
     - 4 档 DLB 臂均须通过 256 核 / `0-127,128-255` / 32 CCX 绑核断言（每 rank 核集全部落在单 NUMA 内，`64r×8t` 严格单 CCX）；`base-2n-512x1` 臂在独立目录从只读模板 `$D/case/ltz-paper/base/ocm-moss3d/500wcell-1.5yiparticle-scale/template` 复制，设置 `numberOfSubdomains 512`、`endTime 0.0025`、`writeControl timeStep`、`writeInterval 10000`，加载 `OpenFOAM-v1706/etc/rebashrc` + 只读 `base/dsmcFoamPar-1706-dlb`（校验 2 件 bin SHA），执行 `decomposePar -force` → `mpirun -n 512 -ppn 256 dsmcInitialise+ -parallel` → `mpirun -n 512 -ppn 256 dsmcFoam+ -parallel`（`OMP_NUM_THREADS=1`, `I_MPI_PIN_CELL=core`, `I_MPI_PIN_DOMAIN=core`）。
  5. **`bjm8_p2_ctl.py` 脚本两处边界补紧（吸收 Sol 第 2 轮只读复审意见）**：
     - 内存采样校验新增**最大相邻采样时间间隔检查**（除 `>=10` 采样点与首尾时间跨度覆盖外，相邻点最大间隙不得超过硬阈值，防大空洞假绿）；
     - `Phase 2 opt summary:` 命中计数解析改为**严格整行精确单键整型匹配**（拒绝浮点值如 `=1.0` 及同行重复键如 `k=0 ... k=1`），并补入 `--self-test` 正反例。

---

## 1. 实证热点拆解（Job `6487216` 500 步 `C1` + Astra/Sol 核实）

| 热点 | `48x8-C1` | `16x24-C1` | `8x48-C1` | 已核实的真实代码根因 |
|---|---:|---:|---:|---|
| **`rebuild*`**（`M:8321–8350`, `C:5019–5050`） | `0.6–3.7 s` | `~5–8 s` | **`14.38 s`** (`r1`) | `List::transfer(DynamicList&)` 隐式先调用 **`shrink()`**（`new[]` + 复制 25M 指针 + `delete[]`），纯冗余整表拷贝，无锁 |
| **`build_occ` 反应 `derived`**（`C:1714–1768`） | `2.32 s` | `3.11 s` | **`4.08 s`** | 三档均 `nKeptZero==0 && nKeptOne==0`，成员不变仍每步两扫 582 万全网格重建三张派生表 |
| **`build_occ` 反应 `shift`**（`C:1597–1677`） | `0.84 s` | `4.20 s` | **`11.29 s`** | 单线程高→低 `memmove` 搬移千万级粒子指针（含扩容与插入） |
| **`build_occ` 完整 `fill`**（`C:1156–1239`） | `9.76 s` | `10.31 s` | **`14.53 s`** | 每步整表分配复制 `22.21 MiB` `nextCellOffsets` 作写游标 + 单线程扫 active list；旧 `count/fill` 以 `tid` 隐式绑 1 个 slice |
| **`classify`**（`M:7833–7858`） | `3.5–6.1 s` | `~8–11 s` | **`15.97 s`** (`r7`) | 并行循环内逐粒子更新相邻 `kept/delete` 计数存在伪共享写（与 `destinationCounts[myRank_]` 恒等） |
| **`append*` + `prep`**（`M:8020–8039, 8248–8267`） | `~5–8 s` | `~15–20 s` | **`14.98 + 15.32 s`** | 净接收 rank `kept` 逐 chunk 扩容 + `received[]` 二次中转；`prep` 逐粒子重复失效 traversal cache |

---

## 2. 技术设计方案（已吸收 Sol 预审全部 6 项修法，全部默认 `false`）

### 2.1 Wave A 核心必做包（`P2-1`–`P2-5`，纯 `.C`，零新增缓冲，净降内存）

1. **`P2-1`：`replicatedMeshMigTakeNoShrink`**（`dsmcCloud.C:5019–5050`）
   - 经 Sol 核实 v1706 `List::transfer(List&)` 接管 donor 的逻辑 `size_`（非 `capacity_`）与 `v_` 并置空 donor，随后立即调用 `donor.clearStorage()` 归零 `capacity_`（空指针安全、零双删、零越界读 slack）；
   - 以 64 位宽整数校验有界 slack 护栏（默认 `capacity <= max(size + 65536, size * 5 / 4)`），超预算自动回退原 `shrink()` 路径；常规 flat 与 batched 路径分别记录命中次数、回退次数与最大滞留 slack 字节。

2. **`P2-2`：`reactionOccupancySkipStableDerived`**（`dsmcCloud.C:1463–1789, 4521–4562`）
   - **修正快照时点（Sol 反例 2）**：严禁在 `updateOccupancyAfterReactions()` 内复查已被新建粒子清零的 `occupancyOrderedParcelsValid_`，改为依据 `evolve()` 碰撞前已保存的**完整有效快照状态** + 保留全部既有结构 guard，且**严格限定仅由 `evolve()` 反应追加入口启用**（位于 DLB 之前，保证 owner 稳定）；
   - 当且仅当上述前置条件满足且 `nKeptZero == 0 && nKeptOne == 0` 时，**仅跳过 `C:1714–1768` 三张派生表重建**；`offsets`（含末尾哨兵）与已物化表（`cellOccupancyMaterialized_`）照常更新；非法 cell/owner 继续 fatal，超 10% 阈值、含 `e-` 或晚失效照常回退全重建。

3. **`P2-3`：`replicatedMeshMigLocalClassifyCounts`**（`dsmcReplicatedMesh.C:7833–7858`）
   - 移除并行分类循环中每粒子对 `keptCounts[s]` / `deleteCounts[s]` 的共享写，slice 结束后直接赋 `keptCounts[s] = destinationCounts[s][myRank_]`、`deleteCounts[s] = (end - begin) - keptCounts[s]`；保留 pack 阶段三类终点断言。

4. **`P2-4`：`dsmcOccupancyReuseCountCursor`**（`dsmcCloud.C:883–1239`）
   - 在前缀和第 2 遍最后一次读取 `totalCounts[i]` 时，先保存 `count`，将累计值 `acc` 写入 `totalCounts[i]` 作原位写游标，再推进 `acc` 写 `offsets[i+1]`；串行扫描各逻辑 slice 私有计数直接消费复用后的 `totalCounts`，消除 `C:1156` 的 `22.21 MiB` `nextCellOffsets` 分配与拷贝（下轮 `C:1020–1028` 照常全清）；
   - **逻辑 slice 统一化（Sol 反例 4）**：将 `reset`、`count`、串行游标分配与 `fill` 全部改为以**逻辑 slice `0..nSlices-1`** 为下标，`count` 和 `fill` 使用 `#pragma omp for schedule(static)` 覆盖全部 slice，串行游标分配按 slice 升序，每 slice 仍先写主段再写追加段（杜绝缩队时漏 slice 或越界写），完整保留 `OMP=1` 与空 rank 分支。

5. **`P2-5`：`replicatedMeshMigIndexedReceive` 与 `prep` 批量失效**（仅限**常规 flat 分支**，`dsmcReplicatedMesh.C:7786, 8020–8049, 8169–8347`，**不触碰 batched DLB 与流式回退**）
   - **索引接收（吸收 Sol 反例 5）**：对 `Alltoall` 返回的 `uint64_t` **字节数**逐源校验 `sizeof(dsmcParcel::TransferData)`（沿用现有 `recordBytes`）整除性，用 `uint64_t` 累计总入站记录数并检查 `label` 上界；进入接收循环前若 `oldKeptSize + totalInbound > kept.capacity()` 则一次性 `setCapacity` 精确扩容；对每个非空 chunk，主线程记录 `base = kept.size()` 并先调 **`kept.setSize(base + nChunk)`**（防 `FULLDEBUG` 越界），worker 并行直写 `kept[base + j]`（免 `received[]` 中转），join 后主线程按 `0..nChunk-1` 原序挂入 `IDLList`；接收完毕断言 `kept.size() == oldKeptSize + totalInbound == cloud.size()`；MPI/解包异常保持直接终止语义；
   - **`prep` 批量失效**：在常规 flat 连续删除循环中，首个非空元素走 `deleteParcel` 触发一次 traversal cache 失效，余项按原序直接走基类 `deleteParticle`（Sol 已确认摘链/析构/arena 归还全链路无 cache 读者），空批不触发。

### 2.2 Wave B 可选增强项（`P2-6`，纯 `.C`，单次调用 `<= 4 MiB/rank` 堆 scratch）

6. **`P2-6`：`reactionOccupancyTiledShift`**（`dsmcCloud.C:1571–1676`）
   - 仅当 `nThreads > 1` 且总搬移旧指针数超过阈值（默认 `>= 262,144` 指针 ≈ `2 MiB`）时启用，小搬移走原串行路径；
   - `resize` 在启队前完成；调用线程单次堆分配固定上限 `<= 4 MiB` 的共享 scratch（`524,288` 指针，用毕立即释放，不改 `.H`、不跨 cloud 共享 `static`）；
   - **防覆盖与防死锁（Sol 反例 6）**：严格按**源下标从高到低**对等偏移区段切片，单个 OMP team 走统一 tile 循环，每个 worker 在每 tile 均到达“读完→写完”两道 `#pragma omp barrier`（空子区间同样参与同步），以 worksharing 按实际队宽分配；team join 后主线程按原序插入新粒子。

---

## 3. 科学计算 5 字段派活与验收契约

- **改动假设**：在 Phase 1（`C1`）基础上以纯 `.C` 方式落地 `P2-1`–`P2-5`（及可选 `P2-6`），在不新增每线程网格内存、不改 `.H` 与浮点选项的前提下，消除 `rebuild*` `shrink()` 整表拷贝、反应 `derived` 无效全网格扫、`classify` 伪共享写、`fill` `22.21 MiB` 临时表拷贝、`append*` 扩容/中转与 `prep` 重复失效（及可选 `shift` 串行搬移），预期显著压低 `8x48` / `16x24` / `48x8` 对应子阶段耗时并带动 `clock 10→490` 净降（具体秒数为待测假设）。
- **参考基线**：
  - 源码基线：`.worktrees/opt-500w-v114`（`a606c70e` + `phase1-review1.patch`）；仅改 `dsmcCloud.C`、`dsmcReplicatedMesh.C` + 新增 `bjm8_p2_ctl.py` 与本地测试脚本；
  - `bjm8` 500 步测试矩阵（`plan v2.0-frozen`）：同 2 节点独占作业（`amd_9755-m83`, 512 核），**6 臂单轮不重复**（`endTime 0.0025`）：
    - `64x8-C1`（`cand-v114p1-20261211`，Phase 1 主力对照）
    - `64x8-C2`、`32x16-C2`、`16x32-C2`、`8x64-C2`（`cand-v114p2-20261211`，Phase 1 + `P2-1`–`P2-6` 全开）
    - `base-512x1`（只读 `base/dsmcFoamPar-1706-dlb`，512r×1t 纯 MPI 对照）
- **正确性承诺**：
  - **精确不变量**：① 粒子总数、发收全局守恒、每个有效载荷恰好一次；② `IDLList` 正反遍历与 `size()` 一致、无 UAF/双删、`donor.capacity()==0`；③ 固定输入下 `cellOccupancy`（逐 cell 粒子指针序列、offsets 哨兵）及三张派生表与关闭开关参考**逐元素一致**；④ `stuck_max == 0`（50/50 帧）；⑤ 全部新开关默认 `false` 时与 Phase 1 `C1` 行为等价；
  - **观测物理偏差门禁**：`bjm8` `500w` 各 DLB 臂相对 `64x8-C1`（及 `base-512x1` 参考）严守 **粒子 `< 0.05%`、能量 `< 0.02%`、末步与 50 帧累计碰撞 `< 0.20%`**；本地 1.95M 小算例 `M1`（仅 ~24 万单步碰撞，泊松统计涨落约 `0.29%`/1σ）约定 **粒子 `< 0.05%`、能量 `< 0.05%`、300 步累计碰撞 `< 0.20%`、单步碰撞 `< 1.0%`**（`M1` 已实测通过：`N 0.01588%`、`E 0.00698%`、累计碰撞 `0.05787%`、末步 `0.21410%`）；`§35 P0` 作诊断观测；
  - **内存上限门禁**：新增每线程网格 scratch `== 0`；`bjm8` `64x8-C2` `cgroup memory.current` 峰值不超过 `64x8-C1` `+5%`，其余各臂双节点峰值完整记录并远低于 `amd_9755-m83` 节点限额；
  - **本期排除项**：M6 allocator 重写/分片 slab、原子 ID 预留、owned-only CSR、`move`（Phase 3）、主树合入与 `bjm8` 线上 `$D` 发布。
- **必须触发的行为与验证矩阵**：
  - **本地 WSL（Sol `--ssh --effort medium --test` + 比较器负样本）**：
    - `M1`：`zb-cylinder-react-validate` 复制副本 `2r×4t` 300 步，对照新开关全关（`C1`）vs 全开（`C2`）物理、内存与 `stuck=0`；
    - `M2`：2/4 ranks × OMP `1/2/4/8` 覆盖 `0/1/T-1/T/T+1` 粒子、空 rank、非整除 slice、多 chunk 双槽、净接收扩容、反复 DLB/compact、`size=0<capacity` 与 slack 护栏回退、缩队场景（count 与 fill 实际队宽不同对照串行逻辑切片参考序列）；
    - `M3`：反应追加全状态覆盖 `0→1`、`0→多`、`1→2`（断言必回退重建）、`≥2→更多`（断言命中 `skipDerived`）、末 cell、已物化更新与未物化懒构建、含 `e-` 与超 10% 回退、及若启用 `P2-6` 覆盖跨 tile 与小搬移旁路，逐 cell 核对 `offsets` 与三表完全一致；
    - `M4`：独立命中计数日志（`noShrinkHits/Fallback`、`skipDerivedHits/Fallback`、`indexedRecvChunks`、`tiledShiftHits/Bypass`）+ 比较器负样本 + `bjm8_p2_ctl.py --self-test`（含 Job `6487216` `8x48-B0` 交错断行真日志回放与缺失数值负样本）。
  - **`bjm8` 上机门禁**：
    - 隔离编译 `$D/frozen/cand-v114p2-20261211`（16 核，`6/6 ldd` + `3/3 -help` + SHA 确认与 `cand-v114p1` 不同）；
    - 同作业 6 臂各臂运行前 `ldd` + 双节点 `/proc/<pid>/exe` & `/proc/<pid>/maps` + 逐臂 `verify.exit` / `memory.current` + 各 Phase 2 分支命中计数与分阶段耗时拆解。
- **预算上限与停止线**：
  - `bjm8` Phase 2 封顶 **1 次 16 核隔离编译作业 + 1 次 2 节点 500 步 6 臂作业（异常修复最多再补 1 次，总计 ≤ 4 节点时）**；出现并发崩溃、守恒破损或同错无新证据即停。
