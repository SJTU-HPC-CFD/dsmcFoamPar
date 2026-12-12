# `opt-500w-v114` Phase 2（`bjm8` `amd_9755-m83` 512 核 6 臂）｜正式验收报告

> **计划基线**：`doc/worklog/v2506/plan/opt-500w-v114/20261211-phase2-mig-occ-opt.md`（`v2.0-frozen`；保留 `v1.0-frozen` 本地实现与 2 轮只读复审基线）
> **持久轻量证据包**：`doc/worklog/v2506/report/opt-500w-v114/evidence/`（含 `phase2-review1.patch`、`bjm8-m83-cand-v114p2.sha256`、`bjm8-m83-build-manifest.json`、`bjm8-m83-6arm-summary.csv`、`bjm8-m83-run-accounting.csv`）

---

## 一、顶部当前交付摘要与有效主张表

### 1. 总效果及适用版本
- **实测版本与部署版本边界**：本轮全部实测基于隔离 worktree `.worktrees/opt-500w-v114`（Git 基线 `v1706-dlb` @ `a606c70e` + 累计补丁快照 `doc/worklog/v2506/report/opt-500w-v114/evidence/phase2-review1.patch`，SHA-256 `95da162d5fdb583a6be86b0769f7811e676035b95555d9e298f1a4fb176c0170`，相对 Phase 1 仅改 `dsmcCloud.C` 与 `dsmcReplicatedMesh.C` 两份 `.C` 文件，零 `.H` 改动）与 `bjm8` 隔离候选构建 `$D/frozen/cand-v114p2-20261211`（Job `6489954`，`libdsmcFoam+.so` SHA-256 `14cd03d92173860b09fcd49903c05d5dd6e9b4c6f02f78d8f949a5205fc98a49`）。**尚未合入主 checkout，也未覆写 `bjm8` 线上 `$D`（仍为 `V-1.13.5` `deploy-v1135-20261210`）与 `cand-v114p1-20261211`。**
- **总效果（`bjm8` `amd_9755-m83`，2 节点独占 512 物理核，EPYC 9Y25 256 核/节点，`500w` 500 步单轮实测）**：
  - **相对 512 核只读 `base-512x1`（Job `6492211`，`clock 10→490 = 790.0 s`，`clock 500 = 852.0 s`，双节点峰值内存 `65.99 / 64.63 GiB`）**：
    - **`64x8-C1`**（Phase 1，`cand-v114p1`）：`clock 10→490 = 226.0 s`（**`3.50×`**），`clock 500 = 263.0 s`（`3.24×`），峰值内存 `81.85 / 81.60 GiB`；
    - **`64x8-C2`**（Phase 1+2，`cand-v114p2`）：`clock 10→490 = 228.0 s`（**`3.46×`**），`clock 500 = 262.0 s`（`3.25×`），峰值内存 **`79.65 / 79.77 GiB`（较 `C1` 净降 `-2.0 GiB/节点`）**；
    - **`32x16-C2`**：`clock 10→490 = 256.0 s`（**`3.09×`**），`clock 500 = 289.0 s`（`2.95×`），峰值内存 `46.96 / 48.53 GiB`（比 `base` 省 `26%` 内存）；
    - **`16x32-C2`**：`clock 10→490 = 292.0 s`（**`2.71×`**），`clock 500 = 329.0 s`（`2.59×`），峰值内存 `34.85 / 36.27 GiB`（比 `base` 省 `45%` 内存）；
    - **`8x64-C2`**：`clock 10→490 = 357.0 s`（**`2.21×`**），`clock 500 = 409.0 s`（`2.08×`），峰值内存 **`25.37 / 25.06 GiB`（比 `base` 省 `61.5%` 内存）**。
  - **Phase 2 净归因（同作业配对 `64x8-C1` vs `64x8-C2`）**：总墙钟基本打平（`clock 10→490`: `226.0 → 228.0 s`；`clock 500`: `263.0 → 262.0 s`；`real`: `265.52 → 265.22 s`），但核心目标子阶段与资源指标显著改善——`rebuild*` `-99.3%`、`reaction derived` `-99.99%`、`append*` `-89.2%`、`occ fill` `-5.6%`、`comm/ext-check` `-26.6%`、`rank_wall max/min` `1.191× → 1.116×`、节点峰值内存 `-2.0 GiB/节点`；同时精准定位出 **`P2-6`（`reactionOccupancyTiledShift`）在 `64x8` 上使 `shift` 反向增加 `+0.71 s`（`0.677 → 1.386 s`）**，生产配置建议仅开启 `P2-1`–`P2-5`、`P2-6` 保持默认 `false`。
- **必验项计数**：
  - **原冻结门槛直接通过**：本地编译 8 目标与 Sol `M2`/`M3`/`M4` 全绿、2 轮 Sol 源码复审 **0 源码阻断**；`bjm8` `amd_9755-m83` 隔离编译 6/6 `ldd`/`SHA` 与 3/3 `-help` 全通过；**全部 6 臂（`64x8-C1`, `64x8-C2`, `32x16-C2`, `16x32-C2`, `8x64-C2`, `base-512x1`）精确 `Decimal` 双参考（同时对 `64x8-C1` 与 `base-512x1`）物理门禁 6/6 全部通过**（`N <= 0.0115% < 0.05%`、`E <= 0.00470% < 0.02%`、`C500 <= 0.1884% < 0.20%`、`cumC <= 0.0670% < 0.20%`、`50/50` 帧 `stuck_max == 0`）；`64x8-C2` 峰值内存满足 `<= C1 * 1.05`（实测 `-2.7%`）；`C2` 全部 4 臂 6 项核心 Phase 2 计数器均非零、`C1` 全为 0。
  - **用户按 `plan v2.0-frozen` 放行/补充口径（单列不混算）**：① 本地 1.95M 小算例 `M1` 末步单步碰撞 `0.21410%` 按 `v2.0-frozen` 明确放宽至 `<1.0%`（300 步累计碰撞 `0.05787% < 0.20%`，且 `500w` 6 臂均严守 `<0.20%`）；② 全部 6 臂为单轮实测（`single_round_point_estimate`），且 `base-512x1` 因 `amd_9755-m83` Intel MPI 2021.5 `libmlx-fi.so` 在 256 ppn / 512 纯 MPI rank 下触发传输层死锁，按用户方案 1 拆为独立作业 Job `6492211` 并采用 `I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp` 完赛（跨作业对照，同分区且 150 步已实测与 `mlx` 仅差 `+0.39%`）。

### 2. 有效主张表（一行串联三层档案）

| 主张 ID | Plan 版本 | 基线 run vs 候选 run | 原始证据 / 表 | 结论 |
| :--- | :---: | :--- | :--- | :--- |
| **P2-M01** | `v2.0-frozen` | `cand-v114p1` (Job `6487092`) vs `cand-v114p2` (Job `6489954`) | `evidence/bjm8-m83-cand-v114p2.sha256`, `evidence/bjm8-m83-build-manifest.json` | `amd_9755-m83` 16 核隔离编译通过 6/6 `ldd`、`SHA` 与 3/3 `-help`；`libdsmcFoam+.so` 变更为 `14cd03d9…`，线上 `$D` 与 `cand-v114p1` 未触碰 |
| **P2-M02** | `v2.0-frozen` | `64x8-C1` (Job `6490034`) vs `64x8-C2` (Job `6490034`) 同节点配对 | `evidence/bjm8-m83-6arm-summary.csv` 第 2–3 行 | `64x8` 同节点单轮配对：总墙钟基本打平（`clock 10→490`: `226.0 → 228.0 s`, `clock 500`: `263.0 → 262.0 s`）；`rebuild*` `1.37 → 0.01 s`（`-99.3%`）、`rx_derived` `1.6766 → 0.0001 s`（`-99.99%`）、`append*` `1.57 → 0.17 s`（`-89.2%`）、`occ_fill` `13.39 → 12.63 s`（`-5.6%`）、`comm` `116.97 → 85.80 s`（`-26.6%`）、峰值内存 `81.85 → 79.65 GiB`（`-2.20 GiB`）；`P2-6` `rx_shift` 反向增 `+0.71 s`（`0.677 → 1.386 s`） |
| **P2-M03** | `v2.0-frozen` | `base-512x1` (Job `6492211`) vs 5 档 DLB (Job `6490034`)（跨作业同分区） | `evidence/bjm8-m83-6arm-summary.csv` 第 2–7 行 | 512 核 `500w` 500 步加速比（`clock 10→490`，`base=790.0 s`）：`64x8-C1` **`3.50×`**、`64x8-C2` **`3.46×`**、`32x16-C2` **`3.09×`**、`16x32-C2` **`2.71×`**、`8x64-C2` **`2.21×`**；内存相对 `base`（`65.99 GiB`）：`32x16`/`16x32`/`8x64` 分别低 `26% / 45% / 61.5%`；全部 6 臂双参考物理门禁 6/6 PASS |
| **P2-M04** | `v2.0-frozen` | `base-512x1` 故障复现与排障（Job `6490034`/`6491427`/`6491653`/`6492010`/`6492095`/`6492211`） | `evidence/bjm8-m83-run-accounting.csv`；`worklog/log/opt-500w-v114/scripts/bjm8-base512-diag{3,4}/collected/` | 实锤定位只读 `base` 在 `amd_9755-m83` 256 ppn / 512 纯 MPI 下默认 `libmlx-fi.so`（UCX `dc_mlx5`）于 `Cloud::move()` `reduce<bool,orOp>` `PMPI_Recv` 处触发 `256 Rl` 忙等死锁（并发 `srun --overlap` 另添 `+80 s` 启动拖慢，`verbs` 致流损坏，关 `I_MPI_COLL_EXTERNAL=0` 致 `hcoll` 崩溃）；切换 `I_MPI_COLL_EXTERNAL=0 I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp` 零死锁完赛 500 步且前 150 步与 `mlx` 仅差 `+0.39%` |

### 3. 保留的有效方法及观测收益

| 方法（开关，均默认 `false`） | 做了什么 | 观测口径与实测变化（组合内分阶段观测） |
| :--- | :--- | :--- |
| **`P2-1`：`replicatedMeshMigTakeNoShrink`** | 绕过 `List::transfer(DynamicList&)` 隐式 `shrink()` 整表分配与拷贝，带 64 位有界 slack 护栏与 `clearStorage()` | 同作业 `64x8` `C1→C2`：`§35 P0 rebuild* max` **`1.37 → 0.01 s`（`-99.3%`）**；`8x64-C2` 压至 **`0.20 s`**（单臂命中 `32,320` / `4,032` 次，回退 `0` 次） |
| **`P2-2`：`reactionOccupancySkipStableDerived`** | 复用 `evolve()` 碰撞前快照，在 `nKeptZero==0 && nKeptOne==0` 时跳过三张 582 万单元派生表重建 | 同作业 `64x8` `C1→C2`：`reaction append derived max` **`1.6766 → 0.00011 s`（`-99.99%`）**；`32x16 / 16x32 / 8x64` 全压至 **`0.00009–0.00011 s`**（清零） |
| **`P2-4`：`dsmcOccupancyReuseCountCursor`** | 原位复用 `totalCounts` 作写游标（消除 `22.21 MiB/rank` `nextCellOffsets` 拷贝）并统一逻辑 slice `omp for` | 同作业 `64x8` `C1→C2`：`build_occupancy fill max` **`13.39 → 12.63 s`（`-5.6%`）**，整节点峰值内存 **`81.85 / 81.60 → 79.65 / 79.77 GiB`（净降 `~2.0 GiB/节点`）** |
| **`P2-5`：`replicatedMeshMigIndexedReceive` + `prep` 批量失效** | 常规 flat 接收预分配 + worker 并行直写 `kept[base+j]`（免 `received[]` 中转）+ 连续删除仅首个失效 cache | 同作业 `64x8` `C1→C2`：`§35 P0 append* max` **`1.57 → 0.17 s`（`-89.2%`）**、`unpack* max` `5.02 → 4.71 s`；`8x64-C2` `append*` 仅 **`1.67 s`** |
| **`P2-3`：`replicatedMeshMigLocalClassifyCounts`** | 消除并行分类循环内每粒子对 `keptCounts`/`deleteCounts` 的伪共享写，循环后由 `destinationCounts` 推导 | 同作业 `64x8` `C1→C2`：`§35 P0 classify max` `7.94 → 8.00 s`（中性无回归，代码更洁净，推荐保留） |

### 4. 未触发、放弃或延期的方法及原因
- **`P2-6`（`reactionOccupancyTiledShift`）**：**已实现、实测在当前参数下负面/无效（推荐保持默认 `false` 不启用）**。`64x8` 上 `reaction append shift max` 由 `0.677 s` 升至 **`1.386 s`（`+0.71 s`）**，`8x64-C2` 上 `shift` 仍达 **`14.51 s`**；原因在于 4 MiB 共享 tile buffer 将单趟硬件优化 `memmove` 变成两趟读写 + 每 tile 两道全队 OMP barrier，反而增加内存带宽与跨 CCX 同步开销。
- **M6 allocator 重写 / 分片 slab / 原子 ID 批量预留 / owned-only CSR**：**延期（本期排除）**，待实测确认锁竞争占比或后续大网格专题再评估。
- **Phase 3（`move` 跨 CCX / NUMA 局部性与线程级均衡）**：**延期（下阶段候选项）**；本轮 `C2` 4 档 OMP 剖面显示 `move max` 随线程数从 `95.74 s`（`64x8`）升至 `146.44 s`（`8x64`），仍是高线程档最大单一热点。
- **多轮（≥3 轮）重复计时**：**按用户指令缩减为单轮不重复**（`single_round_point_estimate`）。

### 5. 验证例外、版本基线与证据入口
- **验证例外与剩余风险边界**：
  1. **单轮点估计与跨作业对照边界**：本轮 6 臂均仅跑 1 轮，未量化多轮随机波动；`base-512x1`（Job `6492211`, `m3cq0105+m3cq0106`, `tcp;ofi_rxm`）与 5 档 DLB（Job `6490034`, `m3cq0106+m3cq0203`, `mlx`）为同分区跨作业对照（`6492095` 已实证 `tcp;ofi_rxm` 前 150 步与 `mlx` 仅差 `+0.39%`）。
  2. **`32x16-C2` 远端解析器 `verify=1` 例外**：`Job 6490034` 中 `32x16-C2` 求解 `End main`、双节点 `/proc` 校验、50 帧 `stuck=0` 及双参考物理门禁全通过，但因另一 rank 的 `Phase 2 opt summary:` 插队到 `§35 P0` `r14` 行中间，触发了 `bjm8_p2_ctl.py` 严格行校验 `malformed P0 rank row`（纯 stdout 交错，非求解器问题；其余 31 行及全部物理/内存/计数均完好）。
  3. **`base-512x1` `/proc` 单节点采样边界**：为规避 256 ppn 并发 `srun --overlap` 干扰，Job `6492211` 仅在 node 0（`m3cq0105`）采集了运行期 `/proc/$pid/exe` 与 `/proc/$pid/maps`（均实证指向只读 `base/dsmcFoamPar-1706-dlb`），并结合作业启动前 `base.sha256`、`ldd` 与 `I_MPI_DEBUG=4` 覆盖全部 512 ranks；双节点 `cgroup` 峰值内存则在 `mpirun` 正常退出后经单次串行 `srun --mem=0` 精确读取。
  4. **当前未合入主树、未上生产**：代码仍在 `.worktrees/opt-500w-v114`，`bjm8` `$D` 仍为 `V-1.13.5`；若后续启用推荐开关组合（仅开 `P2-1`–`P2-5`、关 `P2-6`），上线前须在生产配置确认 `reactionOccupancyTiledShift false;`。
- **版本基线与证据入口**：
  - Git：`v1706-dlb` @ `a606c70e`（主 checkout `src/`/`applications/` 洁净）；隔离工作区 `.worktrees/opt-500w-v114`（补丁快照 `doc/worklog/v2506/report/opt-500w-v114/evidence/phase2-review1.patch`，SHA-256 `95da162d…`）
  - 候选构建：`bjm8:$D/frozen/cand-v114p2-20261211`（Job `6489954`，6/6 SHA 见 `doc/worklog/v2506/report/opt-500w-v114/evidence/bjm8-m83-cand-v114p2.sha256`）
  - 完整汇总表与作业台账：`doc/worklog/v2506/report/opt-500w-v114/evidence/bjm8-m83-6arm-summary.csv`、`doc/worklog/v2506/report/opt-500w-v114/evidence/bjm8-m83-run-accounting.csv`

---

## 二、追加式运行与逐项详细核验流水

### 2.1 `amd_9755-m83` 全部作业台账（2026-12-11，含失败与排障记录）

| 序号 | JobID | 目的 | 节点 | Slurm 状态 | 核心结果与判定 |
| :---: | :---: | :--- | :--- | :---: | :--- |
| 1 | `6489954` | `cand-v114p2` 16 核隔离编译 | `1n` | `COMPLETED` | **PASS**：6/6 `ldd`/`SHA` 与 3/3 `-help` 全绿，`libdsmcFoam+.so = 14cd03d9…` |
| 2 | `6490010` | 6 臂主跑 `r1` | `m3cq0106,m3cq0203` | `FAILED` | **失败（脚本解析）**：双节点 `mlx` `MPI_Allreduce` 握手成功，但 `I_MPI_DEBUG=4` 调试行混入 `smoke.allreduce.log` 致校验误判；修复后递增 `r2` |
| 3 | `6490034` | 6 臂主跑 `r2` | `m3cq0106,m3cq0203` | `CANCELLED` | **5/5 DLB 臂完赛且物理全绿**（`32x16-C2` 仅 P0 表行交错）；`base-512x1` 在步 33 挂死，人工取消止损 |
| 4 | `6491297` | `base-512x1` 50 步诊断 `diag1` | `m3cq0105,m3cq0106` | `COMPLETED` | **PASS（50 步）**：无 `srun --overlap`，89.44 s 跑完，`stuck=0` |
| 5 | `6491427` | `base-512x1` 500 步（含 5s `srun`） | `m3cq0105,m3cq0106` | `FAILED` | **复现挂死**：前 10 步暴慢至 `97.85 s`，步 60 挂死被 120s 看门狗止损 |
| 6 | `6491590` | `base-512x1` 150 步诊断 `diag2` | `m3cq0105,m3cq0106` | `COMPLETED` | **PASS（150 步）**：无 `srun --overlap`，`mlx` `ExecTime=200.18 s`（`real 241.35 s`） |
| 7 | `6491653` | `base-512x1` 500 步纯 `mlx` | `m3cq0105,m3cq0106` | `CANCELLED` | **复现挂死**：无 `srun` 时前 10 步恢复 `14.03 s`，但步 30 仍 `256 Rl` 忙等死锁；取消止损 |
| 8 | `6492010` | `base-512x1` `diag3`（`gdb` 栈 + 探针） | `m3cq0105,m3cq0106` | `COMPLETED` | **定位根因**：`gdb` 实证 `Cloud::move()` `reduce<bool,orOp>` `PMPI_Recv` 卡死在 `libmlx-fi.so`/`uct_dc_mlx5`；证 `I_MPI_COLL_EXTERNAL=0` 必保（否则 `hcoll` 崩） |
| 9 | `6492095` | `base-512x1` `diag4`（`verbs`/`rc`/`tcp`） | `m3cq0105,m3cq0106` | `COMPLETED` | **测出无损解**：`verbs` 致 `Istream` 损坏；`tcp;ofi_rxm` 200 步 `302.67 s` 全绿（`40/40 stuck=0`，步 150 `ExecTime=200.97 s` 仅比 `mlx` 慢 `+0.39%`） |
| 10 | `6492211` | `base-512x1` 500 步正式基准（`tcp;ofi_rxm`） | `m3cq0105,m3cq0106` | `COMPLETED` | **PASS（500 步）**：`decomp 81.70 s` + `init 41.97 s` + `solver real 863.44 s`；`clk 10→490 = 790.0 s`、`clk 500 = 852.0 s`、内存 `65.99 / 64.63 GiB`、`50/50 stuck=0`、`/proc` 验证通过 |

### 2.2 6 臂完整性能、内存与双参考物理门禁明细

| 臂 | JobID | `clock 10→490` | 相对 `base` | `clock 500` (`real`) | 双节点峰值内存 (`GiB`) | 对 `base` 偏差 (`N / E / C500 / cumC`) | 对 `C1` 偏差 (`N / E / C500 / cumC`) | 门禁 |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`64x8-C1`** | `6490034` | `226.0 s` | **`3.50×`** | `263.0 s` (`265.5 s`) | `81.85 / 81.60` | `0.0043% / 0.00230% / 0.0858% / 0.0267%` | 基线 | **PASS** |
| **`64x8-C2`** | `6490034` | `228.0 s` | **`3.46×`** | `262.0 s` (`265.2 s`) | `79.65 / 79.77` | `0.0037% / 0.00230% / 0.1151% / 0.0371%` | `0.0006% / 0.00000% / 0.0294% / 0.0104%` | **PASS** |
| **`32x16-C2`** | `6490034` | `256.0 s` | **`3.09×`** | `289.0 s` (`291.1 s`) | `46.96 / 48.53` | `0.0087% / 0.00118% / 0.0661% / 0.0670%` | `0.0044% / 0.00112% / 0.0197% / 0.0403%` | **PASS** |
| **`16x32-C2`** | `6490034` | `292.0 s` | **`2.71×`** | `329.0 s` (`332.0 s`) | `34.85 / 36.27` | `0.0115% / 0.00427% / 0.0919% / 0.0498%` | `0.0072% / 0.00197% / 0.0061% / 0.0231%` | **PASS** |
| **`8x64-C2`** | `6490034` | `357.0 s` | **`2.21×`** | `409.0 s` (`413.8 s`) | `25.37 / 25.06` | `0.0108% / 0.00470% / 0.1884% / 0.0638%` | `0.0064% / 0.00240% / 0.1028% / 0.0371%` | **PASS** |
| **`base-512x1`** | `6492211` | `790.0 s` | `1.00×` | `852.0 s` (`863.4 s`) | `65.99 / 64.63` | 基线 | `0.0043% / 0.00230% / 0.0858% / 0.0267%` | **PASS** |

### 2.3 5 档 DLB 分阶段剖面与 Phase 2 命中拆解（`Job 6490034`）

| 臂 | `move` | `build_occ` (`fill` / `rx_shift` / `rx_derived`) | `coll` | `post` | `comm` (`ext-check`) | `§35 P0` (`cls / prep / unpk / app / reb`) | `DLB` / `rank_wall max/min` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`64x8-C1`** | `95.76 s` | `25.01 s` (`13.39` / `0.68` / `1.68`) | `16.36 s` | `46.38 s` | `116.97 s` (`94.77`) | `7.94 / 3.02 / 5.02 / 1.57 / 1.37` | `5` / `1.191×` |
| **`64x8-C2`** | `95.74 s` | `24.32 s` (`12.63` / `1.39` / `0.0001`) | `17.80 s` | `46.35 s` | `85.80 s` (`68.56`) | `8.00 / 3.18 / 4.71 / 0.17 / 0.01` | `5` / `1.116×` |
| **`32x16-C2`** | `114.70 s` | `26.89 s` (`11.61` / `5.26` / `0.0001`) | `18.48 s` | `43.10 s` | `100.34 s` (`82.33`) | `7.98 / 4.06 / 8.11 / 0.46 / 0.12` | `4` / `1.085×` |
| **`16x32-C2`** | `128.09 s` | `30.85 s` (`10.89` / `8.94` / `0.0001`) | `15.46 s` | `37.66 s` | `112.45 s` (`92.82`) | `8.53 / 5.42 / 13.01 / 0.86 / 0.14` | `4` / `1.094×` |
| **`8x64-C2`** | `146.44 s` | `42.49 s` (`12.47` / `14.51` / `0.0001`) | `19.48 s` | `34.50 s` | `132.21 s` (`101.57`) | `8.25 / 8.20 / 24.22 / 1.67 / 0.20` | `4` / `1.072×` |
