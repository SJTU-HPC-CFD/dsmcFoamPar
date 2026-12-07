# Section 35｜第一批 500w 零代码削峰 A/B + 第二批 2A/2B 纯本仓内存优化计划（v2 冻结定稿）

> **状态**：**v2 冻结定稿**（已由决策卡 `dc-20261207-sec35-plan-kickoff` v1 用户签批通过，开工执行；融合 Astra 只读架构方案 [20261207-sec35-arch-astra.md](20261207-sec35-arch-astra.md) 与 Sol 交叉预审 [20261207-sec35-prereview-sol.md](20261207-sec35-prereview-sol.md) 全部 8 项修补）。

## 0. 运行补充约束（含生效起点）
- **自 `sec35` 首个 run 起生效**：
  - 本地主工作仓：`/home/superxcx/code/OpenFoam/OF-1706/hyStrath_dlb`（分支 `v1706-dlb` @ `221ef1051fb7153095b98e17faeaa7e3b0cfc8d4`，主树已同步 Section 34 r3 36/36 文件；保留 dirty worktree，严禁自动 `git commit` / `git push`）。
  - 严格只读禁动目录：`/home/superxcx/code/DSMC/dsmcFoam++/hyStrath_xcx`、`../OpenFOAM-v1706`。
  - 超算主机：`bjm8`（`amd_m8_768` 分区，编译与求解均在计算节点执行，`icpc -std=c++11`；replicatedMesh 严禁加 `-parallel`；`which mpirun` 经 `os.path.normpath` 规范化）。
  - 远端生产目录（测试期只读，严禁写污）：`$D = /publicfs01/fs1-m8/home/m8s000774/users/xiao_chen_xiang/611/dsmcFoamPar/v1706/dlb-new`（Section 34 r3，`published.sha256` 6/6 + `published-full.sha256` 66/66；核心二进制 SHA-256：`dsmcFoam+` `7a14ce56c2f1f4f71ca8f5cbe8823f4745e1c850cd7231d469f4fdc24473f640`、`libdsmcFoam+.so` `f0cd2c4ea713d22810069329d6cbb051ec1b90df48b23ea1619a179863c87c0b`、`dsmcInitialise+` `2425d841f70d543a1dfdcbe345047f17b841e1ba1aa69d4b0253d19c9cfa0ef5`）。
  - 只读基准模板：
    - 50w：`$D/case/ltz-paper/dlb-new/ocm-moss3d/50wcell-1500wparticle-scale/template`
    - 500w：`$D/case/ltz-paper/dlb-new/ocm-moss3d/500wcell-1.5yiparticle-scale/template`
  - 远端独立实验目录：`$D/frozen/sec35-20261207/`；本地脚本与交付归档：`results/sec35-20261207/`；原始证据：`worklog/log/sec35/<run-id>/`；正式报告：`doc/worklog/v2506/report/sec35/20261207-sec35-mem-opt-report.md`。
  - **本期硬排除 5000w**：全部筛选、调参、消融、正确性与计时 A/B 仅使用单元测试 + 50w + 500w，**不提交任何 5000w 作业**。
  - **Clean 计时硬隔离**：所有 clean 计时臂必须同时满足 `NOMEMPROF=1`、`replicatedMeshMemProfile false`、`dsmcParcelArenaCompactVerify false`、`replicatedMeshDLBMigrationVerify false`；验证与密集采样一律放独立功能/内存臂。
  - **2B `radialWeight` 0-parcel 归约边界（自 `b2-local-build` 起生效）**：`replicatedMesh` 专用 `processor` 与 `gathered` 写出入口均由全 rank 显式执行 `MPI_Allreduce`（覆盖 0-parcel rank，无死锁）；`dsmcParcelIO.C:713` 普通 `Cloud::writeFields()` 保留与既有 `gMax(RWF)/gMax(ERot)/gMax(ELevel)` 完全一致的 collective 足迹（不修改 `CloudIO.C`，保持 `liblagrangian+.so` 零改动；标准 `-parallel` 存在空 rank 时的既有 OpenFOAM 行为单列为已知边界）。

---

## 1. 目标、分工与分批设计

### 风险档位与工作区策略
- **风险档位**：高风险（涉及核心 MPI 初始分区 collective 顺序与 `dsmcParcel` 内存布局/IO/迁移 ABI）。
- **工作区隔离**：第一批零代码配置 A/B 直接在远端测试线上 `$D` Section 34 r3 生产二进制；第二批代码修改在 `.worktrees/sec35`（写入 `.git/info/exclude`）隔离开发并产出 `--fuzz=0` 补丁，经 Sol 独立 `--test` + 本地只读 `--review`/`--recheck` 零阻断、并获用户二次拍板后再部署 `$D` 与同步本地主树。
- **角色分工**：Neon（总指挥 + 0-Token 日志审计 + 报告/交付）；Astra（第二批 2A/2B 实现 + 单入口构建/验证管道 + 极短远端编译/冒烟）；Sol（第一批 50w/500w 独立测试与比较器负例 + 第二批独立测试 + 本地只读终审/复审）；Luna（仅脚本异常或回传中断时按需兜底）。

### 第一批：零代码配置 A/B（直接测线上 `$D` Section 34 r3 生产二进制）
所有 500w 臂统一显式开启 Section 34 r3 完整内存优化栈作为同源基线（`dsmcVolFieldsOwnedOutput true`、`dsmcVolFieldsOwnedOutputWallOnly false`、`replicatedMeshSkipZeroMigration true`、`replicatedMeshProcessorCompactMeshMaps true`、`replicatedMeshProcessorUseOwnedCellLookup true`、`dsmcConstantNParticlesScalar true`、`dsmcParcelArenaCompactAfterRebalance true`、`dsmcParcelArenaTrimRetainFraction 0.05`、`replicatedMeshFlatTransfer true`、`replicatedMeshAutoDLB true`、`replicatedMeshDLBForceSteps (30)`、`replicatedMeshDLBMinRemainingSteps 10`、`replicatedMeshDLBMigrationBatchRecordsTest 0`、`replicatedMesh true`、`replicatedMeshDecompMethod metis`、`dsmcInSolverFill true`、`startFrom startTime`，60 步，2 节点 × 4 rank × 48 线程），核查当前线上实际削峰增量。

- **1A（初始分区削单 rank HWM）**：
  - **50w 单节点 `ACTIVE` 路径验证（含比较器负样本校验）**：4 rank + `replicatedMeshInitialNodeMemTestRanksPerNode 2` + `replicatedMeshInitialNodeMemTestAvailableGiB (128 148)`，核实 `N > 0`、`decision: ACTIVE`、目标份额、是否触及 `MaxShift` 与 owner 分布变化；同步核验生产 `$D` 前后清单（6/6 + 66/66）、50w/500w 模板哈希与 `which`/`ldd`/SHA-256。
  - **500w 内存剖析 + 3×3 交错 clean 计时**：
    - 内存剖析三臂：`E-mem`（METIS 等权 + `replicatedMeshInitialVolumeDiagnostics true`）、`V-mem`（`replicatedMeshInitialVolumeWeights true`）、`VN-mem`（`VolumeWeights true` + `replicatedMeshInitialNodeMemoryBalance true`，真实采样）；三臂开启 `replicatedMeshMemProfile true` + 0.25 s 级逐 rank RSS 采样 + 1 s 级节点 `MemAvailable` 采样；分报 startup / fill / 步 1–29 / 步 30 / 步 31–60 / 写盘窗口；若 `VN-mem` 落入 `<16 GiB` 死区，以**步 0 全量 owner map**核实与 `V-mem` 完全等价；同步利用 `E-mem`/`V-mem` r3 首步逐 rank `(parcels, owned_cells, rss_delta)` 评估 `BytesPerParcel/Cell` 斜率（不盲改默认 `200/950`）。
    - Clean 3×3 交错计时：`E1, V1, V2, E2, E3, V3`（`NOMEMPROF=1` + `replicatedMeshMemProfile false`）。
- **1B（批间压缩削步 30 节点峰）**：
  - 固定初始分区为 `E`（METIS 等权，避免 `VolumeWeights` 压缩净迁出量掩盖效果）；仅在各对内单变量切换 `dsmcParcelArenaCompactBetweenBatches`：
    - 默认阈值对：`A-256-off` vs `B-256-on`（`replicatedMeshDLBMigrationBatchMB 256`，`MinFreeFraction 0.125`，`MinFreeMB 256`，`MaxMoveMB 2048`）；
    - 500w 缩比对：`Ap-64-off` vs `Bp-64-on`（`replicatedMeshDLBMigrationBatchMB 64`，`MinFreeFraction 0.025`，`MinFreeMB 32`，`MaxMoveMB 256`）；
    - 独立正确性验证臂：`Bp-64-verify`（或 `B-256-verify`，开 `dsmcParcelArenaCompactVerify true` + `replicatedMeshDLBMigrationVerify true`）。
  - 强制采集**全部 8 rank 的 `stderr`**（`ARENA-COMPACT-BATCH` 与 `ARENA-COMPACT-BATCH-SUMMARY`），核对 `nChanged > 0`、`rounds`、各 rank 出入量、`Σevents > 0`、`ran=1`、`bytesReturned > 0`、`moved > 0`、`listOk=holdersOk=1`；配 0.25 s 级逐 rank RSS 与节点 `MemAvailable` 采样，拆报批间压缩 vs 末尾压缩各自归还字节与耗时。
  - 同作业附跑 3×3 clean 交错计时（优先测默认对 `A-256-off` vs `B-256-on`；若默认对 `Σevents == 0` 则自动改测缩比对 `Ap-64-off` vs `Bp-64-on`）。

### 第二批：纯本仓干净代码改（按已签批「一步到位」口径）
- **2A（初始 METIS 仅 rank 0 建图）**：
  - 白名单：`src/lagrangian/dsmc/replicatedMesh/dsmcReplicatedMesh.C`（另加独立单测夹具）。
  - 仅把 `cellDeg (4N)`、`xadj (4(N+1))`、`adjncy (8F)`、`off (4N)` 移入 `rank == 0`（500w 单非根省 199.67 MiB，7 非根理论省 **1.365 GiB**）；保留全 rank 图规模检查、`dsmcMemProfile::mark`、`NodeMemoryBalance` 全部 `Barrier/Gather/Gather`、`Bcast(status)` → 统一错误处理 → `Bcast(part)`、owner 填充与后续 `mark`；保留 root 本地 `IFstream`；拆分 `inventory` 账本为全 rank `part` + 仅 root 非零 CSR（仍由每 rank 调用）；输出逐 rank `csrBuilt` 与实际 CSR 长度诊断。
- **2B（恒定 `RWF` 移出普通 `dsmcParcel` 槽，`152 B → 144 B`）**：
  - 主体白名单：`dsmcParcel.{H,C}`、`dsmcParcelI.H`、`dsmcParcelIO.C`、`dsmcAxisymmetric.C`、`dsmcSpherical.C`、`dsmcReplicatedMesh.C`（并审计 `CloudIO.C:647-674` 确保 `writeFields()` 在 0-parcel rank 上绝不死锁，检查 `dsmcFieldsStrath.C` 编译兼容）。
  - 144 B 布局与生命周期：热槽删除 `RWF_`，`ColdData` 新增 `scalar rwf = 1.0`；静态断言 `sizeof(particle)==88`、`sizeof(dsmcParcel)==144`、`alignof(dsmcParcel)==8`、`sizeof(label)==4`、`sizeof(TransferData)==120`（4096 槽块 `608 KiB → 576 KiB`）；接口改为按值只读 `scalar RWF() const` + `void setRWF(const scalar)`；同步更新 `ColdData` 拷贝构造与 `releaseEmptyCold()`。
  - 迁移快路径零退化：保留 120 B `TransferData` 中的 8 B `RWF`（RWF-only 仍走 flat）；新增独立 `extendedColdCount_`（仅统计 tracked/stuck/vib>4/wide-int，**不把纯非单位 `RWF` 计入**），防止轴/球对称算例触发迁移前全链表扫描。
  - 统一 `radialWeight` 写出判据（**已签批一步到位**）：3 处写出判据由 `> 1` 统一为 `!= 1.0`（含有限值处理、0-parcel rank 无死锁、全 `1.0` 仍省略并与 r3 逐字节一致、覆写同时间目录时正确清理残留 `radialWeight`/`.gz`）。

---

## 2. 冻结验收判据与预算停止线

| 层级 | 冻结验收门槛 |
|---|---|
| **1A（50w + 500w）** | 50w：`TestRanksPerNode=2` + `TestAvailableGiB=(128 148)` 命中 `ACTIVE`、`N>0`、owner 变化；比较器负样本实测报错。500w：`solver_exit=0`、`End main`、`stuck=0`、`|Δparticles| <= 0.05%`、`|Δenergy| <= 0.05%`、`|Δcollisions| <= 0.15%`；日志见 `volumeWeights=1` 与逐 rank 统计；若 `VN` 落死区须步 0 全量 owner map == `V`。 |
| **1B（500w）** | 全 8 rank stderr 汇总 `Σevents > 0`、`ran=1`、`bytesReturned > 0`、`moved > 0`、`listOk=holdersOk=1`（验证臂），物理差同 1A；明确给出默认对与缩比对各自削峰幅度、末尾压缩归还量与 DLB wall 代价。 |
| **2A/2B 单元测试** | 派生新夹具（保留 r3 152 B 冻结夹具）。2A：4 臂控制输入 `part` 逐字节一致 + profiler 开/关 + 错误广播 + `block`/`scotch` + processor restart（restore 前/后）。2B：`sizeof==144`/`TransferData==120`、`1→非1→1`、`1±1e-12`、纯 `<1`、cold 共存与释放、copy/clone/self-assign、源先析构、OMP 解包、flat 120 B（RWF-only 且 `extendedColdCount_==0`）/ 混合 extended / 空 rank、ASCII & binary 往返、arena 压缩 `moved>0`、复用 r3 3 项短收负例。 |
| **2A/2B 50w 矩阵** | seed 291901, 8×1, 50 步, 步 30 DLB, 步 20/40/50 写：标准 Cartesian 与 r3 物理历史及 `processor*/` **逐字节 0 差异**；ASCII & binary 旧→新/新→旧/新→新续算正常演化；功能矩阵覆盖轴对称、球对称、cell-wise 非单位、全 `≤1`（首有粒 rank 全 1 + 后 rank `<1` + 空 rank，`reconstructPar` 长度与值及续算正确）、旧残留 `radialWeight` 覆盖清理、注入/反应、processor/gather、flat/extended、P3 + 双压缩。 |
| **2A/2B 500w 消融** | 内存：`2A` 7 非根 `csrBuilt=0` 且启动 CSR 瞬态降 **`>= 1.10 GiB`**；`2B` `slotBytes=144`、`coldAllocs=0`（Cartesian）、稳态 8-rank PSS 净降 **`>= 0.90 GiB`**、`checkDiffKiB=0`。Clean 计时（`r3` vs `2A` vs `2A+2B` 各 3 趟交错，`NOMEMPROF=1` + `replicatedMeshMemProfile false`）：中位数 `total_loop` 回归 `<= +2.0%`（或落在基线极差内），物理差同 1A。 |
| **预算与上线门禁** | 总计 **≤ 8 个 Slurm 作业**（0 个 5000w 作业）；同错无新证据或触上限即停。上线 `$D` 须完成全量重编、Sol 独立 `--test` 全绿 + 本地只读 `--review`/`--recheck` 零阻断 + 用户二次授权。 |
