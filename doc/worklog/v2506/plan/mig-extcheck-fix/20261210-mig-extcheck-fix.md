# V-1.13.5 迁移同步计时修复 + bjm8 隔离发布与 500w 五档 OMP 校验计划

- **Plan 版本**：`plan v1.0-frozen`
- **日期**：2026-12-10
- **专题目录**：`doc/worklog/v2506/{plan,report}/mig-extcheck-fix/`、`worklog/log/mig-extcheck-fix/`
- **Git 基线**：分支 `v1706-dlb` @ `1c62ed1d`（`V-1.13.4: fix replicated-mesh OMP slice exhaustion and flat MPI recv/status validation`）
- **决策依据**：`dc-20261210-v1135plan01`（纯手动确认，4/4 全按推荐项定稿开工）
- **风险档位**：高风险任务（核心求解器计时与 DLB 触发链改造 + `bjm8` 生产 `$D` 原子发布 + 2 节点 384 核 5 臂超算校验），走完整 7 步流程。

---

## 0. 运行补充约束（含生效起点）

- **自 `local-build-01` 起生效**：本地构建使用 `source /home/superxcx/code/OpenFoam/OF-1706/hyStrath_dlb/doc/scripts/env.sh && bash doc/scripts/build-dsmcFoam.sh`，运行前必须校验 `which dsmcFoam+` 指向本仓库 `platforms/linux64IccDPInt32Opt/bin/dsmcFoam+`、`which mpirun` 来自当前 oneAPI 环境；replicated mesh 严禁执行 `decomposePar` 或传 `-parallel`。
- **自 `bjm8-build-01` 起生效**：严格遵循 `doc/worklog/v2506/endpoint/20261210-bjm8-base-and-dlb-build-run-guide.md`：
  - 允许访问主机仅限 `bjm8`（登录节点 `ln201.para.bscc`，主力分区 `amd_m8_768`）；
  - 允许写入目录仅限 `$D/frozen/cand-v1135-20261210`、`$D/frozen/deploy-v1135-20261210`、原子切换后的 `$D`（`platforms/`、`src/`、`applications/`），以及 `$D/case/ltz-paper/runs/bjm8-500w-1000s-v1135-omp-sweep-20261210`；
  - 严禁修改 `$D/frozen/deploy-v1134-20261210` 及任何历史 `deploy-*` 回滚点；严禁修改 `base/dsmcFoamPar-1706-dlb` 只读基线；严禁在登录节点编译或运行求解器；
  - 计算节点 Python 为 3.6（脚本禁用 `subprocess(..., text=True)`，统一用 `universal_newlines=True`）；所有 `mpirun` 必须带 `< /dev/null`；`controlDict` 中 `openmpThreads`、环境变量 `OMP_NUM_THREADS`、以及 `I_MPI_PIN_DOMAIN` 三处必须严格一致。
- **自 `bjm8-sweep-01` 起生效**：`bjm8` 2 节点 384 核独占作业（`--exclusive`，`--time=03:00:00`），每臂启动瞬间在计算节点核对线上 `dsmcFoam+` 与 `libdsmcFoam+.so` SHA-256 锁定发布身份；每臂独立写 `mem_<host>.tsv` 与 `I_MPI_DEBUG=4` 绑核日志，开启 `NOMEMPROF=1` 与 `replicatedMeshDLBSkipPostDiag true`。
- **自 `bjm8-sweep-r2` 起生效**：`bjm8` 实机 `hostname -f` 返回短主机名 `ln201`（兼容 `ln201` / `ln201.para.bscc`）；Intel OpenMP `OMP_DISPLAY_AFFINITY=true` 在 `migrateParticlesBatched()` 的 `#pragma omp parallel for if (nT > 1 && nc > 4096)` 走串行分支时会打印 `tid=0 team=1`（主线程仍在同核），`check_pins()` 允许 `tid=0, team=1` 仅当与该 rank 的 `tid=0` 核号一致且完整 `team==NTHREADS` 覆盖全部 `0..NTHREADS-1`；`sweep.slurm` 对逐臂 `verify_arm` 记录 `verify.exit`/`verify.log` 而不提前中断后续臂（五臂全跑完再汇总退出码）。

---

## 1. 拍板前只读预审吸收项

预审日志：`/home/superxcx/.askgpt/20261210-191813-3164804-explore-astra.log`（Astra `read-only`，0-Token 审计 0 越界 0 错误）。已吸收以下 4 项工程修正：

1. **分离 `needsExtendedTransfer()` 内部本地扫描与 `MPI_Allreduce`**：仅把 `MPI_Allreduce` 真实通信等待记入文件静态变量 `dsmcLastExtAllreduceWall_` 并计入 `sizeX` / `comm` / `lastStepWait_` / `dsmcMigExtCheckWall_`，任何 `extendedColdCount() != 0` 时的本地遍历耗时留在本地工作（`classify`/`pack`），杜绝误扣本地计算。
2. **补齐同文件全部同类路径且维护对账**：
   - `migrateByOwner()` 平铺路径（`OMP>1` 有序分支、`OMP=1` 实际命中的 `!useOrderedTraversal` fallback 分支，以及 L7789 有序串行 `else` 静态公式对齐；不改现有分派逻辑）：`classify` 与 `pack` 扣除 `extAllreduceWall`（保留本地扫描归属），`migrationPackWallTime_` 扣除 `extAllreduceWall`，`migrationSizeExchangeWallTime_` 与 `migrationComm` 加上 `extAllreduceWall`；`emitStepDiagnostics()` 中 `myPrep`/`classify`/`sizeX`/`skew` 同步扣减/归属且保持 `sizeX` 与 `extCheck` 可辨识。
   - `migrateByOwner()` 流式回退路径（L8313–L8597）：`migrationComm` 与 `migrationSizeExchangeWallTime_` 同步计入 `extAllreduceWall`，并确保不破坏 `§35 P0` 对账口径（仅平铺/批量路径写 `dsmcMigTotalWall_`，流式路径若加入 `migrationSizeExchangeWallTime_` 同步在流式路径记清或维持 `§35 P0` 说明清晰）。
   - `migrateParticlesBatched()`（L6800–L7386）：将 `clk` 声明与 `tStart` 提到 `needsExtendedTransfer()` 之前，把 `extAllreduceWall` 同步计入 `comm`、`migrationSizeExchangeWallTime_` 与 `dsmcMigExtCheckWall_`。
   - `alignProcessorOutputOwners()`（L7485–L7519）：修复既有 `classify` 同时计入 `dsmcMigClassifyWall_` 与 `migrationLocalPrepWallTime_` 的重复计账（拆为互斥区间），并在 `skip == true` 时把 `L7485` 的 `MPI_Allreduce` 耗时计入 `migrationSizeExchangeWallTime_`（`wall - classify` 已在 `comm` 中，不重复加 `comm`）。
3. **只读新增诊断行且零表头/解析器破坏**：`report()` 中 `profileValues` 从 35 扩至 36，末尾增打 `migration ext-check max [s]`，不改 `dsmcReplicatedMesh.H`、不改 `dsmcFoam+.C`、不改 `§35 P0` 22 列固定格式。
4. **`bjm8` 6 件产物校验 + 参数化五臂控制器**：候选编译 4 项（`liblagrangian+.so`、`libdsmcFoam+.so`、`dsmcFoam+`、`dsmcInitialise+`），连同线上沿用的 `libreconstruct.so` 与 `reconstructPar` 合成 **6 件预期 SHA 清单**，校验 `ldd` 解析路径无跨目录污染；新建参数化单入口控制器支持 `prepare` / `submit` / `status` / `collect` / `wait-and-collect`。

---

## 2. 科学计算 5 字段契约

- **改动假设**：`V-1.13` 起引入的 `needsExtendedTransfer()` 位于 `migrateByOwner()` 的 `tStart` 之后且每步执行全局 `MPI_Allreduce`，将快进程等待慢进程的同步耗时（`bjm8` `r2` 实测约 `458 s`）错算进 `classify`/`pack` 且未计入 `comm` 与 `lastStepWait_`。剥离其 `MPI_Allreduce` 耗时并归入 `migrationSizeExchangeWallTime_` 与 `migrationComm` 后，无需改物理算法或通信协议即可同时修复：（1）`lastStepWait_`、`traceWaitSnapshot()`、硬阈值、SAR、`WorkFeedbackK`；（2）`§35 P0` `classify`/`sizeX` 对账；（3）`comm/DLB profile v2` `migration pack` / `comm` / `ext-check`；（4）`DSMC profile v2 main phases` `comm` 与 `other_residual`。编译选项与浮点精度不变。
- **参考基线**：
  - Git 基线：`v1706-dlb @ 1c62ed1d`（`V-1.13.4`）；
  - 本地验证算例：`run/hyStrath/dsmcFoam+/xcx_test/zb-cylinder-react-validate`（`omp8`、`mpi4omp2`、`mpi2omp4`）+ 专项构造小算例（覆盖同步/延迟接收、`OMP=1`/`OMP>1`、DLB `batched`、输出 `skip`/`fallback`、扩展粒子流式回退）；
  - `bjm8` 对照基线：`worklog/log/bjm8-500w-1000s-20261210-r2/summary.csv`（冻结的 `base-2n-384x1`：`clock 10→990 = 3339 s`、`197,202,329` 粒子、`total_energy = 8223.84749`、`collisions = 5,764,042`；以及修前 `V-1.13.4` `dlb-2n-48x8`：`clock 10→990 = 803 s`、`DLB rebalances = 1`、`other_residual max = 513.35 s`、`migration pack max = 482.63 s`、`particles max/min = 3.34×`）。
- **正确性承诺**：
  1. **保持精确不变量**：不改变粒子数守恒、总能量、碰撞数、迁移收发协议或 `§35 P0` 22 列架构；`stuck particles = 0`，无 fatal/segfault/MPI abort/NaN；`§35 P0` 平铺迁移路径单 rank 九列求和与 `totalWall` 自洽（误差仅限已记录的 `batched`/非平铺已知口径，且新修复项零新增差额）；
  2. **保持统计等价（对照 `r2` `base-2n-384x1` 与本地基线）**：`500w` 1000 步终态粒子数与总能量相对 `r2` `base` 偏差 `<= 0.5%`，总碰撞数偏差 `<= 1.0%`；本地 `zb-cylinder-react-validate` `mpi4omp2` 相对 `V-1.13.4` 基线在 DSMC 统计波动内（`dN <= 0.5%`, `dE <= 0.5%`）；
  3. **计时归因正确性**：引入非均衡负载时，快进程 `needsExtendedTransfer()` 同步等待不再落入 `classify`/`pack`，而准确落入 `sizeX` / `migration ext-check max` / `comm` / `lastStepWait_`，且 `Phase C per-rank step work` 真实反映计算不平衡度、`other_residual max` 恢复合理水平。
- **必须触发的行为（独立触发信号）**：
  1. 本地专项测试：
     - `migration ext-check max [s]` 在日志中出现且 `> 0`；
     - 构造/复现非均衡 4-rank 算例对比修前（备份基线二进制）vs 修后二进制：修后 `classify`/`migration pack max` 显著下降、`sizeX`/`comm`/`ext-check` 同步承接该等待、`other_residual max` 下降、`Phase C per-rank step work` `max/min` 恢复反映真实计算负载（不再被拉平到 ~1.02）；
     - 覆盖 `OMP=1` 与 `OMP>1`、实际触发 1 次 `batched` DLB、`replicatedMeshOutputSkipZeroMigration true` 的输出步（`skip` 零重复计账）、`replicatedMeshDelayedReceive true`（与 `flatTransfer` 同走同步路径）、以及扩展粒子触发流式回退（`non-flat calls > 0`）；
     - 比较器经 1 个已知应失败负样本验证真会报错。
  2. `bjm8` `500w` 5 臂作业：
     - 5 臂（`48x8`, `24x16`, `16x24`, `12x32`, `8x48`）全部打印 `V-1.13.5` 锁定二进制 SHA-256、`Total Iterations = 1000`、`End main`、`stuck = 0`；
     - 每臂核查 `I_MPI_DEBUG=4` 绑核互斥且位于单 NUMA、实际 rank×thread 与配置一致、双节点峰值内存完整记录；
     - `48x8` 复跑中 `migration ext-check max [s]` 现身且 `migration pack max` / `other_residual max` 显著脱离 `r2` 的 `482.6 s` / `513.4 s` 假象，DLB 按真实工作负载触发并打印真实 `loadImbalance` 与 `WorkFeedbackK`。
- **性能测量口径**：
  - `bjm8` 分区 `amd_m8_768`，2 节点独占（`--exclusive`，384 物理核，同 2 节点顺次跑完 5 臂消除跨节点硬件差），`--time=03:00:00`，每臂独立 `sample_mem.sh` 采样、`NOMEMPROF=1`、`writeInterval 10000`（无写盘）；
  - 本次 5 档 OMP 为**单次复跑校验 + OMP 配比摸底**（不作为 ≥3 次重复的最终论文性能定论）；以 `clock_990_minus_10_s`、`total_loop_max_s`、各主阶段耗时、DLB 次数、终态粒子 `max/min`、双节点峰值内存及对 `r2` `base`（`3339 s`）参考加速比逐臂建表归档。

---

## 3. 分工、可写范围、预算与停止线

| 角色 | 职责与可写范围 |
|---|---|
| **Neon（总指挥）** | 维护 `doc/worklog/v2506/{plan,report}/mig-extcheck-fix/`、审核与 0-Token 日志审计、挂单条后台 `wait-and-collect` 等待长作业、整合报告与交付。 |
| **Astra（编码 + 管道脚本）** | 仅可修改 `src/lagrangian/dsmc/replicatedMesh/dsmcReplicatedMesh.C`，并在 `worklog/log/mig-extcheck-fix/` 下编写本地专项测试脚本、`bjm8` 隔离构建与原子发布脚本（`bjm8_v1135_deploy.py`）和 5 臂扫参控制器（`bjm8_500w_sweep_ctl.py`），完成本地编译与短冒烟。 |
| **Sol（独立测试 + 只读终审）** | `--test`（`medium` 新建比较器含负样本校验 / `low` 执行与回传）独立核验本地修前 vs 修后二进制对比与所有必触路径；`--review`（`medium` 严格本地只读）审过本地 diff 与证据后才放行 `bjm8` 生产发布；发布后驱动 `bjm8` 隔离编译、原子发布和 5 臂作业提交与终审。 |
| **Luna（仅异常兜底）** | 仅在 `wait-and-collect` 失败、作业异常退出或 SSH 状态未知时接手同 `JobID` 归档。 |

- **超算预算上限与停止线**：总作业上限 **≤ 3 个 Slurm 作业**（1 个 16 核候选编译作业 + 1 个 2 节点 5 臂校验作业 + 最多 1 次失败复盘重跑）；若同一失败在无新证据下复现，或达到预算上限，立刻停止并带已有结果回交用户决策。
- **本期排除项**：
  - 不修改 `dsmcCloud::info()` 的 `nTerminalOutputs` 归约等待（10% 步数次要项，保留原口径）；
  - 不修改 `dsmcReplicatedMesh.H` 与 `dsmcFoam+.C`；
  - 不修改 `sgty` / `sgwz` / `bja9` 生产环境（仅聚焦 `bjm8`）；
  - 不重跑 `base-2n-384x1`（复用 `r2` 冻结基线）；
  - 不做 `≥3` 次重复的正式论文消融（本轮为 `V-1.13.5` 修复复跑校验 + 5 档 OMP 单次摸底）；
  - 不自动执行 `git commit` / `git push`。
- **剩余风险与上线门禁**：
  - **发布前门禁**：本地编译 `0` 警告新增、Sol 本地专项验证（含负样本与全分支）全 `PASS`、Sol 只读 `--review` `0` 阻断项，方可进入 `bjm8` 隔离编译与原子发布；
  - **发布门禁**：`bjm8` 候选编译 `VERIFY_OK` + 6 件预期 SHA 与 `ldd` 校验通过 + `ROLLBACK_SELFTEST_OK` + `flock -x` 原子切换后 `6/6 SHA` + `PROD_HELP_RC=0`，方可提交 2 节点 5 臂作业；
  - **剩余风险**：`500w` 单次扫参存在单节点批间微弱波动，不直接外推为正式论文最终加速比；`omp48`（8r×48t）跨 6 CCX 尾部同步放大与内存峰值需以本轮实测数据为准。
