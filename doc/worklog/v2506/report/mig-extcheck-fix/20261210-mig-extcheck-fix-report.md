# `mig-extcheck-fix`（V-1.13.5）｜正式交付报告（本地验证 + `bjm8` 原子发布 + `500w` 五档 OMP 校验全通）

> **报告定位**：顶部 1–4 节为当前正式交付摘要与有效主张表（使用仓库相对路径，与聊天交付同源）；第 5 节起为追加式运行与逐项详细核验流水。

---

## 1. 总效果及适用版本

- **实测版本与部署版本一致**：本地工作树、`bjm8` 隔离构建产物（Job `6481179`）与 `bjm8:$D` 原子发布版本（`deploy-v1135-20261210`）及两轮 `500w` 实跑（Job `6482486` / `6482796`）均绑定同一 `dsmcReplicatedMesh.C` 补丁快照（`doc/worklog/v2506/report/mig-extcheck-fix/evidence/mig-extcheck-fix-review1.patch`，SHA-256 `15661da0b157726b8fe8d43a7be9b989f0d39f04ad1704007546c63b0462a152`），无未重跑的后期改动。
- **核心收益与必验项计数**：
  - **本地 WSL 验证**：T1 300 步物理回归、T2 不均衡负载 DLB/计时 A/B、T3a–T3e 全分支覆盖（含 `T3b` step-30 补跑）、2 个比较器负样本与脚本离线自检全部通过（注：Sol 严格比较器原标出 2 项规则口径差——`T3b` step-20 命中源码 `currentStep<30` 保护后已由 step-30 补跑通过、`dsmcFoam+` 主程序因仅改 `.C` 进共享库而 SHA 不变属预期；求解器主修复经 Sol 首轮只读终审 `0` 阻断通过，脚本 2 条边缘态经用户 `dc-20261210-v1135gate02` 放行补修并通过 `r3` 离线自检）。
  - **`bjm8` 隔离发布与 `500w` 1000 步五档校验**：隔离编译 6/6 SHA 与 `ldd` 全过；原子发布 `ROLLBACK_SELFTEST_OK` + `PROD_HELP_RC=0` + `DEPLOY_OK`（历史回滚点 `deploy-v1134-20261210` 与新回滚点 `deploy-v1135-20261210` 均完好）；同 2 节点独占作业 **Job `6482796` 五档 OMP（`48x8 / 24x16 / 16x24 / 12x32 / 8x48`）5/5 `COMPLETED` 且 `checks_pass=True`、`pin_check=PASS`、`sha_check=PASS`、`stuck=0`**。
  - **修复实测效果（`500w` `dlb-2n-48x8`，相对修前 `r2` `V-1.13.4`）**：
    - `clock 10→990`：`803.0 s` → **`704.0 s`**（Job `6482796`，`-99.0 s`；对冻结 `r2 base-2n-384x1` `3339 s` 参考加速比 `4.16× → 4.74×`；另见 Job `6482486` `48x8` 首跑 `749.0 s` / `4.46×`）；
    - `migration pack max [s]`：`482.63 s` → **`27.87 s`**（同步等待完全剥离）；
    - `other_residual max [s]`：`513.35 s` → **`104.32 s`**（`DSMC profile v2` 恢复真实）；
    - `migration ext-check max [s]`：**`232.26 s`**（单独可观测，并正确归入 `comm_total_max_s = 319.43 s` 与 `lastStepWait_`）；
    - `DLB rebalances`：`1`（盲触发）→ **`9`**（真实 `loadImbalance` 从假象 `1.08` 恢复到 `2.68 → 3.82 → 1.45`，终态粒子 `max/min` 从 `3.34×` 降至 **`1.75×`**，终态 `rank wall max/min` 从 `1.48×` 降至 **`1.11×`**）。

### 当前有效主张表

| 主张 ID | plan 版本 | 基线 run vs 候选 run | 原始证据/表 | 结论 |
|---|---|---|---|---|
| **C01** | `plan v1.0-frozen` | 本地 `V-1.13.4` (`c9d2e434...`) vs `V-1.13.5` (`387667ac...`) | `doc/worklog/v2506/report/mig-extcheck-fix/evidence/local-verify-01-summary.csv` | 300 步物理等价（`dN=0.0007%`, `dE=0.00005%`, `dColl=0.0067%`, `stuck=0`）；T2 不均衡算例轻 rank `classify` `20.1–21.3 s → 0.42–0.45 s`、`other_residual` `22.42 s → 2.14 s`、step-50 工作负载比 `1.04× → 2.56×` 并恢复 DLB 触发。 |
| **C02** | `plan v1.0-frozen` | `bjm8` `r2` `dlb-2n-48x8` (`V-1.13.4`) vs Job `6482486` & `6482796` `dlb-2n-48x8` (`V-1.13.5`) | `doc/worklog/v2506/report/mig-extcheck-fix/evidence/bjm8-sweep-01-summary.csv`, `bjm8-sweep-r2-summary.csv` | `500w` 1000 步计时归因与 DLB 触发全面恢复：`pack max` `482.63 s → 28.69 / 27.87 s`，`other_residual` `513.35 s → 104.82 / 104.32 s`，`DLB` `1 → 9` 次，`clock 10→990` `803 s → 749 / 704 s`（对 `r2 base` 物理偏差 `<0.10%`、`stuck=0`）。 |
| **C03** | `plan v1.0-frozen` | Job `6482796` 同 2 节点五档对照（`48x8` / `24x16` / `16x24` / `12x32` / `8x48`） | `doc/worklog/v2506/report/mig-extcheck-fix/evidence/bjm8-sweep-r2-summary.csv` | 同 2 节点 384 核下单次摸底确认明确的速度-内存权衡：`omp8` 最快（`704 s`, `59.87 GiB/node`, `4.74×`），随线程数增加内存单调下降至 `omp48` 的 `26.02 GiB/node`（`-56.5%`）、耗时单调升至 `1080 s`（`3.09×`）；五臂物理与 `r2 base` 均在 `0.02%` 粒子 / `0.005%` 能量 / `0.10%` 碰撞内。 |

---

## 2. 保留的有效方法及观测收益

| 方法（改动点） | 做了什么 | 观测口径与实测变化 |
|---|---|---|
| **`needsExtendedTransfer()` 通信计时分离**（`dsmcReplicatedMesh.C`） | 仅包裹 `MPI_Allreduce` 计时写入 `dsmcLastExtAllreduceWall_`，本地粒子扫描保留在本地工作；将其并入 `migrationSizeExchangeWallTime_`、`migrationComm` 与只读累加器 `dsmcMigExtCheckWall_`（`report()` 新增只读诊断 `migration ext-check max [s]`）。 | 同次修前 vs 修后（`bjm8` `500w` `48x8`）：`migration pack max` `482.63 s → 27.87 s`，`other_residual max` `513.35 s → 104.32 s`，`ext-check max = 232.26 s`（独立诊断，不混算进总耗时），`DLB rebalances` `1 → 9`，`clock 10→990` `803 s → 704 s`（单次实测，另一次独立节点实测 `749 s`）。 |
| **全路径对账对齐（平铺/流式/`batched`/输出 `skip`）**（`dsmcReplicatedMesh.C`） | 统一 `migrateByOwner` 平铺分支与 `emitStepDiagnostics` 起点；补齐流式回退对 `§35 P0` 与 `migrationComm` 的成对记账；`migrateParticlesBatched` 提前 `tStart` 覆盖 `ext-check`；修复 `alignProcessorOutputOwners` `skip==true` 时既有 `classify` 重复计入 `prep` 问题并补计 `Allreduce`。 | 本地专项验证（`local-verify-01`）：`T3a`（`OMP=1`）、`T3c`（2r/4r 流式）、`T3d`（输出 `skipped_alloc`）、`T3e`（`profileDetail`）单 rank `§35 P0` 对账差均 `< 1 ms`；零 `.H` / `dsmcFoam+.C` / 22 列格式破坏。 |

### `bjm8` 2 节点 384 核 `500w` 1000 步五档 OMP 单次摸底汇总（Job `6482796`，节点 `m4cl1402`, `m4cm0105`）

| 臂（ranks × threads） | 每 rank 跨 CCX | `clock 10→990` | 相对 `r2 base` (`3339 s`) | `total_loop` | `move` | `build_occ` | `coll` | `post` | `comm` (`ext-check`) | `pack` | `other_residual` | `DLB` | 终态粒子 `max/min` | 逐臂 cgroup 峰值 / 节点 | 粒子/能量/碰撞 vs `r2 base` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `r2` `48x8` (`V-1.13.4` 修前) | 1 | `803 s` | `4.16×` | `818.5 s` | `430.4 s` | `53.5 s` | `73.5 s` | `151.0 s` | `78.3 s` *(漏计)* | `482.6 s` | `513.4 s` | `1` | `3.34×` | `61.21 GiB` *(job peak)* | `-0.005% / +0.001% / +0.031%` |
| `6482486` `48x8` (`V-1.13.5` #1) | 1 | `749 s` | `4.46×` | `761.5 s` | `350.4 s` | `45.8 s` | `58.2 s` | `132.0 s` | `318.4 s` (`231.7 s`) | `28.7 s` | `104.8 s` | `9` | `2.14×` | `61.01 GiB` | `-0.008% / +0.000% / +0.057%` |
| **`6482796` `48x8` (`V-1.13.5` #2)** | **1** | **`704 s`** | **`4.74×`** | **`717.3 s`** | **`329.6 s`** | **`44.5 s`** | **`51.1 s`** | **`124.8 s`** | `319.4 s` (`232.3 s`) | **`27.9 s`** | **`104.3 s`** | **`9`** | `1.75×` | `59.87 GiB` | `-0.008% / +0.001% / -0.099%` |
| `6482796` `24x16` (`V-1.13.5`) | 2 | `812 s` | `4.11×` | `828.0 s` | `369.3 s` | `51.2 s` | `54.0 s` | `128.3 s` | `287.8 s` (`221.4 s`) | `36.6 s` | `140.6 s` | `9` | `1.48×` | `44.17 GiB` | `-0.014% / -0.005% / -0.046%` |
| `6482796` `16x24` (`V-1.13.5`) | 3 | `913 s` | `3.66×` | `930.8 s` | `429.1 s` | `59.6 s` | `67.9 s` | `133.9 s` | `328.3 s` (`266.1 s`) | `41.4 s` | `193.1 s` | `9` | `1.44×` | `33.11 GiB` | `-0.012% / -0.003% / -0.035%` |
| `6482796` `12x32` (`V-1.13.5`) | 4 | `926 s` | `3.61×` | `943.6 s` | `428.7 s` | `67.7 s` | `59.7 s` | `131.4 s` | `297.1 s` (`249.3 s`) | `45.8 s` | `202.5 s` | `9` | `1.33×` | `29.05 GiB` | `-0.016% / -0.003% / +0.006%` |
| `6482796` `8x48` (`V-1.13.5`) | 6 | `1080 s` | `3.09×` | `1101.6 s` | `469.8 s` | `85.7 s` | `64.5 s` | `153.8 s` | `337.2 s` (`269.7 s`) | `46.9 s` | `249.1 s` | `9` | `1.25×` | **`26.02 GiB`** | `-0.011% / -0.004% / -0.047%` |

---

## 3. 未触发、放弃或延期的方法及原因

- **`dsmcCloud::info()` 全局归约等待扣除**（`延期`）：每 `nTerminalOutputs=10` 步触发一次（仅 10% 步数），在 `r2` 中占约 `33.9 s`（比主 Bug 小一个数量级以上）；为保持零 `.H` / 零 `dsmcCloud.C` 的最小安全改动，本轮不改。
- **DLB 触发阈值/周期再调优（如调高 `imbalanceThreshold` 或调整 `dlbSteps`）**（`延期 / 待后续验证`）：本轮实测解盲后五臂均每 100 步触发 1 次 DLB（共 9 次），且 `48x8` 后期稳态 `loadImbalance ≈ 1.45–1.52`；是否需微调阈值以平衡重平衡开销留待正式 `500w` 消融阶段研究。
- **`sgty` / `sgwz` / `bja9` 同步发布与 `base-2n-384x1` 重跑**（`本期排除`）：按 `dc-20261210-v1135plan01` 仅部署 `bjm8` 并复用 `r2` 冻结 `base` 基线。
- **扩展粒子触发 `flatTransfer=true → 流式回退` 及输出 `alignProcessorOutputOwners fallback` 实跑覆盖**（`本算例未触发 / 本地未单独造例`）：`T3c` 已覆盖 `flatTransfer=false` 的 2r/4r 流式回退（`ext-check=0`），`T3d` 已覆盖 `skipped_alloc`；真扩展粒子触发回退与输出 fallback 分支按源码对称实现审过，未另造合成 stuck/tracked 算例实跑。

---

## 4. 验证例外、版本基线与证据入口

- **验证例外与剩余风险边界**：
  1. 本轮 `bjm8` 五档 OMP 为**单次同节点扫参**（仅 `48x8` 有两次独立节点样本：`749 s` 与 `704 s`，主因首轮 DLB 触发步 100 vs 75 及跨节点微差），用于修复验证与配比摸底，**不作为正式论文 ≥3 次重复的最终性能定论**；
  2. `bjm8` 原子发布经用户 `dc-20261210-v1135deploy03` 确认无关 FlowStar 作业 `6481132` 后传 `--allow-active-jobs` 放行，发布前后 `dlb-new` 活跃作业为 `0`；
  3. 仅改 `src/lagrangian/dsmc/replicatedMesh/dsmcReplicatedMesh.C`，`doc/worklog/v2506/endpoint/20261210-bjm8-base-and-dlb-build-run-guide.md` 仍记录 `V-1.13.4` 产物哈希，若后续要固定指南需同步更新至 `V-1.13.5`。
- **版本与构建身份**：
  - Git 基线：分支 `v1706-dlb` @ `1c62ed1d`（`V-1.13.4`），工作区仅 1 个已跟踪文件改动 `src/lagrangian/dsmc/replicatedMesh/dsmcReplicatedMesh.C`（`+86/-39`，未 commit/push），与 `doc/worklog/v2506/report/mig-extcheck-fix/evidence/mig-extcheck-fix-review1.patch` 逐字节一致；
  - 本地 `libdsmcFoam+.so` SHA-256：`c9d2e4344a93...`（基线）→ `387667accc33...`（`V-1.13.5`）；
  - `bjm8` 线上 `$D`（`deploy-v1135-20261210`，源自隔离编译 Job `6481179`）：
    - `dsmcFoam+`：`408f68e8b9c10421b09494973784d82ce68da12f1e5fabce9a2ed1f477129543`
    - `libdsmcFoam+.so`：`44f555a0c7ab177f9a9ec048efa6bd86f97ac16789a12c5c7e2d93d3f62e6a91`
    - `dsmcInitialise+`：`9e6127287561ef60cf5f2820c3d715fb245203b4fb2f07b4dffec85ec29a6201`
    - `liblagrangian+.so`：`e23e6d60cbecc8764c348bb95584f0b7692c6f361b0801f81e2fcf3a05b32b30`
    - `libreconstruct.so`：`8b30ea4be9078e36cdede4753358109d36d6dc9d42c32c0eaebee70b0836bf34`（沿用）
    - `reconstructPar`：`1a5ff12d786f78e0009e127c24ff3565b67545fc24cad113fea4ec773df58d8b`（沿用）
- **核心档案入口**：
  - 计划文档：`doc/worklog/v2506/plan/mig-extcheck-fix/20261210-mig-extcheck-fix.md`
  - 持久证据目录：`doc/worklog/v2506/report/mig-extcheck-fix/evidence/`（补丁快照、本地/远端 SHA、`local-verify-01`、`bjm8-build-01`、`bjm8-sweep-01`、`bjm8-sweep-r2` 清单与汇总表）
  - 原始大日志（gitignored）：`worklog/log/mig-extcheck-fix/{local-verify-01,build,sweep,sweep-r2}/`

---

## 5. 追加式运行与核验流水（不可改写，只追加）

1. **`2026-12-10` 拍板前只读预审（Astra `--astra --explore`）**：日志 `/home/superxcx/.askgpt/20261210-191813-3164804-explore-astra.log`，0-Token 审计 `0` 错误 `0` SSH。检出 4 项细节并全数并入 `plan v1.0-frozen`（分离 `needsExtendedTransfer` 本地扫描与 `MPI_Allreduce`、`alignProcessorOutputOwners` 重复计账、流式回退对账、6 件 SHA 与参数化五臂控制器）。
2. **`2026-12-10` 方案拍板 `dc-20261210-v1135plan01`**：纯手动 4/4 确认，落盘 `plan v1.0-frozen`，备份本地 `V-1.13.4` 基线二进制。
3. **`2026-12-10` 本地实施与编译（Astra）**：日志 `/home/superxcx/.askgpt/20261210-192845-3180461-resume.log`。完成 `dsmcReplicatedMesh.C` 修改（`+86/-39`）、`build-dsmcFoam.sh` 全量编译 `0` 警告、`ldd 0 missing`、新 `libdsmcFoam+.so` SHA `387667ac...`，以及 `bjm8_v1135_deploy.py` / `bjm8_500w_sweep_ctl.py` 离线 `--self-test` 通过。
4. **`2026-12-10` 本地独立验证 `local-verify-01`（Sol `--effort medium --test`）**：日志 `/home/superxcx/.askgpt/20261210-194406-3214553-test.log`（0-Token 审计 `SSH=0`）。11 个本地求解算例均 `rc=0`：T1 物理回归通过；T2 不均衡负载 `classify` `20.13–21.30 s → 0.42–0.45 s`、`pack` `21.67 → 1.63 s`、`other_residual` `22.42 → 2.14 s`、step-50 `step work` 比 `1.04× → 2.56×` 并触发 DLB；T3a/T3b(step 30)/T3c(2r & 4r)/T3d(`skipped_alloc`)/T3e 及 2 个负样本全部按预期通过。
5. **`2026-12-10` 两轮只读终审与补修（Sol `--review` / `--recheck`）**：日志 `20261210-201145-3248183-review.log`、`20261210-201733-3256904-recheck.log`。首轮确认求解器主修复 `0` 阻断通过，报出 3 项脚本阻断；Astra 补修后二轮确认扫参脚本与写前备份校验通过，余 `bjm8_v1135_deploy.py` 2 条极端边缘态。经用户 `dc-20261210-v1135gate02` 决议补修并通过 `deploy-self-test-r3.log` / `sweep-self-test-r3.log`（`src/` 0 新增改动）。
6. **`2026-12-10` `bjm8` 隔离编译 `bjm8-build-01`（Slurm Job `6481179`）**：修补 `bjm8_v1135_deploy.py` 兼容 `ln201` 短主机名后，16 核计算节点隔离编译 `cand-v1135-20261210` `COMPLETED`，`VERIFY_OK`、6/6 SHA 与 `ldd` 全过。首次 `deploy` 被活跃 FlowStar 作业 `6481132` 拦截，经用户 `dc-20261210-v1135deploy03` 确认无关后放行。
7. **`2026-12-10` `bjm8` 原子发布 `deploy-v1135-20261210` 与首跑 `bjm8-sweep-01`（Slurm Job `6482486`）**：`deploy --allow-active-jobs` 通过 `ROLLBACK_SELFTEST_OK`、`PROD_HELP_RC=0`、`DEPLOY_OK` 与 6/6 SHA。Job `6482486` 首臂 `48x8` 1000 步完胜跑通（`clock=749 s`, `pack=28.69 s`, `other_residual=104.82 s`, `ext-check=231.75 s`, `dlb=9`, `stuck=0`），但因 `check_pins()` 误拒 OpenMP `if(false)` 串行分支打印的 `tid=0 team=1` 在臂 1 后提前中止后四臂（完整日志留存 `worklog/log/mig-extcheck-fix/sweep/`）。
8. **`2026-12-11` `bjm8` 完整五臂扫参 `bjm8-sweep-r2`（Slurm Job `6482796`，节点 `m4cl1402`, `m4cm0105`）**：修正 `check_pins()` 兼容 `tid=0 team=1` 主核一致性并使 `sweep.slurm` 逐臂不提前中断后四臂（写入 `plan` 运行补充约束），复核 `6482486` `48x8` 全通后提交 `6482796`。作业 `COMPLETED`（总耗时 `1h25m`），五臂（`48x8 / 24x16 / 16x24 / 12x32 / 8x48`）5/5 `checks_pass=True`、`pin_check=PASS`、`sha_check=PASS`、`stuck=0`，`48x8` 达到 `704 s`（相对 `r2 base` `4.74×`），五档完整内存-速度曲线归档于 `evidence/bjm8-sweep-r2-summary.csv`。
