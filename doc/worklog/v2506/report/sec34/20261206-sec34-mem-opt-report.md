# Section 34（Phase 1 + 2 + 3）｜正式交付总结（纯本仓三期合包已原子部署至生产 `$D`；分阶段 5000w 实测写盘前 PSS 441.47 → 349.30 GiB、写盘峰 482.37 → 370.18 GiB）

> 本文档顶部 1–4 节为当前正式结论与有效主张表（与聊天正式交付 1–4 段同源）；下方为追加式逐项核验流水。全程纯本仓改造，未修改 `../OpenFOAM-v1706` 及只读参考仓 `/home/superxcx/code/DSMC/dsmcFoam++/hyStrath_xcx`，已原子部署至 `bjm8:$D` 并同步 36/36 文件至本地主检出（未执行 `git commit` / `git push`）。

---

## 1. 总效果及适用版本

- **实测版本 vs 部署版本**：
  - **5000w 同节点实写 A/B 实测版本**：Phase 1 为隔离构建 `cand`（Job `6213957`），Phase 2 为 r2 隔离构建 `cand-p2-r2`（Job `6239615`），Phase 3 为 r2 隔离构建 `cand-p3-r2`（Job `6246504`）。
  - **线上部署版本**：`bjm8:$D` 已通过 **Section 34 r3 三期合包补丁** `results/sec34-20261206/r3-closure/patch/sec34-all-r3-vs-production.patch`（SHA-256 `f8f9554e…`，36 文件 `--fuzz=0`）完成原子重编部署（Job `6255582`，冻结回滚目录 `$D/frozen/deploy-sec34-20261207-jtSkEx`）。r2→r3 唯一增量为 5 处非 flat 扩展迁移接收端的 `MPI_Get_count` 与包尾防御校验（不触碰 flat 热路径），已通过单节点 r3 构建与全门禁（Job `6254316`：13/13 单测含 3 项真实 MPI 短收负例、9/9 `tail9`、0-cell `mixture`、50w 三方 642 文件零差异）、Sol 只读 `--recheck`（**代码级阻断数 = 0**）及独立生产冒烟（Jobs `6256137`/`6256515`）。Phase 1/3 新增开关均保持默认 `false`（opt-in），Phase 2 152 B 布局随编译生效。
- **三期 5000w 分阶段同节点实测总览**（三次独立同节点配对顺序推进，非单次大作业直接叠加）：
  - **Phase 1（`6213957`：Sec33 `$D` vs `cand`）**：8-rank 写前 PSS `441.47 → 385.22 GiB`（**`−56.26 GiB`**），写盘峰 `482.37 → 425.38 GiB`（**`−56.99 GiB`**）；`full evolve max −5.33%`；物理相对差 `<0.002%`。
  - **Phase 2（`6239615`：`cand` 176 B vs `cand-p2-r2` 152 B）**：7 个检查点 8-rank PSS 净省 **`−32.68 ~ −34.49 GiB`**（写前 `385.66 → 351.98 GiB` / **`−33.68 GiB`**，写盘峰 `426.21 → 392.06 GiB` / **`−34.15 GiB`**，越过 `≥28.0 GiB` 门槛）；`full evolve max −2.24%`、`comm total max −51.1%`；物理差 `<0.06%`。
  - **Phase 3（`6246504`：`cand-p2-r2` vs `cand-p3-r2` 全开，41 步）**：稳态步 1/20/30 净省 `−2.96 / −2.99 / −2.77 GiB`（写前 `351.97 → 349.30 GiB` / **`−2.67 GiB`**），`local_mesh_live` 写盘峰 `392.06 → 370.18 GiB`（**`−21.88 GiB`**）且构网耗时降 `−24.6% / −25.0%`（`−19.2 s`）；`steps_1_39_s −4.64%`、外部 `real −1.73%`；步 41 续跑 `8/8 rank` & `384/384` 线程 `source=occ mismatch=0`；物理差 `<0.032%`。
- **原冻结门槛未过项 vs 用户协议放行项（严格分开列明）**：
  - **Phase 1（`6213957`）**：原冻结审计 **24/26 通过**；2 项未过原字面门槛（`output_construction_member_ledger` 实测 `5.20/4.93 GiB` 优于下限、`nonwrite_wall` DLB 后 `+3.75%` 而 `full evolve max −5.33%`），已由用户通过决策卡 `dc-20261206-sec34-final-signoff` 按协议明示放行。
  - **Phase 2（`6239615`）**：原冻结审计 **24/25 通过**；1 项未过原字面门槛（`steps_1_39_s_wall` `1069.80 → 1119.61 s` / `+4.66%`，94% 落在 DLB 后步 31–39，同期 `full evolve max −2.24%`），已由用户通过决策卡 `dc-20261207-sec34-r2-deploy` 按协议明示放行。
  - **Phase 3（`6246504`）**：原冻结审计 `audit.json` 因脚本查找 `step 39 end` VMA 键而求解器账本仅采集步 `1/20/30/40`（源码 `dsmcCloud.C:6232`）致 23 PASS / 3 FAIL / 4 无法验证；按 `STEADY=(1,20,30)` 复算（`audit-steady-1-20-30.json`）**29/30 通过**，唯一未过原零容差门槛为 `step40_write_wall` `972.33 → 974.10 s`（`+0.18%`），上述两项例外及免重跑 r3 5000w（r2→r3 未触碰 flat 热路径）均已由用户通过 `dc-20261207-sec34-r2-deploy` 明示放行。

### 当前有效主张表

| 主张ID | plan版本 | 基线 run vs 候选 run | 原始证据/表 | 结论 |
|---|---|---|---|---|
| C34-P1-5000w | Phase 1 plan v2 | Sec33 `$D` vs `cand`（Jobs `6213455`/`6213761`/`6213957`） | `worklog/log/sec34/p1-5000w/s34p1-5000w-20261206T221716Z-7567eb/audit.json` | 50w 31/31 零差异；5000w 写前 `−56.26 GiB`、写峰 `−56.99 GiB`、物理 `<0.002%`；2 项例外已协议放行 |
| C34-P2-5000w | Phase 2 plan v2 | `cand` (176 B) vs `cand-p2-r2` (152 B)（Jobs `6214474`/`6239347`/`6239615`） | `worklog/log/sec34/p2-5000w/s34p2-5000w-20261207T091527Z-c8b2c2/audit.json` | 5000w 7 点 PSS 净省 `−32.68 ~ −34.49 GiB`、`full evolve max −2.24%`、物理 `<0.06%`；`steps_1_39_s +4.66%` 已协议放行 |
| C34-P3-5000w | Phase 3 plan v2 | `cand-p2-r2` vs `cand-p3-r2` 全开（Jobs `6214767`/`6239347`/`6246504`） | `worklog/log/sec34/p3-5000w/s34p3-5000w-20261207T110527Z-4f5ab1/{audit.json,audit-steady-1-20-30.json}` | 4a/4c-1/4c-2/4d-1 全触发；稳态 `−2.67~−2.99 GiB`、写峰 `−21.88 GiB`、`real −1.73%`；`STEADY` 与 `+0.18%` 写盘抖动已协议放行 |
| C34-R3-Closure | r3 收口 + 生产部署 | 生产 `$D`（Sec34 r3，Jobs `6254316`/`6255582`/`6256137`/`6256515`） | `results/sec34-20261206/deploy-receipt.json` · `worklog/log/sec34/r3-closure/s34-r3-20261207T130636Z-31f1d0/gates.json` · `worklog/log/sec34/deploy-smoke/sol-prod-smoke-20261207T134417713056Z/archive/result.json` | 5 处非 flat `MPI_Get_count` + 3 项真实短收负例（13/13）、9/9 `tail9`、0-cell、50w 642 文件 0 差异、Sol `--recheck` 0 阻断、生产原子部署与独立冒烟（含 `4×2` 实测 `4a skipped_alloc` 与 `reconstructPar`）全部通过 |

---

## 2. 保留的有效方法及观测口径收益

> 下表严格区分各期独立同节点消融与分阶段观测口径，不将不同阶段的峰值差相加冒充单次全局峰值；诊断项单标。

| 方法（开关） | 做了什么 | 观测口径与实测变化 |
|---|---|---|
| **Phase 1：`dsmcVolFieldsOwnedOutput` / `WallOnly`**（默认 `false`） | 17 个宏观输出场由全网格构造改为 owned 紧凑存储 + processor 逐场直写并即时释放，`dsmcN` 仅同步接口面对侧 pre-clamp 值 | **独立消融（5000w 同节点 Job `6213957`）**：写前 PSS `441.47 → 385.22 GiB`（**`−56.26 GiB`**）；写盘峰 `482.37 → 425.38 GiB`（**`−56.99 GiB`**）；输出构造 RSS 增量 `60.76 → 4.93 GiB`；单节点 `sacct MaxRSS` `241.28 → 218.54 GiB`（`−22.74 GiB`）；`full evolve max −5.33%`；步 1–39 `ClockTime +3.75%`（DLB 后步 31–39） |
| **Phase 2：`dsmcParcel` `176 → 152 B` 无损瘦身 + 扩展迁移防御加固**（编译期生效） | `tracked_+stuck_` 合并 `ColdData*`、8 B 内联 `vibInline_[4]` + 逃逸、`4×int16_t` 哨兵 + 宽整数回退、扩展 DLB 真实编码字节切批、全部 5 处非 flat 接收端 `MPI_Get_count` + 整包耗尽校验、0-cell `MPI_Alltoallv` 哑地址去别名 | **分阶段同节点消融（5000w Job `6239615`，相对 Phase 1）**：7 检查点 8-rank PSS 净省 **`−32.68 ~ −34.49 GiB`**（写前 `385.66 → 351.98 GiB` / **`−33.68 GiB`**，写盘峰 `426.21 → 392.06 GiB` / **`−34.15 GiB`**）；`slotBytes=152 coldAllocs=0`；`full evolve max −2.24%`、`comm total max −51.1%`、`step40_output_combined −2.32%`；外部 `real +0.72%`、`steps_1_39_s +4.66%`（94% 在 DLB 后步 31–39） |
| **Phase 3：`SkipZeroMigration` (4a) + `CompactMeshMaps` (4c-1) + `UseOwnedCellLookup` (4c-2) + `ConstantNParticlesScalar` (4d-1)**（均默认 `false`） | 写盘前全云零迁出免重建快路（多线程激活，单线程安全回退）、33C 紧凑构网位图/popcount、粒子写出复用 `ownedCellIndex`、常量步长 `nParticles_` 标量化 | **分阶段同节点消融（5000w 41 步 Job `6246504`，相对 Phase 2 r2）**：4d-1 稳态步 1/20/30 `−2.96/−2.99/−2.77 GiB`（写前 `351.97 → 349.30 GiB` / **`−2.67 GiB`**）；4a 8/8 `skipped_alloc`（`move_ordered` `10.28 → 0.00 GiB`）+ 4c-1/4c-2 使 `local_mesh_live` 写盘峰 `392.06 → 370.18 GiB`（**`−21.88 GiB`**）、构网加速 `−24.6%/−25.0%`（`−19.2 s`）、4c-2 避免 `1.454 GiB` 稠密索引容量；`steps_1_39_s −4.64%`、外部 `real −1.73%`；`step40_write_wall +0.18%` |
| **诊断项：`bytesSavedEst` 64 位输出修复**（`dsmcVolFields.C:8044`） | 绕开 OpenFOAM v1706 `int64IO.C:100` 向 32 位 `label` 截断，改十进制字符串输出 | **仅诊断观测修复（不改变求解与内存）**：5000w 日志由溢出负值恢复为精确 64 位整数 `7502091968`（P2）与 `8111492032`（P3） |

---

## 3. 未触发、放弃或延期的方法及原因

| 方法 | 状态与证据性质 | 说明 |
|---|---|---|
| **4b（DLB `kept` 复用旧表）** | **延期（因维护成本未实施）** | 经架构与交叉预审评估，涉及与 31A/DLB 迁移全链路耦合，按冻结 `Phase 3 plan v2` 明确延期 |
| **4d-2（`sigmaTcRMax_` 改 owned，`~2.544 GiB`）** | **延期（估算的潜在收益）** | 涉及多处碰撞与读写 checkpoint 耦合，按冻结 `Phase 3 plan v2` 明确延期 |
| **冷门测量族 / `averagingAcrossManyRuns` / `functionObjects` / `gathered` 模式 owned 输出** | **有意排除（安全回退，已实测回退路径）** | Phase 1 遇上述模式打印 `skippedReason` 并回退全网格路径，零回归风险 |
| **单线程运行下 4a `skipped_alloc`** | **有意按设计回退（已实测）** | `OMP_NUM_THREADS=1` 走串行 move 不维护 `moveOrderedParcels_`，4a 显式打印 `localReason=serial_move action=fallback`（已在生产冒烟 `6256515` `arm_B` 8×1 实测回退、`arm_C` 4×2 实测 8/8 `skipped_alloc`） |

---

## 4. 验证例外、版本基线与证据入口

- **验证例外与剩余边界**：① 5 项 5000w 协议例外及免重跑 r3 5000w 均已有用户显式决策卡台账 `worklog/log/sec34/r3-closure/user-waivers.json`（`dc-20261206-sec34-final-signoff` 与 `dc-20261207-sec34-r2-deploy`）；原 `audit-steady-1-20-30.json` 备注误写 `replicatedMeshMemProfileEvery=10`，实为 `dsmcCloud.C:6232` 固定步 `1/20/30/40` 采样（原文件保留未覆盖，已在台账与本报告更正）；② `regular-multi`、`async-single`、`gather-master` 三处短收路径完成源码核验但缺独立运行触发日志（双 rank 常规、双 rank 异步、扩展 DLB 已真实 MPI 负例跑通）；生产冒烟 `6256515` `arm_C_4x2` 求解器退出 `0` 且 `4/4 rank` 全命中 4 项 P3 触发与 `ever_built=0`，仅外围 `inventory()` 辅助函数硬编码 8 分区报错。
- **线上生产基线与本地同步身份**：
  - 远端生产 `$D`：已原子部署 Section 34 r3（Job `6255582`，`m4cl0401.para.bscc`，`COMPLETED 0:0`），冻结与一键回滚目录 `$D/frozen/deploy-sec34-20261207-jtSkEx`（回滚脚本 `scripts/rollback-deploy.sh` 经隔离幂等双跑与故障注入验通）；权威清单 `published.sha256` **6/6 OK**、`published-full.sha256` **66/66 OK**；核心新二进制 SHA-256：`dsmcFoam+` `7a14ce56c2f1f4f71ca8f5cbe8823f4745e1c850cd7231d469f4fdc24473f640`、`libdsmcFoam+.so` `f0cd2c4ea713d22810069329d6cbb051ec1b90df48b23ea1619a179863c87c0b`、`dsmcInitialise+` `2425d841f70d543a1dfdcbe345047f17b841e1ba1aa69d4b0253d19c9cfa0ef5`。
  - 本地主检出 `/home/superxcx/code/OpenFoam/OF-1706/hyStrath_dlb`：36/36 文件与远端 `$D` 逐字节 SHA-256 一致（未执行 `git commit` / `git push`）。
- **计划、报告与回执入口**：计划 `doc/worklog/v2506/plan/sec34/20261206-sec34-phase{1-owned-volfields,2-parcel-compact,3-residual}-plan-v2.md`；部署回执 `results/sec34-20261206/deploy-receipt.json`；总交接说明 `results/sec34-20261206/README.md`；演进账本 `doc/worklog/v2506/todo/memory_opt.md`（§34）。

---

## 追加式逐项核验流水（2026-12-06 / 2026-12-07 UTC）

### A. Phase 1（① `dsmcVolFields` owned 输出）
1. **构建与冒烟**：
   - Job `6213244`（FAILED，双斜杠 `//bin/mpirun` 身份串比对失误，编译已 0 错，归档留存 `results/sec34-20261206/phase1/jobs/build-6213244-normpath-fail/`）
   - Job `6213275`（FAILED，`mkdir` 复用目录冲突，归档留存 `build-6213275-mkdir-fail/`）
   - Job `6213290`（`COMPLETED 0:0`，`verdict=pass`，`$CAND` SHA-256 固化于 `results/sec34-20261206/phase1/jobs/build/archive/startup.json`）
   - Job `6213292`（50w 三臂冒烟 `prod-off`/`wallOnly`/`full` 均退出 0，642/642 文件 0 差异，`8/8 ever_built=0`）
2. **50w + 合成反例 + 续算 + `reconstructPar` 矩阵**：
   - Job `6213455`（`s34p1-matrix-20261206T211542Z-b4fdf3`）：21 门 PASS / 10 门因 3 处脚本问题 FAIL（0 求解器差异，26/26 TSV 全 0 差）
   - Job `6213761`（`s34p1-rerun10-20261206T215201Z-d72a35`，定向补跑 14 门）：**14/14 PASS**（`boundary-wall-cyclic`、`boundary-inlet-outlet-empty`、`telec`、`no-samples`、`named`、`fallback-{averaging,functions,resident-tov}`、`restart-50-to-60` 225/225、`reconstruct-20-40-50` 48 场、`reconstruct-60` 16 场），合并 31/31 全绿
   - 本地补充负样本：`worklog/log/sec34/p1-review/proc-patch-neg/diff.tsv` 验证 `sol_hash.py` 检出 `processor` patch `value` 单字节篡改（退出 `1`）
3. **5000w 同节点实写 A/B**：
   - Job `6213901`（FAILED 2:0，2 秒启动 `//bin/mpirun` 未规范化，零计算消耗，归档留存 `worklog/log/sec34/p1-5000w/s34p1-5000w-20261206T221243Z-623f50/`）
   - Job `6213957`（`s34p1-5000w-20261206T221716Z-7567eb`，`m4cl[0106-0107]`，`COMPLETED 0:0`）：24/26 门 PASS；`before_owner_align` `441.47 → 385.22 GiB`（`−56.26 GiB`）；`write_peak` `482.37 → 425.38 GiB`（`−56.99 GiB`）；`rank_hwm_sum` `602.97 → 555.54 GiB`（`−47.43 GiB`）；`output_member_model` `61.92 → 5.20 GiB`；`output_construct_rss` `60.76 → 4.93 GiB`；`sacct MaxRSS` `241.28 → 218.54 GiB`；10s 物理峰 `516.02/292.55 → 496.51/264.53 GiB`；粒子差 `0.000203%`、能量差 `0.000118%`、末步碰撞差 `0.00126%`；`full evolve max` `720.40 → 681.97 s`（`−5.33%`）；`steps_1_39_s` `1065.69 → 1105.64 s`（`+3.75%`，全部发生在 DLB 后步 31–39）；`step40_output_combined_s` `998.61 → 996.75 s`；生产前后 `6/6 + 42/42 OK`
4. **Sol 只读终审**：`worklog/log/sec34/p1-review/sol-review-r1.out`（0-Token 审计 `SSH=0`）：0 代码阻断；列出上述 2 项 5000w 口径门禁、`bytesSavedEst` 32 位打印溢出与 processor patch 负例（后者已本地补验）

### B. Phase 2（②a/b/c `dsmcParcel` `176 → 152 B`）
1. **构建与 50w 验证**：
   - Job `6214103`（`cand-p2` 编译：`libdsmcFoam+.so`/`dsmcFoam+`/`dsmcInitialise+` 一次 0 错编过；单测夹具因误用 `icpx` 退出 1）
   - Job `6214149`（50w 短冒烟：`cand-p2` vs `cand` 642/642 文件 0 差异，`slot 152 B`、`622592 B`、`8/8 ever_built=0`；Astra 单测因调用私有成员报错）
   - Job `6214314`（Sol 矩阵首跑：5 组 50w 全完 50 步退出 0，因脚本 `class Cloud;` 正则与 `unit-build` 打包缺失退出）
   - Job `6214474`（Sol 矩阵复跑，`s34p2-matrix-20261206T232055Z-5041b7`）：12/19 门 PASS——`ascii-parity` 1317/1317、`binary-parity` 1317/1317、`live-compaction` 253,107 搬粒 + 1317/1317、ASCII AA/AB/BA/BB 各 225/225、Binary AA/AB/BB 各 225/225；`binary-restart-BA` 求解退出 0 且 10 步物理一致（仅首步电子能量行被跨 rank 日志交错截断）；`sol_p2_unit` 因 6 处 `invalidateParcelTraversalCaches()` 私有调用编译失败（单节点预算达 4/4，已在本地改为纯公开 API 纳入 5000w 尾步）
2. **5000w 与 Sol 只读终审**：
   - Job `6214592`（2 秒配额护栏拦截，Phase 1 5000w 正写盘，零计算消耗）
   - Job `6214704`（`s34p2-5000w-20261206T234834Z-db07f2`）：`01-p1-176B` 完整跑完 40 步与 A2 清理，随后 0.5 秒查配额受 GPFS 异步回收延迟（`75→134 GiB/1s`）与 `$R34` 已有矩阵占空间影响被 `<180 GiB` 拦截退出（触达 Phase 2 1/1 5000w 预算停止线，已修 180s GPFS 回收等待并记 `unattended_skipped`）
   - Sol 只读终审：`worklog/log/sec34/p2-review/sol-review-r1.out`（0-Token 审计 `SSH=0`）：检出 2 项扩展迁移代码级【挡上线】缺陷（`dsmcReplicatedMesh.C:2653/7784`、`9286/10679`），未超预算私改

### C. Phase 3（④ 4a + 4c-1 + 4c-2 + 4d-1）
1. **构建、冒烟与 50w/反例矩阵**：
   - Job `6214439`（13/14 文件过编，仅 `dsmcMemProfile.C:1574` 少命名空间限定 `dsmcMemProfile::member`）
   - Job `6214476`（`build-smoke-r2`：3 二进制 0 错编过，`off-8x1` / `on-8x1` 各 417/417 文件 0 差异，`on-4x2` 4/4 rank 命中 `action=skipped_alloc`）
   - Job `6214670`（矩阵首跑：19/45 PASS，定位 4 处测试夹具/正则问题）
   - Job `6214767`（矩阵复跑，`s34p3-matrix-20261206T235711Z-dbe741`）：**36/45 PASS**——`default-off` 及 `ascii/binary/gzip` 642/642、`4a/4c/4d`、续算各 225/225、`reconstructPar` 各 34/34、`mixed-4a` 4×2 42 步 `skipped_alloc` + `mixed-conservation`（`<0.003%`）、8 项合成反例全过；`duplicate`/`range` 原始日志已证实触发目标 `FatalError`，`vma` 已证实 `materialized=0`；9 项合成尾步已修好待随 5000w 尾步跑（单节点预算达 4/4）
2. **5000w 与 Sol 只读终审**：
   - Job `6215213`（`s34p3-5000w-20261207T003517Z-47eee0`）：等满 180 秒 GPFS 配额回收后 `publicfs01` 仍仅余 `157.6 GiB < 180 GiB` 安全退出（零计算消耗，因 `$R34` 中已本地归档的 50w 矩阵临时目录仍占约 `65 GiB`，触发删数据安全红线停下待拍板）
   - Sol 只读终审：`worklog/log/sec34/p3-review/sol-review-r1.out`（0-Token 审计 `SSH=0`）：14 个增量文件 **无新增代码级阻断**；指出 0-cell 空分区在 P2/P3 均触发既有 oneAPI `MPI_Alltoallv` 缓冲区别名中止（可一并 2 行防御修复）

### D. r2 收口精修与 Phase 2 / Phase 3 5000w 同节点配对（用户签批 `dc-20261206-sec34-final-signoff`）
1. **配额清理与 r2 4 项修复**：按签批清理 `$R34` 中 6 个已本地归档的 50w 矩阵临时目录，`publicfs01` 恢复至 `1122.96 GiB`；完成扩展 DLB 真实编码字节切批、6 处常规/异步扩展包精确消费检查、`bytesSavedEst` 64 位字符串输出（绕开 v1706 `int64IO.C:100` 截断）、以及 4 处 0-cell `MPI_Alltoallv` 互异 `static` 哑地址修复。
2. **r2 单节点构建与门禁收口（Jobs `6236074` + `6237314` + `6237846` + `6238468` + `6239347`）**：
   - `6236074` 完成 `cand-p2-r2` / `cand-p3-r2` 编译与 50w 三方 642/642 零差异冒烟；
   - `6239347`（`worklog/log/sec34/r2-closure/s34-r2-20261207T091059Z-39d529/gates.json`）：**`verdict=PASS` 全绿**——`sol_p2_unit` 10/10、`tail9` 9/9、`empty_partition_mixture_0cell` (`cells=[1,1,1,0]`)、`published` 6/6 + 42/42 OK。
3. **Phase 2 5000w 同节点配对（Job `6239615`，`m4cl1205+m4cm1502`，`COMPLETED 0:0`）**：
   - 归档：`worklog/log/sec34/p2-5000w/s34p2-5000w-20261207T091527Z-c8b2c2/{manifest.json,audit.json}`；**24/25 PASS**；
   - 7 检查点 8-rank PSS 净省 `−32.68 ~ −34.49 GiB`（写前 `385.66 → 351.98 GiB` / `−33.68 GiB`，写峰 `426.21 → 392.06 GiB` / `−34.15 GiB`）；`slotBytes=152 coldAllocs=0`、`bytesSavedEst=7502091968`；`full evolve max −2.24%`、`comm total max −51.1%`、物理差 `<0.06%`；唯一未过项 `steps_1_39_s_wall +4.66%`（94% 在步 31–39）。
4. **Phase 3 5000w 41 步同节点配对（Job `6246504`，`m4cm0606+m4cm0607`，`COMPLETED 0:0`）**：
   - 归档：`worklog/log/sec34/p3-5000w/s34p3-5000w-20261207T110527Z-4f5ab1/{manifest.json,audit.json,audit-steady-1-20-30.json}`；
   - 4a/4c-1/4c-2/4d-1 全部实时触发：4d-1 稳态 `−2.96/−2.99/−2.77 GiB`（写前 `351.97 → 349.30 GiB`），4a 8/8 `skipped_alloc`（`move_ordered 10.28 → 0.00 GiB`），4c-1/4c-2 使 `local_mesh_live` `392.06 → 370.18 GiB`（`−21.88 GiB`）且构网提速 `−19.2 s`；`steps_1_39_s −4.64%`、外部 `real −1.73%`；步 41 8/8 rank & 384/384 线程 `source=occ mismatch=0`；物理差 `<0.032%`；`bytesSavedEst=8111492032`；原审计缺 `step 39 end`（`dsmcCloud.C:6232` 仅采 `1/20/30/40`）按 `STEADY=(1,20,30)` 复算 29/30 PASS，唯一计时差 `step40_write_wall +0.18%`。
5. **Sol r2 本地只读 `--recheck`**：`worklog/log/sec34/r2-closure/sol-recheck-r2.out`（`SSH=0`）新检出 1 处代码阻断：4 处公告长度扩展接收点丢弃 `MPI_Status` 未核对 `MPI_Get_count == expectedBytes`。

### E. r3 收口补修、Sol 零阻断复核、生产 `$D` 原子部署与独立冒烟（用户签批 `dc-20261207-sec34-r2-deploy`）
1. **5 处非 flat 接收端 `MPI_Get_count` 加固与 r3 单节点全门禁（Job `6254316`，`s34-r3-20261207T130636Z-31f1d0`，`COMPLETED 0:0`）**：
   - 同类排查一并补齐第 5 处 `gatherParticlesToMaster` 非 flat 接收与 `checkMigrationPacketEnd`；`sol_p2_unit.C` 新增 3 项真实 MPI 短收负例（公告不变、实收少 1 B、接收尾字节预置 `')'`）。
   - `results/sec34-20261206/r3-closure/patch/sec34-all-r3-vs-production.patch`（SHA-256 `f8f9554ee998efca0d7739d6dacee75fe3ff1a5f5f42624ce38d00695ab05f70`）双向 `--fuzz=0` 全过；`6254316` 全部 8 大门禁一次全绿：`published_pre`/`post` 6/6+42/42、`build_p2`/`build_p3`、`sol_p2_unit` 13/13、`tail9` 9/9、`empty_partition_mixture_0cell`、`smoke_50w` 三方 642/642 零差异。
2. **Sol r3 本地只读 `--recheck`**：`worklog/log/sec34/r3-closure/sol-recheck-r3.out`（`SSH=0`）出具 **通过，代码级阻断数 = 0**，确认签批台账 `worklog/log/sec34/r3-closure/user-waivers.json` 与部署源 `sec34-all-r3-vs-production.patch`。
3. **生产 `$D` 原子部署与本地主树同步（Job `6255582`，`m4cl0401.para.bscc`，`COMPLETED 0:0`）**：
   - 回执：`results/sec34-20261206/deploy-receipt.json`；冻结备份与一键回滚目录：`$D/frozen/deploy-sec34-20261207-jtSkEx`（上线前隔离副本完成幂等双跑回滚与故障注入自动回滚演练）；
   - 清理 `*.dep` 与 `*.o` 后全量 `icpc` 重编 `libdsmcFoam+.so`、`dsmcFoam+`、`dsmcInitialise+`；权威清单 `published.sha256` **6/6 OK**、`published-full.sha256` **66/66 OK**；本地主检出 36/36 文件 SHA-256 精确同步一致（未 `git commit`/`git push`）。
4. **Sol 独立生产冒烟（Jobs `6256137` + `6256515`，`m4cl0902` / `m4cl0301`）**：
   - `6256137` 与 `6256515` 前后校验均 `published` **6/6** + `published-full` **66/66 OK**，计算节点 `which`/`ldd`/6 项 SHA-256 与回执逐项吻合；
   - `6256515`（`worklog/log/sec34/deploy-smoke/sol-prod-smoke-20261207T134417713056Z/archive/result.json`）：`arm_A`（8×1 生产默认：P1+P2 生效、P3 4 开关全关）与 `arm_B`（8×1 P3 全开：4c-1/4c-2/4d-1 命中、4a 单线程按设计回退 `serial_move`）**642/642 文件零差异、40 步物理完全一致**；生产 `reconstructPar -latestTime`（`arm_B`）退出 `0` 重建 17 宏观场 + 9 粒子场（`14,561,834` 粒）；`arm_C_4x2`（4×2 P3 全开）退出 `0`、`4/4 ever_built=0`、**全部 4 项 P3 触发实时命中**（含 `4a` 8/8 `skipped_alloc`、`4c1` 2/2、`4c2 mode=owned` 2/2、`4d1 materialized=0` 8/8）。
