# opt-500w-v114 Phase 4：500w 四档补齐验证与节点内存门禁收口计划（v1.0-frozen）

> 状态：`v1.0-frozen`（已吸收 Astra `medium` 预审 B1–B5 并经纯手动决策卡 `dc-20261212-p4closego2` 冻结批准：**方案 1 单作业四档 8 臂闭环**，0 构建，最多 1 JobID，`--time=01:25:00`，授权硬上限 **`170 节点分钟`**，零阻断终审后自动提交并回收，不动主树与生产 `$D`）
> 日期：2026-12-12 · 专题：`opt-500w-v114` · 前序报告：[Wave 1 报告](../../report/opt-500w-v114/20261212-phase4-barrier-serial-report.md) · [Wave 2 报告](../../report/opt-500w-v114/20261212-phase4-rebal-mem-direct-tail-report.md) · [后续收口路线](../../todo/phase4_next_sar_multiconstraint_owned_csr_analysis_20261212.md)

## 运行补充约束（自本轮 run-01 起生效）
1. **零求解器代码改动、零重编**：直接复用 `bjm8` 已构建并通过 6/6 SHA 验真的隔离候选 `$D/frozen/cand-v114p4s-20261212`（源码与 `.worktrees/opt-500w-v114` 累计补丁 `phase4-p2.patch` 一致，SHA-256 `05472c8e9854803ea99858794cafd1b3482b11a2994b8e71f1457273998a402a`），不改任何 `src/` 或 `applications/` 文件。
2. **cgroup v1/v2 双分支、全过程防断采与启算前首样本 fail-fast（吸收 B1/B2）**：依据已更新的 [doc/ops/sites/bjm8.md](../../../ops/sites/bjm8.md)，工作脚本**必须同时保留** cgroup v1（`memory.usage_in_bytes`）与 v2（`memory.current`）双分支，严禁使用单调 `memory.peak`；每臂启算前必须校验双节点首样本同时满足 **主机匹配、当前 `SLURM_JOB_ID`、job 级 cgroup 路径、正数字节、新鲜时间戳**，任一失败严禁进入 `mpirun` 并记 `verify.exit=1`；采样器任意非零退出码必须传递为该臂失败，比较器须校验采样器退出 0、首尾标记完整、单调时间戳覆盖整个求解窗且无异常长断采（如连续断采 `>10 s` 即判 FAIL），彻底消除“启动第 2 秒采样死亡仍假绿”；上机前对真实采样逻辑跑完整离线夹具（v1 正常、v2 正常、单节点缺失、非数值/陈旧样本、错误 JobID、运行中采样器死亡）。
3. **脚本与边界铁律（吸收 B3）**：新运行目录 `worklog/log/opt-500w-v114/phase4-closeout-bjm8-01/`，不覆盖历史 `phase4-p2-bjm8-01/`；Job 与档位彻底解耦，外层双档循环与内层逐臂循环隔离 stdin（`< /dev/null` 与独立 fd），每臂启动前执行剩余墙钟余量检查（不足时明确标未跑臂并阻断总放行）；严禁硬编码 `plan` 文档全文哈希；严禁触碰主树业务源码、线上生产 `$D`（当前 `V-1.14`）、`frozen/deploy-*`、`doc/ops/` 或 `AGENTS.md`；本轮不自动合回 worktree、不发布 `$D`、不执行 `git commit/push`。

---

## 1. 目标与固定身份基线

### 收口目标
补齐 Phase 4 Wave 1+2 冻结候选（`cand-v114p4s-20261212`）在 `bjm8 amd_9755-m83`（2 节点 512 核，500w 网格 500 步）上唯一剩余的两项证据缺口：
1. **全四档（`64×8 / 32×16 / 16×32 / 8×64`）同版本、同作业配对干净计时与正确性**：核实历史最快主力档 `64×8` 与 `32×16` 无未解释性能回退，确定最终最优配比；
2. **全四档节点级 cgroup v1 内存峰值 `≤105%` 硬门禁闭环**：补全 Wave 2 因脚本漏写 v1 分支而缺失的双节点全过程内存曲线与峰值比对。

### 固定身份与静态前置核对
| 基线项 | 固定事实 |
| :--- | :--- |
| **主仓 / 隔离树** | 主仓 `HEAD = bca0e923`（`src/`/`applications/` 洁净）；隔离树 `.worktrees/opt-500w-v114`（detached `HEAD = a606c70e`），开工前核对 `git diff bca0e923 -- src applications` SHA 仍与 `evidence/phase4-p2.patch` 一致 |
| **远端冻结候选与运行时锁定** | `$D/frozen/cand-v114p4s-20261212`（Job `6509600` 构建）；每个 Slurm 作业启算前必须校验：① `$D`/`CAND`/`env.sh` 规范路径一致；② 6 件产物与独立历史锁文件 [bjm8-p4-p2-m83.sha256](../../report/opt-500w-v114/evidence/bjm8-p4-p2-m83.sha256) 逐字节匹配（严禁从待测候选现场重算期望值）；③ `command -v dsmcFoam+` 与关键 `ldd` 动态库均解析到 `$CAND`（零混入生产 `$D`），任一不符立刻中止整作业 |
| **基准算例与输入来源** | `bjm8` 只读 500w 基准（`500wcell-1.5yiparticle-scale`，582 万静态单元），500 步、50 帧、固定种子 `412153`；四档（含新增 `64×8` 与 `32×16`）全部直接从只读 500w 基准模板派生独立副本并套用冻结 `IFB`/候选 `controlDict` 开关，**禁止**从 Wave 1 历史归档借用不匹配档位的配置或 `historical-gw.json` |
| **跨作业只读参考** | `base-512x1`（Wave B Job `6492211`）与 Wave B 四档（`V-1.14`）仅作跨作业参考，不重跑 `base-512x1`；正式加速与内存比均以**本轮同作业配对 `IFB`** 为唯一基准 |

---

## 2. 四档配比、绑核与对照臂设计

### 四档拓扑与绑核契约（`amd_9755-m83`：2N × 256 核 = 512 核，2 NUMA × 128 核，32 CCX × 8 核）
| 档位 | 总 Rank × 线程 | 每节点 Rank (`ppn`) | 每 Rank 绑核宽度（CCX 数） | 绑核核验 |
| :--- | :--- |---:| :--- | :--- |
| **`64×8`** | `64r × 8t` | 32 | 8 核（1 CCX，不跨 CCX） | `DSMC_AFFINITY_OUT_DIR` 逐 rank 独立文件；`team==8`（允许 `tid=0 team=1` 串行批迁移行与主核一致），全节点 256 核严格互斥无混入 |
| **`32×16`** | `32r × 16t` | 16 | 16 核（2 CCX，不跨 NUMA） | 同上，`team==16`，全节点 256 核严格互斥 |
| **`16×32`** | `16r × 32t` | 8 | 32 核（4 CCX，不跨 NUMA） | 同上，`team==32`，全节点 256 核严格互斥 |
| **`8×64`** | `8r × 64t` | 4 | 64 核（8 CCX，不跨 NUMA） | 同上，`team==64`，全节点 256 核严格互斥 |

### 臂配置（沿用 Wave 2 冻结开关定义）
- **`IFB`（同作业干净基线）**：在 `cand-v114p4s-20261212` 上关闭全部 Phase 4 Wave 1+2 开关（`N1–N5=false`、`M1/M2=false`、`F1=0`、`F2=false`、`profilePhase4NextDiag=false`），等效生产 `V-1.14` 行为；开启 `NOMEMPROF=1`、`replicatedMeshDLBSkipPostDiag true`。
- **`PkgAll+M1M2+F1F2`（Phase 4 全开干净候选）**：开启全部 Wave 1+2 正式优化（`N1–N5=true`、`replicatedMeshDLBDeleteBeforeUnpack true`、`replicatedMeshDLBReleaseSendBeforeUnpack true`、`openmpDirectSamplingCellWeight 24`、`openmpDirectSamplingOwnedCache true`），关闭 `profilePhase4NextDiag`（`false`），开启 `NOMEMPROF=1`、`replicatedMeshDLBSkipPostDiag true`。
- **`PD-next2`（仅方案 2 可选，主力两档诊断臂）**：在 `PkgAll+M1M2+F1F2` 基础上仅开 `profilePhase4NextDiag true`（排除于干净计时排名，仅用于主力档若出现意外回退时的同次定位）。

---

## 3. 备选矩阵与预算硬核算（供拍板卡二选一）

- **历史参考实耗（同分区 `amd_9755-m83`，2N 512 核，500w 500 步）**：
  - Wave B（Job `6492211` 邻近同分区）：`64×8 GW` `real 258 s`、`32×16 GW` `real 273 s`、`16×32 GW` `real 292 s`、`8×64 GW` `real 352 s`；
  - Wave 2（Jobs `6509614` / `6509631`）：`16×32 IFB/Cand` `real 285 / 272 s`，`8×64 IFB/Cand` `real 338 / 297 s`；
  - 单臂含算例准备与归档约 `5.0–6.2 min`。

| 方案 | 作业与臂矩阵（均 0 构建，最多 1 JobID，失败不自动重提） | 预计实耗（不含排队） | 授权硬上限（`节点数×时限`） | 优缺点与风险 |
| :--- | :--- | :--- | :--- | :--- |
| **方案 1（推荐：单作业四档干净双臂闭环）** | **单作业（`--time=01:25:00`，2N 512 核，1 JobID）**：同节点依次跑完 `64×8`、`32×16`、`16×32`、`8×64` 四档，每档同作业配对 `IFB` 与 `PkgAll+M1M2+F1F2`，共 **8 臂** | **`~1.50–1.65 节点时`**（约 45–50 分钟） | **`170 节点分钟`**（约 `2.833 节点时`，整数节点分钟精确判界，防舍入自拦） | 四档全在同一对物理节点最干净、单 JobID 零跨机偏差、预算最省；若主力档出现意外回退需另行诊断 |
| **方案 2（单作业四档干净 + 主力两档诊断）** | **单作业（`--time=01:40:00`，2N 512 核，1 JobID）**：在方案 1 基础上给 `64×8`、`32×16` 各加 1 臂 `PD-next2`，共 **10 臂** | **`~1.85–2.00 节点时`**（约 55–60 分钟） | **`200 节点分钟`**（约 `3.333 节点时`，整数节点分钟精确判界） | 多耗约 `0.35` 节点时，万一主力档收益偏低可直接同次定位，无需二次上机 |

- **提交前预算检查与停止条件（按整数节点分钟精确核算）**：`已结算实耗 + 在途/未知作业全额预留 + 新增作业最大占用 ≤ 授权硬上限`（最多 **1 JobID**，严禁自动重提）；身份校验、预算校验或运行路径混入等全局前置失败立即中止整作业，单臂失败落 `verify.exit` 并按 `bjm8.md` 继续其余允许执行的臂后再统一汇总。

---

## 4. 冻结验收判据与脚本防呆红线

### 冻结科学判据（与 Wave 2 完全一致，零放宽）
1. **完成性、身份与拓扑绑核（吸收 B3/B4）**：每臂 50/50 帧完整、日志含 `Total Iterations` 与 `End main`、全帧 `stuck particles = 0`、0 `fatal/segfault/MPI abort/NaN`；6/6 远端二进制 SHA 与运行时 `ldd`/solver 路径全部锁定 `$CAND`；绑核分别校验可选串行 `tid=0 team=1`（核与主线程一致）与完整并行 `team==NTHREADS`，且**按预期 CCX/NUMA 分域校验每 rank 核集合**（不仅检并集为 `0..255`，离线测试补“全节点并集正确但跨 CCX 错绑”负例）；比较器严格按 `(JobID, 档位, 臂)` 唯一配对，禁止缺档、重复臂或跨作业借用 `IFB`。
2. **物理守恒等价（相对同作业同档 `IFB`，`Decimal` 严格 `<`）**：全 50 帧 `ΔN < 0.05%`、`ΔE < 0.02%`、打印帧累计碰撞 `< 0.20%`、末帧单步碰撞 `< 0.20%`（等于阈值即 FAIL）。
3. **节点级内存硬门禁（吸收 B1/B2，整数交叉乘法 `≤105%`）**：
   - 每臂必须采集到 `2/2` 主机完整 `mem_<host>.tsv`，采样器退出码为 `0`、主机/JobID/job 级路径核对无误、首尾 `srun-start`/`srun-end` 完整、时间戳单调且覆盖整个 `[solve_start, solve_end]` 窗口无异常长断采（最大连续间隔 `≤10 s`）；
   - `PkgAll+M1M2+F1F2`（及方案 2 的 `PD-next2`）在两台主机上峰值内存相对同作业同档 `IFB` 均满足 **`≤105%`**。
4. **独立触发信号与 DLB 契约（吸收 B5，零静默放宽）**：
   - `IFB`：全部 Phase 4 新开关为 0/false；
   - **DLB 真实换主沿用历史硬判据**：500 步 500w 每臂均须核验 `rebalances > 0` 且存在 `AcceptedChanged` 事件（分别完整记录 `triggered` 与 `accepted-changed` 步序，特别关注 `16×32` 第 400 步边界行为）；
   - `PkgAll+M1M2+F1F2`：核验 `n1Skip == 500`、`n2Hit > 0`、`n3Hit == 500`、`n4Hit >= 500`、`m1DelBeforeUnpack == 1`、`m2RelSendBeforeUnpack == 1`、`f1CellWeight == 24`、`f2OwnedCache == 1`；对 `N5`、`M1/M2`、`F1/F2` 区分**全局必须有实际正命中**（如全 rank 合计 `n5Hit > 0`、`m1DelHits/m2RelHits > 0`、`m1DelParcels/m2RelBytes > 0`、活跃 rank `f1Hits/f2Hits > 0`）与**单 rank 合法零搬运/零活跃旁观边界**，禁止借四档适配静默放宽既有比较器硬断言。
5. **计时口径与单轮边界**：主指标 `ClockTime 10→490`（同步记录 `total_loop max`、`real`、各阶段耗时与 DLB 次数）；本轮为单轮单种子验收（标明单轮观测边界，正式论文性能主张待合入后多重复实验产出）；总放行标志 `full_batch_release_passed` 要求全部作业 `COMPLETED 0:0`、6/6 SHA 一致且全部 4 档 8/8（或 10/10）臂全部通过。

### 上机前离线脚本防呆门禁（Sol 开发 + 独立验收 + Astra 只读终审）
1. **复用与拆单**：基于 `worklog/log/opt-500w-v114/phase4-p2-bjm8-01/` 成熟脚本适配到 `phase4-closeout-bjm8-01/`：
   - **Sol `low`**：编写 `p4close_job.sh`（恢复 cgroup v1/v2 双分支 + 启算前首样本 fail-fast + 单作业四档拓扑循环与独立 stdin/fd 隔离 + 逐臂剩余墙钟守卫 + 6/6 SHA 与运行时 `ldd` 锁定）、微调 `bjm8_p4close_ctl.py`（仅提交 1 个双节点求解作业，无构建阶段，含整数节点分钟预算公式与 `manifest` 三态守卫）；
   - **Sol `high`**（扩展 4 档与防断采校验）：适配 `p4close_check.py` 与 `test_p4close.py`，并**回放真实历史正样本（Wave 1 `p4-p1` cgroup v1 曲线 + Wave 2 `p4-p2` 物理/summary 证据）+ 负样本（cgroup 缺失/断采、内存 >105%、跨 CCX 错绑、SHA/单档缺失）**；
   - **必须跑通的离线实测**：对 `p4close_job.sh` 的**真实 cgroup 采样逻辑**跑 6 组假 `/proc/self/cgroup` 夹具（v1 正常、v2 正常、单节点缺失、首样本非数值/陈旧、错误 JobID、运行中采样器死亡），以及跨 CCX 错绑负例、同作业缺失档位/跨作业借用 IFB 负例，外加 **1 次空临时目录最小真实主链路干跑**（仅替 `srun`/`mpirun`）。
2. **写测分离与终审**：另开干净 `Sol --test` 跑离线套件与正负样本回放 → `Astra medium --review` 严格只读核查脚本与防复发闭环（0 阻断后方允许 `sbatch`）。

---

## 5. 执行分工与交付
1. **拍板冻结** → 2. **Sol `low`/`high` 适配单作业脚本与比较器 + 真实六路 cgroup 夹具与空目录最小干跑** → 3. **干净 `Sol --test` 独立验真 + `Astra medium --review` 只读终审** → 4. **单条 0-Token 后台 `wait-and-collect` 执行 `bjm8` 1 个双节点作业并回收归档** → 5. **Sol `high` 起草收口报告 → Astra `medium` 审核 → Neon 定稿交付**，并在收尾按需提供独立手动拍板卡（是否合回 `.worktrees/opt-500w-v114` 至主树、是否将候选升级为 `bjm8` `$D`、是否回流更新 `doc/ops/sites/bjm8.md`）。
