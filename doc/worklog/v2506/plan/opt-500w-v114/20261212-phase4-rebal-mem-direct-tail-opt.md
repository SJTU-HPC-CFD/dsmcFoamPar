# opt-500w-v114 Phase 4 Wave 2：换主瞬时内存压降与直通采样线程均衡计划（v1.0-frozen）

> 状态：`v1.0-frozen`（已吸收 Sol `high` 预审并经决策卡 `dc-20261212-p4p2go` 冻结批准：**全做 M1/M2/F1/F2 + D1 扩展** + **方案 1 两档归因闭环**，授权硬上限 `2.93 节点时 / 176 节点分钟`，最多 3 JobID）
> 日期：2026-12-12 · 专题：`opt-500w-v114` · 前序报告：[Phase 4 Wave 1 实测报告](../../report/opt-500w-v114/20261212-phase4-barrier-serial-report.md)

## 运行补充约束（自本轮 run-01 起生效）
1. **全部算例均为静态网格**（已写入 [doc/ops/baseline.md](../../../ops/baseline.md) §2）：不涉及动网格或运行期 AMR，本轮不做动拓扑专项测试。
2. **本地回归默认步数**：遵循最新 [doc/ops/sites/local-wsl.md](../../../ops/sites/local-wsl.md) 规则，常规优化本地统计回归（`zb-cylinder-react-validate`）默认 **100 步**（硬门槛：全帧 `stuck=0`、`ΔN < 0.05%`、`ΔE < 0.05%`、打印帧累计碰撞 `< 0.20%`、末帧单步碰撞 `< 2.0%`）；含本地 DLB 换主测试 `≥30` 步；因本轮四项开关均不改变粒子物理与随机序列（`F1/F2` 逐位等价、`M1/M2` 仅调整换主释放/复用时序），采用 100 步默认回归 + 精确单步/换主不变量对照即可。
3. **`bjm8 amd_9755-m83` 与脚本铁律**：沿用 `DSMC_AFFINITY_OUT_DIR` 独立绑核文件 + 分 rank stdout/stderr + 内存窗口内有效 `interval` 校验；严禁硬编码 `plan` 全文哈希；严禁动主树业务源码、线上生产 `$D`（当前 `V-1.14`）、`frozen/deploy-*`、`doc/ops/` 或 `AGENTS.md`；严禁自动 `git commit/push`、合回或清理。

---

## 1. 五项 Worktree 基线（复用 `.worktrees/opt-500w-v114`）

| 基线项 | 本轮固定事实 |
| :--- | :--- |
| **工作树 HEAD** | 主仓 `HEAD = bca0e92360323a33454ff5c632799781b7aeb9e3`；隔离树 `.worktrees/opt-500w-v114` detached `HEAD = a606c70e4c9aca5894be68b3e36f7b334c1c4dc3` |
| **业务基线** | 以主仓 `bca0e923` 为累计源码审查基线；同作业对照以本候选二进制内关闭新开关的 `IFB` 与 `PkgAll`（已验证 N1–N5）为准 |
| **开工前快照** | 隔离树已有 Phase 4 Wave 1 累计未提交增量（12 个业务文件，0 未跟踪文件），相对 `bca0e923` 累计补丁 SHA-256 = `336374836f9891581101d6bcb7411acf991421bbf18f75a179be21ec0718c2c8`（对应 [phase4-p1.patch](../../report/opt-500w-v114/evidence/phase4-p1.patch)） |
| **本轮增量** | 相对开工前快照新增 `M1`、`M2`、`F1`、`F2` 及 D1 扩展计数（默认全部 `false` / `0`），触及 `dsmcReplicatedMesh.{H,C}`、`dsmcVolFields.{H,C}` 及统一汇总 `dsmcCloud.{H,C}`；完工后分别归档相对开工前增量与相对 `bca0e923` 累计补丁 |
| **实测版本** | 本地 WSL 门禁与 `bjm8` 隔离候选 `$D/frozen/cand-v114p4s-20261212` 共用同一冻结源码快照与 6 件 SHA 校验 |

---

## 2. 问题定义、可证伪假设与技术设计

### 问题根因（基于实测证据与跨模型源码审计）
1. **换主瞬时内存尖峰（`+8.8 GiB/node`，触发 4 臂超 105% 硬门禁）**：在 `dsmcReplicatedMesh.C:7564–7695` 的 `migrateParticlesBatched()` 中，flat 批量换主按 `分配 recvBuf → 分配/打包 sendBuf 并 Isend → WaitRecv → new 入站粒子并 append → WaitSend → 删除旧出站粒子 → 返回析构收发缓冲` 执行，导致 `sendBuf`（`~2.52 GiB/node`）+ `recvBuf`（`~2.52 GiB/node`）+ 尚未删除的旧出站粒子 + 新分配的入站粒子（`≤3.02 GiB/node`）四重同时共存。
2. **直通场采样线程尾差（`8×64` r4 `1.85×`、`16×32` r7 `1.63×`）**：`dsmcVolFields.C:1013–1065` 的 `sampleCellRange()` 仅按纯粒子数前缀 `offsets[c]` 做静态二分切分，遗漏了每活跃单元固定的物种归约、跨数组写回与 `toOwned(cell)` 索引成本；稀疏单元连续聚集时导致个别线程领取过多活跃单元。

### 候选优化项（全部默认关闭 / `0`，独立 `controlDict` 开关，零额外大缓冲）

| 编号 | 开关名（默认） | 目标文件 | 实现机制与硬守卫 | 预期收益与内存 |
| :--- | :--- | :--- | :--- | :--- |
| **M1** | `replicatedMeshDLBDeleteBeforeUnpack`（`false`） | `dsmcReplicatedMesh.{H,C}` | 仅在 `migrateParticlesBatched()` 的 flat 路径生效：每轮完成 `packTransfer` 与 `MPI_Isend` 后、在 `WaitRecv` 之后且**入站 `new dsmcParcel` 之前**，在主线程仅删除本轮已打包切片 `[cursor[d], cursor[d]+cnt[d])` 的出站粒子并逐项置空、单点提交 `cursor/delCursor`（确保原轮尾不再重复删除同一切片），使释放槽位按 arena 64 槽批次归还全局 free list，供随后入站解包线程在本地 alloc magazine 耗尽后复用。**硬守卫**：① 绝不触碰未打包后缀或 `kept`；② 维护守恒 `Σcnt == nOutTotal == ΣdelCursor`、`nRecv == nRecvTotal`、`cloud.size == nKept + nRecv`；③ 批间 compact 与 `extended`/`BatchMB=0`/零迁移路径安全兼容。 | 消除新旧粒子同时驻留（**理论上限** `~3.02 GiB/node`，实际复用量与节点峰值压降由 D1 与实机验证），零物理变化 |
| **M2** | `replicatedMeshDLBReleaseSendBeforeUnpack`（`false`） | `dsmcReplicatedMesh.{H,C}` | 仅在 `migrateParticlesBatched()` 的 flat 路径生效：在 `WaitRecv` 后、**入站 `new dsmcParcel` 之前**，复用带状态检查的 `waitMigrationRequests()` 完成本轮 `sendReqs`（send-only rank 即使 `recvReqs` 为空也必须走该分支），随后立即对所有非空 `sendBuf[dst]` 调用 `clearStorage()` 释放底层堆容量，下一轮由 `s3Ensure()` 按需重新分配。与 M1 正交可独立或组合开启；不改变 MPI 配对与消息顺序。 | 消除 `sendBuf` 与入站构造共存（**理论上限** `~2.52 GiB/node`）；`M1+M2` 理论叠加压降上限 `~3–5.5 GiB/node`（实际降幅及 send-wait 重叠代价以实测为准） |
| **F1** | `openmpDirectSamplingCellWeight`（`scalar`，默认 `0`） | `dsmcVolFields.{H,C}` | 仅在 `openmpDirectSamplingBalance`（F）有效且 `w_cell > 0` 时生效：`w_cell == 0` 保留原精确整数分支；启动即校验并拒绝 `w_cell < 0`、`NaN`、`Inf` 或 `w_cell > 1e6`（`FatalError`，保证 `double` 中间值有限、精确且严格单调）。**精确索引域**：`offsets` 按全局 `cell` 编址，二分游标 `j` 为活跃单元序号（`c = active[j]`），比较 `W_lo(j) = double(offsets[c]) + w_cell * double(j)` 与 `W_hi(j) = double(offsets[c+1]) + w_cell * double(j+1)`，总权重 `W_tot = double(offsets->last()) + w_cell * double(nActive)`；使用实际 OpenMP team 大小，钉住 `cut(0)=0`、`cut(nTeam)=nActive`，覆盖两条 direct sampling 路径（base-vib 与通用），确保每个活跃单元恰访问一次、单写者与单元内浮点顺序 100% 不变。本轮实测推荐初值 `w_cell = 24`。 | 压平稀疏多单元 rank 的 `1.63×–1.85×` 线程尾差（`8×64` r4 理想参考空间 `10.77 s`、`16×32` r7 `8.28 s`）；额外堆内存 `0 B` |
| **F2** | `openmpDirectSamplingOwnedCache`（`false`） | `dsmcVolFields.{H,C}` | 仅在 direct sampling sink（`F:7484–7709`）owner 检查通过后，单次缓存 `const label owned = toOwned(cell);` 并仅用于现有 `toOwned(cell)` 写回槽位；**严禁**改变 `cloud_.nParticles(cell)` 与 `dsmcN_.cell(cell)` 的全局 `cell` 入参（后者在 owned 模式下内部已映射、在 resident 模式下写全局槽）。 | 降低每活跃单元固定索引开销；额外堆内存 `0 B`，逐位等价 |
| **D1 扩展** | 复用既有 `profilePhase4NextDiag`（默认 `false`） | `dsmcReplicatedMesh.{H,C}`、`dsmcVolFields.{H,C}`、`dsmcCloud.{H,C}` | 在既有每 rank 一行 `Phase4Next summary` 追加 `M1/M2/F1/F2` 开关掩码与命中/回退计数（键名：`m1DelBeforeUnpack=<0/1>`、`m2RelSendBeforeUnpack=<0/1>`、`f1CellWeight=<val>`、`f2OwnedCache=<0/1>`、`m1DelHits=<n>`、`m1DelParcels=<n>`、`m2RelHits=<n>`、`m2RelBytes=<bytes>`、`f1Hits=<n>`、`f2Hits=<n>`；无本地工作的 rank 允许零命中，热循环零开销）；在 `D1` 开启时额外本地累计（零额外 MPI 同步）：① `field_direct` 实际 team 大小、每线程 `P_t`/`C_t` 与线程耗时 max/mean；② 换主 `migrateParticlesBatched` 逐轮四点（`postPack`、`postReleasePreUnpack`、`postUnpack`、`postReturn`）的本地 `sendBuf/recvBuf` 容量字节、本轮删除量、arena 全局空槽增量、解包新增 arena 块数及提前 `sendWait` 耗时（不用释放前 `stagePeak` 伪证重叠压降）。 | 仅诊断臂开启，零正式计时开销 |

### 本期明确排除项
- 不改 ParMETIS 图权重、边权、DLB 触发阈值或 `integralScale` 反馈公式；不改 `replicatedMeshDLBMigrationBatchMB` 导致粒子顺序变化的做法；不改 batched 路径既有并行 `origId` 分配策略；不改 `dsmcVolFields` 零物种跳过（C2 存在有符号零/非有限值边界风险）。
- 不修改主树业务源码、生产 `$D`（当前 `V-1.14`）、`doc/ops/` 或 `AGENTS.md`，不自动 `git commit/push`、合回或清理。

---

## 3. 正确性承诺与冻结验收门禁

### 正确性承诺
1. **精确不变量（M1、M2、F1、F2）**：
   - `M1/M2`：换主前后的 owner 映射、每 rank 迁出/迁入粒子数、粒子最终顺序、全部物理字段、碰撞状态与场累积量与关闭 `M1/M2` 完全一致；无悬空指针、无重复删除、无内存泄漏。其中**串行解包**（`n <= 4096` 或 `nT == 1`）要求含 `origId` 全部写盘字段逐字段一致；**并行 batched 解包**（`maintainMoveOrdered && nT > 1 && n > 4096`，因 `TransferData` 无 `origId` 且并行构造按到达顺序原子分配 ID）要求逐记录物理字段与列表顺序完全一致，并独立验收 `origId` 唯一性与计数守恒。
   - `F1/F2`：两条 direct sampling 路径上每个活跃单元恰访问一次；固定轨迹下体积场输出与原 `F`（`w_cell=0, F2=false`）**逐字节一致**；负值/`NaN`/`Inf`/`>1e6` 的 `openmpDirectSamplingCellWeight` 启动即报 `FatalError`。
2. **统计等价（100 步本地 & 500 步 `bjm8`）**：严守既有物理容差与 105% 同机内存硬门禁（**不放宽 105% 门槛**）。

### 本地 WSL 门禁（遵循最新 `local-wsl.md` 默认 100 步 + 精确专项）
1. 官方隔离构建 `bash doc/scripts/build-worktree.sh -j 6`，加载 `source doc/scripts/env-worktree.sh` 隔离补编 `libreconstruct.so`/`reconstructPar`，过 6 件路径/`ldd`/`SHA`、`3×-help` 与主树 6 件 SHA 不变检查。
2. **Sol 独立验证**（独立目录 `phase4-p2-local-01/`，不硬编码 `plan` 哈希，所有专项均以实际命中计数判真）：
   - `M1/M2` 专项（`replicatedMeshDLBForceSteps (40)`，核验 `nChanged > 0` 与实际迁移）：覆盖全关、单开 M1、单开 M2、双开；覆盖单轮与小 `BatchMB` 实际 `nRounds > 1`、批间 compact 实际执行、send-only / recv-only / 旁观 rank / 零搬运、`extended`、`BatchMB=0`，以及 `4096/4097` 两侧串行/并行解包边界；核验守恒等式与命中字节/删除计数 `>0`。
   - `F1/F2` 专项：固定轨迹（串行 move、无碰撞）对比 `F0` 与 `F1`/`F2`/`F1+F2` 写出的 5 个宏量场逐字节一致；覆盖空云、稀疏首尾与大空洞、`nActive < nThreads`、单超大 cell、单物种/部分/全部物种、shared/独立 owned 索引与 resident 输出、一次静态网格换主后采样，以及负值/`NaN`/`Inf`/`>1e6` 启动报错负例。
   - 100 步 `2r×4t` 统计回归（`zb-cylinder-react-validate`、种子 `412153`，独立副本 `mpirun -np 2 dsmcFoam+` 禁 `decomposePar`/`-parallel`，三处线程/绑核域均为 4，对比 `IFB` vs `PkgAll+M1M2+F1F2` vs `PD-next2`）：全帧 `stuck=0`、`ΔN < 0.05%`、`ΔE < 0.05%`、累计碰撞 `< 0.20%`、末帧单步碰撞 `< 2.0%`，独立绑核零混入，每 rank 一行 summary 与 D1 四点快照校验。
3. **Astra `medium` 只读终审**（如发现并发暗雷自动升 `high`），0 阻断后方放行 `bjm8`。

---

## 4. `bjm8 amd_9755-m83` 测试方案备选与预算核算（供决策卡选择）

共同条件：`500w`、500 步、50 帧、种子 `412153`，2 节点 512 核独占，隔离候选 `$D/frozen/cand-v114p4s-20261212`，基于已验真 `bjm8_p4next_ctl.py` / `p4next_check.py` 适配新目录 `phase4-p2-bjm8-01/`（不硬编码 `plan` 哈希，过空目录最小 stub 干跑 + 真实历史正负样本回放）。
- **比较器与放行口径（吸收预审）**：物理容差 `<0.05% / <0.02% / <0.20% / <0.20%` 与同机内存 **`≤105%`** 硬门禁不变；对于刻意纳入复现旧尖峰的对照臂 `PkgAll`（关闭 `M1/M2`），比较器**如实保留其真实 `FAIL (>105%)` 判定不掩盖**，而**本轮候选放行总判**仅要求同作业 `IFB` 与全部候选臂（`PkgAll+M1M2`、`PkgAll+M1M2+F1F2`、`PD-next2`）全部满足 `≤105%` 及物理/绑核/命中全门禁。

| 方案 | 范围与臂矩阵 | 历史参考实耗 | 预计实耗 | 授权硬上限 |
|---|---|---|---|---|
| **方案 1（已冻结执行，两档归因闭环）** | 1 次 16 核构建（`20m`）+ `8×64` **5 臂**（`44m`：`IFB`、`PkgAll`、`PkgAll+M1M2` 单独归因内存、`PkgAll+M1M2+F1F2` 全开干净、`PD-next2` 全开+D1）+ `16×32` **4 臂**（`34m`：`IFB`、`PkgAll`、`PkgAll+M1M2+F1F2`、`PD-next2`） | 上轮 5 臂实耗：`8×64` `25.8m`（`0.86 nh`）、`16×32` `22.5m`（`0.75 nh`）、构建 `2.7m`（`0.044 nh`） | **`~1.4–1.6 节点时`**（排队单列） | **`2.93 节点时`（`176 节点分钟`，最多 3 JobID，失败不自动重提）** |
| **方案 2（未选用）** | 1 次 16 核构建（`20m`）+ 四档（`64×8`/`32×16`/`16×32`/`8×64`，分别 `30/30/32/36m`）各 **3 臂**：`IFB`、`PkgAll+M1M2+F1F2`、`PD-next2` | 同上折算 | `~2.0–2.3 节点时` | `4.60 节点时`（未授权） |

---

## 5. 分工（遵循最新 `cogpt` 提速与分档规范）
1. **Sol `high` 跨模型只读反例预审**（已完成）：4 项阻断与验收细则已全部并入本版 `v1.0-ready`。
2. **Neon 定稿并弹纯手动决策卡** → 确认方案与预算后冻结为 `v1.0-frozen`。
3. **Astra `medium`**（如遇并发暗雷升 `high`）实施 `M1/M2/F1/F2 + D1 扩展` 并完成官方 8 目标编译与短冒烟。
4. **Sol `high`（本地精确/专项/回归验收）+ Sol `low`（基于已验真 `bjm8` 模板微调与空目录 stub 干跑）** 按职责拆单并行/顺序执行，不打巨单。
5. **Astra `medium` 只读终审** → 0 阻断后执行 `bjm8` 构建与求解（单条零 Token 后台脚本等待回收）→ **Sol `high` 起草报告 → Astra `medium` 复核 → Neon 定稿交付**。
