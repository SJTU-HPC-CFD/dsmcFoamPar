# 主树迁移安全隐患修复与 bja9 生产部署计划（`mig-safety-fix`）

- **plan 版本**：`v1.0-frozen`（2026-12-10，依据决策卡 `dc-20261210-migsafe01` 定稿）
- **风险档位**：高风险（涉及主 checkout 核心并行迁移 MPI/OpenMP 正确性修复及 `bja9` 远端生产目录同步重编）
- **仓库与基线**：
  - 本地工作目录：`/home/superxcx/code/OpenFoam/OF-1706/hyStrath_dlb`
  - Git 基线：分支 `v1706-dlb`，`HEAD = 162f8b139c6ce7e3d59e89386e7f73ddd8d19051`（`V-1.13.3`）
  - 只读禁动目录：`/home/superxcx/code/DSMC/dsmcFoam++/hyStrath_xcx`、`../OpenFOAM-v1706`、`.worktrees/t3-cellcost/`、`bjm8`（TPDS `V-1.13.2` 冻结）、`sgty`/`sgwz`（本轮暂缓）
  - 允许访问的远端主机与目录：仅限 `bja9` 的 `/public4/home/a0s001239/users/xiao_chen_xiang/DSMC/dsmcFoamPar/v1706/dlb-new`（部署前必须先在 `$D/frozen/deploy-before-mig-safety-20261210/` 留存可回滚快照）

## 0. 运行补充约束（含生效起点）
- 自 `run-01` 起生效（本地 WSL）：
  - 所有本地构建与测试必须先 `source /home/superxcx/code/OpenFoam/OF-1706/hyStrath_dlb/doc/scripts/env.sh` 并验证 `which dsmcFoam+`、`which dsmcInitialise+`、`which mpirun` 指向本仓库 `platforms/linux64IccDPInt32Opt/bin` 与当前 oneAPI MPI。
  - 本地 `mpirun` 运行须在允许 localhost socket 的环境（Sol `askgpt --ssh --test` 严格限定本地执行、禁 SSH；Astra 负责源码修改与 `build-dsmcFoam.sh` 编译）。
  - replicated mesh 运行严禁加 `-parallel` 或 `decomposePar`；严禁引入全局浮点编译选项变更；严禁自动 `git commit` / `git push`。
- 自 `bja9` 生产部署起生效：
  - 编译分区固定 `-p amd_test -N 1 -n 1 -c 16`；计算节点冒烟分区 `-p amd_256 --exclusive`，必须设置 `FI_PROVIDER=verbs`、`I_MPI_HYDRA_BOOTSTRAP=ssh`、`I_MPI_COLL_EXTERNAL=0`，不硬编码 `FI_VERBS_IFACE` 或 `UCX_NET_DEVICES`。
  - 同步 `bja9` 前必须在 `$D/frozen/deploy-before-mig-safety-20261210/` 完整备份当前 `src/`、`applications/`、`platforms/` 并核验可读与关键产物 SHA-256；绝不删除或覆盖任何已有 `$D/frozen/deploy-*` 目录。
  - 预算上限：本轮 `bja9` 最多 3 个 Slurm 作业（1 个编译验收作业 + 1 个计算节点短冒烟作业 + 至多 1 次异常复跑）；若同一失败无新证据复现则立即停下回交用户。

## 1. 改动目标与全部同类修复范围

仅修改主 checkout 单个业务源码文件：`src/lagrangian/dsmc/replicatedMesh/dsmcReplicatedMesh.C`（另在 gitignored `results/mig-safety-fix-20261210/` 中构建测试脚本与测试专用 PMPI 拦截库，不污染生产源码与热循环）：

### 1.1 双 OpenMP 并行区按固定 `nSlices` 步进穷尽（3 处同源）
1. **`migrateByOwner`**（`L7517-L7563` 统计 & `L7624-L7675` 打包）：
   - 移除 `outputFallback ? moveThreads : team` 差异，统一 `slices = moveThreads`，两段并行区均使用 `for (label threadI = omp_get_thread_num(); threadI < moveThreads; threadI += team)`（无 OpenMP 时 `tid=0, team=1`）。
   - 保留 `migrateByOwner(bool outputFallback)` 函数签名兼容外部调用（标记参数未使用避免告警）。
   - 若使用 `orderedOffsets`（`!occ && orderedOffsets.size() == moveThreads + 1`），确保首项为 0、单调不降、末项为 `ordered.size()`，否则回退均匀切分；打包后做轻量总计数守恒校验（无额外 MPI 通信）。
2. **`migrateParticlesBatched`**（`L6773-L6788` pass 1 计数 & `L6872-L6896` pass 2 填充）：
   - 两段 `#pragma omp parallel num_threads(nT) if (nT > 1)` 均改为读取实际 `tid = omp_get_thread_num()`、`team = omp_get_num_threads()`，外层 `for (label slice = tid; slice < nT; slice += team)` 穷尽全部 `nT` 片；每片独立绑定 `thrCnt[slice]` / `thrOff[slice]` / `thrKeptOff[slice]`。
3. **`rebuildMyCells`**（`L1579-L1619` 计数 & 填充）：
   - 两段 `#pragma omp parallel num_threads(nT)` 均改为 `for (label slice = tid; slice < nT; slice += team)`，每片独立重置 `count` / `idx = threadStart[slice]`，保持全局 `myCells_` 严格升序且无漏单元。

### 1.2 flat POD 接收 `MPI_Wait` / `MPI_Waitall` 状态与字节数校验 + 相邻 MPI 防护（3 处主点 + 相邻校验）
1. **统一前置安全字节计数 helper（文件内 static）**：
   - 在分配缓冲区或窄化为 MPI `int` 之前，统一检查 `records >= 0` 且 `records <= min(INT_MAX, labelMax) / recordBytes`，随后宽乘并窄化为一次 `int/label` 用于投递与完成校验，异常时 `FatalErrorInFunction ... abort(FatalError)`。
   - 统一 `checkMpiCall(int rc, const char* route, label peer)` 与 `checkMpiWaitall(int rc, const MPI_Status* statuses, label count, const char* route)`：若 `rc != MPI_SUCCESS`，仅当 `rc == MPI_ERR_IN_STATUS` 时安全读取逐项 `statuses[k].MPI_ERROR`，否则直接报错终止，不解引用未定义状态。
2. **三处 flat POD 粒子接收路径补全校验**：
   - **`migrateByOwner` 双缓冲接收（`L7892-L8015`）**：投递 `MPI_Irecv` 检查字节数上界与返回码；`MPI_Wait(&recvReqs[completedSlot], &recvStatus)` 检查返回码后，**在 `postedRecords[completedSlot]` 被下一块覆写前**调用 `checkMigrationRecvBytes(recvStatus, expectedBytes, src, "flat-owner")`，通过后再解包。
   - **`migrateParticlesBatched` flat 接收（`L7015-L7125`）**：在 `rcnt[s] > 0` 筛选前拒绝 `rcnt[s] < 0` 或溢出；`MPI_Irecv` 检查返回码；`MPI_Waitall(recvReqs.size(), recvReqs.data(), rst.data())` 检查返回码并**按 `recvSrc[k] ↔ rst[k]` 先校验完整轮所有来源的 `checkMigrationRecvBytes(..., "batched-flat")`，全部通过后再解包**。
   - **`gatherParcelsToRank0` flat 接收（`L9295-L9365`）**：对长度头 `MPI_Recv` 检查返回码与接收 1 项 `MPI_UINT64_T`；对数据块 `MPI_Irecv` + `MPI_Wait(&req, &recvStatus)` 检查返回码与 `checkMigrationRecvBytes(recvStatus, expectedBytes, src, "flat-gather")`，通过后再解包。
3. **相邻同类 MPI 返回码与长度头 1-item 校验（零热循环开销）**：
   - `L9409` 非 flat 长度头 `MPI_Recv`：检查返回码与接收 1 项 `MPI_INT`。
   - `L6992`、`L8347`、`L8421`、`L8780`、`L9414` 等已核载荷字节处：补齐通信返回码检查。
   - `L7008`、`L7129`、`L8021`、`L9280` 发送 `MPI_Waitall` 与 `L8886` 计数 `MPI_Wait`：补齐返回码检查。

## 2. 正确性承诺与冻结验收标准

- **正确性承诺**：
  1. **保持精确不变量**：相同配置与正常 OpenMP 线程下，迁移粒子总数、各 rank 归属、`myCells_` 集合与单步/多步迁移结果与基线一致（在相同随机种子与同核数/线程数下 `zb-cylinder-react-validate` 与基线逐字节一致或物理守恒完全一致）。
  2. **缩队场景精确守恒**：在 `OMP_NUM_THREADS=4` + `OMP_THREAD_LIMIT=2`（真实触发 `team=2 < nSlices=4`）下，迁移全量粒子无丢失、无越界、无异常粒子字段，且所有核心统计量（`final particles`、`stuck=0`、`collisions`、`total energy`）与正常不缩队结果可比/守恒；独立小驱动验证 `1→2`、`2→1` 异队形、空片、不整除、跨 `seq1/seq2` 边界与串行参考逐项一致。
  3. **短收故障确定性拦截（负样本）**：利用仅测试期生效的 `LD_PRELOAD` PMPI 包装在 `MPI_Isend` 故意少发 1 字节，三条 flat 路由（`flat-owner` tag 101、`batched-flat` tag 4101、`flat-gather` tag 11）均必须在 `unpackTransfer` 前由 `checkMigrationRecvBytes` 明确报出 `route / peer / announced / received` 并以非零码终止。
- **独立触发信号（防假阳性）**：
  - 本地验证必须证明三条路径（`migrateByOwner` ordered flat、`migrateParticlesBatched` DLB flat、`gatherParcelsToRank0` flat）与真实缩队（`OMP_THREAD_LIMIT=2` 下 `team=2 < nSlices=4`）全部实际触发；
  - 独立核对运行二进制 SHA-256 确为本次重编后的新产物；
  - 验证修复前基线二进制在 `OMP_THREAD_LIMIT=2` 下确实存在漏粒子/崩溃，修复后消除（负样本证明测试有效）。
- **本地验收门禁（必全过才允许放行 `bja9` 生产部署）**：
  1. `bash doc/scripts/build-dsmcFoam.sh` 零错误完成，新产物 SHA-256 与基线不同且 `ldd` 无缺库；
  2. Sol 独立 `--test`（`medium`，含负样本）全项 PASS 并归档 `doc/worklog/v2506/log/mig-safety-fix/local-verify-01/manifest.json`；
  3. Sol 独立只读 `--review`（`medium`，禁 `--ssh`）0 阻断通过。
- **`bja9` 生产部署验收门禁（仅限 `bja9`，`sgty`/`sgwz`/`bjm8` 不动）**：
  1. 远端 `$D/frozen/deploy-before-mig-safety-20261210/` 备份完成且记录备份前 4 项产物 SHA-256；
  2. 使用独立 `STATE_DIR` 仅同步并全量编译 `bja9`，确认源码 `dsmcReplicatedMesh.C` SHA-256 与本地逐字节一致、远端残留 `.dep/.o` 为 0；
  3. Slurm 编译作业 `COMPLETED 0:0`、日志含 `HYDLB-BUILD-OK` + `HELP_RC=0` + `VERIFY_OK`、`ldd` 0 缺库且链接 `parmetis-install-fix-20261127/lib/libparmetis.so`；
  4. `bja9` 计算节点短冒烟（1 节点 `amd_256`、`50w` 算例短步数含 1 次 DLB + 1 次输出，验证 `migrateByOwner` + `migrateParticlesBatched` + `gather` 均可运行且 `stuck=0`、`End main`、二进制 SHA-256 命中新编译产物）。

## 3. 本期排除项与剩余风险边界
- **本期排除项**：不合入 `.worktrees/t3-cellcost`（T3 保持独立待人工审阅）；不同步 `sgty`/`sgwz`；不触碰冻结的 `bjm8`；不做性能调优或 `bja9` 3×3 计时（纯正确性修复止步于正确性门禁与短冒烟）；不修改 `doc/scripts/sync-build-3clusters.sh` 主脚本逻辑（本次单站 `bja9` 备份+部署+强校验通过独立单入口部署封装脚本完成，不误改三集群公共脚本）；不执行 `git commit`/`git push`。
- **剩余风险边界**：本次修复消除双 OMP 缩队/异队形静默坏写与 flat 接收丢弃 status 盲区，但并不能替代或证伪此前 `bja9-50w-probe-01`（Job `12596297`）在极端单核坍缩下是否另有未复现的并发源头。

## 4. 角色分工
- **Neon（总指挥）**：维护 `plan`/`report`、审核审计日志、串联阶段门禁。
- **Astra（编码 + 本地构建）**：① 备份本地当前未修复基线产物到 `results/mig-safety-fix-20261210/baseline-bin/`（用于修复前/后对比）；② 仅修改 `src/lagrangian/dsmc/replicatedMesh/dsmcReplicatedMesh.C` 并通过 `doc/scripts/build-dsmcFoam.sh` 完成本地全量重编；③ 在 `results/mig-safety-fix-20261210/` 准备独立测试辅助（PMPI 短发拦截库源码与单站 `bja9` 备份/同步/编译/冒烟单入口脚本）。
- **Sol（独立测试 + 只读终审）**：① 独立编写/运行本地正负样本验证（`--effort medium`，本地无 SSH），归档至 `doc/worklog/v2506/log/mig-safety-fix/local-verify-01/`；② 独立只读终审（`--review`，禁 SSH）；③ 终审通过后执行 `bja9` 远端备份、同步重编与计算节点短冒烟并归档。
