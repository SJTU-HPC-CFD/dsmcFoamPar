# 站点卡：local-wsl

- **环境 / 工具链**：本地 Ubuntu WSL，仓根 `/home/superxcx/code/OpenFoam/OF-1706/hyStrath_dlb`；Intel oneAPI（`icpc` + Intel MPI）+ 本地 `OpenFOAM-v1706` + `/home/superxcx/code/DSMC/dsmcFoam++/parmetis-install`（`linux64IccDPInt32Opt`）。
- **定位**：仅用于编译门禁、静态检查与小算例正确性/分支回归，**严禁作为超算性能结论**。

## 正式入口（按单一任务/身份拆行）

| 操作 / 身份 | 唯一正式入口（仓根相对路径） | 范围与差异 | 最近验真 | 状态 |
| :--- | :--- | :--- | :--- | :--- |
| 环境加载（主工作树） | `doc/scripts/env.sh` | 主 checkout；运行前核对 `which dsmcFoam+` 与 `which mpirun` | `local-build-01` | `可用` |
| 环境加载（Worktree） | `doc/scripts/env-worktree.sh` | 仅 `.worktrees/<topic>` 隔离环境 | `t3-cellcost` `local-verify-01/02` | `可用` |
| 本地编译（主工作树） | `doc/scripts/build-dsmcFoam.sh` | 默认 `-j 8` 编 6 目标；加 `--with-reconstruct` 编 8 目标并自动 6/6 `ldd`+`-help`+`sha256sum`；禁用于超算 | 2026-12-11 本地 `-j 8 --with-reconstruct`（`VERIFY_OK`） | `可用` |
| 本地编译（Worktree） | `doc/scripts/build-worktree.sh` | **仅编 6 目标**（触及头文件/ABI/写盘时不得单独作完整门禁，须在 worktree `source doc/scripts/env-worktree.sh` 后按 `baseline.md` §1 补编 `reconstruct` 两目标并校 6/6 `ldd`/`-help`）；带 `-j` 上限与主树泄漏 `AUDIT: OK` | `t3-cellcost` `build-recheck-01` | `可用` |
| 本地清理（主工作树） | `doc/scripts/clean-dsmcFoam.sh` | 独立清理工具，仅清主工作树构建产物 | `待核` | `待验证` |
| 小算例回归 | `source doc/scripts/env.sh` + `dsmcFoam+` / `mpirun`（`zb-cylinder-react-validate`） | 须在独立副本目录运行；`replicatedMesh` 禁加 `-parallel` | `local-verify-01`（11/11 PASS） | `可用` |

## 最小调用示例（已实测；均从仓根出发）
```bash
# 1) 主工作树编译（触及头文件/ABI/写盘必加 --with-reconstruct）
source doc/scripts/env.sh
bash doc/scripts/build-dsmcFoam.sh -j 8 --with-reconstruct

# 2) mixed 回归（独立副本 mpi4omp2，禁加 -parallel；三处线程/核域对齐）
cd <独立副本>/mpi4omp2
export OMP_NUM_THREADS=2 OMP_DYNAMIC=false OMP_PROC_BIND=close OMP_PLACES=cores
export I_MPI_PIN=on I_MPI_PIN_DOMAIN=2 I_MPI_PIN_ORDER=compact
mpirun -np 4 dsmcFoam+ > log.mpi4omp2 2>&1

# 3) 标准 decomposed MPI 对照（仅限独立副本 mpi8origin；独立 shell 或显式重设 I_MPI_PIN_DOMAIN=1）
cd <独立副本>/mpi8origin
export OMP_NUM_THREADS=1 OMP_DYNAMIC=false
export I_MPI_PIN=on I_MPI_PIN_DOMAIN=1 I_MPI_PIN_ORDER=compact
decomposePar -force > log.decomposePar 2>&1
mpirun -np 8 dsmcFoam+ -parallel > log.mpi8origin 2>&1

# 4) Worktree 隔离编译（在 .worktrees/<topic> 根目录执行）
bash doc/scripts/build-worktree.sh -j 8 && source doc/scripts/env-worktree.sh
```

## 本站专属坑点
- **WSL 并发上限**：16 核 / 15 GiB WSL 超过 `-j 8` 易 OOM → 保持默认 `-j 8`（`build-dsmcFoam.sh` 与 `build-worktree.sh` 均已限并发）。
- **Codex 无 `--ssh` 沙箱阻断 Hydra 回环**：无网络沙箱下本地 `mpirun` 报 `Operation not permitted` → 在宿主机终端或 `Sol --ssh --test`（零 SSH 约束、审计 `SSH=0`）执行。
- **本地 DLB 短步数门槛**：源码 `currentStep < 30` 保护 → 构造本地 `batched` DLB 测试至少跑到步 30。
- **本地回归默认步数**：常规优化的本地统计回归（`zb-cylinder-react-validate`）默认 **100 步**（硬门槛：全帧 `stuck=0`、`ΔN < 0.05%`、`ΔE < 0.05%`、打印帧累计碰撞 `< 0.20%`，末帧单步碰撞 `< 2.0%`）；含本地 DLB 换主测试须 ≥30 步；仅核心物理/随机流大改或用户明确要求时扩至 300 步。
