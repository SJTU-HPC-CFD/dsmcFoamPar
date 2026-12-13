# 站点卡：sgty

- **远端别名 / 路径**：`sgty` / `/work/home/acpovf0xmc/users/xiaochenxiang/DSMC/dsmcFoamPar/v1706/dlb-new`（简称 `$D`）
- **队列与工具链**：分区 `tyhcnormal`；Hygon 7285 **32 核 / 4 NUMA / 8 CCX**；GCC 12.2 + Intel MPI 2021.3.0（`linux64GccDPInt32Opt`），环境入口 `/work/home/acpovf0xmc/users/xiaochenxiang/software/scripts/env-dlb.sh`（与 `sync-build-3clusters.sh` 对账）。
- **站点概况**：线上为 `V-1.13.3`（50w 4N 求解验真，详单见 `doc/worklog/v2506/report/sgty-ltz-paper/`）。

## 正式入口（按单一任务/身份拆行）

| 操作 / 身份 | 唯一正式入口 | 适用范围与前置条件 | 最近验真 | 状态 |
| :--- | :--- | :--- | :--- | :--- |
| 全量构建（`dlb-new`，含同步） | `doc/scripts/sync-build-3clusters.sh`（target=`sgty`） | 非独占 `-p tyhcnormal -n 16`；遵循 `baseline.md` §1 三站共享原地同步守卫 | `待核`（2026-12-11 加固版待远端实跑） | `待验证` |
| 求解运行（`dlb-new`） | `sgty:$D/case/ltz-paper/dlb-new/ocm-moss3d/50wcell-1500wparticle-scale/template/run.slurm` | **仅限已实跑 `50w` 模板**（`500w`/`5000w` 为 `待验证`）；拷至独立目录后 `sbatch run.slurm`（含原地防呆）；4N 推荐满核 `F_8x4` 或 `F_4x8` | Job `11179153`、`11204460`（`V-1.13.3` 50w 4N） | `可用` |
| 对照求解（`base`） | `sgty:$D/case/ltz-paper/base/ocm-moss3d/50wcell-1500wparticle-scale/template/run.slurm` | **仅限已实跑 `50w` 模板**（`500w`/`5000w` 未实跑，尤其 `5000w` 并行初始化仍待排查）；拷至独立目录后 `sbatch run.slurm`，纯 MPI `OMP_NUM_THREADS=1` | Job `11179549`、`11204460`（50w 4N `128x1`） | `可用` |
| 历史底座参考 | `doc/scripts/sgty/`、`doc/scripts/sgty-gcc12/`、`doc/scripts/BUILD-sgty-sgwz.md` | 仅作历史底座参考（替代：`doc/scripts/sync-build-3clusters.sh`） | — | `历史` |

## 本站专属坑点
- **4-rail HDR 互连**：严禁硬编码单卡 `mlx5_0`。
- **禁照搬 `bjm8` `base` 并行初始化**：GCC 12.2 曾出现 `base 50w` `dsmcInitialise+ -parallel` 卡死 → 按本站验真模板执行。
- **小规模勿留核**：4N 留核（24c）反慢 `+8.3% ~ +16.9%`，小规模应满核跑 `F_8x4`/`F_4x8`。
- **版本差异**：线上为 `V-1.13.3`（不含 `V-1.13.4`/`V-1.13.5` 修复）。
