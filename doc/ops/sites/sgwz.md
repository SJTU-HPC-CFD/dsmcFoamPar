# 站点卡：sgwz

- **远端别名 / 路径**：`sgwz` / `/work/home/acpovf0xmc/users/xiaochenxiang/DSMC/dsmcFoamPar/v1706/dlb-new`（简称 `$D`）
- **队列与工具链**：分区 `wzacnormal`（非独占 16 核编译）；GCC 12.2 + Intel MPI 2021.3.0（`linux64GccDPInt32Opt`），环境入口 `/work/home/acpovf0xmc/users/xiaochenxiang/software/scripts/env-dlb.sh`（与 `sync-build-3clusters.sh` 对账）。
- **站点概况**：`待验证`（缺近期实跑 `run-id`）。

## 正式入口（按单一任务/身份拆行）

| 操作 / 身份 | 唯一正式入口 | 适用范围与前置条件 | 最近验真 | 状态 |
| :--- | :--- | :--- | :--- | :--- |
| 全量构建（`dlb-new`，含同步） | `doc/scripts/sync-build-3clusters.sh`（target=`sgwz`） | 非独占 `-p wzacnormal -n 16`；遵循 `baseline.md` §1 三站共享原地同步守卫，全部产物验收在计算节点执行 | `待核`（2026-12-11 加固版待远端实跑） | `待验证` |
| 求解运行（`dlb-new`） | `待核` | 待补齐实跑模板与验收记录 | `待核` | `待验证` |
| 历史底座参考 | `doc/scripts/sgwz/`、`doc/scripts/BUILD-sgty-sgwz.md` | 仅作历史底座参考（替代：`doc/scripts/sync-build-3clusters.sh`） | — | `历史` |

## 本站专属坑点
- **严禁登录节点运行产物**：登录节点 glibc 2.17 vs 计算节点 glibc 2.31 → 包括 `-help` 与 `ldd` 在内的所有验收须在计算节点作业内完成。
- **2-rail HDR 互连**：严禁硬编码单卡 `mlx5_0`。
