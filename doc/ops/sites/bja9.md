# 站点卡：bja9

- **远端别名 / 路径**：`bja9` / `/public4/home/a0s001239/users/xiao_chen_xiang/DSMC/dsmcFoamPar/v1706/dlb-new`（简称 `$D`）
- **队列与工具链**：编译必用 `-p amd_test -N 1 -n 1 -c 16`（默认分区无权限）；求解分区 `amd_256`；`icpc` + `gcc/12.2` + `oneAPI/2022.1`（`linux64IccDPInt32Opt`），ParMETIS 为 `parmetis-install-fix-20261127`。
- **站点概况**：线上为 `V-1.13.4`（`V-1.13.5` 未同步）；`sync-build-3clusters.sh` 已于 2026-12-11 加固，待首次远端实跑验真。

## 正式入口（按单一任务/身份拆行）

| 操作 / 身份 | 唯一正式入口 | 适用范围与前置条件 | 最近验真 | 状态 |
| :--- | :--- | :--- | :--- | :--- |
| 全量构建（`dlb-new`，含同步） | `doc/scripts/sync-build-3clusters.sh`（target=`bja9`） | 原地同步 `$D`：同步/提交前强查 `squeue`（不吞错，核实无关可 `--allow-active-jobs`）、完整 `platforms/` 快照至 `$D/frozen/before-<RUN_ID>/` 并校 6 件 SHA、独立 `submit` 禁绕过 `sync.receipt`、提交前落 `$STATE_DIR/bja9/job.receipt` 与 `latest.env`、计算节点 `$C_ENV` 包 `set +e` 并校 6/6 `ldd`+绝对路径 `-help`+`VERIFY_OK`；`--dry-run` 仅为静态预演 | `待核`（2026-12-11 加固版过语法/静态预演，待远端实跑；前版 Job `12598798` 见 `doc/worklog/v2506/report/mig-safety-fix/`） | `待验证` |
| 求解运行（`dlb-new`） | `待核`（仓内尚无固定提交模板） | 生产运行须待固化模板并验真；禁硬编码单卡 IB 接口 | `待核`（单次 50w `8r×8t` 120 步冒烟由临时脚本跑通，Job `12598827`） | `待验证` |

## 本站专属坑点
- **原地覆写风险**：`sync-build-3clusters.sh` 仍原地覆写 `$D` 并删 `platforms/`，执行前须经用户授权；若 `sbatch` 断连，先凭 `$STATE_DIR/bja9/job.receipt`（`JOB_NAME`）查 `squeue`/`sacct` 确认缺席才允许按快照回滚。
- **默认分区无权限**：编译必须显式指定 `-p amd_test`。
- **`amd_256` 混卡互连**：`mlx4_0` 与 `mlx5_0` 混用 → 严禁硬编码 `UCX_NET_DEVICES=mlx4_0:1` 或 `FI_VERBS_IFACE=mlx4_0`。
- **与 `bjm8` 版本差**：当前停留在 `V-1.13.4`，跑正式 DLB/profile 对比前须先升级 `V-1.13.5`。
