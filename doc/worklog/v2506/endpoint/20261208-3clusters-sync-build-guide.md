# `sgty` / `sgwz` / `bja9` 三平台固定同步与全量编译使用指南

- **沉淀日期**：2026-12-08
- **固定脚本**：`doc/scripts/sync-build-3clusters.sh`
- **适用范围**：将本地 `/home/superxcx/code/OpenFoam/OF-1706/hyStrath_dlb` 最新代码（`src/`、`applications/`）增量同步至 `sgty`、`sgwz`、`bja9` 各自 `dlb-new` 目录，并执行干净全量编译与计算节点冒烟验证。

---

## 1. 一键调用命令

### 1.1 完整流程（同步 + 清缓存 + 提交编译 + 等待回收并验收）

```bash
bash doc/scripts/sync-build-3clusters.sh all all
```

### 1.2 分步调用或指定单台集群

```bash
# 仅预演（不修改远端、不提交作业）
bash doc/scripts/sync-build-3clusters.sh sync all --dry-run
bash doc/scripts/sync-build-3clusters.sh submit all --dry-run

# 分步执行（target 可选 sgty | sgwz | bja9 | all）
bash doc/scripts/sync-build-3clusters.sh sync all
bash doc/scripts/sync-build-3clusters.sh submit all
bash doc/scripts/sync-build-3clusters.sh status all
bash doc/scripts/sync-build-3clusters.sh wait all
```

- 本地仓库**全程只读**，不会改动本地文件或执行 Git 操作。
- 本地状态与生成的 Slurm 脚本默认保存在 `/tmp/hydlb-3clusters-deploy`（可通过 `STATE_DIR=...` 覆盖），不污染工作区。
- 远端编译日志保存在各自 `$REMOTE_DIR/.deploy-logs/<RUN_ID>-<cluster>.log`。

---

## 2. 三台集群固定配置与硬约束

| 集群 | 目标目录 (`dlb-new`) | 编译器 / MPI / `WM_OPTIONS` | Slurm 提交参数 | 特别注意事项 |
|---|---|---|---|---|
| **sgty** | `/work/home/acpovf0xmc/users/xiaochenxiang/DSMC/dsmcFoamPar/v1706/dlb-new` | GCC 12.2 + Intel MPI 2021.3.0 (`linux64GccDPInt32Opt`) | `-p tyhcnormal -n 16` | 非独占 16 核编译；环境加载 `$SG/software/scripts/env-dlb.sh` |
| **sgwz** | `/work/home/acpovf0xmc/users/xiaochenxiang/DSMC/dsmcFoamPar/v1706/dlb-new` | GCC 12.2 + Intel MPI 2021.3.0 (`linux64GccDPInt32Opt`) | `-p wzacnormal -n 16` | 非独占 16 核编译；**严禁在登录节点运行二进制**（登录节点 glibc 2.17 vs 计算节点 2.31）；脚本将验收放在 Slurm 计算节点内执行 |
| **bja9** | `/public4/home/a0s001239/users/xiao_chen_xiang/DSMC/dsmcFoamPar/v1706/dlb-new` | Intel (`icpc`) + `gcc/12.2` + `mpi/oneAPI/2022.1` (`linux64IccDPInt32Opt`) | `-p amd_test -N 1 -n 1 -c 16` | **必须指定 `-p amd_test`**（默认分区无权限）；使用 `parmetis-install-fix-20261127` |

> **互连与运行提醒**：`bja9` 的 `amd_256` 存在 `mlx4_0`（ConnectX-3）与 `mlx5_0`（Connect-IB）混用；运行 MPI 作业时勿硬编码 `UCX_NET_DEVICES=mlx4_0:1` 或 `FI_VERBS_IFACE=mlx4_0`。`sgty` 与 `sgwz` 分别为 4-rail 与 2-rail HDR，同样不要固定单卡 `mlx5_0`。

---

## 3. 已固化的关键防坑机制（为什么必须走此脚本）

1. **防本地越界依赖污染（`--delete-excluded` + 全深度清理）**
   - `src/lagrangian/dsmc/Make/files` 引用 `../../../applications/...`，本地 `wmake` 会在 `src/lagrangian/applications/` 下生成指向 `/home/superxcx/...` 的 `.dep` 和 `.o` 文件。
   - 若直接 `rsync` 或只加 `--exclude` 不加 `--delete-excluded`，远端会残留这些旧 `.dep`，编译时直接报错 `No rule to make target /home/superxcx/...`。
   - 脚本已固化：`rsync -a --delete --delete-excluded` 排除 `Make/linux64*`、`lnInclude`、`platforms`、`*.o`、`*.dep`，并在远端额外清理 `platforms/`、`src/lagrangian/applications/` 及全深度残留目录后确认残余数为 `0`。
2. **防结构体 ABI 错位（全量重编 8 个核心目标）**
   - 修改 `dsmcParcel.H` 等核心头文件后必须全量重编。脚本在清理后依次 `wmake`：`lagrangian/basic`、`decompose`、`reconstruct`、`molecularDynamics/general`、`lagrangian/dsmc`、`dsmcFoam+`、`dsmcInitialise+`、`reconstructPar`。
3. **计算节点闭环冒烟验收**
   - 作业末尾自动检查 `HYDLB-BUILD-OK`、`which dsmcFoam+` / `dsmcInitialise+`、`ldd` 缺库数为 `0`（`bja9` 额外核对 `parmetis-install-fix-20261127/lib/libparmetis.so`）、`dsmcFoam+ -help` 返回 `0`，并打印 4 项核心产物 SHA-256 与 `VERIFY_OK`。

---

## 4. 给 AI 团队模式（`Sol`）的直接调用指令模板

后续如需直接让 `gpt6.2sol low` 执行三平台同步与验证，可直接复述以下口令：

> 使用 `doc/scripts/sync-build-3clusters.sh` 将当前仓库同步并全量重编部署到 `sgty`、`sgwz`、`bja9`（可先 `--dry-run` 检查，再跑 `all all`），收集三台集群的 JobID、`HYDLB-BUILD-OK`、`VERIFY_OK` 及 4 项产物 SHA-256，gpt6.2sol low 执行。

---

## 5. 适用边界
- 本脚本默认仅同步 `src/` 与 `applications/`，且沿用各集群既有 `env-dlb.sh` / `env.sh` 与 `parmetis-install-fix-20261127`。若后续新版本在 `src/`、`applications/` 之外新增源码目录，或更改第三方库路径，需先同步更新 `doc/scripts/sync-build-3clusters.sh` 中对应配置。
