# hyStrath_dlb 工作规范（AGENTS）

> 本文件规定项目硬约束与正式入口。协作遵循当前会话指令与用户显式启用的技能，按任务需要查阅仓库。

## 1. 工作与写入边界
- 工作源码：`src/`、`applications/`（仓根 `/home/superxcx/code/OpenFoam/OF-1706/hyStrath_dlb`）。
- `/home/superxcx/code/DSMC/dsmcFoam++/hyStrath_xcx`、`../OpenFOAM-v1706`、远端 `base/dsmcFoamPar-1706-dlb` 及历史回滚点 `frozen/deploy-*` 只读，严禁修改或复制代码。
- 基准与 `template/` 原件只读。仅可按基准协议或站点卡将明确指定的算例输入和配套运行脚本复制到独立运行目录，禁止复制其他代码。
- 本地 WSL 仅限编辑、静态检查、编译门禁与小算例回归。远端登录节点仅限同步、回滚自检、提交、回收及站点卡明确允许的队列、配额与作业状态查询。远端构建与求解一律在计算节点执行。

## 2. 项目硬约束
- 正式构建、发布与运行按站点卡唯一入口执行；严禁单次脚本重写环境/构建逻辑或跨站运行旧 WSL 脚本。
- 不同构建身份（`dlb-new`/`base`、候选 `cand-*`/生产 `$D`、不同平台）严格隔离；禁原地覆写线上 `$D` 试编，禁删改 `frozen/deploy-*`。
- 涉及生产 `$D` 的正式原地同步、清理或覆盖须获用户专项授权，并满足站点卡规定的作业检查、快照与回滚条件。
- 仅修改任务授权文件，保留 dirty worktree；**严禁自动执行 `git commit`、`git push` 或破坏性 git 操作**。
- `replicatedMesh` 严禁 `decomposePar` 或 `-parallel`；`controlDict` 的 `openmpThreads`、`OMP_NUM_THREADS` 与每 rank 绑核域宽度必须严格一致（兼容 `I_MPI_PIN_DOMAIN` 或显式核掩码）。
- 禁在配置中用已退役键（`collisionFastRng`/`moveFastRng` 等），禁默认开 `profileDetail true`，勿将 `replicatedMeshMigrateInterval` 误作 DLB 周期。
- 实验须用独立目录并保留有效日志/误跑现场，未过正确性门禁不出性能结论。

## 3. 唯一入口与归档
- **站点路由总表**：[doc/ops/sites/index.md](doc/ops/sites/index.md)。用户指定站点仅限定查询范围。未指定时按任务和构建身份选择唯一可用的默认入口，缺失或冲突时说明缺口并询问用户。
- 正式执行仅用 `可用` 入口。`待验证` 仅用于获授权的验证，`暂停` 与 `历史` 不得用于正式执行。
- **声明式运行器与资产表**：[doc/ops/runner/assets.json](doc/ops/runner/assets.json)、[doc/ops/runner/bjm8-dlb-v1.json](doc/ops/runner/bjm8-dlb-v1.json)（当前仅覆盖 `bjm8` `500w`）。分层职责：站点卡定授权与四态、资产表定 `active/historical/prototype` 身份、profile 锁平台与基准契约、`doc/ops/experiments/<run>.json` 填单次参数与预算；资产 `active` 不替代站点入口 `可用`，任一层冲突、越界或无授权即停，禁私自回退历史脚本。
- **跨站基准协议**：[doc/ops/baseline.md](doc/ops/baseline.md)（同步排除、依赖顺序、6 件校验、DSMC 配置与基准算例）。
- **跨站文字防呆**：[doc/ops/pitfalls.md](doc/ops/pitfalls.md)（报错特征 → 处置动作与入口）。
- **归档目录**：`doc/worklog/v2506/{plan,report}/`（轻文档与证据）、`worklog/log/`（gitignored 大日志；历史 `doc/worklog/v2506/detail_{omp,mpi,mix}/` 原址保留）。
- 接续时先查对应计划、报告与作业记录，核对版本、工作区及在途作业。提交状态不明时先查原作业，禁止盲目重提。

## 4. 入口维护约定
- 脚本改动影响正式入口、构建契约或用法时，以及工具链变更或产物升级时，须同次更新站点卡并核对 `sites/index.md`，同步修正受影响的路由、状态、默认项与备注。
- 新增或变更的入口先标 `待验证`，通过对应任务门禁并附 `run-id` 后改为 `可用`。构建、发布与运行分别验真。
