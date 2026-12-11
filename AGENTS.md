# hyStrath_dlb 工作规范（AGENTS）

> 仅保留启动即生效的项目硬边界与唯一入口指针；通用协作、读仓克制与 `cogpt` 流程遵循全局配置。

## 1. 工作与写入边界
- 工作源码：`src/`、`applications/`（仓根 `/home/superxcx/code/OpenFoam/OF-1706/hyStrath_dlb`）。
- 只读目录（严禁修改或复制代码）：`/home/superxcx/code/DSMC/dsmcFoam++/hyStrath_xcx`、`../OpenFOAM-v1706`、远端 `base/dsmcFoamPar-1706-dlb`、`template/` 及历史回滚点 `frozen/deploy-*`。
- 本地 WSL 仅限编辑、静态检查、编译门禁与小算例回归；远端登录节点仅限同步、回滚自检、提交与回收，构建与求解一律在计算节点执行。

## 2. 项目特例硬约束（`cogpt` 启动回显源）
- 正式构建、发布与运行按站点卡唯一入口执行；严禁单次脚本重写环境/构建逻辑或跨站运行旧 WSL 脚本。
- 不同构建身份（`dlb-new`/`base`、候选 `cand-*`/生产 `$D`、不同平台）严格隔离；禁原地覆写线上 `$D` 试编，禁删改 `frozen/deploy-*`。
- 仅修改任务授权文件，保留 dirty worktree；**严禁自动执行 `git commit`、`git push` 或破坏性 git 操作**。
- `replicatedMesh` 严禁 `decomposePar` 或 `-parallel`；`controlDict` 的 `openmpThreads`、`OMP_NUM_THREADS` 与每 rank 绑核域宽度必须严格一致（兼容 `I_MPI_PIN_DOMAIN` 或显式核掩码）。
- 禁在配置中用已退役键（`collisionFastRng`/`moveFastRng` 等），禁默认开 `profileDetail true`，勿将 `replicatedMeshMigrateInterval` 误作 DLB 周期。
- 实验须用独立目录并保留有效日志/误跑现场，未过正确性门禁不出性能结论。

## 3. 唯一入口与归档
- **站点路由总表**：[doc/ops/sites/index.md](doc/ops/sites/index.md)（按站点 × 单一任务查阅；默认列标 `待指定` 时先问用户）。
- **跨站基准协议**：[doc/ops/baseline.md](doc/ops/baseline.md)（同步排除、依赖顺序、6 件校验、DSMC 配置与基准算例）。
- **跨站文字防呆**：[doc/ops/pitfalls.md](doc/ops/pitfalls.md)（报错特征 → 处置动作与入口）。
- **归档目录**：`doc/worklog/v2506/{plan,report}/`（轻文档与证据）、`worklog/log/`（gitignored 大日志；历史 `doc/worklog/v2506/detail_{omp,mpi,mix}/` 原址保留）。

## 4. 入口维护约定
- 脚本改动、工具链变更或产物升级须同次同步站点卡与 `sites/index.md`；新/改入口先标 `待验证`，过对应任务门禁并附 `run-id` 后改 `可用`（构建不连带放行运行）。
