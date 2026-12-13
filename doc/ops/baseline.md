# 跨站构建、正确性与计时基准

> 仅沉淀跨站共享的项目协议（单次实验容差、步数与预算留各自 `plan`，通用科研协作遵循当前会话已启用技能规范）。

## 1. 构建输入与 6 件交付契约
- **源码同步与越界清理**：仅同步 `src/`、`applications/`，必须用 `rsync -a --delete --delete-excluded --exclude='Make/linux64*' --exclude='lnInclude' --exclude='platforms' --exclude='*.o' --exclude='*.dep'`；远端同步后须清 `src/lagrangian/applications/`（防本地 `wmake` 残留 `/home/superxcx` 的 `.dep`/`.o`）。
- **严格编译依赖顺序**（共 8 目标；缺失前置库会报缺 `timeData.H`；改 `dsmcParcel.H`/`Cloud.C` 等头文件或 ABI 必须全量重编）：
  `src/lagrangian/basic` → `src/parallel/decompose/decompose` → `src/parallel/reconstruct/reconstruct` → `src/lagrangian/molecularDynamics/general` → `src/lagrangian/dsmc` → `applications/solvers/discreteMethods/dsmc/dsmcFoam+` → `applications/utilities/preProcessing/dsmc/dsmcInitialise+` → `applications/utilities/parallelProcessing/reconstructPar`。
- **6 件核心产物验收**：`platforms/<WM_OPTIONS>/bin/{dsmcFoam+,dsmcInitialise+,reconstructPar}` 与 `lib/{libdsmcFoam+.so,liblagrangian+.so,libreconstruct.so}`。须核验 `command -v` 路径、单独检查 `ldd` 退出码且无 `not found`、绝对路径 `-help` 返回 `0`、记录 6 件 `sha256sum`（仅改 `.C` 常只变 `libdsmcFoam+.so`，不可只查主程序哈希；本地主树需传 `build-dsmcFoam.sh --with-reconstruct` 覆盖全 6 件）。
- **外部依赖**：各站只读 `OpenFOAM-v1706` 底座与 `dlb-new` 专用 `ParMETIS`（路径见对应站点卡或 `doc/scripts/sync-build-3clusters.sh`）；共享预检 `doc/scripts/std/` 待建。
- **三站共享原地同步守卫（`bja9`/`sgty`/`sgwz`）**：`doc/scripts/sync-build-3clusters.sh` 原地覆写 `$D` 并删 `platforms/`，执行前须获用户授权；同步/提交前强查 `squeue`（不吞错，核实无关可 `--allow-active-jobs`）、完整快照至 `$D/frozen/before-<RUN_ID>/` 并校 6 件 SHA、独立 `submit` 禁绕过 `sync.receipt`、提交前落 `$STATE_DIR/<site>/job.receipt` 与 `latest.env`、计算节点加载环境包 `set +e` 并校 6/6 `ldd` + 绝对路径 `-help` + `VERIFY_OK`（`--dry-run` 仅为静态预演）。

## 2. DSMC 配置边界与核验口径
- **推荐默认配置**：`fastRng true;`、`profileSummary true;`、`profileDetail false;`、`replicatedMeshMigrateInterval 1;`、`replicatedMeshWriteMode processor;`；生产写盘工况参考 `writeControl runTime;`、`writeInterval 1.e-3;`；干净计时开启 `NOMEMPROF=1` 与 `replicatedMeshDLBSkipPostDiag true`。
- **网格拓扑边界**：本项目所有算例均为静态网格，不涉及动网格或运行期 AMR（部分历史算例目录保留的 `dynamicMeshDict` 仅作兼容占位且参数设置为完全不触发）。
- **正确性必检项**：
  - 通用：日志含 `Total Iterations`、`End main`、`stuck particles = 0`、0 `fatal/segfault/MPI abort/NaN`，启动二进制 SHA-256、绑核互斥及物理守恒量（粒子/能量/碰撞）在 `plan` 容差内；
  - `replicatedMesh`（`dlb-new`）：额外核实 `Replicated mesh: initialized with <NRANKS> MPI ranks`、`OpenMP max threads = <NTHREADS>` 及专项触发信号（如 `migration ext-check max [s]`、`DLB rebalances`、单 rank 计数对账）；
  - 标准 decomposed MPI（`base`）：核实 `numberOfSubdomains == NRANKS`、`OMP_NUM_THREADS=1` 且以 `-parallel` 完赛。
- **DSMC 必录性能项**：
  - 通用项：外部 `real/user/sys`、主计时窗口（1000 步基准录 `clock 10→990`，短算例/500 步按 `plan` 录实际稳态窗如 `10→490`）、逐臂节点峰值内存；
  - `replicatedMesh`/DLB 专项（标准纯 MPI `base` 填 `N/A`）：`total loop`、`full evolve`、`move`、`build_occupancy`、`coll`、`post`、`comm total`、`migration wall/ext-check/pack`、`other_residual`、DLB 次数与 `loadImbalance`、`particles per rank`、`rank wall max/min`。

## 3. 固定基准算例身份（只读）

| 基准名 | 路径 / 锚点 | 用途 | 备注 |
| :--- | :--- | :--- | :--- |
| 本地验证集 `zb-cylinder-react-validate` | `run/hyStrath/dsmcFoam+/xcx_test/zb-cylinder-react-validate` | 本地回归与分支覆盖 | 仅本机未追踪目录，非 Git 托管（`.gitignore` 排除 `run/`）；含 `omp8`/`mpi2omp4`/`mpi4omp2`/`mpi8`/`mpi8origin`（标准 decomposed MPI 对照） |
| 历史基准 `ourmesh` / `ourmeshbkp` | `run/hyStrath/dsmcFoam+/xcx_test/pal-phd-3.3.1-cylinder-react/timecompare/{ourmesh,ourmeshbkp}` | 历史对照锚点 | 仅本机未追踪目录，非 Git 托管；只读保留 |
| `bjm8` `ocm-moss3d` 模板族 | `bjm8:$D/case/ltz-paper/{base,dlb-new}/ocm-moss3d/{50wcell-1500wparticle-scale,500wcell-1.5yiparticle-scale,5000wcell-15yiparticle-scale}/template/` | `bjm8` 唯一正式大规模基准模板 | 只读模板（2026-12-13 `ls -ld` 6/6 实测存在）；运行时拷至 `runs/<run-id>/`，runner `bjm8-dlb-v1.json` 严格对齐此路径 |
| `bjm8` `500w` `r2` 冻结 `base` | `doc/worklog/v2506/report/bjm8-500w-r2-baseline/summary.csv` | `500w` 2N 384 核物理与速度锚点 | Git 托管只读归档（源自 `500wcell-1.5yiparticle-scale`）；`clock 10→990 = 3339 s`、`197,202,329` 粒子、`E = 8223.84749`、`coll = 5,764,042` |
| `sgty` `ocm-moss3d` 模板族 | `sgty:$D/case/ltz-paper/{base,dlb-new}/ocm-moss3d/{50wcell-1500wparticle-scale,500wcell-1.5yiparticle-scale,5000wcell-15yiparticle-scale}/` | `sgty` 论文对照模板 | `50w` 已实跑验真（`V-1.13.3` Job `11179153`/`11179549`/`11204460`） |
