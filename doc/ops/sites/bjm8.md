# 站点卡：bjm8

- **远端别名 / 路径**：`bjm8`（登录节点 `ln201` / `ln201.para.bscc`）
  - `$D`（`dlb-new` 生产）：`/publicfs01/fs1-m8/home/m8s000774/users/xiao_chen_xiang/611/dsmcFoamPar/v1706/dlb-new`
  - `base`（只读基线）：`/publicfs01/fs1-m8/home/m8s000774/users/xiao_chen_xiang/611/dsmcFoamPar/v1706/base/dsmcFoamPar-1706-dlb`
  - 底座 / ParMETIS：`/publicfs01/fs1-m8/home/m8s000774/users/xiao_chen_xiang/package/mbbq/OpenFOAM-v1706` · `/publicfs01/fs1-m8/home/m8s000774/users/xiao_chen_xiang/software/parmetis/parmetis-install`
- **硬件与队列**：
  - `amd_m8_768`：双路 EPYC 9654 = **192 物理核 / 2 NUMA（`0-95`, `96-191`）/ 24 CCX（8 核/CCX）/ 768 GiB**；`oneAPI/2022.1`（`linux64IccDPInt32Opt`）。
  - `amd_9755-m83`（Job `6487577`/`6489954`/`6490034`/`6492211` 已验真）：双路 EPYC 9Y25 = **256 物理核 / 2 NUMA（`0-127`, `128-255`）/ 32 CCX（8 核/CCX）/ 755 或 1024 GiB**，`DefMemPerCPU=2700M`、`MaxMemPerCPU=2764M`、`mlx5_0`；`amd_m8_768` 产物可直接复用无需重编。
- **当前生效版本与身份映射**：`dlb-new` 论文归档版 **`V-2.0`** = 代码/部署版 **`V-1.14p4`** = 远端发布标签 `deploy-v114p4-20261213` = runner 资产 `bjm8-prod-v114p4` / 基线 `V-1.14p4-500w`（保留只读历史回滚点 `deploy-v114-20261212`、`deploy-v1135-20261210`、`deploy-v1134-20261210`；候选 `cand-v114p4s-20261212` 经 Job `6509600` 编译与 Job `6531935` 500w 8/8 验真后转正；6 件 SHA 见 `doc/ops/runner/baselines/v114p4-products.sha256` 及远端 `published.sha256`）；`base` 静态 4 件 SHA 见 `doc/worklog/v2506/report/bjm8-500w-r2-baseline/base-products.sha256`（历史手册为未追踪文件 `doc/worklog/v2506/endpoint/20261210-bjm8-base-and-dlb-build-run-guide.md`）。
- **登录节点只读预检许可**：允许在 `ln201` 执行 `squeue`/`sacct` 与 runner 配额查询 `/usr/lpp/mmfs/bin/mmlsquota -Y -u m8s000774 --block-size 1K publicfs01`（剩余配额 `< 50 GiB` 须中止提交）。

## 正式入口（按单一任务/身份拆行；历史性能详情见 `report/mig-extcheck-fix/`）

| 操作 / 身份 | 唯一正式入口（已验真流程与路径） | 适用范围与前置条件 | 最近验真 | 状态 |
| :--- | :--- | :--- | :--- | :--- |
| 环境加载（`dlb-new`） | 远端 `bjm8:$D/env.sh` | 仅 `dlb-new`；脚本加载前后须 `set +e`/`set -e` | Job `6482796` | `可用` |
| 环境加载（`base`） | 显式 `source .../OpenFOAM-v1706/etc/rebashrc` + 覆写 `WM_PROJECT_USER_DIR` | 仅只读 `base`（禁读 `base/.../doc/scripts/env.sh`） | Job `6471786` | `可用` |
| 隔离候选构建（`dlb-new`） | 按 `doc/worklog/v2506/plan/mig-extcheck-fix/20261210-mig-extcheck-fix.md` 在 `$D/frozen/cand-<tag>/` 隔离编译 | `-p amd_m8_768` 或 `-p amd_9755-m83`（`-N 1 -n 16`，`WM_NCOMPPROCS=6`）；禁原地覆写 `$D`；遵循 `baseline.md` §1 同步与 6 件校验 | Job `6509600`（`V-2.0`） | `可用` |
| 生产 `$D` 原子发布（`dlb-new`） | 按同上 `plan` 原子发布协议落 `$D/frozen/deploy-<tag>/`（须用户专项授权） | 候选过 6/6 校验；禁覆写旧 `deploy-*`；先 `rollback --self-test` + 查 `squeue` + `flock -x` `mv -fT` + 发布后 6/6 SHA & `-help` | `deploy-v114p4-20261213` | `可用` |
| 求解运行（`dlb-new`，`500w` Slurm 核心模板） | 前置门禁 + 下方 `--exclusive` Slurm 计算节点执行核心段（`source $D/env.sh`，无 `-parallel`） | 仅 `500w` 已验真（`50w`/`5000w` 另标 `待验证`）；须先拷模板至独立目录 `$D/case/ltz-paper/runs/<run-id>/` 并以 `doc/ops/runner/baselines/v114-500w-controlDict` 覆写旧 `controlDict` + 校 6 件 SHA + 校三处线程/核域一致；下方代码块仅为完成前置门禁后的执行核心段 | Job `6531935`（8/8 PASS） | `可用` |
| 求解运行（`dlb-new`，`500w` 声明式 runner） | `doc/ops/experiments/<run>.json` + `bash ~/.local/bin/askgpt --experiment <仓根> check\|bundle\|submit\|wait-and-collect` | 仅覆盖 `bjm8-dlb-v1.json` 已登记的 `500w` `active` baseline 与白名单 `active` 资产；真实提交须 `bundle --remote` 过远端预检与配额；`50w`/`5000w` 未登记禁套用；禁选 `historical` 资产 | `待核`（本地 `test_gates.py` + 远端 preflight 已过，待首单实跑过 `baseline.md` 正确性门禁转正） | `待验证` |
| 对照求解（`base`） | 只读 `base` 软件根 + 独立运行目录执行 `decomposePar -force` → `dsmcInitialise+ -parallel` → `dsmcFoam+ -parallel` | 纯 MPI（`OMP_NUM_THREADS=1`、`I_MPI_PIN_CELL=core`、`I_MPI_PIN_DOMAIN=core`）；`numberOfSubdomains == NRANKS`；无残留 `0/` | Job `6471786` | `可用` |

## OMP 配比与内存决策（不留核，须 `--exclusive`）
- **`amd_m8_768`（192 核/节点，NUMA 96 核）**：`50w / 500w` 首选 `omp8`（`24r×8t`，1 CCX/rank）；`5000w`（2N）优先摸底 `omp16`（`12r×16t`）与 `omp24`（`8r×24t`），`omp48` 仅兜底，禁用 `omp96`。
- **`amd_9755-m83`（256 核/节点，NUMA 128 核）**：须选整除 128 核的配比（禁沿用 `omp24`/`omp48`）——主力 `omp8`（`32r×8t`，1 CCX/rank）、内存折中 `omp16`（`16r×16t`）、大网格防 OOM `omp32`（`8r×32t`）/`omp64`（`4r×64t`）。
- **`V-2.0` 500w 选型结论（Job `6531935`）**：综合最优 `32x16`（速度并列最快且省约 32% 内存）、纯速度 `64x8`、省内存折中 `16x32`、极限防 OOM `8x64`；实测倍率、内存明细与完整开关见 [20261213 收口报告](../../worklog/v2506/report/opt-500w-v114/20261213-phase4-500w-closeout-report.md) 与 `doc/ops/runner/bjm8-dlb-v1.json`（`V-1.14p4-500w`）。

## 最小调用示例（已实测）
```bash
# 1) 同步到隔离候选目录（完整 rsync 排除参数统一遵循 doc/ops/baseline.md §1，绝不原地覆写 $D）
D=/publicfs01/fs1-m8/home/m8s000774/users/xiao_chen_xiang/611/dsmcFoamPar/v1706/dlb-new
CAND="$D/frozen/cand-<tag>"
ssh bjm8 "mkdir -p $CAND/src $CAND/applications" && <按 baseline.md §1 同步 src/ 与 applications/ 并清 $CAND/src/lagrangian/applications>

# 2) dlb-new 500w 声明式 runner 预检与打包（待首单实跑转正；真实提交须 bundle --remote 并在获批后加 --confirm-real-submit，--dry-run 保留纯离线验包）
bash ~/.local/bin/askgpt --experiment /home/superxcx/code/OpenFoam/OF-1706/hyStrath_dlb check doc/ops/experiments/<run>.json --remote
bash ~/.local/bin/askgpt --experiment /home/superxcx/code/OpenFoam/OF-1706/hyStrath_dlb bundle doc/ops/experiments/<run>.json --out <bundle_dir> --remote
bash ~/.local/bin/askgpt --experiment /home/superxcx/code/OpenFoam/OF-1706/hyStrath_dlb submit <bundle_dir> --dry-run

# 3) 500w 手工模板完成前置门禁（冻结底稿覆写旧 controlDict + 校 6 件 SHA + 校三处线程核域）后的计算节点执行核心段（--exclusive Slurm 作业内）
set +e; source "$D/env.sh"; set -e
export OMP_NUM_THREADS=${NTHREADS} OMP_DYNAMIC=false OMP_PROC_BIND=close OMP_PLACES=cores
export I_MPI_PIN=on I_MPI_PIN_DOMAIN=${NTHREADS} I_MPI_PIN_ORDER=compact I_MPI_COLL_EXTERNAL=0 I_MPI_DEBUG=4 NOMEMPROF=1
scontrol show hostnames "${SLURM_JOB_NODELIST}" > hostfile.txt
mpirun -n "${NRANKS}" -ppn "${PPN}" -hostfile hostfile.txt "${FOAM_USER_APPBIN}/dsmcFoam+" < /dev/null
```

## 本站专属坑点
- **短主机名**：`hostname -f` 返回 `ln201` → 校验脚本同时兼容 `ln201` 与 `ln201.para.bscc`。
- **Py3.6 与旧 `lscpu`**：计算节点禁 `subprocess(..., text=True)`（改 `universal_newlines=True`）及 `time.time_ns()`（改 `Decimal(str(time.time()))`，Job `6522614` 实踩）；L3 拓扑读 `/sys/devices/system/cpu/cpu*/cache/index3/shared_cpu_list`。
- **`rebashrc` 遇 `set -e` 退出**：加载 `rebashrc` / `$D/env.sh` 须包 `set +e`/`set -e`；只读 `base/.../doc/scripts/env.sh` 含旧 WSL 路径禁跑。
- **发布/回滚守卫**：操作 `$D` 前查 `squeue`（遇无关作业核 `WorkDir` 并获确认再放行）、回滚前校验 `before.sha256`、重跑中断 tag 须幂等恢复。
- **`OMP_DISPLAY_AFFINITY` 的 `tid=0 team=1`**：`migrateParticlesBatched()` 串行分支会打印该行 → 绑核脚本允许与主核一致的 `tid=0 team=1`，同时严验完整 `team==NTHREADS`。
- **Intel MPI 原生绑核与 NUMA 顺序**：`amd_9755-m83` 下须沿用 `I_MPI_PIN=on I_MPI_PIN_DOMAIN=${NTHREADS} I_MPI_PIN_ORDER=compact`，禁自写 `taskset -c` 叠加 `--cpus-per-task=1`（致 `EINVAL` 挂起，Job `6523193`）；次节点可能先映 NUMA 1 后 NUMA 0，绑核脚本须按每节点合法 CCX/NUMA 域双射校验（Job `6528477`/`6531935`）。
- **`500w` 原始模板缺 `V-1.14+` 键与配置注入分工**：`$D/case/ltz-paper/dlb-new/ocm-moss3d/500wcell-1.5yiparticle-scale/template/system/controlDict` 为旧版，直跑缺 `dsmcConstantNParticlesScalar` 等 41 项键致 `N2` 全回退（Job `6528477`）→ runner 在 `bundle` 阶段以 `doc/ops/runner/baselines/v114-500w-controlDict` 作固定底稿覆写 `system/controlDict`（按臂生成 `openmpThreads`/`endTime`/写盘控制与 `overrides`），而 `seedNumber` 则由 `bjm8_launcher.sh` 在 staging 阶段单独注入至 `constant/dsmcProperties`（两处分工独立、互不混淆）。
- **多臂作业防早退与内存采样**：逐臂落 `verify.exit` 跑完全部臂再汇总（**`verify.exit=0` 仅代表运行阶段退出码为 0，首单转正仍须逐项执行 `doc/ops/baseline.md` §2 正确性门禁**）；`bjm8` 为 **cgroup v1**（须同时保留 v1 `memory.usage_in_bytes` 与 v2 `memory.current` 双分支，勿用单调 `memory.peak`；离线自检须双路实测，每臂启算前未落首条有效样本须 fail-fast）；`while read` 调 `mpirun` 须用 fd `3<` 与 `< /dev/null`。
- **`5000w` DLB 阈值提醒**：`5000w` 长跑前先短跑实测平台不平衡度再定阈值，勿盲沿 `1.15`（历史数据见 `report/mig-extcheck-fix/` 与 Job `6295073`）。
- **`bjm8` 满核纯 MPI（`base`）防死锁与监控**：① `amd_9755-m83` 运行期禁并发 `srun --overlap` 监控，峰值内存改在 `mpirun` 正常退出后串行 `srun --mem=0` 读双节点 `cgroup`；② 满核纯 MPI 须设 `I_MPI_COLL_EXTERNAL=0 I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp` 规避 `mlx` 死锁（禁切 `verbs`、禁去 `I_MPI_COLL_EXTERNAL=0`；实证见 Job `6492095`/`6492211`/`6510693`）。
- **大页表多进程 `smaps_rollup` 采样降频**：大内存满核采样须把 5 s 无锁 `MemUsed`/作业级 `cgroup` 与重型 `smaps_rollup` 解耦，后者降频至 `≥30 s`（Job `6510693`）。
- **`dsmcFoam+` 进程名匹配**：`pgrep -x dsmcFoam+` 会把 `+` 当正则量词导致匹配为空 → 统一用 `ps -eo pid=,comm= | awk '$2=="dsmcFoam+"'`。
