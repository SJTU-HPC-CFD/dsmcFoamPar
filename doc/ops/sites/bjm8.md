# 站点卡：bjm8

- **远端别名 / 路径**：`bjm8`（登录节点 `ln201` / `ln201.para.bscc`）
  - `$D`（`dlb-new` 生产）：`/publicfs01/fs1-m8/home/m8s000774/users/xiao_chen_xiang/611/dsmcFoamPar/v1706/dlb-new`
  - `base`（只读基线）：`/publicfs01/fs1-m8/home/m8s000774/users/xiao_chen_xiang/611/dsmcFoamPar/v1706/base/dsmcFoamPar-1706-dlb`
  - 底座 / ParMETIS：`/publicfs01/fs1-m8/home/m8s000774/users/xiao_chen_xiang/package/mbbq/OpenFOAM-v1706` · `/publicfs01/fs1-m8/home/m8s000774/users/xiao_chen_xiang/software/parmetis/parmetis-install`
- **硬件与队列**：分区 `amd_m8_768`（另 `amd_9755-m8`）；双路 EPYC 9654 = **192 物理核 / 2 NUMA（`0-95`, `96-191`）/ 24 CCX（8 核/CCX）/ 768 GiB**；`oneAPI/2022.1`（`linux64IccDPInt32Opt`）。
- **当前生效版本与产物锚点**：`dlb-new` **`V-1.13.5`**（回滚点 `deploy-v1135-20261210`，保留 `deploy-v1134-20261210`；6 件 SHA 见 `doc/worklog/v2506/report/mig-extcheck-fix/evidence/bjm8-sweep-r2-release.sha256` 及远端 `published.sha256`）；`base` 静态 4 件 SHA 见 `doc/worklog/v2506/report/bjm8-500w-r2-baseline/base-products.sha256`（详尽历史手册见未追踪参考 `doc/worklog/v2506/endpoint/20261210-bjm8-base-and-dlb-build-run-guide.md`）。

## 正式入口（按单一任务/身份拆行；历史性能详情见 `report/mig-extcheck-fix/`）

| 操作 / 身份 | 唯一正式入口（已验真流程与路径） | 适用范围与前置条件 | 最近验真 | 状态 |
| :--- | :--- | :--- | :--- | :--- |
| 环境加载（`dlb-new`） | 远端 `bjm8:$D/env.sh` | 仅 `dlb-new`；脚本加载前后须 `set +e`/`set -e` | Job `6482796` | `可用` |
| 环境加载（`base`） | 显式 `source .../OpenFOAM-v1706/etc/rebashrc` + 覆写 `WM_PROJECT_USER_DIR` | 仅只读 `base`（禁读 `base/.../doc/scripts/env.sh`） | Job `6471786` | `可用` |
| 隔离候选构建（`dlb-new`） | 按 `doc/worklog/v2506/plan/mig-extcheck-fix/20261210-mig-extcheck-fix.md` 在 `$D/frozen/cand-<tag>/` 隔离编译 | `-p amd_m8_768 -N 1 -n 16`（`WM_NCOMPPROCS=6`）；禁原地覆写 `$D`；遵循 `baseline.md` §1 同步与 6 件校验 | Job `6481179`（`V-1.13.5`） | `可用` |
| 生产 `$D` 原子发布（`dlb-new`） | 按同上 `plan` 原子发布协议落 `$D/frozen/deploy-<tag>/`（下次发版时抽至标准封装） | 候选过 6/6 校验；禁覆写旧 `deploy-*`；先 `rollback --self-test` + 查 `squeue` + `flock -x` `mv -fT` + 发布后 6/6 SHA & `-help` | `deploy-v1135-20261210` | `可用` |
| 求解运行（`dlb-new`） | 下方 `--exclusive` Slurm 模板（`source $D/env.sh`，无 `-parallel`） | 独立目录 `$D/case/ltz-paper/runs/<run-id>/`；`openmpThreads`/`OMP_NUM_THREADS`/`I_MPI_PIN_DOMAIN` 一致；启动校验二进制 SHA | Job `6482796`（5/5 PASS） | `可用` |
| 对照求解（`base`） | 只读 `base` 软件根 + 独立运行目录执行 `decomposePar -force` → `dsmcInitialise+ -parallel` → `dsmcFoam+ -parallel` | 纯 MPI（`OMP_NUM_THREADS=1`、`I_MPI_PIN_CELL=core`、`I_MPI_PIN_DOMAIN=core`）；`numberOfSubdomains == NRANKS`；无残留 `0/` | Job `6471786` | `可用` |

## OMP 配比与内存决策（不留核，须 `--exclusive`）
- **`50w / 500w`**：首选 **`omp8`**（每节点 `24r×8t`，1 CCX/rank）。
- **`5000w`（2 节点）**：优先短跑摸底 **`omp16`**（`12r×16t`）与 **`omp24`**（`8r×24t`）；2N 慎直接上 `omp8`（单节点副本逼近内存高风险区，4N+ 再用 `omp8`）；`omp48` 仅内存兜底；**禁用 `omp96`**。

## 最小调用示例（已实测）
```bash
# 1) 同步到隔离候选目录（先建目录，绝不原地覆写 $D）
D=/publicfs01/fs1-m8/home/m8s000774/users/xiao_chen_xiang/611/dsmcFoamPar/v1706/dlb-new
CAND="$D/frozen/cand-<tag>"
ssh bjm8 "mkdir -p $CAND/src $CAND/applications"
rsync -a --delete --delete-excluded --exclude='Make/linux64*' --exclude='lnInclude' --exclude='platforms' --exclude='*.o' --exclude='*.dep' src/ "bjm8:$CAND/src/"
rsync -a --delete --delete-excluded --exclude='Make/linux64*' --exclude='lnInclude' --exclude='platforms' --exclude='*.o' --exclude='*.dep' applications/ "bjm8:$CAND/applications/"
ssh bjm8 "rm -rf $CAND/src/lagrangian/applications"

# 2) dlb-new 计算节点求解核心段（--exclusive Slurm 作业内）
set +e; source "$D/env.sh"; set -e
export OMP_NUM_THREADS=${NTHREADS} OMP_DYNAMIC=false OMP_PROC_BIND=close OMP_PLACES=cores
export I_MPI_PIN=on I_MPI_PIN_DOMAIN=${NTHREADS} I_MPI_PIN_ORDER=compact I_MPI_COLL_EXTERNAL=0 I_MPI_DEBUG=4 NOMEMPROF=1
scontrol show hostnames "${SLURM_JOB_NODELIST}" > hostfile.txt
mpirun -n "${NRANKS}" -ppn "${PPN}" -hostfile hostfile.txt "${FOAM_USER_APPBIN}/dsmcFoam+" < /dev/null
```

## 本站专属坑点
- **短主机名**：`hostname -f` 返回 `ln201` → 校验脚本同时兼容 `ln201` 与 `ln201.para.bscc`。
- **Py3.6 与旧 `lscpu`**：计算节点禁 `subprocess(..., text=True)`（改 `universal_newlines=True`）；L3 拓扑读 `/sys/devices/system/cpu/cpu*/cache/index3/shared_cpu_list`。
- **`rebashrc` 遇 `set -e` 退出**：加载 `rebashrc` / `$D/env.sh` 须包 `set +e`/`set -e`；只读 `base/.../doc/scripts/env.sh` 含旧 WSL 路径禁跑。
- **发布/回滚守卫**：操作 `$D` 前查 `squeue`（遇无关作业核 `WorkDir` 并获确认再放行）、回滚前校验 `before.sha256`、重跑中断 tag 须幂等恢复。
- **`OMP_DISPLAY_AFFINITY` 的 `tid=0 team=1`**：`migrateParticlesBatched()` 串行分支会打印该行 → 绑核脚本允许与主核一致的 `tid=0 team=1`，同时严验完整 `team==NTHREADS`。
- **多臂作业防早退与内存采样**：逐臂落 `verify.exit` 跑完全部臂再汇总；逐臂采样 `memory.current`（非单调 `memory.peak`）；`while read` 调 `mpirun` 须用 fd `3<` 与 `< /dev/null`。
- **`5000w` DLB 阈值提醒**：`V-1.13.5` 解盲后 `500w` 稳态不平衡度约 `1.21–1.30`（Job `6482796`），`5000w` 单次 DLB 约 `55 s`（Job `6295073`）→ `5000w` 长跑前先短跑定平台阈值，勿盲沿 `1.15`。
