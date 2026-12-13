# `hyStrath_dlb` (`dsmcFoam+`) `V-2.0` 并行优化工程交付报告（生产基线、开关手册与实验运维接续）

- **交付日期**：2026-12-13
- **配套总结报告**：[20261213-parallel-optimization-summary-report.md](./20261213-parallel-optimization-summary-report.md)
- **当前总状态**：
  - **主仓库与远端同步**：分支 `v1706-dlb` 已提交并推送至 `origin/v1706-dlb`（`V-2.0` 归档提交 `cf5952b2`，最新规范与 runner 加固提交 **`6c25f8d2`**）；本地主树 8 目标重编（6/6 `ldd`、3/3 `-help`）`VERIFY_OK`；声明式 runner 20/20 单测与远端只读 `PREFLIGHT PASSED`。
  - **线上生产 `$D`（`bjm8`）**：已于 2026-12-13 经回滚自检（`ROLLBACK_SELFTEST_OK`）+ `squeue` 空队列核查 + `flock -x` 原子发布升级至 **`deploy-v114p4-20261213`**（论文归档版 `V-2.0` / 代码版 `V-1.14p4`，`state=published`），20/20 `after.sha256`、6/6 `published.sha256`、`ldd`（零缺失、零候选泄露）与 3/3 `-help` 全绿，保留旧版 `deploy-v114-20261212` 等全部只读回滚点。
  - **在途作业与决策卡**：无挂起后台任务、无未决决策卡；`bjm8` 实操前仍须按站点卡在线复核 `squeue` 与配额。

---

## 1. 仓库状态、提交链与工作区边界

### 1.1 关键提交链（`v1706-dlb`）

| 提交哈希 | 版本 / 主题 | 核心内容 |
| :--- | :--- | :--- |
| **`6c25f8d2`**（`HEAD`） | `ops(runner)` 加固与 `V-2.0` 文档对齐 | 真实 `submit` 强检远端预检与配额、`gates.py` 强检 `active` 基线与白名单（`test_gates.py` 20/20）；对齐 `V-2.0`/`V-1.14p4` 映射与 `bjm8` 实测真实 500w 模板路径 |
| **`cf5952b2`** | **`V-2.0` 论文归档发布** | 合入 Phase 4 12 个业务源码文件、归档 500w 四档终验报告（Job `6531935`）与轻证据包、落盘声明式运行器 `doc/ops/{runner,experiments}/` |
| `bca0e923` | `V-1.14` | 合入 Phase 1–3B（`integralScale`/`backOff`、迁移/occupancy 瘦身、`dsmcDiffuseWallPatch` 去全局壁面锁） |
| `a606c70e` | `docs/ops` 重构 | 重建薄根 `AGENTS.md` 与 `doc/ops/` 站点路由，加固本地/三集群构建脚本 |
| `683798b6` / `1c62ed1d` | `V-1.13.5` / `V-1.13.4` | 修复 `needsExtendedTransfer` 计时归因、OMP 切片耗尽与 flat 接收校验 |

### 1.2 工作区隔离与未追踪文件提醒

- **主树已追踪文件**：完全干净（0 未提交修改）。
- **隔离开发树**：`.worktrees/opt-500w-v114`（detached `HEAD` @ `a606c70e`）仍保留原址未删，其 12 文件源码补丁与 `cf5952b2` 主树改动逐字节一致（SHA-256 `05472c8e9854803ea99858794cafd1b3482b11a2994b8e71f1457273998a402a`）；清理 worktree 须用户单独授权。
- **未追踪文件提醒（严禁 `git add -A`）**：仓根存在 3 个零字节误建文件（`0`、`1`、`=`）与个人便签 `todo.md`；`doc/worklog/v2506/` 下另有 22 个历史专题轻文档（`bjm8-5000w-base-mem`、`bjm8-base-parinit`、`sgty-ltz-paper`、`t3-cellcost`）、未追踪历史手册 `doc/worklog/v2506/endpoint/20261210-bjm8-base-and-dlb-build-run-guide.md` 与结案前交接 `doc/worklog/v2506/report/opt-500w-v114/handoff/current.md`；本批新增的两份 `endpoint` 报告当前亦待你按显式清单决定是否提交。
- **大日志归档位置**：完整 Slurm 原始归档位于被 `.gitignore` 忽略的 `worklog/log/opt-500w-v114/`（其中终验 Job `6531935` 位于 `worklog/log/opt-500w-v114/phase4-closeout-bjm8-04/collected/archive/`）；Git 内轻证据包位于 `doc/worklog/v2506/report/opt-500w-v114/evidence/`。

---

## 2. 权威生产基线、精确哈希清单与一键回滚

### 2.1 固定路径与只读红线

| 角色 | 绝对路径 | 权限与约束 |
| :--- | :--- | :--- |
| 本地主开发仓库 | `/home/superxcx/code/OpenFoam/OF-1706/hyStrath_dlb` | 工作源码仅限 `src/`、`applications/`；`v1706-dlb` @ `6c25f8d2` |
| 远端生产 `$D`（`bjm8`） | `/publicfs01/fs1-m8/home/m8s000774/users/xiao_chen_xiang/611/dsmcFoamPar/v1706/dlb-new` | **未经专项授权禁覆写/清理**；当前生效 `deploy-v114p4-20261213` |
| `bjm8` 隔离候选冻结目录 | `$D/frozen/cand-v114p4s-20261212` | Job `6509600` 编译、`6531935` 验真源，只读保留 |
| `bjm8` 唯一正式大规模模板族（6/6 实测存在） | `$D/case/ltz-paper/{base,dlb-new}/ocm-moss3d/{50wcell-1500wparticle-scale,500wcell-1.5yiparticle-scale,5000wcell-15yiparticle-scale}/template` | **永久只读**；运行时拷贝至 `$D/case/ltz-paper/runs/<run-id>/` |
| `bjm8` 只读 `base` 基线 | `/publicfs01/fs1-m8/home/m8s000774/users/xiao_chen_xiang/611/dsmcFoamPar/v1706/base/dsmcFoamPar-1706-dlb` | **永久只读**；严禁执行其内部旧 `doc/scripts/env.sh` |
| 本地参考仓 / OpenFOAM 底座 | `/home/superxcx/code/DSMC/dsmcFoam++/hyStrath_xcx` · `../OpenFOAM-v1706` | **永久只读，严禁修改或复制源码** |

### 2.2 生产与本地 6 件二进制精确 SHA-256（`platforms/linux64IccDPInt32Opt/`）

| 产物 | `bjm8` 生产 `$D`（`deploy-v114p4-20261213` / `v114p4-products.sha256`） | 本地 WSL 主树编译（`6c25f8d2`） |
| :--- | :--- | :--- |
| `bin/dsmcFoam+` | `8af5898b22c5a3290de4f091a339f4988adfcef15eafd8bf5937b5651d72ec8c` | `5576851077972e84da4b10e4a529d7a1c13a714239ffbb9ea1ecccdb29275c89` |
| `bin/dsmcInitialise+` | `f9b7e4f94eab150ea89b16e7b01b6d30aaa76b507cf5ba8eeb91b84d338740ff` | `c146de431aece69c0ba28092d6d7347f3cb09189161ee3f848a5ad32c392b4c2` |
| `bin/reconstructPar` | `295b72e8ce1e95c10a208b24a00dfc2af5fdca203148b563e305e2b229b063a2` | `6a096e197b836135eb6f1fdd003c8a59e0075670146df12dfa300eafe3b4d23f` |
| `lib/libdsmcFoam+.so` | `0d8c8580c1b5f5c9568140fa906dd738e7a48c9e411d9d5b7a8d650bf2a0a085` | `e93c2e0211cd7419c4d2b2d57f3c6d07b8735d7002deb180335f1b4902690ef9` |
| `lib/liblagrangian+.so` | `bb0822639ed165b68f895ef1d1eb6842a33da7c31162cddc733217a6b2b66676` | `c93692a90df3d86ebba9703a4368f575d71613ac58752d468159f0c1d48228a4` |
| `lib/libreconstruct.so` | `ed95932031d3aef6560727aab7a4d90a15c0a15f4c68e1394b51270f125cc97d` | `a040ae27809e87a81a93133dc20515ad1b708ac9e87a5618f84591eff01dcf3b` |

- **Phase 4 累计 12 个已发布源码精确 SHA-256（与 `bjm8` `deploy-v114p4-20261213/after.sha256` 及 `HEAD 6c25f8d2` 逐字节一致）**：
  - `applications/solvers/discreteMethods/dsmc/dsmcFoam+/dsmcFoam+.C`：`701de206a079767c37a4c277c4769084c97b71317f0b8b176a4a80353032b844`
  - `src/lagrangian/basic/particle/particle.H`：`d53c7728b21798baf235e149ccc84a6f15ebf33c9bf05a69cd5072ce31ba9bff`
  - `src/lagrangian/dsmc/boundaries/derived/generalBoundaries/dsmcFreeStreamInflowPatch/dsmcFreeStreamInflowPatch.C`：`2ed447a01915e296e9d7ca0810fcdc4b724e2e3a41f8acae2e8fb65b92040d33`
  - `src/lagrangian/dsmc/boundaries/derived/generalBoundaries/dsmcFreeStreamInflowPatch/dsmcFreeStreamInflowPatch.H`：`e8f7ae083276b8f911cb4b4f8ae88c4639139516b78ec3c7e0e22e9c20a13f77`
  - `src/lagrangian/dsmc/clouds/dsmcCloud.C`：`27475344971914cf56ef2068a850950f028142f4a289716eb01192ca3c38db48`
  - `src/lagrangian/dsmc/clouds/dsmcCloud.H`：`038fe6ced3756c64061cf17a36f1b2ea16cc013bdc1cf09f2a7a2ae37c02b0a1`
  - `src/lagrangian/dsmc/macroscopicProperties/derived/combined/dsmcVolFields/dsmcVolFields.C`：`7a8fa3dfea269c44ff7ba719dc4b0cf080a55acf43f191009bd4d797a3dd39b3`
  - `src/lagrangian/dsmc/macroscopicProperties/derived/combined/dsmcVolFields/dsmcVolFields.H`：`44aae1fd4137986806cd40cdf7a219506fd56ea09bcc49a993523b9f13761fb9`
  - `src/lagrangian/dsmc/parcels/dsmcParcel.C`：`60c4aa5e35761b8b5d8b5f7fcc594b12219fb410c86be5432b84f6d5d82d080d`
  - `src/lagrangian/dsmc/parcels/dsmcParcel.H`：`9f4008d483f99b8a1993220fc273d8aeafb25f50430931cc7c7521758bbadb56`
  - `src/lagrangian/dsmc/replicatedMesh/dsmcReplicatedMesh.C`：`e00be5274f9bab1922b133818319dd14e3bca911f8c084bb7eea864eaa8d3d46`
  - `src/lagrangian/dsmc/replicatedMesh/dsmcReplicatedMesh.H`：`8ad9d7ab31d1851f090518f47dae82444f2e616d44570a87b7c5523636606a8e`

### 2.3 一键回滚与成功生产基线链

如线上发现异常需要回退至 `V-1.14`（`deploy-v114-20261212`），须先获用户明确授权，在 `bjm8` 登录节点 `ln201` 确认无相关在途作业后执行（**严禁删改任何 `$D/frozen/deploy-*`**）：
```bash
D=/publicfs01/fs1-m8/home/m8s000774/users/xiao_chen_xiang/611/dsmcFoamPar/v1706/dlb-new
# 1) 回滚自检（只读预演，不触碰生产 $D）
bash "$D/frozen/deploy-v114p4-20261213/scripts/rollback-deploy.sh" --self-test
# 2) 获用户批准后执行原子回滚（自动校验 before.sha256 / after.sha256 并持 flock）
bash "$D/frozen/deploy-v114p4-20261213/scripts/rollback-deploy.sh"
```

**生产基线链（倒序）**：
1. **`deploy-v114p4-20261213`（当前生效 `V-2.0` / `V-1.14p4`，Job `6531935` 四档 8/8 PASS）**
2. `deploy-v114-20261212`（`V-1.14`：Phase 1–3B，Job `6494218`）
3. `deploy-v1135-20261210`（`V-1.13.5`：`needsExtendedTransfer` 计时归因修复）
4. `deploy-v1134-20261210`（`V-1.13.4`：OMP 切片耗尽与 flat 接收修复）
5. `deploy-cleanup-20261209`（`V-1.13.3`：89 项退役开关清理）
6. `deploy-tpds-dlb-20261208-r2-sngFJX`（`V-1.13.2`：双账本成本与 `AcceptCheck` 默认关闭）

---

## 3. `V-2.0` 并行开关手册与推荐配置

### 3.1 Phase 1–4 关键并行开关清单（相对 `V-1.13.5`）

| 开关名 | 阶段 | 冻结底稿值（`v114-500w-controlDict`） | `V-2.0` 推荐生产值 | 作用说明 |
| :--- | :--- | :--- | :--- | :--- |
| `replicatedMeshDLBWorkFeedbackMode` | Phase 1 | `integralScale` | **`integralScale`** | 乘性积分缩放总权重，破密集区加法截断静差 |
| `replicatedMeshDLBBackOffCriterion` | Phase 1 | `imbalance` | **`imbalance`** | 按不平衡度降幅触发防空转退避（配套 `replicatedMeshDLBBackOff true`） |
| `replicatedMeshMigTakeNoShrink` | Phase 2 | `true` | **`true`** | 迁移接管有序表不缩容，省重复重分配 |
| `reactionOccupancySkipStableDerived` | Phase 2 | `true` | **`true`** | 稳态派生表跳过冗余重算 |
| `replicatedMeshMigLocalClassifyCounts` | Phase 2 | `true` | **`true`** | 本地分类计数减同步拷贝 |
| `dsmcOccupancyReuseCountCursor` | Phase 2 | `true` | **`true`** | 复用 occupancy 填充游标 |
| `replicatedMeshMigIndexedReceive` | Phase 2 | `true` | **`true`** | 索引化接收块加速解包 |
| `openmpMoveSchedule` / `openmpMoveChunk` | Phase 3A | `guided` / `64` | **`guided` / `64`** | 消除 `move` 高线程静态块壁面车队效应 |
| `openmpMoveLockFreeDiffuseWall` | Phase 3B | `true` | **`true`** | `dsmcDiffuseWallPatch` 256 路条带锁 + 私有壁面 RNG + 步末发布 |
| `openmpParallelInflow` / `openmpInflowBatchCommit` | Phase 4 | `true` / `true` | **`true` / `true`** | 自由流入口多线程生成与按序批量提交 |
| `openmpDirectSamplingBalance` | Phase 4 | `true` | **`true`** | 直通场采样按累计粒子偏移切分活跃单元 |
| `replicatedMeshLazyParticleCounts`（`N1`） | Phase 4 W1 | `false` | **`true`** | 懒更新粒子计数，消除常规步 `countWait` 同步屏障 |
| `openmpInflowFluxCache`（`N2`） | Phase 4 W1 | `false` | **`true`** | 缓存入口通量计算（需配套 `dsmcConstantNParticlesScalar true`） |
| `openmpBoundaryAccumFaceBlocks`（`N3`） | Phase 4 W1 | `false` | **`true`** | 边界累计分块并行归约 |
| `openmpOccupancyParallelScan`（`N4`） | Phase 4 W1 | `false` | **`true`** | occupancy 扫描并行化 |
| `replicatedMeshMigBatchUnpackId`（`N5`） | Phase 4 W1 | `false` | **`true`** | 迁移批量解包 ID 化 |
| `replicatedMeshDLBDeleteBeforeUnpack`（`M1`） | Phase 4 W2 | `false` | **`true`** | 换主解包前先删出界粒子，削平双份瞬态内存峰 |
| `replicatedMeshDLBReleaseSendBeforeUnpack`（`M2`） | Phase 4 W2 | `false` | **`true`** | 换主解包前先释放发送缓冲，压降峰值内存 |
| `openmpDirectSamplingOwnedCache`（`F2`） | Phase 4 W2 | `false` | **`true`** | 直通采样 owned 单元缓存 |
| `openmpDirectSamplingCellWeight`（`F1`） | Phase 4 W2 | `0` | **`24`** | 直通采样按单元权重均衡线程尾差 |
| `reactionOccupancyTiledShift` / `openmpMoveLockFreeDeletion` / `replicatedMeshInitialBoundaryCost` / `replicatedMeshDLBBoundaryCost` / `replicatedMeshMigAdaptiveUnpack` / `replicatedMeshMigOverlapCounts` / `openmpInflowBulkAllocate` / `replicatedMeshMigOverlapExtCheck` | 各阶段实验项 | `false` | **保持 `false`** | 实测负收益、超内存或已被 `N1–N5` 覆盖 |
| `profileDetail` / `profileMoveBreakdown` / `profileParallelPhases` / `profilePhase4NextDiag` | 诊断项 | `false` | **干净计时保持 `false`** | 仅定点排障时单开，严禁混入正式计时 |

### 3.2 `V-2.0` 500w 推荐增量覆盖片段

> **重要**：`bjm8` 原始 500w 模板 `system/controlDict` 为旧版（缺 41 项 `V-1.14+` 键，直跑会致 `N2` 全回退）。正式实验必须以冻结底稿 `doc/ops/runner/baselines/v114-500w-controlDict`（SHA-256 `3e8cf728...`）为基础，按目标档位设定 `openmpThreads`（`8`/`16`/`32`/`64`）、步数（`endTime`）与写盘控制，并在 `overrides` 中启用以下 9 项 `V-2.0` 键（`seedNumber` 由 launcher 单独注入至 `constant/dsmcProperties`，不写入 `controlDict`）：

```json
"overrides": {
  "replicatedMeshLazyParticleCounts": "true",
  "openmpInflowFluxCache": "true",
  "openmpBoundaryAccumFaceBlocks": "true",
  "openmpOccupancyParallelScan": "true",
  "replicatedMeshMigBatchUnpackId": "true",
  "replicatedMeshDLBDeleteBeforeUnpack": "true",
  "replicatedMeshDLBReleaseSendBeforeUnpack": "true",
  "openmpDirectSamplingOwnedCache": "true",
  "openmpDirectSamplingCellWeight": "24"
}
```

---

## 4. 声明式实验运行器操作手册（`doc/ops/runner/`）

1. **分层治理契约**：
   `AGENTS.md` → `doc/ops/sites/index.md`（路由与四态）→ `doc/ops/sites/bjm8.md`（授权与验真范围）→ `doc/ops/runner/assets.json`（资产 `active/historical/prototype` 身份）→ `doc/ops/runner/bjm8-dlb-v1.json`（平台配额、模板路径、基线与 6 件 SHA 锁）→ `doc/ops/experiments/<run>.json`（单次实验参数与预算）。任一层冲突、越界或无授权即停，严禁回退历史一次性脚本。
2. **标准执行流程（零手写脚本，当前状态 `待验证`，待首单实跑转正）**：
   ```bash
   REPO=/home/superxcx/code/OpenFoam/OF-1706/hyStrath_dlb
   # 1) 远端只读预检（验证 Py3.6.8、真实 mmlsquota >= 50 GiB、6/6 二进制 SHA、基线白名单与模板存在性）
   bash ~/.local/bin/askgpt --experiment "$REPO" check doc/ops/experiments/<run>.json --remote
   # 2) 封签打包（必须带 --remote 将远端预检与配额回执锁入 SHA-256 封签，供真实提交强校验）
   bash ~/.local/bin/askgpt --experiment "$REPO" bundle doc/ops/experiments/<run>.json --out <bundle_dir> --remote
   # 3) 离线干跑验证（0 机时）
   bash ~/.local/bin/askgpt --experiment "$REPO" submit <bundle_dir> --dry-run
   # 4) 获用户显式计费批准后真实提交 + 看门狗等待回收
   bash ~/.local/bin/askgpt --experiment "$REPO" submit <bundle_dir> --confirm-real-submit
   bash ~/.local/bin/askgpt --experiment "$REPO" wait-and-collect <bundle_dir>
   ```
3. **内置 20 条硬门禁（`python3 doc/ops/runner/test_gates.py` 20/20 PASS）**：
   涵盖严格 schema 白名单、Python 3.6.8 AST 兼容检查、禁止 `taskset`/`I_MPI_PIN=off`/`pgrep -x dsmcFoam+`、禁止历史资产/历史基线与非白名单二进制配对、41 键语义 diff 防旧模板漏键、`mmlsquota -Y --block-size 1K` 表头感知解析、真实 `submit` 强校验已封签 `remote_probe.probed == true && quota_ok == true`、并发/重提锁与产物/清单防篡改。
4. **首单转正条件**：`bjm8_launcher.sh` 输出的 `verify.exit=0` 仅代表求解进程退出码为 0；首单实跑回收后，须按 `doc/ops/baseline.md` §2 逐项通过物理守恒、绑核双射、双节点内存与开关命中检查，方可在 `bjm8.md` 与 `index.md` 将声明式 runner 入口改为 `可用`。

---

## 5. 站点运维红线与实踩避坑速查

- **`bjm8` Python 3.6.8 环境**：计算与登录节点禁 `time.time_ns()`（改 `Decimal(str(time.time()))`）与 `subprocess(..., text=True)`（改 `universal_newlines=True`）。
- **Intel MPI 原生绑核与 NUMA 顺序**：`amd_9755-m83` 须沿用 `I_MPI_PIN=on I_MPI_PIN_DOMAIN=${NTHREADS} I_MPI_PIN_ORDER=compact`，禁叠加自写 `taskset -c` + `--cpus-per-task=1`（据 `-02` 交接记录致 `EINVAL` 挂起，原始调度与报错回执待复核）；次节点可能先映 NUMA 1 后 NUMA 0，校验须按每节点合法 CCX/NUMA 域双射核验。
- **双节点 cgroup v1 内存采样**：`bjm8` 为 cgroup v1，须同时保留 `memory.usage_in_bytes` 与 `memory.current` 双分支，勿用单调 `memory.peak`；启算前未落首条有效样本必须 fail-fast。
- **满核纯 MPI `base` 防死锁与监控**：`amd_9755-m83` 运行期禁并发 `srun --overlap` 监控（改求解后串行 `srun --mem=0` 读 cgroup）；满核纯 MPI 须设 `I_MPI_COLL_EXTERNAL=0 I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp` 规避 `mlx` 死锁；大页表多进程 `smaps_rollup` 须与 5 s 无锁监控解耦并降频至 `≥30 s`。
- **多集群同步状态**：仅 `bjm8:$D` 已发布 `V-2.0`（`deploy-v114p4-20261213`）；`bja9`（`V-1.13.4`）、`sgty`（`V-1.13.3`）、`sgwz` 仍停留在旧版且加固版 `doc/scripts/sync-build-3clusters.sh` 为 `待验证`，同步前须获专项授权并遵循 `doc/ops/baseline.md` §1 三站共享守卫。

---

## 6. 下一阶段接续行动清单

1. **500w 声明式 runner 首单转正与论文正式多重复实验**：先获用户授权使用声明式 runner（`doc/ops/experiments/<run>.json` + `V-1.14p4-500w` + `bjm8-prod-v114p4` + 上述 9 项 `V-2.0` `overrides`）完成 1 次首单验证，逐项通过 `doc/ops/baseline.md` §2 正确性门禁并在 `bjm8.md` / `index.md` 将 runner 入口由 `待验证` 转正为 `可用` 后，再通过该 runner 批量开展正式多重复实验（优先以 `32×16` 为综合主力，覆盖 `64×8`/`16×32`/`8×64` × ≥3 次重复与独立种子；转正前如需立即开跑，须走当前已标 `可用` 的 500w Slurm 核心模板及其前置门禁流程）。
2. **5000w 短程容量与稳定性摸底（收尾前建议 1 次）**：先在 `bjm8-dlb-v1.json` 补齐 `5000w` baseline（对齐实测路径 `$D/case/ltz-paper/dlb-new/ocm-moss3d/5000wcell-15yiparticle-scale/template`），新增入口仍须标 `待验证`、获专项授权并先完成短程实跑验真后再转正；优先低 rank 布局（如 `8×64` 或 `16×32`）覆盖初始化、实际换主与写盘，同步核查磁盘配额余量：
   - 若内存过门、稳态不涨、物理通过 → 全规模正式封版转实验；
   - 若暴露容量阻断 → 按实测主因决定局部临时缓冲瘦身或立项 Owned-cell CSR。
3. **本地工作区可选整理（待用户自主决定）**：清理仓根 3 个零字节误建文件（`0`、`1`、`=`），按需决定是否移除已合入的隔离树 `.worktrees/opt-500w-v114` 以及是否将本批 2 份 `endpoint` 报告与历史专题轻文档分批归档入 Git。

---

## 7. 权威文档与证据索引

- **规范与运行器**：
  - 根规范与路由：[AGENTS.md](../../../../AGENTS.md) · [doc/ops/sites/index.md](../../../ops/sites/index.md) · [doc/ops/sites/bjm8.md](../../../ops/sites/bjm8.md) · [doc/ops/baseline.md](../../../ops/baseline.md) · [doc/ops/pitfalls.md](../../../ops/pitfalls.md)
  - 声明式运行器：[doc/ops/runner/assets.json](../../../ops/runner/assets.json) · [doc/ops/runner/bjm8-dlb-v1.json](../../../ops/runner/bjm8-dlb-v1.json) · [doc/ops/runner/baselines/v114p4-products.sha256](../../../ops/runner/baselines/v114p4-products.sha256) · [doc/ops/runner/baselines/v114-500w-controlDict](../../../ops/runner/baselines/v114-500w-controlDict) · [doc/ops/experiments/sample-p4close-v114.json](../../../ops/experiments/sample-p4close-v114.json)
- **Phase 1–4 正式报告与轻证据**：
  - 终验收口：[20261213-phase4-500w-closeout-report.md](../report/opt-500w-v114/20261213-phase4-500w-closeout-report.md) · [summary.csv](../report/opt-500w-v114/evidence/bjm8-p4-closeout-summary.csv) · [memory.csv](../report/opt-500w-v114/evidence/bjm8-p4-closeout-memory.csv) · [dlb.csv](../report/opt-500w-v114/evidence/bjm8-p4-closeout-dlb.csv) · [ranks.csv](../report/opt-500w-v114/evidence/bjm8-p4-closeout-ranks.csv) · [audit.json](../report/opt-500w-v114/evidence/bjm8-p4-closeout-audit.json) · [phase4-p2.patch](../report/opt-500w-v114/evidence/phase4-p2.patch)
  - 阶段报告：[Phase 1](../report/opt-500w-v114/20261211-phase1-dlb-ctrl-report.md) · [Phase 2 & `base-512x1`](../report/opt-500w-v114/20261211-phase2-mig-occ-opt-report.md) · [Phase 3A](../report/opt-500w-v114/20261211-phase3-move-stage3a-report.md) · [Phase 3B Wave B](../report/opt-500w-v114/20261212-phase3-waveb-diffuse-wall-report.md) · [Phase 4 并行探索](../report/opt-500w-v114/20261212-phase4-parallel-report.md) · [Phase 4 矩阵](../report/opt-500w-v114/20261212-phase4-bjm8-matrix-report.md) · [Phase 4 批提交](../report/opt-500w-v114/20261212-phase4-inflow-commit-report.md) · [Phase 4 P0 槽/MPI](../report/opt-500w-v114/20261212-phase4-p0-slots-mpi-report.md) · [Phase 4 W1](../report/opt-500w-v114/20261212-phase4-barrier-serial-report.md) · [Phase 4 W2](../report/opt-500w-v114/20261212-phase4-rebal-mem-direct-tail-report.md)
- **后续方向与 5000w 锚点**：
  - [phase4_next_sar_multiconstraint_owned_csr_analysis_20261212.md](../todo/phase4_next_sar_multiconstraint_owned_csr_analysis_20261212.md)
  - `doc/worklog/v2506/report/bjm8-5000w-base-mem/20261212-bjm8-5000w-base-mem-anchor-report.md`（当前未追踪）
