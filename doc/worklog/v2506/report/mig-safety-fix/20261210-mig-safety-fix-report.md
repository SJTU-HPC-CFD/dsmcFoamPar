# 主树迁移安全隐患修复（`mig-safety-fix`）｜验收与阶段报告

- **当前状态**：**主 checkout 代码修复、本地全套正负样本验证、以及 `bja9` 远端快照备份 + 生产同步全量编译 + 计算节点短冒烟全部 PASS**（`sgty`/`sgwz` 按拍板暂缓，`bjm8` 冻结未触碰）
- **适用计划**：`doc/worklog/v2506/plan/mig-safety-fix/20261210-mig-safety-fix.md`（`plan v1.0-frozen`）
- **版本基线与补丁**：
  - 本地仓库分支：`v1706-dlb` @ `162f8b139c6ce7e3d59e89386e7f73ddd8d19051`（未执行 `git commit` / `git push`）
  - 唯一修改的 tracked 源码：`src/lagrangian/dsmc/replicatedMesh/dsmcReplicatedMesh.C`（`+256 / -146` 行）
  - 补丁快照：`doc/worklog/v2506/report/mig-safety-fix/evidence/mig-safety-fix-review1.patch`（SHA-256 `8f9055d68c92e7890ed023dfcfdc2bd5a7b17669f0987bdf9e6b64be53c0c309`，与当前工作树 `git diff` 逐字节一致）
  - 本地验证库 SHA-256：修复前基线 `2d3dd6d7e5d132399e23d4a140f14a48c9f14c82160c0bcc390d935d2141392d` → 修复后 `c9d2e4344a932e59fb22e58440a6adc2a4e4b65285a8aca69ed5deec9cbeff6d`（`ldd` 0 缺库）
  - `bja9` 生产部署状态（`$D = /public4/home/a0s001239/users/xiao_chen_xiang/DSMC/dsmcFoamPar/v1706/dlb-new`）：
    - 回滚快照：`$D/frozen/deploy-before-mig-safety-20261210/`（含 `src/`、`applications/`、`platforms/`、`baseline.sha256`、`baseline-sources.sha256`、`BACKUP_OK`）
    - 新部署产物（Job `12598798`）：`dsmcFoam+` `b65447f26739eb1b66c0298b6039f29f0b13d7836d60b1372c411ffa1b43c0df`、`libdsmcFoam+.so` `63f00d3365e068eb4cbfe7ba06ad377548dd87b589f27c72e3e00d7cc12bc1de`（`ldd` 0 缺库，已链接 `parmetis-install-fix-20261127/lib/libparmetis.so`）
    - `sgty`、`sgwz` 暂缓；`bjm8` 冻结未触碰。

---

## 1. 当前结论表

| 主张 ID | plan 版本 | 基线 run vs 候选 run | 原始证据/表 | 结论 |
|---|---|---|---|---|
| `M01` | `v1.0-frozen` | `t2-baseline-{2,1}` vs `t2-fixed-{2,1}` & `t2-batch-fixed-2-out` | `report/mig-safety-fix/evidence/local-verify-01-manifest.json`、`local-verify-02-manifest.json` | **已证实（PASS）**：真实 OpenMP 缩队（`openmpThreads=4` + `OMP_THREAD_LIMIT=2/1`）下旧代码必崩于后半段单元缺失（`cell 30000`）；修复后 `team=2/1` 均零错跑完，4 rank 形成精确 `60,000/60,000` 互斥单元划分（`>=30000` 全覆盖 `30,000` 单元）、`0` 错归属粒子、写盘粒子总数与求解器精确 `0` 误差（含步 30 DLB 36 轮分批迁移后）。 |
| `M02` | `v1.0-frozen` | `t3-{owner,batch,gather}-normal` vs `-short` | `report/mig-safety-fix/evidence/local-verify-01-manifest.json` | **已证实（PASS）**：三条 flat POD 粒子接收路由（`flat-owner` tag `101`、`batched-flat` tag `4101`、`flat-gather` tag `11`）正常路径均 `rc=0` + `End main`；PMPI 少发 1 字节负测试全部在 `unpackTransfer` 之前由 `checkMigrationRecvBytes` 精准拦截（报出 route/rank/announced/received=announced-1）并以 `rc=1` 终止。 |
| `M03` | `v1.0-frozen` | `t1-baseline` vs `t1-fixed`（300 步）+ `omp_slice_unit`（72 组） | `report/mig-safety-fix/evidence/local-verify-01-summary.csv`、`results/mig-safety-fix-20261210/omp-unit.log` | **已证实（PASS）**：常规 300 步回归均 `End main`、`stuck=0`、`dN=0.0128%`、`dE=0.0304%`；72 组异队形（`1→2`/`2→1`/`2→2`/`3→4`、空片、不整除、跨序列及字节溢出边界）单测与串行参考逐项 `0` 误差；比较器 2/2 负样本均正确拒收。 |
| `M04` | `v1.0-frozen` | 补修后 `bja9_deploy.py` 离线 R3（5/5）+ `bja9-build-01`（`12598798`）+ `bja9-smoke-01`（`12598827`） | `report/mig-safety-fix/evidence/bja9-build-01-manifest.json`、`bja9-build-01-products.sha256`、`bja9-smoke-01-manifest.json`、`bja9-smoke-01-startup.sha256` | **已证实（PASS，取代旧 M04 暂停状态）**：依据 `dc-20261210-migsafe02` 补齐 `bja9_deploy.py` 2 条回滚边界并通过 5/5 离线实测；完成 `bja9` 远端快照备份、8 目标全量重编（`COMPLETED 0:0`、`VERIFY_OK`）及 `amd_256` 节点 `o1604` `8r×8t` 120 步冒烟（`COMPLETED 0:0`、启动双哈希锁定新产物、8×8 互斥核域 `0-7..56-63`、同时穿过每步 `flat-owner` + 步 60 DLB `batched-flat` + 步 120 `flat-gather` 写盘、`14,830,094` 粒子、`stuck=0`、`End main`）。 |

---

## 2. 核心修复明细（仅改 `dsmcReplicatedMesh.C`）

1. **三处双 OpenMP 并行区统一按固定 `nSlices` 步进穷尽遍历**：
   - `migrateByOwner`（`L7634-L7785`）：统一 `slices = moveThreads` 步进；校验 `orderedOffsets` 单调与端点否则回退均匀切片；打包每片后轻量校核 `kept`/`delete`/目标写入终值。
   - `migrateParticlesBatched`（`L6876-L7015`）：pass 1 / pass 2 统一按 `slice = tid; slice < nT; slice += team` 穷尽，pass 2 每片结束校核 `kept` 与 `outList` 终值。
   - `rebuildMyCells`（`L1668-L1712`）：两段均按 `slice < nT` 步进，保持 `myCells_` 全局升序且无漏单元。
2. **三处 flat POD 接收路径 + 相邻 MPI 防护**：
   - 统一 `checkedMpiByteCount`（投递/分配/窄化前拦截负数与 `min(INT_MAX, labelMax)` 溢出）、`checkMpiCall`、`checkMpiWaitall`（仅 `MPI_ERR_IN_STATUS` 读逐项错误码）、`checkMigrationRecvCount`（长度头 1-item 校验）。
   - `flat-owner` 双缓冲（`L7958-L8103`）：`MPI_Wait` 查返回码并在槽位覆写前调 `checkMigrationRecvBytes`。
   - `batched-flat` 整轮接收（`L7137-L7225`）：先拒负计数/溢出，`MPI_Waitall` 后按 `recvSrc[k] ↔ rst[k]` 先验完整轮再解包。
   - `flat-gather` 汇总接收（`L9400-L9465`）：先验长度头 1 项 `MPI_UINT64_T`，再验数据块 `MPI_Wait` 返回码与 `checkMigrationRecvBytes`。
   - 相邻同类路径（extended DLB、常规 2-rank/多-rank/异步、发送 `MPI_Waitall`、粒子计数 `MPI_Wait`、非 flat gather 长度头）同步补齐返回码与 1-item 校验。

---

## 3. 验证例外、排除项与剩余风险边界

- **本地验证边界**：
  - 未实测无 OpenMP 编译分支（仅静态审阅通过）；
  - `zb-cylinder-react-validate/mpi4omp2` 多线程模式下因 OpenMP/边界 RNG 非位确定性（同版本复跑 2 次亦差 6 粒子，`1316160` vs `1316154`），正常回归采用守恒误差 + 4 rank `60,000/60,000` 全局单元互斥划分与写盘粒子总数 `0` 误差核验；
  - `bja9` 已完成远端快照备份、8 目标全量重编与 120 步计算节点短冒烟；`sgty`/`sgwz` 按拍板暂缓，`bjm8` 冻结未触碰；本次为纯正确性修复，未执行多轮性能 A/B 计时。
- **Sol 代码【建议】（非阻断，未改以免无谓重编）**：
  - `flat-owner` 发送 `MPI_Waitall` 复用状态缓冲以省每次小数组分配；
  - 非 flat gather 长度头 `L9515` 显式拒绝 `recvSize < 0`，以及 `migrateParticlesBatched` 计数 `MPI_Alltoall`（`L7089`）补查返回码。
- **剩余风险边界**：
  - 本次修复消除双 OMP 缩队/异队形静默坏写与 flat 接收漏检，但不替代或证伪此前 `bja9-50w-probe-01`（Job `12596297`）单核坍缩故障是否存在其他未复现的并发源头。

---

## 4. 追加式判定流水（只追加，不改写）

| 序号 | run-id / 环节 | 范围与配置 | 退出码 / 结论 | 关键事实与证据入口 |
|---:|---|---|---|---|
| 1 | `astra-explore-r0` | 拍板前只读预审（`dsmcReplicatedMesh.C` + `sync-build-3clusters.sh`） | `rc=0` / 有条件开工 | 确认 3 处双 OMP 切片 + 3 处 flat 接收（更正 `gatherParcelsToRank0` 符号），提出字节检查前移与 `sync-build-3clusters.sh` 无回滚覆写风险；审计 0 SSH。 |
| 2 | `dc-20261210-migsafe01` | 用户拍板 | 已确认 | 选定目录 `mig-safety-fix`、一次补齐全部同类点、仅部署 `bja9`（先备份快照，`sgty`/`sgwz` 暂缓，`bjm8` 冻结）。 |
| 3 | `astra-work-01` | 主树 `dsmcReplicatedMesh.C` 修复 + 全量重编 + 辅助脚本 | `rc=0` / PASS | 唯一修改 tracked 文件 `dsmcReplicatedMesh.C`（`+256/-146`）；`libdsmcFoam+.so` 更新为 `c9d2e434...`、`ldd` 0 缺库；`omp_slice_unit` 72/72 PASS；审计 0 SSH。 |
| 4 | `local-verify-01` | 本地 16 组真实 MPI 正负样本 + 比较器负样本 | `rc=0` / **18/18 PASS** | 缩队 `team=2/1 < 4` 基线必崩（`cell 30000`），修复版全过；tag `101/4101/11` 少发 1 字节均在解包前报 `MPI received byte count mismatch` 退出；归档 `doc/worklog/v2506/log/mig-safety-fix/local-verify-01/manifest.json`。 |
| 5 | `sol-review-r1` | Sol 首轮只读终审（`mig-safety-fix-review1.patch` + `local-verify-01` + `bja9_deploy.py`） | `rc=0` / **FAIL** | 求解器源码 0 阻断；标出 `bja9_deploy.py` 2 项【挡上线】（先删生产再提交且未核源码快照、下载失败漏记 `FAIL`）并要求补齐逐 rank 守恒证据。 |
| 6 | `local-verify-02` + `deploy-state-test-r2` | 补齐 `cellProcAddressing` 全局 60,000 单元归属守恒 + 修 `bja9_deploy.py` 两项阻断 | `rc=0` / PASS | 4 组（含缩队 `team=2/1` 与步 30 DLB 36 轮分批迁移）均获精确 `60,000/60,000` 互斥划分、`>=30000` 覆盖 `30,000`、0 错归属、写盘数==求解器数；部署脚本 5 组离线负测试全过。 |
| 7 | `sol-recheck-r2` | Sol 二轮聚焦复审 | `rc=0` / **FAIL（部署脚本）** | 确认 `dsmcReplicatedMesh.C` 补丁逐字节未动、本地守恒复算全部通过、上轮阻断 #2 已闭合；标出 `bja9_deploy.py` 残余 2 条极端失败回滚边界（`prep_sync`/`source env.sh` 早失败未回滚、`sbatch` 回执断连盲目回滚竞态），按 2 轮硬停线暂不放行 `bja9`，交用户拍板。 |
| 8 | `dc-20261210-migsafe02` + `deploy-state-test-r3` | 用户拍板补修脚本并放行 `bja9` + 5 组 R3 离线实测 | `rc=0` / **5/5 PASS** | 将 `EXIT trap` 移至 `source env.sh` 之前、`apply_sync` 失败自动回滚、`sbatch` 断连先探 `job.receipt`/`squeue`/`sacct`（查到 JobID 转 `submitted` 绝不误回滚，确认缺席才回滚，不可达标 `submit_unknown`）；5 组实测全过（`results/mig-safety-fix-20261210/deploy-state-test-r3.log`）。 |
| 9 | `bja9-backup` + `bja9-build-01` | `bja9` `amd_test`（Job `12598798`）远端快照备份 + 源码同步 + 8 目标全量重编 | `COMPLETED 0:0` / **PASS** | 快照落盘 `$D/frozen/deploy-before-mig-safety-20261210/` 且同步前逐字节校验一致；`HYDLB-BUILD-OK` + `HELP_RC=0` + `VERIFY_OK` + `ldd` 0 缺库且链接 `parmetis-install-fix-20261127/lib/libparmetis.so`；产物 SHA-256 归档于 `report/mig-safety-fix/evidence/bja9-build-01-products.sha256`（取代旧 M04 暂停状态）。 |
| 10 | `bja9-smoke-01` | `bja9` `amd_256` 节点 `o1604`（Job `12598827`）50w `8r×8t` 120 步短冒烟 | `COMPLETED 0:0` / **PASS** | 启动双哈希与 `bja9-build-01` 逐字节一致；8 rank `Cpus_allowed_list` 互斥覆盖 `0-7..56-63`；穿过每步 `flat-owner` + 步 60 强制 DLB 1 轮 `batched-flat`（`228,598` 粒子、`0.0538 s`）+ 步 120 `flat-gather` 写出 `./0.0006/lagrangian/dsmc/positions`；`14,830,094` 粒子、`stuck=0`、`Total energy=7393.470331`、`End main`。 |
