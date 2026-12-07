# Section 35｜第一批 500w 零代码削峰 A/B + 第二批 2A/2B 纯本仓内存优化报告

更新时间：2026-12-07  
冻结计划：`doc/worklog/v2506/plan/sec35/20261207-sec35-mem-opt-plan-v2.md`（v2，决策卡 `dc-20261207-sec35-plan-kickoff` 签批）  
Sol 首轮本地只读终审：`worklog/log/sec35/sol-review-r1.out`（**代码阻断 = 0**；3 项证据归档缺口已由决策卡 `dc-20261207-sec35-review-deploy` 协议放行，台账见 `worklog/log/sec35/user-waivers.json`）  
线上部署状态：**已上线生产 `$D`**（Job `6282354`，冻结回滚 `$D/frozen/deploy-sec35-20261207-EXQETu`，`published` 6/6 + `published-full` 66/66 OK；独立生产冒烟 Job `6282852` 求解与重构全绿；本地主树 8/8 源文件同步一致）

---

## 1. 总效果及适用版本

- **实测版本与部署版本区分**：
  - **第一批（零代码配置 A/B）**直接实测于当前线上生产 `$D`（Section 34 r3，核心二进制 SHA-256 `dsmcFoam+` `7a14ce56…`、`libdsmcFoam+.so` `f0cd2c4e…`、`dsmcInitialise+` `2425d841…`），无需改码即可立即可用。
  - **第二批（`2A` 初始 METIS 仅 r0 建图 + `2B` 恒定 `RWF` 144 B 槽 + 顺手修复线上 r3 既有 `noTimeCounter.C` 悬垂引用）**实测于隔离构建候选 `cand-2a` / `cand-all`（合包补丁 `results/sec35-20261207/batch2/patch/sec35-all-vs-prod.patch`，SHA-256 `59891772ec70a6e8b0129dd1af7ed75e41bd8cddd7d58628705a2dd653de4f6d`），**已按同一补丁原子部署至生产 `$D`**（Job `6282354`）并通过独立生产冒烟（Job `6282852`），本地主工作区已同步 8/8 源文件（未执行 `git commit`/`git push`）。
- **核心收益（全程 50w + 500w，零 5000w，共 7/8 个 Slurm 作业）**：
  - **第一批 1A（`replicatedMeshInitialVolumeWeights true`）**：500w 初填粒子极比 `4.624× → 1.004×`，最重单 rank HWM **`−2.19 GiB/rank`（`9.933 → 7.743 GiB`，`−22.0%`）**，3×3 clean 交错端到端 `real` 中位数 **`168.67 → 151.99 s`（`−9.89%`）**，`total_loop` **`113.85 → 110.15 s`（`−3.25%`）**。
  - **第一批 1B（`dsmcParcelArenaCompactBetweenBatches true`）**：500w 固定等权初分区下，默认对（`256 MiB`, 4 轮）批间 4 次提前归还 `3.36 GiB`、步 30 最重节点峰 **`−0.70 GiB`**（`DLB wall +1.02 s`）；缩比多轮对（`64 MiB`, 19 轮）批间 24 次提前归还 `4.10 GiB`、步 30 最重节点峰 **`−1.63 GiB`**（相对默认 `256-off` 共降 **`−2.94 GiB`** 至 `63.44 GiB`，已低于步 31–60 稳态 `63.69 GiB`，`DLB wall +1.37 s`）。
  - **第二批 2A（初始 METIS 仅 rank 0 建图）**：500w 7 个非根 `csrBuilt=0`，启动 CSR 瞬态总增量 `2921.5 → 1636.4 MiB`，**实省 `1.255 GiB`**（门槛 `≥ 1.10 GiB`）；3×3 clean `total_loop` 中位数 `114.99 → 113.10 s`（`−1.64%`）。
  - **第二批 2B（恒定 `RWF` 移出普通槽 `152 → 144 B` + `extendedColdCount_` + `!= 1.0` + `noTimeCounter` 修复）**：500w `slotBytes=144 coldAllocs=0`，8-rank 稳态总 PSS（步 60 写后释放，全 8 rank `checkDiffKiB=0`）`39.425 → 38.308 GiB`（`2a` vs `all`），**实省 `1.118 GiB`**（门槛 `≥ 0.90 GiB`；较 `r3` 净省 `1.110 GiB`）；3×3 clean `total_loop` 中位数 `114.99 → 113.76 s`（`−1.07%`）。
- **必验项计数（严格区分通过 / 原始失败 / 无法验证）**：
  - **第一批**：51/51 门禁通过（`b1-50w` 5/5、`b1-500w-1a` 21/21、`b1-500w-1b` 25/25；比较器负样本自测 4/4 拒收）。
  - **第二批**：`b2-500w` 全门禁通过（PASS）；`b2-gate` 首跑失败（暴露线上 r3 既有 `noTimeCounter.C` 悬垂引用，已修复）；`b2-gate-r2` 过双树全编、全量 MPI/OMP 单测（含 3 项 PMPI 短收负例）、50w Cartesian ASCII/binary 各 864/864 文件三方零差异与 6 趟续算、`checkpoint-subunit`/`reconstruct`/`stale` 及 `axisymmetric-processor` 全 50 步，于 `spherical-gathered` 撞 60 分钟超时；`b2-gate-tail` 补过 `spherical-gathered`（8×16）与 `injection-reaction-p3-double-compact` 求解器项（双压缩 576 KiB 块 `verify=1 listOk=1 holdersOk=1`），外层脚本在 8×1 单线程下误检 `4a skipped_alloc` 报 FAIL（48 线程 `skipped_alloc` 已在 `b2-500w` 命中）。
  - **Sol 首轮本地只读终审（`sol-review-r1.out`）与用户协议放行**：**代码阻断 0 项**；3 项证据归档缺口（① 50w `injection-reaction` 有 `+27,846` 注入粒但 50 步内 QK 反应追加粒数为 0；② 50w 轴/球对称及稀疏 `checkpoint-subunit` 仅内存断言未落盘实测值 JSON；③ 500w 已归档粒子/能量/碰撞及 `KE/Rot/Vib`，缺独立宏观温度/密度场对照表）由决策卡 `dc-20261207-sec35-review-deploy` 正式签批放行（`worklog/log/sec35/user-waivers.json`）。
  - **原子部署与独立生产冒烟**：Job `6282354`（`m4cm0607`, `COMPLETED 0:0`）完成 `$D` 原子部署与 `rollback-deploy.sh --self-test` 两次幂等自测（`published` 6/6、`published-full` 66/66 OK）；独立生产冒烟 Job `6282852` 中 `arm_A`（8×1 + `VolumeWeights` + `reconstructPar`）与 `arm_B`（4×2 P3 全开）求解器与重构全退出 `0`、`slotBytes=144 coldAllocs=0`、非根 `csrBuilt=0`、4×2 `4a skipped_alloc` 8/8 命中、前后清单 6/6 + 66/66 OK（仅外层批脚本将 `reconstructPar` 的 `FOAM_SIGFPE` 启动提示误判为异常，已复核原文 0 错误并留档）。

### 当前有效主张表

| 主张ID | plan版本 | 基线 run vs 候选 run | 原始证据/表 | 结论 |
|---|---|---|---|---|
| C01 | plan v2 | `b1-500w-1a` (`E` vs `V`) | `worklog/log/sec35/b1-500w-1a/comparison.json` | 500w 开 `VolumeWeights` 使初填 max/min `4.624×→1.004×`，最重 rank HWM **`−2.19 GiB/rank`**，3×3 clean `real` 中位数 **`−9.89%`**（`168.67→151.99 s`）；步 30 节点峰 `+1.08 GiB` |
| C02 | plan v2 | `b1-500w-1a` (`V` vs `VN`) + `b1-50w` | `worklog/log/sec35/b1-50w/comparison.json`, `b1-500w-1a/comparison.json` | 50w 虚拟双节点命中 `ACTIVE`（改 `273,732` owner）；500w 同构双节点落死区 `inactive` 且步 0 owner 差 `0`；r3 首步斜率实测 **`162.4 B/粒`、`140.7 B/owned cell`** |
| C03 | plan v2 | `b1-500w-1b` (`A/B` 256, `Ap/Bp` 64) | `worklog/log/sec35/b1-500w-1b/comparison.json` | 固定等权初分区下，批间压缩在 256 MiB/4 轮降步 30 节点峰 **`−0.70 GiB`**（`DLB +1.02 s`），64 MiB/19 轮单由批间压缩降 **`−1.63 GiB`**（较 `256-off` 共降 **`−2.94 GiB`** 至 `63.44 GiB`，低于稳态 `63.69 GiB`，`DLB +1.37 s`） |
| C04 | plan v2 | `b2-500w` (`r3` vs `2a`) + `b2-gate-r2` | `worklog/log/sec35/b2-500w/evidence/archive/{memory.json,timing.csv}` | 2A 初始 METIS 仅 r0 建图在 500w 实省启动 CSR **`1.255 GiB`**（7 非根 `csrBuilt=0`），3×3 clean `total_loop` `114.99→113.10 s`（`−1.64%`），控制输入 4 臂 `part` 与 50w 864/864 逐字节一致 |
| C05 | plan v2 | `b2-500w` (`2a` vs `all`) + `b2-gate-r2/tail` | `worklog/log/sec35/b2-500w/evidence/archive/{memory.json,timing.csv}` | 2B 恒定 `RWF` 144 B 槽（含 `extendedColdCount_` + `!=1.0` + `noTimeCounter` 修复）在 500w 实省稳态 PSS **`1.118 GiB`**（`slotBytes=144 coldAllocs=0 checkDiffKiB=0`），3×3 clean `total_loop` `114.99→113.76 s`（`−1.07%`），50w Cartesian 864/864 逐字节一致 |

---

## 2. 保留的有效方法及观测收益

| 方法（开关/补丁） | 做了什么 | 观测口径与实测变化 |
|---|---|---|
| `replicatedMeshInitialVolumeWeights true`（已有开关，零代码） | 初始 METIS 分区按单元体积加权，平衡均一初填下的粒子数分布 | **独立消融（500w 2 节点 8×48，`b1-500w-1a`）**：初填 max/min `4.624× → 1.004×`，最重单 rank HWM `9.933 → 7.743 GiB`（**`−2.19 GiB/rank`**），步 1–29 最重 rank `9.708 → 6.569 GiB`（`−3.14 GiB`）；3×3 clean `real` 中位 `168.67 → 151.99 s`（**`−9.89%`**），`total_loop` `113.85 → 110.15 s`（`−3.25%`）；步 30 节点峰 `66.628 → 67.709 GiB`（`+1.08 GiB`），`DLB wall` `3.834 → 5.131 s`（`+1.30 s`）。 |
| `dsmcParcelArenaCompactBetweenBatches true`（已有开关，零代码） | DLB 分批迁移各轮间对净发送方提前压缩并 `munmap` 空块，削平发送旧槽与接收新槽重叠峰 | **独立消融（500w 固定等权初分区，`b1-500w-1b`，全 8 rank stderr）**：默认 `256 MiB`（4 轮 4 次，提前归还 `3.36 GiB`）步 30 最重节点峰 `66.382 → 65.677 GiB`（**`−0.70 GiB`**），`DLB wall` `3.972 → 4.990 s`（`+1.02 s`），3×3 clean `real` `170.09 → 172.81 s`（`+1.6%`）；缩比 `64 MiB`（19 轮 24 次，提前归还 `4.10 GiB`）步 30 最重节点峰 `65.067 → 63.439 GiB`（单由批间压缩 **`−1.63 GiB`**，较 `256-off` 叠加缩批共 **`−2.94 GiB`**，低于步 31–60 稳态 `63.69 GiB`），`DLB wall` `4.378 → 5.745 s`（`+1.37 s`）。 |
| **2A：初始 METIS 仅 rank 0 建图**（`sec35-2a-vs-prod.patch`，仅 `dsmcReplicatedMesh.C`） | 将 `cellDeg/xadj/adjncy/off` 四数组限制在 rank 0 分配填充，保留全 rank 集合通信与 `Bcast(status)/Bcast(part)` | **独立消融（500w `r3` vs `2a`，`b2-500w`）**：启动 CSR 窗口总 RSS 增量 `2921.5 → 1636.4 MiB`（**实省 `1.255 GiB`**，7 非根 `csrBuilt=0`；按 5000w 纸面估算约 `10.5–11.5 GiB`）；3×3 clean `total_loop` 中位 `114.99 → 113.10 s`（**`−1.64%`**）。 |
| **2B：恒定 `RWF` 移出普通槽 + `extendedColdCount_` + `!=1.0` + `noTimeCounter` 修复**（`sec35-2b-vs-2a.patch`，8 文件） | 普通槽 `152 → 144 B`（`ColdData::rwf=1.0`，按值 `RWF()` + `setRWF()`），保留 120 B flat ABI；按 `!canPackFlat()` 独立计数免全链表扫描；3 处 `radialWeight` 写出判据统一 `!=1.0` 并清理旧残留；修复 `noTimeCounter.C` 两处轴/球对称悬垂引用 | **增量消融（500w `2a` vs `all`，`b2-500w`）**：步 60 写后释放 8-rank 稳态总 PSS `39.425 → 38.308 GiB`（**实省 `1.118 GiB`**，`slotBytes=144 coldAllocs=0 checkDiffKiB=0`；按 5000w 纸面估算约 `11.1–11.2 GiB`）；3×3 clean `total_loop` 中位 `114.99 → 113.76 s`（**`−1.07%`**）。不同阶段峰值（启动 2A 与稳态 2B）分阶段记账，不直接相加为单点峰值。 |
| 诊断项（非优化收益）：r3 首步内存斜率标定 | 基于 `b1-500w-1a` 16 组正交观测（`r=-0.0027`）拟合 `NodeMemoryBalance` 经验系数 | Section 34 r3 首步实测斜率为 **`162.4 B/粒`、`140.7 B/owned cell`**（原旧默认 `200 / 950`），供后续开启非对称节点平衡调参参考。 |

---

## 3. 未触发、放弃或延期的方法及原因

- **`replicatedMeshInitialNodeMemoryBalance true`（已实现、本算例未触发）**：在 50w 虚拟双节点实测命中 `ACTIVE`（改动 273,732 个 owner）；在干净同构双节点 500w 上因两节点可用内存差 `< 16 GiB` 落入死区 `inactive`（与单开 `VolumeWeights` 步 0 owner 差 `0`），仅在异构或节点内存不均场景下需要。
- **4b `kept` 指针数组复用（延期 / 暂不实施）**：第一批 1B 实测表明，开启 `dsmcParcelArenaCompactBetweenBatches true` 并匹配多轮分批后，500w 步 30 节点峰已削平至 `63.44 GiB`（低于稳态 `63.69 GiB`），单次 DLB 开销仅 `+1.37 s`，当前无足够理由承担 4b 的高耦合代码复杂度。
- **修改 `replicatedMeshInitialNodeMemBytesPerParcel/Cell` 默认值（延期）**：已获 r3 首步真实斜率（`162.4 / 140.7`），留待真正使用异构节点内存均衡时再专门验证调整。
- **5000w 实测、32 位 occupancy 槽号、120/112 B 去链紧凑记录、`2r×96t` 拓扑、修改 `../OpenFOAM-v1706`（本期排除项）**：按冻结计划未执行。

---

## 4. 验证例外、版本基线与证据入口

- **验证例外与剩余风险边界**：
  1. **Sol 首审 3 项证据归档缺口（0 代码阻断，需拍板补证或协议放行）**：① 50w `injection-reaction-p3-double-compact` 虽净注入 `+27,846` 粒但 50 步内高温 QK 反应追加粒数为 0；② 50w 轴/球对称及稀疏 `checkpoint-subunit` 的权重校验在内存断言通过但未把实测值表落盘；③ 500w 已核对粒子/能量/碰撞及 `KE/Rot/Vib`（差 `<0.001%–0.27%`）且 50w 864/864 场逐字节一致，但 500w 归档未单独导出宏观温度/密度场对照表。
  2. **已知适用边界**：① `2B` 在大量粒子 `RWF != 1`（如轴/球对称）场景会分配 `ColdData`，净 RSS 可能高于 152 B（仅 Cartesian 恒权算例净省 `8 B/粒`）；② `2B` 改变 `sizeof(dsmcParcel)` 与移除可写 `scalar& RWF()`，上线时须全量重编 `libdsmcFoam+`/`dsmcFoam+`/`dsmcInitialise+` 及任何直接包含 `dsmcParcel.H` 的插件（`dsmcFieldsStrath.C` 已验证编译兼容）；③ 不改 `CloudIO.C`，标准 `-parallel` 存在 0-parcel rank 时 `dsmcParcelIO.C:713` 维持 OpenFOAM 既有 collective 契约（replicatedMesh 专用 `processor`/`gathered` 路径全 rank `MPI_Allreduce` 已验证 0-parcel 无死锁）；④ 宽整数在实现中按 `!canPackFlat()` 保持 `extendedColdCount_==0` 并走 120 B flat（单测已验 `INT_MAX` 往返），后续文档同步统一表述。
- **版本基线与补丁身份**：
  - Git 分支与提交：`v1706-dlb` @ `221ef1051fb7153095b98e17faeaa7e3b0cfc8d4`（主工作区已同步 8/8 源文件与线上生产 `$D` 逐字节一致，未执行 `git commit`/`git push`；隔离工作区 `.worktrees/sec35` 保留待用户确认后清理）。
  - 三份双向 `--fuzz=0` 补丁：
    - `results/sec35-20261207/batch2/patch/sec35-2a-vs-prod.patch`（`39966912ed79c3fb949bfb4619aa37d40d8653b0f45edff8996d728c8f0e197c`）
    - `results/sec35-20261207/batch2/patch/sec35-2b-vs-2a.patch`（`2ffbc67c3e98398b2c597dcbc4093d6e7c2f2f19678d124b540a47de77fef502`）
    - `results/sec35-20261207/batch2/patch/sec35-all-vs-prod.patch`（`59891772ec70a6e8b0129dd1af7ed75e41bd8cddd7d58628705a2dd653de4f6d`）
  - 线上生产 `$D` 核心产物 SHA-256（Job `6282354`，回执 `results/sec35-20261207/deploy-receipt.json`）：
    - `libdsmcFoam+.so`：`8590b5a4a9f31032bdda58e4ca8eddeed248499469a7aea5caa11767f7d7ba1e`（MD5 `bd23575d90c20e6fae101cd6d3da4db7`）
    - `dsmcFoam+`：`4d28ba2886a1a96bc7ff592accedb3a8fe87bbd234c6ba7dc47b5dc17869fa96`（MD5 `807b851e965598c05efc43350d240946`）
    - `dsmcInitialise+`：`4c15871066b78fb62c523a4e3e8149a5a9b00f8cfba3883201d5b25e94125992`（MD5 `5e3a5366ace55cca7bcc8680d7df726f`）
    - 未变动保留 3 项（`liblagrangian+.so` / `libreconstruct.so` / `reconstructPar`）哈希与 Section 34 r3 一致；一键回滚脚本 `$D/frozen/deploy-sec35-20261207-EXQETu/scripts/rollback-deploy.sh`。
- **正式档案与证据入口**：
  - 计划与预审：`doc/worklog/v2506/plan/sec35/{20261207-sec35-mem-opt-plan-v2.md,20261207-sec35-arch-astra.md,20261207-sec35-prereview-sol.md}`
  - 第一批证据：`worklog/log/sec35/{b1-comparator-selftest,b1-50w,b1-500w-1a,b1-500w-1b}/`
  - 第二批与部署证据：`worklog/log/sec35/{b2-local-build,b2-gate,b2-gate-r2,b2-gate-tail,b2-500w,sol-review-r1.out,user-waivers.json,deploy-smoke/result.json}`
  - 部署回执与交接包：`results/sec35-20261207/{deploy-receipt.json,README.md}`

---

## 5. 追加式运行与核验流水（只追加，不改写）

| 时间 | Run ID | JobID | 节点/规模 | 归档状态 | 科学裁决 | 关键摘要与证据路径 |
|---|---|---|---|---|---|---|
| 2026-12-07 | `b1-comparator-selftest` | local | 本地 | collected | PASS | 4 项负样本（stuck/能量超阈/错误 SHA/Σevents=0）均准确拒收 + 重复归档 0 SSH；`worklog/log/sec35/b1-comparator-selftest/result.json` |
| 2026-12-07 | `b1-50w` | `6266399` | 1N 4×1 (50w) | collected | PASS | 5/5 PASS；生产 6/6+66/66；虚拟双节点命中 `ACTIVE`（`N=14,544,069`，改 `273,732` owner）；`worklog/log/sec35/b1-50w/comparison.json` |
| 2026-12-07 | `b1-500w-1a` | `6266395` | 2N 8×48 (500w) | collected | PASS | 21/21 PASS；`VolumeWeights` 初填 `4.624×→1.004×`，最重 rank HWM `−2.19 GiB`，3×3 clean `real` `168.67→151.99 s` (`−9.89%`)；`VN` 死区步 0 owner 差 0；首步斜率 `162.4 B/粒, 140.7 B/cell` |
| 2026-12-07 | `b1-500w-1b` | `6266396` | 2N 8×48 (500w) | collected | PASS | 25/25 PASS；默认 256 MiB 4 事件降步 30 节点峰 `−0.70 GiB`；缩比 64 MiB 24 事件降步 30 节点峰 `−1.63 GiB`（较 `256-off` 共 `−2.94 GiB` 至 `63.44 GiB`）；`B-256-verify` `listOk=holdersOk=1` |
| 2026-12-07 | `b2-local-build` | local | WSL | collected | PASS | `.worktrees/sec35` 隔离全编 `AUDIT: OK`，`dsmcFieldsStrath.C` 兼容编过，`sec35_unit --mode 2b-serial` 4 线程 `verified=2560 mismatches=0` 通过 |
| 2026-12-07 | `b2-gate` | `6270469` | 1N (50w) | collected | FAIL | 构建/单测/50w Cartesian 全过；`axisymmetric-processor` SIGFPE 反汇编实锤暴露线上 r3 既有 `noTimeCounter.C:488,996` 悬垂引用，原样留档 |
| 2026-12-07 | `b2-gate-r2` | `6274088` | 1N (50w) | collected | TIMEOUT | 修复 `noTimeCounter.C` 后双树重编、全量 MPI/OMP 单测（含 3 项 PMPI 短收负例）、50w ASCII/binary 各 864/864 三方零差异与 6 趟续算、`checkpoint-subunit`/`reconstruct`/`stale` 及 `axisymmetric-processor` 全 50 步退出 0；于 `spherical-gathered`（8×1）触 60 分钟超时 |
| 2026-12-07 | `b2-gate-tail` | `6278525` | 1N (50w) | collected | FAIL（脚本4a单线程误检） | 校验 8 项二进制 SHA-256 一致；`spherical-gathered`（8×16）与 `injection-reaction-p3-double-compact`（8×1）全部求解器项通过（批间 4 次 + 末尾 1 次 576 KiB 块 `verify=1 listOk=1 holdersOk=1`）；外层脚本在 8×1 单线程下误检 `4a skipped_alloc` |
| 2026-12-07 | `b2-500w` | `6279290` | 2N 8×48 (500w) | collected | PASS | 全门禁 PASS：生产 6/6+66/66；2A 启动 CSR 实省 **`1.255 GiB`**（7 非根 `csrBuilt=0`）；2B 稳态 PSS 实省 **`1.118 GiB`**（`slotBytes=144 coldAllocs=0 checkDiffKiB=0`）；48 线程 `4a skipped_alloc` 命中；3×3×3 clean `total_loop` 中位 `114.99 / 113.10 (−1.64%) / 113.76 s (−1.07%)` |
| 2026-12-07 | `sol-review-r1` | local | read-only | collected | 不通过（0 代码阻断 / 3 证据缺口） | 确认 0 代码阻断；3 项证据归档缺口（QK 反应非零触发、50w 带权数值落盘、500w 温度/密度独立对照）由决策卡 `dc-20261207-sec35-review-deploy` 签批协议放行；`worklog/log/sec35/{sol-review-r1.out,user-waivers.json}` |
| 2026-12-07 | `deploy-sec35` | `6282354` | 1N (`m4cm0607`) | collected | PASS | 原子部署 `sec35-all-vs-prod.patch`（`59891772…`）至 `$D` 并重编 `libdsmcFoam+`/`dsmcFoam+`/`dsmcInitialise+`（保留其余 3 项未动）；`rollback-deploy.sh --self-test` 两次通过；`published` 6/6、`published-full` 66/66 OK；`results/sec35-20261207/deploy-receipt.json` |
| 2026-12-07 | `deploy-smoke` | `6282852` | 1N (`m4cm0607`, 50w) | collected | 求解/重构全绿（脚本1处横幅误报） | 前后清单 6/6+66/66，6 项 SHA-256 与 `which/ldd` 全指向 `$D`；`arm_A`（8×1 + `VolumeWeights` + `reconstructPar`）与 `arm_B`（4×2 P3 全开）退出 `0`、`slotBytes=144 coldAllocs=0`、非根 `csrBuilt=0`、4×2 `4a skipped_alloc` 8/8 命中、物理差 `<0.09%`；批脚本误判 `reconstructPar` 的 `FOAM_SIGFPE` 启动横幅已核验 0 错误；`worklog/log/sec35/deploy-smoke/result.json` |
| 2026-12-07 | `local-sync` | local | WSL | collected | PASS | 同步 8/8 源文件至本地主工作区并 `sha256sum --strict -c` 8/8 OK（未 `git commit`/`git push`）；`results/sec35-20261207/deploy-sec35-20261207/sources.sha256` |
