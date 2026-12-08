# `hyStrath_dlb` (`dsmcFoam+`) 大规模内存优化总结报告（§20–§36，重点 §29–§36）

- **日期**：2026-12-07
- **适用仓库与生产基线**：
  - 本地主仓库：`/home/superxcx/code/OpenFoam/OF-1706/hyStrath_dlb`（分支 `v1706-dlb` @ `2e41f8a5` `V-1.13.1`，已完整提交并推送至 `origin/v1706-dlb`，与线上 **Section 36 r2** 源码逐字节一致）
  - 远端生产目录（`bjm8`）：`$D = /publicfs01/fs1-m8/home/m8s000774/users/xiao_chen_xiang/611/dsmcFoamPar/v1706/dlb-new`
  - 线上最新部署冻结：`bjm8:$D/frozen/deploy-sec36-20261207-sKIR5R`（Job `6291254`，`published.sha256` **6/6 OK**，`published-full.sha256` **66/66 OK**，`sources.sha256` **1/1 OK**，部署后独立冒烟 Job `6291675` 全绿）
  - 严格红线遵守情况：全程**零修改**外部 `../OpenFOAM-v1706` 公共库与只读参考仓 `/home/superxcx/code/DSMC/dsmcFoam++/hyStrath_xcx`，全部改动均为纯本仓实现。

---

## 1. 核心结论与总体成效

本轮内存优化围绕超大规模 `replicatedMesh` + `MPI+OpenMP`（典型配置：500w 网格 `1.455×10⁸` 粒子、5000w 网格 `1.456×10⁹` 粒子，2 节点 × 4 rank/node × 48 线程）运行期的四大内存瓶颈——**宏观统计与输出场全网格冗余、粒子对象与指针双持、`processor` 写盘瞬时堆爆涨滞留、以及初始分区/DLB 阶段临时大缓冲**——开展了从精确测量、靶点排序、逐段实现、独立验证、Sol 本地只读终审到生产原子部署的完整闭环。

### 1.1 关键量化里程碑（严格区分同节点实测口径与纸面外推口径）

> **口径声明**：下表所有数值均直接取自各阶段独立同节点配对实测档案；不同阶段的峰值或不同规模算例的收益**按阶段分列**，不把不同阶段峰值简单相加冒充单次全局峰值。

| 优化阶段 | 核心内容 | 实测规模与基准 | 核心内存变化（实测） | 耗时与物理量变化 | 上线状态 |
|---|---|---|---|---|---|
| **前期铺垫（§20–§28）** | 64-bit 粒子计数与权重缩放、懒零线程计数、DLB 后 arena 压缩归还、节点共享只读网格页、`dsmcParcel` 初次瘦身（`296→176 B`）、`dsmcVolFields` owned 累计与重分区历史迁移（`accmig`） | 500w / 5000w（`2N 8×48`） | 500w 单节点稳态 `64.3 → 45.5 GiB`；5000w 成功跨过 32 位整数溢出与 OOM 门槛，步 40 基准进入 `~427.5 GiB`（8r PSS） | 全部通过正确性与 `pal` 统计等价验收 | 已上线（至 `accmig`） |
| **§29（29A + 29B）** | `dsmcVolFields` 裁剪 60/83 未使用累计与临时数组（`migratedArrays 61→21`）+ 5000w 运行期 `/proc/smaps` 摸底 | 5000w 同节点（`6161837`）<br>500w（`6161835/36`） | 5000w 稳态峰值 **`−10.77 ~ −11.71 GiB/node`**（两节点 **`−21.5 ~ −21.8 GiB`**）；重平衡峰值 **`−10.55 ~ −10.93 GiB/node`**；500w `−1.31 ~ −1.34 GiB/node` | 5000w 迁移墙时 **`−63%`**（`6.55→2.42 s`）；500w `post −10.8%`、`total_loop −1.49%`；`pal` 13 跑 $\chi^2 \in [1.44, 1.55]$ | **已上线**（`deploy-cumprune-20261205-ltMTB3`） |
| **§30（30A + 30B/30D）** | **30A**：地址级 VMA 0 误差互斥闭环探针；**30B/30D**：`occ_ordered` 收缩 + DLB 后 `malloc_trim` | 5000w（`6164539`）<br>500w（`6164537/38`） | 30A 实现 **48/48 快照 `checkDiffKiB=0`**，精准锁定 `moveOrderedParcels_` `10.75 GiB` 双持；30B+30D 步 40 仅净省 `1.76–2.49 GiB/node`（未达 `≥3 GiB/node` 门槛） | 30B+30D 在 500w `real +1.164%`、`build_occupancy +10.54%`（未达门槛） | **30B+30D 撤回**；30A 保留并入 §31 |
| **§31（31A）** | `Cloud::move` 与 DLB 直接复用 `occupancyOrderedParcels_`，即时释放 `moveOrderedParcels_`（消除永久双持 + 改善细胞局部性） | 5000w 同节点（`6166922`）<br>500w（`6166702`） | 5000w 步 30/40 步末驻留净降 **`−14.53 ~ −15.58 GiB`**（`~7.3–7.8 GiB/node`），同规模 DLB 峰降 **`−16.97 GiB`**；`moveOrdKiB` **`10.75 → 0 GiB`**；`occ_thread_counts` 步 20 降 **`−77.7%`**（`6.01→1.34 GiB`） | **同步大幅提速**：500w `real −7.14%`、`total_loop −9.08%`、`move −24.13%`、`build_occupancy −27.67%`；5000w `move −32~34%`、`real −4.2~4.7%`；`pal` 13 跑 $\chi^2 \in [1.43, 1.53]$ | **已上线**（`deploy-unifymove-20261205-sCc58C`） |
| **§32（32A + 32B + 32C）** | 32A 64-bit `malloc_info` 与 `[heap]` 闭合定位；32B（`tetBase` 页共享 + ParMETIS 图释放 + `toOwnedCell_` 复用）；32C（节点共享 `cellFaces` CSR 全仓替换 `mesh.cells()`） | 5000w 同节点（`6193661`）<br>500w（`6187411/6188701`） | 5000w 步 40 8r PSS `395.05 → 374.01 GiB`（**`−21.04 GiB`**，非粒子 **`−14.0%`**）；单节点 `sacct MaxRSS` **`−10.87 GiB/node`**；8/8 rank `ever_built=0`（彻底免建 `cfPtr_`） | 5000w `real −5.78 s`、`build_occupancy −4.95%`、`dlb_wall −2.20%`；500w 3×3 `total_loop −17.91%`、`real +0.01%`；50w 416/416 逐字节一致 | **已上线**（`deploy-sec32-20261206-9b482E`） |
| **§33（33A/B-1/C/D）** | 针对写盘后 `[heap] +244.82 GiB` 暴涨：流式粒子写出（64 KiB 分块零链表）+ 复用内存网格提取单 rank 分区子网 + 写后 `malloc_trim(0)` | 5000w 同节点真写盘（`6210794`）<br>50w 矩阵（39/39） | **写盘峰 PSS `747.83 → 482.44 GiB`（`−265.39 GiB` / `−35.5%`）**；写后 `[heap]` **`292.79 → 46.62 GiB`（`−246.17 GiB` / `−84.1%`）**；写后总 PSS **`−248.08 GiB`**；单节点 `sacct MaxRSS` **`365.11 → 230.40 GiB`（`−134.71 GiB/node`）** | 写盘耗时 `1148.86 → 981.48 s`（**`−14.57%`**）；总墙时 `real −6.47%`；步 1–39 `−0.316%`；50w ASCII/binary/gz 各 840/840 逐字节一致 | **已上线**（`deploy-sec33-20261206-MWn22S`） |
| **§34（Phase 1 + 2 + 3）** | **P1**：17 宏观输出场 owned 紧凑直写；**P2**：`dsmcParcel` `176 → 152 B`（`ColdData*` + 内联 `vibInline_`）+ 5 处非 flat `MPI_Get_count` 加固；**P3**：4a 零迁出免重建 + 4c 紧凑构网/owned 查表 + 4d-1 `nParticles_` 标量化 | 5000w 三次顺序同节点实写（`6213957` / `6239615` / `6246504`） | **P1**：写前 `441.47→385.22`（**`−56.26 GiB`**）、写峰 `482.37→425.38`（**`−56.99 GiB`**）；<br>**P2**：写前 `385.66→351.98`（**`−33.68 GiB`**）、写峰 `426.21→392.06`（**`−34.15 GiB`**）；<br>**P3**：稳态 `−2.67~−2.99 GiB`（写前 `349.30 GiB`）、写峰 `392.06→370.18`（**`−21.88 GiB`**） | P1 `full evolve −5.33%`；P2 `comm −51.1%`、`full evolve −2.24%`；P3 构网 `−19.2 s`（`−25%`）、`steps_1_39 −4.64%`、`real −1.73%`；50w 642/642 零差异 | **已上线**（`deploy-sec34-20261207-jtSkEx`） |
| **§35（Batch 1 + Batch 2）** | **B1（零代码配置）**：验证 `InitialVolumeWeights` 与 `CompactBetweenBatches`；**B2（代码）**：2A 初始 METIS 仅 rank 0 建图 + 2B 恒定 `RWF` 移出普通槽（`152 → 144 B`）+ 修复 `noTimeCounter` 悬垂引用 | 50w + 500w（`6266395/96`, `6279290`）<br>+ **5000w 收口同节点实测（`6295073`）** | **1A**：500w 最重 rank HWM **`−2.19 GiB/rank`（`−22.0%`）**；**1B**：64 MiB 批间压缩降步 30 节点峰 **`−1.63 GiB`**（共 **`−2.94 GiB`** 至低于稳态）；**2A**：500w 启动 CSR 实省 **`1.255 GiB`**，**5000w 实测净省 `−11.459 GiB`**（`13414.0→1680.1 MiB`，7 非根 `csrBuilt=0`）；**2B**：500w 步 60 稳态 PSS 实省 **`1.118 GiB`**，**5000w 实测稳态/写前/写峰全程净省 `−10.89 ~ −11.17 GiB`** | **1A** 500w `real −9.89%`；**2A** `total_loop −1.64%`；**2B** `total_loop −1.07%`；50w Cartesian ASCII/binary 各 864/864 零差异；5000w 物理差 `<0.0011%` | **已上线**（`deploy-sec35-20261207-EXQETu`） |
| **§36（T4a + T5a-lite）** | 单文件改造：T4a `globalVWgt` 仅 `dlbProfile && r0` 懒分配并提前释放；T5a-lite 删除 `localCellParticles` 改单缓冲 `MPI_IN_PLACE` 计数归约 | 50w + 500w（`6287239/6288314/6288599`）<br>+ **5000w 收口同节点实测（`6295073`）** | 500w OS 实测 `before ParMETIS` **`−169.3 MiB`**、`after owner-map` **`−224.5 MiB`**、双节点 cgroup HWM **`−242.3 MiB`**；**5000w 同节点实测（叠加 2B）**：`before ParMETIS` 8r RSS **`−12.540 GiB`**、`after owner-map` 8r RSS **`−15.551 GiB`**（inventory 逻辑减量 **`4.362 GiB`** = `186.09 + 372.19 MiB/rank × 8`） | 500w 3×3 clean **`DLB wall max −3.73%`**；**5000w `dlb_wall_max` `57.53→55.01 s`（`−4.37%`）**；50w 四臂 416/416 逐字节一致 | **已上线**（`deploy-sec36-20261207-sKIR5R`） |

### 1.2 5000w（`48.78M cells / 1.456B particles`，2 节点 × 4 rank × 48 线程）端到端内存演进全景

从实测数据看，纯本仓优化在**不改外部 OpenFOAM 一行代码**的前提下，带来了跨越式内存压缩：

1. **写盘峰值（8-rank 总 PSS，全部实测闭环，零推算）**：
   - §32 基线（旧写盘，`6210794`）：**`747.83 GiB`**（单节点硬件 `sacct MaxRSS` `365.11 GiB`，节点 10s 采样峰值高达 `502.72 GiB`，极易逼近 512/768 GiB 节点上限）
   - §33（流式写盘 + 单分区构网 + 写后 trim，`6210794`）：降至 **`482.44 GiB`**（`−265.39 GiB`）
   - §34 Phase 1（宏观场 owned 直写，`6213957`）：降至 **`425.38 GiB`**（再降 `−56.99 GiB`）
   - §34 Phase 2（粒子 `176→152 B`，`6239615`）：降至 **`392.06 GiB`**（再降 `−34.15 GiB`）
   - §34 Phase 3（4a/4c/4d 补齐包，`6246504`）：降至 **`370.18 GiB`**（再降 `−21.88 GiB`；本次 `6295073` `Sec34 r3` 复现为 **`370.19 GiB`**，仅差 `0.01 GiB`）
   - **§35 + §36 终版（`Sec36 r2`，`6295073` 同节点实测）**：降至 **`359.02 GiB`**（再实降 **`−11.165 GiB`**），写后 `after_trim` 降至 **`330.13 GiB`**（较 §32 写后 `636.20 GiB` 净降 **`−306.07 GiB` / `−48.1%`**）；**5000w 8-rank 写盘峰值从 `747.83 GiB` 实测压至 `359.02 GiB`（净降 `−388.81 GiB` / `−52.0%`，整体腰斩以上！）**。
2. **稳态运行期、启动期与 DLB 分区期（全部实测闭环，零推算）**：
   - 步 40 写前 8-rank 总 PSS：从 §28 `accmig` **`~427.53 GiB`**（`6148763/N1`）→ §34 P3 **`349.30 GiB`**（`6246504`，本次 `6295073` 复现 **`349.23 GiB`**）→ **§36 r2 终版实测 `338.10 GiB`**（`6295073`，再降 **`−11.135 GiB`**；步 1/20/30 末分别实测 `318.59 / 322.86 / 328.60 GiB`）。
   - 启动期 2A CSR 8-rank RSS 增量（`6295073`）：`13,414.0 → 1,680.1 MiB`（**实省 `−11.459 GiB`**，7/8 非根 `csrBuilt=0`）；`m4cl1205` 启动期 10s 采样峰值 `211.80 → 198.06 GiB`（`−13.74 GiB`）。
   - 步 30 DLB 分区期 8-rank RSS（`6295073`）：`before ParMETIS` `412.71 → 400.17 GiB`（**`−12.540 GiB`**）、`after owner-map` `417.70 → 402.14 GiB`（**`−15.551 GiB`**，含 Sec36 inventory 逻辑减量 `4.362 GiB`），同时 `dlb_wall_max` 提速 `57.53 → 55.01 s`（**`−4.37%`**）。
   - 全程整机 10s 双节点同窗峰值（`6295073`）：`472.54 → 458.65 GiB`（**`−13.885 GiB`**）；`sacct MaxRSS` `183.80 → 179.98 GiB`（`−3.818 GiB`）。
   - 在 14.56 亿粒子本体本身即需 `144 B × 1.456×10⁹ ≈ 195.2 GiB`（不含 arena 空槽与 8 B 指针）的物理下限下，**非粒子常驻与运行期膨胀已压缩到接近纯本仓理论极限**。
3. **计算性能红利（内存优化反而普遍带来提速）**：
   - 粒子瘦身（`296 → 176 → 152 → 144 B`）+ `move/occupancy` 视图统一 + `cellFaces` CSR + 宏观累计裁剪 + 体积加权初分区，显著提升了缓存局部性与通信带宽利用率；
   - 典型提速：§31 在 500w 使 `move −24.1%` / `real −7.14%`（5000w `move −33%`）；§32 使 500w `total_loop −17.9%`；§33 使 5000w 写盘 `−14.57%`（`−167 s`）；§35 `InitialVolumeWeights` 使 500w `real −9.89%`；§36 使 500w `DLB wall max −3.73%`。

---

## 2. 技术体系与各阶段演进脉络

### 2.1 观测基础设施（先定位、零盲改）
- **30A 地址级 VMA 互斥闭环探针**（`dsmcMemProfileVmaTags`，默认关、`NOMEMPROF=1` 下零开销）：直接解析 `/proc/self/smaps`，按 `[start, end)` 地址交集互斥归属到 `shm_mesh`、`arena_blocks`、`occ_ordered`、`move_ordered`、`occ_thread_counts`、`heap` 等桶，实现全 8 rank × 多里程碑 **`checkDiffKiB = 0`（0.000 GiB 误差）**。
- **32A 64-bit `malloc_info` 与流式 `[heap]` 归属**：修复了旧 `mallinfo()` 在 glibc `< 2.33` 上 `> 2 GiB` 的 32 位整数溢出问题，首次将 5000w `[heap]` `49.85 GiB` 精确拆出 `face_inner`（`35.12 GiB`）+ `cell_inner`（`11.70 GiB`）= `93.9%`。
- **33A 写盘分段探针**（`replicatedMeshProcessorWriteProfile`）：精确捕捉 `before_owner_align` → 写盘峰 → `after_output_release` → `after_trim` 全链路 PSS/HWM 与耗时。

### 2.2 四大核心内存战场突破
1. **战场一：粒子对象与占用指针（§23 → §31 → §34 P2 → §35 2B）**
   - `dsmcParcel` 槽位从 **`296 B → 176 B → 152 B → 144 B`**（arena 块 `576 KiB`），通过冷数据指针 `ColdData*`、内联 8 B 振动能 `vibInline_[4]`、常量 `RWF = 1.0` 移出普通槽，在 Cartesian 恒权算例实现 `coldAllocs = 0` 与 `120 B` flat ABI 零回退。
   - 统一 `Cloud::move()` 与 DLB 的输入视图直接复用 `occupancyOrderedParcels_`（§31），彻底消除 `moveOrderedParcels_` `10.75 GiB` 永久双持，并因细胞连续遍历使 `occ_thread_counts` 缺页暴降 `75%–91%`。
   - 同步加固扩展迁移防御：全部 5 处非 flat 接收端 `MPI_Get_count == expectedBytes` 校验、0-cell `MPI_Alltoallv` 哑地址去别名、修复 `noTimeCounter.C` 轴/球对称悬垂引用。
2. **战场二：宏观统计与输出场（§24 → §28 → §29 → §34 P1）**
   - 从全网格冗余转为 owned-only 累计与重分区历史随单元迁移（§24–§28）；
   - §29 裁剪 60/83 个无读者与未启用门控的累计数组（`migratedArrays 61→21`，5000w 实省 `21.8 GiB`、迁移提速 `63%`），并筑牢 `ownedCellWindowPruned` 续算防线；
   - §34 P1 将 17 个宏观输出场改为 owned 紧凑存储 + processor 逐场直写即时释放，5000w 写盘前/写峰直降 **`56.3–57.0 GiB`**。
3. **战场三：网格拓扑与 `processor` 写盘（§22 → §32 → §33 → §34 P3）**
   - §32 在不改 `OpenFOAM-v1706` 前提下构建同序节点共享 `cellFaces` CSR 并全仓替换 `mesh.cells()` 读者，叠加 `tetBasePtIsPtr_` 页共享与 ParMETIS 图释放，5000w 实现 `8/8 ever_built=0`、净省 `21.04 GiB`；
   - §33 根治写盘堆爆涨：`dsmcProcessorCloudWriter`（64 KiB 流式分块写粒子，零 `new passiveParticle` 链表）+ `dsmcProcessorMeshWriter`（复用内存网格仅提取单分区子网，写 `uniform/dsmcProcessorMeshInstance` 防续算错分区）+ 写后 `malloc_trim(0)`，5000w 写峰直降 **`265.39 GiB`**、写后 `[heap]` 降 **`246.17 GiB`**；
   - §34 P3 通过 4a（写前零迁出免重建）、4c-1/4c-2（紧凑构网位图 + owned 查表）、4d-1（常量步长 `nParticles_` 标量化）再压写峰 **`21.88 GiB`**、构网提速 `25%`。
4. **战场四：启动与 DLB 瞬时峰值（§26 → §35 → §36）**
   - 零代码配置实证（§35 B1）：`replicatedMeshInitialVolumeWeights true` 压平初填极比（`4.624×→1.004×`）使最重 rank HWM **`−22.0%`**、`real −9.89%`；`dsmcParcelArenaCompactBetweenBatches true` + 缩批将步 30 节点峰压低至稳态以下；
   - §35 2A（初始 METIS 仅 rank 0 建图）实省 500w 启动 CSR `1.255 GiB`；
   - §36（T4a `globalVWgt` 懒分配释放 + T5a-lite `MPI_IN_PLACE` 单缓冲计数归约）单文件零风险削减 DLB 分区期逻辑缓冲 `−66.63 MiB/rank`（500w OS 实测 `−224.5 MiB` PSS / `−242.3 MiB` cgroup HWM）并使 `DLB wall max` 提速 **`−3.73%`**。

---

## 3. 已排除、撤回与延期方案复盘（避坑资产）

| 方案 | 最终决策 | 实测/架构依据与教训 |
|---|---|---|
| **30B（`occupancyOrderedParcels_` 频繁释放重建）+ 30D（DLB 后 `malloc_trim`）** | **撤回不部署** | 500w `build_occupancy +10.54%`、`real +1.164%`（反复 `clearStorage()` 带来高频缺页）；5000w 步 40 净省仅 `1.76–2.49 GiB/node`（堆释放后迅速反弹），低于门槛。教训：保持 `occupancyOrderedParcels_` 跨步常驻，不要每步释放重建。 |
| **`MALLOC_ARENA_MAX=8`（§31 搭车实验）** | **排除不用** | 5000w 总 PSS 仅净省 `0.859 GiB`（`[heap]` 反弹抵消大半），却因 48 线程锁竞争导致 `real +8.65%`（`+138 s`）。 |
| **4b（DLB `kept` 复用旧表）** | **延期/暂不做** | §35 1B 已实证用零代码 `dsmcParcelArenaCompactBetweenBatches true` + 缩批即可把步 30 节点峰压至低于稳态，单次 DLB 仅增 `+1.37 s`，无需引入高耦合 4b。 |
| **T4b（运行期节点物理字节峰值护栏）** | **延期** | 同构等 rank 节点叠开批间压缩后已无 DLB 峰超稳态问题；强拦截需处理 EMA 覆盖、多 peer 缓冲及“连续否决反向 OOM”闭环（1–3 周）。触发条件：异构节点或首轮迁移再度逼近节点限额时先立影子观测。 |
| **T5a 完整版（分片权重去全网 Allreduce）** | **延期** | 需改遍 EMA、§45 观测、remap 等全表消费者（1–3 周）；在全量网格 + `cellOwner_` + `fullPart` 前提下边际收益有限。 |
| **T5b（remap 稀疏重构）** | **延期** | 复杂度随 MPI rank 数 `P`（而非总核数）增长：`8r×48t` 仅 `37 KiB/rank`，`128r×8t`（1024 核）仅 `1.75 MiB/rank`。仅在纯 MPI 高 `P >= 256` 实测 remap 成为 DLB 主热点时再立项。 |
| **Track B / 32D（`polyMesh::faces_` 节点共享 CSR，`~52.68 GiB`）** | **待审批单独立项** | 必须修改外部 `../OpenFOAM-v1706` 公共库（越出纯本仓红线），但它是 5000w 非粒子内存中仅剩的唯一 `>40 GiB` 单一大项（预估净省 `~47.18 GiB`）。 |

---

## 4. 质量保障、协议放行与可追溯性总结

1. **逐字节与统计双轨正确性**：
   - §29、§31、§32、§33、§34、§35、§36 均执行了单线程确定性逐字节比对（416–1317 文件 `cmp -s = 0`）、续算与 `reconstructPar` 端到端闭环、负样本/异常注入单测（`/dev/full` 满盘截断、PMPI 短收、空分区 0-cell、空字典 checkpoint、比较器自测全拒收）。
   - 多线程 `fastRng` 路径经 `pal` 13 跑 8750 步约化 $\chi^2$ 检验与 500w/5000w 粒子/总能量/碰撞守恒核对。
2. **严格独立评审与显式协议放行（Zero Silent Waivers）**：
   - 每个上线阶段均经 Sol 本地只读 `--review` / `--recheck` 终审把关，所有代码级【挡上线】缺陷均在上线前彻底修复并复验至 **0 代码阻断**；
   - 所有非代码缺陷类口径例外（如 48 线程 `fastRng` 统计抖动、归档证据缺口或免重跑 5000w 机时决策）均经用户决策卡显式签批并固化于对应 `user-waivers.json`：
     - `worklog/log/sec34/r3-closure/user-waivers.json`
     - `worklog/log/sec35/user-waivers.json`
     - `worklog/log/sec36/user-waivers.json`
3. **原子部署与可回滚保障**：
   - §29–§36 全部 7 次生产上线均采用冻结备份 + 幂等回滚脚本 `scripts/rollback-deploy.sh` + `published.sha256` / `published-full.sha256` 校验 + 独立生产冒烟（在计算节点核验 `which`/`ldd`/SHA-256 与实际求解/重构）。

---

## 5. 当前 5000w 剩余内存结构与下一阶段方向预览

在当前线上 **Section 36 r2** 完整栈下，5000w（`48.78M cells / 1.456B particles`，2 节点 × 4 rank × 48 线程）的剩余内存高度集中于三类结构性对象：
1. **粒子本体与指针**（约 `~215–225 GiB`，占总内存 `~60%+`）：`144 B` 槽位（`~195.2 GiB` 活粒子 + arena 块内空槽）+ `occupancyOrderedParcels_` 8 B 指针数组（`~10.85 GiB`）。
2. **外部 OpenFOAM `polyMesh::faces_` 拓扑**（约 `52.68 GiB` = `face_inner 35.12 GiB` + `faces_outer 17.56 GiB`）：纯本仓无法消除，属 Track B 最大单点。
3. **同节点多副本 `replicatedMesh` 固定开销**：随每节点 MPI rank 数线性放大（当前 `4r×48t/node` 为 4 份副本；若切换 `2r×96t/node` 可直接减半，需 A/B 实测 96 线程 NUMA/OpenMP 扩展成本）。

> 详细的生产基线、开关配置模板、运维红线与 Section 37+ 落地路线图，请见配套交接文档：[20261207-memory-optimization-handover-report.md](file:///home/superxcx/code/OpenFoam/OF-1706/hyStrath_dlb/doc/worklog/v2506/endpoint/20261207-memory-optimization-handover-report.md)。
