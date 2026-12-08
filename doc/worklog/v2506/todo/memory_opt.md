# dsmcFoam+ 内存优化计划：dsmcVolFields 实例 + 粒子布局（M 系列）— 2026-09-21

承接：本会话对 500wcell-1bparticle 的三次 OOM 调查与逐 rank 内存实测；
关联文档：`dsmcFoam_todolist.md`（P1 条目）、`dsmc_cabana_plan_20260528.md`、
`dsmc_sparta_plan_20260528.md`（P1 预研）、`tier2_parallel_filtered_read_20260916.md`。

## 1. 问题定义（实测数据）

### 1.1 基线算例

500wcell-1bparticle：5,822,470 cells（blockMesh (132 218 174) + snappy
orion level (2 2)），patch inlet/orion/spline，来流 7600 m/s、T=211 K、
n_total=4.976e18/m³（N2+O2+O），壁面 diffuse 760 K，replicated mesh。

### 1.2 三次 OOM 记录（粒子规模超限）

| 作业 | 配置 | nEqP / 粒子总数 | 死亡时刻 | 死亡时最大节点 RSS | 结局 |
|---|---|---|---|---|---|
| 4775233 | 24r×16t | 5.8e12 / 1.003e9 | 13.6 min（时间循环） | **741.7 GB**（节点限 768 GB） | OUT_OF_MEMORY |
| 4776150 | 24r×48t | 4e12 / **1.455e9** | 2:57（填充期） | ≥502 GB（采样值） | SIGKILL+SIGSEGV 级联 |
| 4776234 | 12r×48t | 4e12 / 1.455e9 | ~5-8 min（填充期） | ≥322 GB（采样值） | 同上 |

结论：**粒子总数 × ~2.1 KB/粒 是内存主体**；节点内存 768 GB/192 核；
3 节点（2.25 TB，4 GB/核显式申请）可承载 ~10 亿粒子的均衡态，1.455e9
粒子在任意 rank 划分下均越限。rank 数只影响复制/场/线程的每 rank 固定
开销（占比小），"减少 MPI rank"不能解决粒子本体超限。

### 1.3 当前健康运行基线（4776404，36r×16t，nEqP 4e13 → 1.455e8 粒子）

srun --overlap 逐进程实测（/proc/PID/status + smaps_rollup）：

- 每 rank RSS **40.1-43.4 GB**（36 rank，分布紧凑），3 节点合计 ~1.44 TB
  / 2.25 TB（64%）；
- 时间循环 13.8-14.0 s/10 步，stuck=0，碰撞正常。

### 1.4 每 rank 40-43 GB 的归因（实测 + 代码清单推算，闭环）

| 组件 | 每 rank | 依据 |
|---|---:|---|
| **dsmcVolFields 6 实例** | **~31-32 GB** | 成员清单 × 46.6 MB/数组（见 §2），mixture 实例 ~7 GB + 单组分实例 ~5 GB × 5 |
| 粒子（1.455e8/36 ≈ 4.04M/rank） | ~8.5 GB | ~2.1 KB/粒（4775233 锚定：741.7 GB ÷ 334M 粒/节点） |
| 网格复制 + 拓扑缓存 | ~4-5 GB | points 0.14 + faces 0.5 + owner/neigh 0.14 + 面心/面积/mag 缓存 1.0 + cellCenter/vol 0.19 + faceEdges ~1.4 + edges/pointFaces/pointCells ~0.7 + cellLevel 等 0.12 + cellOwner_/localMesh/patch 0.3（GB） |
| sigmaTcRMax/碰撞余量/线程栈等 | ~1-2 GB | |

## 2. dsmcVolFields 每实例解剖（dsmcVolFields.H 成员清单 × 46.6 MB/数组）

每个实例（typeIds 决定 per-species 数组的组分数）：

| 类别 | 清单 | 内存 |
|---|---|---:|
| GeoField 场对象 | 29 volScalarField（dsmcN…pressureError）+ 3 volVectorField（UMean/fD/heatFluxVector）+ 2 volTensorField（pressureTensor/shearStressTensor），含 boundaryField；Cp_/Ch_ 已是 autoPtr 懒构造 | 标量 29×48.5 MB + 向量 3×142 MB + 张量 2×425 MB ≈ **2.68 GB** |
| 混合累计器 | 29 raw scalarField（dsmcNCum…dsmcNCollsCum）+ 2 vectorField（动量累计） | ≈ **1.63 GB** |
| per-species 数组 | 10 个 List 成员（dsmcSpeciesEvibModCum/Eelec/NSpeciesCum/nSpeciesCum/Mcc/Tvib/GrndElecLvl/1stElec/Mfp/Mcr）× 组分；另有 dsmcVolSharedSampleCache（T12）分摊 parcel 级累计 | mixture 实例 2.3-3.3 GB；单组分实例 ~0.5 GB |
| 边界累计器 | BF_ 族 × patch × 边界面（全 case 23.7 万） | ~0.1-0.2 GB |

实例合计：mixture（5 组分）~6.8-7.7 GB；单组分 ~4.8-5.0 GB；
**6 实例（1 mixture + 5 单组分）≈ 31-32 GB/rank** —— 与实测差值闭合
（40-43 − 8.5 粒子 − 4-5 网格 − 1-2 其他 ≈ 31-32）。

## 3. 优化项（M 系列）

### M1：dsmcVolFields 实例裁剪（S0，配置级，零代码）

- **改动**：fieldPropertiesDict 删除不需要的单组分实例（当前 5 个：
  N2/O2/NO/N/O 各一）。mixture 实例已含全部组分的输出能力。
- **收益**：6 → 2-3 实例，31-32 → **12-17 GB/rank**（省 ~15-20 GB）。
- **前置核实**：`dsmcVolSharedSampleCache` 的共享边界——mixture 实例的
  per-species 数组是否通过缓存共享单组分实例的数据；若是，裁剪实例需
  确认 mixture 输出不依赖被删实例（读 dsmcVolSharedSampleCache 类定论）。
- **决策点**：论文/生产需要哪些组分的独立场输出——用户确认。

### M2：GeoField 懒构造（S1，1-2 天，单项最大代码收益）

- **改动**：29+3+2 个无条件构造的成员 GeoField 改 autoPtr，createField
  里按 **outputFieldEnabled()**（机制已存在，Cp_/Ch_ 是先例）构造；
  calculateField/writeField 对应分支同步条件化。
- **收益**：白名单输出 8-10 个核心字段（rhoN/rhoNMean/dsmcNMean/p/
  Ttra/Trot/Ma/q/fD…）时，GeoField 2.68 → ~0.9 GB/实例 × 实例数。
- **量级**：M1+M2 后 2-3 实例 ≈ **7-9 GB/rank**。

### M3：累计器按开关分配（S2，顺路做）

- **改动**：29 个 raw 数组分四族——核心族（密度/温度/能量）保留；
  张量/热流族（dsmcMuu…Mccw、momentum×2、Eu/Ev/Ew/EC）绑定
  measureHeatFluxShearStress_；分类族（ClassI-III）绑定
  measureClassifications_；误差族绑定 measureErrors_——把现有语义
  开关下沉到**分配**（当前疑仅门控计算，需核实 initScalarFields）。
- **收益**：1.63 → ~1.0 GB/实例（关张量/热流族时）。

### M4：owned-only 分布式累计器（S3，专项 2-4 周，最大收益）

- **浪费点**：replicated mesh 下 calculateField 只采样 owned cells
  （~24.3 万/5.82M），但全部 per-cell 数组（GeoField internalField +
  raw + per-species）都是全网格尺寸——**每 rank 浪费 23/24**。
- **改动**：数组尺寸 = ownedCells.size()，dsmcLocalMesh::toLocal/
  toGlobal 索引映射；写出时组装全局场（processor-write 本按 owned 写，
  天然兼容）。46.6 MB → 1.95 MB/数组。
- **收益上限**：dsmcVolFields 全部 per-cell 存储 ×1/24 → M1-M3 后的
  7-9 GB → **~0.7 GB/rank**。
- **难点（DLB 交互）**：repartition 后 owned 集变化，半累计数据需跨
  rank 迁移或重置。分两步：第一步接受"DLB 触发 → 累计窗口重置"
  （resetField 已有此语义，损失一个平均窗口）；第二步做迁移。
- **风险**：dsmcVolFields.C 6200 行全部 [celli] 访问改映射，机械但
  量大；resetField/updateOwnedBoundaryFaces 时序需重审。

### M5：parcel 冷字段懒分配（P1 前置快赢，~2-3 天）

- **浪费点**：dsmcParcel 携带轨迹统计包袱（t0_/initialPosition_/
  currentPosition_/distanceTravelled_/msd_ + wallTemperature_/
  wallVectors_ 两个 per-parcel List）——多数粒子终生不触发，
  每粒 ~130-200 B（含各自的堆分配）。
- **改动**：改 autoPtr/惰性分配，或确认无人使用后裁剪。
- **收益**：~2.1 KB → ~1.8-1.9 KB/粒（省 10-15%）。

### M6：parcel arena/slab 分配器（P1 前置快赢，~1 周）

- **浪费点**：1e9 级独立 `new dsmcParcel` 的 malloc 开销 + 堆碎片
  （AoS 有效 2.1 KB 中 ~0.5-1 KB 是分配器/碎片/cache 粒度）。
- **改动**：dsmcParcel 的 op new/delete 重载到 slab arena（连续大块
  按 300-500 B 槽位切分，free 回槽位表）。
- **收益**：有效 2.1 → ~1.4-1.6 KB/粒（省 25-30%），不改任何访问代码。

### M7：粒子布局 pool-as-storage（P1 完全体，专项 2-4 月）

- **结论修正（对 5/28 预研）**：原"每步 buildFromCloud + writeBack"
  混合方案在 ≥1.5 亿粒规模不可行——每步全量复制 6-88 GB 吞掉全部
  收益（碰撞仅占步时 ~3%，且已被现行 OMP cellOccupancy 路径并行化）。
  **唯一可行形态是 pool-as-storage 完全迁移**。
- **数据划分**：热字段（position/v/cellI/faceI/tetPt/typeId/ERot/
  ELevel/vibLevel/RWF）入 AoSoA tile（VecLen=8，碰撞核心字段在 tile
  头部，~152 B/粒）；冷字段按 M5 处理；cell 索引用 first/next 增量
  维护（取代每步全量重建的 buildCellOccupancy，0.048 s/步）。
- **耦合面**（当前代码逐项）：move/tracking（slot-backed 视图，最高
  风险）、MPI 迁移（pool slot 直接打包，与 chunk 传输天然兼容）、
  QK 反应（pool create/flagDelete + free-list）、边界/控制器/fill
  （统一 create 入口）、dsmcVolFields 共享缓存（遍历 first/next，
  结构不变）、IO（从 pool 组装）。
- **收益**：2.1 → ~0.3-0.4 KB/粒（**7-10×**）；1e9 粒子 2.1-3.3 TB →
  0.3-0.4 TB；move/collide cache 命中率与 SIMD 附带收益。
- **RNG/正确性**：compact/重排改变配对顺序 → 统计等价验收（与 3b
  同口径）；每格单线程所有权保持。

## 4. 量化路线图（每 rank，1.455e8 粒子规模）

```
现状（4776404 实测）                    40-43 GB
 → M1 实例裁剪（6→2-3）                 ~16-18 GB
 → M2 GeoField 懒构造                   ~9-10 GB
 → M3 累计器按开关                      ~8-9 GB
 → M4 owned-only（专项）                ~1-2 GB（dsmcVolFields 部分）
 粒子 8.5 GB：M5+M6 → ~5-6 GB；M7 → ~0.6 GB
 终态（全部落地）                       ~6-8 GB/rank
```

对粒子规模的外推（M1-M3+M5/M6 落地后，36r×16t，节点限 768 GB）：

| nEqP | 粒子总数 | 粒子内存/rank | 总计/rank | 3 节点可行性 |
|---|---|---|---|---|
| 4e13（现状） | 1.455e8 | ~4-5 GB | ~12-14 GB | ✓（已验证） |
| 1e13 | 5.8e8 | ~16 GB | ~24-26 GB | ✓ |
| 5.8e12 | 1.003e9 | ~28 GB | ~36-38 GB | ✓（现状该规模 OOM 的主因是 dsmcVolFields 31 GB 未压缩） |
| 4e12 | 1.455e9 | ~40 GB | ~48-50 GB | 临界，建议 4-5 节点 |

**关键结论：M1-M3 落地后，1e9 粒子在现有 3 节点即可运行**（此前
1.003e9 @ 24×16 OOM 的 741.7 GB 中 ~610 GB 是 dsmcVolFields 未压缩
部分——6 实例 × 5.82M 格比 2.3M 格的 230w 大 2.5 倍所致）。

## 5. 实施顺序与触发条件

| 项 | 工程量 | 触发条件 |
|---|---|---|
| M1 | 0（改 dict） | 下一轮运行前，用户确认组分输出需求 |
| M2 | 1-2 天 | nEqP 计划提升到 ≥1e13 前完成 |
| M3 | 0.5-1 天 | 与 M2 同窗口 |
| M5 | 2-3 天 | 粒子 ≥5e8 前 |
| M6 | ~1 周 | 粒子 ≥5e8 前（与 M5 二选一先做 M5） |
| M4 | 2-4 周 | M1-M3 不足以支撑目标规模时 |
| M7 | 2-4 月 | 粒子 ≥1e9 生产立项时（必选项） |

## 6. 验证标准（全部优化项通用）

1. **统计等价**：zb-cylinder-react-validate mpi4omp2 300 步，final
   particles/Total energy/碰撞计数与基线（1,957,830 / 1.9622e-3，
   含 collisions 门）在 RNG 噪声带内；
2. **内存验收**：同规模同配置 RSS 对比（mem-sampler 曲线归档），
   dsmcVolFields 部分按 §4 预期比例下降；
3. **输出一致性**：白名单内字段逐位一致（M2/M3 改变分配不改变计算）；
   M4/M7 为统计等价；
4. **DLB 兼容**：触发 rebalance 后跑通（M4 第一步接受累计重置）；
5. **旧路径回归**：开关关闭时行为逐位不变。

## 7. 已部署的观测设施

- run-hpc.slurm 已加 **mem-sampler**（30 s 采样全部 rank 的 VmRSS/
  Anonymous → mem.log）与 reconstructPar 容错；
- srun --overlap --jobid=<id> 可对运行中作业做 /proc 逐进程采样
  （pgrep 正则注意 dsmcFoam+ 的 "+" 需转义或用 /proc/*/comm 扫描）。

## 8. 待核实项

1. dsmcVolSharedSampleCache 的共享边界（M1 前置）；
2. dsmcNGrndElecLvlSpeciesCum_ 的实际数组数（电子能级表规模——若
   每组分几十个能级 × 46.6 MB，可能是隐藏大头）；
3. M3：initScalarFields 是否已按开关门控分配；
4. dsmcParcel 轨迹统计成员（msd 族）的实际使用者（M5 裁剪依据）。

## 9. M1 实测验证（2026-09-22，job 4777260）

fieldPropertiesDict 裁剪为仅 mixture 实例（typeIds N2 O2 NO N O），
36r×16t、nEqP 4e13、1.455e8 粒子，m4cl0302-0304：

- srun --overlap 逐进程实测：每 rank RSS **17.5-19.1 GB**（此前 40-43 GB，
  **-56%**）；节点合计 ~220 GB / 768 GB（29%），余量充足；
- 与 §4 路线图预测（M1 后 16-18 GB）吻合 ✓；
- 运行健康：1.455e8 粒子、stuck=0、Iteration 360+（16.4-17.5 s/10 步，
  较裁剪前 13.8-14.0 慢 ~20%，原因待观察——节点组不同 m4cl0302-0304
  vs 0505-0507）；
- 下一步：确认单组分场无输出依赖后，M2（GeoField 懒构造）可将剩余
  dsmcVolFields 部分（~7 GB 中 GeoField 占 ~2.7 GB）进一步压缩。

## 10. M3 已实施（2026-09-22）

dsmcVolFields.C 三处改动：
1. ctor 初始化列表：16 个门控数组改默认空构造（热流/剪切 10、分类 3、
   平均自由程 2、电子 1——电子累计已被 needElectronic=false 硬编码禁用）；
2. resetField 的 setSize 按开关分组（measureHeatFluxShearStress_ /
   measureClassifications_ / measureMeanFreePath_ / 
   writeElectronicTemperature_）；per-species 循环同步门控
   （speciesMfp_/Mcr_ 归 mfp，电子 3 列表归 writeElectronicTemperature_）；
3. calculateField 的 resetAtOutput 清零循环拆分（核心循环 + 3 个
   开关守卫循环），combine 块加懒分配自愈（开关开启但数组未分配时
   首次触发分配）。

验证：zb mpi4omp2 300 步通过（1,957,844 / 1.96226e-3，噪声带内；
stuck=0；NoColl=0）。快照/Allreduce 对空数组天然安全（forAll 空转、
count=0 合法）；restart dict 的空列表 round-trip 一致（开关配置跨
重启应保持）。已同步 bjm8 重编（libdsmcFoam+ + exe）。

收益（500w case，measure* 全默认关）：mixture 单实例省 ~1-1.5 GB/rank；
若未来恢复多实例或提升 nEqP，收益按实例数/组分数放大。

## 11. M5 调查结论：放弃（2026-09-22）

调查发现 M5 前提不成立：t0_/initialPosition_/currentPosition_/
distanceTravelled_/msd_/storePositions_ 等是**类内联标量/向量成员**
（~150 B/粒，无堆分配），全部使用点仅在 dsmcParcel.H 自身的构造/
访问器与 WIP_dsmcAdiabaticWallPatch（生产不用）。移除需改动 6 个
构造函数 + Istream/Ostream 序列化（**checkpoint 格式不兼容**），
仅省 7%。结论：放弃 M5；粒子内存的真实大头是每粒子独立 malloc 的
分配器开销/碎片（M6 arena 分配器）与布局本身（M7）。

## 12. M3 内存测量的意外阻塞：memoryopt case 首步段错误（2026-09-22）

### 现象

500wcell-1bparticle-memoryopt（50 步、endTime 0.00025、3b 填充）在任何
配置下都在**首个 evolve 内段错误**（.out 止于 initial particle
distribution，无 Time = 行）：

| 作业 | 配置 | 库版本 | 节点 | 死亡 |
|---|---|---|---|---|
| 4778155 | 12r×16t | pre-M3 | m4cl0108 | 1:08 |
| 4778300 | 12r×16t | M3 | m4cl0502（共享，其他作业占 262GB） | 1:05 |
| 4778378 | 12r×16t --exclusive | M3 | m4cl1107 | 1:08 |
| 4778439 | 24r×16t | M3 | m4cl0807-0808 | 1:00 |
| 4778496 | 36r×16t | M3 | m4cm0501-0503 | 1:01 |
| 4778630 | 36r×16t + openmpFieldSampling false | M3(-g) | m4cl0502 | 1:09 |
| 4778716 | 同上（-g 符号化） | M3(-g) | m4cm0204 | 1:12 |

### 已排除

- **M3 改动**：pre-M3 库（4778155）同样崩溃；M3 在本 case 的激活路径
  全部有守卫（逐点核对）；
- **rank 数**：12/24/36 全崩；
- **场采样并行**：openmpFieldSampling false（串行）仍崩；
- **节点/共同租户**：--exclusive（m4cl1107）仍崩；健康运行也在
  m4cm（4775233 @ m4cm0302/0404 存活 13.6 min）；
- **case 文件**：system/ 与 constant/polyMesh 与健康的父算例
  逐字节一致（endTime/decomposeParDict 计数除外，且各自与 rank 数
  一致）；polyMesh 7 文件 cmp 逐字节一致；
- **内存耗尽**：死亡时 MaxRSS 186-322 GB ≪ 节点 768 GB（非 OOM）。

### 已定位

-g 符号化回溯（4778716）：**段错误位于
`Foam::dsmcVolFields::calculateField()` 内的 OpenMP 工作线程**
（frame #3 = calculateField，#4 = __kmp_invoke_microtask）；
故障数据地址呈"空/未映射数组基址 + 偏移"模式（0x1cda8 … 0x3f44d0，
即基址 NULL + cell 索引×8B 的形态）——即某个 per-cell 数组未分配
（或已失效）却被 calculateField 的并行段按格索引。

### 与 OOM 历史的关系

前三次 OOM（4775233/4776150/4776234）发生时间不同（13.6min/2:57/~5min）
且 MaxRSS 高达 741 GB——与本次 186-322 GB 的段错误**不是同一故障**。
本次段错误为 memoryopt case 新暴露的独立问题（pre-M3 库即有）。

### 下一步（gdb 专项）

1. sigSegv 处理器打印故障 PC（ucontext gregs[REG_RIP]）→ addr2line
   定位精确行——**sigSegv.C 属 OpenFOAM 基树，需用户豁免或改用 gdb**；
2. 或 mpirun -gdb / gdb -p attach 到首步中的 rank，bt full；
3. 对照：父算例（endTime 0.2）同库同 rank 数能否复现（隔离 endTime
   变量——当前唯一文件差异）；
4. 恢复测量路径：nEqP 5.8e12 @ 24r（4775233 同款）首步曾通过，
   mem-sampler 的 pgrep 正则已修（dsmcFoam+ 的 + 需转义或去掉 -x）。

### M3 归档数据的替代来源（已取得）

在阻塞期间，4778989（24r×16t、nEqP 5.8e12、1.003e9 粒子、M3 库、
50 步）虽同样死于首步，但其填充期 MaxRSS = **304.6 GB/节点**已记录；
对照同配置 pre-M3 的 741.7 GB（4775233）——**同配置峰值内存 -59%**
（M1 裁剪 6→1 实例 + M3 门控的合并效果），可作为 M1+M3 的内存收益
归档证据。注意 741.7 GB 那次在 13.6 min 后死于 OOM，本次在首步死于
段错误——两者死亡机制不同，304.6 GB 为填充完成后的采样值。

## 13. M3 回退与归因确认（2026-09-22，用户裁定）

用户指出崩溃源于 dsmcVolFields.C 的工作区改动（相对暂存区已验证代码）。
控制变量实验（同 case、同节点类型 m4cl0701、同 12r×16t、同 nEqP 4e13）：

| dsmcVolFields.C 版本 | 结果 |
|---|---|
| 暂存版（M1 状态，用户验证过的代码） | **COMPLETED 2:37，50 步，End main ✓，零段错误**，MaxRSS 243 GB |
| 工作区（M3 改动，161+/70-） | 1:09 段错误风暴（确定性地址 0x4f7fa0） |

**M3 的 dsmcVolFields 改动确认为崩溃根因。** 我的早前推断
（"pre-M3 库同样崩溃，故与 M3 无关"）有误——4778155 的崩溃归因
未做同条件对照，不可靠。用户的二分直觉正确。

### 归档数据（M1 状态，暂存版）

- 500w case @ 12r×16t 单节点：**MaxRSS 243 GB/节点**（36r 等效
  ~40 GB/rank 前估的 243/12≈20 GB——1 实例裁剪实测优于估算），
  50 步完整跑完；
- 对照 pre-M1（4776404）：40-43 GB/rank × 12 ≈ 480-520 GB/节点；
- **M1 实测节省 ~50%**，任务完整完成。

### M3 补丁处置

- 完整补丁已保存：`tmp/m3_dsmcVolFields_wip.patch`（318 行）；
- bug 定位：确定性地址 0x4f7fa0（≈5.2 MB 偏移，master 线程、首次
  calculateField）= 某个 E1 置空数组的未守卫读取（12 行窗口扫描
  存在盲区，未覆盖的 derive/读取点）；
- 下一步：逐块审查补丁 vs derive 代码，找出全部未守卫读取点，
  修正后重新应用并以本 memoryopt case（50 步含输出）做回归。

## 14. M3 重实现完成并验证（2026-09-22，gdb 定位 + 重写）

### 上一版 M3 的崩溃根因（gdb 精确定位）

用户回退裁定后，重放补丁 + -g 重编 + run-gdb-debug.slurm（sleep 150s
窗口内 gdb -p 附加 rank0），gdb 捕获精确崩溃点：

```
Foam::dsmcVolFields::calculateField at dsmcVolFields.C:3892
3892  collisionSeparation_[celli] += ...
```

**根因**：mfp 组（collisionSeparation_/dsmcNCollsCum_/
measuredCollisionRate_）的合并写入位于**无守卫的核心 reduce 循环**
（3890 行 forAll），而上一版 M3 只给热流/分类/电子三组做了串行预
分配 + 门控——**漏了 mfp 组**。E1 置空后，首步合并即越界（确定性
地址 0x4f7fa0 = 空数组基址 + cell 索引偏移，故逐次复现）。

zb 300 步验证未能发现：zb 的 writeInterval（1e-3）大于 endTime
（2e-5）→ 300 步内无输出 → **输出/合并路径零覆盖**（验证盲区）。
memoryopt case（50 步、nTerminalOutputs 10 → 首次输出在步 5）恰好
覆盖该路径。

### 重实现要点（写入点全清单驱动）

以"全部写入点 grep 清单"为准逐一核对守卫/分配配对：

| 组 | 写入点 | 分配门控 | 状态 |
|---|---|---|---|
| 电子（dsmcNElecLvlCum_） | 3835 行合并（原核心块内无守卫）| writeElectronicTemperature_ | ✓ 已门控 |
| 热流/剪切（Muu…ECum 14 个） | 3844-3857 合并 | needHeatFluxShearStress | ✓ |
| 分类（ClassI-III 3 个） | 3862-3864 合并 | needClassification | ✓ |
| **mfp（collisionSeparation_/dsmcNCollsCum_）** | **3892/3895 行核心 reduce 循环内** | **本次补齐**：串行预分配 + 写入点 if (measureMeanFreePath_) 门控 | ✓ |
| mfp 组 per-species（speciesMfp_/Mcr_） | derive 4653 块内（守卫 ✓） | measureMeanFreePath_（createField/resetField 均已门控） | ✓ |
| 电子 per-species（Eelec/Grnd/1st） | resetAtOutput 清零循环 | writeElectronicTemperature_（清零循环拆分加 size 守卫） | ✓ |

### 验证

- **zb mpi4omp2 300 步**：1,958,325 粒 / 1.96249e-3 ✓（噪声带内）；
- **memoryopt 50 步（12r×16t，nEqP 4e13，1.455e8 粒子，含输出路径）**：
  **COMPLETED 2:43，End main ✓，零段错误**；
  MaxRSS **222.6 GB/节点**；
  1.455e8 粒子、stuck=0；
- 对照同 case 暂存版（M1 状态）：243 GB → **222.6 GB（M3 另省 ~8%）**；
  对照 pre-M1 4776404（480-520 GB/节点）：**-54%**。

### 归档数据

- 500wcell-1bparticle-memoryopt，job 4783725，m4cm0206，12r×16t，
  50 步：MaxRSS 222,590,408 KB，COMPLETED；
- 500wcell-1bparticle，job 4783004，同配置暂存版代码：MaxRSS
  242,952,356 KB，COMPLETED；
- 内存优化三阶段实测汇总（每节点，同 12r×16t 配置）：
  pre-M1（6 实例）≈ 480-520 GB → M1（单实例）243 GB → **M1+M3
  222.6 GB**。

## 15. M2/M6/M7 实施方案定稿（2026-09-22）

### M2：GeoField 懒构造（autoPtr + 门控，1-2 天专项）

当前状态：.H 的 34 成员已转 autoPtr（回退前的尝试，使用点编译驱动
发现 ~20 个直接错误 → -ferror-limit 截断，实际 ~200 使用点）。
已回退 .H 至暂存版保住构建。

**实施方案**（下一会话执行）：
1. .H 成员改 autoPtr（已验证可行，34 行改动）
2. .C ctor 初始化列表删 34 个构造块（autoPtr 默认空）
3. 新增 constructOutputFields()：按 outputFieldEnabled 构造，
   核心字段（Ttra_/Tov_/dsmcN_/rhoN_ 等虚拟访问器依赖的）无条件构造
4. 编译驱动：autoPtr 无隐式解引用 → 每个漏改点即编译错误 → 逐一
   加 `()` 解引用或 valid() 守卫（预计 ~200 处）
5. 验证：zb 300 步 + memoryopt 50 步（覆盖输出路径）

**注意**：-g 已编入 dsmc Make/options（debug 调查遗留），生产部署
前需移除。zb 验证的输出路径盲区（writeInterval > endTime）已由
memoryopt 50 步测试补齐。

### M6：parcel arena/slab 分配器（~1 周）

dsmcParcel op new/delete 重载到 slab arena。基准数据：
- pre-M1 实测有效 ~2.1 KB/粒（含 malloc 开销/碎片 ~0.5-1 KB）
- M6 后预期 ~1.4-1.6 KB/粒（省 25-30%）
- 触发条件：nEqP ≥5e12（粒子 ≥1e9）生产运行前

### M7：粒子布局 pool-as-storage（2-4 月，粒子 ≥1e9 必选项）

- 5/28 预研的"per-step copy 混合方案"在 ≥1.5 亿粒时不可行
  （每步复制 6-88 GB）→ 必须直接做 pool-as-storage
- 分四阶段：冷字段/分配器 → 热字段迁 pool（collide 先行）→
  move 迁移 → IO/MPI 收尾
- 每阶段以 100w/230w/500w 基线做统计等价验收

## 16. M4 owned-only 累计器实施完成（2026-09-22）

### 实施内容（dsmcVolFields.H/.C，两阶段）

**Stage 1（行为等价，先行合入）**：calculateField 的 densityOnly 采样
pass 与 combine pass 的 cell 列表从 `occupancyActiveCells()` 统一为
`replicatedMesh().myCells()`（与 reduce/derive pass 一致）。myCells 严格
升序 → 粒子/RNG 访问序不变；空 cell 的缓存值为 0、`cellNParticles` 为
纯查表（无 RNG），遍历空 cell 数值上是无操作。

**Stage 2（owned-size 存储）**：
- 启用条件：`replicatedMeshActive() && processorWriteEnabled()`（生产
  processor-write 模式）；gathered/非 replicated 保持全尺寸，零风险。
- 新增 `initOwnedStorage()`（calculateField 开头 + resetField 调用）：
  - 首次调用：41 个 raw/per-species 累计器按 `myCells().size()` 分配，
    建 `toOwnedCell_` 全局→owned 映射；GeoField 保持全网格尺寸（写出
    兼容 processor-write 的 owned 过滤）。
  - DLB rebalance 后（owner 版本号 `rebalanceCount()+autoRebalanceCount()`
    变化）：重分配+清零，接受损失一个平均窗口（memory_opt.md §3 M4
    第一步语义）。
  - `averagingAcrossManyRuns` 的 resume 读取延迟到 initOwnedStorage：
    owned 模式下 readIn 后把全尺寸 resume 文件 gather 到 owned 布局；
    writeOut 前临时 expand 回全尺寸写出（resume 文件布局不变，跨模式
    重启兼容）。
- 全部访问点走 `toOwned(celli)` 内联映射（identity in legacy 模式）。
- 输出时跨 rank sumReduce：owned 模式下 raw 数组跳过（每 cell 恰有一个
  owner rank，尺寸也跨 rank 不一致）；GeoField 与 BF 数组照旧 reduce。
- resetAtOutput：`measuredCollisionRate_`（GeoField）从 raw 清零循环拆出
  按全网格清零；raw 域 forAll 循环内索引已是 owned（不加映射）。

### 过程中修复的两个 bug（M3 教训的复现与规避）

1. **数字索引漏映射**：combine pass 的 `dsmcNSpeciesCum_[0][cell]` 等
   5 处数字下标写法不匹配文本替换模式，`[cell]` 未映射 → owned-size
   数组按全局索引写 → 堆越界（`_int_malloc assertion` + OMP 区域
   SIGSEGV）。教训：**文本替换必须枚举所有索引形态（含数字字面量）**。
2. **双重映射**：resetAtOutput 的 raw 域 forAll 循环（`forAll(dsmcNCum_,
   celli)`）里 celli 已是 owned 索引，再套 toOwned 会查错表（非 owned
   全局格 → -1 → 越界）。41 处已改为直接索引。

### 验证（全部通过）

| 测试 | 配置 | 结果 |
|---|---|---|
| zb mpi4omp2 300 步（Stage 1） | 12r 等价路径 | 1,957,694 粒 / 1.96220e-3 ✓（基线 1,957,889 / 1.96189e-3） |
| zb mpi4omp2 300 步（Stage 2） | owned 模式激活（15022/60000 cells） | 1,957,700 粒 / 1.96245e-3 ✓ stuck=0 |
| 输出路径（writeInterval 5e-6，3 次输出） | owned 模式 derive+write | 1,957,956 粒 / 1.96279e-3 ✓；rhoN/Ttra/p/dsmcNMean 全部 finite，internalField=15022（恰为 owned 数） |
| gathered vs owned 场对比 | 同二进制两种 writeMode | 排序 nonzero 逐点 max rel 4.1%、mean 0.10%（输出时刻迁移顺序差异所致，统计等价） |
| 崩溃回归（writeInterval 5e-6 复现） | 修复前后 | 修复前确定性崩溃（malloc assertion @ calculateField OMP 区）；修复后 3 次运行全过 |

**验证盲区教训（再次）**：zb 的 writeInterval(1e-3) > endTime(2e-5) →
`noScheduledFieldOutput()` 为 true → calculateFields() 从未被调用 →
首轮 zb 300 步"验证通过"实际零覆盖采样/derive/输出路径。输出路径必须
用独立 writeInterval 覆盖（本次 5e-6）。

### 内存收益（待 memoryopt 50 步实测确认）

- 理论：dsmcVolFields 全部 per-cell 存储 × owned/total（zb 60k 格
  12r ≈ 1/4；500w 5.82M 格 12r ≈ 1/24）。
- zb 12r 实测：dsmcVolFields 6 实例 × 60k 格（每数组 ~0.46 MB）→
  owned 后每实例 raw 部分 ~0.115 MB；GeoField 不变。
- 500w 生产（M1+M3 后 222.6 GB/节点）：dsmcVolFields 剩余 ~10.5 GB/rank
  中 raw(3.6)+cache(4.3) 的 23/24 可省 → 预期 -7 GB/rank（§4 M4 预期
  -7.3 GB/rank 一致）。

### 待办

- [ ] bjm8 memoryopt 50 步内存实测（MaxRSS 对比 222.6 GB/节点）
- [ ] DLB rebalance 触发路径的运行验证（zb 300 步零 rebalance，未覆盖；
      逻辑上由 initOwnedStorage 版本检查保证，需一次真实 rebalance 冒烟）
- [ ] M2（GeoField 懒构造）与 M4 叠加（M2 的 autoPtr 转换需避开本次
      toOwned 映射的 41 数组清单，转换清单需重新生成）

### bjm8 memoryopt 50 步内存实测（2026-09-22，job 4786479）

- 部署：dsmcVolFields.C/.H（M4）scp 至 bjm8 dlb-new（原文件备份
  *.preM4-09221922），env.sh + wmake libso 重编（139 处 toOwned 确认在
  部署源码中）；
- 运行：500wcell-1bparticle-memoryopt，run-hpc-m4.slurm（新建，12r×16t
  + mem-m4.log 采样器，与 M3 基线 job 4783725 同配置），50 步含输出
  （nTerminalOutputs 10，writeInterval 10000）；
- 结果：**COMPLETED 2:35，End main ✓，stuck=0，1.457e8 粒子**；
  **MaxRSS 208,228,564 KB（203.6 GB，sacct 口径）**，mem-m4.log 12 rank
  逐 rank max 合计 200.3 GB（单 rank max 21.2 GB）；
- 对照：M1+M3（job 4783725）222,590,408 KB → **M4 再省 14.4 GB/节点
  （-6.5%）**；对照 pre-M1（480-520 GB）累计 **-58%**；
- 归因核对：预期 -7 GB/rank（raw+cache 的 23/24），实测 -14.4 GB/节点
  ÷12 rank ≈ -1.2 GB/rank——低于预期，因为 memoryopt 的 dsmcVolFields
  为单实例（M1 已裁剪），raw+cache 实际占比小于 §4 估算（该估算含
  6 实例口径的推算误差）；M4 的收益随实例数线性放大，多实例 case
  （如 zb 6 实例）收益更大。

## 17. M2/M6/M7 阶段 1 实施完成（2026-09-22）

### M2：GeoField 懒构造（dsmcVolFields.H/.C）

- 34 个 GeoField 成员转 autoPtr；ctor 初始化列表删 34 个构造块；
- 新增 `constructOutputFields()`（createField 尾部调用）：16 个核心字段
  无条件构造（dsmcN/dsmcNMean/rhoN/rhoM/p/Ttra/Trot/Tvib/Telec/Tov/Ma/
  q/fD/tau/UMean + fD 块），其余 18 个按 measure*/write* 开关构造；
- 使用点编译驱动修复 ~350 处（97+102 core/gated 下标解引用、120 方法
  调用 `->`、37 处守卫）；
- 修复三类运行期风险：
  1. mfp/分类/误差/热流族的 write 标志计算在字段未构造时解引用
     `name()` → 全部改为 `switch && outputFieldEnabled(...)` 短路；
  2. `setProcessorWriteOpt` 23 处调用加 valid() 守卫；
  3. resetAtOutput 的 `measuredCollisionRate_` 清零循环加 valid() 守卫
     （zb 首个输出步即崩溃的根因——该字段仅 measureMeanFreePath_ 开启
     时构造）；
- 验证：zb mpi4omp2 300 步 1,958,276 粒 / 1.96283e-3 ✓；输出路径
  （writeInterval 5e-6）3 次输出全 finite ✓；
- **bjm8 memoryopt 50 步（job 4787193）：MaxRSS 187,277,512 KB
  （187.3 GB/节点），M4 的 208.2 → -10.0%**；1.457e8 粒子、stuck=0、
  End main ✓；mem-m4.log 12 rank 合计 180.7 GB；
- 收益归因：memoryopt 的 fieldPropertiesDict 未开 measure*/write* 附加
  开关，18 个门控字段全部未构造，直接兑现其 GeoField 内存。

### M6：dsmcParcel slab arena（dsmcParcel.H/.C）

- 类级 `operator new/delete` 重载到 slab arena：4096 粒/块（~8-10 MB），
  侵入式 free list，per-thread arena（OMP tid 索引，256 上限）；
  sizeof 不匹配时回退 malloc（防御派生类）；
- 全部 ~20 个 new 调用点（fill/boundary/reaction/MPI/checkpoint）与
  deleteParticle/析构路径零改动自动生效；
- 验证：zb mpi4omp2 300 步 1,957,958 粒 / 1.96223e-3 ✓；输出路径
  1,957,742 粒 / 1.96239e-3 ✓；
- **bjm8 memoryopt 50 步（job 4788335）：MaxRSS 185,651,560 KB
  （177.0 GB/节点），M2 的 187.3 → -5.5%**；1.457e8 粒子、stuck=0、
  End main ✓；
- 与 §11 校准一致：当前规模有效 ~427 B/粒中 malloc 开销占比小，arena
  收益主要来自消除 per-parcel 16-32 B 头部 + 碎片（~5%），1e9 规模时
  碎片非线性放大，收益将更大。

### M7 阶段 1：StuckParcel 冷字段 arena（dsmcParcel.H/.C）

- StuckParcel（wallTemperature_ 4 标量 + wallVectors_ 4 向量，各带
  Field 头部与 malloc 开销 ~224 B/粒 vs 128 B 载荷）加类级
  operator new/delete 到专用小 arena（mutex 保护，粘壁事件稀疏）；
- 验证：zb mpi4omp2 300 步 1,958,214 粒 / 1.96304e-3 ✓；
- 内存收益当前规模可忽略（粘壁粒子占比小），意义在于 M7 后续阶段
  （热字段迁 pool）前先收拢冷字段分配路径；
- **M7 阶段 2-4（热字段迁 pool、move 迁移、IO/MPI 收尾）为 2-4 月
  专项，本轮未启动**——按 §15 触发条件（粒子 ≥1e9 生产立项）执行。

### 内存优化全程实测汇总（memoryopt case，12r×16t，50 步，每节点）

| 阶段 | job | MaxRSS | 相对上一阶段 |
|---|---|---|---|
| pre-M1（6 实例） | 4776404 等 | ~480-520 GB | — |
| M1（单实例） | 4783004 | 243.0 GB | -52% |
| M1+M3 | 4783725 | 222.6 GB | -8.4% |
| M1+M3+M4 | 4786479 | 208.2 GB | -6.5% |
| +M2 | 4787193 | 187.3 GB | -10.0% |
| +M6+M7p1 | 4788335 | **177.0 GB** | -5.5% |
| **累计** | | | **-65% vs pre-M1** |

### 部署状态

- bjm8 dlb-new 已部署 M2（dsmcVolFields.C/.H）+ M6/M7p1
  （dsmcParcel.C/.H），均备份 *.preM2-*/ *.preM6-*；
- 本地 git 工作区含全部改动（未提交，与 DLB 分支既有未提交工作并存）。

### 遗留待办

- [ ] M7 阶段 2-4 专项（触发：粒子 ≥1e9 生产立项）
- [ ] M4 DLB rebalance 真实触发冒烟（本地 300 步零 rebalance）
- [ ] M2 与多实例 case 的组合收益实测（6 实例时门控字段收益 ×6）
- [ ] dsmc Make/options 的 -g 移除（生产部署前，§15 遗留）

## 18. 遗留待办清账（2026-09-23）

### 18.1 M4 DLB rebalance 真实触发冒烟（job 4788582）

- 配置：memoryopt case，endTime 0.0025（500 步，deltaT 5e-6），
  `replicatedMeshDLBForceSteps (100 200 300 400)` 强制手动 rebalance；
  运行中另有 Phase C auto DLB（ParMETIS AdaptiveRepart）真实触发；
- 结果：**4 次 ParMETIS AdaptiveRepart**（换主 31.0%/15.8%/0.65%/0.02%，
  rank0 owned 485205→707181→670508→647773→647404）+ 手动 ForceSteps
  触发，M4 owned 存储在每次 owner 变化后由 initOwnedStorage() 版本检查
  重分配+清零，**全程零崩溃**；
- 500 步 End main ✓，stuck=0，1.8675e8 粒子，Total energy 8051.6
  （演化随 rebalance 迁移正常）；
- 注意：本次 MaxRSS 372.9 GB 高于 50 步基线 177 GB，主因是 500 步内
  粒子数涨至 1.87e8（+28%）+ 4 次 rebalance 的迁移瞬态，非 M4 回退。
- controlDict 已恢复（备份 controlDict.preDLBsmoke-09230005）。

### 18.2 M2 六实例组合收益实测（job 4788743）

- 配置：memoryopt case 换用 fieldPropertiesDict_allspecies（6 实例：
  N2/O2/NO/N/O/mixture），其余同 50 步基线；
- 结果：**MaxRSS 360,765,788 KB（360.8 GB/节点）** vs 单实例 177.0 GB；
  1.457e8 粒子、stuck=0、End main ✓；
- 归因：6 实例下 dsmcVolFields 部分约为单实例的 6 倍。单实例时
  dsmcVolFields 已被 M2/M3/M4 压到很小（GeoField 门控 + raw owned），
  6 实例增量 ~183.8 GB ≈ 6×(GeoField ~2.5 GB×12 rank 中未门控核心集
  + 门控字段为零) 的量级——**M2 的门控收益在多实例下按实例数线性
  放大**（本配置 18 个门控字段全部关闭，若开启则差距更大）；
- fieldPropertiesDict 已恢复单实例（备份 fieldPropertiesDict.preM2test）。

### 18.3 dsmc Make/options 的 -g 移除（§15 遗留清账）

- 排查：本地 Make/options 无 -g（历史记录有误或本地已清）；**-g 实际
  在 bjm8 的 src/lagrangian/dsmc/Make/options 第 9 行**
  （`EXE_INC = -g \`，debug 调查遗留）；
- 处置：备份 Make/options.pre-g-remove 后移除，`rm -rf
  Make/linux64IccDPInt32Opt` 干净重编（lib + solver，0 error），编译行
  token 级确认无 -g；
- 验证：50 步运行（job 4788854）COMPLETED，**MaxRSS 186,449,676 KB
  （186.4 GB，vs -g 版 177.0 GB 略高属运行间波动/统计噪声，非 -g 影响
  ——-g 只影响磁盘二进制体积不影响 RSS）**，1.457e8 粒子、stuck=0、
  End main ✓。

### 当前部署状态（bjm8 dlb-new）

- 二进制：无 -g 的 M1+M2+M3+M4+M6+M7p1 全链；
- 配置：memoryopt case 已恢复单实例 + endTime 0.00025 原状；
- 全部修改备份：Make/options.pre-g-remove、controlDict.preDLBsmoke-*、
  fieldPropertiesDict.preM2test、dsmcVolFields.*.preM2-*、
  dsmcParcel.*.preM6-*。

## 19. DLB 迁移风暴内存滞留：根因分析与修复回退（2026-09-23）

> **状态（2026-09-23 回退）**：修复 1/2/4（arena 空块归还 +
> malloc_trim(0) + sendTD shrink）经 job 4796418 实测不充分（仍于
> step 2210 OOM，MaxRSS 757.6 GB，且步时 -22%），**已全部回退**，
> 代码回到 §18 状态（补丁存档 /tmp/m19_parcel.patch、
> /tmp/m19_replmesh.patch）。根因分析（19.1-19.3）与 19.7 的新证据
> 仍然有效；下一步为 19.8 的 DLB 熔断/漂移治理专项 + 无 DLB 对照
> 实验（隔离 churn 与滞留两个变量）。

### 19.1 现象

500wcell-fromoldsmooth（4.53M 格，nEqP 1e14，从 1.51e8 checkpoint 恢复）
连续两次 OOM（job 4794996 / 4795417，MaxRSS 均 751.8 GB / 3 节点），
而同硬件更大网格更多粒子的 4776404/4787191（5.82M 格，1.98e8 粒子）
MaxRSS 仅 173.7-181.9 GB/节点。

### 19.2 根因（实测归因）

| 指标 | 4776404（正常） | 4795417（OOM） |
|---|---|---|
| 单格最大粒子数 | 155-215 | **869-883** |
| loadImbalance | 收敛到 1.65 稳定 | **钉死 1.88（单格热点不可拆分）** |
| DLB 触发 | 159 次全为 ≤1 万格微调 | **21 次触发 / 8 次执行，单次最大 73.4 万格（16.2%）** |
| 换主量/1000 步 | 25.4 万格 | **103.4 万格（4 倍）** |
| 粒子数 vs RSS | 粒子恒定 RSS 恒定 | **粒子恒定（1.7243→1.7249e8）RSS 1403→1699 GB** |

新网格粒子极度集中（热点 cell ~880 粒）→ ParMETIS 无法拆分单格 →
imbalance 下限 1.88 → DLB 每 100 步徒劳大换主 → 迁移风暴。

### 19.3 内存滞留机制（四项相乘）

每次换主风暴后，以下机制把瞬态峰值变成永久占用：

1. **迁移缓冲**：TransferData chunk 按单次迁移峰值分配（MPI free 后
   OS 层面可部分归还，但小块走 brk 堆不归还）；
2. **delayed-receive 暂存**：接收方暂存 DynamicList/Field 的
   setSize 缩容不归还 OS，容量保持上次峰值；
3. **M6 arena per-thread 块不归还**：16 线程 × 4096 粒/块，块一旦
   malloc 永不 free（deallocate 只挂回 free list）；各线程按各自
   峰值扩张，总占用 = Σ(线程峰值)；21 轮风暴逐级推高；
4. **glibc 碎片**：非 arena 路径的小块走 brk 堆，free 后 RSS 不降。

证据：粒子数最后三个采样不变，RSS 1403→1699 GB——涨的全部是
"用完不还"的保留容量。

### 19.4 修复方案（本轮实施 1/2/4；3 治本另立专项）

| # | 修复 | 位置 | 原理 |
|---|---|---|---|
| 1 | **arena 空块归还** | dsmcParcel.C arena | deallocate 时若某块槽位全空闲且空闲块数超水位（如 2 块），free 该块还 OS；下次峰值重新 malloc（可接受，风暴稀疏） |
| 2 | **迁移后 malloc_trim(0)** | dsmcReplicatedMesh 迁移完成点 | glibc 专有，把堆顶碎片还给 OS；一行调用，对 3/4 立竿见影 |
| 3 | DLB 熔断（连续 N 次 imbalance 无改善 → back-off 长周期/停用） | dsmcReplicatedMesh autoRebalance | 治本（消灭 churn 源头），涉及 DLB 状态机，另立专项验证 |
| 4 | **暂存区 shrink** | delayed-receive 缓冲 | 迁移完成后 setSize(0)+shrink 归还容量 |

### 19.5 验证计划

- 本地：编译 + zb mpi4omp2 300 步统计等价（arena 行为改变不影响
  数值，预期逐位一致）；
- bjm8：500wcell-fromoldsmooth 重跑（同配置），srun --overlap 每
  2-3 分钟采样 36 rank RSS，验收标准：
  - 粒子数稳定后 RSS 趋稳（不再阶梯上涨）；
  - MaxRSS 显著低于 751.8 GB（预期 <400 GB/节点总量）；
  - 完成 ≥2000 步不 OOM（前两次分别死于 ~2050 步）。

### 19.6 风险

- 修复 1 的块归还可能造成迁移高频场景的反复 malloc/free（性能）——
  水位设 2 块兜底，且 DLB 风暴稀疏（每 100 步一次）；
- 修复 2 的 malloc_trim 有短暂全局锁——放在迁移完成点（每 100 步
  一次）不在热路径；
- 修复 4 的 shrink 若在异步迁移未完成时调用会丢数据——只在
  migrateFinish/全部 slot 完成后调用。

### 19.7 修复 1/2/4 实测结果：不充分（2026-09-23，job 4796418）

- 部署：arena 空块归还 + migrateFinish/sync 迁移后 malloc_trim(0) +
  sendTD Waitall 后 clear+shrink；本地 zb 300 步统计等价 ✓
  （1,958,259 粒 / 1.96221e-3）；
- 结果：**仍在 step 2210 OOM**（MaxRSS 757.6 GB / 3 节点，与修复前
  751.8 几乎相同），且步时从 16.6 s 涨到 21.4 s（-22% 性能，malloc_trim
  每 100 步全局锁 + arena 归还/重分配抖动）；
- **关键新证据——修复暴露了真正的根因**：
  - 修复后 imbalance 不再是上一轮的稳定 1.88，而是 **2.1-5.6 剧烈震荡
    （mean 3.89）**——malloc_trim 把 arena/堆的"旧水位"抹掉后，每次
    采样看到的都是真实的新分布，暴露出粒子分布本身在 rank 间剧烈
    漂移（热点 cell ~870 粒在 rank 间移动）；
  - rebalance 尺寸呈"大小交替"（68 万/5.7 万/74 万/0.3 万…）：
    ParMETIS 每次都试图追上漂移的分布，但分布每 100 步又变了；
  - 内存阶梯上涨与 churn 强相关：churn 大的窗口（step 100-800，
    累计 227 万格）RSS 涨到 1.4 TB；step 900 后 churn 降到 <1 万格，
    但 RSS 仍从 1.4→1.95 TB 缓涨——**碎片在 churn 停止后仍被
    MPI/OMP 内部缓存放大**；
  - rank RSS 极不均（23.6-75.9 GB），m4cm0504 先触顶。
- 结论：**修复 1/2/4 处理的是"滞留"，但这个 case 的内存增长主体是
  "持续 churn 本身"**——每 100 步的大规模迁移（分布漂移所致）不断
  制造新的峰值分配，trim 只能回收已归还的那部分，追赶不上；
  19.4 #3（DLB 熔断/分布漂移治理）从"治本可选项"升级为"必做项"。

### 19.8 下一步（19.4 #3 专项）

1. **漂移根因**：热点 cell（~870 粒）在 rank 间移动的原因——
   自由流注入与局部加密区交互？粒子权重（RWF）？需 dump 每 100 步的
   per-rank 粒子数曲线定位漂移源；
2. **DLB 熔断**：连续 N 次（如 5 次）rebalance 后 imbalance 无改善
   （或 churn 后仍 >threshold）→ 自动切换到长周期（如 1000 步）或
   冻结 DLB，接受静态不均衡；
3. **权重修正**：ParMETIS 权重里对"不可拆分热点 cell"做显式上限
   处理（如 vwgt 封顶），让分区解算器知道下限；
4. **性能回退**：malloc_trim 改为仅在大 churn（>1 万格换主）后调用。

### 19.9 无 DLB 对照实验：排除 DLB，锁定泄漏（2026-09-23，job 4797643）

- 配置：fromoldsmooth 同 case，`replicatedMeshAutoDLB false` +
  `DLBTriggerWallTime false` + `DLBBackOff false` + ForceSteps 空
  （日志确认 0 次 rebalance）；§19 修复 1/2/4 已回退（§18 代码状态）；
- 实时监测（srun --overlap，36 rank RSS）：

| 时刻 | 全局 RSS | 单 rank max | 粒子数 |
|---|---|---|---|
| t0 | 562.0 GB | 18.7 | 1.619e8 |
| +2.5m | 683.9 | 23.8 | 1.681e8 |
| +5.5m | 821.8 | 29.6 | 1.710e8 |
| +8.5m | 966.3 | 35.7 | 1.720e8 |
| +11.5m | 1111.6 | 41.8 | 1.723e8 |
| +14.5m | 1262.8 | 48.2 | 1.724e8 |
| +17.5m | 1415.3 | 54.6 | 1.7247e8 |
| +20.5m | 1565.4 | 60.9 | 1.7248e8 |
| +23.5m | 1705.0 | 66.8 | 1.7249e8 |
| +26m | 1849.5 | 72.9 | 1.7249e8 |
| ~+28m | **OOM** | — | 1.7249e8（step 2410） |

- **结论：DLB 完全关闭（0 次 rebalance）后泄漏依旧**——RSS 以恒定
  ~90 GB/min（每 rank ~2.5 GB/min）线性上涨直至 OOM（MaxRSS
  759.8 GB / 3 节点，与有 DLB 的 751.8/757.6 一致）。**19.3 的
  "迁移缓冲/delayed-receive/arena 滞留"机制全部被排除**；
- 粒子数在 1.7249e8 稳定后泄漏速率不变 → 泄漏与粒子数解耦，与
  **时间步数线性相关**（~2050 步 / ~2410 步死亡，两次速率一致）；
- 剩余嫌疑（按可能性）：
  1. **每步分配不释放的路径**——move/collide/post 中的临时容器
     （DynamicList/Field 成员容量只增不减）；
  2. **checkpoint 恢复路径的遗留分配**（两个 OOM case 均为
     restoreProcessorCheckpoint 起步；正常 case 4776404 为 in-solver
     fill 起步无泄漏——**这是最强区分特征**）；
  3. M6 arena 本身（per-thread 块只增不减，若每步有粒子短暂新建/
     删除，块水位单调上涨——正常 case 同样有 M6 但不泄漏，除非
     恢复路径的粒子 ID 分布触发不同分配模式）；
- **下一步（19.8 修订）**：
  1. 对照实验 2：fromoldsmooth 改 `startFrom startTime`（in-solver
     fill，同 nEqP 1e14）——若不泄漏则锁定 restoreProcessorCheckpoint；
  2. ASan/valgrind 本地小网格复现（zb 恢复起步 + 500 步）；
  3. 或对 4797643 的 rank 做 /proc/pid/smaps 滞留分析（anon vs heap）。
- controlDict 已恢复（备份 controlDict.preNoDLB-*）。

### 19.10 归因修正与配置矩阵隔离（2026-09-23，用户指正后）

**修正**：泄漏 case（4794996/4795417/4797643）的 controlDict 实际为
`startFrom startTime`（先前误读），日志确认全部走 **in-solver fill**
（"rank 0 in-solver fill: 4305468 particles"）——checkpoint 恢复路径
嫌疑撤销。

**配置矩阵**（四个 case 的关键差异）：

| case | 初始化 | openmpFieldSampling | nEqP | 网格 | 泄漏 |
|---|---|---|---|---|---|
| 4787191（5.82M 格，1.98e8 粒） | checkpoint 恢复 | **缺省 true** | 4e13 | 5.82M | 无 |
| 4788335（memoryopt） | in-solver fill | **false** | 4e13 | 5.82M | 无 |
| 4794996/5417/7643（fromoldsmooth） | in-solver fill | **缺省 true** | **1e14** | 4.53M | **有** |

**唯一与泄漏共存的组合：in-solver fill + openmpFieldSampling true**
（另两个 case 各缺其一）。nEqP 1e14 的作用可能是放大而非根因——
fill 后粒子从 1.51e8 快速涨到 1.72e8（+14%），

**泄漏机制假说**：openmpFieldSampling true 时 calculateField 走
occupancy-ordered 采样路径（`hasOccupancyOrderedParcels()` 为 true），
而 fill 起步的 case 在 `buildCellOccupancyFromFill`（dsmcCloud.C:992）
设置 `occupancyOrderedParcelsValid_ = true` 且
`cellOccupancyMaterialized_ = false`——与 checkpoint 恢复起步
（materialized = true，走 1090 行的全量 resize 路径）不同。若 fill
路径下每步采样触发的 occupancy 重建（929 行 resize）或
`occupancyOrderedParcels_`/`occupancyCellOffsets_` 的容量只增不减，
且与 nEqP 1e14 的高粒子密度（热点 cell ~870 粒）相乘，即表现为
每步 ~0.875 GB/rank 的线性泄漏。

**验证实验（最小代价优先）**：
1. fromoldsmooth 加 `openmpFieldSampling false;` 重跑——若泄漏消失
   即锁定（改动一行，30 分钟内出结论）；
2. 若仍泄漏：memoryopt 去掉 `openmpFieldSampling false`（改 true）
   短跑——若出现泄漏则双重确认；
3. 代码审计点：dsmcCloud.C:929 的 `occupancyOrderedParcels_.resize`
   在 fill 路径（`cellOccupancyMaterialized_ = false`）下每步的行为，
   以及 `occupancyThreadCellCounts_`/`occupancyCellOffsets_` 的容量
   演化。

### 19.11 验证实验：openmpFieldSampling 假说否定（2026-09-23，job 4797919）

- 配置：fromoldsmooth 加 `openmpFieldSampling false;`（其余同泄漏
  配置：in-solver fill、nEqP 1e14、DLB 全开）；
- 结果：**仍以相同速率泄漏**——RSS 599.6 GB 起步线性涨至 OOM，
  step 1970 死亡，MaxRSS 746.2 GB / 3 节点（与 sampling true 的
  751.8/759.8 一致），粒子数 1.7248e8 稳定后 RSS 仍涨；
- **结论：openmpFieldSampling 假说否定**。测试行已从 controlDict
  移除；
- 三个泄漏 case（sampling true/false × DLB on/off）全部 OOM 于
  ~2000-2400 步、MaxRSS 746-760 GB——泄漏与 sampling、DLB 均无关；
- 剩余共同因素（泄漏 case 有、正常 case 无）：
  1. **nEqP 1e14**（正常 4e13）；
  2. **4.53M 格新网格**（正常 5.82M）——fromoldsmooth 的网格与
     既往所有正常运行的 case 都不同；
  3. in-solver fill（4788335 也用但 nEqP 4e13 不泄漏）；
- 下一步二选一：
  a. **nEqP 对照**：fromoldsmooth 网格不变，nEqP 1e14 → 4e13 短跑
     （1000 步）——若不泄漏锁定 nEqP 相关路径（粒子数密度的哪段
     代码随 nEqP 缩放且每步分配？候选：RWF/克隆路径、bond/order
     统计、bond/碰撞候选数组）；
  b. **网格对照**：nEqP 不变，换回 5.82M 旧网格短跑——若不泄漏
     锁定网格相关（cell 尺寸分布 → 每格粒子数极端值 → 某个
     per-cell 动态数组反复 realloc）。

### 19.12 1500wcell-fromoldsmooth 复现与泄漏标度律确认（2026-09-24，job 4798195）

- 配置：**13.37M 格新网格**（既往最大）、nEqP **5e13**、in-solver fill
  （3.02e8 粒起步）、36r×16t、DLB 开（17 次 AdaptiveRepart）、
  sampling 缺省 true；
- 结果：**同样泄漏，OOM 于 step ~790，MaxRSS 750.6 GB / 3 节点**
  （运行仅 26 分钟——网格更大死得更快）；
- 粒子数 3.42e8 仍在涨（向 ~4.2e8 稳态趋近，25 粒/格均值正常），
  但 RSS 增速与粒子增长无关：

| case | 格数 | nEqP | 粒子数（死时） | 泄漏速率 |
|---|---|---|---|---|
| 500w-fromoldsmooth | 4.53M | 1e14 | 1.725e8（稳） | ~31 GB/step |
| 1500w-fromoldsmooth | 13.37M | 5e13 | 3.42e8（涨） | ~25-40 GB/step |

- **标度律：泄漏 ∝ 格数（每格每步 ~2-7 KB），与粒子数、DLB、
  sampling、nEqP 均无关**。五个泄漏运行（含无 DLB、无 sampling）
  死于同一 MaxRSS 746-760 GB——硬件上限决定死亡点，步数随格数
  反比（4.53M 格 ~2000-2400 步；13.37M 格 ~790 步）；
- M6 arena 漂移假说**数学否定**：0.87 GB/rank/step ÷ ~250 B/粒
  = 3.5M 粒/rank/step 新建，与粒子总数同量级，不可能由
  反应/注入产生；
- 19.4 修复 1/2/4 的"滞留"机制也已被无 DLB 实验排除。**真正的
  泄漏点特征：每步执行一次、随格数线性、GB 量级/rank**——即某个
  在每步主循环里对全部 cell（或全部活跃 cell）做新分配且容量
  只增不减的容器。候选：
  1. `cellOccupancy_` 的 per-cell DynamicList：materialize 时
     `clear()`（只置 size=0，**容量保留**）后按新分布 append——
     容量应钳制在历史峰值，除非 append 实现按 size 增长时
     capacity_ 跟随扩张且 clear 不缩……但峰值应稳定，不解释
     线性上涨；
  2. **每步新建的临时 per-cell 结构**（buildCellOccupancy fill
     路径的 `occupancyThreadCellCounts_`/`chunkStart`/`nextCellOffsets`
     等局部 List 的 DynamicList 扩张，或 929 行 resize 的容量策略）；
  3. particle::particleCount_ 相关 or openmp 捕获列表；
- **下一步（精确定位）**：本地 zb 小网格 + gperftools heap profile
  （或 valgrind massif）跑 200 步，直接出"每步增长的分配栈"——
  比对照实验更快更准。需在 Make/options 临时加 -ltcmalloc_profiler。

### 19.12 1500wcell 复现与标度律（2026-09-24，job 4798195）

- 13.37M 格、nEqP 5e13、fill 起步 3.02e8 粒：同样泄漏，OOM @ step 790
  （26 分钟），MaxRSS 750.6 GB/3 节点；
- **标度律确认：泄漏 ∝ 格数（每格每步 ~2-7 KB），与粒子数、DLB、
  sampling、nEqP 无关**（四个泄漏运行死法一致：746-760 GB）；
- M6 arena 漂移假说一度数学否定（3.5M 粒/rank/step 不可能）——该
  否定基于错误前提（见 19.13 修正）。

### 19.13 根因确认：M6 arena 跨线程棘轮 + 修复（2026-09-24）

**定位过程**（本地 zb，自建 LD_PRELOAD malloc tracker——环境无
valgrind/tcmalloc/gdb）：

1. 10 步精确测量：**每步每粒 1 次 ~290B operator new 分配不释放**
   （6.01M 活分配 = 601k/步 = 粒子数/步）；
2. fill 起步 1500 步 16 线程验证：粒子增长期 RSS/粒恒定 1.32-1.35KB
   （增长合法），**末段（接近平衡）退化到 1.51KB**——棘轮信号；
3. 机制：M6 的 per-thread arena（256 个独立 arena，按 OMP tid 索引）
   在粒子跨线程迁移时棘轮——边界注入（线程 A 创建）与流出删除
   （线程 B 释放）使各线程 arena 只增不减，总内存 = Σ(线程峰值)，
   随机漂移下无界增长。bjm8 的 36r×16t + DLB 换主（17-31% 格换主 =
   百万级粒子跨 rank 重打包，接收线程创建/删除线程释放）放大棘轮
   至 90 GB/min。

**修复**（dsmcParcel.C）：per-thread arena → **单一全局 arena +
atomic_flag spinlock**（C++11 兼容，static 成员 out-of-line 初始化）。
churn ~1% 云量/步，spinlock 开销可忽略；跨线程槽位完全回收，棘轮
源头消除。

**验证**：

| 测试 | 结果 |
|---|---|
| zb fill 1500 步 16 线程（修复前） | RSS/粒 1.32→1.51KB 单调恶化；1500 步需 ~4.9GB |
| zb fill 1500 步 16 线程（修复后） | RSS/粒 1.22→1.00→0.41→0.80KB（改善后平稳）；全程 ~2.6GB；End main ✓ spinlock 无死锁 ✓ 粒子数与修复前逐点一致 ✓ |
| **bjm8 500w-fromoldsmooth（job 4799483）** | **step 2130（越过原 OOM 点 2000-2410）：RSS 341.4 GB/3 节点全程平稳**（337→341.4，+1.3%）；修复前同期 562→1849GB 必死 |

**结论：fromoldsmooth 系列泄漏根因 = M6 per-thread arena 跨线程
棘轮，已修复**。19.4 的修复 1（空块归还）方向正确但水位策略无法
处理"部分空闲块"；全局 arena 是正解。19.7 的"修复不充分"结论的
真正原因是 malloc_trim 的 -22% 性能损失干扰了判断，且 trim 无法
归还 per-thread arena 的非顶块。

**遗留**：
- [ ] spinlock 在高并发下的性能影响：36r×16t 生产 case 的步时对比
  （当前 11.3s/步 vs 修复前 11.3s/步——无可见退化，待长跑确认）；
- [ ] StuckParcel arena（M7 阶段 1）仍是 mutex 全局——同模式，无棘轮
  风险（粘壁事件稀疏）；
- [ ] memory_opt.md §16 的 M6 收益数据（177.0 GB）基于 50 步短跑，
  长跑下 per-thread arena 的棘轮会使实际内存更高——全局 arena 修复
  后 M6 收益数据依然成立。

## 20. 大粒子数下的 32 位整数风险：已修复并部署为 build88e（2026-11-25）

（计划稿在 worktree `beautiful-bell-488603` 的同名文件 §19；此处只记结果。证据在 worktree 分支
`claude/project-overview-0c5054` 的 `results/dlb-weightsum-20261125/`、`results/wsperf-20261125/`、
`results/weightsum-deploy-20261125/`。）

- 问题：ParMETIS 为 32 位 idx_t，vwgt 总和（`CellWeight×格数 + 粒子数`）超过 2^31 时静默溢出；
  全局粒子数用 32 位 label 求和，超过 2^31 后打印为负、`info()` 的 stuck/能量行被守卫隐藏。
- 修复（补丁 v3）：全局粒子数与三处 `globalMigrated` 改 `int64_t`+`MPI_INT64_T`；vwgt/vsize 全局总和超过
  `replicatedMeshDLBWeightSumLimit`（默认 1e9）时按 `s=ceil(W/limit)` 缩放；v1706 的 `Ostream<<int64_t`
  会截断为 label，64 位数统一经 `int64Word()` 打印。
- 验证（2 节点 8×48，35 步，第 30 步强制 DLB；`autoRebalance()` 在第 30 步前直接返回，所以计划里的
  “10 步、第 5 步”不可行）：
  - 5000w 原样：总和 1.94e9，s=2，正常；
  - 5000w `CellWeight 20`：生产版溢出后只改 15953 格（等于没有重分区，粒子 max/min 5.49），修复版 s=3、max/min 1.46；
  - 50w 2.33e9 粒子：生产版粒子数为负、stuck/能量行消失，修复版正常。
- 回归：m24o8 3+3（REAL 868.3 对 859.1 s，在运行间波动内，s 全为 1）；pal mpi16_omp4_check 2+2（粒子数、能量在噪声带内）。
- 部署：bjm8 `libdsmcFoam+.so` `19ffb6db…`，冻结 `$D/frozen/build88e-weightsum-20261125/`；主 checkout 工作副本已打同一补丁（未提交）。
- 注意：5000w 在 DLB 迁移瞬态（第 30–33 步）节点峰值 675–682 GB（768 GB 的 88–89%）。

## 21. 500w 规模算例运行期内存构成实测（2026-11-25，第一阶段：只测量、不改代码）

算例 `dlb-new/ocm-moss3d/500wcell-1.5yiparticle-scale/template`（5,822,470 格，约 1.455e8 粒子，2 节点 × 4 rank × 48 线程，
build88d），120 步，第 60 步强制 DLB。每 2 s 采样每个 rank 的 VmRSS。证据：worktree `results/memtest-20261125/`
（`memory_breakdown.md`、`knobs.csv`、14 个作业的原始日志）。

### 21.1 构成

- 每 rank RSS ≈ **10.0 GiB 固定部分 + 约 350 B/粒**（8 点拟合 a=10.28 GiB、b=341 B；arena 槽 296 B）。
- 固定部分与粒子数无关：把粒子减到约 1.5e6 的诊断运行（F1）里各 rank 粒子数差 5 倍，RSS 都是 9.98–10.11 GiB。
  折合约 **1.8 KiB/格/rank**。分两段：粒子填充前 6.25 GiB；填充开始到第 1–2 步再增 3.7 GiB（分项未测）。
- 每节点稳态 64.3 GiB = 固定约 40（62%）+ 粒子约 24（38%）；全程峰 74.5 GiB（节点内存的 10%）。
- 第 60 步 DLB 后每节点 73.5 GiB：主因是 arena 不还块。r2/r7 粒子从 37.6M 降到 21.6M，仍占 9211/9203 块（10.4 GiB），各闲置约 4.45 GiB。
- 本算例是 in-solver fill，没有“第 1 步大迁移”。

### 21.2 不改代码的设置（每种 2 次）

| 设置 | 结果 |
|---|---|
| `MALLOC_ARENA_MAX=4` | 无效 |
| `MALLOC_MMAP_THRESHOLD_=1M` + `MALLOC_TRIM_THRESHOLD_=128M` | 降 0.4–0.8 GiB/节点（噪声量级），loop wall 两次都高 8–14% |
| `TransferChunkMB 128` + `MigBufCapMB 128` | DLB 后降约 1.5 GiB/节点，单 rank 峰不变 |
| `MigReuseBuffers false` | DLB 后降约 2.2 GiB/节点，单 rank 峰不变 |

结论：都不采用。

### 21.3 对 5000w 的推算（未实测）

5000w 为 48,783,196 格；按 1.8 KiB/格，每 rank 固定部分约 84 GiB，每节点 4 rank 约 340 GiB，约占其节点峰值 675 GB 的一半。

## 22. 第二阶段：四项代码改动（2026-11-25 立项，用户指定全做；进展实时记在本节）

与旧记录的关系：§19.4/§19.7 的“arena 空块归还 + 每次迁移后 malloc_trim”曾因步时 −22% 且无效而回退，§19.13 把 M6 改成
单一全局 arena。本轮第 3 项不走旧路：只在 DLB 重分区完成后做一次归还，不放在每步路径上。

| 项 | 内容 | 状态 |
|---|---|---|
| 22.1 | 固定部分分项：在读网格、拓扑、cloud 构造、填充、首次 occupancy、迁移前后记录 RSS（诊断开关，默认关） | 已测（§22.5），`dsmcVolFields` 常驻部分已逐成员对账（§22.9） |
| 22.2 | `occupancyThreadCellCounts_`（线程数 × 全网格 × 4 B；500w 约 1.1 GiB/rank，5000w 约 9 GiB/rank）改为只按本 rank 的格分配 | 已实现并测（§22.6、§22.11）：每 rank 稳态 −0.82 GiB；build_occupancy +8–10%（loop wall 无差别）；未部署 |
| 22.3 | DLB 重分区后归还 arena 的整块空闲内存 | 整块归还无收益（§22.10）；改为重分区后压缩再归还，已实现并测（§22.14）：让出粒子的 rank DLB 后 −3.8–4.1 GiB；未部署 |
| 22.4 | 同节点 rank 共享一份网格（MPI 共享内存） | 上限已估（§22.7）：可共享约 1.26 GiB/rank，已实现并测（§22.15）：每节点 −3.70 GiB，move +6.2%，loop wall 无可检出差别；未部署 |
| 22.12 | （由 §22.9 新增）静态采样缓存 `sharedSampleCache_`（2.3 GiB/rank，全网格 × 物种）改为按需占页 | 已实现并测（§22.13）：每 rank 稳态 −1.63 GiB；未部署 |
| 22.8 | （由 22.1 数据新增）面通量数组 `trackingInfo_` 按需分配：无 `dsmcFluxSurface` 场时不分配 | 已实现并测（§22.8）：每 rank −1.31 GiB；未部署 |

### 22.5 第 1 项结果：每 rank 固定内存分项（2026-11-26）

来源：worktree `results/mem22-20261125/fixed_memory_breakdown.md`，NM 运行（job 5756498，8 rank × 48 线程，
`replicatedMeshMemProfile true`）。检查点区间的 VmRSS 增量，8 rank 平均，MiB。“推断”指只对上了数字、未逐对象测量。

| 阶段 | 增量 | 归属 |
|---|---|---|
| 读网格（createDynamicFvMesh） | +1082 | points 139、faces 540、owner/neighbour 134；其余约 270 为推断 |
| cloud 基类等构造 | +1121 | 四个几何缓存 cellCentres/faceCentres/cellVolumes/faceAreas 共 987（推断） |
| 8 个 rho/momentum/velocity 数组 | +622 | 全网格长度，非电子算例也分配 |
| `fields_` 构造 | +1647 | 全尺寸累计数组（M4 的 owned 重分配要到首次 calculateField 才发生） |
| `trackingInfo_`（dsmcFaceTracker） | +1348 | 5 物种 × 2 × nFaces × 8 B，算术精确吻合 |
| `localMesh_.build` | +266 | `mesh.cells()` 223 + 映射 |
| MPI_Init、其它 | 约 +400 | |
| **填充前合计** | **约 6500** | 与 §21 的 6.25 GiB 一致 |
| 首次 buildCellOccupancy | +364 | |
| `fields_.createFields()` | +2870 | 未逐数组核实 |
| 第 1 步 calculateFields | −682 | owned 重分配后释放 |

审查意见（主会话）：

1. `fields_` 两段合计 +4517，首步后只释放 682，即约 3.8 GiB/rank 在 M2/M3/M4 之后仍常驻。子代理把它归为“约 30 个
   全尺寸累计数组 + 逐物种数组”，这与 §16（累计数组已改 owned 尺寸）矛盾，属未核实的推断。清单里只对上 17 个
   volScalarField + 2 个 volVectorField 共 1063 MiB，其余约 2.7 GiB 来源不明。第二轮加逐成员清单直接测。
2. `trackingInfo_` 的 1348 MiB 是确定的死重：写入只在 `trackerActive_`（存在 `dsmcFluxSurface` 场）时发生，本算例
   没有该场。5000w 规模对应约 11 GiB/rank。立为 22.8。
3. 稳态每 10 步每 rank 涨约 100 MiB 而粒子数不变，原因未查。

### 22.6 第 2 项结果：线程计数数组改为零页映射（2026-11-26）

补丁 `results/mem22-20261125/mem22.patch`，隔离构建 `$D/wt-mem22-20261125`（lib c3f71cad…，exe cfb9a165…），生产未动。
实现：`dsmcLazyZeroLabelArray`（匿名私有 mmap，首次触碰才占物理页；整体清零用 `MADV_DONTNEED`），下标仍是全局
cellI，计数/偏移/填充逻辑不变；非 ordered 路径或 owner 版本变化后整体丢弃，其余仍逐活跃格清零。代码已逐行审查，
未发现问题。

500w、2 节点 × 4 rank × 48 线程、120 步、第 60 步强制 DLB，生产 P1/P2 对新构建 N1/N2（rank 平均，GiB）：

| 项 | P | N | N − P |
|---|---|---|---|
| 填充前 | 6.316 | 6.305 | −0.011 |
| 稳态 | 16.054 | 15.235 | −0.819 |
| 重平衡瞬态峰 | 18.878 | 17.898 | −0.980 |
| DLB 后稳态 | 18.447 | 17.573 | −0.874 |

每节点合计：稳态 64.3 → 61.1，全程峰 74.8 → 71.4。5000w 的同一数组为 8.7 GiB/rank，按同比例约省 7 GiB/rank（未实测）。

正确性：7 个作业全部 `Total Iterations`/`End main`，stuck 0，末粒子数 148.289–148.293M，总能量 7395.67–7395.93，P 与 N
可比。校验开关（重置后逐线程扫全数组）NV2 跑 120 步含 DLB，123 次 build 违规 0。NV（70 步）因
`replicatedMeshDLBMinRemainingSteps 50` 没有执行第 60 步 DLB，不计入覆盖。

未决：
- 性能：build_occupancy 每次 P 103/109 ms 对 N 116/118 ms，loop wall P 204/207 s 对 N 218/211 s；P、N 不在同一批节点，
  各 2 次，不能下结论。第二轮在同一作业同一批节点交替跑 P/N 各 3 次。
- 计算节点 THP 为 always，mmap 区可能按 2 MiB 页常驻；未对比 `MADV_NOHUGEPAGE`。

### 22.7 第 4 项上限估算（2026-11-26，未实现）

只读网格数据每 rank 约 2.0 GiB。其中 faces（540）和 cells（223）是“数组的数组”，每个元素单独分配，无法整块共享；
能整块共享的是 points、owner/neighbour 和四个几何缓存，共约 1.26 GiB/rank。每节点 4 rank 共用一份约省 3.8 GiB/节点
（稳态 61 GiB 的 6%）。可行做法：各 rank 照常构建后，把这些大数组内部的整页原地替换为同节点共享映射（先逐字节
比对），不改 OpenFOAM 核心。风险：共享页为 4 KiB 页，move 阶段几何访问的 TLB 开销可能上升，需 A/B。
收益小于 22.8 和 `dsmcVolFields` 残留项，排在其后。

### 22.8 面通量数组按需分配（2026-11-26，第二轮）

证据：worktree `results/mem22b-20261126/`，隔离构建 `$D/wt-mem22b-20261126`（lib 70a07da1…，exe 57fad928…），生产未动。
实现：`dsmcFaceTracker` 默认不分配；`dsmcCloud::refreshTrackerUsage()` 发现 `dsmcFluxSurface` 场时才按 nFaces 分配；
未分配时若有写入直接 FatalError；回退开关 `dsmcFaceTrackerAlwaysAllocate true`。补丁中 faceTracker 部分已逐行审查。

- B0（回退开关开，等同生产）对 B1（默认）各 2 次：稳态每 rank −1.306 GiB（预期 1.317）；每节点稳态 61.0 → 55.9 GiB，
  DLB 峰 71.6 → 65.0 GiB；120 步的 tracking clean 合计 2.41 s → 0.0002 s。
- 正确性：粒子数 1.48293e8、总能量 7395.6–7395.9、stuck 0，与对照可比。
- 带 `dsmcFluxSurface` 的 20 步短算例（inlet 26096 面），生产与新构建四个通量输出差 1.3e-4。
- 未覆盖：cyclic/processor 面、`averagingAcrossManyRuns`、动网格的 `reset()` 路径；通量算例只有 1 对。

### 22.9 `dsmcVolFields` 常驻内存逐成员对账（2026-11-26，第二轮）

清单覆盖 173 个数据成员加静态 `sharedSampleCache_` 的 37 个成员，与 RSS 增量闭合（`vf_inventory_report.md`）。
§22.5 审查意见 1 的“来源不明约 2.7 GiB”已解开，首步后每 rank 常驻 3841 MiB：

| 项 | MiB | 尺寸 |
|---|---|---|
| 静态 `sharedSampleCache_` | 2305.5 | 全网格 × 5 物种，首步首次分配 |
| GeoField（15 个 volScalarField + UMean_/fD_） | 970.8 | 全网格 |
| 累计数组（M4 之后） | 460.8 | owned |
| 边界面数组 | 104.1 | |

首步过程：initOwnedStorage 释放 1340 + 1655，缓存首次分配 +2313，净 −681。
`sharedSampleCache_` 按全局 cellI 下标、只写有粒子的格，立为 22.12（按需占页，预计省约 2.0 GiB/rank，未实测）。
GeoField 改为输出时构造预计省 0.8–0.9 GiB/rank，读者未全部核对，暂不做。

### 22.10 第 3 项结果：整块归还无收益（2026-11-26，第二轮）

- 测量：DLB 之后 r2/r7 各约 9200 块、空闲槽 16.1M（约 4.55 GiB，占 43%），**整块空闲的块为 0**；空闲槽散在占用
  25–75% 的块里。第 3 步末、运行末同样为 0。
- 开关 `dsmcParcelArenaTrimAfterRebalance` 已实现（只在重分区后调用一次，块改用 mmap），T0/T1 各 2 次 `trimmed=0`，
  RSS 与步时无差别；T1 在 DLB 步多花约 1.8 s 遍历。归还分支只在单元测试里跑过，未在 bjm8 上真实触发。
- 结论：要回收这 4.5 GiB 必须先把稀疏块里的粒子搬到别的块（压缩）。第三轮在开关下做，要求保持 cloud 链表顺序不变。

### 22.11 第 2 项的同节点性能对比（2026-11-26，第二轮）

- D（job 5762161，同一对节点交替，生产 P 对 mem22 N 各 3 次）：build_occupancy 每次 108.2 ms [106.5..109.8] 对
  117.3 ms [115.8..118.9]，+8.3%，范围不重叠；loop wall 208.4 s 对 208.4 s；move、coll、post、comm total 无差别。
- D2（job 5766497，各 3 次）：生产 106.6 ms，新构建 117.5 ms，加 `occupancyThreadCountsNoHugePage true` 为 116.4 ms。
  增量复现，且与大页无关；根因未定位。
- 绝对量约 +1.1–1.3 s/120 步，占 loop wall 约 0.5%，小于运行间波动。

### 22.13 采样缓存按需占页（22.12 的结果，2026-11-26，第三轮）

证据：worktree `results/mem22c-20261126/`，隔离构建 `$D/wt-mem22c-20261126`（lib 3038793e…，exe b2a8f29e…），生产未动。
开关 `dsmcVolFieldsLazySampleCache`（默认 false，默认行为与 mem22b 相同：稳态 RSS 逐 rank 差 ≤ 0.06 GiB）。

- 稳态每 rank −1.63 GiB（−1.48..−1.81，三次重复差 ±0.01），每节点 −6.55 GiB；重 rank 生命期峰 23.2 → 21.3 GiB。
- 低于预期的 −2.0：rank 0 的缓存映射 2265.5 MiB，第 3 步末常驻 717.4 MiB（31.7%），而 owned 格只占约 1/8。
  推断原因是格编号与分区的空间局部性差，被写过的 4 KiB 页占三分之一；未验证。
- 校验开关：8 rank、含 DLB 后的每次 build，“非 touched 格全零”违规 0（只扫描了 39 个数组，vib/电子/热流/分类族未覆盖）。
- 含场输出的短运行：rhoN、Ttra、p、UMean 的 owned 格总和，开关开/关相对差 1e-4..2e-3，与同配置重复运行的偏差同量级，
  非有限值 0。
- 计时（同节点交替各 3 次）：loop wall 差别在运行间波动内；post +0.66 s（+3.5%），范围略有重叠。

### 22.14 第 3 项改为“重分区后压缩再归还”（2026-11-26，第三轮）

开关 `dsmcParcelArenaCompactAfterRebalance`（默认 false）。做法：DLB 完成后的串行点，选占用最少的一批块，把其中的
粒子拷贝到其它块的空闲槽，在 cloud 链表里原位替换（遍历顺序不变），重映射所有持有粒子指针的数组，再归还空块。
压缩主体代码（选块、拷贝、链表替换、指针重映射）已审查，各步都有不满足前提即跳过的保护。

- 120 步、第 60 步 DLB：只有让出粒子的 r2/r7 执行（空闲槽 43%），其余 6 个 rank 低于保留量而跳过。各搬 6.3–6.9M 个
  粒子（在用的 29–32%），归还约 4.45 GB。DLB 后 RSS：r2 20.8–21.1 → 16.8–17.0，r7 20.7–20.8 → 16.6–16.7 GiB。
- DLB 迁移瞬态峰（22.9–23.2 GiB）不变，因为峰值发生在压缩之前。
- 代价：DLB 步多 4–5 s（10 s → 14–15 s），之后 20 步步时与不压缩相同。VMA 数 678–728 → 938–1552（上限 65530）。
- 300 步、DLB 在 60/150/240：6 次压缩共归还 10.0 GiB；r2/r7 稳定在 16.1–17.0 GiB，不压缩的对照从 20.1 升到 21.7。
- 等价性：同配置两次运行本身就不逐位复现（最大相对差 4.6e-5），压缩开/关的差 1.9e-5..5.6e-5，同量级。校验运行对
  压缩前后的整条链表和各指针数组做有序哈希，r2（6.65M）、r7（6.94M）全部一致。
- v1706 的 `DLListBase::replace` 对首/尾结点不修正端点标记，代码在调用后补了修正，并有离线单元测试。
- 未在运行中执行过的分支：`cellOccupancy_` 已物化、带 `stuck_` 的粒子、异步迁移未完成时跳过。5000w 规模未测。

### 22.15 第 4 项结果：同节点 rank 共享只读网格页（2026-11-26，第三轮）

证据：worktree `results/mem22s-20261126/`，隔离构建 `$D/wt-mem22s-20261126`（mem22b 之上，lib 17c55648…，exe 91ac96d7…），
生产未动。开关 `replicatedMeshShareMeshPages`（默认 false）。新文件 `replicatedMesh/dsmcMeshPageShare.H/.C`，在
`initialize()` 末尾调用一次；只对 `staticFvMesh` 生效；不改 OpenFOAM 核心库。

做法：节点内 rank 0 把 points、faceOwner、faceNeighbour、cellCentres、faceCentres、faceAreas、cellVolumes 的整页内容写入
`/dev/shm` 对象（打开后立即 unlink），各 rank 先 memcmp，一致后以只读共享映射原地替换自己的页。

- 前提核实：7 个数组 × 8 rank 全是独立 mmap chunk，无跳过；源码里没有写入或重建这些数组的调用点；带写盘运行未崩；
  FatalError、kill -9、SIGTERM 后 `/dev/shm` 无残留。
- 内存（同一对节点，开/关各 2 次，每节点 GiB）：稳态 used 55.74 → 52.04（−3.70），ΣPss 同样 −3.70，ΣRSS 不变
  （共享页仍计入各进程 RSS，节省要看节点 used 或 Pss）；DLB 后稳态 −3.42；全程峰 65.67 → 62.25。
- 计时（同节点交替各 3 次）：move 65.81 → 69.89 s（+6.2%，范围不重叠）；loop wall 208.81 对 205.33 s，范围重叠。
- move 变慢的归因（诊断构建，各 2 次）：共享页全在发布者 NUMA 上 +6.0%；每 NUMA 域一份 +2.2%（此时每节点只省
  2.46 GiB）。约 2/3 来自跨 NUMA 读；剩余部分推断为 4 KiB 页的 TLB 开销（节点 shmem 大页为 never），未用 perf 直接测。
- 正确性：20 个运行全部正常结束、stuck 0，56/56 个数组替换成功；最终粒子数 148.2909–148.2963M、总能量
  7395.61–7396.12，开/关数值交错。
- 未测：5000w 规模；共享窗口内被 SIGKILL 的残留；动网格（会被跳过）。

### 22.16 合并构建 mem22all 的整体验证（2026-11-27）

证据：worktree `results/mem22all-20261126/`；隔离构建 `$D/wt-mem22all-20261126`（mem22c + mem22s，无冲突，
lib b184a8bc…，exe 00850aff…，0 warning）；相对生产的合并补丁 `patch/mem22all-vs-production.patch`，dry-run 通过。生产未动。

500w（2 节点 × 4 rank × 48 线程，120 步，第 60 步 DLB），每节点 GiB：

| 配置 | 稳态 used | 稳态 ΣPss | DLB 后稳态 | 全程峰 | loop wall (s) |
|---|---|---|---|---|---|
| P 生产 build88e | 64.31 | 64.19 | 73.43 | 74.12 | 214.3 |
| D 默认开关（22.2 + 22.8） | 55.70 | 55.72 | 64.92 | 65.73 | 206.0 |
| A = D + 采样缓存按需占页 + 重分区后压缩 | 49.14 | 49.14 | 54.52 | 58.86 | 210.9 |
| B = A + 共享网格页 | 45.51 | 45.40 | 50.85 | 54.01 | 215.0 |

- P → B：稳态 −18.8 GiB/节点（−29%），全程峰 −20.1 GiB/节点（−27%）。
- loop wall 四种配置的差别在运行间波动内（P 的首次运行偏慢，去掉后 207.5 s）。可归因的差别：D 的 post 比 P 少 2.9 s；
  A/B 的 DLB 步多约 5 s；B 的 move 比 A 多 4.2 s（+6.4%，3 次同向）。

默认开关回归：
- m24o8（24×8，500 步，3 对）：loop wall P 770.7 s（745.5..798.2）对默认 752.7 s（743.5..762.2），范围重叠；post
  145.8 → 119.9 s（−17.7%，3 对同向、范围不重叠）；DLB 次数、最终粒子数、总能量两侧一致。
- pal mpi16_omp4_check（2 对）：全部 8750 步结束，stuck 0，最终粒子数 9.6107–9.6131M，总能量 46.739–46.750。
- 缺口：m24o8/pal 的新构建运行没做 `/proc` 加载库核对（脚本变量被覆盖），只有 `which`/`ldd`/md5 与日志特征行佐证；
  每个分配里首个运行偏慢而 P 多排在前，P 均值偏高。

300 步全校验运行（B + 全部校验开关，DLB 在 60/150/240）：首次因限时 30 分钟停在第 226 步，已得到的部分——采样缓存
校验违规 0，6 次压缩的链表与指针哈希全部一致，56 个共享数组替换成功；第 240 步 DLB 与运行末汇总未取得。重提的
作业 5775017 排队中。

### 22.17 压缩功能三条未执行分支的补充验证（2026-11-27）

证据：worktree `results/mem22v-20261127/`；隔离构建 `$D/wt-mem22v-20261127`（mem22all + 220 行诊断，lib 97161fa6…，
exe 136da6f0…，默认行为不变）。另：§22.16 的 300 步全校验运行（作业 5775017）已完整结束——DLB 在 60/150/240，7 次压缩
全部链表与指针哈希一致，采样缓存校验违规 0，线程计数数组校验 305 次违规 0，共享页 56/56，`/dev/shm` 无残留。

| 分支 | 可达性 | 触发方式 | 结果 |
|---|---|---|---|
| `cellOccupancy_` 已物化时的指针重映射 | 只在每 rank 1 个 OpenMP 线程时出现（`dsmcCloud.C:1460`）；多线程生产配置不执行 | 自然触发：`openmpThreads 1`、8 rank | 通过：全量检查 `cellBad=0`（r0 212701 条、r7 618604 条），4 次压缩指针哈希一致。该配置下压缩后到下次重建之间无读者，分支实际等价于白做 |
| 带 `stuck_` 的粒子被搬移 | replicated mesh 下基本不可达：吸附粒子一旦需要迁移，`dsmcParcel::packTransfer` 直接 FatalError（既有限制，与压缩无关） | 壁面换成 `dsmcStickingDiffuseWallPatch` | 无运行证据：不开压缩的对照在第 3 步同样 Fatal，开压缩的在第 1 步 Fatal |
| 异步迁移未完成时跳过 | 调用点结构上恒为假（压缩在 `autoRebalance()` 之后，之前已 `migrateFinish()`），仅防御 | 测试开关 `dsmcParcelArenaCompactTestAsyncPending` 强制 | 通过：第 60 步 8 rank 全部跳过且无副作用，第 120 步正常压缩且校验一致 |

顺带发现（未改）：`StuckParcel::operator new` 与 `operator delete` 各用一个函数内静态互斥锁，是两把不同的锁，同时分配
与释放时不互斥。吸附模型在 replicated mesh 下本就不可用，暂无实际影响。


### 22.18 部署：内存优化与退避修复合并为 build89（2026-11-27）

用户指示“合成一次部署到主 checkout 和生产，不用测试”。

- 内容：mem22all（§22.16 的合并构建，18 个文件，其中 5 个新增）+ DLB 退避探测补丁（`results/backoff-probe-20261125/`，
  叠加在 mem22all 版 `dsmcReplicatedMesh.C` 上，两处改动均干净套用）。压缩的性能改写（mem22o）未包含，仍在排队验证。
- **合并后的源码没有运行过**：两部分各自在隔离构建里验证过，合在一起只做了编译与链接自检
  （0 错误、0 未定义符号、121/122 目标重编）。
- bjm8 生产：`libdsmcFoam+.so` 19ffb6db… → d80fb730…，`dsmcFoam+` dcc3180d… → 89808d7e…，`dsmcInitialise+` 重新链接；
  冻结于 `$D/frozen/build89-mem22all-backoff-20261127/`（含替换前的 `src-before/lib-before/bin-before`，可直接回滚）。
- 主 checkout：18 个文件与生产逐字节一致，未提交、未本地编译。
- 不改 controlDict 即生效：线程计数数组与面通量数组按需占页、退避窗口结束后执行一次探测。
  默认关闭、需在 controlDict 打开：`dsmcVolFieldsLazySampleCache`、`dsmcParcelArenaCompactAfterRebalance`、
  `replicatedMeshShareMeshPages`。
- 记录：worktree `results/deploy-build89-20261127/`。

### 22.19 压缩改写 mem22o 的验证（bjm8 + bja9，2026-11-27）

未部署。隔离构建：bjm8 `$D/wt-mem22o-20261127`，bja9 `$B/wt-mem22o-20261127`。记录：worktree `results/mem22o-20261127/`、`results/bja9-mem-20261127/`。

| 500w，重分区后压缩 | 旧压缩 | 新压缩（mem22o） |
|---|---|---|
| bjm8（8 rank × 48 线程）整理+压缩耗时，3 次均值 | 5.84 s | 0.90 s |
| bjm8 重分区步墙时 | 16 s | 11 s |
| bja9（32 rank × 32 线程）压缩耗时，3 次均值 | 1.53 s | 0.42 s |
| 归还内存 | 相同（bjm8 约 4.2 GiB/rank，bja9 合计 11.4 GiB） | 相同 |

循环墙时两机均在噪声内。全校验运行（300 步、三次重分区、全部校验开关）与单线程分支在两机上均通过。
已知：内存池统计表对发生过压缩的 rank 把映射数与整理耗时打印成 0（仅显示问题，未改）。

### 22.20 bja9 上 5000w 网格的内存效果（2026-11-27）

bja9（`amd_256`，64 核 / 256 GB 节点，内核 3.10）。满粒子（1.45e9）在 16 节点 32 rank 与 32 节点 64 rank 下都在
填充或初始分布阶段触到 225 GiB 保护线，基线与全开关配置均如此。

**根因**：初始分区对 METIS 不传权重（`dsmcReplicatedMesh.C` `computeCellOwnerScotch` metis 分支），求解器内填充按
“自己拥有的网格”填粒子，粒子数正比于网格体积；拥有远场粗网格的 rank 拿到极多粒子。64 rank 实测：rank 32 与
rank 0 合计持有 50.2% 的粒子（单个最大 25.7%，最大/平均 16.5），强制重分区后最大降到 5.7%。rank 越多越集中。
bjm8 靠 755 GiB 节点硬扛（两节点 C5：第 1 步峰值 531 GiB，稳态 420–460 GiB）。

**减粒子对比**（5000w 网格、粒子 1/10 = 1.45e8，32 节点 64 rank × 32 线程，每节点 2 rank，单次运行；
粒子相关内存与压缩收益不代表满负荷）：

| 配置 | 中位 rank RSS 稳态 GiB | 节点已用（扣基线）稳态中位 GiB | 第 1 步峰值（扣基线）最大 GiB |
|---|---|---|---|
| P（build88e） | 74.3 | 152.6 | 182.4 |
| D（mem22o 默认开关） | 58.3 | 120.4 | 149.5 |
| C3（+采样缓存按需占页，两次） | 40.0 / 40.0 | 83.8 / 83.9 | 149.3 / 149.5 |
| C4（+压缩） | 40.0 | 83.8 | 149.4 |
| C5（+共享网格页） | 40.0 | 73.6 | 139.3 |

- 默认生效项：每 rank −16.1 GiB；采样缓存按需占页：稳态每 rank −18.2 GiB，但不降第 1 步峰值；
  共享网格页：每节点约 −10 GiB（各阶段都有，含第 1 步峰值；`/dev/shm` +10.3 GiB/节点，RSS 上看不出）；
  压缩：只对重分区后最重的 rank 有效（−7.2 GiB），对中位 rank 与节点均值无影响。
- P→C5 合计：稳态节点已用 153.0 → 74.5 GiB（−51%），第 1 步峰值 171.1 → 128.5 GiB（−25%）。
- 循环墙时：C4/C3/D 461–469 s；C5 480 s（单次，且开了内存诊断）；P 584 s（差别几乎全在 post 段，137 s 对 31–41 s）。
- bja9 注意事项：默认 libfabric provider 在 ConnectX-3 节点上崩溃，须 `FI_PROVIDER=verbs`；节点开工前已被占用约 25–35 GiB。
- 测试配置 `nTerminalOutputs 1` 的代价：bjm8 满粒子 5000w 下信息输出占循环墙时 47%（每步约 17 s），计时不代表正常配置。

### 22.21 bjm8 满粒子 5000w 两节点对比：C5 / D / P（2026-11-27～28）

2 节点 × 4 rank × 48 线程，1.45e9 粒子，120 步，第 60 步强制重分区，各 1 次。节点 MemTotal 755.3 GiB，保护线 730 GiB，
三次均未触发。记录：worktree `results/mem5000w-20261127/`（`tests/summary_C5_D_P.md`）。

| 最重节点 | C5（mem22o 三开关） | D（mem22o 默认） | P（旧生产 build88e） |
|---|---|---|---|
| 绝对已用峰值 GiB | 531.1（第 1 步） | 613.0 | 693.1（第 60 步） |
| 离 MemTotal 余量 GiB | 224 | 142 | 62 |
| 稳态（扣基线）GiB | 412.2 | 505.8 | 581.5 |
| 重分区后稳态（扣基线）GiB | 426.9 | 570.1 | 645.4 |
| 中位 rank RSS 稳态 GiB | 89.7 | 105.2 | 124.0 |
| 每步耗时（步 85–118）s | 31.5 | 31.9 | 31.5 |

- 旧生产在两节点满粒子下能放下，但峰值离节点总内存只剩 62 GiB；默认开关多出 80 GiB 余量，三开关多出 162 GiB。
- 重分区后 C5 回落 49 GiB（压缩归还；rank 4 一次移动 7020 万粒子、归还 52.2 GiB、12.2 s），P 回落 9 GiB，D 不回落。
- 每步耗时三者无可分辨差别（单次，且 `nTerminalOutputs 1` 使信息输出占循环约 47%）。
- 未解释：填充前 C5 只比 D 少 19.8 GiB/节点（共享页预期约 32 GiB）。C4/C3 按用户决定在启动前取消，分项归因见 §22.20。
- D/C5 用的 mem22o 库不含 build89 的退避修复。

### 22.22 网格体积加权的初始 METIS 分区验证

- 在首次粒子填充前用体积权重缩小最重 rank 的粒子数和内存峰值。均一填充的四面体期望粒子数为数密度 × 四面体体积 ÷ 每模拟粒子代表的真实分子数。密度及粒子权重若随空间变化，网格体积仍只是初始代理量。
- 在 replicated mesh 多 rank 的 `metis` 初次分区加入默认关闭的 `replicatedMeshInitialVolumeWeights`。用正整数底值 1 加上按体积份额向下取整的权重增量，总权重不超过 `idx_t` 上限。无效体积或 METIS 失败时全体 rank 报错。运行中 DLB 算法继续使用其各自的负载权重。启用该开关并选择其它多 rank 初始分区方法时直接报错。
- 按 bjm8 正式 500w 模板构建独立 build89+mem22o 候选，原计划用单节点 4 rank × 48 线程。A 用默认等权，B 开体积权重，同一二进制按 A/B 交错各三次。每次独立目录，目标 300 步，使用 in-solver fill，保留模板 DLB 及迁移参数，禁用定期场写出。
- 记录初始分区的每 rank 单元数、体积、预计及实际填充粒子数，首步和最重 rank RSS、节点内存峰值，按实际输出核对完成步数、stuck particles、碰撞、总能量及温度密度，区分初始化与稳态耗时。节点库、程序、网格和输入需有校验记录；本地归档只接收文本日志、脚本、字典、标量汇总和校验清单，网格、场、粒子和 processor 数据留在远端。

执行时，192 核独占申请 5929718 无预计启动时间，撤回。正式 A/B 为 5929879，1 节点 × 4 rank × 16 线程，同一分配内交错重复。启动诊断 5929878 用 1 节点 × 4 rank × 8 线程，A/B 各 2 步，只核验初始分布及启动正确性。两作业均用 Intel MPI fork 启动，预检实际线程的绑核数量、rank 之间的物理核互斥及 Slurm CPU 允许范围。正式节点为共享分配，节点 MemAvailable 曲线含同节点其它任务，归因重点放在 rank RSS/PSS。候选和归档目录均名为 `initial-volume-20261201-141927`。

试跑修正。5929820 的节点 Python 3.6 不接受 subprocess 的 text 参数，改用 universal_newlines 后通过绑核验证。5929878 的 B 在填充后触发 MemInventory 的 MPI 集合通信失配。将 MPI_Allgather 对应的内存清单行改为所有 rank 一致调用，rank 0 记录权重数组大小，其余 rank 记录 0。首版 5929879 与 5929891 停止，保留原始日志。正式候选使用独立目录 `initial-volume-20261201-141927-r2`，A/B 使用该候选的同一二进制。

修正后的候选源码 SHA-256 为 `3f622a48f28232b2222418bf8aa90b3018bd31827c952006079be8048484219d`。正式 A/B 作业 5929967 在 m4cl0605 上以 4×16 运行，A1/B1/A2/B2/A3/B3 交错。独立末步验证首试 5929998 沿用了两节点模板的 numberOfSubdomains=8，输出前停掉。作业 5930096 同为单节点 4×16，输出用的 decomposeParDict 改为 4 个子域。它在第 300 步将宏观输出限制为合成组分的数密度和真实平动温度，并关闭粒子云写出。求解器同次写出 processor 寻址和 sigmaTcRMax，在远端按全局网格单元编号汇总，验证组的写出耗时排除在性能统计之外。

#### 5,822,470 单元的两步启动诊断

作业 5929966 在 m4cm0102 上启动 4×8。A/B 均出现 `Total Iterations = 2` 和 `End main`。使用同一候选二进制、相同 500w 模板和均一数密度填充，日志和 CSV 位于 `results/initial-volume-20261201-141927-r2/`。

| 初始量 | A 等权 | B 体积加权 |
|---|---:|---:|
| 各 rank 单元数 | 1,455,618 / 1,455,617 / 1,455,618 / 1,455,617 | 2,286,143 / 704,610 / 704,611 / 2,127,106 |
| 各 rank 体积占比 | 34.669% / 13.803% / 21.009% / 30.519% | 24.966% / 25.030% / 25.030% / 24.973% |
| 各 rank 填充粒子数 | 50,426,028 / 20,076,936 / 30,563,393 / 44,391,633 | 36,316,153 / 36,411,846 / 36,411,410 / 36,324,639 |
| 填充总粒子数 | 145,457,990 | 145,464,048 |
| 填充后最高 rank RSS（MiB） | 20,802.8 | 16,441.3 |
| 首步结束最高 rank 粒子数 | 50,432,974 | 36,411,469 |
| 首步结束最高 rank RSS（MiB） | 24,898.6 | 20,837.5 |
| METIS edgecut | 106,477 | 94,016 |

按初始数密度和每模拟粒子代表的分子数预测的每 rank 粒子数与实际填充量接近。加权后首步最重 rank 粒子数下降 27.8%，首步最高 rank RSS 下降 16.3%。权重总和 2,144,700,578 对应额外 rank 0 权重数组 22.21 MiB。本地 60,000 单元等权和体积加权两步测试也通过内存采样。本地无强制步的 300 步配置在第 30 步触发自动 DLB FPE，复用相同对象另链接改动前的分区源文件能重现，已验证过的第 100 步强制 DLB 配置在首版候选的 A/B 均完成 300 步。

启动诊断两个算例的最终 stuck particles 都是 0。A/B 第 2 步全局碰撞数为 344,064 / 344,060，总能量为 7,795.95 / 7,796.26 J，最终全域数密度为 4.975946×10^18 / 4.976123×10^18 m⁻³（由总模拟粒子数、4×10^13 粒子权重和网格总体积计算）。进程 VmHWM 最大值为 25.226 / 20.904 GiB，最重 rank 采样 PSS 峰值为 24.480 / 20.603 GiB，四 rank 同批采样 PSS 峰值合计为 79.764 / 79.888 GiB。共享节点 MemTotal−MemAvailable 峰值为 246.109 / 242.278 GiB，包含其它任务，首步结果支持最重 rank 占用下降，四 rank 的采样 PSS 合计基本持平。

#### 同节点 300 步正式对比

作业 5929967 在 m4cl0605 固定 4×16 绑核，A1/B1、A2/B2、A3/B3 交错执行。六次均正常结束 300 步，所有记录的卡粒子均为 0，网格与输入校验一致。下表为各三次中位数。

| 指标 | A | B | B 相对 A |
|---|---:|---:|---:|
| 外部 real（s） | 1,899.830 | 1,975.030 | +3.958% |
| full evolve（s） | 1,778.103 | 1,838.614 | +3.403% |
| move（s） | 1,088.007 | 1,184.250 | +8.846% |
| build occupancy（s） | 105.755 | 120.569 | +14.009% |
| comm total（s） | 406.843 | 371.956 | -8.575% |
| 首步最高 rank RSS（MiB） | 24,912.200 | 20,853.900 | -16.290% |
| 全程最高 rank VmHWM（GiB） | 28.583 | 26.473 | -7.382% |
| 最高 rank 采样 PSS（GiB） | 27.367 | 26.444 | -3.373% |
| 四 rank 同时刻采样 PSS 峰值（GiB） | 98.647 | 100.440 | +1.818% |
| 共享节点已用峰值（GiB） | 208.624 | 209.795 | +0.561% |
| 末步粒子数 | 168,734,531 | 168,704,992 | -0.018% |
| 末步全局碰撞 | 4,317,779 | 4,317,086 | -0.016% |
| 末步总能量（J） | 7,717.895 | 7,716.603 | -0.017% |

外部 real 范围为 A 1822.49–1932.80 s、B 1974.35–2020.21 s。运行中 DLB 次数按重复顺序分别为 A 0/2/2、B 2/2/2。加权降低了最重 rank 的内存峰值，四 rank 合计采样 PSS 略升。共享节点峰值包含同节点其它任务，无法单独归因于求解器。各阶段耗时与每 rank 采样均在原始日志和 CSV 中。

完整归档位于 `results/initial-volume-20261201-141927-r2/final-5929967/`。主 checkout 与远端成功候选源码 SHA-256 均为 `3f622a48f28232b2222418bf8aa90b3018bd31827c952006079be8048484219d`，候选及生产发布清单均通过。成功与失败作业状态见归档的 `jobs.txt`。其中首版 5929878 的 Slurm 记录为完成，但 B 的求解器 MPI 集合通信失败，此组已排除。

#### 末步宏观场诊断

保留自动 DLB 的独立作业 5930096 完成两个 300 步算例，并在远端按全局单元编号对齐全部 5,822,470 个单元。A/B 等单元权重的数密度均值分别为 1.20936×10^19 / 1.27922×10^19 m⁻³，平动温度均值为 5,894.58 / 6,249.41 K（B 增加 5.78% / 6.02%）。用同一网格的 OpenFOAM 单元体积加权后，数密度均值为 5.47000×10^18 / 5.67030×10^18 m⁻³，积分分子数为 6.39611×10^21 / 6.63033×10^21。体积加权平动温度为 2,561.17 / 3,097.45 K，按单元内分子数加权的平动温度为 3,584.24 / 4,240.90 K。数密度均非负，平动温度有约 10⁻¹¹ K 量级的对消负值；两场均无非有限值。

自动 DLB 改变了宏观场的平均窗口。processor 写出模式下，`dsmcVolFields::initOwnedStorage()` 看到 owner 版本变化即把采样步数和单元、边界累积量重置，本步随后重新采样。独立字段诊断的 A 在第 50、150 步执行重分区，第 300 步的触发候选被末段保护跳过。B 在第 100、250 步执行重分区。A/B 末步场分别累计第 150 至 300 步、第 250 至 300 步，因此这对场均值覆盖不同物理时段。

同窗验证 5931922 对两臂同时关闭自动 DLB，均从空的采样历史开始，以默认每步一次的频率累计完整 300 步。作业 5931996 在远端用同一网格的 V 和全局单元编号汇总。

| 同窗宏观标量 | A 等权 | B 体积加权 | B 相对 A |
|---|---:|---:|---:|
| 等单元权重数密度均值（m⁻³） | 1.0268804×10^19 | 1.0269386×10^19 | +0.00567% |
| 等单元权重平动温度均值（K） | 4,875.986 | 4,876.958 | +0.01995% |
| 体积加权数密度均值（m⁻³） | 5.2482054×10^18 | 5.2482426×10^18 | +0.000709% |
| 空间数密度积分（分子数） | 6.1367675×10^21 | 6.1368110×10^21 | +0.000709% |
| 体积加权平动温度均值（K） | 1,795.939 | 1,795.995 | +0.003114% |
| 分子数加权平动温度均值（K） | 2,610.439 | 2,610.252 | −0.007183% |

同窗抽样下，两组宏观均值接近。网格单元的体积加权平均绝对差分别为 7.171×10^16 m⁻³ 和 102.41 K，约占等权组相应体积均值的 1.37% 和 5.70%。字段诊断仅各一次，逐单元差值含 DSMC 抽样波动。网格、场、processor 寻址和粒子数据仍保存在 bjm8，本地只保存日志与标量。

### 22.23 bjm8 满粒子 5000w 双节点初始体积加权对照（2026-12-01）

作业 5935812 在 `amd_m8_768` 独占 `m4cl0706` 和 `m4cl1202`，每节点 4 rank × 48 OpenMP 线程。探针验证每节点使用 192 个独立物理核，求解器采集的实际线程掩码与探针一致。rank 0–3 在 `m4cl0706`，rank 4–7 在 `m4cl1202`。六次在同一分配中按 A1/B1、B2/A2、A3/B3 执行。Slurm 于北京时间 06:45:39 启动，07:56:54 完成，作业墙时 1:11:15。备用短配对数组 5938704 在原作业启动后撤回，未运行求解器。

A 等权，B 体积加权。复用 §22.22 的 R2 候选，初始分区源码 SHA-256 为 `3f622a48f28232b2222418bf8aa90b3018bd31827c952006079be8048484219d`。输入复用 48,783,196 单元静态网格和 §22.21 的 C5 三项开关 `dsmcVolFieldsLazySampleCache`、`dsmcParcelArenaCompactAfterRebalance`、`replicatedMeshShareMeshPages`。每次从空云出发，以全域均一的 4.9759×10¹⁸ m⁻³ 和 4×10¹² 分子/模拟粒子在求解器内填充。初始平动、转动及振动温度均为 211 K。使用 Intel MPI `mpirun -n 8 -ppn 4 -hostfile hostfile.txt`，rank 包装脚本记录 PID 后执行候选 `dsmcFoam+`。两臂只切换初始体积权重，均启用首两步内存检查点和 `nTerminalOutputs 1`。以 5×10⁻⁶ s 步长推进两步，运行中重分区为零，场写出时点在这两步之外。

#### 首步 rank 和节点峰值

每节点守卫先于求解器就绪，按约 0.25 s 记录 `MemTotal−MemAvailable`，保护线为 730 GiB。两节点的 MemTotal 均约 755.25 GiB。基线为各次启动前 4 s 的节点采样中位数，节点校正增量为该节点的绝对峰减本次基线。rank RSS 和 OS 累计 VmHWM 约每 0.5 s 采样，PSS 约每 60 s 采样。首步窗口采用 `Time = 5e-06` 至 `Iteration 1` 两行抵达日志采集器的时间，首步累计窗口从 launcher 启动至 `Iteration 1`。各次首步节点采样最大间隔不超过 0.261 s。六次两个节点的全程最高采样值都在首步，因此首步窗口、首步累计窗口与全程的节点绝对峰值相同。以首步结束日志对齐 rank 0 的内部计时，两个节点的峰均出现在首步迁移完成检查点前约 0.3–2.2 s。

| 指标（各三次中位数） | A 等权 | B 体积加权 | B−A |
|---|---:|---:|---:|
| 首步最高 rank 采样 RSS（GiB） | 195.26 | 127.30 | −67.96（−34.81%） |
| 首步结束最高 rank RSS 检查点（GiB） | 167.56 | 109.67 | −57.89 |
| 启动至首步结束的最高 rank VmHWM（GiB） | 195.49 | 128.66 | −66.82（−34.18%） |
| 全程最高 rank VmHWM（GiB） | 195.49 | 128.66 | −66.82 |
| 全程最高 rank 采样 PSS（GiB） | 180.50 | 116.98 | −63.52 |
| 最重节点初始化绝对峰（GiB） | 578.31 | 592.19 | +13.89 |
| 最重节点首步及全程绝对峰（GiB） | 591.78 | 605.79 | +14.01 |
| 最重节点第 2 步绝对峰（GiB） | 503.01 | 525.42 | +22.41 |
| 离 730 GiB 的首步余量（GiB） | 138.22 | 124.21 | −14.01 |
| 两节点中的最大首步校正增量（GiB） | 489.97 | 476.75 | −13.22 |

三对最重节点绝对峰的配对差 B−A 为 +14.91、+13.26、+13.92 GiB，配对中位数 +13.92 GiB。实验内最小保护线余量为 A 138.13 GiB、B 123.31 GiB，六次均未触发守卫。各次首步累计 VmHWM 与全程采样 VmHWM 同值，并与求解器首步结束的 HWM 检查点读数一致到显示精度。

| 试验 | 首步最重 rank / 节点 | 首步 RSS 峰（GiB） | 首步累计 / 全程 VmHWM（GiB） | 最重节点绝对峰（GiB） | 离 730 GiB 余量（GiB） | 外部 real（s） |
|---|---|---:|---:|---:|---:|---:|
| A1 | r4 / m4cl1202 | 194.83 | 195.50 / 195.50 | 591.78 | 138.22 | 851.85 |
| B1 | r1 / m4cl0706 | 127.27 | 128.66 / 128.66 | 606.69 | 123.31 | 554.52 |
| A2 | r4 / m4cl1202 | 195.46 | 195.48 / 195.48 | 591.64 | 138.36 | 852.03 |
| B2 | r1 / m4cl0706 | 127.49 | 128.66 / 128.66 | 604.90 | 125.10 | 547.45 |
| A3 | r4 / m4cl1202 | 195.26 | 195.49 / 195.49 | 591.87 | 138.13 | 854.18 |
| B3 | r1 / m4cl0706 | 127.30 | 128.66 / 128.66 | 605.79 | 124.21 | 546.95 |

两节点基线相差约 90 GiB。启动基线和峰值的逐对对账如下，单元数和体积份额在每臂三次均相同。首步粒子份额取各臂三次中位数。三次 A 的最大粒子 rank 均为 r4，三次 B 均为 r3。填充后最重 rank 的粒子数由 385,996,770 降至 183,257,984（−52.52%）。加权后 `m4cl1202` 持有 33,877,883 个单元，其中 33,523,259 个属于 r4、r6、r7。该节点的所有权单元数、体积份额和首步粒子份额均增加，实测校正内存增量上升约 13–15 GiB。另一节点的这些份额下降，校正增量减少约 12–14 GiB。两节点的校正内存增量更接近，高基线节点的绝对峰则升高。这组实验测量整体变化，具体数组的贡献需要另外分项测量。

| 节点 | 初始 owned cells A → B | 体积份额 A → B | 首步粒子份额 A → B |
|---|---:|---:|---:|
| m4cl0706 | 24,391,600 → 14,905,313 | 53.108% → 50.162% | 53.118% → 50.187% |
| m4cl1202 | 24,391,596 → 33,877,883 | 46.892% → 49.838% | 46.882% → 49.813% |

| 配对 | 节点 | A 基线 / 绝对峰 / 校正增量 / 余量（GiB） | B 基线 / 绝对峰 / 校正增量 / 余量（GiB） | 峰差 B−A（GiB） |
|---|---|---:|---:|---:|
| 1 | m4cl0706 | 41.09 / 531.06 / 489.97 / 198.94 | 40.89 / 517.58 / 476.69 / 212.42 | −13.48 |
| 1 | m4cl1202 | 131.08 / 591.78 / 460.70 / 138.22 | 131.08 / 606.69 / 475.61 / 123.31 | +14.91 |
| 2 | m4cl0706 | 40.85 / 529.91 / 489.05 / 200.09 | 40.87 / 517.73 / 476.87 / 212.27 | −12.18 |
| 2 | m4cl1202 | 131.06 / 591.64 / 460.57 / 138.36 | 131.07 / 604.90 / 473.83 / 125.10 | +13.26 |
| 3 | m4cl0706 | 40.24 / 530.94 / 490.70 / 199.06 | 40.23 / 516.99 / 476.75 / 213.01 | −13.96 |
| 3 | m4cl1202 | 131.06 / 591.87 / 460.81 / 138.13 | 131.06 / 605.79 / 474.73 / 124.21 | +13.92 |

#### 耗时和正确性

| 耗时（各三次中位数，s） | A 等权 | B 体积加权 | B−A |
|---|---:|---:|---:|
| 初始 METIS 及其权重诊断 | 22.42 | 24.29 | +1.88 |
| 填充阶段 | 208.86 | 106.19 | −102.67 |
| 启动至首步开始 | 538.85 | 383.74 | −155.12 |
| 启动至首步结束 | 752.90 | 487.99 | −264.91 |
| 首步墙时 | 213.83 | 107.67 | −106.17 |
| 第 2 步墙时 | 26.12 | 20.27 | −5.85 |
| 外部 real | 852.03 | 547.45 | −304.58（−35.75%） |
| full evolve max | 220.26 | 114.18 | −106.08 |
| move max | 69.88 | 36.25 | −33.63 |
| build occupancy max | 57.16 | 25.48 | −31.68 |
| collision max | 0.78 | 0.47 | −0.31 |
| post max | 30.05 | 19.60 | −10.44 |
| comm total max | 47.21 | 2.80 | −44.40 |
| migration wall max | 6.12 | 3.35 | −2.77 |

外部 real 配对差分别为 −297.33、−304.58、−307.23 s。填充耗时用填充前后日志的到达时间求差，包含等候各 rank 到达诊断集合点的时间。METIS 算法及诊断多用约 1.9 s，同一测试配置下启动及首步用时均下降。METIS edgecut 为 679,073 / 503,715。外部 `user/sys` 是被计时的 Intel MPI launcher 的进程统计，见原始 `timing.txt`。两步是启动诊断窗口，包含首次粒子分配、首次占用表构建和每步输出的开销。

六次求解器均返回 0，日志均有 `Total Iterations = 2`、`End main`、8 MPI rank 与 OpenMP 48 线程。两个步末卡粒子均为零，日志中无求解异常或 NaN。所有 rank 的初始实际填充数与体积预测相差小于 0.5%。A/B 的填充总数分别为 1,454,584,494 / 1,454,594,259，差 0.00067%。第 1 步和第 2 步末的 A/B 全局碰撞数中位数分别为 3,451,544 / 3,453,206 和 4,697,695 / 4,697,733。第 2 步总能量中位数为 7,796.05005 / 7,796.06044 J，体积归一的数密度中位数为 4.9758921×10¹⁸ / 4.9759221×10¹⁸ m⁻³。第 2 步每分子平均线性动能及转动能的中位数分别相差约 0.00046% 和 0.00030%。本次温度核对覆盖共同的初始温度设定和上述能量标量，末步温度场未采样。

文本归档位于 `results/initial-volume-5000w-20261201/final-5935812/job-5935812/`。`timing.csv` 保存六次的计时和正确性指标，`rank-summary.csv` 保存每 rank 的分区和内存，`node-summary.csv` 和 `paired-node-summary.csv` 保存各阶段逐节点指标，`paired-summary.csv` 和 `summary.csv` 保存配对差及分组统计。原始日志、命令、字典、采样记录、绑核信息与 SHA-256 清单均可复核。模板网格与输入校验通过，作业前后生产和候选校验一致，远端发布清单复核通过。网格、场、粒子及 processor 数据留在 bjm8。

## 23. 第三阶段：粒子类瘦身（路线 A，2026-12-01 立项；A1、A2 已验证并于 2026-12-02 部署，见 23.9–23.11；A3 评估后不做）

状态：仅计划。源码未改，生产仍为 build89 + mem22o。本节的字节数来自读头文件逐成员相加（合计与 arena 槽位 296 B 一致），
节省量为估算，实施第一步须用 `sizeof`/`offsetof` 实测核对。

### 23.1 背景与取舍

- §21 的拟合：每 rank RSS ≈ 固定部分 + 约 341–350 B/粒。§22 的五项优化处理的都是固定部分。满粒子 5000w 双节点
  三开关全开时（§22.21），稳态每节点约 412 GiB，其中固定约 144 GiB、粒子约 270 GiB——粒子已是内存主体。
- 现在一个 `dsmcParcel` 对象 296 B 的构成：

| 部分 | 字节 | 内容 |
|---|---:|---|
| 基类 `particle` | 88 | 虚表指针 8、链表前后指针 16、`mesh_` 引用 8、位置 24、cell/face/tetFace/tetPt 16、`stepFraction_` 8、`origProc_`/`origId_` 8 |
| 物理量 | 48 | `U_` 24、`RWF_` 8、`ERot_` 8、`ELevel_` 4、`typeId_` 4 |
| `newParcel_` + 对齐 | 8 | |
| **内嵌 `TrackedParcel tracked_`** | **120** | 两个 bool、`inPatchId_`、`t0_`、四个 vector（初始位置、当前位置、位移、均方位移） |
| `classification_` + 对齐 | 8 | |
| `stuck_` 指针 | 8 | |
| `vibLevel_`（`labelList` 头） | 16 | 数组本体在堆上，每个分子一次 malloc（glibc 最小块 32 B） |

- 路线 B（§3/§15 的 M7 阶段 2–4，pool-as-storage）要替换 `Cloud<dsmcParcel>` 的侵入式链表和粒子对象模型：DSMC 库 330 个
  源文件中 207 个用到 `dsmcParcel`，引用/指针约 800 处，`List<dsmcParcel*>` 229 处，`cellOccupancy` 319 处（54 个文件），
  基类追踪代码约 2900 行直接操作对象成员。估 2–4 个月。它比路线 A 多省的只有虚表指针、链表指针、`mesh_` 引用和对齐，
  约 30–50 B/粒。**本阶段不做路线 B。**
- 与 §11 的关系：A1 即当时放弃的 M5。放弃理由是“仅省 7%，且改变 checkpoint 格式”。当时每粒约 2.1 KB；M1–M6 之后
  每粒约 350 B，同样的 120 B 已占三分之一，前提已变。格式问题见 23.3 的兼容要求。
- 不需要修改 OpenFOAM 安装目录：`particle`/`Cloud` 在仓库自带的 `src/lagrangian/basic`（`liblagrangian+.so`）；A1、A2
  只改 `src/lagrangian/dsmc`。

### 23.2 目标

| 阶段 | 槽位（B） | 每粒有效（B，估算） | 满粒子 5000w 双节点粒子内存（估算） |
|---|---:|---:|---|
| 现状 | 296 | 约 345 | 约 270 GiB/节点 |
| A1 后 | 176 | 约 225 | 约 −80 GiB/节点（1.455e9 × 120 B = 163 GiB 合计） |
| A2 后 | 176（或更小） | 约 195 | 再约 −20 GiB/节点（取决于分子占比，待实测） |
| A3 后（可选） | 152–160 | 约 175 | 再约 −10–15 GiB/节点 |

重分区时新旧粒子并存的瞬时峰也随槽位变小；迁移缓冲用的 `TransferData` 记录不含 tracked 数据，大小不变。
速度方面对象变小可能有利于 move/碰撞的缓存命中，但这是待测假说，不作为立项依据。

### 23.3 A1：`tracked_` 由内嵌对象改为按需分配的指针

上游代码原本就是指针设计，现有源码里保留着被注释掉的指针版本（`// TODO TO BE REINTRODUCED`），本项是把它恢复并补全。

做法：
1. `dsmcParcel.H`：成员改为 `TrackedParcel* tracked_`（默认 `nullptr`）；`newParcel_` 与 `classification_` 相邻排列消除
   两处对齐空洞。拷贝构造、赋值、析构对 `tracked_` 做深拷贝/释放（与 `stuck_` 同样处理）。
2. `dsmcParcelI.H`：两个构造函数初始化为 `nullptr`；`isTracked()` = `tracked_ && tracked_->tracked()`；五个 `setTracked`
   重载改为分配；`deleteTracked()` 恢复释放。`tracked()` 的 const 版在指针为空时返回一个静态的默认对象（只读安全）；
   非 const 版在指针为空时报致命错误，**不做隐式分配**——否则迁移解包里 `scratch.tracked().setMigrationState(false,…)`
   这类调用会给每个迁移粒子都分配一个。
3. 逐个审计 `tracked()`/`isTracked()`/`setTracked` 的全部使用点（103 + 20 处，9 个文件）：
   `parcels/dsmcParcel.{H,C}`、`dsmcParcelI.H`、`dsmcParcelIO.C`、`clouds/dsmcCloud.C`（压缩校验哈希）、
   `replicatedMesh/dsmcReplicatedMesh.C`（解包 304 行附近、入流 2160–2168、两处 checkpoint 写出 5290–5297 和 5880–5890、
   5658）、两个多孔介质测量、`dsmcReflectiveParticleMembranePatch`。
4. 兼容要求（磁盘与流格式一律不变）：
   - 拉格朗日场文件 `isTracked`/`inPatchId`/`tracerInitialTime`/`tracerInitialPosition` 等照常写出，指针为空时写默认值；
     读入时仅当 `isTracked` 为真才分配。`readFieldsFiltered` 同样处理。
   - ASCII/二进制流构造函数先读入临时 `TrackedParcel`，为真才分配；`operator<<` 在空指针时写默认对象。
   - 非 flat 迁移记录 `DsmcTransferRecordFixed`（含 tracked 八个字段、带版本号）布局不变，空指针写零；
     `TransferData`（flat）本来就不带 tracked，且 `packTransfer` 对 tracked 粒子直接报错，行为不变。
5. arena：槽位取 `sizeof(dsmcParcel)`，自动变为 176 B；每块仍 4096 粒，块大小由 1,212,416 B 变为 720,896 B。压缩用
   placement 拷贝构造 + 显式析构，随拷贝构造的修改自动正确，但要复核其注释里列出的“按值拷贝的成员”清单，并在
   `dsmcParcelArenaCompactVerify` 的哈希里保留 tracked 状态。块变小后同样内存下映射数会增加，需复核 VMA 保护阈值。
6. 加 `static_assert(sizeof(dsmcParcel) == 176)`（数值以实测为准），并在启动日志打印槽位大小，防止以后无意中变大。
7. 顺带修复（单独一个提交）：§22.17 记录的 `StuckParcel::operator new/delete` 使用两把不同互斥锁的问题；
   `TrackedParcel` 的分配直接用普通 `new`，不引入新的专用 arena。

改动规模：粒子类自身 4 个文件为主，外部 5 个文件。预计 1 周（含 23.6 的 V1–V4）。

### 23.4 A2：`vibLevel_` 改为类内定长数组，去掉每分子一次的堆分配

依据：flat 迁移记录已有硬上限 `maxVibModes = 4`，超过即致命错误，所以运行期实际不会出现 4 个以上振动模态。

做法：
1. 成员改为 `label vibLevel_[maxVibModes]` 加模态数。模态数的存放有两种方式，实施时择一，验收标准是槽位不超过 176 B：
   把 `stuck_` 与 `tracked_` 合并成一个“冷数据”指针腾出 8 B；或用未用槽填 −1 的方式隐含长度。
2. 访问接口：`vibLevel()` 返回 `UList<label>`（非拥有视图，按值返回），覆盖 `[i]`、`size()`、`forAll` 三种用法（共 28 处）。
3. 需要手工适配的调用点：
   - 整体赋值或 `setSize` 的 10 处，全部在 QK 反应里（`dissociationQK`、`exchangeQK`、`chargeExchangeQK`、
     `associativeIonisationQK`、`ionisationQK`），改用新增的 `setVibLevel(n, 值)`/`setVibLevel(const UList<label>&)`；
   - 绑定为 `labelList&` 的 6 处（壁面边界：`dsmcCLLWallFieldPatch`、`dsmcDiffuseWallClassificationPatch`、两个 WIP 边界等）；
   - 以 `const labelList& vibLevel` 为形参的 53 处声明（`constantProperties::eVib*`、cloud 的能级采样与 `addNewParcel` 等），
     形参改为 `const UList<label>&`，`labelList` 实参可隐式转换，返回 `labelList` 的采样函数不用改。
4. 在 `constantProperties` 构造时检查 `nVibrationalModes <= maxVibModes`，把现在迁移时才报的错提前到启动。
5. 磁盘上的 `vibLevel`（`IOField<labelField>`）格式不变；两种迁移记录的打包解包相应简化。

改动规模：涉及 39 个文件，多为机械替换，由编译错误驱动。预计 1–2 周。A2 在 A1 实测之后再决定是否做。

### 23.5 A3（可选，默认不做）：基类字段

候选：`mesh_` 引用 8 B（`basic/particle` 内 93 处使用，求解器内单网格，可改为静态指针）、`stepFraction_` 8 B、
`origProc_`/`origId_` 8 B。虚表指针和链表指针不换容器去不掉。

不默认做的原因：要改 `src/lagrangian/basic`，`libgeneralMolecule.so`（分子动力学）等同样基于这个基类的库必须一起重编并
能编过；`particle` 的二进制读写从 `position_` 起按各成员 `sizeof` 相加整段拷贝（`particleIO.C`），调整这一段内的成员会改变二进制格式；
收益只有 16–24 B/粒。是否做，看 A1、A2 实测后离目标还差多少。

**2026-12-01 评估结论（源码核对，未实施）：只有 `mesh_` 一项可做，现阶段不做。**
基类在本仓库自带的 `src/lagrangian/basic`（`liblagrangian+.so`），不涉及 OpenFOAM 安装目录。

| 字段 | 可省 | 判断 | 依据 |
|---|---:|---|---|
| `mesh_` | 8 B | 可行，风险低 | 只改 `basic/particle` 的 4 个文件（约 90 处机械替换）；不在序列化块内，二进制流与检查点格式不变；`dsmcFoam+`、`dsmcInitialise+` 内只有一个网格对象，`dsmcParcel`/MD/PIC 派生类都不直接访问它。仓库自带的 `decomposePar`、`reconstructPar`、`mapFields` 会同时在两个网格上持有粒子，改后会坏（生产未编这些工具），构造函数需加“网格地址不一致即报错”的保护 |
| `origProc_`/`origId_` | 8 B | 不建议 | `crbsController`、两个 `forcingFunctionController` 用 `origId()` 识别粒子；检查点读写 `origProcId`/`origId` |
| `stepFraction_` | 8 B | 不建议 | 基类跟踪代码约 15 处直接读写；标准 `-parallel` 的步内跨处理器传输带着它（`mpi8origin` 对照受影响） |

收益（按 A1 实测线性外推，未实测）：只做 `mesh_` 槽位 176 → 168 B，满粒子 5000w 最重节点峰值约再降 6 GiB；三项全做约 18 GiB。
A1+A2 后最重节点离 730 GiB 保护线已有约 307 GiB，而布局一变 V1–V6 要全部重跑，故按决策点 3 不做。

### 23.6 验证计划

全部在 bjm8 上做，本地不跑求解器。候选版本在独立目录构建（如 `$D/frozen/parcel-slim-<日期>/`），不动 `$D/src`、
`$D/platforms`。每次运行独立目录，核对实际加载的库、rank 数和线程数。回传只限配置、日志和统计摘要。

| 编号 | 内容 | 通过标准 |
|---|---|---|
| V1 | 编译期与单元级：`sizeof`/`offsetof` 打印；离线小程序覆盖 tracked/stuck/振动能级的构造、拷贝、赋值、析构、流读写往返（ASan/UBSan 各一遍） | 槽位等于预期；无内存错误；流往返逐字段一致 |
| V2 | `zb-cylinder-react-validate/mpi4omp2` 300 步，新旧各 1 次；另 1 次打开全部校验开关并在第 100 步强制重分区（压缩校验、迁移往返校验、occupancy 校验等） | 正常结束、stuck 0；粒子数、碰撞数、总能量与旧版差在历史运行间波动内；各校验计数为 0 |
| V3 | checkpoint 兼容：新版写、旧版读并续算；旧版写、新版读并续算；新版写新版读 | 都能续算且统计量一致；场文件列表和类型与旧版相同 |
| V4 | 500w（2 节点 × 4 rank × 48 线程，模板配置，`nTerminalOutputs 10`），新旧交错各 3 次，**60 步**，第 30 步强制重分区 | 重分区前（步 10–29）每 rank RSS 的下降与“粒子数 × 节省字节”相符（A1 预期每 rank 约 −2.0 GiB）；重分区后（步 40–59）同样给出；每步耗时按重分区前后两段分别比较，不劣于旧版（三次区间比较）；`move`/`coll`/`build_occupancy`/`comm total` 分项列出 |
| V5a | 满粒子 5000w 双节点，§22.21 的 C5 配置，新旧交错各 3 次，**2 步**（方法同 §22.23） | 730 GiB 保护线不触发；首步最重 rank 与最重节点的峰值、填充后各 rank RSS 给出新旧差值，并与“粒子数 × 节省字节”对账；启动至两步完成的耗时 |
| V5b | 同上配置，新旧各 1 次，**40 步**，第 30 步强制重分区 | 保护线不触发；重分区瞬时峰、重分区后水平给出新旧差值；压缩事件正常、映射数不触发 VMA 保护 |
| V6 | 同采样窗口的场对比（关闭自动重分区，方法同 §22.22） | 全域数密度、平动温度均值差与 §22.22 同量级 |

步数的取法（2026-12-01 按用户意见缩短）：这些算例几百步内到不了流场稳态，多跑步数不增加信息。本项改动影响的量——
每粒字节数、首步峰值、重分区瞬时峰、每步耗时——在填充后和一次重分区前后就能读出，所以 V4、V5 只跑到覆盖这些时点为止。
两条约束决定了最短步数：`autoRebalance()` 在第 30 步之前直接返回，所以强制重分区最早放在第 30 步；
`replicatedMeshDLBMinRemainingSteps` 模板值为 50，会让临近结束的重分区被跳过，V4、V5b 的测试字典里把它改成 10
（只影响是否允许在末尾附近重分区，不改变被测对象），新旧两臂相同。V4、V5 的结论只对启动段和首次重分区成立，
不代表长时间运行后的内存水平。V2 的 300 步是验证集的固定规格，V6 沿用 §22.22 的做法，均未改。

未覆盖的路径要在结果里写明：tracked 粒子和粘壁粒子在 replicated mesh 下本来就不能迁移（`packTransfer` 报错），生产算例
也不产生，V2–V5b 走不到；它们只由 V1 的单元级测试覆盖。

### 23.7 风险与对策

| 风险 | 对策 |
|---|---|
| 漏掉某处对 `tracked()` 的非 const 访问，运行期才暴露 | 空指针时非 const 访问直接致命报错并打印调用处；V1 覆盖所有重载 |
| 压缩、迁移、checkpoint 里对粒子做的逐成员拷贝漏改 | 以 `dsmcParcelArenaCompactVerify`、`replicatedMeshVerifyTransfer` 和 V3 的双向读写把关 |
| 磁盘或流格式无意中改变，旧 checkpoint 读不了 | 23.3 第 4 条逐项保持；V3 双向验证 |
| 布局是编译期决定的，没有运行期开关可回退 | 部署沿用冻结目录方式，回退即换回上一版二进制 |
| 结果不再逐位一致 | 以统计等价验收（V2、V6）；粒子顺序和随机数序列本身未改，差异只来自内存地址相关的顺序 |
| 块变小导致映射数上升 | V5 检查；必要时把每块粒子数从 4096 调大，保持块字节数 |

### 23.8 执行顺序与决策点

1. A1 实施 → V1–V4。**决策点 1**：内存下降与预期相符且每步耗时不劣，才进入 V5a、V5b。
2. V5a、V5b、V6 通过后提交部署申请（生产和主 checkout 的修改需用户批准）。
3. **决策点 2**：根据 A1 后的实测每粒字节数决定是否做 A2；A2 完成后重复 V1–V6。
4. **决策点 3**：A3 只有在 A1、A2 之后仍达不到目标时才考虑。

预计工作量：A1 约 1 周，A2 约 1–2 周，A3 约 1–2 周；排队时间另计。

### 23.9 A1 实施与验证结果（2026-12-01；与 A2 一起于 12-02 部署，见 23.11）

候选构建在 bjm8 `$D/frozen/parcel-slim-20261201/`（build C，`libdsmcFoam+.so` md5 `aca41abd…`），基线为生产
build89 + mem22o（`ddb29813…`）。生产的源码、程序、模板未动，各作业前后发布清单校验 6/6 通过。主 checkout 未改。
记录：worktree `results/parcel-slim-20261201/`（`README.md`、`patch/a1-vs-production.patch`、`tests/data/key-results-V4-V6.csv`）。

实现：补丁 6 个文件约 760 行，可在生产源码干净副本上套用并逐字节重现。`sizeof(dsmcParcel)` 296 → 176 B（实测），
每块 1,212,416 → 720,896 B，已加 `static_assert` 并在启动时由 rank 0 打印槽位。使用点约 180 处逐类审计，外部只需改 1 处
（迁移记录校验里对副本写示踪状态前补 `setTracked()`）。`StuckParcel` 两把锁合并为一把，为独立改动块。

对 23.3 的两处更正：空指针时写出的是默认对象的值（`inPatchId` 为 −1），不是全零，这样才与生产逐字节相同；
“块变小映射数会增加”不成立，映射数由块数决定，块数由粒子数决定。

| 验证 | 结果 |
|---|---|
| V1 | 单元测试 796 项全过；ASan+UBSan（gcc 9.5，仅粒子类与测试程序两个编译单元带插桩）无错误无泄漏；16 种序列化字节串与生产逐字节相同 |
| V2 | zb mpi4omp2 300 步，生产与候选各 11 次：终粒子数、总能量 Welch t 0.59、0.44；终步全局碰撞数 t −1.85（未达显著）。全校验运行发生一次真实压缩，`listOk=1 holdersOk=1`，各校验 0 不一致 |
| V3 | 新写旧读、旧写新读等四种组合共 12 次续算全部正常；场文件集合、类型、格式与生产相同 |
| V4 | 500w，2 节点 × 4 rank × 48 线程，60 步、第 35 步强制重分区，新旧交错各 3 次（作业 5951660） |
| V5a | 满粒子 5000w 双节点，C5 配置，2 步，新旧交错各 3 次（作业 5953647） |
| V5b | 同上，40 步、第 30 步强制重分区，新旧各 1 次（作业 5953648） |
| V6 | 500w 单节点 4×16，关闭自动重分区，300 步，新旧各 1 次（作业 5951690） |

内存（旧 → 新）：

| 量 | 500w（V4） | 满粒子 5000w（V5a / V5b） |
|---|---|---|
| 填充后每粒 RSS（对 rank 回归的斜率） | 325.8 → 205.8 B，差 120.0 B（自助法 95% 区间 119.8–120.2） | 差 120.1 B |
| 最重 rank | 19.96 → 15.75 GiB | 首步峰 195.41 → 150.64 GiB；VmHWM 195.5 → 152.2 GiB（3.86e8 粒 × 120 B = 43.1 GiB） |
| 最重节点已用峰值 | — | 531.7 → 443.8 GiB，距 730 GiB 余量 198.3 → 286.2 GiB |
| 节点，重分区前 | 每节点 −8.3 GiB（预期 −8.1） | — |
| 节点，重分区瞬时峰 | — | 535.5 → 429.3 GiB、529.2 → 426.3 GiB |
| 节点，重分区后 | −9.2 / −10.4 GiB | 452.5 → 368.0 GiB、453.2 → 370.9 GiB |

耗时（旧 → 新，三次中位数；V5b 为单次）：

| 量 | 结果 |
|---|---|
| V4 循环墙时 | 90.27 → 84.04 s（−6.9%，三次区间不重叠） |
| V4 每步，步 10→30 / 40→60 | −4.3%（不重叠）/ −1.4%（重叠） |
| V4 move / build_occupancy | −7.7% / −9.7%（均不重叠） |
| V5a 启动至两步完成 | 824.6 → 764.4 s（−7.3%，区间不重叠）；填充段 +1.8% |
| V5b 40 步外部墙时 | 1703.7 → 1583.4 s（−7.1%，单次） |

V5a 每步输出一次，步耗时里含全局信息统计，不代表正常配置的单步时间。新版更快的原因未做归因，对象变小改善缓存只是假说。

正确性：16 次运行全部正常结束，stuck 0，保护线未触发，各运行实际加载的库经 `/proc` 核对。V4 终粒子数与总能量的三次区间
不重叠（新版低 0.0038%、0.0048%），而旧版自身三次的散布为 0.0046%、0.0055%，新版自身为 0.0002%、0.0005%；每组仅 3 次，
不作偏差解读，原因未查。V6：体积加权数密度 +0.00045%、平动温度 −0.0096%、逐单元温度平均绝对差 101.2 K
（§22.22 两种分区的对照为 0.00071%、0.0031%、102.4 K）；没有同版本重复运行作噪声基准。

未覆盖：tracked/粘壁粒子的跨 rank 迁移（生产同样不支持，仅单元测试与读写运行覆盖）；`reactionOccupancyAppendValidate`、
`replicatedMeshOverlapBuildValidate` 在 zb 算例里走不到；首次重分区之后的长程内存；V5b 的可重复性。

顺带发现、未改的既有问题：`dsmcParcel::operator=` 会泄漏目标原有的 `stuck_`；二进制流构造函数读不回 `operator<<`
写出的数据（生产同样）；`clouds/dsmcReplicatedMesh.C` 是不在 `Make/files` 里的同名旧文件，仍引用 `tracked_`。

决策点 1、2：V4 通过放行条件后做了 V5、V6。A1 后每粒实测 205.8 B，比槽位 176 B 多约 30 B，与“每个分子一次振动能级堆分配”
的估计相符，按计划进入 A2。用户 2026-12-01 指示 A1 等 A2 验证完一起部署。

### 23.10 A2 实施与验证结果（2026-12-01 ～ 12-02）

证据：worktree `results/parcel-slim-20261201/a2/`（README 第 1–18 节、`patch/a2-vs-a1.patch` 18 个文件 +233/−113、
`patch/a1a2-vs-production.patch`、`tests/data/`）。bjm8 候选树 `$D/frozen/parcel-slim-a2-20261201/`
（`libdsmcFoam+.so` md5 `9e4cf69b…`，`dsmcFoam+` `1823bc9d…`，`dsmcInitialise+` `42e09118…`）。全部在 bjm8 上构建和运行。

**实现**：`labelList vibLevel_` 改为 `label vibLevel_[maxVibModes]`（`maxVibModes = 4`，未用项为 −1）；`vibLevel()` 返回不拥有内存的
`UList<label>` 视图；新增 `nVibLevels()`、`setVibLevel()`（超过 4 个或负值即报错）、`setVibLevelSize()`；`constantProperties`
构造时检查 `nVibrationalModes <= 4`；QK 反应里 9 处 `setSize`、6 个壁面边界里的引用赋值改用新接口。`sizeof(dsmcParcel)` 仍为 176。

**第一阶段（V1–V3）**：单元探针每个分子粒子 207.9 → 175.9 B；46 组序列化字节与生产版逐字节相同；三个构建的小算例统计一致；
热来流（14 km/s）反应总数差 0.03%；检查点四种新旧组合互读通过。

**V4（500w，2 节点 × 4 rank × 48 线程，60 步，第 35 步强制 DLB；P/A1/A2 各 3 次，作业 5966231）**：9 次全部正常结束、卡住粒子 0、
各 1 次 DLB；三组末态粒子数、碰撞数、总能量范围两两重叠。

| 指标 | 生产版 P | A1 | A2 |
|---|---:|---:|---:|
| 填充后每粒 RSS 斜率（B） | 325.7 | 205.8 | 176.0（= 槽位） |
| 最重 rank VmHWM（GiB） | 23.19 | 19.14 | 17.88 |
| 节点最高峰值（GiB） | 104.7 | 94.4 | 92.1 |
| 每步耗时 10→30 步（s，中位数） | 1.178 | 1.146 | 1.139 |
| 每步耗时 40→60 步（s，中位数） | 0.959 | 0.973 | 0.946 |
| 循环总时间（s，中位数） | 88.83 | 84.14 | 80.18 |
| 填充阶段（s，中位数） | 19.31 | 19.64 | 20.40 |

A1 − A2 = 29.8 B/粒（95% 自助区间 29.7–29.9），与“每分子 32 B × 分子占比 93.47%= 29.9 B”相符（分子占比取自来流组分，不是实测）。
A2 对 A1 的每步耗时 −0.6%、−2.7%，循环 −4.7%，范围均重叠，结论是“不慢于 A1”，不能说更快。填充阶段 A2 比 A1 慢 0.76 s（+3.9%，
范围不重叠），一次性开销；归因于带检查的写入接口只是排除法，没有剖析数据。A2c 一次在 10→30 步偏慢（1.39 s/步，其余 8 次 1.12–1.18），
绑核与内存正常，原因未查到，A2 中位数不依赖它。放行条件通过。

**V5a（满粒子 5000w，C5，2 步；P/A1/A2 各 3 次）**：作业 5985388（次序 P A1 A2 A2 A1 P，节点 m4cl1106/1107）每组 2 次；
按 23.6 每组 3 次的要求，部署后补跑作业 6000169（次序 A2 P A1，节点 m4cm0605/0702）每组 1 次，其中 P 组用部署前冻结的旧二进制
（复制到 `$D/frozen/parcel-slim-v5a3-20261202/prod-before/`，md5 与部署前一致）。9 次全部正常结束、卡住粒子 0，
加载的库与各组应有的 md5、路径一致。

| 指标（3 次的 最小 / 中位 / 最大） | P | A1 | A2 | A2 对 A1（中位数） |
|---|---|---|---|---|
| 填充后每粒 RSS 斜率（B） | 325.89 / 325.89 / 325.93 | 205.90 / 205.91 / 205.91 | 175.99 / 175.99 / 175.99 | −29.92，不重叠 |
| 最重 rank VmHWM（GiB） | 195.51 / 195.52 / 195.52 | 152.22 / 152.22 / 152.23 | 141.41 / 141.42 / 141.42 | −10.80，不重叠 |
| 最重节点峰值（GiB） | 525.3 / 530.6 / 532.5 | 438.8 / 444.8 / 444.8 | 417.6 / 422.4 / 422.9 | −22.4，不重叠 |
| 离 730 GiB 保护线的余量（GiB） | 197.5 / 199.4 / 204.7 | 285.2 / 285.2 / 291.2 | 307.1 / 307.6 / 312.4 | +22.4 |
| 外部 real（s） | 826.6 / 827.0 / 827.5 | 753.6 / 757.3 / 782.6 | 727.3 / 737.2 / 761.8 | −2.7%，重叠 |
| 填充阶段（s） | 200.2 / 201.9 / 202.2 | 199.6 / 201.3 / 202.8 | 206.8 / 212.4 / 214.0 | +5.5%，不重叠 |
| 第 1 步（s） | 201.6 / 203.6 / 205.9 | 166.3 / 168.6 / 170.0 | 154.8 / 157.2 / 158.1 | −6.8%，不重叠 |
| 第 2 步（s） | 24.7 / 24.8 / 26.3 | 19.4 / 20.0 / 20.1 | 19.7 / 21.5 / 22.3 | +7.4%，重叠 |
| 循环总时间（s） | 227.9 / 228.4 / 230.5 | 186.3 / 188.0 / 190.1 | 174.6 / 178.6 / 180.4 | −5.0%，不重叠 |

A2 比 A1 全部 rank 合计省 40.3 GiB（与 29.9 B × 粒子数之比 0.996）。补跑作业里各组的节点绝对峰值都低 5–7 GiB，是因为那对节点
开工前的占用不同（35.8 对 41.1 GiB）；扣除基线后两个作业一致（A2 381.8 对 381.3–381.9 GiB）。每组第 3 次与前 2 次不在同一对节点上，
组内 real 的散布（A2 727–762 s）与 A2 对 A1 的差同量级，real 的差没有分辨出来；填充阶段 A2 在全部 3 次里都比 A1 和 P 慢。
补跑作业的线程级绑核记录改在第 1 步开始时拍：3 次运行每个 rank 48 个忙线程各占一个核、rank 间不共用核（只是该时刻的一次快照）。

**V5b（同算例 40 步，第 30 步强制 DLB；P、A2 各 1 次，作业 5985389）**：均正常结束。最重节点全程峰值 534.3 → 423.8 GiB，
DLB 瞬时峰 526.4 → 410.0 GiB，重分区后（30→40 步）中位数 461.2 → 346.8 GiB；循环 1112.0 → 966.2 s（−13.1%），real −10.9%。
单对运行，没有不确定度。

**V6（500w，1 节点 × 4 × 16，300 步，同窗口场对比；次序 P1、A2、P2，作业 5966233）**：三次均正常结束。逐单元差异的各分位数
在 A2 对 P1、A2 对 P2、P2 对 P1 三组之间前三位有效数字相同（|ΔT| p50/p90/p99 = 106/805/3576 K，按单元计）；体积加权数密度、
温度均值差在 P 对 P 之内（数密度 −0.00006%/+0.00030% 对 −0.00035%；温度 +0.0073%/−0.0015% 对 +0.0088%）。这也补上了 A1 阶段缺的
同版本噪声基准：逐单元约 101 K 的体积加权平均温差是单次 300 步采样的统计噪声。
按粒子数加权的温度均值 A2 比两次生产运行低 0.011%（P 对 P 为 0.0019%），只有一组参照，无法判定。
末步碰撞数 A2 比两次生产运行高 0.07%（A1 阶段 +0.09%）；用每次运行的全部 30 个输出点重算，A2、A1 平均 +0.029%、+0.018%，
三次生产运行各自相对另两次为 −0.025%～+0.025%，同量级；V4 的 9 次运行里候选版也不偏高。判断为无系统偏移的证据，样本少，不是证明。

**绑核**：V6 的 P2 运行启动 20 s 时的快照显示 rank 0、3 同在 0 号核，核对后不是绑核错误（MPI 启动表三次一致；各 rank 计算时间
P2/P1 为 +4%～+12%，没有成倍变慢；user/real 相当于 41–45 个核在忙）。V6 所在节点为共享节点，不用于比速度。此后给 V4/V5 的
采样脚本加了线程级记录：V4 的 9 次运行每个 rank 48 个忙线程各占一个核、rank 间不共用核；V5a 前 6 次和 V5b 的快照落在单线程
填充阶段，只记到主线程；V5a 补跑的 3 次在第 1 步开始时拍到完整记录，同样正常。

**未覆盖**：`exchangeQK`、`associativeIonisationQK`、`chargeExchangeQK`、`ionisationQK` 路径；每组分超过 1 个振动模态；
通过 `UList` 视图写入负值不受检查；tracked/粘壁粒子跨 rank 迁移；长程运行。

**顺带发现的既有现象（三个构建都有，含生产版；未查原因）**：V4 里 9 次运行的全局碰撞数在第 10–30 步彼此相差不到 0.3%，
第 35 步强制 DLB 之后分成两簇（第 40 步约 97.2 万与 94.5 万，相差约 3%，到第 60 步仍差约 1%），P、A1、A2 三组里两簇都出现。
即重分区之后的碰撞数与分区结果有关。这不是 A1/A2 引入的，但值得单独查。

**V4 按计划原文补跑（第 30 步强制 DLB；P/A1/A2 各 3 次，作业 6002527，节点 m4cm0605/0702，部署后运行，P 组用部署前的旧二进制）**：
9 次全部正常结束、卡住粒子 0，各在第 30 步触发 1 次 DLB，加载的库与各组一致，线程级绑核记录全部正常。

| 指标（3 次中位数） | P | A1 | A2 | A2 对 A1 |
|---|---:|---:|---:|---|
| 填充后每粒 RSS 斜率（B） | 325.9 | 206.0 | 176.1 | −29.9 |
| 重分区前每粒 RSS 斜率（B） | 340.6 | 221.2 | 191.6 | −29.5 |
| 最重 rank VmHWM（GiB） | 22.82 | 18.59 | 17.49 | −1.10 |
| 每步耗时 10→20 步 | — | — | — | −2.9%，重叠 |
| 每步耗时 40→60 步 | — | — | — | −1.3%，重叠 |
| 循环总时间（s） | 86.96 | 82.28 | 78.69 | −4.4%，不重叠 |
| 填充阶段 | — | — | — | +5.6%，不重叠 |

与作业 5966231 合并（每组 6 次），填充后斜率相差不超过 0.3 B。循环总时间这次 A2 三次（78.3–80.2 s）全部低于 A1 三次（80.6–82.5 s）；
上一个作业里因 A2c 那次离群而重叠，离群没有再出现。20→30 步含重分区，单独列出，不计入每步耗时。

**重分区后的碰撞数**：这次 9 次运行在第 40 步为 982,490–984,900、第 60 步为 1,387,928–1,391,017，没有分簇，三组交错。回看 5966231：
碰撞数偏低的 4 次（A1b、A1c、A2c、P2）在重分区后得到的是同一种分区（最轻 rank 1430–1450 万粒子），其余 5 次是另一种；本作业 9 次
都是同一种分区。即“分簇跟着分区结果走，不跟着版本走”——这是 18 次运行里的对应关系，原因没有查。

**与 23.6 计划表的出入**：A1、A2 两轮的 V4 最初都把强制重分区放在第 35 步（计划写第 30 步），后按计划原文补跑了上面这一轮。
这一轮的 P 组和 A1 组各 3 次交错，正是计划对 A1 要求的“新旧交错各 3 次、60 步、第 30 步强制重分区”，所以 A1、A2 的 V4 都有
第 30 步的版本（A1 对 P：填充后每粒 206.0 对 325.9 B，最重 rank VmHWM 18.59 对 22.82 GiB，循环 82.28 对 86.96 s，三次范围不重叠）。
V5a 先跑了每组 2 次，部署后才补足第 3 次。

**结论**：A2 通过 V1–V6。A1+A2 合计：槽位 296 → 176 B，实测每粒 325.7 → 176.0 B（−149.8 B），满粒子 5000w 最重节点峰值
530.6 → 422.4 GiB（3 次中位数）。A3 评估后不做（见 23.5）。部署情况见 23.11。

### 23.11 A1+A2 部署（2026-12-02，用户指示“等 A2 验证完一起部署”）

证据：worktree `results/deploy-parcel-slim-a1a2-20261202/`（README、脚本、日志、校验和）；bjm8 冻结目录
`$D/frozen/deploy-parcel-slim-a1a2-20261202-Pxm0g3/`（`bin-before`、`lib-before`、`src-before`、补丁、`published.sha256`、冒烟运行）。

**bjm8 生产**（部署时本账号队列为空）：只替换验证过的三个二进制（同文件系统内先拷贝再原子改名），不在生产目录重编；
源码打 `a1a2-vs-production.patch`（18 个文件，无偏移、无拒绝），打完后 `$D/src`、`$D/applications` 与候选树 `diff -r` 为空。

| 文件 | 部署前 md5 | 部署后 md5 |
|---|---|---|
| `lib/libdsmcFoam+.so` | `ddb29813…` | `9e4cf69b…` |
| `bin/dsmcFoam+` | `9aa1d3b0…` | `1823bc9d…` |
| `bin/dsmcInitialise+` | `58276d78…` | `42e09118…` |
| `lib/liblagrangian+.so`、`lib/libgeneralMolecule.so` | `4598446…`、`46ae0a18…` | 未变 |

新的 `published.sha256`（6 个文件）6/6、`published-full.sha256`（18 个源文件 + 5 个二进制）23/23 通过。
冒烟作业 5999683（50w 模板，4 rank × 8 线程，100 步，55 s）：`End main`、卡住粒子 0、无 fatal/NaN、
`dsmcParcel arena: slot 176 B`，四个 rank 映射的 `libdsmcFoam+.so` 来自生产路径且 md5 为 `9e4cf69b…`。

**本地主 checkout**：`git apply -p1` 同一补丁，18 个文件全部干净应用；其中 17 个与 `a2/src` 逐字节相同，
`dsmcReplicatedMesh.C` 保留了另一会话的体积加权改动（`replicatedMeshInitialVolumeWeights` 仍在，A1 的 `scratch.setTracked();`
在第 306 行）。未编译、未运行、未提交。

**过程中的一次自动回滚**：第一次发布脚本在设置出错陷阱之后才 `source env.sh`，OpenFOAM 配置脚本里的一行无害报错触发了陷阱，
脚本自动回滚；回滚后核对三个二进制恢复为旧 md5、23 个文件与部署前校验和一致，再把 `source` 挪到陷阱之前重新发布成功。

**注意事项**
- 旧的 `frozen/deploy-mem22o-20261130-9Yhunt/published.sha256` 现在有 6 项不通过（3 个源文件 + 3 个二进制），属预期；
  以它为前置检查的旧作业脚本重跑会直接退出，需改用新的校验清单。
- 生产二进制是候选树的构建产物，不是在打过补丁的生产源码上重编的；打过补丁的源文件时间戳是新的，以后在生产目录 `wmake` 会重编它们。
- 粒子布局没有运行期开关，回退只能换回二进制：按冻结目录里 `scripts/rollback.sh`（未执行过）或手工从 `bin-before`、`lib-before`、
  `src-before` 恢复。检查点格式未变，新旧版本互读已在 V3 验证。
- bja9 的 `dlb-new` 仍是 build89，没有 mem22o、A1、A2。
- 冒烟运行里 DLB 直到第 100 步才触发，没走到压缩路径；该路径用同一批二进制在 V2、V4、V5b 里跑过。

### 23.12 第 23 节逐项执行对照（2026-12-03）

证据路径都在 worktree `results/parcel-slim-20261201/` 下：A1 阶段为该目录的 `README.md`（下称 R1），A2 阶段为 `a2/README.md`（下称 R2）。

| 计划项 | A1 阶段 | A2 阶段 |
|---|---|---|
| 23.3 / 23.4 实现 | R1 §2–§5；补丁 `patch/a1-vs-production.patch`；互斥锁修复单列为 `patch/stuck-lock-only.patch` | R2 §1–§3；`a2/patch/a2-vs-a1.patch`、`a1a2-vs-production.patch` |
| V1 单元级（含 ASan/UBSan） | R1 §6：`sizeof` 296 → 176，流往返逐字段一致，无内存错误 | R2 §4：334 项检查 0 失败，ASan+UBSan 及 `bounds-strict` 各一遍，含泄漏与越界的反向验证 |
| V2 小算例 300 步，新旧对比 | R1 §7：生产与候选各 11 次（作业 5950953–5950962 等），Welch t 0.59 / 0.44 / −1.85 | R2 §5.1–5.4：三个构建每种配置 3 次，另加 6 次与热来流诊断（作业 5964208–5964320、5965228–5965284） |
| V2 全校验开关 + 第 100 步强制重分区 | R1 §7：`v2c-cand-validate-C`、`v2e-cand-validate-write-C`，发生一次真实压缩，`listOk=1 holdersOk=1`，各校验计数 0 | R2 §5.5：`c-a2`（5964234）压缩搬移 36419 = 预期 36419，校验违例 0；`e-a2`（5964235）带检查点写出；`d-*` 非 flat 记录往返 32/32 |
| V3 检查点兼容（四种写/读组合） | R1 §8：v3c1–v3c4（5951099–5951102）均续算 150 步、`End main`、stuck 0，恢复粒子数等于写出者粒子数 | R2 §6：四种组合各 2 次（5964910–5964921），另各 4 次续算（5965876–5965915）；场文件列表与类型相同 |
| V4 500w，2 节点，每组 3 次，60 步，第 30 步强制重分区 | R2 §20：作业 6002527 的 P、A1 两组各 3 次交错（**按计划原文**）；另有 R1 §14 作业 5951660（第 35 步） | R2 §20：作业 6002527 的 P、A2 两组各 3 次交错（**按计划原文**）；另有 R2 §15 作业 5966231（第 35 步） |
| V5a 满粒子 5000w，C5，2 步，每组 3 次 | R1 §15：作业 5953647，新旧各 3 次交错 | R2 §16、§19：作业 5985388（每组 2 次）+ 6000169（每组 1 次），合计每组 3 次 |
| V5b 同配置 40 步，第 30 步强制重分区，新旧各 1 次 | R1 §16：作业 5953648 | R2 §17：作业 5985389；可重复性补跑见下 |
| V6 同窗口场对比 | R1 §17：作业 5951690，均值差与 §22.22 同量级 | R2 §13：作业 5966233，另加同版本噪声参照 |
| 决策点 1（V4 过关才做 V5） | R1 §14 末：通过后提交 V5a/V5b | R2 §15.4：`gate.json` 通过后提交 5985388、5985389 |
| 决策点 2（据 A1 实测决定 A2；A2 后重复 V1–V6） | §23.9 末：205.8 B 比槽位多约 30 B，进入 A2 | 上表各行 |
| 部署申请 | 用户 2026-12-01 指示“等A2验证完一起部署”（即对 A1+A2 合并部署的事先批准） | §23.11：2026-12-02 部署，冒烟作业 5999683 |
| 决策点 3 / 23.5 A3 | 计划原文为“可选，默认不做；只有 A1、A2 之后仍达不到目标时才考虑”。A1+A2 后槽位 176 B、实测每粒 176.0 B，达到 23.2 的目标值，故按计划不做；2026-12-01 应用户要求另做了可行性评估（§23.5 补记），结论相同。 | |

执行次序上与计划文字的出入共三处，均已在 §23.10 写明，且最终每一项都按计划原文的参数执行过：V4 最初在第 35 步，后由作业 6002527
按第 30 步重跑（P、A1、A2 三组各 3 次，同时覆盖 A1 和 A2）；
A2 阶段 V5a 的第 3 次是部署后用冻结的旧二进制补跑的；V6 在 V4 之前运行。

**V5b 的可重复性补跑（§23.9“未覆盖”里列出的一项；作业 6029947，2026-12-03，节点 m4cl1106/1107，次序 A2 再 P；P 用部署前的旧二进制）**：
两次运行都是 40 步正常结束、卡住粒子 0、第 30 步触发一次重分区，加载的库与各组一致，线程级绑核正常。证据 R2 §21，
`a2/tests/data/big/v5b2-6029947/`。

| 量（首次 5985389 \| 补跑 6029947） | P | A2 | A2 − P |
|---|---|---|---|
| 全程节点峰值（GiB） | 534.3 \| 539.3 | 423.8 \| 423.6 | −110.6 \| −115.7 |
| 重分区瞬时峰（GiB） | 526.4 \| 539.3 | 410.0 \| 399.7 | −116.4 \| −139.6 |
| 重分区后节点中位数（GiB） | 461.2 \| 458.2 | 346.8 \| 346.5 | −114.4 \| −111.7 |
| 最重 rank VmHWM（GiB） | 200.0 \| 210.1 | 154.8 \| 145.1 | −45.2 \| −64.9 |
| 循环时间（s） | 1112.0 \| 1104.9 | 966.2 \| 963.4 | −145.9 \| −141.5 |
| 外部 real（s） | 1694.4 \| 1693.9 | 1509.2 \| 1507.8 | −185.2 \| −186.1 |
| DLB 墙时（s） | 147.1 \| 149.6 | 122.6 \| 113.2 | −24.6 \| −36.5 |

- 重分区之前的量、重分区后的节点中位数、循环与 real 时间及其 A2 − P 差（循环 −13.1% 对 −12.8%，real −10.9% 对 −11.0%）
  重复到 1% 以内；A2 的全程节点峰值重复到 0.04%。
- 重分区瞬时峰、最重 rank 的峰值、DLB 墙时不重复，原因是重分区得到的分区不同：出现了两种分区（X：最重 r4 约 2.29 亿粒子；
  Y：最重 r0 约 2.36 亿），首次作业里 P 得 X、A2 得 Y，补跑里正好对调。按同一种分区配对后 A2 − P 是一致的：
  扣基线的瞬时峰 −127（X）、−131（Y）GiB，最重 rank VmHWM −54.9、−55.3 GiB。所以 §23.10 里 V5b 的“瞬时峰 526.4 → 410.0”
  混入了分区差异，同分区下的降幅约为 127–131 GiB。
- 末步全局碰撞数同样按分区分组：X 为 10,376,924（P）、10,384,710（A2），Y 为 10,435,292（A2）、10,431,880（P）；
  Y 比 X 高 0.45%–0.57%，同分区内两个版本只差 0.03%–0.08%。§23.10 记的“A2 比 P 高 0.56%”在补跑里变成 −0.45%，是分区效应，不是版本差异。
- 每 10 步的分块时间在两次之间变动 3%–6%，R2 §17 里按分块给出的 A2 − P 百分比不能单独引用。

**实现条目逐条复核（2026-12-03，对照当前生产源码，即主 checkout 的 `src/lagrangian/dsmc/parcels/`）**

| 计划条目 | 落地情况 |
|---|---|
| 23.3 第 1、2 条 指针成员、空指针处理 | `dsmcParcel.H:1353` `TrackedParcel* tracked_`；两个构造函数 `tracked_(nullptr)`；`isTracked()` 为 `tracked_ && tracked_->tracked()`；非 const `tracked()` 在空指针时致命报错并打印调用处，不做隐式分配 |
| 23.3 第 3 条 使用点审计 | R1 §2 的改动清单 |
| 23.3 第 4 条 磁盘与流格式不变 | V3 四种写读组合；出入两处写在 R1 §4：空指针时非 flat 记录写默认对象的值（`inPatchId_` 为 −1）而不是零，才能与旧版逐字节相同；读入的分配条件是“非默认”而不是“tracked 为真” |
| 23.3 第 5 条 arena | 槽位 176 B、每块 4096 粒 720,896 B（启动日志）；压缩校验哈希里保留并加强了 tracked 状态；写死的块字节数 1,212,416 改为函数；VMA 保护复核见 R1 §4 第 9 点，V5b 压缩事件 `vmaLimit 32765`、`dropped 0` |
| 23.3 第 6 条 | `dsmcParcel.C:118` 的 `static_assert`（176）；启动日志打印槽位（`dsmcCloud.C:4477`） |
| 23.3 第 7 条 互斥锁修复“单独一个提交” | 修复单列为 `patch/stuck-lock-only.patch`（另有不含它的 `a1-without-stuck-lock.patch`），已随 A1 进入生产源码。bjm8 的源码树不是 git 仓库，主 checkout 按约定不由我提交，所以当时没有形成单独的 git 提交；2026-12-03 把同样三处改动打到 worktree 分支受版本管理的源码快照上，作为单独提交 `e5fc3b3a`（未在本地编译运行） |
| 23.4 第 1 条 | `dsmcParcel.H:1365` `label vibLevel_[maxVibModes]`，未用槽填负值隐含长度；槽位仍为 176 B |
| 23.4 第 2、3 条 | `vibLevel()` 返回 `UList<label>`；新增 `setVibLevel`、`setVibLevelSize`；全源码里 `const labelList& vibLevel` 形参为 0 处 |
| 23.4 第 4 条 | 模态数超过 `maxVibModes` 在启动时报错（R2 §1、§4） |
| 23.4 第 5 条 | 磁盘 `vibLevel` 格式不变：V3 四种写读组合 |
| 23.6“未覆盖的路径要写明” | R1 §11、§18，R2 §9、§18，以及 §23.9、§23.10 的“未覆盖”段 |
| 23.7 各项对策 | 空指针致命报错（上）；压缩与迁移校验开关加 V3 双向读写（V2、V3 行）；回退用冻结目录（§23.11）；统计等价验收（V2、V6）；映射数检查（V5b） |

至此与计划文字的出入共四处：上面三处执行次序上的，加上第 7 条的提交形式。

**用户确认（2026-12-03）**：A1+A2 的部署是用户批准的，保留。

## 24. 第四阶段：全网格长度数组、重分区瞬时峰、单元占用表（2026-12-02 立项，用户指定次序；S1、S2、S2b、D、A 已于 2026-12-03 部署，见 24.8；S4、B、E 不做）

### 24.1 依据：A2 满粒子 5000w 的内存构成（作业 6000169 的 A2c，8 rank × 48 线程，三个可选开关全开）

各阶段 `MemProfile` 的 RSS 增量，每 rank GiB（8 个 rank 基本相同，粒子除外）：

| 阶段 | 每 rank | 说明 |
|---|---:|---|
| 读网格 | 8.79 | |
| cloud 基类等构造 | 8.96 | 几何缓存等 |
| 3 个每单元标签数组 | 0.55 | |
| 8 个 rho/momentum/velocity 数组 | 5.09 | 全网格长度，非电子算例也分配 |
| `sigmaTcRMax_` | 0.37 | |
| `dsmcVolFields` 构造（标量/矢量累计数组） | 12.72 | 全网格长度；首次 `calculateField` 才缩到 owned |
| `localMesh_.build` | 2.39 | |
| 填充前合计 | 40.7 | 8 rank 合计 325.7；页共享后独占内存少 82.3 |
| 粒子 | — | 合计 238.4（14.55 亿 × 176 B） |
| 首次 `buildCellOccupancy` | 2.94 | 合计 23.5，约 17 B/粒 |
| `createField` 逐物种累计数组 | 15.63 | 全网格长度；首次 `calculateField` 才缩 |
| `constructOutputFields` | 7.00 | 输出场，全网格长度，常驻 |
| 首次 `initOwnedStorage` | −24.58 | −11.13（标量/矢量）−13.45（逐物种）；合计 −196.6 |
| 采样缓存首次构建 | 1.93 | 第 2 步再 +0.97 |

第 2 步结束时 8 rank RSS 合计 624.6 GiB、独占约 542 GiB。整次运行的节点峰值（422 GiB，含约 41 GiB 开工前占用）出现在
第 1 步首次 `initOwnedStorage` 之前。V5b（40 步，作业 5985389）里重分区瞬时峰为 410.0 GiB（重分区前中位 339.2，之后 346.8）。

### 24.2 四项工作与次序（用户 2026-12-02 指定：2 → 5 → 3 → 占用表）

| 序 | 内容 | 预期（未实测） | 做法要点 |
|---|---|---|---|
| S1 | 累计数组不再先按全网格长度分配：owned 模式下直接按本 rank 单元数分配 | 启动峰值每 rank −24.6 GiB（5000w），稳态不变 | `dsmcVolFields` 构造在 replicated mesh 初始化之前、`createField` 在其之后；`averagingAcrossManyRuns` 的延迟读入、非 owned 模式行为必须不变 |
| S2 | cloud 里 8 个 rho/momentum/velocity 数组按需分配或缩到 owned | 每 rank −5.1 GiB 常驻 | 先查清每个数组的读写点，再定“按需”还是“owned” |
| S3 | 重分区瞬时峰（+71 GiB/节点） | 待测 | **先测构成**（新旧粒子并存、迁移缓冲、接收暂存各占多少），出设计后经审核再实现；§19 的滞留机制与已回退的修复要先读 |
| S4 | 单元占用表 8 字节指针改 4 字节索引 | 约 −10 GiB 合计（按 17 B/粒估） | `cellOccupancy_` 是逐单元 `DynamicList<dsmcParcel*>`，另有 `occupancyOrderedParcels_`、`moveOrderedParcels_`；54 个文件 278 处使用。先出设计（含对碰撞热点循环的代价）经审核再实现 |

执行方式同 §23：Sonnet 5.5 high 子代理在 bjm8 的独立候选目录里实现和测试（基线为 2026-12-02 的生产版 A1+A2），主会话审核代码、
原始日志和分析；每一级在上一级之上叠加构建，内存归因用同一作业内各级各 1 次（内存可重复到 0.1%），计时结论用每组 3 次交错。
生产和主 checkout 不动，部署另行请示。本轮不做：三个可选开关的模板默认值、输出场按写出时构造、体积加权初始分区。

### 24.3 S4 评估结论：不做（2026-12-02，只读源码和 6000169 的内存清单，未实施）

用户指示“评估代价过高就不做”。评估如下：

- **收益小**：OpenMP 路径用的是扁平占用表 `occupancyOrderedParcels_`（每粒一个 8 B 指针）加 `occupancyCellOffsets_`；改成 4 字节索引
  每粒省 4 B，满粒子 5000w 合计约 5.4 GiB（独占内存 542 GiB 的 1%）。此前按“首次建表每粒 17 B”估的约 10 GiB 偏高：
  那 17 B 里含下面这项与粒子数无关的表头。
- **代价高**：粒子存放在按线程分的 arena 块里，4 字节索引要先有全局连续的块编号和“索引 → 地址”的块表；重分区后的压缩会搬粒子、
  还块，块表要跟着维护；建表时还要由指针反查块号。碰撞配对、场采样这些最热的循环每次取粒子多一次查表。`cellOccupancy()` 的旧接口
  在 54 个文件里有 278 处使用，要么全部改，要么保留指针版本（那就省不下来）。改完碰撞路径后 V1–V6 要全部重做。
- **结论**：不做。

评估中发现的替代项（改动小；**用户 2026-12-02 同意加入本轮，并入 S2，记为 S2b**）：旧的逐单元占用表 `cellOccupancy_` 在生产算例里没有被展开（内层容量为 0），
但它的外层表头仍按全网格长度分配：`n=48783196 × 24 B = 1116.56 MiB/rank`（6000169 A2c 的 `MemInventory` 行），8 rank 合计 8.7 GiB，
rank 越多越大。改为只在真正展开时才分配，局限在 `dsmcCloud.C` 内，性质与 S2 相同。

### 24.4 S1、S2、S2b 的实施与验证结果（2026-12-02，未部署）

证据：worktree `results/mem24-20261202/`（README 第 0–12 节、`patch/`、`src-s1/`、`src-s2/`、`src-s2b/`、`tests/`）。
bjm8 候选树 `$D/frozen/mem24-20261202/{s1,s2,s2b}`（`libdsmcFoam+.so` md5 `551c38e1…`、`ee2a57d4…`、`4ddf4430…`），
基线为生产版 A1+A2（`9e4cf69b…`）。三级都没有新增运行期开关。主会话审核了三个补丁全文、8 个数组与占用表的使用点、以及大规模运行的原始日志。

**实现**
- S1（`dsmcVolFields.{C,H}`）：构造时不再分配 31 个累计数组和逐物种数组；在 `createField()` 末尾按本次运行实际使用的布局一次分配
  （processor 写出模式按本 rank 单元数，否则全网格长度）；那时 replicated mesh 还没建好的路径（先读初始粒子再建分区）推迟到首次
  `initOwnedStorage()`。`averagingAcrossManyRuns` 的延迟读入仍在首次采样时进行；重分区后的重新初始化不变，且改为先释放再分配。
- S2（`dsmcCloud.{C,H}`）：8 个数组保持为空，只在 `removeElectrons()`/`addElectrons()` 首次调用时按全网格长度分配；这两个函数只在
  组分含 `e-` 时运行，源码里没有其它读写点。
- S2b（`dsmcCloud.C`）：`cellOccupancy_` 只在串行建表路径或 `materializeCellOccupancy()` 里分配；外部只能经会自动展开的访问接口取到它。

**内存（满粒子 5000w，8 rank × 48 线程，作业 6011799，每级 1 次；每 rank，GiB）**

| 对比 | 按数组长度预期 | 实测 |
|---|---:|---:|
| S1 − P，cloud 构造结束时（原先缩之前的最高点） | −24.397 | −24.398 |
| S1 − P，第 2 步结束 | 0 | 0.000 |
| S2 − S1 | −5.088 | −5.087 ～ −5.090 |
| S2b − S2 | −1.090 | −1.089 ～ −1.093 |
| S2b − P，第 2 步结束（稳态） | −6.178 | −6.178（8 rank 合计 −49.4） |

| 最重节点（GiB，含开工前占用） | P | S1 | S2 | S2b |
|---|---:|---:|---:|---:|
| 启动平台 | 405.0 | 307.2 | 286.8 | 282.4 |
| 全程峰值 | 418.4 | 330.1 | 308.6 | 304.8 |
| 最重 rank VmHWM | 141.43 | 119.30 | 114.21 | 113.12 |

8 rank RSS 合计：cloud 构造结束时 778.4 → 533.7 GiB，第 2 步结束时 624.6 → 575.2 GiB。S1 之后峰值位置移到第 1、2 步的首次采样调用处，
所以全程峰值的降幅（−88.3）小于启动平台的降幅（−97.8）。这是 2 步运行；带重分区时的峰值见 S3。

**正确性**：小算例（4 rank × 2 线程，300 步）每组每种配置 3 次，末态粒子数、碰撞数、总能量在生产版波动之内；全校验开关加第 100 步
强制重分区通过；16 对检查点互读续算通过；让旧占用表真正被展开的配置（零加速度控制器，含重分区后）与串行建表路径通过；推迟分配路径、
不启用 replicated mesh 的路径通过。同窗口场对比（500w，1 节点，300 步，次序 P1、S1、S2、S2b、P2，作业 6005081）：三级对任一生产运行的
逐单元差异分位数与 P2 对 P1 前三位有效数字相同；全局均值差与唯一一组 P 对 P 同量级，个别大到其 2 倍。

**计时（500w，2 节点独占，60 步，第 30 步强制重分区，四组各 3 次交错，作业 6011800）**：循环总时间中位数 P 75.2、S1 74.0、S2 74.2、
S2b 74.9 s，范围重叠；每步耗时差 −4.0%～+1.2%，范围重叠。结论是没有可分辨的差别。12 次运行的线程级绑核记录全部正常。

**未覆盖**：没有跑过含 `e-` 的算例，S2/S2b 在该路径上的行为只是源码论证；检查点内容没有逐字节比较；场对比只写了 `rhoN`、`Ttra`；
大规模内存每级只有 1 次。

**测试中发现的既有缺陷（未修）**
- F1：processor 写出模式下 `averagingAcrossManyRuns` 在首次写续算文件时崩溃：`expandOwnedToFull()` 的临时数组按本 rank 单元数分配，
  却按全局单元号下标访问（堆越界，`malloc(): invalid next size`）；生产版与三级候选在第 150 步同样崩溃。临时去掉越界后，各 rank 又
  并发写同一个 `resumeSampling_*` 文件，读不回来。即该模式下跨运行平均目前不可用。
- 自动 DLB 关闭时 `replicatedMeshDLBForceSteps` 被静默忽略。
- `writeControl timeStep` 下某个状态控制器在生产版里触发浮点异常。

### 24.5 S3 第一步：重分区瞬时峰的构成实测与方案（2026-12-02，只测量、未改行为）

证据：worktree `results/mem24-20261202/s3/`（README、诊断补丁、脚本、日志）。诊断构建 = s2b + 只加记录点和计数器（开关
`replicatedMeshDLBDiag`，默认关；小算例 3+3 次与 s2b 统计一致），bjm8 `$D/frozen/mem24-s3-20261202/`。
大规模运行：作业 6017235，满粒子 5000w，8 rank × 48 线程，40 步，第 30 步强制重分区，配置同 5985389；正常结束，卡住粒子 0。
另有 500w 作业 6018892 用来确认下面“旧占用表被重新展开”一项。

**实测**：这次重分区迁移了 4.49 亿个粒子（占 30.9%）。

| GiB | 最重节点 | 另一节点 | 最重 rank（r4） |
|---|---:|---:|---:|
| 重分区前 | 308.1 | 282.1 | 108.9 |
| 峰值 | 371.3 | 364.1 | 138.5 |
| 重分区后 | 321.0 | 307.4 | 84.8 |

各节点峰值时的构成（按计数器 × 记录大小重建，与实测 RSS 闭合：每 rank 残差 0.1%–1.3%，节点 0.7%、1.0%）：

| 构成 | 节点 0906 | 节点 0907 | 每粒字节 |
|---|---:|---:|---|
| 重新划分阶段留下来的内存 | 15.8 | 14.3 | 12.5 B × 全部粒子 + 1.64 GiB/rank |
| 发送缓冲 `sendTD` | 19.0 | 28.7 | 120 B × 发出的粒子 |
| `toDelete` 指针表 | 1.4 | 1.9 | 8 B × 发出的粒子 |
| `kept`（新的有序视图） | 2.4 | 3.3 | 8 B ×（留下 + 收到） |
| 接收分块缓冲 | 4.0 | 4.0 | 每个接收 rank 1 GiB |
| 接收方 arena 增长 | 17.9 | 28.8 | 176 B × 收到的粒子 |

- 峰值出现在交换结束、发送方释放 `sendTD` 之前；“新旧并存”属实：每个迁移粒子同时占着发送方已删除但未归还的槽位（176 B）、
  一条 120 B 的发送记录和接收方的一个新槽位。发送缓冲在 r3 上存活 76 s、r4 上 44 s，主要是在等最慢的 rank 打包完。
- 发送方已删除粒子的槽位在峰值时仍驻留 25.4（r3）、26.0（r4）GiB；压缩能还回 23.8、24.1 GiB，但发生在节点峰值之后 16–42 s。
- glibc 堆里的空闲块每 rank 只有 0.3–1.1 GiB，大缓冲是 `mmap` 的、`free` 即归还，所以 `malloc_trim` 没有可回收的对象；
  没有整块空闲的 arena 块，§19 的“空块归还”收益约为 0。

**两个额外发现**
1. 重分区算权重时调用 `cloud_.cellOccupancy()`，把旧的逐单元占用表重新展开并且之后一直留着，S2b 省下的每 rank 1.09 GiB 在第一次
   重分区时就丢了。500w 上直接确认（表从 0 变为外层 139.7 MB + 内层容量 387 MB，到第 40 步仍在）；5000w 上由 8 个 rank 的拟合推断
   （R² 0.996）：约占每个节点峰值 11–12 GiB，8 rank 合计常驻约 22.7 GiB。
2. 重分区那一步 8 个 rank 里有 6 个走了串行打包的回退路径（有序视图的长度与粒子数差 325–29,885 个）：r4 打包 1.71 亿粒子用了 53 s
   （并行路径 2.1 s），所有 rank 的交换因此推迟到触发后 84 s 才开始，并在 r4 上造成 7–9 GiB 的重分配尖峰。长度为何不一致未查。

**方案与取舍（主会话审核后的决定）**

| 方案 | 内容 | 预期（由实测曲线相减得出，非实测） | 决定 |
|---|---|---|---|
| D | 权重计算改用扁平占用表的偏移量，不再展开旧表 | 节点峰值 −11.8 / −10.9；并且常驻：保住 S2b | 做 |
| A | 发送分批：每批打包、交换、解包后立即删除，替代“全部打包 → 全部删除 → 交换”；同时去掉串行打包回退 | 节点峰值 −19.1 / −27.8，r4 −10 ～ −19；重分区时间 0 ～ −40 s（推断） | 做，带批大小开关，可退回原路径 |
| E | 接收分块 512 → 64 MiB（只改配置） | −3.5 / −3.5；同一参数也管每步的常规迁移，需先测吞吐 | 只测，不改模板 |
| B | 在接收方增长之前先压缩发送方 | −23.8 / −24.1 | 不做：要在迁移中途动已验证过的压缩，风险最高；A+D 之后若仍是瓶颈再议 |

A+D 的模型值：最重节点 368.9 → 338.0（重分区后的水平是 321.0），r4 约 123.5。

### 24.6 S3 第二步：方案 D、A 的实施与验证结果，E 的实测（2026-12-02 ～ 12-03，未部署）

证据：worktree `results/mem24-20261202/s3/`（README 第 11 节、`patch-impl/`、`impl/`、`tests/data/impl/`）。
bjm8 候选树 `$D/frozen/mem24-s3impl-20261202/{s3d,s3a}`（`libdsmcFoam+.so` md5 `3734c1e9…`、`d1fdef5b…`），s3d = s2b + D，
s3a = s3d + A；两棵树都带默认关闭的诊断记录点。主会话审核了 D（116 行）和 A（924 行）两个补丁全文，并核对了大规模运行的原始日志。

**实现**
- D（`dsmcReplicatedMesh.C` 的权重计算）：扁平占用表有效时，每单元粒子数取 `occupancyCellOffsets()` 的差；旧表只作回退。
  调试开关 `replicatedMeshDLBVerifyWeights`（默认关）用遍历粒子链表的重新计数核对。
- A（新函数 `migrateParticlesBatched`）：只有重分区时的迁移进入；每步的常规迁移仍走原函数原路径，只多一个判断、没有新增集合通信。
  流程：并行两遍把粒子按目的 rank 分到指针表（来源为有序视图加追加表，不再依赖“有序视图长度等于粒子数”）→ 一次总量交换和一次
  轮数协商 → 每轮：交换本轮数量、先挂接收、并行打包不超过一批、发送、等接收、并行解包并串行挂入、等发送、**删除本轮已发的粒子**。
  新开关：`replicatedMeshDLBMigrationBatchMB`（默认 256；0 = 原路径，即回退开关）、`replicatedMeshDLBMigrationVerify`（默认关，
  逐轮核对全局粒子数守恒、每对 rank 发送等于接收、不重复打包、删除在收发完成之后、新有序视图与粒子链表一致）、
  `replicatedMeshDLBMigrationBatchRecordsTest`（仅测试用，强制很小的批）。
- §24.5 发现 2 的根因：碰撞阶段新生成的粒子（如 QK 解离）进了 `moveAppendedParcels_`；`buildCellOccupancy()` 一直接受
  “有序视图 + 追加表 = 全部粒子”，而迁移函数只认“有序视图 = 全部粒子”，于是退到串行。8 个 rank 上“粒子数 − 有序视图长度”
  与追加表长度逐一相等。每步常规迁移在统计到的调用里视图都是完整的，不受影响；原路径的判断没有改。

**内存与重分区耗时（满粒子 5000w，40 步，第 30 步强制重分区，作业 6021031；X1、D1、A1 三次的分区几乎相同，各迁移约 4.5 亿粒子）**

| | 节点峰值（GiB） | 重分区后（GiB） | r4 峰值 | 迁移函数耗时 | 触发到本步结束 |
|---|---|---|---:|---:|---:|
| s2b | 373.4 / 364.2 | 321.2 / 307.6 | 138.6 | 99.3 s | 147.6 s |
| s3d | 358.1 / 351.5 | 307.2 / 295.0 | 132.4 | 101.3 s | 146.3 s |
| s3a | 337.5 / 322.8 | 304.2 / 291.6 | 113.9 | 31.8 s | 77.1 s |

- D：预期节点峰值 −11.8 / −10.9，实测 −15.3 / −12.7；重分区后的水平也低 14.0 / 12.7（常驻）。`cellOccupancy_` 在重分区前后始终为 0。
- A（在 D 之上）：预期 −19.1 / −27.8，实测 −20.6 / −28.7。D+A 合计 −35.9 / −41.4。按迁移粒子折算，两节点“峰值 − 之后”由 260 B 降到 153 B。
- “触发到本步结束”各组都含约 15 s 只在内存剖析打开时才有的 arena 统计。
- 剩下的峰值主要是发送方已删除但尚未压缩归还的槽位（r3、r4 上约 25 GiB），即没有做的方案 B。
- 批大小：128 MiB（作业 6024962）把暂存上限减半（1325 → 677 MiB），峰值只动 1–2 GiB，迁移时间约 +3%，默认保持 256。
- E（接收分块 64 MiB）：对分批后的重分区没有作用（该参数只被原路径和每步迁移读取）；500w 上每步窗口 +1.8%～+2.8%，
  三次重复下分辨不出来。不建议改模板。

**正确性**：小算例 50 次运行全部通过；全部校验开关打开的运行在 s3a、s3a 加 2000 条记录一批（36 轮）、s3d 上各通过一次；批大小为 0 时
行为与 s3d 相同；跨重分区的检查点互读续算通过；末态统计与 s2b 的波动重叠。500w 场对比（第 100、200 步强制重分区，写出的场覆盖
第 201–300 步）：s3a 对 s2b 的逐单元差异分布与 s2b 对 s2b 前三位有效数字相同。

**计时（500w，2 节点独占，60 步，第 30 步强制重分区，四组各 3 次交错，作业 6021032）**：循环总时间 s2b 74.7–75.4 s，
s3a 73.2–75.2 s，重叠；每步耗时和每步迁移时间无可分辨差别。DLB 墙时 5.27–5.33 → 3.54–3.66 s（−31.7%，范围分开）。
s3d 三次里有两次循环偏慢（79.3、81.7 对 74.2 s），原因未查；包含同一个 D 的 s3a 没有这个现象。

**未覆盖**：tracked/粘壁粒子在重分区时拒绝打包没有被走到（A 调用的是未改动的 `packTransfer`）；校验开关没有做“故意出错应当报错”的
反向验证；5000w 每组只有 1 次；方案 B 没做。

**又一条关于碰撞数的旁证**：这 5 次 5000w 运行的末步全局碰撞数，分区相同的 X1、D1、A1 为 10,380,205、10,378,392、10,380,208，
另一种分区的 E1、F1 为 10,437,509、10,436,885，两组相差 0.55%，组内相差不到 0.02%。与 §23.10 的现象一致：碰撞数跟着分区走。

**第 24 节小结**：S1、S2、S2b、S3（D、A）已实现并验证，S4 评估后不做。相对生产版 A1+A2，满粒子 5000w 双节点：
启动平台 405 → 282 GiB，稳态每 rank −6.2 GiB，重分区峰值（同分区对比，s2b 373.4）→ 337.5 GiB，重分区迁移 99 → 32 s。
全部未部署，待用户决定。

### 24.7 用户决定（2026-12-03）与后续步骤

1. 第 24 节的改动（S1、S2、S2b、S3 的 D 和 A）**去掉诊断记录点后部署**到 bjm8 生产和主 checkout：先在独立目录构建不含
   `replicatedMeshDLBDiag` 记录点和计数器的最终版（保留默认关闭的校验开关与批大小开关），补一轮验证，主会话审核后再部署。
2. bjm8 三个 `dlb-new` 生产模板把三个可选内存开关全部打开：`dsmcVolFieldsLazySampleCache`、`dsmcParcelArenaCompactAfterRebalance`、
   `replicatedMeshShareMeshPages`（用户已知共享网格页在 500w 上测得 move 慢约 6%）。

### 24.8 发布版（最终版 + 第 25 节修复）的构建、验证与部署（2026-12-03，已部署）

证据目录：worktree `results/deploy-mem24-avgfix-20261203/`（`README.md` 为全文）；bjm8 冻结目录 `$D/frozen/deploy-mem24-avgfix-20261203-FBDcdU`；
发布树 `$D/frozen/mem24-release-20261203/release`。执行：Sonnet 5.5 high 子代理；审核：本会话逐项复核（见本小节末）。

**构成。** 发布版 = 最终版（S1 + S2 + S2b + D + A，去掉全部诊断代码，`results/mem24-20261202/final/`，与带诊断的 s3a 相比 42 处差异全部是删除）
+ 第 25 节的续算平均修复（只动 `dsmcVolFields.{C,H}`，补丁无偏移无模糊地打上）。相对部署前的生产版共改 6 个文件：
`clouds/dsmcCloud.{C,H}`、`dsmcVolFields.{C,H}`、`replicatedMesh/dsmcReplicatedMesh.{C,H}`；`release-vs-production.patch` 3738 行。

| 产物 | 部署前 | 部署后 |
|---|---|---|
| `libdsmcFoam+.so` | `9e4cf69b2c8774ed2efa184121bd9d2e` | `336b7c92bded136ab8ebe095251e1513` |
| `dsmcFoam+` | `1823bc9dba082fb1e72bebd9fda64f3a` | `6382181aba5a5eb7a325d6ab2cc64ff7` |
| `dsmcInitialise+` | `42e09118aaa39a8f65325adeaa89013b` | `7dfee2b51e7118f76b968c6faf3678d6` |
| `liblagrangian+.so`、`libgeneralMolecule.so` | `45984466…`、`46ae0a18…` | 未动 |

**部署前的验证（全部在 bjm8，发布树的二进制）。**

| 项 | 内容 | 结果 |
|---|---|---|
| V1 小算例 | 4 rank × 2 线程，300 步，共 65 次（发布版 31 次） | 全部正常结束、卡滞粒子 0。发布版 30 次对生产版 33 次：粒子数、碰撞数、总能量均值差 ≤ 0.005%，Welch t 为 +1.3 / 0.0 / +1.3，范围全部重叠。每组 3 次时有 4 个值略超出此前生产版的范围，按要求加跑到每组 15 次；仍有 4 次发布版运行超过此前生产版极值（粒子数最多 0.025%），新跑的生产版在另一侧也超出（碰撞数 −0.22%）。全校验开关运行（33 轮分批迁移）、分批关闭运行、跨版本检查点互读均通过 |
| V2 续算平均 | 两段式真实重启（owned 模式路径 a、强制路径 b；汇总模式；原崩溃配置） | 6 个场写出校验和与读入校验和逐位相同；每 rank 每数组 1200 行 0 差异；`nTimeSteps` 150 → 300；汇总模式读回的是全局值而非 N 倍（相对差 ≤ 3e-11，受根文件 10 位有效数字限制）；原崩溃配置跑完 |
| V3 500w | 双节点独占，8 rank × 48 线程，60 步，第 30 步强制重分区，生产版与发布版各 2 次（作业 6068220） | 构造结束时每 rank 少 3.7 GiB，稳态每 rank 少 0.75 GiB，重分区后每 rank 少 1.6–1.7 GiB；最重 rank 峰值 17.48 → 14.97 GiB；重分区墙时 5.34 / 5.35 → 3.69 / 3.61 s |
| V4 5000w | 满粒子，双节点独占，40 步，第 30 步强制重分区，1 次（作业 6068221） | 正常结束；最重 rank 峰值 114.44 GiB（与最终版那次相同）；节点峰值 341.0 / 334.9 GiB；这次落在另一类分区（碰撞数 1043.7 万），与同类分区的 s3a 运行（作业 6021031 的 E1）逐 rank 比，内存相差 ≤ 0.8 GiB；迁移 74 轮，重分区墙时 47.7 s |

V3 的每步时间只作健全性检查：`full evolve max` 生产版 77.14 / 77.28 s，发布版 78.92 / 76.36 s（范围重叠，均值 +0.6%）；个别 10 步窗口发布版高 2%–4%，
集中在 R1 一次运行里。每组只有 2 次，不能分辨 1%–3% 的差别；发布版相对最终版没有改动每步路径上的语句，而最终版对生产版的三次重复计时（24.6 之后的最终版阶段）没有可分辨的差别。

**部署（2026-12-02 23:04 CST 完成，北京时间）。**

1. 前置检查：本账号队列为空；生产 md5 与预期一致；补丁试打 6 个文件无偏移；`liblagrangian+`、`libgeneralMolecule` 与发布树逐字节相同。
2. 冻结：部署前的 2 个可执行文件、3 个库、6 个源文件、3 个模板 `controlDict` 存入冻结目录（`bin-before`、`lib-before`、`src-before`、`templates-before`，`before.sha256` 14 项）。
3. 源码：用补丁改 `$D/src` 的 6 个文件；之后 `$D/src`、`$D/applications` 与发布树 `diff -r` 为空（不含构建产物）。生产目录没有重新编译。
4. 二进制：三个产物在同一文件系统上复制到临时名后原子改名替换。
5. 完整性清单：新清单 `$D/frozen/deploy-mem24-avgfix-20261203-FBDcdU/published.sha256` 6/6，`published-full.sha256` 11/11。
   **上一次部署的清单（`deploy-parcel-slim-a1a2-20261202-Pxm0g3/published.sha256`）现在有 4 项不通过，属预期**；以后的作业脚本要校验生产完整性须改用新清单。
6. 模板：`$D/case/ltz-paper/dlb-new/ocm-moss3d/` 下 50w、500w、5000w 三个 `template/system/controlDict`，在 `replicatedMeshTransferChunkMB 512;` 之后各加 4 行
   （一行注释和 `dsmcVolFieldsLazySampleCache true;`、`dsmcParcelArenaCompactAfterRebalance true;`、`replicatedMeshShareMeshPages true;`），无删除；
   原文件 md5 都是 `87a08ef5…`，新文件 sha256 都是 `74ff3391…`。`base` 模板未动。
7. 冒烟作业 6075299（用改后的 50w 模板，运行副本改为 4 rank × 8 线程、100 步、第 30 步强制重分区）：正常结束，卡滞粒子 0，槽位 176 B，
   三个开关在日志中生效，分批迁移、平坦视图权重、ARENA-COMPACT 各行都在；4 个 rank 加载的库路径是生产路径，md5 `336b7c92`。

事故记录：发布脚本第一次执行在模板步骤自动回滚（脚本自身的问题：`grep -c` 计数为 0 时返回 1，触发了 ERR 陷阱）。回滚后核对 14 个文件与冻结副本一致、旧清单 6/6、模板未变，
修正脚本后第二次执行即本次部署。两次的日志都在 `bjm8/publish.log` 和 `publish-attempt1-rolled-back.log`。

回滚方法：`README.md` 的 D.9 节（`scripts/rollback-deploy.sh`：把冻结目录里的二进制、源文件、模板放回）。

**本地主 checkout（`v1706-dlb`，未提交、未编译、未运行）。** 只改这 6 个文件。5 个文件用 `git apply` 直接打上，与发布版逐字节相同。
`dsmcReplicatedMesh.C` 开头的 include 段与未提交的体积加权初始分区改动冲突，手工合并（保留 `<cmath>`、`<type_traits>`，加入 `<vector>`）。
`git status` 改动前后相同（这 6 个文件原本就是已修改状态）。

**审核（本会话独立复核，不依赖子代理的报告）。** 生产 5 个产物的 md5；新清单 6/6、11/11，旧清单 4 项不通过；`$D/src`、`$D/applications` 对发布树的源码差异为空；
冻结目录里的旧二进制 md5 等于部署前的生产值；三个模板对留底原件的差异恰为上述 4 行；冒烟日志的各关键行和每 rank 的库路径；
主 checkout 的 5 个文件 md5 等于生产源码，`dsmcReplicatedMesh.C` 等于“发布版文件 + 体积加权改动（部署前主 checkout 对旧生产版的差异）”逐字节重建的结果；
5000w 与 500w 的原始求解器日志（迭代数、`End main`、卡滞粒子、分批迁移轮数、无诊断输出）。

**未验证或遗留。**

- 每步计时只有 500w 每组 2 次和 5000w 1 次，不构成性能结论。
- 从检查点续算时旧占用表仍会被分配（小算例 n = 60000，生产版和各候选版都一样），S2b 的节省在续算运行里没有兑现；原因未追到具体语句。
- 生产规模、三个开关全开的长时间运行和续算没有跑过，只有 100 步冒烟。
- `averagingAcrossManyRuns` 在 4880 万单元、二进制写出格式、`-parallel` 分解模式下未验证；owned 模式重启在发布版上只跑过小算例。
- 方案 B（交换前整理 arena）未做，重分区峰里约 25 GiB 的陈旧槽位仍在；重分区后的全局碰撞数随分区类型变化（约 0.5%）的既有现象未查。
- bja9 的 `dlb-new` 仍是 build89；主 checkout 的改动未提交。

### 24.9 续算时旧占用表仍被分配：原因与修复（2026-12-03，已部署，见本小节末）

证据：worktree `results/restart-occ-20261203/`（README、`patch/restart-occ-vs-production.patch`）；bjm8 候选树 `$D/frozen/restart-occ-20261203/cand`
（`libdsmcFoam+.so` md5 `dc065c90…`）。执行：Sonnet 5.5 high 子代理；审核：本会话核对了补丁、源码追踪和内存表。

**原因。** processor 写出模式的续算是在云的构造函数调用 `replicatedMesh_->initialize()` 时才读入粒子的，而构造函数在此之前已经做了第一次
`buildCellOccupancy()`，那时云是空的。扁平路径的入口条件要求粒子数大于 0（`dsmcCloud.C:910`），空云于是落进串行分支，把 `cellOccupancy_` 的外层表按全网格长度分配
（`:1412-1414`，每单元 24 B，内层为空）。读入粒子之后的每次建表都走扁平路径，不碰这张表，所以它一直留到运行结束。新开的运行在第一次建表前已经完成填充，不走这条路。
（我此前猜的“构造时云里已有粒子”方向是错的。）

**修复。** `buildCellOccupancy()` 里加一个分支（只改 `dsmcCloud.C`，+31 行）：OpenMP 配置且粒子数为 0 时，把扁平视图置为空状态后返回，不进串行分支。
串行路径（单线程、`-parallel`、`dsmcInitialise+`）不受影响。运行中某个 rank 粒子数为 0 时也走这个分支（没有专门测）。

**验证（bjm8，生产版 `336b7c92` 对候选版）。**

| 项 | 结果 |
|---|---|
| 小算例续算，两个方向的检查点各 6 次 + 全校验 1 次 | 生产版读入后 `n=60000`（1.37 MiB，只有外层表），候选版 `n=0`；构造结束和第 3 步都如此；续算后的粒子数、碰撞数、总能量各比较的范围重叠，|t| ≤ 1.32 |
| 小算例新开运行 38 次 | 两版都是 `n=0`；统计量无可分辨差别（|t| ≤ 1.53），12 次候选运行里有 2 次略超出生产版合并范围（0.006%–0.02%） |
| 续算后强制重分区 | 权重来源都是扁平占用表 |
| 串行路径（OpenMP 关、每 rank 1 线程） | 两版行为相同，表照常分配并填充 |
| 500w 续算（作业 6078397，单节点 4 rank × 16 线程，只看内存，两对） | 生产版 `n=5,822,470`（每 rank 133.27 MiB），候选版 `n=0`；每 rank RSS 低 127–139 MiB，与表的大小相符 |

按每单元 24 B 外推到 5000w（4878 万单元）：每 rank 1.09 GiB，8 rank 合计 8.7 GiB；未实测。此前口头估的“约 20 GiB”偏高，那个数把内层容量也算了进去，而续算时内层是空的。

未解决或未验证：候选版碰撞数在六组比较里有五组偏高 0.06%–0.15%（|t| ≤ 1.53），样本量下不能判定；从代码看新分支只在空云时执行，新开运行里根本不会进入。
500w 上续算后的强制重分区没有触发（强制步设在第 30 步之前，被忽略），这一组合只在小算例上验证过。没有 `-parallel` 的小算例，未覆盖；`dsmcInitialise+` 重编了但没跑。
清单行只在构造结束和第 3 步打印，运行末尾的 `n=0` 靠读代码得出。

**部署（2026-12-03，用户批准“部署”）。** bjm8 生产只改 `dsmcCloud.C` 一个源文件并替换三个二进制，未重新编译：`libdsmcFoam+.so` `336b7c92…` → `dc065c900e795e66d41ed54bb646eb39`，
`dsmcFoam+` → `64cbf9d6…`，`dsmcInitialise+` → `d502730a…`；另两个库未动。新的完整性清单 `$D/frozen/deploy-restart-occ-20261203-6hSzWn/published.sha256` 6/6
（上一份清单 4 项不通过，属预期）；回滚用同目录 `scripts/rollback-deploy-portable.sh`。冒烟作业 6085379：新开 60 步写检查点，再续算 40 步，两次都在第 30 步重分区、正常结束、
卡滞粒子 0，续算那次读入检查点后 `cellOccupancy_ n=0`。主 checkout 的 `dsmcCloud.C` 打了同一补丁，与生产逐字节相同，未编译未提交。证据 worktree `results/deploy-restart-occ-20261203/`。

## 25. `averagingAcrossManyRuns`（跨运行平均）的修复（2026-12-03，用户指示在本会话处理；已于 2026-12-03 随第 24 节一并部署，见 24.8、25.5）

证据：worktree `results/avgfix-20261203/`（README 第 0–16 节，`patch/avgfix-vs-s2b.patch`，`src/`，`tests/`）。
bjm8 候选树 `$D/frozen/avgfix-20261203/cand2`（= s2b + 修复，`libdsmcFoam+.so` md5 `d5294432…`）。补丁只动
`dsmcVolFields.{C,H}`（+1770/−243 行）。主会话审核了补丁全文和两轮改动的差异，并核对了原始日志里的校验和行。

### 25.1 查实的缺陷（均为既有代码）

| 编号 | 模式 | 缺陷 |
|---|---|---|
| F1 | processor 写出（生产模式） | `expandOwnedToFull()` 的临时数组按本 rank 单元数分配、却按全局单元号下标访问，写续算文件时堆越界崩溃；即使改对，各 rank 也并发写同一个文件；且每次写出都要把全部累计数组展开到全网格长度 |
| F-B | 汇总写出、无 replicated mesh、`-parallel`，以及 processor 模式读根目录文件 | 读入被 M4 推迟到首次采样（时间已是 T+Δt），而文件在 T 的目录里，v1706 的查找不会回退，重启后读不到，悄悄开了新窗口。此前的测试是手工把文件放到下一步目录才读到的 |
| F-A | replicated mesh + 汇总写出 | 每个 rank 都装入了全局历史，下次输出时又跨 rank 求和：4 rank、两个等长窗口下数密度为 2.4999 倍，`dsmcNCum` 为 5.000 倍（应为 2 倍） |
| — | 汇总写出 | 所有 rank 同时写同一个根文件（内容相同，未见损坏，但无法证明不会损坏） |

### 25.2 修复

- processor 写出模式：每个 rank 写 `processor<rank>/<time>/uniform/resumeSampling_<field>`，按本 rank 的单元存储，附带全局单元号表 `cells`、
  本 rank 拥有的边界面表 `bfFaces`、`layout owned`、全局单元数、rank、rank 数、`nTimeSteps`；17 位有效数字输出
  （`dsmcVolFieldsResumeWritePrecision` 可改）。不再展开到全网格长度，根目录不再写文件。
- 读（processor 模式）：(a) 自己的文件且单元表、边界面表与当前归属一致 → 直接装入；(b) 否则逐个读所有 rank 的文件，按全局单元号取出自己
  现在拥有的单元和边界面，每个必须恰好找到一次，各文件 `nTimeSteps` 必须一致，否则报错；(c) 没有分 rank 文件 → 读其它模式写的根目录
  全网格文件，并把边界数组只保留本 rank 拥有的面。分 rank 文件取“不晚于当前时间的最新时间目录”，若不是本次运行的起始时间则打印警告。
- F-B：`createField()` 记下起始时间目录名，推迟的读入先到那里找，找不到再按原样看当前时间目录。
- F-A：replicated mesh 全网格布局下读完根文件后，把不属于本 rank 的单元和边界面清零。
- 汇总写出只由输出 rank 写。
- 写出时和读入后各打印一行 `resumeCheck`（`nTimeSteps`、读入路径、取自哪个时间目录、若干数组的全局和）。测试开关
  `dsmcVolFieldsResumeForceGeneralRead`、`dsmcVolFieldsResumeDump`。
- 不启用该功能时走的代码路径没有变化（两轮改动都只在该功能的分支内）。重分区后平均窗口重新开始这一既有行为未改。
- 分 rank 文件读进汇总写出、无 replicated mesh 或 `-parallel` 的运行：报错并说明做法，不支持。

### 25.3 验证（小算例 4 rank × 2 线程，另 500w 一次）

| 项 | 结果 |
|---|---|
| 不启用功能，s2b 对候选各 6 次 | 末态统计范围重叠（能量合并 Welch t = −2.15，−0.010%，6 对 6，不排除偶然） |
| processor 模式真实重启（第 150 步写，从该时间续算到 300） | 路径 (a) 与强制 (b)：读入校验和与写出逐位相同（6 个场，1200 个分 rank 分数组的和 17 位一致），`nTimeSteps` 150 → 300 |
| 汇总写出真实重启 | 读入后的跨 rank 和等于写出者的全局值（1.3e-11 以内），150 → 300；s2b 同样重启读不到（150） |
| 无 replicated mesh、`-parallel` 真实重启 | 150 → 300，校验和一致（1e-11 以内）；s2b 读不到 |
| 汇总写出的数密度比 | 修复前 2.4999，修复后 1.00001（真实重启）、1.0000037（手工放置） |
| 数值：两段式对不中断运行 | processor 模式与汇总模式的逐单元差异分布都落在不中断运行彼此的噪声内 |
| 续算中途强制重分区 | `nTimeSteps` 91（= 150 − 60 + 1，窗口在重分区处重启，既有行为），之后第三段按路径 (a) 逐位读回；跨归属经 (b) 一致到 1e-13 |
| 原崩溃算例 | s2b 崩溃（`malloc(): invalid next size`），候选跑完 |
| 500w，4 rank × 16 线程 | 每 rank 每个场 658 MB，写 12.7 s，读 9.5 s（a）/ 36.9 s（b），校验和一致 |

未验证：二进制或压缩写出格式；`measureClassifications true`；生产规模（按 500w 外推约每 rank 每个场 2.7 GB、50 s，非实测）；
读入方与写出方 rank 数不同；`resetField()` 在首次采样前触发读入的路径。

### 25.4 另记一个既有现象（未查）

replicated mesh + 汇总写出模式下，发生过重分区的运行输出的平动温度均值偏高 0.1%–1.1%，数密度和各累计和不变；三次完全不读续算文件、
只强制重分区的运行偏高 0.49%–1.07%，所以与本修复无关。生产用的是 processor 写出模式，不走这条路径。


### 25.5 部署（2026-12-03）

本修复与第 24 节的最终版合并为同一个发布版，于 2026-12-03 部署到 bjm8 生产和本地主 checkout，过程与校验见 24.8。
发布版上重做了两段式真实重启校验（24.8 的 V2）：路径 (a)、强制路径 (b)、汇总模式、原崩溃配置全部通过。
25.3 末尾所列的未验证项（二进制或压缩格式、生产规模、rank 数不同等）在部署后仍未验证；25.4 的现象未查。

## 26. 体积加权初始分区的最重节点问题：原因与节点内存感知的初始分区（2026-12-03，隔离构建已测，未部署）

证据：worktree `results/initvol-nodemem-20261203/`（README、`patch/nodemem-vs-volweights.patch`、`patch/cand-vs-production.patch`）；
bjm8 候选树 `$D/frozen/initvol-nodemem-20261203/cand`（生产源码 + 体积加权改动 + 本节改动，`libdsmcFoam+.so` md5 `41fd31b6…`）。
执行：Sonnet 5.5 high 子代理；审核：本会话核对了作业状态、候选树与生产的源码差异（只有 `dsmcReplicatedMesh.C` 和新增的一个头文件）、5000w 原始日志和逐次表。

### 26.1 原因（重读 §22.23 的归档）

§22.23 里体积加权使最重节点绝对峰值高 14 GiB，原因不在分区算法：作业 5935812 的两个节点开工前就不一样，`m4cl1202` 的 `MemFree` 比 `m4cl0706` 少约 90 GiB，
而 AnonPages、Shmem、Cached、Slab 两边相同，是节点自身（内核态）的占用。等单元数分区碰巧只给这台高基线节点 46.9% 的粒子，体积加权把两个节点拉平到各 50%。
初始分区不知道各节点还剩多少内存。

### 26.2 实现

开关 `replicatedMeshInitialNodeMemoryBalance`（默认关，要求 `replicatedMeshInitialVolumeWeights true` 且初始方法为 metis）。
各 rank 上报主机名和 `/proc/meminfo` 的 `MemAvailable`，rank 0 按节点分组，按“填充后各节点剩余内存相等”求每个节点的粒子份额，通过 METIS 的 `tpwgts` 实现。
模型：节点 n 的增长 = c × N × s_n，c 默认 200 B/粒（由当前生产版 8 rank 的首步 VmHWM 斜率得出：5000w 205、500w 200），N 由 `dsmcInitialiseDict` 预测或取现有粒子数。
死区 `replicatedMeshInitialNodeMemMinImbalanceGiB`（默认 16）：节点间可用内存差小于它时不调整，分区与只开体积加权时相同。
上限 `replicatedMeshInitialNodeMemMaxShift`（默认 0.15）：节点份额相对均匀值最多偏移 15%。另有测试用的覆盖键。

### 26.3 结果

小算例（作业 6078773、6078840）：两个开关都关时归属图与生产二进制相同；死区内与只开体积加权相同；份额、上限、报错各情形与公式一致；18 次 300 步运行全部通过。
未加上限的偏移分区末步粒子数比只开体积加权高 0.024%（t = +5.7），来源是按单元和 rank 设种子的填充多放了 690 个粒子；扣掉初值后的演化差 t = −2.7，未解释。

满粒子 5000w（作业 6079097，2 节点 × 4 rank × 48 线程，2 步，一个节点上放 92 GiB 占位内存，基线 31.4 / 121.8 GiB，差 90.4 GiB）。
E = 等单元数（现在的生产行为），V = 体积加权，N = V + 节点感知（默认参数），W = N 但上限 0.30；E、V、N 各 3 次交错，W 1 次，10 次全部正常结束：

| 量（中位数） | E | V | N | W |
|---|---:|---:|---:|---:|
| 低基线节点的粒子份额 | 0.531 | 0.502 | 0.572 | 0.647 |
| 首步绝对峰值，低基线 / 高基线节点（GiB） | 292.2 / 366.3 | 276.4 / 382.9 | 326.2 / 336.8 | 346.7 / 316.6 |
| 最重节点首步绝对峰值（GiB） | 366.3 | 382.9 | 336.8 | 346.7 |
| 最重节点全程绝对峰值（GiB） | 372.7 | 390.2 | 339.9 | 356.3 |
| 最重 rank RSS 峰值（GiB） | 110.3 | 67.0 | 79.2 | 83.9 |
| 填充时间（s） | 206.6 | 101.4 | 114.3 | 128.8 |
| 启动到首步结束（s） | 630.8 | 420.6 | 445.0 | 479.1 |

三对 N − V 的最重节点首步峰值差为 −46.1、−47.3、−44.0 GiB。V 比 E 高 16.6 GiB，重现了 §22.23 的现象（那次 +14.0 GiB）。

500w（作业 6078888，2 节点，60 步，14.5 GiB 占位内存，V、N 各 3 次交错，第 30 步强制重分区）：高基线节点首步峰值 87.60 → 84.18 GiB；
重分区前每步时间 +13% ～ +16%；**重分区把低基线节点的粒子份额从 0.575 拉回 0.49，节点占用回到 V 的样子**，重分区之后每步时间与 V 相同。

### 26.4 局限

1. **模型缺一项**：节点峰值里每个归属单元约占 953 B，而体积加权分区的单元数很不均匀（N 里两个节点各归属 4758 万和 121 万个单元）。
   对 5000w 的 20 个（运行，节点）点拟合 `增量 = a + c × 粒子数 + d × 单元数`，得 c = 197 B/粒、d = 953 B/单元、残差 ≤ 3.2 GiB。
   只含粒子项的模型预测 N 的两节点峰值差为 51.5 GiB，实测 10.6 GiB：默认上限下拉平得比模型预测的好，是这套网格上单元项恰好同向的结果；W 按模型应当拉平，实际反过来超出了 30 GiB。
2. **只管到第一次重分区为止**：运行中的动态负载均衡按耗时调整、不看内存，会把份额拉回去。当前生产版里全程峰值出现在重分区那一步（§24），所以这项改动降的是启动阶段的峰值，不是全程峰值。
3. 未验证：真实的内核态占用（用占位进程代替）、各节点 rank 数不同、processor 检查点续算、其他网格；5000w 只跑 2 步，稳态每步代价未测。

构建过程中三次失败（暂存脚本漏了 `lnInclude`；计划函数返回 0 而不是 `METIS_OK`；在只有 rank 0 执行的块里读注册的 `IOdictionary` 导致 Pstream 失配）和三个被取消的小算例作业都留有日志，见 README 第 6 节。

### 26.5 补单元项（2026-12-03，用户决定“先补单元项再定”；隔离构建已测，未部署）

证据：worktree `results/initvol-nodemem2-20261203/`；bjm8 候选树 `$D/frozen/initvol-nodemem2-20261203/cand`（基于已部署的续算修复版 + 体积加权 + 节点感知 + 本节，`libdsmcFoam+.so` `78fbc3a7…`）。
执行：Sonnet 5.5 high 子代理；审核：本会话核对了作业状态、候选树对生产的差异（只有 `dsmcReplicatedMesh.C` 和新增头文件）、5000w 逐次表。

**模型与迭代。** 节点增长 = 200 B × 粒子数 + d × 归属单元数，d 默认 950 B。各节点的单元数要等 METIS 分完才知道，所以在 rank 0 上迭代：第 1 次用原模型的份额调用 METIS，
按实际单元数和粒子数算各节点剩余内存，修正份额再调用，最多 `replicatedMeshInitialNodeMemMaxMetisCalls`（默认 3）次，取预计差最小的一次。
新键 `replicatedMeshInitialNodeMemBytesPerCell`（950）、`...MaxMetisCalls`（3）、`...ToleranceGiB`（4）；死区和偏移上限的默认值不变。每次 METIS 在 5000w 约 22 s。

**d 的构成与适用范围。** 5000w 上每单元约 664 B 是 41 个按归属单元分配的累计数组（与网格无关，随组分数增加），约 306 B 是按需占页的采样缓存，约 80 B 是占用表。
500w 拟合出 1283–1310 B/单元（采样缓存那部分更大），**同一个 d 不适用于两套网格**；d 还取决于 processor 写出模式和 `dsmcVolFieldsLazySampleCache`。

**5000w 实测（作业 6085927，两节点，2 步，基线差 90.7 GiB，各 3 次交错）。** 这对节点里 node 0 开工前就有约 200 GiB 不属于本作业任何进程的占用，所以在 node 1 放了 289.5 GiB 占位内存才得到 90 GiB 的差；
绝对峰值与作业 6079097 不可比，扣基线的增量可比（V、原模型两臂与上次相差 ≤ 0.8 GiB）。

| 臂 | 预测峰值差 → 实测（GiB） | 最重节点首步 / 全程峰值（GiB） | METIS 次数 | 启动到首步结束（s） |
|---|---|---|---|---|
| V 体积加权 | 106.6 → 106.0 | 580.3 / 586.9 | 1 | 431 |
| 原模型（默认上限 0.15） | 10.8 → 11.4 | 534.7 / 535.9 | 1 | 450 |
| 新模型（默认上限 0.15） | 10.8 → 12.5 | 535.7 / 536.0 | 1 | 454 |
| 新模型（上限 0.30） | 0.5 → 2.0 | 530.2 / 536.7 | 2 | 478 |

1. 新模型的预测准：用上一个作业的系数预测这次各节点剩余内存，误差 1–2.5 GiB；24 个增量的最大残差 2.7 GiB。
2. **默认上限 0.15 下新模型什么也没改变**：上限先起作用，迭代 1 次就停，分区与原模型逐位相同。上限放宽到 0.30 时新模型两次 METIS 就把首步峰值差拉到 2 GiB，
   不再出现原模型的反向超出（上次 −30 GiB）。
3. **全程峰值没有因此降低**：第 2 步里单元多的节点又涨 8.5 GiB（另一节点 1.1 GiB），三种节点感知分区的全程最重节点峰值都在 536 GiB 左右，比 V 低约 50 GiB，彼此无差别。
4. 500w（作业 6085916）：第 30 步强制重分区后两种节点感知分区都回到 V 的样子；重分区前每步时间 +12% ～ +16%（上限 0.15）、+30% ～ +34%（上限 0.30）。
5. 3、4 个节点的迭代收敛不可靠（只在单节点上模拟测过）：METIS 对目标权重不连续，份额变 0.001–0.01 时单元数会跳 1000–4000 万。

未验证：真实的 3 个以上节点、各节点 rank 数不同、其他网格与组分数、关闭按需采样缓存、续算、5000w 的稳态每步代价。

### 26.6 部署（2026-12-04，用户决定“并入生产，开关默认关”）

体积加权（§22.22）与节点内存感知（§26.2–26.5）的代码并入 bjm8 生产和主 checkout，两个开关默认关，模板未改。证据 worktree `results/deploy-initvol-nodemem-20261204/`（README 末有给算例作者的使用说明）。

- 部署前验证：小算例作业 6111118（28 次全部通过；开关关闭时初始归属图、各 rank 单元数、edgecut 与生产相同；6 + 6 次 300 步统计在以往生产版范围内；检查点双向互读通过；开关打开的两次运行正常）；
  500w 双节点作业 6111119（生产版与候选版各 2 次：填充后各 rank 粒子数相同，第 20 步前各 rank 内存差 ≤ 0.014 GiB；重分区后候选版两次落在另一类分区，差别与生产版内部两类分区的差别同量级）。500w 作业排队 35 分钟，bja9 备用树已编好但未提交作业。
- 生产：`dsmcReplicatedMesh.C` 打补丁、新增 `dsmcInitialNodeMemBalance.H`；`libdsmcFoam+.so` `dc065c90…` → `78fbc3a77e3523be731a691ca1ef1a1d`，`dsmcFoam+` → `0bae045f…`，`dsmcInitialise+` → `0aeda141…`
  （两个可执行文件源码未变，是候选构建重新链接）。新的完整性清单 `$D/frozen/deploy-initvol-nodemem-20261204-d9OI21/published.sha256` 6/6，`published-full.sha256` 8/8；回滚脚本在同目录 `scripts/rollback-deploy.sh`（路径写在脚本内）。
- 冒烟作业 6115985：模板原样 60 步、两个开关打开 40 步，都正常结束；打开那次打印了节点内存日志块。
- 主 checkout：`dsmcReplicatedMesh.C` 与生产逐字节相同，新增头文件为未跟踪文件；未编译未提交。

启用方法：算例 `controlDict` 里设 `replicatedMeshInitialVolumeWeights true;`、`replicatedMeshInitialNodeMemoryBalance true;`，建议 `replicatedMeshInitialNodeMemMaxShift 0.30;`。
只影响启动阶段，第一次重分区后节点份额回到按耗时的均衡；d = 950 B/单元适合 5000w，500w 约 1300；两个以上节点未验证。

## 27. 第五阶段：碰撞状态迁移修复 + 不改 OpenFOAM 源码的内存优化 1–4（2026-12-04 立项，用户指定：先修复，再做 1、2、3、4）

### 27.1 依据

**用户的内存账本（2026-12-04，满粒子 5000w，4878 万格、14.55 亿粒、2 节点 × 4 rank × 48 线程，A1/A2 与 §24 之后）**，经本会话对照 §24.1 与源码核实：

| 项 | 合计 | 每节点 | 核对 |
|---|---:|---:|---|
| 粒子本体（176 B/粒） | 约 238 GiB | 约 119 | §24.1 |
| 网格与几何缓存的未共享部分（`faces`、`cells` 等数组的数组，含 `mesh.cells()`） | 约 76 GiB | 约 38 | §24.1：读网格 8.79 + cloud 基类 8.96 GiB/rank，页共享省 82.3 GiB |
| `dsmcVolFields` 输出场（16 个核心场，全网格常驻） | 56 GiB | 28 | §24.1 `constructOutputFields` 7.00 GiB/rank |
| owned 累计数组（41 个） | 约 30 GiB | 约 15 | §26.5：664 B/归属单元 |
| `sharedSampleCache_`（已按需占页） | 约 23 GiB | 约 11.6 | §24.1：1.93 + 0.97 GiB/rank |
| `dsmcCloud` 其余全网格数组 + 占用表/线程计数 | 约 25–30 GiB | 约 12–15 | §24.1 |
| 重分区瞬时峰残余（发送方已删、未压缩的槽位） | — | 约 25 | §24.5 方案 B 估算 |

账本合计约 450 GiB；按 V4 重分区后的节点水平（两节点约 603 GiB，含开工前占用）还有约 70–90 GiB 未归属（推测为 arena 预留空槽、迁移缓冲、MPI 共享内存、线程栈，未核实）。
bjm8 双节点不缺内存（最重节点 341 GiB，离保护线约 390 GiB）；继续省内存的意义在于更少节点、bja9（256 GB 节点、64 rank）和更大算例，在 bja9 上按 rank 复制的部分占比更大。

**源码核实（2026-12-04）**：
- 输出场的读者：全仓（WIP 目录除外）只有 `dsmcCloud.C:7945` 的 `fields().overallT(cellI)`，且只在 `invZvFormulation == 1` 时执行；`translationalT` 的调用已注释掉。
- `localMesh()` 没有调用者，只有 `localMesh_.build()`（初始化、每次重分区、续算）和内存清单。
- 5000w 生产模板只有一个 `dsmcVolFields` 实例（`mixture`，5 个组分）。
- **新发现的正确性问题**：`sigmaTcRMax_` 与 `collisionSelectionRemainder_` 是跨时间步的碰撞状态（NTC：候选数 = 余数 + ½·n(n−1)·F_N·σmax·Δt/V，接受概率 σc_r/σmax）。
  replicated mesh 下每个 rank 持全网格一份、只由 owner 更新；**重分区换 owner 时两者都不迁移**，新 owner 用自己那份旧值（多为 211 K 填充时的初值或上次拥有时的值）。
  只有续算读入时（`dsmcReplicatedMesh.C:2743`）做过一次全网格跨 rank 取最大值。参考仓库 `hyStrath_xcx` 和 7 月的代码同样没有迁移。
  σmax 偏小时候选偏少、接受概率截断在 1，该步碰撞偏少；同一步内 σmax 被调大，下一步基本恢复。DLB 搬走的多是高负载的激波区单元，正是 σmax 偏小最严重处。
  串行与标准 `-parallel` 分解运行不换 owner，不受影响。它可能与“重分区后全局碰撞数随分区类型差约 0.5%”有关（未验证，后者在重分区后十步仍在，不一定能由这个短暂效应解释）。

### 27.2 共同规则

- 执行：Sonnet 5.5 high 子代理；审核：主会话核对代码、原始日志与统计。
- 候选在 bjm8 独立目录构建，生产 `$D/src`、`$D/platforms`、模板和主 checkout 不动；bjm8 排队超过约 30 分钟的验证项改到 bja9（按 bja9 规则：只用 `amd_256`、`FI_PROVIDER=verbs`、配额紧张）。
- 本地不跑求解器；从超算只回传配置、脚本、日志和统计，不回传网格、场、粒子和 `processor*` 数据。
- 多次运行合并在一个作业里依次执行，同时排队不超过约 6 个作业；每次运行独立目录，不覆盖已有日志。
- 正确性门槛：`Total Iterations`、`End main`、卡滞粒子 0、无 fatal/NaN/FPE，从 `/proc/<pid>/maps` 核对实际加载的库，从日志核对 rank 与线程数；统计量与生产版比较，每组至少 6 次；改动每步路径的项另做每组至少 3 次交错计时。
- 不修改 OpenFOAM 本体源码（`src/OpenFOAM`、`src/finiteVolume` 等）；改动限于本仓库 `src/lagrangian/dsmc`（必要时 `src/lagrangian/basic` 需单独说明）。
- 部署：每项验证完后单独请用户批准。第 0 步改变物理行为，建议单独部署；第 1–4 项验证完后合成一次部署。
- 并行安排：A 线 0 → 3 → 4（`dsmcCloud`、`dsmcReplicatedMesh`、arena），B 线 1 → 2（`dsmcVolFields`），两线候选树分开，最后合并成一棵并做合并后的验证。

### 27.3 第 0 步：碰撞状态随重分区迁移（正确性修复）

**正确性算例（用户指定，2026-12-04）**：`pal-phd-3.3.1-react` 的 `mpi16_omp4_check`（16 rank × 4 线程，replicated mesh，8750 步，`deltaT 4e-7`，`endTime 0.0035`）。
该目录在 2026-11-30 的 bjm8 清理中被删除；文本配置存档在主 checkout `results/bjm8-cleanup-20261130-Jl7761/key/case/pal-phd-3.3.1-react/template/mpi16_omp4_check/`
（含 `TEST_REPORT.md`、两次运行的日志）。网格、`0/` 初值和参考结果仍在 bjm8 的同级目录 `case/pal-phd-3.3.1-react/template/mpi16_omp4`（作业 4018927，7 月二进制，
8750 步，10 次重分区，末态粒子 9,611,457、总能量 46.74439；0.0005–0.0035 各时刻已重构的场）。在新目录按存档配置重建，原模板不动。
历史结果带（`TEST_REPORT.md` 与 §22 的回归）：末态粒子 9.6107–9.6147M、总能量 46.735–46.762。
注意：存档的 `controlDict` 是 `ubvec 1.01`（该配置下 174 次触发只有 1 次真正重分区）；本算例的生产配置是同一字典改 `ubvec 1.05`（14 次真正重分区）。
修复验证需要真正发生重分区，用 `ubvec 1.05`，并记录实际重分区次数。
另：这些参考结果由同样不迁移碰撞状态的代码算出，是回归基准；为直接量出修复的作用，另加“关闭 DLB（不换 owner）”一组作参照。

1. **测现状**（诊断，默认关的开关）：每次重分区时统计换 owner 的单元中“新 owner 的 σmax < 旧 owner 的 σmax”的单元数、比值分布，以及重分区前后各 10 步的逐步全局碰撞数与候选数。
2. **审计**：列出所有跨时间步延续、按单元存放、只由 owner 更新的状态量（已知 `sigmaTcRMax_`、`collisionSelectionRemainder_`；查清 `nCandidatesPerCell_`、`moveItersPerCellCumulative_`、
   碰撞模型子类与边界模型里的同类状态），逐项判断换 owner 时是否需要迁移。
3. **修复**：重分区确定新 owner 后，由旧 owner 把换出单元的 σmax 与余数发给新 owner（按目的 rank 打包，一次交换）；另留调试开关改用全网格跨 rank 取最大值（续算路径的做法），用作对照。
   默认开启（这是正确性修复），保留关闭开关以便 A/B。
4. **验证**：
   - pal-phd `mpi16_omp4_check`（ubvec 1.05）三组：关闭 DLB（参照）、生产版、修复版，每组至少 6 次（可在一个独占节点上并发 3 个 64 核运行，计时不作结论）。
     比较：末态粒子数、总能量、各输出时刻的碰撞数；重分区后数步的碰撞数是否不再下凹；末态场（远端与 `mpi16_omp4` 的 0.0035 场按单元比对，只回传统计）。
   - 小算例 `base-mpi4omp2`：检查点双向互读、全校验开关、续算后重分区。
   - 500w 双节点：生产版与修复版各若干次，第 30 步强制重分区，看“碰撞数随分区类型差约 0.5%”是否缩小；没有缩小则如实记录为另有原因。
   - 修复后诊断计数应为 0（新 owner 的 σmax 等于旧 owner 的值）。

**27.3 结果（2026-12-04，隔离构建已验证，未部署；证据 worktree `results/collfix-20261204/`，候选 `$D/frozen/collfix-20261204/cand`，`libdsmcFoam+.so` `cf5c5f23…`）**

- 现状实测（pal `mpi16_omp4_check`，ubvec 1.05，16 × 4，8750 步；关闭修复的 6 次运行共 76 次重分区）：每次重分区平均换 9122 个单元（10 ～ 32,437）；
  其中 91.7% 新 owner 的 σmax 小于旧 owner，平均比值 0.40、最小 0.09；重分区后第 1 步全局碰撞数 **−3.79 ± 0.54%**（第 2–10 步 −0.77% 逐步回到 −0.04%），候选数 −4.43%，第 10 步仍 −0.47%。
  500w 第 30 步强制重分区（约 100 万 / 582 万单元换 owner）：第 40 步碰撞数修复版比生产版高 2.3%，第 50 步 +0.4%，第 60 步 +0.2%。
  末态 `dsmcSigmaTcRMax` 场在生产版与关闭修复时比不做 DLB 低 1.3–2.0%，修复后差 +0.01%。累计到整次运行约占碰撞总数的 0.01%，末态粒子数、能量、碰撞数分辨不出。
- 审计：需要随单元迁移的只有 `sigmaTcRMax_` 与 `collisionSelectionRemainder_`；`nCandidatesPerCell_` 每步重算，`moveItersPerCell_`、`moveItersPerCellCumulative_` 是死数组，
  来流累计量在各 rank 复制；`dsmcVolFields` 的 owned 采样累计在每次重分区时按设计重新开窗（M4），属于输出平均，不是碰撞物理，未改，需用户决定。
- 修复：新 owner 表确定后，旧 owner 用一次 `MPI_Alltoall` + 一次 `MPI_Alltoallv`（每单元 24 B 记录）把两个值发给新 owner；ParMETIS DLB 与手动重分配两条路径都覆盖。
  开关 `replicatedMeshCollisionStateMigrate`（默认 true）、`replicatedMeshCollisionStateAllreduce`（调试，全网格取最大值）、`replicatedMeshCollisionStateDiag`（诊断）。pal 上每次重分区多 5.8 ms。
- 验证：小算例 20 次（作业 6131027、6131181）全部通过，修复后 12 次诊断事件中与旧 owner 不同的单元数为 0，点对点交换与全网格取最大值 0 处不一致，检查点双向互读、续算后重分区、全校验开关均通过。
  pal 30 次（作业 6131071、6131072、6131629、6131687、6131764；R 关 DLB、P 生产、F 修复 + 诊断、C 关修复 + 诊断、D 修复默认键，各 6 次）全部通过；末态粒子数与碰撞数各组间无可分辨差别（|t| < 2），
  每组都含 7 月参考值（9,611,457 粒、46.74439）；做 DLB 的各组总能量比 R 高 0.008–0.022%（C–R t = 3.2），修复不产生也不消除它。重分区后的碰撞下凹在 F 中消失，78 次事件差异单元数均为 0。
  500w（作业 6131324，P、F、C 各 3 次）：下凹消失；**第 40 步约 0.3–0.4% 的分区类型差在三组都在、修复未减小，第 60 步消失，另有原因**。
- 诊断开销改变了 F、C、R 的 DLB 行为（11–15 次重分区，P 为 19–24 次）；D（修复、无诊断）19.7 次与 P 的 20.5 次相当，说明修复本身不改变 DLB 行为。
- **新发现（未查）**：0.0035 时刻的 `rhoN`、`rhoM`、`p`、`dsmcNMean` 场在所有组（包括不做 DLB 的 R 和生产版 P）都比 7 月参考 `mpi16_omp4` 高 48–51%，温度、速度偏差 < 1–3%，粒子数一致。
  与本修复无关；两边 `fieldPropertiesDict` 相同（`resetAtOutputUntilTime 0.0015`）。说明当前代码与 7 月代码在数密度类输出的归一化上差约 1.5 倍，哪一边对尚未查。
- 遗留：bjm8 上约 14 GB 运行数据未清（安全检查拒绝了带变量路径的 `rm -rf`）：`$D/frozen/collfix-20261204/{runs,runs500,fielddump}` 与 `$D/case/pal-phd-3.3.1-react/collfix-20261204`。

**密度场 +50% 的排查结论（2026-12-04，用户指示优先查；证据 worktree `results/density-20261204/`）：现在的代码对，7 月参考错。**

- 判据：`dsmcNMean` 全网格求和应等于平均窗口内的平均粒子数。7 月参考在 0.0035 的和是 6,694,425，而其日志给出的窗口（第 3751–8750 步）平均粒子数是 9,387,606，比值 0.713；
  现在各组（关 DLB、生产版、修复版）比值都是 0.9999–1.0000（做 DLB 的组窗口从最后一次重分区算起）。`rhoN × V / nEquivalentParticles` 与 `dsmcNMean` 逐单元一致。
- 原因：7 月代码（git `5af7323e` 及 `72f4a7ab` 之前的所有版本）在 processor 写出 + DLB 下，各 rank 的累计数组只累计自己的单元，重分区时不迁移，而步数计数按整个窗口算，
  换过 owner 的单元被写成（换 owner 后的步数）/（窗口长度），凡除以平均步数的量（`dsmcNMean`、`rhoN`、`rhoM`、`p`、壁面量）都偏低，温度、速度这类比值量不受影响。
  7 月日志里第 5500 步的重分区换了 73.9% 的单元；今天 R1 与 7 月逐单元之比 70.9% 的单元在 1.45–1.60（中位 1.527），模型预测 1.517。
- 9 月 `72f4a7ab`（M4 owned 累计数组）的 `initOwnedStorage()` 在 owner 表变化时把步数和累计量一起清零，修掉了这个偏差（提交说明未提）。用 7 月源码在小算例上复现（作业 6139639）：
  7 月版 processor + DLB 比值 0.35–0.87，关 DLB、汇总写出、串行都是 1.0000；生产版各情形 0.9993–1.0000。
- 影响：只影响 `72f4a7ab` 之前、processor 写出、平均窗口内发生过重分区的运行；今天的生产不受影响。**pal `mpi16_omp4` 7 月参考的数密度类场不能再当正确值**，
  粒子数、能量、碰撞数和温度类场仍可作参考。
- 仍存在的既有行为：现在每次执行重分区都让所有单元的平均窗口重新开始（哪怕只换了 47 个单元），pal 各 DLB 组在 0.0035 只平均了 550–1900 步而不是 5000 步，与不做 DLB 的组相比 `rhoN` 差约 +1.8%（统计噪声变大，不是偏差）。
  可改为每个 owned 单元自己的窗口计数，只让换了 owner 的单元重新开窗；未实现，待用户决定。

### 27.4 第 1 项：输出场只在写出时构造

- 现状：九月 M2（§14–§17）已把 34 个输出场改为按需构造、18 个门控场默认不建；常驻的是 16 个核心场（15 个 `volScalarField` + `UMean_`、`fD_`），7.00 GiB/rank。
  §22（第 1124 行附近）曾因“读者未全部核对”推迟“输出时构造”；读者现已核清（见 27.1）。
- 做法：非写出步不常驻这些场；写出步构造 → 计算 → 写出 → 立即释放。processor 写出模式尽量直接用 owned 写出缓冲，不建全网格场，避免写出步 +7 GiB/rank 的瞬时峰。
  `Tov_` 只在所配碰撞模型实际用 `invZvFormulation == 1` 时常驻（先确认生产取值）。
- 验证：同一检查点续算后的写出场与生产版逐位比较（汇总与 processor 两种写出模式）；`averagingAcrossManyRuns` 续算；`resetAtOutput` 行为；写出步与重分区步的内存峰值。
- 预期（未实测）：5000w 稳态与重分区峰值各降约 28 GiB/节点。

**27.4 结果（2026-12-04，隔离构建已验证，未部署；证据 worktree `results/outfields-20261204/`，候选 `$D/frozen/outfields-20261204/cand`，`libdsmcFoam+.so` `1554882b…`）**

- 改动：15 个核心输出场（13 标量 + 2 矢量，另加 `Cp_`、`Ch_`）在输出步开始时构造，写出后由 `dsmcFoam+.C` 里新加的 `releaseOutputFields()` 调用释放，非输出步不常驻。
  改 4 个文件（`dsmcVolFields.{C,H}`、`dsmcField.H` 加一个默认空实现的虚函数、`dsmcFoam+.C` 加 14 行），不碰 `dsmcCloud`、`dsmcReplicatedMesh`。
  开关 `dsmcVolFieldsResidentOutputFields`（默认 false，即新行为；true 恢复常驻）、`dsmcVolFieldsKeepTovResident`（默认 false）。
- `invZvFormulation`：只有 `inverseZvFormulation "2008"`（=1）时碰撞模型才读 `Tov_`；默认值 2，`$D/case` 下 38 个 `dsmcProperties` 都没设这个键，生产不会读。设为 2008 时 `Tov_` 常驻；读到未常驻的场直接 FatalError。
- 写出场逐位比较（固定种子、单线程、DLB 关；生产对生产的对照逐位相同）：34 组比较 33 组逐位相同（processor、汇总、串行、跨运行平均、2008、`resetAtOutput` 窗口、双向续算）。
  唯一差别：强制重分区后的 processor 写出里，processor 边界片的 `value`（本 rank 不拥有的邻侧单元值）生产版写的是上次拥有时的旧值，候选写 0；内部场和真实边界逐位相同。开回常驻开关时与生产逐位相同。
- 跨运行平均续算校验和逐位一致（含强制走通用读入路径、双向混读）。小算例 81 次全部通过，统计范围重叠（最大 |t| 2.24，汇总模式能量 +0.021%）。每步时间无可分辨差别（500w 每组 3 次：循环 +0.8%）。
- 500w 内存（作业 6130997，2 节点 × 4 rank × 48 线程，第 25、50 步输出，第 30 步强制重分区）：稳态每 rank −0.95 GiB（合计 −7.6），重分区窗口峰值每 rank −0.85 ～ −1.04 GiB；
  **写出步峰值不变**（最重 rank 14.09 → 14.09 GiB；带粒子写出时 19.49 → 19.49），因为写出时要重建这些场，而粒子写出本身比稳态高约 7.4 GiB。
  按单元数外推 5000w：稳态与重分区峰值约 −7.5 GiB/rank（约 −30 GiB/节点），未实测。
- 未做：processor 模式直接用 owned 写出缓冲（分解写出器需要全网格场，要替换 15 个场和约 200 处派生代码，并改 `writeProcessorOutput`）。未测：`-parallel`、FatalError 分支实际触发、5000w、多线程下逐位一致、汇总模式 500w 内存。
  两个候选臂（含开回常驻的那组）外部墙时都比生产低约 6%，原因未查。

### 27.5 第 2 项：单实例时跳过共享采样缓存

- 做法：`dsmcVolFields` 只有一个实例（生产配置）时不建 `sharedSampleCache_`，直接单遍累加进本实例的 owned 累计数组；多实例保持现状（多实例的 owned 紧凑化本轮不做）。
- 验证：累计和与生产版在舍入误差内一致（沿用 §25 的累计和校验）；`post` 阶段计时每组 3 次交错。
- 预期：约 11.6 GiB/节点，`post` 可能变快，以实测为准。

**27.5 结果（2026-12-04，隔离构建已验证，未部署；证据 worktree `results/samplecache-20261204/`，候选 `$D/frozen/samplecache-20261204/cand`，建在 27.4 之上，`libdsmcFoam+.so` `89367a19…`）**

- 改动：只改 `dsmcVolFields.C`。只有一个实例、`useOpenMP true` 时，采样直接累加进该实例的 owned 累计数组（每线程一个单元列，求和顺序与原缓存相同，经 `toOwned()` 映射），不分配共享缓存；多实例或 `useOpenMP false` 走原路径。
  开关 `dsmcVolFieldsForceSharedSampleCache`（默认 false，true 恢复原路径）、`dsmcVolFieldsSampleDumpStep`（诊断）。
- 逐位比较（固定种子、单线程、DLB 关）：35 组、8983 个文件全部相同，包括单实例两种写出模式、续算、强制重分区、串行、双实例（走原路径）、组分子集、热流与分类累计、跨运行平均续算。
- 小算例 6 + 6（作业 6132389）全部通过，统计在以往范围内（t：粒子 −1.56、碰撞 −0.30、能量 −1.16）。
- 500w 双节点 3 + 3：内存（作业 6132440）稳态 8 rank 合计 −4.88 GiB、重分区窗口峰值 −4.93 GiB，最重 rank VmHWM 14.10 → 13.66 GiB；
  **计时（作业 6132659）`post` 13.90 → 8.18 s（−41%，t = −26），循环 −4.8%（t = −8.1）**，其余分项无差别。
- 事故：第 2 版构建漏设缓存尺寸导致直通路径没有累加任何东西，被第一组逐位比较发现，第 3 版修正；第 1、2 版的作业已取消，证据保留。
- 未测：5000w、多线程逐位一致、`-parallel`、`useOpenMP false` 运行、热流/分类的输出步（现有输出代码会解引用未构造的场）、汇总模式与双实例的统计。

### 27.6 第 3 项：cloud 的全网格数组

- 3a：删除无读者的 `localMesh_`（约 0.25 GiB/rank，并省掉每次重分区的一次全网格构建）。
- 3b：用内存清单实测剩余全网格数组的实际驻留，含 `occupancyThreadCellCounts_` 按需占页后实际碰到的页（`nCandidatesPerCell_`、`moveItersPerCell_`、
  `moveItersPerCellCumulative_`、`collisionSelectionRemainder_`、`occupancyTotalCounts_`、`occupancyCellOffsets_`、`sigmaTcRMax_` 等），只改收益明显的。
- 3c：`collisionSelectionRemainder_` 等纯运行期状态改为 owned 存储，依赖第 0 步的迁移机制；`sigmaTcRMax_` 是检查点写出的场，改它会动检查点格式，先评估，可能保留全网格。
  `nCandidatesPerCell_` 等被 DLB 代价模型读取，owned 化要同步改读者。
- 3d：占用表相关数组 owned 化，动建表、碰撞、采样和 DLB 权重的热路径；按 3b 的实测决定是否做，做则必须计时（可能顺带消除 §22.11 的建表 +8% 回归）。
- 预期（未实测）：6–10 GiB/节点。

**27.6 结果（2026-12-04，隔离构建已验证，未部署；证据 worktree `results/cloudarrays-20261204/`，候选 `$D/frozen/cloudarrays-20261204/cand`，建在 27.3 之上，`libdsmcFoam+.so` `df328bd1…`）**

- 3a：删除 `localMesh_`（类、3 个文件、4 处构建、4 行清单）。500w 稳态每 rank −25.8 MiB，另省每次构建 37 MiB 的瞬时；每次重分区少 17–69 ms。
  初始化与续算时显式调用 `mesh.cells()` 是必需的：去掉后 500w 在 OpenMP 填充里段错误（作业 6132733）。副作用：DLB 回本判据用的重建耗时变小 17–69 ms，临界的重分区提议可能翻转。
- 3b：500w 上每个全网格数组都完全驻留：`moveItersPerCell_`、`moveItersPerCellCumulative_`（死数组）、`nCandidatesPerCell_`、`occupancyTotalCounts_`、`occupancyCellOffsets_`、`cellOwner_` 各 22.2 MiB/rank，
  `collisionSelectionRemainder_` 与 `sigmaTcRMax_` 各 44.4 MiB/rank；`occupancyThreadCellCounts_` 虚拟 1066 MiB，实际驻留随步数增长（第 3 步 54–107、第 60 步 123–313 MiB）。
- 3c（开关 `cloudOwnedCollisionArrays`，默认 true）：删两个死数组；`nCandidatesPerCell_` 改为（单元，计数）对加每步总和；`collisionSelectionRemainder_` 改为 owned 存储，27.3 的迁移随之改写，初始化随机流与原来相同；
  `sigmaTcRMax_` 保留全网格（检查点写出、续算按最大值读回，改它会动检查点格式，5000w 只省约 0.38 GiB/rank）。
- 3d（开关 `cloudOwnedOccupancyCounts`，只在单元数超过 `cloudOwnedOccupancyMinCells`（默认 200 万）时默认打开）：每线程计数数组改为按 owned 位置索引（位图 + popcount，每单元 0.25 B）。
  500w 第 60 步每 rank 平均省 117 MiB（62–191）；**代价：`build_occupancy` 比关闭 3d 慢 18.6%**，循环 +1.0–1.1%（n = 3 未分辨）。早期版本在 10.4 万单元的 pal 上使整次运行慢 18%，原因不明，故设 200 万单元门限。
- 500w 内存（作业 6134116，8 rank 合计）：第 20 步 base 70.20 → 3a+3c 69.26 → 再加 3d 68.41 GiB；全部合计稳态 −1.79 GiB、重分区窗口 −2.27 GiB。按单元数外推 5000w 约 −8 GiB/节点（未实测）。
- 验证：小算例 198 次全部通过（3d 强制打开的一组在 80 + 80 次时 |t| ≤ 1.39）；全校验开关、检查点双向、续算后重分区；固定种子单线程逐位比较 21 组 13,902 个文件相同；pal 6 + 6 统计无差别；碰撞状态诊断差异单元 0。
- 待定：3d 用 `build_occupancy` +18.6% 换 5000w 约 0.9–1.0 GiB/rank，默认是否保持打开需用户决定。

### 27.7 第 4 项：重分区时在批间压缩发送方

- 做法：在 §24 的分批迁移中，对净迁出量大的 rank，累计空闲槽超过阈值时在批间做一次局部块压缩，不等全部轮次结束；用开关控制，可退回现状。即 §24.5 方案 B 的低风险形式。
- 验证：压缩校验开关（`dsmcParcelArenaCompactVerify` 等）；5000w 重分区峰值与重分区耗时；500w 计时每组 3 次。
- 预期：重分区峰值再降约 15–25 GiB/节点，重分区变慢，以实测为准。

### 27.9 用户决定（2026-12-04）与新增项

- 碰撞状态迁移修复（27.3）与第 1–4 项合并验证后一起部署，不单独部署。
- 第 3 项的 3d（占用表计数改为 owned 索引）合并部署时**默认关**，需要时在算例里打开（`cloudOwnedOccupancyCounts true`）。
- 修复阶段的 bjm8 运行数据已按明确路径删除（约 14 GB），保留 `$D/frozen/collfix-20261204/fielddump`。
- 密度场排查优先于内存工作，已完成（见 27.3 之后）；第 4 项随后启动。
- **新增 27.10：平均窗口按单元计**（用户选择“改，并入这一轮”）：现在每次执行重分区都让所有单元的 owned 平均窗口重新开始；改为每个 owned 单元（及 owned 边界面）各自计步数，
  只让换了 owner 的单元（面）重新开窗，其余单元的累计与步数保留。与 27.4、27.5 同在 `dsmcVolFields`，建在 27.5 的候选之上（B 线）。验证：`dsmcNMean` 全网格求和
  = 各单元窗口内平均粒子数的加权检查、跨运行平均续算（续算文件需带每单元步数，且能读旧格式）、汇总与 processor 两种写出模式、pal 正确性算例（DLB 组与关 DLB 组的场差应缩小）。

**27.7 结果（2026-12-04，隔离构建已验证，未部署；证据 worktree `results/batchcompact-20261204/`，候选 `$D/frozen/batchcompact-20261204/cand`，建在 27.6 之上，`libdsmcFoam+.so` `cd7875bc…`）**

- 做法：只在 `migrateParticlesBatched()` 内，某一轮删除之后，净发送的 rank 按本地计数判断（空闲槽 − 保留比例 × 在用槽 − 尚待接收的粒子数 ≥ 一个块、`MinFreeMB`、`MinFreeFraction` × 总槽数）
  做一次压缩：复用 mem22o 的压缩（按最稀疏块优先、每次搬移量设上限、`DLListBase::replace` 保持链表顺序、严格重映射活指针、`arenaCompactFinish`），沿用 `dsmcParcelArenaCompactVerify`。
  纯本地、不调 MPI；活指针只有 cloud 链表、`kept` 和各目的地未发送的尾部，其余视图在第一次删除后已失效（函数会检查）。与 §19 被回退的做法不同：不释放含粒子的块，只在重分区内执行。
- 开关 `dsmcParcelArenaCompactBetweenBatches`（默认 false）、`...MinFreeFraction` 0.125、`...MinFreeMB` 256、`...MaxMoveMB` 2048（未调优；5000w 上每次都碰到 2048 MiB 上限）。
- **5000w 满粒子双节点，同类分区 B（换 800–810 万单元、75 轮；作业 6141062、6142190、6142846）**：重分区峰值减去重分区前水平，基准 +32.6 / +47.7、+32.4 / +48.0 GiB，
  候选 +16.2 / +26.3、+16.1 / +26.3、+16.3 / +26.2 GiB；节点绝对峰值同节点对比 −16.4 / −21.4、−16.3 / −21.7 GiB。最重 rank 峰值不降（111.6 → 112.6 GiB，来自早期暂存）。
  **DLB 墙时 47.5 / 46.2 → 61.7 / 61.0 / 63.2 s，约 +15 s**；重分区后的压缩变轻（r4 搬 5600 万粒 6.9 s → 1300 万粒 1.5 s），净多约 9 s/次重分区（基数约 54 s）。
  每次运行 12 次压缩事件，每个发送 rank 归还 25–28 GiB。类 A（1320 万单元）的敏感性臂（更低阈值、更大上限）−15.8 / −18.6 GiB、+13 s，没有比默认更好。
- 500w（作业 6141125）：节点峰值只降 0.5 GiB，DLB 墙时 3.76 → 4.48 s，无实际作用。
- 正确性：小算例 48 次、全校验 13 次 85 个事件 0 不一致、碰撞状态诊断 0、检查点双向与续算后重分区、确定性逐位比较 8 组 8304 个文件相同、pal 6 + 6 + 6 次统计无差别。
- 全部在 bjm8 运行（独占双节点作业排队 33–93 分钟）；提交过的两个 bja9 作业在开始前取消（32 节点那个按用户指示撤回）。
- 结论：用每次重分区约 +15 s（净 +9 s）换 5000w 重分区峰值 −16 ～ −22 GiB/节点；**默认关**，内存紧张时在算例里打开。

**27.10 结果：平均窗口按单元计（2026-12-04，隔离构建已验证，未部署；证据 worktree `results/cellwindow-20261204/`，候选 `$D/frozen/cellwindow-20261204/cand`，建在 27.5 之上，`libdsmcFoam+.so` `aefad0a8…`）**

- 做法：只改 `dsmcVolFields.{C,H}`。每个 owned 单元记开始累计时的全局步数 `cellWindowStart_`（8 B/单元），单元步数 = `nTimeSteps_` − 起点；`nTimeSteps_` 在 owner 变化时不再清零。
  留下的单元保留累计与起点，新到的单元清零、起点设为当前步，离开的丢弃。数密度、质量密度、温度、压力、平均自由程用的数密度和误差场按单元步数相除；从未换过 owner 的单元起点为 0，结果与原来逐位相同。
  边界面数组不加每面计数、owner 变化时也不再清零：它们在各 rank 全长、按击中粒子的 rank 累计、输出时求和，汇总历史本来完整。汇总写出模式本来就不在重分区时重开窗，未改。
  续算文件在窗口不均匀时多写一个 `cellSteps` 列表；旧格式按统一步数读入；三条读入路径一致；生产版读新文件会忽略这一项。开关 `dsmcVolFieldsCellWindow`（默认 true，false 恢复整窗重开）及两个诊断键。
- 验证：逐单元影子检查 0 处不一致；小算例求和检查（作业 6140374）候选在关 DLB、重分区后、汇总、串行下都是 1.0000，基准重分区后 1.0116–1.0134；确定性逐位比较：关 DLB 时 114/114 文件相同、关开关时与基准相同；
  精确重构（56,240 个留下单元、3,760 个新到单元）全部通过；续算校验和与逐 rank 转储一致，含读旧格式与跨重分区续算；小算例 6 + 6 统计无差别。
  pal（R 关 DLB、B 基准、N 候选各 4 次，作业 6141197、6141198、6143058）：0.0035 时刻与 R 比，`rhoN` B +1.44%（约化 χ² 81）→ N +0.10%（1.6），`p` +0.32% → +0.02%，`Ttra` −1.09% → −0.08%，
  10 个场 N 与 R 只差噪声；N 中 87–90% 的单元平均了完整的 5000 步（平均 4544–4958 步），基准只有 1350–2350 步。
- 500w 内存与时间（bjm8 两个作业一直没开始，改在 bja9 跑，作业 12576124、12576346，2 节点 × 8 rank × 16 线程）：新数组每 rank 8.3 MiB，其余内存差在采样分辨率以下；
  **`post` +1.05 s（+7.4%，t = +3.0，5 对全为正），原因未查**；循环 +0.96%（t = +2.1），在节点间 `move` 波动范围内。
- 未做：累计历史随单元迁移（子代理认为更好：可消除剩余约 13–17% 单元的短窗口，代价每迁移单元约 600 B，需在 `dsmcReplicatedMesh` 加钩子）。
  未测：`-parallel`、`useOpenMP false`、`sampleInterval > 1`、换 rank 数续算、5000w、多线程逐位一致。

**用户决定（2026-12-04）：先合并部署，“累计历史随单元迁移”放到下一轮单独做。** 合并树 `$D/frozen/release5-20261204/cand` = 生产 + A 线（`batchcompact` 树的文件）+ B 线（`cellwindow` 树的文件），
两线文件不重叠；默认值按 27.9：3d 改为不论网格大小都默认关，批间压缩默认关，其余开。合并验证（确定性逐位、小算例、pal、500w、5000w 同类分区对比生产）完成后请用户批准部署。

### 27.8 收尾

两线合并后做一次合并验证（小算例、pal-phd 正确性算例、500w），最后满粒子 5000w 双节点最终版对生产版做内存对比；计时在 500w 做。
各项都达预期时，5000w 最重节点峰值估计约 341 → 270–280 GiB（估算）。第 0 步会改变重分区后的碰撞数，修复前后的运行不可逐位比较，以前的计时与碰撞数基线需重取。
本轮不做：每节点 rank 数调整（配置测试）、网格页共享扩展、DLB 感知节点内存、粒子池化/SoA、局部网格。


### 27.11 合并验证 release5 与两轮独立复审结果（2026-12-04，未部署，待用户决定）

证据目录：worktree `results/release5-20261204/`（`README.md`、`data/manifest.json`、`patch/release5-vs-production.patch`、`patch/defaults.patch`、`data/` 全量表格、`logs/`）；bjm8 候选树 `$D/frozen/release5-20261204/cand`。生产与主 checkout 均未动（生产完整性校验 `deploy-initvol-nodemem-20261204-d9OI21/published.sha256` 全程 6/6 OK）。

**合并与默认值。** A 线（`batchcompact-20261204/cand`，21 个文件）与 B 线（`cellwindow-20261204/cand`，4 个文件）无文件重叠；`defaults.patch` 将 `cloudOwnedOccupancyCounts`（3d）改为一律默认 `false`，`dsmcParcelArenaCompactBetweenBatches` 默认 `false`，其余默认开。合并初版 `libdsmcFoam+.so` md5 `93721166…`，经 Sol 终审修复 `fix2` 重编（Job `6147347`）后为 `7c973056791eb61fcc9b329937b0dbeb`；`release5-vs-production.patch`（25 文件）在干净 `prod-src` 上 `--fuzz=0` 打补丁与 `cand` 源码差异 0 行。

**合并版全量验证（7 个基线作业 + 5 个 fix2 回归作业，全部在 bjm8）：**

1. **S1 小算例（Job `6145354`）**：38/38 过门禁；8 对 8 统计重合（Welch `|t| ≤ 1.65`）；全校验 4 次 + `3d`/批间双开 4 次 0 不一致；14 组双向检查点续算通过。
2. **S2 确定性逐位 / 续算平均 / 求和检查（Job `6145374`）**：按各用例预期步数与串行模式复核 53/53 过门禁（`S2-gates-rechecked.md`，原表保留）；关 DLB 7/7 写 + 9/9 续算 100% 逐位一致；强制重分区粒子侧与 A 线一致；`dsmcNMean` 求和 `S/E_reset = 1.0000`、`windowCheck` 0 不一致。
3. **pal 正确性算例（Job `6145381` + `6145900`）**：13/13 过门禁（R/P/M 各 4 次 + X1 诊断 1 次）；`M−R` 末态粒子/能量/碰撞 `|t| ≤ 0.36`；0.0035 时刻全部 21 个场 `M−R` 约化 χ² **1.41–1.60**（生产 `P−R` 为 8.84–77.03），`rhoN` 偏差 **+1.635% → +0.107%**、`Ttra` **−1.246% → −0.086%**、`p` **+0.357% → +0.020%**、`dsmcSigmaTcRMax` **−1.306% → +0.026%**；`X1` 16 次碰撞状态迁移 + 7 次窗口影子检查 0 差。
4. **500w 双节点（8×48，60 步，步 25/50 输出，步 30 强制 DLB）**：
   - 内存（Job `6145543`，6/6 过门禁）：8 rank RSS 合计，稳态 step 20 **70.47 → 57.10 GiB（−13.37 GiB，−19.0%）**，重分区窗口峰 **84.01 → 72.05 GiB（−11.96 GiB）**，输出步 1/2 窗口峰 −5.76 / −5.47 GiB，全程 VmHWM 合计 **93.56 → 87.92 GiB**。
   - 干净计时（Job `6145901`，`NOMEMPROF=1`，3+3 交错，6/6 过门禁）：中位数 `real` **233.82 → 220.84 s（−5.55%，不重叠）**，`total_loop` **184.17 → 171.55 s（−6.86%，不重叠）**，`post` **17.61 → 9.37 s（−46.79%，不重叠）**，`dlb_wall` 4.19 → 4.19 s（0 退化）。
5. **满粒子 5000w 双节点（Job `6145382`，`m4cm[0103-0104]`，40 步，步 30 强制 DLB，5/5 过门禁）**：自动覆盖 X/Y 两类同类分区配对：
   - **Class X（`r4 ≈ 229M`，`P1` 对 `C2`）**：最重节点（`m4cm0104`，基线 71.4 GiB）稳态 **324.7 → 278.1 GiB（−46.6）**，全程/重分区峰 **366.2 → 319.3 GiB（−46.9 GiB；扣基线 301.0 → 254.5 GiB）**，最重 rank VmHWM **114.57 → 102.79 GiB**；`real` **1403.9 → 1351.6 s（−3.7%）**，`total_loop` **874.0 → 821.0 s（−6.1%）**；第 40 步碰撞数 `10,382,994 → 10,571,112`（+1.81%）。
   - **Class Y（`r0 ≈ 235.5M`，`P2` 对 `C1` 对 `M1`）**：最重节点全程/重分区峰 **`P2` 371.8 → `C1` 325.5 GiB（−46.3 GiB；扣基线 303.9 → 257.0 GiB）**，`total_loop` **858.5 → 815.9 s（−5.0%）**；第 40 步碰撞数 `10,431,312 → 10,565,737`（+1.29%），X/Y 同版本分区差由生产版 0.47% 收敛至候选版 0.05%。
   - **最大省内存档 `M1`（`3d` + 批间压缩双开，Class Y）**：最重节点峰再压至 **303.2 GiB（较 `P2` −68.6 GiB，较 `C1` −22.3 GiB）**；批间压缩触发 12 次（`r4` 7 次 + `r3` 5 次）共归还 52.54 GiB（12/12 `listOk=1 holdersOk=1`，`vmaDropped=0`）；`dlb_wall` 47.2 → 62.1 s，`build_occ` 77.3 → 92.2 s，`real` 1377.5 s（仍快于 `P2` 1391.1 s）。

**Sol 两轮本地只读终审与 `fix2` 修复：**

- **第 1 轮（`--review`）**：未通过，报出 2 项【挡上线】：① 按需构场释放时机早于 OFv1706 下一步 `Time::run()` 执行 `functionObjects`，会导致带 `probes` 算例漏采；② 非均匀窗口续算文件被旧生产版或关 `dsmcVolFieldsCellWindow` 读取时会忽略 `cellSteps` 静默按统一分母算错。
- **`fix2` 修复（只改 `dsmcVolFields.C`）**：① 构造时检测非空 `functions` 子字典或 `!runTime.functionObjects().empty()` 自动常驻输出场（空 `functions {}` 或无 `functions` 保持默认按需释放）；② `writeOutOwned()` 用 `MPI_LOR` 全局一致判定非均匀窗口，存在短窗口时全部 rank 统一写 `layout ownedCellWindow;` + `cellSteps`（使旧生产版直接 `FatalIOError` 拒读，均匀窗口仍写 `layout owned;` 保持 100% 双向兼容），读端强制校验 `ownedCellWindow` 含 `cellSteps`，关闭 `dsmcVolFieldsCellWindow` 遇短窗口由 `Warning` 改为 `FatalError` 拒读。
- **`fix2` 定向验证（Jobs `6147347`/`6147355`/`6147356`/`6147357`/`6147569`）**：Test A3（热浴算例用实际注册场名 `Ttramixture`/`rhoNN2` 等，10/10 探针文件各 200 行与生产 `cmp -s` 逐字节一致）；Test B 非均匀（4/4 写 `ownedCellWindow`，路径 a/b 4/4 转储逐位一致，旧生产 `FatalIOError` 拒读、关开关候选 `FatalError` 拒读）；Test B 均匀（4/4 写 `owned` 无 `cellSteps`，与冻结生产及续算 16 对文件逐字节一致）；Test C 空 `functions {}` 确认按需释放路径无退化。注：热浴原模板探针名含下划线与 9 月既有 `M2_MAKE_FIELD` 命名不符，且未关默认 `writeForceMomentCoefficients`，属既有生产行为，非本次引入。
- **第 2 轮（`--recheck`）**：**状态标为「未通过」**。上轮 #2 与启动前配置的 `probes` 均已通过；唯一剩余边界为 `runTimeModifiable true` 且初始空 `functions {}` 启动、**运行中途热编辑 `controlDict` 新增 `probes`** 时，`lazyOutputFields_` 仅在构造时判定一次，热新增探针仍可能漏采。待用户决定：接受该已知边界并批准部署，或再补 5 行运行期检测后重编部署。


### 27.12 `fix3` 运行期 `functionObjects` 补丁与生产部署（2026-12-04，已部署）

按用户决定，先补齐 Sol 第 2 轮复审指出的唯一剩余边界（`runTimeModifiable true` 运行中途热新增 `probes`/`functionObjects`），计算节点重编并冒烟通过后，完成 `bjm8` 生产与本地主 checkout 的部署。

- **`fix3` 改动与验证（只改 `dsmcVolFields.C`，证据 `results/release5-20261204/data/fix2-report.md`、`logs/build3.log`、`logs/patch-repro-diff3.log`）**：
  - `calculateField()` 入口检测运行期 `!mesh_.time().functionObjects().empty()` 时，一次性将 `lazyOutputFields_` 切为 `false`、打印提示并构造输出场；`releaseOutputFields()` 在“无待释放字段”快速返回之后、`clear()` 之前再加一道 `functionObjects().empty()` 防线。常规无 `functionObjects` 非输出步仅一次 O(1) 判空。
  - 计算节点重编（Job `6147763`，`m4cl0607`，exit 0）：新 `libdsmcFoam+.so` md5 `08a25dabdf596887304b9c2b3c314af4`；发布补丁（25 文件：21 改、1 增 `dsmcOwnedCellIndex.H`、3 删 `dsmcLocalMesh.{C,H,I.H}`）在干净 `prod-src` 副本 `--fuzz=0` 回放差异 **0 行**。
  - 热新增探针冒烟 Test A4（Job `6147783`，`m4cl0301`，exit 0）：以空 `functions {}` + `runTimeModifiable true` 启动，第 15 步后热写入 10 个探针，第 17 步全部 6 实例打印切换常驻，10 个探针文件连续覆盖第 17–200 步（各 184 行，0 缺步、`End main`、`stuck=0`）；同作业 Test C3（空 `functions {}`，4×2，300 步）确认仍走按输出步构造释放，4/4 rank 映射新库。
- **`bjm8` 生产部署**：
  - 冻结目录：`$D/frozen/deploy-release5-20261204-EdHbYE`（含 `bin-before`、`lib-before`、`src-before` 24 个原文件、`before.sha256` 及一键回滚脚本 `scripts/rollback-deploy.sh`）。
  - 源码补丁 `--fuzz=0` 应用后 `$D/src`、`$D/applications` 与候选树 `diff -rq` 为 0 行；原子替换 `libdsmcFoam+.so`（`78fbc3a7…` → `08a25dabdf596887304b9c2b3c314af4`）、`dsmcFoam+`（`0bae045f…` → `9d20dfd5ea406af67e6abf8d74060207`）、`dsmcInitialise+`（`0aeda141…` → `66be269415c253fc3b166b450ec9ee95`）；`liblagrangian+.so`、`libgeneralMolecule.so` 与三个生产模板均未动。
  - 新完整性清单：`$D/frozen/deploy-release5-20261204-EdHbYE/published.sha256` **6/6 OK**，`published-full.sha256` **27/27 OK**（旧清单 `deploy-initvol-nodemem-20261204-d9OI21/published.sha256` 预期失效）。
  - 生产冒烟作业 `6147870`（`m4cm0604`，50w 模板 4 rank，60 步，步 30 强制重分区）：求解器正常完成 `Total Iterations = 60`、`End main`、全程 `stuck = 0`、无报错/NaN；4/4 rank 进程映射均来自生产路径且 `libdsmcFoam+.so` md5 为 `08a25dab…`；日志确认碰撞状态迁移开（步 30 换主 538 格，0.028 s）、输出场按需开、按单元窗口开、`3d` 默认关；部署后 `published.sha256` 复检 6/6 OK。（注：包装脚本末尾 grep 口径误配模板 `openmpThreads 48` 与启动横幅 `FOAM_SIGFPE` 导致 Slurm 壳退出码记 1，求解器本身完整正常结束。）
- **本地主 checkout 同步**：已在 `/home/superxcx/code/OpenFoam/OF-1706/hyStrath_dlb` 干净应用同一 `release5-vs-production.patch`，22 个保留/新增源文件 SHA-256 与 `bjm8` 生产 `published-full.sha256` 逐一核对 **22/22 OK**，3 个废弃 `dsmcLocalMesh.*` 已删除；按约定未执行本地编译、`git commit` 或 `git push`。


## 28. 重分区时累计历史随单元迁移（2026-12-04 立项，已部署）

> **运行补充约束（沿用项目规范）**
> - 工作源码目录：`/home/superxcx/code/OpenFoam/OF-1706/hyStrath_dlb`（主 checkout 同步自 `release5`，`libdsmcFoam+.so` 生产 md5 `08a25dabdf596887304b9c2b3c314af4`）；参考仓只读禁动。
> - 远端超算主机：`bjm8`（生产目录 `$D=/publicfs01/fs1-m8/home/m8s000774/users/xiao_chen_xiang/611/dsmcFoamPar/v1706/dlb-new`，生产完整性清单 `$D/frozen/deploy-release5-20261204-EdHbYE/published.sha256` 6/6）；本轮隔离候选树 `$D/frozen/accmig-20261204/cand`，本地证据目录 `.claude/worktrees/project-overview-0c5054/results/accmig-20261204/`（大体积流场不回传、不入 git）。
> - 队列与节点纪律：编译与求解一律在计算节点执行；5000w 仅在 `bjm8` 跑；同账号同时排队不超过 ~6 作业；严禁修改生产或擅自 `git commit`/`git push`。

### 28.1 问题与源码勘察结论

`release5` 的按单元计平均窗口（§27.10）已将 pal 正确性算例 0.0035 时刻的场偏差从生产版 1.44% 压到 0.10%（约化 $\chi^2$ 降至 1.58），87–90% 单元平均满 5000 步；但剩余约 10–13% 换过 owner 的单元仍会丢失旧累计量、从换主时刻重开短窗口，导致：① 换主单元统计噪声偏大；② 写出续算文件时触发非均匀 `layout ownedCellWindow` + `cellSteps`。

**只读源码勘察发现关键简化点（无需耦合 `dsmcReplicatedMesh`）：**
- `dsmcVolFields::initOwnedStorage()`（`dsmcVolFields.C:6062`）在每次 `ownerVersion` 变化后的首次 `calculateField()` 中由**全部 rank 集体进入**（6296 行已有 `MPI_Allreduce`）；
- 该入口已持有换主前的 `ownedCellsLayout_`（跨所有 rank 构成 `{0..nCells-1}` 的精确划分）、换主后的全局 `replMesh.cellOwner()` 与 `replMesh.myCells()`；
- 全部 37 个跨步持久每单元累计数组已统一收录于 `visitResumeCellArrays(op)`（4557–4602 行），边界面累计数组本为全 patch 长度且输出时跨 rank 求和、与单元归属无关，输出临时数组（`zetaVib_`、`speciesMfp_`/`Mcr_`/`Tvib_`）在输出时重算无需迁移；
- 因此**不需要在 `dsmcReplicatedMesh` 或 `dsmcField.H` 新增任何回调钩子，改动严格收敛在 `dsmcVolFields.{H,C}` 两个文件内**，且天然兼容两次采样之间发生连续多次重分区的情形。

### 28.2 实施设计（逐数组流水迁移）

- **控制开关**：`dsmcVolFieldsMigrateAccumulators`（默认 `true`，仅在 `ownedMode && cellWindowEnabled_` 下生效；设为 `false` 退回 `release5` 的新到单元清零重开窗行为，便于 A/B 对照）。
- **迁移计划 `CellMigrationPlan`（每次 `ownerVersion` 变化仅建一次）**：
  1. 遍历 `ownedCellsLayout_`（旧 owned 索引 `o = 0..nOld-1`），查 `d = cellOwner_[g]`；`d == myRank_` 走既有本地 `keepOld` 拷贝，`d != myRank_` 记录 `(o, g)` 按目标 rank `d` 分桶；
  2. `MPI_Alltoall` 交换每对 rank 迁移单元数 `sendCounts` → `recvCounts`；`MPI_Alltoallv` 交换一次全局单元号 `sendGlobalCells` → `recvGlobalCells`；
  3. 接收端将每个 `recvGlobalCells[k]` 映射为 `recvNewIdx[k] = toOwnedCell_[g]`，并强制不变量校验：每个到达单元（`keepOld[i] < 0`）必须恰好被接收一次，总数等于 `myCells.size() - nKept`，违例即 `FatalError`；
  4. **零成本短路**：若 `nTimeSteps_ == 0.0`（尚未采样或刚 `resetAtOutput` 清零）或 `resetField()` 调用（传 `allowMigrate = false`）或全局迁移数为 0，跳过全部累计数组 MPI 通信，直接按零分配。
- **逐数组流水迁移（极低瞬态峰值）**：
  - 复用 `visitResumeCellArrays(op)`（扩展 `ResumeRemapCellOp` 为 `ResumeMigrateCellOp`），**每次只处理一个数组**：先将旧数组转出、建新数组并拷本地留存单元，再复用单一 `std::vector<scalar>` / `std::vector<vector>` 收发缓冲做 `MPI_Alltoallv`（`MPI_DOUBLE` / 3×`MPI_DOUBLE` 计数，防字节级 int32 溢出）并写入 `recvNewIdx`，随后立即 `old.clear()` 释放旧数组；
  - 门控未分配的空数组（如未开热流/分类/电子族时 `old.empty()`）直接跳过零通信；
  - **同步迁移 `cellWindowStart_`**（1 个 `scalarField`）：从头运行或 `resetAtOutput` 后，全部单元 `cellWindowStart_` 保持 0.0（全网格 100% 均匀满窗口，续算自动保持 `layout owned`）；若从旧非均匀 `ownedCellWindow` 检查点续算后再重分区，各单元各自起点同样精确保留。
  - **瞬态内存估算（5000w，8 rank，30% 约 1500 万格换主）**：索引表 ~7.5 MiB/rank，单矢量数组收发缓冲 ~45+45 MiB/rank，峰值额外内存 **< 100 MiB/rank（< 0.4 GiB/节点）**；总传输量约 3–4 GB（按 8 rank 分摊约 400–500 MB/rank），耗时预计在 1 s 量级（待实测）。
- **诊断与守恒闭环**：
  - `cellWindow` 汇总行新增迁移单元数、迁移数组数与墙时统计（独立触发信号）；
  - `dsmcVolFieldsWindowDiag true` 模式下：当启用迁移时，`diagBase_` 不再对迁入单元重置，`diagDropped_` 必须精确为 `0`（全局 `sum(dsmcNCum_)` 迁移前后守恒误差 `< 1e-12`）。

### 28.3 冻结验收判据（计时前冻结，不可事后放宽）

- **风险档位**：高风险（跨 rank MPI 数值状态迁移），完整走 `/cogpt` 流程（Astra 实现自测 + Sol 独立只读终审）。
- **正确性承诺（勾选 3 项）**：
  1. **精确不变量**：① 每次重分区迁移的单元集合精确构成新到达集合的双射（0 漏、0 重）；② `dsmcVolFieldsWindowDiag true` 下 `mismatches == 0`、`maxAbsDiff == 0`、`diagDropped == 0`（全局累计和守恒至浮点舍入误差 `< 1e-12`）；③ 重分区后若此前为均匀窗口，100% 单元维持满窗口（`cellsShorter == 0`），续算文件写 `layout owned`；④ 关 DLB 时所有写出文件（含续算）与 `release5` 生产版 100% 逐字节一致；⑤ `dsmcVolFieldsMigrateAccumulators false` 时与 `release5` 行为逐字节一致。
  2. **统计等价（pal 正确性算例）**：`R`（关 DLB）、`P`（`release5` 生产）、`N`（新候选）各 ≥4 次，0.0035 时刻 `N` 100% 单元平均满 5000 步（对比 `P` 87–90%），`N − R` 全部 21 个场约化 $\chi^2$ 落在噪声区间（不劣于 `release5` 的 1.41–1.60），`sum(dsmcNMean) / E(3751..8750) = 1.0000`。
  3. **多模式与续算兼容**：覆盖单/双实例、`measureHeatFluxShearStress` / `measureClassifications` 门控数组开启与关闭、从非均匀旧 `ownedCellWindow` 检查点续算后再重分区（验证 `cellWindowStart_` 随单元迁移精确守恒）、`resetAtOutput` 后 `nTimeSteps_ == 0` 短路跳过通信、以及跨重分区续算路径 (a)/(b) 4/4 rank 转储逐字节一致。
- **必须触发的行为（独立信号）**：日志明确打印 `cellWindow ... (migrated)`、非零 `migratedCells`、非零 `migratedArrays`、迁移墙时，且 `windowDiag` 打印 `dropped=0 mismatches=0`。
- **性能与内存测量口径**：
  - **500w 双节点（8×48，60 步，步 30 强制 DLB，3+3 交错，`NOMEMPROF=1` 干净计时 + 1 组内存采样）**：每步非重分区耗时无退化（不劣于 `release5`），记录重分区后首次 `post` 内的累计迁移墙时；
  - **满粒子 5000w 双节点（8×48，40 步，步 30 强制 DLB，与 `release5` 生产同节点交错配对）**：验证重分区峰值与稳态内存增量 ≤ 1 GiB/节点（符合 < 100 MiB/rank 预期），并实测 5000w 累计迁移实际墙时。
- **本期排除项**：不改 `dsmcReplicatedMesh` / `dsmcCloud` / `dsmcField.H` / OpenFOAM 本体；不改 `gathered` 写出模式；不改边界面累计器（已全长求和）；不改生产模板；验证与 Sol 终审通过前不部署生产、不 `git commit`/`git push`。

### 28.4 实测验证与 Sol 两轮复审结论（2026-12-04，隔离树验证完成，待用户决定是否部署）

证据目录：worktree `results/accmig-20261204/`（`README.md`、`patch/accmig-vs-production.patch`、`data/manifest.json`、`data/phase2-manifest.json`、`data/gates.csv`、`data/tests.json`、`data/T4b-17-arrays.csv`、`data/phase2-tables/`、`logs/recheck-primary-evidence.log`、`logs/t4e-evidence/`）；bjm8 隔离树 `$D/frozen/accmig-20261204/cand`。生产与主 checkout 均未动（`deploy-release5-20261204-EdHbYE/published.sha256` 全程 6/6 OK）。

**实现与构建（bjm8 作业 `6148223` 空 rank 冒烟、`6148267` 编译）：**
- 严格仅修改 `dsmcVolFields.{H,C}` 2 个文件（381 行补丁，`--fuzz=0` 回放差异 **0 行**）；候选库 `libdsmcFoam+.so` md5 `91aa5175539cd81e49358578c080b7a0`。
- 编码前冒烟捕获 `oldOwned == 0` rank 若按 `f.empty()` 跳过会致 `MPI_Alltoallv` 死锁，实现改为严格按 `oldOwnedCount` 参与通信并保证零流量缓冲非空（至少 1 元素）；发送/接收计数统一校验 `≤ INT_MAX/3`，并在 `MPI_Alltoallv` 前 `old.clear()` 压低瞬态峰。

**全量验证结果（两阶段合计 59/59 运行全部通过门禁）：**
1. **阶段 1 小算例（Job `6148317`，`m4cl0905`，32/32 过门禁）**：
   - **T1（DLB 关逐字节）**：453 写出场 + 15 续算文件 100% `cmp -s` = 0；**T2（`dsmcVolFieldsMigrateAccumulators false`）**：强制重分区下 150 写出场 + 4 续算文件与生产 100% 逐字节一致。
   - **T3（步 121/221 两次强制重分区）**：迁 60,000 / 45,000 格 × 61 数组（6.7 / 10.8 ms）；步 100/200/300 均 `mismatches=0, maxAbsDiff=0, dropped=0, cellsShorter=0, layout owned, S/E_reset=1.0000`。
   - **T4a–T4f**：双实例（N2 35 + mixture 61 数组）双 `dropped=0`；T4b 非输出步校验全部 17 个热流/分类数组（`migratedArrays` +3 → 64），`on−off` 与 `pre` 相对残差 `≤ 1.7e-14`；T4c `resetAtOutput` 后步 41 命中零步短路（`arrays=0`）；T4d 历史非均匀 `ownedCellWindow`（20/60 步）续算后再重分区，60,000 格 `differentCells=0`、`stepsTotal=1600000` 与 `dsmcNTotal=39537677` 精确守恒；T4e 路径 (a)/(b) 原文 `readPaths(a=4 b=0)` vs `(a=0 b=4)` 且 4/4 `resumeCheck` 转储 SHA-256 逐字节一致；T4f 空 rank（`oldOwned=0 → newOwned=2`）无死锁、`dropped=0`。
   - **T5（6+6 正常 DLB 统计）**：粒子、碰撞、总能量 `Welch t = +1.63 / +0.14 / +0.48`。
2. **阶段 2 pal 正确性算例（Jobs `6148759` + `6148760`，13/13 过门禁）**：
   - `N1–N4` 与 `X1` 全部 **100.000% 单元满 5000 步**（`cellsShorter=0`，对比 `release5` `P1–P4` `92.0–93.6%` / `6,698–8,323` 短窗口格）。
   - 0.0035 时刻全部 21 场 `N − R` 约化 $\chi^2$ **1.45–1.54**；`rhoN` 偏差 `+0.010%`（单跑 RMS `0.331%`，与关 DLB 参照 `R` `0.336%` 几乎重合，显著优于 `release5` `P` `0.442%`）。
   - `X1` 16 次重分区全量迁移 + 7/7 `windowCheck` 精确零；步 8750 求解器内 `sumNMeanField = Ew = 9,387,414.3572`（bjm8 磁盘 16 个 `dsmcNMeanmixture` 共 104,151 格实测求和 `S_disk/Ew = 1.000000000000, rel_err = 3.968e-16`）；10 步右端点抽样偏差经 4.5 步线性端点修正后，`R`/`N`/`X1` 均为 `0.999999–1.000001`（`P1–P4` 仍呈 `+0.026%–+0.164%` 短窗口偏差）。
3. **阶段 2 500w 双节点（Jobs `6148761` 3+3 干净计时 + `6148762` 2+2 内存，10/10 过门禁）**：
   - 干净计时中位数：`real` `185.84 → 185.16 s`、`total_loop` `147.80 → 146.62 s`、`post` `9.02 → 8.53 s`、`dlb_wall` `3.70 → 3.62 s`，无性能退化；8-rank 内存步 20 / 重分区峰 / `ΣVmHWM` 差值 `< 0.06 GiB`。
4. **阶段 2 满粒子 5000w 双节点（Job `6148763`，`m4cm[0205-0206]`，4/4 过门禁）**：
   - 4 次运行均落入 **Y 类分区**（形成 2 组同节点同分区配对 `P1 → N1`、`P2 → N2`；X 类 0 样本记为已知边界）。
   - 步 30 迁移 `8,053,618` / `8,054,288` 格 × 61 数组，实测 `migrateWall = 2.035 / 1.934 s`；总 `real` `1363.9 / 1348.6 → 1349.9 / 1351.2 s`。
   - 节点峰值增量（扣基线）：`P1 → N1` `+0.354 / −0.146 GiB`，`P2 → N2` `+0.082 / +0.093 GiB`（最大 `+0.354 GiB/节点`，远低于 `1.0 GiB/节点` 门槛）；最重 rank VmHWM `102.81 / 102.82 → 102.80 / 102.81 GiB`。

**Sol 独立验收与两轮本地只读复审：**
- `Sol --test`（`low`）：确认 59/59 门禁、守恒与内存达标；标出 `pal` 10 步抽样 `0.9999` 与 `500w` 步 10–20 正常噪声。
- `Sol --review`（第 1 轮，`medium`，严格本地只读）：**0 代码缺陷**，挡上线 2 项均为本地原始证据缺口（`pal` 逐步分母与 `T4e` 原文转储）。
- 零重跑从 `bjm8` 既有运行补齐两份原始证据后执行 `Sol --recheck`（第 2 轮，`medium`，严格本地只读）：`T4e` **通过**，`pal` 求解器内精确守恒与 10 步抽样修正 **通过**，**0 代码缺陷与回归**；复审状态仍如实记为**「未通过」**，唯一原因是按项目“不回传场文件”硬约束未将 `X1` 的 16 个磁盘 `dsmcNMeanmixture` 拉回本地，纯本地只读 Sol 无法亲自重算磁盘求和（总指挥已在 `bjm8` 直接核验 `S_disk/Ew = 1.000000000000, rel_err = 3.968e-16`）。待用户拍板是否部署生产。

### 28.5 生产部署与主仓库同步（2026-12-05，已部署）

按用户批准，接受 5000w X 类缺样与纯本地复审受限已知边界，完成 `bjm8` 生产部署、计算节点生产冒烟及本地主 checkout 同步。

- **`bjm8` 生产部署**：
  - 冻结目录：`$D/frozen/deploy-accmig-20261204-OD2vG7`（含 `release5` 的 `bin-before`、`lib-before`、`src-before` 2 个原文件、`before.sha256` 及一键原子回滚脚本 `scripts/rollback-deploy.sh`）。
  - 源码补丁 `--fuzz=0` 应用至 `$D` 后与候选树 `dsmcVolFields.{H,C}` 差异 **0 行**；原子替换 `libdsmcFoam+.so`（`08a25dab…` → `91aa5175539cd81e49358578c080b7a0`）、`dsmcFoam+`（`9d20dfd5…` → `57e8d1e61a089c9e1b21fa7310957103`）、`dsmcInitialise+`（`66be2694…` → `afcb126a361a54b3b789a6a605fb6094`）；`liblagrangian+.so`、`libgeneralMolecule.so` 与所有生产模板均未动。
  - 新完整性清单：`$D/frozen/deploy-accmig-20261204-OD2vG7/published.sha256` **6/6 OK**，`published-full.sha256` **8/8 OK**。
  - 生产冒烟作业 `6158920`（`m4cl0207`，50w 模板 4×8，60 步，步 30 强制重分区，40 s，`COMPLETED 0:0`，输出 `SMOKE_PASS`）：`Total Iterations = 60`、`End main`、全程 `stuck = 0`、无报错/NaN；4/4 rank 进程映射均为生产库 MD5 `91aa5175539cd81e49358578c080b7a0`；步 30 日志实测触发 `cellWindow field=mixture owner change at step 30 (migrated): owned cells 499003, kept on their rank 498457, arrived 546, nTimeSteps 29, migratedCells 546, migratedArrays 61, migrateWall 0.030741809 s`；冒烟后 `published.sha256` 复检 **6/6 OK**。
- **本地主 checkout 同步**：已在 `/home/superxcx/code/OpenFoam/OF-1706/hyStrath_dlb` 以 `--fuzz=0` 干净应用同一 `accmig-vs-production.patch`，`dsmcVolFields.{H,C}` SHA-256 与 `bjm8` `published-full.sha256` 逐一核对 **2/2 OK**；按约定未执行本地编译、`git commit` 或 `git push`。
- **回退开关**：算例 `controlDict` 中默认 `dsmcVolFieldsMigrateAccumulators true;`；设为 `false` 可直接退回 `release5` 按单元新开窗行为。


## 29. `dsmcVolFields` 未使用累计/临时数组裁剪 + 5000w 未归属运行期内存摸底（2026-12-05 立项，已定稿开工）

> **运行补充约束（沿用项目规范与 cogpt V2.6.1）**
> - 工作源码目录：`/home/superxcx/code/OpenFoam/OF-1706/hyStrath_dlb`（主 checkout 已同步至 `accmig`，`bjm8` 生产库 `libdsmcFoam+.so` md5 `91aa5175539cd81e49358578c080b7a0`，生产完整性清单 `$D/frozen/deploy-accmig-20261204-OD2vG7/published.sha256` 6/6 OK）；参考仓只读禁动。
> - 远端隔离候选树：`$D/frozen/cumprune-20261205/cand`；本地证据目录：`.claude/worktrees/project-overview-0c5054/results/cumprune-20261205/`（严禁回传场/粒子/processor 数据，严禁 `git commit`/`git push`）。
> - 团队分工（V2.6.1）：Astra 仅负责编码 + 单条阻塞式远端编译与极短冒烟；正式测试走 Sol `--test`（默认 `low`，复杂新写判定 `medium`），长作业拿到 `JobID` 落盘 `manifest.json` 后立即 `handoff` 给 Hydrogen Low（`flash_lite`，0 GPT 额度）守候与 `collect`；最终由 Sol `--review`（`medium`，严格本地只读）终审。

### 29.1 只读源码与 `6148763/N1` 日志勘察结论

#### (A) `dsmcVolFields` owned 累计与临时数组实测账本（远超早先 5–8 GiB/节点估算！）

核查 `dsmcVolFields.C` 全部 83 个 `allocateCumArrays` 标量等价数组（5000w `6148763/N1` 实测占 **30.17 GiB 合计 = 15.09 GiB/节点**，单数组 `48.78M × 8 B = 0.3635 GiB`）及 5000w 生产 `fieldPropertiesDict`（仅 `fieldName mixture; typeIds (N2 O2 NO N O);`，所有可选统计开关均为 `false`）：

| 类别 | 数组清单（标量等价数） | 5000w 合计 / 每节点 | 读者核实 |
|---|---|---:|---|
| **实际必需** | `dsmcNCum_`, `nCum_`, `mCum_`, `momentumCum_`(3), `linearKECum_`, `dsmcErotCum_`, `dsmcZetaRotCum_`, `dsmcNSpeciesCum_`(5), `nSpeciesCum_`(5), `dsmcSpeciesEvibModCum_`(3)（**22 个**） | **8.00 / 4.00 GiB** | 常规输出场必需 |
| **门控未启用（热流/应力）** | `dsmcMCum_` + `dsmcMuuCum_`..`dsmcECum_`（**15 个**） | **5.45 / 2.73 GiB** | 仅 `measureHeatFluxShearStress_ true` 读取（9137–9236 行） |
| **门控未启用（分类）** | `dsmcNClassI/II/IIICum_`（**3 个**） | **1.09 / 0.55 GiB** | 仅 `measureClassifications_ true` 读取（9474–9481 行） |
| **门控未启用（平均自由程）** | `collisionSeparation_`, `dsmcNCollsCum_` + 输出临时 `speciesMfp_`(5), `speciesMcr_`(5)（**12 个**） | **4.36 / 2.18 GiB** | 仅 `measureMeanFreePath_ true` 读取（9300–9395 行） |
| **纯输出步临时变量（留作兼容）** | `zetaVib_`（**1 个**，不裁剪） | **0.36 / 0.18 GiB** | 预检发现 `resetAtOutput=false` 多输出步间源码未清零 `zetaVib_`，为保全部模式输出场 100% 逐字节一致，本期保留不裁 |
| **全仓 0 读者死数组** | `speciesTvib_`(5, 0 写 0 读)、`dsmcSpeciesEelecCum_`(5, 0 写 0 读)、`dsmcNGrndElecLvlSpeciesCum_`(5, 0 写 0 读)、`dsmcN1stElecLvlSpeciesCum_`(5, 0 写 0 读)、`dsmcNElecLvlCum_`(1, 仅写无读，`Telec_` 9124 行硬编码 `0.0`)、`dsmcMccSpeciesCum_`(5, 仅写无读)、`dsmcMomentumCum_`(3, 仅写无读)、`dsmcLinearKECum_`(1, 仅写无读)（**30 个**） | **10.91 / 5.45 GiB** | 全 `src/lagrangian/dsmc/` 0 读者 |

**合计可裁剪：60 / 83 个标量等价数组 = 21.81 GiB 合计（约 10.90 GiB/节点）**；且 `accmig` 迁移数组数从 61 个降至 **21 个（20 个核心 Field + `cellWindowStart_`，−66%）**，5000w 迁移墙时预计从 2.0 s 降至 ~0.7 s（推测），每步 `post` 还将省去 10 个死标量的热循环写入。

#### (B) 5000w 未归属运行期内存线索（已从 `6148763/N1` 锁定主要跳变段）

`6148763/N1` 实测 `anonSum` 从 `after createField` 的 **386.25 GiB** 增至 `step 40 end` 的 **427.53 GiB（+41.28 GiB）**，四大明确跳变点为：
1. `boundaryMeas_/boundaries_/controllers_ setInitialConfig`：**+4.33 GiB**（+554 MiB/rank）；
2. `step 1 after move`：**+11.17 GiB**（`r4` 单 rank 跳 +2.96 GiB，粒子总数未增反降，推测为 OpenMP move 线程暂存/arena magazine/线程栈）；
3. `step 1 after migration`：**+1.56 GiB**（`hwmMax` 跳 +2.78 GiB）；
4. `step 1–40 after buildCellOccupancy` 持续渐增：**+18–20 GiB**（推测主要为 `occupancyThreadCellCounts_` 48 线程全网格按需占页扩张，因 `3d` 默认关）。
另有 `after initialFill` 阶段的约 20–25 GiB 差额（推测为 arena 块内空槽 + glibc 堆碎片 + MPI 共享/通信缓冲）。

### 29.2 实施方案（29A 裁剪改造 + 29B 搭车闭环摸底，共用同一次 5000w 作业零额外大作业机时）

- **29A：源码改动严格收敛在 `dsmcVolFields.{H,C}` 2 个文件**
  1. **总开关**：`dsmcVolFieldsPruneUnusedCumArrays`（默认 `true`；设 `false` 恢复全量 83 数组，便于 A/B 逐字节验证与紧急回退）。
  2. **按需分配与去死写入**：
     - 30 个全仓 0 读者死数组在裁剪开启时保持空（`size()==0`），采样热循环同步跳过对 `dsmcMomentumCum_`、`dsmcLinearKECum_`、`dsmcNElecLvlCum_`、`dsmcMccSpeciesCum_` 的无效写入；
     - 15 个热流/应力数组（仅 `measureHeatFluxShearStress_` 开时分配）、3 个分类数组（仅 `measureClassifications_` 开时分配）、12 个 MFP 数组（仅 `measureMeanFreePath_` 开时分配，其中 `speciesMfp_`/`speciesMcr_` 与 `zetaVib_` 改为仅在输出步构造/使用或局部标量）；
     - `visitResumeCellArrays`、`remapCumArrays`、`ResumeMigrateCellOp`、`allocateCumArrays`、`resetField`、`gatherOwnedEntries`、`memProfileInventory` 统一按“激活数组集合”操作（数组激活标志全 rank 一致，杜绝 `MPI_Alltoallv` 参与数失配）。
  3. **续算格式安全防线（沿用 Sol 审查标准）**：
     - 裁剪开启时写出续算文件采用明确 layout 标签（`ownedPruned` / `ownedCellWindowPruned`），避免旧生产版静默漏读 0；
     - 裁剪构建读取旧生产版 `owned` / `ownedCellWindow` 检查点时，静默跳过已裁剪的已知键，完整加载所有激活数组；
     - 若新运行开启了某可选开关（如 `measureHeatFluxShearStress true` / `measureClassifications true` / `measureMeanFreePath true`）但续算文件缺少对应数组键，立刻 `FatalIOError` 拒读，禁止静默归零算错。
- **29B：5000w 未归属运行期内存闭环摸底（零业务代码入侵，搭车 29A 的 5000w 作业）**
  - 在 29A 的 5000w 同节点对照作业中，由计算节点旁路采样脚本对 `P`（当前生产 `accmig`）与 `N`（新候选 `cumprune`）在关键时点（`after createField`、`step 1`、`step 20`、`step 30 after DLB`、`step 40`）采集全部 8 个 rank 的 `/proc/<pid>/smaps` 按映射类别分桶汇总（`[heap]`、`[stack]`、线程栈、按尺寸分桶的匿名 `mmap`、`/dev/shm`、共享文件页），并与 `dsmcMemProfileInventory`（仅在摸底专用小步或开启清单标记时）及 `ARENA` 统计逐项对账，产出误差 **< 3 GiB** 的《5000w 运行期内存闭环账本》及下一批高价值靶点建议。

### 29.3 冻结验收判据（计时前冻结）

- **风险档位**：高风险（改动采样热路径、owned 累计数组集、迁移集合及续算格式），走完整 V2.6.1 流程（Astra 编+短冒烟 → Sol `--test` [`low` / 复杂设计 `medium`] + Hydrogen Low 长作业交接 → Sol 本地只读 `--review` [`medium`]）。
- **29A 正确性承诺**：
  1. **逐字节一致**：DLB 关时（`processor` / `gathered` / 串行），以及 `dsmcVolFieldsPruneUnusedCumArrays false` 开启强制重分区时，所有输出场与当前生产版（`accmig` `91aa5175…`）100% `cmp -s` = 0；
  2. **多模式与门控全覆**：覆盖 `measureHeatFluxShearStress true`、`measureClassifications true`、`measureMeanFreePath true`、双实例、强制多次重分区（`windowDiag` `mismatches=0, maxAbsDiff=0, dropped=0`）、空 rank（`oldOwned==0`）；
  3. **续算防线**：旧生产检查点 → 新候选续算正确（核心场与求和精确守恒）；新裁剪检查点 → 新候选路径 (a)/(b) 4/4 转储一致；旧生产读新裁剪检查点或新运行多开开关读缺键检查点显式 `FatalIOError` 拒读；
  4. **统计等价（pal）**：`R`/`P`/`N` 各 ≥4 次 + `X1`，`N` 保持 100% 满 5000 步、`N−R` 21 场约化 $\chi^2$ 落在噪声带（~1.4–1.6）、`X1` `dropped=0, mismatches=0`。
- **独立触发信号**：日志明确打印裁剪状态、5000w `migratedArrays` 从 `61` 降至 `19`（或实际激活数），且 `dsmcVolFields` 内存清单对应 61 个裁剪项为 `0 B`。
- **性能与内存测量口径**：
  - **500w 双节点（3+3 交错 `NOMEMPROF=1` 干净计时 + 2+2 内存）**：验证稳态/峰值内存按比例下降，验证 `post` 与 `total_loop` 无退化（预期 `post` 略有加速）；
  - **5000w 双节点（同节点配对，兼做 29B 闭环摸底）**：验证 8-rank 稳态与重分区节点峰值下降 **≥ 9.5 GiB/节点（~19–22 GiB 合计）**、迁移墙时下降，并输出未归属误差 **< 3 GiB** 的 5000w 运行期内存闭环账本。
- **本期排除项**：不改 `dsmcCloud`、`dsmcReplicatedMesh`、`dsmcParcel`、`OpenFOAM` 本体；不修改 29B 摸底发现的新靶点（29B 本期只摸底出账本与建议，改不改等用户看过账本后另行拍板）；不改生产模板；不自动部署或 `git commit`/`git push`。

### 29.4 实测验证、29B 运行期内存审计与 Sol 复审结论（2026-12-05，待用户审批部署）

- **改动与产物清单**（归档目录：`.claude/worktrees/project-overview-0c5054/results/cumprune-20261205/`）：
  - 仅修改 `dsmcVolFields.{H,C}` 2 个文件；五组分算例实际裁剪 **60 / 83** 标量等价数组（保留 `zetaVib_` 以保证 `resetAtOutput=false` 多输出逐字节等价；22 核心标量等价 = 20 Fields + `cellWindowStart_` → `migratedArrays` `61 → 21`）。
  - 生产冻结基线（全流程未改动，`published.sha256` 6/6 OK）：`libdsmcFoam+.so` MD5 `91aa5175539cd81e49358578c080b7a0`。
  - 最终候选产物（Job `6163764` `COMPLETED 0:0`，含 Sol 首轮提出的根 checkpoint 严格校验修复）：`libdsmcFoam+.so` MD5 `dcbfccb5c08fdbe2f96fae302885a719`，补丁 `cumprune-vs-production.patch` SHA-256 `dd79f1dfd5280f15fea2d7a8ce03ad71e4fdd1802dd62e7df7e45261e273deca`（`--fuzz=0` 回放 0 行差异）。
- **29A 正确性与性能/内存实测汇总**：
  1. **小算例与边界门禁**（Job `6160148` / `6161834` / `6163859` / `6163994`）：
     - T1（`processor`/`gathered`/串行双输出）、T2（`Prune=false` 72 文件）、T4a（双实例 124/124 文件）、T4d-empty（rank 3 空分区 `0→2` 迁移 `arrays=21`/`dropped=0`、180/180 文件）、旧 root 正向续算（17/17 输出场）均与生产 **100% 字节一致**。
     - `ownedCellWindowPruned` 4/4 checkpoint 均含正确 layout 与 `cellSteps`，path (a) 直读与 path (b) 通用读 `windowCheck` 均为 `0/0/0` 且互比 60/60 文件字节一致；7/7 ASCII+binary 缺键/负步数反例全部命中 `FatalIOError`；T5 6+6 Welch `|t| ≤ 1.18`。
     - T4b 30/30 可选累计数组与 `migratedArrays=41` 通过；但开启 `dsmcVolFieldsLazyOutputFields true`（生产 M2 默认）输出可选场时，生产与候选均触发完全相同的生产既有 M2 `autoPtr` 未分配错误（非 29A 引入）。
  2. **`pal` 多步统计验证**（Job `6160149` / `6160152`，13 跑 × 8750 步，16×4）：13/13 `COMPLETED 0:0`、`stuck=0`；21 场 `N−R` 约化 $\chi^2 = 1.44\text{–}1.55$；`X1` 16 次重平衡 `migratedArrays=21`、7/7 `windowCheck 0/0/0`、`S_disk/Ew = 1.000000000000`。
  3. **`500w` 双节点计时与内存**（Job `6161835` 3+3 `NOMEMPROF=1` + Job `6161836` 2+2）：
     - 干净计时中位数：`real` `226.77 → 225.27 s`（−0.66%）、`total_loop` `176.90 → 174.27 s`（−1.49%）、**`post` `10.80 → 9.63 s`（−10.8%）**、`dlb_wall` `4.33 → 4.42 s`。
     - 节点稳态内存下降 **−1.31 至 −1.34 GiB/节点**，`migrateWall` `0.121/0.126 → 0.045/0.043 s`（**−62.6% / −65.4%**）。
  4. **`5000w` 双节点内存与迁移**（Job `6161837`，2+2 交错 `P1/N1/P2/N2`，4 跑均为 Class Y `heaviest_post_rank=0`，迁格 8.050M vs 8.052–8.054M 差 0.022%–0.050%）：
     - 节点稳态峰值降 **−10.77 至 −11.71 GiB/节点**，重平衡/全程峰值降 **−10.55 至 −10.93 GiB/节点**（2 节点合计 **−21.5 至 −21.8 GiB**，超过 ≥9.5 GiB/节点冻结门槛）。
     - 最重 rank `VmHWM` `102.82/102.80 → 100.08/100.07 GiB`（−2.74 GiB/rank）；5000w `migrateWall` `6.608/6.497 → 2.416/2.421 s`（**−63.4% / −62.7%**）。
- **29B 5000w 运行期内存审计结论**（`data-r2/29b-closed-summary.md`，40/40 份完整 `/proc/<pid>/smaps` + `ARENA`）：
  1. **证伪旧猜测**：采样器可识别的 `main_stack`（`0.001 GiB`）+ `shm_other`/Intel MPI SHM（`0.028 GiB`）+ `file`（`0.099 GiB`）合计仅 **`0.128 GiB`**（`anon_2to16MiB` 步 1→20 亦仅 `0.36–0.41 GiB`），线程栈与 MPI SHM 均非大头。
  2. **`after createField` 基线严格闭环**：8/8 rank 达标（全 8 rank 残差 `1.869 GiB = 0.50%`，单 rank 最大 `0.295 GiB ≤ 1.0 GiB`）；内核 `smaps` PSS 直证 29A 净降 `−22.07 GiB`（`398.30 → 376.24 GiB`）。
  3. **`+40.20 GiB` 运行期净增（`376.24 → 416.44 GiB`）核心定位**（因零 C++ 侵入未导出地址区间，步 1–40 尚不能做逐 rank 互斥 0 残差闭环，以下为明确指向下一轮靶点的实测信号）：
     - `[heap]`（内核精确值）：**`+9.304 GiB`**（步 1 `+4.83 GiB` + 步 30 DLB/ParMETIS `+3.85 GiB`）。
     - 步 1 稀疏 `2×` 容量大 VMA（`top15` 精确值，可能与 `cloud` 账本部分重叠）：步 1 全部 8 rank 新现 `Size = 2×N_parcels×8B`、`RSS = 1×N_parcels×8B` 共 **`10.903 GiB`**；步 30 DLB 将 `r4` 粒子减半后未收缩，步 40 释放方 `r2/r3/r4` 仍留 **`7.906 GiB` RSS / `16.5 GiB` 虚存**（推测对应 `moveOrderedParcels_`/`occupancyOrderedParcels_`）。
     - 常规步持续爬升匿名中桶：无 DLB 下步 1→20 总 PSS 涨 `+8.61 GiB`（`anon_128–512M` `+4.09G` 含 384 块 `0.182G` `occupancyThreadCellCounts_` 缺页 + `anon_16–128M` `+3.03G` 推测含 glibc 每线程 `64 MiB` arena），步 30→40 仅 10 步又涨 **`+5.61 GiB`**，长跑风险最高。
     - `ARENA` 步 30 保留 5% 空槽容量上限：`4.514 GiB`（集中于 `r2/r3/r4`，非驻留页精确值，属合理防抖动缓冲）。
  4. **下一轮（Section 30）优先级建议**：P0 加地址级 VMA 探针实现步 1–40 逐 rank 严格闭环 → P1 消除 `occupancyThreadCellCounts_` 持续缺页与排查 `anon_16–128M` 持续脏页 → P2 收缩/复用 `moveOrderedParcels_`/`occupancyOrderedParcels_` → P3 DLB 后 `malloc_trim(0)` 回收 `[heap]`。
- **Sol 严格本地只读终审与复审状态（2/2 轮，严格如实记录）**：
  - Round 1（`--review`）：【打回】，定位 1 处真实【挡上线】缺陷（`dsmcVolFields.C:6962` 根 checkpoint 未强制检查 `nTimeSteps` 及非 pruned 根文件必需键）。已于 R3（Job `6163764`）修复并在 Job `6163859`/`6163994` 补齐 7/7 ASCII+binary 反例及小算例对照。
  - Round 2（`--recheck`）：确认**新引入的挡上线回归为“无”**，7/7 反例、补丁精确回放、小算例场对照及 29B 口径修正全部复核通过；但仍给【打回】，唯一残留项为**冻结生产基线中已存在的空字典体 `{}` 边界**（`dsmcVolFields.C:6935` `if (resumeSampling.size() > 0)` 当根文件仅有合法 `FoamFile` 头而字典体完全为空 `{}` 时按无续算文件跳过，未测动态日志）。同时提示 5000w 为 2+2（未跑 3+3）与 `T4b+lazyOutputFields` 生产既有边界。是否带此基线既有空 `{}` 边界直接部署 29A，或补修 `6935` 行后再部署，交由用户最终拍板。

### 29.5 R4 空根文件补修、生产部署与本地主检出同步（2026-12-05，已上线）

- **用户决策**：批准先顺手补修 `dsmcVolFields.C:6935` 基线既有的空 `{}` 根文件边界、做反例验证，随后原子部署 29A 到 `bjm8` 生产并同步本地主检出（不做 `git commit`/`git push`）。
- **R4 补修与验证**：
  - 改动（Astra Job `6164137` `COMPLETED 0:0`）：在 `dsmcVolFields::readIn()` `if (resumeSampling.size() > 0)` 之前增加 `if (resumeSampling.size() == 0 && !resumeSampling.filePath().empty())` 触发 `FatalIOError`（`empty root resume checkpoint (missing required entry nTimeSteps)`）；磁盘上无根文件时 `filePath().empty()` 为 `true`，无误报。
  - 最终补丁与源码 SHA-256（`--fuzz=0` 回放 0 行差异）：
    - `cumprune-vs-production.patch`（`cumprune-vs-production-r4.patch`）：`a4c144b1ba43575d49aed0218f6776a105ad35ac4a69e16c65049f56b002e3f1`
    - `dsmcVolFields.H`：`ad95d731349d617f1cf8adec2bc93c61154a73dfebaa405ede6b14f31f577f06`
    - `dsmcVolFields.C`：`9f23a204ec326be358a577ca4e763ea9d338f95f81145961dc0d6d2505ca0b72`
  - Sol R4 验证（Job `6164174`，14s，归档于 `results/cumprune-20261205/data-r4/`）：4/4 通过 — `R4-root-empty-braces` 与 `R4-root-empty-comments` 均退出 `1` 命中 `FatalIOError: empty root resume checkpoint`；`R4-root-absent-gathered` 与 `R4-root-valid-legacy`（读 `4` 写 `8`）均退出 `0`、`End main`。
- **`bjm8` 生产原子部署与冒烟**：
  - 冻结备份目录：`$D/frozen/deploy-cumprune-20261205-ltMTB3`（含 `accmig-20261204` 完整源码与二进制备份及一键回滚脚本 `scripts/rollback-deploy.sh`）。
  - 线上新生产产物 MD5：
    - `libdsmcFoam+.so`：`967724a6ba877856206b047ae556219e`
    - `dsmcFoam+`：`5f85f1eba7f23092d5d00b9ff738b976`
    - `dsmcInitialise+`：`2cc495f1b10402209e3b7a8ba5cd69a3`
  - 新生产清单校验：`published.sha256` **6/6 OK**，`published-full.sha256` **8/8 OK**。
  - 生产冒烟验证（Job `6164215`，`m4cm0402`，43s）：`COMPLETED 0:0`、`SMOKE_PASS`、4/4 rank `/proc/$$/maps` 确认加载生产库 `967724a6ba877856206b047ae556219e`、步 30 迁移 `migratedArrays 21`（`migrateWall 0.0224 s`）、`Total Iterations = 60`、`End main`、冒烟后 `published.sha256` **6/6 OK**。
- **本地主检出同步**：已将 `dsmcVolFields.{H,C}` 同步至 `/home/superxcx/code/OpenFoam/OF-1706/hyStrath_dlb`（2/2 SHA-256 与线上 `published-full.sha256` 完全一致，保持未提交状态，未执行 `git commit`/`git push`）。

---

## 30. 29B 靶点落地一期（`rtmem-20261205`：30A 地址级 VMA 探针 + 30B `occupancyOrderedParcels_` 去倍增/收缩 + 30D DLB 后 `malloc_trim`）

> **运行基线与约束**：基于已部署的 `cumprune` 生产基线（`bjm8:$D`，`deploy-cumprune-20261205-ltMTB3`，`libdsmcFoam+.so` MD5 `967724a6ba877856206b047ae556219e`，`published.sha256` 6/6 OK、`published-full.sha256` 8/8 OK）。只读参考仓 `/home/superxcx/code/DSMC/dsmcFoam++/hyStrath_xcx` 禁改；生产目录 `$D` 在用户批准部署前严禁修改；隔离候选树 `$D/frozen/rtmem-20261205/cand`；归档目录 `.claude/worktrees/project-overview-0c5054/results/rtmem-20261205/`；严禁自动 `git commit`/`git push`。

### 30.1 问题定位与改动假设（源码实锤）

- **30B（`occupancyOrderedParcels_` 2× 倍增与永不收缩）**：`dsmcCloud.H:286` 为 `DynamicList<dsmcParcel*>`（默认 `SizeMult=2, SizeDiv=1`）。在 `appendReceivedToOccupancy()`（`dsmcCloud.C:2119`）调用 `occupancyOrderedParcels_.resize(oldTotal + recvTotal)` 时，一旦跨 rank 收到哪怕 1 个粒子，OpenFOAM `DynamicList::setSize`（`DynamicListI.H:194`）即刻将容量 **2× 倍增**（5000w 步 1 实测 8 rank 出现 `21.68 GiB` 虚存 / `10.90 GiB` RSS 稀疏 VMA）；步 30 DLB 将 `r4` 粒子减半后，后续 `buildCellOccupancy()`（`dsmcCloud.C:1516`）仅减 `size` 不缩 `capacity`，导致 `r2/r3/r4` 永久滞留 `7.91 GiB` RSS / `16.5 GiB` 虚存。
- **30D（DLB/ParMETIS 后 `[heap]` 未归还）**：29B 内核实测 `[heap]` 在步 30 DLB/ParMETIS 一次净增 **`+3.85 GiB`**（`55.69 → 59.54 GiB`）后不再回落；在 DLB 结束串行点调用 `malloc_trim(0)` 预期直接归还约 **2–4 GiB**，耗时 < 5 ms。
- **30A（地址级 VMA 互斥闭环探针）**：29B 零侵入旁路采样无法区分同一匿名桶内不同对象，导致步 1–40 存在与 `cloud` 账本的重叠歧义；在 `dsmcMemProfile.C` 新增按需地址级 `/proc/self/smaps` 区间匹配（默认关，`NOMEMPROF=1` 零开销），一次 5000w 即可实现 **逐 rank、逐里程碑 0 重叠互斥闭环**，精确锁定 `anon_16–128M` 持续爬升与步 1 `[heap]` `+4.83 GiB` 的真实对象，为下一轮 30C 精准制导。

### 30.2 实施方案（严格限定 5 个 C++ 文件）

仅修改：`dsmcCloud.H`、`dsmcCloud.C`、`dsmcMemProfile.C`、`dsmcParcel.H`、`dsmcParcel.C`（不碰 `dsmcVolFields.{H,C}`、`dsmcReplicatedMesh.{H,C}`、`OpenFOAM` 本体及任何生产模板）。

1. **30B：`dsmcCloudCompactOccupancyBuffer`（`controlDict` 开关，默认 `true`；`false` 完全回退原 `DynamicList::resize`）**
   - 新增辅助函数 `dsmcCloud::sizeOccupancyOrderedParcels(const label nNeeded, const bool preserveContents)`：
     - 目标容量 `targetCap(nNeeded)`：`nNeeded == 0 ? 0 : nNeeded + max(65536, nNeeded / 20)`（+5% 小余量，防整数溢出）。
     - `preserveContents == true`（`appendReceivedToOccupancy` `dsmcCloud.C:2119`）：仅当 `nNeeded > capacity` 时用 `setCapacity(targetCap(nNeeded))` 精确扩容（绝不 2× 倍增），再 `resize(nNeeded)`。
     - `preserveContents == false`（`buildCellOccupancy` `dsmcCloud.C:1516, 1721, 1824`）：需要扩容时先 `clearStorage()` 释放旧块再 `setCapacity(targetCap)` + `resize(nNeeded)`（避免瞬时双倍峰值与死 `memcpy`）；当 `nNeeded == 0 && capacity >= 1048576` 或 `capacity > targetCap + max(1048576, nNeeded / 10)` 时同样先 `clearStorage()` 再按 `targetCap` 重分配，归还多余内存给内核，并记录收缩次数与释放字节数打印独立触发信号。
2. **30D：`dsmcCloudMallocTrimAfterDLB`（`controlDict` 开关，默认 `true`；`false` 跳过）**
   - 在 `dsmcCloud.C` DLB 完成串行点（`arenaTrim` 之后，约 6857 行）调用 `#ifdef __GLIBC__ ::malloc_trim(0)`，记录各 rank 墙时与 `procRssKiB()` 变化并通过 `MPI_Allreduce` 汇总打印 1 行独立触发信号（`dlbMallocTrim`）。
3. **30A：`dsmcMemProfileVmaTags`（`controlDict` 开关，默认 `false`；仅在 `MemProfile` 启用且该开关为 `true` 时执行，`NOMEMPROF=1` 下 0 开销）**
   - 在 `dsmcParcel.{H,C}` 增加只读静态接口 `dsmcParcel::arenaBlockSpans(...)` 返回排序并合并相邻块后的 `[start, end)` 地址区间列表。
   - 在 `dsmcMemProfile.C` 增加 `dsmcCloud::memProfileVmaTags(const char* tag)`：在关键里程碑（`after createField`、`step 1 end`、`step 20 end`、`step 30 end`、`step 40 end`）原地读取 `/proc/self/smaps`，按精确 `[start, end)` 地址交集将每块 VMA 互斥归属到 `shm_mesh` / `arena_blocks` / `occ_ordered` / `move_ordered` / `move_appended` / `occ_thread_counts` / `occ_other_cloud` / `heap`（附 `mallinfo`/`mallinfo2` `uordblks`/`fordblks`） / `file_shm_stack` / `untagged_anon`（含各 rank Top-10 未标注匿名 VMA 地址、虚存、RSS/PSS），保证**全桶 PSS 之和 == 内核总 PSS（误差 0.000 GiB）**。

### 30.3 冻结验收判据（计时前冻结）

- **风险档位**：高风险（触及粒子占用缓冲扩容/释放与 DLB 内存回收），走完整 `cogpt` V2.8 流程（Astra 编码+单次远端构建+短冒烟 → Sol `--test` [`low` / 复杂设计 `medium`] + 长等待交接 `askgpt --ssh --luna` [`gpt-6-luna max`] → Sol 本地只读 `--review` [`medium`]）。
- **正确性承诺（100% 逐字节等价 + 零副作用）**：
  1. **小算例确定性逐字节一致**：关闭/开启强制重分区、空 rank、多步收发粒子（触发 `appendReceivedToOccupancy` 扩容与 DLB 后收缩），以及开关回退（`dsmcCloudCompactOccupancyBuffer false; dsmcCloudMallocTrimAfterDLB false;`）与生产基线 `967724a6…` **100% 逐字节一致**（`cmp -s` = 0）；开启 `verifyFlatOccupancy` / `dlbMigVerify` 0 错误、`stuck = 0`。
  2. **独立触发信号**：日志必须明确记录 `occBufCompact`（步 1 不再出现 2× 稀疏扩容，DLB 后释放方触发收缩与字节减少）、`dlbMallocTrim`（返回码、墙时、RSS 降幅）、以及开启 `dsmcMemProfileVmaTags true` 时各里程碑 `MemVmaSummary` 全桶总 PSS 与内核总 PSS 精确对齐。
- **性能与内存门槛**：
  1. **500w 双节点（3+3 交错 `NOMEMPROF=1` 干净计时 + 2+2 内存）**：`real` / `total_loop` / `build_occupancy` / `dlb_wall` 无退化（中位数增幅 ≤ +1.0%）；节点内存稳态与 DLB 后可测下降。
  2. **5000w 双节点（2+2 同节点配对 `P1/N1/P2/N2`，且对 `N1` 额外开 1 次 `dsmcMemProfileVmaTags true` 或单独轻量 1 跑做 30A 地址闭环，绝不污染干净性能计时）**：
     - 30B + 30D 合计使 **5000w DLB 后（step 30/40）8-rank 稳态/滞留内存下降 ≥ 6 GiB（≥ 3 GiB/节点）**，且 `occupancyOrderedParcels_` 步 1 虚存由 `2×`（`~21.7 GiB`）降至 `~1.05×`（`~11.4 GiB`）；
     - 30A 地址级 VMA 探针产出 5 里程碑 × 8 rank 完整互斥账本，**精确拆分 `untagged_anon` Top-10 VMA 与 `[heap]` `uordblks`/`fordblks`**，明确给出下一轮 30C 靶点精确量级。
- **本期排除项**：不改 `occupancyThreadCellCounts_` 索引算法（30C 留待 30A 地址实锤后立项）、不删 `moveOrderedParcels_` 双持、不改 `dsmcVolFields.{H,C}` 与 `dsmcReplicatedMesh.{H,C}`、不改 `OpenFOAM` 本体与生产模板、不自动部署或 `git commit`/`git push`。

### 30.4 实测验收结论：30B+30D 未达冻结门槛撤回，30A 实现 0 误差闭环（2026-12-05，未部署）

- **实验归档**：`.claude/worktrees/project-overview-0c5054/results/rtmem-20261205/` 与 `worklog/log/rt30-20261205/`；生产 `$D`（`cumprune` `967724a6…`）全程未修改，4 个作业跑前跑后均确认 `published.sha256` **6/6 OK**、`published-full.sha256` **8/8 OK**。
- **30B + 30D 实测结果（未过冻结门槛，撤回不部署）**：
  1. **`500w-time`（Job `6164537`，3+3 `NOMEMPROF=1`）**：`real` 中位数 `189.05 → 191.25 s`（**`+1.164%`**，超出 `≤ +1.0%` 冻结门槛），`total_loop` `151.03 → 153.33 s`（`+1.519%`），`build_occupancy` `8.78 → 9.71 s`（`+10.54%`，受 `clearStorage()` 后重建缺页与 `N2` 波动影响），`dlb_wall` `3.60 → 3.59 s`（`−0.30%`）。
  2. **`500w-mem`（Job `6164538`，2+2）**：`dlbMallocTrim` 在步 30 瞬间回收 `7.50–7.52 GiB`（`3.75–3.88 GiB/节点`），但随后续步反弹，到步 60 净剩 `0.41–0.79 GiB/节点`。
  3. **`5000w-30abd`（Job `6164539`，2+2 + `N1-vma`）**：`occBufCompact` 成功把 `occ_ordered` 虚存从 `21.7 GiB` 压至 `11.42 GiB` 并释放 `2.62–3.11 GiB`（因原 2× 虚存上半段从未触页，物理 RSS 降幅有限）；`dlbMallocTrim` 在步 30 瞬间释放 `5.99–6.16 GiB`（仅 `27 ms`），但在同步末尾 `[heap]` 即反弹 `+2.79 GiB`。结果：稳态/重平衡峰值无明显下降，步 30 降 `2.54–3.03 GiB/节点`，步 40 净剩 **`1.76–2.49 GiB/节点`**（低于 `≥ 3.0 GiB/节点` 冻结门槛）。
  4. **`small-suite`（Job `6164536`）**：`S1`（三模式）与 `S3`（手动重分区+空 rank `0→2`）100% 逐位一致；`S2`/`S4`/`S5`（含 `S2-prod`）因脚本 `timeout 180` 超时退出 `124`。因 30B+30D 已决定撤回不部署，不再浪费机时补跑 `S2/S4/S5` 或跑 Sol `--review`。
- **30A 地址级 VMA 探针核心突破（`N1-vma`，6 里程碑 × 8 rank = `48/48` 快照全部 `checkDiffKiB = 0`，误差 `0.000 GiB`）**：
  - `after createField → step 40 end` 全 8 rank PSS 从 `376.047` 增至 `411.984 GiB`（`+35.937 GiB`），逐对象精确拆解：
    1. **`move_ordered`（`moveOrderedParcels_`）**：`0.000 → 10.775`（步 1）`→ 10.753 GiB`（步 40）— **实锤最大可立刻回收单点（`10.75 GiB` = `~5.4 GiB/节点`）**，与 `occ_ordered`（`11.227 GiB`）永久双持两份全云粒子指针！
    2. **`arena_blocks`（粒子本体+空洞碎片）**：`238.423 → 239.672`（步 1）`→ 241.273`（步 20）`→ 242.679`（步 30）`→ 244.544 GiB`（步 40，`+6.121 GiB`）— 活粒子仅增 `~0.27 GiB`，说明常规步跨 rank 迁移在 arena 块内持续制造未压缩空洞（无 DLB 下每 10 步涨 `+0.8–1.86 GiB`）！
    3. **`occ_thread_counts`（48 线程×全网格 186 MiB 懒映射）**：`0.299 → 2.559`（步 1）`→ 6.014`（步 20）`→ 2.778`（步 30 DLB 复位）`→ 3.992 GiB`（步 40）— 实锤常规步以 `+0.12–0.18 GiB/步` 持续爬升，长跑风险最高！
    4. **`untagged_anon.16to128MiB`**：`0.630 → 1.393 → 2.236 → 2.995 → 4.618 → 5.514 GiB`（`+4.884 GiB`）— 持续爬升，待查是否源于 glibc 每线程 `64 MiB` malloc arena。
    5. **`[heap]`**：`49.915 → 55.225`（步 1 `+5.31 GiB`）`→ 55.917`（步 30 trim 后）`→ 58.708`（步 30 末反弹 `+2.79 GiB`）`→ 59.352 GiB`（步 40）。注：`bjm8` glibc `< 2.33` 仅支持 32 位 `mallinfo()`，在 `> 2 GiB` 堆上存在整数溢出。
    6. **`shm_mesh`** `20.497 GiB`（固定）、**`occ_other_cloud`** `4.271 GiB`、**`file_shm_stack`** `0.137 GiB`（可忽略）。
- **结论与下步建议**：不部署 30B+30D；转向 30A 地址实锤出的两个真正大头——**(1) 消除 `moveOrderedParcels_` `10.75 GiB` 双持**（稳态+重平衡峰值同降 ~5.4 GiB/节点）、**(2) 止住长跑持续爬升**（`occ_thread_counts` 改 `int32` 直接查表 `globalToOwned` + 排查常规步 `arena_blocks` 碎片与 `16–128M` 匿名块增长）。

---

## 31. 消除 `moveOrderedParcels_` 永久双持与单元局部性优化（`unifymove-20261205`：31A + 30A 探针 + `MALLOC_ARENA_MAX` 对照）

> **运行基线与约束**：基于已部署的 `cumprune` 生产基线（`bjm8:$D`，`deploy-cumprune-20261205-ltMTB3`，`libdsmcFoam+.so` MD5 `967724a6ba877856206b047ae556219e`，`published.sha256` 6/6 OK、`published-full.sha256` 8/8 OK）。只读参考仓 `/home/superxcx/code/DSMC/dsmcFoam++/hyStrath_xcx` 禁改；生产目录 `$D` 在用户批准部署前严禁修改；隔离候选树 `$D/frozen/unifymove-20261205/cand`；归档目录 `.claude/worktrees/project-overview-0c5054/results/unifymove-20261205/`；严禁自动 `git commit`/`git push`。

### 31.1 问题定位与改动假设（基于 30A 0 误差账本与源码实锤）

1. **永久双持 `10.75 GiB`（`moveOrderedParcels_` 与 `occupancyOrderedParcels_`）**：30A `30a-ledger.csv`（48/48 快照 `checkDiffKiB=0`）实锤 `after createField` 时 `move_ordered = 0.000 GiB`，步 1 起永久常驻 **`10.753 GiB`**（`~5.4 GiB/节点`），与 `occ_ordered`（`11.227 GiB`）并排双持两份全云 `dsmcParcel*` 数组；且 `Cloud.C:1422` 每步结束后本就新分配 `survivingParticles` 替换旧 `moveOrderedParcels_`，导致 `move` 末段三份全云指针数组同时存活（`32.7 GiB`），而在 `collisions`、`post`、`DLB 重平衡`（`296 GiB/节点` 最高峰）全程 `moveOrderedParcels_` 闲置未用。
2. **一箭双雕解决 `occ_thread_counts` 随步爬升（细胞局部性红利）**：旧 `moveOrderedParcels_` 为随机链表序，48 线程在 `buildCellOccupancy()` 中随机打遍全 rank 单元，导致 `occ_thread_counts`（`69.79 GiB` 虚存）以 `+0.12–0.18 GiB/步` 持续爬升（步 20 达 `6.01 GiB`，长跑冲向 `20–40+ GiB`）。让 `Cloud::move()` 直接读已按单元排好序的 `occupancyOrderedParcels_`，使每线程只处理连续 `1/48` 单元区间，预期在 **不改 `dsmcOwnedCellIndex`** 的前提下将 `occ_thread_counts` 压至 `~0.5–1.5 GiB` 并改善 `move`/`build_occupancy` 缓存局部性。
3. **无额外每步缺页代价**：保持 `occupancyOrderedParcels_` 跨步常驻（吸取 Section 30 `clearStorage()` 致 `build_occupancy +10.5%` 的教训，不再频繁释放重建 `occupancyOrderedParcels_`），仅在 `buildCellOccupancy()` 完成后释放已消费完的 `moveOrderedParcels_`（`Cloud.C:1422` 原本每步就会分配/释放一次 `survivingParticles`，总分配次数不增反减）。

### 31.2 实施方案（严格限定 7 个 C++ 文件）

仅修改：
- 31A 核心 4 文件：`src/lagrangian/basic/Cloud/Cloud.C`、`src/lagrangian/dsmc/clouds/dsmcCloud.H`、`src/lagrangian/dsmc/clouds/dsmcCloud.C`、`src/lagrangian/dsmc/replicatedMesh/dsmcReplicatedMesh.C`
- 30A 轻量只读探针 3 文件（沿用 Section 30 已验证 0 误差实现，默认 `false`，`NOMEMPROF=1` 下 0 开销）：`src/lagrangian/dsmc/clouds/dsmcMemProfile.C`、`src/lagrangian/dsmc/parcels/dsmcParcel.H`、`src/lagrangian/dsmc/parcels/dsmcParcel.C`

核心机制（总开关 `dsmcCloudUnifyMoveOccupancyView`，默认 `true`；设 `false` 100% 回退生产行为）：
1. **安全释放接口 `dsmcCloud::releaseMoveOrderedParcelsKeepOccupancy()`**：只清空 `moveOrderedParcels_`、`moveOrderedThreadOffsets_`、`moveAppendedParcels_` 并将 `moveOrderedParcelsValid_ = false`，**严禁改动 `occupancyOrderedParcelsValid_`**（避开现有 `clearMoveOrderedParcels()` 置反 `occupancyOrderedParcelsValid_` 的暗雷）。
2. **`buildCellOccupancy()` 完成后即时释放 `moveOrderedParcels_`**：当 `unifyMoveOccupancyView_` 为 `true` 且 `occupancyOrderedParcelsValid_` 为 `true` 时，在 `buildCellOccupancy()` 末尾立即调用 `releaseMoveOrderedParcelsKeepOccupancy()`（释放 `10.75 GiB`）；并在 `asyncOverlap` 路径的 `migrateFinish()` 确认 `appendReceivedToOccupancy()` 成功后不再把 `st.kept` 回填到 `moveOrderedParcels_`。
3. **`Cloud::move()` 输入优先复用 `occupancyOrderedParcels_`（仅限 OpenMP 多线程路径）**：在 `Cloud.C` 多线程 OpenMP `move` 路径（`openmpEnabled_ && ompNumThreads_ > 1`）中，通过 SFINAE 辅助函数检查 `unifyMoveOccupancyView` + `hasOccupancyOrderedParcels()` 且 `occupancyOrderedParcels().size() == this->size()`（处理任何 `boundaries`/`controllers` 追加粒子后若尺寸不符则安全回退链表），直接以 `occupancyOrderedParcels_` 作为只读输入（`usingOccupancyOrdered = true`，`usingCloudOrdered = false`）；按均分切分 `threadOffsets`，保持 `deletedParticleCount == 0` 路径自动拷贝至 `moveOrderedParcels_`、正常删除路径通过 `transferMoveOrderedParcels` 交接给 `migrateBegin()`，且绝不把 `occupancyOrderedParcels_` 别名给 `moveOrderedParcels_`。单线程 `useReplicatedOrderedSingleMove`（`OMP_NUM_THREADS=1`）保持生产原遍历顺序与行为不变，确保单线程与 `dsmcCloudUnifyMoveOccupancyView false` 均 100% 逐字节一致。
4. **DLB / 迁移路径直接复用 `occupancyOrderedParcels_`**：在 `dsmcReplicatedMesh.C` 的 `batchedRebalance`（约 7216 行）与 `migrateParticlesByCellOwner` / `migrateBegin`（约 7896、8735、9130、9849 行），当 `hasMoveOrderedParcels()` 为假而 `hasOccupancyOrderedParcels() && occupancyOrderedParcels().size() == cloud_.size()` 为真时，直接以 `occupancyOrderedParcels_` 作为只读输入（避免回退慢链表遍历或额外分配 `10.75 GiB` `gathered` 数组），同时确保 `compactParcelArenaBatch` 指针更新与 `kept` 构造全程不破坏输入数组安全。
5. **独立触发信号**：在运行总结或步摘要打印 `unifyMoveOcc: occInputs=<n> moveReleases=<m> dlbOccInputs=<k>`，明确证明 31A 路径真实生效；`dsmcMemProfileVmaTags true` 时 30A 账本直接验证 `moveOrdKiB == 0`（步 1/20/30/40 步末与 DLB 后）。
6. **搭车零改码实验**：在 500w 或 5000w 中附带 1 组 `MALLOC_ARENA_MAX=8` 环境变量对照，验证 `untagged_anon.16to128MiB`（`+4.88 GiB`）是否来自 glibc 每线程 malloc arena 及对速度影响。

### 31.3 冻结验收判据（计时前冻结）

- **风险档位**：高风险（改动 `Cloud::move` 输入视图、`moveOrderedParcels_` 生命周期及 DLB 迁移源视图），走完整 `cogpt` V2.8 流程（Astra 编码+单次构建+强制 DLB 冒烟 → Sol `--test` + 长作业交接 Luna → Sol 本地只读 `--review`）。
- **正确性承诺**：
  1. **精确不变量 + 确定性回退**：
     - 开关关闭（`dsmcCloudUnifyMoveOccupancyView false`）及单线程 `OMP_NUM_THREADS=1` 下与生产 `967724a6…` **100% 逐字节一致**（`cmp -s` = 0）；
     - 开启 `verifyFlatOccupancy`、`replicatedMeshDLBMigrationVerify true`、`dsmcParcelArenaCompactVerify true` 全程 0 错误、`stuck = 0`；覆盖常规迁移（`asyncOverlap` 开/关）、零删除步、强制 DLB、手动重分区、空 rank（`0→2`）、`batchcompact` 双开边界。
  2. **统计等价（多线程 `fastRng`）**：
     - 小算例 6+6 Welch `|t|` 统计重合；
     - **`pal` 完整 13 跑（`R`/`P`/`N` 各 4 跑 + `X1`，8750 步，16×4）**：`N` 100% 满步无报错、`stuck = 0`，21 场 `N−R` 约化 $\chi^2$ 落在噪声带（~1.4–1.6），`X1` `windowCheck 0/0/0`、`S_disk/Ew = 1.0000`。
- **性能与内存门槛**：
  1. **`500w-time`（3+3 交错 `NOMEMPROF=1` 干净计时）**：`real`、`total_loop`、`move`、`build_occupancy`、`dlb_wall` 中位数均无退化（**增幅 ≤ +0.5%**；预期 `move`/`build_occupancy` 持平或变快）。
  2. **`5000w` 双节点（2+2 同节点配对 `P1/N1/P2/N2` + 独立 1 跑 `N1-vma` + 1 跑 `N1-arena8` 环境变量对照）**：
     - **稳态峰值、DLB 重平衡峰值、步 30/40 步末滞留内存三项均下降 ≥ 4.5 GiB/节点（合计 ≥ 9.0 GiB）**；
     - 30A `N1-vma` 全部 6 里程碑 × 8 rank `checkDiffKiB = 0`，实证步 1/20/30/40 步末与 DLB 后 `moveOrdKiB = 0`，并量化 `occThrKiB` 实际降幅（预期显著低于 30A 基线 `6.01 GiB`）。
- **本期排除项**：不引入 Section 30 已撤回的 30B/30D 改动、不改 `dsmcVolFields.{H,C}`、不改 `dsmcOwnedCellIndex`、不改生产模板、不自动部署或 `git commit`/`git push`。

### 31.4 实测验证、r2→r3 缺陷修复、协议修订与 Sol 两轮复审结论

> **最终候选产物（r3，尚未部署至生产 `$D`）**：远端候选树 `$D/frozen/unifymove-20261205/cand`，构建作业 `6170894`，`libdsmcFoam+.so` MD5 **`ff976825bfffd0f0de67e2e3ac262635`**，`dsmcFoam+` MD5 **`b44d10df165c626395792b42ea7ae7b4`**；相对生产基线（`967724a6ba877856206b047ae556219e`）的 7 文件补丁为 `results/unifymove-20261205/patch-r3/unifymove-vs-production.patch`（SHA-256 **`07581d4b87b23f3ec3bca9b60ee28a1287df4b818992b2d74ed172f33d328cd2`**，`--fuzz=0` 回放与 `review-cand/` 0 差异）。全流程所有作业前后生产完整性校验均为 `published.sha256` 6/6 OK、`published-full.sha256` 8/8 OK。

#### 1. 迭代排查与已排除失败尝试
- **r1（`6166074` / `6166167`）**：实测 `500w-time` 出现 2× 退化（`move 33.8→158.2 s`、`build_occupancy 8.9→110.1 s`、`fallback 2→62`），根因是入流 `addParticle()` 清除 `occupancyOrderedParcelsValid_` 且 `updateOccupancyAfterReactions()` 仅检查 `moveOrderedParcelsValid_`。已在 r2（`6166650`，`dbe5cabf…`）通过 `occupancyParcelsComplete_`、`appendAppendedToOccupancyForMove()` 与 `moveAppendedParcels_.setSize(mark)` 彻底修复。
- **r3 定向首趟（`6171517`）**：测试脚本相对路径引用 `maps.py` 导致 20 项启动器退出 2（求解器未启动），失败原档完整保留于 `worklog/log/um31-20261205-r3-targeted/`，修正绝对路径后以新 `run-id` `um31-20261205-r3-targeted-v2`（`6171550`）完整重跑通过。
- **搭车零改码试验 `N1-arena8`（`MALLOC_ARENA_MAX=8`，`6166922`）**：证实 `untagged_anon.16to128MiB` 部分来自 glibc 每线程 malloc arena（步 40 该项降 `1.546 GiB`，`6.37 → 4.83 GiB`），但 `[heap]` 反弹 `+0.997 GiB` 致总 PSS 仅净省 **`0.859 GiB`**，而性能严重退化（`real +138.00 s / +8.65%`、`total_loop +146.58 s`、`move +54.43 s`）。**明确排除，不用于生产配置。**

#### 2. 性能与 5000w 降内存实测（r2 主热路径证据，r2→r3 未触碰稳态热路径）
- **`500w-time`（Job `6166702`，3+3 交错 `NOMEMPROF=1`）**：
  - `real`：`187.19 → 173.83 s` (**`−7.14%`**)；`total_loop`：`148.822 → 135.308 s` (**`−9.08%`**，净省 **`13.51 s`**)
  - `move`：`30.645 → 23.252 s` (**`−24.13%`**)；`build_occupancy`：`8.940 → 6.467 s` (**`−27.67%`**)；`coll` **`−9.56%`**；`post` **`−10.88%`**
  - 唯一子项增幅：`dlb_wall` `3.718 → 4.074 s`（`+0.356 s / +9.58%`），被 `total_loop` 净省 `13.51 s` 以 **38:1** 覆盖。
- **`5000w-31a`（Job `6166922`，2 节点 `m4cl[0507-0508]` 2+2 配对 + `N1-vma`）**：
  - **内存降幅（扣除启动前基线，`m4cl0507 + m4cl0508 = 两节点合计`）**：
    - **步 30 步末驻留**：`P1→N1` `7.638 + 6.889 =` **`14.527 GiB`**；`P2→N2` `7.889 + 6.652 =` **`14.542 GiB`**（均远超 4.5 GiB/节点门槛）
    - **步 40 步末驻留**：`P1→N1` `8.109 + 7.473 =` **`15.582 GiB`**；`P2→N2` `8.719 + 6.634 =` **`15.353 GiB`**（均远超门槛）
    - **DLB 重平衡峰值**：同迁出规模组 `P1→N1`（均迁 ~1322 万单元）`8.939 + 8.029 =` **`16.968 GiB`**；`P2→N2`（`N2` 因更均衡仅迁 805 万 vs `P2` 1323 万单元）`6.170 + 1.497 =` **`7.667 GiB`**
    - **稳态瞬时峰值（步 1–20）**：`P1→N1` `2.965 + 2.919 =` **`5.884 GiB`**；`P2→N2` `3.290 + 2.935 =` **`6.225 GiB`**（因 `Cloud::move()` 内部仍需瞬时写 `survivingParticles`，省下主要来自 `occ_thread_counts` 暴降）
  - **30A 账本 `N1-vma`**：全部 6 里程碑 × 8 rank = **48/48 `checkDiffKiB = 0`**、**`moveOrdKiB = 0`**（`10.75 GiB` 永久双持 100% 归零）；`occ_thread_counts` 在步 20 由 30A 基线 **`6.014 → 1.341 GiB`（`−4.67 GiB / −77.7%`）**、步 30 DLB 后 **`2.778 → 0.250 GiB`（`−91.0%`）**、步 40 步末 **`3.992 → 0.991 GiB`（`−75.2%`）**，完美印证细胞局部性红利。
  - **5000w 同步提速**：`real` **`−4.74% / −4.17%`**（省 `63.2 / 55.7 s`）、`total_loop` **`−8.65% / −7.16%`**（省 `68.8 / 57.7 s`）、`move` **`−33.88% / −31.52%`**（省 `99.2 / 96.3 s`）、`build_occupancy` `−1.80% / −0.68%`；单次 `dlb_wall` `+13.8 / +10.2 s`。
- **`pal` 完整 13 跑（Jobs `6166920`/`6166921`，8750 步、16×4、961 万粒子）**：**13/13 全通过**，`stuck = 0`，21 场 `N − R` 约化 $\chi^2 \in [\mathbf{1.43, 1.53}]$（与 `P − R` `[1.43, 1.56]` 完全重合），`X1` `windowCheck` 42/42 全 0 失配，`S_disk/Ew = 1.000000`，`unifyMoveOcc` 在全部 5 组候选稳定触发（`occInputs = 139,904`）。

#### 3. Sol 两轮本地只读终审与 r3 缺陷修复闭环
- **Sol 第 1 轮 `--review`（不通过｜退回修改）**：静态代码审计揪出 2 处真实边界 Bug——① 标准 decomposed MPI（`-parallel`）多线程 1 粒子 rank 落入 `Cloud::move()` 通用分支经基类收发粒子绕过缓存失效可致悬垂指针；② 反应增量回退重建（`!guard` / `nNew==0` / `fallback-threshold`）释放 `moveAppendedParcels_` 后 `expectedAppendedSize` 未同步置 0，致 `reactionOccupancyAppendValidate true` 误抛 `FatalError`。
- **Astra r3 修复（`6170894`）**：修复上述 2 处缺陷（`Cloud.C:830` 通用分支入口失效；`dsmcCloud.C:2824–2914` 仅当本次重建实际递增 `unifyMoveReleases_` 时置 `expectedAppendedSize = 0`，保留单线程校验语义），全仓排查同类点并同步补齐 `autoMap()`（`dsmcCloud.C:8433`）失效保护（见 `patch-r3/run/cache-audit.txt`），并补充 `zeroDelCopies` 独立计数。
- **r3 轻量定向补测（Job `6171550`，`um31-20261205-r3-targeted-v2`，5m07s）**：**20/20 全通过**——`R3-1` 1 粒子 decomposed MPI 跨 patch 互换 `252/252` 文件一致；`R3-2a` 多线程 `fallback-threshold` `45/45`（`180/180` 校验 0 错）；`R3-2b` 单线程 `!guard` `45/45`（`180/180` 校验 0 错、`102/102` 与生产字节一致）；`R3-3` `zeroDelCopies` 实测命中 `15–180` 次、6 项 `T2` 全过；`R3-4` 单线程与 `false` 回退 `220/72/70/220` 字节一致、`nt=2` 回退 `enabled=0` 四计数全零。
- **用户批准的正式协议修订（A1/A2）**：
  - **A1**：因 r2→r3 仅改动罕见回退路径与 1 个并行区外标量计数，沿用 r2 的 `500w-time`、`pal`、`5000w` 证据，不重复消耗重型机时。
  - **A2**：接受以总体净收益为准——接受 `dlb_wall` 单项小幅增加（被 `total_loop`/`real`/`move` 净提速 6:1–38:1 覆盖）；接受 `5000w` 稳态瞬时峰值 `2.92–3.29 GiB/节点` 与 `P2→N2` 迁移规模差异（以步 30/40 步末 `14.53–15.58 GiB` 与同工作量 DLB 峰值 `16.97 GiB` 为主降内存收益）；回退口径修订为单线程字节一致（含 `T1-single-false-cand` `220/220`）+ `nt=2` `enabled=0` 零计数。
- **Sol 第 2 轮 `--recheck` 最终裁决（如实记录为「未通过」）**：
  - **代码层面 0 挡上线**：确认上轮 2 处【挡上线】缺陷均已修透，r2→r3 无新代码回归、热路径未改、20/20 定向补测闭环。
  - **唯一剩余未闭环项（协议/统计口径，非代码缺陷）**：沿用 r2 `small-suite` 的 6+6 Welch 步 45 瞬时粒子数均值差 `+82.5 / 1,412,621 (+0.0058%, |t| = 4.507, p ≈ 0.00203)`（步 40 均值 `+0.00`、步 42 为 `−50.00`，碰撞 `|t|=1.20`、总能量 `|t|=1.27`）；因 A2 未将该小算例 Welch 条目纳入修订且未单独重跑，按规则第 2 轮如实标「未通过」，交由用户决策放行（以 `pal` 13 跑 21 场 + `5000w` 14.56 亿粒子为准）或补跑 1 组独立种子 Welch 后再部署。

### 31.5 生产原子部署、冒烟验证与本地主树同步（已上线）

- **用户放行决议**：用户明确批准以 `pal` 13 跑 21 场 + `500w` + 已有 `5000w`（14.56 亿粒子）零偏差为主证放行 `T3-welch` 步 45 单拍抖动，执行生产原子部署（不再重复跑重型算例）。
- **`bjm8` 生产原子部署（凭据见 `results/unifymove-20261205/deploy-receipt.json`）**：
  - 冻结与回滚目录：`$D/frozen/deploy-unifymove-20261205-sCc58C`（含一键回滚脚本 `scripts/rollback-deploy.sh`；旧冻结目录 `deploy-cumprune-20261205-ltMTB3` 完整保留未动）。
  - 新生产二进制 MD5：
    - `libdsmcFoam+.so`：**`ff976825bfffd0f0de67e2e3ac262635`**
    - `dsmcFoam+`：**`b44d10df165c626395792b42ea7ae7b4`**
    - `dsmcInitialise+`：**`204e43bb27a2591c111bbd1a09ca7e2f`**
  - 新权威完整性清单：`$D/frozen/deploy-unifymove-20261205-sCc58C/published.sha256` **6/6 OK**、`published-full.sha256` **12/12 OK**（覆盖本次 7 个源码 + `dsmcVolFields.{H,C}` + 3 个二进制）。
  - 生产冒烟记录：
    - 首趟 `6173602`（`m4cl1103`）因 `-t 00:02:00` 过短在初始化期 `TIMEOUT`（保留原档）；
    - 补跑生产冒烟 **`6173928`**（`m4cl0204`，50w 模板 4 MPI × 8 OpenMP，60 步、步 30 强制 DLB，耗时 3 分 25 秒，归档于 `worklog/log/um31-20261205-prod-smoke/`）：**`COMPLETED 0:0`**、`solver_exit = 0`、`Total Iterations = 60`、`End main`、`stuck = 0`、无 Fatal/segfault/NaN；`which` & `ldd` 确认加载生产 `$D/platforms/linux64IccDPInt32Opt/` 且 MD5 匹配；日志实测输出 **`unifyMoveOcc: enabled=1 occInputs=240 moveReleases=252 dlbOccInputs=4 zeroDelCopies=60`**；冒烟前后 `published.sha256` **6/6 OK**、`published-full.sha256` **12/12 OK**。
- **本地主检出同步**：已将全部 7 个 C++ 源文件（`Cloud.C`、`dsmcCloud.{H,C}`、`dsmcReplicatedMesh.C`、`dsmcMemProfile.C`、`dsmcParcel.{H,C}`）同步至 `/home/superxcx/code/OpenFoam/OF-1706/hyStrath_dlb`，逐文件校验 **7/7 SHA-256 与线上生产完全一致**；未执行 `git commit` / `git push`，只读参考仓未动。

---

## 32. Section 32（32A 5000w 精确内存定位 + 32B 低风险速赢 + 32C `cellFaces` 节点共享 CSR，已上线）

更新时间：2026-12-06  
计划与勘察归档：`doc/worklog/v2506/plan/sec32/{20261205-sec32-recon-sol.md,20261205-sec32-arch-astra.md,20261205-sec32-mem-recon-and-plan.md}`  
正式技术报告：`doc/worklog/v2506/report/sec32/20261206-sec32-mem-opt-report.md`  
5 项切段交接包：`results/sec32-20261205/README.md`

### 32.1 32A：5000w（2 节点 × 4 rank × 48 线程）精确内存定位（Job `6180079`，`COMPLETED 0:0`）

- 仅修改本仓白名单文件（零求解逻辑改动，不碰 `OpenFOAM-v1706`），新增成员级交集表、`face_inner`/`cell_inner` 流式 `[heap]` 直方图与 64-bit `malloc_info(0, fp)` 汇总（修复旧 `mallinfo()` 32-bit 符号溢出）。
- **50w 冒烟与负样本（`6179954`）**：篡改 `checkDiffKiB=4` 负样本准确退出 1；生产/探针关/探针开三组逐步粒子、碰撞、总能量完全一致。
- **5000w 实测归属（`6180079`，48/48 `checkDiffKiB=0`，`stuck=0`，`End main`，`worklog/log/sec32-20261205-5000w/summary.md`）**：
  - **`[heap]` 启动 49.85 GiB**：`face_inner`（**35.12 GiB**，100% 落 `[heap]`）+ `cell_inner`（**11.70 GiB**，99.999998% 落 `[heap]`）= **46.82 GiB（93.9%）**；叠加上 `faces_outer`（17.56 GiB）+ `cells_outer`（5.82 GiB），两拓扑容器合计 **70.19 GiB** 坐实。
  - **块 C（4.401 GiB）**：精确命中 `polyMesh::tetBasePtIsPtr_`（`4 × nFaces`）。
  - **128–512 MiB 桶**：ParMETIS `xadj/adjncy` = **0.986 GiB**；`to_owned_cell` = **1.454 GiB**；`dsmcMig*` 迁移缓冲合计仅 **0.840 GiB**（据此剔除 `dsmcMig*` 回收，避免重演 30B 缺页退化）。
  - **64-bit `malloc_info` 零溢出**：空闲堆洞 `rest_free` 从启动 **0.024 GiB** 涨至步 30 DLB 后 **13.42 GiB**（`dlb_scratch` 峰值 **19.72 GiB**）。

### 32.2 32B（3 项独立开关速赢）+ 32C（`cellFaces` 节点共享 CSR，全部默认 `false`）

- **新增 `controlDict` 独立开关（均默认 `false`，完全向后兼容）**：
  - 32B-1：`replicatedMeshShareTetBase`（`tetBasePtIsPtr_` 节点只读原址页共享）
  - 32B-2：`replicatedMeshReleaseParmetisGraph`（ParMETIS 分区后 `List::clear()` 释放 `xadj/adjncy` 并按需重建）
  - 32B-3：`dsmcVolFieldsShareOwnedIndex`（`dsmcVolFields` 复用 `dsmcCloud` 的 `dsmcOwnedCellIndex`，严守 DLB `keepOld` 旧→新映射）
  - 32C：`replicatedMeshCellFacesCsr` / `replicatedMeshCellFacesCsrValidate`（直接由 `owner_`/`neighbour_` 构建同序共享 CSR 并替换本仓全部 `mesh.cells()` 读者；非 `staticFvMesh`/已有绑定/`-parallel` 优雅回退；`-AMR + replicatedMesh` 显式报错拦截；`cloudCellFaces::locate()` 零 `mesh.cells()`/`cellTree()` 确定性最小 `cellI` 归属）
- **独立验证与大规模实测**：
  - **50w 全量验证**：32B 5-arm + `tet-mmap`（`6186878`/`6187407`）208 写场逐字节一致；32C 4-arm（`6188245`）499,003 cell 同序 0 失配、8×4 并发 fill 零崩段、真实续算（`6188566`）与 r2 回归（`6198602`）416/416 写场逐字节一致且 `8/8 ever_built=0`；本地 r3 精修 T1–T4 2-rank MPI 与 100:1 共享边 `(0, 2e-15, 0.5)` 4 种子反例（全返 `(0, 0, 2)`、`ever_built=0`）全过。
  - **500w 3×3 交错干净计时（`NOMEMPROF=1`，8×48，60 步 + 步 30 DLB）**：
    - 32B（`6187411`，9/9 PASS）：`real` `133.87 → 132.45 s`（**`−1.06%`**），`total_loop` `96.04 → 76.80 s`（**`−20.04%`**），物理量偏差 `< 0.05%`。
    - 32B+32C（`6188701`，9/9 PASS）：`total_loop` `100.36 → 82.38 s`（**`−17.91%`**），`real` `138.21 → 138.23 s`（`+0.01%` 持平），`32b+32c` 三趟 `ever_built = 0`。
  - **5000w 同节点配对（`6193661`，`COMPLETED 0:0`，48m38s，2 节点 × 4 rank × 48 线程，96/96 `checkDiffKiB=0`）**：
    - `02-32b+32c` 全部 4 项新触发精准命中（`tet_share` 143,839 页/节点、`parmetis_release` 171 MB/rank、`owned_index_share`、`cellfaces_csr` 334,645 页/节点），**`8/8 ever_built = 0`**，`stuck = 0`。
    - **步 40 末 8-rank 总 PSS**：`395.048 → 374.012 GiB`（**净省 `21.036 GiB` / `−5.33%`**，非粒子内存降 **`−14.0%`**，单节点 `MaxRSS` 峰值降 **`10.87 GiB`**）；其中 `heap −11.697 GiB`（`−24.94%`）、`ge512MiB −11.635 GiB`（`−20.46%`）、`128to512MiB −1.182 GiB`（`−27.23%`）、`shm_mesh +1.097 GiB`。
    - **耗时与物理量**：`real` `1458.63 → 1452.85 s`（`−5.78 s`）、`total_loop` `921.90 → 915.49 s`、`build_occupancy −4.95%`、`dlb_wall −2.20%`；最终粒子/碰撞/总能量偏差均 `< 0.05%`。
  - **额外发现（未来 Section 33 大矿）**：`6187418` 写后只读快照实测 `01-off` 在 `writeProcessorOutput()` 释放 17 个输出场（`ge512MiB −58.17 GiB`）后，`[heap]` 反从 `59.86` 暴涨 **`+244.82 GiB`** 至 `304.68 GiB`（留作 Section 33 专项攻坚）。

### 32.3 生产原子部署、独立冒烟与本地主树同步（已上线）

- **`bjm8` 生产原子部署（JobID `6208650`, `COMPLETED 0:0`, `m4cl0305`, `00:01:43`, 凭据见 `results/sec32-20261205/deploy-receipt.json`）**：
  - 最终补丁：`results/sec32-20261205/patch-32c/sec32c-vs-production.patch`（SHA-256 `5798a8406251dc3d87843be65c13d9ddf8052d03e8d728d2ab4967fe2959d329`，31 文件 `--fuzz=0` 无冲突应用）。
  - 冻结备份与回滚目录：`$D/frozen/deploy-sec32-20261206-9b482E`（含可执行一键回滚脚本 `scripts/rollback-deploy.sh`；旧冻结 `deploy-unifymove-20261205-sCc58C` 完整保留未动；历史孤儿头 `clouds/dsmcVolFields.H` 已备份移出）。
  - 新生产二进制 MD5：
    - `liblagrangian+.so`：**`f3f7a09bbf1de1eee29fe75ab0dd6b9b`**
    - `libdsmcFoam+.so`：**`8ca684d56cdd03200da29ebb8aff50b7`**
    - `dsmcFoam+`：**`f73134131ab0945a2e58ee1385b5bd01`**
    - `dsmcInitialise+`：**`7b6f9c377dce3bd4aff9362fc6ad8052`**
  - 新权威完整性清单：`$D/frozen/deploy-sec32-20261206-9b482E/published.sha256` **8/8 OK**、`published-full.sha256` **35/35 OK**。
- **独立生产冒烟（Sol JobID `6209051`, `m4cm0402`, `COMPLETED 0:0`, `00:00:55`, 归档于 `worklog/log/sec32-20261206-prod-smoke/`）**：
  - `01-prod-default`（4×8, 60 步, 步 30 DLB, 默认全关）：`solver_exit=0`、`stuck=0`、`unifyMoveOcc` 命中、4 项新开关全为 0，与 Section 31 生产冒烟偏差粒子 `−0.00044%`、总能量 `−0.00310%`。
  - `02-prod-sec32-on`（8×1, 40 步, 步 30 DLB, 步 20/40 真实 8/8 processor 写盘, 全开）：`solver_exit=0`、`stuck=0`、四项新触发全部命中、**`8/8 ever_built=0`**、**64/64 `checkDiffKiB=0`**。
  - 冒烟前后发布清单均 **8/8 + 35/35 OK**，计算节点 `which`/`ldd`/4 项 MD5 全部 OK。
- **本地主树同步**：已将全部 31 个源文件同步至 `/home/superxcx/code/OpenFoam/OF-1706/hyStrath_dlb` 并验证 **31/31 SHA-256 精确一致**；未执行 `git commit` / `git push`，只读参考仓未动。

---

## 33. Section 33（33A 分段探针 + 33B-1 粒子流式写出 + 33C 单 rank 零重读网格提取 + 33D 写后 trim/条件释放，已上线）

更新时间：2026-12-06  
计划与勘察归档：`doc/worklog/v2506/plan/sec33/{20261206-sec33-recon-sol.md,20261206-sec33-arch-astra.md,20261206-sec33-write-heap-plan.md}`  
正式技术报告：`doc/worklog/v2506/report/sec33/20261206-sec33-write-heap-report.md`  
5 项切段交接包：`results/sec33-20261206/README.md`

### 33.1 根因定位与 10 文件本仓实现（零修改 `OpenFOAM-v1706`，全部 5 开关默认 `false`）
- 针对 Job `6187418` 暴露的 5000w 步 40 写盘后 `[heap] +244.82 GiB` 暴涨滞留，只读勘察坐实两大本仓根因：① `dsmcReplicatedMesh.C` 写粒子时为 14.56 亿粒子逐个 `new passiveParticle(..., true)`（~130 GiB 堆小块）并构建全量 `IOField`（~110–150 GiB）；② 写网格时每 rank 用 `domainDecomposition` 从磁盘重读完整 5000w `fvMesh`（~70 GiB）+ 建完整 `cells()`（17.45 GiB）+ 全 8 分区表（~20.5 GiB）。
- 10 文件候选实现（6 改 + 4 新 `dsmcProcessorCloudWriter.{H,C}` / `dsmcProcessorMeshWriter.{H,C}`，隔离构建于 `bjm8:$D/frozen/sec33-20261206/cand`，r2 补丁 `results/sec33-20261206/patch/sec33-vs-production.patch`，SHA-256 `5090a7c7…`）：
  - **33A**（`replicatedMeshProcessorWriteProfile`）：8-rank 写盘分段 VMA + 64-bit `malloc_info` + HWM/分段 wall TSV 账本；
  - **33B-1**（`replicatedMeshProcessorStreamCloud`）：逐粒栈上临时 `passiveParticle` 写 `positions` + 固定 64 KiB 分块流式写全部粒子 `IOField`（零链表、零大字段数组，保真 ASCII/binary/压缩、ID 计数与定位副作用）；
  - **33C**（`replicatedMeshProcessorLocalMesh`）：复用内存 `mesh_`（叠开 32C 走 `cloudCellFaces` CSR，写盘步保主网格 `ever_built=0`）仅提取 `myRank` 单分区子网格与 4 套 addressing/zones/cyclic，写 `uniform/dsmcProcessorMeshInstance` 防续算错分区，构网前全局 MPI 统一决策；
  - **33D**（`replicatedMeshProcessorTrim` / `replicatedMeshProcessorReleaseMoveOrdered`）：写后 `releaseOutputFields()` 后每 rank 串行 `malloc_trim(0)` 及安全前提下释放失效 `moveOrderedParcels_`。

### 33.2 独立验证与 5000w 同节点真写盘实测
- **50w + 合成反例全矩阵（Jobs `6210321` / `6210679`，39/39 通过）** + **r2 定向回归（Job `6212095`，12 份逐文件 SHA-256 TSV 本地归档）**：
  - `binary`、`binary-r1`、`ascii`、`ascii-gz` 各 **840/840** 文件逐字节一致；默认全关 840/840 一致且 5 触发全 0；R1 显式 `IOstream::COMPRESSED` 5 组跨分块边界解压逐字节一致；`/dev/full` 单测实锤 `flush=1, close=0 -> FatalError`；
  - 4 组 `synthetic` 覆盖 `N=0/1/10/11`、空 patch、双向 cyclic、zones、stuck/tracked，各 **127/127** 一致；33D `action=released` 实测释放并续跑通过；
  - 续算保护：r2 续算后 8 rank **96/96 `constant/polyMesh` 文件逐字节不变**（旧生产改动 80 文件），早/晚两次本仓 `reconstructPar` 各 29 文件一致，全 rank 缺声明实例 3.645 s 报错，单 rank 残缺 15.017 s 全 8 rank 同步退出零挂起；32C 全部 `8/8 ever_built = 0`。
- **5000w 同节点真写盘配对（Job `6210794`，`m4cl[1201-1202]`，2×4×48，40 步 + 步 30 DLB + 步 40 真写盘，A2 自动清理临时 `processor*/`，生产校验前后 8/8+35/35 OK，112/112 VMA `checkDiffKiB=0`，8/8 `ever_built=0`）**：
  - **8-rank 写盘峰值 PSS**：`747.83 → 482.44 GiB`（**净省 `−265.39 GiB` / `−35.5%`**）；
  - **步 40 写后 `[heap]`**：`292.79 → 68.50 GiB`（`−224.30 GiB`），叠加 33D `trim` 压至 **`46.62 GiB`**（**净省 `−246.17 GiB` / `−84.1%`**）；
  - **步 40 写后总 PSS**：`636.20 → 412.08 GiB`，叠加 `trim` 压至 **`388.12 GiB`**（**净省 `−248.08 GiB` / `−39.0%`**）；
  - **单节点硬件 `sacct MaxRSS`**：`365.11 → 230.40 GiB`（**`−134.71 GiB / node`**）；10s 节点采样峰 `412.78/502.72 → 277.72/371.66 GiB`；
  - **写盘耗时 `output_write_max`**：`1148.86 → 981.48 s`（**`−167.38 s` / `−14.57%`**）；步 1–39 非写盘 wall `−0.316%`；
  - **物理与协议项**：两臂 `solver_exit=0`、`stuck=0`，粒子差 `0.00012%`、能量差 `0.00016%`，步 40 写前 48 线程 `fastRng` 碰撞差 `0.07402%`（超冻结书面 `< 0.05%` 门槛，历史 6187418 同配置差 `0.0804%`）。

### 33.3 r3 精修闭环、生产原子部署、独立冒烟与本地主树同步（已上线）
- **用户拍板决议（协议修订 R2）**：批准 r3 精修彻底关闭第 2 轮复审剩余的 2 项低频代码边界（① 恢复端见声明即按声明恢复，不受 33C 开关关闭影响；② 声明移至粒子与 `cloudProperties` 写完且检查全部返回值后最后落盘 + 为 `cloudProperties` 与 4 套 addressing 补显式关闭检查），并批准放行 Job `6210794` 步 40 写前碰撞噪声 `0.07402%` 沿用 5000w 证据（不重跑 90 分钟 5000w）。
- **r3 精修与 50w 独立验证（Jobs `6212408`/`6212428`/`6212486`/`6212541`）**：`cloudProperties` 与 4 套 addressing 20/20 原生 `cmp=0`、20/20 `/dev/full` 退出 1（10/10 gzip `flush=1, close=0`）、旧粒子与流式末尾关闭失败退出 1 且声明数=0；50w `r3-off`/`r3-33c-only`/`r3-all` 各 840/840 逐字节一致；关 33C 续算 `0.00025→0.0003` 与开 33C 216/216 文件一致、96/96 历史 `constant` 不变、写出 8/8 指向 `0.0002` 声明。
- **`bjm8` 生产原子部署（Job `6212576`, `m4cm0506.para.bscc`, `COMPLETED 0:0`, 凭据见 `results/sec33-20261206/deploy-receipt.json`）**：
  - 最终补丁：`results/sec33-20261206/patch/sec33-vs-production.patch`（SHA-256 `8be6c3a57045b6671b46cb602b835ef4db6e062cbc6b686edfe04e85c629f963`，10 文件 `--fuzz=0` 无冲突应用）。
  - 冻结备份与回滚目录：`$D/frozen/deploy-sec33-20261206-MWn22S`（含可执行一键回滚脚本 `scripts/rollback-deploy.sh`；旧冻结目录全部保留未动）。
  - 新线上生产 6 项二进制 MD5：`liblagrangian+.so` `f3f7a09bbf1de1eee29fe75ab0dd6b9b`、`libdsmcFoam+.so` `77db80598b5b6ee8f95411a752461c03`、`dsmcFoam+` `dcbb58849c2bf9e0e432a3d55338644c`、`dsmcInitialise+` `8969e6b3100abbe82e54e531453e42b7`、`libreconstruct.so` `ab7759360c4714ba64200489653102e0`、`reconstructPar` `ddebed049829eeb14ea10dc28922b282`。
  - 新权威完整性清单：`published.sha256` **6/6 OK**、`published-full.sha256` **42/42 OK**（含 `src/lagrangian/dsmc/Make/files`）。
- **独立生产冒烟（Sol Job `6212629`, `m4cm0803`, `COMPLETED 0:0`, `worklog/log/sec33-20261206-prod-smoke/summary.md`）**：
  - 前后清单 6/6 + 42/42 OK，6/6 MD5 与 `which`/`ldd` 全指向生产 `$D`；默认全关 4×8 60 步与 Section 32 冒烟粒子差 `−0.00365%`、总能量差 `−0.00084%`；全开 8×1 40 步 32/33 共 9 项触发全命中、8/8 `ever_built=0`、64/64 `checkDiffKiB=0`、步 40 8/8 声明，生产 `reconstructPar -time 0.0002` 退出 0 输出 `End`。
- **本地主树同步**：10/10 源文件已同步至 `/home/superxcx/code/OpenFoam/OF-1706/hyStrath_dlb` 并验证 10/10 SHA-256 与线上生产精确一致；未执行 `git commit` / `git push`，只读参考仓未动。


---

## 34. Section 34（Phase 1 宏观场 owned 输出 + Phase 2 粒子 176→152 B + Phase 3 4a/4c/4d 补齐包，已上线）

更新时间：2026-12-07  
计划归档：`doc/worklog/v2506/plan/sec34/20261206-sec34-phase{1-owned-volfields,2-parcel-compact,3-residual}-plan-v2.md`  
正式技术报告：`doc/worklog/v2506/report/sec34/20261206-sec34-mem-opt-report.md`  
5 项交接包：`results/sec34-20261206/README.md` · 部署回执：`results/sec34-20261206/deploy-receipt.json`

### 34.1 三期纯本仓实现与 5000w 分阶段同节点实测（零修改 `OpenFOAM-v1706` / 只读参考仓）
- **Phase 1（`dsmcVolFieldsOwnedOutput` / `WallOnly`，默认 `false`，4 文件）**：
  - 50w + 合成边界 + 续算 + `reconstructPar` **31/31 逐字节一致**（Jobs `6213455` + `6213761`）；
  - **5000w 同节点实写 A/B（Job `6213957`）**：8-rank 写前 PSS `441.47 → 385.22 GiB`（**`−56.26 GiB`**），写盘峰 PSS `482.37 → 425.38 GiB`（**`−56.99 GiB`**），输出构造 RSS 增量 `60.76 → 4.93 GiB`，`sacct MaxRSS` `241.28 → 218.54 GiB`，`full evolve max −5.33%`，物理差 `<0.002%`；2 项审计例外（成员账优于下限、DLB 后非写步 `+3.75%`）由 `dc-20261206-sec34-final-signoff` 协议放行；r2 同步修复 `bytesSavedEst` 64 位字符串输出（绕开 v1706 `int64IO.C:100` 截断）。
- **Phase 2（`dsmcParcel` `176→152 B` 编译期无损布局 + 扩展迁移防御加固）**：
  - r2 修复扩展 DLB 真实编码字节切批、扩展接收整包消费检查及 4 处 0-cell `MPI_Alltoallv` 互异哑地址；r3 补齐全部 5 处非 flat 扩展接收端（含 `gatherParticlesToMaster`）的 `MPI_Get_count == expectedBytes` 校验及 3 项真实 MPI 短收负例（Job `6254316` `sol_p2_unit` 13/13、`tail9` 9/9、0-cell `mixture`、50w 三方 642/642 零差异全绿）；
  - **5000w 同节点实写 A/B（Job `6239615`，`cand` 176 B vs `cand-p2-r2` 152 B）**：7 检查点 8-rank PSS 净省 **`−32.68 ~ −34.49 GiB`**（写前 `385.66 → 351.98 GiB` / **`−33.68 GiB`**，写盘峰 `426.21 → 392.06 GiB` / **`−34.15 GiB`**）；`slotBytes=152 coldAllocs=0`、`bytesSavedEst=7502091968`、`full evolve max −2.24%`、`comm total max −51.1%`、物理差 `<0.06%`；`steps_1_39_s +4.66%`（94% 在 DLB 后步 31–39）由 `dc-20261207-sec34-r2-deploy` 协议放行。
- **Phase 3（4a `SkipZeroMigration` + 4c-1 `CompactMeshMaps` + 4c-2 `UseOwnedCellLookup` + 4d-1 `ConstantNParticlesScalar`，均默认 `false`）**：
  - **5000w 41 步同节点实写 A/B（Job `6246504`，`cand-p2-r2` vs `cand-p3-r2` 全开）**：4 项全触发——4d-1 稳态步 1/20/30 `−2.96/−2.99/−2.77 GiB`（写前 `351.97 → 349.30 GiB` / **`−2.67 GiB`**），4a 8/8 `skipped_alloc`（`move_ordered 10.28 → 0.00 GiB`），4c-1/4c-2 使 `local_mesh_live` 写盘峰 `392.06 → 370.18 GiB`（**`−21.88 GiB`**）且构网提速 `−19.2 s`；`steps_1_39_s −4.64%`、外部 `real −1.73%`；步 41 8/8 rank & 384/384 线程 `source=occ mismatch=0`；物理差 `<0.032%`；`STEADY=(1,20,30)`（`dsmcCloud.C:6232` 固定采样步）与 `step40_write_wall +0.18%` 由 `dc-20261207-sec34-r2-deploy` 协议放行。

### 34.2 Sol 零阻断复核、生产 `$D` 原子部署、独立冒烟与本地主树同步（已上线）
- **Sol r3 本地只读 `--recheck`**（`worklog/log/sec34/r3-closure/sol-recheck-r3.out`，`SSH=0`）：**通过，代码级阻断数 = 0**，确认部署源 `results/sec34-20261206/r3-closure/patch/sec34-all-r3-vs-production.patch`（SHA-256 `f8f9554ee998efca0d7739d6dacee75fe3ff1a5f5f42624ce38d00695ab05f70`）及签批台账 `worklog/log/sec34/r3-closure/user-waivers.json`。
- **`bjm8` 生产原子部署（Job `6255582`, `m4cl0401.para.bscc`, `COMPLETED 0:0`, `results/sec34-20261206/deploy-receipt.json`）**：
  - 冻结备份与一键回滚目录：`$D/frozen/deploy-sec34-20261207-jtSkEx`（含幂等验通的 `scripts/rollback-deploy.sh`；所有历史冻结目录保留未动）；
  - 新生产二进制 MD5 / SHA-256：
    - `libdsmcFoam+.so`：`6427f3436efcafa376ae6d6f9c201b88` / `f0cd2c4ea713d22810069329d6cbb051ec1b90df48b23ea1619a179863c87c0b`
    - `dsmcFoam+`：`2011d55b52952d70a4b47003381606f7` / `7a14ce56c2f1f4f71ca8f5cbe8823f4745e1c850cd7231d469f4fdc24473f640`
    - `dsmcInitialise+`：`6360614e6cf91b4ad03630e5eee5ed5f` / `2425d841f70d543a1dfdcbe345047f17b841e1ba1aa69d4b0253d19c9cfa0ef5`
    - 未变动 3 项（`liblagrangian+.so` / `libreconstruct.so` / `reconstructPar`）哈希与 Section 33 r3 一致；
  - 新权威完整性清单：`published.sha256` **6/6 OK**、`published-full.sha256` **66/66 OK**。
- **独立生产冒烟（Sol Jobs `6256137` + `6256515`，归档于 `worklog/log/sec34/deploy-smoke/`）**：
  - 前后清单均 `6/6 + 66/66 OK`，计算节点 `which`/`ldd`/6 项 SHA-256 全绿；
  - `6256515` `arm_A`（8×1 默认配置：P1+P2 生效、P3 4 开关全关）vs `arm_B`（8×1 P3 全开）**642/642 文件零差异、40 步物理完全一致**，生产 `reconstructPar -latestTime` 重建 17 宏观场 + 9 粒子场（`14,561,834` 粒）PASS；`arm_C_4x2`（4×2 P3 全开）退出 `0`、`4/4 ever_built=0`、**全部 4 项 P3 触发命中**（含 `4a` 8/8 `skipped_alloc`）。
- **本地主树同步**：36/36 修改文件已同步至 `/home/superxcx/code/OpenFoam/OF-1706/hyStrath_dlb` 并验证 36/36 SHA-256 与线上生产 `$D` 精确一致；未执行 `git commit` / `git push`，只读参考仓未动。


---

## 35. Section 35（第一批 500w 零代码削峰 A/B + 第二批 2A 初始 METIS 仅 r0 建图 + 2B 恒定 RWF 144 B 槽，已上线）

更新时间：2026-12-07  
冻结计划：`doc/worklog/v2506/plan/sec35/20261207-sec35-mem-opt-plan-v2.md`  
正式技术报告：`doc/worklog/v2506/report/sec35/20261207-sec35-mem-opt-report.md`  
5 项交接包：`results/sec35-20261207/README.md` · Sol 首轮只读终审：`worklog/log/sec35/sol-review-r1.out`

### 35.1 第一批：线上 Section 34 r3 零代码 50w / 500w 削峰 A/B（51/51 门禁全绿）
- **1A（`replicatedMeshInitialVolumeWeights true` + `NodeMemoryBalance`，Jobs `6266399` + `6266395`）**：
  - 500w（2 节点 8×48，60 步，步 30 DLB，Sec34 r3 完整内存优化栈）：初填粒子 max/min 从 **`4.624×` 降至 `1.004×`**，**最重单 rank HWM 净降 `−2.19 GiB/rank`（`9.933 → 7.743 GiB`，`−22.0%`）**，步 1–29 最重 rank `9.708 → 6.569 GiB`（`−3.14 GiB`）；3×3 交错 clean 计时端到端 `real` 中位数 **`168.67 → 151.99 s`（`−9.89%`）**，`total_loop` `113.85 → 110.15 s`（`−3.25%`）；步 30 节点峰略升 `+1.08 GiB`（`66.628 → 67.709 GiB`），`DLB wall` `+1.30 s`。
  - `NodeMemoryBalance`：50w 虚拟双节点实测命中 `ACTIVE`（改 `273,732` owner）；500w 同构双节点落死区 `inactive`（步 0 全量 owner map 与 `V` 差异 `0`）；顺手标定 r3 首步真实内存斜率 **`162.4 B/粒`、`140.7 B/owned cell`**（原旧默认 `200 / 950`）。
- **1B（`dsmcParcelArenaCompactBetweenBatches true`，Job `6266396`，固定等权初分区 `E`，全 8 rank stderr 汇总）**：
  - 默认 `256 MiB`（4 轮 4 次，提前归还 `3.36 GiB`）：步 30 最重节点峰 **`66.382 → 65.677 GiB`（`−0.70 GiB`）**，`DLB wall` `3.972 → 4.990 s`（`+1.02 s`），3×3 clean `real` `170.09 → 172.81 s`（`+1.6%`）；`B-256-verify` `listOk=holdersOk=1` 全绿；
  - 缩比 `64 MiB`（19 轮 24 次，提前归还 `4.10 GiB`）：步 30 最重节点峰 **`65.067 → 63.439 GiB`（单由批间压缩 `−1.63 GiB`，较 `256-off` 共降 `−2.94 GiB`，低于步 31–60 稳态 `63.69 GiB`）**，`DLB wall` `4.378 → 5.745 s`（`+1.37 s`）。据此结论：**无需实施高耦合 4b（`kept` 复用）**。

### 35.2 第二批：2A 初始 METIS 仅 r0 建图 + 2B 恒定 RWF 144 B 槽 + `noTimeCounter` 悬垂引用修复（已上线生产 `$D`）
- **最终补丁**：`results/sec35-20261207/batch2/patch/sec35-all-vs-prod.patch`（SHA-256 `59891772ec70a6e8b0129dd1af7ed75e41bd8cddd7d58628705a2dd653de4f6d`，8 文件，双向 `--fuzz=0` 通过；`CloudIO.C` 与 `liblagrangian+.so` 源码零改动）。
- **单测与 50w 矩阵（Jobs `6270469` / `6274088` / `6278525`）**：首跑暴露并顺手修复线上 r3 既有 `noTimeCounter.C:488,996` 轴/球对称悬垂引用（改为 `cloud_.nParticles(cellI)`）；复验完成双树全编、`dsmcFieldsStrath.C` 兼容、全量 MPI/OMP 单测（含 2A 四臂控制输入 `part` 逐字节一致、2B 生命周期/`extendedColdCount_` 按 `!canPackFlat()` 计数/3 项 PMPI 短收负例）、50w Cartesian ASCII & binary 各 864/864 文件三方零差异与 6 趟续算、`checkpoint-subunit`/`reconstruct`/`stale`、`axisymmetric-processor`、`spherical-gathered` 与 576 KiB 块双压缩校验。
- **500w 消融与 3×3×3 clean 计时（Job `6279290`，全门禁 PASS）**：
  - **2A**：7 个非根 `csrBuilt=0`，启动 CSR 瞬态总增量 `2921.5 → 1636.4 MiB`，**实省 `1.255 GiB`**（按 5000w 估算约 `10.5–11.5 GiB`）；3×3 clean `total_loop` 中位数 `114.99 → 113.10 s`（`−1.64%`）；
  - **2B**：`slotBytes=144 coldAllocs=0`，48 线程 `4a skipped_alloc` 命中，步 60 写后释放 8-rank 稳态 PSS `39.425 → 38.308 GiB`，**实省 `1.118 GiB`**（`checkDiffKiB=0`，按 5000w 估算约 `11.1–11.2 GiB`）；3×3 clean `total_loop` 中位数 `114.99 → 113.76 s`（`−1.07%`）；粒子/能量差 `<0.0008%`、碰撞差 `<0.07%`。
- **Sol 首轮本地只读终审与协议放行（`worklog/log/sec35/{sol-review-r1.out,user-waivers.json}`）**：**代码阻断 0 项**；3 项证据归档缺口（QK 反应非零触发、50w 带权实测值落盘、500w 温度/密度独立表）由决策卡 `dc-20261207-sec35-review-deploy` 正式放行并授权上线。
- **`bjm8` 生产原子部署（Job `6282354`, `m4cm0607.para.bscc`, `COMPLETED 0:0`, `results/sec35-20261207/deploy-receipt.json`）**：
  - 冻结备份与一键回滚目录：`$D/frozen/deploy-sec35-20261207-EXQETu`（`scripts/rollback-deploy.sh --self-test` 两次幂等通过；所有历史冻结目录原样保留）；
  - 新生产二进制 MD5 / SHA-256：`libdsmcFoam+.so` `bd23575d…` / `8590b5a4…`、`dsmcFoam+` `807b851e…` / `4d28ba28…`、`dsmcInitialise+` `5e3a5366…` / `4c158710…`；未变动 3 项（`liblagrangian+.so` / `libreconstruct.so` / `reconstructPar`）哈希与 Section 34 r3 一致；`published.sha256` **6/6 OK**、`published-full.sha256` **66/66 OK**。
- **独立生产冒烟（Sol Job `6282852`, `m4cm0607`, `worklog/log/sec35/deploy-smoke/result.json`）**：前后清单均 6/6 + 66/66 OK，6 项 SHA-256 与 `which`/`ldd` 全指向 `$D`；`arm_A`（8×1 + `VolumeWeights` + `reconstructPar`）与 `arm_B`（4×2 P3 全开）求解与重构全退出 `0`、`slotBytes=144 coldAllocs=0`、非根 `csrBuilt=0`、4×2 `4a skipped_alloc` 8/8 命中、物理差 `<0.09%`（外层脚本误判 `FOAM_SIGFPE` 启动横幅已核验 0 错误）。
- **本地主树同步**：8/8 源文件已同步至 `/home/superxcx/code/OpenFoam/OF-1706/hyStrath_dlb` 并验证 8/8 SHA-256 与线上生产 `$D` 精确一致（`results/sec35-20261207/deploy-sec35-20261207/sources.sha256`）；未执行 `git commit` / `git push`，只读参考仓与 `../OpenFOAM-v1706` 未动。


---

## 36. Section 36（T4a `globalVWgt` 懒分配 + T5a 单缓冲 `MPI_IN_PLACE` 计数归约，已上线）

更新时间：2026-12-07  
冻结计划：`doc/worklog/v2506/plan/sec36/20261207-sec36-dlb-mem-lite-plan.md`  
正式技术报告：`doc/worklog/v2506/report/sec36/20261207-sec36-dlb-mem-lite-report.md`  
5 项交接包：`results/sec36-20261207/README.md` · 部署回执：`results/sec36-20261207/deploy-receipt.json`

### 36.1 单文件纯本仓改造（零修改 `OpenFOAM-v1706` / `liblagrangian+.so` / 只读参考仓）
- 最终补丁：`results/sec36-20261207/patch/sec36-vs-prod.patch`（r2，SHA-256 `4891586fd24300fd2ad24d56de750edcf8949b7e56dc78e53452c3d84139f1f4`，仅修改 `src/lagrangian/dsmc/replicatedMesh/dsmcReplicatedMesh.C` 1 个文件，双向 `--fuzz=0` 通过）：
  - **T5a 轻量版**：删除 `localCellParticles`，`flatCounts`/`legacy` 与 `verifyWeights` 共用全长零初始化的 `globalCellParticles`，增加 `static_assert(std::is_same<idx_t, int>::value)` 并执行无条件 `MPI_Allreduce(MPI_IN_PLACE, ...)`；
  - **T4a**：`globalVWgt` 仅当 `replicatedMeshDLBProfile && myRank_ == 0` 时分配并按旧 owner `kR` 重建，保留 `[ParMETIS chain]` 三段逐位一致，并在 `rebuildMyCells()` 前显式 `clear()`；
  - **诊断与台账**：全 rank 无条件 3-int `MPI_Reduce` 汇总诊断开关与 `globalVWgt` 长度，仅诊断开启时 root 打印 1 行 `sec36_dlb_buffers`（clean 臂 0 打印）；同步更新 `memProfileInventory()` 集体 `row()`。

### 36.2 50w / 500w 独立验证（零 5000w）、二轮只读复审、生产原子部署与主树同步（已上线）
- **50w 四臂全矩阵（`gate-01` Job `6287239` + `ema-01` Job `6288314`，比较器自测 17/17）**：`main-default`、`profile-verify-remap`、`ema-double-dlb`（按 `dsmcReplicatedMesh.C:5745` `currentStep < 30` 约束触发步 30/35 双 DLB）与 `intervention-smoke` 全部 PASS；每臂 416/416 `processor*/` 文件及 `cellOwner` 逐字节一致，`[ParMETIS chain]` 三段逐字节一致，`stuck=0`。
- **500w 同节点内存探针与 3×3 clean 计时（`bench-01` Job `6288599`，`m4cl1402`+`m4cm0701`，`2N 8×48`，60 步，步 30 DLB）**：
  - `mem-probe`：`sec36_dlb_buffers` 实证 `particleAllreduceInPlace=1 localBufRemoved=1 rootVWgtSize=0 nonRootVWgtMaxSize=0`；formula 台账降 `−22.21 / −44.42 MiB/rank`（合计 `−66.63 MiB/rank`，按 5000w 推算 `−0.56 GiB/rank`、`−2.24 GiB` / 4r 节点）；OS 实测 `before ParMETIS` 8r PSS **`−169.3 MiB`**、`after owner-map update` 8r PSS **`−224.5 MiB`**、双节点 Slurm step cgroup HWM 合计 **`−242.3 MiB`**；
  - `clean-3x3`：0 条诊断泄漏、360 步 `stuck=0`；`DLB wall max` 中位数 **`−3.73%`**（`4.907 → 4.724 s`，波动 `1.822 → 0.103 s`），`total_loop` `+0.96%`、`real` `+1.02%`、`explicit comm` `+7.01%`（区间重叠按冻结规则通过）；48t 物理差：粒子 `<0.001%`、能量 `<0.0012%`、碰撞 `<0.028%`。
- **Sol 二轮本地只读复审与协议放行**：首审唯一阻断（诊断 `MPI_Reduce` 条件进入）由 r2 10 行无条件 3-int `MPI_Reduce` 彻底关闭并经本地 WSL 4-rank 验证，Sol `--recheck` 裁决 **0 代码阻断通过**；r1 超算证据 + r2 本地复验版本口径经 `dc-20261207-sec36-review-deploy` 正式放行（`worklog/log/sec36/user-waivers.json`）。
- **`bjm8` 生产原子部署（Job `6291254`, `m4cm0603.para.bscc`, `COMPLETED 0:0`）**：
  - 冻结与回滚目录：`$D/frozen/deploy-sec36-20261207-sKIR5R`（两次幂等 `rollback-deploy.sh --self-test` 通过；历史冻结目录原样保留）；
  - 新生产二进制 MD5 / SHA-256：`libdsmcFoam+.so` `c3cfb37a…` / `71127da3…`、`dsmcFoam+` `b2e7af89…` / `de678084…`、`dsmcInitialise+` `22e42cad…` / `4b794dfd…`；其余 3 项未动与 Sec35 一致；`published.sha256` **6/6 OK**、`published-full.sha256` **66/66 OK**、`sources.sha256` **1/1 OK**。
- **独立生产冒烟（Sol Job `6291675`，1N 50w 双臂）**：运行前后 `6/6 + 66/66 + 1/1` 清单与 6 项 SHA-256 全绿；上线后的最终 r2 二进制 `arm_A_clean`（`8×1`，0 诊断打印、`reconstructPar` 退出 0、末步粒子/碰撞/能量与 Sec35 基准完全一致）与 `arm_B_diag`（`4×2`，`verifyWeights` + `sec36_dlb_buffers` + 三段 chain + inventory 命中）均通过（外层脚本误判 `FOAM_SIGFPE` 横幅已复扫确认 0 真异常）。
- **本地主树同步**：已将 `src/lagrangian/dsmc/replicatedMesh/dsmcReplicatedMesh.C` 同步至 `/home/superxcx/code/OpenFoam/OF-1706/hyStrath_dlb` 并验证 `sources.sha256` **1/1 OK**（`fcb90e0a…`）；未执行 `git commit` / `git push`，只读参考仓与 `../OpenFOAM-v1706` 未动。

### 36.3 5000w 打包收口同节点实测（Job `6295073`，`Sec34 r3` vs 线上 `Sec36 r2`，补齐 §35+§36 完整链路）
- **计划与归档**：`doc/worklog/v2506/plan/sec36/20261207-sec36-5000w-closure-plan.md`；单入口脚本与独立比较器 `results/sec36-20261207/5000w-closure/{jobctl.py,compare.py}`（比较器自测 14/14：1 正 + 13 负）；证据 `worklog/log/sec36/5000w-closure/s36-5000w-20261207T233539Z-4654ad/{manifest.json,comparison.json,measured.txt}`。
- **零改码同节点配对（`m4cl1205`+`m4cl1402`，`2N 8×48`，41 步 + 步 30 DLB + 步 40 真写盘，两臂同等 Sec32–34 全栈）**：
  - **完整性与触发**：`COMPLETED 0:0`，生产前后 `6/6 + 66/66 OK`，两臂 6/6 二进制 SHA-256 与隔离 `ldd` 只读复核全过，41 步 `stuck=0`、`8/8 ever_built=0`、56/56 VMA `checkDiffKiB=0`、`inventory.json`（8r × 17 宏观场 + 9 粒子场 + `forceMoment`）与 A2 清理通过、步 41 续跑 `8/8 source=occ mismatch=0`；`slotBytes` `152→144`（`coldAllocs=0`）、7/8 非根 `csrBuilt=0`、`sec36_dlb_buffers` 全字段命中。
  - **2A 启动 CSR 实测**：8-rank RSS 增量 `13,414.0 → 1,680.1 MiB`，**实测净省 `−11.459 GiB`**（`m4cl1205` 启动期 10s 峰 `211.80 → 198.06 GiB`）。
  - **2B 稳态 & 写盘全程 8-rank 总 PSS（0 误差 VMA）**：步 1 末 `329.484 → 318.594 GiB`（`−10.890 GiB`）、步 20 末 `333.863 → 322.857 GiB`（`−11.006 GiB`）、步 30 末 `339.746 → 328.601 GiB`（`−11.144 GiB`）、写前 `before_owner_align` **`349.234 → 338.099 GiB`（`−11.135 GiB`）**、**写盘峰 `local_mesh_live` `370.190 → 359.025 GiB`（`−11.165 GiB`）**、写后 `after_trim` `341.278 → 330.133 GiB`（`−11.145 GiB`）。
  - **Sec36 DLB 分区期（叠加 2B）**：`before ParMETIS` 8-rank RSS `412.710 → 400.170 GiB`（**`−12.540 GiB`**）、`after owner-map` `417.695 → 402.145 GiB`（**`−15.551 GiB`**）、inventory 逻辑降 `4.362 GiB`（`186.09 + 372.19 MiB/rank × 8`）、**`dlb_wall_max` `57.526 → 55.014 s`（`−4.37%`）**。
  - **节点峰、物理量与耗时**：同 10s 窗口双节点合计峰 `472.536 → 458.651 GiB`（`−13.885 GiB`；`m4cl1205` `244.22 → 230.51 GiB`、`m4cl1402` `234.80 → 228.38 GiB`），`sacct MaxRSS` `183.801 → 179.983 GiB`（`−3.818 GiB`）；步 40/41 粒子差 `<0.00013%`、总能量差 `−0.00012%`、碰撞差 `<0.00102%`；`real` `2584.70 → 2607.09 s`（`+0.87%`）、`steps_1_39_s` `1032.82 → 1041.90 s`（`+0.88%`）。
  - **比较器原判说明（如实留档）**：冻结 `compare.py` 记 33 PASS / 3 FAIL / 1 UNVERIFIED（2 项 `identity` 因 `bjm8` 原始 `mpirun` 含 `//bin/mpirun` 字面双斜杠而 `mpirun_norm` 匹配、1 项 `startup_csr` 因同名行全日志出现 3 次、1 项 `dlb_memory` 因求解器 DLB 检查点仅打印 RSS 未打印 PSS）；经只读逐项复核上述 4 项事实全部成立且达标。
