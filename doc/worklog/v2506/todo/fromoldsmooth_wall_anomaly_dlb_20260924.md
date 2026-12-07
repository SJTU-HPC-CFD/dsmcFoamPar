# 500wcell-fromoldsmooth 壁面数据 0.15 尖峰归因 + 表面数据交付 2026-09-24

算例：`ocm-moss3d/500wcell-fromoldsmooth`（4.53M cells，Part58 壁面，
36 ranks，run 4799483 fresh start t=5e-6 → 0.2，deltaT 5e-6，
writeInterval 10000 步 → 0.05/0.1/0.15/0.2）。

## 1. 交付物

- 远程重建：0.05/0.1/0.15 原缺失，`reconstructPar -noLagrangian -time <t>` 补齐
- 四时刻子午面提取（patch=Part58，35424 面中 z=0 带 720 面，x≥0,y≥0,|z|≤0.065）：
  - 远程：`meridian_out/part58_meridian_{0.05,0.1,0.15,0.2}.dat`
  - 本地：`tmp/fromoldsmooth_meridian/`
  - 场命名变体（qmixture/taumixture/pmixture 无下划线 + UMean_mixture）：
    提取脚本 `tmp/part58_meridian_extract.py`（14 列场全加载）
- 三时刻平均：`part58_meridian_avg_0.1_0.15_0.2.dat`（36 列 = 原始 + stderr
  + smoothed + nSmoothFaces；平滑后邻域残差中位 0.05%、p90 0.84%）

## 2. 异常发现：0.15 壁面量整体 ×2.08

| 量 | 0.05 | 0.1 | 0.15 | 0.2 |
|---|---:|---:|---:|---:|
| 驻点 qwall [W/m²] | 22659 | 20434 | **42631** | 31366 |
| 日志 force.x [N] | 246.0 | 225.4 | **469.5** | 344.9 |
| force/真值 | 1.09 | 1.00 | **2.08** | 1.53 |

关键特征：

- **全子午线均匀 ×2.08**（驻点与远场 y>1m 完全同步，rhoN 比值逐 y 恒 2.08）
- **所有壁面量同倍数**（q/p/tau/rhoN/fD→force/Ch/Cp——Ch=q/qInf 恒成立，
  qInf=50467 W/m² 与 forceMoment 文件一致，系数定义无问题）
- **0.2 部分回落（×1.53）**——污染随窗口重新填充被稀释的模式

## 3. 排除物理瞬变（决定性证据）

| 检验 | 结果 |
|---|---|
| 体积场 rhoNmixture 均值（30 万 cell 采样） | 0.1: 9.8415e18 / 0.15: 9.8414e18（相同） |
| dsmcNMeanmixture 均值 | 4.9591 / 4.9591 / 4.9591（三时刻相同） |
| 瞬时 dsmcNmixture 均值 | 5.178 / 5.174 / 5.177（相同） |
| 全域粒子数（日志） | 172.489M / 172.484M / 172.490M（恒定） |
| Total energy（日志） | 20568.56 / 20568.82 / 20568.74（恒定） |

流场完全稳态；翻倍只出现在**壁面测量侧**（dsmcVolFields 的 BF_ 累计器
及其派生量、forceMoment 积分）。

## 4. 触发事件定位：DLB 真实迁移

4799483 的 DLB 时间线（`Phase C auto DLB complete`）：

- #1–#8：t=0.0005–0.004（早期瞬态，0.05 写之前）
- **#9–#11：t=0.101–0.102（0.1 写之后、0.15 写之前）** ← 异常窗口
- #9 实际迁移 **305,566 / 4,527,710 cells（6.7%）**，remap saved 4.04M

对照 case（500wcell-1bparticle，run 4787191，restart 自 0.05）：

- DLB #1–#3 在 t=0.0505–0.0515，但只改变 **46/75/121 cells**（无效级）
- 0.1 输出 force 228.8 vs 0.05 写 232.3（比值 0.985）——**无异常**

结论：**无效 DLB（cells changed ≈ 0）不触发异常；真实迁移 DLB（6.7%）
触发壁面累计器污染**。

## 5. 机制分析（2026-09-24 二次核查：定量闭合 ✓）

涉及代码（dsmcVolFields.C）：

- `initOwnedStorage()`（L2504-2528）：ownerVersion 变化（每次 nChanged>0
  的 DLB，含 futile 级）→ `nTimeSteps_ = 0` + owned cum 数组清零重分配
  ——只涉及 per-cell 累计器
- **BF_ 壁面累计器（per-face 全网格）只在 resetAtOutput 块（L5884）和
  resetField()（L6192，仅 mesh topo 变化经 autoMap，replicated DLB 不
  触发）清零——initOwnedStorage 不碰它**
- `resetAtOutputUntilTime 0.05`：0.05 输出后 resetAtOutput=false，
  无再同步机会
- 输出时 sumReduceFieldList 跨 rank 求和正确重组历史（旧 owner 的
  pre-DLB hit 不丢）→ 分子=完整窗口、分母=DLB 后窗口，错位如下表

**本质是 M4 回归**：pre-M4 全尺寸数组+输出求和设计下分子分母窗口天然
一致，DLB 无害；M4 改 owned 尺寸+窗口重启时只重启了体积场一侧。
（初版记录的"预测 ×20 vs 观测 ×2.08 矛盾"是换算错误：0.102→0.15 为
9600 步而非 960 步。）

### 定量验证（deltaT=5e-6，writeInterval=10000 步；DLB #8@step800，
### #9-11@step20200-20400）

fromoldsmooth（4799483，force.x 基准 225.372 N @0.1）：

| 时刻 | BF_ 分子窗口 | 分母窗口 | 预测 | 观测 | 偏差 |
|---|---|---|---|---|---|
| 0.05 | [0,0.05]=10000 | [0.004,0.05]=9200 | 1.0870 | 1.0915 | 0.4%(瞬变) |
| 0.1 | 10000 | 10000 | 1.000 | 1.000 | — |
| 0.15 | 20000 | 9600 | 2.0833 | 2.0825 | 0.04% |
| 0.2 | 30000 | 19600 | 1.5306 | 1.5302 | 0.02% |

对照 1bparticle（4787191，restart@0.05，DLB #1-3@0.0505-0.0515）：

| 时刻 | 预测 | 观测 | 偏差 |
|---|---|---|---|
| 0.15/0.1 | 0.9848 | 0.9848 | 0.003% |
| 0.2/0.1 | 0.9798 | 0.9799 | 0.007% |

修正后 1bparticle 真实力 = 225.33/225.41/225.32 N（0.04% 带宽）——
表观 3% 力下降完全是本 bug，流场完美定常。

## 6. 影响与修正系数

**fromoldsmooth 只有 0.1 干净**（0.05 也被 DLB #1-8 污染 +8.7%）。
修正系数（乘已写出的壁面值）：

| 时刻 | fromoldsmooth | 1bparticle |
|---|---|---|
| 0.05 | ×0.920 | — |
| 0.1 | ×1.000 | ×0.970 |
| 0.15 | ×0.480 | ×0.985 |
| 0.2 | ×0.6533 | ×0.990 |

- 修正后 fromoldsmooth 力序列 226.3/225.4/225.3/225.3 N（定常）
- 1bparticle 已交付数据 0.1/0.15/0.2 分别 +3.1%/+1.5%/+1.0%
  （此前报告的跨窗口散布 1.07% 主要是本 bug 而非 Poisson 噪声）
- 平均文件 avg_0.1_0.15_0.2：fromoldsmooth 版不可用（+37% 偏差）；
  1bparticle 版约 +1.9%
- 修复：initOwnedStorage 窗口重启分支同步清零全部 BF_ 累计器
  （保持"分子分母同窗"不变量；代价与体积场窗口重启一致）

### 遗留（次要，未闭合）

驻点面（x<0.01, y≈0.03）rhoN 修正后仍偏低 12-24%（隐含窗口 3/4 真实
数通量比窗口 2 低 24%），同面 q/p/tau 修正后完美定常、远场 rhoN 精确
吻合——局部"数通量降、动量/能量通量不变"的二次效应，与主机制无关
（全局力 0.02% 吻合），待单独排查。

## 8. 修复与本地验证（2026-09-24）

### 修复内容

`dsmcVolFields.C::initOwnedStorage()` 窗口重启分支（`nTimeSteps_ = 0.0`
之后）新增 BF_ 壁面累计器同步清零：

- 11 个 mixture 级 List：rhoNBF_/rhoMBF_/linearKEBF_/momentumBF_/
  ErotBF_/zetaRotBF_/qBF_/fDBF_/zetaVibBF_/rhoNIntBF_/rhoNElecBF_
- 6 个 species 级：speciesRhoNBF_/speciesMccBF_/speciesEvibBF_/
  speciesTvibBF_/speciesZetaVibBF_/speciesEelecBF_ + speciesEvibModBF_
  （speciesTvibBF_/speciesZetaVibBF_ 为派生量，清零无害且与
  resetAtOutput 块行为一致）

语义：保持"分子分母同窗"不变量——DLB 窗口重启对体积场与壁面场同时
生效。代价与体积场窗口重启一致（每次真实 DLB 后壁面平均窗口重新积累）。
触发条件与 initOwnedStorage 相同（ownerVersion 变化），resetAtOutput
默认模式（每次输出清零）不受影响。

### 验证 1：zb mpi4omp2 300 步物理回归（log.fix-bf-20260924）

| 门 | 结果 |
|---|---|
| End main / stuck=0 / 无 fatal | ✓ |
| particles 1,957,804 vs 基线 1,958,259 | -0.023%（噪声带内） |
| Total energy 1.96159e-3 vs 1.96221e-3 | -0.032%（噪声带内） |
| DLB #2 改变 49% cells（重路径） | 无崩溃 ✓ |

### 验证 2：DLB+输出联合（log.fix-bf-output-20260924）

配置：endTime 2.2e-5（331 步），writeInterval 5e-6（4 个输出），
resetAtOutputUntilTime 5e-6（后 3 个输出为累积模式），DLB #1@t=9.96e-6
（7469 cells, 12.4%）、#2@t=1.66e-5（2673 cells, 4.5%）。

全局壁面力 force.x 序列（同一组面，最干净的指标）：

```
0.02682 / 0.02273 / 0.02215 / 0.02118  （平滑单调下降 = 流场发展）
```

无修复时的预测污染：out3 +19%（150/126 窗口比）、out4 +341%（225/51）。
实测无任何 DLB 跳变。BCWall 面均值 qwall 同样平滑（588k/305k/281k/252k，
无修复时 out4 预期 +341%）。

**修复验证 PASS。** 验证后 zb case 配置已恢复原状（controlDict/
fieldPropertiesDict），processor 目录与临时输出保留在
log.fix-bf-*-20260924 供追溯。

### 后续

- 超算 fromoldsmooth/1bparticle 复跑可用修复后库（需重新部署
  libdsmcFoam+.so）；已交付数据按 §6 系数修正或以干净时刻为准
- 驻点 rhoN 二次效应（§6 遗留）待单独排查

## 7. 关联

- 前序交付：500wcell-1bparticle 四时刻 + 平均
  （`tmp/500w_meridian/`，**0.1/0.15/0.2 需按 §6 系数修正**，或以
  0.05 时刻为基准）
- M4 owned-storage 重构（memory_opt.md）与本 bug：
  **initOwnedStorage 的窗口重启语义是 M4 引入的回归源**——DLB 后体积场
  窗口重启但壁面 BF_ 未同步。修复时应把 BF_ 纳入同一重启语义。
  pre-M4 代码不受影响（全尺寸数组+输出求和，窗口天然一致）。
