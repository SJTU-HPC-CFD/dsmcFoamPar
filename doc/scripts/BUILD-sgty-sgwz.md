# sgty / sgwz 编译环境配置说明

更新时间：2026-12-07
脚本源（仓库内，权威）：`doc/scripts/sgty-gcc12/`、`doc/scripts/sgwz/`
集群部署位置（两集群相同）：`/work/home/acpovf0xmc/users/xiaochenxiang/software/scripts/`

两套脚本目标一致：在无外网的国产集群上，用 gcc 12.2.0 + Intel MPI 2021.3.0
从源码构建 **OpenFOAM-v1706（含 scotch/ptscotch）→ ParMETIS → hyStrath base
（上游未改版）→ hyStrath dlb-new（当前代码）**，全部通过 slurm 提交到计算节点并行编译。

---

## 1. 总览

| 项目 | sgty | sgwz |
|---|---|---|
| 登录节点 | tylogin02 | login04 |
| 编译分区 | `tyhcnormal` | `wzacnormal` |
| 编译任务核数 | `#SBATCH -n 32`（不加 exclusive） | `#SBATCH -n 64`（不加 exclusive） |
| 计算节点 | 32/64 核 | 128 核 |
| 计算节点 glibc | 2.17 | 2.31（登录节点 2.17，不一致） |
| 历史 | 先有 gcc7 + hpcx 版本，现重建为 gcc12（旧脚本备份于远端 `gcc7-backup/`） | 仅 gcc12 版本 |

两集群共用的工具链（均按用户指定）：

```bash
module purge
module load compiler/gcc/12.2.0
module load mpi/intelmpi/2021.3.0
module load compiler/cmake/3.23.3
```

产物平台目录（`WM_OPTIONS`）：

```
linux64GccDPInt32Opt        # Gcc + 双精度 + Int32 + Opt
```

---

## 2. 目录布局

```
/work/home/acpovf0xmc/users/xiaochenxiang/
├── package/                        # 源码包（离线）
│   ├── OpenFOAM-v1706-src.tar.gz
│   ├── ThirdParty-v1706-scotch.tar.gz
│   ├── parmetis-src.tar.gz         # GKlib-master / METIS-master / ParMETIS-main
│   └── hyStrath_dlb-src.tar.gz
├── software/
│   ├── OpenFOAM-v1706/             # WM_PROJECT_INST_DIR，编译产物 platforms/linux64GccDPInt32Opt
│   ├── ThirdParty-v1706/           # scotch_6.0.3（串行+并行 ptscotch）
│   ├── parmetis/                   # 安装前缀：lib/ + include/{metis.h,parmetis.h}
│   ├── src/                        # ParMETIS 临时构建目录（每次重建会清空）
│   ├── scripts/                    # 本目录脚本副本（modules.sh、env-*.sh、build-*.slurm）
│   └── logs/                       # slurm 日志 <stage>.%j.out/.err
└── DSMC/dsmcFoamPar/v1706/
    ├── base/                       # 上游未修改 hyStrath
    └── dlb-new/                    # 当前仓库代码（含 DLB/replicatedMesh 等）
```

`base` 与 `dlb-new` 各自独立维护 `platforms/$WM_OPTIONS/{bin,lib}`，运行前通过
`env-base.sh` / `env-dlb.sh` 切换，互不覆盖。

---

## 3. 脚本清单与分层

| 脚本 | 作用 |
|---|---|
| `modules.sh` | module 加载 + MPI 环境变量（所有脚本的第一入口） |
| `env-of1706.sh` | OpenFOAM v1706 运行/编译环境（`WM_COMPILER`、`WM_MPLIB`、`FOAM_INST_DIR`、`PARMETIS_DIR`、`LD_LIBRARY_PATH`） |
| `env-base.sh` | 在 env-of1706 基础上把 `WM_PROJECT_USER_DIR` 指向 `.../base` |
| `env-dlb.sh` | 同上，指向 `.../dlb-new` |
| `build-parmetis.slurm` | 构建 GKlib → METIS → ParMETIS（shared） |
| `build-foam1706.slurm` | 构建 ThirdParty（scotch/ptscotch）+ OpenFOAM-v1706 |
| `build-base.slurm` | 编译上游 hyStrath base |
| `build-dlb.slurm` | 编译当前 dlb-new 代码 |
| `sgty_validate.sh` / `sgwz_validate.sh` | 计算节点冒烟验证（ldd + `-help`） |

调用链：`build-*.slurm → modules.sh → env-*.sh → OpenFOAM etc/bashrc`。
所有 slurm 脚本均 `set -e`，失败即中止；成功以末尾 `PARMETIS-OK` /
`FOAM1706-BUILD-OK` / `HYBASE-BUILD-OK` / `HYDLB-BUILD-OK` / `VALIDATE-OK` 为准。

---

## 4. MPI / 编译器环境（modules.sh）

```bash
module purge
module load compiler/gcc/12.2.0
module load mpi/intelmpi/2021.3.0
module load compiler/cmake/3.23.3

export MPI_ROOT=/public/software/mpi/intelmpi/2021.3.0
export CPATH="$MPI_ROOT/include"
export C_INCLUDE_PATH=""
export CPLUS_INCLUDE_PATH=""
export LIBRARY_PATH=""

export MPI_ARCH_FLAGS="-DOMPI_SKIP_MPICXX"
export MPI_ARCH_INC="-isystem $MPI_ROOT/include"
export MPI_ARCH_LIBS="-L$MPI_ROOT/lib/release -lmpi"
```

每一条都有明确原因（gcc12 移植时踩过的坑）：

1. **清空并重建 `CPATH`**：`mpi/intelmpi` 模块依赖 `compiler/intel-compiler`，会把
   Intel 编译器 / MKL / TBB 的 include 目录塞进 `CPATH`，gcc 12 会优先命中
   Intel 的 `limits.h` 而编译失败。这里只保留 `$MPI_ROOT/include`
   （hyStrath 的 `dsmcMasterInfo.H` 直接 `#include <mpi.h>`，需要它）。
   `C_INCLUDE_PATH`/`CPLUS_INCLUDE_PATH`/`LIBRARY_PATH` 一并清空，避免同类污染。
2. **`MPI_ROOT` 先于 `CPATH` 赋值**：早期脚本顺序写反导致 `CPATH="/include"`。
3. **`MPI_ARCH_LIBS` 指向 `lib/release`**：Intel MPI 2021.3 的 `libmpi.so`
   不在 `lib/` 而在 `lib/release/`。
4. **`-DOMPI_SKIP_MPICXX`**：不编译 Intel MPI 的 C++ 绑定，避免与
   OpenFOAM 自身类型/宏冲突。
5. **`-isystem` 而非 `-I`**：抑制 MPI 头文件的系统级警告。

OpenFOAM 使用 `WM_MPLIB=SYSTEMMPI`，即直接消费上述 `MPI_ARCH_*`，
不使用 OpenFOAM 自带的 MPI 封装。

---

## 5. OpenFOAM 环境（env-of1706.sh）

```bash
export WM_COMPILER=Gcc
export WM_MPLIB=SYSTEMMPI
export FOAM_INST_DIR=$SG_HOME/software
source "$FOAM_INST_DIR/OpenFOAM-v1706/etc/bashrc"

export WM_NCOMPPROCS=${WM_NCOMPPROCS:-${SLURM_NTASKS:-64}}
export PARMETIS_DIR="$SG_HOME/software/parmetis"
export LD_LIBRARY_PATH="$PARMETIS_DIR/lib:$FOAM_USER_LIBBIN:$FOAM_LIBBIN:\
$MPI_ROOT/lib/release:$MPI_ROOT/libfabric/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
```

- 源码树来自 bjm8，`etc/bashrc` 原本硬编码 `WM_COMPILER=Icc` /
  `WM_MPLIB=INTELMPI`；env 脚本与 `build-foam1706.slurm` 都会做幂等 `sed`，
  改为 `${WM_COMPILER:-Gcc}` / `${WM_MPLIB:-SYSTEMMPI}`，再显式导出 Gcc/SYSTEMMPI。
- `PARMETIS_DIR` 供 dlb-new 的 `Make/options` 使用；其 `lib/` 同时进入
  `LD_LIBRARY_PATH`（shared 库，运行期需要）。
- `MPI_ROOT/libfabric/lib` 为 Intel MPI 的 fabric 依赖路径。
- `env-base.sh` / `env-dlb.sh` 追加：

```bash
export WM_PROJECT_USER_DIR=$SG_HOME/DSMC/dsmcFoamPar/v1706/{base|dlb-new}
export FOAM_USER_LIBBIN=$WM_PROJECT_USER_DIR/platforms/$WM_OPTIONS/lib
export FOAM_USER_APPBIN=$WM_PROJECT_USER_DIR/platforms/$WM_OPTIONS/bin
export PATH="$FOAM_USER_APPBIN:$PATH"
export LD_LIBRARY_PATH="$FOAM_USER_LIBBIN:$LD_LIBRARY_PATH"
```

---

## 6. 四阶段构建

### 6.1 ParMETIS（build-parmetis.slurm）

```bash
tar xzf $SG/package/parmetis-src.tar.gz -C $SG/software/src
```

构建前对 `GKlib-master/conf/gkbuild.cmake`、`METIS-master/conf/gkbuild.cmake`、
`ParMETIS-main/conf/gkbuild.cmake` 打补丁：

| 补丁 | sgty | sgwz | 原因 |
|---|---|---|---|
| 去 `-Werror` | ✓ | ✓ | gcc12 新警告会被上游当成错误 |
| 去 `-march=native` | ✓ | — | sgty 节点上 gcc12 探测失败（`CPU you selected does not support x86-64`） |
| `-D_POSIX_C_SOURCE=200809L` | ✓ | — | sgty glibc 2.17 下 `siginfo_t` 需要 POSIX 扩展；`_GNU_SOURCE` 会激活 glibc `string2` 的 `strdup` inline 宏，与 `metisbin.h` 的 `extern strdup` 冲突 |

CMake 公共参数：

```
-DCMAKE_INSTALL_PREFIX=$SG/software/parmetis
-DCMAKE_BUILD_TYPE=Release
-DCMAKE_INSTALL_LIBDIR=lib          # 不用 lib64，保证 LD_LIBRARY_PATH 命中
-DSHARED=ON
```

构建顺序与依赖：

1. GKlib：`-DSHARED=ON`
2. METIS：`-DGKLIB_PATH=$PREFIX`
3. ParMETIS：`-DGKLIB_PATH=$PREFIX -DMETIS_PATH=$PREFIX
   -DCMAKE_C_COMPILER=mpicc -DMPI_INCLUDE_PATH=$MPI_ROOT/include`

并行度 `-j ${SLURM_NTASKS:-64}`（sgty 实际 32，sgwz 实际 64）。
验证输出 `software/parmetis/lib` 与 `include/metis.h`、`include/parmetis.h`，
打印 `PARMETIS-OK`。

### 6.2 OpenFOAM-v1706 + ThirdParty（build-foam1706.slurm）

```bash
[ -d OpenFOAM-v1706 ]    || tar xzf package/OpenFOAM-v1706-src.tar.gz
[ -d ThirdParty-v1706 ]  || tar xzf package/ThirdParty-v1706-scotch.tar.gz
```

1. 规范化 `etc/bashrc` 的编译器/MPI 默认值（见 §5）。
2. 清理源码包携带的 bjm8 旧构建产物：
   `OpenFOAM-v1706/{build,platforms,wmake/platforms}`、
   `ThirdParty-v1706/platforms`、`scotch_6.0.3/{tgt,lib}`。
3. 导出 `WM_COMPILER=Gcc`、`WM_MPLIB=SYSTEMMPI`、`FOAM_INST_DIR`，
   source `etc/bashrc`，`WM_NCOMPPROCS=$SLURM_NTASKS`。
4. `ThirdParty-v1706/Allwmake`：构建 scotch 6.0.3 与并行 ptscotch
   （decomposePar 等标准 OpenFOAM 并行路径需要）。
5. `OpenFOAM-v1706/Allwmake -j $WM_NCOMPPROCS`。

产物：`OpenFOAM-v1706/platforms/linux64GccDPInt32Opt/`，打印 `FOAM1706-BUILD-OK`。

### 6.3 hyStrath base / dlb-new（build-base.slurm、build-dlb.slurm）

```bash
source env-base.sh    # 或 env-dlb.sh
cd $WM_PROJECT_USER_DIR
[ -d src ] || tar xzf package/hyStrath_dlb-src.tar.gz
J=${SLURM_NTASKS:-64}
wmake -j $J src/lagrangian/basic
wmake -j $J src/lagrangian/molecularDynamics/general
# 仅 dlb-new：
wmake -j $J src/parallel/decompose/decompose
wmake -j $J src/lagrangian/dsmc
wmake -j $J applications/solvers/discreteMethods/dsmc/dsmcFoam+
wmake -j $J applications/utilities/preProcessing/dsmc/dsmcInitialise+
```

- 依赖顺序固定：basic → molecularDynamics/general → dsmc → 应用；
  `decompose` 仅 dlb-new 需要（DLB/复分解相关工具链）。
- 两个树可并行提交（同一 OpenFOAM 前缀只读，互不冲突）。
- 产物：`platforms/linux64GccDPInt32Opt/bin/{dsmcFoam+,dsmcInitialise+}`。
- 实际部署时 `src/` 由本地仓库同步（`hyStrath_dlb-src.tar.gz` 仅作首次兜底）。

构建顺序总览：

```
build-parmetis.slurm
        ↓（ParMETIS 头文件/库）
build-foam1706.slurm
        ↓（libOpenFOAM、scotch/ptscotch）
build-base.slurm   build-dlb.slurm     # 两者可并行
        ↓
sgty_validate.sh / sgwz_validate.sh
```

---

## 7. 源码补丁清单

### 7.1 OpenFOAM-v1706 树（gcc ≥ 11 上游问题）

| 文件 | 改动 |
|---|---|
| `etc/bashrc` | `WM_COMPILER`/`WM_MPLIB` 改为可覆盖的 `${VAR:-Gcc}` / `${VAR:-SYSTEMMPI}` |
| `src/OpenFOAM/containers/Lists/PackedList/PackedListI.H` | 删除 `void const_iterator::operator=` 里的 `return *this;`（void 函数返回值） |
| `src/OpenFOAM/containers/Lists/PackedList/PackedBoolList.H/.I.H/.C` | `UList<bool>` 显式限定为 `Foam::UList<bool>`（否则命中私有基类 `UList<unsigned int>` 的名字） |
| `etc/config.sh/mpi`（可选） | `SYSTEMOPENMPI` 取第一个 `-L` 作为 libDir。当前用 `SYSTEMMPI`，此补丁为 SYSTEMOPENMPI 备用 |

### 7.2 dlb-new 源码（已含在仓库当前 HEAD）

| 文件 | 改动 |
|---|---|
| `src/lagrangian/dsmc/dsmcFastRng.H` | `0x1.0p-53` 十六进制浮点字面量改为十进制 `1.1102230246251565e-16`（gcc `-std=c++11` 不接受 hex float） |
| `src/lagrangian/basic/Cloud/Cloud.C` | 模板 SFINAE helper 改为普通 `inline bool` 函数（gcc 不允许字符串字面量参与模板签名推导） |

base 树为上游未修改代码；dlb-new 树为当前仓库代码，两者编译目标一致，
仅 dlb-new 额外编译 `src/parallel/decompose/decompose`。

---

## 8. sgty 与 sgwz 的差异汇总

| 差异点 | sgty | sgwz |
|---|---|---|
| 分区 | `tyhcnormal` | `wzacnormal` |
| 编译核数 | 32 | 64 |
| ParMETIS `-march=native` | 移除 | 保留 |
| ParMETIS CFLAGS | `-D_POSIX_C_SOURCE=200809L` | 无 |
| glibc（计算节点） | 2.17 | 2.31 |
| 二进制运行位置 | 登录/计算节点均可（同 glibc） | **只能在计算节点运行**（登录节点 glibc 2.17，二进制依赖 2.31） |
| 验证方式 | `sgty_validate.sh` | `sgwz_validate.sh`（必须 sbatch 到计算节点） |

其余脚本（modules/env/build-foam1706/build-base/build-dlb）除分区与核数外完全一致。

---

## 9. 提交与使用

登录后（脚本已同步到 `software/scripts/`）：

```bash
ssh sgty      # 或 ssh sgwz
cd /work/home/acpovf0xmc/users/xiaochenxiang/software/scripts

sbatch build-parmetis.slurm
# 等 PARMETIS-OK
sbatch build-foam1706.slurm
# 等 FOAM1706-BUILD-OK（sgty 实测约 67 分钟）
sbatch build-base.slurm
sbatch build-dlb.slurm
# 等 HYBASE-BUILD-OK / HYDLB-BUILD-OK
sbatch sgty_validate.sh       # sgwz 用 sgwz_validate.sh

squeue -u $USER
tail -f ../logs/foam1706-build.<jobid>.out
```

日常使用：

```bash
source /work/home/acpovf0xmc/users/xiaochenxiang/software/scripts/env-dlb.sh
which dsmcFoam+          # 应指向 DSMC/dsmcFoamPar/v1706/dlb-new/platforms/.../bin
which mpirun             # 应来自 intelmpi/2021.3.0
dsmcFoam+ -help
```

验证脚本判定标准：两个树 `ldd` 输出 `missing=0`、`-help` 返回 0
（sgty 版还显式打印 rc），最后打印 `VALIDATE-OK`。

---

## 10. 维护注意

1. **仓库脚本为权威**：远端 `software/scripts/` 是副本，修改后需重新上传；
   两集群目录内容基本一致，仅分区/核数/ParMETIS CFLAGS 不同。
2. **只改代码时**只需重跑 `build-dlb.slurm`；OpenFOAM/ParMETIS 无需重建。
3. **彻底重编**：删除 `$WM_PROJECT_USER_DIR/platforms` 与各 `Make/*.dep`
   （历史上有 `.dep` 损坏导致 wmake 静默空转的案例），再跑构建脚本。
4. **sgwz 不要在登录节点运行二进制**（glibc 不匹配），一律 sbatch 到计算节点。
5. sgty 远端 `software/scripts/` 还留有 gcc7 时代的
   `build-*-clean.slurm`、`parmetis2/3/4.sh` 等历史文件，未参与当前流程；
   原 gcc7/hpcx 整套脚本备份在 `software/scripts/gcc7-backup/`。
6. 两集群均无外网，所有源码包必须预先放在 `package/`；脚本不会联网下载。

---

## 11. 已验证结果

sgty（gcc12 重建，2026-12）：

| 阶段 | slurm 作业 | 结果 |
|---|---|---|
| ParMETIS | 11024083 | COMPLETED，`PARMETIS-OK` |
| OpenFOAM-v1706 | 11023808 | COMPLETED（01:07:25），`FOAM1706-BUILD-OK` |
| hyStrath base | 11024459 | COMPLETED，`HYBASE-BUILD-OK` |
| hyStrath dlb-new | 11024460 | COMPLETED，`HYDLB-BUILD-OK` |
| 冒烟验证 | 11024476 | COMPLETED，`missing=0`、rc=0、`VALIDATE-OK` |

sgwz（gcc12，2026-11/12）：四阶段均 COMPLETED 并打印对应 OK 标记，
`sgwz_validate.sh` 在计算节点验证通过。
