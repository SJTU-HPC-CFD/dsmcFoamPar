# sgty (tylogin02) OpenFOAM-v1706 + hyStrath build environment

Layout (all under /work/home/acpovf0xmc/users/xiaochenxiang):

    package/                       uploaded source archives (see list below)
    software/
      OpenFOAM-v1706/              built (linux64GccDPInt32Opt, Gcc + openmpi-system)
      ThirdParty-v1706/            scotch 6.0.3 + pt-scotch built under platforms/
      parmetis/                    libGKlib.so libmetis.so libparmetis.so + headers
      scripts/                     this directory (env + slurm build scripts)
      logs/                        every build job's stdout/stderr
      src*/                        extracted third-party build trees

Toolchain (module based): compiler/devtoolset/7.3.1 (gcc 7.3.1),
mpi/hpcx/gcc-7.3.1 (mpirun/mpicc), compiler/cmake/3.15.6.
MPI_ROOT=/opt/hpc/software/mpi/hpcx/v2.11.0/gcc-7.3.1 (hpcx module does not set it).

Use:
    source software/scripts/env-of1706.sh   # OpenFOAM + parmetis only
    source software/scripts/env-base.sh     # + WM_PROJECT_USER_DIR=base
    source software/scripts/env-dlb.sh      # + WM_PROJECT_USER_DIR=dlb-new
    dsmcFoam+ -help

Build jobs (slurm, compute nodes; submit from software/scripts):
    sbatch build-parmetis.slurm     # GKlib -> METIS -> ParMETIS (shared)
    sbatch build-foam1706.slurm     # ThirdParty scotch/ptscotch + OpenFOAM Allwmake
    sbatch build-base.slurm         # unmodified upstream hyStrath (dsmcFoam+, dsmcInitialise+)
    sbatch build-dlb.slurm          # current dlb-new code
    sbatch build-base-clean.slurm   # from-scratch -j rebuild (base)
    sbatch build-dlb-clean.slurm    # from-scratch -j rebuild (dlb-new)

Notes / deviations
- Requested -n 64: the 64-core nodes (c-series) were all allocated; all builds ran
  with -n 32 on idle 32-core nodes.  To use 64 cores when c-nodes are free, submit
  the same scripts with `sbatch --ntasks=64` (scripts read $SLURM_NTASKS).
- The uploaded OpenFOAM-v1706 tree came from the bjm8 setup: etc/bashrc hardcoded
  WM_COMPILER=Icc / WM_MPLIB=INTELMPI, it contained prebuilt wmake binaries linked
  against a newer glibc, and etc/config.sh/mpi took the LAST -L from
  `mpicc --showme:link` (hpcx reports /usr//lib last).  build-foam1706.slurm
  normalises all three (gcc + SYSTEMOPENMPI + first -L).
- GKlib/METIS/ParMETIS install into lib64 by default on CentOS; builds pass
  -DCMAKE_INSTALL_LIBDIR=lib because METIS/ParMETIS CMakeLists hardcode
  ${GKLIB_PATH}/lib.
- "base" uses the pristine upstream hyStrath tree (v1706-compatible).  The
  hyStrath_xcx tree is the in-progress v2506 port and includes barycentric.H,
  which does not exist in OpenFOAM-v1706.
- Two gcc-portability edits were needed in dlb-new sources (harmless with icc):
  dsmcFastRng.H hex-float literal (rejected by gcc -std=c++11) and Cloud.C
  SFINAE helpers using string literals in template signatures.
