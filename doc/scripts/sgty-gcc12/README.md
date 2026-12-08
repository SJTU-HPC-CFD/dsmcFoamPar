# sgty (tylogin02) OpenFOAM-v1706 + hyStrath, gcc 12.2.0 + Intel MPI 2021.3

Layout (same organization as the earlier gcc-7 build):
    /work/home/acpovf0xmc/users/xiaochenxiang/
        package/   source archives
        software/  OpenFOAM-v1706, ThirdParty-v1706 (scotch), parmetis, scripts/, logs/
        DSMC/dsmcFoamPar/v1706/base, dlb-new

Toolchain (as instructed):
    module purge
    module load compiler/gcc/12.2.0
    module load mpi/intelmpi/2021.3.0
    module load compiler/cmake/3.23.3
WM_MPLIB=SYSTEMMPI with MPI_ROOT=/public/software/mpi/intelmpi/2021.3.0.
Build jobs use only `#SBATCH -n 32` (partition tyhcnormal, cluster schedules freely).

gcc-12 / glibc-2.17 porting fixes baked into the scripts:
- intelmpi module pulls Intel compiler include dirs into CPATH -> gcc picks
  Intel limits.h.  CPATH is set to $MPI_ROOT/include only (hyStrath needs
  mpi.h implicitly).  Order fixed: MPI_ROOT exported before CPATH.
- Intel MPI libs in $MPI_ROOT/lib/release (not lib/).
- gcc 12 rejects -march=native on these nodes ("CPU you selected does not
  support x86-64") -> stripped from METIS/ParMETIS gkbuild.cmake.
- glibc 2.17 needs siginfo_t: _GNU_SOURCE breaks METIS (string2 inline
  strdup macro vs metisbin.h declaration), so -D_POSIX_C_SOURCE=200809L.
- OpenFOAM-v1706 upstream gcc>=11 bugs patched in-tree:
  PackedListI.H void-operator= value return removed; PackedBoolList.{H,I.H,C}
  UList<bool> qualified as Foam::UList<bool>.
Previous gcc-7 (hpcx) script set is backed up in software/scripts/gcc7-backup/.

Build order:
    sbatch build-parmetis.slurm
    sbatch build-foam1706.slurm
    sbatch build-base.slurm
    sbatch build-dlb.slurm
    sbatch sgty_validate.sh     # tiny job: ldd + -help on a compute node
