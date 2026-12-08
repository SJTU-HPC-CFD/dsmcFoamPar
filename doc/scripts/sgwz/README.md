# sgwz (login04) OpenFOAM-v1706 + hyStrath build environment

Mirror of the sgty layout, same directory organization:
    /work/home/acpovf0xmc/users/xiaochenxiang/
        package/   source archives
        software/  OpenFOAM-v1706, ThirdParty-v1706 (scotch), parmetis, scripts/, logs/
        DSMC/dsmcFoamPar/v1706/base, dlb-new

Toolchain (as instructed):
    module purge
    module load compiler/gcc/12.2.0
    module load mpi/intelmpi/2021.3.0
    module load compiler/cmake/3.23.3
WM_MPLIB=SYSTEMMPI with MPI_ROOT=/public/software/mpi/intelmpi/2021.3.0
(MPI_ARCH_FLAGS/INC/LIBS exported in scripts/modules.sh).

Build order:
    sbatch build-parmetis.slurm   # -Werror stripped: gcc 12 emits new warnings
    sbatch build-foam1706.slurm   # scotch/ptscotch + OpenFOAM Allwmake -j
    sbatch build-base.slurm       # upstream unmodified hyStrath
    sbatch build-dlb.slurm        # current dlb-new code

Note: at submit time the partition was saturated by the account's own
zxy_* production jobs (1280 cpus, ~9 days left, priority 9999 vs 1096),
so the build jobs waited in queue pending Priority.  They run when the
scheduler admits them; the watcher script submits base/dlb afterwards.

Gcc-12 portability notes carried over from the sgty build:
- OpenFOAM tree normalised from bjm8's Icc/INTELMPI hardcodes to Gcc/SYSTEMMPI.
- ParMETIS/GKlib/METIS built shared, installed into lib/ (not lib64).
- dlb-new sources already carry the two gcc portability edits
  (dsmcFastRng hex float, Cloud.C SFINAE helpers).

## gcc-12 porting notes (encountered during this build)

1. mpi/intelmpi module depends on compiler/intel-compiler and prepends Intel
   compiler/MKL/TBB include dirs to CPATH -> gcc picks Intel's limits.h and
   fails.  modules.sh clears CPATH and re-adds only $MPI_ROOT/include
   (hyStrath's dsmcMasterInfo.H includes mpi.h without -I).
2. Intel MPI's libmpi.so lives in $MPI_ROOT/lib/release (not lib/):
   MPI_ARCH_LIBS="-L$MPI_ROOT/lib/release -lmpi".
3. OpenFOAM-v1706 upstream bugs rejected by gcc >= 11, patched in-tree:
   - containers/Lists/PackedList/PackedListI.H: value-return from void
     const_iterator::operator= removed.
   - PackedBoolList.{H,I.H,C}: unqualified UList<bool> resolves to the
     private base UList<unsigned int> name -> qualify as Foam::UList<bool>.
4. Login node is glibc 2.17 while wzacnormal compute nodes are glibc 2.31:
   binaries built on compute nodes run there but NOT on the login node.
   Validate with a tiny sbatch job (see scripts/sgwz_validate.sh).
