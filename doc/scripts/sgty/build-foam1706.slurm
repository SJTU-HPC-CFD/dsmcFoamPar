#!/bin/bash
#SBATCH -J foam1706-build
#SBATCH -p tyhcnormal
#SBATCH -N 1
#SBATCH -n 32
#SBATCH -o /work/home/acpovf0xmc/users/xiaochenxiang/software/logs/foam1706-build.%j.out
#SBATCH -e /work/home/acpovf0xmc/users/xiaochenxiang/software/logs/foam1706-build.%j.err
set -e
SG=/work/home/acpovf0xmc/users/xiaochenxiang
source $SG/software/scripts/modules.sh
mkdir -p "$SG/software/logs"
cd $SG/software
[ -d OpenFOAM-v1706 ] || tar xzf $SG/package/OpenFOAM-v1706-src.tar.gz
[ -d ThirdParty-v1706 ] || tar xzf $SG/package/ThirdParty-v1706-scotch.tar.gz
# The uploaded source tree carries the bjm8 setup: hardcoded Icc/INTELMPI
# and prebuilt wmake binaries linked against a newer glibc.  Normalise.
sed -i 's/^export WM_COMPILER=.*/export WM_COMPILER=${WM_COMPILER:-Gcc}/' OpenFOAM-v1706/etc/bashrc
sed -i 's/^export WM_MPLIB=.*/export WM_MPLIB=${WM_MPLIB:-SYSTEMOPENMPI}/' OpenFOAM-v1706/etc/bashrc
rm -rf OpenFOAM-v1706/wmake/platforms OpenFOAM-v1706/build OpenFOAM-v1706/platforms
# v1706 SYSTEMOPENMPI picks the LAST -L from `mpicc --showme:link`
# (hpcx reports /usr//lib last) -> would miss mpi.h.  Take the first -L.
sed -i 's#s/\\.\\*-L#s/-L#' OpenFOAM-v1706/etc/config.sh/mpi
rm -rf ThirdParty-v1706/platforms ThirdParty-v1706/scotch_6.0.3/tgt ThirdParty-v1706/scotch_6.0.3/lib
export WM_COMPILER=Gcc
export WM_MPLIB=SYSTEMOPENMPI
export FOAM_INST_DIR=$SG/software
source $SG/software/OpenFOAM-v1706/etc/bashrc
export WM_NCOMPPROCS=${SLURM_NTASKS:-32}
echo "WM_OPTIONS=$WM_OPTIONS"
echo "WM_CC=$WM_CC WM_CXX=$WM_CXX MPI_ARCH_PATH=$MPI_ARCH_PATH"
echo "=== ThirdParty: scotch + ptscotch ==="
cd $SG/software/ThirdParty-v1706 && ./Allwmake
echo "=== OpenFOAM-v1706 Allwmake -j $WM_NCOMPPROCS ==="
cd $SG/software/OpenFOAM-v1706 && ./Allwmake -j $WM_NCOMPPROCS
echo FOAM1706-BUILD-OK
