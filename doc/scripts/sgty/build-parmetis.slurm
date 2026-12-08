#!/bin/bash
#SBATCH -J parmetis-build
#SBATCH -p tyhcnormal
#SBATCH -N 1
#SBATCH -n 32
#SBATCH -o /work/home/acpovf0xmc/users/xiaochenxiang/software/logs/parmetis-build.%j.out
#SBATCH -e /work/home/acpovf0xmc/users/xiaochenxiang/software/logs/parmetis-build.%j.err
SG=/work/home/acpovf0xmc/users/xiaochenxiang
set -e
source $SG/software/scripts/modules.sh
PREFIX=$SG/software/parmetis
SRC=$SG/software/src
mkdir -p "$SRC" "$PREFIX" "$SG/software/logs"
tar xzf $SG/package/parmetis-src.tar.gz -C "$SRC"
J=${SLURM_NTASKS:-32}
cd $SRC/GKlib-master
make config prefix=$PREFIX
make -j $J && make install
cd $SRC/METIS-master
make config shared=1 prefix=$PREFIX gklib_path=$PREFIX
make -j $J && make install
cd $SRC/ParMETIS-main
make config shared=1 prefix=$PREFIX gklib_path=$PREFIX metis_path=$PREFIX
make -j $J && make install
echo PARMETIS-BUILD-OK
