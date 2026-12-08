#!/bin/bash
#SBATCH -J hydlb-build
#SBATCH -p tyhcnormal
#SBATCH -N 1
#SBATCH -n 32
#SBATCH -o /work/home/acpovf0xmc/users/xiaochenxiang/software/logs/hydlb-build.%j.out
#SBATCH -e /work/home/acpovf0xmc/users/xiaochenxiang/software/logs/hydlb-build.%j.err
SG=/work/home/acpovf0xmc/users/xiaochenxiang
set -e
source $SG/software/scripts/env-dlb.sh
cd $WM_PROJECT_USER_DIR
[ -d src ] || tar xzf $SG/package/hyStrath_dlb-src.tar.gz
echo "=== lagrangian/basic ===";   wmake src/lagrangian/basic
echo "=== molecularDynamics ===";  wmake src/lagrangian/molecularDynamics/general
echo "=== decompose (libdecompose) ==="; wmake src/parallel/decompose/decompose
echo "=== lagrangian/dsmc ===";    wmake src/lagrangian/dsmc
echo "=== dsmcFoam+ ===";          wmake applications/solvers/discreteMethods/dsmc/dsmcFoam+
echo "=== dsmcInitialise+ ===";    wmake applications/utilities/preProcessing/dsmc/dsmcInitialise+
echo HYDLB-BUILD-OK
