#!/bin/bash
#SBATCH -J hybase-build
#SBATCH -p tyhcnormal
#SBATCH -N 1
#SBATCH -n 32
#SBATCH -o /work/home/acpovf0xmc/users/xiaochenxiang/software/logs/hybase-build.%j.out
#SBATCH -e /work/home/acpovf0xmc/users/xiaochenxiang/software/logs/hybase-build.%j.err
set -e
SG=/work/home/acpovf0xmc/users/xiaochenxiang
source $SG/software/scripts/env-base.sh
cd $WM_PROJECT_USER_DIR
rm -rf src applications
tar xzf $SG/package/hyStrath-upstream-src.tar.gz
echo "=== lagrangian/basic ==="
wmake src/lagrangian/basic
echo "=== molecularDynamics/general ==="
wmake src/lagrangian/molecularDynamics/general
echo "=== lagrangian/dsmc ==="
wmake src/lagrangian/dsmc
echo "=== dsmcFoam+ ==="
wmake applications/solvers/discreteMethods/dsmc/dsmcFoam+
echo "=== dsmcInitialise+ ==="
wmake applications/utilities/preProcessing/dsmc/dsmcInitialise+
echo HYBASE-BUILD-OK
