#!/bin/bash
#SBATCH -J hybase-build
#SBATCH -p wzacnormal
#SBATCH -n 64
#SBATCH -o /work/home/acpovf0xmc/users/xiaochenxiang/software/logs/hybase-build.%j.out
#SBATCH -e /work/home/acpovf0xmc/users/xiaochenxiang/software/logs/hybase-build.%j.err
set -e
SG=/work/home/acpovf0xmc/users/xiaochenxiang
source $SG/software/scripts/env-base.sh
cd $WM_PROJECT_USER_DIR
[ -d src ] || tar xzf $SG/package/hyStrath_dlb-src.tar.gz
J=${SLURM_NTASKS:-64}
wmake -j $J src/lagrangian/basic
wmake -j $J src/lagrangian/molecularDynamics/general

wmake -j $J src/lagrangian/dsmc
wmake -j $J applications/solvers/discreteMethods/dsmc/dsmcFoam+
wmake -j $J applications/utilities/preProcessing/dsmc/dsmcInitialise+
echo HYBASE-BUILD-OK
