#!/bin/bash
#SBATCH -J hybase-clean
#SBATCH -p tyhcnormal
#SBATCH -N 1
#SBATCH -n 32
#SBATCH -o /work/home/acpovf0xmc/users/xiaochenxiang/software/logs/hybase-clean.%j.out
#SBATCH -e /work/home/acpovf0xmc/users/xiaochenxiang/software/logs/hybase-clean.%j.err
set -e
SG=/work/home/acpovf0xmc/users/xiaochenxiang
source $SG/software/scripts/env-base.sh
cd $WM_PROJECT_USER_DIR
J=${SLURM_NTASKS:-32}
# true clean: remove per-option build trees and platforms
find . -type d -name 'linux64GccDPInt32Opt' -prune -exec rm -rf {} + 2>/dev/null || true
rm -rf platforms
wmake -j $J src/lagrangian/basic
wmake -j $J src/lagrangian/molecularDynamics/general
wmake -j $J src/lagrangian/dsmc
wmake -j $J applications/solvers/discreteMethods/dsmc/dsmcFoam+
wmake -j $J applications/utilities/preProcessing/dsmc/dsmcInitialise+
echo HYBASE-CLEAN-OK
