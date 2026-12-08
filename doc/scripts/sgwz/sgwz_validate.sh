#!/bin/bash
#SBATCH -J hyval
#SBATCH -p wzacnormal
#SBATCH -n 1
#SBATCH -t 10
#SBATCH -o /work/home/acpovf0xmc/users/xiaochenxiang/software/logs/validate.%j.out
#SBATCH -e /work/home/acpovf0xmc/users/xiaochenxiang/software/logs/validate.%j.err
H=/work/home/acpovf0xmc/users/xiaochenxiang
source $H/software/scripts/env-base.sh
echo "== BASE =="
ls $FOAM_USER_APPBIN
echo "missing=$(ldd $FOAM_USER_APPBIN/dsmcFoam+ | grep -c 'not found')"
$FOAM_USER_APPBIN/dsmcFoam+ -help | head -1
source $H/software/scripts/env-dlb.sh
echo "== DLB =="
ls $FOAM_USER_APPBIN
echo "missing=$(ldd $FOAM_USER_APPBIN/dsmcFoam+ | grep -c 'not found')"
$FOAM_USER_APPBIN/dsmcFoam+ -help | head -1
$FOAM_USER_APPBIN/dsmcInitialise+ -help | head -1
echo VALIDATE-OK
