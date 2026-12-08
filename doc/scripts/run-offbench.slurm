#!/bin/bash
# run-offbench.slurm — dlb_offload.md P1 微基准（1 节点 24 rank × 8 线程，与 m24o8 同构）
#SBATCH --job-name=offbench
#SBATCH -p amd_m8_768
#SBATCH -n 24
#SBATCH -o %j.out
#SBATCH -e %j.err
#SBATCH --exclusive

ulimit -s unlimited
ulimit -l unlimited

source /publicfs01/fs1-m8/home/m8s000774/users/xiao_chen_xiang/611/dsmcFoamPar/v1706/dlb-new/env.sh

export OMP_NUM_THREADS=8
export OMP_PROC_BIND=close
export OMP_PLACES=cores
export I_MPI_PIN=on
export I_MPI_PIN_DOMAIN=8
export I_MPI_PIN_ORDER=compact
export I_MPI_COLL_EXTERNAL=0

scontrol show hostnames ${SLURM_JOB_NODELIST} > hostfile.txt

mpirun -n 24 -ppn 24 -hostfile hostfile.txt ./offload_bench
