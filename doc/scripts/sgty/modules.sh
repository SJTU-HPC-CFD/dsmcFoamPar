#!/bin/bash
# sgty toolchain for OpenFOAM-v1706 (gcc 7.3.1 + HPC-X MPI)
module purge
module load compiler/devtoolset/7.3.1
module load mpi/hpcx/gcc-7.3.1
module load compiler/cmake/3.15.6
# hyStrath Make/options reference $(MPI_ROOT)/include; hpcx module does not set it
export MPI_ROOT=/opt/hpc/software/mpi/hpcx/v2.11.0/gcc-7.3.1
