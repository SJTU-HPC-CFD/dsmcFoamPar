#!/bin/bash
# sgwz toolchain for OpenFOAM-v1706: gcc 12.2.0 + Intel MPI 2021.3
module purge
module load compiler/gcc/12.2.0
module load mpi/intelmpi/2021.3.0
module load compiler/cmake/3.23.3
# OpenFOAM WM_MPLIB=SYSTEMMPI uses these (module does not export them)
# intelmpi module depends on intel-compiler and prepends Intel compiler /
# MKL / TBB include+lib dirs to CPATH / LIBRARY_PATH, which makes gcc pick
# up Intel's limits.h and fail.  Clear them: our builds use MPI_ARCH_INC
# explicitly and standard system paths otherwise.
export MPI_ROOT=/public/software/mpi/intelmpi/2021.3.0
export CPATH="$MPI_ROOT/include"
export C_INCLUDE_PATH=""
export CPLUS_INCLUDE_PATH=""
export LIBRARY_PATH=""
export MPI_ARCH_FLAGS="-DOMPI_SKIP_MPICXX"
export MPI_ARCH_INC="-isystem $MPI_ROOT/include"
export MPI_ARCH_LIBS="-L$MPI_ROOT/lib/release -lmpi"
