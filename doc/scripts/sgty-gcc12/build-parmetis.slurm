#!/bin/bash
#SBATCH -J parmetis-build
#SBATCH -p tyhcnormal
#SBATCH -n 32
#SBATCH -o /work/home/acpovf0xmc/users/xiaochenxiang/software/logs/parmetis-build.%j.out
#SBATCH -e /work/home/acpovf0xmc/users/xiaochenxiang/software/logs/parmetis-build.%j.err
set -e
SG=/work/home/acpovf0xmc/users/xiaochenxiang
source $SG/software/scripts/modules.sh
PREFIX=$SG/software/parmetis
SRC=$SG/software/src
rm -rf $SRC; mkdir -p $SRC "$PREFIX"
tar xzf $SG/package/parmetis-src.tar.gz -C $SRC
# modern gcc emits new warnings; the upstream -Werror turns them fatal
for f in $SRC/GKlib-master/conf/gkbuild.cmake $SRC/METIS-master/conf/gkbuild.cmake $SRC/ParMETIS-main/conf/gkbuild.cmake; do
    [ -f "$f" ] && sed -i 's/ -Werror//g; s/ -march=native//g' "$f"
done
CM="-DCMAKE_INSTALL_PREFIX=$PREFIX -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_LIBDIR=lib -DCMAKE_C_FLAGS=-D_POSIX_C_SOURCE=200809L"
J=${SLURM_NTASKS:-64}
echo "== GKlib =="
cmake -S $SRC/GKlib-master -B $SRC/gk -DSHARED=ON $CM
cmake --build $SRC/gk -j $J
cmake --install $SRC/gk
echo "== METIS =="
cmake -S $SRC/METIS-master -B $SRC/mt -DSHARED=ON -DGKLIB_PATH=$PREFIX $CM
cmake --build $SRC/mt -j $J
cmake --install $SRC/mt
echo "== ParMETIS =="
cmake -S $SRC/ParMETIS-main -B $SRC/pm -DSHARED=ON -DGKLIB_PATH=$PREFIX -DMETIS_PATH=$PREFIX -DCMAKE_C_COMPILER=mpicc -DMPI_INCLUDE_PATH=$MPI_ROOT/include $CM
cmake --build $SRC/pm -j $J
cmake --install $SRC/pm
echo "== verify =="
ls -la $PREFIX/lib
ls -la $PREFIX/include/metis.h $PREFIX/include/parmetis.h
echo PARMETIS-OK
