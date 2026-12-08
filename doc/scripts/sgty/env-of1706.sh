#!/bin/bash
# OpenFOAM-v1706 environment installed under software/
SG_HOME=${SG_HOME:-/work/home/acpovf0xmc/users/xiaochenxiang}
source "$SG_HOME/software/scripts/modules.sh"
# The source tree ships with hardcoded Icc/INTELMPI (bjm8 setup);
# force gcc + system OpenMPI on this cluster (idempotent).
BC="$SG_HOME/software/OpenFOAM-v1706/etc/bashrc"
if [ -f "$BC" ] && ! grep -q 'WM_COMPILER:-Gcc' "$BC" 2>/dev/null; then
    sed -i 's/^export WM_COMPILER=.*/export WM_COMPILER=${WM_COMPILER:-Gcc}/' "$BC" || true
    sed -i 's/^export WM_MPLIB=.*/export WM_MPLIB=${WM_MPLIB:-SYSTEMOPENMPI}/' "$BC" || true
fi
export WM_COMPILER=Gcc
export WM_MPLIB=SYSTEMOPENMPI
export FOAM_INST_DIR="$SG_HOME/software"
source "$FOAM_INST_DIR/OpenFOAM-v1706/etc/bashrc"
export WM_NCOMPPROCS=${WM_NCOMPPROCS:-${SLURM_NTASKS:-32}}
export PARMETIS_DIR="$SG_HOME/software/parmetis"
export LD_LIBRARY_PATH="$PARMETIS_DIR/lib:$FOAM_USER_LIBBIN:$FOAM_LIBBIN${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
