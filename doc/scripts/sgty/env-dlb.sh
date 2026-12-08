#!/bin/bash
# hyStrath dlb-new (current working code) build/run environment
SG_HOME=${SG_HOME:-/work/home/acpovf0xmc/users/xiaochenxiang}
source "$SG_HOME/software/scripts/env-of1706.sh"
export WM_PROJECT_USER_DIR="$SG_HOME/DSMC/dsmcFoamPar/v1706/dlb-new"
export FOAM_USER_LIBBIN="$WM_PROJECT_USER_DIR/platforms/$WM_OPTIONS/lib"
export FOAM_USER_APPBIN="$WM_PROJECT_USER_DIR/platforms/$WM_OPTIONS/bin"
export PATH="$FOAM_USER_APPBIN:$PATH"
# user libs live under this project's WM_PROJECT_USER_DIR; add after the
# override so the runtime linker finds liblagrangian+/libdsmcFoam+
export LD_LIBRARY_PATH="$FOAM_USER_LIBBIN:$LD_LIBRARY_PATH"
