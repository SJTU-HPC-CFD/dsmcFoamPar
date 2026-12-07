# env-worktree.sh -- environment for building/running a hyStrath_dlb *git worktree*
# without touching the main checkout's platforms/ (binaries and libs).
#
# Usage:   source doc/scripts/env-worktree.sh        (from anywhere)
#
# Differences from doc/scripts/env.sh (which hard-codes the main checkout):
#   * HYSTRATH_DLB is derived from this file's own location (= the worktree root)
#   * FOAM_USER_LIBBIN / FOAM_USER_APPBIN / WM_PROJECT_USER_DIR point at the worktree
#   * any entry of the main checkout's platforms/<WM_OPTIONS>/{lib,bin} already present
#     in PATH / LD_LIBRARY_PATH (e.g. inherited from a shell that sourced env.sh) is
#     removed, so the worktree's libs/binaries always win and the main ones can never leak in
#   * OMP/MPI etc. are NOT touched here (set per CLAUDE.md section 4 at run time)

_hy_self="${BASH_SOURCE[0]:-$0}"
export HYSTRATH_DLB="$(cd "$(dirname "$_hy_self")/../.." && pwd)"
unset _hy_self
HYSTRATH_MAIN_ROOT=${HYSTRATH_MAIN_ROOT:-/home/superxcx/code/OpenFoam/OF-1706/hyStrath_dlb}

source ~/intel/oneapi/setvars.sh --force 2>/dev/null
source ~/code/OpenFoam/OF-1706/OpenFOAM-v1706/etc/bashrc

export WM_PROJECT_USER_DIR=$HYSTRATH_DLB
export FOAM_USER_LIBBIN=$HYSTRATH_DLB/platforms/$WM_OPTIONS/lib
export FOAM_USER_APPBIN=$HYSTRATH_DLB/platforms/$WM_OPTIONS/bin
export FOAM_PROJECT_LIBBIN=$WM_PROJECT_DIR/platforms/$WM_OPTIONS/lib
export FOAM_PROJECT_APPBIN=$WM_PROJECT_DIR/platforms/$WM_OPTIONS/bin
export FOAM_PROJECT_MPI_LIBBIN=$FOAM_PROJECT_LIBBIN/$FOAM_MPI
export PARMETIS_DIR=${PARMETIS_DIR:-/home/superxcx/code/DSMC/dsmcFoam++/parmetis-install}

# drop main-checkout platforms entries (only when the worktree is not the main checkout)
_hy_strip()
{
    local list="$1" out="" e
    local IFS=':'
    for e in $list
    do
        case "$e" in
            "$HYSTRATH_MAIN_ROOT"/platforms|"$HYSTRATH_MAIN_ROOT"/platforms/*) ;;
            *) out="${out:+$out:}$e" ;;
        esac
    done
    printf '%s' "$out"
}

if [ "$HYSTRATH_DLB" != "$HYSTRATH_MAIN_ROOT" ]
then
    PATH="$(_hy_strip "$PATH")"
    LD_LIBRARY_PATH="$(_hy_strip "$LD_LIBRARY_PATH")"
fi
unset -f _hy_strip

export PATH=$FOAM_USER_APPBIN:$FOAM_PROJECT_APPBIN:$PATH
export LD_LIBRARY_PATH=$FOAM_USER_LIBBIN:$PARMETIS_DIR/lib:$FOAM_PROJECT_LIBBIN:$FOAM_PROJECT_MPI_LIBBIN:$LD_LIBRARY_PATH
