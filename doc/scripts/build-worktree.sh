#!/bin/bash
# build-worktree.sh -- build dsmcFoam+ from THIS worktree into THIS worktree's platforms/.
#
# Usage:  bash doc/scripts/build-worktree.sh [-j N] [-l LOGDIR] [--clean]
#   -j N       parallel compile jobs (default 8; do not exceed 8 on the 16-core/15 GB WSL box)
#   -l LOGDIR  directory for per-stage logs (default: <worktree>/results/build-<timestamp>)
#   --clean    wclean every stage first (removes Make/linux*/ objects, .dep and lnInclude)
#
# Differences from build-dsmcFoam.sh:
#   * sources env-worktree.sh (outputs forced to <worktree>/platforms/<WM_OPTIONS>/{lib,bin})
#   * `wmake -jN`, never bare `-j`
#   * each stage is logged separately; a non-zero wmake status aborts the script
#     (no `2>/dev/null || true` around lnInclude), and a post-build audit checks
#     "error" lines, compile lines of key sources and .so/binary timestamps
set -o pipefail

NJOBS=8; LOGDIR=""; CLEAN=0
while [ $# -gt 0 ]
do
    case "$1" in
        -j) NJOBS="$2"; shift 2 ;;
        -l) LOGDIR="$2"; shift 2 ;;
        --clean) CLEAN=1; shift ;;
        *) echo "unknown arg $1" >&2; exit 2 ;;
    esac
done
[ "$NJOBS" -le 8 ] || { echo "refusing -j $NJOBS (>8)" >&2; exit 2; }

_hy_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
set --   # setvars.sh must not see this script's arguments
source "$_hy_dir/env-worktree.sh"
set -u
[ -n "$LOGDIR" ] || LOGDIR="$HYSTRATH_DLB/results/build-$(date +%Y%m%d-%H%M%S)"
mkdir -p "$LOGDIR"

# hard guard: outputs must be inside this worktree
case "$FOAM_USER_LIBBIN:$FOAM_USER_APPBIN" in
    "$HYSTRATH_DLB"/platforms/*:"$HYSTRATH_DLB"/platforms/*) ;;
    *) echo "FOAM_USER_* not inside worktree: $FOAM_USER_LIBBIN $FOAM_USER_APPBIN" >&2; exit 3 ;;
esac
mkdir -p "$FOAM_USER_LIBBIN" "$FOAM_USER_APPBIN"

{
echo "date:            $(date -Is)"
echo "worktree:        $HYSTRATH_DLB"
echo "git HEAD:        $(git -C "$HYSTRATH_DLB" rev-parse HEAD)"
echo "git status:      $(git -C "$HYSTRATH_DLB" status --short -- src applications | wc -l) modified lines under src/applications"
echo "WM_PROJECT_USER_DIR=$WM_PROJECT_USER_DIR"
echo "FOAM_USER_LIBBIN=$FOAM_USER_LIBBIN"
echo "FOAM_USER_APPBIN=$FOAM_USER_APPBIN"
echo "PARMETIS_DIR=$PARMETIS_DIR"
echo "WM_OPTIONS=$WM_OPTIONS  jobs=$NJOBS"
echo "which wmake: $(which wmake)   icpx: $(which icpx)"
} | tee "$LOGDIR/build-env.txt"

# stage:  name | directory | wmake target ("" = executable)
STAGES=(
 "liblagrangian+|src/lagrangian/basic|libso"
 "libdecompose|src/parallel/decompose/decompose|libso"
 "libgeneralMolecule|src/lagrangian/molecularDynamics/general|libso"
 "libdsmcFoam+|src/lagrangian/dsmc|libso"
 "dsmcFoam+|applications/solvers/discreteMethods/dsmc/dsmcFoam+|"
 "dsmcInitialise+|applications/utilities/preProcessing/dsmc/dsmcInitialise+|"
)

T0=$(date +%s)
touch "$LOGDIR/.stamp"   # reference for .so/binary mtime audit
if [ "$CLEAN" -eq 1 ]
then
    for ((i=${#STAGES[@]}-1;i>=0;i--))
    do
        IFS='|' read -r name dir tgt <<< "${STAGES[$i]}"
        echo "=== wclean $name ===" | tee -a "$LOGDIR/clean.log"
        ( cd "$HYSTRATH_DLB/$dir" && if [ -n "$tgt" ]; then wclean "$tgt"; else wclean; fi ) >> "$LOGDIR/clean.log" 2>&1
    done
    touch "$LOGDIR/.stamp"
fi

for s in "${STAGES[@]}"
do
    IFS='|' read -r name dir tgt <<< "$s"
    log="$LOGDIR/build-${name//+/p}.log"
    echo "=== $name ($dir) ===" | tee -a "$LOGDIR/build-all.log"
    (
        cd "$HYSTRATH_DLB/$dir" || exit 9
        if [ -n "$tgt" ]
        then
            echo "+ wmake -j$NJOBS lnInclude"; wmake -j$NJOBS lnInclude || exit 11
            echo "+ wmake -j$NJOBS $tgt";      wmake -j$NJOBS "$tgt"    || exit 12
        else
            echo "+ wmake -j$NJOBS";           wmake -j$NJOBS           || exit 13
        fi
    ) > "$log" 2>&1
    rc=$?
    echo "    exit status $rc  ($(grep -c ' -c ' "$log") compile lines)  log: $log" | tee -a "$LOGDIR/build-all.log"
    if [ $rc -ne 0 ]
    then
        echo "STAGE FAILED: $name (rc=$rc); last lines:" | tee -a "$LOGDIR/build-all.log"
        tail -20 "$log" | tee -a "$LOGDIR/build-all.log"
        exit $rc
    fi
done
echo "total wall: $(( $(date +%s) - T0 )) s" | tee -a "$LOGDIR/build-all.log"

# ---- post-build audit (a successful wmake exit is not enough; see worklog traps) ----
AUD="$LOGDIR/audit.txt"; : > "$AUD"; bad=0
echo "--- error lines in logs ---" >> "$AUD"
# wmkdep cannot see the MPI include dir ("could not open file 'mpi.h'"): known benign
# dependency-scan noise (the real compile finds mpi.h); counted separately, not an error.
if grep -nE "error:|Error [0-9]+|undefined reference|cannot find -l|No such file" "$LOGDIR"/build-*.log | grep -v "wmkdep: could not open file 'mpi.h'" >> "$AUD"; then bad=1; else echo "(none)" >> "$AUD"; fi
echo "(benign wmkdep mpi.h dependency-scan messages: $(grep -h -c "wmkdep: could not open file 'mpi.h'" "$LOGDIR"/build-*.log | paste -sd+ | bc))" >> "$AUD"
echo "--- compile lines for key sources (must each be present after --clean) ---" >> "$AUD"
# Cloud.C is a template implementation (included from headers), never compiled on its own
for f in dsmcCloud.C dsmcParcel.C dsmcReplicatedMesh.C dsmcVolFields.C noTimeCounter.C dsmcFoam+.C
do
    n=$(grep -h " -c " "$LOGDIR"/build-*.log | grep -c "[ /]$f ")
    echo "$f: $n" >> "$AUD"
    [ "$CLEAN" -eq 1 ] && [ "$n" -eq 0 ] && bad=1
done
echo "--- artifacts (newer than build start?) ---" >> "$AUD"
for a in "$FOAM_USER_LIBBIN"/liblagrangian+.so "$FOAM_USER_LIBBIN"/libdecompose.so \
         "$FOAM_USER_LIBBIN"/libgeneralMolecule.so "$FOAM_USER_LIBBIN"/libdsmcFoam+.so \
         "$FOAM_USER_APPBIN"/dsmcFoam+ "$FOAM_USER_APPBIN"/dsmcInitialise+
do
    if [ -e "$a" ] && [ "$a" -nt "$LOGDIR/.stamp" ]; then st=NEW; else st=STALE-OR-MISSING; bad=1; fi
    echo "$st $(stat -c '%y' "$a" 2>/dev/null) $a" >> "$AUD"
done
echo "--- ldd (libs must resolve to worktree, not main) ---" >> "$AUD"
ldd "$FOAM_USER_APPBIN/dsmcFoam+" | grep -E "^\s*lib(dsmcFoam\+|lagrangian\+|decompose|generalMolecule|parmetis)\." >> "$AUD"
if ldd "$FOAM_USER_APPBIN/dsmcFoam+" | grep -E "^\s*lib(dsmcFoam\+|lagrangian\+|decompose|generalMolecule)\.so" | grep -v " => $HYSTRATH_DLB/platforms/"; then bad=1; echo "LEAK: a lib resolves outside worktree" >> "$AUD"; fi
md5sum "$FOAM_USER_LIBBIN"/lib{lagrangian+,decompose,generalMolecule,dsmcFoam+}.so "$FOAM_USER_APPBIN"/dsmc{Foam+,Initialise+} >> "$AUD"
cat "$AUD"
if [ $bad -ne 0 ]; then echo "AUDIT: PROBLEMS FOUND"; exit 20; fi
echo "AUDIT: OK"
