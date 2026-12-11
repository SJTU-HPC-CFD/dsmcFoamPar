#!/bin/bash
# Build dsmcFoam+ from hyStrath_dlb into local directory (bounded concurrency).
# Usage:
#   bash doc/scripts/build-dsmcFoam.sh [-j N] [--with-reconstruct]
#   WM_NCOMPPROCS=8 bash doc/scripts/build-dsmcFoam.sh --with-reconstruct

set -eo pipefail

JOBS="${WM_NCOMPPROCS:-8}"
WITH_RECONSTRUCT=0

usage() {
  cat <<'EOF'
Usage:
  bash doc/scripts/build-dsmcFoam.sh [-j N] [--with-reconstruct]

Options:
  -j N                Parallel make jobs (default: ${WM_NCOMPPROCS:-8}; bounded to avoid WSL OOM)
  --with-reconstruct  Also build libreconstruct.so and reconstructPar (full 8 targets / 6 artifacts)
  -h, --help          Show this help
EOF
}

while [ $# -gt 0 ]; do
  case "$1" in
    -j)
      [ $# -ge 2 ] || { echo "ERROR: -j requires a positive integer" >&2; exit 2; }
      JOBS="$2"
      shift 2
      ;;
    --with-reconstruct)
      WITH_RECONSTRUCT=1
      shift
      ;;
    -h|--help)
      usage
      exit 0
      ;;
    *)
      echo "ERROR: unknown option: $1" >&2
      usage >&2
      exit 2
      ;;
  esac
done

if ! [[ "$JOBS" =~ ^[1-9][0-9]*$ ]]; then
  echo "ERROR: invalid parallel job count: $JOBS" >&2
  exit 2
fi

HYSTRATH_DLB="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"

# Source environment (wrap with set +e to avoid non-zero return in vendor scripts)
set +e
source ~/intel/oneapi/setvars.sh --force >/dev/null 2>&1
source ~/code/OpenFoam/OF-1706/OpenFOAM-v1706/etc/bashrc
set -e

# Override paths to keep everything local
export WM_PROJECT_USER_DIR="$HYSTRATH_DLB"
export WM_NCOMPPROCS="$JOBS"
export FOAM_USER_LIBBIN="$HYSTRATH_DLB/platforms/$WM_OPTIONS/lib"
export FOAM_USER_APPBIN="$HYSTRATH_DLB/platforms/$WM_OPTIONS/bin"
export FOAM_PROJECT_LIBBIN="$WM_PROJECT_DIR/platforms/$WM_OPTIONS/lib"
export FOAM_PROJECT_APPBIN="$WM_PROJECT_DIR/platforms/$WM_OPTIONS/bin"
export FOAM_PROJECT_MPI_LIBBIN="$FOAM_PROJECT_LIBBIN/$FOAM_MPI"
export PARMETIS_DIR="${PARMETIS_DIR:-/home/superxcx/code/DSMC/dsmcFoam++/parmetis-install}"
export PATH="$FOAM_USER_APPBIN:$FOAM_PROJECT_APPBIN:$PATH"
export LD_LIBRARY_PATH="$FOAM_USER_LIBBIN:$PARMETIS_DIR/lib:$FOAM_PROJECT_LIBBIN:$FOAM_PROJECT_MPI_LIBBIN:$LD_LIBRARY_PATH"

echo "=== Build targets ==="
echo "  JOBS: $JOBS"
echo "  WITH_RECONSTRUCT: $WITH_RECONSTRUCT"
echo "  LIBBIN: $FOAM_USER_LIBBIN"
echo "  APPBIN: $FOAM_USER_APPBIN"
echo "  USER_DIR: $WM_PROJECT_USER_DIR"
echo "  BASEBIN: $FOAM_PROJECT_APPBIN"
echo ""

build_lib() {
  local label="$1" rel="$2"
  echo "=== Building $label ($rel) ==="
  cd "$HYSTRATH_DLB/$rel"
  wmakeLnInclude .
  wmake -j "$JOBS" libso
}

build_app() {
  local label="$1" rel="$2"
  echo "=== Building $label ($rel) ==="
  cd "$HYSTRATH_DLB/$rel"
  wmake -j "$JOBS"
}

# Strict dependency order
build_lib "liblagrangian+" "src/lagrangian/basic"
build_lib "libdecompose" "src/parallel/decompose/decompose"
if [ "$WITH_RECONSTRUCT" -eq 1 ]; then
  build_lib "libreconstruct" "src/parallel/reconstruct/reconstruct"
fi
build_lib "libgeneralMolecule" "src/lagrangian/molecularDynamics/general"
build_lib "libdsmcFoam+" "src/lagrangian/dsmc"
build_app "dsmcFoam+" "applications/solvers/discreteMethods/dsmc/dsmcFoam+"
build_app "dsmcInitialise+" "applications/utilities/preProcessing/dsmc/dsmcInitialise+"
if [ "$WITH_RECONSTRUCT" -eq 1 ]; then
  build_app "reconstructPar" "applications/utilities/parallelProcessing/reconstructPar"
fi

ARTIFACTS=(
  "$FOAM_USER_APPBIN/dsmcFoam+"
  "$FOAM_USER_APPBIN/dsmcInitialise+"
  "$FOAM_USER_LIBBIN/libdsmcFoam+.so"
  "$FOAM_USER_LIBBIN/liblagrangian+.so"
)
HELP_BINS=(
  "$FOAM_USER_APPBIN/dsmcFoam+"
  "$FOAM_USER_APPBIN/dsmcInitialise+"
)
if [ "$WITH_RECONSTRUCT" -eq 1 ]; then
  ARTIFACTS+=(
    "$FOAM_USER_LIBBIN/libreconstruct.so"
    "$FOAM_USER_APPBIN/reconstructPar"
  )
  HELP_BINS+=(
    "$FOAM_USER_APPBIN/reconstructPar"
  )
fi

echo ""
echo "=== Verifying artifacts (${#ARTIFACTS[@]}) ==="
for f in "${ARTIFACTS[@]}"; do
  test -f "$f" || { echo "ERROR: missing artifact $f" >&2; exit 1; }
  ldd_out="$(ldd "$f")"
  if printf '%s\n' "$ldd_out" | grep -q 'not found'; then
    echo "ERROR: unresolved shared library in $f:" >&2
    printf '%s\n' "$ldd_out" | grep 'not found' >&2
    exit 1
  fi
  echo "  LDD $(basename "$f"): not_found=0"
done
for b in "${HELP_BINS[@]}"; do
  "$b" -help >/dev/null
  echo "  HELP $(basename "$b"): rc=0"
done
sha256sum "${ARTIFACTS[@]}"
echo "=== Done (VERIFY_OK) ==="

cd "$HYSTRATH_DLB"
