#!/usr/bin/env bash
# Frozen bjm8 production launcher (v1.2) for hyStrath_dlb (replicatedMesh dlb-new).
# Derived from verified Wave 2 / bjm8.md native Intel MPI pinning (I_MPI_PIN_DOMAIN).
# Supports declarative input_source dispatch (copy implemented; reference reserved),
# never overwrites sealed controlDict, includes cgroup v1/v2 sampling and per-arm timeout.
# DO NOT modify per-experiment; all experiments invoke this launcher via doc/ops/runner/runner.py.
set -eo pipefail

find_cgroup_counter() {
  local hierarchy controllers path mount counter component file
  [[ "${SLURM_JOB_ID:-}" =~ ^[1-9][0-9]*$ ]] || return 1
  while IFS=: read -r hierarchy controllers path; do
    case "$hierarchy:$controllers" in
      0:) mount=""; counter="memory.current" ;;
      *:*memory*) mount="/memory"; counter="memory.usage_in_bytes" ;;
      *) continue ;;
    esac
    [[ "$path" == /* && "$path/" != */../* && "$path/" != */./* ]] || continue
    while [[ "$path" == */* && "$path" != / ]]; do
      component="${path##*/}"
      case "$component" in
        "job_${SLURM_JOB_ID}"|"job-${SLURM_JOB_ID}.scope")
          file="${OPS_CGROUP_ROOT:-/sys/fs/cgroup}${mount}${path}/${counter}"
          if [[ -r "$file" ]]; then
            printf '%s\n' "$file"
            return 0
          fi
          break ;;
        job_*|job-*.scope) break ;;
      esac
      path="${path%/*}"
    done
  done < "${OPS_PROC_CGROUP:-/proc/self/cgroup}"
  echo "ERROR: no readable job-level cgroup memory counter for SLURM_JOB_ID=${SLURM_JOB_ID:-unset}" >&2
  return 1
}

sample_mem_once() {
  local tag="$1" counter="$2" host="$3" bytes
  IFS= read -r bytes < "$counter" || return 1
  [[ "$bytes" =~ ^[1-9][0-9]*$ ]] || { echo "ERROR: invalid cgroup bytes in $counter" >&2; return 1; }
  printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$(date +%s.%N)" "$host" "$tag" "$counter" "$bytes" "$SLURM_JOB_ID"
}

stage_arm_input() {
  # Dispatch arm input preparation by declared input_mode ('copy' | 'reference').
  # NEVER overwrites the sealed preflight-verified system/controlDict.
  local arm_dir="$1" input_mode="$2" input_dir="$3" expected_cd_sha="$4" seed_num="$5"
  local sealed_cd="$arm_dir/system/controlDict"
  local actual_sha

  [[ -f "$sealed_cd" ]] || { echo "ERROR: sealed controlDict missing at $sealed_cd" >&2; return 1; }

  case "$input_mode" in
    copy)
      [[ -d "$input_dir/constant" && -d "$input_dir/system" ]] || {
        echo "ERROR: invalid read-only copy input_dir=$input_dir" >&2
        return 1
      }
      local dest
      for dest in "$arm_dir/constant" "$arm_dir/0"; do
        if [[ -e "$dest" || -L "$dest" ]]; then
          echo "ERROR: refusing to reuse existing arm input $dest" >&2
          return 1
        fi
      done
      cp -a "$input_dir/constant" "$arm_dir/constant"
      if [[ -d "$input_dir/0" ]]; then
        cp -a "$input_dir/0" "$arm_dir/0"
      fi
      local f base
      for f in "$input_dir/system/"*; do
        [[ -e "$f" ]] || continue
        base="$(basename "$f")"
        [[ "$base" == "controlDict" ]] && continue
        if [[ ! -e "$arm_dir/system/$base" ]]; then
          cp -a "$f" "$arm_dir/system/$base"
        fi
      done
      [[ -s "$arm_dir/constant/polyMesh/owner" ]] || {
        echo "ERROR: missing or empty mesh owner under $arm_dir/constant/polyMesh/owner" >&2
        return 1
      }
      ;;
    reference)
      echo "ERROR: input_mode=reference is not yet implemented for bjm8_launcher.sh v1.2" >&2
      return 2
      ;;
    *)
      echo "ERROR: unsupported input_mode=$input_mode" >&2
      return 2
      ;;
  esac

  # Optional seedNumber injection into constant/dsmcProperties (Python 3.6 compatible).
  if [[ -n "$seed_num" && "$seed_num" != "-" && -f "$arm_dir/constant/dsmcProperties" ]]; then
    python3 - "$arm_dir/constant/dsmcProperties" "$seed_num" <<'PY'
import re, sys
path, seed = sys.argv[1], sys.argv[2]
with open(path, "r") as f:
    txt = f.read()
pat = re.compile(r"(?m)^([ \t]*)seedNumber[ \t]+[^;\n]+;")
matches = list(pat.finditer(txt))
if len(matches) > 1:
    sys.stderr.write("ERROR: duplicate seedNumber in {}\n".format(path))
    sys.exit(1)
if len(matches) == 1:
    txt = pat.sub(lambda m: m.group(1) + "seedNumber {};".format(seed), txt, count=1)
else:
    txt = txt.rstrip() + "\nseedNumber {};\n".format(seed)
with open(path, "w") as f:
    f.write(txt)
PY
  fi

  # Hard lock: verify sealed controlDict SHA-256 was NOT altered by input staging.
  actual_sha="$(sha256sum "$sealed_cd" | awk '{print $1}')"
  if [[ "$actual_sha" != "$expected_cd_sha" ]]; then
    echo "ERROR: sealed controlDict SHA mismatch after staging: got=$actual_sha want=$expected_cd_sha" >&2
    return 1
  fi
}

case "${1:-}" in
  stage-arm)
    WORKER="$(realpath "$0")"
    # Exposed subcommand so local tests can verify input staging without Slurm.
    shift
    stage_arm_input "$1" "$2" "$3" "$4" "${5:--}"
    exit 0 ;;
  sample)
    WORKER="$(realpath "$0")"
    host="$(hostname -s)"
    trap 'rc=$?; printf "%s\n" "$rc" > "mem_${host}.exit"; exit "$rc"' EXIT
    trap 'exit 143' TERM
    trap 'exit 130' INT
    counter="$(find_cgroup_counter)"
    {
      printf 'epoch_s\thost\tsample\tjob_cgroup_path\tcgroup_current_bytes\tjob_id\n'
      sample_mem_once "srun-start" "$counter" "$host"
    } > "mem_${host}.tsv"
    while [[ ! -e mem.stop ]]; do
      sleep "${OPS_MEM_INTERVAL_S:-0.5}"
      [[ -e mem.stop ]] || sample_mem_once "interval" "$counter" "$host" >> "mem_${host}.tsv"
    done
    sample_mem_once "srun-end" "$counter" "$host" >> "mem_${host}.tsv"
    exit 0 ;;
  rank)
    WORKER="$(realpath "$0")"
    rank="${PMI_RANK:-${PMIX_RANK:-${MPI_RANKID:-}}}"
    [[ "$rank" =~ ^(0|[1-9][0-9]*)$ && "$rank" -lt "${OPS_ARM_RANKS:-0}" ]] || {
      echo "ERROR: invalid rank=$rank for OPS_ARM_RANKS=${OPS_ARM_RANKS:-0}" >&2
      exit 2
    }
    exec "${FOAM_USER_APPBIN}/dsmcFoam+" < /dev/null > "rank-${rank}.stdout" 2> "rank-${rank}.stderr" ;;
  solve)
    # Slurm invokes the batch script from its spool; workers use the shared run directory.
    WORKER="$PWD/bjm8_launcher.sh"
    shift ;;
  *)
    echo "Usage: $0 solve <D_PROD_ROOT> <BINARY_ROOT> [ARMS_TSV]" >&2
    exit 2 ;;
esac

D_PROD="$1"
BIN_ROOT="$2"
ARMS_TSV="${3:-arms.tsv}"
RUN_DIR="$PWD"
PLATFORM="platforms/linux64IccDPInt32Opt"

[[ -n "$D_PROD" && -n "$BIN_ROOT" && -f "$ARMS_TSV" ]] || {
  echo "ERROR: missing required arguments or $ARMS_TSV" >&2
  exit 2
}

# Verify frozen bundle and binary artifacts before launching any MPI step (mandatory).
[[ -f "bundle.sha256" ]] || { echo "ERROR: bundle.sha256 missing in $RUN_DIR" >&2; exit 1; }
sha256sum --strict --quiet -c bundle.sha256
[[ -f "products.sha256" ]] || { echo "ERROR: products.sha256 missing in $RUN_DIR" >&2; exit 1; }
(cd "$BIN_ROOT" && sha256sum --strict --quiet -c "$RUN_DIR/products.sha256")

# bjm8.md rule: wrap env.sh with set +e / set -e.
set +e
# shellcheck disable=SC1090
source "$D_PROD/env.sh"
env_rc=$?
set -e
[[ "$env_rc" -eq 0 && "${WM_OPTIONS:-}" == "linux64IccDPInt32Opt" ]] || {
  echo "ERROR: env.sh failed (rc=$env_rc, WM_OPTIONS=${WM_OPTIONS:-unset})" >&2
  exit 1
}

export WM_PROJECT_USER_DIR="$BIN_ROOT"
export DSMC_USER_DIR="$BIN_ROOT"
export MPI_ROOT="${I_MPI_ROOT:-}"
export FOAM_USER_APPBIN="$BIN_ROOT/$PLATFORM/bin"
export FOAM_USER_LIBBIN="$BIN_ROOT/$PLATFORM/lib"

filter_paths() {
  local entry IFS=:
  local -a kept=()
  for entry in $1; do
    case "$entry" in
      "$D_PROD"/platforms/*|"$D_PROD"/frozen/*/platforms/*|"${D_PROD%/*}"/base/dsmcFoamPar-1706-dlb/platforms/*) ;;
      *) kept+=("$entry") ;;
    esac
  done
  printf '%s' "${kept[*]}"
}

export PATH="$FOAM_USER_APPBIN:$(filter_paths "$PATH")"
export LD_LIBRARY_PATH="$FOAM_USER_LIBBIN:${PARMETIS_DIR:-}/lib:$(filter_paths "${LD_LIBRARY_PATH:-}"):/usr/local/cuda-12.8/lib64"

[[ "$(command -v mpirun)" == "${I_MPI_ROOT%/}/"* ]] || {
  echo "ERROR: mpirun not from I_MPI_ROOT (${I_MPI_ROOT:-unset})" >&2
  exit 1
}
printf '%s\n' "$(command -v dsmcFoam+)" > solver.path
scontrol show hostnames "${SLURM_JOB_NODELIST}" > hostfile.txt
ulimit -s unlimited

stop_monitor() {
  local mon_pid="$1" rc=0 remaining=100 host
  touch mem.stop
  while kill -0 "$mon_pid" 2>/dev/null && ((remaining > 0)); do
    sleep 0.1
    remaining=$((remaining - 1))
  done
  if kill -0 "$mon_pid" 2>/dev/null; then
    kill -KILL "$mon_pid" 2>/dev/null || :
  fi
  wait "$mon_pid" || rc=$?
  printf '%s\n' "$rc" > monitor.exit
  while read -r host <&5; do
    [[ -f "mem_${host}.exit" ]] || echo 125 > "mem_${host}.exit"
    [[ "$(cat "mem_${host}.exit")" == "0" ]] || rc=1
  done 5< hostfile.txt
  return "$rc"
}

run_one_arm() {
  local arm_id="$1" ranks="$2" ppn="$3" threads="$4" arm_timeout="$5" nodes="$6"
  local input_mode="$7" input_dir="$8" expected_cd_sha="$9" seed_num="${10}"
  local rc=0 mon_pid="" attempt ready=0 cfg_threads start_epoch end_epoch

  stage_arm_input "$PWD" "$input_mode" "$input_dir" "$expected_cd_sha" "$seed_num"

  # Hard pinning contract (Wave 2 verified): native Intel MPI pinning ONLY.
  export OMP_NUM_THREADS="$threads" OMP_DYNAMIC=false OMP_PROC_BIND=close OMP_PLACES=cores
  export OMP_DISPLAY_AFFINITY=false
  export I_MPI_PIN=on I_MPI_PIN_DOMAIN="$threads" I_MPI_PIN_ORDER=compact
  export I_MPI_COLL_EXTERNAL=0 I_MPI_DEBUG=0 I_MPI_HYDRA_BOOTSTRAP=slurm NOMEMPROF=1
  unset I_MPI_PIN_CELL I_MPI_PIN_PROCESSOR_LIST KMP_AFFINITY GOMP_CPU_AFFINITY OMP_AFFINITY_FORMAT

  cfg_threads="$(awk '$1=="openmpThreads" {gsub(/;/,"",$2); print $2; exit}' system/controlDict)"
  if [[ "$cfg_threads" != "$threads" || "$OMP_NUM_THREADS" != "$I_MPI_PIN_DOMAIN" ]]; then
    echo "ERROR: thread mismatch cfg=$cfg_threads OMP=$OMP_NUM_THREADS I_MPI_PIN_DOMAIN=$I_MPI_PIN_DOMAIN" >&2
    return 1
  fi

  cp "$RUN_DIR/hostfile.txt" .
  env | sort | awk '/^(I_MPI_|OMP_|NOMEMPROF=|WM_PROJECT_USER_DIR=|FOAM_USER_|LD_LIBRARY_PATH=)/' > environment.txt

  # Start cgroup v1/v2 memory sampler and require first valid sample before solve.
  srun --overlap --exact -N"$nodes" -n"$nodes" --ntasks-per-node=1 --cpu-bind=none --mem=0 --kill-on-bad-exit=0 \
    nice -n 19 bash "$WORKER" sample < /dev/null > monitor.stdout 2>&1 &
  mon_pid=$!
  trap 'stop_monitor "$mon_pid" || :' EXIT
  for ((attempt=0; attempt<30; attempt++)); do
    ready=1
    while read -r host <&6; do
      if [[ ! -s "mem_${host}.tsv" ]] || (( $(wc -l < "mem_${host}.tsv") < 2 )); then
        ready=0
        break
      fi
    done 6< hostfile.txt
    if [[ "$ready" -eq 1 ]]; then break; fi
    kill -0 "$mon_pid" 2>/dev/null || break
    sleep 0.5
  done
  if [[ "$ready" -ne 1 ]]; then
    echo "ERROR: memory sampler failed to emit initial sample on all nodes for arm=$arm_id" >&2
    stop_monitor "$mon_pid" || :
    trap - EXIT
    return 1
  fi

  export OPS_ARM_RANKS="$ranks"
  start_epoch="$(date +%s.%N)"
  printf '%s\n' "$start_epoch" > solver.started_at_epoch
  /usr/bin/time -p -o solver.time timeout -k 30 "$arm_timeout" \
    mpirun -n "$ranks" -ppn "$ppn" -hostfile hostfile.txt -wdir "$PWD" \
    bash "$WORKER" rank < /dev/null > hydra.stdout 2> hydra.stderr || rc=$?
  end_epoch="$(date +%s.%N)"
  printf 'job_id=%s\narm_id=%s\nsolve_start_epoch=%s\nsolve_end_epoch=%s\n' \
    "${SLURM_JOB_ID:-0}" "$arm_id" "$start_epoch" "$end_epoch" > arm_window.txt
  printf '%s\n' "$rc" > solver.exit

  stop_monitor "$mon_pid" || rc=1
  trap - EXIT

  : > solver.stdout
  : > solver.stderr
  [[ -f rank-0.stdout ]] && cat rank-0.stdout >> solver.stdout
  local r
  for ((r=0; r<ranks; r++)); do
    [[ -f "rank-${r}.stderr" ]] && cat "rank-${r}.stderr" >> solver.stderr
  done
  return "$rc"
}

failed=0
while IFS=$'\t' read -r arm_id arm_dir ranks ppn threads arm_timeout nodes input_mode input_dir expected_cd_sha seed_num <&3; do
  [[ -z "$arm_id" || "$arm_id" == \#* ]] && continue
  printf '%s\t%s\n' "$arm_id" "$arm_dir" > "$RUN_DIR/current_arm.txt.tmp"
  mv -f -- "$RUN_DIR/current_arm.txt.tmp" "$RUN_DIR/current_arm.txt"
  rc=0
  set +e
  (set -e; cd "$arm_dir"; run_one_arm "$arm_id" "$ranks" "$ppn" "$threads" "$arm_timeout" "$nodes" "$input_mode" "$input_dir" "$expected_cd_sha" "$seed_num") 3<&- < /dev/null > "$arm_dir/run.log" 2>&1
  rc=$?
  set -e
  printf '%s\n' "$rc" > "$arm_dir/run.exit"
  printf '%s\n' "$((rc != 0))" > "$arm_dir/verify.exit"
  [[ "$rc" -ne 0 ]] && failed=1
done 3< "$ARMS_TSV"

exit "$failed"
