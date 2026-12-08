#!/usr/bin/env bash
# 一键同步本地 hyStrath_dlb 最新源码至 sgty / sgwz / bja9 并提交干净全量编译与计算节点校验。
# 本地仓库全程只读，状态与日志默认落盘至 /tmp/hydlb-3clusters-deploy（可用 STATE_DIR 覆盖）。
#
# 用法:
#   bash doc/scripts/sync-build-3clusters.sh <sync|submit|status|wait|all> <sgty|sgwz|bja9|all> [--dry-run]

set -euo pipefail

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(cd -- "$SCRIPT_DIR/../.." && pwd)"
STATE_DIR="${STATE_DIR:-/tmp/hydlb-3clusters-deploy}"
DRY_RUN=0

# 默认核对的关键源码（可用 CHECK_FILES 空格分隔覆盖）
DEFAULT_CHECK_FILES=(
  "src/lagrangian/dsmc/replicatedMesh/dsmcReplicatedMesh.C"
  "src/lagrangian/dsmc/parcels/dsmcParcel.H"
  "src/lagrangian/dsmc/macroscopicProperties/derived/combined/dsmcVolFields/dsmcVolFields.C"
)

# 全量重编目标（覆盖核心求解器/库与 Sec33 reconstructPar）
WMAKE_TARGETS=(
  "src/lagrangian/basic"
  "src/parallel/decompose/decompose"
  "src/parallel/reconstruct/reconstruct"
  "src/lagrangian/molecularDynamics/general"
  "src/lagrangian/dsmc"
  "applications/solvers/discreteMethods/dsmc/dsmcFoam+"
  "applications/utilities/preProcessing/dsmc/dsmcInitialise+"
  "applications/utilities/parallelProcessing/reconstructPar"
)

usage() {
  cat <<'EOF'
用法:
  bash doc/scripts/sync-build-3clusters.sh <action> <target> [--dry-run]

参数:
  action : sync | submit | status | wait | all
  target : sgty | sgwz | bja9 | all
  --dry-run : 仅打印将执行的命令与检查项，不改动远端或提交作业

环境变量:
  STATE_DIR : 本地状态目录（默认 /tmp/hydlb-3clusters-deploy）
  RUN_ID    : 指定本次批次 ID（默认时间戳 YYYYmmdd-HHMMSS）
EOF
  exit 2
}

log() { printf '[%s] %s\n' "$(date '+%H:%M:%S')" "$*"; }

# 按集群名填充配置变量：C_HOST C_DIR C_OPT C_ENV C_SBATCH C_J C_EXTRA_LDD
load_cluster_cfg() {
  local c="$1"
  case "$c" in
    sgty)
      C_HOST="sgty"
      C_DIR="/work/home/acpovf0xmc/users/xiaochenxiang/DSMC/dsmcFoamPar/v1706/dlb-new"
      C_OPT="linux64GccDPInt32Opt"
      C_ENV="source /work/home/acpovf0xmc/users/xiaochenxiang/software/scripts/env-dlb.sh"
      C_SBATCH="-p tyhcnormal -N 1 -n 32"
      C_J='${SLURM_NTASKS:-32}'
      C_EXTRA_LDD=""
      ;;
    sgwz)
      C_HOST="sgwz"
      C_DIR="/work/home/acpovf0xmc/users/xiaochenxiang/DSMC/dsmcFoamPar/v1706/dlb-new"
      C_OPT="linux64GccDPInt32Opt"
      C_ENV="source /work/home/acpovf0xmc/users/xiaochenxiang/software/scripts/env-dlb.sh"
      C_SBATCH="-p wzacnormal -N 1 -n 64"
      C_J='${SLURM_NTASKS:-64}'
      C_EXTRA_LDD=""
      ;;
    bja9)
      C_HOST="bja9"
      C_DIR="/public4/home/a0s001239/users/xiao_chen_xiang/DSMC/dsmcFoamPar/v1706/dlb-new"
      C_OPT="linux64IccDPInt32Opt"
      C_ENV="source /public4/home/a0s001239/users/xiao_chen_xiang/DSMC/dsmcFoamPar/v1706/dlb-new/env.sh"
      C_SBATCH="-p amd_test -N 1 -n 1 -c 16"
      C_J='${SLURM_CPUS_PER_TASK:-16}'
      C_EXTRA_LDD="parmetis-install-fix-20261127/lib/libparmetis.so"
      ;;
    *)
      echo "未知集群: $c" >&2
      exit 2
      ;;
  esac
}

remote_exec() {
  local host="$1" cmd="$2"
  if [ "$DRY_RUN" -eq 1 ]; then
    printf '[dry-run ssh %s] %s\n' "$host" "$cmd"
    return 0
  fi
  ssh -o BatchMode=yes -o ConnectTimeout=15 "$host" "$cmd"
}

do_sync() {
  local c="$1"
  load_cluster_cfg "$c"
  mkdir -p "$STATE_DIR/$c"

  local rsync_flags=(-a --delete --delete-excluded
    --exclude='Make/linux64*' --exclude='lnInclude' --exclude='platforms'
    --exclude='*.o' --exclude='*.dep')

  log "[$c] 1/3 同步 src/ 与 applications/ 到 $C_HOST:$C_DIR (排除本地构建缓存)"
  if [ "$DRY_RUN" -eq 1 ]; then
    rsync --dry-run "${rsync_flags[@]}" "$REPO_DIR/src" "$REPO_DIR/applications" "$C_HOST:$C_DIR/" | head -n 20 || true
  else
    rsync "${rsync_flags[@]}" "$REPO_DIR/src" "$REPO_DIR/applications" "$C_HOST:$C_DIR/"
  fi

  log "[$c] 2/3 全深度清理远端旧构建产物与越界 .dep/.o"
  local clean_cmd="set -e; cd '$C_DIR' && rm -rf platforms src/lagrangian/applications && find src applications -type d \\( -name 'linux64*' -o -name 'lnInclude' \\) -prune -exec rm -rf {} + && find src applications -type f \\( -name '*.dep' -o -name '*.o' \\) -delete && rem=\$(find src applications \\( -name 'linux64*' -o -name 'lnInclude' -o -name '*.dep' -o -name '*.o' \\) | wc -l) && echo \"[\$HOSTNAME] clean_remaining=\$rem\" && test \"\$rem\" -eq 0"
  remote_exec "$C_HOST" "$clean_cmd"

  log "[$c] 3/3 核对关键源码 SHA-256"
  local files_str="${DEFAULT_CHECK_FILES[*]}"
  if [ "$DRY_RUN" -eq 1 ]; then
    (cd "$REPO_DIR" && sha256sum "${DEFAULT_CHECK_FILES[@]}")
    return 0
  fi
  (cd "$REPO_DIR" && sha256sum "${DEFAULT_CHECK_FILES[@]}") > "$STATE_DIR/$c/local.sha256"
  remote_exec "$C_HOST" "cd '$C_DIR' && sha256sum $files_str" > "$STATE_DIR/$c/remote.sha256"
  diff -u "$STATE_DIR/$c/local.sha256" "$STATE_DIR/$c/remote.sha256"
  log "[$c] SHA-256 核对一致 (3/3 OK)"
}

build_job_script() {
  local c="$1" run_id="$2"
  load_cluster_cfg "$c"
  cat <<EOF
#!/bin/bash
set -euo pipefail
$C_ENV
cd '$C_DIR'
export WM_PROJECT_USER_DIR='$C_DIR'
J=$C_J
EOF
  for t in "${WMAKE_TARGETS[@]}"; do
    printf "echo '=== wmake %s ==='\nwmake -j\"\$J\" '%s'\n" "$t" "$t"
  done
  cat <<EOF
echo 'HYDLB-BUILD-OK'
# 严格在计算节点内完成产物验证（sgwz 严禁在登录节点执行二进制）
which dsmcFoam+
which dsmcInitialise+
for bin in '$C_DIR/platforms/$C_OPT/bin/dsmcFoam+' '$C_DIR/platforms/$C_OPT/bin/dsmcInitialise+' '$C_DIR/platforms/$C_OPT/lib/libdsmcFoam+.so' '$C_DIR/platforms/$C_OPT/lib/liblagrangian+.so'; do
  nf=\$(ldd "\$bin" | grep -c 'not found' || true)
  echo "ldd_not_found(\$(basename "\$bin"))=\$nf"
  test "\$nf" -eq 0
done
EOF
  if [ -n "$C_EXTRA_LDD" ]; then
    printf "ldd '%s/platforms/%s/bin/dsmcFoam+' | grep -F '%s'\n" "$C_DIR" "$C_OPT" "$C_EXTRA_LDD"
  fi
  cat <<EOF
dsmcFoam+ -help >/dev/null
echo 'HELP_RC=0'
sha256sum '$C_DIR/platforms/$C_OPT/bin/dsmcFoam+' '$C_DIR/platforms/$C_OPT/bin/dsmcInitialise+' '$C_DIR/platforms/$C_OPT/lib/libdsmcFoam+.so' '$C_DIR/platforms/$C_OPT/lib/liblagrangian+.so'
echo 'VERIFY_OK'
EOF
}

do_submit() {
  local c="$1" run_id="$2"
  load_cluster_cfg "$c"
  mkdir -p "$STATE_DIR/$c"
  local job_file="$STATE_DIR/$c/job-$run_id.slurm"
  local remote_log="$C_DIR/.deploy-logs/$run_id-$c.log"

  build_job_script "$c" "$run_id" > "$job_file"
  log "[$c] 提交全量编译与计算节点校验作业 (run_id=$run_id, sbatch: $C_SBATCH)"
  if [ "$DRY_RUN" -eq 1 ]; then
    printf '[dry-run sbatch %s] %s -> %s\n' "$C_HOST" "$C_SBATCH" "$remote_log"
    return 0
  fi

  local job_id
  job_id=$(ssh -o BatchMode=yes -o ConnectTimeout=15 "$C_HOST" \
    "mkdir -p '$C_DIR/.deploy-logs' && sbatch --parsable $C_SBATCH -J 'hydlb-$c' -o '$remote_log' -e '$remote_log'" < "$job_file")
  job_id="${job_id%%;*}"
  if [[ ! "$job_id" =~ ^[0-9]+$ ]]; then
    echo "[$c] 提交失败，返回异常: $job_id" >&2
    exit 1
  fi
  cat > "$STATE_DIR/$c/latest.env" <<EOF
CLUSTER=$c
HOST=$C_HOST
RUN_ID=$run_id
JOB_ID=$job_id
REMOTE_LOG=$remote_log
EOF
  log "[$c] 已提交 JobID=$job_id (远端日志: $remote_log)"
}

do_status() {
  local c="$1"
  local env_file="$STATE_DIR/$c/latest.env"
  if [ ! -f "$env_file" ]; then
    echo "[$c] 无本地提交记录 ($env_file)"
    return 0
  fi
  # shellcheck source=/dev/null
  source "$env_file"
  remote_exec "$HOST" "sacct -X -n -j '$JOB_ID' -o JobIDRaw,State,ExitCode -P 2>/dev/null || squeue -h -j '$JOB_ID' -o '%i %T %R'"
}

do_wait() {
  local c="$1"
  local env_file="$STATE_DIR/$c/latest.env"
  if [ ! -f "$env_file" ]; then
    echo "[$c] 缺少 $env_file，请先 submit" >&2
    return 1
  fi
  # shellcheck source=/dev/null
  source "$env_file"
  if [ "$DRY_RUN" -eq 1 ]; then
    log "[$c] [dry-run] 将轮询 JobID=$JOB_ID 直至终态并提取日志摘要"
    return 0
  fi

  local st=""
  for _ in $(seq 1 180); do
    st=$(ssh -o BatchMode=yes -o ConnectTimeout=15 "$HOST" \
      "sacct -X -n -j '$JOB_ID' -o JobIDRaw,State,ExitCode -P 2>/dev/null; squeue -h -j '$JOB_ID' -o '%i %T'" || true)
    if echo "$st" | grep -qE "COMPLETED|FAILED|CANCELLED|TIMEOUT|OUT_OF_MEMORY|NODE_FAIL"; then
      break
    fi
    sleep 15
  done

  echo "=== [$c] JobID=$JOB_ID 状态 ==="
  echo "$st" | head -n 5
  ssh -o BatchMode=yes -o ConnectTimeout=15 "$HOST" \
    "echo '--- 关键标志与 SHA-256 ---'; grep -E 'HYDLB-BUILD-OK|ldd_not_found|HELP_RC|VERIFY_OK|libparmetis|platforms/' '$REMOTE_LOG' 2>/dev/null | tail -n 20; echo '--- 报错摘要 (若有) ---'; grep -n -E 'error:|No rule to make|Stop\\.|make: \\*\\*\\*' '$REMOTE_LOG' 2>/dev/null | head -n 10 || true"
}

main() {
  [ $# -lt 2 ] && usage
  local action="$1" target="$2"
  shift 2
  while [ $# -gt 0 ]; do
    case "$1" in
      --dry-run) DRY_RUN=1 ;;
      *) usage ;;
    esac
    shift
  done

  local clusters=()
  case "$target" in
    all) clusters=(sgty sgwz bja9) ;;
    sgty|sgwz|bja9) clusters=("$target") ;;
    *) usage ;;
  esac

  local run_id="${RUN_ID:-$(date '+%Y%m%d-%H%M%S')}"
  case "$action" in
    sync)
      for c in "${clusters[@]}"; do do_sync "$c"; done
      ;;
    submit)
      for c in "${clusters[@]}"; do do_submit "$c" "$run_id"; done
      ;;
    status)
      for c in "${clusters[@]}"; do do_status "$c"; done
      ;;
    wait)
      for c in "${clusters[@]}"; do do_wait "$c"; done
      ;;
    all)
      for c in "${clusters[@]}"; do do_sync "$c"; done
      for c in "${clusters[@]}"; do do_submit "$c" "$run_id"; done
      for c in "${clusters[@]}"; do do_wait "$c"; done
      ;;
    *)
      usage
      ;;
  esac
}

main "$@"
