#!/usr/bin/env bash
# 一键同步本地 hyStrath_dlb 最新源码至 sgty / sgwz / bja9 并提交干净全量编译与计算节点 6 件校验。
# 本地仓库全程只读，状态与凭据默认落盘至 /tmp/hydlb-3clusters-deploy（可用 STATE_DIR 覆盖）。
# 同步/提交前均执行 squeue 活跃作业拦截；同步前将完整 platforms/ 备份至 $D/frozen/before-<RUN_ID>/ 并校验 6 件核心产物。
#
# 用法:
#   bash doc/scripts/sync-build-3clusters.sh <sync|submit|status|wait|all> <sgty|sgwz|bja9|all> [--dry-run] [--allow-active-jobs]

set -euo pipefail

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(cd -- "$SCRIPT_DIR/../.." && pwd)"
STATE_DIR="${STATE_DIR:-/tmp/hydlb-3clusters-deploy}"
DRY_RUN=0
ALLOW_ACTIVE_JOBS=0

DEFAULT_CHECK_FILES=(
  "src/lagrangian/dsmc/replicatedMesh/dsmcReplicatedMesh.C"
  "src/lagrangian/dsmc/parcels/dsmcParcel.H"
  "src/lagrangian/dsmc/macroscopicProperties/derived/combined/dsmcVolFields/dsmcVolFields.C"
)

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

CORE_ARTIFACTS=(
  "bin/dsmcFoam+"
  "bin/dsmcInitialise+"
  "bin/reconstructPar"
  "lib/libdsmcFoam+.so"
  "lib/liblagrangian+.so"
  "lib/libreconstruct.so"
)

usage() {
  cat <<'EOF'
用法:
  bash doc/scripts/sync-build-3clusters.sh <action> <target> [--dry-run] [--allow-active-jobs]

参数:
  action              : sync | submit | status | wait | all
  target              : sgty | sgwz | bja9 | all
  --dry-run           : 仅静态预演将执行的命令与 Slurm 脚本，不代表远端实跑验真
  --allow-active-jobs : 人工核实远端活跃作业与 dlb-new 无关后，跳过 squeue 拦截

环境变量:
  STATE_DIR : 本地状态与凭据目录（默认 /tmp/hydlb-3clusters-deploy）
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
      C_SBATCH="-p tyhcnormal -n 16"
      C_J='${SLURM_NTASKS:-16}'
      C_EXTRA_LDD=""
      ;;
    sgwz)
      C_HOST="sgwz"
      C_DIR="/work/home/acpovf0xmc/users/xiaochenxiang/DSMC/dsmcFoamPar/v1706/dlb-new"
      C_OPT="linux64GccDPInt32Opt"
      C_ENV="source /work/home/acpovf0xmc/users/xiaochenxiang/software/scripts/env-dlb.sh"
      C_SBATCH="-p wzacnormal -n 16"
      C_J='${SLURM_NTASKS:-16}'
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

build_squeue_guard_snippet() {
  local c="$1"
  cat <<EOF
if [ '$ALLOW_ACTIVE_JOBS' -ne 1 ]; then
  active=\$(squeue -u "\$USER" -h -o '%i %T %j %Z')
  if [ -n "\$active" ]; then
    echo '[$c] ERROR: 检测到活跃 Slurm 作业，已中止操作；若核实与 dlb-new 无关请加 --allow-active-jobs:' >&2
    echo "\$active" >&2
    exit 1
  fi
fi
EOF
}

do_preflight_guard_and_backup() {
  local c="$1" run_id="$2"
  local rel_list="${CORE_ARTIFACTS[*]}"
  local squeue_snippet
  squeue_snippet="$(build_squeue_guard_snippet "$c")"

  log "[$c] 0/4 同步前安全守卫（squeue 强校验 + frozen/before-$run_id 完整 platforms 快照与 6/6 核验）"
  local guard_cmd
  guard_cmd="set -euo pipefail
$squeue_snippet
SNAP='$C_DIR/frozen/before-$run_id'
if [ -e \"\$SNAP\" ]; then
  echo \"[$c] ERROR: 快照目录已存在，拒绝覆盖历史回滚点: \$SNAP\" >&2
  exit 1
fi
if [ ! -d '$C_DIR/platforms/$C_OPT' ]; then
  echo '[$c] ERROR: 远端缺少现有产物目录 $C_DIR/platforms/$C_OPT，拒绝执行原地覆盖同步' >&2
  exit 1
fi
for rel in $rel_list; do
  if [ ! -f '$C_DIR/platforms/$C_OPT/'\"\$rel\" ]; then
    echo \"[$c] ERROR: 现有部署缺少核心产物 \$rel，快照将不完整，已中止同步\" >&2
    exit 1
  fi
done
mkdir -p \"\$SNAP\"
cp -a '$C_DIR/platforms' \"\$SNAP/platforms\"
(
  cd \"\$SNAP\"
  sha256sum \$(for rel in $rel_list; do printf 'platforms/$C_OPT/%s\n' \"\$rel\"; done) > before.sha256
  sha256sum -c before.sha256 >/dev/null
  test \"\$(wc -l < before.sha256)\" -eq 6
)
echo \"[$c] SNAPSHOT_OK path=\$SNAP core_files=6\""

  remote_exec "$C_HOST" "$guard_cmd"
  if [ "$DRY_RUN" -ne 1 ]; then
    cat > "$STATE_DIR/$c/sync.receipt" <<EOF
CLUSTER=$c
HOST=$C_HOST
RUN_ID=$run_id
SNAP_DIR=$C_DIR/frozen/before-$run_id
EOF
  fi
}

do_sync() {
  local c="$1" run_id="$2"
  load_cluster_cfg "$c"
  mkdir -p "$STATE_DIR/$c"

  do_preflight_guard_and_backup "$c" "$run_id"

  local rsync_flags=(-a --delete --delete-excluded
    --exclude='Make/linux64*' --exclude='lnInclude' --exclude='platforms'
    --exclude='*.o' --exclude='*.dep')

  log "[$c] 1/4 同步 src/ 与 applications/ 到 $C_HOST:$C_DIR (排除本地构建缓存)"
  if [ "$DRY_RUN" -eq 1 ]; then
    printf '[dry-run rsync] rsync %s %s %s %s:%s/\n' "${rsync_flags[*]}" "$REPO_DIR/src" "$REPO_DIR/applications" "$C_HOST" "$C_DIR"
  else
    rsync "${rsync_flags[@]}" "$REPO_DIR/src" "$REPO_DIR/applications" "$C_HOST:$C_DIR/"
  fi

  log "[$c] 2/4 全深度清理远端旧构建产物与越界 .dep/.o"
  local clean_cmd="set -e; cd '$C_DIR' && rm -rf platforms src/lagrangian/applications && find src applications -type d \\( -name 'linux64*' -o -name 'lnInclude' \\) -prune -exec rm -rf {} + && find src applications -type f \\( -name '*.dep' -o -name '*.o' \\) -delete && rem=\$(find src applications \\( -name 'linux64*' -o -name 'lnInclude' -o -name '*.dep' -o -name '*.o' \\) | wc -l) && echo \"[\$HOSTNAME] clean_remaining=\$rem\" && test \"\$rem\" -eq 0"
  remote_exec "$C_HOST" "$clean_cmd"

  log "[$c] 3/4 核对关键源码 SHA-256"
  local files_str="${DEFAULT_CHECK_FILES[*]}"
  if [ "$DRY_RUN" -eq 1 ]; then
    (cd "$REPO_DIR" && sha256sum "${DEFAULT_CHECK_FILES[@]}")
    return 0
  fi
  (cd "$REPO_DIR" && sha256sum "${DEFAULT_CHECK_FILES[@]}") > "$STATE_DIR/$c/local.sha256"
  remote_exec "$C_HOST" "cd '$C_DIR' && sha256sum $files_str" > "$STATE_DIR/$c/remote.sha256"
  diff -u "$STATE_DIR/$c/local.sha256" "$STATE_DIR/$c/remote.sha256"
  log "[$c] 4/4 SHA-256 核对一致 (3/3 OK)"
}

build_job_script() {
  local c="$1" run_id="$2"
  load_cluster_cfg "$c"
  local artifact_paths=()
  local rel
  for rel in "${CORE_ARTIFACTS[@]}"; do
    artifact_paths+=("'$C_DIR/platforms/$C_OPT/$rel'")
  done
  local artifact_list="${artifact_paths[*]}"

  cat <<EOF
#!/bin/bash
set -eo pipefail
set +e
$C_ENV
set -e
cd '$C_DIR'
export WM_PROJECT_USER_DIR='$C_DIR'
J=$C_J
EOF
  for t in "${WMAKE_TARGETS[@]}"; do
    printf "echo '=== wmake %s ==='\nwmake -j\"\$J\" '%s'\n" "$t" "$t"
  done
  cat <<EOF
echo 'HYDLB-BUILD-OK'
# 严格在计算节点内完成 6/6 核心产物验证（sgwz 严禁在登录节点执行二进制）
test "\$(command -v dsmcFoam+)" = '$C_DIR/platforms/$C_OPT/bin/dsmcFoam+'
test "\$(command -v dsmcInitialise+)" = '$C_DIR/platforms/$C_OPT/bin/dsmcInitialise+'
test "\$(command -v reconstructPar)" = '$C_DIR/platforms/$C_OPT/bin/reconstructPar'
for bin in $artifact_list; do
  test -f "\$bin" || { echo "ERROR: missing artifact \$bin" >&2; exit 1; }
  ldd_out=\$(ldd "\$bin")
  if printf '%s\n' "\$ldd_out" | grep -q 'not found'; then
    echo "ERROR: missing shared library in \$bin" >&2
    printf '%s\n' "\$ldd_out" | grep 'not found' >&2
    exit 1
  fi
  echo "ldd_not_found(\$(basename "\$bin"))=0"
done
EOF
  if [ -n "$C_EXTRA_LDD" ]; then
    cat <<EOF
dsmc_ldd=\$(ldd '$C_DIR/platforms/$C_OPT/bin/dsmcFoam+')
printf '%s\n' "\$dsmc_ldd" | grep -F '$C_EXTRA_LDD'
EOF
  fi
  cat <<EOF
'$C_DIR/platforms/$C_OPT/bin/dsmcFoam+' -help >/dev/null
'$C_DIR/platforms/$C_OPT/bin/dsmcInitialise+' -help >/dev/null
'$C_DIR/platforms/$C_OPT/bin/reconstructPar' -help >/dev/null
echo 'HELP_RC=0'
sha256sum $artifact_list
echo 'VERIFY_OK'
EOF
}

do_submit() {
  local c="$1" run_id="$2"
  load_cluster_cfg "$c"
  mkdir -p "$STATE_DIR/$c"
  local job_file="$STATE_DIR/$c/job-$run_id.slurm"
  local remote_log="$C_DIR/.deploy-logs/$run_id-$c.log"
  local job_name="hydlb-$c-$run_id"
  local squeue_snippet
  squeue_snippet="$(build_squeue_guard_snippet "$c")"

  # 防止独立 submit 绕过前置守卫：校验同步快照凭据 + 远端 squeue 强校验
  if [ "$DRY_RUN" -ne 1 ]; then
    if [ ! -f "$STATE_DIR/$c/sync.receipt" ]; then
      echo "[$c] ERROR: 缺少 $STATE_DIR/$c/sync.receipt，禁止绕过 sync 快照守卫直接 submit" >&2
      exit 1
    fi
    # shellcheck source=/dev/null
    source "$STATE_DIR/$c/sync.receipt"
    remote_exec "$C_HOST" "set -euo pipefail
$squeue_snippet
test -f '$SNAP_DIR/before.sha256' || { echo '[$c] ERROR: 远端快照凭据缺失: $SNAP_DIR/before.sha256' >&2; exit 1; }"
  else
    remote_exec "$C_HOST" "set -euo pipefail
$squeue_snippet
test -f '$C_DIR/frozen/before-$run_id/before.sha256'"
  fi

  build_job_script "$c" "$run_id" > "$job_file"
  log "[$c] 提交全量编译与计算节点 6/6 校验作业 (run_id=$run_id, job_name=$job_name, sbatch: $C_SBATCH)"
  if [ "$DRY_RUN" -eq 1 ]; then
    printf '[dry-run sbatch %s] %s -J %s -> %s\n' "$C_HOST" "$C_SBATCH" "$job_name" "$remote_log"
    return 0
  fi

  # 提交前落盘可回查凭据（断连后可按 JOB_NAME 查 squeue/sacct，禁止盲目回滚）
  cat > "$STATE_DIR/$c/job.receipt" <<EOF
STATUS=submitting
CLUSTER=$c
HOST=$C_HOST
RUN_ID=$run_id
JOB_NAME=$job_name
REMOTE_LOG=$remote_log
EOF

  local job_id
  job_id=$(ssh -o BatchMode=yes -o ConnectTimeout=15 "$C_HOST" \
    "mkdir -p '$C_DIR/.deploy-logs' && sbatch --parsable $C_SBATCH -J '$job_name' -o '$remote_log' -e '$remote_log'" < "$job_file")
  job_id="${job_id%%;*}"
  if [[ ! "$job_id" =~ ^[0-9]+$ ]]; then
    echo "[$c] 提交失败，返回异常: $job_id（请凭 $STATE_DIR/$c/job.receipt 查 squeue/sacct 后再处置）" >&2
    exit 1
  fi
  cat > "$STATE_DIR/$c/job.receipt" <<EOF
STATUS=submitted
CLUSTER=$c
HOST=$C_HOST
RUN_ID=$run_id
JOB_NAME=$job_name
JOB_ID=$job_id
REMOTE_LOG=$remote_log
EOF
  cat > "$STATE_DIR/$c/latest.env" <<EOF
CLUSTER=$c
HOST=$C_HOST
RUN_ID=$run_id
JOB_NAME=$job_name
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
    log "[$c] [dry-run] 将轮询 JobID=$JOB_ID 并强校验 COMPLETED|0:0 与 VERIFY_OK"
    return 0
  fi

  local st="" terminal=0
  for _ in $(seq 1 180); do
    st=$(ssh -o BatchMode=yes -o ConnectTimeout=15 "$HOST" \
      "sacct -X -n -j '$JOB_ID' -o JobIDRaw,State,ExitCode -P; squeue -h -j '$JOB_ID' -o '%i %T'" 2>/dev/null || true)
    if printf '%s\n' "$st" | grep -qE "^${JOB_ID}\|(COMPLETED|FAILED|CANCELLED|TIMEOUT|OUT_OF_MEMORY|NODE_FAIL)\|"; then
      terminal=1
      break
    fi
    sleep 15
  done

  if [ "$terminal" -ne 1 ]; then
    echo "[$c] ERROR: 等待 JobID=$JOB_ID 超时（180×15s），未进入终态" >&2
    return 1
  fi

  local sacct_out
  sacct_out=$(ssh -o BatchMode=yes -o ConnectTimeout=15 "$HOST" \
    "sacct -X -n -j '$JOB_ID' -o JobIDRaw,State,ExitCode -P")
  echo "=== [$c] JobID=$JOB_ID 终态 ==="
  printf '%s\n' "$sacct_out"

  ssh -o BatchMode=yes -o ConnectTimeout=15 "$HOST" \
    "echo '--- 关键标志与 SHA-256 ---'; grep -E 'HYDLB-BUILD-OK|ldd_not_found|HELP_RC|VERIFY_OK|libparmetis|platforms/' '$REMOTE_LOG' 2>/dev/null | tail -n 30 || true; echo '--- 报错摘要 (若有) ---'; grep -n -E 'error:|ERROR:|No rule to make|Stop\\.|make: \\*\\*\\*' '$REMOTE_LOG' 2>/dev/null | head -n 10 || true"

  if ! printf '%s\n' "$sacct_out" | grep -qE "^${JOB_ID}\|COMPLETED\|0:0$"; then
    echo "[$c] ERROR: JobID=$JOB_ID 未达到 COMPLETED|0:0" >&2
    return 1
  fi

  ssh -o BatchMode=yes -o ConnectTimeout=15 "$HOST" "set -euo pipefail
test -f '$REMOTE_LOG'
grep -qx 'HYDLB-BUILD-OK' '$REMOTE_LOG'
grep -qx 'HELP_RC=0' '$REMOTE_LOG'
grep -qx 'VERIFY_OK' '$REMOTE_LOG'
test \"\$(grep -c '^ldd_not_found(.*)=0\$' '$REMOTE_LOG')\" -eq 6"
  log "[$c] VERIFY_GATE_PASS (JobID=$JOB_ID, COMPLETED|0:0, 6/6 ldd + HELP_RC=0 + VERIFY_OK)"
}

main() {
  [ $# -lt 2 ] && usage
  local action="$1" target="$2"
  shift 2
  while [ $# -gt 0 ]; do
    case "$1" in
      --dry-run) DRY_RUN=1 ;;
      --allow-active-jobs) ALLOW_ACTIVE_JOBS=1 ;;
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
      for c in "${clusters[@]}"; do do_sync "$c" "$run_id"; done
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
      for c in "${clusters[@]}"; do do_sync "$c" "$run_id"; done
      for c in "${clusters[@]}"; do do_submit "$c" "$run_id"; done
      for c in "${clusters[@]}"; do do_wait "$c"; done
      ;;
    *)
      usage
      ;;
  esac
}

main "$@"
