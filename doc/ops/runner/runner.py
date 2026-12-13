#!/usr/bin/env python3
"""Controlled declarative experiment runner (Python 3.6.8+).

Use check <experiment.json> to validate, bundle <experiment.json> --out <dir>
to seal, and submit <dir> --dry-run to verify the bundle locally.
Use watch <dir> for bundled jobs or watchdog --help for standalone supervision.
Use collect <dir> to retrieve whitelisted evidence.
"""
import argparse
import errno
import fcntl
import json
import math
import os
import re
import shlex
import shutil
import subprocess
import sys
import time

RUNNER_DIR = os.path.dirname(os.path.abspath(__file__))
if RUNNER_DIR not in sys.path:
    sys.path.insert(0, RUNNER_DIR)

import gates  # noqa: E402

REPO_ROOT = gates.REPO_ROOT
RUNNER_REL = gates.RUNNER_REL

# Control-side watchdog. Pending time is excluded from the startup timeout.
TIME_LINE_RE = re.compile(r"^\s*Time\s*=\s*([0-9eE.+\-]+)", re.M)
TERMINAL_STATES = frozenset([
    "COMPLETED", "FAILED", "CANCELLED", "TIMEOUT", "NODE_FAIL", "OUT_OF_MEMORY", "PREEMPTED",
    "BOOT_FAIL", "DEADLINE", "REVOKED",
])


def parse_latest_solver_time(text):
    """Return latest solver Time token string (or None if no computation step recorded)."""
    matches = TIME_LINE_RE.findall(text or "")
    if not matches:
        return None
    return matches[-1]


class SlurmSSHBackend(object):
    """Real bjm8 Slurm control-side probe via lightweight read-only SSH + scancel."""

    def __init__(self, ssh_host, remote_run_dir):
        self.ssh_host = ssh_host
        self.remote_run_dir = remote_run_dir

    def _ssh(self, cmd):
        return subprocess.run(
            ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=10", self.ssh_host, cmd],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            universal_newlines=True,
        )

    def query_state(self, job_id):
        p = self._ssh("squeue -h -j {} -o '%T'".format(job_id))
        if p.returncode == 0 and p.stdout.strip():
            return p.stdout.strip().splitlines()[0].strip().split()[0]
        p2 = self._ssh("sacct -n -X -j {} -o State%32".format(job_id))
        if p2.returncode == 0 and p2.stdout.strip():
            return p2.stdout.strip().splitlines()[0].strip().split()[0]
        return "UNKNOWN"

    def query_progress_token(self, job_id):
        cmd = (
            "cd " + shlex.quote(self.remote_run_dir) + " 2>/dev/null && "
            "IFS=\"$(printf '\\t')\" read -r arm_id arm_dir 2>/dev/null < current_arm.txt || exit 1; "
            "test -n \"$arm_id\" && test -n \"$arm_dir\" || exit 1; "
            "log=\"$arm_dir/rank-0.stdout\"; "
            "test -f \"$log\" || log=\"$arm_dir/solver.stdout\"; "
            "printf '%s\\n' \"$arm_id\"; "
            "grep '^[[:space:]]*Time[[:space:]]*=' -- \"$log\" 2>/dev/null | tail -n 1"
        )
        p = self._ssh(cmd)
        if p.returncode != 0:
            return None
        arm_id, _, solver_line = p.stdout.partition("\n")
        if not arm_id:
            return None
        return "{}:{}".format(arm_id, parse_latest_solver_time(solver_line) or "")

    def cancel_job(self, job_id, reason):
        p = self._ssh("scancel {}".format(job_id))
        return p.returncode == 0, (p.stdout + p.stderr).strip()


def run_watchdog(
    job_id,
    backend,
    first_step_timeout_sec=180,
    stall_timeout_sec=180,
    poll_interval_sec=15,
    max_polls=None,
    clock_fn=None,
    sleep_fn=None,
):
    """Run independent supervision loop until job reaches terminal state or is cancelled.

    Injectable clock_fn and sleep_fn allow deterministic zero-sleep unit/negative testing.
    Returns a structured summary dict with the command exit_code.
    """
    now_fn = clock_fn or time.time
    wait_fn = sleep_fn or time.sleep

    running_since = None
    active_arm = None
    last_progress_token = None
    last_progress_at = None
    polls = 0
    history = []

    while True:
        polls += 1
        t_now = float(now_fn())
        state = backend.query_state(job_id)

        if state in TERMINAL_STATES:
            return {
                "job_id": str(job_id),
                "outcome": "TERMINAL",
                "exit_code": 0 if state == "COMPLETED" else 1,
                "final_state": state,
                "cancelled_by_watchdog": False,
                "last_progress_token": last_progress_token,
                "polls": polls,
                "reason": "Job reached terminal state {}".format(state),
                "history_tail": history[-10:],
            }

        if state == "RUNNING":
            if running_since is None:
                running_since = t_now
            token = backend.query_progress_token(job_id)
            if token is not None:
                arm_id, separator, solver_time = token.partition(":")
                if separator and arm_id != active_arm:
                    if active_arm is not None and last_progress_token is None:
                        running_since = t_now
                    active_arm = arm_id
                # An arm transition resets the stall clock. A marker alone
                # cannot satisfy the first-step deadline or replace a time in the same arm.
                if separator and not solver_time and (
                    last_progress_token is None or arm_id == last_progress_token.partition(":")[0]
                ):
                    token = None
            if token is not None and token != last_progress_token:
                last_progress_token = token
                last_progress_at = t_now

            history.append({
                "t": round(t_now, 2),
                "state": state,
                "progress": last_progress_token,
            })

            if last_progress_token is None:
                elapsed_start = t_now - running_since
                if elapsed_start >= first_step_timeout_sec:
                    reason = (
                        "first_step_timeout: RUNNING for {:.1f}s (>= {}s) with no solver Time step"
                    ).format(elapsed_start, first_step_timeout_sec)
                    ok, msg = backend.cancel_job(job_id, reason)
                    return {
                        "job_id": str(job_id),
                        "outcome": "CANCELLED_FIRST_STEP_TIMEOUT",
                        "exit_code": 2,
                        "final_state": "CANCELLED" if ok else state,
                        "cancelled_by_watchdog": True,
                        "cancel_ok": ok,
                        "cancel_msg": msg,
                        "last_progress_token": None,
                        "running_elapsed_sec": round(elapsed_start, 2),
                        "polls": polls,
                        "reason": reason,
                        "history_tail": history[-10:],
                    }
            else:
                stalled_sec = t_now - last_progress_at
                if stalled_sec >= stall_timeout_sec:
                    reason = (
                        "progress_stall_timeout: stuck at Time={} for {:.1f}s (>= {}s)"
                    ).format(last_progress_token, stalled_sec, stall_timeout_sec)
                    ok, msg = backend.cancel_job(job_id, reason)
                    return {
                        "job_id": str(job_id),
                        "outcome": "CANCELLED_STALL_TIMEOUT",
                        "exit_code": 2,
                        "final_state": "CANCELLED" if ok else state,
                        "cancelled_by_watchdog": True,
                        "cancel_ok": ok,
                        "cancel_msg": msg,
                        "last_progress_token": last_progress_token,
                        "stalled_sec": round(stalled_sec, 2),
                        "polls": polls,
                        "reason": reason,
                        "history_tail": history[-10:],
                    }
        else:
            # PENDING / CONFIGURING / UNKNOWN: do NOT start first-step timeout clock.
            history.append({"t": round(t_now, 2), "state": state, "progress": last_progress_token})

        if max_polls is not None and polls >= max_polls:
            return {
                "job_id": str(job_id),
                "outcome": "POLL_LIMIT_REACHED",
                "exit_code": 1,
                "final_state": state,
                "cancelled_by_watchdog": False,
                "last_progress_token": last_progress_token,
                "polls": polls,
                "reason": "Stopped after max_polls={}".format(max_polls),
                "history_tail": history[-10:],
            }

        wait_fn(poll_interval_sec)


def cmd_watchdog(args):
    backend = SlurmSSHBackend(args.ssh_host, args.remote_dir)
    res = run_watchdog(
        job_id=args.job_id,
        backend=backend,
        first_step_timeout_sec=args.first_step_timeout,
        stall_timeout_sec=args.stall_timeout,
        poll_interval_sec=args.poll_interval,
    )
    if args.out:
        with open(args.out, "w") as f:
            json.dump(res, f, indent=2, sort_keys=True)
            f.write("\n")
    sys.stdout.write(json.dumps(res, indent=2, sort_keys=True) + "\n")
    return res["exit_code"]


def _write_json_atomic(path, obj):
    tmp = path + ".tmp"
    with open(tmp, "w") as f:
        json.dump(obj, f, indent=2, sort_keys=True)
        f.write("\n")
    os.replace(tmp, path)


def _compute_bundle_hashes(bundle_dir):
    """Compute sorted relative SHA-256 table for all immutable files in bundle_dir."""
    skip = frozenset([
        "bundle.sha256", "manifest.json", "submit.lock", "watchdog_summary.json", "collect_summary.json",
    ])
    records = []
    for root, dirs, files in os.walk(bundle_dir):
        if os.path.abspath(root) == os.path.abspath(bundle_dir) and "collected" in dirs:
            dirs.remove("collected")
        dirs.sort()
        for fn in sorted(files):
            full = os.path.join(root, fn)
            rel = os.path.relpath(full, bundle_dir)
            if rel in skip:
                continue
            records.append((rel, gates.sha256_file(full)))
    records.sort(key=lambda x: x[0])
    return records


def verify_bundle_integrity(bundle_dir, repo_root=REPO_ROOT):
    """Hard gate run immediately before submission: verify zero tampering since preflight."""
    errors = []
    receipt_path = os.path.join(bundle_dir, "preflight_receipt.json")
    manifest_path = os.path.join(bundle_dir, "manifest.json")
    sha_path = os.path.join(bundle_dir, "bundle.sha256")

    exp_path = os.path.join(bundle_dir, "experiment.json")

    for p in (receipt_path, manifest_path, sha_path, exp_path):
        if not os.path.isfile(p):
            errors.append("Missing required bundle file: {}".format(os.path.basename(p)))
    if errors:
        return False, errors, None, None

    try:
        receipt = gates.load_json(receipt_path)
        manifest = gates.load_json(manifest_path)
    except ValueError as exc:
        return False, ["Invalid bundle JSON: {}".format(exc)], None, None
    if not isinstance(receipt, dict) or not isinstance(manifest, dict):
        return False, ["Bundle manifest and receipt must be JSON objects"], None, None

    if receipt.get("status") != "PASSED":
        errors.append("Preflight receipt status is '{}', expected 'PASSED'".format(receipt.get("status")))

    m_errs = gates.validate_manifest_schema(manifest)
    errors.extend(m_errs)

    actual_receipt_sha = gates.sha256_file(receipt_path)
    if manifest.get("receipt_sha256") != actual_receipt_sha:
        errors.append("manifest.receipt_sha256 does not match preflight_receipt.json (tampered)")

    if manifest.get("bundle_sha256_digest") != gates.sha256_file(sha_path):
        errors.append("manifest.bundle_sha256_digest does not match bundle.sha256")
    if receipt.get("experiment_sha256") != gates.sha256_file(exp_path):
        errors.append("Bundled experiment.json SHA differs from preflight_receipt.json")

    for field, expected_type in (
        ("run_id", str), ("profile", str), ("baseline", str), ("binary_asset", str),
        ("partition", str), ("nodes", int), ("walltime_minutes", int),
        ("requested_node_minutes", int), ("max_node_minutes", int),
    ):
        declared = manifest.get(field)
        approved = receipt.get(field)
        if type(declared) is not expected_type or type(approved) is not expected_type or declared != approved:
            errors.append("manifest.{} does not match preflight_receipt.json".format(field))

    # Verify every file recorded in bundle.sha256 matches exact digest.
    expected_map = {}
    with open(sha_path, "r") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split(None, 1)
            if len(parts) != 2:
                errors.append("Malformed line in bundle.sha256: {}".format(line))
                continue
            expected_map[parts[1].strip()] = parts[0].strip()

    actual_records = dict(_compute_bundle_hashes(bundle_dir))
    for rel, want_sha in sorted(expected_map.items()):
        got_sha = actual_records.get(rel)
        if got_sha is None:
            errors.append("Bundle file deleted after preflight: {}".format(rel))
        elif got_sha != want_sha:
            errors.append("Bundle file modified after preflight: {} (got {} vs {})".format(
                rel, got_sha[:12], want_sha[:12]))
    extra_files = sorted(k for k in actual_records if k not in expected_map)
    if extra_files:
        errors.append("Unsealed extra files found in bundle: {}".format(extra_files))

    # Re-verify bundled launcher, products.sha256, and arm controlDicts against receipt & frozen profile.
    bundled_launcher = os.path.join(bundle_dir, "bjm8_launcher.sh")
    if not os.path.isfile(bundled_launcher):
        errors.append("Bundled launcher missing")
    elif gates.sha256_file(bundled_launcher) != receipt.get("launcher_sha256"):
        errors.append("Bundled launcher SHA differs from preflight_receipt.json")

    profile_name = receipt.get("profile")
    baseline_name = receipt.get("baseline")
    profile_path = os.path.join(repo_root, gates.RUNNER_REL, str(profile_name) + ".json")
    if not os.path.isfile(profile_path):
        errors.append("Frozen profile missing for bundle verification: {}".format(profile_path))
    else:
        prof = gates.load_json(profile_path)
        want_lsha = prof.get("launcher", {}).get("sha256")
        if os.path.isfile(bundled_launcher) and want_lsha and gates.sha256_file(bundled_launcher) != want_lsha:
            errors.append("Bundled launcher SHA differs from frozen profile {}".format(profile_name))
        bcfg = prof.get("baselines", {}).get(baseline_name, {})
        want_psha = bcfg.get("products_sha256_sha256")
        bundled_products = os.path.join(bundle_dir, "products.sha256")
        if not os.path.isfile(bundled_products):
            errors.append("Bundled products.sha256 missing (mandatory for submission)")
        elif not want_psha or gates.sha256_file(bundled_products) != want_psha:
            errors.append("Bundled products.sha256 SHA differs from frozen profile baseline '{}'".format(baseline_name))

    arm_shas = receipt.get("arm_controlDict_sha256") or {}
    for aid, want_cd_sha in sorted(arm_shas.items()):
        arm_cd = os.path.join(bundle_dir, "arms", aid, "system", "controlDict")
        if not os.path.isfile(arm_cd):
            errors.append("Bundled arm controlDict missing: {}".format(aid))
        elif gates.sha256_file(arm_cd) != want_cd_sha:
            errors.append("Bundled arm '{}' controlDict SHA differs from preflight_receipt.json".format(aid))

    return len(errors) == 0, errors, manifest, receipt


def cmd_check(args):
    ok, errs, rec = gates.validate_experiment(
        args.experiment, repo_root=REPO_ROOT, remote_probe=args.remote
    )
    if not ok:
        for e in errs:
            sys.stderr.write("BLOCKED: {}\n".format(e))
        return 1
    sys.stdout.write("PREFLIGHT PASSED: run_id={} arms={} budget={}/{} node-min\n".format(
        rec["run_id"], len(rec["arm_controlDict_sha256"]),
        rec["requested_node_minutes"], rec["max_node_minutes"]
    ))
    if args.json:
        sys.stdout.write(json.dumps(rec, indent=2, sort_keys=True) + "\n")
    return 0


def cmd_bundle(args):
    out_dir = os.path.abspath(args.out)
    if os.path.exists(out_dir) and os.listdir(out_dir):
        sys.stderr.write("BLOCKED: bundle output directory must be empty/new: {}\n".format(out_dir))
        return 1

    ok, errs, rec = gates.validate_experiment(
        args.experiment, repo_root=REPO_ROOT, remote_probe=args.remote, write_dir=out_dir
    )
    if not ok:
        for e in errs:
            sys.stderr.write("BLOCKED: {}\n".format(e))
        return 1

    exp = gates.load_json(args.experiment)
    profile = gates.load_json(
        os.path.join(REPO_ROOT, RUNNER_REL, exp["profile"] + ".json")
    )
    assets = gates.load_json(os.path.join(REPO_ROOT, RUNNER_REL, "assets.json"))
    assets_by_id = dict((a["id"], a) for a in assets.get("assets", []))
    bin_asset = assets_by_id[exp["binary_asset"]]

    # Copy frozen launcher, experiment declaration, and binary product SHA lock.
    shutil.copy2(os.path.join(REPO_ROOT, profile["launcher"]["path"]),
                 os.path.join(out_dir, "bjm8_launcher.sh"))
    shutil.copy2(args.experiment, os.path.join(out_dir, "experiment.json"))
    if bin_asset.get("products_sha256_path"):
        shutil.copy2(os.path.join(REPO_ROOT, bin_asset["products_sha256_path"]),
                     os.path.join(out_dir, "products.sha256"))

    # Write deterministic arms.tsv consumed by frozen bjm8_launcher.sh.
    bcfg = profile["baselines"][exp["baseline"]]
    in_src = bcfg["input_source"]
    input_mode = in_src["mode"]
    input_dir = in_src["remote_dir"]
    seed_num = str(exp.get("seed_number", "-"))
    arms_lines = [
        "#arm_id\tarm_dir\tranks\tppn\tthreads\tarm_timeout_sec\tnodes\tinput_mode\tinput_dir\texpected_cd_sha\tseed_num\n"
    ]
    for arm in exp["arms"]:
        aid = arm["id"]
        ranks = arm["ranks"]
        nodes = exp["nodes"]
        ppn = ranks // nodes
        threads = arm["threads"]
        timeout_s = int(arm.get("arm_timeout_sec", profile["watchdog_defaults"]["arm_timeout_sec"]))
        cd_sha = rec["arm_controlDict_sha256"][aid]
        arms_lines.append("{}\tarms/{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n".format(
            aid, aid, ranks, ppn, threads, timeout_s, nodes, input_mode, input_dir, cd_sha, seed_num
        ))
    with open(os.path.join(out_dir, "arms.tsv"), "w") as f:
        f.writelines(arms_lines)

    # Seal bundle.sha256 before writing manifest.json.
    records = _compute_bundle_hashes(out_dir)
    with open(os.path.join(out_dir, "bundle.sha256"), "w") as f:
        for rel, digest in records:
            f.write("{}  {}\n".format(digest, rel))

    wd_cfg = dict(profile["watchdog_defaults"])
    wd_cfg.update(exp.get("watchdog") or {})

    manifest = {
        "run_id": exp["run_id"],
        "site": profile["site"],
        "ssh_host": profile["ssh_host"],
        "profile": exp["profile"],
        "baseline": exp["baseline"],
        "binary_asset": exp["binary_asset"],
        "remote_prod_root": profile["remote_prod_root"],
        "remote_binary_root": bin_asset["remote_root"],
        "remote_run_dir": os.path.join(profile["remote_runs_root"], exp["run_id"]),
        "partition": exp["partition"],
        "nodes": exp["nodes"],
        "walltime_minutes": exp["walltime_minutes"],
        "requested_node_minutes": exp["nodes"] * exp["walltime_minutes"],
        "max_node_minutes": exp["max_node_minutes"],
        "watchdog": wd_cfg,
        "state": "prepared",
        "job_id": None,
        "receipt_sha256": gates.sha256_file(os.path.join(out_dir, "preflight_receipt.json")),
        "bundle_sha256_digest": gates.sha256_file(os.path.join(out_dir, "bundle.sha256")),
        "created_at_epoch": int(time.time()),
    }
    m_errs = gates.validate_manifest_schema(manifest)
    if m_errs:
        for e in m_errs:
            sys.stderr.write("BLOCKED: {}\n".format(e))
        return 1
    _write_json_atomic(os.path.join(out_dir, "manifest.json"), manifest)
    sys.stdout.write("BUNDLE SEALED: {} (files={}, receipt_sha={})\n".format(
        out_dir, len(records), manifest["receipt_sha256"][:12]
    ))
    return 0


def cmd_submit(args):
    bundle_dir = os.path.abspath(args.bundle_dir)
    try:
        lock = open(os.path.join(bundle_dir, "submit.lock"), "a")
    except OSError as exc:
        sys.stderr.write("SUBMIT BLOCKED: cannot open submit.lock: {}\n".format(exc))
        return 1
    with lock:
        try:
            fcntl.flock(lock.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError as exc:
            if exc.errno in (errno.EACCES, errno.EAGAIN):
                sys.stderr.write("SUBMIT BLOCKED: submit.lock is already held\n")
            else:
                sys.stderr.write("SUBMIT BLOCKED: cannot acquire submit.lock: {}\n".format(exc))
            return 1
        return _submit_locked(args, bundle_dir)


def _submit_locked(args, bundle_dir):
    ok, errs, manifest, receipt = verify_bundle_integrity(bundle_dir)
    if not ok:
        for e in errs:
            sys.stderr.write("SUBMIT BLOCKED: {}\n".format(e))
        return 1

    # Strict no-auto-resubmit / duplicate-submission lock.
    if manifest["state"] != "prepared":
        sys.stderr.write(
            "SUBMIT BLOCKED: manifest state is '{}' (job_id={}); refusing duplicate submit. "
            "Use a new run_id or inspect existing job.\n".format(
                manifest["state"], manifest.get("job_id")
            )
        )
        return 1

    part_cfg_cores = 256 if manifest["partition"] == "amd_9755-m83" else 192
    ntasks = manifest["nodes"] * part_cfg_cores
    hh = manifest["walltime_minutes"] // 60
    mm = manifest["walltime_minutes"] % 60
    time_str = "{:02d}:{:02d}:00".format(hh, mm)

    sbatch_cmd = [
        "sbatch", "--parsable",
        "-J", manifest["run_id"][:32],
        "-p", manifest["partition"],
        "-N", str(manifest["nodes"]),
        "-n", str(ntasks),
        "--exclusive",
        "-t", time_str,
        "-D", manifest["remote_run_dir"],
        "-o", "slurm-%j.out",
        "-e", "slurm-%j.err",
        "bjm8_launcher.sh", "solve",
        manifest["remote_prod_root"],
        manifest["remote_binary_root"],
        "arms.tsv",
    ]

    if args.dry_run:
        sys.stdout.write("DRY-RUN SUBMIT VERIFIED (0 compute hours spent)\n")
        sys.stdout.write("  run_id: {}\n".format(manifest["run_id"]))
        sys.stdout.write("  remote_run_dir: {}\n".format(manifest["remote_run_dir"]))
        sys.stdout.write("  budget: {}/{} node-min\n".format(
            manifest["requested_node_minutes"], manifest["max_node_minutes"]
        ))
        sys.stdout.write("  sbatch: {}\n".format(" ".join(sbatch_cmd)))
        return 0

    # Real submission requires explicit --confirm-real-submit flag so accidental calls cannot spend hours.
    if not args.confirm_real_submit:
        sys.stderr.write(
            "SUBMIT BLOCKED: pass --dry-run to verify, or --confirm-real-submit after explicit user approval.\n"
        )
        return 2

    remote = receipt.get("remote_probe")
    if not isinstance(remote, dict) or remote.get("probed") is not True:
        sys.stderr.write("SUBMIT BLOCKED: remote preflight was not performed; rebuild with bundle --remote.\n")
        return 1
    if remote.get("errors") != []:
        sys.stderr.write("SUBMIT BLOCKED: remote preflight must record an empty errors list.\n")
        return 1
    if remote.get("quota_ok") is not True:
        sys.stderr.write("SUBMIT BLOCKED: remote preflight quota_ok must be true; rebuild with bundle --remote.\n")
        return 1

    quota = remote.get("quota")
    free_gib = quota.get("free_gib") if isinstance(quota, dict) else None
    profile = gates.load_json(os.path.join(REPO_ROOT, RUNNER_REL, receipt["profile"] + ".json"))
    min_free = float(profile.get("min_free_quota_gib", 50.0))
    if type(free_gib) not in (int, float) or not min_free <= free_gib < math.inf:
        sys.stderr.write("SUBMIT BLOCKED: remote quota.free_gib must be finite and at least {} GiB.\n".format(
            min_free))
        return 1

    # Write submitting intent BEFORE calling SSH/sbatch (no-duplicate-submit contract).
    manifest_path = os.path.join(bundle_dir, "manifest.json")
    manifest["state"] = "submitting"
    manifest["submit_started_epoch"] = int(time.time())
    _write_json_atomic(manifest_path, manifest)

    host = manifest["ssh_host"]
    rdir = manifest["remote_run_dir"]
    mkdir_cmd = 'rdir={}; mkdir -p -- "$(dirname -- "$rdir")" && mkdir -- "$rdir"'.format(shlex.quote(rdir))
    mk = subprocess.run(["ssh", "-o", "BatchMode=yes", host, mkdir_cmd],
                        stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
    if mk.returncode != 0:
        manifest["state"] = "failed"
        manifest["error"] = "remote mkdir failed: " + mk.stderr.strip()
        _write_json_atomic(manifest_path, manifest)
        sys.stderr.write("SUBMIT FAILED: {}\n".format(manifest["error"]))
        return 1

    rs = subprocess.run(
        ["rsync", "-a", "--exclude=/submit.lock", bundle_dir.rstrip("/") + "/", "{}:{}/".format(host, rdir)],
        stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True,
    )
    if rs.returncode != 0:
        manifest["state"] = "failed"
        manifest["error"] = "rsync bundle failed: " + rs.stderr.strip()
        _write_json_atomic(manifest_path, manifest)
        sys.stderr.write("SUBMIT FAILED: {}\n".format(manifest["error"]))
        return 1

    sub_cmd = "cd {} && sha256sum --strict --quiet -c bundle.sha256 && {}".format(
        shlex.quote(rdir), " ".join(shlex.quote(arg) for arg in sbatch_cmd)
    )
    sb = subprocess.run(["ssh", "-o", "BatchMode=yes", host, sub_cmd],
                        stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
    if sb.returncode != 0:
        manifest["state"] = "submit_unknown"
        manifest["error"] = "sbatch ssh exited {}: {}".format(sb.returncode, sb.stderr.strip())
        _write_json_atomic(manifest_path, manifest)
        sys.stderr.write("SUBMIT UNKNOWN (DO NOT AUTO-RESUBMIT): {}\n".format(manifest["error"]))
        return 1

    job_id = sb.stdout.strip().splitlines()[-1].split(";")[0].strip()
    manifest["state"] = "submitted"
    manifest["job_id"] = job_id
    manifest["submitted_at_epoch"] = int(time.time())
    _write_json_atomic(manifest_path, manifest)
    sys.stdout.write("SUBMITTED: run_id={} job_id={}\n".format(manifest["run_id"], job_id))
    return 0


def cmd_status(args):
    manifest = gates.load_json(os.path.join(args.bundle_dir, "manifest.json"))
    jid = manifest.get("job_id")
    if not jid:
        sys.stdout.write("run_id={} state={} job_id=None\n".format(manifest["run_id"], manifest["state"]))
        return 0
    be = SlurmSSHBackend(manifest["ssh_host"], manifest["remote_run_dir"])
    st = be.query_state(jid)
    prog = be.query_progress_token(jid)
    sys.stdout.write("run_id={} job_id={} slurm_state={} latest_time={}\n".format(
        manifest["run_id"], jid, st, prog
    ))
    return 0


def cmd_watch(args):
    manifest = gates.load_json(os.path.join(args.bundle_dir, "manifest.json"))
    jid = manifest.get("job_id")
    if not jid:
        sys.stderr.write("No job_id in manifest.json\n")
        return 1
    wd = manifest["watchdog"]
    be = SlurmSSHBackend(manifest["ssh_host"], manifest["remote_run_dir"])
    res = run_watchdog(
        job_id=jid,
        backend=be,
        first_step_timeout_sec=int(wd["first_step_timeout_sec"]),
        stall_timeout_sec=int(wd["stall_timeout_sec"]),
        poll_interval_sec=int(wd["poll_interval_sec"]),
    )
    _write_json_atomic(os.path.join(args.bundle_dir, "watchdog_summary.json"), res)
    sys.stdout.write(json.dumps(res, indent=2, sort_keys=True) + "\n")
    return res["exit_code"]


COLLECT_RSYNC_ARGS = [
    "--prune-empty-dirs",
    "--exclude=constant/polyMesh/***",
    "--exclude=processor*/***",
    "--exclude=0/***",
    "--include=*/",
    "--include=slurm-*.out",
    "--include=slurm-*.err",
    "--include=hostfile.txt",
    "--include=solver.*",
    "--include=hydra.*",
    "--include=rank-0.stdout",
    "--include=rank-*.stderr",
    "--include=mem_*.tsv",
    "--include=mem_*.exit",
    "--include=arm_window.txt",
    "--include=monitor.*",
    "--include=run.*",
    "--include=verify.exit",
    "--include=environment.txt",
    "--include=system/controlDict",
    "--include=constant/dsmcProperties",
    "--include=*.sha256",
    "--include=*.json",
    "--exclude=*",
]


def _collect_evidence(bundle_dir, dest_dir=None, local_source_dir=None):
    """Pull lightweight run evidence only (excludes heavy polyMesh/processor/0 dirs)."""
    manifest = gates.load_json(os.path.join(bundle_dir, "manifest.json"))
    target = os.path.abspath(dest_dir or os.path.join(bundle_dir, "collected"))
    if not os.path.isdir(target):
        os.makedirs(target)

    if local_source_dir is not None:
        src = local_source_dir.rstrip("/") + "/"
    else:
        src = "{}:{}/".format(manifest["ssh_host"], manifest["remote_run_dir"].rstrip("/"))

    cmd = ["rsync", "-a"] + COLLECT_RSYNC_ARGS + [src, target.rstrip("/") + "/"]
    proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
    if proc.returncode != 0:
        return False, "rsync collect failed (rc={}): {}".format(proc.returncode, proc.stderr.strip()), None

    # Summarize arm exit statuses deterministically.
    arm_summary = {}
    arms_root = os.path.join(target, "arms")
    if os.path.isdir(arms_root):
        for aid in sorted(os.listdir(arms_root)):
            vpath = os.path.join(arms_root, aid, "verify.exit")
            epath = os.path.join(arms_root, aid, "solver.exit")
            if os.path.isfile(vpath) or os.path.isfile(epath):
                v_val = open(vpath).read().strip() if os.path.isfile(vpath) else "missing"
                e_val = open(epath).read().strip() if os.path.isfile(epath) else "missing"
                arm_summary[aid] = {"verify_exit": v_val, "solver_exit": e_val}

    summary = {
        "run_id": manifest["run_id"],
        "job_id": manifest.get("job_id"),
        "collected_dir": target,
        "collected_at_epoch": int(time.time()),
        "arms": arm_summary,
    }
    _write_json_atomic(os.path.join(bundle_dir, "collect_summary.json"), summary)
    return True, "ok", summary


def cmd_collect(args):
    bundle_dir = os.path.abspath(args.bundle_dir)
    ok, msg, summary = _collect_evidence(
        bundle_dir, dest_dir=args.dest, local_source_dir=args.local_source
    )
    if not ok:
        sys.stderr.write("COLLECT FAILED: {}\n".format(msg))
        return 1
    sys.stdout.write("COLLECTED: run_id={} dest={} arms={}\n".format(
        summary["run_id"], summary["collected_dir"], len(summary["arms"])
    ))
    return 0


def cmd_wait_and_collect(args):
    bundle_dir = os.path.abspath(args.bundle_dir)
    wd_rc = cmd_watch(args)
    ok, msg, summary = _collect_evidence(bundle_dir, dest_dir=args.dest)
    if not ok:
        sys.stderr.write("WAIT-AND-COLLECT FAILED AT COLLECT: {}\n".format(msg))
        return 1
    sys.stdout.write("WAIT-AND-COLLECT DONE: run_id={} wd_rc={} collected={}\n".format(
        summary["run_id"], wd_rc, summary["collected_dir"]
    ))
    return wd_rc


def cmd_cancel(args):
    manifest = gates.load_json(os.path.join(args.bundle_dir, "manifest.json"))
    jid = manifest.get("job_id")
    if not jid:
        sys.stderr.write("No job_id in manifest.json\n")
        return 1
    be = SlurmSSHBackend(manifest["ssh_host"], manifest["remote_run_dir"])
    ok, msg = be.cancel_job(jid, "manual cancel via doc/ops/runner/runner.py")
    if not ok:
        sys.stderr.write("scancel failed: {}\n".format(msg))
        return 1
    manifest["state"] = "cancelled"
    _write_json_atomic(os.path.join(args.bundle_dir, "manifest.json"), manifest)
    sys.stdout.write("CANCELLED: job_id={}\n".format(jid))
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description="Single controlled declarative experiment runner")
    sub = ap.add_subparsers(dest="cmd")

    p_chk = sub.add_parser("check", help="Run all pre-submission hard gates")
    p_chk.add_argument("experiment")
    p_chk.add_argument("--remote", action="store_true")
    p_chk.add_argument("--json", action="store_true")

    p_bnd = sub.add_parser("bundle", help="Build sealed immutable experiment bundle")
    p_bnd.add_argument("experiment")
    p_bnd.add_argument("--out", required=True)
    p_bnd.add_argument("--remote", action="store_true")

    p_sub = sub.add_parser("submit", help="Verify sealed bundle and submit once")
    p_sub.add_argument("bundle_dir")
    p_sub.add_argument("--dry-run", action="store_true")
    p_sub.add_argument("--confirm-real-submit", action="store_true")

    p_st = sub.add_parser("status", help="Query Slurm status for bundled run")
    p_st.add_argument("bundle_dir")

    p_wd = sub.add_parser("watch", help="Run independent progress watchdog")
    p_wd.add_argument("bundle_dir")

    p_independent = sub.add_parser("watchdog", help="Watch a Slurm job by host, directory and job ID")
    p_independent.add_argument("--ssh-host", required=True)
    p_independent.add_argument("--remote-dir", required=True)
    p_independent.add_argument("--job-id", required=True)
    p_independent.add_argument("--first-step-timeout", type=int, default=180)
    p_independent.add_argument("--stall-timeout", type=int, default=180)
    p_independent.add_argument("--poll-interval", type=int, default=15)
    p_independent.add_argument("--out", default=None)

    p_col = sub.add_parser("collect", help="Collect lightweight evidence (excludes mesh/fields)")
    p_col.add_argument("bundle_dir")
    p_col.add_argument("--dest", default=None)
    p_col.add_argument("--local-source", default=None, help=argparse.SUPPRESS)

    p_wc = sub.add_parser("wait-and-collect", help="Supervise job with watchdog then auto-collect")
    p_wc.add_argument("bundle_dir")
    p_wc.add_argument("--dest", default=None)

    p_cn = sub.add_parser("cancel", help="Cancel recorded Slurm job")
    p_cn.add_argument("bundle_dir")

    ns = ap.parse_args(argv)
    handlers = {
        "check": cmd_check,
        "bundle": cmd_bundle,
        "submit": cmd_submit,
        "status": cmd_status,
        "watch": cmd_watch,
        "watchdog": cmd_watchdog,
        "collect": cmd_collect,
        "wait-and-collect": cmd_wait_and_collect,
        "cancel": cmd_cancel,
    }
    if ns.cmd not in handlers:
        ap.print_help()
        return 2
    return handlers[ns.cmd](ns)


if __name__ == "__main__":
    sys.exit(main())
