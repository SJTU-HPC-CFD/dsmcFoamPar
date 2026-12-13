#!/usr/bin/env python3
"""Deterministic regression and negative-replay test suite for ops v1 hard gates.

Strictly Python 3.6.8+ compatible (stdlib only, zero compute hours).
Replays real low-level accidents from DLB / Paper-Data / One-Sided / Mapping sessions
to prove each hard gate deterministically blocks bad submissions and auto-cancels hangs.
"""
import copy
import fcntl
import io
import json
import os
import shutil
import subprocess
import sys
import tempfile
from contextlib import redirect_stderr
from unittest import mock

RUNNER_DIR = os.path.dirname(os.path.abspath(__file__))
if RUNNER_DIR not in sys.path:
    sys.path.insert(0, RUNNER_DIR)

import gates  # noqa: E402
import runner  # noqa: E402

REPO_ROOT = gates.REPO_ROOT
RUNNER_REL = gates.RUNNER_REL
SAMPLE_EXPERIMENT = os.path.join(
    REPO_ROOT, "doc", "ops", "experiments", "sample-p4close-v114.json"
)

MMLSQUOTA_REAL = """mmlsquota:user:HEADER:version:reserved:reserved:filesystemName:quotaType:id:name:blockUsage:blockQuota:blockLimit:blockInDoubt:blockGrace:filesUsage:filesQuota:filesLimit:filesInDoubt:filesGrace:remarks:fid:filesetname:
mmlsquota:user:0:1:::publicfs01:USR:8002521:m8s000774:926044352:2619342848:2671771648:81920:none:3167014:0:0:20:none:publicfs01.para.bscc:0::
"""

OLD_TEMPLATE_CONTROLDICT = """FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    location    "system";
    object      controlDict;
}
application     dsmcFoam+;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         0.0025;
deltaT          5e-6;
writeControl    timeStep;
writeInterval   10000;
useOpenMP       true;
openmpThreads   64;
replicatedMesh  true;
replicatedMeshAutoDLB true;
profileSummary  true;
profileDetail   false;
fastRng         true;
"""


def _write_json(path, obj):
    with open(path, "w") as f:
        json.dump(obj, f, indent=2)


def _bundle_with_mock_remote(bundle_dir):
    probe_output = '{"version": [3, 6, 8]}\nbjm8-test\nENV_OK\n' + MMLSQUOTA_REAL
    local_run = subprocess.run

    def fake_probe_run(argv, **kwargs):
        if argv[:2] == ["bash", "-n"]:
            return local_run(argv, **kwargs)
        assert argv[0] == "ssh", argv
        stdout = probe_output if "mmlsquota" in argv[-1] else ""
        return subprocess.CompletedProcess(argv, 0, stdout=stdout, stderr="")

    with mock.patch.object(gates.subprocess, "run", side_effect=fake_probe_run):
        assert runner.main(["bundle", SAMPLE_EXPERIMENT, "--out", bundle_dir, "--remote"]) == 0


def test_01_positive_full_lifecycle_dry_run():
    """Positive: valid declarative JSON passes check -> bundle -> dry-run submit."""
    sample = SAMPLE_EXPERIMENT
    tmp = tempfile.mkdtemp(prefix="ops-gate-pos-")
    try:
        bdir = os.path.join(tmp, "bundle")
        assert runner.main(["check", sample]) == 0
        assert runner.main(["bundle", sample, "--out", bdir]) == 0
        assert runner.main(["submit", bdir, "--dry-run"]) == 0
        # Also verify real submit without --confirm-real-submit is blocked (rc=2).
        assert runner.main(["submit", bdir]) == 2
    finally:
        shutil.rmtree(tmp)


def test_02_block_py36_incompatible_apis():
    """Accident #1 replay: time.time_ns() / subprocess text=True / annotations blocked."""
    bad_src = (
        "from __future__ import annotations\n"
        "import subprocess, time\n"
        "t = time.time_ns()\n"
        "subprocess.run(['echo', 'hi'], text=True, capture_output=True)\n"
    )
    errs = gates.check_py36_compat_source(bad_src, filename="bad_script.py")
    assert any("time_ns" in e for e in errs), errs
    assert any("text" in e for e in errs), errs
    assert any("capture_output" in e for e in errs), errs
    assert any("annotations" in e for e in errs), errs

    # All three runner Python files themselves must pass clean.
    for fn in ("gates.py", "runner.py", "test_gates.py"):
        with open(os.path.join(RUNNER_DIR, fn), "r") as f:
            own_errs = gates.check_py36_compat_source(f.read(), filename=fn)
        assert not own_errs, "{} failed Py3.6 gate: {}".format(fn, own_errs)


def test_03_block_tampered_launcher_and_taskset():
    """Accident #2 replay: swapping I_MPI_PIN_DOMAIN to I_MPI_PIN=off + taskset blocked."""
    tmp = tempfile.mkdtemp(prefix="ops-gate-launcher-")
    try:
        # Clone the runner into tmp and tamper launcher with taskset.
        shutil.copytree(RUNNER_DIR, os.path.join(tmp, RUNNER_REL))
        lpath = os.path.join(tmp, RUNNER_REL, "bjm8_launcher.sh")
        with open(lpath, "r") as f:
            txt = f.read()
        tampered = txt.replace("I_MPI_PIN=on", "I_MPI_PIN=off") + "\nexec taskset -c 0-7 dsmcFoam+\n"
        with open(lpath, "w") as f:
            f.write(tampered)

        sample = SAMPLE_EXPERIMENT
        ok, errs, _ = gates.validate_experiment(sample, repo_root=tmp)
        assert not ok
        assert any("SHA-256 mismatch" in e for e in errs), errs
        assert any("I_MPI_PIN=off" in e for e in errs), errs
        assert any("taskset" in e for e in errs), errs
    finally:
        shutil.rmtree(tmp)


def test_04_block_stale_template_missing_40_keys():
    """Accident #3 replay: old template controlDict missing ~40 V-1.14 keys blocked pre-submit."""
    with open(os.path.join(RUNNER_DIR, "baselines", "v114-500w-controlDict"), "r") as f:
        base_txt = f.read()
    stale_txt = OLD_TEMPLATE_CONTROLDICT
    errs = gates.check_config_semantic_diff(base_txt, stale_txt, {})
    assert errs, "Expected stale template to fail semantic diff"
    assert any("Missing" in e and "frozen baseline keys" in e for e in errs), errs


def test_05_block_unintended_final_step_write_and_retired_keys():
    """Accident #4 replay: writeInterval <= steps when write_disabled=true, retired keys, thread mismatch."""
    with open(os.path.join(RUNNER_DIR, "baselines", "v114-500w-controlDict"), "r") as f:
        base_txt = f.read()

    # Case A: write_disabled=true but writeInterval=500 <= steps=500.
    ov = {"endTime": "0.0025", "writeControl": "timeStep", "writeInterval": "500"}
    cand = gates.apply_overrides(base_txt, ov)
    errs = gates.check_config_semantic_diff(
        base_txt, cand, ov, expected_threads=64, expect_write_disabled=True, expected_steps=500
    )
    assert any("Write expected disabled" in e for e in errs), errs

    # Case B: retired key collisionFastRng rejected at apply_overrides AND diff.
    try:
        gates.apply_overrides(base_txt, {"collisionFastRng": "true"})
        raise AssertionError("Retired key should have raised ValueError")
    except ValueError as exc:
        assert "Retired key" in str(exc)

    # Case C: unwhitelisted drift on a baseline key blocked.
    drifted = base_txt.replace("replicatedMeshDLBCellWeight 10;", "replicatedMeshDLBCellWeight 99;")
    d_errs = gates.check_config_semantic_diff(base_txt, drifted, {})
    assert any("Unapproved drift" in e for e in d_errs), d_errs


def test_06_mmlsquota_real_and_broken_headers():
    """Accident #5 replay: real bjm8 mmlsquota -Y parses cleanly; broken header/manifest blocked."""
    raw = MMLSQUOTA_REAL
    q = gates.parse_mmlsquota_y(raw, expected_fs="publicfs01", expected_user="m8s000774")
    assert q["user"] == "m8s000774"
    assert q["free_gib"] > 1600.0, q

    # Broken header renaming 'name' -> 'username' must fail loudly rather than mis-parse.
    bad_raw = raw.replace(":name:", ":username:")
    try:
        gates.parse_mmlsquota_y(bad_raw)
        raise AssertionError("Broken mmlsquota header should have raised ValueError")
    except ValueError as exc:
        assert "missing required columns" in str(exc)

    # Incomplete manifest schema must fail.
    m_errs = gates.validate_manifest_schema({"run_id": "x", "state": "invalid"})
    assert len(m_errs) >= 3, m_errs


def test_07_block_historical_asset_and_custom_shell_smuggling():
    """Accidents #8 & #10 replay: historical assets and custom shell/env/pinning fields blocked."""
    sample = gates.load_json(SAMPLE_EXPERIMENT)
    tmp = tempfile.mkdtemp(prefix="ops-gate-schema-")
    try:
        # Case A: trying to use historical driver family as binary_asset.
        e1 = copy.deepcopy(sample)
        e1["binary_asset"] = "bjm8-legacy-p4close-scripts"
        p1 = os.path.join(tmp, "e1.json")
        _write_json(p1, e1)
        ok, errs, _ = gates.validate_experiment(p1, repo_root=REPO_ROOT)
        assert not ok and any("historical" in e for e in errs), errs

        # Case B: smuggling custom shell or pinning override into experiment JSON.
        e2 = copy.deepcopy(sample)
        e2["custom_shell_hook"] = "export I_MPI_PIN=off"
        p2 = os.path.join(tmp, "e2.json")
        _write_json(p2, e2)
        ok, errs, _ = gates.validate_experiment(p2, repo_root=REPO_ROOT)
        assert not ok and any("forbidden top-level" in e for e in errs), errs

        # Case C: budget overrun blocked cleanly (exact integer check).
        e3 = copy.deepcopy(sample)
        e3["walltime_minutes"] = 71  # 2 * 71 = 142 > 140
        p3 = os.path.join(tmp, "e3.json")
        _write_json(p3, e3)
        ok, errs, _ = gates.validate_experiment(p3, repo_root=REPO_ROOT)
        assert not ok and any("Budget exceeded" in e for e in errs), errs
    finally:
        shutil.rmtree(tmp)


def test_08_block_post_preflight_bundle_tampering_and_resubmit():
    """Immutable bundle gate: 1-byte edit after bundle or duplicate submit is blocked."""
    sample = SAMPLE_EXPERIMENT
    tmp = tempfile.mkdtemp(prefix="ops-gate-tamper-")
    try:
        bdir = os.path.join(tmp, "bundle")
        assert runner.main(["bundle", sample, "--out", bdir]) == 0

        # Tamper 1 byte in a generated arm controlDict after sealing.
        cd = os.path.join(bdir, "arms", "64x8-IFB", "system", "controlDict")
        with open(cd, "a") as f:
            f.write("\n// tiny edit\n")
        assert runner.main(["submit", bdir, "--dry-run"]) == 1

        # Fresh bundle: simulate already-submitted manifest -> duplicate submit refused.
        bdir2 = os.path.join(tmp, "bundle2")
        assert runner.main(["bundle", sample, "--out", bdir2]) == 0
        mpath = os.path.join(bdir2, "manifest.json")
        m = gates.load_json(mpath)
        m["state"] = "submit_unknown"
        _write_json(mpath, m)
        assert runner.main(["submit", bdir2, "--dry-run"]) == 1
    finally:
        shutil.rmtree(tmp)


class _FakeClock(object):
    def __init__(self):
        self.t = 1000.0

    def now(self):
        return self.t

    def sleep(self, sec):
        self.t += float(sec)


class _FakeSlurm(object):
    def __init__(self, script_fn):
        self.script_fn = script_fn
        self.calls = 0
        self.cancelled = []

    def query_state(self, job_id):
        self.calls += 1
        return self.script_fn(self.calls)[0]

    def query_progress_token(self, job_id):
        return self.script_fn(self.calls)[1]

    def cancel_job(self, job_id, reason):
        self.cancelled.append((job_id, reason))
        return True, "scancel ok"


def test_09_watchdog_pending_first_step_stall_and_normal():
    """Accidents #2 & #6 replay: PENDING ignored; hang at startup or step 1 auto-cancelled."""
    # Case A: 20 polls of PENDING (300s) then RUNNING with immediate progress -> COMPLETED (no cancel).
    clk_a = _FakeClock()

    def seq_a(n):
        if n <= 20:
            return ("PENDING", None)
        if n <= 23:
            return ("RUNNING", "5e-06" if n == 21 else "1e-05")
        return ("COMPLETED", "1e-05")

    be_a = _FakeSlurm(seq_a)
    res_a = runner.run_watchdog(
        "6500001", be_a, first_step_timeout_sec=180, stall_timeout_sec=180,
        poll_interval_sec=15, clock_fn=clk_a.now, sleep_fn=clk_a.sleep
    )
    assert res_a["outcome"] == "TERMINAL" and not res_a["cancelled_by_watchdog"], res_a
    assert not be_a.cancelled

    # Case B: RUNNING immediately deadlocks at startup (no Time line) -> auto-cancelled at 180s.
    clk_b = _FakeClock()
    be_b = _FakeSlurm(lambda n: ("RUNNING", None))
    res_b = runner.run_watchdog(
        "6523193", be_b, first_step_timeout_sec=180, stall_timeout_sec=180,
        poll_interval_sec=15, clock_fn=clk_b.now, sleep_fn=clk_b.sleep
    )
    assert res_b["outcome"] == "CANCELLED_FIRST_STEP_TIMEOUT", res_b
    assert res_b["cancelled_by_watchdog"] is True
    assert len(be_b.cancelled) == 1 and be_b.cancelled[0][0] == "6523193"

    # Case C: Reaches step 1 (Time = 5e-06) then hangs like mlx5 -> auto-cancelled after 180s stall.
    clk_c = _FakeClock()
    be_c = _FakeSlurm(lambda n: ("RUNNING", "5e-06"))
    res_c = runner.run_watchdog(
        "6510693", be_c, first_step_timeout_sec=180, stall_timeout_sec=180,
        poll_interval_sec=15, clock_fn=clk_c.now, sleep_fn=clk_c.sleep
    )
    assert res_c["outcome"] == "CANCELLED_STALL_TIMEOUT", res_c
    assert res_c["cancelled_by_watchdog"] is True
    assert res_c["last_progress_token"] == "5e-06"
    assert len(be_c.cancelled) == 1


def test_10_launcher_template_staging_preserves_sealed_controlDict():
    """Template staging copies mesh/aux files & updates seedNumber WITHOUT touching sealed controlDict."""
    sample = SAMPLE_EXPERIMENT
    tmp = tempfile.mkdtemp(prefix="ops-gate-stage-")
    try:
        bdir = os.path.join(tmp, "bundle")
        assert runner.main(["bundle", sample, "--out", bdir]) == 0

        # Build a mock read-only remote template containing a STALE old controlDict!
        tdir = os.path.join(tmp, "remote_template")
        os.makedirs(os.path.join(tdir, "constant", "polyMesh"))
        os.makedirs(os.path.join(tdir, "system"))
        with open(os.path.join(tdir, "constant", "polyMesh", "owner"), "w") as f:
            f.write("mesh-owner-bytes\n")
        with open(os.path.join(tdir, "constant", "dsmcProperties"), "w") as f:
            f.write("seedNumber 999;\notherProp 1;\n")
        with open(os.path.join(tdir, "system", "fvSchemes"), "w") as f:
            f.write("ddtSchemes { default Euler; }\n")
        with open(os.path.join(tdir, "system", "controlDict"), "w") as f:
            f.write(OLD_TEMPLATE_CONTROLDICT)
        orig_tpl_props_sha = gates.sha256_file(os.path.join(tdir, "constant", "dsmcProperties"))

        arm_dir = os.path.join(bdir, "arms", "64x8-IFB")
        rec = gates.load_json(os.path.join(bdir, "preflight_receipt.json"))
        want_cd_sha = rec["arm_controlDict_sha256"]["64x8-IFB"]
        launcher = os.path.join(bdir, "bjm8_launcher.sh")

        p = subprocess.run(
            ["bash", launcher, "stage-arm", arm_dir, "copy", tdir, want_cd_sha, "412153"],
            stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True,
        )
        assert p.returncode == 0, p.stderr
        assert os.path.isfile(os.path.join(arm_dir, "constant", "polyMesh", "owner"))
        assert os.path.isfile(os.path.join(arm_dir, "system", "fvSchemes"))
        # Sealed V-1.14 controlDict MUST NOT be overwritten by stale template controlDict.
        assert gates.sha256_file(os.path.join(arm_dir, "system", "controlDict")) == want_cd_sha
        # seedNumber injected in arm copy, read-only template untouched.
        with open(os.path.join(arm_dir, "constant", "dsmcProperties"), "r") as f:
            assert "seedNumber 412153;" in f.read()
        assert gates.sha256_file(os.path.join(tdir, "constant", "dsmcProperties")) == orig_tpl_props_sha

        # Use a fresh arm so the independent SHA check is reached.
        fresh_arm = os.path.join(bdir, "arms", "16x32-IFB")
        p_bad = subprocess.run(
            ["bash", launcher, "stage-arm", fresh_arm, "copy", tdir, "0" * 64, "412153"],
            stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True,
        )
        assert p_bad.returncode != 0 and "SHA mismatch" in p_bad.stderr, p_bad.stderr

        # Unimplemented 'reference' mode must fail explicitly in launcher too.
        p_ref = subprocess.run(
            ["bash", launcher, "stage-arm", arm_dir, "reference", tdir, want_cd_sha, "412153"],
            stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True,
        )
        assert p_ref.returncode == 2 and "reference" in p_ref.stderr, p_ref.stderr
    finally:
        shutil.rmtree(tmp)


def test_11_collect_whitelist_pulls_logs_and_excludes_heavy_mesh():
    """Collect pulls lightweight evidence & excludes heavy constant/polyMesh, processor*, 0/."""
    sample = SAMPLE_EXPERIMENT
    tmp = tempfile.mkdtemp(prefix="ops-gate-collect-")
    try:
        bdir = os.path.join(tmp, "bundle")
        assert runner.main(["bundle", sample, "--out", bdir]) == 0

        # Simulate remote run dir with heavy mesh/processor dirs + lightweight evidence files.
        rdir = os.path.join(tmp, "fake_remote")
        arm_r = os.path.join(rdir, "arms", "64x8-IFB")
        os.makedirs(os.path.join(arm_r, "constant", "polyMesh"))
        os.makedirs(os.path.join(arm_r, "processor0", "0"))
        os.makedirs(os.path.join(arm_r, "0"))
        os.makedirs(os.path.join(arm_r, "system"))
        with open(os.path.join(arm_r, "constant", "polyMesh", "owner"), "w") as f:
            f.write("HUGE_MESH_DATA")
        with open(os.path.join(arm_r, "processor0", "0", "U"), "w") as f:
            f.write("HUGE_RESTART_FIELD")
        with open(os.path.join(arm_r, "0", "T"), "w") as f:
            f.write("HUGE_INIT_FIELD")
        with open(os.path.join(arm_r, "solver.stdout"), "w") as f:
            f.write("Time = 0.0025\nEnd\n")
        with open(os.path.join(arm_r, "mem_m3cq0106.tsv"), "w") as f:
            f.write("epoch_s\thost\tsample\tpath\tbytes\tjob\n1.0\tm3cq0106\tsrun-start\t/x\t12345\t6531935\n")
        with open(os.path.join(arm_r, "verify.exit"), "w") as f:
            f.write("0\n")
        with open(os.path.join(arm_r, "solver.exit"), "w") as f:
            f.write("0\n")
        with open(os.path.join(arm_r, "system", "controlDict"), "w") as f:
            f.write("application dsmcFoam+;\n")

        assert runner.main(["collect", bdir, "--local-source", rdir]) == 0
        c_arm = os.path.join(bdir, "collected", "arms", "64x8-IFB")
        assert os.path.isfile(os.path.join(c_arm, "solver.stdout"))
        assert os.path.isfile(os.path.join(c_arm, "mem_m3cq0106.tsv"))
        assert os.path.isfile(os.path.join(c_arm, "verify.exit"))
        assert os.path.isfile(os.path.join(c_arm, "system", "controlDict"))
        assert not os.path.exists(os.path.join(c_arm, "constant", "polyMesh"))
        assert not os.path.exists(os.path.join(c_arm, "processor0"))
        assert not os.path.exists(os.path.join(c_arm, "0"))
        csum = gates.load_json(os.path.join(bdir, "collect_summary.json"))
        assert csum["arms"]["64x8-IFB"]["verify_exit"] == "0", csum
    finally:
        shutil.rmtree(tmp)


def test_12_block_invalid_or_unimplemented_input_source():
    """input_source gate rejects invalid mode, relative remote_dir, and unimplemented 'reference'."""
    profile = gates.load_json(os.path.join(RUNNER_DIR, "bjm8-dlb-v1.json"))

    e_ref = gates.validate_input_source(
        {"input_source": {"mode": "reference", "remote_dir": "/publicfs01/m512"}}, profile
    )
    assert any("not yet implemented" in e for e in e_ref), e_ref

    e_bad_mode = gates.validate_input_source(
        {"input_source": {"mode": "symlink_magic", "remote_dir": "/publicfs01/x"}}, profile
    )
    assert any("Invalid input_source.mode" in e for e in e_bad_mode), e_bad_mode

    e_rel = gates.validate_input_source(
        {"input_source": {"mode": "copy", "remote_dir": "relative/path"}}, profile
    )
    assert any("absolute path" in e for e in e_rel), e_rel



def test_13_block_manifest_and_resealed_bundle_tampering():
    with tempfile.TemporaryDirectory(prefix="ops-gate-seal-") as tmp:
        bdir = os.path.join(tmp, "bundle")
        assert runner.main(["bundle", SAMPLE_EXPERIMENT, "--out", bdir]) == 0
        mpath = os.path.join(bdir, "manifest.json")
        manifest = gates.load_json(mpath)
        for field, value in (
            ("run_id", "other-run"), ("profile", "other-profile"), ("baseline", "other-baseline"),
            ("binary_asset", "other-binary"), ("partition", "other-partition"), ("nodes", 2.0),
            ("walltime_minutes", 999), ("requested_node_minutes", 999), ("max_node_minutes", 999),
        ):
            _write_json(mpath, dict(manifest, **{field: value}))
            ok, errs, _, _ = runner.verify_bundle_integrity(bdir)
            assert not ok and any("manifest." + field in e for e in errs), errs
        _write_json(mpath, manifest)

        sha_path = os.path.join(bdir, "bundle.sha256")

        def recompute_bundle_table():
            with open(sha_path, "w") as f:
                for rel, digest in runner._compute_bundle_hashes(bdir):
                    f.write("{}  {}\n".format(digest, rel))

        cd_path = os.path.join(bdir, "arms", "64x8-IFB", "system", "controlDict")
        with open(cd_path, "a") as f:
            f.write("\n// modified after preflight\n")
        recompute_bundle_table()
        ok, errs, _, _ = runner.verify_bundle_integrity(bdir)
        assert not ok and any("bundle_sha256_digest" in e for e in errs), errs
        assert not any("Bundle file modified" in e for e in errs), errs

        # Even a matching checksum table and its digest must leave the experiment bound to the receipt.
        with open(os.path.join(bdir, "experiment.json"), "a") as f:
            f.write("\n")
        recompute_bundle_table()
        manifest["bundle_sha256_digest"] = gates.sha256_file(sha_path)
        _write_json(mpath, manifest)
        ok, errs, _, _ = runner.verify_bundle_integrity(bdir)
        assert not ok and any("experiment.json SHA" in e for e in errs), errs


def test_14_block_concurrent_submit_and_existing_remote_directory():
    with tempfile.TemporaryDirectory(prefix="ops-gate-submit-lock-") as tmp:
        bdir = os.path.join(tmp, "bundle")
        _bundle_with_mock_remote(bdir)
        mpath = os.path.join(bdir, "manifest.json")
        manifest = gates.load_json(mpath)
        lock_path = os.path.join(bdir, "submit.lock")
        with open(lock_path, "a") as lock:
            fcntl.flock(lock.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
            proc = subprocess.run(
                [sys.executable, os.path.join(RUNNER_DIR, "runner.py"), "submit", bdir, "--dry-run"],
                stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True, timeout=5,
            )
            assert proc.returncode == 1 and "submit.lock is already held" in proc.stderr, proc.stderr
            assert gates.load_json(mpath) == manifest
        assert runner.main(["submit", bdir, "--dry-run"]) == 0

        # Route the directory command to a local fixture and prevent any actual SSH or rsync.
        rdir = os.path.join(tmp, "fake remote", manifest["run_id"])
        os.makedirs(rdir)
        with open(os.path.join(rdir, "existing.log"), "w") as f:
            f.write("preserve the previous run\n")
        manifest["remote_run_dir"] = rdir
        _write_json(mpath, manifest)
        local_run = subprocess.run
        calls = []

        def fake_remote_run(argv, **kwargs):
            assert not calls and argv[0] == "ssh" and "mkdir" in argv[-1], argv
            calls.append(argv)
            assert gates.load_json(mpath)["state"] == "submitting"
            with open(lock_path, "a") as other_lock:
                try:
                    fcntl.flock(other_lock.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
                except BlockingIOError:
                    pass
                else:
                    raise AssertionError("submit.lock released before remote directory reservation")
            return local_run(["bash", "-c", argv[-1]], **kwargs)

        with mock.patch.object(runner.subprocess, "run", side_effect=fake_remote_run):
            assert runner.main(["submit", bdir, "--confirm-real-submit"]) == 1
        assert len(calls) == 1
        assert os.listdir(rdir) == ["existing.log"]
        failed = gates.load_json(mpath)
        assert failed["state"] == "failed" and "remote mkdir failed" in failed["error"], failed


def test_15_launcher_spool_worker_and_fresh_arm_staging():
    launcher = os.path.join(RUNNER_DIR, "bjm8_launcher.sh")
    with open(launcher, "r") as f:
        source = f.read()
    assert 'WORKER="$PWD/bjm8_launcher.sh"' in source
    assert 'bash "$WORKER" sample' in source and 'bash "$WORKER" rank' in source

    with tempfile.TemporaryDirectory(prefix="ops-gate-stage-reuse-") as tmp:
        template = os.path.join(tmp, "input")
        os.makedirs(os.path.join(template, "constant", "polyMesh"))
        os.makedirs(os.path.join(template, "system"))
        with open(os.path.join(template, "constant", "polyMesh", "owner"), "w") as f:
            f.write("mesh-owner\n")
        for dirname in ("constant", "0"):
            arm = os.path.join(tmp, "arm-existing-" + dirname)
            os.makedirs(os.path.join(arm, dirname))
            os.makedirs(os.path.join(arm, "system"))
            control = os.path.join(arm, "system", "controlDict")
            with open(control, "w") as f:
                f.write(OLD_TEMPLATE_CONTROLDICT)
            sha = gates.sha256_file(control)
            proc = subprocess.run(
                ["bash", launcher, "stage-arm", arm, "copy", template, sha],
                stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True,
            )
            assert proc.returncode != 0 and "refusing to reuse existing arm input" in proc.stderr, proc.stderr
            assert os.listdir(os.path.join(arm, dirname)) == []
            assert gates.sha256_file(control) == sha


def test_16_watchdog_tracks_active_arm_and_fails_unsuccessful_terminal_states():
    with tempfile.TemporaryDirectory(prefix="ops-gate-multi-arm-") as tmp:
        rdir = os.path.join(tmp, "fake remote")
        for arm in ("arm1", "arm2"):
            os.makedirs(os.path.join(rdir, "arms", arm))

        def write_remote(rel, contents):
            with open(os.path.join(rdir, rel), "w") as f:
                f.write(contents)

        backend = runner.SlurmSSHBackend("unused", rdir)
        backend._ssh = lambda cmd: subprocess.run(
            ["sh", "-c", cmd], stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True,
        )
        write_remote("arms/arm1/solver.stdout", "Time = 0.001\nTime = 0.0025\n")
        assert backend.query_progress_token("123") is None

        def next_state(n):
            if n == 1:
                write_remote("current_arm.txt", "arm1\tarms/arm1\n")
            elif n == 2:
                write_remote("current_arm.txt", "arm2\tarms/arm2\n")
            elif n == 3:
                write_remote("arms/arm2/rank-0.stdout", "Time = 5e-06\n")
            elif n == 4:
                write_remote("arms/arm2/rank-0.stdout", "Time = 5e-06\nTime = 1e-05\n")
                write_remote("arms/arm2/solver.stdout", "Time = 7e-06\n")
            return ("RUNNING" if n < 5 else "COMPLETED", None)

        fake = _FakeSlurm(next_state)
        fake.query_progress_token = backend.query_progress_token
        clock = _FakeClock()
        res = runner.run_watchdog(
            "123", fake, first_step_timeout_sec=3, stall_timeout_sec=3,
            poll_interval_sec=3, clock_fn=clock.now, sleep_fn=clock.sleep,
        )
        assert [item["progress"] for item in res["history_tail"]] == [
            "arm1:0.0025", "arm2:", "arm2:5e-06", "arm2:1e-05",
        ], res
        assert res["final_state"] == "COMPLETED" and res["exit_code"] == 0 and not fake.cancelled, res

        clock = _FakeClock()
        idle = _FakeSlurm(lambda n: ("RUNNING", "arm1:"))
        res = runner.run_watchdog(
            "123", idle, first_step_timeout_sec=3, stall_timeout_sec=3,
            poll_interval_sec=3, clock_fn=clock.now, sleep_fn=clock.sleep,
        )
        assert res["outcome"] == "CANCELLED_FIRST_STEP_TIMEOUT" and res["exit_code"] != 0, res

        clock = _FakeClock()
        restarted = _FakeSlurm(lambda n: [
            ("RUNNING", "arm1:"), ("RUNNING", "arm2:"), ("RUNNING", "arm2:5e-06"), ("COMPLETED", None),
        ][n - 1])
        res = runner.run_watchdog(
            "123", restarted, first_step_timeout_sec=3, stall_timeout_sec=3,
            poll_interval_sec=3, clock_fn=clock.now, sleep_fn=clock.sleep,
        )
        assert res["final_state"] == "COMPLETED" and not restarted.cancelled, res

        bdir = os.path.join(tmp, "bundle")
        assert runner.main(["bundle", SAMPLE_EXPERIMENT, "--out", bdir]) == 0
        mpath = os.path.join(bdir, "manifest.json")
        manifest = gates.load_json(mpath)
        _write_json(mpath, dict(manifest, job_id="123", state="submitted"))
        summary = {"run_id": manifest["run_id"], "collected_dir": "unused"}
        for state in ("COMPLETED", "FAILED", "TIMEOUT", "OUT_OF_MEMORY", "NODE_FAIL", "CANCELLED"):
            terminal = _FakeSlurm(lambda n: (state, None))
            with mock.patch.object(runner, "SlurmSSHBackend", return_value=terminal), \
                    mock.patch.object(runner, "_collect_evidence", return_value=(True, "ok", summary)):
                expected_rc = 0 if state == "COMPLETED" else 1
                assert runner.main(["watch", bdir]) == expected_rc, state
                assert runner.main(["wait-and-collect", bdir]) == expected_rc, state
                assert runner.main([
                    "watchdog", "--ssh-host", "unused", "--remote-dir", rdir, "--job-id", "123",
                ]) == expected_rc, state
            assert not terminal.cancelled


def test_17_block_baseline_semantic_drift_and_missing_or_tampered_products():
    with open(os.path.join(RUNNER_DIR, "baselines", "v114-500w-controlDict"), "r") as f:
        base = f.read()
    for candidate, expected_error in (
        (base.replace("deltaT 5e-6;", "deltaT 5.0000005e-6;"), "baseline key 'deltaT'"),
        (base + "\nevilBlock { x 1; }\n", "extra nested block: 'evilBlock'"),
        (base.replace("functions\n{\n}", "functions { changed { x 1; } }"), "nested block: 'functions'"),
    ):
        errs = gates.check_config_semantic_diff(base, candidate, {})
        assert any(expected_error in e for e in errs), errs
    formatted = base.replace('location    "system";', 'location /* example { */ "system" ;')
    formatted = formatted.replace("deltaT 5e-6;", "deltaT 0.000005;")
    assert not gates.check_config_semantic_diff(base, formatted, {})

    with tempfile.TemporaryDirectory(prefix="ops-gate-products-") as tmp:
        shutil.copytree(RUNNER_DIR, os.path.join(tmp, RUNNER_REL))
        profile = gates.load_json(os.path.join(tmp, RUNNER_REL, "bjm8-dlb-v1.json"))
        exp = gates.load_json(SAMPLE_EXPERIMENT)
        products_rel = profile["baselines"][exp["baseline"]]["products_sha256_path"]
        products = os.path.join(tmp, products_rel)
        with open(products, "a") as f:
            f.write("# tampered\n")
        ok, errs, _ = gates.validate_experiment(SAMPLE_EXPERIMENT, repo_root=tmp)
        assert not ok and any("Frozen product SHA-256 manifest mismatch" in e for e in errs), errs

        os.remove(products)
        with mock.patch.object(gates, "run_remote_readonly_probe") as probe:
            ok, errs, _ = gates.validate_experiment(SAMPLE_EXPERIMENT, repo_root=tmp, remote_probe=True)
            assert not ok and any("Missing frozen product SHA-256 manifest" in e for e in errs), errs
            probe.assert_not_called()

        binary = {"products_sha256_path": products_rel, "remote_root": "/unused"}
        with mock.patch.object(gates.subprocess, "run") as proc:
            errs, _ = gates.run_remote_readonly_probe(profile, binary, tmp)
            assert any("Missing product SHA-256 manifest" in e for e in errs), errs
            proc.assert_not_called()


def test_18_block_deleted_or_tampered_products_manifest_even_when_resealed():
    """Astra P0-1 replay: deleting/tampering products.sha256 and resealing bundle.sha256 + manifest is blocked."""
    with tempfile.TemporaryDirectory(prefix="ops-gate-products-reseal-") as tmp:
        bdir = os.path.join(tmp, "bundle")
        assert runner.main(["bundle", SAMPLE_EXPERIMENT, "--out", bdir]) == 0

        # Case A: delete products.sha256 and recompute BOTH bundle.sha256 and manifest.bundle_sha256_digest.
        os.remove(os.path.join(bdir, "products.sha256"))
        records = runner._compute_bundle_hashes(bdir)
        sha_path = os.path.join(bdir, "bundle.sha256")
        with open(sha_path, "w") as f:
            for rel, dig in records:
                f.write("{}  {}\n".format(dig, rel))
        mpath = os.path.join(bdir, "manifest.json")
        m = gates.load_json(mpath)
        m["bundle_sha256_digest"] = gates.sha256_file(sha_path)
        _write_json(mpath, m)
        ok, errs, _, _ = runner.verify_bundle_integrity(bdir, repo_root=REPO_ROOT)
        assert not ok and any("products.sha256 missing" in e for e in errs), errs

        # Case B: tamper products.sha256 and reseal bundle.sha256 + manifest.bundle_sha256_digest.
        with open(os.path.join(bdir, "products.sha256"), "w") as f:
            f.write("0" * 64 + "  platforms/linux64IccDPInt32Opt/bin/dsmcFoam+\n")
        records2 = runner._compute_bundle_hashes(bdir)
        with open(sha_path, "w") as f:
            for rel, dig in records2:
                f.write("{}  {}\n".format(dig, rel))
        m["bundle_sha256_digest"] = gates.sha256_file(sha_path)
        _write_json(mpath, m)
        ok2, errs2, _, _ = runner.verify_bundle_integrity(bdir, repo_root=REPO_ROOT)
        assert not ok2 and any("products.sha256 SHA differs" in e for e in errs2), errs2


def test_19_block_real_submit_without_passing_remote_preflight():
    def assert_blocked(bundle_dir, message):
        stderr = io.StringIO()
        with redirect_stderr(stderr), mock.patch.object(runner.subprocess, "run") as proc:
            assert runner.main(["submit", bundle_dir, "--confirm-real-submit"]) == 1, stderr.getvalue()
            proc.assert_not_called()
        assert message in stderr.getvalue(), stderr.getvalue()
        assert gates.load_json(os.path.join(bundle_dir, "manifest.json"))["state"] == "prepared"

    def reseal_receipt(bundle_dir, receipt):
        receipt_path = os.path.join(bundle_dir, "preflight_receipt.json")
        sha_path = os.path.join(bundle_dir, "bundle.sha256")
        manifest_path = os.path.join(bundle_dir, "manifest.json")
        _write_json(receipt_path, receipt)
        with open(sha_path, "w") as f:
            for rel, digest in runner._compute_bundle_hashes(bundle_dir):
                f.write("{}  {}\n".format(digest, rel))
        manifest = gates.load_json(manifest_path)
        manifest["receipt_sha256"] = gates.sha256_file(receipt_path)
        manifest["bundle_sha256_digest"] = gates.sha256_file(sha_path)
        _write_json(manifest_path, manifest)

    with tempfile.TemporaryDirectory(prefix="ops-gate-remote-receipt-") as tmp:
        offline_dir = os.path.join(tmp, "offline")
        with mock.patch.object(gates, "run_remote_readonly_probe") as probe:
            assert runner.main(["bundle", SAMPLE_EXPERIMENT, "--out", offline_dir]) == 0
            probe.assert_not_called()
        with mock.patch.object(runner.subprocess, "run") as proc:
            assert runner.main(["submit", offline_dir, "--dry-run"]) == 0
            proc.assert_not_called()

        receipt_path = os.path.join(offline_dir, "preflight_receipt.json")
        receipt = gates.load_json(receipt_path)
        assert receipt["remote_probe"]["probed"] is False, receipt
        assert_blocked(offline_dir, "remote preflight was not performed")
        receipt["remote_probe"]["quota_ok"] = True
        _write_json(receipt_path, receipt)
        assert_blocked(offline_dir, "manifest.receipt_sha256 does not match")
        reseal_receipt(offline_dir, receipt)
        assert_blocked(offline_dir, "remote preflight was not performed")
        del receipt["remote_probe"]
        reseal_receipt(offline_dir, receipt)
        assert_blocked(offline_dir, "remote preflight was not performed")

        remote_dir = os.path.join(tmp, "remote")
        _bundle_with_mock_remote(remote_dir)
        ok, errs, _, receipt = runner.verify_bundle_integrity(remote_dir)
        assert ok, errs
        remote = receipt["remote_probe"]
        assert remote["probed"] is True and remote["quota_ok"] is True and remote["errors"] == [], remote

        for field, value, message in (
            ("probed", 1, "remote preflight was not performed"),
            ("quota_ok", None, "quota_ok must be true"),
            ("quota_ok", False, "quota_ok must be true"),
            ("quota_ok", 1, "quota_ok must be true"),
            ("quota", dict(remote["quota"], free_gib=49.99), "quota.free_gib"),
            ("quota", dict(remote["quota"], free_gib=float("inf")), "quota.free_gib"),
            ("errors", ["probe failed"], "empty errors list"),
        ):
            modified = dict(remote)
            if value is None:
                del modified[field]
            else:
                modified[field] = value
            reseal_receipt(remote_dir, dict(receipt, remote_probe=modified))
            assert_blocked(remote_dir, message)


def test_20_block_inactive_baseline_and_unlisted_active_binary():
    with tempfile.TemporaryDirectory(prefix="ops-gate-baseline-assets-") as tmp:
        experiment = gates.load_json(SAMPLE_EXPERIMENT)
        exp_path = os.path.join(tmp, "experiment.json")
        _write_json(exp_path, dict(experiment, baseline="V-1.14-500w"))
        ok, errs, _ = gates.validate_experiment(exp_path)
        assert not ok and any("Baseline 'V-1.14-500w' has status='historical'" in e for e in errs), errs

        profile_path = os.path.join(RUNNER_DIR, experiment["profile"] + ".json")
        assets_path = os.path.join(RUNNER_DIR, "assets.json")
        load_json = gates.load_json
        profile = load_json(profile_path)
        assets = load_json(assets_path)
        active_binary = next(a for a in assets["assets"] if a["id"] == experiment["binary_asset"])
        other_binary = dict(active_binary, id="bjm8-prod-v114p4-other")
        assert active_binary["status"] == other_binary["status"] == "active"
        assets["assets"].append(other_binary)
        _write_json(exp_path, dict(experiment, binary_asset=other_binary["id"]))
        baseline = profile["baselines"][experiment["baseline"]]

        def load_fixture(path):
            if path == profile_path:
                return profile
            if path == assets_path:
                return assets
            return load_json(path)

        with mock.patch.object(gates, "load_json", side_effect=load_fixture):
            ok, errs, _ = gates.validate_experiment(exp_path)
            assert not ok and len(errs) == 1 and "allowed_binary_assets" in errs[0], errs

            baseline["allowed_binary_assets"] = [other_binary["id"]]
            ok, errs, _ = gates.validate_experiment(exp_path)
            assert ok, errs
            del baseline["status"]
            ok, errs, _ = gates.validate_experiment(exp_path)
            assert not ok and any("baseline.status must be 'active'" in e for e in errs), errs

            baseline["status"] = "active"
            del baseline["allowed_binary_assets"]
            for invalid_list in (None, {}, []):
                if invalid_list is not None:
                    baseline["allowed_binary_assets"] = invalid_list
                ok, errs, _ = gates.validate_experiment(exp_path)
                assert not ok and any("allowed_binary_assets must be a non-empty list" in e for e in errs), errs


def main():
    tests = [
        test_01_positive_full_lifecycle_dry_run,
        test_02_block_py36_incompatible_apis,
        test_03_block_tampered_launcher_and_taskset,
        test_04_block_stale_template_missing_40_keys,
        test_05_block_unintended_final_step_write_and_retired_keys,
        test_06_mmlsquota_real_and_broken_headers,
        test_07_block_historical_asset_and_custom_shell_smuggling,
        test_08_block_post_preflight_bundle_tampering_and_resubmit,
        test_09_watchdog_pending_first_step_stall_and_normal,
        test_10_launcher_template_staging_preserves_sealed_controlDict,
        test_11_collect_whitelist_pulls_logs_and_excludes_heavy_mesh,
        test_12_block_invalid_or_unimplemented_input_source,
        test_13_block_manifest_and_resealed_bundle_tampering,
        test_14_block_concurrent_submit_and_existing_remote_directory,
        test_15_launcher_spool_worker_and_fresh_arm_staging,
        test_16_watchdog_tracks_active_arm_and_fails_unsuccessful_terminal_states,
        test_17_block_baseline_semantic_drift_and_missing_or_tampered_products,
        test_18_block_deleted_or_tampered_products_manifest_even_when_resealed,
        test_19_block_real_submit_without_passing_remote_preflight,
        test_20_block_inactive_baseline_and_unlisted_active_binary,
    ]
    passed = 0
    for fn in tests:
        fn()
        passed += 1
        sys.stdout.write("PASS: {}\n".format(fn.__name__))
    sys.stdout.write("ALL {}/{} GATE & NEGATIVE-REPLAY TESTS PASSED\n".format(passed, len(tests)))


if __name__ == "__main__":
    main()
