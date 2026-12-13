#!/usr/bin/env python3
"""Pre-submission hard gates for declarative hyStrath_dlb experiments.

Strictly Python 3.6.8+ compatible (stdlib only).
Enforces:
  1. Strict experiment schema whitelist (no custom shell/pinning/env smuggling).
  2. Asset registry enforcement (historical/retired assets cannot be submitted).
  3. Frozen launcher SHA-256 lock + anti-pattern scan (blocks taskset/I_MPI_PIN=off).
  4. Python 3.6 AST compatibility gate across all three runner Python files (blocks time.time_ns, text=True, :=).
  5. Baseline-snapshot + whitelist semantic controlDict diff (blocks missing keys / write mismatch).
  6. Real mmlsquota -Y header-aware parser (blocks header/column drift).
  7. Exact integer budget check (no rounding self-sabotage) + optional read-only bjm8 SSH probe.
  8. Immutable preflight receipt binding all file SHA-256 digests.
"""
import argparse
import ast
import hashlib
import json
import math
import os
import re
import subprocess
import sys
import time

RUNNER_REL = os.path.join("doc", "ops", "runner")
RUNNER_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.abspath(os.path.join(RUNNER_DIR, "..", "..", ".."))
REMOTE_PYTHON_FILES = ("gates.py", "runner.py")
LOCAL_PYTHON_FILES = REMOTE_PYTHON_FILES + ("test_gates.py",)

ALLOWED_EXP_TOP_KEYS = frozenset([
    "run_id",
    "profile",
    "baseline",
    "binary_asset",
    "partition",
    "nodes",
    "walltime_minutes",
    "max_node_minutes",
    "steps",
    "write_disabled",
    "seed_number",
    "arms",
    "watchdog",
    "notes",
])

ALLOWED_ARM_KEYS = frozenset([
    "id",
    "ranks",
    "threads",
    "overrides",
    "arm_timeout_sec",
])

ALLOWED_WATCHDOG_KEYS = frozenset([
    "first_step_timeout_sec",
    "stall_timeout_sec",
    "poll_interval_sec",
])

ALLOWED_INPUT_MODES = frozenset(["copy", "reference"])
ALLOWED_INPUT_SOURCE_KEYS = frozenset(["mode", "remote_dir"])

RUN_ID_RE = re.compile(r"^[a-zA-Z0-9][a-zA-Z0-9._-]{2,79}$")
ARM_ID_RE = re.compile(r"^[a-zA-Z0-9][a-zA-Z0-9._+-]{0,63}$")

# Python 3.7+ APIs known to fail on bjm8 Python 3.6.8.
PY36_FORBIDDEN_ATTRS = frozenset([
    "time_ns",
    "monotonic_ns",
    "perf_counter_ns",
    "process_time_ns",
    "fromisoformat",
    "removeprefix",
    "removesuffix",
])


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            chunk = f.read(65536)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def sha256_text(text):
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def load_json(path):
    with open(path, "r") as f:
        return json.load(f)


def check_py36_compat_source(source, filename="<string>"):
    """Static AST gate catching Python 3.7+ syntax/APIs that crash on bjm8 Python 3.6.8."""
    errors = []
    try:
        tree = ast.parse(source, filename=filename)
    except SyntaxError as exc:
        return ["SyntaxError in {}: {}".format(filename, exc)]

    for node in ast.walk(tree):
        # Walrus operator (NamedExpr) introduced in Python 3.8.
        if type(node).__name__ == "NamedExpr":
            errors.append("{}:{}: walrus operator ':=' unsupported in Python 3.6".format(
                filename, getattr(node, "lineno", 0)))
        # Match statement introduced in Python 3.10.
        if type(node).__name__ == "Match":
            errors.append("{}:{}: match statement unsupported in Python 3.6".format(
                filename, getattr(node, "lineno", 0)))
        # from __future__ import annotations introduced in Python 3.7.
        if isinstance(node, ast.ImportFrom) and node.module == "__future__":
            for alias in node.names:
                if alias.name == "annotations":
                    errors.append("{}:{}: 'from __future__ import annotations' requires Python 3.7+".format(
                        filename, node.lineno))
        # Forbidden 3.7+ attributes like time.time_ns().
        if isinstance(node, ast.Attribute) and node.attr in PY36_FORBIDDEN_ATTRS:
            errors.append("{}:{}: attribute '.{}' requires Python 3.7+ (fails on bjm8 Py3.6.8)".format(
                filename, node.lineno, node.attr))
        # subprocess.run(..., text=True) / capture_output=True introduced in Python 3.7.
        if isinstance(node, ast.Call):
            fn_name = ""
            if isinstance(node.func, ast.Attribute):
                fn_name = node.func.attr
            elif isinstance(node.func, ast.Name):
                fn_name = node.func.id
            if fn_name in ("run", "Popen", "check_output", "check_call", "call"):
                for kw in node.keywords:
                    if kw.arg in ("text", "capture_output"):
                        errors.append(
                            "{}:{}: subprocess keyword '{}' requires Python 3.7+ (use universal_newlines=True / stdout=PIPE)".format(
                                filename, node.lineno, kw.arg
                            )
                        )
    return errors


# Retired keys prohibited by AGENTS.md (must never appear in generated controlDict).
RETIRED_KEYS = frozenset([
    "collisionFastRng",
    "moveFastRng",
])

# Keep quoted strings intact and ignore comments outside them.
_DICT_TOKEN_RE = re.compile(
    r"""//[^\n]*|/\*.*?\*/|\s+|(?P<token>"(?:\\.|[^"\\])*"|'(?:\\.|[^'\\])*'|"""
    r"""[{}();\[\]]|(?:[^\s{}();\[\]"'/]|/(?![/*]))+)""",
    re.S,
)
_DICT_KEY_RE = re.compile(r"^[A-Za-z_][A-Za-z0-9_]*$")
_DICT_DELIMITERS = {"{": "}", "(": ")", "[": "]"}
_DICT_CLOSERS = frozenset(_DICT_DELIMITERS.values())


def _dict_tokens(text):
    tokens = []
    end = 0
    for match in _DICT_TOKEN_RE.finditer(text):
        if match.start() != end:
            break
        end = match.end()
        token = match.group("token")
        if token is not None:
            tokens.append(token)
    if end != len(text):
        raise ValueError("Invalid token at character {}".format(end + 1))
    return tokens


def parse_top_level_dict(text):
    """Return (entries, duplicate keys), with nested blocks stored as token tuples."""
    tokens = _dict_tokens(text)
    entries = {}
    duplicates = []
    i = 0
    while i < len(tokens):
        key = tokens[i]
        i += 1
        if not _DICT_KEY_RE.match(key) or i == len(tokens):
            raise ValueError("Invalid dictionary entry near {!r}".format(key))
        start = i
        is_block = tokens[i] == "{"
        closers = []
        while i < len(tokens):
            token = tokens[i]
            if token == ";" and not closers:
                break
            if token in _DICT_DELIMITERS:
                closers.append(_DICT_DELIMITERS[token])
            elif token in _DICT_CLOSERS:
                if not closers or closers.pop() != token:
                    raise ValueError("Unbalanced delimiter in {!r}".format(key))
                if is_block and not closers:
                    break
            i += 1
        if i == len(tokens) or i == start:
            raise ValueError("Incomplete dictionary entry {!r}".format(key))
        if key in entries:
            duplicates.append(key)
        if is_block:
            entries[key] = tuple(tokens[start:i + 1])
            i += 1
            if i < len(tokens) and tokens[i] == ";":
                i += 1
        else:
            entries[key] = " ".join(tokens[start:i])
            i += 1
    return entries, duplicates


def _normalize_scalar(val):
    """Normalize numeric strings so '5e-6' and '0.000005' compare cleanly."""
    try:
        s = " ".join(_dict_tokens(str(val)))
    except ValueError:
        return ("invalid", val)
    try:
        f = float(s)
        if math.isfinite(f):
            return ("num", f)
    except ValueError:
        pass
    return ("str", s)


def values_equal(a, b):
    na = _normalize_scalar(a)
    nb = _normalize_scalar(b)
    if na[0] == "num" and nb[0] == "num":
        return abs(na[1] - nb[1]) <= 1e-12 * max(abs(na[1]), abs(nb[1]))
    return na == nb


def apply_overrides(baseline_text, overrides):
    """Generate a new controlDict starting ONLY from a frozen baseline snapshot."""
    content = baseline_text
    for key, val in overrides.items():
        if key in RETIRED_KEYS:
            raise ValueError("Retired key forbidden by AGENTS.md: {}".format(key))
        val_str = str(val).strip()
        pattern = re.compile(
            r"(?m)^([ \t]*)" + re.escape(key) + r"[ \t]+[^;\n]+;[ \t]*$"
        )
        matches = list(pattern.finditer(content))
        if len(matches) > 1:
            raise ValueError("Duplicate key in baseline snapshot: {}".format(key))
        replacement = "{} {};".format(key, val_str)
        if len(matches) == 1:
            content = pattern.sub(lambda m: m.group(1) + replacement, content, count=1)
        else:
            if not content.endswith("\n"):
                content += "\n"
            content += replacement + "\n"
    return content


def check_config_semantic_diff(
    baseline_text,
    candidate_text,
    allowed_overrides,
    expected_threads=None,
    expect_write_disabled=None,
    expected_steps=None,
    forbid_profile_detail=True,
):
    """Compare candidate controlDict against frozen baseline with strict whitelist.

    Returns a list of error strings (empty list means PASS).
    """
    errors = []
    try:
        base_map, base_dups = parse_top_level_dict(baseline_text)
    except ValueError as exc:
        return ["Invalid frozen baseline controlDict: {}".format(exc)]
    try:
        cand_map, cand_dups = parse_top_level_dict(candidate_text)
    except ValueError as exc:
        return ["Invalid candidate controlDict: {}".format(exc)]

    if base_dups:
        errors.append("Frozen baseline has duplicate keys: {}".format(sorted(set(base_dups))))
    if cand_dups:
        errors.append("Candidate controlDict has duplicate keys: {}".format(sorted(set(cand_dups))))

    # 1. Retired keys check (AGENTS.md hard rule).
    found_retired = sorted(k for k in cand_map if k in RETIRED_KEYS)
    if found_retired:
        errors.append("Retired keys present in controlDict: {}".format(found_retired))

    # The override whitelist is for scalar/list entries. Nested dictionaries are frozen.
    base_blocks = {key: value for key, value in base_map.items() if isinstance(value, tuple)}
    cand_blocks = {key: value for key, value in cand_map.items() if isinstance(value, tuple)}
    for key in sorted(set(cand_blocks) - set(base_blocks)):
        errors.append("Unwhitelisted extra nested block: '{}'".format(key))
    for key in sorted(base_blocks):
        if key not in cand_blocks:
            errors.append("Missing frozen nested block: '{}'".format(key))
        elif cand_blocks[key] != base_blocks[key]:
            errors.append("Unapproved drift on frozen nested block: '{}'".format(key))
    for key in base_blocks:
        del base_map[key]
    for key in cand_blocks:
        del cand_map[key]

    # 2. Missing baseline keys check (catches Accident #3: stale template missing ~40 keys).
    missing = sorted(k for k in base_map if k not in cand_map)
    if missing:
        sample = missing[:10]
        extra = " ... (+{} more)".format(len(missing) - 10) if len(missing) > 10 else ""
        errors.append(
            "Missing {} frozen baseline keys: {}{}".format(len(missing), sample, extra)
        )

    # 3. Unexpected extra keys not in baseline and not explicitly whitelisted.
    allowed_keys = set(allowed_overrides.keys())
    extra_keys = sorted(k for k in cand_map if k not in base_map and k not in allowed_keys)
    if extra_keys:
        errors.append("Unwhitelisted extra keys added: {}".format(extra_keys))

    # 4. Non-whitelisted value drift check & exact override verification.
    for key in sorted(base_map):
        if key not in cand_map:
            continue
        if key in allowed_keys:
            want = str(allowed_overrides[key])
            if not values_equal(cand_map[key], want):
                errors.append(
                    "Whitelisted override mismatch for '{}': got '{}', expected '{}'".format(
                        key, cand_map[key], want
                    )
                )
        else:
            if not values_equal(cand_map[key], base_map[key]):
                errors.append(
                    "Unapproved drift on baseline key '{}': baseline='{}' vs candidate='{}'".format(
                        key, base_map[key], cand_map[key]
                    )
                )

    for key in sorted(allowed_keys):
        if key not in cand_map:
            errors.append("Whitelisted override key '{}' missing from candidate".format(key))
        elif not values_equal(cand_map[key], str(allowed_overrides[key])):
            errors.append(
                "Override key '{}' value mismatch: got '{}', expected '{}'".format(
                    key, cand_map[key], allowed_overrides[key]
                )
            )

    # 5. OpenMP thread consistency (AGENTS.md hard rule).
    if expected_threads is not None:
        got_t = cand_map.get("openmpThreads")
        if got_t != str(expected_threads):
            errors.append(
                "openmpThreads mismatch: controlDict='{}' vs arm threads='{}'".format(
                    got_t, expected_threads
                )
            )

    # 6. profileDetail default-off guard (AGENTS.md hard rule).
    if forbid_profile_detail and "profileDetail" not in allowed_keys:
        if cand_map.get("profileDetail", "false").lower() != "false":
            errors.append(
                "profileDetail is '{}' without explicit whitelist approval".format(
                    cand_map.get("profileDetail")
                )
            )

    # 7. Step count & final-step write guard (catches Accident #4: unintended step-1000 write).
    try:
        delta_t = float(cand_map.get("deltaT", "0"))
        start_t = float(cand_map.get("startTime", "0"))
        end_t = float(cand_map.get("endTime", "0"))
        if delta_t <= 0 or end_t <= start_t:
            errors.append(
                "Invalid time range: startTime={}, endTime={}, deltaT={}".format(
                    start_t, end_t, delta_t
                )
            )
        else:
            steps = int(round((end_t - start_t) / delta_t))
            if expected_steps is not None and steps != int(expected_steps):
                errors.append(
                    "Step count mismatch: (endTime-startTime)/deltaT={} vs declared steps={}".format(
                        steps, expected_steps
                    )
                )
            if expect_write_disabled is True:
                wctrl = cand_map.get("writeControl", "")
                wint_raw = cand_map.get("writeInterval", "0")
                try:
                    wint = float(wint_raw)
                except ValueError:
                    wint = 0.0
                if wctrl == "timeStep" and wint <= steps:
                    errors.append(
                        "Write expected disabled, but writeControl=timeStep writeInterval={} <= steps={}".format(
                            wint_raw, steps
                        )
                    )
                elif wctrl in ("runTime", "adjustableRunTime") and wint <= (end_t - start_t):
                    errors.append(
                        "Write expected disabled, but writeControl={} writeInterval={} <= runTime={}".format(
                            wctrl, wint_raw, end_t - start_t
                        )
                    )
    except ValueError as exc:
        errors.append("Failed to parse time/write parameters: {}".format(exc))

    return errors


def parse_mmlsquota_y(raw_output, expected_fs="publicfs01", expected_user="m8s000774"):
    """Header-driven parser for GPFS 'mmlsquota -Y' output.

    Verified against real bjm8 output (HEADER uses 'name' and 'filesetname').
    Returns dict(blockUsage_kb, blockQuota_kb, blockLimit_kb, free_gib, row_user) or raises ValueError.
    """
    header = None
    matched = []
    for line in raw_output.splitlines():
        line = line.strip()
        if not line:
            continue
        cols = line.split(":")
        if len(cols) < 10 or cols[0] != "mmlsquota":
            continue
        if cols[2] == "HEADER":
            header = cols
            continue
        if header is None:
            raise ValueError("mmlsquota -Y data row appeared before HEADER line")
        if len(cols) != len(header):
            raise ValueError("mmlsquota -Y column count mismatch: row={} vs header={}".format(
                len(cols), len(header)))
        row = dict(zip(header, cols))
        required = ("filesystemName", "name", "blockUsage", "blockQuota", "blockLimit")
        missing = [k for k in required if k not in row]
        if missing:
            raise ValueError("mmlsquota -Y HEADER missing required columns: {}".format(missing))
        if row["filesystemName"] == expected_fs and row["name"] == expected_user:
            matched.append(row)

    if header is None:
        raise ValueError("mmlsquota -Y output missing HEADER line")
    if len(matched) != 1:
        raise ValueError("Expected exactly 1 mmlsquota row for fs='{}' user='{}', found {}".format(
            expected_fs, expected_user, len(matched)))

    r = matched[0]
    usage_kb = int(r["blockUsage"])
    quota_kb = int(r["blockQuota"])
    limit_kb = int(r["blockLimit"])
    in_doubt_kb = int(r.get("blockInDoubt") or 0)
    cap_kb = limit_kb if limit_kb > 0 else quota_kb
    if cap_kb <= 0:
        raise ValueError("Invalid quota cap in mmlsquota row: quota={} limit={}".format(
            quota_kb, limit_kb))
    free_gib = (cap_kb - usage_kb - in_doubt_kb) / (1024.0 * 1024.0)
    return {
        "filesystem": r["filesystemName"],
        "user": r["name"],
        "blockUsage_kb": usage_kb,
        "blockQuota_kb": quota_kb,
        "blockLimit_kb": limit_kb,
        "blockInDoubt_kb": in_doubt_kb,
        "free_gib": round(free_gib, 2),
    }


def validate_manifest_schema(manifest):
    """Strict schema check for run manifest.json before any sbatch call."""
    required_str = ("run_id", "site", "profile", "baseline", "binary_asset", "state", "receipt_sha256")
    errors = []
    for k in required_str:
        v = manifest.get(k)
        if not isinstance(v, str) or not v.strip():
            errors.append("manifest missing required non-empty string field '{}'".format(k))
    if manifest.get("state") not in ("prepared", "submitting", "submitted", "submit_unknown", "completed", "cancelled", "failed"):
        errors.append("manifest has invalid state '{}'".format(manifest.get("state")))
    if not isinstance(manifest.get("max_node_minutes"), int) or manifest["max_node_minutes"] <= 0:
        errors.append("manifest.max_node_minutes must be positive int")
    return errors


def validate_input_source(bcfg, profile):
    """Validate declarative baseline input_source contract ('copy' | 'reference')."""
    errors = []
    src = bcfg.get("input_source")
    if not isinstance(src, dict):
        return ["Baseline missing required 'input_source' object"]
    extra = sorted(k for k in src if k not in ALLOWED_INPUT_SOURCE_KEYS)
    if extra:
        errors.append("Unknown input_source fields: {}".format(extra))
    mode = src.get("mode")
    if mode not in ALLOWED_INPUT_MODES:
        errors.append("Invalid input_source.mode '{}' (allowed: {})".format(
            mode, sorted(ALLOWED_INPUT_MODES)))
    else:
        supported = profile.get("launcher", {}).get("supported_input_modes", [])
        if mode not in supported:
            errors.append(
                "input_source.mode '{}' is not yet implemented by launcher '{}' (supported: {})".format(
                    mode, profile.get("launcher", {}).get("asset_id", "?"), supported
                )
            )
    rdir = src.get("remote_dir")
    if not isinstance(rdir, str) or not rdir.startswith("/") or "/../" in rdir or rdir.endswith("/.."):
        errors.append("input_source.remote_dir must be a clean absolute path: {!r}".format(rdir))
    return errors


def check_launcher(profile, repo_root):
    errors = []
    lcfg = profile["launcher"]
    lpath = os.path.join(repo_root, lcfg["path"])
    if not os.path.isfile(lpath):
        return ["Frozen launcher missing: {}".format(lpath)], None

    actual_sha = sha256_file(lpath)
    if actual_sha != lcfg["sha256"]:
        errors.append(
            "Frozen launcher SHA-256 mismatch (tampered or unapproved edit): got {} vs expected {}".format(
                actual_sha, lcfg["sha256"]
            )
        )

    with open(lpath, "r") as f:
        text = f.read()

    for pat in lcfg.get("required_patterns", []):
        if pat not in text:
            errors.append("Launcher missing required pinning contract '{}'".format(pat))
    for pat in lcfg.get("forbidden_patterns", []):
        if pat in text:
            errors.append("Launcher contains forbidden anti-pattern '{}'".format(pat))

    proc = subprocess.run(["bash", "-n", lpath], stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
    if proc.returncode != 0:
        errors.append("Launcher bash -n failed: {}".format(proc.stderr.strip()))

    return errors, actual_sha


def check_assets_registry(assets, exp, profile, repo_root):
    errors = []
    by_id = {}
    for item in assets.get("assets", []):
        aid = item.get("id")
        if aid in by_id:
            errors.append("Duplicate asset id in assets.json: {}".format(aid))
        by_id[aid] = item

    # Verify requested launcher, baseline, and binary asset are registered and 'active'.
    checks = [
        ("launcher", profile["launcher"]["asset_id"]),
        ("baseline", profile["baselines"][exp["baseline"]]["asset_id"]),
        ("binary", exp["binary_asset"]),
    ]
    for role, aid in checks:
        if aid not in by_id:
            errors.append("Unregistered {} asset '{}'".format(role, aid))
            continue
        status = by_id[aid].get("status")
        if status != "active":
            errors.append(
                "{} asset '{}' has status='{}' (only 'active' assets are allowed for submission)".format(
                    role, aid, status
                )
            )
    return errors, by_id


def run_remote_readonly_probe(profile, binary_asset, repo_root):
    """Zero-compute read-only SSH probe on bjm8 login node (no sbatch, no compute nodes)."""
    errors = []
    info = {"quota_ok": False}
    host = profile["ssh_host"]
    prod_root = profile["remote_prod_root"]
    min_ver = tuple(profile.get("remote_python_min", [3, 6]))
    sha_rel = binary_asset.get("products_sha256_path")
    remote_bin_root = binary_asset.get("remote_root")
    sha_abs = os.path.join(repo_root, sha_rel) if sha_rel else None
    if not sha_abs or not os.path.isfile(sha_abs):
        return ["Missing product SHA-256 manifest for remote verification: {}".format(sha_rel)], info
    if not remote_bin_root:
        return ["Missing remote binary root for product SHA-256 verification"], info
    with open(sha_abs, "r") as f:
        sha_content = f.read()

    # 1. Verify target Python version and check the login environment and quota.
    remote_cmd = (
        "python3 -c 'import sys, json; print(json.dumps({"
        "\"version\": list(sys.version_info[:3]), "
        "\"executable\": sys.executable}))' && "
        "hostname -s && "
        "test -f " + prod_root + "/env.sh && echo ENV_OK && "
        "/usr/lpp/mmfs/bin/mmlsquota -Y -u " + profile["quota_user"] +
        " --block-size 1K " + profile["quota_filesystem"]
    )
    proc = subprocess.run(
        ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=10", host, remote_cmd],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        universal_newlines=True,
    )
    if proc.returncode != 0:
        errors.append("Remote read-only SSH probe failed (rc={}): {}".format(
            proc.returncode, proc.stderr.strip()[:300]))
        return errors, info

    lines = [l for l in proc.stdout.splitlines() if l.strip()]
    if len(lines) < 3:
        errors.append("Unexpected remote probe output: {}".format(lines))
        return errors, info

    try:
        py_info = json.loads(lines[0])
        info["remote_python"] = ".".join(str(x) for x in py_info["version"])
        if tuple(py_info["version"][:2]) < min_ver:
            errors.append("Remote Python {} < minimum {}".format(info["remote_python"], min_ver))
    except Exception as exc:
        errors.append("Failed to parse remote Python version: {}".format(exc))

    info["remote_hostname"] = lines[1].strip()
    if "ENV_OK" not in lines:
        errors.append("Remote env.sh missing under {}".format(prod_root))

    quota_lines = "\n".join(l for l in lines if l.startswith("mmlsquota:"))
    try:
        qinfo = parse_mmlsquota_y(
            quota_lines,
            expected_fs=profile["quota_filesystem"],
            expected_user=profile["quota_user"],
        )
        info["quota"] = qinfo
        min_free = float(profile.get("min_free_quota_gib", 50.0))
        info["quota_ok"] = qinfo["free_gib"] >= min_free
        if not info["quota_ok"]:
            errors.append("Remote free quota {} GiB < required {} GiB".format(
                qinfo["free_gib"], min_free))
    except ValueError as exc:
        errors.append("Remote mmlsquota check failed: {}".format(exc))

    # 2. Verify remote Python 3.6.8 actually compiles gates.py and runner.py without syntax error.
    for fname in REMOTE_PYTHON_FILES:
        fpath = os.path.join(repo_root, RUNNER_REL, fname)
        if not os.path.isfile(fpath):
            continue
        with open(fpath, "r") as f:
            src = f.read()
        cproc = subprocess.run(
            ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=10", host,
             "python3 -c 'import sys; compile(sys.stdin.read(), sys.argv[1], \"exec\")' " + fname],
            input=src,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            universal_newlines=True,
        )
        if cproc.returncode != 0:
            errors.append("Remote Python {} failed to compile {}: {}".format(
                info.get("remote_python", "?"), os.path.join(RUNNER_REL, fname),
                cproc.stderr.strip()[:200]))

    # 3. Verify the remote published products against the frozen manifest.
    sproc = subprocess.run(
        ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=10", host,
         "cd " + remote_bin_root + " && sha256sum --strict --quiet -c -"],
        input=sha_content,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        universal_newlines=True,
    )
    if sproc.returncode != 0:
        errors.append("Remote binary SHA-256 verification failed under {}: {}".format(
            remote_bin_root, sproc.stderr.strip()[:200]))
    else:
        info["remote_binary_sha_verified"] = True

    return errors, info


def validate_experiment(exp_path, repo_root=REPO_ROOT, remote_probe=False, write_dir=None):
    """Run all pre-submission hard gates on a declarative experiment JSON.

    Returns (ok_bool, errors_list, receipt_dict).
    """
    errors = []
    if not os.path.isfile(exp_path):
        return False, ["Experiment file not found: {}".format(exp_path)], None

    try:
        exp = load_json(exp_path)
    except Exception as exc:
        return False, ["Invalid JSON in {}: {}".format(exp_path, exc)], None

    if not isinstance(exp, dict):
        return False, ["Experiment root must be a JSON object"], None

    # 1. Strict whitelist schema check (reject custom shell/pinning/env keys).
    unknown_top = sorted(k for k in exp if k not in ALLOWED_EXP_TOP_KEYS)
    if unknown_top:
        errors.append(
            "Unknown/forbidden top-level experiment fields (custom shell/env/pinning prohibited): {}".format(
                unknown_top
            )
        )

    for req in ("run_id", "profile", "baseline", "binary_asset", "partition", "nodes",
                "walltime_minutes", "max_node_minutes", "steps", "write_disabled", "arms"):
        if req not in exp:
            errors.append("Missing required top-level field '{}'".format(req))

    if errors:
        return False, errors, None

    if not isinstance(exp["run_id"], str) or not RUN_ID_RE.match(exp["run_id"]):
        errors.append("Invalid run_id '{}'".format(exp["run_id"]))

    # Load profile & assets registry.
    profile_path = os.path.join(repo_root, RUNNER_REL, exp["profile"] + ".json")
    assets_path = os.path.join(repo_root, RUNNER_REL, "assets.json")
    if not os.path.isfile(profile_path):
        return False, ["Unknown profile '{}' (expected {})".format(exp["profile"], profile_path)], None
    if not os.path.isfile(assets_path):
        return False, ["Missing asset registry: {}".format(assets_path)], None

    profile = load_json(profile_path)
    assets = load_json(assets_path)

    if exp["baseline"] not in profile.get("baselines", {}):
        errors.append("Unknown baseline '{}' for profile '{}'".format(exp["baseline"], exp["profile"]))
    if exp["partition"] not in profile.get("partitions", {}):
        errors.append("Unknown partition '{}' for profile '{}'".format(exp["partition"], exp["profile"]))

    if errors:
        return False, errors, None

    # 2. Active baseline and asset status gates.
    bcfg = profile["baselines"][exp["baseline"]]
    status = bcfg.get("status")
    if status != "active":
        errors.append("Baseline '{}' has status={!r} (baseline.status must be 'active')".format(
            exp["baseline"], status))
    allowed_assets = bcfg.get("allowed_binary_assets")
    if not isinstance(allowed_assets, list) or not allowed_assets:
        errors.append("Baseline '{}' allowed_binary_assets must be a non-empty list".format(
            exp["baseline"]))
    elif exp["binary_asset"] not in allowed_assets:
        errors.append("Binary asset '{}' is not in baseline '{}' allowed_binary_assets".format(
            exp["binary_asset"], exp["baseline"]))

    asset_errs, assets_by_id = check_assets_registry(assets, exp, profile, repo_root)
    errors.extend(asset_errs)

    # 3. Launcher SHA lock + anti-pattern gate.
    l_errs, launcher_sha = check_launcher(profile, repo_root)
    errors.extend(l_errs)

    # 4. Python 3.6 AST compatibility gate across all three runner Python files.
    for fname in LOCAL_PYTHON_FILES:
        fpath = os.path.join(repo_root, RUNNER_REL, fname)
        if os.path.isfile(fpath):
            with open(fpath, "r") as f:
                errors.extend(check_py36_compat_source(f.read(), filename=os.path.join(RUNNER_REL, fname)))

    # 5. Resource & exact integer budget gate (no float rounding self-sabotage).
    part = profile["partitions"][exp["partition"]]
    nodes = exp["nodes"]
    wall_min = exp["walltime_minutes"]
    max_nm = exp["max_node_minutes"]
    if not isinstance(nodes, int) or nodes <= 0:
        errors.append("nodes must be positive int")
    if not isinstance(wall_min, int) or wall_min <= 0:
        errors.append("walltime_minutes must be positive int")
    if not isinstance(max_nm, int) or max_nm <= 0:
        errors.append("max_node_minutes must be positive int")
    if isinstance(nodes, int) and isinstance(wall_min, int) and isinstance(max_nm, int):
        req_nm = nodes * wall_min
        if req_nm > max_nm:
            errors.append(
                "Budget exceeded: nodes({}) * walltime_minutes({}) = {} node-min > max_node_minutes({})".format(
                    nodes, wall_min, req_nm, max_nm
                )
            )

    # Watchdog config validation.
    wd = exp.get("watchdog", {})
    if not isinstance(wd, dict):
        errors.append("watchdog must be a JSON object")
    else:
        bad_wd = sorted(k for k in wd if k not in ALLOWED_WATCHDOG_KEYS)
        if bad_wd:
            errors.append("Unknown watchdog fields: {}".format(bad_wd))

    # 6. Frozen baseline input_source & snapshot SHA check + per-arm semantic config diff.
    errors.extend(validate_input_source(bcfg, profile))
    products_rel = bcfg.get("products_sha256_path")
    products_path = os.path.join(repo_root, products_rel) if products_rel else None
    if not products_path or not os.path.isfile(products_path):
        errors.append("Missing frozen product SHA-256 manifest: {}".format(products_rel))
    else:
        products_sha = sha256_file(products_path)
        if products_sha != bcfg.get("products_sha256_sha256"):
            errors.append("Frozen product SHA-256 manifest mismatch: got {} vs expected {}".format(
                products_sha, bcfg.get("products_sha256_sha256")))
    if not asset_errs and assets_by_id[exp["binary_asset"]].get("products_sha256_path") != products_rel:
        errors.append("Binary asset must use the frozen baseline product SHA-256 manifest")

    base_cd_path = os.path.join(repo_root, bcfg["controlDict_path"])
    if not os.path.isfile(base_cd_path):
        errors.append("Missing frozen baseline controlDict: {}".format(base_cd_path))
        return False, errors, None
    base_cd_sha = sha256_file(base_cd_path)
    if base_cd_sha != bcfg["controlDict_sha256"]:
        errors.append("Frozen baseline controlDict SHA mismatch: got {} vs expected {}".format(
            base_cd_sha, bcfg["controlDict_sha256"]))
    with open(base_cd_path, "r") as f:
        base_cd_text = f.read()

    arms = exp.get("arms", [])
    if not isinstance(arms, list) or not arms:
        errors.append("arms must be a non-empty list")

    generated_arms = {}
    seen_arm_ids = set()
    delta_t = float(bcfg.get("default_delta_t", 5e-6))
    end_time_val = "{:.10g}".format(int(exp["steps"]) * delta_t)

    for idx, arm in enumerate(arms):
        if not isinstance(arm, dict):
            errors.append("arms[{}] must be an object".format(idx))
            continue
        bad_ak = sorted(k for k in arm if k not in ALLOWED_ARM_KEYS)
        if bad_ak:
            errors.append("arms[{}] contains forbidden/unknown fields: {}".format(idx, bad_ak))
            continue
        aid = arm.get("id", "")
        if not isinstance(aid, str) or not ARM_ID_RE.match(aid):
            errors.append("arms[{}] invalid id '{}'".format(idx, aid))
            continue
        if aid in seen_arm_ids:
            errors.append("Duplicate arm id '{}'".format(aid))
            continue
        seen_arm_ids.add(aid)

        ranks = arm.get("ranks")
        threads = arm.get("threads")
        if not isinstance(ranks, int) or ranks <= 0 or not isinstance(threads, int) or threads <= 0:
            errors.append("arm '{}' ranks and threads must be positive ints".format(aid))
            continue
        if threads not in part["allowed_threads"]:
            errors.append("arm '{}' threads={} not in partition '{}' allowed_threads={}".format(
                aid, threads, exp["partition"], part["allowed_threads"]))
        if isinstance(nodes, int) and nodes > 0:
            if ranks % nodes != 0:
                errors.append("arm '{}' ranks={} not divisible by nodes={}".format(aid, ranks, nodes))
            ppn = ranks // nodes
            if ppn * threads != part["cores_per_node"]:
                errors.append(
                    "arm '{}' topology ppn({}) * threads({}) = {} != partition cores_per_node({})".format(
                        aid, ppn, threads, ppn * threads, part["cores_per_node"]
                    )
                )

        arm_overrides = dict(arm.get("overrides") or {})
        arm_overrides["openmpThreads"] = str(threads)
        arm_overrides["endTime"] = end_time_val
        if exp["write_disabled"] is True and "writeInterval" not in arm_overrides:
            # Ensure writeInterval strictly exceeds steps so final step never writes.
            arm_overrides["writeControl"] = "timeStep"
            arm_overrides["writeInterval"] = str(max(10000, int(exp["steps"]) + 1000))

        try:
            cand_text = apply_overrides(base_cd_text, arm_overrides)
        except ValueError as exc:
            errors.append("arm '{}' override error: {}".format(aid, exc))
            continue

        cd_errs = check_config_semantic_diff(
            baseline_text=base_cd_text,
            candidate_text=cand_text,
            allowed_overrides=arm_overrides,
            expected_threads=threads,
            expect_write_disabled=exp["write_disabled"],
            expected_steps=exp["steps"],
            forbid_profile_detail=True,
        )
        for ce in cd_errs:
            errors.append("arm '{}' controlDict gate: {}".format(aid, ce))

        generated_arms[aid] = {
            "ranks": ranks,
            "ppn": ranks // nodes if isinstance(nodes, int) and nodes > 0 else 0,
            "threads": threads,
            "arm_timeout_sec": int(arm.get("arm_timeout_sec", profile["watchdog_defaults"]["arm_timeout_sec"])),
            "controlDict_text": cand_text,
            "controlDict_sha256": sha256_text(cand_text),
            "overrides": arm_overrides,
        }

    # 7. Optional read-only remote SSH preflight probe (0 compute hours).
    remote_info = {"probed": False, "quota_ok": False, "errors": []}
    if remote_probe and not errors:
        bin_asset = assets_by_id.get(exp["binary_asset"], {})
        r_errs, r_info = run_remote_readonly_probe(profile, bin_asset, repo_root)
        errors.extend(r_errs)
        remote_info = dict(r_info, probed=True, errors=r_errs)

    if errors:
        return False, errors, None

    receipt = {
        "schema_version": 1,
        "run_id": exp["run_id"],
        "profile": exp["profile"],
        "baseline": exp["baseline"],
        "binary_asset": exp["binary_asset"],
        "partition": exp["partition"],
        "nodes": nodes,
        "walltime_minutes": wall_min,
        "requested_node_minutes": nodes * wall_min,
        "max_node_minutes": max_nm,
        "experiment_path": os.path.abspath(exp_path),
        "experiment_sha256": sha256_file(exp_path),
        "launcher_sha256": launcher_sha,
        "input_source": bcfg.get("input_source"),
        "baseline_controlDict_sha256": base_cd_sha,
        "arm_controlDict_sha256": dict((k, v["controlDict_sha256"]) for k, v in generated_arms.items()),
        "remote_probe": remote_info,
        "created_at_epoch": int(time.time()),
        "status": "PASSED",
    }

    if write_dir:
        if not os.path.isdir(write_dir):
            os.makedirs(write_dir)
        for aid, adata in generated_arms.items():
            arm_dir = os.path.join(write_dir, "arms", aid, "system")
            if not os.path.isdir(arm_dir):
                os.makedirs(arm_dir)
            with open(os.path.join(arm_dir, "controlDict"), "w") as f:
                f.write(adata["controlDict_text"])
        with open(os.path.join(write_dir, "preflight_receipt.json"), "w") as f:
            json.dump(receipt, f, indent=2, sort_keys=True)
            f.write("\n")

    return True, [], receipt


def _config_diff_cli(baseline, candidate):
    with open(baseline, "r") as f1:
        btxt = f1.read()
    with open(candidate, "r") as f2:
        ctxt = f2.read()
    errs = check_config_semantic_diff(btxt, ctxt, {})
    if errs:
        for e in errs:
            sys.stderr.write("FAIL: {}\n".format(e))
        return 1
    sys.stdout.write("OK: 0 semantic diffs against frozen baseline\n")
    return 0


def main(argv=None):
    if argv is None:
        argv = sys.argv[1:]
    if argv and argv[0] == "config-diff":
        diff = argparse.ArgumentParser(description="Compare two controlDict files")
        diff.add_argument("baseline")
        diff.add_argument("candidate")
        args = diff.parse_args(argv[1:])
        return _config_diff_cli(args.baseline, args.candidate)
    ap = argparse.ArgumentParser(description="Run pre-submission hard gates on experiment JSON")
    ap.add_argument("experiment", help="Path to doc/ops/experiments/*.json")
    ap.add_argument("--remote", action="store_true", help="Also run zero-compute read-only SSH probe on target site")
    ap.add_argument("--write-dir", default=None, help="Optional directory to materialize generated configs & receipt")
    ns = ap.parse_args(argv)
    ok, errs, rec = validate_experiment(ns.experiment, remote_probe=ns.remote, write_dir=ns.write_dir)
    if not ok:
        for e in errs:
            sys.stderr.write("BLOCKED: {}\n".format(e))
        return 1
    sys.stdout.write(json.dumps(rec, indent=2, sort_keys=True) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
