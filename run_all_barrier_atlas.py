#!/usr/bin/env python3
"""Master standalone verification runner for the Harborth Barrier Atlas (v5.0.0).

Verifies:
  1. Fail-closed exact-inventory SHA256SUMS digest check across EVERY release file
     (rejecting missing files, extra unhashed files, duplicate manifest entries, or hash mismatches).
  2. Strict AST hygiene audit (0 float literals, 0 '/' operators, 0 assert statements)
     on all ten pure-Python standard-library verifiers, plus 0 '//' operators on the
     three Category IX & X verifiers.
  3. Live execution under `python3 -B -O -W error` of all ten verifiers (45 sections), enforcing
     exit code 0, empty stderr, AND explicit completion markers in stdout:
     - verifiers/verify_tet4_oct6_exact_stability_barrier.py
     - verifiers/verify_twosided_and_threecut_refutations.py
     - verifiers/verify_ss_tripartite_obstructions.py
     - verifiers/verify_classic_and_finite_barriers.py
     - verifiers/verify_d7_d8_3body_barrier.py
     - verifiers/verify_d7_all_k_copositivity_barrier.py
     - verifiers/verify_harborth_barriers_cat8.py
     - verifiers/verify_harborth_barriers_cat9.py
     - verifiers/verify_direction6_geodesic_gmatrix_barrier.py
     - verifiers/verify_harborth_barriers_cat10.py

Usage:
    python3 -B -O run_all_barrier_atlas.py
"""

import ast
import hashlib
import os
import subprocess
import sys
import time

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
VER_DIR = os.path.join(SCRIPT_DIR, "verifiers")

VERIFIERS = [
    (
        "One-sided stability barrier (Tet(4)+weighted Oct(6))",
        "verify_tet4_oct6_exact_stability_barrier.py",
        "ALL 4 SECTIONS PASSED 100%",
    ),
    (
        "Two-sided bipartite & three-cut rigidity refutations",
        "verify_twosided_and_threecut_refutations.py",
        "ALL TWO-SIDED & THREE-CUT REFUTATION SECTIONS PASSED 100%",
    ),
    (
        "Coupled 3-axis, F_2/char-0 I_strong & rotation-interleaving barriers",
        "verify_ss_tripartite_obstructions.py",
        "ALL 4 TRIPARTITE EDGE-CHAIN OBSTRUCTION SECTIONS PASSED 100%.",
    ),
    (
        "Classic, K_{4,4,7}, K_{4,5,5}, k-edge, 2-page, rerouting & deletion-LP barriers",
        "verify_classic_and_finite_barriers.py",
        "ALL 7 CLASSIC & FINITE BARRIER SECTIONS PASSED 100%",
    ),
    (
        "Exact 3-body (K_{3,7} & K_{3,8}) Woodall copositivity barriers (846 Euler V-E+F==2 drawings)",
        "verify_d7_d8_3body_barrier.py",
        "ALL 4 3-BODY BARRIER SECTIONS PASSED 100%",
    ),
    (
        "All-finite-k two-sided F_2 copositivity barrier on K_{7,n} (incl. pure-Python LRAT checks)",
        "verify_d7_all_k_copositivity_barrier.py",
        "ALL 6 SECTIONS PASSED 100%",
    ),
    (
        "Category VIII barriers (odd K_{4,4,2r+1} rank-1, Path A Witt, Path C 9-block/Hankel, Q_k antipodal)",
        "verify_harborth_barriers_cat8.py",
        "ALL 4 CATEGORY VIII BARRIER SECTIONS PASSED 100%",
    ),
    (
        "Category IX barriers IX.1/2/3/5/6 (real P^2*Delta SDP, raw JRC, l=3 gap/dual routing, char-2 embedding/tau_D, Felsner)",
        "verify_harborth_barriers_cat9.py",
        "ALL 5 CATEGORY IX BARRIER SECTIONS PASSED 100%",
    ),
    (
        "Category IX barrier IX.4 (geodesic 3-colored Streltsova-Wagner g-matrix barrier, 8 exact-Q LP primal witnesses)",
        "verify_direction6_geodesic_gmatrix_barrier.py",
        "ALL 5 GEODESIC g-MATRIX BARRIER SECTIONS PASSED 100%",
    ),
    (
        "Category X barriers X.1-X.4 (4/9 Tutte-Wu packing, S_hat rigidity, Harborth parity +0 ILP, 3-hole blowup & sum E=sum F>0)",
        "verify_harborth_barriers_cat10.py",
        "ALL 4 CATEGORY X STRUCTURAL BARRIERS (X.1-X.4) VERIFIED 100% EXACTLY!",
    ),
]

ZERO_FLOORDIV_VERIFIERS = {
    "verify_harborth_barriers_cat9.py",
    "verify_direction6_geodesic_gmatrix_barrier.py",
    "verify_harborth_barriers_cat10.py",
}


def require(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            chunk = f.read(1 << 20)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def collect_disk_inventory():
    inv = set()
    for dirpath, dirnames, filenames in os.walk(SCRIPT_DIR):
        dirnames[:] = [d for d in dirnames if d != ".git"]
        require(
            "__pycache__" not in dirnames,
            f"Unexpected __pycache__ directory in release tree: {os.path.relpath(os.path.join(dirpath, '__pycache__'), SCRIPT_DIR)}",
        )
        for fn in filenames:
            require(
                fn != ".DS_Store" and not fn.endswith(".pyc"),
                f"Unexpected cache/metadata file in release tree: {os.path.relpath(os.path.join(dirpath, fn), SCRIPT_DIR)}",
            )
            rel = os.path.relpath(os.path.join(dirpath, fn), SCRIPT_DIR).replace(os.sep, "/")
            if rel == "SHA256SUMS":
                continue
            inv.add(rel)
    return inv


def verify_sha256sums():
    sums_path = os.path.join(SCRIPT_DIR, "SHA256SUMS")
    require(os.path.exists(sums_path), "Missing SHA256SUMS manifest")
    seen = {}
    with open(sums_path, "r", encoding="utf-8") as f:
        for lineno, raw in enumerate(f, 1):
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split(None, 1)
            require(len(parts) == 2, f"Malformed SHA256SUMS line {lineno}: {line}")
            expected_hex, rel_name = parts[0], parts[1].lstrip("*")
            require(rel_name not in seen, f"Duplicate entry in SHA256SUMS: {rel_name}")
            seen[rel_name] = expected_hex

    disk_files = collect_disk_inventory()
    missing_from_manifest = sorted(disk_files - set(seen.keys()))
    extra_in_manifest = sorted(set(seen.keys()) - disk_files)
    require(not missing_from_manifest, f"Files on disk missing from SHA256SUMS: {missing_from_manifest}")
    require(not extra_in_manifest, f"Entries in SHA256SUMS missing from disk: {extra_in_manifest}")

    for rel_name in sorted(seen.keys()):
        fpath = os.path.join(SCRIPT_DIR, rel_name)
        actual_hex = sha256_file(fpath)
        require(actual_hex == seen[rel_name], f"SHA-256 mismatch for {rel_name}")

    require(len(seen) == len(disk_files) and len(seen) > 0, "Empty or incomplete SHA256SUMS manifest")
    return len(seen)


def audit_ast(path):
    with open(path, "r", encoding="utf-8") as f:
        tree = ast.parse(f.read(), filename=path)
    floats = sum(isinstance(n, ast.Constant) and isinstance(n.value, float) for n in ast.walk(tree))
    divs = sum(isinstance(n, ast.Div) for n in ast.walk(tree))
    floordivs = sum(isinstance(n, ast.FloorDiv) for n in ast.walk(tree))
    asserts = sum(isinstance(n, ast.Assert) for n in ast.walk(tree))
    fname = os.path.basename(path)
    require(
        floats == 0 and divs == 0 and asserts == 0,
        f"AST hygiene failure in {fname}: floats={floats}, div={divs}, assert={asserts}",
    )
    if fname in ZERO_FLOORDIV_VERIFIERS:
        require(
            floordivs == 0,
            f"AST strict hygiene failure in {fname}: floordiv={floordivs}",
        )


def main():
    require(
        sys.version_info >= (3, 10),
        f"Python 3.10+ is required for the full 10-verifier suite (found {sys.version.split()[0]}; legacy verifier uses int.bit_count()).",
    )
    t0 = time.time()
    print("=" * 92, flush=True)
    print("HARBORTH BARRIER ATLAS (v5.0.0) — STANDALONE PURE-PYTHON VERIFICATION SUITE", flush=True)
    print(f"Python: {sys.version.split()[0]} | Flags: -B -O -W error | Zero NumPy / Zero Floats / Zero Asserts", flush=True)
    print("=" * 92, flush=True)

    n_digests = verify_sha256sums()
    print(f"[SHA256SUMS] Verified exact inventory: {n_digests}/{n_digests} unique repository file digests OK.", flush=True)

    for _, fname, _ in VERIFIERS:
        audit_ast(os.path.join(VER_DIR, fname))
    print(f"[AST AUDIT]  All {len(VERIFIERS)}/{len(VERIFIERS)} verifiers clean (floats=0, '/'=0, assert=0; Cat IX & X '//'=0).\n", flush=True)

    for idx, (label, fname, marker) in enumerate(VERIFIERS, 1):
        print(f"[{idx}/{len(VERIFIERS)}] Running {fname} ({label}) ...", flush=True)
        ts = time.time()
        proc = subprocess.run(
            [sys.executable, "-B", "-O", "-W", "error", os.path.join(VER_DIR, fname)],
            cwd=SCRIPT_DIR,
            capture_output=True,
            text=True,
        )
        if proc.returncode != 0 or proc.stderr != "":
            if proc.stdout:
                print(proc.stdout, flush=True)
            if proc.stderr:
                print(proc.stderr, file=sys.stderr, flush=True)
            raise RuntimeError(f"FAILED {fname} (exit {proc.returncode})")
        require(marker in proc.stdout, f"Missing completion marker {marker!r} in stdout of {fname}")
        print(proc.stdout.rstrip(), flush=True)
        print(f"      -> Passed in {time.time() - ts:.2f}s\n", flush=True)

    print("=" * 92, flush=True)
    print(f"ALL {len(VERIFIERS)}/{len(VERIFIERS)} VERIFIERS + EXACT SHA256SUMS + AST AUDIT PASSED in {time.time() - t0:.2f}s!", flush=True)
    print("=" * 92, flush=True)


if __name__ == "__main__":
    main()
