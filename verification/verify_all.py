#!/usr/bin/env python3
"""End-to-end verification suite (standard library only):
  1. Exact algebraic proof for G(3, R^9) [Cohn (9, 3, 63)] over Q(sqrt(2), sqrt(3), sqrt(5)).
  2. Exact core + 200-bit outward-rounded interval Newton-Kantorovich proof for
     G(3, R^8) [Cohn (8, 3, 40)].
  3. Exact symbolic + 200-bit outward-rounded interval proof for
     G(2, R^12) [Cohn (12, 2, 84)].
  4. Exact rational verification of all 90 decimal packing files in packings/ against
     data/new_records.csv baselines (86 substantial >= 1e-5 + 4 marginal < 1e-5).
  5. Hostile negative controls across every verifier (idempotence corruption, distance
     violation, NK contraction failure, wrong phase in Z_13 construction, coordinate
     perturbation, truncated file, duplicate subspace, and rank-deficient frame).

Run from repository root:
  python3 verification/verify_all.py
"""
import copy
import csv
import json
import os
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import verify_packing as vp
import verify_proof_G8_3_N40 as v8
import verify_proof_G9_3_N63 as v9
import verify_proof_G12_2_N84 as v12


def _check_one_cell(row):
    m = int(row["m"])
    n = int(row["n"])
    N = int(row["N"])
    path = os.path.join(REPO_ROOT, row["witness_path"])
    d2, i, j = vp.verify(m, n, N, path)
    floored = vp.floor_dec(d2, 14)
    claimed = row["new_d2_lower_bound"]
    baseline = F(row["best_public_d2"])
    if floored != claimed:
        raise ValueError(f"({m},{n},{N}): floored {floored} != CSV {claimed}")
    if not (d2 > baseline):
        raise ValueError(f"({m},{n},{N}): {floored} does not beat baseline {row['best_public_d2']}")
    return (m, n, N, floored, j, i, row["tier"])


def run_negative_controls():
    print("\n=== 5. Hostile Negative Controls ===")
    passed = 0

    # Control 1: Corrupted diagonal entry in G(3, R^9) N=63 certificate
    cert9_path = os.path.join(REPO_ROOT, "certificates", "G9_3_N63_exact_projectors.json")
    with open(cert9_path, "r", encoding="utf-8") as fh:
        c9 = json.load(fh)
    bad9a = copy.deepcopy(c9)
    bad9a["projectors_times_96"][5][0][0][0] += 1
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as tf:
        json.dump(bad9a, tf)
        p = tf.name
    try:
        try:
            v9.verify_certificate(p)
            raise RuntimeError("Control 1 FAILED: corrupted G(3,R^9) idempotence was accepted")
        except ValueError as exc:
            print(f"  [PASS] Control 1 rejected corrupted G(3,R^9) idempotence: {exc}")
            passed += 1
    finally:
        os.unlink(p)

    # Control 2: Duplicated projector in G(3, R^9) N=63 certificate
    bad9b = copy.deepcopy(c9)
    bad9b["projectors_times_96"][7] = copy.deepcopy(bad9b["projectors_times_96"][6])
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as tf:
        json.dump(bad9b, tf)
        p = tf.name
    try:
        try:
            v9.verify_certificate(p)
            raise RuntimeError("Control 2 FAILED: duplicate G(3,R^9) projector was accepted")
        except ValueError as exc:
            print(f"  [PASS] Control 2 rejected duplicate G(3,R^9) projector: {exc}")
            passed += 1
    finally:
        os.unlink(p)

    # Control 3: Perturbed subspace center in G(3, R^8) N=40 NK certificate
    cert8_path = os.path.join(REPO_ROOT, "certificates", "G8_3_N40_certificate.json")
    with open(cert8_path, "r", encoding="utf-8") as fh:
        c8 = json.load(fh)
    bad8 = copy.deepcopy(c8)
    orig_val = F(bad8["subspaces"][7]["A"][0][0])
    bad8["subspaces"][7]["A"][0][0] = str(orig_val + F(1, 10 ** 6))
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as tf:
        json.dump(bad8, tf)
        p = tf.name
    try:
        try:
            v8.verify_certificate(p)
            raise RuntimeError("Control 3 FAILED: perturbed G(3,R^8) NK center was accepted")
        except ValueError as exc:
            print(f"  [PASS] Control 3 rejected perturbed G(3,R^8) NK box: {exc}")
            passed += 1
    finally:
        os.unlink(p)

    # Control 4: Wrong odd phase in G(2, R^12) N=84 construction
    try:
        v12.verify_construction(q1=(F(-187, 205), F(-84, 205)), q2=v12.Q2)
        raise RuntimeError("Control 4 FAILED: wrong phase in G(2,R^12) was accepted")
    except ValueError as exc:
        print(f"  [PASS] Control 4 rejected wrong phase in G(2,R^12): {exc}")
        passed += 1

    # Control 5: Perturbed coordinate in decimal witness (5, 2, 32) drops below baseline
    p5232 = os.path.join(REPO_ROOT, "packings", "5-2-32.txt")
    with open(p5232, "r", encoding="utf-8") as fh:
        lines = [ln.strip() for ln in fh if ln.strip()]
    pert = list(lines)
    vals = [F(x.strip()) for x in pert[24].split(",")]
    vals[0] += F(1, 10 ** 5)
    pert[24] = ",".join(str(float(x)) for x in vals)
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as tf:
        tf.write("\n".join(pert) + "\n")
        p = tf.name
    try:
        d2_bad, _, _ = vp.verify(5, 2, 32, p)
        if not (d2_bad < F("1.07716549348")):
            raise ValueError("Control 5 FAILED: perturbed (5,2,32) still beat baseline")
        print(
            f"  [PASS] Control 5 rejected perturbed (5,2,32): d^2 = {vp.floor_dec(d2_bad, 14)} < baseline"
        )
        passed += 1
    finally:
        os.unlink(p)

    # Control 6: Truncated witness file
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as tf:
        tf.write("\n".join(lines[:30]) + "\n")
        p = tf.name
    try:
        try:
            vp.verify(5, 2, 32, p)
            raise RuntimeError("Control 6 FAILED: truncated witness was accepted")
        except ValueError as exc:
            print(f"  [PASS] Control 6 rejected truncated witness: {exc}")
            passed += 1
    finally:
        os.unlink(p)

    # Control 7: Duplicate subspace produces d^2 = 0
    dup = list(lines)
    dup[2] = dup[0]
    dup[3] = dup[1]
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as tf:
        tf.write("\n".join(dup) + "\n")
        p = tf.name
    try:
        d2_dup, _, _ = vp.verify(5, 2, 32, p)
        if d2_dup != 0:
            raise ValueError("Control 7 FAILED: duplicate subspace did not give d^2 = 0")
        print("  [PASS] Control 7 detected duplicate subspace: exact d^2 = 0")
        passed += 1
    finally:
        os.unlink(p)

    # Control 8: Rank-deficient frame (repeated basis row)
    rdef = list(lines)
    rdef[1] = rdef[0]
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as tf:
        tf.write("\n".join(rdef) + "\n")
        p = tf.name
    try:
        try:
            vp.verify(5, 2, 32, p)
            raise RuntimeError("Control 8 FAILED: rank-deficient subspace was accepted")
        except ValueError as exc:
            print(f"  [PASS] Control 8 rejected rank-deficient frame: {exc}")
            passed += 1
    finally:
        os.unlink(p)

    print(f"All {passed}/8 hostile negative controls PASSED.")


def main():
    print("=== 1. Exact Proof: G(3, R^9) [Cohn (9, 3, 63)] ===")
    v9.verify_certificate(
        os.path.join(REPO_ROOT, "certificates", "G9_3_N63_exact_projectors.json")
    )

    print("\n=== 2. Computer-Assisted Proof: G(3, R^8) [Cohn (8, 3, 40)] ===")
    v8.verify_certificate(
        os.path.join(REPO_ROOT, "certificates", "G8_3_N40_certificate.json")
    )

    print("\n=== 3. Exact + Outward-Rounded Interval Proof: G(2, R^12) [Cohn (12, 2, 84)] ===")
    v12.verify_construction()

    print("\n=== 4. Exact Rational Verification of All 90 Decimal Witnesses ===")
    csv_path = os.path.join(REPO_ROOT, "data", "new_records.csv")
    with open(csv_path, "r", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    if len(rows) != 90:
        raise ValueError(f"expected 90 rows, found {len(rows)}")

    workers = min(8, os.cpu_count() or 1)
    with ProcessPoolExecutor(max_workers=workers) as ex:
        results = list(ex.map(_check_one_cell, rows))

    subst = sum(1 for r in results if r[6] != "marginal_lt_1e-5")
    marg = sum(1 for r in results if r[6] == "marginal_lt_1e-5")
    print(
        f"ACCEPT: verified {len(results)}/90 decimal witnesses in exact rational arithmetic "
        f"({subst} substantial >= 1e-5, {marg} archived marginal < 1e-5)."
    )

    run_negative_controls()
    print("\nALL VERIFICATIONS AND NEGATIVE CONTROLS PASSED.")


if __name__ == "__main__":
    main()
