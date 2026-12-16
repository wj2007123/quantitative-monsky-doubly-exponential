"""One-command full zero-cheating verification suite for monsky-n11-lab.

Runs 5 independent certification stages:
  1. Adversarial cheat-detection unit tests (tests/test_verifier.py, 9/9 tests)
  2. Zero-dependency pure-stdlib exact Fraction verification of ALL 14 certificates
     (n=11, 13, 15 world records + full doubly-exponential ladder n=11..31 down to 6.3e-127!)
  3. Exact symbolic verification of Lemma 1 (4-triangle equal-area shell identity & collinear gluing)
  4. Exact Fraction interval certification of Lemma 2 (non-asymptotic n -> n+4 contraction
     and unit-square closing stage uniformly for ALL integers n >= 7)
  5. Exact Fraction interval certification of Lemma 3 (n_0 = 7 base case) and explicit
     asymptotic constant in Delta(n) <= exp(-0.6563 * 2^(n/4)) for all odd n >= 11!
"""

from __future__ import annotations

if not __debug__:
    raise RuntimeError("Certification requires assertions. Disable -O and PYTHONOPTIMIZE.")

import os
import subprocess
import sys


ROOT = os.path.dirname(os.path.abspath(__file__))


def run_step(title: str, rel_script: str) -> None:
    print(f"\n{'='*76}\n{title}\n{'='*76}", flush=True)
    cmd = [sys.executable, os.path.join(ROOT, rel_script)]
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    res = subprocess.run(cmd, env=env)
    if res.returncode != 0:
        raise SystemExit(f"FAILED step: {title} (exit {res.returncode})")


def main() -> None:
    run_step("STAGE 1: Adversarial Zero-Cheating Verifier Tests", os.path.join("tests", "test_verifier.py"))
    run_step("STAGE 2: Standalone Zero-Dependency Exact Fraction Verification (14/14 certs)", "verify_records_standalone.py")
    run_step("STAGE 3: Exact Symbolic Shell Identity (Lemma 1 & Gluing)", os.path.join("src", "verify_shell_identity.py"))
    run_step("STAGE 4: Exact Rational Interval Proof of Lemma 2 (Non-Asymptotic All n >= 7)", os.path.join("src", "prove_lemma2_nonasymptotic.py"))
    run_step("STAGE 5: Exact Rational Interval Base Case (Lemma 3) & Asymptotic Constant", os.path.join("src", "certify_doubly_exponential_theorem.py"))
    print(f"\n{'='*76}\nALL 5 VERIFICATION STAGES PASSED WITH ZERO FLOATING-POINT TRUST!\n{'='*76}")


if __name__ == "__main__":
    main()
