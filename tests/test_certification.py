"""Regression checks for issue #1. Run from the repository root with unittest."""

import json
import subprocess
import sys
import unittest
from fractions import Fraction
from pathlib import Path

import sympy as sp

from src.certify_doubly_exponential_theorem import recurrence_lower_bound
from src.prove_lemma2_nonasymptotic import poly_to_terms
from verify_records_standalone import verify_ladder, verify_record

ROOT = Path(__file__).resolve().parents[1]


class CertificateTests(unittest.TestCase):
    def test_signed_rational_coefficients(self):
        x = sp.Symbol("x")
        terms = poly_to_terms((x**2 - 45 * x + 4) / 8, [x])
        self.assertEqual(
            dict(terms),
            {(2,): Fraction(1, 8), (1,): Fraction(-45, 8), (0,): Fraction(1, 2)},
        )

    def test_radius_affects_claim(self):
        target = 512 * Fraction("0.6563") ** 4
        self.assertLess(recurrence_lower_bound(Fraction(1, 500)) ** 4, target)
        self.assertGreater(recurrence_lower_bound(Fraction(1, 501)) ** 4, target)

    def test_disabled_assertions_fail_closed(self):
        for script in (
            "verify_records_standalone.py",
            "verify_all.py",
            "src/verify_shell_identity.py",
            "src/prove_lemma2_nonasymptotic.py",
            "src/certify_doubly_exponential_theorem.py",
        ):
            with self.subTest(script=script):
                proc = subprocess.run(
                    [sys.executable, "-O", str(ROOT / script)],
                    check=False,
                    capture_output=True,
                    text=True,
                )
                self.assertNotEqual(proc.returncode, 0)
                self.assertIn("requires assertions", proc.stderr)

    def test_manifest_and_ranges(self):
        records = json.loads(
            (ROOT / "results/DOUBLY_EXPONENTIAL_LADDER_CERTIFIED.json").read_text()
        )
        for invalid in ([], records[:-1], [records[0]] + records[:-1]):
            with self.assertRaises(ValueError):
                verify_ladder(invalid)
        runner = json.loads((ROOT / "results/RUNNERUP_n11_CERTIFIED.json").read_text())
        self.assertTrue(verify_record(runner)[0])
        with self.assertRaisesRegex(AssertionError, "benchmark"):
            verify_ladder([runner] + records[1:])

    def test_duplicate_half_square(self):
        record = {
            "n": 2,
            "N": 4,
            "nodes": [{"kind": "corner"}] * 4,
            "triangles": [[0, 1, 2]] * 2,
            "u_fraction": [],
        }
        with self.assertRaisesRegex(AssertionError, "overlap"):
            verify_record(record)
