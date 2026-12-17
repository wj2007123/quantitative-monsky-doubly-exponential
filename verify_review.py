"""Reproduce the two evidence sets in a temporary directory, never in the checkout."""
import json
import os
import shutil
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path

BASE = Path(__file__).resolve().parent
GENERATED = ("DOUBLY_EXPONENTIAL_THEOREM_CERT.json", "LEMMA2_NONASYMPTOTIC_CERT.json")

def check(ok, label):
    if not ok:
        raise ValueError(label)

def read(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))

def cross_checks(directory):
    output = directory / "results"
    for name in GENERATED:
        check(read(output / name) == read(BASE / "results" / name), "Mismatched certificate " + name)
    cert = read(output / GENERATED[0])
    check(cert["base_case"]["eps_7"] == "1/501", "wrong radius")
    check(F(cert["normalized_log_lower_bound"]) > F("3.12379"), "log lower bound")
    b = read(output / GENERATED[1])["certified_bounds"]
    limits = {
        "G1_lo_max": (None, "-.994"), "G1_hi_min": (".993", None),
        "G2_lo_max": (None, "-1000"), "G2_hi_min": ("120", None),
        "dG1_ddw_min": ("44", None), "detJ_min": ("10000000", None),
        "max_abs_beta_over_eps_n": (None,".01"),
        "max_abs_alpha_next_over_eps_next": (None,".954"),
        "max_abs_fprime_next": (None,".032"), "max_abs_tilde_alpha": (None,".004"),
        "max_abs_tilde_beta": (None,".001"), "closing_R_over_n_eps2_max": (None,"1/30")
    }
    for name,(lo,hi) in limits.items():
        x = F(b[name])
        check((lo is None or x>F(lo)) and (hi is None or x<F(hi)), name)
    check(F(11,7)**3 * F(7,10)**2 / 45 < F(".05"), "smallness")
    raw = [read(output / f"CHAMPION_n{n}_CERTIFIED.json") for n in (11,13,15)]
    raw += read(output / "DOUBLY_EXPONENTIAL_LADDER_CERTIFIED.json")
    stripped = [{key: rec[key] for key in ("n","nodes","triangles","u_fraction")} for rec in raw]
    check(stripped == read(directory / "paper/dissections.json"), "Input datasets disagree")
    print("PASS: regenerated JSON, Appendix A bounds, 14 cross-matched inputs.", flush=True)

def main():
    if not __debug__:
        raise RuntimeError("Do not disable assertions in the interval proof.")
    with tempfile.TemporaryDirectory(prefix="monsky-review-") as tmp:
        d = Path(tmp)
        for folder in ("paper","audit","src","results","tests"):
            shutil.copytree(BASE / folder, d / folder, ignore=shutil.ignore_patterns("__pycache__","*.pyc"))
        for name in ("verify_all.py","verify_records_standalone.py"):
            shutil.copyfile(BASE / name, d / name)
        for name in GENERATED:
            (d / "results" / name).unlink()
        commands = [
            ["verify_all.py"],
            ["-m","unittest","discover","-s","tests","-p","test_certification.py"],
            ["audit/run.py"],
            ["paper/check.py"],
            ["paper/identities.py"],
            ["paper/test_examples.py"],
            ["-O","paper/check.py"],
            ["-O","paper/test_examples.py"]
        ]
        for args in commands:
            print("\n>>> python", *args, flush=True)
            subprocess.run([sys.executable, "-B", *args], cwd=d, check=True,
                           env=dict(os.environ, PYTHONUTF8="1", PYTHONDONTWRITEBYTECODE="1"))
        cross_checks(d)
    print("PASS: all review checks. The analytic proof still requires mathematical review.")

if __name__ == "__main__":
    main()
