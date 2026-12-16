"""Generate all publication-quality SVG + PNG figures for monsky-n11-lab."""

from __future__ import annotations

import json
import os
import sys

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

from src.plot_champions_and_scaling import (
    plot_dissection_from_cert,
    plot_doubly_exponential_scaling,
    plot_spiral_mechanism_schematic,
)


RESULTS_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results")
FIG_DIR = os.path.join(RESULTS_DIR, "figures")


def main():
    os.makedirs(FIG_DIR, exist_ok=True)

    # 1. Global n=11 champion (5.682e-8)
    with open(os.path.join(RESULTS_DIR, "CHAMPION_n11_CERTIFIED.json"), "r", encoding="utf-8") as f:
        c11 = json.load(f)
    plot_dissection_from_cert(
        c11,
        os.path.join(FIG_DIR, "champion_n11"),
        title=r"$n = 11$ World Record Champion (`cpp11_N11_B6_t3_g5229_0`)",
        subtitle=r"Certified $R = 5.68225 \times 10^{-8}$ ($73.1\times$ better than Mansow 2003) | $N=11, B=6, t=3, j=2$ | $6H + 5L$",
    )
    print("Generated champion_n11.{png,svg}")

    # 2. n=11 runner-up (1.280e-7, seed of n=15 & n=31!)
    with open(os.path.join(RESULTS_DIR, "RUNNERUP_n11_CERTIFIED.json"), "r", encoding="utf-8") as f:
        c11_2 = json.load(f)
    plot_dissection_from_cert(
        c11_2,
        os.path.join(FIG_DIR, "runnerup_n11"),
        title=r"$n = 11$ Runner-Up Primitive (`cpp11_N11_B7_t2_g1610_0`, Seed for $n=15..31$)",
        subtitle=r"Certified $R = 1.27983 \times 10^{-7}$ ($32.4\times$ better than Mansow 2003) | $N=11, B=7, t=2, j=2$ | $6H + 5L$",
    )
    print("Generated runnerup_n11.{png,svg}")

    # 3. Global n=13 champion (3.595e-9)
    with open(os.path.join(RESULTS_DIR, "CHAMPION_n13_CERTIFIED.json"), "r", encoding="utf-8") as f:
        c13 = json.load(f)
    plot_dissection_from_cert(
        c13,
        os.path.join(FIG_DIR, "champion_n13"),
        title=r"$n = 13$ World Record Champion (`n13_primB_g4299_plus4L`)",
        subtitle=r"Certified $R = 3.59518 \times 10^{-9}$ ($977\times$ better than $3.513 \times 10^{-6}$) | $n=9$ Prim. B + 4-tri $+--+$ shell",
        highlight_shell_tris=4,
    )
    print("Generated champion_n13.{png,svg}")

    # 4. Global n=15 champion (7.940e-12)
    with open(os.path.join(RESULTS_DIR, "CHAMPION_n15_CERTIFIED.json"), "r", encoding="utf-8") as f:
        c15 = json.load(f)
    plot_dissection_from_cert(
        c15,
        os.path.join(FIG_DIR, "champion_n15"),
        title=r"$n = 15$ World Record Champion (`n15_n11_1p28e-7_plus4T`)",
        subtitle=r"Certified $R = 7.93953 \times 10^{-12}$ ($133,182\times$ better than LRZ 2020) | $n=11$ Prim. + 4-tri $+--+$ shell",
        highlight_shell_tris=4,
    )
    print("Generated champion_n15.{png,svg}")

    # 5. Doubly-exponential scaling chart
    with open(os.path.join(RESULTS_DIR, "DOUBLY_EXPONENTIAL_LADDER_CERTIFIED.json"), "r", encoding="utf-8") as f:
        ladder = json.load(f)
    plot_doubly_exponential_scaling(ladder, os.path.join(FIG_DIR, "doubly_exponential_scaling"))
    print("Generated doubly_exponential_scaling.{png,svg}")

    # 6. Mechanism schematic
    plot_spiral_mechanism_schematic(os.path.join(FIG_DIR, "spiral_mechanism_schematic"))
    print("Generated spiral_mechanism_schematic.{png,svg}")


if __name__ == "__main__":
    main()
