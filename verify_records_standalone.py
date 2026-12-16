"""ZERO-DEPENDENCY Standalone Exact Rational Verifier for monsky-n11-lab!

Uses ONLY Python 3's standard library (`json`, `os`, `math`, `fractions.Fraction`).
No numpy, no scipy, no sympy, no mpmath!

Independently verifies with 100% zero floating-point error:
  1. Global n = 11 champion (< 4.152e-6, Mansow 2003)
  2. Global n = 13 champion (< 3.513e-6, Thomas-inherited Mansow 2003)
  3. Global n = 15 champion (< 1.0574e-6, LRZ 2020 Table 2)
  4. Complete Doubly-Exponential Certified Ladder (n = 11 .. 31, down to < 6.296e-127)

Mathematical checks performed on EVERY dissection (exact Fraction arithmetic):
  - All vertices lie inside [0, 1]^2
  - Every triangle has strictly positive area (> 0)
  - Exact sum of all n triangle areas equals 1 (zero gap, zero excess)
  - Every pair of triangles (i < j) satisfies the exact 2D Minkowski Separating
    Axis Theorem (strictly disjoint interiors)
"""

from __future__ import annotations

if not __debug__:
    raise RuntimeError("Certification requires assertions. Disable -O and PYTHONOPTIMIZE.")

import json
import math
import os
from fractions import Fraction
from typing import Dict, List, Tuple


def orient2d(p: Tuple[Fraction, Fraction], q: Tuple[Fraction, Fraction], r: Tuple[Fraction, Fraction]) -> Fraction:
    return (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])


def disjoint_interiors_sat(
    t1: Tuple[Tuple[Fraction, Fraction], ...],
    t2: Tuple[Tuple[Fraction, Fraction], ...],
) -> bool:
    zero = Fraction(0)
    for i in range(3):
        p, q = t1[i], t1[(i + 1) % 3]
        if orient2d(p, q, t2[0]) <= zero and orient2d(p, q, t2[1]) <= zero and orient2d(p, q, t2[2]) <= zero:
            return True
    for i in range(3):
        p, q = t2[i], t2[(i + 1) % 3]
        if orient2d(p, q, t1[0]) <= zero and orient2d(p, q, t1[1]) <= zero and orient2d(p, q, t1[2]) <= zero:
            return True
    return False


def eval_coords_exact(nodes: List[Dict], u_frac: List[Fraction]) -> List[Tuple[Fraction, Fraction]]:
    zero, one = Fraction(0), Fraction(1)
    n_nodes = len(nodes)
    coords: List[Tuple[Fraction, Fraction]] = [
        (zero, zero), (one, zero), (one, one), (zero, one)
    ] + [(zero, zero)] * (n_nodes - 4)

    off = 0
    aff_entries = []
    known = {0, 1, 2, 3}
    for idx in range(4, n_nodes):
        nd = nodes[idx]
        if nd["kind"] == "free":
            coords[idx] = (u_frac[off], u_frac[off + 1])
            off += 2
            known.add(idx)
        elif nd["kind"] == "aff":
            aff_entries.append((idx, nd["a"], nd["b"], u_frac[off]))
            off += 1
        else:
            raise ValueError(f"Unknown node kind: {nd['kind']}")
    assert off == len(u_frac), f"Param length mismatch: {off} vs {len(u_frac)}"

    # Resolve acyclic affine nodes
    rem = list(aff_entries)
    while rem:
        progressed = False
        nxt_rem = []
        for idx, a, b, lam in rem:
            if a in known and b in known:
                om = one - lam
                coords[idx] = (
                    om * coords[a][0] + lam * coords[b][0],
                    om * coords[a][1] + lam * coords[b][1],
                )
                known.add(idx)
                progressed = True
            else:
                nxt_rem.append((idx, a, b, lam))
        rem = nxt_rem
        if not progressed:
            # Solve remaining cyclic block via exact Gauss-Jordan over Q
            m = len(rem)
            pos = {rem[k][0]: k for k in range(m)}
            aug = [[one if i == j else zero for j in range(m)] + [zero, zero] for i in range(m)]
            for r_i, (idx, a, b, lam) in enumerate(rem):
                om = one - lam
                if a in pos:
                    aug[r_i][pos[a]] -= om
                else:
                    aug[r_i][m] += om * coords[a][0]
                    aug[r_i][m + 1] += om * coords[a][1]
                if b in pos:
                    aug[r_i][pos[b]] -= lam
                else:
                    aug[r_i][m] += lam * coords[b][0]
                    aug[r_i][m + 1] += lam * coords[b][1]
            for col in range(m):
                piv = next(r for r in range(col, m) if aug[r][col] != zero)
                aug[col], aug[piv] = aug[piv], aug[col]
                pv = aug[col][col]
                aug[col] = [v / pv for v in aug[col]]
                for r in range(m):
                    if r != col and aug[r][col] != zero:
                        fac = aug[r][col]
                        aug[r] = [aug[r][c] - fac * aug[col][c] for c in range(m + 2)]
            for k, (idx, _, _, _) in enumerate(rem):
                coords[idx] = (aug[k][m], aug[k][m + 1])
            break
    return coords


def format_fraction_sci(f: Fraction) -> str:
    if f == 0:
        return "0"
    num, den = f.numerator, f.denominator
    sign = "-" if num < 0 else ""
    num = abs(num)
    # Compute base-10 exponent using integer bit/log10 length
    exp10 = int(math.floor(math.log10(num) - math.log10(den)))
    # Scale to 16 significant digits
    shift = 15 - exp10
    if shift >= 0:
        scaled = (num * (10 ** shift)) // den
    else:
        scaled = num // (den * (10 ** (-shift)))
    s = str(scaled)
    if len(s) > 16:
        exp10 += len(s) - 16
        s = s[:16]
    elif len(s) < 16:
        exp10 -= 16 - len(s)
        s = s.ljust(16, "0")
    return f"{sign}{s[0]}.{s[1:13]}e{exp10:+d}"


def verify_record(rec: Dict, benchmark_frac: Fraction | None = None) -> Tuple[bool, Fraction]:
    n = rec["n"]
    nodes = rec["nodes"]
    triangles = rec["triangles"]
    assert type(n) is int and n > 0
    assert len(nodes) == rec["N"] >= 4
    assert all(node["kind"] == "corner" for node in nodes[:4])
    assert all(isinstance(s, str) for s in rec["u_fraction"])
    for node in nodes[4:]:
        if node["kind"] == "aff":
            assert all(type(i) is int and 0 <= i < len(nodes) for i in (node["a"], node["b"]))
    u_frac = [Fraction(s) for s in rec["u_fraction"]]
    assert len(triangles) == n

    coords = eval_coords_exact(nodes, u_frac)
    zero, one, two = Fraction(0), Fraction(1), Fraction(2)

    # 1. Bounds check [0, 1]^2
    for v_i, (vx, vy) in enumerate(coords):
        assert zero <= vx <= one and zero <= vy <= one, f"Vertex {v_i} out of [0,1]^2"

    # 2. Positive areas & CCW normalization
    ccw_tris = []
    areas = []
    for t_i, (i, j, k) in enumerate(triangles):
        assert all(type(idx) is int and 0 <= idx < len(coords) for idx in (i, j, k))
        p0, p1, p2 = coords[i], coords[j], coords[k]
        da = orient2d(p0, p1, p2)
        assert da != zero, f"Triangle {t_i} is degenerate!"
        if da > zero:
            ccw_tris.append((p0, p1, p2))
            areas.append(da / two)
        else:
            ccw_tris.append((p0, p2, p1))
            areas.append((-da) / two)

    # 3. Exact area sum == 1
    area_sum = sum(areas, zero)
    assert area_sum == one, f"Area sum != 1: diff = {area_sum - one}"

    # 4. Exact pairwise SAT interior disjointness
    for i in range(n):
        for j in range(i + 1, n):
            assert disjoint_interiors_sat(ccw_tris[i], ccw_tris[j]), f"Triangles {i} and {j} overlap!"

    r_exact = max(areas) - min(areas)
    if benchmark_frac is not None:
        assert r_exact < benchmark_frac, f"Failed to beat benchmark: {r_exact} >= {benchmark_frac}"
    return True, r_exact


# Strict rational upper bounds, rounded upward from the exact ranges.
# Keep the manifest independent of self-reported JSON metadata.
RANGE_LIMITS = {
    11: Fraction("5.682252481212e-8"),
    13: Fraction("3.595180915977e-9"),
    15: Fraction("7.939526194178e-12"),
    17: Fraction("7.186796874762e-15"),
    19: Fraction("7.383125472266e-20"),
    21: Fraction("1.159523459118e-25"),
    23: Fraction("2.177731471393e-35"),
    25: Fraction("9.008757112265e-47"),
    27: Fraction("5.078575879615e-66"),
    29: Fraction("1.334448595834e-88"),
    31: Fraction("6.295566583640e-127"),
}


def verify_ladder(ladder):
    if [rec["n"] for rec in ladder] != list(RANGE_LIMITS):
        raise ValueError("Expected exactly one entry for every odd n from 11 to 31, in order")
    return [verify_record(rec, RANGE_LIMITS[rec["n"]])[1] for rec in ladder]


def main():
    base = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")

    print("=== ZERO-DEPENDENCY EXACT FRACTION VERIFICATION (Pure Python Stdlib) ===\n")
    benchmarks = [
        ("CHAMPION_n11_CERTIFIED.json", Fraction(4152, 10**9), "Mansow (2003) 4.152e-6"),
        ("CHAMPION_n13_CERTIFIED.json", Fraction(3513, 10**9), "Inherited Mansow 3.513e-6"),
        ("CHAMPION_n15_CERTIFIED.json", Fraction(10574, 10**10), "LRZ (2020) Table 2 1.0574e-6"),
    ]
    for n, (fname, bfrac, blabel) in zip((11, 13, 15), benchmarks):
        path = os.path.join(base, fname)
        with open(path, "r", encoding="utf-8") as f:
            rec = json.load(f)
        assert rec["n"] == n
        _, r_ex = verify_record(rec, min(bfrac, RANGE_LIMITS[n]))
        ratio = float(bfrac / r_ex)
        print(
            f"  [PASS | EXACT_RATIONAL] n={rec['n']:2d} | {rec['name']:30s} "
            f"| R = {format_fraction_sci(r_ex)} | {ratio:,.1f}x better than {blabel}"
        )

    print("\n=== FULL DOUBLY-EXPONENTIAL CERTIFIED LADDER (n = 11 .. 31) ===\n")
    ladder_path = os.path.join(base, "DOUBLY_EXPONENTIAL_LADDER_CERTIFIED.json")
    with open(ladder_path, "r", encoding="utf-8") as f:
        ladder = json.load(f)

    for rec, r_ex in zip(ladder, verify_ladder(ladder)):
        print(
            f"  [PASS | EXACT_RATIONAL] n={rec['n']:2d} | pairs={rec['n']*(rec['n']-1)//2:3d} "
            f"| {rec['name']:32s} | R = {format_fraction_sci(r_ex)}"
        )

    print(f"\nALL {len(benchmarks) + len(ladder)} EXACT RATIONAL CERTIFICATES VERIFIED WITH ZERO FLOATING-POINT TRUST!")


if __name__ == "__main__":
    main()
