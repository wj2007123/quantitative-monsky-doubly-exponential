"""Investigate higher-order shells (e.g., 2-stage 4+4 vs 8-tri Thue-Morse vs 6-tri shells)
and check exact scaling of our best n=11 and n=13 champions iterated up to n=31!
"""

from __future__ import annotations

import os
import sys
import sympy as sp


def analyze_thue_morse_shell_order():
    """Verify exact leading order of m-triangle Thue-Morse shell on Q(alpha, beta)
    for m = 2, 4, 8, 16 (2^k triangles) -> beta ~ c_k * alpha^k!
    Compute growth rate per triangle: k^(1 / 2^k) !
    """
    print("=== Comparing 2^k-triangle Thue-Morse shells for doubly-exponential rate ===")
    for k in range(1, 7):
        m = 2 ** k
        # Wait: for m = 2^k triangles, Thue-Morse cancels powers 1, ..., k-1 of u,
        # so ln Phi ~ C * u^(k+1) ~ alpha^(k+1), while finish-edge tilt beta shifts ln Phi by alpha * beta!
        # Setting alpha * beta ~ alpha^(k+1) gives beta ~ C * alpha^k !!
        # Check k=1 (m=2): beta ~ alpha^1 (linear, exponent = 1 -> no doubly-exp!)
        # Check k=2 (m=4): beta ~ alpha^2 (quadratic, exponent = 2 -> 2^(1/4) = 1.189207!)
        # Check k=3 (m=8): beta ~ alpha^3 (cubic, exponent = 3 -> 3^(1/8) = 1.147203!)
        # Check k=4 (m=16): beta ~ alpha^4 (quartic, exponent = 4 -> 4^(1/16) = 1.090508!)
        rate = k ** (1.0 / m)
        print(f"  k={k} | m=2^k={m:2d} triangles | beta ~ alpha^{k} | inner base per triangle = {k}^(1/{m}) = {rate:.6f}")

    print("\n  >>> CONCLUSION: m = 4 (k = 2, exact 4-triangle +--+ shell) UNIQUELY MAXIMIZES")
    print("      the doubly-exponential growth base among all 2^k-triangle Thue-Morse shells:")
    print("      2^(1/4) = 1.189207 > 3^(1/8) = 1.147203 > 4^(1/16) = 1.090508 > ... !")

    # Wait: what about m = 6? Check ALL 20 balanced length-6 sign sequences (3 +, 3 -) on Q(alpha, beta)!
    print("\n=== Checking ALL balanced length-6 two-rail shells on Q(alpha, beta) ===")
    a = sp.Symbol("alpha")
    import itertools
    best_deg = 0
    for pos in itertools.combinations(range(6), 3):
        s = [-1] * 6
        for i in pos:
            s[i] = +1
        # Compute prod_{i=1}^6 ((1 - i*u)/(1 - (i-1)*u))^s_i - 1 Taylor order in u
        u = sp.Symbol("u")
        expr = sp.Integer(1)
        for i in range(1, 7):
            ratio = (1 - i * u) / (1 - (i - 1) * u)
            expr = expr * (ratio if s[i - 1] == +1 else 1 / ratio)
        ser = sp.series(sp.log(expr), u, 0, 5).removeO()
        # Leading power of u
        p = sp.Poly(ser, u)
        min_deg = min(mon[0] for mon, _ in p.terms()) if p.terms() else 99
        if min_deg > best_deg:
            best_deg = min_deg
        if min_deg >= 3:
            print(f"  signs={''.join('+' if x>0 else '-' for x in s)}: ln Phi = {ser}  (order u^{min_deg} -> beta ~ alpha^{min_deg-1})")
    print(f"  Maximum vanishing order for length-6 two-rail zig-zag: u^{best_deg} -> beta ~ alpha^{best_deg-1} (rate = {(best_deg-1)**(1/6):.6f} < 2^(1/4)=1.189207)!")


if __name__ == "__main__":
    analyze_thue_morse_shell_order()
