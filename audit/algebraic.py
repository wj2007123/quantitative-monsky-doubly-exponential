"""Reconstruct the extra n=11 degree-ten example from its H/L word and polynomial.
Uses repository exact number field and geometry verification, not the missing optimizer."""

import json
import sys
from fractions import Fraction as Q
from pathlib import Path

import sympy as s

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from src.verifier import RealNumberField, verify_exact_algebraic

if not __debug__:
    raise RuntimeError("Assertions required")
r, e = s.symbols("r e")
data = json.loads(
    (ROOT / "results/EXACT_ALGEBRAIC_CERTIFICATE_n11_7plus4.json").read_text(
        encoding="utf-8"
    )
)
c = data["minimal_polynomial_asc"]
K = RealNumberField(c, *map(Q, data["isolating_interval"]))
assert K.degree == 10
word = "".join(data["area_pattern"])
assert word == "LHHLHHLHLLH"


def heights(x):
    return [(1 + (5 if i == "H" else -6) * x) / 11 for i in word]


a = heights(r)
f = 2 * (1 - sum(a[:4])) - e
g = (1 - f) * (1 - e - 2 * a[0]) - 2 * a[3] * (1 - e)
D = e - f + f**2 / (2 * a[4])
q = [D / 2 - sum(a[5 : 5 + i]) for i in range(7)]
h = f * q[1] * q[3] * q[6] - (f - 2 * a[4]) * q[0] * q[2] * q[5]
# Reduce the rail closure h modulo the quadratic shell equation g.
# The resulting linear remainder determines E in the isolated field.
rem = s.rem(s.together(h).as_numer_denom()[0], g, e, domain=s.QQ[r])


def val(p):
    pol = s.Poly(p, r, domain=s.QQ)
    return K.element([Q(int(x.p), int(x.q)) for x in reversed(pol.all_coeffs())])


poly = s.Poly(rem, e)
assert poly.degree() == 1
E = -val(poly.nth(0)) / val(poly.nth(1))
z = K.generator()
a = heights(z)
F = 2 * (1 - sum(a[:4])) - E
D = E - F + F * F / (2 * a[4])
q = [D / 2 - sum(a[5 : 5 + i]) for i in range(7)]
R = 1 - 2 * a[4] / F
Y = 2 * a[0] / (1 - E)
assert 0 < E < 1 and 0 < F < 1 and 0 < Y < 1 and 0 < R < 1
V = [
    (0, 0),
    (1, 0),
    (1, 1),
    (0, 1),
    (E, 0),
    (F, 1),
    (1, Q(1, 2)),
    (E + Y * (F - E), Y),
    (E + R * (F - E), R),
]
U = L = K.rational(1)
bottom = []
top = []
for i, sign in enumerate("+-+--+"):
    t = q[i + 1] / q[i]
    assert 0 < t < 1
    if sign == "+":
        U *= t
        top.append((D * (1 - U), U))
    else:
        L *= t
        bottom.append((D * (1 - L), 0))
assert top[-1] == V[8] and bottom[-1] == V[4]
V.extend(bottom[:2] + top[:2])
assert all(
    len(t) == 3 and all(type(i) == int and 0 <= i < len(V) for i in t)
    for t in data["triangles"]
)
report = verify_exact_algebraic(
    [[V[i] for i in t] for t in data["triangles"]], K, expected_n=11
)
assert (
    report.valid and report.certified and report.areas == a and report.area_range == z
)
print(report.summary())
