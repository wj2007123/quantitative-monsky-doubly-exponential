"""No imports from repository. Exact rational polygon clipping."""

import json
from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

from sympy import Rational, eye, zeros

if not __debug__:
    raise RuntimeError("Assertions required")
D = Path(__file__).resolve().parents[1] / "results"


def coords(r):
    # Solve all affine constraints simultaneously, including cycles.
    ns = r["nodes"]
    n = len(ns)
    assert n == r["N"] and all(i["kind"] == "corner" for i in ns[:4])
    A = eye(n)
    B = zeros(n, 2)
    B[1, 0] = B[2, 0] = B[2, 1] = B[3, 1] = 1
    assert all(isinstance(t, str) for t in r["u_fraction"])
    u = iter(map(Rational, r["u_fraction"]))
    for i, node in enumerate(ns[4:], 4):
        x = next(u)
        if node["kind"] == "free":
            B[i, 0] = x
            B[i, 1] = next(u)
        else:
            assert node["kind"] == "aff" and 0 < x < 1
            j, k = node["a"], node["b"]
            assert 0 <= j < n and 0 <= k < n
            A[i, j] -= 1 - x
            A[i, k] -= x
    assert next(u, None) is None
    C = A.inv() * B
    assert A * C == B and all(0 <= v <= 1 for v in C)
    return [tuple(F(int(v.p), int(v.q)) for v in row) for row in C.tolist()]


def edges(p):
    return zip(p, p[1:] + p[:1])


def area2(p):
    return sum(x * v - u * y for (x, y), (u, v) in edges(p))


def side(edge, a):
    (x, y), (u, v) = edge
    return (u - x) * (a[1] - y) - (v - y) * (a[0] - x)


def clip(p, t):
    """Clip p to each left half-plane of the counterclockwise triangle t."""
    for edge in edges(t):
        out = []
        for a, b in edges(p):
            r, s = side(edge, a), side(edge, b)
            if r >= 0:
                out.append(a)
            if r * s < 0:
                out.append(tuple((r * d - s * c) / (r - s) for c, d in zip(a, b)))
        p = out
    return abs(area2(p)) / F(2)


def run(r, n):
    assert r["n"] == len(r["triangles"]) == n
    C = coords(r)
    T = []
    areas = []
    for t in r["triangles"]:
        assert len(t) == 3 and all(type(i) is int and 0 <= i < len(C) for i in t)
        p = [C[i] for i in t]
        d = area2(p)
        assert d != 0
        T.append(p if d > 0 else p[::-1])
        areas.append(abs(d) / 2)
    assert sum(areas) == 1
    for p, q in combinations(T, 2):
        assert clip(p, q) == 0
    R = max(areas) - min(areas)
    assert R > 0
    with localcontext() as ctx:
        ctx.prec = 22
        print(
            n,
            r["name"],
            "pairs",
            n * (n - 1) // 2,
            "distinct_areas",
            len(set(areas)),
            "R",
            Decimal(R.numerator) / R.denominator,
        )
    return tuple(sorted(tuple(sorted(t)) for t in T)), R


def load(x):
    return json.loads((D / x).read_text(encoding="utf-8"))


L = load("DOUBLY_EXPONENTIAL_LADDER_CERTIFIED.json")
assert [r["n"] for r in L] == list(range(11, 32, 2))
jobs = (
    [(load(f"CHAMPION_n{n}_CERTIFIED.json"), n) for n in (11, 13, 15)]
    + list(zip(L, range(11, 32, 2)))
    + [(load("RUNNERUP_n11_CERTIFIED.json"), 11)]
)
V = [run(*j) for j in jobs]
print(
    "default entries/pairs/unique geometries",
    14,
    sum(n * (n - 1) // 2 for r, n in jobs[:-1]),
    len({t for t, R in V[:-1]}),
)
print(
    "champion vs ladder (identical triangles, identical ranges)",
    [(V[i][0] == V[i + 3][0], V[i][1] == V[i + 3][1]) for i in range(3)],
)
assert V[:3] == V[3:6]
assert V[-2][1] < F("6.295566583640e-127")
assert V[-1][1] < F("1.279826881267e-7")
