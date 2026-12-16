"""No source imports. Rebuild closure from cross multiplication. Triangle inequality on all nonlinear terms."""

import sympy as s

if not __debug__:
    raise RuntimeError("Assertions required")
a, b = s.symbols("a b")
t = (2 + a + b) / 14
u = (5 + 6 * a + 6 * b) / (7 * (1 + a + b))
X = 1 + u * a
Y = u * (1 + b)
D = X / (1 - Y)
# q_i = (X - 2*i*t*(1-Y))/(2*(1-Y))
p = [X - 2 * i * t * (1 - Y) for i in range(7)]
assert s.cancel((D - 1) * Y - (D - 12 * t)) == 0
N, H = s.fraction(s.cancel(p[1] * p[3] * p[6] - Y * p[0] * p[2] * p[5]))
assert s.expand(H - 117649 * (a + b + 1) ** 4) == 0
(psi,) = [f for f, m in s.factor_list(N)[1] if s.Poly(f, a, b).total_degree() == 6]
assert psi.subs({a: 0, b: 0}) == 1
P = s.Poly(psi, a, b, domain=s.ZZ)
assert [P.coeff_monomial(i) for i in [a, b]] == [625, 95]
for den in (500, 501):
    e = s.Rational(1, den)
    umin = (5 - 12 * e) / (7 * (1 + 2 * e))
    umax = (5 + 12 * e) / (7 * (1 - 2 * e))
    assert umin * (1 - e) > s.Rational(7, 10) and umax * (1 + e) < s.Rational(73, 100)
    assert (1 - e) * 10 / 3 > 3 and 12 * (2 + 2 * e) / 14 < 3
    rem = sum(abs(c) * e ** (i + j) for (i, j), c in P.terms() if i + j >= 2)
    da = sum(i * abs(c) * e ** (i + j - 1) for (i, j), c in P.terms() if i + j >= 2)
    db = sum(j * abs(c) * e ** (i + j - 1) for (i, j), c in P.terms() if i + j >= 2)
    left = 1 - 530 * e + rem
    right = 1 + 530 * e - rem
    assert (
        left < 0 < right
        and 625 - da > 0
        and (95 + db) / (625 - da) < s.Rational(1631, 10000)
    )
    assert 1 - s.Rational(625, 1000) - 95 * e - rem > 0
    print(
        "den",
        den,
        "left upper",
        left,
        "right lower",
        right,
        "slope upper",
        (95 + db) / (625 - da),
        "eta7",
        343 * e,
    )
    print("display:", *[s.N(i, 13) for i in [rem, left, right, (95 + db) / (625 - da)]])
