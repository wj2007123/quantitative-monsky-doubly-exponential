"""Independent n -> n+4 proof. Direct scaled geometric equations, rational intervals,
forward-mode differentiation. No SymPy, no polynomial expansion, no project imports."""

from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Assertions required")


class Interval:
    """Closed rational interval. Division excludes zero."""

    def __init__(self, lo, hi=None):
        self.lo, self.hi = F(lo), F(hi if hi is not None else lo)
        assert self.lo <= self.hi

    def __repr__(self):
        return f"[{self.lo}, {self.hi}]"

    def __add__(self, x):
        if isinstance(x, Jet):
            return NotImplemented
        x = iv(x)
        return Interval(self.lo + x.lo, self.hi + x.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, x):
        return self + (-x)

    def __rsub__(self, x):
        return -self + x

    def __mul__(self, x):
        if isinstance(x, Jet):
            return NotImplemented
        x = iv(x)
        v = [a * b for a in (self.lo, self.hi) for b in (x.lo, x.hi)]
        return Interval(min(v), max(v))

    __rmul__ = __mul__

    def inv(self):
        assert self.lo * self.hi > 0
        return Interval(1 / self.hi, 1 / self.lo)

    def __truediv__(self, x):
        return self * iv(x).inv()

    def __rtruediv__(self, x):
        return self.inv() * x

    def norm(self):
        return max(abs(self.lo), abs(self.hi))

    def sq(self):
        return Interval(
            0 if self.lo <= 0 <= self.hi else min(self.lo**2, self.hi**2),
            self.norm() ** 2,
        )


def iv(x):
    return x if isinstance(x, Interval) else Interval(x)


class Jet:
    """Value interval and three partial derivative intervals."""

    # derivative order d, B, g
    def __init__(self, v, *ds):
        self.v = iv(v)
        self.ds = tuple(map(iv, ds or (0, 0, 0)))
        assert len(self.ds) == 3

    def __add__(self, x):
        x = jet(x)
        return Jet(self.v + x.v, *(a + b for a, b in zip(self.ds, x.ds)))

    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.v, *(-a for a in self.ds))

    def __sub__(self, x):
        return self + (-x)

    def __rsub__(self, x):
        return -self + x

    def __mul__(self, x):
        x = jet(x)
        return Jet(self.v * x.v, *(a * x.v + self.v * b for a, b in zip(self.ds, x.ds)))

    __rmul__ = __mul__

    def __truediv__(self, x):
        x = jet(x)
        return self * Jet(x.v.inv(), *(-a / x.v.sq() for a in x.ds))

    def sq(self):
        return Jet(self.v.sq(), *(2 * self.v * a for a in self.ds))


def jet(x):
    return x if isinstance(x, Jet) else Jet(x)


tau, eta = Interval(0, "1/7"), Interval(0, "7/10")
eps = tau * tau * tau * eta
D = Interval("-1/40", "1/40")
B = Interval("-1/75", "1/1000")


def eval_box(dd, bb):
    d = Jet(dd, 1, 0, 0)
    b = Jet(bb, 0, 1, 0)
    g = Jet(Interval(-1, 1), 0, 0, 1)
    # a = f_n(beta)/eps, hence da/dB = eta f_n' (beta).
    a = Jet(Interval(-1, 1), 0, eta * Interval("-1/2", "1/2"), 0)
    alpha = a * eps
    beta = b * eps * eta
    h = 4 * (1 + d)
    w = h * tau
    z = g * (1 + w) * eta / 45  # gamma/eps
    xlen = h + (z - a) * tau * tau * eta  # (w + gamma - alpha)/tau
    assert xlen.v.lo > 0 and h.v.lo > 0 and (1 + alpha + beta).v.lo > 0
    V = b * xlen / ((1 + alpha) * (1 + beta))
    v = V * tau * eps * eta  # tilde beta
    U = (z - a * (1 + v)) / h
    u = U * tau * tau * eta  # tilde alpha
    # Divide the area error by 4*tau and closure by tau^4*eta^2.
    # These expressions extend to the boundary tau=0 or eta=0.
    area = (1 + d) * (1 + beta) * (1 + (u + v) / 2) - (1 + (alpha + beta) / 2)
    close = V * (2 + u) + U.sq()
    out = 45 * b * (1 + w + z * eps) / (1 + alpha)
    assert u.v.norm() < F(1, 2) and v.v.norm() < F(1, 2)
    return area, close, out


G, H, A = eval_box(D, B)
L, R = eval_box(D.lo, B)[0].v, eval_box(D.hi, B)[0].v
S, T = eval_box(D, B.lo)[1].v, eval_box(D, B.hi)[1].v
assert L.hi < 0 < R.lo and S.hi < 0 < T.lo
p, q, r = G.ds
u, v, w = H.ds
det = p * v - q * u
assert p.lo > 0 and det.lo > 0
# Solve the implicit equations for dd/dg and dB/dg.
dd = (q * w - v * r) / det
db = (u * r - p * w) / det
deriv = A.ds[0] * dd + A.ds[1] * db + A.ds[2]
assert deriv.norm() < F(1, 2) and A.v.norm() < 1 and (eta * B).norm() < F(1, 100)
assert (1 + 4 * tau.hi) ** 3 * eta.hi**2 / 45 < F(7, 10)
# Closing: 2w-alpha=4*tau*(2+alpha), exact simplified normalized ratio
# 2*alpha^2/((n+4)*(2w-alpha)^2)/(n*eps^2)
# = (alpha/eps)^2/(8*(1+4*tau)*(2+alpha)^2).
assert 4 - (1 + 4 * tau.hi) * tau.hi**2 * eta.hi / 2 > 0
assert 4 - tau.hi**2 * eta.hi / 2 > 0
M = 1 / (8 * (2 - eps.hi) ** 2)
assert M < F(1, 30)
for name, x in [
    ("area left max", L.hi),
    ("area right min", R.lo),
    ("closure left max", S.hi),
    ("closure right min", T.lo),
    ("area d min", p.lo),
    ("scaled det min", det.lo),
    ("amplitude max", A.v.norm()),
    ("slope max", deriv.norm()),
    ("closing max", M),
]:
    print(name, x, "display only", float(x))
