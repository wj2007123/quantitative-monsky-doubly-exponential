"""Pure rational enclosures. All integer powers and comparisons are exact."""

from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Assertions required")


def series(x, m=18):
    assert 1 <= x <= 2
    z = (x - 1) / (x + 1)
    a = 2 * sum(z ** (2 * j + 1) / (2 * j + 1) for j in range(m))
    return a, a + 2 * z ** (2 * m + 1) / ((2 * m + 1) * (1 - z * z))


l2, h2 = series(Q(2))


def log(x):
    x = Q(x)
    assert x >= 1
    k = 0
    while x >= 2:
        x /= 2
        k += 1
    lo, hi = series(x)
    return lo + k * l2, hi + k * h2


# For k>=40 the ratio ((7+4k)^3/45) / 2^(k/2) starts below 1
# and decreases. Sum k*ln(2)/2^(k+2) from K onward.
K = 40
assert 167**3 < 45 * 2**20 and 171**6 < 2 * 167**6
tail = h2 * (K + 1) / 2 ** (K + 1)
assert 0 < tail < Q(13, 10**12)


# Outward rounding at 10^-18 limits denominator growth.
def outward(a, b, d=10**18):
    return Q(a * d // 1, d), Q(-((-b * d) // 1), d)


parts = [outward(*log(Q((7 + 4 * k) ** 3, 45))) for k in range(K)]
slo = sum(p[0] / 2 ** (k + 1) for k, p in enumerate(parts))
shi = sum(p[1] / 2 ** (k + 1) for k, p in enumerate(parts)) + tail


def format_iv(a, b, digits=12):
    d = 10**digits

    def fmt(t):
        return f"{t // d}.{t % d:0{digits}d}"

    return "[" + fmt((a * d) // 1) + ", " + fmt(-((-b * d) // 1)) + "]"


def check(den):
    lo, hi = log(den)
    A, B = lo - shi, hi - slo
    assert A > 0
    print("eps7=1/" + str(den), "A=", format_iv(A, B))
    for p, q, r in [(7, A, B), (9, A, B), (9, A / h2, B / l2)]:
        i, j = 0, 2 * 10**12
        while j - i > 1:
            mid = (i + j) // 2
            if Q(mid, 10**12) ** 4 * 2**p < q**4:
                i = mid
            else:
                j = mid
        while Q(j, 10**12) ** 4 * 2**p <= r**4:
            j += 1
        assert Q(i, 10**12) ** 4 * 2**p < q**4 <= r**4 < Q(j, 10**12) ** 4 * 2**p
        print("power", p, "log-base", 2 if q != A else "e", i, "< 10^12 c <", j)
    assert A**4 > Q("0.9281") ** 4 * 128 and A**4 > Q("0.6562") ** 4 * 512
    assert (A / h2) ** 4 > Q("0.9468") ** 4 * 512
    if den == 500:
        assert B**4 < Q("0.6563") ** 4 * 512
    if den == 501:
        assert A**4 > Q("0.6566") ** 4 * 512


print("series S", format_iv(slo, shi), "tail upper < 13e-12")
check(500)
check(501)
