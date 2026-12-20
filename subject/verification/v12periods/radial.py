"""Exact harmonic traces by interpolation of the full radial function."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from math import comb, factorial, prod


def multiply(p, q):
    v = [F()] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            v[i + j] += a * b
    return v


def translate(p, h):
    return [
        sum(comb(j, i) * h ** (j - i) * p[j] for j in range(i, len(p)))
        for i in range(len(p))
    ]


def roots_poly(roots):
    p = [F(1)]
    for h in roots:
        p = multiply(p, [-h, 1])
    return p


def interpolate(nodes, values):
    p = [F()] * len(nodes)
    for h, v in zip(nodes, values, strict=True):
        other = [x for x in nodes if x != h]
        w = v / prod(h - x for x in other)
        for j, c in enumerate(roots_poly(other)):
            p[j] += c * w
    return p


@cache
def even_zeta(k):
    # Euler convolution, after removing pi**k.
    if k == 2:
        return F(1, 6)
    return F(2, k + 1) * sum(even_zeta(i) * even_zeta(k - i) for i in range(2, k, 2))


def gamma(x):
    # Remove sqrt(pi) from positive half-arguments.
    k = int(x)
    return F(factorial(k - 1)) if k == x else F(factorial(2 * k), 4**k * factorial(k))


def value(q, nodes, s):
    # Evaluate left residues of the unsplit integrand at a single frequency.
    total = F()
    for h, k in Counter(nodes).items():
        factors = [h - j for j in nodes if h != j] + [h - s - j for j in nodes]
        coeff = [F(1)] + [F()] * (k - 1)
        for x in factors:
            for i in range(1, k):
                coeff[i] -= coeff[i - 1] / x
        total += coeff[-1] / prod(factors)
    degree = int(s - q + 1)
    d = int(2 * q)
    return (
        (-1) ** len(nodes)
        * total
        * (comb(degree + d - 1, d - 1) - comb(degree + d - 3, d - 1))
    )


@cache
def radial(q, nodes):
    start = q - 1
    shifts = Counter(nodes)
    odd_dim = q.denominator == 2
    roots = Counter([F()] + [start - i for i in range(1, int(2 * q - 2))])
    degrees = {}
    for j in shifts:
        for k in shifts:
            h = j - k
            degrees[h] = max(degrees.get(h, 0), shifts[j] + shifts[k] - 1 - roots[h])
    poles = list(Counter(degrees).elements())
    # Degree cap by rescaling the vertical contour.
    degree = len(poles) + int(2 * q) - 1 - 2 * len(nodes)
    assert degree >= 0
    freq = [start + i for i in range(degree + 1)]

    def numerator(s):
        return value(q, nodes, s) * prod(s - h for h in poles)

    poly = interpolate(freq, [numerator(s) for s in freq])
    for s in (freq[-1] + 1, freq[-1] + 3):
        assert numerator(s) == sum(x * s**i for i, x in enumerate(poly))
    lat = Counter()
    result = Counter()
    for h, k in degrees.items():
        if not k:
            continue
        denominator = roots_poly(hh - h for hh in poles if hh != h)
        shifted = translate(poly, h) + [F()] * k
        quotient = []
        for j in range(k):
            a = (
                shifted[j]
                - sum(
                    c * denominator[j - i]
                    for i, c in enumerate(quotient)
                    if j - i < len(denominator)
                )
            ) / denominator[0]
            quotient.append(a)
            w = k - j
            first = start - h
            half = first.denominator == 2
            while first > 1:
                first -= 1
                result[0] -= a / first**w
            lat[half, w] += a
    for (half, w), c in lat.items():
        if not c:
            continue
        assert w >= 2 and (w % 2 == 0) == odd_dim
        if odd_dim:
            c *= even_zeta(w) * (2**w - 1 if half else 1)
        result[w] += c
    return {w: c for w, c in result.items() if c}


def wheel(q, spokes, rim):
    q = F(q)
    n = len(spokes)
    assert n == len(rim) and n * q == sum(spokes) + sum(rim)
    assert sum(rim) > q > max(*spokes, *rim) and min(*spokes, *rim) > 0
    x = F()
    nodes = []
    for i, r in enumerate(rim):
        # Start of the current block minus the preceding start.
        x += spokes[i] + rim[i - 1] - q
        nodes.extend(x + j for j in range(r))
    assert x == 0
    nodes = tuple(sorted(t - min(nodes) for t in nodes))
    assert nodes[-1] < q - 1
    pref = prod(gamma(q - a) * gamma(r) for a, r in zip(spokes, rim, strict=True))
    return {w: pref * c for w, c in radial(q, nodes).items()}


def rank(rows):
    pivots = {}
    for row in rows:
        row = Counter(row)
        while any(row.values()):
            i = min(j for j, c in row.items() if c)
            if i not in pivots:
                pivots[i] = {j: c / row[i] for j, c in row.items() if c}
                break
            row.subtract({j: c * row[i] for j, c in pivots[i].items()})
    return sorted(pivots)


def integer_tests():
    for n in range(3, 11):
        base = wheel(2, [1] * n, [1] * n)
        assert base == {2 * n - 3: comb(2 * n - 2, n - 1)}
        rows = []
        for k in range(1, n + 1):
            for b in range(n - k + 1):
                a = n - b - k
                c = [1] * k + [2] * b + [0] * a
                rim = [2] * k + [1] * (a + b)
                spoke = [
                    (c[i] - c[i - 1] + 6 - rim[i] - rim[i - 1]) // 2 for i in range(n)
                ]
                rows.append(wheel(3, spoke, rim))
        assert rank(rows) == [0, *range(3, 2 * n - 2, 2)]
        print(
            "integer n",
            n,
            "q=2 leading",
            int(base[2 * n - 3]),
            "q=3 rows",
            len(rows),
            "rank",
            len(rank(rows)),
        )
    assert wheel(7, (5, 5, 4, 5, 5), (3, 2, 2, 2, 2)) == {
        0: F(-45001, 43545600),
        3: F(-116849, 29937600),
        5: F(50837, 2993760),
        7: F(-7, 594),
    }
    print("q=7 five-spoke control PASS")


def half_tests():
    for n in range(4, 15, 2):
        m = n // 2
        q = F(2 * n - 1, 2)
        rows = [wheel(q, [n - 1] * (n - 1) + [m - 1], [1] * n)]
        assert set(rows[0]) == {0} and rows[0][0] > 0
        for u in range(2, m + 1):
            ell = m - u + 1
            k = 2 * ell
            spoke = [k, k - 1] * (u - 1) + [k] * (2 * ell - 1) + [k - ell]
            row = wheel(k + F(1, 2), spoke, [1] * n)
            assert max(row) == 2 * u - 2
            rows.append(row)
        weights = rank(rows)
        assert weights == list(range(0, n, 2))
        print(
            "odd dimension n",
            n,
            "single-row witnesses",
            len(rows),
            "rank",
            len(weights),
        )
    assert wheel(F(5, 2), [1, 2] * 3, [1] * 6) == {0: F(64), 2: -F(64, 3), 4: F(68, 45)}
    print("q=5/2 six-spoke control PASS")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    integer_tests()
    half_tests()
    print("PASS")
