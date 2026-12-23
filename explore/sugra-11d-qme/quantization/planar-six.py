"""Check the collinear fusion coefficient over the integers."""

from fractions import Fraction
from itertools import combinations, pairwise
from math import comb, prod


def add(p, q):
    return p[0] + q[0], p[1] + q[1]


def scale(t, p):
    return t * p[0], t * p[1]


def det(p, q):
    return p[0] * q[1] - p[1] * q[0]


def source(d, x, y, z):
    m = d - 1
    return (
        -x * (z + y) ** m
        + y * (x - z) ** m
        + (x + y) * z**m
        - z * (-x - y) ** m
        + (x - z) * y**m
        - (y + z) * x**m
    )


def symbol(d, x, y, z):
    # An alternating test in each degree, with cubic vanishing in every slot.
    v = [z, -y, x, 0]
    a = [4 * i - sum(v) for i in v]
    e2, e3, e4 = (
        sum(prod(c) for c in combinations(a, k)) for k in (2, 3, 4)
    )
    if d % 2:
        return e3 * (2 * e2**3 + 27 * e3**2 - 72 * e2 * e4) * e2 ** ((d - 9) // 2)
    return x * y * z * (x + y) * (x - z) * (y + z) * e2 ** ((d - 6) // 2)


def fusion(f, vs):
    ans = 0
    for i, j in combinations(range(len(vs)), 2):
        other = [p for k, p in enumerate(vs) if k not in (i, j)]
        ans += (-1) ** (i + j) * det(vs[i], vs[j]) * f(add(vs[i], vs[j]), *other)
    return ans


def coeff(f, degree, k):
    # Forward differences times the requested coefficient of binomial(t,j).
    a = [f(t) for t in range(degree + 1)]
    c = [Fraction(1)] + [Fraction(0)] * k
    total = 0
    for j in range(degree + 1):
        total += a[0] * c[k]
        c = [((c[i - 1] if i else 0) - j * c[i]) / (j + 1) for i in range(k + 1)]
        a = [q - p for p, q in pairwise(a)]
    assert total.denominator == 1
    return int(total)


def check(d, p, q, r):
    s = scale(-1, add(p, add(q, r)))
    x, y, z = det(p, q), det(p, r), det(q, r)
    if d % 2 == 0:
        # The sign is checked before taking the leading coefficient.
        expected = source(d, x, y, z)
        actual = fusion(lambda a, b, c: det(a, b) ** (d - 1), [p, q, r, s])
        assert expected == actual
        assert coeff(lambda t: source(d, t * x, t * y, 1), d, 3) == (
            -comb(d - 1, 2) * x * y * (x + y)
        )

    def g(x, y, z):
        return symbol(d, x, y, z)

    def value(p, q, r, s):
        return g(det(p, q), det(p, r), det(q, r))

    def h(a, b):
        return coeff(lambda t: g(t * a, t * b, 1), d, 3)

    l = d - 3
    expected = (
        h(x, y) * (x * ((z + y) ** l - z**l) + y * ((z - x) ** l - z**l))
        + h(0, 1) * (-z * (x + y) ** d + (x - z) * (-y) ** d - (y + z) * (-x) ** d)
        - x * y * (x + y) * coeff(lambda t: g(x, y, z + t), d, 2)
    )
    actual = coeff(
        lambda t: fusion(value, [scale(t, p), scale(1 - t, p), q, r, s]), d + 1, 3
    )
    # Every bracket in the collinear specialization is at most linear in t.
    assert actual == expected, (d, actual, expected)
    if d % 2:
        assert h(0, 1)
    else:
        assert h(0, 1) == 0
    return actual != 0


if __name__ == "__main__":
    tests = 0
    nonzero = 0
    for d in range(6, 72):
        if d == 7:
            continue
        for p, q, r in [((1, 0), (2, 1), (-1, 2)), ((2, 1), (3, -2), (-1, 4))]:
            nonzero += check(d, p, q, r)
            tests += 1
    print("collinear comparisons", tests, "nonzero functionals", nonzero)
