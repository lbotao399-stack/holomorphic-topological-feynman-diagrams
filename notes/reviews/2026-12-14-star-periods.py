"""Independent triangle integration by Gaussian differentiation in reversed order."""

from itertools import product
from pathlib import Path
import json
from math import factorial as fac, comb, prod
from functools import cache
from collections import defaultdict
from flint import fmpq as Q, fmpq_poly as P

x = P([0, 1])
p = [x, 1 + x, 1 - x]
r = [0, -1, 1]


def apart(N, E):
    N *= prod(z ** (-e) for z, e in zip(p, E) if e < 0)
    E = [max(e, 0) for e in E]
    for i, v in enumerate(r):
        D = prod(z**k for j, (z, k) in enumerate(zip(p, E)) if j != i)
        while E[i]:
            t = N(v) / D(v)
            if t:
                yield i, -E[i], t
            N, a = divmod(N - t * D, p[i])
            assert not a
            E[i] -= 1
    for i, t in enumerate(N.coeffs()):
        if t:
            yield 0, i, t


@cache
def primitive(m, i, k):
    if i == 0:
        assert k >= 0
        if not m:
            return (Q(1, k + 1), 0, 0, 0)
        if m == 1:
            return (Q(-1, (k + 1) ** 2), 0, 0, 0)
        v = (-1) ** (k + 1)
        w = sum((-1) ** (k - j) * Q(1, j + 1) for j in range(k + 1))
        return (-w / (k + 1), Q(-v, k + 1), 0, 0)
    n = -k - 1
    if n == 0:
        if m == 0:
            return (0, int(i == 1), 0, 0)
        if m == 1:
            return (0, 0, Q(-i, 12), 0)
        if i == 1:
            return (0, 0, 0, Q(-1, 2))
        return (0, 0, Q(-1, 12), Q(1, 2))
    h = Q(1, 2**n)
    if i == 1:
        if m == 0:
            return ((1 - h) / n, 0, 0, 0)
        if m == 1:
            return (
                -Q(1) * sum((1 - Q(1, 2**j)) / j for j in range(1, n)) / n,
                Q(-1, n),
                0,
                0,
            )
        return ((1 - h) / n**2, Q(-1, n), 0, 0)
    if m == 0:
        return (Q(-1, n), 0, 0, 0)
    if m == 1:
        return ((sum(Q(1, j) for j in range(1, n)) - Q(1, n)) / n, 0, 0, 0)
    return ((h * sum(Q(2**j, j) for j in range(1, n)) - h / n) / n, (1 - h) / n, 0, 0)


@cache
def J(a, b, c):
    m = a + b + c - 26
    assert m + 12 > 0 and max(a, b) < 14
    result = [Q(0)] * 4
    outer = defaultdict(Q)
    for i in range(7):
        k = m + 11 - 2 * i
        for axis, d, t in apart(x ** max(k, 0) * (1 - x) ** 6, (max(-k, 0), c - 6, 0)):
            t *= (-1) ** i * comb(6, i) * Q(2) ** m
            assert axis in [0, 1]
            for A, B in [(a, b), (b, a)]:
                if d == -1:
                    outer[axis + 1, 2 * i, A, B] -= t
                else:
                    t0 = t / (d + 1)
                    outer[0, 2 * i, A, B] += (
                        t0 * (1 + axis) ** (d + 1)
                        if d >= -1
                        else t0 / Q(1 + axis) ** (-d - 1)
                    )
                    outer[0, 2 * i + (1 - axis) * (d + 1), A - axis * (d + 1), B] -= t0
    for (kind, u, A, B), v in outer.items():
        if not v:
            continue
        assert u >= 0
        for i, k, t in apart(x**u, (0, A, B)):
            for j, w in enumerate(primitive(kind, i, k)):
                result[j] += v * w * t
    assert not result[3]
    return result[:3]


@cache
def gaussian(h):
    # d^{-m} z^n after division by sqrt(pi) exp(-2dz), nu=h+1/2.
    terms = {(1, 0): Q(1)}
    for _ in range(abs(h)):
        nxt = defaultdict(Q)
        for (m, n), c in terms.items():
            if h > 0:
                nxt[m + 2, n] += m * c / 2
                nxt[m + 1, n + 1] += c
            else:
                nxt[m, n - 2] -= n * c / 2
                nxt[m - 1, n - 1] += c
        terms = {k: v for k, v in nxt.items() if v}
    return sorted(terms.items())


q = Q(15, 2)


def gamma(x):
    x = Q(x)
    assert x > 0 and x.q in (1, 2)
    c = Q(1)
    while x > 1:
        x -= 1
        c *= x
    return c, int(x == Q(1, 2))


def triangle(a):
    delta = 15 - sum(a)
    rows = []
    for terms in product(*(gaussian(int(7 - delta - v)) for v in a)):
        h = int(2 * delta) + sum(n for (m, n), c in terms)
        assert h > 0
        rows.append(
            (
                terms[0][0][0],
                terms[1][0][0],
                h,
                prod(c for k, c in terms) * Q(2 * fac(h - 1), 4**h),
            )
        )
    return rows


def outer():
    result = []
    b = [3, 6, 5]
    for u, v, w in [(0, 1, 1), (1, 1, 0), (1, 0, 1)]:
        # Triangle opposite sides A,B,1 and the merged side of length 1.
        a = [Q(5, 2) + u, Q(7, 2) + v, Q(5, 2)]
        middle = Q(7, 2) + w
        factor = 4**7 / ((a[0] - 1) * (a[1] - 1) * (middle - 1))
        top, flag = gamma(middle)
        factor *= top
        for h in [q, 7, 15 - sum(a), 15 - sum(b)]:
            k, l = gamma(h)
            factor /= k
            flag -= l
        assert flag == -1
        row = [Q(0)] * 3
        for (i, j, n, c), (k, l, m, d) in product(triangle(a), triangle(b)):
            for h, t in enumerate(J(1 + i + k, 1 + j + l, n + m)):
                row[h] += t * c * d * factor
        result.append(list(map(str, row)))
    return result


def center():
    # Nine beta factors from eliminating 5,4,1, then the terminal triangle.
    def beta(x, y):
        a, i = gamma(x)
        b, j = gamma(y)
        c, k = gamma(x + y)
        return a * b / c, i + j - k

    a, b, c = Q(3, 2), Q(5, 2), Q(7, 2)
    values = [beta(1, a), beta(1, c), beta(1, b), beta(1, a), beta(1, c), beta(c, b)]
    values.extend([beta(b, 3), beta(b, 3), beta(b, a)])
    value = prod(v for v, p in values)
    assert sum(p for v, p in values) == 4
    return value * gamma(c)[0] / gamma(q)[0]


if __name__ == "__main__":
    rows = outer()
    path = (
        Path(__file__).resolve().parents[2]
        / "explore/five-d-cs-costello/order-six/paired-extra/stars.json"
    )
    base = json.loads(path.read_text())["integrals"]
    assert rows == [r["value"] for r in base["outer"]]
    assert J.cache_info().misses == 36
    assert str(center()) == base["center"]
    print(
        json.dumps(
            dict(center=str(center()), rows=rows, moments=J.cache_info().misses),
            indent=2,
        )
    )
