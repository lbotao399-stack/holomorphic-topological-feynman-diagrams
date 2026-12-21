"""Soft-symbol identities and independent four-slot ranks over the rationals."""

from itertools import combinations
from math import comb, gcd, prod
from random import Random

import sympy as sp


def soft():
    n, t = sp.symbols("n t")
    a, b, c, d = sp.symbols("a b c d")
    u, v = (a, b), (c, d)
    p, q = (1, 0), (0, 1)

    def project(expression):
        polynomial = sp.Poly(expression, a, b, c, d)
        coeffs = [
            polynomial.coeff_monomial(a ** (3 - i) * b**i * c**i * d ** (3 - i))
            for i in range(4)
        ]
        return [sp.factor(i) for i in coeffs], sp.factor(
            sum((-1) ** i * term / comb(3, i) for i, term in enumerate(coeffs))
        )

    def G(p, q):
        x, y = area(v, p), area(v, q)
        z = -x - y
        h = area(p, q) - 1
        return (
            (x - y)
            * (y - z)
            * (z - x)
            * (1 + n * h + sp.binomial(n, 2).expand(func=True) * h**2)
        )

    raw = area(u, p) * G((1 + t * a, t * b), q) + area(u, q) * G(p, (t * a, 1 + t * b))
    coeffs, scalar = project(sp.expand(raw).coeff(t, 2))
    assert sp.expand(scalar + (n + 3) * (n + 4)) == 0
    print("mixed", coeffs, "projection", scalar)
    for i in range(5):
        assert project(area(u, v) * (a + c) ** i * (b + d) ** (4 - i))[1] == 0
    print("five fused quartics, projection zero")

    x, y, z = sp.symbols("x y z")

    # h>=5. Discard terms starting at t^h and divide by y^h.
    def series(p):
        return 1 + n * p + n * (n - 1) * p**2 / 2

    cyclic = t * x * series(-t * z / y) - t * z * series(-t * x / y) + t * (z - x)
    terms = sp.Poly(sp.expand(cyclic * y**2), t)
    assert terms.as_expr().expand() == sp.expand(
        t**3 * n * (n - 1) * x * z * (z - x) / 2
    )
    print("even cubic after dividing by y^(h-2)", sp.factor(terms.nth(3)))


def area(p, q):
    return p[0] * q[1] - p[1] * q[0]


def basis(t, D):
    u = [4 * x - sum(t) for x in t]
    vand = prod(x - y for x, y in combinations(t, 2)) if D % 2 == 0 else 1
    size = D if D % 2 else D - 6
    e, f, g = (sum(prod(c) for c in combinations(u, j)) for j in (2, 3, 4))
    return [
        vand * e ** ((size - 4 * k - 3 * j) // 2) * f**j * g**k
        for k in range(size // 4 + 1)
        for j in range((size - 4 * k) // 3 + 1)
        if (size - 4 * k - 3 * j) % 2 == 0
    ]


def rank(rows):
    # Divide each new pivot row by its content. No finite-field reduction.
    pivots = {}
    for row in rows:
        for j in range(len(row)):
            x = row[j]
            if not x:
                continue
            if j not in pivots:
                g = gcd(*row)
                pivots[j] = [y // g for y in row]
                break
            old = pivots[j]
            row = [old[j] * u - x * v for u, v in zip(row, old)]
    return len(pivots)


def delta_row(ps, D):
    result = []
    for i, j in combinations(range(5), 2):
        p = tuple(x + y for x, y in zip(ps[i], ps[j]))
        q, r, _ = [v for k, v in enumerate(ps) if k not in (i, j)]
        s = (-1) ** (i + j) * area(ps[i], ps[j])
        result.append(
            [s * f for f in basis([area(q, r), area(r, p), area(p, q), 0], D)]
        )
    return [sum(z) for z in zip(*result)]


def ranks():
    rng = Random(5104)
    samples = []
    for _ in range(48):
        ps = [(rng.randint(-5, 5), rng.randint(-5, 5)) for _ in range(4)]
        samples.append(ps + [tuple(-sum(xs) for xs in zip(*ps))])
    print("D all soft-rank positive closed")
    for D in range(6, 25):
        dim = len(basis([1, 2, 3, 4], D))
        conditions = []
        # A degree-two Taylor truncation in the two soft determinants.
        grid = range(D + 1)
        weights = sp.finite_diff_weights(2, grid, 0)
        for z in range(3):
            values = [basis([1, x * z, x, 0], D) for x in range(D + 1)]
            for table in weights:
                # Exact order-zero, one and two derivatives on the full grid.
                jet = [
                    sum(w * v for w, v in zip(table[-1], col)) for col in zip(*values)
                ]
                assert all(int(v) == v for v in jet)
                conditions.append(list(map(int, jet)))
        r = rank(conditions)
        closed = dim - rank(conditions + [delta_row(ps, D) for ps in samples])
        print(D, dim, r, dim - r, closed)
        assert closed == int(D % 2 == 0)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    soft()
    ranks()
