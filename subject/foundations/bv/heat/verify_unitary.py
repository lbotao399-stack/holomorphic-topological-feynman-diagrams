"""Binary polarization of the degree H+1 interaction for general even H."""

from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import comb, factorial

import sympy as sp


def char_coefficient(h):
    return Fraction(1, 2 ** (h + 1) * factorial(h + 1))


def signed_weights(h):
    """Differentiate the ordered two-trace polynomial, including both slots."""
    values = [0] * (h + 1)
    for k in range(h // 2 + 1):
        coefficient = (-1) ** k * comb(h + 1, k)
        values[k] += (h + 1 - k) * coefficient
        if k:
            values[h + 1 - k] += k * coefficient
    return [
        Fraction((-1) ** j * values[h - j], (h + 1) * comb(h, j)) for j in range(h + 1)
    ]


def constraints(h):
    return [
        (r, s, t)
        for r, s, t in combinations_with_replacement(range(h + 1), 3)
        if r + s + t == h
    ]


def zero(w, r, s, t):
    return w[r] * w[s] + w[s] * w[t] + w[t] * w[r] + 1 == 0


def signs():
    tests = 0
    for h in range(2, 66, 2):
        w = signed_weights(h)
        assert w == [-1] * (h // 2) + [1] * (h // 2 + 1)
        assert char_coefficient(h) ** 2 * factorial(h + 1) ** 2 == Fraction(
            1, 2 ** (2 * h + 2)
        )
        for r, s, t in constraints(h):
            assert zero(w, r, s, t) == (t >= h // 2)
            tests += 1
    print("H = 2 through 64, cyclic coefficients", tests)
    for h in range(2, 25, 2):
        m = h // 2
        systems = constraints(h)
        solutions = []
        for prefix in product((-1, 1), repeat=m):
            w = prefix + tuple(-i for i in reversed(prefix)) + (-prefix[0],)
            if all(zero(w, *p) for p in systems):
                solutions.append(w)
        expected = {tuple(s * s0 for s0 in signed_weights(h)) for s in (1, -1)}
        assert set(solutions) == (expected if m <= 2 else set())
    print("H = 2 through 24, two solutions at 2,4 and none above")


def plane_polynomial(h):
    """Differentiate the whole polynomial in unconstrained eigenvalues."""
    x = sp.symbols("x1:6")
    y = (-2, 3, 5, -1, 7)
    base = (6, 7, -1, 1, 4)
    t = sp.Symbol("t")
    p = [sum(a**k for a in x) for k in range(h + 2)]
    poly = sum(
        (-1) ** k * comb(h + 1, k) * p[k] * p[h + 1 - k] for k in range(h // 2 + 1)
    )
    assert (
        sp.expand(
            sum(sp.diff(poly, a) for a in x)
            - (-1) ** (h // 2) * (h + 1) * comb(h, h // 2) * p[h // 2] ** 2
        )
        == 0
    )
    values = dict(
        zip(x, [a + t * b for a, b in zip(base, y, strict=True)], strict=True)
    )
    tree = 0
    for a in x:
        g = sp.Poly(sp.diff(poly, a).xreplace(values) / (h + 1), t)
        tree += sum(
            (-1) ** k * g.nth(k) * g.nth(h - k) / comb(h, k) for k in range(h + 1)
        )
    bare = sum(
        ((base[i] - base[k]) * (y[j] - y[k]) - (base[j] - base[k]) * (y[i] - y[k])) ** h
        for k in range(5)
        for j in range(k)
        for i in range(j)
    )

    def wedge(i, j):
        return base[i] * y[j] - y[i] * base[j]

    m = h // 2
    residual = 4 * sum(
        comb(h, r)
        * comb(h - r, s)
        * wedge(j, k) ** r
        * wedge(k, i) ** s
        * wedge(i, j) ** v
        for i, j, k in combinations(range(5), 3)
        for r, s, v in product(range(m), repeat=3)
        if r + s + v == h
    )
    assert bare > 0 and bare + tree / 2 == residual
    assert (residual == 0) == (h < 6)
    print(
        "five eigenvalues, H",
        h,
        "bare",
        bare,
        "half tree",
        tree / 2,
        "residual",
        residual,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires Python assertions")
    signs()
    for h in (2, 4, 6, 8, 10, 12):
        plane_polynomial(h)
