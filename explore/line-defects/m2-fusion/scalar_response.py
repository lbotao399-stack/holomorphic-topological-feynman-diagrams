"""The first scalar deformation, the mixed action and two defining colours."""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import comb, factorial, perm

import sympy as sp


def bulk():
    k, e, h = sp.symbols("K e epsilon_1")
    direct = e * (e**2 / 8 + (3 * k**2 + 10) * h**2 / 80) / 3 - k**2 * e * h**2 / 80
    assert sp.expand(direct - e * (e**2 + h**2) / 24) == 0
    # Independent check of both oscillator branches through the single-line formula.
    b = sp.Symbol("beta", nonzero=True)
    test = (b**2 + h * (k * b + h)) / 24
    assert sp.expand(test - (e**2 + h**2).subs(e**2, b * (b + k * h)) / 24) == 0
    print("J3 on two identity inputs", sp.factor(direct))
    for r in range(9):
        total = Counter()
        for j in range(r + 1):
            m, n = 2 * j + 1, 2 * (r - j) + 1
            w = Q(1, 4**r * factorial(m) * factorial(n))
            for t in range(n + 1):
                for a in ((m, n - t, t), (t, m, n - t), (n - t, t, m)):
                    total[a] += w * (-1) ** t * comb(n, t)
        assert not any(total.values())
        power = 2 * r + 1
        print(
            "loops",
            2 * r,
            "area",
            power,
            "identity",
            Q(1, 4**r * factorial(power)),
            "central",
            Q(factorial(power), 4**r),
            "tree zero",
        )


def bracket(a, b):
    """Exact Moyal bidifferentials, powers of epsilon_1 stored as keys."""
    p, q = a
    r, s = b
    for d in range(1, min(p + q, r + s) + 1, 2):
        v = sum(
            (-1) ** i
            * comb(d, i)
            * perm(p, d - i)
            * perm(q, i)
            * perm(r, i)
            * perm(s, d - i)
            for i in range(d + 1)
        )
        if v:
            yield (p + r - d, q + s - d), d - 1, Q(v, 2 ** (d - 1) * factorial(d))


def translated(a):
    p, q = a
    for i in range(q + 1):
        yield (p, q - i), i, comb(q, i)


def jet_tests():
    # Check that translation of a single factor is a Lie map. Cross factors commute.
    modes = [(i, d - i) for d in range(9) for i in range(d + 1)]
    count = 0
    for x, y in product(modes, repeat=2):
        difference = Counter()
        for z, r, v in bracket(x, y):
            for out, j, f in translated(z):
                difference[out, r, j] += v * f
        for i, a, m in translated(x):
            for j, b, n in translated(y):
                for out, r, v in bracket(i, j):
                    difference[out, r, a + b] -= m * n * v
        assert not any(difference.values())
        count += 1
    print("mixed translated brackets", count)
    for m, n in product(range(1, 21), repeat=2):
        s = list(bracket((m, 0), (0, n)))
        assert s == [
            (
                (m - j, n - j),
                j - 1,
                Q(factorial(j) * comb(m, j) * comb(n, j), 2 ** (j - 1)),
            )
            for j in range(1, min(m, n) + 1, 2)
        ]
        assert list(bracket((1, 0), (m, n))) == [((m, n - 1), 0, n)]
    print("pure modes and translations", 400)
    # The cubic singlet is central on the labels.
    s = Counter()
    for a, b, m in [((3, 0), (0, 3), 1), ((2, 1), (1, 2), -3)]:
        for out, j, f in bracket(a, b):
            s[out, j] += m * f
    assert {k: v for k, v in s.items() if v} == {((0, 0), 2): 3}
    print("cubic singlet, Moyal constant", s[(0, 0), 2])


@cache
def oscillator(a, b, ell):
    """Coefficient of u^(ell+b-a) with beta^a removed, p=beta*d/du, q=u."""
    if ell < 0:
        return 0
    # exp(s p/2) exp(t q) exp(s p/2), acting on u^ell
    return Q(
        sum(
            comb(a, j) * perm(ell, j) * perm(ell - j + b, a - j)
            for j in range(min(ell, a) + 1)
        ),
        2**a,
    )


def doublet():
    assert list(bracket((7, 0), (0, 8))) == [
        ((6, 7), 0, 56),
        ((4, 5), 2, 2940),
        ((2, 3), 4, 8820),
        ((0, 1), 6, 630),
    ]
    assert list(bracket((9, 0), (0, 10)))[-1] == ((0, 1), 8, 14175)
    for n in range(1, 20, 2):
        out = Counter()
        value = Q(factorial(n + 2), 2**n)
        for i in range(n + 1):
            for jet, order, coeff in bracket((n - i, i), (i, n + 1 - i)):
                out[jet, order] += (-1) ** i * comb(n, i) * coeff
        assert {k: v for k, v in out.items() if v} == {((0, 1), n - 1): value}

        # Operator product before evaluation on T_{1,0}. The output raises by one.
        def pair(ell, n=n):
            return sum(
                (-1) ** i
                * comb(n, i)
                * (
                    oscillator(i, n + 1 - i, ell)
                    * oscillator(n - i, i, ell + n + 1 - 2 * i)
                    - oscillator(n - i, i, ell)
                    * oscillator(i, n + 1 - i, ell + 2 * i - n)
                )
                for i in range(n + 1)
            )

        for ell in range(2 * n + 4):
            assert pair(ell) == value
            on_p = (ell * pair(ell - 1) if ell else 0) - (ell + 1) * pair(ell)
            for k in range(2, 9):
                assert on_p * (-k) ** (n - 1) + value == -value * (k ** (n - 1) - 1)
        print("doublet", n, "loop order", n - 1, "translation", value)


def fusion():
    u, v = sp.symbols("u v")
    area = sp.integrate(u * v, (v, 0, 1 - u), (u, 0, 1))
    assert 36 * area == sp.Rational(3, 2)
    print(
        "triangle moment",
        area,
        "Casimir term in commutator",
        -36 * area,
    )
    for k in range(2, 9):
        # Full trace-dual basis, projected separately on the two colour factors.
        unit = sp.eye(k)
        two = sp.eye(k * k)
        c = sp.zeros(k * k)
        exchange = sp.zeros(k * k)
        for i, j in product(range(k), repeat=2):
            x = sp.zeros(k)
            x[i, j] = 1
            exchange[i * k + j, j * k + i] = 1
            x -= x.trace() * unit / k
            d = sp.kronecker_product(x, unit) + sp.kronecker_product(unit, x)
            c += d * d.T
        assert c == (2 * k - sp.Rational(4, k)) * two + 2 * exchange
        src = sp.diag(1, -1, *([0] * (k - 2)))
        sym, alt = (two + exchange) / 2, (two - exchange) / 2
        letters = (sp.kronecker_product(src, unit), sp.kronecker_product(unit, src))
        for a in letters:
            comm = -36 * area * (c * a - a * c)
            assert sym * comm * alt == -6 * sym * a * alt
            assert alt * comm * sym == 6 * alt * a * sym
            assert sym * a * alt != sp.zeros(k * k)
            assert sym * comm * sym == alt * comm * alt == sp.zeros(k * k)
        assert sym * (letters[0] + letters[1]) * alt == sp.zeros(k * k)
        vec = sp.zeros(k * k, 1)
        vec[1], vec[k] = 1, -1
        out = sp.zeros(k * k, 1)
        out[1], out[k] = 1, 1
        assert letters[0] * vec == -letters[1] * vec == out
        print(
            "K",
            k,
            "symmetric, antisymmetric Casimirs",
            2 * k - sp.Rational(4, k) + 2,
            2 * k - sp.Rational(4, k) - 2,
            "responses",
            -6,
            6,
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    bulk()
    jet_tests()
    doublet()
    fusion()
