"""Spin-one dipoles and SU(2) levels on the magnetic four-sphere product."""

from collections import Counter
from itertools import combinations, product
from math import prod

import sympy as s


def pushforward():
    m, n, p = s.symbols("m n p")
    pairs = list(combinations(range(4), 2))
    magnetic = dict(zip(pairs, [m, n, p, -p, n, m]))
    cubic = Counter()
    for edges in product(pairs, repeat=3):
        powers = tuple(sum(j in edge for edge in edges) for j in range(4))
        cubic[powers] += prod(magnetic[edge] for edge in edges)
    levels = [0] * 4
    for powers, coef in cubic.items():
        if all(i % 2 for i in powers):
            assert sorted(powers) == [1, 1, 1, 3]
            levels[powers.index(3)] += s.expand(coef / 6)
    assert levels == [m * n * p, -m * n * p, -m * n * p, m * n * p]
    print("SU(2) coefficients of 2 pi c2", levels)
    assert all(
        not all(
            sum(j in edge for edge in (first, second)) + (j == k) in (1, 3)
            for j in range(4)
        )
        for first, second, k in product(pairs, pairs, range(4))
    )
    # SO(2) rotation with angle phi. u=cos(theta) has uniform measure du/2.
    u = s.symbols("u")
    mean = s.integrate(u**2 / 2, (u, -1, 1))
    assert mean == s.Rational(1, 3)
    norm = 1 - mean + 6 * mean
    assert norm == s.Rational(8, 3)
    print("Cartan norm", norm, "level factors", [-v / 2 for v in levels])
    assert (
        s.simplify(
            -s.Rational(3, 4) * s.sqrt(3) ** 3 * m * n / p**2
            + 9 * m * n * p / (4 * (p**3 / s.sqrt(3)))
        )
        == 0
    )


def dipoles():
    a, b, c, y = s.symbols("a b c y")
    f = s.Matrix([a, b, c])
    g = s.Matrix([a, b, -c])
    M = s.Matrix([[0, c, b], [c, 0, a], [b, a, 0]])

    def reduce(expr):
        return s.rem(s.rem(expr.expand(), c**2 - 3, c), a**2 + b**2 - 3, a).expand()

    assert reduce(f.dot(g)) == 0
    assert reduce(f.dot(f) - 6) == 0
    assert f.dot(M * f).expand() == 6 * a * b * c
    W = s.Matrix([[0]]).row_join(g.T).col_join(g.row_join(M))
    assert (W**2 - 6 * s.eye(4) - 2 * a * b * s.eye(4)[::-1, :]).applyfunc(
        reduce
    ) == s.zeros(4)
    # Full vector and four two-form modes including the exact active area form.
    full = (
        s.Matrix([[y**2 - 6, 0]])
        .row_join(f.T)
        .col_join(
            s.Matrix([0, 2 * a, 2 * b, 2 * c]).row_join(
                y**2 * s.eye(4) + y * W - s.diag(0, 2, 2, 2)
            )
        )
    )
    reduced = (
        s.Matrix([[y**2 - 6]])
        .row_join(f.T)
        .col_join((2 * f).row_join((y**2 - 2) * s.eye(3) + y * M - g * g.T))
    )
    assert full.det().expand() == (y**2 * reduced.det()).expand()
    q = (
        y**7
        - 24 * y**5
        + (180 - 4 * a**2 * b**2) * y**3
        + 16 * a * b * c * y**2
        + (16 * a**2 * b**2 - 416) * y
        - 96 * a * b * c
    )
    assert reduce(reduced.det() - y * q) == 0
    assert (reduced.subs(y, 0) * s.Matrix([1, a, b, c])).applyfunc(reduce) == s.zeros(
        4, 1
    )
    assert q.subs(a, 0).factor() == (y * (y**2 - 8) * ((y**2 - 8) ** 2 - 12)).factor()
    print("nonzero dipole helicity polynomial", s.Poly(q, y).all_coeffs())
    print("zero incident product", q.subs(a, 0).factor())
    for sign in (1, -1):
        # For the (3,4,5) flux, substitute y = sqrt(3) t to keep QQ coefficients.
        t = s.Symbol("t")
        test = s.Poly(
            s.expand(
                q.subs(
                    {
                        a: 3 * s.sqrt(3) / 5,
                        b: 4 * s.sqrt(3) / 5,
                        c: sign * s.sqrt(3),
                        y: s.sqrt(3) * t,
                    }
                )
                / s.sqrt(3)
            ),
            t,
        )
        pos, neg = test.count_roots(0, s.oo), test.count_roots(-s.oo, 0)
        assert (pos, neg) == ((3, 4) if sign > 0 else (4, 3))
        print("incident sign", sign, "positive and negative helicities", pos, neg)


if __name__ == "__main__":
    pushforward()
    dipoles()
