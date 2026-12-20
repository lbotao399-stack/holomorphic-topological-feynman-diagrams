"""Exact word expansion for the second M2 mode and its regular parameters."""

from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import comb

import sympy as sp


def mul(left, right):
    out = defaultdict(int)
    for u, c in left.items():
        for v, d in right.items():
            out[u + v] += c * d
    return out


def linear(*terms):
    out = defaultdict(int)
    for c, poly in terms:
        for w, value in poly.items():
            out[w] += c * value
    return {key: n for key, n in out.items() if n}


def bracket(left, right):
    return linear((1, mul(left, right)), (-1, mul(right, left)))


def cycle(poly):
    out = defaultdict(int)
    for w, n in poly.items():
        i = w.index("y")
        out[w[i:] + w[:i]] += n
    return {key: n for key, n in out.items() if n}


U, V, x, z, y = ({c: 1} for c in "UVxzy")
X = bracket(U, V)


def double_action(first, last, r):
    def action(matrix):
        return linear(
            (1, mul(mul(first, matrix), last)),
            (-r, mul(mul(first, last), matrix)),
            (r - 1, mul(matrix, mul(first, last))),
        )

    a = mul(V, bracket(action(U), y))
    b = mul(U, bracket(action(V), y))
    c = mul(y, bracket(bracket(U, first), bracket(V, last)))
    d = mul(X, bracket(bracket(first, y), last))
    return linear((1, a), (-1, b), (1, c)), d


def words():
    # Length two by Jacobi. First line carries the transverse jet.
    lhs = linear(
        (1, mul(V, bracket(bracket(x, U), y))),
        (-1, mul(U, bracket(bracket(x, V), y))),
    )
    rhs = mul(X, bracket(x, y))
    assert cycle(lhs) == cycle(rhs)
    print("one transverse input:", len(cycle(rhs)), "cyclic words")
    for r in (0, 1, Fraction(3, 8)):
        a, c = double_action(x, z, r)
        b, d = double_action(z, x, 1 - r)
        lhs = cycle(linear((1, a), (1, b)))
        rhs = cycle(linear((-r, c), (r - 1, d)))
        assert lhs and lhs == rhs
        wrong = cycle(linear((r - 1, c), (-r, d)))
        assert lhs != wrong
        print("r", r, "matched", len(rhs), "swapped weights disagree")
    # The scalar-mode terms in the quadratic action must cancel.
    one = {"": 1}
    for r in (0, 1):

        def q(a, b, m, h):
            return linear(
                (1, mul(mul(a, m), b)),
                (-h, mul(mul(a, b), m)),
                (h - 1, mul(mul(m, a), b)),
            )

        for a, b, m in ((x, z, one), (x, one, U)):
            assert not linear((1, q(a, b, m, r)), (1, q(b, a, m, 1 - r)))
    print("scalar shifts of the quadratic input: zero")


def coefficients():
    # Strip powers of the line separation, retaining the complete sign.
    def d(i, j):
        return (-1) ** j * comb(i + j, i)

    tested = 0
    for i, j, k in product(range(24), repeat=3):
        single = (i + 1) * d(i + 1, j)
        assert single == -(j + 1) * d(i, j + 1)
        both = sum(d(i, s) * d(j, k - s) for s in range(k + 1))
        assert both == d(i + j + 1, k)
        # Integration of theta*(theta*u+(1-theta)*u')^(i+j).
        integral = sum(
            Fraction((-1) ** t * comb(j, t), i + 2 + t) for t in range(j + 1)
        )
        assert both * (i + j + 1) * comb(i + j, i) * integral == d(
            i + j + 1, k
        ) * Fraction(i + 1, i + j + 2)
        tested += 1
    print("Cauchy products and beta moments:", tested)


def parameters():
    rank, hbar, second = sp.symbols("K hbar second")
    first = hbar / (4 * sp.pi**2)
    third = -rank * first - second
    alpha = (second - third) / 4
    square = -second * third
    assert sp.cancel(alpha**2 - square / 4 - rank**2 * hbar**2 / (256 * sp.pi**4)) == 0
    assert sp.cancel(second**2 / rank + first * second - square / rank) == 0
    assert sp.cancel(alpha.subs(second, 0) - rank * hbar / (16 * sp.pi**2)) == 0
    assert (
        sp.cancel(alpha.subs(second, -rank * first) + rank * hbar / (16 * sp.pi**2))
        == 0
    )
    print("quadratic branch, scalar contraction and both roots: exact")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    words()
    coefficients()
    parameters()
