"""Test the scalar four-input equation modulo all products of two cubic symbols."""

from contextlib import redirect_stdout
from io import StringIO
from itertools import combinations
from math import prod
from pathlib import Path
import sys

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ray_six as ray
import real_channels as channels

u, v, w = channels.u, channels.v, channels.w
t = sp.Symbol("t")
variables = u, v, w, t
F = sp.Rational
Vandermonde = prod(i - j for i, j in combinations(variables, 2))
Delta = (u - v) * (u - w) * (v - w) / 64
data = (36, 16, 4, 0)


def boundary(f):
    def value(i, j, k):
        return f.xreplace({u: i, v: j, w: k})

    return sp.expand(value(u, v, w) - value(u, v, t) + value(u, w, t) - value(v, w, t))


def check_trees():
    # Unspecified values on different pairs may be independent.
    def term(i, j):
        return sp.Function("B")(i, j)

    assert not boundary(term(u, v) - term(u, w) + term(v, w))
    for m, n in [(1, 13), (7, 7), (1, 15), (3, 13), (7, 9), (1, 19), (7, 13)]:
        assert not boundary(Delta * channels.jac(m, n))
    for k in range(2, 19):
        n = k + 1
        triples = [
            (i, j, n - i - j)
            for i in range(n + 1)
            for j in range(i + 1, n + 1)
            if j < n - i - j
        ]
        assert sum(i == 0 for i, _, _ in triples) == (n - 1) // 2
        if k in (5, 6, 7, 9):
            print(
                "order, all, tree, quotient",
                k,
                len(triples),
                (n - 1) // 2,
                sum(i > 0 for i, j, m in triples),
            )


def four():
    K, tree, two, _, two7 = channels.unmarked()
    q7, _, _ = channels.columns(7)
    elementary2 = sum(i * j for i, j in combinations(variables, 2))
    row6 = -F(1643620469, 87309102225945600000) * sum(variables)
    row7 = -(
        1870243954195356281405 * sum(i**2 for i in variables)
        + 595850784402630690258 * elementary2
    ) / sp.Integer(861017883876767611575060480000000)
    for col, expected in [
        (K, row6),
        (two, -row6),
        (tree, 0),
        (q7, row7),
        (two7, -row7),
    ]:
        assert not sp.expand(boundary(Delta * col) - expected * Vandermonde)
    at = dict(zip(variables, data))
    print(
        "four loops s^6, s^7 at",
        *data,
        *(sp.expand(a * Vandermonde).subs(at) for a in (row6, row7)),
    )


def six():
    # This calls the integrated theta moments and reconstructs the four-loop
    # square on all four momenta. No numerical six-loop period enters.
    with redirect_stdout(StringIO()):
        mat = ray.coefficients()
    p, q, r, L = sp.symbols("p q r L")

    def evaluate(i, j):
        return (j - i) * sp.Matrix([ray.basis(L, i, j)]) * mat

    form = sp.expand(evaluate(p, q) - evaluate(p, r) + evaluate(q, r))
    result = (mat[3, :] - mat[2, :]).applyfunc(sp.expand)
    assert form == ((q - p) * (r - q) * (r - p) * result).applyfunc(sp.expand)
    assert result[0] == 0 and sp.expand(sum(result)) == 0
    assert not result.has(ray.L3)
    assert (
        result[3]
        == F(237136520888221, 386172586800000)
        - F(3124287564689, 50214695731200) * ray.pi2
    )
    for j, amount in enumerate(result):
        print(
            "signed divided moment",
            2 * j,
            amount,
            *ray.enclose(ray.bounds(amount), 10**12),
        )
    assert ray.enclose(ray.bounds(result[3]), 10**12) == (-4111142, -4111141)
    gaps = []
    for i, j, k in combinations((6, 4, 2, 0), 3):
        X, Y, Z = F(j + k, 2), F(i - j, 2), F(j - k, 2)
        assert X + 2 * Y + Z == i and (X + Z) ** 2 == j * j and (X - Z) ** 2 == k * k
        assert all(g > 0 for g in (X, Y, Z))
        gaps.append((X, Y, Z))
    assert gaps == [(3, 1, 1), (2, 1, 2), (1, 2, 1), (1, 1, 1)]
    a, b, c, e = data
    limit = sp.expand(form[3].subs({p: F(a - b, 4), q: F(a - c, 4), r: F(a - e, 4)}))
    assert sp.expand(limit - 12 * result[3]) == 0
    print("gaps", gaps)
    print("six loops at", *data, limit)
    print(
        "real t^6 bounds times 10^12", *ray.enclose(ray.bounds(-limit / 4096), 10**12)
    )


if __name__ == "__main__":
    assert __debug__
    check_trees()
    four()
    six()
