"""Residue and tangent representations at the rank-two discriminant."""

from collections import Counter
from itertools import product
import json
import sympy as S


def character(m, c, special=0):
    # Sym^m E tensor exterior^c E tensor E^special for the spin doublet.
    C = Counter()
    for i in range(m + 1):
        for j in ((1, -1) if c == 1 else (0,)):
            for z in product((1, -1), repeat=special):
                C[m - 2 * i + j + sum(z)] += 1
    return {d: C[d] - C[d + 2] for d in range(m + c + special + 1) if C[d] != C[d + 2]}


def test_characters():
    count = 0
    for W in range(4, 129):
        for c in (0, 1, 2):
            assert min(character(W - c, c)) >= W - 2
            assert min(character(W - 1 - c, c, 1)) >= W - 4
            count += 2
        q = character(W - 2, 1, 1)
        assert q[W - 4] == 1
    return count


def traceless(prefix):
    a, b, c = S.symbols(prefix + "0:3")
    return S.Matrix([[a, b], [c, -a]])


def trace_variation():
    # One odd variation at a time, so its coefficient can be commuting.
    A = traceless("a")
    U, V = traceless("u"), traceless("v")
    C, D = traceless("c"), traceless("d")

    def bracket(U, V):
        return U * V - V * U

    def T(U, V):
        return S.trace(A * bracket(U, V))

    X, Y = map(lambda u: S.trace(A * u), (U, V))
    Z, W = map(lambda u: S.trace(A * u), (C, D))
    R = T(bracket(C, A), V) + T(U, bracket(D, A))
    F = S.expand(2 * T(U, V) * R + 4 * T(U, V) * (X * W - Y * Z))
    # Exact division proves equality at every point of the cone.
    power = 2 * S.trace(A * A)
    quotient, remainder = S.div(F, S.expand(power), *sorted(A.free_symbols, key=str))
    assert not S.expand(remainder)
    return len(S.expand(quotient).as_ordered_terms())


def traces():
    A = S.Matrix([[0, 1], [0, 0]])
    U, V = traceless("u"), traceless("v")
    X = S.trace(A * U)
    Y = S.trace(A * V)
    assert A * U * A == X * A
    assert (
        S.expand(
            2 * S.trace(A * U * V) - X * (V[0, 0] - V[1, 1]) + (U[0, 0] - U[1, 1]) * Y
        )
        == 0
    )
    assert S.expand(S.trace(A * (U * V - V * U)) - 2 * S.trace(A * U * V)) == 0
    return 3


print(
    json.dumps(
        dict(
            characters=test_characters(),
            trace_identities=traces(),
            quotient_terms=trace_variation(),
        ),
        indent=1,
    )
)
