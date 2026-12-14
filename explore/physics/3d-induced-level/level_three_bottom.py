"""Exact bottom transgression of the six-dimensional pole corrections."""

from itertools import combinations
from math import comb
import json

import sympy as sp

b, k, X, Y = sp.symbols("b k X Y")
u = sp.symbols("u1:9")
v = sp.symbols("v1:9")


def jets(variables, q):
    # Ordinary derivatives of a scalar divided by its constant term.
    out = [1]
    for n in range(4):
        out.append(
            sp.expand(
                sum(comb(n, j) * out[n - j] * q * variables[j] for j in range(n + 1))
            )
        )
    return out


def add(A, indices, c):
    if len(set(indices)) < len(indices):
        return
    s = (-1) ** sum(i > j for i, j in combinations(indices, 2))
    key = tuple(sorted(indices))
    A[key] = A.get(key, 0) + s * c


def reduce(A):
    return {i: sp.factor(c) for i, c in A.items() if sp.expand(c)}


def de_rham(A):
    R = {}
    for ids, p in A.items():
        for j, (x, y) in enumerate(zip(u, v), 1):
            add(R, (j,) + ids, sp.diff(p, x) + sp.diff(p, y))
    return reduce(R)


def derivative(A):
    R = {}
    for ids, p in A.items():
        for i, h in enumerate(ids):
            add(R, ids[:i] + (h + 1,) + ids[i + 1 :], p)
        for W in (u, v):
            assert not sp.diff(p, W[-1])
            for x, y in zip(W, W[1:]):
                add(R, ids, sp.diff(p, x) * y)
    return reduce(R)


def translate(A):
    # The first differential has two pure components. Differentiate the first.
    R = de_rham(A)
    L = {ids: f.subs(dict.fromkeys(v, 0)) for ids, f in R.items()}
    M = {ids: f.subs(dict.fromkeys(u, 0)) for ids, f in R.items()}
    assert not reduce({ids: R[ids] - L[ids] - M[ids] for ids in R})
    passed = de_rham(L)
    assert passed == reduce({ids: -f for ids, f in de_rham(M).items()})
    assert all(not set(u + v) & f.free_symbols for f in passed.values())
    return passed


def corrections():
    P = -b * X**3 - 3 * b * X**2 * Y + 3 * X * Y**2 + Y**3
    U, V = jets(u, 1), jets(v, b)
    W = []
    for i in range(4):
        assert all(
            sp.expand(sp.diff(P, X, j) + b * sp.diff(P, Y, j)) == 0 for j in range(2, 5)
        )
        W.append(
            sp.expand(
                sum(
                    c * U[x + 1] * V[y + 1] / ((x + 1) * (y + 1))
                    for (x, y), c in sp.Poly(P, X, Y).terms()
                )
            )
        )
        P = sp.expand(-(sp.diff(P, X) + b * sp.diff(P, Y)) / k)
    assert not P
    for j, w in enumerate(W):
        G = de_rham({(): w})
        if j < 3:
            add(G, (1,), k * W[j + 1])
        for h, p in G.items():
            assert (
                sp.expand(p - p.subs(dict.fromkeys(u, 0)) - p.subs(dict.fromkeys(v, 0)))
                == 0
            )
    records = []
    c = k * b * (b + 1) / 2
    for J in range(10, 15):
        basis = [p for p in combinations(range(1, J), 4) if sum(p) == J]
        vectors = []
        for j in range(4, J - 5):
            spill = {(1, j): k * W[0]}
            expected = {(1, 2, 3, j): c}
            for r in range(J - 6 - j):
                spill = derivative(spill)
                expected = derivative(expected)
            actual = translate(spill)
            assert actual == reduce(expected)
            vectors.append([int(sp.cancel(actual.get(I, 0) / c)) for I in basis])
        rank = sp.Matrix(vectors).rank()
        assert rank == len(basis) - int(J == 14)
        records.append(dict(spin=J, basis=basis, vectors=vectors, rank=rank))
    return dict(factor=str(sp.factor(c)), spins=records)


if __name__ == "__main__":
    print(json.dumps(corrections(), indent=1))
