"""Transverse traces and five-wave bracket tests at arbitrary exponent."""

import json
from math import prod
from sympy import Matrix, symbols, Poly
from itertools import permutations
from itertools import combinations, product


def dot(u, v):
    return sum(x * y for x, y in zip(u, v))


def plus(u, v):
    return tuple(x + y for x, y in zip(u, v))


def cross(u, v):
    return tuple(u[i - 2] * v[i - 1] - u[i - 1] * v[i - 2] for i in range(3))


def equation(ks, vs):
    terms = []
    for i, j in combinations(range(5), 2):
        K = [plus(ks[i], ks[j])] + [ks[s] for s in range(5) if s != i and s != j]
        V = [
            tuple(
                dot(vs[i], ks[j]) * x - dot(vs[j], ks[i]) * y
                for x, y in zip(vs[j], vs[i])
            )
        ] + [vs[s] for s in range(5) if s != i and s != j]
        d = dot(cross(K[0], K[1]), K[2])

        def f(a, b):
            return dot(V[a], K[b]) * dot(V[b], K[a])

        s = f(0, 1) * f(2, 3) + f(0, 2) * f(1, 3) + f(0, 3) * f(1, 2)
        terms.append((i, j, d, s * (-1) ** (i + j - 1)))
    return terms


def character(s):
    # At i use pairings with the two smallest labels unequal to i.
    rows = [[j for j in range(4) if i != j] for i in range(4)]

    def linear(i, j, t):
        # Coefficient at target t after moving pairing j on vector i.
        pos = rows[s[i]].index(s[rows[i][j]])
        return -1 if pos == 2 else int(pos == t)

    return sum(
        prod(linear(i, c[i], c[s[i]]) for i in range(4))
        for c in product(range(2), repeat=4)
    )


def check():
    traces = {}
    for s in permutations(range(4)):
        n = character(s)
        parity = sum(s[i] > s[j] for i, j in combinations(range(4), 2)) % 2
        t = (4 - sum(i == s[i] for i in range(4)), parity)
        if t not in traces:
            traces[t] = [0, n]
        assert traces[t][1] == n
        traces[t][0] += 1
    a = sum((-1) ** p * n * f for (_, p), (n, f) in traces.items())
    sym = sum(n * f for n, f in traces.values())
    assert (a, sym) == (0, 24)
    ks = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (-1, 0, 1), (0, -1, -2)]
    vs = [(0, 0, 1), (0, 0, -1), (0, 1, 0), (0, 1, 0), (0, -2, 1)]
    assert all(not sum(col) for col in zip(*ks))
    assert all(dot(k, v) == 0 for k, v in zip(ks, vs))
    table = equation(ks, vs)
    assert [(d, v) for i, j, d, v in table if d * v] == [(2, -2), (1, 4)]
    x = symbols("x:3")
    ks = ks[:3] + [x, tuple(-1 - u for u in x)]
    minors = [dot(cross(ks[i], ks[j]), ks[k]) for i, j, k in combinations(range(5), 3)]
    ranks = []
    for m in range(2, 13):
        columns = [Poly(f**m, *x).as_dict() for f in minors]
        keys = sorted(set().union(*columns))
        M = Matrix([[c.get(k, 0) for c in columns] for k in keys])
        assert M.rank() == 10
        ranks.append([m, len(keys), 10])
    return dict(
        traces=sorted([*k, *v] for k, v in traces.items()),
        multiplicities=[a // 24, sym // 24],
        bracket=table,
        signed_terms=[[d, v] for i, j, d, v in table if d * v],
        gauge=ranks,
    )


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
