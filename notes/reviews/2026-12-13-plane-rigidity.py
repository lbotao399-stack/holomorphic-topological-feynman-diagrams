"""Signed anchored determinants at prescribed charges on all Laman graphs through six loops."""

from collections import defaultdict
from itertools import combinations
from hashlib import sha256
from math import prod
import json
from flint import fmpq as Q, fmpq_mat as Mat
import networkx as nx


def catalog(v, previous):
    buckets = defaultdict(list)

    def add(edges):
        G = nx.Graph(edges)
        signature = tuple(sorted(tuple(sorted(G.degree(y) for y in G[x])) for x in G))
        if not any(nx.is_isomorphic(G, H) for H in buckets[signature]):
            buckets[signature].append(G)

    for P in previous:
        for a, b in combinations(range(v - 1), 2):
            add(P + [(a, v - 1), (b, v - 1)])
        for a, b in P:
            for c in range(v - 1):
                if c not in (a, b):
                    add([p for p in P if p != (a, b)] + [(x, v - 1) for x in (a, b, c)])
    result = []
    for group in buckets.values():
        for G in group:
            a, b = min(tuple(sorted(e)) for e in G.edges)
            order = [a, b] + sorted(set(G) - {a, b})
            E = sorted(
                tuple(sorted([order.index(i), order.index(j)])) for i, j in G.edges
            )
            assert len(E) == 2 * v - 3 and E[0] == (0, 1)
            for k in range(2, v):
                assert all(
                    sum(i in S and j in S for i, j in E) <= 2 * k - 3
                    for S in combinations(range(v), k)
                )
            result.append(E)
    return sorted(result)


def matrix(E, n):
    B = Mat([[int(i == a) - int(j == a) for a in range(1, n + 2)] for i, j in E])
    tree = []
    for t in reversed(range(2 * n + 1)):
        if Mat([B.tolist()[i] for i in tree + [t]]).rank() > len(tree):
            tree.append(t)
    chord = [j for j in range(len(E)) if j not in tree]
    T = Mat([B.tolist()[j] for j in tree])
    D = -Mat([B.tolist()[j] for j in chord]) * T.inv()
    C = Mat(
        [
            [int(j == c) if j in chord else D[i, tree.index(j)] for j in range(len(E))]
            for i, c in enumerate(chord)
        ]
    )
    assert C * B == Mat(n, n + 1)
    return B, C


def diagonal(values):
    return Mat(
        [[int(i == j) * x for j in range(len(values))] for i, x in enumerate(values)]
    )


def chart(E, B, C, first):
    n = C.nrows()
    src = Mat([[x] for x in first])
    seed = str((E, first))
    g = (n + 1) * (n + 2) // 2 + 1
    for j in range(100000):
        data = sha256((seed + "g" + str(j)).encode()).digest()
        conductance = [1 + (a % g if j else 0) for a in data[: len(E)]]
        W = diagonal(conductance)
        L = B.transpose() * W * B
        X = L.inv() * src
        if len({str(x) for x in X.entries()} | {"0"}) == n + 2:
            break
    assert len({str(x) for x in X.entries()} | {"0"}) == n + 2
    assert (B.transpose() * W * diagonal((B * X).entries())).rank() == n + 1
    for h in range(100000):
        data = sha256((seed + "y" + str(h)).encode()).digest()
        Y = Mat([[0]] + [[data[i] % sum(i in e for e in E)] for i in range(2, n + 2)])
        u, v = B * X, B * Y
        R = Mat(
            [
                [B[a, k] * u[a, 0] for k in range(n + 1)]
                + [B[a, k] * v[a, 0] for k in range(1, n + 1)]
                for a in range(len(E))
            ]
        )
        if R.det():
            break
    assert R.det()
    I, J = W * u, W * v
    S = C * diagonal([Q(1, c) for c in conductance])
    assert B.transpose() * I == src and B.transpose() * J == L * Y
    assert S * I == S * J == Mat(n, 1)
    U = L.det() / prod(conductance)
    assert U == (S * C.transpose()).det()
    V = Mat(
        [
            [C[i, j] * T[j, 0] for j in range(1, len(E))]
            for T in (I, J)
            for i in range(n)
        ]
    )
    D = V.det() * conductance[0] / U**2
    assert D * u[0, 0] * U**2 == (-1) ** (n + 1) * R.det() * prod(conductance)
    return dict(
        first=first,
        conductance=conductance,
        ordinates=list(map(int, Y.entries())),
        density=str(D),
        determinant=str(R.det()),
        unit=j == 0,
        tries=h + 1,
    )


def trials(n, graphs):
    total = unit = 0
    bound = 0
    digest = sha256()
    for E in graphs:
        B, C = matrix(E, n)
        for first in [list(map(int, r)) for r in B.tolist()] + [list(range(1, n + 2))]:
            result = chart(E, B, C, first)
            total += 1
            unit += result["unit"]
            bound = max(bound, result["tries"])
            digest.update(json.dumps([E, result], separators=(",", ":")).encode())
    return dict(
        loops=n,
        graphs=len(graphs),
        trials=total,
        unit=unit,
        most_ordinate_trials=bound,
        digest=digest.hexdigest(),
        last=[E, result],
    )


if __name__ == "__main__":
    graphs = [[(0, 1)]]
    report = []
    for n in range(1, 7):
        graphs = catalog(n + 2, graphs)
        report.append(trials(n, graphs))
    print(json.dumps(report, indent=1))
