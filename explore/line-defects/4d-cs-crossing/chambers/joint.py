"""Current maps and exact structural tests on ordered Wilson graphs."""

from collections import Counter
from itertools import product
from math import comb, factorial, prod
from functools import cache
import json

from flint import fmpz_mat
import sympy as S

from chamber import Graph
from links import Link, chain, representatives, cores


def connected_parts(g):
    label = list(range(g.v + g.l))
    for i, j in g.edges:
        start, end = label[i], label[j]
        label = [start if a == end else a for a in label]
    return [[i for i in range(g.l) if label[i] == k] for k in sorted(set(label))]


def crossing_cases(h):
    # Connected internal graph, one representative order per assignment
    # of its remaining slots to the two lines, up to swaps at one vertex.
    for v in range(max(h - 1, 1), 2 * h - 1):
        l = 2 * h - v
        for G in cores(v):
            edges = sorted(G.edges())
            if len(edges) != v + h - l:
                continue
            free = [3 - G.degree(i) for i in range(v)]
            for left in product(*(range(x + 1) for x in free)):
                r = sum(left)
                if r in (0, l):
                    continue
                triples = [[] for _ in range(v)]
                labels = iter(range(l))
                for counts in (left, [a - b for a, b in zip(free, left)]):
                    for i, n in enumerate(counts):
                        triples[i].extend(next(labels) for _ in range(n))
                for e, (i, j) in enumerate(edges, l):
                    triples[i].append(e)
                    triples[j].append(e)
                g = Graph(range(r), range(r, l), triples)
                if not g.zero:
                    yield g


def vec(g, p, edge=None, sign=1):
    # Exact value and logarithmic derivatives at positive integer heat weights.
    row = [0] * (1 + g.E)
    for exp, s in p.items():
        ind = [i for i, n in enumerate(exp[: g.E]) if n]
        if edge is not None:
            assert edge not in ind
            ind.append(edge)
        z = int(s) * sign * prod((2 * i + 3) for i in ind)
        row[0] += z
        for i in ind:
            row[i + 1] += z
    return row


def check(g, z=None):
    ward = z is not None
    E, D, l, v = g.E, g.D, g.l, g.v
    parts = connected_parts(g)
    F = g.U if ward else g.T
    root = vec(g, F)
    currents = [None] * l
    count = 0
    for e, (a, b) in enumerate(g.edges):
        for i, s in ((a, 1), (b, -1)):
            if i >= l:
                continue
            if ward:
                assert i == a
                selected = [(-1, g.N[e][1]), (-z, g.N[e][0])]
            else:
                selected = [(s if i < g.m else -s, g.M[e])]
            for sign, P in selected:
                for power, j in P.items():
                    assert power[e] == 0 and abs(j) == 1
                    u = list(power)
                    u[e] = 1
                    assert F[tuple(u)] == 1
                    count += 1
            values = [vec(g, P, e, t) for t, P in selected]
            currents[i] = [sum(col) for col in zip(*values)]
    assert all(W[0] > 0 for W in currents)

    def total(indices):
        indices = list(indices)
        return [sum(currents[i][j] for i in indices) for j in range(E + 1)]

    if ward:
        assert len(parts) == 1
        assert total(range(l)) == [(1 + z) * x for x in root]
    else:
        assert total(range(g.m)) == root
        for part in parts:
            assert total(i for i in part if i < g.m) == total(
                i for i in part if i >= g.m
            )
    # Rank after clearing denominator squares and multiplying columns by heat.
    jac = fmpz_mat(
        [
            [row[j] * root[0] - row[0] * root[j] for j in range(1, E + 1)]
            for row in currents
        ]
    )
    rank = jac.rank()
    assert rank == l - 1 - (0 if ward else len(parts))
    # Radial resolvent and independent Newton recursion through degree twelve.
    roots = [(2 * i - 5) * row[0] for i, row in enumerate(currents)]
    H = [1] + [0] * 12
    for w in roots:
        for i in range(1, len(H)):
            H[i] += w * H[i - 1]
    for i in range(1, len(H)):
        assert i * H[i] == sum(
            H[i - j] * sum(w**j for w in roots) for j in range(1, i + 1)
        )
    d = E + D - 2
    a = 1 + (l + 1) * v if ward else (l + 2) * (v + 1)
    bound = comb(d, E - 1) * a ** (E - 1) * 2 ** (D - 1)
    return [E, l, len(parts), rank, count, bound]


def summary(rows):
    return dict(
        rows=len(rows),
        incidence_comparisons=sum(x[-2] for x in rows),
        ranks=dict(sorted(Counter(x[3] for x in rows).items())),
        largest_chart_bound=max(x[-1] for x in rows),
    )


def integrated_chain():
    @cache
    def M(j, p):
        q = 2 + sum(j) - p
        if min(p, q) <= 0:
            return 0
        return chain("cde", j, (p, q)) / (factorial(p) * factorial(q))

    def step(j, i):
        return tuple(n + int(t == i) for t, n in enumerate(j))

    n = 0
    for j in product(range(5), repeat=3):
        if sum(j) > 4:
            continue
        for p in range(1, sum(j) + 3):
            assert (
                S.expand(
                    sum(M(step(j, i), p) for i in range(3)) - M(j, p) - M(j, p - 1)
                )
                == 0
            )
            n += 1
    return n


def replay():
    out = {}
    for h in (2, 3, 4):
        triples = sorted({t for w, t, k in representatives(h) if len(w) >= 3}, key=str)
        rows = []
        for T in triples:
            l = 2 * h + 2 - len(T)
            g = Link(range(l), T)
            if not g.zero:
                for z in (0, 2):
                    rows.append(check(g, z))
        out["ward " + str(h)] = summary(rows)
    for h in (3, 4):
        out["crossing " + str(h)] = summary([check(g) for g in crossing_cases(h)])
    controls = [
        Graph((0, 1, 2), (3, 4, 2), ((0, 3, 5), (1, 4, 5))),
        Graph((0, 1, 2, 3), (4, 5, 6, 7), ((0, 4, 8), (1, 5, 8), (2, 6, 9), (3, 7, 9))),
        Graph((0, 1, 2, 3), (3, 1, 0, 2), []),
        Graph((0,), (0,), []),
    ]
    out["mixed_or_direct"] = [check(g) for g in controls]
    out["chain_shifts"] = integrated_chain()
    return out


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2))
