"""Original graph tests for the exponential rate of angular jet coefficients."""

from fractions import Fraction as Q
from flint import fmpq_mat
import json


def graph(g, k):
    edges = [(i, (i + 1) % 4) for i in range(4)]
    cycles = [[1] * 4]
    inner, outer = 2, 3
    for step in range(1, g):
        old = outer if step < k - 1 else inner
        left, right = edges[old]
        path = [left, 2 * step + 2, 2 * step + 3, right]
        c = [-int(i == old) for i in range(len(edges))]
        for row in cycles:
            row.extend([0] * 3)
        cycles.append(c + [1] * 3)
        if old == outer:
            outer = len(edges) + 2
        inner = len(edges) + 1
        edges.extend(zip(path, path[1:]))
    # Put two planar labels on each edge complementary to the greedy tree.
    parent = list(range(2 * g + 2))

    def rep(i):
        while parent[i] != i:
            i = parent[i]
        return i

    nxt = 2 * g + 2
    S = []
    extended = [[] for _ in cycles]
    for i, (left, right) in enumerate(edges):
        a, b = rep(left), rep(right)
        path = [left, right]
        if a == b:
            path = [left, nxt, nxt + 1, right]
            nxt += 2
        else:
            parent[a] = b
        if i == 3:
            chosen = len(S) + len(path) - 2
        S.extend(zip(path, path[1:]))
        for r, z in zip(extended, cycles):
            r.extend([z[i]] * (len(path) - 1))
    assert S[chosen][1] == 0 and nxt == 4 * g + 2
    return S, extended, chosen


def test(g, k):
    e, c, chosen = graph(g, k)
    assert len(e) == 5 * g + 1
    V = range(1, 4 * g + 2)
    M = fmpq_mat([[int(i == v) - int(j == v) for v in V] for i, j in e])
    assert fmpq_mat(c) * M == fmpq_mat(g, len(V))
    assert sum(0 in edge for edge in e) == k
    labels = [i for i in V if i != 1 and sum(i in a for a in e) == 2]
    assert len(labels) == 2 * g + k

    def raw(i, j):
        return pow((5 * i + j + 7), 11, 1009) + 1

    src = [
        [
            raw(i, j) if i in labels and (i < 2 * g + 2 or j in (1, 2)) else 0
            for j in range(5)
        ]
        for i in V
    ]
    for j in [2, 3, 4]:
        src[0][j] = -sum(row[j] for row in src)
    mass = -src[0][2]
    cutoff = mass - min(src[i - 1][2] for i in labels)
    # 1 connects the flux to the scalar network. The chosen end lies above edge 3.
    t = [
        (
            (10**12 + i)
            if i == 1 or (0 in a and i not in (0, chosen))
            else 1 + (14 * i + 5 * i * i) % 31
        )
        for i, a in enumerate(e)
    ]
    conduct = fmpq_mat(
        [[str(Q(int(i == j), r)) for i in range(len(e))] for j, r in enumerate(t)]
    )
    rhs = fmpq_mat([s + [int(i == e[chosen][0])] for i, s in zip(V, src)])
    phi = (M.transpose() * conduct * M).solve(rhs)
    u = [Q(str(phi[i, 5])) / t[chosen] for i in range(len(V))]
    assert all(0 < v < 1 for v in u)
    rate = sum(src[i - 1][2] * (u[i - 1] - u[0]) for i in labels)
    assert cutoff < rate < mass and phi[0, 1] > 0
    y = conduct * M * phi
    minor = fmpq_mat(
        [[y[i, j] * row[i] for i in range(1, len(e))] for j in range(5) for row in c]
    ).det()
    assert minor
    return dict(
        genus=g,
        hits=k,
        planar=2 * g,
        labels=len(labels),
        upper=mass,
        subset=cutoff,
        attained=str(rate),
        cofactor=str(minor),
        flux_voltage=str(phi[0, 1]),
    )


if __name__ == "__main__":
    print(
        json.dumps(
            [test(g, k) for g in range(1, 11) for k in range(2, g + 2)], indent=2
        )
    )
