"""Direct orientation and exact fan-transfer tests in class 1099."""

import disk_map as dm
import json
from flint import fmpz_mat as Mat, fmpq as Q
from math import prod
import networkx as nx
from functools import cache
from itertools import combinations


def density(T, t, centroid=False):
    E = dm.tri.diags(T)
    A = Mat([[int(x == i) - int(y == i) for x, y in E] for i in range(9)])
    C = Mat(A.tolist()[3:])
    D = Mat(A.tolist()[1:3])
    J = Mat([[w * int(i == j) for i, w in enumerate(t)] for j in range(18)])
    G = C * J * C.transpose()
    U = G.det()
    Adj = Mat([[int(x) for x in r] for r in (G.inv() * U).tolist()])
    B = -C * J * D.transpose()
    Y = Adj * B
    H = (C.transpose() * Adj * C).tolist()
    I = C.transpose() * Y + D.transpose() * U
    V = Mat(
        [
            [
                3 * B[i, j] - sum(G.tolist()[i]) if centroid else B[i, j] * int(j == 0)
                for j in range(2)
            ]
            for i in range(6)
        ]
    )
    F = [
        [V[i, j]] + [C[i, k] * I[k, j] for k in range(1, 18)]
        for j in range(2)
        for i in range(6)
    ]

    @cache
    def haf(v):
        if not v:
            return 1
        x, *tail = v
        return sum(
            H[x][y] * haf(tuple(tail[:j] + tail[j + 1 :])) for j, y in enumerate(tail)
        )

    total = 0
    for q in combinations(range(1, 18), 6):
        det = Mat([[C[i, k] for k in q] for i in range(6)]).det()
        if not det:
            continue
        hol = Mat([[x for k, x in enumerate(row) if k not in q] for row in F]).det()
        if hol:
            total += det * hol * haf(q) * (-1) ** sum(q)
    return -dm.tri.orientation(T) * Q(total, t[0] * U**9)


def evaluate(T, t, j):
    edges = dm.tri.diags(T)
    H = next(i for i in range(3, 9) if sum(i in e for e in edges) == 7)
    A, B, C = {539: (0, 1, 2), 611: (1, 0, 2), 2033: (1, 2, 0)}[j]
    G = nx.Graph(edges)
    path = nx.shortest_path(G.subgraph(set(G) - {B, H}), A, C)
    rim = path[1:6]
    all_nodes = rim + [H]
    fan = list(zip(path, path[1:])) + [(p, H) for p in path] + [(p, B) for p in rim]
    assert len(path) == 7 and sorted(tuple(sorted(e)) for e in fan) == list(edges)

    def w(i, j):
        return t[edges.index(tuple(sorted((i, j))))] if G.has_edge(i, j) else 0

    def M(ids):
        return Mat(
            [
                [sum(w(i, k) for k in G) if i == q else -w(i, q) for i in ids]
                for q in ids
            ]
        )

    def V(ids, ports):
        return Mat([[w(i, k) for k in ports] for i in ids])

    def transfer(ids, x, y):
        if not ids:
            return 0
        return (V(ids, [x]).transpose() * M(ids).inv() * V(ids, [y]))[0, 0]

    U = M(all_nodes).det()
    X = prod(w(i, k) for i, k in zip(path, path[1:]))
    m = transfer(rim, A, C)
    assert m == Q(X, M(rim).det())
    r = transfer(all_nodes, A, C)
    q = transfer(all_nodes, A, B)
    Y = (M(all_nodes).inv() * V(all_nodes, [A, C, B])).tolist()
    h, k, l = Y[-1]
    assert h + k + l == 1
    d = [a * k - b * h for a, b, c in Y[:-1]]
    checks = dict(disk=j, U=int(U), Ur=int(U * r), generic=all(d))
    if j == 611:
        scalar = -Q(w(A, H))
    elif j == 2033:
        right = rim[1:]
        scalar = (
            4 * w(A, H) * q / r
            + w(A, rim[0]) ** 2 * M(right).det() * transfer(right, B, H) / X
        ) / 5
    else:
        scalar = Q(0)
        values = (M(rim).inv() * V(rim, [A, C, H, B])).tolist()
        for i, p in enumerate(rim, 1):
            ai, ci, gi, bi = values[i - 1]
            fL = transfer(rim[: i - 1], B, H)
            fR = transfer(rim[i:], B, H)
            wR = w(C, H) + transfer(rim[i:], C, H)
            assert wR * bi / ci > fR
            S = Q(U, M(rim).det())
            assert l * S == fL + fR + m * bi * gi / (ai * ci)
            assert k * S == wR + m * gi / ai
            a = fL * ci / m
            b = (k * ai / m * wR * fL + Y[i - 1][1] * (wR * bi / ci - fR)) / r
            scalar += w(p, B) * ((6 - i) * a + (i - 1) * b) / 5
    direct = density(T, t)
    assert 15 * X**2 * (U * r) ** 2 * scalar == direct
    assert scalar < 0 if j == 611 else scalar > 0
    checks.update(scalar=str(scalar), direct=str(direct))
    return checks


def main():
    disks = dm.tri.tri(6)
    data = {}
    points = [
        [1] * 18,
        list(range(1, 19)),
        [i * i % 23 + 1 for i in range(18)],
        [64, 32, 8, 1, 1, 1, 1, 32, 256, 2, 256, 256, 4, 64, 16, 256, 512, 128],
    ]
    for j in [611, 2033, 539]:
        data[j] = [evaluate(disks[j], t, j) for t in points[: 4 if j == 539 else 3]]
        assert data[j][1]["generic"]
    comparison = density(disks[539], points[-1], True)
    assert comparison < 0 and data[539][-1]["generic"]
    return dict(checks=data, centroid_control=str(comparison))


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
