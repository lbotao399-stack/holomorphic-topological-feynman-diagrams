"""Reverse-cycle checks for both five-length formulas, including marked cores."""

from itertools import combinations, permutations, product
from pathlib import Path
from hashlib import sha256
from math import isqrt
import json, runpy
import networkx as nx
from flint import fmpq as Q, fmpz_mat, fmpq_mat

here = Path(__file__).resolve().parent
old = runpy.run_path(str(here / "2026-12-13-cartan-star.py"))
cartan = old["CARTAN"]


def determinant(C, t):
    return int(
        (
            fmpz_mat([[v * r for v, r in zip(row, t)] for row in C])
            * fmpz_mat(C).transpose()
        ).det()
    )


def pencil(E, x, y):
    C, _ = old["frame"](E)

    def table(i, j):
        t = list(range(1, len(E) + 1))
        t[x], t[y] = i, j
        z = {r: determinant(C, [*r, *t[3:]]) for r in product([0, 1], repeat=3)}
        constant = z[(0, 0, 0)]
        u = [z[tuple(int(j == k) for j in range(3))] - constant for k in range(3)]
        m = [
            z[tuple(int(j != k) for j in range(3))] - constant - sum(u) + u[k]
            for k in range(3)
        ]
        assert len(set(m)) == 1 and z[1, 1, 1] == constant + sum(u) + 3 * m[0]
        assert sum(u) % 2 == 0
        b = [sum(u) // 2 - w for w in u]
        assert constant * m[0] == sum(h * k for h, k in combinations(b, 2))
        return [m[0], constant, *b, *u]

    a = table(0, 0)
    b = [v - w for v, w in zip(table(1, 0), a)]
    c = [v - w for v, w in zip(table(0, 1), a)]
    d = [v - w - r - s for v, w, r, s in zip(table(1, 1), a, b, c)]
    assert min(a + b + c + d) >= 0 and all(w + v > 0 for w, v in zip(a + b, c + d))
    assert d[0] == d[3] == d[4] == 0
    assert table(3, 5) == [w + 3 * r + 5 * s + 15 * v for w, r, s, v in zip(a, b, c, d)]

    def angular(i, j):
        return [
            a[i] * b[j] - b[i] * a[j],
            a[i] * d[j] + c[i] * b[j] - b[i] * c[j] - d[i] * a[j],
            c[i] * d[j] - d[i] * c[j],
        ]

    assert all(any(angular(i, j)) for i, j in combinations(range(8), 2))
    for j in (5, 6, 7):
        s, t, u = angular(0, j)
        assert 4 * s * u == t * t and all(v >= 0 and isqrt(v) ** 2 == v for v in [s, u])
    for k in range(1, 30):
        test = [Q(r + k * v, s + k * w) for r, s, v, w in zip(a, b, c, d)]
        if len(set(test)) == 8:
            break
    assert len(set(test)) == 8
    return dict(
        pair=[x, y],
        constant=[a[:5], b[:5]],
        linear=[c[:5], d[:5]],
        test=k,
        roots=[str(-z) for z in test],
    )


def avoid(E, forbid):
    edges = list(map(tuple, E))
    G = []
    for w in permutations(range(8)):
        image = [tuple(sorted((w[i], w[j]))) for i, j in E]
        if set(image) == set(edges):
            G.append([edges.index(e) for e in image])
    return [i for i in range(12) if all(h[i] in forbid for h in G)]


def adjacent():
    rows = json.loads((cartan / "adjacent.json").read_text())["cores"]
    entries = json.loads((cartan.parent / "census/receipt_10.json").read_text())[
        "census"
    ]["core_rows"]
    for j, item in rows.items():
        row = pencil(entries[int(j)]["edges"], *item["pair"])
        assert row["constant"] == item["constant"] and row["linear"] == item["linear"]
    small = json.loads((cartan / "fractions5.json").read_text())["cores"]
    result = []
    for h, row in zip(((3, 11), (7, 10), (7, 11)), small):
        E = row["edges"]
        assert {i for i, e in enumerate(E) if 0 in e or 5 in e} == {0, 1, 2, *h}
        assert not avoid(E, [0, 1, 2, *h])
        result.append(pencil(E, *h))
    return result


def triangle(E, order):
    e, i, j = order
    C, _ = old["frame"](E)

    def index(u, v):
        return E.index(sorted((u, v)))

    outer = [
        next(a + b - v for a, b in E if v in (a, b) and a + b - v not in order)
        for v in (i, j, e)
    ]
    assert len(set(outer)) == 3
    y, z, tail = [index(v, u) for v, u in zip((i, j, e), outer)]
    points = [index(e, i), index(e, j), tail, index(i, j), y]
    rest = [k for k, p in enumerate(E) if not set(p).intersection(order)]
    links = [E[k] for k in rest]
    graph = nx.Graph(links)
    assert all(nx.is_connected(graph.subgraph(set(graph) - {drop})) for drop in outer)
    D, route = old["frame"](links)

    def metric(left, right):
        L = fmpq_mat([[v * (1 + r) for v, r in zip(row, rest)] for row in left])
        return L * fmpq_mat(right).transpose()

    paths = [route(v, outer[2]) for v in outer[:2]]
    M = metric(D, D)
    off = metric(D, paths)
    H = metric(paths, paths) - off.transpose() * M.inv() * off
    V = M.det()
    A0, B, C0 = H[0, 0] - H[0, 1], H[1, 1] - H[0, 1] + (z + 1), H[0, 1]
    assert min(A0, B, C0) > 0
    # Evaluate the full metric at 32 new points, without a Laplacian.
    for r in product([3, 7], repeat=5):
        t = list(range(1, len(E) + 1))
        for k, v in zip(points, r):
            t[k] = v
        u, v, w, x, h = r
        A = A0 + h
        Q = x + A + B
        f, g, l = u + A * x / Q, v + B * x / Q, w + C0 + A * B / Q
        assert determinant(C, t) == V * Q * (f * g + g * l + l * f)
    return [*order, *points, *map(str, (V, A0, B, C0))]


def triangles():
    big = json.loads((cartan.parent / "census/receipt_10.json").read_text())["census"][
        "core_rows"
    ]
    ids = sorted(map(int, json.loads((cartan / "core.json").read_text())["ranks"]))
    small = json.loads((cartan / "fractions5.json").read_text())["cores"]
    result = {}
    digest = sha256()
    for k in ids + list(range(4)):
        E = (small if k < 4 else big)[k]["edges"]
        tests = [
            triangle(E, w)
            for T in combinations(range(8 if k < 4 else 10), 3)
            if all(list(edge) in E for edge in combinations(T, 2))
            for w in permutations(T)
        ]
        if k >= 4 and tests:
            digest.update(
                (json.dumps([k, tests], separators=(",", ":")) + "\n").encode()
            )
        if tests:
            result[k] = len(tests)
    five = json.loads((cartan / "five_lengths.json").read_text())
    assert digest.hexdigest() == five["sha256"]
    assert avoid(small[3]["edges"], [4, 3, 5, 11, 1]) == []
    assert avoid(small[0]["edges"], [6, 7, 8, 9, 10]) == [6, 7, 9]
    assert not set(
        avoid(small[0]["edges"], [j for j in range(12) if j != 9])
    ).intersection([6, 7, 9])
    return dict(
        orders=result,
        determinants=32 * sum(result.values()),
        large_digest=digest.hexdigest(),
    )


if __name__ == "__main__":
    print(json.dumps(dict(triangles=triangles(), adjacent=adjacent()), indent=2))
