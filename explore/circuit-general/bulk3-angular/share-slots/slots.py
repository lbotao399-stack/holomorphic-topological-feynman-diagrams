"""Five simultaneous current slots and the obstruction to a fixed pair in the unit frame."""

from collections import Counter
from itertools import combinations
from math import prod
from pathlib import Path
import sys, json

from flint import fmpq as Q, fmpq_mat as Matrix

sys.path.insert(0, str(Path(__file__).resolve().parents[4] / "notes/reviews"))
from verify_20261213_bulk3_angular import DATA, original


def charts(i):
    edges = list(map(tuple, DATA[i]["edges"]))
    graph = [[] for _ in range(12)]
    for u, v in edges:
        graph[u].append(v)
        graph[v].append(u)
    chains = []
    for u in range(8):
        for v in sorted(graph[u]):
            path = [u, v]
            while path[-1] >= 8:
                (w,) = set(graph[path[-1]]) - {path[-2]}
                path.append(w)
            if path[-1] > u:
                chains.append(path)

    def edge(a, b):
        return edges.index(tuple(sorted((a, b))))

    pairs = []
    for u in range(8, 12):
        (path,) = [q for q in chains if u in q]
        j = path.index(u)
        pairs.append((edge(u, path[j - 1]), edge(u, path[j + 1])))
    blocks = [[edge(a, b) for a, b in zip(path, path[1:])] for path in chains]
    assert len(blocks) == 12 and sorted(sum(blocks, [])) == list(range(16))
    return blocks, pairs


def samples(i):
    blocks, pairs = charts(i)
    solve = original(i)
    t = list(range(1, 17))
    lengths = [sum(t[x] for x in path) for path in blocks]
    ts = [list(t)]
    for a, b in pairs:
        u = list(t)
        delta = t[b] * Q(1, 2)
        u[a] += delta
        u[b] -= delta
        assert lengths == [sum(u[x] for x in path) for path in blocks]
        ts.append(u)
    return [solve(x)[1].tolist() for x in ts], ts


UNIT = [(0, 0), (0, 1), (0, 2), (1, 1), (15, 0)]
ROT = Matrix([[2, 2, 1], [-1, 2, -2], [-2, 1, 2]]) * Q(1, 3)


def positive(index):
    rows, ts = samples(index)
    unit = Matrix([[x[e][a] for e, a in UNIT] for x in rows]).det()
    rotated = [Matrix(x) * ROT.transpose() for x in rows]
    pair = Matrix(
        [[x[0, a] for a in range(3)] + [x[15, a] for a in range(2)] for x in rotated]
    ).det()
    assert unit and pair, index
    return [str(unit), str(pair)]


def trees(index):
    blocks, partners = charts(index)
    edges = DATA[index]["edges"]
    core = [tuple(sorted(v for j in B for v in edges[j] if v < 8)) for B in blocks]
    block = {j: e for e, B in enumerate(blocks) for j in B}
    pins = [block[t[0]] for t in partners]
    for chosen in combinations(range(12), 7):
        g = [[] for _ in range(8)]
        for e in chosen:
            u, v = core[e]
            g[u].append((v, e, 1))
            g[v].append((u, e, -1))
        path = {7: [0] * 12}

        def visit(v):
            for u, e, eps in g[v]:
                if u in path:
                    continue
                path[u] = path[v].copy()
                path[u][e] = -eps
                visit(u)

        visit(7)
        if len(path) < 8:
            continue

        def cycle(pin):
            e = pins[pin]
            if e in chosen:
                return [0] * 12
            a, b = core[e]
            return [int(i == e) + path[b][i] - path[a][i] for i in range(12)]

        def shift(slot, pin):
            e = pins[pin]
            if e != block[slot]:
                return 0
            return int(blocks[e].index(slot) <= blocks[e].index(partners[pin][0]))

        def base(slot, pin):
            return path[core[pins[pin]][0]][block[slot]] - shift(slot, pin)

        cycles = [cycle(j) for j in range(4)]
        responses = [
            [
                (cycles[i][block[e]], base(e, i) - base(e, 3), -cycles[3][block[e]])
                for e in range(16)
            ]
            for i in range(3)
        ]
        yield sum(3**e for e in range(12) if e not in chosen), responses


def minor(r, a, b, i, c):
    return r[i][a][0] * r[i][b][c] - r[i][b][0] * r[i][a][c]


def vanish(recs, a, b, i, j):
    ids = [[], [], [], []]
    for key, r in recs:
        for dst, k, c in zip(ids, [i, j, i, j], [1, 2, 2, 1]):
            t = minor(r, a, b, k, c)
            if t:
                dst.append((key, t))
    out = Counter()
    for first, second, sgn in [(ids[0], ids[1], 1), (ids[2], ids[3], -1)]:
        for u, k in first:
            for v, l in second:
                out[u + v] += sgn * k * l
    return not any(out.values())


def tree_check(i, recs):
    """Compare all tree responses with all original sampled segment currents."""
    M, ts = samples(i)
    blocks, pairs = charts(i)
    core_edges = DATA[i]["edges"]
    lengths = [sum(ts[0][x] for x in path) for path in blocks]
    weights = [
        prod(lengths[j] for j in range(12) if (key // 3**j) % 3) for key, r in recs
    ]
    total = sum(weights)
    signs = [None] * 16
    for B in blocks:
        a = min(v for j in B for v in core_edges[j] if v < 8)
        for e in B:
            u, v = core_edges[e]
            assert a in (u, v)
            signs[e] = 1 if a == u else -1
            a = u + v - a
    coeff = [
        [
            [
                Q(sum(w * r[j][e][k] for w, (_, r) in zip(weights, recs)), total)
                for k in range(3)
            ]
            for e in range(16)
        ]
        for j in range(3)
    ]
    for row, t in zip(M, ts):
        shares = []
        for a, b in pairs:
            (block,) = [h for h in blocks if a in h]
            shares.append(
                Q(sum(t[e] for e in block[: block.index(a) + 1]))
                / sum(t[e] for e in block)
            )
        for j in range(3):
            for e in range(16):
                B, A, T = coeff[j][e]
                assert A + B * shares[j] + T * shares[3] == signs[e] * row[e][j]


def obstruction():
    cases = [
        (a, b, i, j)
        for a, b in combinations(range(16), 2)
        for i, j in combinations(range(3), 2)
    ]
    witnesses = {}
    counts = []
    for index in range(3):
        data = list(trees(index))
        assert len(data) == 168
        tree_check(index, data)
        excluded = [t for t in cases if t not in witnesses and vanish(data, *t)]
        counts.append(len(excluded))
        witnesses.update({t: index for t in excluded})
    assert counts == [321, 34, 5] and len(witnesses) == 360
    return dict(excluded=counts, witnesses=[witnesses[t] for t in cases])


def main():
    assert ROT.det() == 1 and ROT * ROT.transpose() == Matrix(
        [[int(a == b) for b in range(3)] for a in range(3)]
    )
    assert len(DATA) == 410
    return dict(
        unit=UNIT,
        rotation=[[str(v) for v in row] for row in ROT.tolist()],
        determinants=[positive(i) for i in range(410)],
        **obstruction()
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    print(json.dumps(main(), separators=(",", ":")))
