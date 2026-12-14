"""Primal trees, dual signed forest determinant and cube 298 opposite-column shifts."""

from collections import Counter
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
from math import factorial
import gzip, json, sys
import networkx as nx
from flint import fmpz_mat as Mat

E = (
    (0, 1),
    (0, 2),
    (0, 3),
    (1, 4),
    (1, 5),
    (2, 6),
    (2, 4),
    (3, 6),
    (3, 5),
    (4, 7),
    (5, 7),
    (6, 7),
)
D = (
    (2, 0),
    (0, 1),
    (1, 2),
    (3, 0),
    (2, 3),
    (4, 1),
    (0, 4),
    (1, 5),
    (5, 2),
    (3, 4),
    (5, 3),
    (4, 5),
)
F = list(combinations(range(6), 2))
idx = lambda i, j: F.index(tuple(sorted((i, j))))
cuts = [
    (len(S) - 1, tuple(F.index(e) for e in combinations(S, 2)))
    for k in range(2, 6)
    for S in combinations(range(6), k)
]


def trees():
    B = Mat([[int(i == u) - int(i == v) for u, v in E] for i in range(8)])
    C = Mat([[int(i == u) - int(i == v) for i in range(5)] for u, v in D])
    assert (B * C).is_zero()
    A = C.tolist()

    def det(T):
        return int(Mat([A[i] for i in T]).det())

    alltrees = 0
    expected = {}
    actual = {}
    for T in combinations(range(12), 7):
        G = nx.Graph()
        G.add_nodes_from(range(8))
        G.add_edges_from(E[i] for i in T)
        dual = tuple(i for i in range(12) if i not in T)
        assert bool(det(dual)) == nx.is_tree(G)
        if not nx.is_tree(G):
            continue
        assert abs(det(dual)) == 1
        alltrees += 1
        if 0 not in T:
            continue
        G.remove_edge(0, 1)
        root = nx.node_connected_component(G, 0)
        w = int(6 in root) - int(7 in root)
        if w:
            expected[dual] = w
    for S in combinations(range(12), 4):
        v = -det(S + (0,)) * det(S + (11,))
        if v:
            actual[tuple(sorted(S + (11,)))] = v
    assert expected == actual
    return dict(
        primal=alltrees,
        terms=len(actual),
        sum=sum(actual.values()),
        positive=sum(x > 0 for x in actual.values()),
    )


def check(a, q):
    assert sum(a) == 5 * q
    for cap, slots in cuts:
        assert sum(a[k] for k in slots) < cap * q


def digest(rows):
    h = sha256()
    for a, c in sorted(rows.items()):
        if c:
            h.update((json.dumps([a, c], separators=(",", ":")) + "\n").encode())
    return dict(terms=sum(bool(c) for c in rows.values()), sha256=h.hexdigest())


def gaussian(path):
    shifted = Counter()
    count = 0
    h = sha256()
    corner = 0
    with gzip.open(path) as f:
        for line in f:
            tag, vec, z = json.loads(line)
            if tag != "D":
                continue
            h.update(line)
            count += 1
            a = [0] * 15
            for e, t in zip(D, vec):
                a[idx(*e)] = t
            assert a[idx(4, 5)] == 7
            assert all(1 <= a[idx(4, i)] <= 6 for i in (0, 1, 3))
            assert a[idx(4, 2)] == 0
            check(a, 8)
            b = [2 * v for v in a]
            b[idx(4, 5)] += 1
            b[idx(0, 2)] -= 1
            check(b, 16)
            for i in (0, 1, 3):
                # 2 (x2-x0).(x4-xi) from two endpoint differences.
                for u, s in ((2, 1), (0, -1)):
                    for v, t in ((4, 1), (i, -1)):
                        if u == v:
                            continue
                        c = a[:]
                        c[idx(4, i)] += 1
                        c[idx(u, v)] -= 1
                        shifted[tuple(c)] -= s * t * z * a[idx(4, i)]
                        corner += 1
    for a in shifted:
        check(a, 8)
    assert len(shifted) == 319326
    out = digest(shifted)
    assert out["terms"] == 315577
    permutations = []
    for i, j in product(range(2), repeat=2):
        p = list(range(6))
        if i:
            p[1], p[3] = 3, 1
        if j:
            p[0], p[2], p[4], p[5] = 2, 0, 5, 4
        permutations.append([idx(p[x], p[y]) for x, y in F])
    canonical = Counter()
    for a, z in shifted.items():
        if z:
            canonical[min(tuple(a[k] for k in p) for p in permutations)] += z
    return dict(
        inputs=count,
        input_sha256=h.hexdigest(),
        raw_shifts=corner,
        distinct_shifts=len(shifted),
        strict_finite_sets=len(cuts),
        signed_denominator=112 * factorial(7),
        collected=out,
        four_permutations=digest(canonical),
    )


if __name__ == "__main__":
    print(
        json.dumps(dict(tree=trees(), transfer=gaussian(Path(sys.argv[1]))), indent=1)
    )
