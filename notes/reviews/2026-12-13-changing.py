"""Boundary-subset, treewidth and signed rigidity tests for the changing terminals."""

from collections import Counter
from functools import cache
from itertools import combinations
from pathlib import Path
import json

from flint import fmpz_mat as Mat
import networkx as nx

HERE = Path(__file__).resolve().parent
CASES = json.loads((HERE / "2026-12-13-source-support-weight.json").read_text())[
    "cores"
]
CLAIMS = json.loads(
    (
        HERE.parents[1] / "explore/circuit-general/source-support/changing.json"
    ).read_text()
)
EXCEPTION = {
    17: [],
    34: [(4, 5)],
    38: [(2, 6)],
    54: [(1, 5), (4, 6)],
    61: [(1, 5), (3, 7)],
    66: [(4, 8), (5, 6), (7, 9)],
    71: [(0, 1), (2, 6), (5, 7)],
}


def triples(G, three=False):
    """State variables are connected subsets only. No terminal carried forward."""
    V = frozenset(G)
    M = {v: frozenset(G[v]) for v in G}

    def boundary(I):
        return frozenset().union(*(M[t] for t in I)) - I

    def components(I):
        while I:
            J = frozenset([min(I)])
            while new := boundary(J) & I:
                J |= new
            yield J
            I -= J

    @cache
    def test(I):
        T = boundary(I)
        if three:
            assert len(T) >= 3
        if len(T) > 3:
            return False
        ys = (
            I if len(T) < 3 else {next(iter(M[t] & I)) for t in T if len(M[t] & I) == 1}
        )
        return any(all(test(J) for J in components(I - {y})) for y in ys)

    return [
        a
        for a in combinations(sorted(V), 3)
        if all(test(J) for J in components(V - set(a)))
    ]


def elimination(G):
    """Width at most three by complete fill on each eliminated neighborhood."""

    @cache
    def go(edges, V):
        if len(V) <= 4:
            return tuple(sorted(V))
        for u in sorted(V):
            near = sorted({v if t == u else t for t, v in edges if u in (t, v)})
            if len(near) > 3:
                continue
            filled = frozenset(e for e in edges if u not in e) | frozenset(
                combinations(near, 2)
            )
            tail = go(filled, V - {u})
            if tail is not None:
                return (u,) + tail
        return None

    return go(frozenset(tuple(sorted(e)) for e in G.edges), frozenset(G))


def census():
    obstruction = nx.Graph(CASES[17]["edges"])
    assert not triples(obstruction, True)
    minimal = []
    for pair in sorted(obstruction.edges):
        H = obstruction.copy()
        H.remove_edge(*pair)
        J = nx.contracted_edge(obstruction, pair, self_loops=False)
        a, b = triples(H), triples(J)
        assert a and b
        minimal.append([pair, len(a), len(b)])
    for u in sorted(obstruction):
        assert triples(obstruction.subgraph(set(obstruction) - {u}))
    entries = []
    weights = Counter()
    assert len(CASES) == len(CLAIMS["rows"]) == 76
    for i, (row, doc) in enumerate(zip(CASES, CLAIMS["rows"], strict=True)):
        assert i == doc["case"]
        G = nx.Graph(row["edges"])
        fill = elimination(G)
        p = triples(G, True)
        dual = nx.Graph(row["dual"]["edges"]) if row["dual"] else None
        d = triples(dual, True) if dual else []
        bounds = []
        for H, accepted, record in ((G, p, doc["primal"]), (dual, d, doc["dual"])):
            assert bool(accepted) == bool(record)
            if accepted:
                assert (
                    len(accepted) == record["triples"]
                    and tuple(record["terminals"]) in accepted
                )
                assert 2 * len(H) - 5 == record["weight"]
                bounds.append(2 * len(H) - 5)
        assert (min(bounds) if bounds else None) == doc["weight"]
        assert not d or p
        assert bool(p) == (fill is not None and i not in EXCEPTION)
        if i in EXCEPTION:
            assert fill
            for pair in EXCEPTION[i]:
                assert G.has_edge(*pair)
                G = nx.contracted_edge(G, pair, self_loops=False)
            assert nx.is_isomorphic(G, obstruction)
        if p:
            weights[doc["weight"]] += 1
        entries.append(dict(index=i, primal=len(p), dual=len(d), order=fill))
    assert sum(weights.values()) == 46
    return dict(
        rows=entries, weights=dict(weights), obstruction=EXCEPTION, minimal=minimal
    )


def family(k, b):
    edges = CASES[35]["edges"][:]
    pos = [(v, v * v) for v in range(1, 9)]
    for j in range(k):
        c, m = len(pos), len(pos) + 1
        pos.extend([(0, 0), (0, 1)])
        edges.extend([(0, m), (m, c), (1, c), (5, c)])
    if b:
        m = len(pos)
        pos.append((0, 1))
        edges.extend([(0, m), (m, 5)])
    n = len(pos) - 2
    assert n == 6 + 2 * k + b and len(edges) == 2 * n + 1
    R = Mat(
        [
            [
                (pos[i][a] - pos[j][a]) * (int(i == v) - int(j == v))
                for a in range(2)
                for v in range(a + 1, n + 2)
            ]
            for i, j in edges
        ]
    )
    incidence = Mat(
        [[int(i == v) - int(j == v) for v in range(1, n + 2)] for i, j in edges]
    )
    trees = int((incidence.transpose() * incidence).det())
    signed = (-1) ** n * int(R.det())
    assert signed == 34836480 * 48**k * (-35) ** b
    if k < 8:
        record = CLAIMS["family"][2 * k + b]
        assert (signed, trees, n) == (
            record["volume"],
            record["trees"],
            record["loops"],
        )
        assert record["weight"] == 11 + 2 * k and record["word"] == min(
            2 * n - 1, 2 * n - k - b
        )
    return [n, signed, trees]


if __name__ == "__main__":
    result = census()
    result["family"] = [family(k, b) for k in range(13) for b in (0, 1)]
    print(json.dumps(result, indent=1))
