"""Complete family of triangle-subdivided Z5 first tensors."""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import json

import networkx as nx
from flint import nmod_poly
from sympy import primerange

from z5_general import Z, M, load, primitive
from z5_mixed import multiply


def arrangement(row):
    G = nx.Graph()
    G.add_edges_from(row["edges"], length=1)
    assert row["S0"] == [8, 9, 10, 11]
    for v in row["S0"]:
        a, b = G[v]
        assert not G.has_edge(a, b)
        G.add_edge(a, b, length=G[v][a]["length"] + G[v][b]["length"])
        G.remove_node(v)
    T = [set(t) for t in nx.enumerate_all_cliques(G) if len(t) == 3]
    assert len(T) == 2 and not T[0] & T[1]
    (link,) = [set(e) for e in G.edges if all(set(e) & z for z in T)]

    def sides(A, length):
        return [
            set(e) for e in G.subgraph(A).edges if G[e[0]][e[1]]["length"] == length
        ]

    for A, B in (T, T[::-1]):
        x = [s for s in sides(A, 2) if link & s]
        y = sides(B, 2)
        z = sides(B, 3)
        if x and y and z:
            assert len(x) == len(y) == len(z) == 1
            return dict(
                link=sorted(link),
                sides=list(map(sorted, (x[0], y[0], z[0]))),
                touches=bool(link & z[0]),
            )


def certify(index, arr):
    E, I = load(index)
    B = M([E[j] for j in I])
    U = M(E) * B.transpose() * (B * B.transpose()).inv()
    assert U * B == M(E)
    ratio = Fraction(E[10][3], E[10][2])
    m = multiply(
        index, (ratio.numerator, ratio.denominator), 1 if arr["touches"] else -1
    )
    V = [primitive(w) for w in U.tolist()]
    L = Z(m["L"])
    # At rank four the one missing row coordinate determines the cubic.
    cubics = {}
    for t in combinations(range(16), 4):
        A = Z([V[j] for j in t])
        if A.rank() < 4:
            continue
        K, w = A.nullspace()
        assert w == 1
        h = L * Z([[K[j, 0]] for j in range(4)])
        assert any(h.entries()) == (max(t) >= 10)
        if not any(h.entries()):
            continue
        c = tuple(primitive(h.entries()))
        if c[-1] < 0:
            c = tuple(-a for a in c)
        if c in cubics:
            continue
        for p in primerange(2, 1000):
            f = nmod_poly([a % p for a in c], p)
            if f.degree() == 3 and not f.roots():
                cubics[c] = dict(indices=t, prime=p)
                break
        else:
            raise ArithmeticError("No irreducible cubic reduction")
    assert len(cubics) == 14
    signs = json.loads(Path(f"current_{index}.json").read_bytes())["checks"]["signs"]
    assert set(signs) == {-1, 1}
    return dict(
        **m, geometry=arr, positive=signs.count(1), cubics=list(cubics.values())
    )


def deletion(edges, t):
    C = list(range(12))
    for j, (a, b) in enumerate(edges):
        if j not in t and C[a] != C[b]:
            C = [C[a] if w == C[b] else w for w in C]
    return len(t) + 1 - len(set(C)), len(set(C[8:])) == 4


def families(rows):
    result = []
    for need, pad in [(4, False), (5, False), (4, True), (5, True)]:
        n = need + 3 * int(pad)
        counts = Counter()
        common = []
        for t in combinations(range(16), n):
            if max(t) < 10:
                continue
            hits = []
            for i, r in rows.items():
                rank, P = deletion(r["edges"], t)
                if rank == need and (not pad or P):
                    hits.append(i)
                    counts[i] += 1
            if len(hits) == len(rows):
                common.append(t)
        result.append(
            dict(
                rank=need,
                pad=pad,
                size=n,
                counts=dict(sorted(counts.items())),
                common=len(common),
                example=common[0],
            )
        )
    return result


def main():
    data = json.loads(Path("../fiveloop/enum_d3.json").read_bytes())["bulk3"]
    rows = {r["index"]: r for r in data if r["core"] == "V8_1"}
    info = {i: a for i, r in rows.items() if (a := arrangement(r))}
    assert len(rows) == 136 and list(info) == [69, 70, 71, 73, 74, 75]
    results = [certify(i, a) for i, a in info.items()]
    assert len({tuple(r["ratio"]) for r in results}) == len(info)
    return dict(
        checked=len(rows), graphs=results, sets=families({i: rows[i] for i in info})
    )


if __name__ == "__main__":
    print(json.dumps(main(), indent=1))
