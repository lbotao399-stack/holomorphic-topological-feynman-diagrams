"""Three moving terminals on the verified six-loop list and an infinite family."""

from functools import cache
from itertools import combinations
from pathlib import Path
import json

import networkx as nx
from flint import fmpq as Q, fmpq_mat as Matrix

import verify

ROOT = Path(__file__).resolve().parents[3]


def scan(graph):
    """Return the best weight and a complete reduction by triples or None."""

    @cache
    def go(inside, terminals):
        if not inside:
            return 0, []
        components = sorted(
            tuple(sorted(s)) for s in nx.connected_components(graph.subgraph(inside))
        )
        if len(components) > 1:
            branches = [go(frozenset(c), terminals) for c in components]
            if any(x is None for x in branches):
                return None
            return sum(x[0] for x in branches), [x[1] for x in branches]
        found = []
        for t in sorted(terminals):
            neighbors = inside.intersection(graph[t])
            if len(neighbors) > 1:
                continue
            for y in sorted(neighbors or inside):
                branch = go(inside - {y}, terminals - {t} | {y})
                if branch is not None:
                    cost = 2 if neighbors else 1
                    found.append((branch[0] + cost, [t, y, branch[1]]))
        return min(found, key=lambda x: x[0]) if found else None

    found = []
    for group in combinations(sorted(graph), 3):
        terminals = frozenset(group)
        branch = go(frozenset(graph) - terminals, terminals)
        if branch is not None:
            found.append((branch[0] + 1, group, branch[1]))
    if not found:
        return None
    weight, fixed, steps = min(found, key=lambda x: x[0])
    return dict(triples=len(found), weight=weight, terminals=fixed, steps=steps)


def census():
    cases = json.loads(
        (ROOT / "notes/reviews/2026-12-13-source-support-weight.json").read_text()
    )["cores"]
    results = []
    for i, row in enumerate(cases):
        primal = scan(nx.Graph(row["edges"]))
        dual = scan(nx.Graph(row["dual"]["edges"])) if row["dual"] else None
        bound = min([s["weight"] for s in (primal, dual) if s] or [None])
        assert row["weight"] is None or (bound and bound <= row["weight"])
        results.append(
            dict(
                case=i,
                vertices=row["vertices"],
                primal=primal,
                dual=dual,
                weight=bound,
                forest=row["weight"],
                width=row["width"],
            )
        )
    return results


def family(k, b):
    """A width-four core and its original two-dimensional graph."""
    edges = [
        (0, 1),
        (0, 2),
        (0, 3),
        (0, 4),
        (1, 2),
        (1, 5),
        (1, 6),
        (2, 5),
        (3, 6),
        (3, 7),
        (4, 6),
        (4, 7),
        (5, 7),
    ]
    core = nx.Graph(edges)
    potentials = [(i, i * i) for i in range(1, 9)]
    for j in range(k):
        c = len(potentials)
        m = c + 1
        potentials.extend([(0, 0), (0, 1)])
        edges.extend([(0, m), (m, c), (1, c), (5, c)])
        core.add_edges_from((8 + j, t) for t in (0, 1, 5))
    if b:
        m = len(potentials)
        potentials.append((0, 1))
        edges.extend([(0, m), (m, 5)])
        core.add_edge(0, 5)
    n = 6 + 2 * k + b
    assert len(edges) == 2 * n + 1 and len(potentials) == n + 2
    assert not nx.check_planarity(core)[0]
    assert all(
        nx.is_connected(core.subgraph(set(core) - set(pair)))
        and core.subgraph(set(core) - set(pair)).size() >= len(core) - 2
        for pair in combinations(core, 2)
    )
    # Each star splits off at 0,1,5 after replacing 2 in the starting triple.
    assert scan(core)["weight"] == 11 + 2 * k
    currents = Matrix(
        [[x - y for x, y in zip(potentials[u], potentials[v])] for u, v in edges]
    )
    B = verify.incidence(edges)
    sources = B.transpose() * currents
    F = B * (B.transpose() * B).inv() * sources
    density, U, Y = verify.solve(edges, [Q(1)] * len(edges), F.tolist())
    assert Y == currents and density * U**2 == 34836480 * 48**k * (-35) ** b
    return dict(
        k=k,
        b=b,
        loops=n,
        volume=int(density * U**2),
        trees=int(U),
        weight=11 + 2 * k,
        word=min(2 * n - 1, 12 + 3 * k + b),
    )


def main():
    rows = census()
    family_controls = [family(k, b) for k in range(8) for b in (0, 1)]
    assert [
        r["case"] for r in rows if r["weight"] and not r["forest"] and r["width"] > 3
    ] == [35, 40, 43, 44, 48, 55, 56, 65, 67, 72]
    return dict(rows=rows, family=family_controls)


if __name__ == "__main__":
    print(json.dumps(main(), indent=1, sort_keys=True))
