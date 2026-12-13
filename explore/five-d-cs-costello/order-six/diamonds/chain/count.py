"""Count tight graphs in the nested square family, checking every vertex subset."""

from collections import Counter, defaultdict
from itertools import chain, pairwise, product, combinations
import json
from pathlib import Path
import networkx as nx
from split import marked


def pairs(s, m, l):
    a = 4 * s
    end = a + 2 * (m + l)
    cells = [end, *reversed(range(a, a + 2 * m, 2)), *range(0, a, 2)]
    if s > 1:
        cells[-2:] = cells[-2:][::-1]
    cells.extend([*range(a + 2 * m, end, 2), end + 2])
    return [(x, x + 1) for x in cells]


def minimum(g, parts):
    # Minimum of 3|S|-2|E(S)| by last vertex pair and size capped at 2.
    assert set(chain.from_iterable(parts)) == set(g)
    state = {((), 0): 0}
    for x, y in parts:
        best = {}
        for sel in ((), (x,), (y,), (x, y)):
            for (old, j), cost in state.items():
                key = (sel, min(2, j + len(sel)))
                edges = int(len(sel) == 2 and g.has_edge(x, y))
                edges += sum(g.has_edge(a, b) for a, b in product(old, sel))
                new = cost + 3 * len(sel) - 2 * edges
                best[key] = min(new, best.get(key, new))
        state = best
    return min(v for (k, j), v in state.items() if j == 2)


def fingerprint(g):
    terminals = [x for x in g if g.degree(x) == 2]
    signatures = []
    for a, b in combinations(terminals, 2):
        if nx.shortest_path_length(g, a, b) > 2:
            continue
        dist = nx.multi_source_dijkstra_path_length(g, (a, b), weight=None)
        counts = Counter(min(dist[x], dist[y]) for x, y in g.edges if dist[x] != dist[y])
        signatures.append(tuple(counts[i] for i in range(max(dist.values()))))
    return tuple(sorted(signatures))


def counts(H):
    L = 2 * H + 2
    total = Counter()
    buckets = defaultdict(list)
    mass = Counter()
    for s in range(1, H + 1):
        for m in range(1, 2 * (H - s) + 2, 2):
            l = 2 * (H - s) + 1 - m
            for left, right in product((0, 1), range(1 + int(l > 0))):
                g = nx.Graph(marked(s, m, l, left, right))
                assert len(g) == 2 * L + 2 and g.number_of_edges() == 3 * L + 1
                assert Counter(d for x, d in g.degree()) == {2: 4, 3: 2 * L - 2}
                parts = pairs(s, m, l)
                labels = {x: i for i, p in enumerate(parts) for x in p}
                assert all(abs(labels[a] - labels[b]) <= 1 for a, b in g.edges)
                bonds = [
                    sum(g.has_edge(a, b) for a, b in product(p, q)) for p, q in pairwise(parts)
                ]
                assert set(bonds) <= {2, 4} and bonds.count(4) == s + left + right
                assert minimum(g, parts) == 4
                assert fingerprint(g) == tuple(sorted((tuple(bonds), tuple(reversed(bonds)))))
                interior = [j for j in range(1, L - 1) if bonds[j] == 4]
                assert (interior[0] - 1, L - 2 - interior[-1]) == (m, l)
                aut = 2 ** (1 + s + left + right)
                if H <= 3:
                    assert sum(1 for _ in nx.vf2pp_all_isomorphisms(g, g)) == aut
                mass[aut] += 1
                bucket = buckets[fingerprint(g)]
                assert not bucket
                bucket.append(g)
                total[s + 1] += 1
    assert (
        all(v == 2 + 4 * (H + 1 - d) for d, v in total.items()) and sum(total.values()) == 2 * H * H
    )
    match = []
    if L == 6:
        census = Path(__file__).resolve().parents[2] / "census/graphs_10.json"
        for i, row in enumerate(json.loads(census.read_text())):
            g = nx.Graph(e for c in row["chains"] for e in pairwise(c))
            if any(nx.vf2pp_is_isomorphic(g, h) for h in buckets.get(fingerprint(g), ())):
                assert row["aut"] == sum(1 for _ in nx.vf2pp_all_isomorphisms(g, g))
                match.append(i)
        assert len(match) == 8 and {418, 422} <= set(match)
    data = dict(
        loops=L,
        graphs=sum(total.values()),
        subsets=sum(total.values()) * (2 ** (2 * L + 2) - 2 * L - 3),
        by_dimension=dict(total),
        by_automorphism_order=dict(sorted(mass.items())),
    )
    if match:
        data["original_indices"] = match
    return data


if __name__ == "__main__":
    print(json.dumps([counts(h) for h in range(1, 11)], indent=2))
