"""Recover the leading matrix trace words from scalar electrical currents alone."""

import json
from itertools import combinations, pairwise, permutations
from math import prod
from pathlib import Path

from flint import fmpz_mat

here = Path(__file__).resolve().parent
repo = here.parents[4]
census = repo / "explore/five-d-cs-costello/order-six/census"


def det(p, q):
    return p[0] * q[1] - p[1] * q[0]


def test_rows():
    waves = ((1, 0), (0, 1), (-2, 3), (1, -4))
    assert not any(map(sum, zip(*waves, strict=True)))
    assert all(det(p, q) for p, q in combinations(waves, 2))
    for rest in permutations((1, 2, 3)):
        word = (0, *rest)
        given = [waves[word.index(i)] for i in range(4)]
        scores = {
            seq: sum(det(given[i], given[j]) for i, j in combinations(seq, 2))
            for suffix in permutations((1, 2, 3))
            for seq in [(0, *suffix)]
        }
        assert max(scores.values()) == 6 and scores[word] == 6
        assert sum(z == 6 for z in scores.values()) == 1
        yield word, given


def readouts(chains, n, weights):
    edges = [e for s in chains for e in pairwise(s)]
    flags = [[] for _ in range(n - 4)] + [[i] for i in range(4)]
    lap = fmpz_mat(n - 1, n - 1)
    for j, (x, y) in enumerate(edges):
        flags[x].append(4 + 2 * j)
        flags[y].append(5 + 2 * j)
        for u, v in ((x, y), (y, x)):
            if u != n - 1:
                lap[u, u] += weights[j]
                if v != n - 1:
                    lap[u, v] -= weights[j]
    slots = [k for f in flags for k in f]
    parity = (-1) ** sum(x > y for x, y in combinations(slots, 2))
    assert all(len(f) == 3 for f in flags)
    # Vertex n-1 is the last of the four external sources. Ground it.
    den = lap.det()
    adj = lap.inv() * den
    assert all(v.denominator == 1 for v in adj.entries())
    assert den > 0
    scaled = int(den)
    Y = [[int(adj[i, n - 4 + k]) for k in range(3)] for i in range(n - 1)] + [[0] * 3]
    maps = [[scaled * int(i == j) for j in range(3)] for i in range(3)] + [
        [-scaled] * 3
    ]
    for (x, y), c in zip(edges, weights, strict=True):
        row = [c * (b - a) for a, b in zip(Y[x], Y[y], strict=True)]
        maps.extend((row, [-s for s in row]))
    return flags, parity, maps, scaled


def check(loops, graphs, colors):
    n = 2 * loops + 2
    hits = positive = negative = 0
    inputs = list(test_rows())
    for i, (g, record) in enumerate(zip(graphs, colors, strict=True)):
        assert record["graph"] == i
        top = {
            tuple(t["trace"][0]): dict(t["rank_coefficients"])[loops]
            for t in record["bare"]
            if loops in dict(t["rank_coefficients"])
        }
        assert all(len(w) == 4 for w in top)
        for weights in ([1] * (3 * loops + 1), range(1, 3 * loops + 2)):
            flags, parity, rows, d = readouts(g["chains"], n, weights)
            found = {}
            for word, waves in inputs:
                flows = [
                    (a * w[0] + b * x[0] + c * y[0], a * w[1] + b * x[1] + c * y[1])
                    for a, b, c in rows
                    for w, x, y in [waves[:3]]
                ]
                for j, k, l in flags:
                    assert all(
                        flows[j][t] + flows[k][t] + flows[l][t] == 0 for t in range(2)
                    )
                areas = [det(flows[j], flows[k]) for j, k, l in flags]
                score = sum(map(abs, areas))
                assert score <= 6 * d * d
                if score == 6 * d * d:
                    assert all(areas)
                    found[word] = parity * prod(1 if s > 0 else -1 for s in areas)
            assert found == top, (loops, i, found, top)
        hits += int(bool(found))
        positive += sum(z == 1 for z in found.values())
        negative += sum(z == -1 for z in found.values())
    print(
        "loops",
        loops,
        "graphs",
        len(graphs),
        "two lengths and six words",
        len(graphs) * 12,
        "active",
        hits,
        "signs",
        positive,
        negative,
    )


def main():
    for r, file, colors in (
        (
            4,
            repo / "deepen/o3/higher_orders/four-loop-graphs.json",
            "four_loop_quadratic_colors.json",
        ),
        (6, census / "graphs_10.json", "six_loop_colors.json"),
    ):
        graphs = json.loads(file.read_text())
        check(r, graphs, json.loads((census / colors).read_text()))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()
