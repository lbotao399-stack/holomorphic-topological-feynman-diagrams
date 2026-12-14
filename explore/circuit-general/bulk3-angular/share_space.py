"""Exact upper dimensions after collision and degree constraints at all 410 graphs."""

from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, product
from math import comb, prod
import json

import networkx as nx
from flint import fmpz_mat
from routes import ROWS, build


def supports(row):
    g = nx.Graph(row["edges"])
    single, double = [], []
    for part in nx.connected_components(g.subgraph(row["S0"])):
        e = tuple(sorted(x for v in part for x in g[v] if x < 8))
        assert len(e) == 2 and e[0] < e[1] and len(part) in (1, 2)
        (single if len(part) == 1 else double).append(e)
    assert len(single) + 2 * len(double) == 4
    return tuple(sorted(single)), tuple(sorted(double))


def faces(single, double, parallel):
    constraints = []
    for f in product((-1, 0, 1), repeat=len(single)):
        S = [e if v < 0 else (e[v],) for v, e in zip(f, single)]
        S += [e for e in double for _ in range(2)]
        k = 0
        for m in (2, 3, 4):
            for subset in combinations(S, m):
                size = len(set().union(*subset))
                k = max(k, 5 * (m - size) - m)
        k -= 3 * sum(f[i] == f[j] >= 0 for i, j in parallel)
        if k > 0:
            constraints.append((f, k))
    return tuple(constraints)


@lru_cache(maxsize=None)
def reduce_space(degrees, cap, constraints):
    powers = list(product(*(range(d + 1) for d in degrees)))
    kept = [
        p
        for p in powers
        if all(
            sum(a if v == 0 else d - a for a, d, v in zip(p, degrees, f) if v != -1)
            >= k
            for f, k in constraints
        )
    ]
    high = [t for t in powers if sum(t) > cap]
    matrix = fmpz_mat(len(high), len(kept))
    for i, t in enumerate(high):
        for j, p in enumerate(kept):
            if all(a >= b for a, b in zip(t, p)):
                matrix[i, j] = (-1) ** (sum(t) - sum(p)) * prod(
                    comb(d - b, a - b) for d, a, b in zip(degrees, t, p)
                )
    rank = int(matrix.rank())
    return len(kept), rank, len(kept) - rank


def evaluate(row):
    single, double = supports(row)
    parallel = [
        (i, j) for i, j in combinations(range(len(single)), 2) if single[i] == single[j]
    ]
    assert len(set(sum(parallel, ()))) == 2 * len(parallel)
    degrees = tuple(4 - 3 * sum(i in p for p in parallel) for i in range(len(single)))
    cap = 11 - 4 * len(double) - 3 * len(parallel)
    k, r, d = reduce_space(degrees, cap, faces(single, double, parallel))
    return [len(double), len(parallel), k, r, d]


def main():
    rows = [evaluate(row) for row in ROWS]
    assert len(rows) == 410
    routed = build()["routes"]
    counts = defaultdict(Counter)
    for i, (double, parallel, _, _, d) in enumerate(rows):
        for name in ["all"] + (["angular"] if i in routed else []):
            counts[name][d] += 1
    summary = {
        k: dict(
            histogram=dict(sorted(v.items())),
            count=sum(v.values()),
            total=sum(d * c for d, c in v.items()),
        )
        for k, v in counts.items()
    }
    chart = Counter((ROWS[i]["core"], rows[i][-1]) for i in routed)
    summary["angular"]["with_parallel_share"] = sum(
        c * d * (1 if name == "V8_1" else 3) for (name, d), c in chart.items()
    )
    return dict(summary=summary, rows=rows)


if __name__ == "__main__":
    print(json.dumps(main(), separators=(",", ":")))
