"""Upper bounds for four-share spans via harmonic potentials on connected pieces."""

from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, product
from math import comb, prod
from pathlib import Path
import json

from flint import fmpz_mat
import networkx as nx
from verify_20261213_bulk3_angular import DATA, check, digest


def chart(row):
    graph = nx.Graph(row["edges"])
    paths = []
    for u in range(8):
        for v in graph[u]:
            path = [u, v]
            while path[-1] >= 8:
                (w,) = set(graph[path[-1]]) - {path[-2]}
                path.append(w)
            if path[-1] > u:
                paths.append(path)
    paths.sort()
    edges = tuple((p[0], p[-1]) for p in paths)
    loaded = [(u, v) for u, *body, v in paths for _ in body]
    check(len(paths) == 12 and len(loaded) == 4, "Chain decomposition")
    once = [e for e, m in Counter(loaded).items() if m == 1]
    twice = [e for e, m in Counter(loaded).items() if m == 2]
    check(len(once) + 2 * len(twice) == 4, "Multiplicity")
    parallels = [
        e
        for e in twice
        if sum(len(q) == 3 for f, q in zip(edges, paths) if f == e) == 2
    ]
    check(
        all(
            paths[i][1] >= 8 and len(paths[i]) == 3
            for i, e in enumerate(edges)
            if e in parallels
        ),
        "Parallel pins",
    )
    cycles = nx.cycle_basis(nx.Graph(once))
    check(len(cycles) <= 1, "Several loaded cycles")
    cycle = []
    if cycles:
        (vs,) = cycles
        for v, w in zip(vs, vs[1:] + vs[:1]):
            cycle.append((once.index(tuple(sorted((v, w)))), v > w))
    return edges, once, twice, len(parallels), tuple(cycle)


@lru_cache(None)
def pieces(edges):
    graph = nx.Graph(edges)
    groups = []
    for k in range(2, 9):
        for vertices in combinations(range(8), k):
            S = set(vertices)
            h = sum(u in S and v in S for u, v in edges) - len(S) + 1
            if h < 1 or not nx.is_connected(graph.subgraph(S)):
                continue
            boundary = {u for u in S if set(graph[u]) - S}
            if len(boundary) < 4:
                groups.append((S, boundary, h))
    return groups


def tests(edges, once, twice):
    labels = once + [e for e in twice for _ in e]
    out = []
    for S, B, h in pieces(edges):
        for size in range(max(1, len(B)), 5):
            for ids in combinations(range(4), size):
                counts = Counter(labels[j] for j in ids if set(labels[j]) <= S)
                gains = [
                    h * d - sum(min(d, n) for n in counts.values()) for d in range(4)
                ]
                if max(gains[1:]) > 0:
                    out.append((S, B, ids, gains))
    return out


def face_order(f, once, twice, rules):
    # 0,1 mean endpoints, -1 a free share and 2 infinity.
    position = [e if k in (-1, 2) else (e[k],) for e, k in zip(once, f)]
    position.extend((x,) for e in twice for x in e)
    extreme = f + (0, 1) * len(twice)
    best = 0
    for S, B, ids, gains in rules:
        finite = sum(extreme[j] != 2 for j in ids)
        if finite == 1:
            continue
        dimension = len(ids) - int(finite > 0)
        if dimension < len(B):
            continue
        marked = {v for j in ids for v in position[j] if v in S}
        d = dimension + 1 - len(B | marked)
        if d > 0:
            check(d <= 3, "Source rank")
            best = max(best, gains[d])
    return best


def removed_order(f, cycle):
    if not cycle:
        return 0
    tags = [1 - f[j] if rev and f[j] in (0, 1) else f[j] for j, rev in cycle]
    return (5 - len(cycle)) * (
        1 if all(k == 2 for k in tags) else min(tags.count(0), tags.count(1))
    )


def axes(degrees):
    return product(*(range(v + 1) for v in degrees))


def distance(p, f, degrees):
    return sum(a if k == 0 else m - a for a, k, m in zip(p, f, degrees) if k in (0, 1))


@lru_cache(None)
def dimension(degrees, cap, constraints):
    kept = [
        p
        for p in axes(degrees)
        if all(distance(p, f, degrees) >= k for f, k in constraints if 2 not in f)
    ]
    rows = []
    for f, k in constraints + (((2,) * len(degrees), sum(degrees) - cap),):
        if 2 not in f or k <= 0:
            continue
        high = [i for i, t in enumerate(f) if t == 2]
        low = [i for i, t in enumerate(f) if t != 2]
        bins = defaultdict(list)
        for j, p in enumerate(kept):
            order = distance(p, f, degrees)
            if order < k:
                bins[(tuple(p[i] for i in low), order)].append((j, p))
        for (_, order), indices in bins.items():
            for powers in axes([degrees[i] for i in high]):
                if sum(powers) + order >= k:
                    continue
                row = [0] * len(kept)
                for j, p in indices:
                    row[j] = prod(
                        (-1) ** (degrees[i] - p[i] + a) * comb(degrees[i] - p[i], a)
                        for i, a in zip(high, powers)
                    )
                rows.append(row)
    rank = int(fmpz_mat(rows).rank()) if rows else 0
    return len(kept), rank, len(kept) - rank


def inspect(row):
    edges, once, twice, parallel, cycle = chart(row)
    power = (5 - len(cycle)) if cycle else 0
    degrees = tuple(4 - power * int(j in dict(cycle)) for j in range(len(once)))
    cap = 11 - 4 * len(twice) - power * (len(cycle) - 1)
    rules = tests(edges, once, twice)
    constraints = []
    for f in product((-1, 0, 1, 2), repeat=len(once)):
        if f.count(2) == 4:
            continue
        order = face_order(f, once, twice, rules) - removed_order(f, cycle)
        if order > 0:
            constraints.append((f, order))
    finite = tuple((f, k) for f, k in constraints if 2 not in f)
    bound0 = dimension(degrees, cap, finite)[2]
    kept, rank, upper = dimension(degrees, cap, tuple(constraints))
    return dict(
        index=row["index"],
        parallel=parallel,
        doubles=len(twice),
        cycle=len(cycle),
        ordinary=bound0,
        before=kept,
        rank=rank,
        upper=upper,
        constraints=digest(constraints),
    )


def main():
    folder = Path(__file__).resolve().parent

    def read(name):
        return json.loads((folder / f"2026-12-13-{name}.json").read_bytes())

    counts = read("share-ranks")["modular"]["computed"]
    cuts = read("current-cuts")["ranks"]
    results = [inspect(row) for row in DATA]
    check(len(counts) == len(results) == 410 and counts[:69] == cuts, "Census")
    for i, t in enumerate(results):
        check(
            i == t["index"] and t["ordinary"] >= t["upper"] >= counts[i],
            ("Bounds", i, t),
        )
    upper = [r["upper"] for r in results]
    combined = upper.copy()
    combined[:69] = cuts
    for i in (289, 334):
        check(upper[i] == 47 and counts[i] == 46, "Square")
        combined[i] = 46

    def report(a):
        return dict(
            total=sum(a),
            agreements=sum(t == u for t, u in zip(counts, a)),
            gap=sum(a) - sum(counts),
        )

    return dict(
        parallel=sum(bool(t["parallel"]) for t in results),
        both_on_one=sum(bool(t["doubles"]) for t in results),
        cycles=[t["index"] for t in results if t["cycle"]],
        ordinary=report([r["ordinary"] for r in results]),
        with_infinity=report(upper),
        combined=report(combined),
        details_sha256=digest(results),
        upper=upper,
        tighter_at_infinity=[r["index"] for r in results if r["ordinary"] > r["upper"]],
    )


if __name__ == "__main__":
    print(json.dumps(main(), indent=1, sort_keys=True))
