"""Recoveries by forest components over the rationals and integers."""

import json
from pathlib import Path
from itertools import combinations
from math import gcd, lcm
from collections import Counter
from hashlib import sha256

root = (
    Path(__file__).resolve().parents[2] / "explore/circuit-general/twistor-completion"
)


def lattice(V):
    g = 0
    for (a, b, c), (d, e, f), (h, i, j) in combinations((r for r in V if any(r)), 3):
        g = gcd(g, a * (e * j - f * i) - b * (d * j - f * h) + c * (d * i - e * h))
        if g == 1:
            return g
    return g


def graph(r, loads):
    edges = r["original_edges"]
    deg = Counter(i for e in edges for i in e)
    allowed = [deg[i] == 2 or i == 11 for i in range(12)]
    assert all(yes or not any(v) for yes, v in zip(allowed, loads))
    index = lattice(loads)
    assert index > 0
    return edges, allowed, loads, index


def admissible(removed, chart, mode):
    edges, allowed, loads, index = chart
    labels = list(range(12))
    for e in removed:
        a, b = edges[e]
        x, y = labels[a], labels[b]
        if x == y:
            return False
        labels = [y if z == x else z for z in labels]
    active = [labels[i] for i in range(12) if allowed[i]]
    if len(active) == len(set(active)):
        return True
    if mode == "independent":
        return False
    if len(set(active)) < 4:
        return False
    sums = [[0] * 3 for _ in range(12)]
    for i, (a, b, c) in zip(labels, loads):
        sums[i][0] += a
        sums[i][1] += b
        sums[i][2] += c
    det = lattice(sums)
    if mode == "denominator":
        assert det > 0
        return lcm(*(det // lattice([*sums, v]) for v in loads if any(v)))
    return det == index if mode == "integer" else det > 0


def run(sets, mode, n, costs=None):
    choices = [s for s in combinations(range(16), 16 - n)]
    groups = []
    for batch in sets:
        trail = []
        for j, g in batch:
            old = len(choices)
            choices = [s for s in choices if admissible(s, g, mode)]
            if old > len(choices):
                trail.append([j, len(choices)])
            if not choices:
                break
        groups.append(dict(count=len(choices), trail=trail))
    kept = sorted([tuple(i for i in range(16) if i not in s) for s in choices])
    if costs is not None:
        for k in kept:
            hidden = tuple(i for i in range(16) if i not in k)
            den = [
                int(admissible(hidden, g, "denominator"))
                for batch in sets
                for _, g in batch
            ]
            costs.append((lcm(*den), max(den), k))
    return dict(
        size=n,
        groups=groups,
        first=list(kept[0]) if kept else None,
        sha256=sha256(json.dumps(kept).encode()).hexdigest(),
    )


def main():
    source = json.loads((root / "kernels.json").read_bytes())
    change = {
        z["index"]: z["full_sources"]
        for g in (root / "generic").glob("*.jsonl")
        for z in map(json.loads, g.read_bytes().splitlines())
    }
    tables = [[], [], []]
    all_rows = []
    for i, r in enumerate(source):
        assert i == r["index"]
        case = graph(r, r["full_balanced_sources"])
        tables[int(i in change)].append((i, case))
        if i in change:
            tables[2].append((i, graph(r, change[i])))
        all_rows.append((i, case))
    base = json.loads((root / "first/recovery.json").read_bytes())
    costs = []
    for k, S in [("fixed", tables), ("independent", [all_rows])]:
        for want in base[k]:
            actual = run(
                S,
                k,
                want["size"],
                costs if k == "fixed" and want["size"] == 10 else None,
            )
            assert actual == {j: want[j] for j in actual}
    assert len(costs) == 131

    def best(j):
        val = min(t[j] for t in costs)
        sets = [k for a, b, k in costs if (a, b)[j] == val]
        return dict(minimum=val, count=len(sets), choices=sets)

    assert best(0)["choices"] == best(1)["choices"]
    order = []
    for size in range(10, 14):
        info = run(tables, "integer", size)
        order.append(info)
        if info["first"]:
            break
    assert info["first"] and info["sha256"] == base["independent"][-1]["sha256"]
    print(
        json.dumps(
            dict(
                fixed_verified=True,
                independent_verified=True,
                integer=order,
                common=best(0),
                worst_chart=best(1),
                denominator_sha256=sha256(json.dumps(costs).encode()).hexdigest(),
            ),
            indent=1,
        )
    )


if __name__ == "__main__":
    main()
