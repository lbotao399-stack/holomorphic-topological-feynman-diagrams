"""Calculate complete polynomial charts in the public table coordinates."""

import json

from flint import fmpq as Q

from global_chart import Chart, canonical, context, forests, parse, trees
from tables import args, metadata, path


def polynomial(target, actual):
    data = {tuple(ex): Q(val) for ex, val in target}
    assert len(data) == len(target)
    return actual == actual.context().from_dict(data)


def archive_coordinates(chart, x):
    # Deepest first, with larger vertex labels first at equal depth.
    n = chart.n
    ratio_order = []
    mass_order = []
    depth = [0] * n
    for v, pair in enumerate(chart.ports):
        for j in pair:
            if j < n:
                depth[j] = depth[v] + 1
    for v in sorted(range(n), key=lambda j: (depth[j], j), reverse=True):
        children = [j for j in reversed(chart.ports[v]) if j < n]
        mass_order.extend(children)
        for key in chart.splits:
            if key[0] == v:
                ratio_order.append(key)
    params = [x[ratio_order.index(key)] for key in chart.splits]
    for i, (v, _) in enumerate(chart.splits):
        if chart.ports[v][0] < n:
            params[i] = 1 - params[i]
    params.append(x[n - 1])
    w = [x[n + mass_order.index(v)] for v in chart.weight_order[:-1]]
    return params, w + [1 - sum(w)]


def replay(folder, n):
    records = json.loads(path(folder, n, True).read_text())["records"]
    seen = set()
    total = terms = 0
    for key, row in records.items():
        tree = parse(row["tree"])
        seen.add(canonical(tree))
        chart = Chart((tree,))
        metadata(chart, row)
        assert chart.n == n == row["vertices"]
        assert row["id"] == key and row["variables"] == 2 * n - 1 and row["s"] == n - 1
        assert row["simplices"] == [[j] for j in range(n - 1)] + (
            [list(range(n, 2 * n - 1))] if n > 1 else []
        )
        x = context(2 * n - 1).gens()
        assert len(row["a"]) == len(row["beta"]) == len(chart.external)
        currents, area = chart.flow(*archive_coordinates(chart, x))
        assert polynomial(row["density"], area), (key, tree, "density", area)
        total += 1
        terms += len(area)
        for i, (u, v) in enumerate(chart.external):
            for j, label in enumerate(("a", "beta")):
                actual = currents[u, v][j]
                assert polynomial(row[label][i], actual), (
                    key,
                    tree,
                    label,
                    i,
                    actual,
                    row[label][i][:5],
                )
                total += 1
                terms += len(actual)
    assert len(records) == len(seen) and seen == set(trees(n))
    samples = 0
    for forest in sorted(forests(n), key=repr):
        chart = Chart(forest)
        for seed in range(3):
            chart.check(seed)
            samples += 1
    print(
        f"n={n} trees={len(records)} polynomials={total} terms={terms} forests={len(forests(n))} full edge-minor comparisons={samples}",
        flush=True,
    )
    return len(records), total, terms, len(forests(n)), samples


if __name__ == "__main__":
    folder, loops = args()
    totals = tuple(map(sum, zip(*(replay(folder, n) for n in loops), strict=True)))
    print("totals (trees, polynomials, terms, forests, minor comparisons) =", totals)
