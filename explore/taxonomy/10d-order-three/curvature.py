"""Nine-wave coefficient of (Q squared) at order three on one undifferentiated ghost."""

import json
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from math import factorial

import networkx as nx
from flint import fmpz_mat

from third_order import (
    HERE,
    ThreeLoopPolynomial,
    GraphAlg,
    integrate,
    permutation_sign,
    reroot,
    wick,
)
from htk import Graph
from htk.series import series_chains


def slots(graph):
    """One cubic tensor per vertex, including the test color at the grounded vertex."""
    outputs = [v for v in range(graph.nv) if graph.degree(v) == 2]
    rows = []
    for v in range(graph.nv):
        incoming = [e for e, (_, b) in enumerate(graph.edges) if b == v]
        outgoing = [e for e, (a, _) in enumerate(graph.edges) if a == v]
        external = [graph.ne + outputs.index(v)] if v in outputs else []
        rows.append(tuple(incoming + external + outgoing))
    assert all(len(row) == 3 for row in rows)
    return outputs, rows


def grounding_sign(graph, root, outputs, rows):
    """Transport a direct Q3 Q0 contraction to vertex order with its test color last."""
    moved, edges, _, orientation, _ = reroot(graph, root, [[0] * 5 for _ in rows])
    ga = GraphAlg(moved.root, moved.edges)
    order = [v for v in range(graph.nv) if v != root] + [root]
    color_sign = 1
    for v, old in enumerate(order):
        if old == root:
            local = [edges[e] for e in ga.spokes] + [graph.ne + outputs.index(old)]
        else:
            local = [
                edges[t[1]] if t[0] == "e" else graph.ne + outputs.index(old) for t in ga.legs[v]
            ]
        color_sign *= permutation_sign([rows[old].index(t) for t in local])
    outside = [outputs.index(order[v]) for v, _ in ga.outputs] + [outputs.index(root)]
    # The two spoke bindings cancel the classical 1/2. Both Q3 and Q0 supply a minus.
    return orientation * color_sign * wick(ga, 2, (0, 1)) * permutation_sign(outside)


def alternating_colors(graph, rows):
    """Contract epsilon at every vertex for two triples of independent test colors."""
    assignments = tuple((p, permutation_sign(p)) for p in permutations(range(3)))
    lookups = []
    pending = list(rows)
    known = set()
    while pending:
        row = max(pending, key=lambda r: sum(i in known for i in r))
        pending.remove(row)
        fixed = [j for j, i in enumerate(row) if i in known]
        fresh = [j for j in range(3) if j not in fixed]
        choices = {}
        for p, sign in assignments:
            key = tuple(p[j] for j in fixed)
            choices.setdefault(key, []).append((tuple((row[j], p[j]) for j in fresh), sign))
        lookups.append((tuple(row[j] for j in fixed), choices))
        known.update(row)
    values = [0] * len(known)
    colors = Counter()

    def fill(v, sign):
        if v == len(rows):
            ext = tuple(values[graph.ne :])
            if ext.count(0) == ext.count(1) == 2:
                colors[ext] += sign
            return
        fixed, choices = lookups[v]
        for changes, s in choices.get(tuple(values[i] for i in fixed), ()):
            for i, x in changes:
                values[i] = x
            fill(v + 1, sign * s)

    fill(0, 1)
    weights = Counter()
    for ext, c in colors.items():
        if not c:
            continue
        groups = [[i for i, x in enumerate(ext) if x == j] for j in range(3)]
        for first in product(*groups):
            remaining = [[i for i in g if i not in first] for g in groups]
            for second in product(*remaining):
                singles = sorted(set(remaining[2]) - {second[2]})
                sign = permutation_sign(first + second + tuple(singles))
                weights[tuple(sorted(first)), tuple(sorted(second))] += sign * c
    return weights


def cycle_minors(graph, outputs):
    cycles = graph.cycle_matrix()
    columns = {}
    for chain in series_chains(graph):
        e, direction = chain.edges[0], chain.signs[0]
        for v in chain.vertices[1:-1]:
            columns[outputs.index(v)] = [direction * row[e] for row in cycles]
    return {
        s: int(fmpz_mat([columns[i] for i in s]).det())
        for s in combinations(range(len(outputs)), 3)
    }


def sources(graph, outputs, first, second):
    units = [tuple(int(i == j) for i in range(5)) for j in range(5)]
    remaining = iter([*units[2:], (-3, -3, -1, -1, -1)])
    return {
        v: units[0] if i in first else units[1] if i in second else next(remaining)
        for i, v in enumerate(outputs)
    }


def projection(graph):
    outputs, rows = slots(graph)
    signs = {grounding_sign(graph, v, outputs, rows) for v in outputs}
    assert len(signs) == 1
    colors = alternating_colors(graph, rows)
    minors = cycle_minors(graph, outputs)
    groups, representatives = Counter(), {}
    for (first, second), c in sorted(colors.items()):
        if not c:
            continue
        factor = permutation_sign(first + second) * minors[first] * minors[second]
        if not factor:
            continue
        group = tuple(sorted(first + second))
        groups[group] += c * factor
        representatives.setdefault(group, (first, second, factor))
    return outputs, signs.pop(), {g: (c, *representatives[g]) for g, c in groups.items() if c}


def evaluate(row):
    graph = Graph(14, row["edges"])
    outputs, sign, groups = projection(graph)
    ng = nx.Graph(graph.edges)
    aut = sum(1 for _ in nx.isomorphism.GraphMatcher(ng, ng).isomorphisms_iter())
    result = [Fraction(), Fraction()]
    for c, first, second, factor in groups.values():
        p = sources(graph, outputs, first, second)
        density = ThreeLoopPolynomial(graph, p, H=5, T=0, check=False)
        k = integrate(density)
        weight = Fraction(factorial(4) * c * sign, aut * factor)
        for i, x in enumerate(k):
            result[i] += weight * x
    return dict(
        index=row["index"], groups=len(groups), aut=aut, sign=sign, value=list(map(str, result))
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--index", type=int)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    graphs = [json.loads(line) for line in (HERE / "rooted.jsonl").read_text().splitlines()]
    records = []
    for row in graphs:
        if row["family"] != "bulk3_5" or args.index not in (None, row["index"]):
            continue
        record = evaluate(row)
        records.append(record)
        print(record, flush=True)
    if args.index is None:
        total = [str(sum(Fraction(r["value"][i]) for r in records)) for i in range(2)]
        result = dict(graphs=records, total=total)
        encoded = json.dumps(result, indent=2) + "\n"
        path = HERE / "curvature.json"
        if args.write:
            path.write_text(encoded)
        elif path.read_text() != encoded:
            raise ArithmeticError("The nine-wave coefficient differs from the replay.")
        print("total", total)
