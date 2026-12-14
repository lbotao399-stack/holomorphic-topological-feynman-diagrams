"""Four-share upper ranks for every three-spoke source star."""

from collections import Counter
from itertools import product
from math import prod
from pathlib import Path
import importlib
import json

from flint import fmpq as Q, fmpq_mat as M
import networkx as nx
from verify_20261213_bulk3_angular import DATA, check, incidence, digest

audit = importlib.import_module("2026-12-13-share-ranks")


def dimensions():
    pairs = [(1, 1, 0), (1, 0, 1), (0, 1, 1)]
    singles = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    cube = {tuple(map(sum, zip(*row))) for row in product(pairs, repeat=3)}

    def add(directions):
        return {
            tuple(u + v for u, v in zip(base, extra))
            for base in cube
            for extra in directions
        }

    a, b, c = len(add(singles)), len(add(pairs)), len(add(singles[1:]))
    return [a, b, c], [5 * a + 4 * b, 4 * a + 3 * b, c + 2 * a + b]


def geometry(row):
    chart = audit.compress(row)
    _, edges, marks, _, _ = chart
    marked = [edges[e] for e in marks]
    if len(set(marked)) != 4:
        return
    centers = [v for v in range(8) if sum(v in e for e in marked) == 3]
    if not centers:
        return
    (center,) = centers
    core = nx.Graph(edges)
    check(core.number_of_edges() == 12, "Simple star graph")
    tips = sorted(core[center])
    core.remove_node(center)
    check(nx.is_connected(core) and core.number_of_edges() == 9, "Interior")
    ((u, v),) = [e for e in marked if center not in e]
    holds = []
    if {u, v}.intersection(tips):
        if u not in tips:
            u, v = v, u
        kind = 2
    else:
        for a in tips:
            for b in (u, v):
                if set(core[a]) - {b} <= set(tips) and b in core[a]:
                    g = core.copy()
                    g.remove_node(a)
                    check(
                        nx.is_connected(g) and g.number_of_edges() == 7,
                        "Two inner cycles",
                    )
                    holds.append((a, b))
        kind = int(bool(holds))
        if holds and holds[0][1] == v:
            u, v = v, u
    return chart, dict(
        index=row["index"],
        center=center,
        tips=tips,
        pin=[u, v],
        kind=kind,
        witness=holds,
    )


def currents(edges, weights, vertices):
    A = incidence(edges, vertices)
    B = M([[a / w for a in row] for row, w in zip(A, weights)])
    Z = B * (M(A).transpose() * B).inv()
    return [row + [Q(0)] for row in Z.tolist()]


def interior(edges, weights, vertices, tips, u, v):
    A = incidence(edges, vertices)
    T = nx.Graph()
    T.add_nodes_from(vertices)
    tree, chords = [], []
    for j, (a, b) in enumerate(edges):
        if nx.has_path(T, a, b):
            chords.append(j)
        else:
            tree.append(j)
            T.add_edge(a, b)
    check(len(chords) == 3, "Interior cycle count")
    coeff = (-M([A[e] for e in chords]) * M([A[e] for e in tree]).inv()).tolist()
    C = [
        [Q(int(k == e)) if e in chords else coeff[i][tree.index(e)] for e in range(9)]
        for i, k in enumerate(chords)
    ]
    Z = currents(edges, weights, vertices)
    pin = edges.index(tuple(sorted((u, v))))

    def calc(t):
        def column(e, x):
            return [cycle[e] * v for cycle in C for v in x]

        columns = [column(pin, [-1] * 3)]
        for e in range(1, 9):
            current = Z[e]
            avg = (1 - t) * current[vertices.index(u)] + t * current[vertices.index(v)]
            columns.append(column(e, [current[vertices.index(a)] - avg for a in tips]))
        return M(columns).det()

    return calc


def trial(chart, case, trial_id):
    chains, edges, marks, _, _ = chart
    o = case["center"]
    tips = case["tips"]
    u, v = case["pin"]
    spokes = [edges.index(tuple(sorted((o, a)))) for a in tips]
    exterior = spokes + [edges.index(tuple(sorted((u, v))))]
    lengths = [Q(2 + (k + 4) ** (trial_id + 2) + 3 * (k + 1)) for k in range(12)]
    Z = currents(edges, lengths, list(range(8)))
    interior_edges = [(a, b) for a, b in edges if o not in (a, b)]
    calc = interior(
        interior_edges,
        [lengths[edges.index(e)] for e in interior_edges],
        sorted(set(range(8)) - {o}),
        tips,
        u,
        v,
    )
    sign = [1 if o < a else -1 for a in tips]
    K = [
        [Q(int(i == j)) + sign[j] * (Z[e][a] - Z[e][o]) for j, e in enumerate(spokes)]
        for i, a in enumerate(tips)
    ]
    check(all(sum(row) == 0 for row in K), "Zero row sums")
    check(
        all(
            K[i][j] * lengths[spokes[j]] == K[j][i] * lengths[spokes[i]]
            for i, j in product(range(3), repeat=2)
        ),
        "Reciprocity",
    )
    check(
        sum(Q((-1) ** i * k) * calc(i) for i, k in enumerate([1, 3, 3, 1])) == 0,
        "Interior degree",
    )
    if case["kind"]:
        check(calc(0) == 0, "Interior zero")
    if case["kind"] == 2:
        m = tips.index(u)
        check(calc(2) == 4 * calc(1), "Interior double zero")
        check(
            all(
                sign[j] * (Z[e][o] - Z[e][u]) + K[m][j] == int(j == m)
                for j, e in enumerate(spokes)
            ),
            "Tip current",
        )
    ratios = []
    for r in range(3):
        s = [Q(1 + 2 * k + 3 * r, 18 + r + 2 * k) for k in range(4)]
        t = s[-1]
        W = [
            sign[j] * (Z[e][o] - (1 - t) * Z[e][u] - t * Z[e][v])
            for j, e in enumerate(spokes)
        ]
        check(sum(W) == 1, "Unit transfer")
        R = [[W[j] + s[i] * K[i][j] for j in range(3)] for i in range(3)]
        L = prod(R[i][(i + 1) % 3] for i in range(3)) - prod(
            R[i][(i - 1) % 3] for i in range(3)
        )
        predicted = calc(t) * M(R).det() ** 3 * L
        shares = []
        for e in marks:
            k = exterior.index(e)
            start = o if k < 3 else u
            shares.append(s[k] if edges[e][0] == start else 1 - s[k])
        original = audit.grounded(chart, lengths, shares)
        check(predicted and original, "Nonzero trial")
        ratios.append(str(original / predicted))
    check(len(set(ratios)) == 1, "Factorization")
    return ratios[0]


def main():
    counts = json.loads(
        Path(__file__).with_name("2026-12-13-share-ranks.json").read_bytes()
    )["modular"]["computed"]
    sizes, ranks = dimensions()
    cases = []
    ratios = []
    for row in DATA:
        data = geometry(row)
        if not data:
            continue
        chart, case = data
        rank = ranks[case["kind"]]
        check(rank == counts[row["index"]], ("Rank", case))
        case["rank"] = rank
        cases.append(case)
        ratios.extend(trial(chart, case, r) for r in range(3))
    return dict(
        cases=cases,
        dimensions=sizes,
        by_rank=Counter(c["rank"] for c in cases),
        comparisons=3 * len(ratios),
        ratios_sha256=digest(ratios),
    )


if __name__ == "__main__":
    print(json.dumps(main(), sort_keys=True, indent=1))
