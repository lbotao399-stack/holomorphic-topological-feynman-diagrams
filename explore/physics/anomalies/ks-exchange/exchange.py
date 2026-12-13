"""Threefold type-I exchange graphs at four gauge inputs, in the existing anomaly convention."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from math import factorial, prod
from pathlib import Path
import json
import sys

import networkx as nx

HERE = Path(__file__).resolve().parent
ROOT = next(p for p in HERE.parents if (p / ".htp-root").exists())
sys.path.insert(0, str(ROOT / "code"))
sys.path.insert(0, str(ROOT / "explore/six-d-Q3/verify"))
import htk
from htk import brute
from marked_volume import marked

WAVES = ((1, 0, 0), (0, 1, 0), (0, 0, 1), (-1, -1, -1))
GRAPHS = {
    "tree": [(0, 1)],
    "box": [(0, 1), (1, 2), (2, 3), (3, 0)],
    "133": [(0, 5), (0, 1), (1, 2), (2, 5), (0, 3), (3, 4), (4, 5)],
    "223": [(0, 1), (1, 5), (0, 2), (2, 5), (0, 3), (3, 4), (4, 5)],
}


def census():
    """Independently enumerate tight graphs and all subsets of closed edges."""
    out = Counter()
    for g in nx.graph_atlas_g():
        if len(g) not in (2, 4, 6) or not nx.is_connected(g):
            continue
        loops = len(g.edges) - len(g) + 1
        if len(g.edges) != 3 * loops + 1 or max(dict(g.degree()).values()) > 3:
            continue
        if any(
            2 * len(g.subgraph(u).edges) > 3 * len(u) - 4
            for n in range(2, len(g))
            for u in combinations(g, n)
        ):
            continue
        (name,) = [k for k, edges in GRAPHS.items() if nx.is_isomorphic(g, nx.Graph(edges))]
        for size in range(1, len(g.edges) + 1):
            for closed in combinations(g.edges, size):
                degrees = Counter(v for e in closed for v in e)
                if 2 in degrees.values():
                    continue
                order = loops + size - sum(d == 3 for d in degrees.values())
                out[name, order] += 1
    assert {k: v for k, v in out.items() if k[1] in (1, 3)} == {
        ("tree", 1): 1,
        ("box", 3): 2,
        ("133", 3): 7,
        ("223", 3): 7,
    }
    return {f"{name} order {n}": v for (name, n), v in sorted(out.items()) if n <= 3}


def sign(word):
    return (-1) ** sum(a > b for j, a in enumerate(word) for b in word[j + 1 :])


def det(a, b, c):
    return sum(sign(s) * a[s[0]] * b[s[1]] * c[s[2]] for s in permutations(range(3)))


def diagram(edges):
    graph = htk.Graph(max(max(e) for e in edges) + 1, edges)
    external = [v for v in range(graph.nv) for _ in range(3 - graph.degree(v))]
    assert len(external) == 4
    g = nx.Graph(edges)
    aut = sum(1 for _ in nx.isomorphism.GraphMatcher(g, g).isomorphisms_iter())
    aut *= prod(factorial(k) for k in Counter(external).values())
    return graph, external, aut


def sources(graph, external, waves):
    return [
        tuple(sum(waves[i][j] for i, v in enumerate(external) if v == u) for j in range(3))
        for u in range(graph.nv)
    ]


def words(graph, external, closed):
    # Slot indices 0..3 are external, then tail and head of each edge.
    rows = []
    for v in range(graph.nv):
        row = [i for i, u in enumerate(external) if u == v]
        row += [4 + 2 * j + e.index(v) for j, e in enumerate(graph.edges) if v in e]
        row.sort(key=lambda i: (i - 4) // 2 in closed, reverse=True)
        assert len(row) == 3 and sum((i - 4) // 2 in closed for i in row) <= 1
        rows.append(row)
    return rows, sign(sum(rows, []))


def polynomial(graph, rows, closed, waves):
    """Every holomorphic derivative acts on the actual edge momentum before integration."""

    def insertion(currents):
        def incoming(slot):
            if slot < 4:
                return waves[slot]
            edge, side = divmod(slot - 4, 2)
            return [(2 * side - 1) * z for z in currents[edge]]

        def derivative(v):
            _, a, b = rows[v]
            return [B - A for A, B in zip(incoming(a), incoming(b))]

        result = 1
        for e in closed:
            a, b = graph.edges[e]
            result *= det(derivative(a), derivative(b), currents[e])
        return result

    return insertion


def colour(graph, rows, closed):
    """Fix the sign of the universal loop trace by the cyclic three-colour algebra."""
    open_edges = [i for i in range(graph.ne) if i not in closed]
    value = 0
    for indices in product(range(3), repeat=len(open_edges)):

        def get(i):
            return 2 if i < 4 else indices[open_edges.index((i - 4) // 2)]

        weight = 1
        for row in rows:
            if (row[0] - 4) // 2 in closed:
                weight *= int(get(row[1]) == get(row[2]))
            else:
                x = list(map(get, row))
                if len(set(x)) != 3:
                    weight = 0
                    break
                weight *= sign(x)
        value += weight
    if graph.loops == 2:
        # The only surviving unicyclic tensor is the adjoint quartic, equal to 2
        # for this probe. Check that all four cubic vertices lie on its cycle.
        opened = nx.Graph([graph.edges[i] for i in open_edges])
        (cycle,) = nx.cycle_basis(opened)
        assert nx.is_connected(opened)
        support = all(v in cycle for v, row in enumerate(rows) if (row[0] - 4) // 2 not in closed)
        assert abs(value) == 2 * int(support)
        return value // 2
    assert value == 1
    return value


def direct(graph, external, rows, closed, waves):
    full = sources(graph, external, waves)
    insert = polynomial(graph, rows, closed, waves)
    if not graph.loops:
        # At a one-edge tree the empty cotree has no row in which to
        # absorb the grounded tree determinant, so keep that sign here.
        source, ground = graph.edges[0]
        return (1 if source == 0 else -1) * Fraction(insert([full[source]]))
    return Fraction(htk.sp_reduce(graph, D=3).integrate(full, insertion=insert, check=2))


def examine(name, edges):
    graph, external, aut = diagram(edges)
    choices = [(e,) for e in range(graph.ne)]
    if name == "box":
        choices = [
            p for p in combinations(range(4), 2) if len({v for e in p for v in edges[e]}) == 4
        ]
    # Original Gaussian heat facets; the three-dimensional sign depends only on loop order.
    full = sources(graph, external, WAVES)
    times = [2**j + 1 for j in range(graph.ne)]
    currents = brute.currents(graph, times, full)
    heat_sign = (-1) ** (graph.loops + graph.loops * (graph.loops + 1) // 2)
    if graph.loops:
        raw, facets = marked(edges, graph.root, times, full[:-1])
        bare = brute.density(graph, times, full).rational()
        U = brute.symanzik_U(graph, times)
        assert bare
    else:
        raw = facets = [1]
        bare = Fraction(1, times[0])
        U = 1
    total = Fraction()
    records = []
    for closed in choices:
        rows, orientation = words(graph, external, closed)
        tensor = colour(graph, rows, closed)
        value = direct(graph, external, rows, closed, WAVES)
        coefficient = value * orientation * tensor * Fraction(24, aut)
        total += coefficient
        # Reverse every edge and swap the first two open waves. The orientation
        # changes and the integrated polynomial changes by the cube of -1.
        reverse, _, _ = diagram([(b, a) for a, b in edges])
        other, flip = words(reverse, external, closed)
        opposite = direct(reverse, external, other, closed, (WAVES[1], WAVES[0], *WAVES[2:]))
        assert flip * opposite == -orientation * value
        derivatives = polynomial(graph, rows, closed, WAVES)(currents)

        # Independent expression using conservation at each disk.
        def slot(i):
            if i < 4:
                return WAVES[i]
            e, j = divmod(i - 4, 2)
            return tuple((2 * j - 1) * z for z in currents[e])

        reduced = 1
        for e in closed:
            tail, head = edges[e]
            reduced *= -4 * det(slot(rows[tail][1]), slot(rows[tail][2]), slot(rows[head][1]))
        for t, a, b in zip(times, raw, facets, strict=True):
            assert Fraction(a) / U**3 == heat_sign * t * bare
            assert Fraction(a) / U**3 == (-1) ** graph.loops * Fraction(b)
            assert derivatives * Fraction(a) / U**3 == heat_sign * t * bare * reduced
        records.append(
            dict(
                closed_edges=closed,
                kernel=str(value),
                orientation=orientation,
                tensor=tensor,
                polarized=str(coefficient),
                marked_edges=len(raw),
                nonzero_marked_edges=len(raw) if derivatives else 0,
            )
        )
    return dict(
        edges=edges,
        external_vertices=external,
        divisor=aut,
        invariant="adjoint_quartic" if graph.loops == 2 else "metric_square",
        heat_sign=heat_sign,
        markings=records,
        polarized=str(total),
    )


def build():
    inventory = census()
    data = {k: examine(k, v) for k, v in GRAPHS.items()}
    tree, box, t133, t223 = [Fraction(entry["polarized"]) for entry in data.values()]
    assert (tree, box, t133, t223) == (-12, Fraction(4, 5), Fraction(7, 360), Fraction(1, 60))
    effective = -Fraction(24, 16) / tree
    terms = [Fraction(24, 23040), -3 * effective * (t133 + t223), box * effective**2]
    assert sum(terms) == 0
    # For T1=c kappa(X,X)^2 the effective coupling is 2c in these units.
    general = [Fraction(24, 90), -2 * 48 * (t133 + t223), 4 * box]
    assert sum(general) == 0
    return dict(
        inventory=inventory,
        graphs=data,
        effective_so8=str(effective),
        so8_open_theta_box=list(map(str, terms)),
        general_open_theta_box=list(map(str, general)),
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = build()
    output = json.dumps(result, indent=2) + "\n"
    path = HERE / "exchange.json"
    if args.write:
        path.write_text(output)
    elif output != path.read_text():
        raise ArithmeticError("The exchange sum changed.")
    print("so(8)", result["so8_open_theta_box"], "factorized", result["general_open_theta_box"])
