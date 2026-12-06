"""Recompute every nine-wave coefficient by a three-dimensional determinant and scalar cuts."""

import json
import sys
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, permutations, product
from math import factorial, prod

import networkx as nx
import numpy as np
from flint import fmpz_mat

from third_order import HERE, ROOT, ThreeLoopPolynomial, permutation_sign
from htk import Graph
from htk.series import series_chains
from htk.topological_polynomial import rational

sys.path.insert(0, str(ROOT / "explore/nonSP/verify/k4_periods"))
from core import EDGES, checked_cut


@cache
def color_tests():
    """External color configurations and the signed antisymmetrization on each triple."""
    slots = set(range(10))
    cases = []
    for ones in combinations(sorted(slots), 2):
        for twos in combinations(sorted(slots - set(ones)), 2):
            cases.append(tuple(1 if i in ones else 2 if i in twos else 3 for i in range(10)))
    lookup = {case: k for k, case in enumerate(cases)}
    tests = {}
    for first in combinations(range(10), 3):
        others = slots - set(first)
        for second in combinations(sorted(others), 3):
            singles = tuple(sorted(others - set(second)))
            terms = []
            for p, q in product(permutations(first), permutations(second)):
                colors = [3] * 10
                for j, i in enumerate(p):
                    colors[i] = j + 1
                for j, i in enumerate(q):
                    colors[i] = j + 1
                terms.append((lookup[tuple(colors)], permutation_sign(p + q + singles)))
            tests[first, second] = terms
    keys = tuple(tests)
    entries = np.array([tests[k] for k in keys])
    return np.array(cases, dtype=np.uint8), keys, entries[:, :, 0], entries[:, :, 1]


def colors_and_sign(graph, outputs):
    """All three basis colors are the nonzero elements of the binary plane."""
    external, keys, indices, signs = color_tests()
    tree = nx.Graph()
    tree.add_edges_from(graph.edges[e] for e in graph.spanning_tree())
    paths = {v: nx.shortest_path(tree, v, graph.root) for v in outputs}
    cycle_matrix = graph.fundamental_cycles()
    chords = np.array(list(product(range(4), repeat=3)), dtype=np.uint8)
    colors = []
    for e, (u, v) in enumerate(graph.edges):
        base = np.zeros(len(external), dtype=np.uint8)
        for j, path in enumerate(paths.values()):
            if any({a, b} == {u, v} for a, b in zip(path, path[1:])):
                base ^= external[:, j]
        loops = np.zeros(len(chords), dtype=np.uint8)
        for j, cycle in enumerate(cycle_matrix):
            if cycle[e]:
                loops ^= chords[:, j]
        colors.append(base[:, None] ^ loops[None, :])
    epsilon = np.zeros((4, 4, 4), dtype=np.int8)
    for p in permutations((1, 2, 3)):
        epsilon[p] = permutation_sign(p)
    weights = np.ones((len(external), len(chords)), dtype=np.int8)
    source = []
    for v in range(graph.nv):
        # Use external-first and then edge order, including at the grounded site.
        # Its local transpositions act on both the cubic and the removal sign.
        legs = []
        if v in outputs:
            legs.append(external[:, outputs.index(v), None])
            source.append(("external", v))
        for e, edge in enumerate(graph.edges):
            if v in edge:
                legs.append(colors[e])
                source.append((e, v))
        weights *= epsilon[tuple(legs)]
    target = [(e, v) for e, pair in enumerate(graph.edges) for v in pair]
    target += [("external", v) for v in outputs]
    wick_sign = permutation_sign([source.index(h) for h in target])
    values = (weights.sum(axis=1)[indices] * signs).sum(axis=1)
    return {k: int(w) * wick_sign for k, w in zip(keys, values, strict=True) if w}


def beta(a, b):
    return Fraction(factorial(a - 1) * factorial(b - 1), factorial(a + b - 1))


@cache
def period(edges, powers, q):
    """K4 by two propagator cuts; the parallel core by elementary beta integrals."""
    if len(edges) - len(set(v for e in edges for v in e)) + 1 == 1:
        assert sum(powers) == q
        return Fraction(prod(factorial(a - 1) for a in powers), factorial(q - 1)), 0
    for i, p in enumerate(edges):
        if p in edges[:i]:
            j = edges.index(p)
            new = list(powers)
            new[j] += powers[i] - q
            assert new[j] > 0
            factor = beta(q - powers[i], q - powers[j])
            inner = period(edges[:i] + edges[i + 1 :], tuple(new[:i] + new[i + 1 :]), q)
            return tuple(factor * c for c in inner)
    for v, count in Counter(k for edge in edges for k in edge).items():
        if count == 2:
            i, j = (e for e, pair in enumerate(edges) if v in pair)
            pair = tuple(sorted(k for e in (i, j) for k in edges[e] if k != v))
            remaining = [e for e in range(len(edges)) if e not in (i, j)]
            factor = beta(powers[i], powers[j])
            inner = period(
                tuple(edges[e] for e in remaining) + (pair,),
                tuple(powers[e] for e in remaining) + (powers[i] + powers[j],),
                q,
            )
            return tuple(factor * c for c in inner)
    assert set(edges) == set(EDGES)
    factor = Fraction(prod(factorial(a - 1) for a in powers), factorial(q - 1))
    return tuple(factor * c for c in checked_cut(tuple(powers[edges.index(e)] for e in EDGES)))


def compressed(graph, outputs, removed):
    anchors = sorted(set(range(graph.nv)) - {outputs[i] for i in removed})
    paths, endpoints = [], []
    differences, directions = {}, {}
    cycles = graph.cycle_matrix()
    for chain in series_chains(graph):
        start = 0
        c = tuple(row[chain.edges[0]] * chain.signs[0] for row in cycles)
        for j, v in enumerate(chain.vertices[1:], 1):
            if v in anchors:
                path = chain.edges[start:j]
                paths.append(path)
                directions[path[0]] = c
                endpoints.append((anchors.index(chain.vertices[start]), anchors.index(v)))
                start = j
            else:
                differences[outputs.index(v)] = chain.edges[j], c
    reduced = Graph(len(anchors), endpoints)
    bases = tuple(path[0] for path in paths)
    cotree = reduced.cotree()
    aligned = [directions[bases[e]] for e in cotree]
    standard = [[row[e] for e in cotree] for row in reduced.cycle_matrix()]
    basis_sign = int(fmpz_mat(aligned).det() * fmpz_mat(standard).det())
    assert abs(basis_sign) == 1
    singles = [anchors.index(v) for i, v in enumerate(outputs) if i not in removed]
    return reduced, paths, differences, basis_sign, singles


def integral(reduced, paths, singles):
    p = {v: tuple(int(i == j) if j < 3 else -1 for i in range(3)) for j, v in enumerate(singles)}
    density = ThreeLoopPolynomial(reduced, p, H=3, T=0, check=False)
    num, power = density.inserted(())
    chains = series_chains(reduced)
    anchors = sorted(v for v in range(reduced.nv) if reduced.degree(v) != 2)
    core = tuple(
        tuple(sorted((anchors.index(c.vertices[0]), anchors.index(c.vertices[-1])))) for c in chains
    )
    sizes = [len(path) for path in paths]
    fiber = prod(factorial(s - 1) for s in sizes)
    coefficients = Counter()
    for exp, c in num.to_dict().items():
        a = [int(x) + s for x, s in zip(exp, sizes, strict=True)]
        totals = tuple(sum(a[e] for e in chain.edges) for chain in chains)
        coefficients[totals] += rational(c) * Fraction(
            prod(factorial(x - 1) for x in a), fiber * prod(factorial(x - 1) for x in totals)
        )
    result = [Fraction(), Fraction()]
    for powers, c in coefficients.items():
        if c:
            for j, x in enumerate(period(core, powers, int(power) + 2)):
                result[j] += c * x
    return result


def verify(row, expected):
    graph = Graph(14, row["edges"])
    outputs = [v for v in range(graph.nv) if graph.degree(v) == 2]
    colors = colors_and_sign(graph, outputs)
    ng = nx.Graph(graph.edges)
    aut = sum(1 for _ in nx.isomorphism.GraphMatcher(ng, ng).isomorphisms_iter())
    assert aut == expected["aut"]
    total = [Fraction(), Fraction()]
    groups = 0
    for removed in combinations(range(10), 6):
        reduced, paths, differences, basis_sign, singles = compressed(graph, outputs, removed)
        weight = 0
        for first in combinations(removed, 3):
            second = tuple(i for i in removed if i not in first)
            c = colors.get((first, second), 0)
            if c:
                diff = [differences[i] for i in first + second]
                columns = [e for e, _ in diff] + [path[0] for path in paths]
                block = prod(int(fmpz_mat([v for _, v in diff[j : j + 3]]).det()) for j in (0, 3))
                weight += c * permutation_sign(columns) * block
        if weight:
            groups += 1
            factor = Fraction(factorial(4) * weight * basis_sign, aut)
            for i, x in enumerate(integral(reduced, paths, singles)):
                total[i] += factor * x
    assert groups == expected["groups"] and list(map(str, total)) == expected["value"], (
        row["index"],
        total,
    )
    return groups


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--index", type=int)
    args = parser.parse_args()
    graphs = [
        r
        for line in (HERE / "rooted.jsonl").read_text().splitlines()
        if (r := json.loads(line))["family"] == "bulk3_5"
    ]
    reference = json.loads((HERE / "curvature.json").read_text())
    n = groups = 0
    for row, expected in zip(graphs, reference["graphs"], strict=True):
        assert expected["index"] == row["index"]
        if args.index in (row["index"], None):
            groups += verify(row, expected)
            n += 1
    print(n, "graphs,", groups, "weighted three-dimensional integrals")
    if args.index is None:
        a, b = map(Fraction, reference["total"])
        assert all(
            sum(Fraction(r["value"][i]) for r in reference["graphs"]) == x
            for i, x in enumerate((a, b))
        )
        assert b < 0 and a + b * sum(Fraction(1, k**3) for k in range(1, 7)) < 0
