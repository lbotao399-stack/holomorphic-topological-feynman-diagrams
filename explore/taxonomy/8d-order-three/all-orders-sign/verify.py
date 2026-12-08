"""Exact checks of the all-order C^{4|1} sign, independent of fitted weights.

The analytic claim is in PROOF.md.  This file evaluates the original marked
antiholomorphic exterior product, differentiates a grounded circuit solve,
and applies the original odd edge derivatives with the form factors still
interleaved.  No all-order sign formula is used to construct these quantities.

Run: python3 explore/taxonomy/8d-order-three/all-orders-sign/verify.py
Optional --write records the deterministic certificate in this directory.
"""

from __future__ import annotations

import argparse
from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, permutations, product
import json
from pathlib import Path
import random
import sys
import time

from flint import fmpq, fmpq_mat
import networkx as nx
from networkx.algorithms.isomorphism import GraphMatcher
import numpy as np


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(ROOT / "code"))
sys.path.insert(0, str(ROOT / "explore/taxonomy/qn-holomorphic"))


def parity(order):
    return (-1) ** sum(a > b for i, a in enumerate(order) for b in order[i + 1:])


def enumeration(n):
    """All rooted classes, by full connected-subset sparsity, not native code."""
    size = 3 * n + 1
    masks = np.arange(1 << size, dtype=np.int64)
    pop = np.array([i.bit_count() for i in range(1 << size)], dtype=np.int16)
    records = []
    for tree in nx.nonisomorphic_trees(size):
        degrees = dict(tree.degree())
        if max(degrees.values()) > 3:
            continue
        leaves = {v for v in tree if degrees[v] == 1}
        extra = n + 1 - len(leaves)
        available = [v for v in tree if degrees[v] == 2]
        if extra < 0 or extra > len(available):
            continue
        induced_edges = np.zeros(1 << size, dtype=np.int16)
        for a, b in tree.edges():
            induced_edges += ((masks >> a) & 1) & ((masks >> b) & 1)
        connected = masks[(pop >= 2) & (induced_edges == pop - 1)]
        sizes = pop[connected]
        automorphisms = list(GraphMatcher(tree, tree).isomorphisms_iter())
        remaining = {frozenset(leaves | set(s)) for s in combinations(available, extra)}
        while remaining:
            marks = min(remaining, key=lambda s: sorted(s))
            orbit = {frozenset(a[v] for v in marks) for a in automorphisms}
            remaining -= orbit
            mask = sum(1 << v for v in marks)
            if np.any(3 * pop[connected & mask] > sizes + 2):
                continue
            aut = sum(frozenset(a[v] for v in marks) == marks for a in automorphisms)
            # The distinguished root is last; the output ordering is vertex order.
            start = min(marks, key=lambda v: (degrees[v], v))
            order = list(nx.bfs_tree(tree, start).nodes())
            label = {v: i for i, v in enumerate(order)}
            edges = [(label[a], label[b]) for a, b in nx.bfs_edges(tree, start)]
            edges += [(label[v], size) for v in sorted(marks, key=label.get)]
            records.append({"nb": size, "edges": edges, "aut": aut})
    return records


def randomize(spec, rng):
    size, edges = spec["nb"], spec["edges"]
    labels = list(range(size))
    rng.shuffle(labels)
    labels.append(size)
    edges = [(labels[a], labels[b]) for a, b in edges]
    edges = [(b, a) if rng.randrange(2) else (a, b) for a, b in edges]
    rng.shuffle(edges)
    degrees = [sum(v in edge for edge in edges) for v in range(size)]
    sources = [[rng.randrange(-7, 8) for _ in range(4)] if degrees[v] == 2
               else [0, 0, 0, 0] for v in range(size)]
    times = [rng.randrange(1, 12) for _ in edges]
    return edges, sources, times


def circuit(edges, sources, times, rng):
    """Kirchhoff solution and its derivative, with an independent tree choice."""
    size, count = len(sources), len(edges)
    B = fmpq_mat([[int(a == v) - int(b == v) for v in range(size)] for a, b in edges])
    resistance_inverse = fmpq_mat([[fmpq(1, times[e]) if e == k else 0
                                   for k in range(count)] for e in range(count)])
    laplacian = B.transpose() * resistance_inverse * B
    inverse = laplacian.inv()
    phi = inverse * fmpq_mat(sources)
    currents = resistance_inverse * B * phi
    U = laplacian.det()
    for t in times:
        U *= t
    graph = nx.Graph()
    graph.add_nodes_from(range(size + 1))
    for e, (a, b) in enumerate(edges):
        graph.add_edge(a, b, edge=e, weight=rng.randrange(1, 10**9))
    tree = sorted(row[2]["edge"] for row in nx.minimum_spanning_edges(graph, data=True))
    cotree = [e for e in range(count) if e not in tree]
    jacobian = fmpq_mat(4 * len(cotree), count)
    # Differentiate L phi = lambda independently for each original resistance.
    for e in range(count):
        derivative_laplacian = fmpq_mat([
            [-B[e, a] * B[e, b] / times[e] ** 2 for b in range(size)]
            for a in range(size)])
        derivative_phi = -(inverse * derivative_laplacian * phi)
        for s, c in enumerate(cotree):
            for mu in range(4):
                value = sum(B[c, v] * derivative_phi[v, mu] for v in range(size)) / times[c]
                if c == e:
                    value -= currents[c, mu] / times[c]
                jacobian[4 * s + mu, e] = value
    return B, currents, U, jacobian, tree


def marked_coefficient(B, currents, mark):
    """Coefficient of the original exterior product, without cycle matrices.

    Each iota_y(vol_4) is factored into three 1-forms by a nonzero coordinate.
    The factorization is also checked by a literal exterior expansion below.
    The determinant here has 4(3n+1) rows, not 4n rows.
    """
    count, size = B.nrows(), B.ncols()
    rows, factor = [], fmpq(1)
    for e in range(count):
        if e == mark:
            for mu in range(4):
                rows.append([B[e, v] * int(mu == nu) for v in range(size) for nu in range(4)])
            continue
        pivot = next((mu for mu in range(4) if currents[e, mu]), None)
        if pivot is None:
            return fmpq(0)
        factor *= (-1) ** pivot * currents[e, pivot]
        for mu in range(4):
            if mu == pivot:
                continue
            rows.append([B[e, v] * (int(nu == mu) - int(nu == pivot) * currents[e, mu] / currents[e, pivot])
                         for v in range(size) for nu in range(4)])
    return factor * fmpq_mat(rows).det()


def wedge1(form, row):
    result = Counter()
    for mask, value in form.items():
        for j, coefficient in enumerate(row):
            if coefficient and not (mask >> j) & 1:
                sign = (-1) ** (mask >> (j + 1)).bit_count()
                result[mask | (1 << j)] += sign * value * coefficient
    return {mask: value for mask, value in result.items() if value}


def direct_exterior(B, currents, mark):
    """Literal wedge of the four-term propagators, for the one-loop control."""
    count, size = B.nrows(), B.ncols()
    form = {0: fmpq(1)}
    for e in range(count):
        rows = [[B[e, v] * int(nu == mu) for v in range(size) for nu in range(4)]
                for mu in range(4)]
        if e == mark:
            for row in rows:
                form = wedge1(form, row)
        else:
            new = Counter()
            for mu in range(4):
                part = {mask: (-1) ** mu * currents[e, mu] * value for mask, value in form.items()}
                for nu in range(4):
                    if nu != mu:
                        part = wedge1(part, rows[nu])
                new.update(part)
            form = {mask: value for mask, value in new.items() if value}
    return form.get((1 << (4 * size)) - 1, fmpq(0))


def actual_edge_product(parities, word, mark, form_factors):
    """Apply the interleaved P_e D_e operators as literal left derivatives."""
    count = len(parities)
    letters = word[:]
    result = 1
    q = {(e, side): (parities[e] if side == 0 else 1 - parities[e])
         for e in range(count) for side in (0, 1)}
    for e in reversed(range(count)):
        # D_e = G^{AB} partial_tail,A partial_head,B: head acts first.
        for side in (1, 0):
            letter = (e, side)
            position = letters.index(letter)
            result *= (-1) ** (q[letter] * sum(q[x] for x in letters[:position]))
            letters.pop(position)
        if form_factors and e != mark:
            letter = ("form", e)
            q[letter] = 1
            letters.insert(0, letter)
    assert letters == ([("form", e) for e in range(count) if e != mark] if form_factors else [])
    return result


def check_edge_parity(rng):
    checks = 0
    for n in (0, 1, 2, 3, 4, 7, 12):
        count = 4 * n + 1
        assignments = list(product((0, 1), repeat=count)) if n <= 2 else [tuple(rng.randrange(2) for _ in range(count)) for _ in range(24)]
        for assignment in assignments:
            word = [(e, side) for e in range(count) for side in (0, 1)]
            rng.shuffle(word)
            for mark in range(count):
                raw = actual_edge_product(assignment, word, mark, True)
                ordinary = actual_edge_product(assignment, word, mark, False)
                assert raw == (-1) ** mark * ordinary
                checks += 1
    return checks


def canonical(word, parities):
    if len([x for x in word if parities[x]]) != len({x for x in word if parities[x]}):
        return 0, ()
    sign = (-1) ** sum(a > b and parities[a] and parities[b] for i, a in enumerate(word) for b in word[i + 1:])
    return sign, tuple(sorted(word))


def check_classical():
    """Literal contraction of the 1/6 cubic, versus the native Q0 on all <=3-letter words."""
    from theories import build
    from wick import Algebra
    import polyops
    H, sl = build("8d", "su2")
    algebra = Algebra(sl, H)
    V, G, denominator, parities = algebra.V, algebra.G, algebra.Gden, algebra.pi
    cubic = [(int(a), int(b), int(c), Fraction(int(V[a, b, c]), 6)) for a, b, c in zip(*np.nonzero(V))]
    assert all((parities[a] + parities[b] + parities[c]) % 2 == 0 for a, b, c, _ in cubic)
    assert all((parities[a] + parities[b]) % 2 == 1 for a, b in zip(*np.nonzero(G)))
    checked = nonzero = 0
    for length in range(1, 4):
        for original in combinations_with_replacement(range(sl.N), length):
            sign, original = canonical(original, parities)
            if not sign:
                continue
            exact = Counter()
            for position, head in enumerate(original):
                for tail in range(sl.N):
                    if not G[tail, head]:
                        continue
                    for a, b, c, coefficient in cubic:
                        full = [("v", 0, a), ("v", 1, b), ("v", 2, c)] + [("r", k, col) for k, col in enumerate(original)]
                        j = 3 + position
                        head_sign = (-1) ** (parities[head] * sum(parities[x[2]] for x in full[:j]))
                        full.pop(j)
                        for k in range(3):
                            if full[k][2] != tail:
                                continue
                            factor = head_sign * (-1) ** (parities[tail] * sum(parities[x[2]] for x in full[:k]))
                            word = [x[2] for i, x in enumerate(full) if i != k]
                            sg, monomial = canonical(word, parities)
                            if sg:
                                exact[monomial] += coefficient * factor * sg * Fraction(int(G[tail, head]), denominator)
            exact = {m: q for m, q in exact.items() if q}
            zero = (0,) * 4
            native = algebra.q0({tuple((i, zero) for i in original): 1})
            expected = {tuple((i, zero) for i in m): polyops.modq(q) for m, q in exact.items()}
            assert native == expected
            # Rational reconstruction is unambiguous here: the complete native
            # cubic has at most 3*6^2 terms, each of magnitude <= 1/2.
            assert 2 * (3 * sl.N ** 2) ** 2 < polyops.P
            assert {tuple(i for i, _ in m): Fraction(polyops.ratrec(c)) for m, c in native.items()} == exact
            checked += 1
            nonzero += bool(exact)
    return {"words": checked, "nonzero": nonzero, "factor": "1/2", "relative_sign": 1}


def check_physical_parities(record, n, number):
    """Every nonzero field-parity assignment of the connected cubic color tree."""
    sys.path.insert(0, str(HERE.parent))
    from cycle import ColourTree
    from kernels import Diagram
    tree = ColourTree(Diagram(n, number, record))
    ga = tree.ga
    checks = 0
    for even_leaf in tree.parents:
        _, leg_parities, output_parities = tree.parity_data(even_leaf)
        input_parities = [int(even_leaf == ("d", i)) for i in range(len(ga.spokes))]
        parities = {}
        word = []
        for v in range(ga.nb):
            for item in ga.legs[v]:
                if item[0] == "e":
                    token = ("edge", item[1], v)
                    parities[token] = leg_parities[item[1], v]
                else:
                    token = ("out", item[1], item[2])
                    parities[token] = output_parities[item[1:]]
                word.append(token)
            assert sum(parities[token] for token in word[-3:]) == 2
        for i, q in enumerate(input_parities):
            token = ("input", i)
            parities[token] = q
            word.append(token)
        removals = []
        for e in reversed(range(len(ga.edges))):
            tail, head = ga.edges[e]
            h = ("input", ga.spokes.index(e)) if head == ga.root else ("edge", e, head)
            t = ("edge", e, tail)
            assert parities[h] + parities[t] == 1
            removals.append((e, h, t))
        native = ga.sign(leg_parities, output_parities, input_parities, tuple(range(len(ga.spokes))))
        for mark in range(len(ga.edges)):
            remaining, signs, q = word[:], 1, parities.copy()
            for e, h, t in removals:
                for token in (h, t):
                    position = remaining.index(token)
                    signs *= (-1) ** (q[token] * sum(q[x] for x in remaining[:position]))
                    remaining.pop(position)
                if e != mark:
                    token = ("form", e)
                    q[token] = 1
                    remaining.insert(0, token)
            assert signs == (-1) ** mark * native
            expected = ([("form", e) for e in range(len(ga.edges)) if e != mark]
                        + [("out", v, k) for v, k in ga.outputs])
            assert remaining == expected
            checks += 1
    assert checks == (3 * n + 3) * (4 * n + 1)
    return checks


def check_native_classes(records, n):
    from rgraphs import rooted_trees
    native = rooted_trees(4, n)
    assert len(native) == len(records)
    match = nx.algorithms.isomorphism.categorical_node_match("root", False)
    def graph(record):
        g = nx.Graph(record["edges"])
        nx.set_node_attributes(g, {v: v == record["nb"] for v in g}, "root")
        return g
    available = [(graph(row), row["aut"]) for row in native]
    for record in records:
        g = graph(record)
        found = next(i for i, (h, aut) in enumerate(available) if nx.is_isomorphic(g, h, node_match=match))
        assert available.pop(found)[1] == record["aut"]
    assert not available


def check_prior_fits():
    """The earlier Ward fits are comparisons; they do not enter the derivation."""
    from rgraphs import rooted_trees
    two = json.loads((HERE.parent / "jets.json").read_text())
    weights = [Fraction(-1, row["aut"]) for row in rooted_trees(4, 2)]
    matrix = [[Fraction(x) for x in row] for row in two["order_two_matrix"]]
    rhs = [Fraction(x) for x in two["order_two_rhs"]]
    assert all(sum(x * y for x, y in zip(row, weights)) == value for row, value in zip(matrix, rhs))
    assert str(fmpq_mat(two["order_two_matrix"]).det()) == two["order_two_determinant"]
    three = json.loads((HERE.parent / "rank.json").read_text())
    assert [str(Fraction(-1, row["aut"])) for row in rooted_trees(4, 3)] == three["weights"]
    return {"order_two_equations": 3, "order_three_weights": 12}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--max-order", type=int, default=4)
    args = parser.parse_args()
    rng = random.Random(20261208)
    started = time.monotonic()
    result = {"seed": 20261208, "classical": check_classical(), "graded_edge_products": check_edge_parity(rng),
              "prior_fits": check_prior_fits(), "orders": []}
    print("classical", result["classical"], flush=True)
    print("graded edge products", result["graded_edge_products"], flush=True)
    from htk import Graph
    from htk.brute import density
    for n in range(1, args.max_order + 1):
        records = enumeration(n)
        if n <= 3:
            check_native_classes(records, n)
        print("enumerated", n, "classes", len(records), flush=True)
        order = {"n": n, "classes": len(records), "marked_checks": 0, "nonzero_marks": 0,
                 "native_densities": 0, "literal_exterior_marks": 0,
                 "physical_parity_marks": 0,
                 "omitted_mark_sign_rejected": 0,
                 "sum_inverse_automorphisms": str(sum((Fraction(1, r["aut"]) for r in records), Fraction(0))), "certificates": []}
        for index, record in enumerate(records):
            order["physical_parity_marks"] += check_physical_parities(record, n, index + 1)
            edges, sources, times = randomize(record, rng)
            B, currents, U, J, tree = circuit(edges, sources, times, rng)
            E = len(edges)
            original = density(Graph(record["nb"] + 1, edges), times, sources).rational()
            order["native_densities"] += 1
            values = []
            for mark in range(E):
                exterior = marked_coefficient(B, currents, mark)
                minor = fmpq_mat([[J[i, e] for e in range(E) if e != mark] for i in range(4 * n)]).det()
                assert exterior / U ** 4 == minor
                assert (-1) ** mark * exterior / (U ** 4 * times[mark]) == fmpq(original.numerator, original.denominator)
                if n == 1:
                    assert direct_exterior(B, currents, mark) == exterior
                    order["literal_exterior_marks"] += 1
                order["marked_checks"] += 1
                order["nonzero_marks"] += bool(exterior)
                if mark % 2 and exterior:
                    assert exterior / (U ** 4 * times[mark]) != fmpq(original.numerator, original.denominator)
                    order["omitted_mark_sign_rejected"] += 1
                values.append(str(exterior))
            order["certificates"].append({"class": index + 1, "aut": record["aut"], "edges": edges,
                                          "sources": sources, "times": times, "tree": tree,
                                          "U": str(U), "marked_exterior_coefficients": values,
                                          "original_reduced_density": str(original)})
        assert order["nonzero_marks"] > 0
        result["orders"].append(order)
        print({k: v for k, v in order.items() if k != "certificates"}, flush=True)
    result["epsilon_0_through_12"] = [(-1) ** (n * (n - 1) // 2) for n in range(13)]
    # Edges are tuples during computation and JSON arrays in the certificate.
    # Canonicalize only that serialization distinction before comparison.
    serialized = json.dumps(result, indent=2) + "\n"
    if args.write:
        (HERE / "checks.json").write_text(serialized)
    elif (HERE / "checks.json").exists():
        assert json.loads((HERE / "checks.json").read_text()) == json.loads(serialized)
        print("certificate replay: equal", flush=True)
    print("seconds", round(time.monotonic() - started, 3), flush=True)


if __name__ == "__main__":
    main()
