"""Reduce the hCS anomaly graphs using only the invariant form and the Lie bracket."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache, reduce
from itertools import combinations, combinations_with_replacement, permutations
import json
from math import factorial, gcd
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from kinematics import HERE, POWERS, balanced_chart, determinant, evaluate_polynomial
from ward import ORDERINGS, local_words

sys.path.insert(0, str(HERE.parent))
from colour import rule_words


def primitive(row):
    """Primitive integer equation with a positive leading coefficient."""
    row = {i: c for i, c in row.items() if c}
    if row:
        divisor = reduce(gcd, row.values())
        if row[max(row)] < 0:
            divisor = -divisor
        if divisor != 1:
            row = {i: c // divisor for i, c in row.items()}
    return row


def add_row(basis, row):
    """Fraction-free elimination. Every stored pivot is an exact Jacobi consequence."""
    while row:
        p = max(row)
        if p not in basis:
            basis[p] = primitive(row)
            return
        other = basis[p]
        common = gcd(row[p], other[p])
        first, second = other[p] // common, row[p] // common
        row = {i: c * first for i, c in row.items()}
        for i, c in other.items():
            row[i] = row.get(i, 0) - second * c
        row = primitive(row)


def accumulate(target, terms, scale):
    for i, value in terms.items():
        total = target.get(i, 0) + scale * value
        if total:
            target[i] = total
        else:
            target.pop(i, None)


def vector_color_controls(seeds, projections, legs):
    """Evaluate the actual epsilon tensors with the Euclidean trace-dual basis."""
    import numpy as np

    epsilon = np.zeros((3, 3, 3), dtype=np.int64)
    for order in permutations(range(3)):
        epsilon[order] = (-1) ** sum(
            x > y for j, x in enumerate(order) for y in order[j + 1 :]
        )
    vectors = np.array(((1, 2, -1), (-2, 1, 3), (1, 0, 2), (3, -1, 1), (2, 3, 1)))

    @cache
    def contraction(network, external):
        args = []
        for vertex in network:
            args.extend([epsilon, vertex])
        return np.einsum(*args, external, optimize="greedy")

    basis = {}
    nonzero = 0
    for words, coordinates in zip(seeds, projections):
        labels = {}
        network = tuple(
            tuple(labels.setdefault(h, len(labels)) for h in w) for w in words
        )
        external = [h for h in labels if h < 0]
        value = contraction(network, tuple(labels[h] for h in external))
        for h in external:
            value = np.tensordot(vectors[-1 - h], value, axes=(0, 0))
        value = int(value)
        missing = sorted(set(range(-legs, 0)) - set(external))
        if missing:
            if len(missing) != 2:
                raise ArithmeticError("Unexpected isolated external metric.")
            value *= int(vectors[-1 - missing[0]] @ vectors[-1 - missing[1]])
        nonzero += bool(value)
        row = dict(coordinates)
        while row:
            first = min(row)
            if first not in basis:
                scale = Fraction(1, row[first])
                basis[first] = ({i: c * scale for i, c in row.items()}, value * scale)
                break
            known, measured = basis[first]
            scale = row[first]
            accumulate(row, known, -scale)
            value -= scale * measured
        else:
            if value:
                raise ArithmeticError(
                    "An independent epsilon contraction disagrees with the Jacobi reduction."
                )
    if not nonzero:
        raise ArithmeticError("All independent tensor controls vanished.")
    return nonzero


def presentation(binary, n, seeds):
    source = (
        str(n)
        + "\n"
        + "".join(
            " ".join(str(h) for vertex in words for h in vertex) + "\n"
            for words in seeds
        )
    )
    result = subprocess.run(
        [binary], input=source, text=True, capture_output=True, check=True
    )
    signed_ids, relations = [], set()
    for line in result.stdout.splitlines():
        tag, *fields = line.split()
        values = tuple(map(int, fields))
        if tag == "S":
            signed_ids.append(values[0])
        elif tag == "R":
            row = Counter()
            for i in values:
                if i:
                    row[abs(i)] += 1 if i > 0 else -1
            if row := primitive(row):
                relations.add(tuple(sorted(row.items())))
        elif tag == "T":
            count, odd = values
        else:
            raise ArithmeticError("Unrecognized diagram record.")
    if len(signed_ids) != len(seeds):
        raise ArithmeticError("An external labeling was lost.")
    basis = {}
    for row in sorted(relations, key=lambda r: (len(r), r)):
        add_row(basis, dict(row))
    # Each pivot is expressed through smaller indices. Substitute in this order
    # to obtain a rational normal form for each diagram used in the presentation.
    normal = {}
    for i in range(1, count + 1):
        if i not in basis:
            normal[i] = {i: Fraction(1)}
            continue
        row = basis[i]
        value = {}
        for j, c in row.items():
            if j != i:
                accumulate(value, normal[j], Fraction(-c, row[i]))
        normal[i] = value
    for row in relations:
        value = {}
        for i, c in row:
            accumulate(value, normal[i], c)
        if value:
            raise ArithmeticError(
                "An exact Jacobi equation failed after back substitution."
            )
    projections = [
        {} if i == 0 else {j: c if i > 0 else -c for j, c in normal[abs(i)].items()}
        for i in signed_ids
    ]
    measured = vector_color_controls(seeds, projections, 4 if n == 8 else 5)
    return projections, dict(
        oriented_seeds=len(seeds),
        nonzero_epsilon_controls=measured,
        loopless_classes=count,
        odd_automorphisms=odd,
        jacobi_equations=len(relations),
        jacobi_rank=len(basis),
        free_coordinates=count - odd - len(basis),
    )


def quartic_graph(graph):
    external = [*graph["legs"], graph["root"]]
    vertices, sign = rule_words(graph["nv"], graph["edges"], external)
    words = tuple(
        tuple(-1 - external.index(h[1]) if h[0] == "x" else h[1] for h in row)
        for row in vertices
    )
    return words, sign


def relabel(words, labels):
    return tuple(tuple(labels[-1 - h] if h < 0 else h for h in row) for row in words)


def box(slots, first_edge):
    # Trace cyclicity and skew-adjoint reversal leave three orderings.
    for tail in permutations(slots[1:]):
        if tail[0] < tail[-1]:
            yield tuple(
                (first_edge + (k - 1) % 4, h, first_edge + k)
                for k, h in enumerate((slots[0], *tail))
            )


def rooted_graphs(graph, metric_square):
    cubics, slots, external = local_words(graph)
    count = len(graph["edges"])

    def label(h):
        return -1 - external[h] if h in external else h // 2

    vertices = tuple(tuple(map(label, row)) for row in cubics)
    slots = tuple(map(label, slots))
    if not metric_square:
        for polygon in box(slots, count):
            yield vertices + polygon
        return
    for partner in range(1, 4):
        rest = [k for k in range(1, 4) if k != partner]
        replace = {}
        for left, right in (
            (slots[0], slots[partner]),
            (slots[rest[0]], slots[rest[1]]),
        ):
            # A pair of external slots is a separate metric factor. Its labels
            # are the two missing external labels and are fixed by all IHX moves.
            if max(left, right) >= 0:
                replace[max(left, right)] = min(left, right)
        yield tuple(tuple(replace.get(h, h) for h in word) for word in vertices)


def quartic_tensor(binary, graphs, automorphisms):
    seeds, terms = [], []
    for graph, aut in zip(graphs, automorphisms):
        words, sign = quartic_graph(graph)
        for labels in permutations(range(-1, -5, -1)):
            seeds.append(relabel(words, labels))
            terms.append((graph["idx"], Fraction(sign, 24), graph["bare"], aut))
    projections, stats = presentation(binary, 8, seeds)
    colors = defaultdict(dict)
    channels = defaultdict(dict)
    for vector, (idx, weight, scalar, aut) in zip(projections, terms):
        accumulate(colors[idx], vector, weight)
        for ch, value in scalar.items():
            accumulate(channels[ch], vector, Fraction(value) * weight / aut)
    if not channels["1"] or channels["z3"]:
        raise ArithmeticError(
            "The universal rational and zeta channels differ from the claim."
        )
    # W_0, W_1 are the two independent symmetrized graph tensors used in the text.
    factors = [
        (1, 0),
        (0, 1),
        (0, 1),
        (1, Fraction(-3, 2)),
        (0, Fraction(1, 2)),
        (0, 0),
        (0, Fraction(1, 2)),
        (0, 1),
        (0, Fraction(1, 2)),
    ]
    for i, (first, second) in enumerate(factors):
        difference = dict(colors[i])
        accumulate(difference, colors[0], -first)
        accumulate(difference, colors[1], -second)
        if difference:
            raise ArithmeticError("A symmetrized three-loop color differs.")
    difference = dict(channels["1"])
    accumulate(difference, colors[0], Fraction(2, 414720))
    accumulate(difference, colors[1], Fraction(-5, 414720))
    if difference:
        raise ArithmeticError("The reduced quartic has incorrect coefficients.")
    return dict(
        presentation=stats,
        quartic={i: str(c) for i, c in sorted(channels["1"].items())},
        individual_graphs={
            idx: {i: str(c) for i, c in sorted(value.items())}
            for idx, value in colors.items()
        },
    )


def ward_tensors(binary, graphs, automorphisms, data, metric_square=False):
    seeds, terms = [], []
    for index, graph in enumerate(data["rooted_graphs"]):
        r = len(graph["signed_spokes"])
        sign = -graph["wick_sign"] * (-1) ** (r * (r - 1) // 2)
        common = Fraction(sign, 3 * graph["rooted_aut"] * factorial(4 - r))
        if not metric_square:
            common /= 48
        for polygon in rooted_graphs(graph, metric_square):
            for order, parity in ORDERINGS:
                seeds.append(relabel(polygon, [-1 - i for i in order]))
                terms.append((("insertion", index, order), common * parity))
    vertices = []
    if metric_square:
        # The candidate three-loop quartic for a unit metric-square insertion is -T_1/90.
        for polygon in box((-1, -2, -3, -4), 0):
            vertices.append((polygon, 4, Fraction(-1, 90 * 48 * 3)))
    else:
        for graph, aut in zip(graphs, automorphisms):
            words, sign = quartic_graph(graph)
            # Its zeta coefficient was proved zero in the four-slot calculation.
            vertices.append(
                (
                    words,
                    len(graph["edges"]),
                    Fraction(graph["bare"].get("1", 0)) * sign / aut,
                )
            )
    for words, internal, coefficient in vertices:
        for i, j in combinations(range(5), 2):
            rest = [s for s in range(5) if s not in (i, j)]
            for labels in permutations([internal, *[-1 - s for s in rest]]):
                seeds.append((*relabel(words, labels), (internal, -1 - i, -1 - j)))
                weight = coefficient * (-1) ** (i + j) / 24
                terms.append((("classical", i, j), weight))
    projections, stats = presentation(binary, 5 if metric_square else 9, seeds)
    tensors = defaultdict(dict)
    for vector, (key, weight) in zip(projections, terms):
        accumulate(tensors[key], vector, weight)
    coefficients = [
        list(map(Fraction, g["coefficients"])) for g in data["rooted_graphs"]
    ]
    counts = []
    for momenta in [*(balanced_chart(p) for p in POWERS), *data["control_momenta"]]:
        actual, classical = {}, {}
        for (side, first, second), vector in tensors.items():
            if side == "insertion":
                scalar = evaluate_polynomial(
                    coefficients[first], [momenta[i] for i in second]
                )
                accumulate(actual, vector, scalar)
            else:
                rest = [k for k in range(5) if k not in (first, second)]
                merged = tuple(a + b for a, b in zip(momenta[first], momenta[second]))
                scalar = determinant(merged, momenta[rest[0]], momenta[rest[1]]) ** 3
                accumulate(classical, vector, scalar)
        counts.append(len(actual))
        accumulate(classical, actual, 1)
        if classical:
            raise ArithmeticError(f"Universal Ward residual at {momenta}: {classical}")
    if not any(counts):
        raise ArithmeticError("The insertion vanished on every control.")
    return dict(presentation=stats, nonzero_coordinates=counts)


def exceptional_quartics():
    from sympy import Matrix
    from kinematics import ROOT

    sys.path.insert(0, str(ROOT / "notes/5d-cs-all-orders"))
    from verify_lie_classification import cartan, roots

    rows = []
    for p in map(balanced_chart, POWERS):
        row = []
        for i, j in combinations(range(5), 2):
            rest = [k for k in range(5) if k not in (i, j)]
            merged = tuple(x + y for x, y in zip(p[i], p[j]))
            row.append(
                (-1) ** (i + j) * determinant(merged, p[rest[0]], p[rest[1]]) ** 3
            )
        rows.append(row)
    matrix = Matrix(rows)
    _, pivots = matrix.T.rref()
    minor = matrix[list(pivots), :].det()
    if len(pivots) != 10 or not minor:
        raise ArithmeticError(
            "The five-point variation does not detect every bracket slot."
        )
    report = {}
    for kind, rank, size in (
        ("G", 2, 14),
        ("F", 4, 52),
        ("E", 6, 78),
        ("E", 7, 133),
        ("E", 8, 248),
    ):
        weights = roots(cartan(kind, rank))
        if len(weights) + rank != size:
            raise ArithmeticError("Incomplete root system.")
        quadratic = [
            [sum(a[i] * a[j] for a in weights) for j in range(rank)]
            for i in range(rank)
        ]
        count = 0
        for i, j, k, last in combinations_with_replacement(range(rank), 4):
            quartic = sum(a[i] * a[j] * a[k] * a[last] for a in weights)
            product = (
                quadratic[i][j] * quadratic[k][last]
                + quadratic[i][k] * quadratic[j][last]
                + quadratic[i][last] * quadratic[j][k]
            )
            if 6 * (size + 2) * quartic != 5 * product:
                raise ArithmeticError(
                    "The exceptional adjoint quartic does not factor."
                )
            count += 1
        report[kind + str(rank)] = dict(
            roots=len(weights),
            quartic_components=count,
            ratio_per_squared_quadratic_index=str(Fraction(-1, 1728 * (size + 2))),
        )
    return dict(
        bracket_minor_rows=list(pivots), bracket_minor=int(minor), simple=report
    )


def build():
    import networkx as nx

    data = json.loads((HERE / "kinematics.json").read_text())
    graphs = json.loads((HERE.parent / "kernels_n3.json").read_text())
    automorphisms = []
    for graph in graphs:
        original = nx.Graph(graph["edges"])
        automorphisms.append(
            sum(
                1
                for _ in nx.isomorphism.GraphMatcher(
                    original, original
                ).isomorphisms_iter()
            )
        )
    if data["powers"] != list(map(list, POWERS)):
        raise ArithmeticError("The kinematic chart order changed.")
    with TemporaryDirectory() as directory:
        binary = Path(directory) / "jacobi_graphs"
        subprocess.run(
            [
                os.environ.get("CXX", "c++"),
                "-std=c++17",
                "-O3",
                str(HERE / "jacobi_graphs.cpp"),
                "-o",
                str(binary),
            ],
            check=True,
        )
        return dict(
            quartic=quartic_tensor(binary, graphs, automorphisms),
            ward=ward_tensors(binary, graphs, automorphisms, data),
            metric_square=ward_tensors(
                binary, graphs, automorphisms, data, metric_square=True
            ),
            exceptional=exceptional_quartics(),
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    report = build()
    payload = json.dumps(report, indent=2) + "\n"
    target = HERE / "jacobi_ward.json"
    if args.write:
        target.write_text(payload)
    elif target.read_text() != payload:
        raise ArithmeticError("The universal color certificate changed.")
    print(report["quartic"]["presentation"])
    print(report["ward"]["presentation"])
    print(
        "The quartic zeta channel and all 22 five-slot Ward residuals vanish over the rationals."
    )
