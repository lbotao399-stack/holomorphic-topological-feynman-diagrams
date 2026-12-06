"""Assemble Q2 O1 in the formal GL trace algebra and compare it to the classical variation of O3."""

import argparse
from ast import literal_eval
from collections import defaultdict
from fractions import Fraction
from functools import cache
from itertools import combinations, permutations, product
import json
from math import factorial

from kinematics import HERE, POWERS, balanced_chart, determinant, evaluate_polynomial


def parity(order):
    return (-1) ** sum(a > b for i, a in enumerate(order) for b in order[i + 1 :])


def cycles_key(words):
    return tuple(sorted(min(w[j:] + w[:j] for j in range(len(w))) for w in map(tuple, words)))


def trace_terms(partition, slots):
    """Polarization of a product of traces at a single matrix."""
    counts = defaultdict(Fraction)
    for ordered in permutations(slots):
        words = []
        offset = 0
        for size in partition:
            words.append(ordered[offset : offset + size])
            offset += size
        counts[cycles_key(words)] += Fraction(1, factorial(len(slots)))
    return counts


def one_loop_vertex(slots):
    """Symmetrized adjoint trace / 48; ad X = left(X) - right(X)."""
    terms = defaultdict(Fraction)
    for ordered in permutations(slots):
        for mask in product((0, 1), repeat=4):
            left = tuple(h for h, side in zip(ordered, mask) if not side)
            right = tuple(h for h, side in zip(ordered, mask) if side)[::-1]
            words = tuple(w for w in (left, right) if w)
            terms[2 - len(words), cycles_key(words)] += Fraction((-1) ** sum(mask), 48 * 24)
    return {k: v for k, v in terms.items() if v}


def join_traces(words, external, partners):
    """Pair matrix half-edges by the inverse trace form."""
    successor = {half: word[(j + 1) % len(word)] for word in words for j, half in enumerate(word)}
    seen, faces, empty = set(), [], 0
    for first in successor:
        if first in seen:
            continue
        word, current = [], first
        while current not in seen:
            seen.add(current)
            if current in external:
                word.append(external[current])
            current = successor[partners.get(current, current)]
        if word:
            faces.append(word)
        else:
            empty += 1
    return empty, cycles_key(faces)


def local_words(graph):
    edges, outputs = graph["edges"], graph["output_vertices"]
    # Half-edges 2e, 2e+1 are the ordered tail and head. External ids begin at 2|E|.
    start = 2 * len(edges)
    external = {start + i: i for i in range(5)}
    cubics = []
    for v in range(5):
        incoming = [2 * e + 1 for e, (_, head) in enumerate(edges) if head == v]
        outgoing = [2 * e for e, (tail, _) in enumerate(edges) if tail == v]
        output = [start + outputs.index(v)] if v in outputs else []
        cubics.append(tuple(incoming + output + outgoing))
    slots = tuple(2 * e + int(sign == 1) for e, sign in graph["signed_spokes"])
    slots += tuple(start + i for i in range(len(outputs), 5))
    return cubics, slots, external


def graph_colours(graph):
    cubics, slots, external = local_words(graph)
    partners = {i: i ^ 1 for i in range(2 * len(graph["edges"]))}
    quartic = one_loop_vertex(slots)
    total = defaultdict(Fraction)
    for orientations in product((0, 1), repeat=5):
        words = [w if not flip else (w[0], w[2], w[1]) for w, flip in zip(cubics, orientations)]
        sign = (-1) ** sum(orientations)
        for (rank, traces), coeff in quartic.items():
            loops, faces = join_traces([*words, *traces], external, partners)
            total[rank + loops, faces] += sign * coeff
    return {key: value for key, value in total.items() if value}


ORDERINGS = [(order, parity(order)) for order in permutations(range(5))]


@cache
def relabel(key, order):
    rank, words = key
    return rank, cycles_key(tuple(order[h] for h in word) for word in words)


def prepare_insertion(graph, colour_evaluator=graph_colours):
    colours = colour_evaluator(graph)
    root_degree = len(graph["signed_spokes"])
    derivative_sign = (-1) ** (root_degree * (root_degree - 1) // 2)
    scalar = Fraction(
        -graph["wick_sign"] * derivative_sign, graph["rooted_aut"] * factorial(4 - root_degree)
    )
    # The minus here converts the engine kernel to the signed S2 integral at n=2.
    terms = []
    for order, sign in ORDERINGS:
        terms.append(
            (order, {relabel(key, order): value * scalar * sign for key, value in colours.items()})
        )
    return tuple(map(Fraction, graph["coefficients"])), terms


def insertion_at(prepared, momenta):
    total = defaultdict(Fraction)
    for coefficients, orderings in prepared:
        for order, colours in orderings:
            integral = evaluate_polynomial(coefficients, [momenta[i] for i in order])
            for key, coefficient in colours.items():
                total[key] += integral * coefficient
    return {key: value for key, value in total.items() if value}


def three_loop_vertex():
    data = json.loads((HERE.parent / "assemble_n3.json").read_text())["T3"]
    vertex = defaultdict(Fraction)
    for key, coefficient in data.items():
        channel, rank, partition = literal_eval(key)
        if channel != "1":
            raise ArithmeticError("A nonrational channel survives in the three-loop tensor.")
        for words, weight in trace_terms(partition, tuple(range(4))).items():
            vertex[rank, words] += Fraction(coefficient) * weight
    return vertex


def classical_variation(vertex, momenta):
    """Q0 C = [C,C]/2. O3 in the common units is minus Delta cubed times T3."""
    total = defaultdict(Fraction)
    for i, j in combinations(range(5), 2):
        rest = [k for k in range(5) if k not in (i, j)]
        merged = tuple(a + b for a, b in zip(momenta[i], momenta[j]))
        scalar = -((-1) ** (i + j - 1)) * determinant(merged, momenta[rest[0]], momenta[rest[1]]) ** 3
        for (rank, faces), coefficient in vertex.items():
            for bracket, sign in (((i, j), 1), ((j, i), -1)):
                expanded = [
                    tuple(h for slot in word for h in (bracket if slot == 0 else (rest[slot - 1],)))
                    for word in faces
                ]
                total[rank, cycles_key(expanded)] += scalar * sign * coefficient
    return {key: value for key, value in total.items() if value}


def compare(operators, vertex, data, reduce_traces=dict):
    results = []
    for momenta in [*(balanced_chart(p) for p in POWERS), *data["control_momenta"]]:
        actual = reduce_traces(insertion_at(operators, momenta))
        other = reduce_traces(classical_variation(vertex, momenta))
        differences = {key: actual.get(key, 0) + other.get(key, 0) for key in set(actual) | set(other)}
        if any(differences.values()):
            key = next(k for k, value in differences.items() if value)
            raise ArithmeticError(
                f"Ward residual at {momenta}, {key}: {actual.get(key, 0)} + {other.get(key, 0)}"
            )
        results.append({"momenta": momenta, "nonzero_trace_coefficients": len(actual)})
    return results


def build():
    data = json.loads((HERE / "kinematics.json").read_text())
    if data["powers"] != list(map(list, POWERS)):
        raise ArithmeticError("The scalar polynomial basis changed.")
    operators = [prepare_insertion(g) for g in data["rooted_graphs"]]
    return {"checks": compare(operators, three_loop_vertex(), data)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = json.dumps(build(), indent=2) + "\n"
    path = HERE / "ward.json"
    if args.write:
        path.write_text(result)
    elif path.read_text() != result:
        raise ArithmeticError("The Ward identity evidence changed.")
    print("All trace coefficients agree at the full interpolation set and both controls.")
