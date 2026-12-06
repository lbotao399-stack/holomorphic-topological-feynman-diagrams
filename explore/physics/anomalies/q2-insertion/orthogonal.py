"""Orthogonal colour contractions over Q[N] with the fundamental trace form."""

from collections import defaultdict
from fractions import Fraction
from itertools import product

from ward import cycles_key, local_words, trace_terms


def skew_faces(words):
    """Trace reversal of skew matrices contributes (-1)^length."""
    sign, faces = 1, []
    for word in words:
        (forward,) = cycles_key([word])
        (reverse,) = cycles_key([word[::-1]])
        if reverse == forward and len(word) % 2:
            return 0, ()
        if reverse < forward:
            sign *= (-1) ** len(word)
            forward = reverse
        faces.append(forward)
    return sign, tuple(sorted(faces))


def skew_terms(values):
    total = defaultdict(Fraction)
    for (rank, words), value in values.items():
        sign, faces = skew_faces(words)
        total[rank, faces] += sign * value
    return {k: v for k, v in total.items() if v}


def faces_for_gluing(words, edge_count, external, twists):
    # Half-edge h has matrix ends 2h and 2h+1. Local traces pair one right end
    # with the next left end. Propagators give the second matching.
    count = 2 * (2 * edge_count + len(external))
    vertex, edge = [-1] * count, [-1] * count
    for word in words:
        for h, following in zip(word, word[1:] + word[:1]):
            right, left = 2 * h + 1, 2 * following
            vertex[right], vertex[left] = left, right
    for e, twisted in enumerate(twists):
        for side in (0, 1):
            left = 4 * e + side
            right = 4 * e + 2 + (side if twisted else 1 - side)
            edge[left], edge[right] = right, left
    for h in external:
        edge[2 * h], edge[2 * h + 1] = 2 * h + 1, 2 * h
    seen = set()
    rank, sign, faces = 0, (-1) ** sum(twists), []
    for initial in range(count):
        if initial in seen:
            continue
        current, word = initial, []
        while current not in seen:
            seen.update((current, edge[current]))
            half = current // 2
            if half in external:
                word.append(external[half])
                if current % 2:
                    sign = -sign
            current = vertex[edge[current]]
        if word:
            faces.append(word)
        else:
            rank += 1
    reversal, canonical = skew_faces(faces)
    return rank, canonical, sign * reversal


def contract(cubics, quartic, edges, external):
    edge_count = len(edges)
    common = Fraction(2 ** len(cubics), 2**edge_count)
    result = defaultdict(Fraction)
    for (power, words), weight in quartic.items():
        for twists in product((0, 1), repeat=edge_count):
            loops, faces, sign = faces_for_gluing([*cubics, *words], edge_count, external, twists)
            if sign:
                result[power + loops, faces] += sign * weight * common
    return {k: v for k, v in result.items() if v}


def graph_colours(graph):
    cubics, slots, external = local_words(graph)
    quartic = defaultdict(Fraction)
    for power, partition, factor in ((1, (4,), 1), (0, (4,), -8), (0, (2, 2), 3)):
        for faces, weight in trace_terms(partition, slots).items():
            quartic[power, faces] += factor * weight / 48
    return contract(cubics, quartic, graph["edges"], external)


def diagonal_three_loop(records):
    """Contract each of the nine unrooted cubic graphs with four external X's."""
    import networkx as nx
    from colour import rule_words

    totals = defaultdict(Fraction)
    rows = []
    for graph in records:
        edges, ext = graph["edges"], [*graph["legs"], graph["root"]]
        words, sign = rule_words(graph["nv"], edges, ext)
        start = 2 * len(edges)
        external = {start + i: 0 for i in range(4)}
        cubics = []
        for vertex in words:
            cubics.append(
                tuple(start + ext.index(h[1]) if h[0] == "x" else 2 * h[1] + h[2] for h in vertex)
            )
        result = contract(cubics, {(0, ()): Fraction(1)}, edges, external)
        simple = nx.Graph(edges)
        aut = sum(1 for _ in nx.isomorphism.GraphMatcher(simple, simple).isomorphisms_iter())
        row = {}
        for (power, faces), coefficient in result.items():
            partition = tuple(sorted(map(len, faces), reverse=True))
            row[power, partition] = sign * coefficient
            for ch, scalar in graph["bare"].items():
                totals[ch, power, partition] += Fraction(scalar) * sign * coefficient / aut
        rows.append(
            {
                "graph": graph["idx"],
                "automorphisms": aut,
                "colour": {str(k): str(v) for k, v in sorted(row.items())},
            }
        )
    totals = {k: v for k, v in totals.items() if v}
    return rows, totals


def polarize(tensor):
    vertex = defaultdict(Fraction)
    for (channel, rank, partition), coefficient in tensor.items():
        if channel != "1":
            raise ArithmeticError("An orthogonal zeta channel survives.")
        for words, weight in trace_terms(partition, tuple(range(4))).items():
            vertex[rank, words] += coefficient * weight
    return vertex
