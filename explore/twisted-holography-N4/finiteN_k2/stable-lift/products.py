"""Exact rank modulo boundaries and all positive-length products at level 36."""

from collections import defaultdict
from itertools import combinations_with_replacement
from math import gcd

from primary import ALG, add, entries, multiply, source_terms
from boundary import invariant_generators, rank_mod, trace_product


def cycle_basis(candidates):
    chains = rank_mod.SpanQ()
    pivots, cycles = {}, []
    for words in candidates:
        value = trace_product(words)
        if not value or not chains.add(value):
            continue
        image = trace_product(words, True)
        while image and min(image) in pivots:
            pivot = min(image)
            previous, lift = pivots[pivot]
            u, v = previous[pivot], image[pivot]
            divisor = gcd(u, v)
            u, v = u // divisor, v // divisor
            image = {m: u * c for m, c in image.items()}
            value = {m: u * c for m, c in value.items()}
            add(image, previous, -v)
            add(value, lift, -v)
            divisor = gcd(*image.values(), *value.values())
            if divisor > 1:
                image = {m: c // divisor for m, c in image.items()}
                value = {m: c // divisor for m, c in value.items()}
        if image:
            pivots[min(image)] = image, value
        else:
            cycles.append(value)
    assert chains.dim() == len(pivots) + len(cycles)
    return cycles


def weight(words):
    return ALG.wword(sum(words, ()))[:3]


def product_ranks():
    target = (6, 6, 6)
    pairs, triples = invariant_generators(2), invariant_generators(3)
    incoming = rank_mod.SpanQ()
    for words in combinations_with_replacement(pairs, 4):
        if weight(words) == target:
            incoming.add(trace_product(words, True))
    boundary_rank = incoming.dim()
    quadratics = defaultdict(list)
    pair_chains = defaultdict(list)
    for pair in pairs:
        pair_chains[weight((pair,))].append((pair,))
    for w, group in pair_chains.items():
        quadratics[tuple(t - i for t, i in zip(target, w))] = cycle_basis(group)
    assert sum(map(len, quadratics.values())) == 17
    candidates = defaultdict(list)
    for pair in combinations_with_replacement(pairs, 2):
        for triple in triples:
            words = (triple, *pair)
            w = weight(words)
            if w in quadratics:
                candidates[w].append(words)
    count = 0
    for w, group in sorted(candidates.items()):
        for cycle in cycle_basis(group):
            for quadratic in quadratics[w]:
                incoming.add(multiply(quadratic, cycle))
                count += 1
    products = incoming.dim()
    square, base, middle, top = map(entries, source_terms())
    primary = multiply(square, base)
    add(primary, middle)
    add(primary, top)
    assert incoming.add(primary)
    return dict(
        incoming=boundary_rank,
        quadratic_times_closed_seven_candidates=count,
        with_products=products,
        with_primary=incoming.dim(),
    )


if __name__ == "__main__":
    print(product_ranks(), flush=True)
