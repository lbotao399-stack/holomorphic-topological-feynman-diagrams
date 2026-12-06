"""Compute the relative BV sign from the exterior components of the original cubic vertices."""

from collections import Counter
from functools import cache
from itertools import combinations, product

GRAPHS = {
    "tree": ([(0, 1)], [0, 0, 1, 1]),
    "133": ([(0, 5), (0, 1), (1, 2), (2, 5), (0, 3), (3, 4), (4, 5)], [1, 2, 3, 4]),
    "223": ([(0, 1), (1, 5), (0, 2), (2, 5), (0, 3), (3, 4), (4, 5)], [1, 2, 3, 4]),
}
BITS = tuple(tuple(i for i in range(3) if bit & (1 << i)) for bit in range(8))


def inversions(word):
    seen = parity = 0
    for x in word:
        parity ^= (seen >> (x + 1)).bit_count() & 1
        seen |= 1 << x
    return parity


def field_product(masks):
    """Sign of moving each coefficient of A=c_S dx_S to the front."""
    odd_forms = crossing = 0
    for mask in masks:
        degree = mask.bit_count() % 2
        crossing ^= odd_forms * (1 - degree)
        odd_forms ^= degree
    return crossing


def local_orders(edges, external):
    return [
        [2 * len(edges) + i for i, v in enumerate(external) if v == vertex]
        + [
            2 * e + side
            for e, edge in enumerate(edges)
            for side, v in enumerate(edge)
            if vertex == v
        ]
        for vertex in range(1 + max(max(edge) for edge in edges))
    ]


def component_ratio(edges, external, words, masks, spatial):
    """Compare left component derivatives with the superfield Wick word times its spatial top form."""
    count = len(edges)
    original = [h for word in words for h in word]
    # The four external entries follow all edge ends in the target superfield word.
    superfield_sign = inversions(original)
    source_sign = 0
    odd_slots = []
    for word in words:
        local = [masks[h] for h in word]
        source_sign ^= field_product(local)
        source_sign ^= inversions([i for mask in local for i in BITS[mask]])
        odd_slots.extend(h for h in word if len(BITS[masks[h]]) % 2 == 0)
    source_sign ^= inversions(odd_slots)
    # Component Wick entries are the coefficients of A_tail A_head:
    # moving the head coefficient across the tail form produces this Koszul sign.
    for e in range(count):
        left, right = masks[2 * e : 2 * e + 2]
        source_sign ^= (left.bit_count() % 2) * (1 - right.bit_count() % 2)
        source_sign ^= inversions([*BITS[left], *BITS[right]])
        source_sign ^= right.bit_count() % 2
    exterior = [masks[2 * count + i] for i in range(4)]
    target_sign = superfield_sign ^ field_product(exterior)
    sequence = []
    for e, types in enumerate(spatial):
        for i in types:
            side = int(bool(masks[2 * e + 1] & (1 << i)))
            target_sign ^= side
            sequence.append(3 * edges[e][side] + i)
    sequence.extend(
        3 * v + i for v, mask in zip(external, exterior) for i in BITS[mask]
    )
    target_sign ^= inversions(sequence)
    return (-1) ** (source_sign ^ target_sign)


def endpoint_terms(edges, present, external_vertex):
    """All assignments of a coordinate differential to edge ends that saturate the vertices."""
    nvertices = 1 + max(max(edge) for edge in edges)
    output = []
    for sides in product((0, 1), repeat=len(present)):
        endpoints = [edges[e][side] for e, side in zip(present, sides)]
        if len(set([external_vertex, *endpoints])) == nvertices:
            output.append(tuple(2 * e + side for e, side in zip(present, sides)))
    return output


def choices(edges, marked):
    available = [e for e in range(len(edges)) if e != marked]
    n = len(available) // 3
    for t in combinations(available, n):
        rest = [e for e in available if e not in t]
        for h in combinations(rest, n):
            omit = (t, h, tuple(e for e in rest if e not in h))
            yield tuple(
                tuple(i for i in range(3) if e not in omit[i])
                for e in range(len(edges))
            )


def audit(name):
    edges, external = GRAPHS[name]
    count, words = len(edges), local_orders(edges, external)

    @cache
    def ends(present, vertex):
        return endpoint_terms(edges, present, vertex)

    by_mark = []
    for marked in range(count):
        ratios = Counter()
        for spatial in choices(edges, marked):
            present = [
                tuple(e for e, types in enumerate(spatial) if i in types)
                for i in range(3)
            ]
            for external_slots in product(range(4), repeat=3):
                three = [
                    ends(selected, external[slot])
                    for selected, slot in zip(present, external_slots)
                ]
                for assigned in product(*three):
                    masks = [0] * (2 * count + 4)
                    for i, (slots, ext) in enumerate(zip(assigned, external_slots)):
                        for h in (*slots, 2 * count + ext):
                            masks[h] |= 1 << i
                    ratio = component_ratio(edges, external, words, masks, spatial)
                    ratios[ratio] += 1
        if set(ratios) != {-1}:
            raise ArithmeticError(
                f"{name}, marked edge {marked}: component signs {ratios}"
            )
        by_mark.append(
            {
                "mark": marked,
                "terms": sum(ratios.values()),
                "component_ratio": next(iter(ratios)),
            }
        )
    return by_mark


if __name__ == "__main__":
    for label in GRAPHS:
        print(label, audit(label), flush=True)
