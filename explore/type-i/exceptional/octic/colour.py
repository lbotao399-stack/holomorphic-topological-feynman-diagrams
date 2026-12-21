"""Exact combinatorics and normalization of the E8 octic colour test."""

from collections import Counter
from itertools import combinations, permutations, product
from math import factorial, prod


def sign(perm):
    return (-1) ** sum(i > j for i, j in combinations(perm, 2))


def arm_sign(slot):
    # Slot 0,1,2 means the direct entry lies on U,V,W respectively.
    # The two adjoint arms contribute V-U and W-V.
    images = Counter()
    for (i, si), (j, sj) in product(((1, 1), (0, -1)), ((2, 1), (1, -1))):
        assignment = slot, i, j
        if len(set(assignment)) == 3:
            images[assignment] += si * sj * sign(assignment)
    assert list(images.values()) == [1]
    return sum(images.values())


def orders():
    # Use five labelled direct arguments 0..4 and three distinct spokes 5,6,7.
    # Read the adjoint matrices in their order of action.
    counts = Counter()
    for word in permutations(range(8)):
        cut = word.index(7)
        v = word[cut + 1 :] + word[:cut]
        # Transposing eight skew matrices has sign +1.
        if v.index(5) > v.index(6):
            v = v[::-1]
        edges = tuple(
            int(v.index(k) > v.index(5)) + int(v.index(k) > v.index(6))
            for k in range(5)
        )
        assert prod(arm_sign(j) for j in edges) == 1
        counts[tuple(edges.count(j) for j in range(3))] += 1
    assert len(counts) == 21 and set(counts.values()) == {8 * 2 * factorial(5)}
    print(
        "octics",
        sum(counts.values()),
        "compositions",
        len(counts),
        "per composition",
        8 * 2 * factorial(5),
    )


def projector():
    # A monomial t^a and its matching differential give the factor prod a!.
    terms = Counter()
    for ps in product(permutations(range(3)), repeat=5):
        powers = tuple(
            sum(p[i] == j for p in ps) for i, j in product(range(3), repeat=2)
        )
        terms[powers] += prod(sign(p) for p in ps)
    scalar = sum(y * y * prod(factorial(x) for x in v) for v, y in terms.items())
    assert scalar == factorial(5) * factorial(6) * factorial(7) // 2
    assert scalar == 126 * factorial(5) ** 3
    print(
        "alternating assignments",
        6**5,
        "det differential",
        scalar,
        "factor over fixed columns",
        scalar // factorial(5) ** 3,
    )


def chains():
    # The two distinguished perturbations occupy distinct positions.
    counts = Counter()
    for (i, j), (k, l) in permutations(product(range(3), range(5)), 2):
        if i == k:
            counts[(2 if j < l else -2, 0, 0)] += 1
        elif (k - i) % 3 == 1:
            counts[1, -1, 0] += 1
        else:
            counts[1, 0, -1] += 1
    assert counts == {(1, -1, 0): 75, (1, 0, -1): 75, (2, 0, 0): 30, (-2, 0, 0): 30}
    assert sum(counts.values()) == 15 * 14
    print(
        "perturbation placements",
        sum(counts.values()),
        "by type",
        sorted(counts.items()),
    )
    # Absolute bound on either integer component, before dividing by 2^15.
    assert 241**3 * 210 * 16 * 2**23 < 2**59


def edge_signs():
    # Oriented edge representation C1, permutation module C0, trivial H0.
    # The signs at vertices are induced by the ordered lists of neighbours.
    edges = list(combinations(range(4), 2))
    for p in permutations(range(4)):
        edge_order = [edges.index(tuple(sorted((p[i], p[j])))) for i, j in edges]
        flips = prod(-1 if p[i] > p[j] else 1 for i, j in edges)
        vertex_sign = prod(
            sign(tuple(p[j] for j in range(4) if j != i)) for i in range(4)
        )
        det_h1 = flips * sign(edge_order) * sign(p)
        assert vertex_sign == det_h1 == sign(edge_order) == 1
    print("tetrahedron automorphisms", factorial(4), "combined signs all +1")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    orders()
    projector()
    chains()
    edge_signs()
