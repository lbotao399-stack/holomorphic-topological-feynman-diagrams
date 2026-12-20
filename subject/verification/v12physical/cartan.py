"""D8 charge assignment and direct diagonal first-jet algebra, independent of the paper code."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial, prod


def phase():
    # Coefficients after removing pi^(-4) from the quadratic RR phase.
    phase_terms = [
        Q(-((-1) ** q), 2**5 * factorial(q) * factorial(5 - q)) for q in range(3)
    ]
    transgression = 5 * Q(1, 5)
    assert phase_terms[0] == Q(-1, 3840)
    assert [x / phase_terms[0] for x in phase_terms] == [1, -5, 10]
    heat = Q(4**8, 16**2 * 4**9)
    assert (phase_terms[0] * transgression * factorial(5)) ** 2 == heat == Q(1, 1024)
    # Differentiate tr X^q tr X^(5-q) by either trace, in the defining metric.
    quartic = Counter()
    for q, coefficient in enumerate(phase_terms):
        quartic[q] += (5 - q) * coefficient / (5 * phase_terms[0])
        if q:
            quartic[5 - q] += q * coefficient / (5 * phase_terms[0])
    polarized = [quartic[q] / comb(4, q) for q in range(5)]
    assert polarized == [1, -1, 1, 1, -1]
    print("D8 phase", *phase_terms, "tree and integrated heat scalar", heat)
    return polarized


def junctions(rank):
    def tensor(x, y, z):
        i, j = x
        k, l = y
        p, q = z
        return int(j == k and l == p and q == i) - int(l == i and j == p and q == k)

    units = list(product(range(rank), repeat=2))
    count = Counter()
    zero_root = 0
    for triple in product(units, repeat=3):
        weight = tensor(*triple) * tensor(*(unit[::-1] for unit in triple))
        if not weight:
            continue
        assert weight == -1
        if any(i == j for i, j in triple):
            charges = [
                tuple(int(k == i) - int(k == j) for k in range(rank)) for i, j in triple
            ]
            assert all(
                x[k] * y[l] == x[l] * y[k]
                for x, y in product(charges, repeat=2)
                for k, l in product(range(rank), repeat=2)
            )
            zero_root += 1
            continue
        labels = tuple(sorted(i for i, j in triple))
        assert len(set(labels)) == 3
        count[labels] += 1
    assert len(count) == comb(rank, 3) and all(n == 12 for n in count.values())
    return sum(count.values()), zero_root


def angles():
    # The affine 2 by 2 minor is recovered by evaluating the three simplex corners.
    basis = [(1, 0), (0, 1), (0, 0)]
    charge = [(1, 0), (0, 1), (-1, -1)]
    minors = {}
    for k, l in product(range(3), repeat=2):
        dets = [
            (x - basis[k][0]) * (y - basis[l][1])
            - (x - basis[l][0]) * (y - basis[k][1])
            for x, y in basis
        ]
        colour = charge[k][0] * charge[l][1] - charge[k][1] * charge[l][0]
        if k == l:
            assert not any(dets) and colour == 0
        else:
            (m,) = set(range(3)) - {k, l}
            assert dets[m] * colour == 1 and sum(map(abs, dets)) == 1
            minors[k, l] = (m, dets[m] * colour)

    def odd_product(n):
        return prod(2 * j + 1 for j in range(n))

    by_shape = Counter()
    nonzero = 0
    for trails in product(range(3), repeat=8):
        pairs = list(zip(trails[:4], trails[4:]))
        if any(pair not in minors for pair in pairs):
            continue
        nonzero += 1
        missing = Counter(minors[pair][0] for pair in pairs)
        shape = tuple(sorted(trails.count(k) + 1 for k in range(3)))
        moment = Q(prod(odd_product(missing[i]) for i in range(3)), odd_product(5))
        # Two placements of each pair, a reversal, and all orders of the paths.
        by_shape[shape] += (
            moment * prod(minors[pair][1] for pair in pairs) / (2**4 * 12)
        )
    weights = [by_shape[key] for key in sorted(by_shape)]
    assert nonzero == 6**4
    assert weights == [Q(1, 36), Q(2, 63), Q(1, 70), Q(1, 105)]
    assert sum(weights) == Q(1, 12)
    print("D8 assignments", 3**8, "nonzero", nonzero, "shape moments", *weights)


def signs(left, right):
    return (-1) ** sum(
        (left >> (v + 1)).bit_count()
        for v in range(right.bit_length())
        if right >> v & 1
    )


def wedge(left, right):
    result = Counter()
    for mask, x in left.items():
        for other, y in right.items():
            if not mask & other:
                result[mask | other] += x * y * signs(mask, other)
    return {m: z for m, z in result.items() if z}


def add(*terms):
    result = Counter()
    for term in terms:
        result.update(term)
    return {m: z for m, z in result.items() if z}


def quartic(i, j, coefficients):
    result = Counter()
    for source in product(range(2), repeat=4):
        mask = sum(1 << (4 * (i, j)[e] + d) for d, e in enumerate(source))
        sign = (-1) ** sum(
            (i, j)[source[d]] > (i, j)[source[f]]
            for d in range(4)
            for f in range(d + 1, 4)
        )
        result[mask] += sign * coefficients[sum(source)]
    return {m: z for m, z in result.items() if z}


def residual(labels, weights, flip=False):
    i, j, k = labels
    difference = [(-1) ** r for r in range(5)]
    loop = wedge(quartic(i, j, difference), quartic(j, k, difference))
    tree = add(
        *[
            wedge(quartic(x, y, weights), quartic(x, z, weights))
            for x, y, z in [(i, j, k), (j, k, i), (k, i, j)]
        ]
    )
    if flip:
        loop = {m: -z for m, z in loop.items()}
    return loop, add(loop, tree)


def main():
    weights = phase()
    totals = [junctions(rank) for rank in range(1, 6)]
    print("D8 nonzero-root and zero-root junction triples, ranks 1..5", totals)
    angles()
    for labels in product(range(3), repeat=3):
        loop, remainder = residual(labels, weights)
        assert not remainder
        assert len(loop) == (81 if len(set(labels)) == 3 else 0)
    _, bad_sign = residual((0, 1, 2), weights, flip=True)
    _, bad_gradient = residual((0, 1, 2), weights[:4] + [0])
    assert len(bad_sign) == 81 and bad_gradient
    print("D8 ordered label triples 27, distinct-label components 81, residual 0")
    print(
        "Wrong loop sign leaves",
        len(bad_sign),
        "dropping the identity term leaves",
        len(bad_gradient),
    )


if __name__ == "__main__":
    main()
