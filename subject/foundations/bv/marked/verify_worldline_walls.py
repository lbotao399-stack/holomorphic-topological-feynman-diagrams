#!/usr/bin/env python3
"""Independent controls for the pure-worldline wall contact formula."""
from fractions import Fraction
from itertools import combinations, permutations, product
from math import asin, erf, exp, pi, sqrt

# Exhaust all four-vertex multigraphs with up to three copies per pair,
# with canonical orientations and each possible single-copy reversal.
pairs = list(combinations(range(4), 2))
checks = 0
for multiplicities in product(range(4), repeat=len(pairs)):
    for marked, (i, j) in enumerate(pairs):
        m = multiplicities[marked]
        if not m:
            continue
        blocks = [(i, j)] + [(k,) for k in range(4) if k not in (i, j)]
        prefactor = Fraction(1, 2 ** sum(multiplicities))
        for block_order in permutations(blocks):
            rank = {x: k for k, block in enumerate(block_order) for x in block}
            # Vary the direction of one edge, including overlap with the wall.
            for reversed_pair in (None, *range(len(pairs))):
                if reversed_pair is not None and not multiplicities[reversed_pair]:
                    continue
                orientation = -1 if reversed_pair is not None else 1
                def chamber(sign):
                    ordering = [x for block in block_order
                                for x in (block[::-1] if len(block) == 2 and sign > 0 else block)]
                    coord = {x: k for k, x in enumerate(ordering)}
                    val = orientation * prefactor
                    for (u, v), n in zip(pairs, multiplicities):
                        val *= (1 if coord[u] > coord[v] else -1) ** n
                    return val
                expected = orientation * prefactor * (1 - (-1) ** m)
                for k, ((u, v), n) in enumerate(zip(pairs, multiplicities)):
                    if k != marked:
                        expected *= (1 if rank[u] > rank[v] else -1) ** n
                assert chamber(1) - chamber(-1) == expected
                checks += 1
print("exact oriented chamber jumps:", checks)

def quadrature(a, b, c, n=32768):
    # Normalized x/(2 sqrt(a epsilon)) is the integration variable.
    # Integrate the even integrand over [0, 10] by composite Simpson.
    h = 10.0 / n
    def f(u):
        return exp(-u * u) * erf(sqrt(a / b) * u) * erf(sqrt(a / c) * u)
    return h * (f(0.0) + f(10.0)
                + sum((4 if k % 2 else 2) * f(k * h) for k in range(1, n))) / (6 * sqrt(pi))

tests = [(1, 1, 1), (3, 1, 1), (1, 2, 5), (1, 3, 17), (27, 4, 1), (61, 9, 2)]
nr = 0
max_error = 0.
for triplet in tests:
    total = 0.
    for k in range(3):
        a, b, c = triplet[k:] + triplet[:k]
        target = asin(a / sqrt((a + b) * (a + c))) / (2 * pi)
        actual = quadrature(a, b, c)
        max_error = max(max_error, abs(actual - target))
        assert abs(actual - target) < 1e-12
        total += actual
        nr += 1
    assert abs(total - .25) < 1e-12
assert abs(quadrature(3, 1, 1) - quadrature(1, 1, 1)) > .04
print("independent Gaussian quadratures:", nr, "max abs error:", f"{max_error:.3g}")
print("marked triple mass, equal and (3,1,1) first mark:",
      f"{quadrature(1,1,1):.15f}", f"{quadrature(3,1,1):.15f}")
