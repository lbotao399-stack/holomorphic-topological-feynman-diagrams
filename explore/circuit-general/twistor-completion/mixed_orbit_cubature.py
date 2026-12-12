"""Exact 378-node rule for one triangle and four interval factors.

The rule integrates every polynomial of total degree at most nine with
triangle degree at most four and each interval degree at most four.  Its
nodes are a subset of the original Grundmann--Moeller/Gauss product nodes.
All weights are rational.  See mixed_orbit_cubature.md for the proof.
"""
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import comb

from fast_sample import VectorSampler
from htk.dirichlet import simplex_rule


# Total weights of triangle permutation orbit a and interval support orbit j.
# The four triangle orbits are sorted lexicographically by barycentric tuple.
ORBIT_WEIGHTS = {
    (0, 0): Fraction(-2401, 12960),
    (0, 1): Fraction(2401, 3888),
    (0, 4): Fraction(12005, 62208),
    (1, 0): Fraction(-2401, 12960),
    (1, 1): Fraction(2401, 3888),
    (1, 4): Fraction(12005, 62208),
    (2, 0): Fraction(4375, 7776),
    (2, 1): Fraction(-19375, 11664),
    (2, 2): Fraction(625, 972),
    (2, 4): Fraction(-66875, 186624),
    (3, 0): Fraction(-181183, 1049760),
    (3, 1): Fraction(54961, 104976),
    (3, 2): Fraction(-4025, 8748),
    (3, 3): Fraction(1000, 6561),
    (3, 4): Fraction(33605, 1679616),
}


@lru_cache(maxsize=None)
def mixed_rule(dimensions, total_degree):
    """Return exact original tensor indices and weights, or None out of scope."""
    dimensions = tuple(dimensions)
    if sorted(dimensions) != [1, 1, 1, 1, 2] or total_degree > 9:
        return None
    full = simplex_rule(2, 4).nodes
    orbits = defaultdict(list)
    for index, (point, _) in enumerate(full):
        orbits[tuple(sorted(point[0]))].append(index)
    ordered = sorted(orbits.items())
    if [len(indices) for _, indices in ordered] != [3, 3, 3, 1]:
        raise ArithmeticError("The original triangle rule changed its permutation orbits.")
    orbit_of = {index: orbit for orbit, (_, indices) in enumerate(ordered)
                for index in indices}
    triangle = dimensions.index(2)
    counts = [10 if dimension == 2 else 3 for dimension in dimensions]
    nodes = []
    for index, point in enumerate(product(*(range(count) for count in counts))):
        orbit = orbit_of[point[triangle]]
        support = sum(value != 1 for axis, value in enumerate(point) if axis != triangle)
        weight = ORBIT_WEIGHTS.get((orbit, support), Fraction(0))
        if weight:
            multiplicity = len(ordered[orbit][1]) * comb(4, support) * 2**support
            nodes.append((index, weight / multiplicity))
    if len(nodes) != 378 or sum(weight for _, weight in nodes) != Fraction(1, 2):
        raise ArithmeticError("The exact mixed-orbit rule has wrong support or volume.")
    return {"method": "triangle and interval exact orbit moments",
            "tensor_nodes": 810, "nodes": tuple(nodes)}


class MixedOrbitSampler(VectorSampler):
    """Original vector sampler with the separately proved optional exact rule."""

    def __init__(self, reduction, **kwargs):
        super().__init__(reduction, **kwargs)
        if (reduction.n == 5 and reduction.H == 3
                and self.gauss_order == 3 and not self.fraction_moments):
            rule = mixed_rule(self.dimensions, len(reduction.chains) - 1)
            if rule is not None:
                if rule["tensor_nodes"] != self.tensor_node_count:
                    raise ArithmeticError("The mixed rule changed the original tensor geometry.")
                self.compressed_cubature = rule
                self.node_count = len(rule["nodes"])
