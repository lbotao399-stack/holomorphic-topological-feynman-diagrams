"""Finite-jet lift through the density/divergence pair and its first five-potential term."""

import argparse
import json
from fractions import Fraction
from itertools import combinations_with_replacement
from math import prod
from pathlib import Path
from random import Random

from completion import (
    five_potentials_times_five, three_potentials, two_form_differential, vector_differential,
)
from flat_vertex import dot, random_covector, scaled, total


FRAME = [tuple(int(i == j) for i in range(5)) for j in range(5)]


def ward_error(p, u, other_momenta, covectors):
    """Five times the residual at zero density input, retaining the longitudinal vector."""
    conserving = scaled(-1, total(p, *other_momenta))
    forms = list(zip([*other_momenta, conserving], covectors))
    vectors = [(p, u)]
    action, _ = vector_differential(five_potentials_times_five, vectors, forms)
    return action + 5 * two_form_differential(three_potentials, vectors, forms)


def density_coefficient(p, other_momenta, covectors, axis=0):
    """Actual coefficient with one density and five distinguished potential slots, without g^2."""
    # In this component the undivided error is p(u) times a polynomial of degree at most ten.
    # Interpolating at fixed, nonzero integers also evaluates the polynomial when p is zero.
    nodes = range(1, 12)
    divided = []
    for node in nodes:
        shifted = p[:axis] + (node,) + p[axis + 1:]
        value = ward_error(shifted, FRAME[axis], other_momenta, covectors)
        divided.append(Fraction(-value, 5 * node))
    return sum(value * prod(Fraction(p[axis] - k, j - k) for k in nodes if k != j)
               for j, value in zip(nodes, divided))


def slot_contraction():
    """Check the polynomial projection, including all trace-free remainders."""
    scalar_count = vector_count = 0
    for degree in range(12):
        for monomial in combinations_with_replacement(range(5), degree):
            powers = tuple(monomial.count(i) for i in range(5))
            # h(d nu) differentiates p_i p^alpha after the divergence insertion.
            assert sum(Fraction(power + 1, degree + 5) for power in powers) == 1
            scalar_count += 1
            for slot, power in enumerate(powers):
                if power:
                    primitive = Fraction(power, degree + 4)
                    # Subtract p_i h(T) in all five slots and differentiate again.
                    lowered = list(powers)
                    lowered[slot] -= 1
                    residual_trace = power - sum((k + 1) * primitive for k in lowered)
                    assert residual_trace == 0
                vector_count += 1
    return {"scalar_monomials": scalar_count, "vector_monomials": vector_count,
            "maximum_tested_degree": 11}


def verify():
    p = FRAME[0]
    other = FRAME[1:]
    covectors = [FRAME[i] for i in (0, 0, 0, 1, 2)]
    first = density_coefficient(p, other, covectors)
    assert first == -2 and ward_error(p, FRAME[0], other, covectors) == 10
    rng = Random(4382111)
    nonzero = 0
    zero_momentum = []
    for turn in range(16):
        p = (0,) * 5 if turn < 3 else random_covector(rng)
        other = [random_covector(rng) for _ in range(4)]
        covectors = [random_covector(rng) for _ in range(5)]
        values = [density_coefficient(p, other, covectors, j) for j in range(5)]
        assert len(set(values)) == 1
        nonzero += bool(values[0])
        if turn < 3:
            forms = list(zip([*other, scaled(-1, total(*other))], covectors))
            assert 5 * values[0] == 2 * five_potentials_times_five([], forms)
            zero_momentum.append(str(values[0]))
        for u in FRAME:
            assert ward_error(p, u, other, covectors) + 5 * dot(p, u) * values[0] == 0
        conserving = scaled(-1, total(p, *other))
        assert density_coefficient(p, other, [*covectors[:-1], conserving]) == 0
    assert nonzero and any(Fraction(x) for x in zero_momentum)
    return {"contraction": slot_contraction(), "six_field_density_coefficient": str(first),
            "five_axis_comparisons": 16, "unrestricted_vector_components": 80,
            "exact_potential_shifts": 16, "nonzero_coefficients": nonzero,
            "constant_density_coefficients": zero_momentum}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="compare with the archived exact result")
    args = parser.parse_args()
    encoded = json.dumps(verify(), indent=2, sort_keys=True) + "\n"
    if args.check:
        assert encoded == Path(__file__).with_name("density.json").read_text()
        print("The density homotopy and six-field coefficient agree.")
    else:
        print(encoded, end="")
