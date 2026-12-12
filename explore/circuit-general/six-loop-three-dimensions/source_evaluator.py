"""Evaluate the complete supported-source 19-edge six-loop C^3 polynomial.

All 14 balanced three-component sources must be supplied. Vertices 7--12
are the inserted vertices and have zero first and second components. Their
third components are arbitrary rational numbers. All three components at
the eight old vertices are arbitrary, subject to balance. The cotree
determinant proves independence of the old third components and gives the
product of the six new charges. No scalar coefficient is discarded.
"""

from argparse import ArgumentParser
from fractions import Fraction
from math import lcm, prod
from pathlib import Path
import json

import numpy as np

from source_weights import ALLOCATION, CHANNELS, load_weights
from weights import SeriesReduction, graph_for
from core_numerator import primes_for
from core_sample import CoreSampler
from reciprocal import integer_certificate, reciprocal_plan


def validate_sources(rows):
    if (len(rows) != 14 or any(len(row) != 3 for row in rows)
            or any(isinstance(value, (float, bool)) for row in rows for value in row)):
        raise ValueError("Supply all 14 original source triples as exact rational numbers.")
    rows = [[Fraction(value) for value in row] for row in rows]
    if any(sum(column) for column in zip(*rows)):
        raise ValueError("All three original source sums must vanish.")
    if any(row[0] or row[1] for row in rows[7:13]):
        raise ValueError("The six inserted sources must lie in the added holomorphic direction.")
    parent = [row[:2] for row in rows[:7]] + [rows[13][:2]]
    return rows, parent, prod(row[2] for row in rows[7:13])


def evaluate(rows, threads=2, verbose=False):
    rows, parent, charge_factor = validate_sources(rows)
    reduction = SeriesReduction(graph_for(ALLOCATION), parent)
    if not charge_factor or reduction.zero:
        return {"channels": {ch: "0" for ch in CHANNELS},
                "proof": "vanishing exact cotree exterior determinant",
                "inserted_charge_product": str(charge_factor)}
    proof = integer_certificate(reduction)
    plan = reciprocal_plan(reduction)
    columns, metadata = load_weights(plan)
    scales = [int(metadata["channels"][ch]["period_denominator"])
              * proof["denominator"] for ch in CHANNELS]
    divisors = [int(metadata["channels"][ch]["denominator"]) for ch in CHANNELS]
    bounds = [int(metadata["channels"][ch]["sum_abs_integer_moments"])
              * proof["coefficient_bound"] for ch in CHANNELS]
    excluded = lcm(*scales, *divisors,
                   *(v.denominator for row in reduction.full_sources for v in row),
                   reduction.determinant_factor.denominator,
                   *(v.denominator for row in reduction.elimination_rows for v in row))
    sampler = CoreSampler(reduction, threads=threads)
    points = plan.sample_points()
    integers, modulus, primes = [0, 0, 0], 1, []
    for prime in primes_for(reduction):
        if prime <= plan.grid_laplacian_bound or excluded % prime == 0:
            continue
        samples = sampler.samples(points, prime)
        for j, column in enumerate(columns):
            coefficients = (column % prime).astype(np.int64)
            residue = int(((coefficients * samples) % prime).sum()) % prime
            residue = residue * scales[j] * pow(divisors[j], -1, prime) % prime
            integers[j] += modulus * ((residue - integers[j])
                                     * pow(modulus, -1, prime) % prime)
        primes.append(prime)
        modulus *= prime
        if verbose:
            print(f"Complete child source polynomial: {modulus.bit_length()} residue bits", flush=True)
        if modulus > 2 * max(bounds):
            break
    if modulus <= 2 * max(bounds):
        raise ArithmeticError("The full integration lacks its certified reconstruction bound.")
    signed = [v if 2 * v <= modulus else v - modulus for v in integers]
    if any(abs(v) > bound for v, bound in zip(signed, bounds)):
        raise ArithmeticError("The reconstructed integral exceeds its exact coefficient bound.")
    return {
        "channels": {ch: str(charge_factor * Fraction(v, scale))
                     for ch, v, scale in zip(CHANNELS, signed, scales)},
        "inserted_charge_product": str(charge_factor),
        "integer_scales_before_charge_product": list(map(str, scales)),
        "absolute_integer_bounds_before_charge_product": list(map(str, bounds)),
        "primes": primes,
        "modulus": str(modulus),
        "full_balanced_child_sources": [[str(v) for v in row] for row in rows],
    }


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("sources", type=Path,
                        help="JSON array of all 14 balanced three-component child sources.")
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = evaluate(json.loads(args.sources.read_text()), args.threads, verbose=True)
    payload = json.dumps(result, indent=2) + "\n"
    if args.output:
        args.output.write_text(payload)
    print(payload)
