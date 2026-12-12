"""Exact original-sampler and full-dictionary controls for the 378-node rule."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction
import gzip
from hashlib import sha256
from itertools import combinations
import json
from math import comb
from pathlib import Path

import numpy as np

import complete
from mixed_orbit_cubature import MixedOrbitSampler, ORBIT_WEIGHTS, mixed_rule
from htk.dirichlet import simplex_rule
from htk.graph import Graph
from core_sample import CoreSampler
from replay_all import input_hashes

HERE = Path(__file__).resolve().parent


def rational_orbit_controls():
    orbits = sorted({tuple(sorted(point[0])) for point, _ in simplex_rule(2, 4).nodes})
    integrals = {0: Fraction(1, 2), 2: Fraction(1, 8),
                 3: Fraction(1, 120), 4: Fraction(1, 30)}
    records = []
    for degree, maximum in ((0, 4), (2, 3), (3, 3), (4, 2)):
        for support in range(maximum + 1):
            actual = Fraction(0)
            for (orbit, noncentral), weight in ORBIT_WEIGHTS.items():
                point = orbits[orbit]
                second = sum(point[i] * point[j] for i, j in combinations(range(3), 2))
                triangle = (Fraction(1) if degree == 0 else second if degree == 2
                            else point[0] * point[1] * point[2] if degree == 3 else second**2)
                actual += weight * triangle * Fraction(comb(noncentral, support), comb(4, support))
            expected = integrals[degree] * Fraction(5, 9)**support
            if actual != expected:
                raise ArithmeticError("The complete rational orbit moment system failed.")
            records.append({"triangle_degree": degree, "interval_support": support,
                            "integral": str(actual)})
    for triangle_position in range(5):
        dimensions = [1] * 5
        dimensions[triangle_position] = 2
        rule = mixed_rule(tuple(dimensions), 9)
        if len(rule["nodes"]) != 378:
            raise ArithmeticError("The rule changed when its triangle factor was reordered.")
    if mixed_rule((1, 1, 1, 1, 1, 1), 9) is not None or mixed_rule((2, 1, 1, 1, 1), 10) is not None:
        raise ArithmeticError("The optional rule escaped its proved degree/domain scope.")
    # Six-loop chains may have degree five. This original parallel-path graph
    # has exactly the same mixed profile but must retain its established rule.
    edges = ([(0, 1), (1, 2), (2, 7)]
             + [edge for vertex in (3, 4, 5, 6) for edge in ((0, vertex), (vertex, 7))]
             + [(0, 7), (0, 7)])
    reduction = complete.SeriesReduction(Graph(8, edges), [[v + 1, v * v + 1] for v in range(7)])
    original, guarded = complete.VectorSampler(reduction), MixedOrbitSampler(reduction)
    if (reduction.n != 6 or reduction.H != 2 or guarded.node_count != original.node_count
            or guarded.compressed_cubature != original.compressed_cubature):
        raise ArithmeticError("An out-of-scope six-loop graph selected the five-loop rule.")
    return records


def original_sampler_controls():
    primes = (2147483647, 2147483629, 2147483587)
    graphs, comparisons = [], 0
    for family, index, graph, sources in complete.input_cases():
        if family != "twistor":
            continue
        reduction = complete.SeriesReduction(graph, sources)
        sampler = MixedOrbitSampler(reduction, threads=1)
        if sorted(sampler.dimensions) != [1, 1, 1, 1, 2]:
            continue
        original = CoreSampler(reduction, threads=1)
        points = np.asarray([[1 + (axis + shift) % 5 for axis in range(len(reduction.chains))]
                             for shift in range(3)], dtype=np.int64)
        for prime in primes:
            actual, expected = sampler.samples(points, prime), original.samples(points, prime)
            if not np.array_equal(actual, expected):
                raise ArithmeticError(f"The original scalar sampler disagreed on graph {index}.")
            comparisons += len(points)
        graphs.append(index)
    return {"graphs": graphs, "complete_source_comparisons": comparisons,
            "primes": list(primes), "points_per_graph_and_prime": 3}


def full_dictionary_control(index, threads):
    cases = {i: (graph, sources) for family, i, graph, sources in complete.input_cases()
             if family == "twistor"}
    path = HERE / "cases" / f"case_{index:03}.json"
    archived = json.loads(path.read_text())
    reduction = complete.SeriesReduction(*cases[index])
    sampler = MixedOrbitSampler(reduction, threads=1)
    if sampler.node_count != 378:
        raise ValueError("The full control must exercise the new mixed rule.")
    old_sampler = complete.VectorSampler
    try:
        complete.VectorSampler = MixedOrbitSampler
        integers, primes = complete.reconstruct(reduction, archived["height_certificate"],
                                                threads=threads, checkpoint=None)
    finally:
        complete.VectorSampler = old_sampler
    original = list(map(int, gzip.decompress(path.with_suffix(".txt.gz").read_bytes()).splitlines()))
    if integers != original:
        raise ArithmeticError("The complete reconstructed original coefficient dictionary changed.")
    digest = sha256(complete.encode(integers)).hexdigest()
    if digest != archived["integer_sha256"]:
        raise ArithmeticError("The complete coefficient checksum disagreed.")
    return {"index": index, "coefficient_slots": len(integers),
            "nonzero_coefficients": sum(bool(value) for value in integers),
            "integer_sha256": digest, "all_coefficients_equal": True,
            "primes": primes, "cache_used": False}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--full-index", type=int, default=435)
    args = parser.parse_args()
    moments = rational_orbit_controls()
    print("All sixteen rational orbit moments agree.", flush=True)
    samples = original_sampler_controls()
    print(samples["complete_source_comparisons"], "original scalar samples agree.", flush=True)
    full = full_dictionary_control(args.full_index, args.threads)
    result = {"schema": "exact_mixed_orbit_cubature_controls_v1",
              "original_tensor_nodes": 810, "previous_reduced_nodes": 474,
              "new_reduced_nodes": 378, "rational_moments": moments,
              "original_sampler": samples, "full_dictionary": full,
              "input_sha256": input_hashes()}
    target = HERE / "mixed_orbit_controls.json"
    if args.write:
        target.write_text(json.dumps(result, indent=2) + "\n")
    elif result != json.loads(target.read_text()):
        raise ArithmeticError("The complete optional-rule control receipt changed.")
    print(json.dumps({key: value for key, value in result.items()
                      if key not in ("input_sha256", "original_sampler", "rational_moments")}, indent=2))


if __name__ == "__main__":
    main()
