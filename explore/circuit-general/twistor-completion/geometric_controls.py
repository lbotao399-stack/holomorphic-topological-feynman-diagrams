"""Exact controls for complete proved-support geometric interpolation."""
from argparse import ArgumentParser
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

import complete
from core_sample import SingularSampleError
from geometric_interpolation import (GeometricPlan, RemainderTree, dependency_hashes,
                                     interpolation_kernel, reconstruct)
from mixed_orbit_cubature import MixedOrbitSampler
from replay_all import input_hashes

HERE = Path(__file__).resolve().parent


def residue_controls():
    count = 0
    for prime in (101, 1009, 2147483647):
        for size in (1, 2, 3, 7, 31, 32, 33, 71):
            roots = list(range(1, size + 1))
            values = [(index * index - 17 * index + 5) % prime for index in range(size)]
            samples = [sum(value * pow(root, moment, prime) for root, value in zip(roots, values)) % prime
                       for moment in range(size)]
            tree = RemainderTree(roots, prime)
            numerator = tree.product.reverse(degree=size).mul_low(tree.context(samples), size).reverse(degree=size - 1)
            actual = [int(top / bottom) for top, bottom in
                      zip(tree.evaluate(numerator), tree.evaluate(tree.product.derivative()))]
            if actual != values:
                raise ArithmeticError("The exact residue interpolation disagrees with direct power sums.")
            # Each tree remainder evaluation is also compared with a direct
            # polynomial substitution independent of the remainder tree.
            polynomial = tree.context([7, -3, 0, 13, 2])
            if tree.evaluate(polynomial) != [polynomial(root) for root in roots]:
                raise ArithmeticError("The cached remainder tree changes a polynomial value.")
            count += size
    try:
        RemainderTree([1, 1], 101)
    except ArithmeticError:
        pass
    else:
        raise ArithmeticError("Repeated interpolation nodes were accepted.")
    for codes in ((0, 100), (0, 0), (-1, 1)):
        try:
            interpolation_kernel(101, codes, 3, 5)
        except (ValueError, ArithmeticError):
            pass
        else:
            raise ArithmeticError("Invalid exponent codes were accepted.")
    return {"prime_fields": 3, "node_counts": [1, 2, 3, 7, 31, 32, 33, 71],
            "direct_power_sum_coefficients": count,
            "direct_polynomial_evaluations": count,
            "duplicate_and_order_boundary_rejections": 4}


def canonical_controls():
    rows, _ = complete.census()
    records, common = [], None
    for family, index, graph, sources in complete.input_cases():
        if family != "twistor" or rows[index]["core"] != "W5":
            continue
        plan = GeometricPlan(complete.SeriesReduction(graph, sources))
        if common is None:
            common = plan.codes
        if plan.codes != common:
            raise ArithmeticError("A canonical original W5 support has changed.")
        if (len(plan.codes) != 168530 or plan.plan.lower_set.M != 387632
                or len(plan.indices) != len(set(map(int, plan.indices)))):
            raise ArithmeticError("An original W5 exponent was lost or duplicated.")
        records.append(index)
    if len(records) != 120:
        raise ArithmeticError("The original W5 family no longer has 120 graphs.")
    return {"original_graphs": records, "allowed_coefficients_per_graph": len(common),
            "original_archive_slots_per_graph": 387632,
            "code_sha256": sha256(np.asarray(common, dtype=np.int64).tobytes()).hexdigest(),
            "canonical_support_identical": True}


def fallback_control(reduction):
    geometric = GeometricPlan(reduction)
    exponent = geometric.exponents[geometric.indices[271]]

    class InjectedPoleSampler:
        def __init__(self):
            self.calls = 0

        def samples(self, points, prime):
            self.calls += 1
            if self.calls == 1:
                raise SingularSampleError([0])
            result = np.ones(len(points), dtype=np.int64)
            for axis, power in enumerate(exponent):
                for _ in range(int(power)):
                    result = result * points[:, axis] % prime
            return result * 123 % prime

    sampler = InjectedPoleSampler()
    coefficients, method = geometric.coefficients(sampler, 2147483647)
    if (sampler.calls != 2 or method != "complete positive-grid fallback"
            or np.count_nonzero(coefficients) != 1 or coefficients[geometric.indices[271]] != 123):
        raise ArithmeticError("A rejected circuit pole did not trigger complete exact interpolation.")
    return {"injected_pole_rows": [0], "complete_positive_grid_slots": len(coefficients),
            "expected_nonzero_coefficient": 123, "full_array_equal": True,
            "scope": "Explicit error-injection control, not a claimed physical pole."}


def full_control(index, threads):
    cases = {i: (graph, sources) for family, i, graph, sources in complete.input_cases()
             if family == "twistor"}
    path = HERE / "cases" / f"case_{index:03}.json"
    archived = json.loads(path.read_text())
    reduction = complete.SeriesReduction(*cases[index])
    interpolation_kernel.cache_clear()
    original_sampler = complete.VectorSampler
    try:
        complete.VectorSampler = MixedOrbitSampler
        integers, primes = reconstruct(reduction, archived["height_certificate"],
                                       threads=threads, checkpoint=None)
    finally:
        complete.VectorSampler = original_sampler
    expected = list(map(int, gzip.decompress(path.with_suffix(".txt.gz").read_bytes()).splitlines()))
    digest = sha256(complete.encode(integers)).hexdigest()
    if integers != expected or digest != archived["integer_sha256"]:
        raise ArithmeticError("Complete geometric reconstruction differs from the original archive.")
    fallback = fallback_control(reduction)
    return {"index": index, "all_coefficient_slots_equal": True,
            "original_archive_slots": len(integers), "nonzero_coefficients": sum(bool(x) for x in integers),
            "integer_sha256": digest, "primes": primes, "checkpoint_cache_used": False,
            "fallback_control": fallback}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args()
    algebra = residue_controls()
    print("Direct finite-field power-sum and remainder controls agree.", flush=True)
    canonical = canonical_controls()
    print("All 120 original W5 graphs have the identical complete canonical support.", flush=True)
    full = full_control(435, args.threads)
    result = {"schema": "complete_proved_support_interpolation_controls_v1",
              "algebra": algebra, "canonical_support": canonical,
              "full_original_polynomial": full, "input_sha256": dependency_hashes()}
    path = HERE / "geometric_controls.json"
    if args.write:
        path.write_text(json.dumps(result, indent=2) + "\n")
    elif result != json.loads(path.read_text()):
        raise ArithmeticError("The complete proved-support interpolation receipt changed.")
    print(json.dumps({key: value for key, value in result.items()
                      if key not in ("input_sha256", "canonical_support")}, indent=2))
