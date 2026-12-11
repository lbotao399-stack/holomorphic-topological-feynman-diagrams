"""Complete original complex-two-dimensional five-loop scalar contractions.

Every input is selected from the historical original-source census.  A
polynomial, a master vector, or a timeout is never labelled a kernel value.
The full original numerator is retained throughout the scalar contraction.
"""

from argparse import ArgumentParser
from hashlib import sha256
from math import prod
from pathlib import Path
import gzip
import importlib.util
import json
import time

import numpy as np

import original
from four_loop import FourLoopCut, read_vectors
from core_numerator import CorePolynomial, _evaluate, _prime
from core_sample import CoreSampler


HERE = Path(__file__).resolve().parent
UNRESOLVED = (49, 51, 53, 54, 57, 58, 61, 65, 66, 67, 68)


def reduction(index):
    if index not in UNRESOLVED:
        raise ValueError("Expected an original unresolved historical index.")
    graph, sources = next((graph, sources)
                          for family, candidate, graph, sources in original.input_cases()
                          if family == "D2" and candidate == index)
    return original.SeriesReduction(graph, sources)


def reconstruct(index, checkpoint=None, threads=2):
    specification = importlib.util.spec_from_file_location(
        "complete_case_reconstruction", HERE.parent / "twistor-linear-height/integrate.py")
    module = importlib.util.module_from_spec(specification)
    specification.loader.exec_module(module)
    current = reduction(index)
    certificate = original.coefficient_certificate(current)
    integers, primes = module.reconstruct(current, certificate, threads=threads,
                                         checkpoint=checkpoint)
    plan = original.reciprocal_plan(current)
    powers = plan.period_powers(plan.exponents())
    return {"index": index, "original_edges": list(map(list, current.G.edges)),
            "sources": [[str(value) for value in row] for row in current.full_sources],
            "core_edges": list(map(list, plan.core_edges)), "q": current.n + current.H,
            "denominator": certificate["denominator"], "certificate": certificate,
            "primes": primes, "modulus": str(prod(primes)),
            "terms": [[list(map(int, alpha)), str(value)]
                      for alpha, value in zip(powers, integers) if value]}


def check(record):
    current = reduction(record["index"])
    certificate = original.coefficient_certificate(current)
    plan = original.reciprocal_plan(current)
    primes = record["primes"]
    if (record["q"] != current.n + current.H
            or record["original_edges"] != list(map(list, current.G.edges))
            or record["sources"] != [[str(value) for value in row] for row in current.full_sources]
            or record["core_edges"] != list(map(list, plan.core_edges))
            or record["certificate"] != certificate
            or record["denominator"] != certificate["denominator"]
            or len(primes) != len(set(primes))
            or any(not _prime(prime) or record["denominator"] % prime == 0 for prime in primes)
            or int(record["modulus"]) != prod(primes)
            or int(record["modulus"]) <= 2 * int(certificate["coefficient_bound"])):
        raise ArithmeticError("Original data or strict coefficient certificate changed.")
    powers = np.asarray([alpha for alpha, value in record["terms"]], dtype=np.int64)
    integers = [int(value) for alpha, value in record["terms"]]
    if (len({tuple(alpha) for alpha in powers}) != len(powers)
            or any(not value for value in integers)
            or max(map(abs, integers), default=0) > int(certificate["coefficient_bound"])):
        raise ArithmeticError("Invalid or duplicate reconstructed coefficient.")
    exponents = plan.exponents()
    supported = {tuple(map(int, alpha)) for alpha, present in
                 zip(plan.period_powers(exponents), plan.support_mask(exponents)) if present}
    if not all(tuple(map(int, alpha)) in supported for alpha in powers):
        raise ArithmeticError("A reconstructed coefficient violates the original support.")
    polynomial = CorePolynomial(tuple(map(tuple, record["core_edges"])), record["q"],
                                powers, integers, record["denominator"],
                                {"chain_lengths": [chain.length for chain in current.chains]})
    sampler = CoreSampler(current, threads=1)
    point = np.asarray([2 + i % 5 for i in range(len(current.chains))], dtype=np.int64)
    power_to_exponent = {tuple(map(int, alpha)): tuple(map(int, exponent))
                         for alpha, exponent in zip(plan.period_powers(exponents), exponents)}
    selected_exponents = np.asarray([power_to_exponent[tuple(map(int, alpha))]
                                    for alpha in powers], dtype=np.int64)
    modular_controls = []
    for prime in primes:
        inverse = pow(record["denominator"], -1, prime)
        values = np.asarray([value * inverse % prime for value in integers], dtype=np.int64)
        sample = int(sampler.samples(point[None, :], prime)[0])
        if _evaluate(selected_exponents, values, point, prime) != sample:
            raise ArithmeticError("A complete polynomial fails an original-sampler control.")
        modular_controls.append([prime, sample])
    return {"index": record["index"], "coefficient_slots": plan.lower_set.M,
            "nonzero_coefficients": len(integers), "modular_controls": modular_controls,
            "independent_exact_fibres": original.replay_fibres(current, polynomial),
            "density_controls": original.check_density(current, [range(1, current.G.ne + 1),
                                      [2 + i % 7 for i in range(current.G.ne)]])}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--index", type=int, required=True, choices=UNRESOLVED)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--reconstruct", action="store_true")
    parser.add_argument("--checkpoint", type=Path)
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--integrate", action="store_true")
    parser.add_argument("--form", type=Path)
    parser.add_argument("--forcer", type=Path)
    parser.add_argument("--workdir", type=Path)
    parser.add_argument("--cut", type=int, default=0)
    parser.add_argument("--timeout", type=int, default=3600)
    parser.add_argument("--diamond-method", type=int, choices=(1, 2, 3))
    parser.add_argument("--triangle-method", type=int, choices=(1, 2, 3))
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    stem = f"case_{args.index:03}"
    target = args.output / (stem + "_polynomial.json.gz")
    if args.reconstruct:
        record = reconstruct(args.index, args.checkpoint, args.threads)
        if target.exists():
            previous = json.loads(gzip.decompress(target.read_bytes()))
            previous.pop("seconds", None)
            if record != previous:
                raise ArithmeticError("The complete reconstructed original polynomial changed.")
        else:
            target.write_bytes(gzip.compress(json.dumps(record, separators=(",", ":")).encode(),
                                             mtime=0))
    else:
        record = json.loads(gzip.decompress(target.read_bytes()))
    if record["index"] != args.index:
        raise ArithmeticError("The archived graph is not the requested original graph.")
    controls = check(record)
    control_target = args.output / (stem + "_checks.json")
    if control_target.exists() and json.loads(control_target.read_text()) != controls:
        raise ArithmeticError("An original coefficient, density or fibre control changed.")
    control_target.write_text(json.dumps(controls, indent=2) + "\n")
    weights, denominator, automorphisms = original.aggregate(record, args.cut)
    print(json.dumps({"index": args.index, "original_terms": len(record["terms"]),
                      "scalar_orbits": len(weights), "automorphisms": automorphisms,
                      "independent_fibres": "exactly equal"}), flush=True)
    if not args.integrate:
        return
    if not (args.form and args.forcer and args.workdir):
        parser.error("--integrate requires --form, --forcer and --workdir")
    engine = FourLoopCut(record["core_edges"], args.cut, args.workdir, args.form,
                         args.forcer, timeout=args.timeout, diamond_method=args.diamond_method,
                         triangle_method=args.triangle_method)
    engine.discover_basis()
    expression = "(" + "\n+".join(f"({integer})*{engine.propagators(alpha)}"
                                   for alpha, integer in sorted(weights.items())) + f")/{denominator}"
    started = time.monotonic()
    try:
        rows = read_vectors(engine.run("complete_original", [(0, expression)], statistics=True))
        value, depth = engine.evaluate_row(rows.get(0, {}), record["q"] - 2)
    except Exception as error:
        failure = {"index": args.index, "cut": args.cut,
                   "complete_original_kernel_evaluated": False,
                   "error_type": type(error).__name__, "error": str(error),
                   "original_polynomial_sha256": sha256(target.read_bytes()).hexdigest(),
                   "toolchain": engine.provenance, "timeout_seconds": args.timeout}
        (args.output / (stem + "_scalar_attempt.json")).write_text(json.dumps(failure, indent=2) + "\n")
        raise
    result = {"index": args.index, "cut": args.cut, "value": str(value),
              "complete_original_kernel_evaluated": True, "remaining_integrals": 0,
              "original_polynomial_sha256": sha256(target.read_bytes()).hexdigest(),
              "toolchain": engine.provenance, "complete_master_coefficient_pole_order": depth,
              "reduction_options": {"diamond_method": args.diamond_method,
                                    "triangle_method": args.triangle_method},
              "seconds": time.monotonic() - started}
    (args.output / (stem + "_kernel.json")).write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result), flush=True)


if __name__ == "__main__":
    main()
