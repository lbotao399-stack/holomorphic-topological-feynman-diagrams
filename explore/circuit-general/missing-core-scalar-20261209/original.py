"""Reconstruct, check, and optionally integrate original five-loop case 65.

Polynomial reconstruction is complete.  A timeout or an unperformed scalar
reduction is never recorded as an evaluated kernel.
"""

from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
from math import factorial, prod
from pathlib import Path
import gzip
import importlib.util
import json
import sys
import time

import networkx as nx
import numpy as np

from four_loop import FourLoopCut, read_vectors

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path[:0] = [str(ROOT / "code"), str(HERE.parent / "twistor-linear-height"),
               str(HERE.parent / "fiveloop/source_rank"), str(HERE.parent / "series-fibres")]
from check import input_cases
from htk.series import SeriesReduction
from linear_height import coefficient_certificate, check_density
from core_numerator import CorePolynomial
from reciprocal import reciprocal_plan
from run_core import replay_fibres


def reduction():
    graph, sources = next((graph, sources) for family, index, graph, sources in input_cases()
                          if family == "D2" and index == 65)
    return SeriesReduction(graph, sources)


def reconstruct(checkpoint=None, threads=2):
    specification = importlib.util.spec_from_file_location(
        "linear_height_reconstruction", HERE.parent / "twistor-linear-height/integrate.py")
    module = importlib.util.module_from_spec(specification)
    specification.loader.exec_module(module)
    original = reduction()
    certificate = coefficient_certificate(original)
    integers, primes = module.reconstruct(original, certificate, threads=threads, checkpoint=checkpoint)
    plan = reciprocal_plan(original)
    powers = plan.period_powers(plan.exponents())
    terms = [[list(map(int, alpha)), str(value)] for alpha, value in zip(powers, integers) if value]
    return {"index": 65, "original_edges": list(map(list, original.G.edges)),
            "sources": [[str(x) for x in row] for row in original.full_sources],
            "core_edges": list(map(list, plan.core_edges)), "q": 7,
            "denominator": certificate["denominator"], "certificate": certificate,
            "primes": primes, "modulus": str(prod(primes)), "terms": terms}


def check(record):
    original = reduction()
    certificate = coefficient_certificate(original)
    plan = reciprocal_plan(original)
    if (record["index"] != 65 or record["q"] != 7
            or record["original_edges"] != list(map(list, original.G.edges))
            or record["sources"] != [[str(x) for x in row] for row in original.full_sources]
            or record["core_edges"] != list(map(list, plan.core_edges))
            or record["certificate"] != certificate
            or int(record["modulus"]) != prod(record["primes"])
            or int(record["modulus"]) <= 2 * int(certificate["coefficient_bound"])):
        raise ArithmeticError("Original data or strict coefficient certificate changed.")
    powers = np.asarray([alpha for alpha, value in record["terms"]], dtype=np.int64)
    integers = [int(value) for alpha, value in record["terms"]]
    if max(map(abs, integers)) > int(certificate["coefficient_bound"]):
        raise ArithmeticError("A reconstructed coefficient exceeds the proved height.")
    polynomial = CorePolynomial(tuple(map(tuple, record["core_edges"])), 7, powers, integers,
                                record["denominator"], {"chain_lengths": [chain.length for chain in original.chains]})
    return {"index": 65, "independent_exact_fibres": replay_fibres(original, polynomial),
            "density_controls": check_density(original, [range(1, original.G.ne + 1),
                                      [2 + i % 7 for i in range(original.G.ne)]])}


def aggregate(record, cut):
    edges = tuple(map(tuple, record["core_edges"]))
    graph = nx.Graph(edges)
    edge_index = {frozenset(edge): i for i, edge in enumerate(edges)}
    permutations = [tuple(edge_index[frozenset((mapping[u], mapping[v]))] for u, v in edges)
                    for mapping in nx.isomorphism.GraphMatcher(graph, graph).isomorphisms_iter()]
    order = (cut,) + tuple(i for i in range(len(edges)) if i != cut)
    weights = defaultdict(int)
    for alpha, integer in record["terms"]:
        canonical = max(tuple(alpha[permutation[edge]] for edge in order) for permutation in permutations)
        weights[canonical] += int(integer)
    weights = {alpha: integer for alpha, integer in weights.items() if integer}
    ordered_edges = [edges[edge] for edge in order]
    powers = np.asarray(list(weights), dtype=np.int64)
    if (np.any(powers <= 0) or np.any(powers >= record["q"])
            or np.any(powers.sum(axis=1) != 5 * record["q"])):
        raise ArithmeticError("The complete numerator contains invalid scalar powers.")
    for mask in range(1, (1 << len(edges)) - 1):
        selected = [i for i in range(len(edges)) if mask >> i & 1]
        subgraph = nx.Graph(ordered_edges[i] for i in selected)
        loops = len(selected) - len(subgraph) + nx.number_connected_components(subgraph)
        if loops and np.any(powers[:, selected].sum(axis=1) <= record["q"] * loops):
            raise ArithmeticError("An original scalar monomial has a divergent proper face.")
    denominator = record["denominator"] * factorial(record["q"] - 1)
    return {alpha[1:]: integer * prod(factorial(a - 1) for a in alpha)
            for alpha, integer in weights.items()}, denominator, len(permutations)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--reconstruct", action="store_true")
    parser.add_argument("--checkpoint", type=Path)
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--integrate", action="store_true")
    parser.add_argument("--form", type=Path)
    parser.add_argument("--forcer", type=Path)
    parser.add_argument("--workdir", type=Path)
    parser.add_argument("--cut", type=int, default=8)
    parser.add_argument("--timeout", type=int, default=180)
    args = parser.parse_args()
    target = HERE / "case_065_polynomial.json.gz"
    if args.reconstruct:
        record = reconstruct(args.checkpoint, args.threads)
        if target.exists():
            old = json.loads(gzip.decompress(target.read_bytes()))
            old.pop("seconds", None)
            if record != old:
                raise ArithmeticError("The complete reconstructed original polynomial changed.")
        else:
            target.write_bytes(gzip.compress(json.dumps(record, separators=(",", ":")).encode(), mtime=0))
    else:
        record = json.loads(gzip.decompress(target.read_bytes()))
    controls = check(record)
    if controls != json.loads((HERE / "case_065_checks.json").read_text()):
        raise ArithmeticError("An independent original-density or fibre control changed.")
    weights, denominator, automorphisms = aggregate(record, args.cut)
    print(json.dumps({"original_terms": len(record["terms"]), "scalar_orbits": len(weights),
                      "automorphisms": automorphisms, "independent_fibres": "exactly equal"}), flush=True)
    if args.integrate:
        if not (args.form and args.forcer and args.workdir):
            parser.error("--integrate requires --form, --forcer and --workdir")
        engine = FourLoopCut(record["core_edges"], args.cut, args.workdir, args.form,
                             args.forcer, timeout=args.timeout)
        engine.discover_basis()
        expression = "(" + "\n+".join(f"({integer})*{engine.propagators(alpha)}"
                                       for alpha, integer in sorted(weights.items())) + f")/{denominator}"
        started = time.monotonic()
        rows = read_vectors(engine.run("complete_original", [(0, expression)], statistics=True))
        value, depth = engine.evaluate_row(rows.get(0, {}), record["q"] - 2)
        output = {"index": 65, "cut": args.cut, "value": str(value), "remaining_integrals": 0,
                  "original_polynomial_sha256": sha256(target.read_bytes()).hexdigest(),
                  "toolchain": engine.provenance, "complete_master_coefficient_pole_order": depth,
                  "seconds": time.monotonic() - started}
        (args.workdir / "complete_original.json").write_text(json.dumps(output, indent=2) + "\n")
        print(json.dumps(output), flush=True)
