"""Evaluate the stored finite six-loop polynomials on balanced rational sources."""
import argparse
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from math import comb, lcm
from pathlib import Path

import numpy as np

from weights import CHANNELS, FIXTURES, HERE, SeriesReduction, graph_for
from core_numerator import primes_for
from core_sample import CoreSampler
from reciprocal import integer_certificate, reciprocal_plan

FAMILY = {shape: (allocation, fixture) for shape, allocation, fixture in FIXTURES}


def rational_sources(rows):
    if (len(rows) != 8 or any(len(row) != 2 for row in rows)
            or any(isinstance(x, (float, bool)) for row in rows for x in row)):
        raise ValueError("Supply eight pairs of exact rational source components.")
    rows = [[Fraction(x) for x in row] for row in rows]
    if any(sum(column) for column in zip(*rows)):
        raise ValueError("The eight original sources must sum to zero.")
    return rows


def load_weights(shape, plan):
    manifest = next(r for r in json.loads((HERE / "weights.json").read_text()) if r["shape"] == shape)
    if (manifest["core_edges"] != list(map(list, plan.core_edges)) or manifest["gauge"] != plan.gauge
            or manifest["chain_lengths"] != list(plan.chain_lengths) or manifest["nodes"] != plan.lower_set.M
            or sha256(plan.lower_set.dig.astype("uint8").tobytes()).hexdigest() != manifest["node_digits_sha256"]):
        raise ArithmeticError("The shape order differs from the stored weight convention.")
    columns = []
    for channel in CHANNELS:
        data = gzip.decompress((HERE / f"{shape}.{channel}.txt.gz").read_bytes())
        if sha256(data).hexdigest() != manifest["channels"][channel]["integers_sha256"]:
            raise ArithmeticError("A source-polynomial coefficient file changed.")
        values = np.fromiter(map(int, data.splitlines()), dtype=object)
        if len(values) != plan.lower_set.M:
            raise ArithmeticError("Missing coefficient rows.")
        columns.append(values)
    return columns, manifest["channels"]


def evaluate(shape, rows, threads=4, verbose=False):
    rows = rational_sources(rows)
    graph = graph_for(FAMILY[shape][0])
    reduction = SeriesReduction(graph, rows)
    if reduction.zero:
        return {"channels": {name: "0" for name in CHANNELS}, "proof": "dependent constant current columns"}
    proof = integer_certificate(reduction)
    plan = reciprocal_plan(reduction)
    weights, metadata = load_weights(shape, plan)
    multiply = [int(metadata[ch]["period_denominator"]) * proof["denominator"] for ch in CHANNELS]
    divisor = [int(metadata[ch]["denominator"]) for ch in CHANNELS]
    bounds = [int(metadata[ch]["sum_abs_integer_moments"]) * proof["coefficient_bound"] for ch in CHANNELS]
    common = lcm(*multiply, *divisor, *(x.denominator for row in reduction.full_sources for x in row),
                 reduction.determinant_factor.denominator,
                 *(x.denominator for row in reduction.elimination_rows for x in row))
    sampler = CoreSampler(reduction, threads=threads)
    points = plan.sample_points()
    integers, modulus, used = [0, 0, 0], 1, []
    for prime in primes_for(reduction):
        if prime <= plan.grid_laplacian_bound or common % prime == 0:
            continue
        samples = sampler.samples(points, prime)
        for i, column in enumerate(weights):
            coefficients = (column % prime).astype(np.int64)
            # Reduce each product before summation. The maximum total is
            # 683834*(prime-1), safely below 2**63 for these 31-bit primes.
            residue = int(((coefficients * samples) % prime).sum()) % prime
            residue = residue * multiply[i] * pow(divisor[i], -1, prime) % prime
            integers[i] += modulus * ((residue - integers[i]) * pow(modulus, -1, prime) % prime)
        used.append(prime)
        modulus *= prime
        if verbose:
            print(f"{shape}: {modulus.bit_length()} reconstruction bits", flush=True)
        if modulus > 2*max(bounds):
            break
    else:
        raise ArithmeticError("Insufficient nonsingular prime product for the certified height.")
    signed = [x if 2*x <= modulus else x-modulus for x in integers]
    if any(abs(x) > bound for x, bound in zip(signed, bounds)):
        raise ArithmeticError("The reconstructed kernel violates its proven height bound.")
    return {"channels": {ch: str(Fraction(x, scale)) for ch, x, scale in zip(CHANNELS, signed, multiply)},
            "integer_scales": list(map(str, multiply)), "absolute_integer_bounds": list(map(str, bounds)),
            "primes": used, "modulus": str(modulus)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("shape", choices=FAMILY)
    parser.add_argument("sources", type=Path, help="JSON array of eight balanced two-component sources.")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--dipole", nargs=3, type=int, metavar=("EDGE", "COMPONENT", "ORDER"),
                        help="Integrate a power of the original edge current in its dipole component.")
    args = parser.parse_args()
    sources = rational_sources(json.loads(args.sources.read_text()))
    if args.dipole is not None:
        edge, component, order = args.dipole
        graph = graph_for(FAMILY[args.shape][0])
        if edge not in range(graph.ne) or component not in (0, 1) or order < 0:
            parser.error("Expected an original edge, a zero-based source component and a nonnegative order.")
        tail, head = graph.edges[edge]
        strength = sources[tail][component]
        if any(r[component] != strength*(int(i == tail)-int(i == head)) for i, r in enumerate(sources)):
            parser.error("The selected component must have opposite sources at the two ends of the edge only.")
    bare = evaluate(args.shape, sources, args.threads)
    if args.dipole is None:
        print(json.dumps(bare, indent=2))
    else:
        factor = strength**order * Fraction(order+1, comb(order+7, 7))
        channels = {key: str(factor*Fraction(value)) for key, value in bare["channels"].items()}
        print(json.dumps(dict(channels=channels, edge=edge, component=component, order=order,
                              factor=str(factor), bare=bare), indent=2))


if __name__ == "__main__":
    main()
