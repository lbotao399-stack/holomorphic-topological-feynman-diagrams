"""A complete historical twistor kernel with a linear-minor coefficient bound."""
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from math import prod
from pathlib import Path
import gzip
import json
import random
import sys
import time

import numpy as np

from linear_height import coefficient_certificate, check_density

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / "twistor-wheel-periods"),
               str(HERE.parent / "fiveloop/source_rank")]
from check import input_cases
from historical import encode, enclosure
from wheel_terms import WheelReduction
from core_numerator import CorePolynomial, _evaluate, _fingerprint, _prime, primes_for
from core_sample import CoreSampler
from reciprocal import reciprocal_plan
from run_core import replay_fibres
from htk.series import SeriesReduction
from per5 import period as scalar_control


def reconstruct(reduction, certificate, *, threads=2, checkpoint=None):
    """Exact interpolation, retaining the existing geometry-fingerprinted checkpoints."""
    if certificate["source_scaling_factor"] != 1:
        raise ValueError("Historical reconstruction expects the original integer sources.")
    plan = reciprocal_plan(reduction)
    sampler = CoreSampler(reduction, threads=threads)
    exponents = plan.exponents()
    outside = ~plan.support_mask(exponents)
    fingerprint = _fingerprint(reduction, plan)
    directory = None if checkpoint is None else Path(checkpoint) / fingerprint[:20]
    if directory is not None:
        directory.mkdir(parents=True, exist_ok=True)
    denominator = certificate["denominator"]
    bound = int(certificate["coefficient_bound"])
    accumulation, modulus, primes = None, 1, []
    print(f"{plan.lower_set.M} interpolation nodes; coefficient bound {bound.bit_length()} bits",
          flush=True)
    for prime in primes_for(reduction):
        started = time.monotonic()
        path = None if directory is None else directory / f"coefficients_{prime}.npy"
        cached = path is not None and path.exists()
        if cached:
            manifest = json.loads(path.with_suffix(".json").read_text())
            if manifest != {"fingerprint": fingerprint, "prime": prime,
                            "sha256": sha256(path.read_bytes()).hexdigest()}:
                raise ArithmeticError("A geometry checkpoint has invalid provenance or checksum.")
            values = np.load(path, allow_pickle=False)
            if (values.shape != (plan.lower_set.M,) or values.dtype != np.int64
                    or np.any(values < 0) or np.any(values >= prime)):
                raise ArithmeticError("Invalid modular coefficients in a checkpoint.")
        else:
            sampled = sampler.samples(plan.sample_points(), prime)
            values = plan.lower_set.newton_to_monomial(sampled, prime)
        generator = random.Random(prime)
        point = np.asarray([generator.randrange(7, 257) for _ in reduction.chains],
                           dtype=np.int64)
        if (_evaluate(exponents, values, point, prime)
                != int(sampler.samples(point[None, :], prime)[0])):
            raise ArithmeticError("A reconstructed polynomial fails the fresh homogeneous control.")
        if np.any(values[outside]):
            raise ArithmeticError("A reconstructed coefficient violates homogeneous support.")
        if path is not None and not cached:
            temporary = path.with_suffix(".tmp.npy")
            np.save(temporary, values, allow_pickle=False)
            temporary.replace(path)
            path.with_suffix(".json").write_text(json.dumps({
                "fingerprint": fingerprint, "prime": prime,
                "sha256": sha256(path.read_bytes()).hexdigest()}, sort_keys=True) + "\n")
        residues = values * (denominator % prime) % prime
        if accumulation is None:
            accumulation = list(map(int, residues))
        else:
            inverse = pow(modulus, -1, prime)
            accumulation = [old + modulus * ((int(new) - old) * inverse % prime)
                            for old, new in zip(accumulation, residues)]
        modulus *= prime
        primes.append(prime)
        print(f"prime {prime}: modulus {modulus.bit_length()} bits; "
              f"{time.monotonic() - started:.2f} s" + (" (checkpoint)" if cached else ""),
              flush=True)
        if modulus > 2 * bound:
            integers = [value if 2 * value <= modulus else value - modulus
                        for value in accumulation]
            if max(map(abs, integers), default=0) > bound:
                raise ArithmeticError("The reconstructed coefficients exceed the proved height.")
            return integers, primes
    raise ArithmeticError("Prime supply exhausted before the strict coefficient bound.")


def inspect(index, reduction, integers, primes):
    certificate = coefficient_certificate(reduction)
    bound = int(certificate["coefficient_bound"])
    denominator = certificate["denominator"]
    plan = reciprocal_plan(reduction)
    exponents = plan.exponents()
    payload = encode(integers)
    if (len(integers) != plan.lower_set.M or len(primes) != len(set(primes))
            or any(not _prime(p) or denominator % p == 0 for p in primes)
            or prod(primes) <= 2 * bound or max(map(abs, integers), default=0) > bound):
        raise ArithmeticError("Incomplete coefficient reconstruction or invalid strict height certificate.")
    if any(value and not valid for value, valid in zip(integers, plan.support_mask(exponents))):
        raise ArithmeticError("A nonzero coefficient lies outside the complete support.")
    sampler = CoreSampler(reduction, threads=1)
    point = np.array([2 + j % 5 for j in range(len(plan.core_edges))], dtype=np.int64)
    controls = []
    for prime in primes:
        inverse = pow(denominator, -1, prime)
        values = np.array([value * inverse % prime for value in integers], dtype=np.int64)
        sample = int(sampler.samples(point[None, :], prime)[0])
        if _evaluate(exponents, values, point, prime) != sample:
            raise ArithmeticError("The signed coefficients fail a second homogeneous control.")
        controls.append([prime, sample, int(np.count_nonzero(values))])
    powers = plan.period_powers(exponents)
    q = reduction.n + reduction.H
    polynomial = CorePolynomial(plan.core_edges, q, powers, integers, denominator,
                                {"chain_lengths": plan.chain_lengths})
    fibres = replay_fibres(reduction, polynomial)
    print("Both independent rational chain-fibre integrations agree.", flush=True)
    nonzero = [(tuple(map(int, alpha)), value)
               for alpha, value in zip(powers, integers) if value]
    wheel = WheelReduction(plan.core_edges)
    channels = {weight: value / denominator
                for weight, value in wheel.integrate(nonzero, q).items()}
    probes = np.linspace(0, len(nonzero) - 1, min(31, len(nonzero)), dtype=int)
    for j in probes:
        alpha = nonzero[j][0]
        reference = scalar_control(plan.core_edges, alpha, q)
        expected = {0 if label == "1" else int(label[1:]): value
                    for label, value in reference.items()}
        if wheel.integrate([(alpha, 1)], q) != expected:
            raise ArithmeticError("An independent original scalar integration disagrees.")
    return {
        "index": index,
        "original_edges": list(map(list, reduction.G.edges)),
        "full_balanced_sources": [[int(x) for x in row] for row in reduction.full_sources],
        "core": wheel.core,
        "core_edges": list(map(list, plan.core_edges)),
        "period_pole": q,
        "interpolation_nodes": len(integers),
        "nonzero_coefficients": len(nonzero),
        "integer_sha256": sha256(payload).hexdigest(),
        "height_certificate": certificate,
        "primes": primes,
        "crt_modulus": str(prod(primes)),
        "strict_uniqueness": prod(primes) > 2 * bound,
        "largest_integer_coefficient": str(max(map(abs, integers))),
        "modular_controls": controls,
        "original_density_controls": check_density(reduction, [
            range(1, reduction.G.ne + 1), [2 + j % 7 for j in range(reduction.G.ne)]]),
        "independent_fibre_controls": fibres,
        "independent_scalar_controls": len(probes),
        "channels": {str(weight): str(value) for weight, value in channels.items()},
        "enclosure": enclosure(channels),
        "remaining_integrals": 0,
    }


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("index", type=int, nargs="?", default=58)
    parser.add_argument("--recompute", action="store_true")
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--checkpoint", type=Path)
    args = parser.parse_args()
    cases = {i: (graph, sources) for name, i, graph, sources in input_cases() if name == "twistor"}
    reduction = SeriesReduction(*cases[args.index])
    target = HERE / f"case_{args.index:03}.json"
    packed = target.with_suffix(".txt.gz")
    if args.recompute:
        integers, primes = reconstruct(reduction, coefficient_certificate(reduction),
                                       threads=args.threads, checkpoint=args.checkpoint)
    else:
        primes = json.loads(target.read_text())["primes"]
        integers = list(map(int, gzip.decompress(packed.read_bytes()).splitlines()))
    record = inspect(args.index, reduction, integers, primes)
    if args.write:
        if not args.recompute:
            raise ValueError("Writing requires full reconstruction, not an archived value.")
        packed.write_bytes(gzip.compress(encode(integers), mtime=0))
        target.write_text(json.dumps(record, indent=2) + "\n")
    elif record != json.loads(target.read_text()):
        raise ArithmeticError("The rebuilt complete coefficient certificate changed.")
    print(args.index, record["channels"], record["enclosure"], flush=True)
