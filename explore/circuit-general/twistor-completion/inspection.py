"""Full independent original-kernel inspection with an explicit verified coefficient bound."""
from hashlib import sha256
from math import prod
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "twistor-linear-height"))
from integrate import (coefficient_certificate, reciprocal_plan, encode, _prime, CoreSampler,
                       _evaluate, CorePolynomial, replay_fibres, WheelReduction, scalar_control,
                       enclosure, check_density)
from unimodular_height import verify_certificate


def inspect(index, reduction, integers, primes, *, certificate=None):
    certificate = coefficient_certificate(reduction) if certificate is None else certificate
    verify_certificate(reduction, certificate)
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
