"""Certified five-loop twistor numerators and their integrations on the reduced wheels."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from math import prod
from pathlib import Path
import gzip
import json
import sys

import numpy as np

from wheel_terms import WheelReduction

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent/"series-fibres"), str(HERE.parent/"fiveloop/source_rank")]
from check import input_cases
from core_numerator import CorePolynomial, certified_core_numerator, _evaluate, _prime
from core_sample import CoreSampler
from reciprocal import integer_certificate, reciprocal_plan
from run_core import replay_fibres
from htk.series import SeriesReduction
from per5 import period as scalar_control


def encode(integers):
    return "".join(f"{value}\n" for value in integers).encode()


def enclosure(channels):
    if not channels:
        return ["0", "0"]
    for cutoff in (16, 32, 64, 128, 256, 512, 1024):
        low = high = channels.get(0, Fraction(0))
        for w, coefficient in channels.items():
            if not w:
                continue
            subtotal = sum((Fraction(1, j**w) for j in range(1,cutoff+1)), Fraction(0))
            lo = subtotal + Fraction(1, (w-1)*(cutoff+1)**(w-1))
            hi = subtotal + Fraction(1, (w-1)*cutoff**(w-1))
            low += coefficient * (lo if coefficient > 0 else hi)
            high += coefficient * (hi if coefficient > 0 else lo)
        scale = 10**9
        bounds = [Fraction((low.numerator*scale)//low.denominator, scale),
                  Fraction(-((-high.numerator*scale)//high.denominator), scale)]
        if prod(bounds) > 0:
            return list(map(str, bounds))
    raise ArithmeticError("Exact zeta tail bounds failed to separate the value from zero.")


def inspect(index, reduction, integers, primes, payload):
    plan = reciprocal_plan(reduction)
    bounds = integer_certificate(reduction)
    denominator = bounds["denominator"]
    if len(integers) != plan.lower_set.M or len(set(primes)) != len(primes):
        raise ArithmeticError("Incomplete polynomial or repeated prime.")
    if any(not _prime(p) or denominator % p == 0 for p in primes):
        raise ArithmeticError("Invalid prime for the cleared polynomial.")
    height = bounds["coefficient_bound"]
    if prod(primes) <= 2*height or max(map(abs,integers)) > height:
        raise ArithmeticError("Uncertified signed coefficient height.")
    exponents = plan.exponents()
    mask = plan.support_mask(exponents)
    if any(v and not allowed for v,allowed in zip(integers, mask)):
        raise ArithmeticError("A monomial lies outside the proved homogeneous support.")
    powers = plan.period_powers(exponents)
    q = reduction.n + reduction.H
    polynomial = CorePolynomial(plan.core_edges, q, powers, integers, denominator,
                                {"chain_lengths": plan.chain_lengths})
    # A fresh nonunit-gauge evaluation checks the interpolant over every field.
    point = np.array([2 + j % 5 for j in range(len(plan.core_edges))], dtype=np.int64)
    sampler = CoreSampler(reduction, threads=1)
    modular_checks = []
    for p in primes:
        inv = pow(denominator, -1, p)
        field = np.array([value*inv % p for value in integers],dtype=np.int64)
        sample = int(sampler.samples(point[None,:], p)[0])
        if _evaluate(exponents, field, point, p) != sample:
            raise ArithmeticError("A homogeneous control fails at a reconstruction prime.")
        modular_checks.append([p, sample, int(np.count_nonzero(field))])
    fibres = replay_fibres(reduction, polynomial)
    nonzero = [(tuple(map(int, a)), c) for a,c in zip(powers, integers) if c]
    wheel = WheelReduction(plan.core_edges)
    channels = {w: c/denominator for w,c in wheel.integrate(nonzero,q).items()}
    # The original period dispatcher has independent graph moves and a
    # pure-Python wheel evaluator. Test scalar powers across the whole grid.
    probes = np.linspace(0, len(nonzero)-1, min(31,len(nonzero)), dtype=int)
    for j in probes:
        a = nonzero[j][0]
        value = scalar_control(plan.core_edges, a, q)
        expected = {0 if k == "1" else int(k[1:]): c for k,c in value.items()}
        if wheel.integrate([(a,1)],q) != expected:
            raise ArithmeticError(f"The independent scalar dispatcher differs at {a}.")
    return {"index": index, "original_edges": list(map(list,reduction.G.edges)),
            "sources": [list(map(int, row)) for row in reduction.full_sources],
            "core": wheel.core, "chains": list(plan.chain_lengths),
            "cleared_denominator": denominator, "height_bound": str(height),
            "primes": primes, "modular_controls": modular_checks,
            "interpolation_nodes": len(integers), "nonzero_coefficients": len(nonzero),
            "integer_sha256": sha256(payload).hexdigest(), "fibre_controls": fibres,
            "checked_scalar_periods": len(probes),
            "channels": {str(w): str(c) for w,c in channels.items()}, "enclosure": enclosure(channels)}


def case(index, graph, sources, *, recompute=False, write=False, threads=2, checkpoint=None):
    reduction = SeriesReduction(graph, sources)
    path = HERE/f"case_{index:03}.json"
    packed = HERE/f"case_{index:03}.txt.gz"
    if recompute:
        polynomial = certified_core_numerator(reduction, threads=threads, checkpoint_dir=checkpoint)
        integers = polynomial.integers
        payload = encode(integers)
        primes = [row["prime"] for row in polynomial.certificate["primes"]]
    else:
        primes = json.loads(path.read_text())["primes"]
        payload = gzip.decompress(packed.read_bytes())
        integers = list(map(int, payload.splitlines()))
    record = inspect(index, reduction, integers, primes, payload)
    if write:
        if not recompute:
            raise ValueError("Regeneration requires a complete cubature.")
        packed.write_bytes(gzip.compress(payload,mtime=0))
        path.write_text(json.dumps(record,indent=2)+"\n")
    elif record != json.loads(path.read_text()) or payload != gzip.decompress(packed.read_bytes()):
        raise ArithmeticError(f"The complete graph {index} certificate changed.")
    print(index, record["channels"], record["enclosure"], flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("indices", type=int, nargs="*")
    parser.add_argument("--recompute", action="store_true")
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--checkpoint", type=Path)
    args = parser.parse_args()
    cases = {i:(g,s) for name,i,g,s in input_cases() if name == "twistor"}
    indices = args.indices or sorted(int(p.stem.split("_")[1]) for p in HERE.glob("case_*.json"))
    if not indices:
        parser.error("No case indices supplied or archived.")
    for i in indices:
        case(i,*cases[i],recompute=args.recompute,write=args.write,
             threads=args.threads,checkpoint=args.checkpoint)
