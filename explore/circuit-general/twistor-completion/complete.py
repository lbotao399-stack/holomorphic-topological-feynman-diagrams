"""Complete historical five-loop twistor kernels with exact integer reconstruction."""
from argparse import ArgumentParser
from hashlib import sha256
import gzip
import json
from math import prod
from pathlib import Path
import random
import sys
import tempfile
import time

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / "twistor-linear-height"),
               str(HERE.parent / "fiveloop/source_rank")]
from integrate import (coefficient_certificate, input_cases, SeriesReduction,
                       reciprocal_plan, _fingerprint, primes_for, _evaluate, encode)
from fast_sample import VectorSampler
from inspection import inspect


def reconstruct(reduction, certificate, *, threads=6, checkpoint=None):
    """The established full lower-set interpolation, with an exact vector sampler."""
    if certificate["source_scaling_factor"] != 1:
        raise ValueError("The historical sources must be retained as integer sources.")
    plan = reciprocal_plan(reduction)
    sampler = VectorSampler(reduction, threads=threads)
    exponents = plan.exponents()
    outside = ~plan.support_mask(exponents)
    fingerprint = _fingerprint(reduction, plan)
    directory = None if checkpoint is None else Path(checkpoint) / fingerprint[:20]
    if directory is not None:
        directory.mkdir(parents=True, exist_ok=True)
    denominator = certificate["denominator"]
    bound = int(certificate["coefficient_bound"])
    accumulation, modulus, primes = None, 1, []
    for prime in primes_for(reduction):
        started = time.monotonic()
        path = None if directory is None else directory / f"coefficients_{prime}.npy"
        cached = path is not None and path.exists()
        if cached:
            manifest = json.loads(path.with_suffix(".json").read_text())
            if manifest != {"fingerprint": fingerprint, "prime": prime,
                            "sha256": sha256(path.read_bytes()).hexdigest()}:
                raise ArithmeticError("A checkpoint has invalid provenance or checksum.")
            values = np.load(path, allow_pickle=False)
            if (values.shape != (plan.lower_set.M,) or values.dtype != np.int64
                    or np.any(values < 0) or np.any(values >= prime)):
                raise ArithmeticError("Invalid modular coefficients in a checkpoint.")
        else:
            sampled = sampler.samples(plan.sample_points(), prime)
            values = plan.lower_set.newton_to_monomial(sampled, prime)
        generator = random.Random(prime)
        point = np.asarray([generator.randrange(7, 257) for _ in reduction.chains], dtype=np.int64)
        if (_evaluate(exponents, values, point, prime)
                != int(sampler.samples(point[None, :], prime)[0])):
            raise ArithmeticError("The full polynomial fails a fresh homogeneous control.")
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
        print(f"  prime {prime}, {time.monotonic()-started:.2f}s, {modulus.bit_length()} bits"
              + (" (checkpoint)" if cached else ""), flush=True)
        if modulus > 2 * bound:
            integers = [value if 2 * value <= modulus else value - modulus for value in accumulation]
            if max(map(abs, integers), default=0) > bound:
                raise ArithmeticError("A reconstructed coefficient exceeds the proved height.")
            return integers, primes
    raise ArithmeticError("Prime supply exhausted before strict uniqueness.")


def census():
    data = json.loads((HERE.parent / "fiveloop/enum_d3.json").read_text())["twistor"]
    rows = data["tree"] + data["unicyclic"]
    densities = [json.loads(line) for line in
                 (HERE.parent / "fiveloop/source_rank/density_certificates.jsonl").read_text().splitlines()]
    zero = {row["index"] for row in densities
            if row["family"] == "twistor" and row["density_status"] == "zero"}
    done = {i for i, row in enumerate(rows) if row["cls"] in ("SP", "B")} | zero | {56, 58, 83, 245, 437}
    if len(rows) != 555 or len(done) != 136:
        raise ArithmeticError("The initial exact historical census changed.")
    return rows, done


def case(index, graph, sources, *, recompute=False, threads=6, checkpoint=None,
         unimodular_height=False, total_degree_denominator=False):
    reduction = SeriesReduction(graph, sources)
    target = HERE / "cases" / f"case_{index:03}.json"
    packed = target.with_suffix(".txt.gz")
    target.parent.mkdir(exist_ok=True)
    started = time.monotonic()
    if recompute:
        if total_degree_denominator:
            from joint_denominator import coefficient_certificate as improved_certificate
            certificate = improved_certificate(reduction)
        elif unimodular_height:
            from unimodular_height import coefficient_certificate as improved_certificate
            certificate = improved_certificate(reduction)
        else:
            certificate = coefficient_certificate(reduction)
        integers, primes = reconstruct(reduction, certificate,
                                       threads=threads, checkpoint=checkpoint)
    else:
        archive = json.loads(target.read_text())
        primes, certificate = archive["primes"], archive["height_certificate"]
        integers = list(map(int, gzip.decompress(packed.read_bytes()).splitlines()))
    # The inherited inspection deliberately uses the original scalar evaluator,
    # independent rational fraction rules, original density and scalar periods.
    record = inspect(index, reduction, integers, primes, certificate=certificate)
    payload = encode(integers)
    if recompute:
        temporary = packed.with_suffix(".tmp.gz")
        temporary.write_bytes(gzip.compress(payload, mtime=0))
        temporary.replace(packed)
        temporary = target.with_suffix(".tmp.json")
        temporary.write_text(json.dumps(record, indent=2) + "\n")
        temporary.replace(target)
    elif record != json.loads(target.read_text()):
        raise ArithmeticError("The full archived mathematical certificate changed.")
    print(index, record["channels"], f"{time.monotonic()-started:.2f}s", flush=True)
    return record


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("indices", nargs="*", type=int)
    parser.add_argument("--family", choices=("K4", "W4", "W5", "all"), default="K4")
    parser.add_argument("--recompute", action="store_true")
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--threads", type=int, default=6)
    parser.add_argument("--unimodular-height", action="store_true")
    parser.add_argument("--total-degree-denominator", action="store_true")
    parser.add_argument("--checkpoint", type=Path,
                        default=Path(tempfile.gettempdir()) / "htk-twistor-completion")
    args = parser.parse_args()
    rows, done = census()
    cases = {i: (graph, sources) for name, i, graph, sources in input_cases() if name == "twistor"}
    indices = args.indices or [i for i, row in enumerate(rows) if i not in done
                               and (args.family == "all" or row["core"] == args.family)]
    for index in indices:
        if args.resume and (HERE / "cases" / f"case_{index:03}.json").exists():
            continue
        print("Beginning", index, rows[index]["core"], flush=True)
        case(index, *cases[index], recompute=args.recompute, threads=args.threads,
             checkpoint=args.checkpoint, unimodular_height=args.unimodular_height,
             total_degree_denominator=args.total_degree_denominator)
