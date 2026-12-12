"""Exact known-support interpolation on original graph conductances.

Every exponent admitted by the existing proved homogeneous support is used.
The returned array has every slot of the original lower-set archive, including
its proved zeros. No polynomial coefficient is omitted on observed sparsity.
"""
from functools import lru_cache
from hashlib import sha256
import json
from math import prod
from pathlib import Path
import random
import time

import numpy as np
from flint import fmpz_mod_poly_ctx
from sympy import factorint, isprime, primitive_root

import complete
from core_sample import SingularSampleError
from wheel_terms import WheelReduction
from replay_all import input_hashes


def dependency_hashes():
    """Bind the local mathematical code, inputs and compiled sampler includes."""
    result = input_hashes()
    root = complete.HERE.parents[2]
    for name in ("fast_sample.cpp", "vector_field.h", "avx2_compat.h", "vector_nodes.inc",
                 "vector_determinants.inc", "vector_sum.inc"):
        path = complete.HERE / name
        result[str(path.relative_to(root))] = sha256(path.read_bytes()).hexdigest()
    return dict(sorted(result.items()))


class RemainderTree:
    """A reusable exact subproduct tree, with original node order retained."""

    def __init__(self, roots, prime, leaf_size=32):
        if len(roots) != len(set(roots)):
            raise ArithmeticError("The interpolation nodes are not distinct.")
        self.context = fmpz_mod_poly_ctx(prime)
        self.blocks = [roots[start:start + leaf_size] for start in range(0, len(roots), leaf_size)]
        leaves = []
        for block in self.blocks:
            polynomials = [self.context([-root, 1]) for root in block]
            while len(polynomials) > 1:
                polynomials = [polynomials[index] * polynomials[index + 1]
                               if index + 1 < len(polynomials) else polynomials[index]
                               for index in range(0, len(polynomials), 2)]
            leaves.append(polynomials[0])
        self.levels = [leaves]
        while len(self.levels[-1]) > 1:
            previous = self.levels[-1]
            self.levels.append([previous[index] * previous[index + 1]
                               if index + 1 < len(previous) else previous[index]
                               for index in range(0, len(previous), 2)])
        self.product = self.levels[-1][0]

    def evaluate(self, polynomial):
        remainders = [polynomial]
        for level in reversed(self.levels[:-1]):
            remainders = [remainders[index // 2] % factor for index, factor in enumerate(level)]
        result = []
        for remainder, block in zip(remainders, self.blocks):
            result.extend(remainder.multipoint_evaluate(block))
        return result


@lru_cache(maxsize=4)
def interpolation_kernel(prime, codes, edge_count, base):
    """Source-independent data; canonical wheel supports reuse the same tree."""
    if not isprime(prime) or not codes or len(codes) != len(set(codes)):
        raise ValueError("A prime and a complete set of distinct support codes are required.")
    if min(codes) < 0 or max(codes) >= prime - 1 or max(codes) >= base**edge_count:
        raise ValueError("The exponent encoding must fit strictly inside the primitive-root order.")
    generator = int(primitive_root(prime))
    factors = {int(factor): int(power) for factor, power in factorint(prime - 1).items()}
    if (prod(factor**power for factor, power in factors.items()) != prime - 1
            or any(not isprime(factor) for factor in factors)
            or any(pow(generator, (prime - 1) // factor, prime) == 1 for factor in factors)):
        raise ArithmeticError("The primitive-root order certificate failed.")
    roots = [pow(generator, code, prime) for code in codes]
    tree = RemainderTree(roots, prime)
    derivative = tree.evaluate(tree.product.derivative())
    if any(not value for value in derivative):
        raise ArithmeticError("An interpolation residue has a zero denominator.")
    inverse_derivative = [int(1 / value) for value in derivative]
    points = np.empty((len(codes), edge_count), dtype=np.int64)
    for axis in range(edge_count):
        step = pow(generator, base**axis, prime)
        value = 1
        for row in range(len(codes)):
            points[row, axis] = value
            value = value * step % prime
    points.setflags(write=False)
    return {"prime": prime, "generator": generator, "order_factors": factors,
            "roots": roots, "tree": tree, "inverse_derivative": inverse_derivative,
            "points": points, "support_count": len(codes),
            "code_sha256": sha256(np.asarray(codes, dtype=np.int64).tobytes()).hexdigest()}


class GeometricPlan:
    def __init__(self, reduction):
        self.plan = complete.reciprocal_plan(reduction)
        self.exponents = self.plan.exponents()
        self.support = self.plan.support_mask(self.exponents)
        self.indices = np.flatnonzero(self.support)
        if not len(self.indices):
            raise ArithmeticError("The proved interpolation support is empty.")
        self.base = self.plan.per_edge_degree + 1
        self.edge_order = tuple(range(len(self.plan.core_edges)))
        wheel = WheelReduction(self.plan.core_edges)
        if wheel.core == "W5" and not wheel.moves:
            self.edge_order = wheel.order
        selected = self.exponents[self.indices][:, self.edge_order]
        if (selected < 0).any() or (selected >= self.base).any():
            raise ArithmeticError("The exponent code violates its proved per-edge degree bound.")
        powers = [self.base**axis for axis in range(len(self.edge_order))]
        if self.base**len(self.edge_order) >= 2**63:
            raise ValueError("The exact integer exponent encoding exceeds the declared array range.")
        codes = selected @ np.asarray(powers, dtype=np.int64)
        order = np.argsort(codes)
        self.indices = self.indices[order]
        self.codes = tuple(map(int, codes[order]))
        if len(self.codes) != len(set(self.codes)):
            raise ArithmeticError("Distinct original exponents acquired the same code.")

    def coefficients(self, sampler, prime):
        kernel = interpolation_kernel(prime, self.codes, len(self.edge_order), self.base)
        original_points = np.ascontiguousarray(kernel["points"][:, np.argsort(self.edge_order)])
        try:
            samples = sampler.samples(original_points, prime)
        except SingularSampleError as error:
            # No value is assigned at a modular circuit pole. The already
            # established positive lower-set grid is an exact full fallback.
            print("  geometric circuit poles", list(error.indices), "; using complete positive grid", flush=True)
            samples = sampler.samples(self.plan.sample_points(), prime)
            result = self.plan.lower_set.newton_to_monomial(samples, prime)
            return result, "complete positive-grid fallback"
        size = len(self.codes)
        tree = kernel["tree"]
        generating = tree.context(list(map(int, samples)))
        numerator = tree.product.reverse(degree=size).mul_low(generating, size).reverse(degree=size - 1)
        residues = tree.evaluate(numerator)
        values = np.asarray([int(value) * inverse % prime
                             for value, inverse in zip(residues, kernel["inverse_derivative"])], dtype=np.int64)
        result = np.zeros(self.plan.lower_set.M, dtype=np.int64)
        result[self.indices] = values
        return result, "complete proved-support geometric interpolation"


def reconstruct(reduction, certificate, *, threads=6, checkpoint=None):
    """Original strict coefficient-height reconstruction with fewer samples."""
    if certificate["source_scaling_factor"] != 1:
        raise ValueError("The historical integer sources must be retained.")
    geometric = GeometricPlan(reduction)
    plan = geometric.plan
    sampler = complete.VectorSampler(reduction, threads=threads)
    provenance = {"method": "proved-support-geometric-v1",
                  "original_fingerprint": complete._fingerprint(reduction, plan),
                  "implementation_and_inputs": dependency_hashes()}
    fingerprint = sha256(json.dumps(provenance, sort_keys=True).encode()).hexdigest()
    directory = None if checkpoint is None else Path(checkpoint) / fingerprint[:20]
    if directory is not None:
        directory.mkdir(parents=True, exist_ok=True)
        manifest_path = directory / "inputs.json"
        if manifest_path.exists():
            if json.loads(manifest_path.read_text()) != provenance:
                raise ArithmeticError("The geometric checkpoint implementation or inputs changed.")
        else:
            manifest_path.write_text(json.dumps(provenance, indent=2, sort_keys=True) + "\n")
    denominator, bound = certificate["denominator"], int(certificate["coefficient_bound"])
    accumulation, modulus, primes = None, 1, []
    for prime in complete.primes_for(reduction):
        started = time.monotonic()
        path = None if directory is None else directory / f"coefficients_{prime}.npy"
        cached = path is not None and path.exists()
        if cached:
            manifest = json.loads(path.with_suffix(".json").read_text())
            if manifest != {"fingerprint": fingerprint, "prime": prime,
                            "sha256": sha256(path.read_bytes()).hexdigest()}:
                raise ArithmeticError("The geometric coefficient checkpoint has invalid provenance.")
            values = np.load(path, allow_pickle=False)
            if (values.shape != (plan.lower_set.M,) or values.dtype != np.int64
                    or np.any(values < 0) or np.any(values >= prime)):
                raise ArithmeticError("Invalid modular coefficients in the geometric checkpoint.")
            method = "exact checkpoint"
        else:
            values, method = geometric.coefficients(sampler, prime)
        generator = random.Random(prime)
        point = np.asarray([generator.randrange(7, 257) for _ in reduction.chains], dtype=np.int64)
        if (complete._evaluate(geometric.exponents, values, point, prime)
                != int(sampler.samples(point[None, :], prime)[0])):
            raise ArithmeticError("The complete polynomial fails its independent homogeneous control.")
        if np.any(values[~geometric.support]):
            raise ArithmeticError("A reconstructed coefficient violates the original proved support.")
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
        print(f"  prime {prime}, {time.monotonic() - started:.2f}s, {modulus.bit_length()} bits, "
              f"{len(geometric.codes)}/{plan.lower_set.M} samples, {method}", flush=True)
        if modulus > 2 * bound:
            integers = [value if 2 * value <= modulus else value - modulus for value in accumulation]
            if max(map(abs, integers), default=0) > bound:
                raise ArithmeticError("A reconstructed coefficient exceeds its proved integer height.")
            return integers, primes
    raise ArithmeticError("Prime supply exhausted before strict uniqueness.")
