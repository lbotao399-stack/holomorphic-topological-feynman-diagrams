"""Rebuild all three historical seven-vertex five-loop inputs with bounded memory."""
from argparse import ArgumentParser
from hashlib import sha256
from math import prod
from pathlib import Path
import gzip
import json
import random
import sys

from flint import fmpz_mat
import networkx as nx
import numpy as np

from original_z5 import HERE, all_cuts, digest, require
from complete_cases import reduction
from core_numerator import _evaluate, _fingerprint, primes_for
from core_sample import CoreSampler
from graphs_enum import admissible
from htk.graph import from_networkx
from linear_height import coefficient_certificate, linear_minor, check_density
from reciprocal import reciprocal_plan

CORES = {67: 'V7_3', 66: 'V7_0', 68: 'V7_2'}
STEP = 100000


def census(index):
    current = reduction(index)
    graph, _ = from_networkx(list(admissible(2, 5))[index])
    require(graph.edges == current.G.edges and graph.root == current.G.root,
            'Historical edge order or root changed')
    require([c.edges for c in current.chains] == [(e,) for e in range(11)],
            'Expected eleven singleton chains')
    skeleton, = (s['edges'] for s in json.loads(
        (HERE.parent / 'fiveloop/skel5.json').read_text()) if s['name'] == CORES[index])
    matcher = nx.isomorphism.GraphMatcher(nx.Graph(skeleton), nx.Graph(graph.edges))
    labels = min(tuple(phi[i] for i in range(7)) for phi in matcher.isomorphisms_iter())
    return current, labels


def chunks(count):
    for i in range(0, count, STEP):
        yield i, min(count, i+STEP)


def digits(plan, indices):
    """Restore the homogeneous exponent for only the specified indices."""
    block = plan.lower_set.dig[indices]
    powers = np.empty((len(block), 11), dtype=np.int8)
    powers[:, plan.variable_edges] = block
    powers[:, plan.gauge] = plan.total_degree - block.sum(axis=1)
    return powers


def modular(plan, sampler, prime, checkpoint):
    count = plan.lower_set.M
    if checkpoint is not None:
        checkpoint.mkdir(exist_ok=True, parents=True)
        path = checkpoint / f'{prime}.npy'
        if path.exists():
            require(sha256(path.read_bytes()).hexdigest() == path.with_suffix('.sha256').read_text(),
                    'Invalid local checkpoint hash')
            coefficients = np.load(path, allow_pickle=False)
            require(coefficients.shape == (count,) and coefficients.dtype == np.int64 and
                    coefficients.min() >= 0 and coefficients.max() < prime, 'Invalid coefficient array')
            return coefficients
    samples = np.empty(count, dtype=np.int64)
    for a, b in chunks(count):
        samples[a:b] = sampler.samples(plan.sample_points(a, b), prime)
    coefficients = plan.lower_set.newton_to_monomial(samples, prime)
    if checkpoint is not None:
        temp = path.with_suffix('.tmp.npy')
        np.save(temp, coefficients, allow_pickle=False)
        path.with_suffix('.sha256').write_text(sha256(temp.read_bytes()).hexdigest())
        temp.replace(path)
    return coefficients


def recover(current, certificate, threads, checkpoint):
    """Use the existing reciprocal support and Newton transform on the full lower set."""
    plan = reciprocal_plan(current, max_points=10000000)
    require(tuple(current.G.edges) == plan.core_edges and plan.total_degree == 20
            and plan.per_edge_degree == 4, 'Unexpected support problem')
    if checkpoint is not None:
        checkpoint = checkpoint / _fingerprint(current, plan)
    count = plan.lower_set.M
    sampler = CoreSampler(current, threads=threads)
    bound = int(certificate['coefficient_bound'])
    require(certificate['denominator'] == certificate['source_scaling_factor'] == 1,
            'Unexpected denominator')
    print(count, 'interpolation nodes, bound', bound.bit_length(), 'bits', flush=True)
    # Only indices nonzero at one of the primes can survive the strict bound.
    residues, primes = [], []
    present = np.zeros(count, dtype=bool)
    for prime in primes_for(current):
        coeff = modular(plan, sampler, prime, checkpoint)
        residues.append(coeff.astype(np.int32))
        present |= coeff != 0
        del coeff
        primes.append(prime)
        print('prime', prime, 'occupied', present.sum(), flush=True)
        if prod(primes) > 2*bound:
            break
    modulus = prod(primes)
    require(modulus > 2*bound, 'Insufficient prime supply')
    indices = np.flatnonzero(present)
    exponents = digits(plan, indices)
    require(np.all(plan.support_mask(exponents)), 'Nonzero coefficient outside support')
    controls = []
    for prime, values in zip(primes, residues, strict=True):
        rng = random.Random(prime)
        point = np.array([rng.randrange(7, 257) for _ in current.chains], dtype=np.int64)
        actual = int(sampler.samples(point[None, :], prime)[0])
        require(actual == _evaluate(exponents, values[indices], point, prime),
                'Off-grid sample disagrees with the interpolant')
        controls.append([prime, point.tolist(), actual])
    powers = (5-exponents).astype(np.int16)
    integers = []
    for a, b in chunks(len(indices)):
        subset = indices[a:b]
        lifted = list(map(int, residues[0][subset]))
        product = primes[0]
        for prime, values in zip(primes[1:], residues[1:], strict=True):
            inverse = pow(product, -1, prime)
            lifted = [x + product*((int(y)-x)*inverse % prime)
                      for x, y in zip(lifted, values[subset], strict=True)]
            product *= prime
        integers.extend(v if 2*v <= modulus else v-modulus for v in lifted)
    require(min(map(abs, integers)) > 0 and max(map(abs, integers)) <= bound,
            'Invalid signed reconstruction')
    return powers, integers, controls, count


def determinant_line(current, powers, integers):
    """Twenty-five integer checks prove equality on the entire resistance line."""
    from flint import fmpz_mpoly_ctx
    _, matrix, prefactor, factor = linear_minor(current)
    require(len(matrix) == 24 and factor == 1, 'Expected integral degree 24 determinant')
    base = [2, 11, 3, 17, 5, 19, 7, 23, 13, 29, 31]
    slope = [7, 2, 17, 5, 23, 3, 29, 13, 19, 11, 37]
    ctx = fmpz_mpoly_ctx.get(tuple(f'x{i}' for i in range(11)))
    polynomial = ctx.from_dict({tuple(row): value for row, value in
                                zip((powers-1).tolist(), integers, strict=True)})
    require(len(polynomial) == len(integers) and polynomial.total_degree() == 24,
            'Duplicate powers or incorrect determinant degree')
    start = fmpz_mat([[int(entry(*base)) for entry in row] for row in matrix])
    step = fmpz_mat([[int(entry(*slope)) for entry in row] for row in matrix])
    values = []
    for z in range(25):
        point = [a+z*b for a, b in zip(base, slope, strict=True)]
        value = int(polynomial(*point))
        require(prefactor*int((start+z*step).det()) == value, ('Determinant mismatch', z))
        values.append(str(value))
    require(any(int(x) for x in values), 'Zero control line')
    return dict(base=base, slope=slope, evaluations=25, values_sha256=digest(values),
                first_value=values[0], last_value=values[-1])


def process(index, output, threads, checkpoint):
    current, labels = census(index)
    certificate = coefficient_certificate(current)
    powers, integers, controls, count = recover(current, certificate, threads, checkpoint)
    primes = [c[0] for c in controls]
    edges = list(map(list, current.G.edges))
    sources = [[str(v) for v in row] for row in current.full_sources]
    require(np.min(powers) > 0 and np.max(powers) <= 5 and
            np.all(powers.sum(axis=1) == 35), 'Unexpected resistance powers')
    margins = all_cuts(edges, powers.T.copy())
    line = determinant_line(current, powers, integers)
    density = check_density(current, [range(1, current.G.ne+1),
                                      [2+i % 7 for i in range(current.G.ne)]])
    data = dict(index=index, q=7, denominator=1, primes=primes, modulus=str(prod(primes)),
                original_edges=edges, core_edges=edges, sources=sources)
    receipt = dict(data, coefficient_slots=count, nonzero_coefficients=len(integers),
                   max_abs_integer=str(max(map(abs, integers))),
                   coefficient_bound=certificate['coefficient_bound'],
                   linear_minor_prefactor=certificate['linear_minor_prefactor'],
                   linear_minor_coefficients_sha256=certificate['linear_minor_coefficients_sha256'],
                   modular_controls=controls, density_controls=density,
                   integer_determinant_line=line, proper_cyclic_face_minimum_margins=margins,
                   skeleton=CORES[index], skeleton_to_original=list(labels))
    # List rows in the same order as the established reciprocal interpolation.
    data['certificate'] = certificate
    data['terms'] = [[row, str(v)] for row, v in zip(powers.tolist(), integers, strict=True)]
    receipt['record_sha256'] = digest(data)
    target = output / f'case_{index:03}_polynomial.json.gz'
    if target.exists():
        del data
        require(digest(json.loads(gzip.decompress(target.read_bytes()))) == receipt['record_sha256'],
                'Existing archive differs')
    else:
        payload = json.dumps(data, separators=(',', ':')).encode()
        temporary = target.with_suffix('.tmp.gz')
        temporary.write_bytes(gzip.compress(payload, compresslevel=3, mtime=0))
        temporary.replace(target)
    print(index, len(integers), receipt['record_sha256'], flush=True)
    return receipt


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--threads', type=int, default=1)
    parser.add_argument('--checkpoint', type=Path)
    parser.add_argument('--write-receipt', action='store_true')
    parser.add_argument('--index', type=int, choices=sorted(CORES))
    args = parser.parse_args()
    args.output.mkdir(exist_ok=True, parents=True)
    path = HERE / 'original_v7.json'
    if args.index and args.write_receipt:
        parser.error('A receipt requires all three graphs.')
    stored = None if args.write_receipt else json.loads(path.read_text())
    receipts = {}
    for index in ([args.index] if args.index else CORES):
        receipt = process(index, args.output, args.threads, args.checkpoint)
        receipts[str(index)] = receipt
        if stored is not None:
            require(receipt == stored[str(index)], ('Receipt mismatch', index))
    if args.write_receipt:
        path.write_text(json.dumps(receipts, indent=2, sort_keys=True)+'\n')


if __name__ == '__main__':
    main()
