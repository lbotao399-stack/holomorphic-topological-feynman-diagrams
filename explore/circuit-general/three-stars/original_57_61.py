"""Reconstruct and verify the two historical fixed-source inputs on K3,3 plus one edge.

    python -B original_57_61.py --output /tmp

For already generated files add --verify-archives. The receipt hashes the
canonical, uncompressed record so that gzip and zlib versions can vary.
"""
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import gzip
import json
import sys

import networkx as nx
import numpy as np
from flint import fmpz_mat, fmpz_mpoly_ctx

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'missing-core-scalar-20261209'))
from complete_cases import check, reconstruct, reduction
from linear_height import linear_minor


def require(test, reason):
    if not test:
        raise ArithmeticError(reason)


def digest(data):
    payload = json.dumps(data, sort_keys=True, separators=(',', ':')).encode()
    return sha256(payload).hexdigest()


def all_cuts(record):
    """Check every nonempty proper edge subset before summing any orbits."""
    edges = record['core_edges']
    model = nx.complete_bipartite_graph(3, 3)
    model.add_edge(0, 1)
    require(nx.is_isomorphic(model, nx.Graph(edges)), 'unexpected scalar core')
    a = np.asarray([term[0] for term in record['terms']], dtype=np.int16).T.copy()
    require(a.shape[0] == 10 and record['q'] == 7 and np.min(a) > 0 and
            np.max(a) < 7 and np.all(a.sum(axis=0) == 35), 'scalar degree or power')
    counts = {}
    for size in range(1, len(edges)):
        for subset in combinations(range(len(edges)), size):
            subgraph = nx.Graph(edges[i] for i in subset)
            cycles = size - len(subgraph) + nx.number_connected_components(subgraph)
            if not cycles:
                continue
            margin = int(np.min(sum(a[i] for i in subset))) - 7*cycles
            require(margin > 0, ('divergent proper face', subset))
            counts[margin] = counts.get(margin, 0)+1
    return {str(k): v for k, v in sorted(counts.items())}


def integer_line(record):
    """Compare all coefficients on a degree-25 resistance line, using integer determinants.

    On the chain R = 24*(a+b*z) and its two segment resistances are
    j*(a+b*z), (24-j)*(a+b*z). The determinant has degree at most 24
    in j, so 25 samples decide the vanishing of every coefficient above
    degree four. Boole's rule then integrates the fraction exactly.
    """
    source = reduction(record['index'])
    scaled, matrix, prefactor, factor = linear_minor(source)
    require(len(matrix) == 24 and factor == 1, 'unexpected minor')
    chains = scaled.chains
    split, = (i for i, c in enumerate(chains) if c.length == 2)
    require(len(chains) == 10 and sum(c.length for c in chains) == 11,
            'expected one two-edge chain')
    base = [2, 11, 3, 17, 5, 19, 7, 23, 13, 29]
    slope = [7, 2, 17, 5, 23, 3, 29, 13, 19, 11]

    def evaluate(profile, j):
        times = [0]*11
        for a, c in enumerate(chains):
            times[c.edges[0]] = profile[a]
        left, right = chains[split].edges
        times[left] = j * profile[split]
        times[right] = (24-j) * profile[split]
        return fmpz_mat([[int(x(*times)) for x in row] for row in matrix])

    def blocks(profile):
        start = evaluate(profile, 0)
        return start, evaluate(profile, 1)-start

    b0, b1 = blocks(base)
    m0, m1 = blocks(slope)
    ctx = fmpz_mpoly_ctx.get(tuple('x%d' % i for i in range(10)))
    polynomial = ctx.from_dict({tuple(a-1 for a in alpha): int(value)
                                for alpha, value in record['terms']})
    require(len(polynomial) == len(record['terms']) and polynomial.total_degree() == 25,
            'degree after chain Jacobian')
    coefficients = []
    for z in range(26):
        y, h = b0 + z*m0, b1 + z*m1
        samples = [int((y + j*h).det()) for j in range(25)]
        differences = samples
        for _ in range(5):
            differences = [b-a for a,b in zip(differences, differences[1:])]
        require(not any(differences), ('chain degree', z))
        resistances = [a + z*b for a, b in zip(base, slope, strict=True)]
        resistances[split] *= 24
        average = Fraction(sum(w*v for w, v in zip((7, 32, 12, 32, 7),
                                                    samples[::6], strict=True)), 90)
        exact = average * prefactor * resistances[split]
        numerator = int(polynomial(*resistances))
        require(exact * record['denominator'] == numerator, ('integer line', z))
        coefficients.append(str(numerator))
    require(any(int(x) for x in coefficients), 'zero control line')
    return dict(base=base, slope=slope, chain_slot=split, chain_multiplier=24,
                original_chain_edges=list(chains[split].edges),
                determinant_evaluations=26*25, line_values_sha256=digest(coefficients),
                first_value=coefficients[0], last_value=coefficients[-1])


def verify(record):
    receipt = check(record)
    receipt.update({k: record[k] for k in ('original_edges', 'sources', 'core_edges',
                                          'q', 'denominator', 'primes', 'modulus')})
    receipt.update({k: record['certificate'][k] for k in
                    ('coefficient_bound', 'linear_minor_prefactor',
                     'linear_minor_coefficients_sha256')})
    receipt.update(record_sha256=digest(record), terms_sha256=digest(record['terms']),
                   max_abs_integer=str(max(abs(int(x)) for _,x in record['terms'])),
                   proper_cyclic_face_minimum_margins=all_cuts(record),
                   integer_determinant_line=integer_line(record))
    return receipt


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--threads', type=int, default=2)
    parser.add_argument('--verify-archives', action='store_true')
    parser.add_argument('--write-receipt', action='store_true')
    args = parser.parse_args()
    args.output.mkdir(exist_ok=True, parents=True)
    path = HERE / 'original_57_61.json'
    stored = None if args.write_receipt else json.loads(path.read_text())
    receipts = {}
    for index in (57, 61):
        target = args.output / f'case_{index:03}_polynomial.json.gz'
        if args.verify_archives:
            record = json.loads(gzip.decompress(target.read_bytes()))
        else:
            record = reconstruct(index, threads=args.threads)
        require(record['index'] == index, 'historical index')
        row = verify(record)
        receipts[str(index)] = row
        if stored is not None:
            require(row == stored[str(index)], ('receipt mismatch', index))
        if not args.verify_archives:
            if target.exists():
                require(json.loads(gzip.decompress(target.read_bytes())) == record,
                        ('existing archive mismatch', index))
            else:
                payload = json.dumps(record, separators=(',', ':')).encode()
                target.write_bytes(gzip.compress(payload, compresslevel=3, mtime=0))
        print(index, len(record['terms']), row['record_sha256'], flush=True)
        del record
    if args.write_receipt:
        path.write_text(json.dumps(receipts, indent=2, sort_keys=True)+'\n')


if __name__ == '__main__':
    main()
