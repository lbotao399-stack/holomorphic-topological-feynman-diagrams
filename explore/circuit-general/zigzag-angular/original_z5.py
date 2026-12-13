"""Historic Z5 inputs. Reconstruct with --output /tmp, or pass --verify-archives.

Every graph is tested against the current historical-source census, complete
modular reconstruction controls, independent rational fibre evaluations,
grounded Laplacian points and a 650-determinant affine-line identity.
"""
from argparse import ArgumentParser
from itertools import combinations
from pathlib import Path
import gzip
import json
import sys

import networkx as nx
import numpy as np

HERE = Path(__file__).resolve().parent
SCALAR = HERE.parent / 'missing-core-scalar-20261209'
sys.path.insert(0, str(HERE.parent / 'three-stars'))
from original_57_61 import digest, integer_line, require
from complete_cases import check, reconstruct


def all_cuts(edges, powers):
    """Count cyclic subsets by minimum strict margin over every power vector."""
    counts = {}
    for size in range(3, len(edges)):
        for subset in combinations(range(len(edges)), size):
            graph = nx.Graph(edges[i] for i in subset)
            cycles = size - len(graph) + nx.number_connected_components(graph)
            if cycles:
                margin = int(np.min(sum(powers[i] for i in subset))) - 7*cycles
                require(margin > 0, ('divergent proper face', subset))
                key = str(margin)
                counts[key] = counts.get(key, 0)+1
    return counts


def verify(record):
    receipt = check(record)
    skeleton, = (s['edges'] for s in json.loads(
        (HERE.parent / 'fiveloop/skel5.json').read_text()) if s['name'] == 'Z5')
    edges = record['core_edges']
    require(len(edges) == 10 and nx.is_isomorphic(nx.Graph(edges), nx.Graph(skeleton)),
            'Unexpected core')
    powers = np.asarray([term[0] for term in record['terms']], dtype=np.int16).T.copy()
    require(record['q'] == 7 and 0 < np.min(powers) and np.max(powers) < 7 and
            np.all(powers.sum(axis=0) == 35), 'Invalid scalar power vector')
    receipt.update({k: record[k] for k in ('original_edges', 'sources', 'core_edges',
                                          'q', 'denominator', 'primes', 'modulus')})
    receipt.update({k: record['certificate'][k] for k in
                    ('coefficient_bound', 'linear_minor_prefactor',
                     'linear_minor_coefficients_sha256')})
    receipt.update(record_sha256=digest(record), terms_sha256=digest(record['terms']),
                   max_abs_integer=str(max(abs(int(x)) for _, x in record['terms'])),
                   proper_cyclic_face_minimum_margins=all_cuts(edges, powers),
                   integer_determinant_line=integer_line(record))
    return receipt


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--threads', type=int, default=1)
    parser.add_argument('--verify-archives', action='store_true')
    parser.add_argument('--write-receipt', action='store_true')
    args = parser.parse_args()
    args.output.mkdir(exist_ok=True, parents=True)
    path = HERE / 'original_z5.json'
    stored = None if args.write_receipt else json.loads(path.read_text())
    receipts = {}
    for index in (49, 51, 53, 54, 58):
        base = SCALAR if index == 49 else args.output
        target = base / f'case_{index:03}_polynomial.json.gz'
        if args.verify_archives:
            record = json.loads(gzip.decompress(target.read_bytes()))
        else:
            record = reconstruct(index, threads=args.threads)
        require(record['index'] == index, 'Historical index')
        receipt = verify(record)
        receipts[str(index)] = receipt
        if stored is not None:
            require(receipt == stored[str(index)], ('Receipt mismatch', index))
        if not args.verify_archives:
            if index == 49 or target.exists():
                previous = json.loads(gzip.decompress(target.read_bytes()))
                previous.pop('seconds', None)
                require(previous == record, ('Existing archive mismatch', index))
            else:
                payload = json.dumps(record, separators=(',', ':')).encode()
                target.write_bytes(gzip.compress(payload, compresslevel=3, mtime=0))
        print(index, len(record['terms']), receipt['record_sha256'], flush=True)
        del record
    if args.write_receipt:
        path.write_text(json.dumps(receipts, indent=2, sort_keys=True)+'\n')


if __name__ == '__main__':
    main()
