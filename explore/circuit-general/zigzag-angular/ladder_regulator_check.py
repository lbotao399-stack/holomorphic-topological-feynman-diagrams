"""Recheck all eight ladder products by real Euler integration and scalar calibration."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import islice
from pathlib import Path
import gzip
import json

import multiply
import paired
from ladder_regulator import equations
from regulator import Calibration, Q, add_multiple

HERE = Path(__file__).resolve().parent
ZIGZAGS = (49, 51, 53, 54, 58)
PAIRS = (66, 67, 68)
THREE = {'Z5': 74, 'V7_3': 65, 'V7_0': 64, 'V7_2': 52}
FOUR = {'V7_3': (6,), 'V7_0': (2, 4), 'V7_2': (7, 9)}


def require(ok, detail):
    if not ok:
        raise ArithmeticError(detail)


def digest(data):
    return sha256(json.dumps(data, sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def strings(mapping):
    return {key: str(x) for key, x in mapping.items()}


def backend(core):
    return paired if core in ('V7_0', 'V7_2') else multiply


def calibrate():
    bank = Calibration()
    originals = {'gamma': {(0, 0, 1, 1): Q(1), (0, 0, 0, 2): Q(1),
                           (0, 0, 0, 1): Q(1), (0, 0, 0, 0): Q(-2)}}
    tables = {}
    for q, listing in ((3, THREE), (4, FOUR)):
        for core, choice in listing.items():
            wanted = tuple(range(choice)) if q == 3 else choice
            rows = backend(core).reference(q, core)
            if q == 4:
                rows = islice(rows, max(wanted)+1)
            blocks = []
            for block in rows:
                index = block['index']
                if q == 4 and index not in wanted:
                    continue
                blocks.append([index, block['alpha'], block['expect']])
                coeffs = equations(block['rows'])
                require(0 in coeffs, (core, q, index, 'Missing finite part'))
                for power, row in coeffs.items():
                    label = f'{core}.{q}.{index}.{power}'
                    originals[label] = row
                    bank.insert(label, row, {} if power < 0 else block['expect'])
            require(tuple(b[0] for b in blocks) == wanted, (core, q, 'Wrong reference list'))
            tables[f'{core}.{q}'] = dict(references=len(blocks), sha256=digest(blocks),
                                        cumulative_rank=len(bank.rows))
            print(core, q, len(blocks), 'references, rank', len(bank.rows), flush=True)
    require(len(bank.rows) == 125, 'Expected 125 calibration pivots')
    return bank, originals, tables


def load_plane(directory, cache, record):
    i = record['index']
    if cache:
        path = cache / f'plane{i}.json'
        rows = (json.loads(path.read_text()) if path.exists()
                else json.loads(gzip.decompress(path.with_suffix('.json.gz').read_bytes())))
    else:
        source = directory if i != 49 else HERE.parent / 'missing-core-scalar-20261209'
        path = source / f'case_{i:03}_polynomial.json.gz'
        raw = json.loads(gzip.decompress(path.read_bytes()))
        require(raw['index'] == i and raw['q'] == 7 and len(raw['terms']) == record['scalar_terms']
                and digest(raw) == record['record_sha256'], (i, 'Wrong archive'))
        rows = backend(record.get('core', 'Z5')).from_record(raw)
    require(len(rows) == record['plane_rows'] and digest(sorted(rows)) == record['plane_sha256'],
            (i, 'Plane polynomial mismatch'))
    return rows


def verify(directory, cache):
    bank, originals, tables = calibrate()
    records = json.loads((HERE/'z5.json').read_text())['cases']
    records.extend(json.loads((HERE/f'case_{i}.json').read_text()) for i in PAIRS)
    require(tuple(r['index'] for r in records) == ZIGZAGS+PAIRS, 'Unexpected historical indices')
    results = {}
    for record in records:
        i = record['index']
        rows = load_plane(directory, cache, record)
        witnesses = {}
        finite = None
        for power, row in equations(rows).items():
            residual, proof = bank.clear(row)
            require(not residual, (i, power, 'Uncalibrated moment', residual))
            # Verify the identity in the free vector space on moment
            # coefficients against the inputs before row reduction.
            direct = {}
            for label, c in proof.items():
                if i in ZIGZAGS:
                    require(label == 'gamma' or label.startswith(('Z5.3.', 'V7_3.3.')),
                            (i, 'Extra reference used', label))
                add_multiple(direct, originals[label], c)
            require(direct == row, (i, power, 'Invalid identity'))
            value = bank.evaluate(proof)
            if power < 0:
                require(not value, (i, power, 'Uncancelled pole', value))
            else:
                finite = strings(value)
            witnesses[str(power)] = strings(proof)
        require(finite == record['channels'], (i, 'Different channels', finite, record['channels']))
        results[str(i)] = dict(plane_rows=len(rows), plane_sha256=record['plane_sha256'],
                               channels=finite, witnesses=witnesses)
        print(i, finite, flush=True)
    return dict(tables=tables, equations=len(originals), rank=len(bank.rows), cases=results)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--directory', type=Path, default=Path('/tmp'),
                        help='Directory of regenerated scalar archives')
    parser.add_argument('--plane-cache', type=Path,
                        help='Instead read planeNN.json or planeNN.json.gz and verify its hash')
    parser.add_argument('--write', action='store_true', help='Regenerate the ladder receipt')
    args = parser.parse_args()
    result = verify(args.directory, args.plane_cache)
    path = HERE/'ladder_regulator.json'
    if args.write:
        path.write_text(json.dumps(result, sort_keys=True, indent=2)+'\n')
    else:
        require(result == json.loads(path.read_text()), 'Receipt mismatch')
    print(path.name, 'verified')


if __name__ == '__main__':
    main()
