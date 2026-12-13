"""Rebuild the exact three historical kernel certificates, or the separate scalar checks."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import gzip
import json

from flint import fmpq as Q

from combine import from_record
from reference import reference
from regulator import Calibration, add_multiple, equations, reduce_moments

HERE = Path(__file__).resolve().parent


def require(condition, detail):
    if not condition:
        raise ArithmeticError(detail)


def digest(data):
    return sha256(json.dumps(data, sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def strings(row):
    return {key: str(x) for key, x in row.items()}


def calibrate():
    calibration = Calibration()
    blocks = list(reference(3))
    require(len(blocks) == 18, 'Expected all eighteen reference periods')
    for block in blocks:
        calibration.reference(block)
    require(len(calibration.rows) == 25, 'Unexpected number of calibration pivots')
    return calibration, blocks


def evaluate(directory):
    bank, blocks = calibrate()
    # Recreate the *original*, unreduced equations for direct verification
    # of the witnesses without relying on the pivot representation.
    originals = {'gamma': {(0, 0, 1, 1): Q(1), (0, 0, 0, 2): Q(1),
                           (0, 0, 0, 1): Q(1), (0, 0, 0, 0): Q(-2)}}
    for block in blocks:
        for degree, row in equations(reduce_moments(3, block['terms'])).items():
            originals[f"q3.{block['index']}.{degree}"] = row
    info = json.loads((HERE / 'original_57_61.json').read_text())
    completed = {}
    for index in (57, 61, 65):
        base = HERE.parent / 'missing-core-scalar-20261209' if index == 65 else directory
        path = base / f'case_{index:03}_polynomial.json.gz'
        raw = json.loads(gzip.decompress(path.read_bytes()))
        require(raw['index'] == index and raw['q'] == 7, 'Unexpected original graph')
        record_hash = digest(raw)
        if index != 65:
            require(record_hash == info[str(index)]['record_sha256'], 'Changed input archive')
        terms = from_record(raw)
        moments = reduce_moments(7, terms)
        rows = equations(moments)
        witness, result = {}, None
        require(list(rows) == [-4, -3, -2, -1, 0], 'Unexpected Laurent range')
        for power, row in rows.items():
            residual, proof = bank.clear(row)
            require(not residual, ('Undetermined coefficients', residual))
            direct = {}
            for source, coefficient in proof.items():
                add_multiple(direct, originals[source], coefficient)
            require(direct == row, ('Incomplete witness', power))
            value = bank.evaluate(proof)
            if power < 0:
                require(not value, ('Regulator pole', power, value))
            else:
                result = strings(value)
            witness[str(power)] = strings(proof)
        completed[str(index)] = dict(
            original_sha256=record_hash, original_terms=len(raw['terms']),
            combined_terms=len(terms), combined_sha256=digest(sorted(terms)),
            reduced_coefficients=len(moments),
            moment_orders={','.join(map(str, key)): [p.degree(), q.degree()]
                           for key, (p, q) in moments.items()},
            laurent_witnesses=witness, value=result)
        print(index, result, flush=True)
    return dict(calibration_rank=len(bank.rows), calibration_equations=len(originals),
                q3_sha256=digest([{k: v for k, v in block.items() if k != 'terms'}
                                  for block in blocks]), cases=completed)


def controls():
    bank, _ = calibrate()
    receipts = {}
    for q, count in ((2, 1), (4, 429)):
        rows = []
        for block in reference(q):
            expected = {'z3*z3': '36'} if q == 2 else block['expect']
            result, _ = bank.solve(q, block['terms'])
            require(result == {k: Q(v) for k, v in expected.items() if Q(v)},
                    ('Reference mismatch', q, block['index']))
            rows.append([block['alpha'], strings(result)])
            if len(rows) % 100 == 0:
                print(q, len(rows), flush=True)
        require(len(rows) == count, ('Incomplete table', q))
        receipts[str(q)] = dict(checked=count, sha256=digest(rows))
    return receipts


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--directory', type=Path, default=Path('/tmp'),
                        help='Directory containing the original 57 and 61 archives')
    parser.add_argument('--controls', action='store_true', help='Run scalar tests only')
    parser.add_argument('--write', action='store_true', help='Regenerate the selected receipt')
    args = parser.parse_args()
    path = HERE / ('regulator_controls.json' if args.controls else 'regulator.json')
    receipt = controls() if args.controls else evaluate(args.directory)
    if args.write:
        path.write_text(json.dumps(receipt, indent=2, sort_keys=True)+'\n')
    else:
        require(receipt == json.loads(path.read_text()), 'Receipt mismatch')
    print(path.name, 'verified')


if __name__ == '__main__':
    main()
