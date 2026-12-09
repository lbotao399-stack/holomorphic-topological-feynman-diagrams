"""Read-only complete mathematical replay of all 419 new historical cases.

The default reruns every case and compares full_replay.json.  --write saves
that receipt only; it never rewrites a case.  --watch permits an ongoing
generation run, while --resume reuses only unchanged records and inputs
from an earlier successful partial receipt of this same replay.
"""
from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
import sys
import time

import complete
import joint_denominator  # Include the lazily selected certificate in input hashes.

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def input_hashes():
    paths = {Path(__file__).resolve()}
    for module in tuple(sys.modules.values()):
        filename = getattr(module, '__file__', None)
        if not filename:
            continue
        path = Path(filename).resolve()
        if path.is_relative_to(ROOT) and path.is_file():
            paths.add(path)
    # The scalar sampler is compiled from its original C++ source.
    for directory in {path.parent for path in paths}:
        paths.update(directory.glob('*.cpp'))
    paths.update(HERE.parent / 'fiveloop' / name for name in (
        'enum_d3.json', 'd3_sp_twistor.jsonl', 'run_d2.jsonl', 'run_d2_w2.jsonl'))
    paths.add(HERE.parent / 'fiveloop/source_rank/density_certificates.jsonl')
    return {str(path.relative_to(ROOT)): digest(path) for path in sorted(paths)}


def record_file_hashes(index):
    path = HERE / 'cases' / f'case_{index:03}.json'
    return {'case_json_sha256': digest(path),
            'integer_archive_sha256': digest(path.with_suffix('.txt.gz'))}


def receipt(inputs, expected, records):
    return {
        'schema': 'complete_original_case_replay_v1',
        'historical_total': 555,
        'previously_complete': 136,
        'expected_new_cases': len(expected),
        'replayed_new_cases': len(records),
        'complete': set(records) == expected,
        'all_full_case_receipts_equal': True,
        'input_sha256': inputs,
        'full_coefficient_slots': sum(row['interpolation_nodes'] for row in records.values()),
        'nonzero_coefficients': sum(row['nonzero_coefficients'] for row in records.values()),
        'cases': [records[index] for index in sorted(records)],
    }


def write_receipt(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + '.tmp')
    temporary.write_text(json.dumps(value, indent=2) + '\n')
    temporary.replace(path)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    parser.add_argument('--watch', action='store_true')
    parser.add_argument('--resume', action='store_true')
    parser.add_argument('--receipt', type=Path, default=HERE / 'full_replay.json')
    args = parser.parse_args()
    if (args.watch or args.resume) and not args.write:
        parser.error('--watch and --resume require --write for a durable partial receipt')
    original, previous = complete.census()
    expected = set(range(len(original))) - previous
    assert len(expected) == 419
    cases = {index: (graph, sources) for family, index, graph, sources
             in complete.input_cases() if family == 'twistor'}
    inputs = input_hashes()
    records = {}
    if args.resume and args.receipt.exists():
        old = json.loads(args.receipt.read_text())
        if old['input_sha256'] != inputs:
            raise ArithmeticError('The read-only replay inputs changed since its partial receipt.')
        for row in old['cases']:
            index = row['index']
            if index in records or index not in expected:
                raise ArithmeticError('A prior replay case is duplicated or outside the original census.')
            if any(row[key] != value for key, value in record_file_hashes(index).items()):
                raise ArithmeticError('An already replayed case changed.')
            records[index] = row
        if receipt(inputs, expected, records) != old:
            raise ArithmeticError('The partial replay receipt is internally inconsistent.')

    while set(records) != expected:
        available = [index for index in sorted(expected - records.keys())
                     if (HERE / 'cases' / f'case_{index:03}.json').exists()]
        if not available:
            if not args.watch:
                raise ArithmeticError(f'The archive is incomplete: {len(records)}/419 new cases.')
            time.sleep(10)
            continue
        for index in available:
            before = record_file_hashes(index)
            print(f'Replaying original graph {index}', flush=True)
            value = complete.case(index, *cases[index], recompute=False, threads=1)
            after = record_file_hashes(index)
            if before != after:
                raise ArithmeticError('A case changed during its read-only replay.')
            records[index] = {
                'index': index, 'core': value['core'], **after,
                'integer_sha256': value['integer_sha256'],
                'interpolation_nodes': value['interpolation_nodes'],
                'nonzero_coefficients': value['nonzero_coefficients'],
                'full_case_receipt_equal': True,
            }
            if input_hashes() != inputs:
                raise ArithmeticError('An original replay implementation or input changed.')
            if args.write:
                write_receipt(args.receipt, receipt(inputs, expected, records))
            print(f'Full mathematical replay: {len(records)}/419 new cases.', flush=True)
    result = receipt(inputs, expected, records)
    if not args.write and result != json.loads(args.receipt.read_text()):
        raise ArithmeticError('The complete read-only replay differs from its archived receipt.')
    print('All 419 new original case receipts agree exactly.', flush=True)


if __name__ == '__main__':
    main()
