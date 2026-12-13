"""Replay a complete primitive sector using the original graph-classifying worker."""
from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'explore/five-d-cs-costello/order-six/quadratic'
sys.path.insert(0, str(BASE))
import calculate
import primitive


def verify(index):
    if not 11 <= index < 50:
        raise ValueError('A simple primitive graph is required.')

    archive_path = BASE / f'graph{index:02}.json'
    expected = json.loads(archive_path.read_text())
    checks = []

    def original(edges, grouped, worker):
        result, stats = worker.integrate(edges, '15/2', grouped)
        checks.append({'orbits': len(grouped), 'periods': {k: str(v) for k, v in result.items()}, 'stats': stats})
        return result, stats

    primitive.integrate = original
    with TemporaryDirectory() as work:
        binary = str(Path(work) / 'quadratic')
        subprocess.run(['g++', '-O3', '-std=c++17', '-fsanitize=signed-integer-overflow',
                        '-fno-sanitize-recover=all', str(BASE / 'quadratic.cpp'),
                        '-o', binary], check=True)
        worker = calculate._BulkPeriodWorker(timeout=1800)
        try:
            got = calculate.calculate(index, binary, worker)
        finally:
            worker.close()
    got = json.loads(json.dumps(got))
    for record in (expected, got):
        for entry in record['sectors']:
            entry.pop('stats')
    if got != expected or not checks:
        raise ArithmeticError('The original full scalar replay disagrees.')
    return {'graph': index, 'complete_graph_record_except_worker_stats_equal': True,
            'combined': got['combined'], 'checks': checks,
            'weighted_orbits': sum(check['orbits'] for check in checks),
            'archive_sha256': sha256(archive_path.read_bytes()).hexdigest()}


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('graph', type=int)
    args = parser.parse_args()
    print(json.dumps(verify(args.graph), indent=2, sort_keys=True))
