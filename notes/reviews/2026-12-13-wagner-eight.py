"""Independent original-label and real Euler checks on eight further Wagner integrals."""
import argparse
import importlib
import json
from pathlib import Path
from fractions import Fraction

from verify_20261213_bulk3_angular import DATA, check

audit = importlib.import_module('2026-12-13-wagner-cascade')
CASES = (321, 325, 326, 327, 328, 339, 371, 382)


def assemble(rows, cases=CASES):
    check([v['index'] for v in rows] == list(cases), 'Wagner set')
    for v in rows:
        i = v['index']
        x = json.loads((audit.base.WAGNER/f'{i}.json').read_text())
        check(DATA[i]['core']=='V8_4' and x['index']==i, i)
        check(x['channels']==v['channels'] and x['scalar_sha256']==v['original']['digest'], i)
        check(x['terminal_terms']==v['terminals']['terms'] and
              x['endpoint_terms']==v['terminals']['pairs'], i)
        check(x['endpoint_plane_sha256']==v['endpoints']['digest'] and
              x['products_sha256']==v['products']['digest'], i)
        check(x['sectors']==v['terminals']['counts'] and v['terminals']['triple_margin']>0, i)
        check(x['two_point']==v['two_point']['channels'], i)
        total = {}
        for sector in ('products', 'two_point', 'endpoints'):
            for k, value in v[sector]['channels'].items():
                total[k] = total.get(k, 0) + Fraction(value)
        check({k:str(value) for k,value in total.items() if value} == v['channels'], i)
        check(v['intervals']==json.loads(json.dumps(audit.base.path.distances([v]))), i)
    bounds = audit.base.path.distances(rows)
    return dict(rows=rows, bounds=bounds)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', type=Path)
    parser.add_argument('--resume', action='store_true', help='Reuse completed per-graph audit rows')
    parser.add_argument('--indices', nargs='+', type=int, default=CASES,
                        help='Audit a different list of original Wagner graph indices')
    args = parser.parse_args()
    check(len(set(args.indices))==len(args.indices), 'Repeated index')
    bank = None
    rows = []
    for i in args.indices:
        file = args.archive/f'{i}.verify.json'
        if not (args.resume and file.exists()):
            if bank is None:
                bank, _ = audit.calibration()
            v = audit.base.audit(i, args.archive, bank)
            v['intervals'] = audit.base.path.distances([v])
            temp = file.with_suffix('.tmp')
            temp.write_text(json.dumps(v, sort_keys=True, indent=1)+'\n')
            temp.replace(file)
        rows.append(json.loads(file.read_text()))
    print(json.dumps(assemble(rows, args.indices), sort_keys=True, indent=1))


if __name__ == '__main__':
    main()
