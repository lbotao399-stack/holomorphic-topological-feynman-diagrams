"""Complete historical zigzag integrals and exact lower-level scalar checks."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import gzip
import json

from flint import fmpq_mat

from integrate_z5 import integrate
from multiply import from_record, reference

HERE = Path(__file__).resolve().parent
IDS = (49,51,53,54,58)
CHANNELS = ('1','z3','z5','z3*z3','z7')


def digest(data):
    return sha256(json.dumps(data,sort_keys=True,separators=(',',':')).encode()).hexdigest()


def check(ok, name):
    if not ok:
        raise ArithmeticError(name)


def kernel(directory, i):
    case = json.loads((HERE/'original_z5.json').read_text())[str(i)]
    base = HERE.parent/'missing-core-scalar-20261209' if i==49 else directory
    record = json.loads(gzip.decompress((base/f'case_{i:03d}_polynomial.json.gz').read_bytes()))
    check(record['index']==i and digest(record)==case['record_sha256'], i)
    rows = list(from_record(record))
    result = dict(index=i, sources=record['sources'], record_sha256=case['record_sha256'],
                  scalar_terms=len(record['terms']), plane_rows=len(rows),
                  plane_sha256=digest(sorted(rows)))
    result['channels'] = integrate(rows,receipt=result)
    check(set(result['channels'])<=set(CHANNELS), "Unexpected channel")
    return result


def controls():
    result = {}
    for q, count in ((2,1),(3,74),(4,1956)):
        values = []
        for row in reference(q):
            value = integrate(row['rows'])
            check(value==row['expect'], (q,row['index'],value,row['expect']))
            values.append([row['alpha'],value])
        check(len(values)==count, q)
        result[q] = dict(orbits=count, values_sha256=digest(values))
        if q==3:
            matrix = fmpq_mat([[d.get(k,0) for k in CHANNELS] for _,d in values[:5]])
            check(str(matrix.det())=='18865/128', 'Five witnesses')
            result[q].update(ordered_channels=CHANNELS, witnesses=values[:5], determinant=str(matrix.det()))
    return result


if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--archives', type=Path, default=Path('/tmp'))
    parser.add_argument('--controls', action='store_true')
    args = parser.parse_args()
    print(json.dumps(controls() if args.controls else
                     dict(cases=[kernel(args.archives,i) for i in IDS]),indent=2))
