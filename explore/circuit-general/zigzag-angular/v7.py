"""Verified original seven-vertex scalar contractions and complete level-three controls."""
from argparse import ArgumentParser
from pathlib import Path
import gzip
import json
import os

os.environ.setdefault('SV_WMAX', '9')
from integrate_z5 import integrate
from z5 import digest, check, HERE
import multiply

CORES = {67: "V7_3", 66: "V7_0", 68: "V7_2"}


def backend(i):
    if i == 67:
        return multiply
    import paired
    return paired


def finish(rows, i, metadata):
    rows = list(rows)
    metadata.update(plane_rows=len(rows), plane_sha256=digest(sorted(rows)))
    metadata['channels'] = integrate(rows, receipt=metadata, tangent=(i==67))
    return metadata


def kernel(directory, i):
    raw = json.loads(gzip.decompress((directory/f'case_{i:03d}_polynomial.json.gz').read_bytes()))
    case = json.loads((HERE/'original_v7.json').read_text())[str(i)]
    check(raw['index'] == i and digest(raw)==case['record_sha256'], i)
    metadata = dict(index=i, core=CORES[i], sources=raw['sources'],
                    record_sha256=case['record_sha256'], scalar_terms=len(raw['terms']))
    rows = backend(i).from_record(raw)
    del raw
    return finish(rows,i,metadata)


def controls(i):
    values = []
    for row in backend(i).reference(3,CORES[i]):
        result = integrate(row['rows'],tangent=(i==67))
        check(result == row['expect'], (i,row['index'],result,row['expect']))
        values.append([row['alpha'],result])
    check(len(values)=={67:65,66:64,68:52}[i], "Control orbits")
    return dict(index=i, core=CORES[i], orbits=len(values), values_sha256=digest(values))


if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('index', type=int, choices=sorted(CORES))
    parser.add_argument('--archives', type=Path, default=Path('/tmp'))
    parser.add_argument('--controls', action='store_true')
    args = parser.parse_args()
    result = controls(args.index) if args.controls else kernel(args.archives,args.index)
    print(json.dumps(result,indent=2))
