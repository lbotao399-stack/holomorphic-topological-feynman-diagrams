"""Reconstruct modular rank bounds in relative degree twelve from explicit tests."""
import json
from pathlib import Path
import subprocess
import sys


def compute(executable, subset=None):
    folder = Path(__file__).resolve().parent
    dims = {(r['n'],r['w']):r['quotient'] for r in
            json.loads((folder.parent / 'integrated.json').read_text())['rows']}
    for row in json.loads((folder / 'columns.json').read_text()):
        w = row['forms']
        if subset is not None and subset != w:
            continue
        n,m = row['tests'],row['trials']
        mask = int(row['mask'], 16)
        assert mask.bit_length() <= m
        ids = [str(i+1) for i in range(m) if mask & (1 << i)]
        out = subprocess.check_output([executable, str(7-w), str(n), str(m)],
                                      text=True, input=' '.join(ids)+'\n')
        r = int(out)
        assert 0 <= r <= min(n,len(ids))
        d = dims[7,w]
        a = dims[6,w]
        assert r+a == d
        yield dict(forms=w, columns=len(ids)+5*(w==5), tests=n, dimension=d, incoming=a,
                   outgoing=r)


if __name__ == '__main__':
    part = int(sys.argv[2]) if len(sys.argv)>2 else None
    for data in compute(sys.argv[1], part):
        print(json.dumps(data), flush=True)
