"""Merge seventeen already sorted exact q=19/2 K5 TSV strata."""
import argparse, gzip, hashlib, heapq
from pathlib import Path

def rows(p, record):
    want, sha = record
    n = 0
    last = b''
    H = hashlib.sha256()
    with p.open('rb') as f:
        for line in f:
            key = line.split(b'\t', 1)[0]
            assert len(key) == 10 and key.isdigit() and key > last and line.endswith(b'\n'), (p, key)
            assert line.count(b'\t') == 2
            H.update(line); n += 1; last = key
            yield key, line
    assert n == want and H.hexdigest() == sha, (p, n, H.hexdigest())

def main(a):
    f = a.manifest.read_text('ascii').splitlines()
    manifest = {i: (int(n), sha) for i,n,sha in [s.split('\t') for s in f[1:]]}
    assert list(manifest) == ['positive'] + [str(i) for i in range(16)]
    files = [a.positive, a.depth0, a.depth1, a.depth2] + [a.deep / f'depth{i}.tsv' for i in range(3,16)]
    H = hashlib.sha256()
    n = size = 0
    last = b''
    with a.output.open('xb') as raw:
        with gzip.GzipFile(filename='', fileobj=raw, mode='wb', compresslevel=6, mtime=0) as out:
            for key, line in heapq.merge(*(rows(p,v) for p,v in zip(files, manifest.values())), key=lambda item:item[0]):
                assert key > last, ('overlapping stratum or out-of-order row', key)
                out.write(line); H.update(line); n += 1; size += len(line); last = key
    assert n == 571982
    print('complete canonical ASCII TSV', n, size, H.hexdigest())
    with a.output.open('rb') as inp:
        print('deterministic gzip', a.output.stat().st_size, hashlib.file_digest(inp,'sha256').hexdigest())

if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for x in ('manifest','positive','depth0','depth1','depth2','deep','output'):
        p.add_argument(x,type=Path)
    main(p.parse_args())
