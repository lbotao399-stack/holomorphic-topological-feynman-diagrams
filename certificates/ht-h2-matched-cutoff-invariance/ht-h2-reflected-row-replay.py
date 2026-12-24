"""Pinned literal verification of simultaneous split-cube reflection."""
import hashlib
from pathlib import Path
import sys

raw = Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest() == '9b59041716ee799325247f7e348585701ac9048d8d49357ddce509d3879bab75'
rows = [tuple(map(int, line.split())) for line in raw.decode('ascii').splitlines()[1:]]
lookup = {row[:-1]: row[-1] for row in rows}
assert len(rows) == len(lookup) == 15842
for i,j,k,l,m,n,p,q,r,s,c in rows:
    assert lookup[l,m,n,i,j,k,q,p,r,s] == c
print('PASS: all 15842 signed rows are even under simultaneous split complement')
