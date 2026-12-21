#!/usr/bin/env python3
"""Exact content compare of two definite production directories, ignoring only wall-clock row timings."""
import hashlib,json,sys,itertools
from pathlib import Path
def records(path):
    for l in open(path,encoding='utf8'):
        d=json.loads(l)
        if 'index' in d:
            d.pop('ms')
            d.pop('bms')
        yield json.dumps(d,sort_keys=True,separators=(',',':')).encode('ascii')+b'\n'
for i,n in [(0,7321),(1,7320)]:
    f=f'shard{i}.jsonl'
    h=hashlib.sha256(); count=0
    a=records(Path(sys.argv[1])/f)
    other=records(Path(sys.argv[2])/f) if len(sys.argv)>2 else None
    for x,y in itertools.zip_longest(a,other) if other is not None else ((x,x) for x in a):
        assert x is not None and x==y,(f,count)
        h.update(x); count+=1
    assert count==n+1
    print(f,count-1,h.hexdigest())
