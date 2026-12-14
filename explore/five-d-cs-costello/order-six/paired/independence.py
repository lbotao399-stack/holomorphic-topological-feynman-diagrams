"""Finite-field lower bounds on the rank of the antipodal density functions."""
from collections import defaultdict,Counter
from hashlib import sha256
from io import StringIO
from pathlib import Path
import json
import subprocess
import sys
from tempfile import TemporaryDirectory
from flint import nmod_mat
from contacts import HERE,BASE,load,source,key
sys.path.insert(0,str(BASE/'color-spans'))
from verify import setup,times,PRIME

DRAWS=3


def test():
    arc=load('paired/contacts.json')
    stream=(HERE/'pending.jsonl').read_bytes()
    assert sha256(stream).hexdigest()==arc['ordinary_sha256']
    entries=defaultdict(list)
    for i,p,terms in list(map(json.loads,stream.splitlines()))+arc['mixed_modes']:
        assert tuple(p)==source(key(p))
        entries[i].append(key(p)-1)
    wire=StringIO()
    print(DRAWS,file=wire)
    for i in range(1,4):
        print(*source(i),file=wire)
    for i in sorted(entries):
        print(i,file=wire)
        _,cycles,flows=setup(i)
        for z in cycles+flows:
            print(*z,file=wire)
        for j in range(DRAWS):
            print(*times(i,j),file=wire)
    src=(BASE/'color-spans/values.cpp').read_text()
    src=src.replace('perms[12][4]','perms[3][4]').replace(
        '{{1,0},{0,1},{1,1},{-2,-2}}','{{1,0},{-1,0},{0,1},{0,-1}}')
    assert 'perms[3][4]' in src and '{0,-1}' in src
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'check'
        subprocess.run(['g++','-O3','-std=c++17','-xc++','-','-o',exe],input=src,text=True,check=True)
        out=subprocess.run([exe],input=wire.getvalue(),text=True,capture_output=True,check=True).stdout
    values=iter(out.splitlines())
    hist=Counter()
    exceptions={}
    for i in sorted(entries):
        matrix=[]
        for j in range(DRAWS):
            h,r,*v=map(int,next(values).split())
            assert (i,j)==(h,r) and len(v)==3
            matrix.append([v[a] for a in entries[i]])
        rank=nmod_mat(matrix,PRIME).rank()
        hist[len(entries[i]),rank]+=1
        if rank!=len(entries[i]):
            exceptions[i]=matrix
    assert next(values,None) is None and not exceptions
    return dict(prime=PRIME,samples=DRAWS,graphs=len(entries),labels=sum(map(len,entries.values())),
                dimensions=[[u,v,hist[u,v]] for u,v in sorted(hist)],
                result_hash=sha256(out.encode()).hexdigest(),exceptions=exceptions)


if __name__=='__main__':
    print(json.dumps(test(),indent=2))
