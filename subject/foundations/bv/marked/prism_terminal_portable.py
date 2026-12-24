"""Portable exact prism terminal moments from the oracle-free packed Wick bases.

Usage: python prism_portable.py BASES.b64 /path/to/pinned/explore/circuit-general/cores [max_a]
Default max_a=4 replays all four polynomial moments and the redundant t^8 moment.
The packed file is a single base64/zlib encoding of the canonical JSON basis rows.
"""
import base64, zlib, hashlib, json, sys
from pathlib import Path
from itertools import combinations, permutations
from fractions import Fraction as F
import numpy as np

BASE=13
m=5
E=((0,1),(0,2),(0,3),(1,2),(1,4),(2,5),(3,4),(3,5),(4,5))
expected=[
 (-F(58,63),F(17,180)),
 (-F(6394,8505),F(863,11340)),
 (-F(100118,155925),F(5783,89100)),
 (-F(316990,567567),F(10169,180180)),
 (-F(2999554,6081075),F(57731,1158300)),
]
expected_digests=[
 '9876a9d0bd9f566efc61c7eb185e1a2f5439606a4af2aef6b9afab4e4638c085',
 '5c4158f076f3e5d9eb95515118ed4555c235160f6e87df4b0a67b23640995736',
 '797e62dcd1bc23e603711425d87a6685ce94967c1f79467323cce18c65b9839b',
 '5b6ca14a332c83172eb021ebe90265a8b0999b022f241ac3b6ba6b5d9d0cf46b',
 'b7820ac4d9176eb0847ab61250011b6479482224352bb607149d54627612ba3f',
]
bs_hash='2b61d02886f89f63d7641fadba7bb3334aca4392de62431be6d402c2f68325d8'
raw=zlib.decompress(base64.b64decode(Path(sys.argv[1]).read_text()))
assert hashlib.sha256(raw).hexdigest()==bs_hash
corespath=Path(sys.argv[2]).resolve()
sys.path.insert(0,str(corespath))
import odd_three_point as solver
import cores,gutil
max_a=int(sys.argv[3]) if len(sys.argv)>3 else 4
assert 0<=max_a<=4
bs=json.loads(raw)
assert [len(x) for x in bs]==[395,5368,9063]
digits=np.array([BASE**i for i in range(9)],np.int64)
P=[]
for a,O in enumerate(bs):
   p=np.array([k for k,v in O],np.int64)
   v=np.array([v for k,v in O],np.int64)
   assert np.all(p.sum(axis=1)==18+4*a)
   P.append((p@digits,v))
U0=[]
for S in combinations(range(9),5):
    par=list(range(6))
    def get(x):
        while par[x]!=x:x=par[x]
        return x
    for j in S:
        a,b=map(get,E[j])
        if a==b:break
        par[a]=b
    else:
        if m in S:U0.append(sum(BASE**j for j in range(9) if j not in S))
U0=np.array(U0,np.int64)
def compress(x,a):
    s=np.argsort(x);x=x[s];a=a[s]
    j=np.r_[0,np.where(x[1:]!=x[:-1])[0]+1]
    z=np.add.reduceat(a,j);nz=z!=0
    return x[j][nz],z[nz]
def nrm(a):return sum(abs(int(y)) for y in a)
def grow(P):
    x,v=P
    assert nrm(v)*len(U0)<2**63
    assert all((x//b%BASE).max()+(U0//b%BASE).max()<BASE for b in digits)
    parts=[compress((x[None,:]+b[:,None]).ravel(),np.tile(v,len(b))) for b in np.array_split(U0,(len(U0)+7)//8)]
    return compress(np.concatenate([x for x,_ in parts]),np.concatenate([v for _,v in parts]))
oo=(0,1,3,6,7,8,2,4,5)
pp=list(combinations(range(3),2));perms=[]
for p in permutations(range(3)):
    marks=tuple(pp.index(tuple(sorted((p[i],p[j])))) for i,j in pp)
    for swap in (0,1):
        rr=tuple(p)+tuple(3+i for i in p)
        if swap:rr=rr[3:]+rr[:3]
        perms.append(rr+tuple(6+i for i in marks))
parts={}
for a0 in range(max_a+1):
    for k in tuple(parts):parts[k]=grow(parts[k])
    if a0<3:parts[a0]=P[a0]
    c=(1,2*a0,4*a0*(a0-1))
    assert sum(abs(c[k])*nrm(parts[k][1]) for k in parts)<2**63
    x,a=compress(np.concatenate([x for x,_ in parts.values()]),np.concatenate([c[k]*v for k,(_,v) in parts.items()]))
    K=(x[:,None]//digits[None,:])%BASE
    assert np.all(K.sum(axis=1)==18+4*a0) and K.min()>=1
    ck=json.dumps([[list(map(int,k)),int(v)] for k,v in sorted(zip(map(tuple,K),a))],separators=(',',':')).encode()
    assert hashlib.sha256(ck).hexdigest()==expected_digests[a0]
    K=K[:,oo]
    keys=(K[:,perms[0]]@digits)
    for p in perms[1:]:np.minimum(keys,K[:,p]@digits,out=keys)
    c,aa=compress(keys,a)
    q=F(9,2)+a0;ans=[F(0),F(0)]
    for nn,(x,v) in enumerate(zip(c,aa)):
        ps=tuple(int(x//b%BASE) for b in digits)
        assert gutil.convergent(cores.PRISM,ps,q),(a0,nn,ps)
        f=solver.integrate("prism",ps,q)
        for i in range(2):ans[i]+=int(v)*f[i]
    ans=tuple(-a/(2*a0+1) for a in ans)
    assert ans==expected[a0]
    print("EXACT_PORTABLE_MOMENT",a0,len(a),len(c),ans,flush=True)
