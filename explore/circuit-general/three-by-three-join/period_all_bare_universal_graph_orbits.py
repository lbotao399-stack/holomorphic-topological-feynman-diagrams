#!/usr/bin/env python3
"""Group the exact positive labelled sums for the bare universal moments."""
from itertools import permutations
from collections import Counter
from fractions import Fraction as F
from math import factorial,prod
import hashlib,json,sys

def weakcomp(total,n):
    if n==1:yield (total,)
    else:
        for a in range(total+1):
            for x in weakcomp(total-a,n-1):yield (a,)+x

def catalog(q):
    xs=tuple(weakcomp(q-2,3)); lookup={x:i for i,x in enumerate(xs)}
    perms=[tuple(lookup[tuple(x[j] for j in p)] for x in xs) for p in permutations(range(3))]
    leaves=2*q
    out=[]
    for v in weakcomp(leaves,len(xs)):
        orbit={tuple(v[j] for j in p) for p in perms}
        if v!=min(orbit):continue
        mult=factorial(leaves)//prod(factorial(g) for g in v)*len(orbit)
        W=F(mult,prod(prod(factorial(a) for a in x)**c for x,c in zip(xs,v)))
        out.append((v,mult,W))
    assert sum(r[1] for r in out)==len(xs)**leaves
    assert sum(r[2] for r in out)==F(3**(leaves*(q-2)),factorial(q-2)**leaves)
    return xs,out

for q in map(int,sys.argv[1:] or (2,3,4)):
    xs,T=catalog(q)
    norm=(-1)**q*factorial(2*q-2)*factorial(q-2)**(2*q)//2
    pin=json.dumps([xs,[(v,n,str(norm*w)) for v,n,w in T]],separators=(',',':'))
    if q==3:
        assert sorted(norm*w for v,n,w in T)==[-4320,-1080,-1080,-1080,-720,-432,-36]
    if q==4:assert len(T)==242
    print(q,len(T),sum(r[1] for r in T),hashlib.sha256(pin.encode()).hexdigest())
