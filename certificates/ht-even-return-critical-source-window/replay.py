from collections import defaultdict
from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path
import json,sys
A=json.loads(Path(sys.argv[1]).read_text())
C=[[{k:F(v) for k,v in row.items()} for row in c] for c in A['rows']]
I={k:tuple(map(F,v)) for k,v in A['outwardPrimitiveIntervals'].items()}
from functools import cache
@cache
def mon(k,n,j,l,u):
    return sum(F(comb(k,h)*comb(j,h),comb(n,h))*l**(k-h)*(u-l)**h for h in range(min(k,j)+1))
def bound(terms,l,u):
    n=max(k for k,q,d in terms)
    S=[]
    for j in range(n+1):
        L=defaultdict(F)
        for k,p,d in terms:
            h=mon(k,n,j,l,u)*d
            for key,v in p.items():L[key]+=h*v
        b=[sorted((v*o,v*p)) for k,v in L.items() for o,p in [I[k]]]
        S.append(tuple(map(sum,zip(*b))) if b else (F(0),F(0)))
    return min(l for l,u in S),max(u for l,u in S)
R=[(k,c[0],F(1)) for k,c in enumerate(C)]
D=[(k-1,c[0],F(k)) for k,c in enumerate(C) if k]
D2=[(k-2,c[0],F(k*(k-1))) for k,c in enumerate(C) if k>=2]
S=[(k,c[1],F(1)) for k,c in enumerate(C) if len(c)>1]
T=S+[(j+2,c,d/12) for j,c,d in D2]
for tag,l,h,s,L,U in [
    ('lower','637/163840','649/163840',+1,'-.013769','-.011009'),
    ('upper','29749/8192','15827/4096',-1,'5.748098','26.385484')
]:
    l,h=F(l),F(h)
    assert max(s*q for q in bound(R,l,l))<0
    assert min(s*q for q in bound(R,h,h))>0
    slope=bound(D,l,h); axis=bound(T,l,h); source=bound(S,l,h); curvature=bound(D2,l,h)
    assert min(s*q for q in slope)>0 and axis[0]>0 and source[0]>0
    assert min(s*q for q in curvature)>0
    crit=[-a/b for a in axis for b in slope]
    assert F(L)<min(crit)<=max(crit)<F(U)
    print(tag,'critical raw interval',L,U,'and correction sign PASS')
