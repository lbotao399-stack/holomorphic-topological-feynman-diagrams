#!/usr/bin/env python3
"""Exact source-stabilizer local incidence ranks; no global factor."""
from k5_q15_geometry import enumeration,INC

from collections import Counter
from functools import lru_cache
from itertools import combinations
from math import gcd
from time import monotonic
from hashlib import sha256
import k5_q7 as base
ED=tuple(combinations(range(5),2));ID=tuple(range(10));start=monotonic()
TD={}
for C in base.COTREES:
    T=frozenset(j for j in range(10) if j not in C)
    d=tuple(sum(i in ED[j] for j in T) for i in range(5));TD[T]=d
def independent(R):
    B={};lo=[]
    for i,r in enumerate(R):
        x={j:v for j,v in enumerate(r) if v}
        while x:
            j=min(x)
            if j not in B:
                g=gcd(*x.values());x={k:v//g for k,v in x.items()}
                B[j]=x;lo.append(i);break
            b=B[j];v=x[j];w=b[j]
            x={k:w*x.get(k,0)-v*b.get(k,0) for k in x.keys()|b.keys()}
            x={k:s for k,s in x.items() if s}
            if x:
                g=gcd(*x.values());x={k:s//g for k,s in x.items()}
    return tuple(lo)
@lru_cache(None)
def model(d,G):
    live={T for T,D in TD.items() if all(u+2>v for u,v in zip(d,D))}
    A=set(live);orbits=[]
    while A:
        a=min(A,key=lambda V:tuple(sorted(V)))
        O={frozenset(j for j in range(10) if p[j] in a) for p in G}
        assert O<=A
        A-=O;orbits.append(O)
    M=[tuple(sum(j not in t for t in o) for o in orbits) for j in range(10)]
    K=independent(M)
    assert len(K)<=(10 if not d.count(0) else 9 if d.count(0)==1 else 7)
    return len(live),len(orbits),K
for n in (15,19):
    L=enumeration(n-2);ct=Counter();dp=Counter();gauge=Counter()
    new=0;wide=0;hash_=sha256()
    for a,label in sorted(L.items()):
        d=tuple(sum(a[e] for e in G)-(n-2) for G in INC)
        if min(d)<0:continue
        d=tuple(min(3,u) for u in d)
        if label==120:G=(ID,);d=tuple(sorted(d))
        else:
            G=tuple(sorted(p for p in base.AUTOS if tuple(a[i] for i in p)==a))
            assert len(G)*label==120
        w,orb,K=model(d,G)
        r=len(K);ct[d.count(0),r]+=1;dp[len(G),r]+=1
        gauge[w-orb]+=1;new+=r
        wide+=(10,9,7)[d.count(0)]
        # Sorted deficits may permute actual mark identities for asymmetric
        # sources. Therefore hash only rank, not an untransported tag set.
        hash_.update((''.join(map(str,a))+'\t'+str(r)+'\n').encode())
    print("local source orbits",n,"fixed tags",wide,"stabilizer incidence tags",new,"saved",wide-new,
          "weighted by zeros",sorted(ct.items()),"weighted by stabilizer",sorted(dp.items()),
          "source rank hash",hash_.hexdigest(),"seconds",round(monotonic()-start,2),flush=True)
