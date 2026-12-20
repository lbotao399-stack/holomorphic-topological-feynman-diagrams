#!/usr/bin/env python3
"""Exact adjacent-source Jacobi row identities with acyclic compression."""
from k5_q15_geometry import enumeration,orbit,converges,INC,POS

from collections import Counter
from itertools import combinations
from time import monotonic
from hashlib import sha256
import k5_q7 as base
E=tuple(combinations(range(5),2));T=[tuple(j for j in range(10) if j not in C) for C in base.COTREES]
def rel(r,i):
    assert r!=i
    a=POS[tuple(sorted((r,i)))]
    # Coefficients of 2*Psi - 2*G_ri - sum_j G_ij
    # minus the signed neighbor-source terms.
    pieces=[(None,None,None,2),(a,None,None,-2)]
    for j in range(5):
        if j in (r,i):continue
        e=POS[tuple(sorted((i,j)))];b=POS[tuple(sorted((r,j)))]
        pieces.extend([(e,None,None,-1),(a,e,a,-1),(b,e,b,1)])
    return pieces
def verify_rel():
    for r in range(5):
        for i in range(5):
            if i==r:continue
            P=Counter()
            for mark,add,sub,sgn in rel(r,i):
                for t in T:
                    if mark is not None and mark not in t:continue
                    q=[int(j in t) for j in range(10)]
                    if add is not None:q[add]+=1;q[sub]-=1
                    P[tuple(q)]+=sgn
            assert not any(P.values())
    print("twenty exact Jacobi identities checked as integer monomial counters",flush=True)

def good(x,n):return all(0<u<=n//2 for u in x) and converges(x,n)
def shift(a,e,sp):
    x=list(a);x[e]-=1;x[sp]+=1;return tuple(x)
def safe(a,n,r,i):
    for g,e,f,c in rel(r,i):
        if e is not None and not good(shift(a,e,f),n):return False
    return True
def check_projected(a,n,r,i):
    P=Counter()
    for mark,ad,su,sgn in rel(r,i):
        v=a if ad is None else shift(a,ad,su)
        for t in T:
            if mark is not None and mark not in t:continue
            x=tuple(u+(j not in t) for j,u in enumerate(v))
            if all(sum(x[e] for e in S)>n+2 for S in INC):
                P[orbit(x)]+=sgn
    assert not any(P.values())
verify_rel()
for n in (13,17):
    start=monotonic();D=Counter();parts=Counter();h=sha256();examples={};tested=0
    for a,label in sorted(enumeration(n).items()):
        if label!=120:continue
        d=tuple(sum(a[j] for j in grp)-n for grp in INC)
        if min(d)<=0:continue
        r=max(range(5),key=lambda i:(d[i],-i))
        J=tuple(i for i in range(5) if i!=r and safe(a,n,r,i))
        D[len(J)]+=1
        g=min(3,len(J))
        if g:
            parts[tuple(sorted(d))]+=g
            examples.setdefault(len(J),(a,r,J))
            if tested<30:
                for i in J:check_projected(a,n,r,i)
                tested+=1
        h.update((''.join(map(str,a))+'\t'+str(r)+'\t'+','.join(map(str,J))+'\n').encode())
    print("Jacobi",n+2,"generic positive-lower sources",sum(D.values()),"valid equations distribution",sorted(D.items()),
          "safe tag savings",sum(min(3,k)*v for k,v in D.items()),"tested source controls",tested,
          "manifest sha",h.hexdigest(),"seconds",round(monotonic()-start,2),flush=True)
    print("examples",examples,flush=True)
