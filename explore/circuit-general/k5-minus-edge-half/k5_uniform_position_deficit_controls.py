#!/usr/bin/env python3
"""Finite controls for uniform strict-position bridge and saturated-cycle formula."""
from itertools import combinations, product
from collections import Counter
from math import comb
from k5_q15_geometry import POS,INC,orbit,converges
n0=19; source=(1,2,8,8,7,6,6,6,6,7); v,j=1,0
e=POS[tuple(sorted((v,j)))]
ops=tuple((POS[tuple(sorted((v,k)))],POS[tuple(sorted((j,k)))])
          for k in range(5) if k not in (v,j))
def d(a,n):return tuple(sum(a[e] for e in star)-n for star in INC)
for t in (0,1,2,3,20):
    n=n0+6*t
    a=tuple(x+2*t*(i!=e) for i,x in enumerate(source))
    assert d(a,n)==(0,1,2+2*t,8+2*t,8+2*t) and converges(a,n)
    split=[[],[]]
    for r,s in ops:
        for mode,u in enumerate((e,s)):
            b=list(a);b[r]-=1;b[u]+=1;b=tuple(b)
            assert converges(b,n)
            assert min(d(b,n))==(1 if mode==0 else 0)
            split[mode].append((orbit(b),(-1 if mode==0 else 1)*(n-2*a[u]-2)))
    A,B,C=(x for x,c in split[0])
    Q,P,R=(x for x,c in split[1])
    assert A!=B==C and P!=Q and P==R
    assert [c for x,c in split[0]]==[-(15+6*t)]*3
    assert [c for x,c in split[1]]==[13+2*t,1+2*t,1+2*t]
    assert -3*n+4*a[e]+2*sum(a[r] for r,s in ops)==-(15+6*t)
    print("bridge control",n,A,B,P,Q)
C={tuple(sorted((i,(i+1)%5))) for i in range(5)}
G=tuple(combinations(range(5),2)); non=tuple(i for i,e in enumerate(G) if e not in C)
for m in range(3,11):
    Z=set();n=2*m+1
    for aa in product(range(1,m),repeat=4):
        bb=m+3-sum(aa)
        if bb<1 or bb>=m:continue
        a=[m]*10
        for i,x in zip(non,aa+(bb,)):a[i]=x
        a=tuple(a)
        assert converges(a,n) and min(d(a,n))>=1
        assert all(sum(a[i]==m for i in row)==2 for row in INC)
        Z.add(orbit(a))
    k=(m+2)//2
    z=comb(m+2,4)+4*((m+3)%5==0)+5*comb(k,2)
    assert z==10*len(Z)
    print("saturated cycle census",n,len(Z))

# Independently enumerate marked cotrees for all q19 saturated representatives.
from k5_q7 import COTREES
m=9;n=19;Z={}
for aa in product(range(1,m),repeat=4):
    bb=m+3-sum(aa)
    if not 1<=bb<m:continue
    a=[m]*10
    for i,x in zip(non,aa+(bb,)):a[i]=x
    Z.setdefault(orbit(tuple(a)),tuple(a))
assert len(Z)==38
for canonical,a in Z.items():
    e=max(non,key=lambda i:a[i])
    assert a[e]>=2
    b=tuple(x-(i==e or i not in non) for i,x in enumerate(a))
    assert converges(b,n-2) and sum(x==m-1 for x in b)==5
    S=Counter()
    for C in COTREES:
        if e not in C:continue
        y=tuple(x+(i in C) for i,x in enumerate(b))
        assert converges(y,n)
        Y=orbit(y)
        if Y in Z:S[Y]+=1
    assert S=={canonical:1}
print("Verified full q19 marked-cotree border: 38 independent diagonal restrictions")
