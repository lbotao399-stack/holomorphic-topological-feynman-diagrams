#!/usr/bin/env python3
"""Ten original exact rows certify q19 positive orbit 1289889282."""
from collections import Counter
from hashlib import sha256
from math import gcd
from k5_q15_geometry import INC,POS,orbit,converges
from k5_q7 import COTREES

N=19
def d(a,n):
    return tuple(sum(a[i] for i in S)-n for S in INC)
def primitive(R):
    A=sorted((a,c) for a,c in R.items() if c)
    g=gcd(*(c for a,c in A))
    g*=1 if A[0][1]>0 else -1
    return tuple((a,c//g) for a,c in A)
def pos(a,v,j):
    assert converges(a,N)
    e=POS[tuple(sorted((v,j)))]
    K=tuple((POS[tuple(sorted((v,k)))],POS[tuple(sorted((j,k)))])
             for k in range(5) if k not in (v,j))
    R=Counter()
    if min(d(a,N))>0:R[a]=-3*N+4*a[e]+2*sum(a[r] for r,t in K)
    for r,t in K:
        for u,s in ((e,-1),(t,1)):
            b=list(a);b[r]-=1;b[u]+=1;b=tuple(b)
            assert converges(b,N)
            if min(d(b,N))>0:R[orbit(b)]+=s*(N-2*a[u]-2)
    return primitive(R)
def marked(a,k):
    assert converges(a,N-2)
    R=Counter()
    for C in COTREES:
        if k not in C:continue
        b=tuple(x+(i in C) for i,x in enumerate(a))
        assert converges(b,N)
        if min(d(b,N))>0:R[orbit(b)]+=1
    return primitive(R)
ROWS=(
 (1, "position", "1288829829", 3, 0),
 (1, "position", "1288829892", 2, 0),
 (-1,"position", "1288999182", 1, 0),
 (-2,"position", "1289829828", 2, 3),
 (1, "position", "1289829828", 4, 3),
 (-13,"position","1288829829", 2, 0),
 (15,"position","1288829991", 1, 0),
 (-15,"marked", "1178728818", 9,-1),
 (15,"position","1288829829", 1, 0),
 (-1,"position", "1288829892", 3, 0),
)
result=Counter();H=sha256()
for Q,kind,s,v,j in ROWS:
    a=tuple(map(int,s))
    assert orbit(a)==a
    row=pos(a,v,j) if kind=="position" else marked(a,v)
    for b,x in row:result[b]+=Q*x
    tag=f"{Q}/30\t{kind}\t{s}\t{v}\t{j}\t"
    H.update((tag+",".join("".join(map(str,b))+":"+str(x) for b,x in row)+"\n").encode())
target=tuple(map(int,"1289889282"))
assert orbit(target)==target and converges(target,N) and min(d(target,N))>0
assert tuple((a,x) for a,x in result.items() if x)==((target,30),)
print("verified q19 positive membership",target,"deficits",d(target,N))
print("ten-row recipe SHA256",H.hexdigest())
