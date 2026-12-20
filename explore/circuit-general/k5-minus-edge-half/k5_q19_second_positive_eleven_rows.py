#!/usr/bin/env python3
"""Eleven original exact q19 rows certify 1289899281; optional coefficient."""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from k5_q19_first_positive_ten_rows import N, ROWS, result, pos, d, POS, orbit, converges

SOURCE="1288829919";TARGET="1289899281";v=1;j=0
a=tuple(map(int,SOURCE));b=tuple(map(int,TARGET));a1=tuple(map(int,"1289889282"))
assert converges(a,N) and min(d(a,N))==0
assert converges(b,N) and min(d(b,N))>0
r=pos(a,v,j)
assert dict(r)=={a1:1,b:1}
ans={x:30*c-result[x] for x,c in r}
assert {x:z for x,z in ans.items() if z}=={b:30}
recipe=tuple((-w,kind,t,v0,j0) for w,kind,t,v0,j0 in ROWS)+((30,"position",SOURCE,v,j),)
print("verified q19 positive membership",b,"deficits",d(b,N))
print("eleven-row source-recipe SHA256",sha256(repr(recipe).encode("ascii")).hexdigest())

import sys
if "--evaluate" in sys.argv:
    from k5_nonpositive_deficit_examples import calculate
    f=POS[tuple(sorted((v,j)))]
    K=tuple((POS[tuple(sorted((v,k)))],POS[tuple(sorted((j,k)))]) for k in range(5) if k not in (v,j))
    R=Counter({a:-3*N+4*a[f]+2*sum(a[r] for r,t in K)})
    for r,t in K:
        for w,sgn in ((f,-1),(t,1)):
            x=list(a);x[r]-=1;x[w]+=1;x=tuple(x)
            assert converges(x,N)
            R[orbit(x)]+=sgn*(N-2*a[w]-2)
    g=R[a1]
    assert g==R[b] and g
    rhs=tuple((x,-F(c,g)) for x,c in sorted(R.items()) if c and min(d(x,N))<=0)
    print("pair direct RHS",[(x,u) for x,u in rhs],flush=True)
    total=[-F(4286294737,9592728924979200),F(1726856703,38280596832649216)]
    for x,u in rhs:
        dd=d(x,N)
        k,_,c,w=min((-dd[w],-sum(dd[i]>0 for i in range(5) if i not in(c,w)),c,w)
                     for c in range(5) for w in range(5) if c!=w and dd[w]<=0)
        for j,z in enumerate(calculate(x,c,w,k,N)):total[j]+=u*z
    print("EXACT Q19 TARGET",TARGET,tuple(total),flush=True)
