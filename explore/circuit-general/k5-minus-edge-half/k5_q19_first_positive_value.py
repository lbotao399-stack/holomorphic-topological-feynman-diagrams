#!/usr/bin/env python3
"""Physical RHS reconstruction/evaluation for exact q19 label 1289889282."""
from k5_q19_first_positive_ten_rows import (
    N, ROWS, POS, COTREES, orbit, converges, d, pos, marked, Counter, sha256
)
from fractions import Fraction as F
rhs=Counter();lower=Counter()
for Q,kind,s,v,j in ROWS:
    a=tuple(map(int,s));R=Counter()
    if kind=="position":
        e=POS[tuple(sorted((v,j)))]
        K=tuple((POS[tuple(sorted((v,k)))],POS[tuple(sorted((j,k)))]) for k in range(5) if k not in (v,j))
        R[a]=-3*N+4*a[e]+2*sum(a[r] for r,t in K)
        for r,t in K:
            for u,h in ((e,-1),(t,1)):
                b=list(a);b[r]-=1;b[u]+=1;b=tuple(b);assert converges(b,N)
                R[orbit(b)]+=h*(N-2*a[u]-2)
        row=pos(a,v,j);f=F(0)
    else:
        for C in COTREES:
            if v in C:
                b=tuple(x+(i in C) for i,x in enumerate(a));assert converges(b,N)
                R[orbit(b)]+=1
        row=marked(a,v);f=F(2*a[v],N-2)
    g=R[row[0][0]]//row[0][1]
    q=F(Q,30*g)
    if kind=="marked":lower[a]+=q*f
    for b,x in R.items():
        if min(d(b,N))<=0:rhs[b]-=q*x

assert {''.join(map(str,a)):x for a,x in lower.items() if x}=={"1178728818":-F(8,17)}
assert sum(bool(x) for x in rhs.values())==74
def manifest():
    for n,Z in ((17,lower),(19,rhs)):
        for a,w in sorted(Z.items()):
            if w:yield f"{n}\t{''.join(map(str,a))}\t{w}\n"
body=''.join(manifest())
print("RHS SHA256",sha256(body.encode()).hexdigest(),flush=True)
import sys
if "--emit-rhs" in sys.argv:print(body,end="")

if "--evaluate" in sys.argv:
    from k5_nonpositive_deficit_examples import calculate

    from time import monotonic
    start=monotonic()
    def direct(a,n):
        ds=d(a,n)
        choices=[]
        for w in range(5):
            if ds[w]>0:continue
            for c in range(5):
                if c==w:continue
                choices.append((-ds[w], -sum(ds[i]>0 for i in range(5) if i not in (c,w)), c,w))
        k,_,c,w=min(choices)
        return calculate(a,c,w,k,n)
    ans=[F(0),F(0)]
    for a,v in lower.items():
        if v:
            R=direct(a,17)
            print("lower exact",a,R,flush=True)
            for i,z in enumerate(R):ans[i]+=v*z
    for j,(a,v) in enumerate(((a,v) for a,v in sorted(rhs.items()) if v),1):
        R=direct(a,19)
        for i,z in enumerate(R):ans[i]+=v*z
        if j%10==0:print("upper terms evaluated",j,"seconds",round(monotonic()-start,2),flush=True)
    assert tuple(ans)==(F(4286294737,9592728924979200),-F(1726856703,38280596832649216))
    print("EXACT Q19 TARGET 1289889282",tuple(ans),"seconds",round(monotonic()-start,2),flush=True)

