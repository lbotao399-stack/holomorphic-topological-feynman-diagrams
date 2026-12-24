#!/usr/bin/env python3
"""Dependency-free formal checks for the arbitrary-star dialogue.
Optional argument: pinned explore/circuit-general/three-stars/boundary.py.
"""
from fractions import Fraction as F
from math import comb
from itertools import product
from functools import lru_cache
import random,sys,runpy

def sum_poly(*pp):
    ans={}
    for p in pp:
        for m,v in p.items():ans[m]=ans.get(m,0)+v
    return {k:v for k,v in ans.items() if v}

def scale(p,c):return {m:v*c for m,v in p.items() if v*c}
def mul(p,q,D=None):
    ans={}
    for (a,b),v in p.items():
        for (c,d),w in q.items():
            j=(a+c,b+d)
            if D is not None and sum(j)>D:continue
            ans[j]=ans.get(j,0)+v*w
    return {k:v for k,v in ans.items() if v}
def power(p,n,D=None):
    out={(0,0):F(1)}
    for _ in range(n):
        out=mul(out,p,D)
    return out
X={(1,0):F(1)}
Y={(0,1):F(1)}
def mon(p,q):return {(p,q):F(1)}
def derivative(P,i):
    return {tuple(x-(j==i) for j,x in enumerate(k)):v*k[i] for k,v in P.items() if k[i]}

for p,q in product(range(9),repeat=2):
    for i in range(2):
        G=mon(p+(i==0),q+(i==1))
        H=mon(p-(i==1),q-(i==0)) if (q if i==0 else p) else {}
        c=q if i==0 else -p
        grad=tuple(scale(derivative(G,k),F(1,2*(p+q+1))) for k in (0,1))
        mix=tuple(scale(mul(H,Z),F(c,2*(p+q+1))) for Z in (Y,scale(X,-1)))
        assert tuple(sum_poly(g,m) for g,m in zip(grad,mix))==tuple(scale(mon(p,q),F(int(k==i),2)) for k in (0,1))

def sub(P,x,y):
    return sum_poly(*(scale(mul(power(x,i),power(y,j)),c) for (i,j),c in P.items()))
A=scale(sum_poly(scale(X,2),scale(Y,-1)),F(1,3))
B=scale(sum_poly(scale(Y,2),scale(X,-1)),F(1,3))
C=scale(sum_poly(X,Y),F(-1,3))
I2=sum_poly(power(X,2),scale(mul(X,Y),-1),power(Y,2))
I3=mul(mul(sum_poly(X,Y),sum_poly(scale(X,2),scale(Y,-1))),sum_poly(X,scale(Y,-2)))
assert (sub(A,Y,X),sub(B,Y,X),sub(C,Y,X))==(B,A,C)
assert (sub(A,scale(X,-1),sum_poly(Y,scale(X,-1))),sub(B,scale(X,-1),sum_poly(Y,scale(X,-1))),sub(C,scale(X,-1),sum_poly(Y,scale(X,-1))))==(C,B,A)
assert sum_poly(mul(A,B),mul(A,C),mul(B,C))==scale(I2,F(-1,3))
assert mul(mul(A,B),C)==scale(I3,F(1,27))
print("162 polynomial division checks and exact S3 invariant identities passed.")

def choose(n,k):return comb(n,k) if n>=0 else (-1)**k*comb(k-n-1,k)
def zero(i,j,k,l,r,n,p,q):
    D=r-1-i-k
    if p or D<0:return F(0)
    Rz={(h,0):F((-1)**((j+h)%2)*choose(j,h)) for h in range(D+1)}
    Rb={(0,h):F((-1)**((l+h)%2)*choose(l,h)) for h in range(D+1)}
    PP={(h,0):F(2,h*h) for h in range(1,D+1)} | {(0,h):F(-2,h*h) for h in range(1,D+1)}
    QQ={(h,0):F(-1,h) for h in range(1,D+1)} | {(0,h):F(-1,h) for h in range(1,D+1)}
    out=mul(mul(Rz,Rb,D),mul(power(PP,n,D),power(QQ,q,D),D),D)
    def residue(a):
        if r==0:return F(int(a==0))
        lo=F((-1)**r*comb(r-1-a,r-1),2) if a<=0 else F(0)
        hi=F(comb(a-1,r-1),2) if a>=r else F(0)
        return lo+hi
    return sum((v*residue(i+x) for (x,y),v in out.items() if x+y==D),F(0))

def ref(i,j,k,l,r,n,p,q):
    c0=zero(i,j,k,l,r,n,p,q)
    c1=(-1)**((1+i+j+k+l+r+n)%2)*zero(j,i,l,k,r,n,q,p)
    ci=(-1)**((r+j+l+n)%2)*zero(r-i-j,j,r-k-l-2,l,r,n,p,q)
    return ci-c0-c1

if len(sys.argv)>1:
    api=runpy.run_path(sys.argv[1])["boundary"]
    rand=random.Random(762)
    cases=[(0,0,0,0,1,4,0,0),(0,0,0,0,1,4,2,1),
           (-4,-7,-3,-2,9,19,0,1),(-6,-3,-4,-5,16,8,2,2)]
    for t in range(200):
        i,j,k,l=(rand.randint(-5,4) for _ in range(4))
        r=rand.randint(0,14)
        n=rand.randint(0,min(13,max(0,r-1-i-k)))
        p,q=rand.randint(0,3),rand.randint(0,4)
        cases.append((i,j,k,l,r,n,p,q))
    for c in cases:
        assert api(*c)==ref(*c),(c,api(*c),ref(*c))
    print("204 arbitrary-weight boundary parameters match independent exact bivariate Taylor expansion.")
