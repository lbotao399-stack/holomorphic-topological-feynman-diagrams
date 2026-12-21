#!/usr/bin/env python3
"""Exact replay for weighted K3,3+e three-point factorization."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import comb, factorial, prod

import sympy as s

G = ((0,1),(0,3),(1,3),(2,3),(0,4),(0,5),(1,4),(1,5),(2,4),(2,5))
A = ((0,1),(0,3),(0,4),(1,3),(1,4),(3,4))
B = ((2,3),(2,4),(2,5),(3,4),(3,5),(4,5))
stars = ((1,2,3),(4,6,8),(5,7,9),(3,8,9))


def rows(edges):
    """All proper nonzero cycle-rank subsets, for positive exponents."""
    out = []
    for k in range(1,len(edges)):
        for ids in combinations(range(len(edges)), k):
            comps = [{v} for v in {i for e in edges for i in e}]
            h = 0
            for i in ids:
                u,v = edges[i]
                c = next(c for c in comps if u in c)
                d = next(d for d in comps if v in d)
                if c is d:
                    h += 1
                else:
                    comps.remove(c)
                    comps.remove(d)
                    comps.append(c|d)
            if h:
                out.append((h,ids))
    return out


R,RA,RB = map(rows,(G,A,B))


def valid(rr,a,q):
    return min(a)>0 and all(sum(a[i] for i in ids)>q*h for h,ids in rr)


def powers(n,total,cap):
    if n==0:
        if total==0:
            yield ()
        return
    for p in range(max(1,total-(n-1)*cap),min(cap,total-n+1)+1):
        for suffix in powers(n-1,total-p,cap):
            yield (p,)+suffix


def balance(a,q):
    return sum(a[i] for i in (0,1,4,5))==2*q==sum(a[i] for i in (0,2,6,7))


def gamma(n):
    return factorial(n-1)


def factor(a,q):
    assert balance(a,q)
    b=[q-t for t in a]
    w=[b[1]+b[2],b[4]+b[6],b[5]+b[7]]
    h=[sum(w)//2-w[i] for i in (2,1,0)]
    assert sum(w)%2==0 and 0<min(h)<=max(h)<q
    a1=(a[0],a[1],a[4],a[2],a[6],h[0])
    a2=(a[3],a[8],a[9],*(q-x for x in h))
    assert sum(a1)==sum(a2)==3*q
    assert valid(RA,a1,q) and valid(RB,a2,q)
    f=F(gamma(q)*gamma(b[5])*gamma(b[7]),gamma(q-h[0])*prod(map(gamma,h)))
    return f,a1,a2


def tetrahedron(edges,a,q):
    """Instantiate the repository's integer wheel Laurent-residue theorem."""
    all_v=sorted({i for e in edges for i in e})
    lookup=dict(zip(edges,a))
    def edge(i,j):
        return lookup[tuple(sorted((i,j)))]
    hub,*rim=all_v
    spokes=[q-edge(hub,i) for i in rim]
    rim_p=[q-edge(i,j) for i,j in zip(rim,rim[1:]+rim[:1])]
    d=[q-1-p for p in rim_p]
    c=[sum(2*q-2*spokes[j]-rim_p[j-1]-rim_p[j] for j in range(i+1)) for i in range(3)]
    assert c[-1]==0
    loc=[j for cj,dj in zip(c,d) for j in range(cj-dj,cj+dj+1,2)]
    assert len({i%2 for i in loc})==1
    N=Counter((i-min(loc))//2 for i in loc)
    w,x=s.symbols("w x")
    pri={}
    for j,n in N.items():
        for k in range(1,n+1):
            P=s.prod((w-l)**(-m) for l,m in N.items() if l!=j)
            pri[j,k]=s.diff(P,w,n-k).subs(w,j)/factorial(n-k)
    F0=0
    for (j,k),p0 in pri.items():
        for (l,t),p1 in pri.items():
            F0+=(-1)**(sum(N.values())+t)*comb(k+t-2,k-1)*p0*p1/(x+l-j)**(k+t-1)
    M=F(2,factorial(2*q-2))*x*x*s.prod(x*x-j*j for j in range(1,q-1))
    z0=0
    coeff=Counter()
    for item in s.Add.make_args(s.apart(M*F0,x)):
        coeff0,part=item.as_independent(x)
        base,exponent=part.as_base_exp()
        u,shift=-int(exponent),int(base.subs(x,0))
        coeff[u]+=coeff0
        z0-=coeff0*sum((F(1,k**u) for k in range(1,q-1+shift)),F(0))
    assert coeff[1]==0
    prefactor=prod(gamma(b)*factorial(e) for b,e in zip(spokes,d))
    return prefactor*(z0+sum(c*s.Symbol("z"+str(j)) for j,c in coeff.items() if c))



from functools import lru_cache
from collections import Counter
q=3
H=A[:-1]+((2,5),(2,3),(2,4),(3,5),(4,5))
RH=rows(H)
Z=s.Symbol('z3')
@lru_cache(None)
def t(inds):
 return s.expand(tetrahedron(A,inds,3))
pool=Counter()
for aa in powers(10,15,2):
 if not valid(RH,aa,3):continue
 sigmaA=sum(aa[:5])-6
 sigmaB=sum(aa[5:])-6
 assert sigmaA+sigmaB==3 and min(sigmaA,sigmaB)>=1
 assert valid(RA,aa[:5]+(sigmaB,),3) and valid(RA,aa[5:]+(sigmaA,),3)
 v=s.expand(2*t(aa[:5]+(sigmaB,))*t(aa[5:]+(sigmaA,)))
 pool[v]+=1
print(H,'counts',pool)
W=((2,1,2,1,2,1,1,1,2,2),(1,1,2,2,2,1,1,1,2,2),(1,1,2,2,2,1,1,2,2,1))
def m(G,a):
 return min(sum(a[i] for i in ids)-3*h for h,ids in rows(G))
for w in W:
 eA=w[:5]+(3-(sum(w[:5])-6),)
 eB=w[5:]+(3-(sum(w[5:])-6),)
 print(w,eA,eB,t(eA),t(eB),[m(H,w),m(A,eA),m(A,eB)])


