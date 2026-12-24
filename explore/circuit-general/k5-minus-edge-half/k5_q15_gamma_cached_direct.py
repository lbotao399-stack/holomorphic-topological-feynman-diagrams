
"""Cached exact direct q15 evaluator, same normalizations as terminal-inversion evaluator."""
from collections import defaultdict
from functools import lru_cache
from fractions import Fraction as F
from itertools import combinations,permutations
from math import comb,prod
from sympy.polys.rings import ring
import k5_q7 as base
from odd_three_point import star
N=15;q=F(N,2)
K,u,v=base.K,base.u,base.v;D=base.d;G=u*u-D*D

@lru_cache(None)
def scalar(shifted):
    assert all(x<q for x in shifted) and sum(shifted)>q
    bad=[i for i,x in enumerate(shifted) if x<=0]
    if not bad:
        g,_=base.gamma_prod(shifted)
        return base.convert(base._unit_star(shifted,q))/K(g)
    assert len(bad)==1
    C,=bad
    inv=tuple(2*q-sum(shifted) if j==C else x for j,x in enumerate(shifted))
    assert all(0<x<q for x in inv)
    g,_=base.gamma_prod(inv)
    sides=base.side
    tf=tuple(sides[j]/prod(sides[l] for l in range(3) if l!=C) if j==C else 1/sides[j] for j in range(3))
    fac=prod(sides[3-C-j]**int(-2*x) for j,x in enumerate(shifted) if j!=C)
    PP=sum(tf)
    return fac*sum((K(c)*prod(r**t for r,t in zip(tf,ex))*PP**h for (*ex,h),c in star(inv,q).items()),K.zero)/K(g)

@lru_cache(None)
def tensor(k):
    R,z0,z1,z2,w0,w1,w2=ring("z0,z1,z2,w0,w1,w2",K.to_domain())
    az,bz=(z0-z1+1)/2,(z0-z2+R(u*u))/2
    aw,bw=(w0-w1+1)/2,(w0-w2+R(u*u))/2
    def gram(a,b,c,d):
        return R(u*u)*a*c-R(D)*(a*d+b*c)+b*d
    Z=R(G)*z0-gram(az,bz,az,bz)
    W=R(G)*w0-gram(aw,bw,aw,bw)
    D0=R(G)*(z0+w0)-2*gram(az,bz,aw,bw)
    poly=R.zero
    for j in range(k//2+1):
        sphere=F(prod(range(1,2*j,2)),prod(N-2+2*i for i in range(j)))
        poly+=R(K(4**j*comb(k,2*j)*sphere))*D0**(k-2*j)*(Z*W)**j
    return tuple((e[:3],e[3:],K(c)) for e,c in poly.items())

@lru_cache(None)
def density(k,sz,sw):
    group=defaultdict(lambda:K.zero)
    for x,y,c in tensor(k):
        group[x]+=c*scalar(tuple(a-b for a,b in zip(sw,y)))
    top=sum((c*scalar(tuple(a-b for a,b in zip(sz,x))) for x,c in group.items()),K.zero)
    return tuple(base.monomials(top/(G**k)))

def context(a):
    beta={e:q-x for e,x in zip(base.K5,a)}
    d=tuple(N-sum(x for e,x in beta.items() if i in e) for i in range(5))
    assert min(d)<=0
    k=int(-min(d));assert k==-min(d)
    choices=[]
    for w in range(5):
      if d[w]!=-k:continue
      for c in range(5):
        if c==w:continue
        tr=tuple(i for i in range(5) if i not in (c,w))
        if min(d[i] for i in tr)<=0:continue
        for z in permutations(tr):
          sz=tuple(d[i] for i in z)
          sw=tuple(base.lookup(beta,i,w) for i in z)
          dr=tuple(base.lookup(beta,i,j) for i,j in combinations(z,2))
          stars=tuple(sorted((sz,sw)))
          choices.append((stars,dr,c,w,z))
    assert choices
    stars,dr,*_=min(choices)
    return beta,k,stars,dr

@lru_cache(None)
def terms(a):
    beta,k,(sz,sw),dr=context(a)
    if k==0:
        g,pi=base.ratio(beta.values(),sz+sw+dr)
        assert pi==4
        val=base._position_integral((sz,sw),dr,q)
        return tuple(g*x for x in val)
    g,_=base.gamma_prod(beta.values())
    out=[F(0),F(0)]
    for X,Y,Z,c in density(k,sz,sw):
        v=base._with_measure(X-int(2*dr[1]),Y-int(2*dr[2]),Z,q)
        for i,x in enumerate(v):out[i]+=c*x
    return tuple(g*x for x in out)
