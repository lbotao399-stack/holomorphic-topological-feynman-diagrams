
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


from math import factorial
import sympy as sp
L,lu,lv=ring("u v",sp.QQ)
ELL=(1+lu-lv)*(lu+lv-1)*(1-lu+lv)
SXY=((0,1),(1,0),(0,0))
def cv(a):return F(str(a))
def madd(X,Y,c=F(1)):
    for a,b in Y.items():
        z=X.get(a,F(0))+c*b
        if z:X[a]=z
        elif a in X:del X[a]
def mmul(X,Y):
    A={}
    for (a,b,c),x in X.items():
        for (d,e,f),y in Y.items():
            j=(a+d,b+e,c+f)
            v=A.get(j,F(0))+x*y
            if v:A[j]=v
            elif j in A:del A[j]
    return A
@lru_cache(None)
def lstar(shifted):
    assert all(x<q for x in shifted) and sum(shifted)>q
    bad=[i for i,x in enumerate(shifted) if x<=0]
    if not bad:
        d,_=base.gamma_prod(shifted)
        return {a:c/d for a,c in base._unit_star(shifted,q).items()}
    assert len(bad)==1
    C,=bad;inv=tuple(2*q-sum(shifted) if j==C else x for j,x in enumerate(shifted))
    assert all(0<x<q for x in inv)
    g,_=base.gamma_prod(inv)
    negsum=tuple(-sum(SXY[j][i] for j in range(3) if j!=C) for i in (0,1))
    pis=tuple(tuple((SXY[j][i]+negsum[i]) if j==C else -SXY[j][i] for i in (0,1)) for j in range(3))
    fac=tuple(sum(SXY[3-C-j][i]*int(-2*x) for j,x in enumerate(shifted) if j!=C) for i in (0,1))
    T={}
    for (*ex,k),c in star(inv,q).items():
        u,v=(fac[i]+sum(ex[j]*pis[j][i] for j in range(3))+k*negsum[i] for i in (0,1))
        r=(u,v,k);z=T.get(r,F(0))+c/g
        if z:T[r]=z
        elif r in T:del T[r]
    return T
@lru_cache(None)
def Tpoly(k):
    out=[]
    for a,b,c in tensor(k):
        assert set(c.denom)=={(0,0)}
        g=cv(c.denom[(0,0)])
        out.append((a,b,{(i,j,0):cv(t)/g for (i,j),t in c.numer.items()}))
    return tuple(out)
@lru_cache(None)
def density(k,sz,sw):
    G=defaultdict(dict)
    for x,y,D in Tpoly(k):
        Y=lstar(tuple(a-b for a,b in zip(sw,y)))
        madd(G[x],mmul(D,Y))
    Z={}
    for x,Y in G.items():
        X=lstar(tuple(a-b for a,b in zip(sz,x)))
        madd(Z,mmul(X,Y))
    if not Z:return ()
    if k==0:return tuple((*a,c) for a,c in Z.items())
    a0,b0,c0=tuple(min(a[i] for a in Z) for i in range(3))
    P={(a-a0,b-b0):sp.QQ.zero for a,b,c in Z}
    powP={}
    for (a,b,c),w in Z.items():
        h=c-c0
        if h not in powP:
            powP[h]=tuple(((i,j),comb(h,i)*comb(h-i,j)) for i in range(h+1) for j in range(h-i+1))
        z=sp.QQ.convert(w)
        for (i,j),r in powP[h]:
            x=(a-a0+i,b-b0+j);P[x]=P.get(x,sp.QQ.zero)+z*r
    pol=L.from_dict({x:c for x,c in P.items() if c})
    Q,R0=pol.div(ELL**k);assert not R0,(k,sz,sw)
    return tuple((a+a0,b+b0,c0-k,cv(c)*4**k) for (a,b),c in Q.items())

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
