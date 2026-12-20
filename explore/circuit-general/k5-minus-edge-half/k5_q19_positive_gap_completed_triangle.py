
"""Cached exact direct q19 positive-gap evaluator, same normalizations as terminal-inversion evaluator."""
from collections import defaultdict
from functools import lru_cache
from fractions import Fraction as F
from itertools import combinations,permutations
from math import comb,prod
from sympy.polys.rings import ring
import k5_q7 as base
from odd_three_point import star
N=19;q=F(N,2)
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


from k5_q15_geometry import POS,INC,E,converges
from hashlib import sha256
from pathlib import Path
def delta_context(a):
 b={e:q-x for e,x in zip(E,a)}
 d=tuple(sum(a[k] for k in I)-N for I in INC)
 assert min(d)>0 and converges(a,N)
 def W(i,j):return b[tuple(sorted((i,j)))]
 for h,(i,j) in enumerate(E):
  g=a[h]-d[i]-d[j]
  if g<0:continue
  p=q-d[i]-d[j]
  assert p==W(i,j)+g and 0<p<q
  tt,pp=base.ratio((q-d[i],q-d[j],d[i]+d[j]),(p,d[i],d[j]))
  assert pp==1
  gb,pb=base.gamma_prod(b.values());assert pb==10
  f=tt*gb
  for u in range(5):
   if u in (i,j):continue
   V=tuple(v for v in range(5) if v not in (i,j,u))
   for v,h0 in (V,V[::-1]):
    S=(W(i,v),W(i,h0),q-d[j]);T=(W(j,v),W(j,h0),q-d[i]);Z=(d[v],d[h0],d[i]+d[j]);A=W(v,h0)
    assert all(0<x<q for x in S+T+Z)
    assert sum(S)>q+g and sum(T)>q+g and sum(Z)>q
    assert sum(S)==N+g-W(i,u) and sum(T)==N+g-W(j,u) and sum(Z)==N-d[u]
    yield g,tuple(sorted((S,T))),Z,A,f,(i,j,u,v,h0)
@lru_cache(None)
def _delta_eval(g,ST,Z,A,f):
    M={(a,b,c):v for a,b,c,v in density(g,*ST)}
    J=lstar(Z);V=mmul(M,J)
    ans=[F(0),F(0)]
    for (a,b,c),z in V.items():
      # v-w is the fixed distance-one direct edge.
      for i,x in enumerate(base._with_measure(a,b,c,q)):ans[i]+=f*z*x
    return tuple(ans)
def band_value(a,compare=False):
    C=sorted(delta_context(a));assert C
    g,S,Z,A,f,ctx=C[0]
    out=_delta_eval(g,S,Z,A,f)
    if compare:
     for g0,S,Z,A,f,ctx0 in C:
      if g0==g:assert _delta_eval(g0,S,Z,A,f)==out,(a,g,ctx,ctx0)
    return g,ctx,out
def P(s):return tuple(map(int,s))
# From independent earlier inverse/strict-position evaluations.
N0={
 "1399939914":(F(10484301672389,450108827526758400),F(-2355,998244352)),
 "1199838747":(F(-112836377745667,518525369310825676800),F(923580718217,41802411741252943872)),
 "1299968274":(F(-325943598868493,3950669480463433728),F(160000646147,19140298416324608)),
 "5555557866":(F(-5360258721907,423286015763939328),F(6859095775,5345825534246912)),
 "1399768932":(F(68287467614158843,69136715908110090240),F(-104753677625,1046735069642752)),
}
if __name__=="__main__":
 import sys
 for a in sys.argv[1:] or list(N0):
  g,c,value=band_value(P(a),True)
  if a in N0:assert value==N0[a],(a,value,N0[a])
  print("DIRECT BAND",a,g,c,value,flush=True)
