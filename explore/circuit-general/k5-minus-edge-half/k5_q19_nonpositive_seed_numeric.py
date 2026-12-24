"""Cached exact direct q=19/2 evaluator, same normalizations as terminal-inversion evaluator."""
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


from k5_q15_geometry import E,INC,POS,converges,orbit
from random import Random
from time import process_time
from statistics import median
from hashlib import sha256
from math import lcm
from sympy import ZZ
ZI,iu,iv=ring("u v",ZZ)
ELLZ=(1+iu-iv)*(iu+iv-1)*(1-iu+iv)
@lru_cache(None)
def scaled_tensor(k):
 T=Tpoly(k)
 g=lcm(*(v.denominator for x,y,M in T for v in M.values()))
 return g,tuple((x,y,{a:int(v*g) for a,v in M.items()}) for x,y,M in T)
def isum(A,B):
 for a,c in B.items():
  z=A.get(a,0)+c
  if z:A[a]=z
  elif a in A:del A[a]
def imul(A,B):
 T={}
 for (a,b,c),x in A.items():
  for (d,e,f),y in B.items():
   z=(a+d,b+e,c+f);w=T.get(z,0)+x*y
   if w:T[z]=w
   elif z in T:del T[z]
 return T
@lru_cache(None)
def signed_ipair(base,shifts):
 A={x:lstar(tuple(u-v for u,v in zip(base,x))) for x in shifts}
 g=lcm(*(v.denominator for M in A.values() for v in M.values()))
 return g,{x:{a:int(v*g) for a,v in M.items()} for x,M in A.items()}
@lru_cache(None)
def idensity(k,sz,sw):
 g,T=scaled_tensor(k)
 gx,X=signed_ipair(sz,tuple(sorted({x for x,y,M in T})))
 gy,Y=signed_ipair(sw,tuple(sorted({y for x,y,M in T})))
 J=defaultdict(dict)
 for x,y,M in T:isum(J[x],imul(M,Y[y]))
 Z={}
 for x,M in J.items():isum(Z,imul(X[x],M))
 if not Z:return ()
 denom=g*gx*gy
 if k==0:return tuple((*a,F(c,denom)) for a,c in Z.items())
 a0,b0,c0=(min(t[i] for t in Z) for i in range(3))
 P={};Powers={}
 for (a,b,c),w in Z.items():
  h=c-c0
  if h not in Powers:
   Powers[h]=tuple(((i,j),comb(h,i)*comb(h-i,j)) for i in range(h+1) for j in range(h-i+1))
  for (i,j),r in Powers[h]:
   t=(a-a0+i,b-b0+j);P[t]=P.get(t,0)+w*r
 H=ZI.from_dict({t:ZZ(v) for t,v in P.items() if v})
 Q,R=H.div(ELLZ**k);assert not R
 return tuple((a+a0,b+b0,c0-k,F(int(c)*(4**k),denom)) for (a,b),c in Q.items())
def asdict(Z):return {(a,b,c):z for a,b,c,z in Z}
def clear():
 for f in (density,idensity,lstar,Tpoly,scaled_tensor,tensor,signed_ipair,base._unit_star,star):f.cache_clear()

from fractions import Fraction as F
from collections import defaultdict
from hashlib import sha256
from time import process_time,monotonic
rng=Random(190621);DS=defaultdict(set)
def context(a):
 d=tuple(sum(a[k] for k in I)-N for I in INC)
 if min(d)>0 or min(d)<-3:return None
 z=max(u for u in d if u<=0);h=-z
 C=[]
 for w in range(5):
  if d[w]!=z:continue
  for c in range(5):
   if c==w:continue
   Q=tuple(i for i in range(5) if i not in (c,w))
   if min(d[i] for i in Q)<=0:continue
   for p in permutations(Q):
    Z=tuple(d[i] for i in p);W=tuple(q-a[POS[tuple(sorted((w,i)))]] for i in p)
    R=tuple(q-a[POS[tuple(sorted((i,j)))]] for i,j in combinations(p,2))
    C.append(tuple(sorted((Z,W)))+(R,))
 assert C
 return h,tuple(sorted(set(C)))
from k5_q15_geometry import POS

import sys,zlib,base64,resource
from odd_three_point import _with_measure
def arctan(r):
 h=sum((F((-1)**i,(2*i+1)*r**(2*i+1)) for i in range(20)),F(0));return h,h+F(1,41*r**41)
a,b=arctan(5);c,d=arctan(239);pi=(16*a-4*d,16*b-4*c)
def evaluate(h,a,C,kernel):
 X,Y,T=C
 factor,_=base.gamma_prod(tuple(q-k for k in a))
 W=[F(0),F(0)]
 for u,v,t,c in kernel(h,X,Y):
  if not c:continue
  for j,z in enumerate(_with_measure(u-int(2*T[1]),v-int(2*T[2]),t,q)):
   if z:W[j]+=c*z
 return tuple(factor*w for w in W)
def main():
 src,h,L,H,sha,*opts=sys.argv[1:]
 h,L,H=map(int,(h,L,H))
 if src.isascii() and src.isdigit():
  raw=zlib.decompress(base64.b64decode(sys.stdin.buffer.read(int(src)),validate=True))
 else:
  from pathlib import Path
  raw=Path(src).read_bytes()
 assert sha256(raw).hexdigest()==sha
 rows=raw.decode().splitlines()
 assert sorted(set(rows))==rows and 0<=L<H<=len(rows)
 rows=rows[L:H];assert all(len(a)==10 and a.isascii() and a.isdigit() for a in rows)
 todo=[]
 for ix,r in enumerate(rows):
  a=tuple(map(int,r))
  assert converges(a,N) and orbit(a)==a
  d,C=context(a);assert d==h
  todo.append((C[0],ix,a,C[-1]))
 out={};start=process_time()
 for j,(X,ix,a,Z) in enumerate(sorted(todo)):
  W=evaluate(h,a,X,idensity)
  assert min(W[0]+p*p*W[1] for p in pi)>0
  if ix%199==0:assert evaluate(h,a,Z,density)==W
  out[ix]=W
  if j%128==127:
   clear()
   assert resource.getrusage(resource.RUSAGE_SELF).ru_maxrss<650000
 body=''.join(f"{a}\t{out[i][0]}\t{out[i][1]}\n" for i,a in enumerate(rows)).encode()
 print("TABLE",h,L,H,sha256(body).hexdigest(),"CPU",process_time()-start,"RSS",resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
 if opts:
  assert len(opts)==2 and opts[0]=="--out"
  from pathlib import Path
  Path(opts[1]).write_bytes(body)
 else:
  enc=base64.b64encode(zlib.compress(body,9)).decode()
  for i in range(0,len(enc),20000):print("TABLE_PART",i//20000,enc[i:i+20000],flush=True)
if __name__=="__main__":main()
