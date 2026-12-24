"""Exact inverse-triangle K5 positive-deficit evaluator."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from k5_q15_geometry import POS, INC, E, converges, enumeration
from k5_complete import ratio
from odd_three_point import _position_integral
from hashlib import sha256

def geometry(a,n):
 q=F(n,2)
 d=tuple(sum(a[k] for k in S)-n for S in INC)
 beta={e:q-x for e,x in zip(E,a)}
 assert 0<min(d)<=max(d)<q and converges(a,n)
 def w(i,j):return beta[tuple(sorted((i,j)))]
 for i,j in E:
    if w(i,j)+d[i]+d[j]!=q:continue
    for u in range(5):
      if u in (i,j):continue
      v,h=tuple(x for x in range(5) if x not in (i,j,u))
      stars=((w(i,v),w(i,h),q-d[j]), (w(j,v),w(j,h),q-d[i]), (d[v],d[h],q-w(i,j)))
      direct=(w(v,h),0,0)
      assert all(all(0<a<q for a in T) and q<sum(T)<n for T in stars)
      fac,r=ratio(tuple(w(k,u) for k in range(5) if k!=u),tuple(d[k] for k in range(5) if k!=u))
      assert r==4
      fac0,r0=ratio(tuple(beta.values())+(q-d[i],q-d[j],q-w(i,j)),
                   sum(stars,())+(direct[0],d[i],d[j],w(i,j)))
      assert (fac,r)==(fac0,r0)
      yield (i,j,u),stars,direct,fac

def evaluate(a,n,all_gauges=False):
 q=F(n,2);out={}
 for ctx,stars,direct,fac in geometry(a,n):
    value=tuple(fac*x for x in _position_integral(stars,direct,q))
    out[ctx]=value
    if not all_gauges:break
 assert out and len(set(out.values()))==1
 return next(iter(out.values())),tuple(out)

TRI=tuple(combinations(range(5),3));TI={t:i for i,t in enumerate(TRI)}
TES=tuple(tuple(POS[e] for e in combinations(t,2)) for t in TRI)
ctx={}
for v in range(5):
 for j in range(5):
  if j==v:continue
  K=[i for i in range(5) if i not in (j,v)]
  J={(i,k):POS[tuple(sorted((i,k)))] for i in (v,j) for k in (v,j,*K) if i!=k}
  ctx[v,j]=(J[v,j],tuple((J[v,k],J[j,k]) for k in K),tuple(TI[tuple(sorted((v,*Z)))] for Z in combinations(K,2)))

from functools import lru_cache
from itertools import combinations
from collections import defaultdict
from math import gcd
import sys
n=19;m=9
def deficits(a,n=19):return tuple(sum(a[j] for j in I)-n for I in INC)
def normlabel(a):return ''.join(map(str,a))
from k5_q15_geometry import orbit
def move(a,r,u):
 b=list(a);b[r]-=1;b[u]+=1;return tuple(b)
moves=tuple((r,u) for r,e in enumerate(E) for u,f in enumerate(E) if r!=u and set(e)&set(f))
@lru_cache(None)
def known(a):
 d=deficits(a)
 if min(d)<=0:return True
 return any(a[k]==d[i]+d[j] for k,(i,j) in enumerate(E))
def score(Q):
 T=[-min(deficits(a)) for a in Q if min(deficits(a))<=0]
 return max(T,default=0),sum(x*x for x in T),len(T),len(Q)
@lru_cache(None)
def rows(t):
 roots={t}
 for r,u in moves:
  if t[r]<2 or t[u]>=m:continue
  a=move(t,r,u)
  if converges(a,n):roots.add(orbit(a))
 out={}
 for a in sorted(roots):
  D=deficits(a)
  for (v,j),(f,P,T) in ctx.items():
   if D[j]>=m or any(a[e]>=m for e in INC[j]) or any(a[r]<2 for r,z in P):continue
   if any(sum(a[e] for e in TES[e0])<m+2 for e0 in T):continue
   Q=Counter({a:-3*n+4*a[f]+2*sum(a[r] for r,z in P)})
   for r,z in P:
    for u,c in ((f,-1),(z,1)):
     b=move(a,r,u);assert converges(b,n)
     Q[orbit(b)]+=c*(n-2*a[u]-2)
   if not Q[t]:continue
   out[a,v,j]={p:c for p,c in Q.items() if c}
 return out

from functools import lru_cache
from collections import defaultdict,deque
from itertools import permutations
from time import monotonic
from zlib import decompress
from base64 import b64decode
import sys

PROFILE=tuple(p for p in __import__('itertools').combinations_with_replacement(range(2,10),5) if p[0]==2 and sum(p)==19)
def make_profile(P):
 for U in product(range(1,10),repeat=4):
  if sum(U)!=19+P[4]:continue
  s=tuple(19+r-u for r,u in zip(P,U));h=sum(s)-2*s[3];assert h%2==0
  for x,y in product(range(1,10),repeat=2):
   z=h//2-x-y
   a=(x,y,s[0]-x-y,U[0],z,s[1]-x-z,U[1],s[2]-y-z,U[2],U[3])
   if converges(a,19):
    assert deficits(a)==P
    yield orbit(a)
from itertools import product
domain=set();direct=set();targets=set()
for p in PROFILE:
 T0=set(make_profile(p))
 assert domain.isdisjoint(T0);domain.update(T0)
 Z={a for a in T0 if any(a[k]==deficits(a)[v]+deficits(a)[w] for k,(v,w) in enumerate(E))}
 direct.update(Z);targets.update(T0-Z)
 print("PROFILE",p,len(T0),len(Z),flush=True)
print("MIN2 DOMAIN",len(PROFILE),len(domain),len(direct),len(targets),flush=True)
assert (len(domain),len(direct),len(targets))==(45853,33355,12498)
from math import prod
from halfq import gamma
from functools import lru_cache
from itertools import permutations
from odd_three_point import _position_integral, _with_measure
from collections import Counter
from time import monotonic
G=tuple(gamma(F(i,2))[0] if i else F(1) for i in range(39))
P19={e:i for i,e in enumerate(E)}
def weight(B,i,j):return B[P19[tuple(sorted((i,j)))]]
@lru_cache(None)
def bessel2(S):
 t=sum(S);V=tuple(t-x-19 for x in S);assert all(v%2 for v in V)
 K=tuple((abs(v)-1)//2 for v in V);H=tuple(-(v+1)//2 for v in V)
 return K,H,F(1)/G[38-t]
def entry(S,T,f):
 O=[];X=-T[1];Y=-T[2]
 p=f*prod(G[t] for t in T)
 for Z in S:
  K,H,g=bessel2(Z);O.append(K);X+=H[1];Y+=H[0];p*=g
 O=tuple(sorted(O));K=O,X,Y
 return (prod(prod(v+1 for v in z) for z in O),K),p,S,T
def candidate(a):
 if not converges(a,19):raise ArithmeticError(a)
 B=tuple(19-2*x for x in a);d=tuple(sum(a[k] for k in S)-19 for S in INC)
 f=tuple(prod(G[B[k]] for k in I)/prod(G[2*d[v]] for v in range(5) if v!=u) if all(d[v]>0 for v in range(5) if v!=u) else None for u,I in enumerate(INC))
 best=None
 if min(d)>0:
  for k,(i,j) in enumerate(E):
   if a[k]!=d[i]+d[j]:continue
   for u in range(5):
    if u in (i,j):continue
    rem=tuple(v for v in range(5) if v not in (i,j,u))
    for v,w in (rem,rem[::-1]):
     L=((weight(B,i,v),weight(B,i,w),19-2*d[j]),(weight(B,j,v),weight(B,j,w),19-2*d[i]),(2*d[v],2*d[w],2*a[k]))
     H=(weight(B,v,w),0,0)
     Z=entry(L,H,f[u])
     if best is None or Z<best:best=Z
 elif min(d)==0:
  g=prod(G[x] for x in B)
  for w in range(5):
   if d[w]!=0:continue
   for c in range(5):
    if c==w:continue
    T=tuple(v for v in range(5) if v not in (w,c))
    if any(d[v]<=0 for v in T):continue
    for p in permutations(T):
     L=(tuple(2*d[v] for v in p),tuple(weight(B,v,w) for v in p))
     H=tuple(weight(B,i,j) for i,j in combinations(p,2))
     fac=g/prod(G[x] for x in sum(L,())+H)
     Z=entry(L,H,fac)
     if best is None or Z<best:best=Z
 assert best is not None
 return best

@lru_cache(None)
def ikern(O):
 P=Counter()
 for I in product(*(range(x+1) for x in O)):
  h=sum(I);z=8-h
  assert z>0
  g=factorial(z-1)*prod(factorial(m+k)//(factorial(k)*factorial(m-k)) for m,k in zip(O,I))
  P[-I[1],-I[0],-z]+=g<<(7-h)
 return P
@lru_cache(128)
def iprod(K):
 X={(0,0,0):1}
 for O in K:
  T={}
  for (a,b,c),x in X.items():
   for (u,v,w),y in ikern(O).items():
    z=(a+u,b+v,c+w);T[z]=T.get(z,0)+x*y
  X=T
 return X

from odd_three_point import _with_measure
from math import factorial,lcm
from time import process_time
from pathlib import Path
q=F(19,2)

from zlib import decompress,compress
from base64 import b64decode,b64encode
import numpy as np
import sys
from pathlib import Path
from time import process_time
if sys.argv[1]=="--files":
 raw=Path(sys.argv[2]).read_bytes()
 oldraw=Path(sys.argv[3]).read_bytes()
else:
 N=int(sys.argv[1]);M=int(sys.argv[2])
 z=sys.stdin.buffer.read(N+M);assert len(z)==N+M
 raw=decompress(b64decode(z[:N],validate=True));oldraw=decompress(b64decode(z[N:],validate=True))
assert sha256(oldraw).hexdigest()=="c5987f9ecc20989aeb76a4d5d0801186a3e7751d9a216017ec4ae03b70dc5b32"
assert sha256(raw).hexdigest()=="2566d2ac271541c2dfb3f98c7101a3f71e165e308254810ea3a02a44a05a2d7f"
def unpack(a):return tuple(map(int,a))
def table(raw):
 T={a:(F(x),F(y)) for z in raw.decode().splitlines() for a,x,y in [z.split('\t')]}
 assert len(T)==len(raw.splitlines())
 return T
old=table(oldraw);assert len(old)==6732 and all(min(deficits(unpack(a)))==3 for a in old)
R=[tuple(l.split('\t')) for l in raw.decode().splitlines()]
idx={a:i for i,(a,c,m) in enumerate(R)};assert len(R)==len(idx)
T={normlabel(a) for a in targets}
if not T<=idx.keys():
 print("NOT COMPLETE",len(T-idx.keys()),sorted(T-idx.keys())[:30],flush=True)
 if "--partial" not in sys.argv:raise ValueError("recipe manifest not complete")
 T&=idx.keys()
n=19
from collections import Counter
def lab(a):return ''.join(map(str,a))
def move(a,r,u):
 b=list(a);b[r]-=1;b[u]+=1;return tuple(b)
RAW=set()
def full(source,v,j):
 a=unpack(source)
 assert converges(a,n) and orbit(a)==a and 0<=v<5 and 0<=j<5 and v!=j
 K=tuple(k for k in range(5) if k not in (v,j));f=POS[tuple(sorted((v,j)))]
 D=-3*n+4*a[f]+2*sum(a[POS[tuple(sorted((v,k)))]] for k in K)
 Q=Counter({source:D});RAW.add(a)
 for k in K:
  r=POS[tuple(sorted((v,k)))];s=POS[tuple(sorted((j,k)))]
  for u,c in ((f,-1),(s,1)):
   b=move(a,r,u);RAW.add(b)
   Q[lab(orbit(b))]+=c*(n-2*a[u]-2)
 return {b:d for b,d in Q.items() if d}

def kind(a):
 d=deficits(a)
 if normlabel(a) in old:return 3
 if min(d)==0:return 0
 if min(d)>0 and any(a[k]==d[i]+d[j] for k,(i,j) in enumerate(E)):return 1
 return -1
keep=set(T);Q={};base=set()
for i,(a,c,m) in reversed(list(enumerate(R))):
 if a not in keep:continue
 d=unpack(m)
 X=full(lab(d[:-2]),d[-2],d[-1]);c=int(c)
 assert X.pop(a)==c!=0
 Q[a]=(c,X)
 for b,k in X.items():
  if b in idx:
   assert idx[b]<i;keep.add(b)
  else:
   assert kind(unpack(b))>=0;base.add(b)
assert set(Q)==keep
print("AFFINE DAG",len(T),len(keep),len(base),Counter(kind(unpack(b)) for b in base),flush=True)
Cu=np.zeros((10,1022),dtype=np.int16);cyc=np.zeros(1022,dtype=np.int16)
for z in range(1,1023):
 U=list(range(5));rank=size=0
 def find(x):
  while U[x]!=x:x=U[x]
  return x
 for d,(i,j) in enumerate(E):
  if z>>d&1:
   size+=1;Cu[d,z-1]=2;i,j=find(i),find(j)
   if i!=j:U[i]=j;rank+=1
 cyc[z-1]=size-rank
RR=sorted(RAW)
margin=min(int((np.array(RR[k:k+512],dtype=np.int16)@Cu-n*cyc).min()) for k in range(0,len(RR),512))
assert margin>0
print("AFFINE CUTS",len(RR),margin,flush=True)
del RAW,RR
start=monotonic();cpu=process_time()
Gset={unpack(x) for x in base if x not in old}|direct
spec={a:candidate(a) for a in sorted(Gset)}
Sig={}
for a,((cost,K),g,S,T0) in spec.items():Sig.setdefault(K,(cost,g,S,T0))
sig=sorted(Sig,key=lambda K:(Sig[K][0],K))
print("DIRECT WORK",len(spec),len(Sig),"families",len({K[0] for K in sig}),"seconds",monotonic()-start,flush=True)
moment={}
for i,(K,U,V) in enumerate(sig):
 for (a,b,t) in iprod(K):
  X=a+U,b+V,t
  if X not in moment:moment[X]=_with_measure(*X,q)
 if i%10000==0:print("COLLECT",i,len(moment),monotonic()-start,flush=True)
D=tuple(lcm(*(r[i].denominator for r in moment.values())) for i in (0,1))
P={z:tuple(int(g[i]*D[i]) for i in (0,1)) for z,g in moment.items()}
assert all(F(P[z][i],D[i])==moment[z][i] for z in moment for i in (0,1))
VQ={}
for i,(K,U,V) in enumerate(sig):
 Y=[0,0]
 for (a,b,t),c in iprod(K).items():
  x,y=P[a+U,b+V,t];Y[0]+=c*x;Y[1]+=c*y
 H=1<<(14*len(K));key=K,U,V
 VQ[key]=tuple(F(Y[j],H*D[j]) for j in (0,1))
 if i<20 or i%251==0:
  _,f,S,T0=Sig[key]
  raw=f*prod(G[38-sum(B)] for B in S)/prod(G[x] for x in T0)
  S=tuple(tuple(F(x,2) for x in Z) for Z in S);T0=tuple(F(x,2) for x in T0)
  assert tuple(f*y for y in VQ[key])==tuple(raw*y for y in _position_integral(S,T0,q))
 if i%10000==0:print("CONTRACT",i,len(sig),monotonic()-start,flush=True)
Y={lab(a):tuple(g*y for y in VQ[K]) for a,((cost,K),g,S,T0) in spec.items()}
Y.update({b:old[b] for b in base if b in old})
def body(T0):
 return ''.join(f"{a}\t{Y[a][0]}\t{Y[a][1]}\n" for a in sorted(T0))
direct0={lab(a) for a in direct}
assert sha256(body(direct0).encode()).hexdigest()=="d768cf9d2fed4bdea8bdad6cb84eff5220706bbf06971400c7e63858b42376c6"
for a,c,m in R:
 if a not in Q:continue
 c,X=Q[a]
 Y[a]=tuple(-sum((x*Y[b][i] for b,x in X.items()),F(0))/c for i in (0,1))
 assert all(c*Y[a][i]+sum((x*Y[b][i] for b,x in X.items()),F(0))==0 for i in (0,1))
A=direct0|T
def arctan(r):
 h=sum((F((-1)**i,(2*i+1)*r**(2*i+1)) for i in range(20)),F(0));return h,h+F(1,41*r**41)
a,b=arctan(5);c,d=arctan(239);pi=(16*a-4*d,16*b-4*c)
assert all(min(Y[k][0]+p*p*Y[k][1] for p in pi)>0 for k in A)
B=body(A)
den=lcm(*(x.denominator for k in A for x in Y[k]))
if "--partial" not in sys.argv:
 assert len(A)==45853
 assert sha256(B.encode()).hexdigest()=="6a0f597fcd0b5cfb1fc82243ec02fb30d988214413cbd6173ebb2c497d8d4051"
 assert sha256(body(T).encode()).hexdigest()=="0a9ff3d641cfb0f24befe531187e3d2703a423e7599c496988856cf5d1d1d2eb"
 assert den==61167741485677688798576640000
print("MIN2 FINISHED",len(A),"/",len(domain),"SHA",sha256(B.encode()).hexdigest(),"noninverse SHA",sha256(body(T).encode()).hexdigest(),"LCM",den,"WALL",monotonic()-start,"CPU",process_time()-cpu,flush=True)
if "--out" in sys.argv:Path(sys.argv[sys.argv.index("--out")+1]).write_text(B)

