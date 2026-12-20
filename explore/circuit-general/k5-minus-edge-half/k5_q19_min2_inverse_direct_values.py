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
start=monotonic();cpu=process_time()
spec={a:candidate(a) for a in sorted(direct)}
Sig={}
for a,((cost,K),g,S,T) in spec.items():Sig.setdefault(K,(cost,g,S,T))
sig=sorted(Sig,key=lambda K:(Sig[K][0],K))
print("DIRECT SHAPES",len(spec),len(Sig),"families",len({K[0] for K in sig}),"seconds",monotonic()-start,flush=True)
moment={}
for i,(K,U,V) in enumerate(sig):
 for (a,b,t) in iprod(K):
  X=a+U,b+V,t
  if X not in moment:moment[X]=_with_measure(*X,q)
 if i%5000==0:print("COLLECT MOMENTS",i,len(moment),monotonic()-start,flush=True)
D=tuple(lcm(*(r[i].denominator for r in moment.values())) for i in (0,1))
P={z:tuple(int(g[i]*D[i]) for i in (0,1)) for z,g in moment.items()}
assert all(F(P[z][i],D[i])==moment[z][i] for z in moment for i in (0,1))
print("ENVELOPE",len(moment),tuple(d.bit_length() for d in D),"seconds",monotonic()-start,flush=True)
Q={}
for i,(K,U,V) in enumerate(sig):
 Y=[0,0]
 for (a,b,t),c in iprod(K).items():
  x,y=P[a+U,b+V,t];Y[0]+=c*x;Y[1]+=c*y
 H=1<<(14*len(K));key=K,U,V
 Q[key]=tuple(F(Y[j],H*D[j]) for j in (0,1))
 if i<20 or i%251==0:
  _,f,S,T=Sig[key]
  raw=f*prod(G[38-sum(B)] for B in S)/prod(G[x] for x in T)
  S=tuple(tuple(F(x,2) for x in Z) for Z in S);T=tuple(F(x,2) for x in T)
  assert tuple(f*y for y in Q[key])==tuple(raw*y for y in _position_integral(S,T,q))
 if i%5000==0:print("INTEGER-CONTRACT",i,len(sig),monotonic()-start,flush=True)
R={a:tuple(g*y for y in Q[K]) for a,((cost,K),g,S,T) in spec.items()}
def arctan(r):
 h=sum((F((-1)**i,(2*i+1)*r**(2*i+1)) for i in range(20)),F(0));return h,h+F(1,41*r**41)
a,b=arctan(5);c,d=arctan(239);pi=(16*a-4*d,16*b-4*c)
assert all(min(X+p*p*Y for p in pi)>0 for X,Y in R.values())
body=''.join(f"{normlabel(a)}\t{R[a][0]}\t{R[a][1]}\n" for a in sorted(R))
print("DIRECT COMPLETE",len(R),"SHA",sha256(body.encode()).hexdigest(),"wall",monotonic()-start,"CPU",process_time()-cpu,flush=True)
dd=lcm(*(x.denominator for y in R.values() for x in y));print("RATIONAL BITS",max(x.denominator.bit_length() for y in R.values() for x in y),max(abs(x.numerator).bit_length() for y in R.values() for x in y),"LCM",dd,dd.bit_length(),flush=True)
if "--out" in sys.argv:
 Path(sys.argv[sys.argv.index("--out")+1]).write_text(body)
if "--emit" in sys.argv:
 from base64 import b64encode
 from zlib import compress
 d=b64encode(compress(body.encode(),9)).decode()
 print("START VALUES",len(d),flush=True)
 for i in range(0,len(d),18000):print("VALUES",i//18000,d[i:i+18000],flush=True)
