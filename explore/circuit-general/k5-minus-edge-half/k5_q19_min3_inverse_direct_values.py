from functools import lru_cache
from collections import Counter
from itertools import product,combinations
from functools import lru_cache
from fractions import Fraction as F
from math import factorial
from k5_q15_geometry import E,INC,orbit,converges
from odd_three_point import _position_integral
from time import monotonic
from hashlib import sha256
import sys
n=19;m=9
def deficits(a):
 return tuple(sum(a[k] for k in I)-n for I in INC)
def generate(P):
 for U in product(range(1,10),repeat=4):
  if sum(U)!=n+P[4]:continue
  s=tuple(n+r-u for r,u in zip(P,U));h=sum(s)-2*s[3];assert h%2==0
  for x,y in product(range(1,10),repeat=2):
   z=h//2-x-y
   a=(x,y,s[0]-x-y,U[0],z,s[1]-x-z,U[1],s[2]-y-z,U[2],U[3])
   if converges(a,n):
    assert deficits(a)==P
    yield orbit(a)
PROFILE=((3,3,3,3,7),(3,3,3,4,6),(3,3,3,5,5),(3,3,4,4,5),(3,4,4,4,4))
A=set();T=set()
for p in PROFILE:
 S=set(generate(p));assert not T&S;T.update(S)
 X={a for a in S if any(a[k]==deficits(a)[i]+deficits(a)[j] for k,(i,j) in enumerate(E))}
 print("PROFILE",p,len(S),len(X),flush=True);A.update(X)
print("TOTAL",len(T),len(A),flush=True)
assert len(T)==6732 and len(A)==5274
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

q=F(19,2)
from odd_three_point import _with_measure, _multiply
@lru_cache(None)
def kern(O):
 X=Counter()
 for I in product(*(range(x+1) for x in O)):
  z=int(q-F(3,2))-sum(I)
  assert z>0
  p=F(2)**(int(F(5,2)-q)-sum(I))*factorial(z-1)*prod(factorial(m+k)//(factorial(k)*factorial(m-k)) for m,k in zip(O,I))
  X[-I[1],-I[0],-z]+=p
 return X
@lru_cache(None)
def shape_product(K):
 X={(0,0,0):F(1)}
 for O in K:X=_multiply(X,kern(O))
 return X
@lru_cache(None)
def quad(sig):
 K,U,V=sig;Y=[F(0),F(0)]
 for (a,b,t),c in shape_product(K).items():
  for j,z in enumerate(_with_measure(a+U,b+V,t,q)):Y[j]+=c*z
 return tuple(Y)


start=monotonic()
spec={a:candidate(a) for a in sorted(A)}
Sig={}
for a,((cost,K),g,S,T0) in spec.items():Sig.setdefault(K,(cost,g,S,T0))
print("VALUE WORK",len(spec),len(Sig),"products",len({K[0] for K in Sig}),"time",monotonic()-start,flush=True)
for i,K in enumerate(sorted(Sig,key=lambda K:(Sig[K][0],K))):
 Y=quad(K)
 if i<20 or i%251==0:
  _,f,S,T0=Sig[K]
  raw=f*prod(G[38-sum(B)] for B in S)/prod(G[x] for x in T0)
  assert tuple(f*y for y in Y)==tuple(raw*y for y in _position_integral(tuple(tuple(F(x,2) for x in Z) for Z in S),tuple(F(x,2) for x in T0),q))
 if i%1000==0:print("SIGNATURE",i,len(Sig),monotonic()-start,flush=True)
D={a:tuple(g*y for y in quad(K)) for a,((cost,K),g,S,T0) in spec.items()}
def arctan(r):
 h=sum((F((-1)**i,(2*i+1)*r**(2*i+1)) for i in range(20)),F(0));return h,h+F(1,41*r**41)
a,b=arctan(5);c,d=arctan(239);pi=(16*a-4*d,16*b-4*c)
assert all(min(X+p*p*Y for p in pi)>0 for X,Y in D.values())
def label(a):return ''.join(map(str,a))
body=''.join(f"{label(a)}\t{D[a][0]}\t{D[a][1]}\n" for a in sorted(D))
rest=''.join(label(a)+'\n' for a in sorted(T-A))
print("TABLE SHA",sha256(body.encode()).hexdigest(),"NONINVERSE SHA",sha256(rest.encode()).hexdigest(),"TOTAL",len(D),monotonic()-start,flush=True)
print("CACHE",shape_product.cache_info(),kern.cache_info(),_with_measure.cache_info(),flush=True)
if "--emit" in sys.argv:
 from base64 import b64encode
 from zlib import compress
 for name,U in (("VALUES",body),("NONINVERSE",rest)):
  x=b64encode(compress(U.encode(),9)).decode();print("START",name,len(x),flush=True)
  for i in range(0,len(x),16000):print(name,i//16000,x[i:i+16000],flush=True)

