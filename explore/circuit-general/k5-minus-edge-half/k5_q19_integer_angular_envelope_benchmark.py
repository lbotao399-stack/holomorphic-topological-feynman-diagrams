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



from time import process_time
import odd_three_point as ang
pick=sorted(A,key=lambda a:sha256(''.join(map(str,a)).encode()).digest())[:1800]
sample_sha=sha256(''.join(''.join(map(str,a))+'\n' for a in pick).encode()).hexdigest()
assert sample_sha=="b11907ec1fc4b10dd834ab0d63c930e726cccdc67cacaca09d877281ae817d84"
print("SAMPLE SHA",sample_sha,flush=True)
spec={a:candidate(a) for a in pick}
sig=sorted({K for (score,K),g,S,T in spec.values()},key=lambda K:(prod(prod(x+1 for x in R) for R in K[0]),K))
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
def iquad(S):
 K,U,V=S;Y=[F(0),F(0)]
 for (a,b,t),c in iprod(K).items():
  for j,z in enumerate(_with_measure(a+U,b+V,t,q)):Y[j]+=c*z
 denom=1<<(14*len(K))
 return tuple(y/denom for y in Y)
def clear_angular():
 for f in (ang._with_measure,ang._triangle,ang._two_sides,ang._harmonic):f.cache_clear()
def run(f):
 clear_angular()
 m=process_time();Q={K:f(K) for K in sig};return Q,process_time()-m
old,to=run(quad)
new,tn=run(iquad)
assert old==new
contents=''.join(f"{''.join(map(str,a))}\t{g*new[K][0]}\t{g*new[K][1]}\n" for a,((cost,K),g,S,T) in sorted(spec.items()))
assert sha256(contents.encode()).hexdigest()=="019f464c8303e302d5bf27c7832836500debca4478c71f8d0b082c52e063da54"
print("INTEGER KERNEL BENCH",len(pick),len(sig),"fraction CPU",to,"integer CPU",tn,"speedup",to/tn,"SHA",sha256(contents.encode()).hexdigest(),flush=True)

from math import lcm
def packed_angular(sig):
 clear_angular()
 start=process_time()
 M={}
 for K,U,V in sig:
  for a,b,t in iprod(K):
   z=(a+U,b+V,t)
   if z not in M:M[z]=_with_measure(*z,q)
 D=tuple(lcm(*(r[i].denominator for r in M.values())) for i in (0,1))
 P={z:tuple(int(g[i]*D[i]) for i in (0,1)) for z,g in M.items()}
 assert all(F(P[z][i],D[i])==M[z][i] for z in M for i in (0,1))
 Q={}
 for K,U,V in sig:
  Y=[0,0];h=1<<(14*len(K))
  for (a,b,t),c in iprod(K).items():
   x,y=P[a+U,b+V,t];Y[0]+=c*x;Y[1]+=c*y
  Q[K,U,V]=tuple(F(Y[i],h*D[i]) for i in (0,1))
 return Q,len(M),D,process_time()-start
V,count,DD,tp=packed_angular(sig)
assert V==old
print("INTEGER ANGULAR BENCH",len(sig),"distinct moments",count,"envelope bits",tuple(d.bit_length() for d in DD),"packed CPU",tp,"original CPU",to,"speedup",to/tp,flush=True)
