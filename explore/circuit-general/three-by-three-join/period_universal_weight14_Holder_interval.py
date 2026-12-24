from functools import lru_cache
from fractions import Fraction as F
from math import ceil
import re
N=303
# For n >= N+1, n^15 <= 2^(n/2); checked at the first n,
# then (1+1/n)^30 <= 2 propagates the squared inequality.
assert (N+1)**30 <= 2**(N+1) and (N+2)**30 <= 2*(N+1)**30
tail=F(4,2**(N//2))
def indices(w):
 out=[]
 last=-1
 for i,a in enumerate(w):
  if a:out.append(i-last);last=i
 assert last==len(w)-1
 return tuple(out)
@lru_cache(None)
def half(*ix):
 if not ix:return (F(1),F(1))
 assert len(ix)<=15
 A=[F(1)]*(N+1)
 for p in ix[:0:-1]:
  B=[F(0)]*(N+1)
  for j in range(1,N+1):B[j]=B[j-1]+A[j-1]/j**p
  A=B
 s=sum((A[j-1]/(2**j*j**ix[0]) for j in range(1,N+1)),F(0))
 return s,s+tail
def prod(a,b):
 assert a[0]>=0 and b[0]>=0
 return a[0]*b[0],a[1]*b[1]
@lru_cache(None)
def z(*ix):
 w=tuple(y for a in ix for y in (0,)*(a-1)+(1,))
 K=[prod(half(*indices(tuple(1-a for a in w[:k][::-1]))),half(*indices(w[k:]))) for k in range(len(w)+1)]
 return sum((t[0] for t in K),F(0)),sum((t[1] for t in K),F(0))
def enclose(E):
 lo=hi=F(0)
 for mon,c in E.items():
  Q=F(1),F(1)
  for f in mon:
   s,_,h=f.decode().partition('^')
   ns=tuple(map(int,re.findall(r'z(\d+)',s)))
   u,v=z(*ns); p=int(h or 1)
   Q=prod(Q,(u**p,v**p))
  lo+=c*(Q[0] if c>=0 else Q[1])
  hi+=c*(Q[1] if c>=0 else Q[0])
 return lo,hi

E={(b'z2^3', b'z3', b'z5'): F(-5971968, 1), (b'z2^2', b'z3', b'z7'): F(62705664, 5), (b'z2', b'z3', b'z9'): F(470292480, 1), (b'z11', b'z3'): F(-819878436, 1), (b'z2^7',): F(109335829938176, 875875), (b'z2^3', b'z5z3'): F(15925248, 35), (b'z2', b'z5', b'z7'): F(79626240, 1), (b'z2', b'z9z3'): F(13271040, 1), (b'z3^3', b'z5'): F(8709120, 1), (b'z3', b'z5z3z3'): F(10450944, 1), (b'z5', b'z9'): F(-2301371808, 1), (b'z7^2',): F(-1753781794, 1), (b'z11z3',): F(-354162688, 1), (b'z9z5',): F(287731712, 3), (b'z5z3z3z3',): F(3981312, 1)}
lo,hi=enclose(E)
from decimal import Decimal,localcontext
with localcontext() as ctx:
 ctx.prec=55
 for x in [lo,hi]: print(Decimal(x.numerator)/Decimal(x.denominator))

assert F('-1089.5200388080823899244449089093285375') < lo < hi < F('-1089.5200388080823899244449089093285372')
