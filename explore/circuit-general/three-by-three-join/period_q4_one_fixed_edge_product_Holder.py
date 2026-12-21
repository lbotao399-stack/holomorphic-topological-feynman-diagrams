from functools import lru_cache
from fractions import Fraction as F
from math import ceil
import re
N=255
# For n >= N+1, n^14 <= 2^(n/2); checked at the first n,
# then (1+1/n)^30 <= 2 propagates the squared inequality.
assert (N+1)**28 <= 2**(N+1) and (N+2)**28 <= 2*(N+1)**28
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
 assert len(ix)<=19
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


S={(b'z3',b'z11'):4911624,(b'z3^3',b'z5'):-1105920,
   (b'z5',b'z9'):7348800,(b'z7^2',):-11336220,
   (b'z3^2',b'z5z3'):-497664,(b'z3',b'z3z5z3'):497664}
E={w:F(-7,720)*c for w,c in S.items()}
lo,hi=enclose(E)
A=F('11.7610828511783908447003211281534083')
B=F('11.7610828511783908447003211281561447')
assert lo<B and A<hi
from decimal import Decimal,localcontext
with localcontext() as ctx:
 ctx.prec=50
 print(Decimal(lo.numerator)/Decimal(lo.denominator))
 print(Decimal(hi.numerator)/Decimal(hi.denominator))
