from functools import lru_cache
from fractions import Fraction as F
from math import ceil
import re
N=191
# For n >= N+1, n^9 <= 2^(n/2); checked at the first n,
# then (1+1/n)^18 <= 2 propagates the squared inequality.
assert (N+1)**18 <= 2**(N+1) and (N+2)**18 <= 2*(N+1)**18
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



E={(b'z2^4',):F(-100224,875),(b'z3',b'z5'):F(1224),(b'z5z3',):F(1728,5),
   (b'z7',):F(-756),(b'z3^2',):F(288)}
from decimal import Decimal,localcontext
lo,hi=enclose(E)
with localcontext() as ctx:
 ctx.prec=37;print('Holder',Decimal(lo.numerator)/Decimal(lo.denominator),Decimal(hi.numerator)/Decimal(hi.denominator))
