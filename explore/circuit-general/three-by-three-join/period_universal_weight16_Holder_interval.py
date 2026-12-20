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

E={(b'z2^8',): F(269919784280037408768, 9008374375), (b'z2^5', b'z3^2'): F(81489494016, 121), (b'z2^4', b'z3', b'z5'): F(67108995072, 11), (b'z2^4', b'z5z3'): F(150995238912, 275), (b'z2^3', b'z3', b'z7'): F(1206613573632, 77), (b'z2^3', b'z5^2'): F(-329267773440, 77), (b'z2^3', b'z7z3'): F(-72668233728, 77), (b'z2^2', b'z3', b'z9'): F(-5581135872, 1), (b'z2^2', b'z5', b'z7'): F(-8761076342784, 55), (b'z2^2', b'z9z3'): F(-21909749760, 1), (b'z11', b'z2', b'z3'): F(-6653326417920, 11), (b'z2', b'z5', b'z9'): F(-33044579389440, 11), (b'z2', b'z7^2'): F(-20239987415040, 11), (b'z11z3', b'z2'): F(-481670737920, 1), (b'z13', b'z3'): F(48803683936608, 55), (b'z11', b'z5'): F(38801088356256, 11), (b'z7', b'z9'): F(409548675170880, 121), (b'z13z3',): F(5988297703680, 11), (b'z11z5',): F(-7669867864320, 121), (b'z2', b'z9z5'): F(1178011607040, 11), (b'z3^3', b'z7'): F(-16311214080, 11), (b'z3^2', b'z5^2'): F(-27962081280, 11), (b'z3^2', b'z7z3'): F(6990520320, 11), (b'z3', b'z7z3z3'): F(31668019200, 11), (b'z3', b'z5z5z3'): F(-183570333696, 55), (b'z5', b'z5z3z3'): F(-43178655744, 11), (b'z7z3z3z3',): F(-115302113280, 11), (b'z5z5z3z3',): F(123666186240, 11), (b'z8z6z1z1',): F(48933642240, 11), (b'z3', b'z5', b'z5z3'): F(585252864, 1)}
lo,hi=enclose(E)
from decimal import Decimal,localcontext
with localcontext() as ctx:
 ctx.prec=56
 for x in [lo,hi]: print(Decimal(x.numerator)/Decimal(x.denominator))

assert F('8299.1516788515943264375687999900582738') < lo < hi < F('8299.1516788515943264375687999900586824')

