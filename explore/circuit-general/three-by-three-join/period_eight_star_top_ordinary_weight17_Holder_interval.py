from functools import lru_cache
from fractions import Fraction as F
from math import ceil
import re
N=303
# For n >= N+1, n^17 <= 2^(n/2); checked at the first n,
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
 assert len(ix)<=17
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

E={(b'z2^7', b'z3'): F(74514740477952, 196625), (b'z2^6', b'z5'): F(6170384172633227264, 529904375), (b'z2^5', b'z7'): F(-45682592907534336, 1164625), (b'z2^4', b'z3^3'): F(-411844608, 25), (b'z2^4', b'z9'): F(-44438569185865728, 529375), (b'z2^3', b'z3^2', b'z5'): F(477757440, 1), (b'z2^3', b'z3', b'z5z3'): F(-235339776, 5), (b'z11', b'z2^3'): F(116386009272502272, 148225), (b'z2^3', b'z5z3z3'): F(187564032, 1), (b'z2^2', b'z3^2', b'z7'): F(-10811695104, 5), (b'z2^2', b'z3', b'z5^2'): F(-1706213376, 1), (b'z2^2', b'z3', b'z7z3'): F(-323592192, 1), (b'z2^2', b'z5', b'z5z3'): F(-2059223040, 1), (b'z13', b'z2^2'): F(200138191892333568, 15125), (b'z2^2', b'z7z3z3'): F(941359104, 1), (b'z2^2', b'z5z5z3'): F(-1647378432, 1), (b'z2', b'z3^2', b'z9'): F(-15192576000, 1), (b'z2', b'z3', b'z5', b'z7'): F(-42851450880, 1), (b'z2', b'z3', b'z9z3'): F(-1601617920, 1), (b'z2', b'z5^3'): F(-13370757120, 1), (b'z2', b'z5', b'z7z3'): F(-16974397440, 1), (b'z2', b'z5z3', b'z7'): F(-12208250880, 1), (b'z15', b'z2'): F(-18846534475433472, 605), (b'z2', b'z9z3z3'): F(11056496640, 1), (b'z2', b'z7z3z5'): F(13885562880, 1), (b'z3^4', b'z5'): F(1290240, 1), (b'z3^3', b'z5z3'): F(-19611648, 1), (b'z11', b'z3^2'): F(32032901376, 1), (b'z3^2', b'z5z3z3'): F(281788416, 1), (b'z3', b'z5', b'z9'): F(547971164160, 11), (b'z3', b'z7^2'): F(77486734080, 11), (b'z11z3', b'z3'): F(294174720, 11), (b'z5^2', b'z7'): F(-720570713091072, 3025), (b'z5', b'z9z3'): F(-11317116376064, 605), (b'z5', b'z6z4z1z1'): F(1765048320, 1), (b'z7', b'z7z3'): F(-5340487680, 1), (b'z5z3', b'z9'): F(22647711744, 1), (b'z17',): F(118691007841801184, 9075), (b'z11z3z3',): F(-71976678912, 121), (b'z9z5z3',): F(-284074748928, 605), (b'z9z3z5',): F(-17720658453504, 3025), (b'z7z5z5',): F(128379983966208, 21175), (b'z5z3z3z3z3',): F(-1418231808, 1), (b'z6z6z3z1z1',): F(294174720, 1)}
lo,hi=enclose(E)
from decimal import Decimal,localcontext
with localcontext() as ctx:
 ctx.prec=50
 for x in [lo,hi]:print(Decimal(x.numerator)/Decimal(x.denominator))

assert F('44568.4487594815886133354665732796067') < lo < hi < F('44568.4487594815886133354665732796086')
