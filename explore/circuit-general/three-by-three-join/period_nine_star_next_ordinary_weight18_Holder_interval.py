from functools import lru_cache
from fractions import Fraction as F
from math import ceil
import re
N=383
# For n >= N+1, n^19 <= 2^(n/2); checked at the first n,
# then (1+1/n)^30 <= 2 propagates the squared inequality.
assert (N+1)**38 <= 2**(N+1) and (N+2)**38 <= 2*(N+1)**38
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

E={(b'z2^6', b'z3^2'): F(1712815865856, 5005), (b'z2^5', b'z3', b'z5'): F(-2201308102656, 847), (b'z2^4', b'z3', b'z7'): F(-8672182272, 11), (b'z2^3', b'z3^4'): F(637009920, 11), (b'z2^3', b'z3', b'z9'): F(150782312448, 7), (b'z2^3', b'z5', b'z7'): F(-7142473728, 7), (b'z2^2', b'z3^3', b'z5'): F(-4273274880, 11), (b'z2^2', b'z3^2', b'z5z3'): F(-2972712960, 11), (b'z11', b'z2^2', b'z3'): F(-548935114752, 11), (b'z2^2', b'z3', b'z5z3z3'): F(7431782400, 11), (b'z2^2', b'z5', b'z9'): F(-26542080, 1), (b'z2^2', b'z7^2'): F(34920087552, 5), (b'z2', b'z3^3', b'z7'): F(-48306585600, 11), (b'z2', b'z3^2', b'z5^2'): F(-14863564800, 11), (b'z2', b'z3^2', b'z7z3'): F(-11147673600, 11), (b'z2', b'z3', b'z5', b'z5z3'): F(19508428800, 11), (b'z13', b'z2', b'z3'): F(3998331832320, 11), (b'z2', b'z3', b'z7z3z3'): F(3715891200, 11), (b'z2', b'z3', b'z5z5z3'): F(-5202247680, 11), (b'z11', b'z2', b'z5'): F(-125179084800, 1), (b'z2', b'z7', b'z9'): F(261900656640, 1), (b'z3^3', b'z9'): F(121968107520, 11), (b'z3^2', b'z5', b'z7'): F(-175095889920, 11), (b'z3^2', b'z9z3'): F(5986713600, 11), (b'z3', b'z5^3'): F(735989760, 1), (b'z3', b'z5', b'z7z3'): F(-16973660160, 11), (b'z3', b'z5z3', b'z7'): F(-6851174400, 1), (b'z15', b'z3'): F(-5562805305840, 11), (b'z3', b'z9z3z3'): F(3313336320, 11), (b'z3', b'z7z3z5'): F(5741383680, 11), (b'z5^2', b'z5z3'): F(-1021870080, 1), (b'z13', b'z5'): F(222448079808, 1), (b'z5', b'z7z3z3'): F(-2521497600, 1), (b'z5', b'z5z5z3'): F(2821423104, 1), (b'z11', b'z7'): F(-430735728528, 1), (b'z5z3z3', b'z7'): F(5820014592, 1), (b'z9^2',): F(-115070748800, 3), (b'z3^6',): F(216760320, 11), (b'z3^2', b'z6z4z1z1'): F(1857945600, 11), (b'z3', b'z6z4z3z1z1'): F(1857945600, 11)}
lo,hi=enclose(E)
assert F('11507.46144743067844465101127099568207392153487439520') < lo < hi < F('11507.46144743067844465101127099568207392153487445500')
print('Positive W8 rigorous rational interval passed.')
