from functools import lru_cache
from fractions import Fraction as F
from math import ceil
import re
N=303
# For n >= N+1, n^17 <= 2^(n/2); checked at the first n,
# then (1+1/n)^34 <= 2 propagates the squared inequality.
assert (N+1)**34 <= 2**(N+1) and (N+2)**34 <= 2*(N+1)**34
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

E={(b'z2^5', b'z5'): F(36313557368832, 29645), (b'z2^4', b'z7'): F(-53371643904, 1925), (b'z2^3', b'z9'): F(-2724877421568, 245), (b'z11', b'z2^2'): F(2955261687552, 77), (b'z13', b'z2'): F(476604533952, 11), (b'z15',): F(-53556191599536, 385), (b'z2^6', b'z3'): F(-255317999616, 455), (b'z2^3', b'z3^3'): F(-21917122560, 77), (b'z2^2', b'z3^2', b'z5'): F(1022699520, 11), (b'z2^2', b'z3', b'z5z3'): F(4757667840, 11), (b'z2^2', b'z5z3z3'): F(-3682713600, 11), (b'z2', b'z3^2', b'z7'): F(78680678400, 11), (b'z2', b'z3', b'z5^2'): F(26525491200, 11), (b'z2', b'z3', b'z7z3'): F(21946982400, 11), (b'z2', b'z5', b'z5z3'): F(-9667123200, 11), (b'z2', b'z7z3z3'): F(-1841356800, 11), (b'z2', b'z5z5z3'): F(2577899520, 11), (b'z3^2', b'z9'): F(-111429146880, 11), (b'z3', b'z5', b'z7'): F(74674897920, 11), (b'z3', b'z9z3'): F(-25502515200, 11), (b'z5^3',): F(-17077868928, 7), (b'z5', b'z7z3'): F(16536379392, 77), (b'z5z3', b'z7'): F(2272644864, 1), (b'z9z3z3',): F(125867520, 11), (b'z7z3z5',): F(-484382592, 77), (b'z3^5',): F(435456000, 11), (b'z3', b'z6z4z1z1'): F(-6394982400, 11), (b'z6z4z3z1z1',): F(-920678400, 11)}
lo,hi=enclose(E)
assert F('3171.7295952539611537126432979671928956346') < lo < hi < F('3171.7295952539611537126432979671929033581')
print('Weight-fifteen B201 rigorous interval passed.')

