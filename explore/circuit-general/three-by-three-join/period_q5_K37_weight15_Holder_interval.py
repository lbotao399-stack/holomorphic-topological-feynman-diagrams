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

E={(b'z2^6', b'z3'): F(-46463104, 1576575), (b'z2^5', b'z5'): F(92140288, 444675), (b'z2^4', b'z7'): F(-1203376, 28875), (b'z2^3', b'z3^3'): F(-384, 77), (b'z2^3', b'z9'): F(-1032376, 525), (b'z2^2', b'z3^2', b'z5'): F(368, 11), (b'z2^2', b'z3', b'z5z3'): F(256, 11), (b'z11', b'z2^2'): F(264082, 33), (b'z2^2', b'z5z3z3'): F(-640, 11), (b'z2', b'z3^2', b'z7'): F(4160, 11), (b'z2', b'z3', b'z5^2'): F(1280, 11), (b'z2', b'z3', b'z7z3'): F(960, 11), (b'z2', b'z5', b'z5z3'): F(-1680, 11), (b'z13', b'z2'): F(9534731, 330), (b'z2', b'z7z3z3'): F(-320, 11), (b'z2', b'z5z5z3'): F(448, 11), (b'z3^5',): F(32, 33), (b'z3^2', b'z9'): F(-67750, 99), (b'z3', b'z5', b'z7'): F(11840, 33), (b'z3', b'z9z3'): F(-4640, 99), (b'z3', b'z6z4z1z1'): F(-160, 11), (b'z5^3',): F(-68167, 105), (b'z5', b'z7z3'): F(8, 1155), (b'z5z3', b'z7'): F(1622, 5), (b'z15',): F(-58924193549, 950400), (b'z9z3z3',): F(1832, 99), (b'z7z3z5',): F(3571, 165), (b'z6z4z3z1z1',): F(-160, 11)}

lo,hi=enclose(E)
assert F('0.14754677994170632094441622') < lo < hi < F('0.14754677994170632094441623')
print('Rigorous rational interval: (0.14754677994170632094441622, 0.14754677994170632094441623)')
