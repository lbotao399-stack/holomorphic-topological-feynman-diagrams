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


from fractions import Fraction
R=[((0, 0, 5), 1, {(3,): Fraction(122, 35), (5,): Fraction(-152, 35), (2, 2, 2, 2): Fraction(-1054208, 30625), (3, 5): Fraction(6816, 35), ((5, 3),): Fraction(18176, 175), (9,): Fraction(52, 9)}),
((0, 1, 4), 10, {(3,): Fraction(-43, 35), (5,): Fraction(53, 35), (2, 2, 2, 2): Fraction(-140128, 30625), (3, 5): Fraction(906, 35), ((5, 3),): Fraction(2416, 175), (9,): Fraction(13, 18)}),
((0, 2, 3), 20, {(3,): Fraction(4, 3), (5,): Fraction(-5, 3), (2, 2, 2, 2): Fraction(12064, 2625), (3, 5): Fraction(-26, 1), ((5, 3),): Fraction(-208, 15), (9,): Fraction(-13, 27)}),
((0, 3, 2), 20, {(3,): Fraction(-39, 70), (5,): Fraction(92, 35), (3, 3): Fraction(-3, 2), (2, 2, 2, 2): Fraction(330368, 30625), (3, 5): Fraction(-2136, 35), ((5, 3),): Fraction(-5696, 175), (9,): Fraction(-13, 9)}),
((0, 4, 1), 10, {(3,): Fraction(-187, 175), (5,): Fraction(-191, 350), (3, 3): Fraction(15, 2), (7,): Fraction(-63, 8), (2, 2, 2, 2): Fraction(260768, 153125), (3, 5): Fraction(-1686, 175), ((5, 3),): Fraction(-4496, 875), (9,): Fraction(-52, 45)}),
((0, 5, 0), 2, {(3,): Fraction(1517, 420), (5,): Fraction(-5969, 840), (3, 3): Fraction(-325, 8), (7,): Fraction(2625, 32), (2, 2, 2, 2): Fraction(-13495672, 91875), (3, 5): Fraction(56771, 70), ((5, 3),): Fraction(232684, 525), (9,): Fraction(2327, 108), (3, 7): Fraction(315, 1), (5, 5): Fraction(-350, 1)}),
((1, 1, 3), 20, {(3,): Fraction(-13, 21), (5,): Fraction(17, 21), (2, 2, 2, 2): Fraction(29696, 18375), (3, 5): Fraction(-64, 7), ((5, 3),): Fraction(-512, 105), (9,): Fraction(-13, 54)}),
((1, 2, 2), 60, {(3,): Fraction(5, 42), (5,): Fraction(-17, 21), (3, 3): Fraction(1, 2), (2, 2, 2, 2): Fraction(67744, 18375), (3, 5): Fraction(-146, 7), ((5, 3),): Fraction(-1168, 105), (9,): Fraction(-13, 27)}),
((1, 3, 1), 40, {(3,): Fraction(7, 50), (5,): Fraction(44, 25), (3, 3): Fraction(-3, 2), (2, 2, 2, 2): Fraction(85376, 21875), (3, 5): Fraction(-552, 25), ((5, 3),): Fraction(-1472, 125), (9,): Fraction(-13, 45)}),
((1, 4, 0), 10, {(3,): Fraction(-727, 2100), (5,): Fraction(-8261, 4200), (3, 3): Fraction(-5, 8), (7,): Fraction(273, 32), (2, 2, 2, 2): Fraction(-12713368, 459375), (3, 5): Fraction(53399, 350), ((5, 3),): Fraction(219196, 2625), (9,): Fraction(1703, 540), (3, 7): Fraction(63, 1), (5, 5): Fraction(-70, 1)}),
((2, 2, 1), 30, {(3,): Fraction(34, 525), (5,): Fraction(-2113, 1050), (3, 3): Fraction(-1, 2), (7,): Fraction(21, 8), (2, 2, 2, 2): Fraction(1237024, 459375), (3, 5): Fraction(-2666, 175), ((5, 3),): Fraction(-21328, 2625), (9,): Fraction(-26, 135)}),
((2, 3, 0), 20, {(3,): Fraction(-221, 2100), (5,): Fraction(6647, 4200), (3, 3): Fraction(35, 8), (7,): Fraction(-399, 32), (2, 2, 2, 2): Fraction(-3776264, 459375), (3, 5): Fraction(17677, 350), ((5, 3),): Fraction(65108, 2625), (9,): Fraction(91, 135), (3, 7): Fraction(63, 2), (5, 5): Fraction(-35, 1)})]

from decimal import Decimal,localcontext
out={}
for key,m,D in R:
 E={tuple((''.join('z'+str(y) for y in x) if isinstance(x,tuple) else 'z'+str(x)).encode() for x in w):c for w,c in D.items()}
 lo,hi=enclose(E)
 assert 0<lo<hi and hi-lo<F('1e-23')
 with localcontext() as ctx:
  ctx.prec=37;print(key,Decimal(lo.numerator)/Decimal(lo.denominator),Decimal(hi.numerator)/Decimal(hi.denominator),flush=True)
 out[key]=float((lo+hi)/2)
print('CENSUS',out,flush=True)
