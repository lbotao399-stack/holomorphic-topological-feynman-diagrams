from collections import Counter
from math import comb
from fractions import Fraction as F
vec=[(0,0),(1,0),(1,1)]
def add(v,w):return (v[0]+w[0],v[1]+w[1])
def mul(a,v):return (a*v[0],a*v[1])
def sub(v,w):return add(v,mul(-1,w))
def poly(weights):
 raw=Counter()
 for (i,j,k),r in zip(((0,1,2),(1,0,2),(2,0,1)),weights):
  d=sub(vec[k],vec[j])
  x=sub(mul(2,vec[i]),add(vec[j],vec[k]))
  for eps in (-1,1):
   raw[add((3,3),mul(3*eps,d))]+=2*r
   for tau in (-1,1):
    raw[add((3,3),add(mul(eps,x),mul(2*tau,d))) ]-=r
 out=Counter()
 for (a,b),n in raw.items():
  assert a>=0 and b>=0
  for i in range(a+1):
   for j in range(b+1):
    out[i,j]+=n*comb(a,i)*comb(b,j)
 return out
for w in [(2,1,1),(1,1,2)]:
 p=poly(w);assert min(p.values())>=0 and p[2,0]+p[0,2]>0
p=poly((2,1,2))
assert {ij:n for ij,n in p.items() if n<0}=={(1,1):-8,(2,2):-10}
for i,j,n in [(2,0,4),(0,2,4),(1,1,-8),(4,0,5),(0,4,5),(2,2,-10)]:p[i,j]-=n
assert min(p.values())>=0 and p[2,0]+p[0,2]>0
# k1 compact sufficiency example: shape D spread <= 1/4, |t|<=1/2.
# log cosh(t)/2 <= t^2/4 gives log B contrast <=9/16 < log 2.
# e^(9/16)<2 via Taylor: 1+x + x^2/(2(1-x/3)).
x=F(9,16);assert 1+x+x*x/(2*(1-x/3))<2
print('all Laurent expansions nonnegative after exact SOS; compact bound verified')
