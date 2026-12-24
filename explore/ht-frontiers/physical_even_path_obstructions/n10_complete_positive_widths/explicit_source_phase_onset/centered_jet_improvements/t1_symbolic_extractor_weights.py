from fractions import Fraction as F
from math import factorial,comb
from itertools import combinations
def e(p,d):
 if d<0:return F(0)
 return sum(prod(q) for q in combinations(p,d))
def prod(v):
 z=F(1)
 for a in v:z*=a
 return z
def fall(l):return [-i for i in range(l)]
def compact(m):return [F(3,2)+j for j in range(m+1,7)]
def raw(n):return [F(3,2)+j for j in range(6-n)]
def direct(l,n):return factorial(n)*e(fall(l)+raw(n),2+l-n)
def by_substitution(l,n):
 return sum((-1)**(m-n)*comb(6-n,m-n)*factorial(m)*e(fall(l)+compact(m),2+l-m)
             for m in range(n,min(6,l+2)+1))
for l in range(5):
 print(l, [direct(l,n) for n in range(l,l+3)])
for l in range(5):
 for n in range(l,7):
  assert direct(l,n)==by_substitution(l,n)
assert all(8*direct(l,n)==int(8*direct(l,n)) for l in range(5) for n in range(l,l+3))
