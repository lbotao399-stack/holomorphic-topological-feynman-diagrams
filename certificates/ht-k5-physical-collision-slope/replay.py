from fractions import Fraction as F
from math import comb,factorial
def cp(k):
 return {k-2*j:F(comb(k,j),2**k) for j in range(k+1)}
def add(*ps):
 q={}
 for p,m in ps:
  for k,v in p.items():q[k]=q.get(k,F(0))+m*v
 return q
def sech(q,m):
 a,b=(q+m)//2,(q-m)//2
 assert (q+m)%2==0 and a>0 and b>0
 return F(2**(q-1)*factorial(a-1)*factorial(b-1),factorial(q-1))
S=add((cp(2),1),(cp(0),-1))
d=add((cp(2),2),(cp(0),-1))
p=add((cp(4),-1),(cp(2),6),(cp(0),-F(21,8)))
def value(poly,q):
 return sum(a*b*sech(q,i+j)*sech(q,i-j) for i,a in poly.items() for j,b in S.items())/2**(q+1)
v0,v2=value(d,6),value(p,8)
mean=42*v2/v0
print(v0,v2,mean)
assert (v0,v2,mean)==(F(1,60),F(1,630),F(4))
assert F(7,15)*mean*F(36,49)/8==F(6,35)
assert 7*(-F(1439,14700)+F(257,2100))==F(6,35)
print('independent signed collision coefficient = (6/35)sqrt(pi)')
