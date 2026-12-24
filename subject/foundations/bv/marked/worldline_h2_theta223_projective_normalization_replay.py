from itertools import combinations
from collections import defaultdict
import sympy as S

# Anti-top coordinates: y,x,w,b,c each in (bar1,bar2,u) order.
# Edge covectors use these rooted increments.
B=[
 (0,1,0,0,0),(1,-1,0,0,0),
 (0,0,1,0,0),(1,0,-1,0,0),
 (0,0,0,1,0),(0,0,0,0,1),(1,0,0,-1,-1),
]
vblocks=[(0,0,1),(1,0,0),(0,1,0),(1,0,0),(0,1,0)]
def wedge(p,q):
 r=defaultdict(int)
 for a,av in p.items():
  for b,bv in q.items():
   if set(a)&set(b):continue
   sg=(-1)**sum(x>y for x in a for y in b)
   r[tuple(sorted(a+b))]+=sg*av*bv
 return {a:v for a,v in r.items() if v}
out={():1}
for edge in B:
 v=[sum(x*y[j] for x,y in zip(edge,vblocks)) for j in range(3)]
 cov=[{(3*k+j,):e for k,e in enumerate(edge) if e} for j in range(3)]
 p=defaultdict(int)
 for j in range(3):
  a,b=[k for k in range(3) if k!=j]
  for m,c in wedge(cov[a],cov[b]).items():p[m]+=(-1)**j*v[j]*c
 out=wedge(out,p)
slot=tuple(k for k in range(15) if k!=2)
sigma=out[slot]
print('sigma', sigma, 'cofactor', out)
assert sigma in (-1,1)
want={tuple(i for i in range(15) if i!=j):sigma*(-1)**j*v
      for j,v in enumerate(sum((list(w) for w in vblocks),[])) if v}
assert out==want
# Conditional second-and-third arm covariance minors.
s1,s2,s3,S0=S.symbols('s1 s2 s3 S',positive=True)
C=S.diag(s1,s2)-S.Matrix([s1,s2])*S.Matrix([[s1,s2]])/S0
assert S.factor(C.det().subs(S0,s1+s2+s3)-s1*s2*s3/(s1+s2+s3))==0
I=S.simplify(S.Rational(1,2)*S.gamma(2)*S.gamma(S.Rational(3,2))/S.gamma(S.Rational(7,2))
             *S.gamma(S.Rational(1,2))*S.gamma(S.Rational(3,2))/S.gamma(2))
assert I==S.pi/15
Cvol=4**5
res=S.expand((-1)**7*Cvol*sigma*S.pi**S.Rational(25,2)*I/8)
assert res==128*S.pi**S.Rational(27,2)/15
print('contact',res)
