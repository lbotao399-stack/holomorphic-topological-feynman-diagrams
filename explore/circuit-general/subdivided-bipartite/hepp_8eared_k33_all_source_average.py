"""All-source ear averaging of the exact unmarked twelve-loop graph."""
from fractions import Fraction as F
import sympy as S
from random import Random
from math import prod

L=S.symbols('lambda0:4')
d1,d2=L[0]-L[2],L[1]-L[3]
s1,s2=L[0]+L[2],L[1]+L[3]
FA=S.expand(d1*d2*(d1*d1-d2*d2))
FB=S.expand(d1*d2*(s1-s2)*(s1+s2))
E=tuple((4,i) for i in range(4))+tuple((i,(i+1)%4) for i in range(4))
def D(f,a,b):
 return (f.diff(L[b]) if b<4 else 0)-(f.diff(L[a]) if a<4 else 0)
def average(poly,mu):
 g=poly
 for (a,b),u in zip(E,mu):
  d2=D(D(g,a,b),a,b)
  d4=D(D(d2,a,b),a,b)
  g=S.expand(g+u*u*d2/24+u**4*d4/1920)
 return g
assert average(FA,(1,)*8)==FA and average(FB,(1,)*8)==FB
rng=Random(7113)
for _ in range(6):
 lam=[S.Rational(rng.randrange(-4,5),3) for i in range(4)]
 mu=[S.Rational(rng.randrange(-3,4),2) for i in E]
 rr=S.symbols('r0:8')
 vals=lam[:]
 for u,(a,b),r in zip(mu,E,rr):
  if a<4:vals[a]-=u*r
  if b<4:vals[b]+=u*r
 for poly in (FA,FB):
  T=S.Poly(poly.subs(dict(zip(L,vals)),simultaneous=True),*rr)
  naive=sum(c*prod(S.Rational(1,2**k*(k+1)) if k%2==0 else 0 for k in J) for J,c in T.terms())
  assert naive==average(poly,mu).subs(dict(zip(L,lam)))
A1=F(13850671,81081000);A2=F(-14370613,830269440)
# Rational pi enclosure from Machin's formula and alternating Taylor series.
def arctan(x,N):
 S=sum((-1)**k*x**(2*k+1)/(2*k+1) for k in range(N))
 T=S+(-1)**N*x**(2*N+1)/(2*N+1)
 return min(S,T),max(S,T)
a,b=arctan(F(1,5),30);c,d=arctan(F(1,239),12)
lo=16*a-4*d;hi=16*b-4*c
assert lo>0 and A1+A2*lo*lo<0
print('uniform and nonuniform exact averaging checks; A<0 by rational pi bound')
print('all μ=1 finite source overall coefficient of (π^10,π^12)',96*A1/2**8,96*A2/2**8)
