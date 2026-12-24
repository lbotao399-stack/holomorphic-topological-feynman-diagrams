import sympy as s
from sympy.polys.rings import ring
from fractions import Fraction as F
from functools import lru_cache
from math import factorial,comb,isqrt
from itertools import product
r,Tau,bs=s.symbols('r tau b')
K=s.QQ.frac_field(r,Tau,bs); R,y,E=ring('y,E',K)
rr=K.gens[0]; sc=K.convert; b=K.gens[2]; c=1/K.gens[1]; P=1+sc((1+b)/(c-1))*rr; k0=sc((1+b)/2)*(1-rr)
def jet(i,j,sg):
 def mul(z,w):
  return R.from_dict({(a,b):h for (a,b),h in (z*w).items() if a<=i and b<=j})
 def bp(u,p):
  out=R.zero; z=R.one
  for n in range(i+j+1):
   out+=sc(s.binomial(p,n))*z;z=mul(z,u)
  return out
 kap=mul((b*(1+b)+y+E*y)*(1-rr)/(2*b),bp((y-E)/(2*b),-1))-k0
 pol=mul(bp(-y*rr/(c-b),s.Rational(1,2)),bp((-E/(b-1)+E*y*rr/((b-1)*(c-1)))/P,s.Rational(1,2)))
 pol=mul(pol,bp((y-E)/(2*b),s.Rational(-5 if sg=='C' else -3,2)))
 pol=mul(pol,-(b*b-1+E*y)*(1-rr)**2/(2*b)) if sg=='C' else -pol/2
 out=[K.zero]*(i+j+2)
 for l in range(i+j+1):
  h=pol.get((i,j),K.zero)/sc(factorial(l))
  if sg=='C':out[l]+=h
  else:out[l]+=(1+2*l)*h;out[l+1]+=2*k0*h
  pol=mul(pol,kap)
 return out
vs=[K.zero]*5
for i,j,sg,wt in ((0,1,'C',-4*b*b),(1,2,'C',-sc(s.Rational(8,3))*b**4),(0,0,'H',sc(s.Rational(2,3))*b*b)):
 for l,h in enumerate(jet(i,j,sg)):vs[l]+=wt*h
assert vs[-1]==0
x,t=s.symbols('x t')
V=[s.factor(v.as_expr().subs(Tau,t/bs)) for v in vs[:-1]]
L=(bs+bs*t-(bs+1)*t*x)/(bs-t)
p=x*(1-x)*L
vv=[s.factor(s.cancel((1-t)*V[j].subs(r,1-x)*(2/(1+bs))**j*L/x**(j+1))) for j in range(4)]
d=lambda q:s.factor(s.diff(q,x)-q*s.diff(p,x)/(2*p))
A=s.factor(sum((-1)**j*factorial(j)*vv[j] for j in range(4)))
B=s.factor(x*(vv[1]-4*vv[2]+18*vv[3])+x*x*(-d(vv[2])+9*d(vv[3]))+x**3*d(d(vv[3])))
Z,den=s.fraction(s.factor(d(B)-A))
assert s.factor(den-96*(bs-1)*(x-1)**3*((bs+1)*t*x-bs*t-bs)**2)==0
