import os
import sympy as s
from sympy.polys.rings import ring
r,Tau,bs=s.symbols('r tau b');K=s.QQ.frac_field(r,Tau,bs);R,y,E=ring('y,E',K)
rr=K.gens[0];sc=K.convert
a=K.one;b=K.gens[2];c=1/K.gens[1];P=1+sc((a+b)/(c-a))*rr;k0=sc((a+b)/2)*(1-rr)
def jet(i,j,sg):
 def mul(z,w):return R.from_dict({(a,b):h for (a,b),h in (z*w).items() if a<=i and b<=j})
 def bp(u,p):
  out=R.zero;z=R.one
  for n in range(i+j+1):
   out+=sc(s.binomial(p,n))*z;z=mul(z,u)
  return out
 kap=mul((b*(a+b)+a*y+E*y)*(1-rr)/(2*b),bp((y-E)/(2*b),-1))-k0
 q=s.Rational(-5,2) if sg=="C" else s.Rational(-3,2)
 F=mul(bp(-y*rr/(c-b),s.Rational(1,2)),bp((-E/(b-a)+E*y*rr/((b-a)*(c-a)))/P,s.Rational(1,2)))
 F=mul(F,bp((y-E)/(2*b),q))
 if sg=="C":F=mul(F,-(b*b-a*a+E*y)*(1-rr)**2/(2*b))
 else:F=-F/2
 out=[K.zero]*(i+j+2)
 for l in range(i+j+1):
  z=F.get((i,j),K.zero)/sc(s.factorial(l))
  if sg=="C":out[l]+=z
  else:out[l]+=(1+2*l)*z;out[l+1]+=2*k0*z
  F=mul(F,kap)
 return out
def coeffs(n):
 ts=[]
 for j,cf in [(n,-s.Rational(4*n*n+8*n+3,3)), (n+1,-(4+s.Rational(8,3)*n)*b*b*(n+1)), (n+2,-s.Rational(4,3)*b**4*(n+1)*(n+2))]:
  if j>0:ts.append((j-1,j,'C',cf))
 ts.append((n,n,'H',s.Rational(2,3)*b*b))
 if n>0:ts.append((n-1,n-1,'H',s.Rational(2,3)))
 V=[K.zero]*(2*n+5)
 for i,j,t,af in ts:
  for l,z in enumerate(jet(i,j,t)):V[l]+=sc(af)*z
 assert not V[-1]
 return [s.factor(x.as_expr()) for x in V[:-1]]






x,t=s.symbols('x t');V=[s.factor(v.subs(Tau,t/bs)) for v in coeffs(0)]
L=(bs+bs*t-(bs+1)*t*x)/(bs-t);P=x*(1-x)*L
vv=[s.factor(s.cancel((1-t)*V[j].subs(r,1-x)*(2/(1+bs))**j*L/x**(j+1))) for j in range(4)]
d=lambda q:s.factor(s.diff(q,x)-q*s.diff(P,x)/(2*P))
A=s.factor(sum((-1)**j*s.factorial(j)*vv[j] for j in range(4)))
B=s.factor(x*(vv[1]-4*vv[2]+18*vv[3])+x*x*(-d(vv[2])+9*d(vv[3]))+x**3*d(d(vv[3])))

de,Y=s.symbols('dd yy')
sub={bs:1/(1-de),x:1-de*Y}
Az=s.cancel(A.subs(sub,simultaneous=True))
Bz=s.cancel(B.subs(sub,simultaneous=True)/de)
Dz=s.cancel((d(B)-A).subs(sub,simultaneous=True))

from fractions import Fraction as F
from math import comb,isqrt
from itertools import product
from functools import lru_cache
Dl=s.cancel(de*Dz)
Ql=s.cancel((x*L).subs(sub,simultaneous=True))
u,v,w=s.symbols('u v w')
@lru_cache(None)
def bern(expr,l,h,dl,dh,dforce=None):
 p=s.Poly(expr.subs({Y:s.Rational(l)+s.Rational(h-l)*u,de:s.Rational(dl)+s.Rational(dh-dl)*v,t:s.Rational(loT)+s.Rational(hiT-loT)*w},simultaneous=True),u,v,w)
 deg=dforce or tuple(max(0,k) for k in p.degree_list());a={i:F(c) for i,c in p.terms()}
 for j,d in enumerate(deg):
  a={i:sum(a.get(i[:j]+(k,)+i[j+1:],0)*F(comb(i[j],k),comb(d,k)) for k in range(i[j]+1)) for i in product(*[range(c+1) for c in deg])}
 return a,deg
loT,hiT=F(1,3),F(3,8)
for lam, factor in [(F(2,5),-1),(F(11,10),1)]:
 N,D=s.fraction(s.cancel(Dl.subs(Y,s.Rational(lam))))
 if D.subs({de:0,t:0})<0: N,D=-N,-D
 for dl,dh in [(F(0),F(1,100)),(F(1,100),F(1,40)),(F(1,40),F(33,1040)),(F(33,1040),F(1,26))]:
  bd=bern(D,F(0),F(0),dl,dh)[0]
  bg=bern(10*factor*N-D,F(0),F(0),dl,dh)[0]
  assert min(bd.values())>0 and min(bg.values())>0
  print(lam,dl,dh,'PASS slope',flush=True)

os._exit(0)  # All eight assertions have run and their output was flushed.
