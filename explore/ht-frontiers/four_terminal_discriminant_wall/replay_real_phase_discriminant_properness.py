import sympy as s
from sympy.polys.rings import ring
from functools import lru_cache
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

from math import factorial
q=(bs+1)*t/(bs*(1+t)); U0=[]; U1=[]; right=[]
for j,v in enumerate(V):
 p=s.cancel(v.subs(r,1-x)*(2/(1+bs))**j*(1-q*x)**2/x**j)
 a=s.factor(p.subs(x,0))
 ap=s.factor(s.diff(p,x).subs(x,0)+(1+3*q)*a/2)
 U0.append(a);U1.append(ap);right.append(s.factor(p.subs(x,1)))
assert all(s.cancel(c-d)==0 for c,d in zip(U0,[-bs**2/3,-2*bs**2/3,0,0]))
assert all(s.cancel(c-d)==0 for c,d in zip(U1,[-bs*(bs-t)/(6*(1+t)),-bs*(bs-t)/(3*(1+t)),0,0]))
def moment(j):return s.Rational(factorial(2*j),4**j*factorial(j))
assert s.cancel(sum((-1)**j*moment(j)*U0[j] for j in range(4)))==0
assert s.cancel(sum((-1)**j*moment(j+1)*U1[j] for j in range(4))-bs*(bs-t)/(6*(1+t)))==0
assert s.cancel(right[3]+(bs-t)**2*(bs-1)**2/(12*bs**2*(1+t)**2))==0
print('exact symbolic endpoint jets, universal left positive sF slope and right negative leading channel',flush=True)
