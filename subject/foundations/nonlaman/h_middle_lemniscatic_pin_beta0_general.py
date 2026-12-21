import sympy as s
from sympy.polys.rings import ring
r,b=s.symbols('r b');K=s.QQ.frac_field(r,b);R,y,E=ring('y,E',K)
rr=K.gens[0];sc=K.from_sympy
a=s.Rational(1);c=b+2;P=1+sc((a+b)/(c-a))*rr;k0=sc((a+b)/2)*(1-rr)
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


T=s.factor((1+r)*coeffs(0)[0]);f=r*(1-r*r)
A=(15*b**4*r**3-18*b**4*r**2-7*b**4*r+2*b**4-15*b**3*r**3-93*b**3*r**2+161*b**3*r+143*b**3-15*b**2*r**3+117*b**2*r**2-143*b**2*r-155*b**2+15*b*r**3-51*b*r**2+43*b*r+109*b+45*r**2-30*r-75)/(144*(b-1)*(1+r))
u=-(b**4-8*b**3-28*b*b+8*b+75)/(144*(b-1))
v=-(b**4+2*b**3+10*b*b-22*b-15)/(48*(b-1))
assert s.cancel(T-u-v*r-s.diff(A,r)*f-A*s.diff(f,r)/2)==0
print('proved exact general b>1 coefficients:',u,v)