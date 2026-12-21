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



V=coeffs(0);T=s.factor((1+r)*((1-r)*V[0]/2+V[1]/(1+b)));f=r*(1-r*r)
z=s.symbols('z0:7');A=sum(z[k]*r**k for k in range(5))/(1+r)
poly=s.cancel(T-z[5]-z[6]*r-s.diff(A,r)*f-A*s.diff(f,r)/2).as_numer_denom()[0].as_poly(r)
sol=s.solve(poly.all_coeffs(),z)
assert s.cancel(T-sol[z[5]]-r*sol[z[6]]-s.diff(A.subs(sol),r)*f-A.subs(sol)*s.diff(f,r)/2)==0
assert s.cancel(sol[z[5]]+(b**4-7*b**3-31*b*b+13*b+60)/(144*(b-1)))==0
assert s.cancel(sol[z[6]]+(b+1)*(2*b+7)*(b*b+8*b-15)/(240*(b-1)))==0
assert (sol[z[5]].subs(b,2),sol[z[6]].subs(b,2))==(s.Rational(13,24),-s.Rational(11,16))
assert (sol[z[5]].subs(b,3),sol[z[6]].subs(b,3))==(1,-s.Rational(39,20))
t=s.symbols('t')
S2=(26-33*t)/(23-13*t);S3=(1-s.Rational(39,20)*t)/(1-s.Rational(3,2)*t)
P=483*t*t-283*t+60
assert s.cancel(S2-S3-P/(10*(3*t-2)*(13*t-23)))==0
assert s.discriminant(P,t)==-35831
print('exact phase-normalized derivative reductions and positive relative-slope comparison pass')
