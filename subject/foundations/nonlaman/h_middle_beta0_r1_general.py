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



T=s.factor((1+r)*coeffs(1)[0]);f=r*(1-r*r)
# Solve exact Hermite identity (coefficient extraction then verification) at the NEW R1 order.
z=s.symbols('z0:8');A=sum(z[k]*r**k for k in range(6))/(1+r)**2
T0=s.cancel(T-z[6]-z[7]*r-f*s.diff(A,r)-A*s.diff(f,r)/2).as_numer_denom()[0].as_poly(r)
sol=s.solve(T0.all_coeffs(),z)
U=3*b**6+76*b**5+339*b**4+496*b**3-1419*b**2-4220*b+4245
V=3*b**7-7*b**6-341*b**5-591*b**4+1373*b**3+2007*b**2-1115*b-849
common=4608*b**2*(b-1)**2
assert s.cancel(sol[z[6]]+U/common)==0
assert s.cancel(sol[z[7]]+3*V/(common*(b+1)))==0
assert s.cancel(T-sol[z[6]]-sol[z[7]]*r-f*s.diff(A.subs(sol),r)-A.subs(sol)*s.diff(f,r)/2)==0
A0=b**4-8*b**3-28*b*b+8*b+75
B0=b**4+2*b**3+10*b*b-22*b-15
assert s.gcd(A0,B0)==1
J=29*b**8+272*b**7+280*b**6-2896*b**5-6338*b**4+3872*b**3+13160*b**2+10560*b+837
assert s.expand(A0*V-(b+1)*B0*U+4*b*(b-1)*J)==0
print('exact beta=0 R1 elliptic reduction and root numerator factor pass')
