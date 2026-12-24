import sympy as s
from sympy.polys.rings import ring
r,Tau=s.symbols('r tau');K=s.QQ.frac_field(r,Tau);R,y,E=ring('y,E',K)
rr=K.gens[0];sc=K.from_sympy
a=s.Rational(1);b=s.Rational(2);c=1/Tau;P=1+sc((a+b)/(c-a))*rr;k0=sc((a+b)/2)*(1-rr)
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
  for l,z in enumerate(jet(i,j,t)):V[l]+=sc(s.Rational(af))*z
 assert not V[-1]
 return [s.factor(x.as_expr()) for x in V[:-1]]




x=s.symbols("x")
V=coeffs(0)
L=(1+2*Tau-3*Tau*x)/(1-Tau)
u=[s.cancel(z.subs(r,1-x)/x**j*s.Rational(-2,3)**j) for j,z in enumerate(V)]
print([s.factor(z.subs(x,0)) for z in u])
print([s.factor(s.diff(z,x).subs(x,0)) for z in u])
print(s.factor(sum(c*(s.diff(z,x).subs(x,0)+(1-s.Rational(3,1)*Tau/(1+2*Tau))*z.subs(x,0)/2) for c,z in zip([1,s.Rational(3,2),1,1],u))))

assert [s.factor(z.subs(x,0)) for z in u]==[-s.Rational(4,3),s.Rational(8,3),0,0]
assert [s.factor(s.diff(z,x).subs(x,0)) for z in u]==[0,0,0,0]
mu=(1-Tau)/(2*(1+2*Tau))
W=s.sqrt(L.subs(x,0)/((1-Tau)*(1-2*Tau)))
assert s.factor(((s.Rational(8,3)*W*mu)**2)-s.Rational(16,9)/(1-4*Tau**2))==0
print("exact physical endpoint rows and squared next coefficient passed")

