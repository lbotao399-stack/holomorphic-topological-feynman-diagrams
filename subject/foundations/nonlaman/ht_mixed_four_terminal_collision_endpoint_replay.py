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
U=[s.factor(s.cancel((1-2*Tau)*v).subs({Tau:s.Rational(1,2),r:1-x})) for v in V]
print(U)
P=x*(1-x)*(4-3*x)
Y=s.sqrt(P)
RR=s.cancel(U[0]*(4-3*x));q=1/(4-3*x)
T=lambda q:s.cancel(P*s.diff(q,x)+s.diff(P,x)/2*q)
res=s.cancel((4-3*x)*RR).subs(x,s.Rational(4,3))
RR=s.cancel(RR-res/s.cancel((4-3*x)*T(q)).subs(x,s.Rational(4,3))*T(q))
R=s.Poly(RR,x)
for d in range(R.degree(),1,-1):
 q=x**(d-2); t=s.Poly(P*s.diff(q,x)+s.diff(P,x)/2*q,x)
 R=R-R.nth(d)/t.nth(d)*t
print('Hhat0 row',R)
p1=7335920*Tau**7-21265776*Tau**6+16478024*Tau**5-3281224*Tau**4-1245853*Tau**3+685049*Tau**2-123711*Tau+9971
p2=88726384*Tau**7-176565072*Tau**6+125820568*Tau**5-29717000*Tau**4-7524749*Tau**3+5692771*Tau**2-1139238*Tau+76636
for p,D in [(p1,7962624),(p2,31850496)]:print(s.factor(((2*Tau+1)*p/(-D*Tau**4*(Tau-1))).subs(Tau,s.Rational(1,2))))

Ustar=[s.factor(s.cancel(v/x**j*s.Rational(-2,3)**j)) for j,v in enumerate(U)]
print('u top at x=0', [s.limit(v/x**2,x,0) for v in Ustar])

assert R.nth(0)==-s.Rational(1,3) and R.nth(1)==s.Rational(5,12)
assert [s.limit(v/x**2,x,0) for v in Ustar]==[-s.Rational(3,2),s.Rational(3,2),-s.Rational(1,4),0]
assert sum(a*b for a,b in zip([-s.Rational(3,2),s.Rational(3,2),-s.Rational(1,4)],[s.Rational(1,2),s.Rational(5,4),s.Rational(35,8)]))==s.Rational(1,32)
assert [s.factor(((2*Tau+1)*p/(-D*Tau**4*(Tau-1))).subs(Tau,s.Rational(1,2))) for p,D in [(p1,7962624),(p2,31850496)]]==[-s.Rational(3,256),-s.Rational(3,1024)]
print("collision weight, phase-zero reduction, cyclic rank, and gamma crossover exact checks passed")

