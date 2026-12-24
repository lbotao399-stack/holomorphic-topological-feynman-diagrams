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


h,y=s.symbols('h y')

X=s.symbols('X')

z,Vv=s.symbols('z v')
R=[]
for j,w in enumerate(V):
 U=s.factor(s.cancel((1-t)*w.subs(r,1-x)*(2/(1+bs))**j))
 T=s.factor(U.subs({bs:1+h,t:1-h*y,x:1-h*X}))
 R.append(s.factor(s.limit(T/h**j,h,0).subs(X,(1+y)*z/2)*(2/(1+y))**j))
print("scaled weights",R)
Pz=z*(1+z)
op=lambda q:s.cancel(Pz*s.diff(q,z)+(s.diff(Pz,z)/2-Vv*Pz)*q)
R0=s.factor((1+z)*sum(R[j]*Vv**j for j in range(4)))
print("raw",s.factor(R0))
q=1/(1+z)
lead=s.cancel((1+z)*R0).subs(z,-1)/s.cancel((1+z)*op(q)).subs(z,-1)
R0=s.Poly(s.cancel(R0-lead*op(q)),z)
for j in range(R0.degree(),1,-1):
 o=s.Poly(op(z**(j-2)),z)
 R0=s.Poly(s.cancel((R0-R0.nth(j)/o.nth(j)*o).as_expr()),z)
print('reduced',s.factor(R0.nth(0)),s.factor(R0.nth(1)))

Pg=8*y*Vv**3-4*y*(y+1)*Vv**2-(12*y**3+22*y**2+8*y-2)*Vv+(3*y-1)*(y+1)**3
Qg=-4*y*Vv**2+2*y*y*(y+1)*Vv+(y+1)**2*(5*y-1)
assert s.factor(R0.nth(0)+Pg/(12*(y+1)**3))==0
assert s.factor(R0.nth(1)-Vv*Qg/(6*(y+1)**3))==0
assert s.factor(Pg.subs(Vv,(y+1)/3)+(y+1)**3*(31*y+9)/27)==0
assert s.factor(Qg.subs(Vv,(y+1)/2)-(y+1)**2*(y*y+4*y-1))==0
assert s.factor(Qg.subs(Vv,y+1)-(y+1)**3*(2*y-1))==0
assert s.factor(Pg.subs(Vv,(y+1)/2)+3*y*(y+1)**3)==0
assert s.factor(Pg.subs(Vv,y+1)+(y+1)**3*(5*y-1))==0
assert s.factor(s.diff(Pg,Vv).subs(Vv,y+1)-2*(y+1)**2*(2*y+1))==0
assert s.factor(s.rem(Pg,Qg,Vv)-y*(y+1)**2*(2*Vv*(y*y-y-1)+5*y*y+2*y-3))==0
assert s.factor(s.rem(s.diff(Pg,Vv),Qg,Vv)-2*(y+1)*(Vv*(6*y*y-4*y)+9*y*y+7*y-2))==0
a,beta=s.symbols('a beta')
expr=s.cancel((Pg*s.diff(Qg,Vv)-s.diff(Pg,Vv)*Qg).subs(Vv,(y+1)*beta/3)/(y+1)**4)
T=s.Poly(expr.subs(y,s.Rational(1,3)+s.Rational(2,3)*a),a,beta)
n,m=T.degree(a),T.degree(beta)
B=[s.factor(sum(T.coeff_monomial(a**i*beta**j)*s.binomial(k,i)*s.binomial(l,j)/s.binomial(n,i)/s.binomial(m,j) for i in range(k+1) for j in range(l+1))) for k in range(n+1) for l in range(m+1)]
assert min(B)==s.Rational(4,3)
w0=s.symbols('w0')
limP=s.limit(Pg.subs(Vv,(y+1)*w0)/(y*(y+1)**3),y,s.oo)
limQ=s.limit(Qg.subs(Vv,(y+1)*w0)/(y*(y+1)**3),y,s.oo)
assert s.factor(-limP+limQ+(2*w0-3)*(4*w0**2+4*w0-1))==0
print("analytic layer threshold and large-ratio factorizations passed")
