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

aa,cc=[s.factor(R0.nth(i).subs(y,1)) for i in [0,1]]
assert s.expand(aa+(Vv+2)*(Vv**2-3*Vv+1)/12)==0
assert s.expand(cc-Vv*(4+Vv-Vv**2)/12)==0


d,u=s.symbols("d u")
U0=s.cancel((1-t)*V[0].subs(r,1-x))
alpha=h*(1+y)/((2+h)*(1-h*y))
f=s.factor(U0.subs({bs:1+h,t:1-h*y,x:1-d})/h)
num=s.cancel(f*(d+alpha)**2)
chi=s.factor(num.subs(d,-alpha))
psi=s.factor(s.diff(num,d).subs(d,-alpha))
print("a limit",s.factor(s.limit(psi,h,0)))
print("b/alpha limit",s.factor(s.limit(chi/alpha,h,0)))

assert s.factor(s.limit(psi,h,0)+(y+1)*(3*y-1)/24)==0
assert s.factor(s.limit(chi/alpha,h,0)+(y+1)/24)==0
z=s.symbols('z',positive=True)
P=[]
for j,v in enumerate(V[:3]):
 U=s.factor(s.cancel((1-t)*v.subs(r,1-z)*(2/(1+bs))**j))
 P.append(s.factor(s.limit(U.subs({bs:1+h,t:1-h*s.Rational(1,3)})/h,h,0)))
assert all(s.Poly(e,z).is_univariate for e in P)
w=s.symbols('w',positive=True)
f=[w**j*s.integrate(p/z**(s.Rational(3,2)+j),(z,w,1)) for j,p in enumerate(P)]
assert s.factor(sum((-1)**j*s.diff(z0,w,j) for j,z0 in enumerate(f)))==s.Rational(1,6)
for j,z0 in enumerate(f):
 for k in range(j):
  assert s.limit(s.diff(z0,w,k),w,0,dir='+')==0
  assert s.limit(s.diff(z0,w,k),w,1,dir='-')==0
print("joint critical residues, bulk constant density, and endpoint terms passed")

aa=-(y+1)*(3*y-1)/24
Bulk=[]
for j,v in enumerate(V[:3]):
 U=s.factor(s.cancel((1-t)*v.subs(r,1-z)*(2/(1+bs))**j))
 p=s.factor(s.limit(U.subs({bs:1+h,t:1-h*y})/h,h,0))
 Bulk.append(s.cancel(p-aa/(1-z)) if j==0 else p)
Bf=[w**j*s.integrate(p/z**(s.Rational(3,2)+j),(z,w,1)) for j,p in enumerate(Bulk)]
D=s.factor(sum((-1)**j*s.diff(a,w,j) for j,a in enumerate(Bf)))
assert s.factor(D.subs(y,s.Rational(1,3))-s.Rational(1,6))==0
assert s.factor(s.diff(D,y).subs(y,s.Rational(1,3))-s.Rational(1,2)-(1-w)/(3*s.sqrt(w)))==0
uu,nu,e=s.symbols('uu nu e',positive=True)
T=2*s.log(2/(1+uu))+2/uu-2+s.log(1-uu**2)
density= -nu/6-s.Rational(1,72)-s.Rational(1,36)-s.log(6)/18+(s.Rational(1,2)+(1-uu**2)/(3*uu))/3-T/18
assert s.factor(s.diff(density,uu)-uu**2/(9*(1-uu**2)))==0
assert s.simplify(s.limit(density,uu,0,dir='+')-(s.Rational(17,72)-nu/6-s.log(24)/18))==0
yl=s.Rational(1,3)+e/3+nu*e**2
m=1-2*e+2*s.log(24)*e**2
poly=s.expand((4-20*yl)+(12*yl**2+28*yl-8)*m)
assert poly.coeff(e,0)==poly.coeff(e,1)==0
assert s.factor(poly.coeff(e,2)-16*(nu-s.Rational(17,12)+s.log(24)/3))==0
print("next bounded-phase density and shifted crossing coefficients passed")
