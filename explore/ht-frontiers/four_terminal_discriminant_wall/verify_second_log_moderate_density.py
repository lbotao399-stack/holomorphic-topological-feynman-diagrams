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
from fractions import Fraction as F
from math import comb,factorial
q=(bs+1)*t/(bs*(1+t)); ps=[2,2,1,0]; ZZ=(F(7,5),F(1400001,10**6))
Qs=[s.Poly(s.cancel((1-t)*v.subs(r,1-x)*(2/(1+bs))**j*(1-q*x)**p),x) for j,(v,p) in enumerate(zip(V,ps))]


from math import comb,factorial
z,k=s.symbols('z k')
R=s.Rational
U=[]; Nnorm=0
for j,vv in enumerate(Qs):
 u=s.factor((96*(1-z)*z**2*vv.as_expr()).subs(bs,1/z))
 a,d=s.fraction(u);p=[2,2,1,0][j]
 assert s.expand(d-(1+t)**p)==0
 Nnorm+=sum(map(abs,s.Poly(a,x,z,t).coeffs()))
 pol=s.Poly(a,t)
 assert pol.degree()<=3+p
 U.append(s.Poly(s.expand(sum(c*k**i*(1-k)**(3+p-i) for (i,),c in pol.terms())),x,z,k))
assert Nnorm<15000
from math import lcm

U=[s.Poly(u.as_expr()*(1-(1+z)*k*x)**(2-[2,2,1,0][j]),x,z,k) for j,u in enumerate(U)]
for j,u in enumerate(U):
 raw=96*(1-z)*z**2*(1-t)*V[j].subs(r,1-x)*(2/(1+bs))**j*(1-q*x)**2
 direct=(1-k)**3*raw.subs(bs,1/z).subs(t,k/(1-k))
 assert s.cancel(direct-u.as_expr())==0
@lru_cache(None)
def transf(d,lo,hi):
 den=lcm(int(lo.q),int(hi.q))
 a,b=int(lo*den),int((hi-lo)*den)
 H=lcm(*(comb(d,i) for i in range(d+1)))
 pa=[a**i for i in range(d+1)];pb=[b**i for i in range(d+1)];pd=[den**i for i in range(d+1)]
 tmp=[[comb(i,j)*pa[i-j]*pb[j]*(H//comb(d,j)) for j in range(i+1)] for i in range(d+1)]
 B=[]
 for r in range(d+1):
  B.append([sum(tmp[i][j]*comb(r,j) for j in range(min(i,r)+1))*pd[d-i] for i in range(d+1)])
 return B,den**d*H






Lam,Y,h,Z,K0=s.symbols('Lam Y h Z K0',positive=True)
B=[]
for j,u in enumerate(U):
 p=u.as_expr()
 B.append(s.factor((s.diff(p,z,2)/2+s.diff(p,z,k)*Lam/4+s.diff(p,k,2)*Lam**2/32).subs({z:1,k:s.Rational(1,2)})))
a0=(1+Lam)*(1-3*Lam)/2
A=[s.cancel(B[j]/(x**j*(1-x)**2)) for j in range(3)]
A[0]=s.cancel(A[0]-a0/(1-x))
assert all(s.Poly(a,x) for a in A)
P=s.Poly(A[0]-A[1]+2*A[2],x)
I=sum(c*(1-Y**(i-s.Rational(1,2)))/(i-s.Rational(1,2)) for (i,),c in P.terms())
rho=s.factor(I+Y**(-s.Rational(1,2))*(A[1]-s.Rational(5,2)*A[2]).subs(x,Y)-Y**s.Rational(1,2)*s.diff(A[2],x).subs(x,Y))
assert s.simplify(rho-(6*Lam+2*a0*(s.sqrt(Y)-1/s.sqrt(Y))))==0
W=s.Poly(s.expand(U[0].as_expr().subs({x:1,z:1-h,k:s.Rational(1,2)-h*Lam/4},simultaneous=True)),h)
assert s.cancel(W.nth(3)+3*Lam*(1+Lam)**2/4)==0
nu,c0,v=s.symbols('nu c0 v')
l=1/s.Integer(3)+v/3+nu*v*v
ac=(1+l)*(1-3*l)/2
c=s.series(3*l*(1-l)+ac*(1/v+c0-v/4),v,0,3).removeO().expand()
assert s.expand(c.coeff(v)-s.Rational(1,6)+2*nu+2*c0/3)==0
assert s.expand(c.coeff(v,2)+s.Rational(1,6)+(2*nu+s.Rational(1,6))*c0)==0
star=s.Rational(1,12)-c0/3
assert s.expand(c.coeff(v,2).subs(nu,star)-(-s.Rational(1,6)-c0/3+2*c0*c0/3))==0
print('exact regular moderate density, endpoint spike and next log-tuning threshold coefficients',flush=True)
