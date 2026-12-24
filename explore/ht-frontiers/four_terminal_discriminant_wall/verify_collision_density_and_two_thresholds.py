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





Q=(1+z)*k

Ws=(1+z)/2
P=[s.cancel(a.as_expr().subs(k,s.Rational(1,2))/x**j) for j,a in enumerate(U)]
assert P[3]==0
w=1/(2*(1-x))+3*Ws/(2*(1-Ws*x))
T=P[1]-5*P[2]/2-x*(s.diff(P[2],x)+w*P[2])
R=s.factor(-P[0]+P[1]-2*P[2]+x*s.diff(T,x)+(x*w-s.Rational(1,2))*T)

for p in P:
 assert s.cancel(p.subs(x,0))==0
 assert s.cancel(s.diff(p,x).subs(x,0))==0
 assert s.cancel(p.subs(x,1))==0
target=-x**2*(1-z)**2*(1+z)*(1-Ws*x)**2/(4*(1-x))
assert s.cancel(R-target)==0
print('exact strictly negative collision pushed-density derivative for every 0<z<1',flush=True)

qq=s.symbols('qq')
L=x*(1-x)
fac=(1-z)**2*(1+z)
FL=L*(15*qq**2*x**2-24*qq*x+8)
FR=x*L*(35*qq**2*x**2-60*qq*x+24)
assert s.cancel(P[0]-P[1]+2*P[2]+fac*x*FL.subs(qq,Ws)/4)==0
assert s.cancel(P[0]+fac*FR.subs(qq,Ws)/4)==0
D=[(1-qq*x)*(i*x**(i-1)*L+x**i*(1-2*x)/2)+qq*x**i*L/2 for i in range(4)]
assert s.expand(FL-(1-2*qq*x)*(1-qq*x)-sum(c*d for c,d in zip([-2,2*(qq+2),-6*qq],D)))==0
assert s.expand(FR-(s.Rational(4,3)-(8*qq-1)*x/3)*(1-qq*x)-sum(c*d for c,d in zip([-s.Rational(8,3),2*(4*qq-3)/3,2*(qq+4),-10*qq],D)))==0
def mbox(q,N=300):
 p=F(1);m=F(0);n=F(0);u=F(1)
 for k in range(N+1):
  nextp=p*F(2*k+1,2*k+2)
  m+=p*nextp*u;n+=p*p*u
  p=nextp;u*=q
 err=u/(1-q)
 return m/(n+err),(m+err)/n
for lo,hi,A0,A1,B in [('0.826114765','0.826114767',0,2,1),('0.907502803','0.907502804',-1,8,4)]:
 lo,hi=F(lo),F(hi)
 assert (A0+A1*lo)*mbox(lo)[1]<B<(A0+A1*hi)*mbox(hi)[0]
 print('outward verified exact q interval',lo,hi,'b diagnostics',float(1/(2*hi-1)),float(1/(2*lo-1)),flush=True)
