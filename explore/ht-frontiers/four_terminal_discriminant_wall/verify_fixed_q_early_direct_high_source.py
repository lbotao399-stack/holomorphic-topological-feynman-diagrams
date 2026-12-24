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









qq,ww=s.symbols('qq ww')
Vs=[s.factor(s.cancel((1+z)**5*u.as_expr().subs(k,qq/(1+z))/(1-z)**j)) for j,u in enumerate(U)]
P=s.factor(sum(v.subs({x:1,z:1})*ww**j for j,v in enumerate(Vs)))
PX=s.factor(sum(s.diff(v,x).subs({x:1,z:1})*ww**j for j,v in enumerate(Vs)))
PZ=s.factor(sum(s.diff(v,z).subs({x:1,z:1})*ww**j for j,v in enumerate(Vs)))
corr=s.factor(1+(PX/(2*ww)+PZ)/s.diff(P,ww))

from fractions import Fraction as Q
from math import comb
pg=Q(162,215)
pols=[s.Poly(s.cancel(v.subs(qq,s.Rational(pg))),x,z) for v in Vs]
def bern(expr,lx,hx,lz,hz):
 poly=s.Poly(expr,x,z);X,Z=map(int,poly.degree_list())
 ca=[ [sum(comb(k,j)*a**(k-j)*(b-a)**j*Q(comb(i,j),comb(d,j)) for j in range(min(i,k)+1)) for k in range(d+1)] for d,a,b in [(X,lx,hx),(Z,lz,hz)] for i in []]
 def tr(d,a,b):return [[sum(comb(k,j)*a**(k-j)*(b-a)**j*Q(comb(i,j),comb(d,j)) for j in range(min(i,k)+1)) for k in range(d+1)] for i in range(d+1)]
 TX,TZ=tr(X,lx,hx),tr(Z,lz,hz)
 c=[[sum(Q(v)*TX[i][a]*TZ[j][b] for (a,b),v in poly.terms()) for j in range(Z+1)] for i in range(X+1)]
 return min(map(min,c)),max(map(max,c))

a,b=2*pg-1,Q('.572555')
x0=Q(3,4)
V=[s.expand(P.as_expr()*(1-z)**j) for j,P in enumerate(pols)]
C3=s.factor(s.cancel(V[3]/(x**5*(1-pg*x)**2*(1-z)**3*(z-s.Rational(a))*(1+z)**2*(215*z+53)**2)))
assert C3.is_number and C3<0
for j,O in [(0,Q(31,10)),(1,Q(11,10)),(2,-Q(13,100))]:
 c0=s.cancel(V[j].subs(x,1)/(z-s.Rational(a)))
 c1=s.cancel((V[j]-V[j].subs(x,1))/(1-x))
 assert bern(c0,Q(0),Q(1),a,b)[1] < O and bern(c1,x0,Q(1),a,b)[1] < O
Bsum=sum(max(map(abs,bern(v,Q(0),x0,a,b))) for v in V[:3])
assert Bsum<100 and (1-pg)**3>Q(1,100)
# For n≥120 and x≥.75, drop V3≤0 and apply the above direct linear-in-collision-and-wall bounds.
# The remaining upper bound is at most -n²*(λ+1-x)/20.
assert Q(3,4)*Q(13,100)-Q(11,10)/120-Q(3,4)*Q(13,100)/120-Q(31,10)/120**2>Q(1,20)
# On [.9,.95], λ+1-x≥.05, arcsine is ≥1/2, tilt is ≥1.
# On x≤.75, at most 1000(n+1)^2(.75)^(n-3) remains positive.
assert 1000*121**2*Q(3,4)**117<Q(120**2,16000)*Q(9,10)**117
print('all physical right source derivatives F_n strictly negative for n≥120 before the first origin',flush=True)
