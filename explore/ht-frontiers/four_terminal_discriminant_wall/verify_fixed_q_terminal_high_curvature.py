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

import itertools
r,Y=s.symbols('r Y')
a,b=Q('.915'),Q(1)
def norm(expr):
 ans=bern(expr,Q(0),Q(1),a,b)
 return max(map(abs,ans))
def prod(seq):
 out=s.S(1)
 for t in seq:out*=t
 return out
cs={};errs={}
for j,P0 in enumerate(pols):
 P0=P0.as_expr();row=s.S(0);err=Q(0)
 for k in range(3):
  m=j-(2-k)
  if m<0:continue
  delta=2-k
  fac=1 if k==2 else (-2*j if k==1 else j*(j-1))
  for p in range(k+1):
   ell=k-p; ff=s.expand(x**(5-j-p)*P0)
   f0=ff.subs(x,1)
   f1=s.diff(ff,x).subs(x,1)+s.Rational(3,2)*s.Rational(pg/(1-pg))*f0
   D0=prod(1+(delta+h)*r for h in range(1,ell+2))*prod(1+(h-2)*r for h in range(p))
   N0=prod(1-h*r for h in range(m))
   c=s.Rational(fac*comb(k,p)*s.factorial(ell))*s.rf(s.Rational(1,2),p)
   mean=(s.Rational(p,1)+s.Rational(1,2))*r/(1+(p-2)*r)
   row+=c*N0/D0*(f0-f1*mean)
   # Half of the uniform second derivative of ff(x) [(1-q)/(1-q*x)]^(3/2).
   C2=(norm(s.diff(ff,x,2))+3*pg/(1-pg)*norm(s.diff(ff,x))+Q(15,4)*pg**2/(1-pg)**2*norm(ff))/2
   errs[j,p,k]=(Q(abs(c)),ell,p,C2)
 cs[j]=s.factor(s.cancel(row))
 print('j exact rational direction degree',j,tuple(s.Poly(v,r,z).degree_list() for v in s.fraction(cs[j])),flush=True)
D=s.lcm([s.fraction(v)[1] for v in cs.values()]);D=s.factor(D)
if D.subs(r,0)<0:D=-D
Ps=[s.Poly(s.cancel(cs[j]*D),r,z) for j in range(4)]
poly=s.Poly(sum(Ps[j].as_expr()*Y**j*(1-Y)**(3-j) for j in range(4)),r,z,Y)
def coeff(P,lo,hi,m=None):
 terms=P.terms(); deg=tuple(map(int,P.degree_list())) if m is None else m
 def trans(d,a,b):
  return [[sum(comb(k,j)*a**(k-j)*(b-a)**j*Q(comb(i,j),comb(d,j)) for j in range(min(i,k)+1)) for k in range(d+1)] for i in range(d+1)]
 mats=[trans(d,l,h) for d,l,h in zip(deg,lo,hi)]
 cr={i:Q(v) for i,v in terms}
 for ax,T in enumerate(mats):
  rg=[range(d+1) for d in deg]
  cr={i:sum(T[i[ax]][j]*cr.get(i[:ax]+(j,)+i[ax+1:],0) for j in rg[ax]) for i in itertools.product(*rg)}
 return min(cr.values()),max(cr.values())

for N in [120]:
 rr=Q(1,N)
 db=coeff(s.Poly(D,r),(Q(0),),(rr,))
 assert db[0]>0
 E=[Q(0)]*4
 for (j,p,k),(c,l,p,C) in errs.items():
  W=(Q(p)+Q(1,2))*(Q(p)+Q(3,2))*rr**2/((1+(p-2)*rr)*(1+(p-1)*rr))
  E[j]+=c*C*W/(1-2*rr)**p
 ps=s.Poly(poly.as_expr()+s.Rational(db[1])*sum(s.Rational(E[j])*Y**j*(1-Y)**(3-j) for j in range(4)),r,z,Y)
 high=[]
 for i in range(16):
  y0,y1=Q(i,20),Q(i+1,20)
  # Since w=n*alpha, w≤4 implies z≥1-4/N.
  high.append(coeff(ps,(Q(0),max(a,1-4*rr),y0),(rr,b,y1))[1])
 for i in range(16,20):
  y0,y1=Q(i,20),Q(i+1,20)
  high.append(coeff(ps,(Q(0),a,y0),(rr,b,y1))[1])
 assert max(high)<0
 print('N',N,'homog upper max',float(max(high)),'all',list(map(float,high)),flush=True)
