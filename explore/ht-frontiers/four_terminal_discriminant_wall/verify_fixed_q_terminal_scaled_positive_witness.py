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

from math import isqrt,factorial
u,h=s.symbols('u h')
Amax=Q(17,200);Pmax=Q(14,5);T=Pmax**2
coeffs=[]
for poly in pols:
 ex=s.Poly(s.expand(poly.as_expr().subs({x:1-u,z:1-h})),u,h)
 coeffs.append([(i,j,Q(c)) for (i,j),c in ex.terms()])
Bcap=sum(max(max(map(abs,bern(p.as_expr(),Q(i,8),Q(i+1,8),1-Amax,Q(1)))) for i in range(8)) for p in pols)
print('Bcap',float(Bcap),flush=True)
assert Bcap <40
@lru_cache(None)
def exp_bounds(t):
 # positive partial sum for exp(t), with geometric tail, followed by inversion
 N=100
 assert t<N+2
 a=Q(1);n=Q(1)
 for j in range(1,N+1):
  a*=t/j;n+=a
 e=a*t/(N+1)/(1-t/(N+2))
 return Q((10**15/(n+e))//1,10**15),Q(-(-10**15/n//1),10**15)
G=10**12
def sqrtI(t):
 a=isqrt(t.numerator*G**2//t.denominator)
 return Q(a,G),Q(a+1,G)
def mul(a,b):
 p=[u*v for u in a for v in b];return min(p),max(p)
def ivpow(a,n):return a[0]**n,a[1]**n
def powrange(lo,hi):return lambda n:(lo**n,hi**n)
def quick_coeff(I1,I2):
 out=[]
 for cset in coeffs:
  v0=v1=Q(0)
  for i,j,c in cset:
   l,h=I1[i][0]*I2[j][0],I1[i][1]*I2[j][1]
   if c<0:l,h=h,l
   v0+=c*l;v1+=c*h
  out.append((v0,v1))
 return out
def norm() -> Q:
 # Two portions: a regular push with u ≤ .8 and the singular remainder u> .8.
 # For the first use x≥.2 and ∫ e^-Y sqrt(Y) ≤ e^-T(sqrt(T)+1/[2sqrt(T)]).
 term1=80*12*exp_bounds(T)[1]*(Pmax+1/(2*Pmax))
 # For the second use total angular arcsine mass and monotone α^-3/2 e^(-.8/α).
 assert 1/(Amax*sqrtI(Amax)[0])<41
 term2=Q(22,7)*40*41*exp_bounds(Q(4,5)/Amax)[1]
 return term1+term2
tail=norm()
print('explicit normalized tail majorant',float(tail),flush=True)
def lower(alpha0,alpha1,NP,NR):
 aa=[(alpha0**j,alpha1**j) for j in range(9)]
 P=[Pmax*i/NP for i in range(NP+1)]
 R=[Q(i,NR) for i in range(NR+1)]
 E=[exp_bounds(i*i) for i in P]
 prox=Q(0)
 c=pg/(1-pg)
 for i in range(NP):
  yl,yh=P[i]**2,P[i+1]**2
  weight=Q(4,3)*(P[i+1]**3-P[i]**3)/NR
  for j in range(NR):
   yl0,yh0=alpha0*yl,alpha1*yh
   dl,dh=yl0*R[j]**2,yh0*R[j+1]**2
   vp=(1-yh0)/(1-dl),min(Q(1),(1-yl0)/(1-dh))
   xp=1-dh,1-dl
   dd=mul(xp,(1+c*dl,1+c*dh))
   D=1/(dd[1]*sqrtI(dd[1])[1]),1/(dd[0]*sqrtI(dd[0])[0])
   assert D[0]>0
   pol=quick_coeff([(dl**k,dh**k) for k in range(9)],aa)
   su=[mul(b,ivpow(vp,k)) for k,b in enumerate(pol)]
   V=[sum(b[i] for b in su) for i in range(2)]
   w=mul(mul(V,D),(E[i+1][0],E[i][1]))[0]*weight
   # Round each rigorous contribution down to a common fixed-denominator integer.
   prox+=Q(w*G//1,G)
 return prox-tail
for i in range(12):
 a,b=Amax*i/12,Amax*(i+1)/12
 v=lower(a,b,40,24)
 print('positive witness chart',i,float(v),flush=True)
 assert v>0
print('exact positive actual source at ξ=1/α uniformly 0<α≤17/200')
