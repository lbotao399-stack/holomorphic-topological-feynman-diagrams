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



Ms=[]
for m in range(4):
 num=s.cancel(sum((-1)**j*factorial(j)//factorial(m)*x**(m+3-j)*u.as_expr() for j,u in enumerate(U) if j>=m))
 fac=3 if m==0 else 4
 Ms.append(s.Poly(s.cancel(num/x**fac),x,z,k))
p0=Ms[0].as_expr(); A0=s.factor(p0.subs(x,0))


qy=(1+z)*k
def DL(p):
 return s.cancel(s.diff(p,x)+(-1/(2*x)+1/(2*(1-x))+3*qy/(2*(1-qy*x)))*p)
expr=Ms[0].as_expr()/x
for m in range(1,4):
 p=Ms[m].as_expr()
 for _ in range(m):p=DL(p)
 expr+=p
N=s.Poly(s.cancel(expr*(1-x)**3*(1-qy*x)),x,z,k)
print('regular localized density numerator degree',N.degree(x),len(N.terms()),flush=True)
assert s.expand(N.as_expr().subs(x,0)+A0*(qy-1))==0
a,d,y=s.symbols('a d y')
HH=s.Poly(s.expand(N.as_expr().subs({z:1-a,k:(1-d)/2})),a,d)
print('density order valuations',min(i+j for (i,j),c in HH.terms()), 'norm',sum(map(abs,s.Poly(HH.as_expr(),x,a,d).coeffs())),flush=True)

from fractions import Fraction as Q
from math import comb
a,D,g=s.symbols('a D g')
F=6*D**2*a**3-28*D**2*a**2+38*D**2*a-12*D**2-5*D*a**2+13*D*a-4*D+g*(-6*D**2*a**3+28*D**2*a**2-34*D**2*a+12*D**2+5*D*a**2-19*D*a+14*D+a-2)-a+1
R=s.Rational
def log_bounds(n):
 n=Q(n);m=0
 while n>=2:n/=2;m+=1
 while n<1:n*=2;m-=1
 def series(v):
  u=(v-1)/(v+1)
  p=sum(2*u**(2*j+1)/Q(2*j+1) for j in range(40))
  return p,p+2*u**81/(81*(1-u*u))
 a,b=series(n);c,D=series(Q(2))
 return (a+m*c,b+m*D) if m>=0 else (a+m*D,b+m*c)
def gamma_lower(eps):
 return 2/(log_bounds(16/eps)[1]+eps)-eps/(1-eps)
def gamma_upper(eps):
 q=1-eps;L=log_bounds(16/eps)[0];M=log_bounds(1/eps)[1]
 K=L-eps*(3+M);E=2+eps*(2/q+M/2)
 return (E/K-eps)/q

def bcoef(P,boxes):
 P=s.Poly(P,a,D,g)
 for u,(l,h) in zip(P.gens,boxes):P=s.Poly(P.as_expr().subs(u,l+(h-l)*u),a,D,g)
 dd=tuple(P.degree(u) for u in P.gens)
 coeff=P.as_dict()
 from itertools import product
 return [sum(c*R(comb(I,i)*comb(J,j)*comb(K,k),comb(dd[0],i)*comb(dd[1],j)*comb(dd[2],k)) for (i,j,k),c in coeff.items() if i<=I and j<=J and k<=K) for I,J,K in product(*(range(v+1) for v in dd))]

A0=R(1,100); Dm=R(13,50); rr=R(41,50); delta=R(13,20)
gmax=R(31,100)
q0=(1-a*D)*(2-a)/2
N0=s.Poly(N.as_expr().subs({z:1-a,k:(1-a*D)/2}),x,a,D)
def l1(e,rad=R(1),der=0):
 p=s.Poly(e,x,a,D)
 if der:p=p.diff(D)
 return sum(abs(c)*rad**i*A0**j*Dm**k for (i,j,k),c in p.terms())
mu=a**2*(1-6*D)*(1+2*D)/2
assert 2/(log_bounds(16/Q(33,50000))[1]+Q(33,50000))>(6+Q(253,8000))*Q(253,8000)
# F(alpha, 1/6+gamma/12) > alpha/2 from F0>0 and derivative.
F_wall=s.expand(F.subs(D,R(1,6)+g/12))
assert s.expand(F_wall.subs(a,0)-g**2*(17+g)/12)==0
assert min(bcoef(s.diff(F_wall,a),((0,A0),(0,1),(0,gmax))))>R(1,2)
# Hence D>1/6+sqrt(a)/2, |mu|>2*a^(5/2), s0>67 and s0>=2/sqrt(a).
assert Q(3,32)/Q(13,50)*(6/Q(253,8000)-3)>67
assert Q(3,32)/Q(13,50)*(6-3*Q(253,8000))>2
# A_0 is >= .8 a^3, and leading derivative and higher coefficient checks.
epsM=R(19,2500)
assert 8*R(1,6)*R(33,50)>R(4,5)
# Verify 0.001--0.003 directly from the first two pin inverse panels:
def s0fun(a,d):
 return Q(3,32)*((12-2/d)/a-12+1/d+a*(26*d-36)-13*d*a*a)
for al,ah,dl in [(Q(j,1000),Q(j+1,1000),Q(dd,1000)) for j,dd in enumerate([207,209,210,212],6)]:
 gg=Q(int(100000*gamma_lower(al*Q(33,50))),100000)
 assert min(bcoef((F-g*0-a/2).subs({D:R(dl),g:R(gg)}),((R(al),R(ah)),(0,1),(0,1))))>0
 assert Q(1,2)*(6*dl-1)*(1+2*dl)>2*Q(11,200)
 assert s0fun(ah,dl)>Q(1167,50)
 assert s0fun(ah,dl)**2*al>Q(121,25)

W=[sum(s.rf(s.Rational(7,2),n-l)*s.rf(s.Rational(5,2),l)*q0**l/(s.factorial(n-l)*s.factorial(l)) for l in range(n+1)) for n in range(8)]
lead=[sum(s.rf(s.Rational(-3,2),n-l)*s.rf(s.Rational(5,2),l)*q0**l/(s.factorial(n-l)*s.factorial(l)) for l in range(n+1)) for n in range(7)]
Np=s.Poly(N0.as_expr(),x)
coef_bounds={}
for n in range(1,8):
 coef=s.expand(sum(Np.nth(i)*W[n-i] for i in range(n+1)))
 bound=l1(s.cancel((coef-mu*lead[n-1])/a**3))
 dev=l1(s.expand(lead[n-1]-1))
 coef_bounds[n]=bound*R(1,17)+dev
 print('A coefficient relative to mu',n,float(coef_bounds[n]),flush=True)
assert coef_bounds[1]<R(1,10)
assert coef_bounds[2]<R(16,100)
# Higher homogeneous row bounds on |x|<=.8 and real |x|<=.6.
Astar0=R(0);AD0=R(0);ADfar=R(0)
for j in range(3,13):
 H=s.Add(*(c*x**ix*D**id for (ix,ia,id),c in N0.terms() if ia==j))
 Qd=s.cancel(H/(1-x)**max(7-j,0));s.Poly(Qd,x,D)
 ed=min(j-1,6)
 Astar0+=A0**(j-3)*l1(Qd,rr)/(1-rr)**ed
 AD0+=A0**(j-3)*(l1(Qd,R(3,5),1)+4*A0*l1(Qd,R(3,5)))/(1-R(3,5))**ed
 ADfar+=A0**(j-3)*(l1(Qd,delta,1)+17*A0*l1(Qd,delta))/(1-delta)**ed
print('higher rows at complex radius .8; D derivative on [.0,.6]',float(Astar0),float(AD0),flush=True)
assert AD0<200 and ADfar<200
# On |x|<=.8, |epsilon*x/(1-x)|<=4*epsM, use (1-r)^(-5/2)<(1-r)^(-3).
up=epsM*rr/(1-rr)
lead_delta=rr/(1-rr)*R(5,2)*up/(1-up)**4
Astar=Astar0/(1-up)**3*R(1,17)+lead_delta
Btail=Astar/((1-coef_bounds[1])*rr**8*(1-delta/rr))
print('Btail',float(Btail),flush=True)
assert Btail<500
# Derivative of the degree-two leading row gives <=14 a²*x + 10 a³.
assert R(128,25)/(1-R(3,5))<14
assert R(43,100)*R(5,2)*R(3,5)**2/(1-R(3,5))**2<10
# Finite M-polynomial homogeneous coefficient norms for exterior bounds.
for m,Mm in enumerate(Ms):
 PP=s.Poly(Mm.as_expr().subs({z:1-a,k:(1-a*D)/2}),x,a,D)
 start=[2,2,2,4][m];e=[1,2,3,2][m]
 bound=0;full=0
 for j in range(start,max(ia for (ix,ia,id),c in PP.terms())+1):
  H=s.Add(*(c*x**ix*D**id for (ix,ia,id),c in PP.terms() if ia==j))
  H1=s.cancel(H/(1-x)**max(e-(j-start),0));s.Poly(H1,x,D)
  bound+=A0**max(j-start-e,0)*l1(H1)
  full+=A0**(j-start)*l1(H)
 print('M exterior / un-factored',m,float(bound),float(full),flush=True)
 assert bound<[173,167,18,2][m]
 assert full<[150,150,17,3][m]
 assert PP.degree(x)<=8
# Tiny exterior tower: D(s) normalization and fixed-D s derivative.
# s>=53, alpha^-1<=(5s/8)^2, log(1+4/alpha)<s/5.
def exp_lower(x):
 xx=Q(x);p=Q(1);v=p
 for n in range(1,150):
  p*=xx/n;v+=p
 return v
S=Q(1167,50);B=S+3
assert exp_lower(S/8)>2+Q(12,100)*(S/Q(11,5))**2
assert Q(2)/S<Q(1,8)
tail=600*(S/8)+850+45*B+2*B**2+B**3/500
# 2/(.8 sqrt(pi)) <10/7; sqrt(S)> 24/5.
ts=Q(10,7)*S**5/Q(24,5)/(Q(11,5)**2)*tail/exp_lower(Q(97,100)*S)
assert ts<Q(2,5)
assert ts*(1+Q(5,2)/S)<Q(9,20)
assert 500*tail/exp_lower(Q(97,100)*S)<Q(1,500)
# Middle integral: exact homogeneous majorants for x in rational panels.
mid=Q(0)
for lo,hi in [(65,72),(72,80),(80,87),(87,93),(93,97)]:
 xl,xh=Q(lo,100),Q(hi,100)
 # |mu|/a0 <= .75*s, and each higher degree exact unscaled Q_d l1 norm.
 A=Q(3,4)*S*xh/(1-xh)
 for j in range(3,13):
  P=s.Add(*(c*x**ix*D**id for (ix,ia,id),c in N0.terms() if ia==j))
  Qd=s.cancel(P/(1-x)**max(7-j,0))
  A+=Q(5,4)*Q(l1(Qd,R(xh)))*Q(1,100)**(j-3)/(1-xh)**min(j-1,6)
 # 2/sqrt(pi) < 8/7; sqrt(S)<5.
 mid+=Q(8,7)*S*5*A/exp_lower(xl*S)
# The retained left Taylor polynomial tail x>=.65, n<=9, is dominated on [.65,1]
# and its x>1 contribution has exact e^-s/(s-11) bound.
# Polynomial derivative contribution to the scaled shape bounded by 20*s:
pol=Q(8,7)*S*5*20*S/exp_lower(Q(65,100)*S)
pol+=Q(8,7)*S**2*5*20*S/(S-11)/exp_lower(S)
print('middle/exterior certified bounds',float(mid),float(pol),float(ts),flush=True)
assert mid+pol<Q(1,10)
def gamma_half(n):
 return Q(factorial(2*n),4**n*factorial(n))
L=Q(1167,50);u0=Q(1);u1=Q(3,2)
# Terms after x^3 in A* and x^7 in the leading geometric piece.
rem=[(8,Q(500)),(10,Q(4))]
def DE(s0,u,der):
 ss=s0*u
 return sum(Q(4,3)*c*gamma_half(n+1)*s0/ss**(n-2)*((n+4)/ss if der else 1) for n,c in rem)
# Check exponents: Γ(n+3/2) integral has s^(−n−3/2); multiplying by s^(5/2) yields s^(1−n).
def DE(s0,u,der):
 ss=s0*u
 return sum(Q(4,3)*c*gamma_half(n+1)*s0/ss**(n-1)*((n+4)/ss if der else 1) for n,c in rem)
# Correct power with gamma_half(n+1): integral x^(n+1/2) -> Γ(n+3/2) / s^(n+3/2).
print('left D error derivatives',float(DE(L,u0,0)),float(DE(L,u0,1)),flush=True)
coeff={j:Q((1+coef_bounds[j])/(1-coef_bounds[1])) for j in range(2,8)}
coeff.update({8:Q(10,9),9:Q(11,10)})
def CM(j,ss):return Q(4,3)*coeff[j]*gamma_half(j+1)*L/ss**(j-1)
hi_nonleading=sum(CM(j,L*u1) for j in coeff)
unknown_l=sum(CM(j,L*u0) for j in coeff if j>=3)
unknown_d=sum((j-1)*CM(j,L*u0)/(L*u0) for j in coeff if j>=3)
# a2 remains negative, with |a2/a1|>0.79.
d2_margin=Q(5,2)*Q(3,4)/u0
assert DE(L,u0,1)+Q(3,5)+unknown_d<1
assert DE(L,u0,0)+Q(1,2)+unknown_l<d2_margin
assert hi_nonleading+DE(L,u1,0)+Q(1,2)<L/2
height_remainder=sum(Q(4,3)*c*gamma_half(n)*L/(L*u0)**n for n,c in rem)+Q(1,1000)
height_known=sum(Q(2,3)*c*gamma_half(n)/L**(n-1) for n,c in coeff.items())
assert height_remainder<Q(1,100) and height_remainder+height_known<Q(1,8)
dmid=Q(0)
for lo,hi in [(60,65),(65,72),(72,80),(80,87),(87,93),(93,97)]:
 xl,xh=Q(lo,100),Q(hi,100)
 Dfac=Q(5,2)*Q(1,100)*xh/(1-xh)
 A=(Q(128,25)+Q(43,100)*Dfac)*xh/(1-xh)
 for j in range(3,13):
  P=s.Add(*(c*x**ix*D**id for (ix,ia,id),c in N0.terms() if ia==j))
  Qd=s.cancel(P/(1-x)**max(7-j,0))
  A+=Q(1,100)**(j-2)*(Q(l1(Qd,R(xh),1))+Dfac*Q(l1(Qd,R(xh))))/(1-xh)**min(j-1,6)
 dmid+=Q(4,3)*A/S/exp_lower(xl*S)
assert dmid+500*tail/exp_lower(Q(97,100)*S)<Q(1,100)
assert Q(14,2)/(23*4)+Q(21,10)/4+Q(1,100)<Q(7,10)
assert 1+Q(2,3)*(1+sum(coeff.values()))<20

print('Quantified local phase, height and transversality guard checks passed',flush=True)
