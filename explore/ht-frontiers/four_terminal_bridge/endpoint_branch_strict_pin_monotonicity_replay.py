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


A0=R(1,100);Dm=R(13,50)
assert min(bcoef(s.diff(F,a),((0,A0),(R(1,6),Dm),(0,R(31,100)))))>0
from fractions import Fraction as Q
def norm_at(xh):
 e0=R(0)
 for j in range(3,13):
  Qj=s.Poly(s.cancel(sum(c*a**i*d**l for (i,l),c in HH.terms() if i+l==j)/(1-x)**max(7-j,0)),x,a,d)
  r1=sum(i*abs(c)*xh**ix*Dm**jd for (ix,i,jd),c in Qj.terms())
  r0=sum(abs(c)*xh**ix*Dm**jd for (ix,i,jd),c in Qj.terms())
  e0+=A0**(j-3)*(r1+R(5,4)*A0*xh/(1-xh)*r0)/(1-xh)**min(j-1,6)
 return e0
rad=R(3,5);loc=norm_at(rad)+2
print('fixed-t left derivative alpha^2 norm',float(loc),flush=True)
assert loc<100
def expo(x):
 p=Q(1);v=p
 for n in range(1,150):
  p*=x/n;v+=p
 return v
S=Q(1167,50)
mid=Q(0)
for lo,hi in [(60,65),(65,72),(72,80),(80,87),(87,93),(93,97)]:
 l,h=R(lo,100),R(hi,100)
 A=h/(1-h)+R(1,100)*(norm_at(h)+R(5,4)*R(43,100)*(h/(1-h))**2)
 mid+=Q(4,3)*Q(A)/S/expo(Q(l)*S)
# Right exterior bound in units alpha (stronger than needed after dividing pi).
B=S+3
assert expo(S/7)>2+Q(3,25)*(S/Q(9,5))**2
right=500*(600*S/7+850+45*B+2*B**2+B**3/500)/expo(Q(97,100)*S)
print('middle/right fixed-t derivative alpha scale',float(mid),float(right),flush=True)
assert Q(3,2)/(23*4)+1/Q(4)+mid+right<Q(1,3)
# Use sqrt(pi)>7/4, not 1: actual error below .2 alpha.
assert Q(3,2)/(Q(7,4)*23*4)+1/Q(7)+mid+right<Q(1,5)
print('global endpoint fixed-t physical alpha derivative correction <.2 alpha exact')

