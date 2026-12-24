# Zero-free original physical source for b≥4 and .90≤t≤.96

The original separated middle four-terminal source is **strictly negative for every real phase** on the semi-infinite actual finite pin sector b≥4, .90≤t≤.96. In particular this is a broad no-fold sector disjoint from the named C>0 fold projections. This improves the previously narrow b≥10000, t≈.90 certified sector; it does not claim t→1 without a further argument.

In z=1/b, the entire box z∈[0,1/4] is certified, with z=0 used only as an extra analytic boundary. An independent exact check establishes C<0. In the standard constant formula sign(C)=−sign(A+Bm), use the b⁻³ polynomials A=(1−z)[t²+10t−7+z(5t²−2t−7)] and B=−t²−2t−1+z(−12t²+10t+6)+z²(15t²−18t+7)+z³(10t²−14t). The replay proves B<0 and A+B m_high>0 via rational tensor Bernstein, with m_high from an exact positive beta series plus its outward geometric tail evaluated at the maximal q. Density is strictly decreasing above the known sharp threshold, so C<0 gives strictly negative (ρ) and G″<0 for G=e^(−ξ)F_s. There is only a single global maximum of G once an opposite derivative bracket is exhibited.

The exact corrected raw-source replay independently proves G′(.25)>0>G′(3.2) and that the tangent from c=1.4 is strictly negative at both .25 and 3.2. In positive raw units the slope margins exceed .02212 and .15050, and the two tangent bounds after multiplying by the positive rational common denominators exceed 7.1136 and 1.5265 in the negative direction. The checking expressions are D=F_s′−F_s and F_s(c)+(x−c)D(c). The test uses (1−qx)^−3/2 with unique corrected raw numerator, verified symbolically, tilt order 108 and exponential order 48. Exact arcsine and uniform moments are rounded to a fixed 10^76 grid, and their omitted tails plus all derivative and tangent linear-combination factors are below the exact 10^−6 sign guard. All tests use exact integer Bernstein and the replay EXIT 0. Concavity puts the full maximum below its tangent on the bracket, so the physical source is negative for every real ξ, not just at a sample. 
Independent exact replay reproduced the sign margins on the whole compactified box. Use the corrected separated raw kernel, as reconstructed below.

```python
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





import numpy as np
from itertools import product
RR,ZZ,KK=ring('zz,kk', s.ZZ)
M,N=108,48
SS=10**76
du=lcm(*(int(c.q) for u in U for c in u.coeffs()))
unorm=sum(F(abs(c)) for u in U for c in u.coeffs())
B=F(5,8);Rmax=F('3.2')
tilt=B**(M+1)*(F(2*M+3)/(1-B)+2*B/(1-B)**2)
assert F(5,4)*F(24,49)<B and (1-B)**3>F(1,25)
# (1-qx)^(-3/2)<5; exp(3.2)<exp(4)<(11/4)^4<64.
et=64*Rmax**N/factorial(N)
Err=16*unorm*(Rmax+1)**4*(64*tilt+5*et)+32*unorm*Rmax**(N+5)*(M+1)*(N+1)*(N+5)**2/SS
eps=F(1,10**6);assert 50*Err<eps
print('uniform max sign error',float(Err),flush=True)
mom=[F(comb(2*i,i),4**i) for i in range(M+N+20)]
co=[F((2*m+1)*comb(2*m,m),4**m) for m in range(M+1)]
pa=[((1+ZZ)*KK)**m for m in range(M+1)]
def phase(h):
 P=RR.zero;DP=RR.zero
 pairs={};ex=[h**n/factorial(n) for n in range(N+1)]
 for j,u in enumerate(U):
  for (ix,iz,ik),c in u.terms():
   key=(j,ix)
   if key not in pairs:
    e,de=RR.zero,RR.zero
    for m in range(M+1):
     b=sum(ex[n]*mom[ix+m+n]/(n+j+1) for n in range(N+1))
     db=sum(ex[n]*mom[ix+m+n+1]/(n+j+2) for n in range(N))
     a=co[m]*h**j*b
     da=co[m]*h**j*db+(co[m]*j*h**(j-1)*b if j else 0)
     e+=pa[m]*int(SS*a);de+=pa[m]*int(SS*(da-a))
    pairs[key]=(e,de)
   e,de=pairs[key]
   P+=e*int(c*du)*ZZ**iz*KK**ik
   DP+=de*int(c*du)*ZZ**iz*KK**ik
 return P,DP
def axis_matrix(field,box):
 deg=tuple(field.degree(g) for g in RR.gens)
 X=np.zeros(tuple(d+1 for d in deg),dtype=object)
 for idx,c in field.items(): X[idx]=int(c)
 fac=du*SS
 for i,((l,h),d) in enumerate(zip(box,deg)):
  T,k0=transf(d,s.Rational(l),s.Rational(h))
  X=np.moveaxis(np.tensordot(np.array(T,dtype=object),X,axes=(1,i)),0,i)
  fac*=k0
 return X,fac
def split_integer(A,axis):
 a=np.moveaxis(A,axis,0)
 d=len(a)-1;L=[a[0]*2**d];R=[a[-1]*2**d]
 for i in range(1,d+1):
  a=a[:-1]+a[1:];L.append(a[0]*2**(d-i));R.append(a[-1]*2**(d-i))
 return tuple(np.moveaxis(np.asarray(v,dtype=object),0,axis) for v in (L,R[::-1])),2**d
def certify(field,box,tag):
 W,sc=axis_matrix(field,box);S=[(W,sc,0)];bs=[]
 while S:
  X,f,d=S.pop();l=F(min(X.flat),f)
  if l>eps:bs.append(l);continue
  if d>=16:print('failed',tag,d,float(l),flush=True);assert False
  ss,fac=split_integer(X,d%2);S.extend((a,f*fac,d+1) for a in ss)
 print(tag,len(bs),float(min(bs)),flush=True)
# Separate exact constant sign check: C has the opposite sign to Ac+Bc*m.
A=(1-z)*(t*t+10*t-7+z*(5*t*t-2*t-7))
BB=-t*t-2*t-1+z*(-12*t*t+10*t+6)+z*z*(15*t*t-18*t+7)+z**3*(10*t*t-14*t)
def pos(poly,zl,zh,tl,th):
 P=s.Poly(poly,z,t); dz,dt=P.degree_list();cs=P.terms();den=lcm(*(int(v.q) for k,v in cs))
 cc=[(i,j,int(v*den)) for (i,j),v in cs]
 X,dz0=transf(dz,s.Rational(zl),s.Rational(zh));Y,dt0=transf(dt,s.Rational(tl),s.Rational(th))
 return F(min(sum(c*rx[i]*ry[j] for i,j,c in cc) for rx in X for ry in Y),den*dz0*dt0)
def m_hi(q):
 d=n=F(0)
 for j in range(75):
  a=F(comb(2*j,j),4**j)**2*q**j
  d+=a;n+=a*F(2*j+1,2*j+2)
 return (n+q**75/(1-q))/d
Q=[(F(0),F(1,4),F('.90'),F('.96'),0)];bounds=[]
while Q:
 zl,zh,tl,th,dep=Q.pop()
 m=m_hi((1+zh)*th/(1+th))
 l0=pos(-BB,zl,zh,tl,th);l1=pos(A+BB*m,zl,zh,tl,th)
 if min(l0,l1)>0:bounds.append(l1);continue
 if dep>=16:print('C failed',zl,zh,tl,th,float(l0),float(l1));assert False
 if dep%2==0:
  a=(zl+zh)/2;Q.extend([(zl,a,tl,th,dep+1),(a,zh,tl,th,dep+1)])
 else:
  a=(tl+th)/2;Q.extend([(zl,zh,tl,a,dep+1),(zl,zh,a,th,dep+1)])
print('negative C',len(bounds),float(min(bounds)),flush=True)
box=((F(0),F(1,4)),(F(9,19),F(24,49)))
L,c,R=map(F,('.25','1.4','3.2'))
_,dl=phase(L);p,dc=phase(c);_,dr=phase(R)
certify(dl,box,'positive left slope')
certify(-dr,box,'negative right slope')
for h in [L,R]:
 den=(h-c).denominator
 v=-den*p-int(den*(h-c))*dc
 certify(v,box,'negative tangent at '+str(float(h)))
print('all b >= 4 and .90 <= t <= .96 strictly zero-free',flush=True)

```