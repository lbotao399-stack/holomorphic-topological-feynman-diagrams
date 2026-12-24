# Unbounded b≥4, .90≤t<1 zero exclusion through collision

For every physical finite separated b≥4 and .90≤t<1, the corrected original physical source is strictly negative at **all** real phases. This is an unbounded ratio and full near-collision sector and is disjoint from the named C>0 fold projections. Earlier exact broad finite slab .90≤t≤.96 is sufficient for the already replayed C<0 sign at t=.90. The known single upper constant crossing is positive→negative for b≥4, so C remains negative for all subsequent t<1. Strict decreasing density then gives G″<0 over all phase. The new argument handles the positive maximum escaping to infinity without a finite phase cutoff.

Use z=1/b, k=t/(1+t), ε=1−2k, q=(1+z)k, 0≤ε≤1/19 and 0≤z≤1/4 (z=0 is only a boundary in the exact coefficient checks). Let A_j=U_j/x^j, the regular polynomial obtained from the corrected physical common kernel. Expand the entire source: the coefficient of ξⁿ is the tilted arcsine integral of xⁿ times
B_n(x)=Σ_(j≤min(n,3))(n)_j A_j(x)
divided by (n+1)n!. This is exact by the primitive uniform-source moment; the polynomial and exponential series justify all operations at fixed ξ. Write A_j=A_j^coll+ε R_j. At ε=0 set X=(1+z)x≤5/4. The exact j=0,1,2 collision factors are respectively the common nonpositive x²(x−1)(z−1)²(z+1) times
(35X²−120X+96)/16, (X−2)(7X−12)/4, (X−2)²/4;
A_3^coll=0. The first quadratic is at least 11/16 on this domain, the other factors are nonnegative. This proves the coefficientwise sign of the collision part.

For all n≥3, set n=3+m with m a nonnegative integer. The falling-factorial addition identity decomposes the ε-weighted perturbation B_n as Σ_{r=0}³ (m)_r Q_r, with Q_r=Σ_{j=r}³ binomial(j,r)(3)_{j−r} R_j. Each Q_r is pointwise nonpositive: the replay factors off its lowest nonnegative power of x and exact tensor Bernstein on eight x intervals with the full z,ε box gives upper margins respectively below −.82232, −4.20886, −1.44360, −.11865. Hence B_n≤0 pointwise for every n≥3, without any bound on n or phase. The nonnegative factors (m)_r make this an all-orders proof, not an observed Taylor pattern.

The separate corrected low-moment replay uses exact beta moments, order-103 positive tilt coefficients and outward tail/moment guards. It establishes the n=0,1,2 signed tilted moments strictly negative over the full box, with respective signed Bernstein margins exceeding .10667, .16391, .21180. It also proves the raw combination of moments M1−2M0>.04943, i.e. G′(0)>0. All exact bounds are below their sign-error guard; both high and low checker sets EXIT 0. The strict negative constant and all nonpositive higher Taylor coefficients imply F_s(ξ)<0 for all ξ≥0, no matter how far its maximum moves. For ξ<0, strict concavity gives G′(ξ)>G′(0)>0 and therefore G(ξ)<G(0)<0. This concludes the full all-real exclusion.

The exact high- and low-order replays are appended below. The [earlier finite box](upper_C_negative_b4_zero_free.md) supplies the C<0 anchor at t=.90. No speculative extrapolation to b<4 or t<.90 is made.

Independent runs reproduced both exact certificate sets.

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




ep=s.symbols('ep')
AJ=[s.Poly(s.cancel(u.as_expr()/x**j).subs(k,(1-ep)/2),x,z,ep) for j,u in enumerate(U)]
RJ=[s.Poly(s.cancel((u.as_expr()-u.as_expr().subs(ep,0))/ep),x,z,ep) for u in AJ]

from itertools import product
def bcoef(poly,bb):
 p=s.Poly(poly,x,z,ep);dd=tuple(map(int,p.degree_list()))
 if p.is_zero:return F(0),F(0)
 terms=p.terms();d=lcm(*(int(v.q) for ind,v in terms));cs=[(i,j,k,int(v*d)) for (i,j,k),v in terms]
 ts,ds=zip(*(transf(m,s.Rational(l),s.Rational(r)) for m,(l,r) in zip(dd,bb)))
 vals=[sum(v*rx[i]*rz[j]*re[k] for i,j,k,v in cs) for rx in ts[0] for rz in ts[1] for re in ts[2]]
 de=d*ds[0]*ds[1]*ds[2]
 return F(min(vals),de),F(max(vals),de)
def falling(n,r):return factorial(n)//factorial(n-r) if r<=n else 0
for H in [3,4,5,6,8,10,12]:
 rows=[]
 for r in range(4):
  row=s.expand(sum(comb(j,r)*falling(H,j-r)*RJ[j].as_expr() for j in range(r,4)))
  lead=min(exp[0] for exp,c in s.Poly(row,x,z,ep).terms())
  row=s.cancel(row/x**lead)
  m=max(bcoef(row,((F(i,8),F(i+1,8)),(F(0),F(1,4)),(F(0),F(1,19))))[1] for i in range(8))
  rows.append(m)
 print(H,*map(float,rows),flush=True)
 if max(rows)<=0:
  print('high-order numerator pointwise nonpositive from n=',H,flush=True);break

assert H==3 and max(rows)<0


```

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
M,N=103,8
SS=10**76
du=lcm(*(int(c.q) for u in U for c in u.coeffs()))
unorm=sum(F(abs(c)) for u in U for c in u.coeffs())
B=F(5,8);Rmax=F('3.2')
tilt=B**(M+1)*(F(2*M+3)/(1-B)+2*B/(1-B)**2)
assert F(5,4)*F(24,49)<B and (1-B)**3>F(1,25)
# (1-qx)^(-3/2)<5; exp(3.2)<exp(4)<(11/4)^4<64.
et=64*Rmax**N/factorial(N)
Err=unorm*1000*tilt+unorm*1000*(M+1)/SS
eps=F(1,10**6);assert 3*Err<eps
print('uniform max sign error',float(Err),flush=True)
mom=[F(comb(2*i,i),4**i) for i in range(M+N+20)]
co=[F((2*m+1)*comb(2*m,m),4**m) for m in range(M+1)]
pa=[((1+ZZ)*KK)**m for m in range(M+1)]

def falling(n,j):return factorial(n)//factorial(n-j) if j<=n else 0
def momn(n):
 P=RR.zero
 for j in range(min(n,3)+1):
  u=U[j]
  ixP={}
  for (ix,iz,ik),v in u.terms():
   if ix not in ixP:
    ixP[ix]=sum(pa[m]*int(SS*co[m]*mom[ix+n-j+m]*falling(n,j)) for m in range(M+1))
   P+=ixP[ix]*int(v*du)*ZZ**iz*KK**ik
 return P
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

box=((F(0),F(1,4)),(F(9,19),F(1,2)))
assert unorm*falling(8,3)*tilt+unorm*falling(8,3)*(M+1)/SS<eps/3
P=[momn(n) for n in range(9)]
for n in range(3):certify(-P[n],box,'negative Taylor moment '+str(n))
certify(P[1]-2*P[0],box,'positive G prime at zero, doubled')
print('low moments and negative-phase derivative guard',flush=True)


```
