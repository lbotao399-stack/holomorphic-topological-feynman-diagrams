# Exact upper-sector root count: no finite fold for b≥2, .94≤t<1

For every separated finite physical pin with b≥2 and .94≤t<1, the corrected original four-terminal source has exactly one strictly negative simple real phase zero if C>0, and no real phase zero if C≤0. Thus this entire high-pin sector contains no finite fold of any kind. This extends the prior zero-free b≥2,.97≤t<1 result, resolves the finite source count even through the C=0 escape curve in the new upper strip, and is disjoint from the previously identified fold projections. It does not make a claim for b<2 or t<.94.

## Exact Taylor sign across all positive real phases

Use the same normalized physical U_j as the corrected raw kernel identity and q=(1+1/b)t/(1+t). For n≥0, the Taylor coefficient of ξ^n is the exact tilted arcsine integral of x^n B_n(x), divided by n!(n+1), where B_n=Σ_{j≤min(n,3)}(n)_j U_j/x^j and (n)_j is falling factorial. The common tilted kernel is positive. Separate each U_j/x^j into its collision row plus ε times its regular difference, ε=1−2t/(1+t). At n=5+m each B_n component is an exact finite falling-factorial expansion in m. The high Taylor replay proves all collision coefficient polynomials are nonpositive (the zero row is exact), and all four perturbation coefficient polynomials nonpositive pointwise after stripping nonnegative x factors, with strict tested upper bounds; this stronger check covers even 0≤ε≤1/19, so includes .94≤t<1. The expansion uses only nonnegative (m)_r, so the bound applies to all n≥5, not just finite order.

The independent low Taylor replay proves all first five exact integrated moment coefficients strictly negative, and M1−2M0> .00507134 in the fixed positive source normalization on the entire box z=1/b∈[0,1/2], k=t/(1+t)∈[47/97,1/2]. Its binomial moment order is 164 and uniform absolute guard is <2.130×10^−10 (including the doubled derivative combination in the comparison guard). Both high and low replays EXIT 0. Therefore F_s(ξ)<0 for every ξ≥0 and G′(0)>0 for G=e^(−ξ)F_s; G(0)<0 strictly. No positive-phase or t→1 cutoff is hidden in this argument.

## Exact negative-phase topology

The sharp all-pin monotone-density theorem applies throughout b≥2. If C≤0, the density is strictly negative in the open interval and G″<0 globally. Since G′(0)>0, G increases throughout ξ<0 and is below its negative value at 0. Thus there are no real zeros.

If C>0, the density has exactly one positive-to-negative signed change. The regularized curvature integral G″ has exactly one simple positive-to-negative crossing by its opposite end signs and variation diminution. Hence G′ increases to one maximum and then decreases; it starts negative at far-left phase because G∼e^(−ξ)C/|ξ| there, whereas G′(0)>0. Thus exactly one stationary minimum lies in ξ<0. The minimum is negative since G increases from it to the negative origin; before that minimum G is strictly decreasing from a positive far-left tail, so crosses zero exactly once, transversely. There are no other ξ≤0 zeros and no ξ≥0 zeros by the Taylor proof. The count can change by a root escaping to negative infinite phase at C=0, not by a finite fold in this region.

Portable replays: upper_b2_t094_high_Taylor_no_fold_replay.py and upper_b2_t094_low_Taylor_no_fold_replay.py. The known density theorem and opposite far tails come from the corrected physical repository prerequisites. This is not a global component classification.

Independent exact replay verified the stated bounds and identities. These results are scoped to the described parameter regions.

### upper_b2_t094_high_Taylor_no_fold_replay.py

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
  m=max(bcoef(row,((F(i,8),F(i+1,8)),(F(0),F(1,2)),(F(0),F(1,19))))[1] for i in range(8))
  rows.append(m)
 print(H,*map(float,rows),flush=True)
 if max(rows)<=0:
  print('high-order numerator pointwise nonpositive from n=',H,flush=True);break

assert H==5 and max(rows)<0

for rr in range(3):
 row=s.expand(sum(comb(j,rr)*falling(H,j-rr)*AJ[j].as_expr().subs(ep,0) for j in range(rr,4)))
 lead=min(exp[0] for exp,c in s.Poly(row,x,z,ep).terms())
 row=s.cancel(row/(x**lead*(1-x)))
 m=max(bcoef(row,((F(i,8),F(i+1,8)),(F(0),F(1,2)),(F(0),F(1,19))))[1] for i in range(8))
 assert m<0
 print('collision high moment row',rr,float(m),flush=True)

```

### upper_b2_t094_low_Taylor_no_fold_replay.py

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
M,N=164,8
SS=10**76
du=lcm(*(int(c.q) for u in U for c in u.coeffs()))
unorm=sum(F(abs(c)) for u in U for c in u.coeffs())
B=F(3,4);Rmax=F('3.2')
tilt=B**(M+1)*(F(2*M+3)/(1-B)+2*B/(1-B)**2)
assert F(3,2)*F(1,2)<=B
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

box=((F(0),F(1,2)),(F(47,97),F(1,2)))
assert unorm*falling(8,3)*tilt+unorm*falling(8,3)*(M+1)/SS<eps/3
P=[momn(n) for n in range(5)]
for n in range(5):certify(-P[n],box,'negative Taylor moment '+str(n))
certify(P[1]-2*P[0],box,'positive G prime at zero, doubled')
print('low moments and negative-phase derivative guard',flush=True)

```