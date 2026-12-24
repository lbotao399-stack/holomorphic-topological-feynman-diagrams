# A positive-curvature series bridges upper-curve zero exclusion down to b=31/20

For the original separated middle four-terminal source, H is strictly negative at every finite real phase on the upper constant curve for **every b≥31/20=1.55**. This extends the prior b≥1.8 result across the complete interval [1.55,1.8]. The method uses only exact zero-phase derivatives of the physical source. No finite phase samples, quadrature or analytic continuation of a truncated polynomial as an amplitude are used. The residual b_C<b<1.55 is not covered except the earlier qualitative near-collision result.

## A global two-derivative criterion from the curvature measure

As before choose F=mathcalH/(b²√L(0)), G=e^(−ξ)F and write F_n=F^(n)(0). On upper C=0, negative decreasing density gives a finite positive curvature measure μ on u∈[0,1], with
−G''(s)=e^(−s)∫ e^(s u) dμ(u).
Let p_k=∫u^k dμ>0. For s≥0,
−G''(s)≥e^(−s)∑_(k=0)^N p_k s^k/k!
by nonnegative exponential terms. Integrate twice from s=0. Each kernel ∫_0^s(s-v)e^(−v)v^k/k! dv equals
s−(k+1)+e^(−s)∑_(j=0)^k (k+1−j)s^j/j!,
so it is bounded below by s−(k+1), even when this is negative. Thus
G(s)≤G(0)+∑_(k=0)^N(k+1)p_k + s[G'(0)−∑_(k=0)^N p_k].
By differentiating the exact transform p_k=−F_(k+2)+2F_(k+1)−F_k, the constant and slope telescope exactly:
G(s)≤(N+2)F_(N+1)−(N+1)F_(N+2)+s[F_(N+2)−F_(N+1)].
If both constant and slope are strictly negative, all nonnegative phases are negative. With also F_1−F_0>0, strict concavity makes all negative phases smaller than G(0)<0. This proves a mesh-free sign test from the derivative pair and the derivative at zero, not from a heuristic approximate curvature.

## Exact charts and rational replay

On C=0 reduce every F_n to elliptic M_0 times a rational function of (b,t), by the exact tilted moment recurrence and m=−A_poly/B_poly from the [Jensen bridge](MIXED_FOUR_TERMINAL_UPPER_CURVE_JENSEN_BRIDGE.md). Moment recurrences are performed in the rational function field; its numerator and denominator after cancellation are checked by exact Bernstein signs on each closed chart. The denominator signs are checked factorwise. The replay checks exactly the three strict signs F_1−F_0>0, F_(N+1)−F_(N+2)>0, and (N+1)F_(N+2)−(N+2)F_(N+1)>0. The common discarded factor M_0 is strictly positive. For each chart the upper curve is inside its t edges by the same exact positive-series signs at outer b endpoints, plus strict monotonicity of t_*. No use of m=−A_poly/B_poly off the curve is made to conclude any off-curve amplitude sign.

| b interval | t bracket | N |
|---|---|---:|
| [1.55,1.56] | [.9976,.9986] | 24 |
| [1.56,1.58] | [.9959,.9977] | 19 |
| [1.58,1.60] | [.9942,.9960] | 14 |
| [1.60,1.65] | [.9902,.9943] | 12 |
| [1.65,1.70] | [.9863,.9903] | 9 |
| [1.70,1.80] | [.9790,.9864] | 6 |

Every printed sign is an exact rational assertion, and the replay passed. The test matches the full signed source with the same normalization as the prior Jensen result. It needs only continuous pin rectangles and never evaluates the amplitude at any nonzero phase.

## Exact replay

```python
import sympy as s
from sympy.polys.rings import ring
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

q=(bs+1)*t/(bs*(1+t));ps=[2,2,1,0]
Qs=[s.Poly(s.cancel((1-t)*v.subs(r,1-x)*(2/(1+bs))**j/bs**2*(1-q*x)**p),x) for j,(v,p) in enumerate(zip(V,ps))]
AP=bs*(bs-1)*(bs*t*t+10*bs*t-7*bs+5*t*t-2*t-7)
BP=-bs**3*t*t-2*bs**3*t-bs**3-12*bs**2*t*t+10*bs**2*t+6*bs**2+15*bs*t*t-18*bs*t+7*bs+10*t*t-14*t

# Work on the exact C=0 curve first so no symbolic m variable remains.
K2=s.QQ.frac_field(bs,t); kconv=K2.from_sympy
Qq=kconv(q); M=[K2.one,kconv(-AP/BP)]
for k in range(42):
 M.append(((k+1)*(1+Qq)*M[k+1]-(s.Rational(k)+s.Rational(1,2))*M[k])/((s.Rational(k)+s.Rational(3,2))*Qq))
J=[(1-Qq*M[1])/(1-Qq)]
for k in range(42):J.append((J[k]-M[k])/Qq)
def moment(k,p):
 if p==1:return M[k]
 if p==0:return M[k]-Qq*M[k+1]
 return J[k]
def f(n):
 return sum((kconv(s.factorial(n)/s.factorial(n-j)/(n+1)*v)*moment(k+n-j,p) for j,(p,U) in enumerate(zip(ps,Qs)) if j<=n for (k,),v in U.terms()),K2.zero)
from fractions import Fraction as F
from math import comb,factorial
from itertools import product
def check_sign(b,tv,sign):
 q0=(b+1)*tv/(b*(1+tv));assert q0<F(7,8)
 def mom(k):
  def c(n):return F(comb(2*n,n)*comb(2*(n+k),n+k),4**(2*n+k))*q0**n
  v=sum(c(n) for n in range(160));return v,v+8*c(160)
 a,d=mom(0),mom(1)
 A=F(AP.subs({bs:b,t:tv}));B=F(BP.subs({bs:b,t:tv}))
 vals=[A+B*d[0]/a[1],A+B*d[1]/a[0]]
 assert min(sign*v for v in vals)>0
u,v=s.symbols('u v')

def bern(expr,b0,b1,t0,t1):
 pp=s.Poly(expr,bs,t);n,m=pp.degree_list()
 aa={i:F(v) for i,v in pp.terms()}
 # combined exact affine shift and Bernstein maps
 def mat(n,a,b):
  return [[sum(F(comb(j,k)*comb(i,k),comb(n,k))*a**(j-k)*(b-a)**k for k in range(min(i,j)+1)) for j in range(n+1)] for i in range(n+1)]
 U=mat(n,b0,b1);V=mat(m,t0,t1)
 BB=[[sum(U[i][k]*aa.get((k,j),0) for k in range(n+1)) for j in range(m+1)] for i in range(n+1)]
 return {(i,j):sum(BB[i][k]*V[j][k] for k in range(m+1)) for i in range(n+1) for j in range(m+1)}
@__import__('functools').lru_cache(None)
def tests(N):
 a=f(N+1);b=f(N+2)
 vals=[f(1)-f(0),a-b,(N+1)*b-(N+2)*a]
 return [s.fraction(s.factor(v.as_expr())) for v in vals]
def check(N,b0,b1,t0,t1):
 b0,b1,t0,t1=map(F,(b0,b1,t0,t1))
 check_sign(b1,t0,-1);check_sign(b0,t1,1)
 checks=[]
 for n,d in tests(N):
  pol=s.factor_list(d);sgn=1 if pol[0]>0 else -1
  for fac,k in pol[1]:
   if k%2:
    cc=bern(fac,b0,b1,t0,t1).values()
    assert min(cc)>0 or max(cc)<0
    if max(cc)<0:sgn=-sgn
  mm=min(bern(sgn*n,b0,b1,t0,t1).values())
  checks.append(mm>0)
 print(N,b0,b1,t0,t1,checks,flush=True);assert all(checks)
check(6,'1.7','1.8','.9790','.9864')
check(9,'1.65','1.7','.9863','.9903')
check(12,'1.6','1.65','.9902','.9943')
check(14,'1.58','1.6','.9942','.9960')
check(19,'1.56','1.58','.9959','.9977')
check(24,'1.55','1.56','.9976','.9986')
```
