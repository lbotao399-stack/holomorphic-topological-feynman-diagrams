# Unique negative root on the lower constant curve for 1.08≤b<1.3

On the finite lower constant curve of the original separated middle source, for **1.08≤b<1.3** there is exactly one negative real root, simple. Combining the [existing b≥1.3 theorem](MIXED_FOUR_TERMINAL_LOWER_CURVE_EXACT_TWO_UPPER_RATIOS.md) gives the same negative-half-line count over [1.08,1.4). On [1.08,1.3) any putative four-root case must have one negative and three positive roots counted with multiplicity. No positive-half-line count beyond the earlier at-least-one statement is established here.

## Structural one-sided curvature comparison

Let G=e^(−ξ)F in any of the established positive normalizations and write G''=e^(−ξ)L[f] with integrable f=(1-u)²ρ(u). At C=0, f starts and ends negative. It is either nonpositive everywhere, giving the claim immediately, or has sign sequence −,+,− with exactly two sign-changing points u1<u2, by the global two-turn density theorem. The exact phase-zero and position tests used here are
G''(0)<0,   G'''(0)+G''(0)/2>0,   ρ'(1/2)>0.
The last inequality, with at most two turns and strictly negative derivative at both ends, places the maximum after 1/2, hence u2>1/2 whenever the positive lobe exists. Put L0(ξ)=e^(−u2 ξ)L[f](ξ)=e^((1−u2)ξ)G''(ξ). Its derivative is an exponentially reweighted transform of (u−u2)f, which has only one sign change, from positive to negative at u1. At ξ=0 the derivative is G'''(0)+(1−u2)G''(0)>G'''(0)+G''(0)/2>0. For every ξ≤0, that derivative remains strictly positive: after multiplication by e^{−(u1−u2)ξ}, the left positive block has relative exponential weight at least one and the right negative block at most one. Therefore L0 increases all the way up to L0(0)<0, giving G''(ξ)<0 for all negative phase, even if the actual pushed density is positive on part of the interval. This proves strict concavity on the negative half-line. The already known G(0)>0 on the entire lower curve and negative tail imply exactly one simple negative zero.

The signs are exact: on C=0 the first two derivative tests reduce to polynomials after m=−A_poly/B_poly with a positive denominator factor; the third is the sign −Z(1/2). The replay verifies exact Bernstein signs on nine continuous ratio/pin charts covering [1.08,1.3]; their t brackets contain the exact lower curve by strict signs at the end ratios, checked with positive tilted moment series, and monotonicity of t_l. Every rational assertion passed.

The existing small-h exact-two theorem is quantified qualitatively as: there exists h0>0 such that for every 0<h=b−1<h0 on the exact lower C=0 curve there are exactly two simple roots of opposite signs, with h log(1/h)|ξ_negative|→3/8. That proof has no explicit rational h0 in the durable note. This negative-half-line bridge does not establish a numerical overlap with that small-h interval, and it cannot on its own exclude three positive roots on intermediate ratios.

## Exact symbolic replay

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
m=s.symbols('m')
M=[s.S(1),m]
for k in range(12):
 M.append(s.factor(((k+1)*(1+q)*M[k+1]-(k+s.Rational(1,2))*M[k])/((k+s.Rational(3,2))*q)))
J=[s.factor((1-q*m)/(1-q))]
for k in range(12):J.append(s.factor((J[k]-M[k])/q))
def moment(k,p):
 if p==1:return M[k]
 if p==0:return M[k]-q*M[k+1]
 return J[k]
fs=[]
for n in range(4):
 f=s.factor(sum(s.factorial(n)/s.factorial(n-j)/(n+1)*v*moment(k+n-j,p) for j,(p,U) in enumerate(zip(ps,Qs)) if j<=n for (k,),v in U.terms()))
 fs.append(f)
G=[s.factor(sum(s.binomial(n,j)*(-1)**(n-j)*fs[j] for j in range(n+1)).subs(m,-AP/BP)) for n in range(4)]

from fractions import Fraction as F
from math import comb,factorial
from itertools import product
def check_sign(b,tv,sign):
 q0=(b+1)*tv/(b*(1+tv));assert q0<F(99,100)
 def mom(k):
  def c(n):return F(comb(2*n,n)*comb(2*(n+k),n+k),4**(2*n+k))*q0**n
  v=sum(c(n) for n in range(500));return v,v+100*c(500)
 a,d=mom(0),mom(1)
 A=F(AP.subs({bs:b,t:tv}));B=F(BP.subs({bs:b,t:tv}))
 vals=[A+B*d[0]/a[1],A+B*d[1]/a[0]]
 assert min(sign*v for v in vals)>0
u,v=s.symbols('u v')
def bern(expr,b0,b1,t0,t1):
 pp=s.Poly(expr.subs({bs:b0+(b1-b0)*u,t:t0+(t1-t0)*v}),u,v)
 n,m=pp.degree_list()
 cs=dict(pp.terms())
 return {(i,j):sum(cs.get((a,b),0)*s.Rational(comb(i,a)*comb(j,b),comb(n,a)*comb(m,b)) for a in range(i+1) for b in range(j+1)) for i in range(n+1) for j in range(m+1)}

D0=30240*bs*t**4*(bs-1)*(bs+1)**2*(t+1)*BP
H=[s.Poly(s.cancel(D0*g),bs,t).as_expr() for g in G]
L=(bs+bs*t-(bs+1)*t*x)/(bs-t);P=x*(1-x)*L
vv=[s.factor(s.cancel((1-t)*V[j].subs(r,1-x)*(2/(1+bs))**j*L/x**(j+1))) for j in range(4)]
d=lambda q:s.factor(s.diff(q,x)-q*s.diff(P,x)/(2*P))
A=s.factor(sum((-1)**j*s.factorial(j)*vv[j] for j in range(4)))
B=s.factor(x*(vv[1]-4*vv[2]+18*vv[3])+x*x*(-d(vv[2])+9*d(vv[3]))+x**3*d(d(vv[3])))
print("prek",flush=True)
D=s.factor(d(B)-A)
num,den=s.fraction(D)
print("den",den,flush=True)
Z=s.Poly(num,x,t)
print("degrees",Z.degree(x),Z.degree(t),flush=True)


assert s.factor(den-96*(bs-1)*(x-1)**3*((bs+1)*t*x-bs*t-bs)**2)==0

rows=[('1.08','1.1','.9332','.9515'),('1.1','1.125','.9062','.9335'),('1.125','1.15','.8734','.9065'),('1.15','1.175','.8339','.8737'),('1.175','1.2','.7868','.8342'),('1.2','1.225','.7312','.7871'),('1.225','1.25','.6659','.7315'),('1.25','1.275','.5900','.6663'),('1.275','1.3','.5024','.5904')]
for row in rows:
 b0,b1,t0,t1=map(F,row)
 check_sign(b1,t0,1);check_sign(b0,t1,-1)
 checks=[min(bern(g,b0,b1,t0,t1).values())>0 for g in [-H[2],2*H[3]+H[2],-Z.as_expr().subs(x,s.Rational(1,2))]]
 print(row,checks,flush=True);assert all(checks)
```
