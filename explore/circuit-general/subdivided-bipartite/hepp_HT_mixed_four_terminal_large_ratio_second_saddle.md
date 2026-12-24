# A distant physical saddle graph at ratios 280 < b < 300

> **Correction — phase normalization correction (2026-12-21).** The t=0 calculation is unchanged. The original displayed finite-t kernel and its margins below remain superseded; the [corrected replay](hepp_ht_mixed_four_terminal_large_ratio_second_saddle_corrected_kernel.md) restores the distant narrow-strip physical fold and its negative slope. The shared phase replay used the same power of the common tilt for four different numerator weights; the required power in term \(j\) is \(1/2-p_j\), with \(p=(2,2,1,0)\). An exact replay of the wrong expression does not certify the original amplitude.


For the original separated four-terminal middle source, put z=1/b. There is **exactly one finite-saddle graph** throughout the open physical strip 200<b<1000 and 0<t<10^(-14). At each such t its ratio b_*(t) is in (280,300) and its phase is in (-.217,-.214). The graph is real analytic, extends regularly to the algebraic t=0 endpoint, and is transverse in b. On its lower-ratio side there are three simple real roots; on its upper-ratio side there is one simple real root. At the saddle there is exactly one simple real root and one negative double root. In particular there is a genuinely distant finite saddle feature, not confined to the low-ratio prism around b=1.4. The proof does not establish whether the two graph pieces are globally connected in the two-dimensional parameter space.

## Exact static tests

Set F=96(1-z) mathcalH/(b² sqrt(L(0))) and G=e^(-xi) F; the factors are positive at every actual pin in question. Write F as the arcsine expectation in x and the uniform integral in w of
e^(xi*x*w) sum_{j=0}^3 W_j(z,t,x) (xi*w)^j / sqrt(1-q*x),
where q=(1+z)t/(1+t). Exact physical jets, with the standard powers [2,2,1,0] used to put the weights over the common square root, give W_j=N_j/(1+t)^p_j for p=[2,2,1,0]. The replay derives the four N_j independently from the actual rectangular weights. At t=0 they reduce to the displayed small polynomials W in the checker. The resulting phase Taylor coefficient at degree n is obtained by the exact unweighted arcsine moments binomial(2k,k)/4^k and the uniform moment 1/(n+1).

Use D=F_xi-F and J=(1-z)F_z+F. The J test is the z derivative of the physically convenient normalization F/(1-z), multiplied by (1-z)^2. On the full strip z∈[1/1000,1/200], the following inequalities hold:
- D(-.25)>0>D(-.20), F(-2)<0, and J>0 throughout -.25≤xi≤-.20.
- At z=1/200, F(-.20)>0. At z=1/1000, F(-.20)-.05D(-.20)<0.
On the tighter strip z∈[1/300,1/280], D(-.217)>0>D(-.214). Moreover F(-.216)>0 at z=1/280 and F(-.214)-.003D(-.214)<0 at z=1/300.

At t=0 all assertions are verified by the bivariate Bernstein coefficients of the combined degree-40 phase Taylor polynomial. Each lower bound on the relevant signed combination exceeds 1/2000, after allowing the entire exact exponential tail (<10^(-24)). For the tail use the summed polynomial coefficient l1 bounds <1000 for W(z,0,x) and <3000 for its combined J weights. After at most one phase derivative the majorant coefficients are bounded by 10^5(n+1)/(n-3)! on 0≤z≤1/200. For |xi|≤2, successive majorant terms have ratio ≤1/2 beyond n=40. This bounds the omitted tail by the explicit final factorial inequality in the replay.

The finite-t extension is quantitative and does not interpret t=0 as a graph with separated pins. On 0≤z≤1/200, 0≤t≤10^(-14), 0≤x≤1 the exact N_j have total degree ≤14 and summed coefficient l1 norm <15000. For W_j the summed l1 bounds for values, first z or t derivatives, and the mixed derivatives are respectively at most 15000, 16*15000, 300*15000 (differentiate their positive powers of 1+t in denominators, which are at least 1). On the same box the inverse square root, its z or t derivatives, and its mixed derivative are bounded in absolute value by 2,2,20 respectively, by direct differentiation of q. The phase tests all lie in [-2,0]; the exponential is ≤1, |(xi*w)^j|≤8 and its phase derivative is ≤12. Product rule and the probability normalizations bound every t derivative of the tested linear expressions in F,D,J by 2*10^8. The finite-t error is therefore at most 2*10^(-6), far below the 1/2000 margin.

## Global count on the strip

Sharp density monotonicity at b≥200 and the all-ratio C classification give strictly decreasing density, with one positive-to-negative density crossing (C>0: the upper-constant curve lies above .81). Thus G'' has at most one sign change and at most one zero with multiplicity. At both ends G' is negative by the differentiated separated tails, whereas G is positive far left and negative far right. The strict D signs force exactly two simple derivative zeros: a minimum before -.25 and a maximum in (-.25,-.20). The minimum is strictly negative since G(-2)<0. The maximum is strictly concave; all later phases are decreasing. Its positivity at the lower ratio follows from the fixed-phase positive test; its negativity at the higher ratio follows from the tangent at -.20, valid between the maximum and -.20. The tighter bracket repeats the same maximum tests to place every crossing in (280,300) and (-.217,-.214).

Evaluate the maximum using G/(1-z), a harmless pin-dependent positive normalization. Its derivative in z is the partial z derivative at its maximizing phase and has the strict sign of J. Thus the maximum value crosses zero once, with nonzero z derivative, giving a simple fold by the analytic implicit-function theorem. The negative minimum and the two tails give the stated exact simple-root counts. No phase outside the certified maximum bracket can be an additional saddle in this strip.


## Exact independent replay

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
from fractions import Fraction as F
from math import comb,factorial
q=(bs+1)*t/(bs*(1+t)); ps=[2,2,1,0]; ZZ=(F(7,5),F(1400001,10**6))
Qs=[s.Poly(s.cancel((1-t)*v.subs(r,1-x)*(2/(1+bs))**j*(1-q*x)**p),x) for j,(v,p) in enumerate(zip(V,ps))]

import sympy as s
from math import comb, factorial
z,x,v=s.symbols('z x v')
R=s.Rational
W=[
(85*x*x-32+z*(-65*x*x+32)+31*z*z*x*x-75*z**3*x*x),
2*(1-z)*x*((31+14*z+15*z*z)*x*x-32),
-4*(1-z)**2*x**4*(7-9*z),
-8*(1-z)**3*x**5]
# W=96(1-z) times the original coefficient normalized by b^2.
N=40
eps=R(1,10**24)
def arc(a):return R(comb(2*a,a),4**a)
coeff=[]
for n in range(N+1):
 coeff.append(s.expand(sum(sum(c*arc(k+n-j) for (k,),c in s.Poly(w,x).terms())/((n+1)*factorial(n-j)) for j,w in enumerate(W) if n>=j)))
P=sum(c*v**n for n,c in enumerate(coeff))
D=s.diff(P,v)-P
Dz=(1-z)*s.diff(P,z)+P
def bern(p,z0,z1,v0,v1):
 P=s.Poly(s.expand(p),z,v)
 d,e=P.degree(z),P.degree(v)
 M={}
 for (i,j),c in P.terms():
  for a in range(i+1):
   for b in range(j+1):
    M[a,b]=M.get((a,b),0)+c*comb(i,a)*comb(j,b)*z0**(i-a)*(z1-z0)**a*v0**(j-b)*(v1-v0)**b
 return [sum(M.get((a,b),0)*R(comb(i,a),comb(d,a))*R(comb(j,b),comb(e,b)) for a in range(i+1) for b in range(j+1)) for i in range(d+1) for j in range(e+1)]
lo,hi=R(1,1000),R(1,200)
a,b=R(-1,4),R(-1,5)
# Uniform remainder for all combinations (including derivatives used here)
# on 0<=z<=1/200 and |v|<=2. Bounds on W_j coefficient l1 norms.
Wnorm=lambda w:sum(map(abs,s.Poly(w,z,x).coeffs()))
assert sum(map(Wnorm,W))<1000
assert sum(Wnorm((1-z)*s.diff(w,z)+w) for w in W)<3000
# Each coefficient after phase differentiation is bounded by
# 1000*(n+1)/(n-3)!; the displayed common bound dominates D, Dz,
# and affine combinations with coefficients at most 2.
assert 10**5*42*2**41/R(factorial(38))<eps
checks=[
 (D,lo,hi,a,a),
 (-D,lo,hi,b,b),
 (Dz,lo,hi,a,b),
 (-P,lo,hi,R(-2),R(-2)),
 (P,hi,hi,b,b),
 (-(P-(b-a)*D),lo,lo,b,b),
]
for p,z0,z1,v0,v1 in checks:
 m=min(bern(p,z0,z1,v0,v1));assert m>R(1,2000)+eps
 print(float(m))

a2,b2=R('-0.217'),R('-0.214')
lo2,hi2=R(1,300),R(1,280)
c=R('-.216')
for p,z0,z1,v0,v1 in [
 (D,lo2,hi2,a2,a2),(-D,lo2,hi2,b2,b2),
 (P,hi2,hi2,c,c),
 (-(P-(b2-a2)*D),lo2,lo2,b2,b2),
]:
 m=min(bern(p,z0,z1,v0,v1)); print(float(m));assert m>R(1,2000)+eps


# Verify finite-t normalized numerator bounds directly from the physical jet.
actual=[]
for j,vv in enumerate(Qs):
 u=s.factor((96*(1-z)*z**2*vv.as_expr()).subs(bs,1/z))
 num,den=s.fraction(u)
 assert s.expand(den-(1+t)**[2,2,1,0][j])==0
 assert s.expand(num.subs(t,0)-W[j])==0
 actual.append(s.Poly(num,z,t,x))
assert sum(sum(map(abs,p.coeffs())) for p in actual)<15000
assert all(p.total_degree()<=14 for p in actual)
assert R(2,10**6)<R(1,2000)
```

