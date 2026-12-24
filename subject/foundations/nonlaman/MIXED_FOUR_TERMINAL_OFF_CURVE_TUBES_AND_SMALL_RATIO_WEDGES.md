# Off-curve root controls from the two completed constant curves

For the actual separated middle four-terminal source the following are rigorous off-curve results.

1. **Entire finite constant curves have tubular root-count neighborhoods.** Near any compact subarc of the lower constant curve the full real-line count is 2 simple roots if C≤0 and 3 simple roots if C>0. Near any compact subarc of the upper curve it is 0 if C≤0 and 1 simple root if C>0. Only the extra root is beyond a uniform negative-phase cutoff; no four-root cell or finite real saddle can accumulate onto a finite point of either constant curve. These tubes have qualitative widths, not numerical widths uniform in ratio endpoints.
2. **An explicit upper-side zero-free region near collision.** For b_C<b≤1.55 and t_*(b)≤t<1, H is strictly negative at all finite real phases, not merely on t=t_*.
3. **An explicit lower-side at-most-two region before the lower constant crossing.** Write h=b−1, y=(1−t)/h and restrict to 0<h≤.08 and 1/3+(5/2)h<y<.65. Let K_j(m) be the exact zero-phase G derivatives after dividing the positive tilted zeroth moment, regarded as linear forms in the tilted mean m, and r=−A_poly/B_poly. In the strict open off-curve subset
0<m−r<−K_1(r)/(∂_m K_1),
the entire H has at most two real roots counted with multiplicity. If also m−r<K_0(r)/(−∂_m K_0), it has exactly two, both simple, one of each sign. All thresholds have exact rational pin coefficients. The larger subset with at most two permits H(0)≤0; it nevertheless excludes any four-root cell. Both extend to their near-curve boundaries m=r. In particular for every constant 0<κ<4/45 and sufficiently small h, the explicit scaled family 0≤y−y_l(h)≤κ/log(1/h)^2 has exactly two simple roots, including actual off-curve C<0 pins.

## Tubes and the upper explicit region

The compact-uniform negative-tail escape theorem gives just one simple tail root iff C>0 near either curve; the positive tail is uniformly strictly negative. For each finite point of the lower curve its two finite simple roots are isolated, persist by the implicit function theorem, and have nonzero phase derivative on small isolating intervals. Away from those intervals and the two tails the source has uniform nonzero sign on the remaining compact phase set and at nearby pins. On the upper curve the same argument has no finite zero to persist. Compact pin subarcs are covered by finitely many of these local neighborhoods, with uniform phase cutoffs after enlargement. Thus exact off-curve counts, no extra finite real double zeros, and the stated no-accumulation result follow. The argument does not prevent a finite saddle wall strictly separated from the curves.

For the more explicit upper-side statement, any stated pin with C≤0 lies in the previously proved uniform endpoint chart b∈[1.533,1.55], t≥.9985. That adjacent-beta-derivative envelope was certified for the actual rectangular weights at **every** finite pin of the endpoint chart; it used C=0 only to ensure negative curvature and to rationalize the negative-phase test G′(0)>0. On the present C≤0 side, strict decreasing density beyond b_C gives G''<0 globally again. The on-curve-algebraic value K_1(r)>0 was already proved across the whole chart as a polynomial inequality. On this chart B_poly<0 and ∂_m K_1<0, both now checked exactly, so C≤0 implies m≤r and K_1(m)≥K_1(r)>0. Thus G is negative on the negative half-line by strict concavity and its negative value at zero, while the affine beta envelope excludes every nonnegative phase. This extends the endpoint proof to the whole finite upper-side region.

## Lower explicit region and absence of a four-root cell

On the scaled small-h chart the original endpoint comparison is independent of C: rho is positive at w0=3h/5 and is bounded below by the explicit two-term negative singular kernel on 0<w≤w0. For C≤0 the pushed density starts negative and ends negative (at C=0 its initial derivative makes it strictly negative immediately); its positive cutoff value and the global two-turn theorem therefore give exactly the sign pattern −,+,−. The same FP split of G′ applies, with no additive constant by matching differentiated Watson tails. The singular comparison starts negative and decreases for positive phase, and the ordinary residual has one negative-to-positive change in w. Consequently G′(s)<0 for all s≥0 whenever G′(0)<0.

The known exact inequalities at the rational substitution m=r are K_0(r)>0, K_1(r)<0 and K_3(r)+K_2(r)/2>0 over the entire scaled small-h chart (the K_0 polynomial was already certified on the larger physical y chart). The new Bernstein replay gives B_poly>0, ∂_m K_1>0, ∂_m K_0<0, and ∂_m(K_3+K_2/2)>0 throughout the scaled chart. Thus m−r≥0 represents C≤0, the first stated threshold is precisely sufficient for G′(0)<0, and G'''(0)+G''(0)/2>0 holds automatically there. The second threshold keeps H(0)>0.

For s<0, if G''(0)≥0, the negative-half curvature has at most the initial − to + transition (or is everywhere negative), and G' starts positive at far left but ends negative at zero. Thus G has exactly one strict maximum on the negative half-line. If G''(0)<0, use the same normalized curvature transform argument as in the on-curve proof: the right density sign-change u2 lies above 1/2 by the positive cutoff, and G'''(0)+(1−u2)G''(0)>0. This gives strict concavity on the negative half-line and again one strict maximum. If G(0)>0 the negative tail therefore gives precisely one simple negative root; positive monotonic decrease and negative right tail give precisely one simple positive root. If G(0)<0 there is no positive root and the negative half-line has at most two multiplicities. If G(0)=0 the origin root is simple since G′(0)<0, and one negative root follows with no positive root. This proves the at-most-two claim throughout the larger conditional region.

For the scaled strip, use the exact lower crossing expansion y_l=1/3+1/(3ℓ)+ν_*/ℓ²+o(ℓ^−2), ℓ=log(1/h), and the established next bounded-phase limiting density D_(ν_*+η)=D_(ν_*)−η/6. The two needed integrals are
∫ D_(ν_*)=1/27,  ∫ (u−1)D_(ν_*)=−1/135.
They follow by u=z²: ∫ log[(1−√u)/(1+√u)]du=−2 and ∫u log[(1−√u)/(1+√u)]du=−4/3. Thus the limiting origin value is proportional to 1/27−η/6>0 and the limiting G′(0) to −1/135+η/12<0 uniformly on 0≤η≤κ<4/45 (uniformity also follows by taking a convergent subsequence in this compact interval). Since y≥y_l is exactly the C≤0 direction, the scaled family is inside the proven two-root regime for all sufficiently small h. This excludes four roots on an actual off-curve logarithmic pin strip, rather than only along C=0 or along one fixed sequence.

The new exact rational slope replay passes both charts. All constants use the same F and G normalizations up to positive pin scalars, which have no effect on the inequalities or root multiplicities. No inference about the whole global finite-saddle locus or the remaining off-curve parameter space is made.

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

g0=[s.factor(sum(s.binomial(n,j)*(-1)**(n-j)*fs[j] for j in range(n+1))) for n in range(4)]
h,y=s.symbols('h y')
from fractions import Fraction as F
from math import comb,factorial
W=s.symbols('W')
P=s.cancel(P/(h**4*(y+1)))
def bb(expr,vars,box):
 poly=s.Poly(expr,*vars);n,m=poly.degree_list(); aa={i:F(z) for i,z in poly.terms()}
 def mat(n,o,p):
  return [[sum(F(comb(j,k)*comb(i,k),comb(n,k))*o**(j-k)*(p-o)**k for k in range(min(i,j)+1)) for j in range(n+1)] for i in range(n+1)]
 U=mat(n,*map(F,box[0]));V=mat(m,*map(F,box[1]))
 B=[[sum(U[i][k]*aa.get((k,j),0) for k in range(n+1)) for j in range(m+1)] for i in range(n+1)]
 return [sum(V[j][k]*B[i][k] for k in range(m+1)) for i in range(n+1) for j in range(m+1)]


v=s.symbols('v')
defs={bs:1+h,t:1-h*y}



upper=s.Rational(13,20); lower=s.Rational(1,3)+s.Rational(5,2)*h
def br(P,a,b):
 return bb(s.factor(P),(h,v),[(a,b),(0,1)])
def pos(R,a,b,strict=True):
 n,d=s.fraction(s.factor(R))
 den=br(d,a,b)
 assert min(den)>0 or max(den)<0
 num=br(n if min(den)>0 else -n,a,b)
 assert min(num)>0 if strict else min(num)>=0 and max(num)>0

def strict(R,vs,coords):
 n,d=s.fraction(s.factor(R)); b=bb(d,vs,coords)
 assert min(b)>0 or max(b)<0
 c=bb(n if min(b)>0 else -n,vs,coords)
 assert min(c)>0
for R in [-BP,-s.diff(g0[1],m)]:
 strict(R,(bs,t),[(F(1533,1000),F(31,20)),(F(1997,2000),1)])
print('upper-side slope and constant branch verified',flush=True)
for R in [BP/h**2,s.diff(g0[3]+g0[2]/2,m)/h,s.diff(g0[1],m)/h,-s.diff(g0[0],m)/h]:
 RR=s.factor(s.cancel(R.subs({bs:1+h,t:1-h*y})).subs(y,lower+v*(upper-lower)))
 strict(RR,(h,v),[(0,F(2,25)),(0,1)])
print('lower-side slopes for value, first and curvature combination verified',flush=True)
```
