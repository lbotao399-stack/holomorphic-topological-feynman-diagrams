# Four-terminal phase root from minus infinity: inverse-square law and bounded offset
Combining the [verified first-fold atlas](FOUR_TERMINAL_GLOBAL_FIRST_REAL_FOLD.md) with the exact endpoint threshold below gives a second way for the number of real phase zeros to change: through infinity rather than through a finite multiple zero. The statements concern t∈[.815,.81513] and b approaching b_C(t) from above, not general later times.

## Root-count prerequisites and multiplicities
For G(ξ)=e^(−ξ)H(ξ), exact curvature is the Laplace integral of f=(1−x)^2D, with kernel exp(ξ(x−1)). In the post-C cell containing the entire compact b_C(t) graph, the established two-turn guards force D to decrease into an initial negative valley, then increase and finally decrease. The accepted strict origin/central charge vs intervening negative left mass implies that M(x)=∫_0^x f has at most one sign change, positive to negative, and M(1)<0: before the central lobe, accumulated negative left mass beats both positive charges, so M cannot turn positive even after all the central positive mass is accumulated. Before this dominance point, M first can increase only in the initial lobe and can otherwise only decrease. If D(0)≤0, strict initial decrease means there is no initial positive charge and M is nonpositive everywhere, strictly negative on an interval. Those conclusions use the exact two-turn, height and mass gates, not the sign of D(0) alone.

Extend M as constant M(1) for x≥1. For s>0, e^(−s)G″(−s)/s=∫_0^∞ M(x)e^(−sx)dx, by swapping the integrated density against the exponential. If M≤0, the integral is strictly negative. If M has one +→− change at a>0, multiply the integral by e^(sa) and differentiate in s: the integrand of the derivative is (a−x)M(x)e^(s(a−x))≥0, positive on a set of positive measure, so any zero is simple and unique. In the original ξ coordinate, any zero is a +→− curvature crossing as ξ increases. For ξ≥0 a distinct exact tilted-right mass witness proves strict negative curvature, regardless of s=0 endpoint or D(0). Thus for D(0)≤0 there is strict concavity at every real ξ; more generally G″ has at most one zero counting multiplicity. The multiplicity form of Rolle gives at most three real zeros of G counting multiplicity: from any finite ordered set totaling N zeros, G′ has at least N−1 counted via the reductions at repeated zeros plus one Rolle zero strictly between each distinct pair, and G″ at least N−2. G is nonzero analytic since the +12 source is strictly positive. Multiplication by e^ξ does not change multiplicities.

The actual finite samples G(−7)<0<G(+12) hold uniformly around b_C by the existing outer source witness (this graph is well outside the inner fold strip). The sign of D(0) flips from negative to positive as b increases through b_C; the established right tail is negative. At b_C strict concavity and both negative tails give no zeros to the left of −7 (the two zeros are between −7,+12 and after +12). For b>b_C nearby the positive left tail forces a third root left of −7, simple and unique by the count bound. This root goes to −∞ as b decreases to b_C. Escape is uniform in t on the fixed closed slab: a bounded subsequence of such roots would, by t compactness and continuity, give a zero at ξ≤−7 on the limiting b_C graph, which is impossible. The negative left tail at b_C follows directly below, not by sign extrapolation from D(0)≠0.

## Exact leading density jet and Laplace cutoff
Use the pinned density derivative D′(x)=Z/(den·sqrt(p)), where p=x(1−x)L and den(0)=−96(b−1)b²(1+t)². Define R(x;b,t)=Z/[den·sqrt((1−x)L)] near x=0. Its analytic expansion has fixed-size radius and uniform bounded low derivatives for parameters in a small closed neighborhood of the compact b_C graph. Strict Z(0)>0 is an exact high3-postC guard. Hence, uniformly,
D(x)=D0+d sqrt(x)+e x^(3/2)+O(x^(5/2)),
d=2R(0)<0, e=(2/3)R′(0).
D0 is the actual signed density limit, not an atom. Let Y(s)=G(−s). Choose a fixed sufficiently small 0<η<1 and J(s)=∫_0^η D(x)e^[s(1−x)] dx. Then (Y−J)″=∫_η^1 (1−x)^2D(x)e^[s(1−x)] dx exactly. The remainder is bounded by a uniform L¹ bound of f over [η,1] times e^[(1−η)s]; integrating twice adds only an affine term and preserves this exponential bound. The needed L¹ bound follows from analyticity in parameters and the explicit integrable endpoint bound f=O((1−x)^−1/2) near x=1. This cutoff is essential: the unweighted D integral all the way to x=1 is not assumed convergent. Now direct x→u/s in J gives uniformly
s e^(−s)Y(s)=D0+a s^−1/2+c s^−3/2+O(s^−5/2),
a=d Γ(3/2)<0, c=e Γ(5/2).
Extending the truncated monomial integrals to infinity costs only an exponentially small term; the remainder integral is bounded by a constant times Γ(7/2)s^−5/2. In particular, at b_C with D0=0 the left tail is strictly negative divergent, while D0>0 gives positive divergent left tail. There is no s^−1 term, so the escape scale is not logarithmic. For rigor, the affine coefficients of Y−J are bounded by continuity on the compact parameter box.

## Root location
At the escaping root set v=s^−1/2. As D0↓0 the uniform escape gives v→0, and exact equation 0=D0+a v+c v³+O(v⁵), with a bounded away from zero, yields v=−D0/a+O(D0³). Substituting back gives v=−D0/a+c D0³/a⁴+O(D0⁵), so
s=a(b,t)^2/D0(b,t)^2 + 2c(b,t)/a(b,t) +O(D0(b,t)^2)
 = a(b,t)^2/D0(b,t)^2 +3e(b,t)/d(b,t)+O(D0(b,t)^2).
The leading term here uses the full b-dependent coefficient and density; replacing both by their first-order threshold values incurs an O(1/(b−b_C)) error, not O(1).

Indeed if δ=b−b_C(t)>0, the Hermite endpoint identity gives D0=κ(t)δ+O(δ²), with
κ(t)=−[(b_C+1) I0 / (96(b_C−t)(b_C−1))]·∂_b[AC+BC m(q)] evaluated at b_C,
I0=∫_0^1 dx/sqrt(p)>0.
The rational strict derivative witness makes κ uniformly positive on the verified t slab. Therefore ξ_esc δ²→−[d(b_C,t)Γ(3/2)/κ(t)]². The phase root entering from infinity is always simple for finite δ>0 in this family. No numerical enclosure for the escape coefficient or later-time continuation is claimed; d,e,κ are exact analytic expressions in already pinned jets and elliptic moments.

## Global root count just past the first finite double zero
This uses the complete, independently verified top-sliver curvature, source and stationary-phase gates. The rational endpoint-C checker below was independently rerun.

1. Right tail. For fixed physical 1<b<=6/5, t in the top sliver, set u=1−x. The pinned density is D=∫_x^1 A(v)/sqrt(p(v))dv+B/sqrt(p), with p=x(1−x)L and L(1)=1. All vv_j and A are regular at x=1. Since d=−∂_u+1/(2u)+O(1), the only u^−2 coefficient of B is (3/4)vv3(1) from x³d²(vv3). At r=0 the cubic jet V3 is solely the C (1,2) jet: its weight is −(8/3)b⁴, its constant prefactor −(b²−1)/(2b), and the linear part of κ is ((1−b)y+(1+b)E)/(4b). Extracting yE² from κ³/6 gives V3(r=0)=−(b−1)²(b+1)³/96. Thus vv3(1)=−(1−t)(b−1)²/12. Consequently f(x)=(1−x)²D(x) has leading term −(1−t)(b−1)² u^−1/2/16. Rescale u by ξ in the Laplace integral (and discard the exponentially damped complement): G″(ξ)∼−sqrt(π)(1−t)(b−1)² ξ^−1/2/16. Twice integrating gives G→−∞, irrespective of affine integration constants. This is pointwise in b>1; no misleading uniform tail at b=1.

2. Left tail and independent transition. Exact Hermite identity gives sign D(0)=−sign C(b,t), where C=AC+BC·m(q) and q=(1+1/b)t/(1+t). The coefficients in the script are those of the pinned engine. The angular mean m(q) increases with q: derivative is the positive covariance between x and x/[2(1−qx)] in the normalized elliptic measure. As q decreases with b, m<.65, BC>0, BC_b>0 and AC_b+.65BC_b<0 imply C_b<0. The new exact rational script verifies these four facts and places the unique analytic C-zero b_C(t) strictly between 47/40 and 19/16 for every .815≤t≤.81513. It also confirms C<0 throughout the innermost fold strip. Consequently D(0)<0 below b_C and >0 above. For nonzero D(0), G″(−s)∼D(0)e^s/s by elementary rescaling; twice integrating w.r.t. s gives the same sign divergence for G(−s). At b_C, the sole high3-postC worker contains [47/40,19/16]×[.815,.81513], and its strict Bernstein Z(0)>0 with the known negative denominator proves D′<0 immediately right of 0. Thus D(0)=0 still gives G(−∞)=−∞: integrate a fixed strictly negative subinterval in that initial negative lobe, and bound all possible positive contributions strictly farther from x=0 by relative exponential suppression. This is a phase root coming from infinity when b increases through b_C, not a finite multiple root.

3. Root census. Work at fixed t>T* sufficiently close, inside the existing top sliver. For b≤b_C the actual strict concavity follows from the ordinary/scaled gates or from the post-C proof with no positive-origin lobe (M≤0 and M(1)<0). Both tails are negative and +12 is positive. Exactly two simple roots. For b>b_C outside the inner trap, the true H(−7)<0<H(+12) and the tails are +∞/−∞ for G. The post-C variation proof bounds total multiplicity by three, so exactly three simple roots. At b_C, the unique extra left root of the adjoining b>b_C branch escapes to −∞: it lies to the left of −7 and cannot have a finite limit, since the strictly concave b_C slice has neither a zero to the left of −7 nor a zero at −7.

4. Inner trap. In the inner strip the only possible minimum of G is in [−7.35,−6.9], from strict G′ faces and the proved shape (increase then decrease of G′). Let S=H(z,t,χ) on the pinned unique H_ξ=0 branch. If S<0 this supplies a negative sample. If S=0 the corresponding G root is a double minimum, plus one simple root; the right positive source and right tail force the latter, and variation excludes more. If S>0 then H≥S on [−7.15,−6.9] by strict H curvature and H_ξ=0 on that subinterval, and H at lower phases [−7.35,−7.15] is larger still by old strict H_ξ<0. Thus G's minimum is positive. Left tail and +12 source positive, right tail negative, so exactly one simple root. The local IFT provides unique b_f(t)<6/5 close to 6/5 with S=0; S increases with b, so b_C<b<b_f has three simple roots, b=b_f one double plus one simple, and b_f<b≤6/5 one simple. At t=T*, b_f=6/5. This does not assert future global counts outside the fixed sliver or uniformity at b=1. H=e^ξG, so multiplicity agrees.

5. Exact endpoint-C script (Python3 + SymPy, no repository inputs nor density replay). Output directed positive floors×10⁹: 410123002, 2888459865, 394284450, 25532507, 155056088, 21740218, 3627854, 14865169, 5113702, 892847, 394042.
```python
import sympy as s
from fractions import Fraction as F
from math import comb
from itertools import product
b,t,u,v=s.symbols('b t u v')
lo,hi=F('.815'),F('.81513')
A=b*(b-1)*((b+5)*t*t+(10*b-2)*t-7*b-7)
B=-b**3*(1+t)**2+b*b*(-12*t*t+10*t+6)+b*(15*t*t-18*t+7)+10*t*t-14*t
def bern(P,bl,bh):
 bl,bh,l,h=map(s.Rational,(bl,bh,lo,hi))
 Q=s.Poly(P.subs({b:bl+(bh-bl)*u,t:l+(h-l)*v},simultaneous=True),u,v);d=Q.degree_list(); a=Q.as_dict()
 return min(sum(a.get((i,j),0)*s.Rational(comb(k,i),comb(d[0],i))*s.Rational(comb(m,j),comb(d[1],j)) for i in range(k+1) for j in range(m+1)) for k,m in product(*(range(j+1) for j in d)))
def mom(q):
 a=[F(comb(2*j,j),4**j)**2*q**j for j in range(100)]
 d=sum(a); n=sum(r*F(2*j+1,2*j+2) for j,r in enumerate(a)); e=q**100/(1-q)
 return n/(d+e),(n+e)/d
q=lambda b,t:(1+1/b)*t/(1+t)
z=F(303,500); l,h=F(47,40),F(19,16)
assert 2*hi/(1+hi)<F(9,10) and q(F(60000,50003),hi)<F(33,40)
for P,bl,bh in [(B,1,F(6,5)),(s.diff(B,b),1,F(6,5)),(-s.diff(A+s.Rational(13,20)*B,b),1,F(6,5)),(-(A+s.Rational(61,100)*B),F(60000,50003),F(6,5)),(A+B/2,1,F(26,25)),(A+z*B,l,l),(-(A+z*B),h,h)]:
 L=bern(P,bl,bh); assert L>0; print(int(L*10**9))
for x in (F(13,20)-mom(F(9,10))[1],F(61,100)-mom(F(33,40))[1],mom(q(l,lo))[0]-z,z-mom(q(h,hi))[1]):
 assert x>0; print(int(x*10**9))
```

## Smooth compactification and monotone entry
This is a further analytic consequence of the above verified near-threshold source, mass and jet proof. All statements concern the already certified t slab [.815,.81513]. Write δ=b−b_C(t). The unique entering root on δ>0 near zero is ξ_esc=−s, v=s^−1/2>0. Uniformly in t, v extends as a smooth one-sided function through δ=0 and
v=−κ(t)/a_C(t)·δ+O(δ²),   ∂_b v=−κ(t)/a_C(t)+O(δ)>0,
∂_b ξ_esc=2[a_C(t)/κ(t)]² δ^−3(1+O(δ))>0.
Here a_C=d(b_C,t)Γ(3/2)<0 and κ=∂_bD0(b_C,t)>0, exactly as defined in the preceding escape-rate calculation. The errors and the existence of a sufficiently small uniform δ strip follow by compactness and smoothness; no explicit numerical width is claimed.

## Proof of smooth extension, not convergent analytic series
The normalized equation is F(v,b,t)=s exp(−s) G(−s)=0 with s=v^−2. Use the exact earlier cutoff J(s) at a fixed η. The difference Y−J and all of its s and parameter derivatives needed at any finite order have bounds by a polynomial in s times exp((1−η)s): for the second and higher s derivatives use their tail integral and the bound of each parameter derivative of f in L¹([η,1]); for the first two orders integrate this bound and retain the bounded affine terms. L¹ holds uniformly because each parameter derivative preserves the integrable u^−1/2 right-endpoint order in the explicit jets, t and b in a compact neighborhood not touching b=1 or t=b. Thus s exp(−s)(Y−J) is flat at v=0, including derivatives, and extend it by zero to v<0.

In the cutoff contribution, write D(x)=D0+sqrt(x)W(x) near zero, where W analytic in x and the parameters, with W(0)=d. With x=v²y², the normalized equation contribution is ∫_0^(sqrt(η)/v)2y exp(−y²) [D0+v y W(v²y²)]dy. Choose a smooth even cutoff χ(z), equal to 1 for |z|≤sqrt(η)/2 and supported within |z|<sqrt(η); supply the D0 term over the whole half-line, and replace v y W(v²y²) by χ(vy) v y W(v²y²) integrated on y≥0. On v>0 the difference is flat with all relevant derivatives: integrals and moving-face terms have Gaussian suppressions already for y≥sqrt(η)/(2v), and every derivative costs at most polynomial powers of y and 1/v. This extended integral is manifestly smooth for positive or negative v by dominated differentiation: differentiating the smooth compact profile in vy costs polynomial powers of y times the fixed Gaussian. Its odd term is odd in v. Consequently F has smooth extension with F(0,b,t)=D0 and F_v(0,b,t)=a(b,t). The exact v-root on v>0 is unique by stationary sign/variation and matches the implicit branch. No analyticity in v through zero is asserted: a smooth Laplace asymptotic need not converge; the cutoff errors can have flat terms.

At b=b_C(t), F=0 and F_v=a_C strictly negative uniformly; F_b=κ strictly positive uniformly. The smooth implicit function theorem gives v(δ,t), and compactness glues local branches with a common δ width (the exact root uniqueness also glues them). Taylor of v and v_b gives the displayed formulas; use ∂_bξ=2v^−3v_b. Equivalently, the compactified phase variable v crosses the boundary v=0 transversely, with exact slope −κ/a_C. This is a monotonicity result only for the incoming far-left root close to b_C, not for any other root or distant b.

## Distinct inward motion of the two four-terminal phase transitions
Independent rational replay; no density or center rerun. For t∈[.815,.81513], independently certified b_C(t)∈(47/40,19/16) is the point where D(0)=0 and the third root enters from ξ=−∞. The exact checker below gives
−0.881294 ≤ b_C′(t) ≤ −0.405128.
On the parameter rectangle containing b_C, the checker bounds C_t between −1.752119 and −.903623, C_b between −2.230464 and −1.988121, where C=AC+BC·m(q), and b_C′=−C_t/C_b. It uses angular moment coefficient positivity: 100 terms plus e=q^100/(1−q) bound D,N; e′ bounds their positive derivative tails. For m_q=(N′−m D′)/D use upper N′ at q_hi, lower m,D,D′ at q_lo; m_q≥0 by the previously proved covariance. Rational Bernstein treats AC_t,BC_t,AC_b,BC_b,BC on the actual rectangle. The directed upper m_q is .350089084. No assertion about analyticity of the entering phase at infinity follows from this time slope.

By contrast b_f(t) is the finite double phase graph, defined locally from the pinned stationary value H(z,t,χ)=0; it starts at b_f(T*)=6/5 and moves inward near T* by b_f′=−H_t/H_b<0 (the pinned H_z<0 implies H_b>0). Within the certified overlap, the two transitions are separated by more than 60000/50003−19/16 > .0124 in b. No ordering of their speed magnitudes is inferred. Same direction in parameter space, different mathematical events: first is transverse passage through compactified ξ=−∞, second is real pair annihilation at finite ξ.

Exact Python3/SymPy replay, no inputs:
```python
import sympy as s
from fractions import Fraction as F
from math import comb
from itertools import product
b,t,u,v=s.symbols('b t u v')
bl,bh,tl,th=map(F,['1.175','1.1875','.815','.81513'])
A=b*(b-1)*((b+5)*t*t+(10*b-2)*t-7*b-7)
B=-b**3*(1+t)**2+b*b*(-12*t*t+10*t+6)+b*(15*t*t-18*t+7)+10*t*t-14*t
def bern(P):
 l,h,a,c=map(s.Rational,(bl,bh,tl,th))
 Q=s.Poly(P.subs({b:l+(h-l)*u,t:a+(c-a)*v},simultaneous=True),u,v);d=Q.degree_list(); a=Q.as_dict()
 vals=[sum(a.get((i,j),0)*s.Rational(comb(k,i),comb(d[0],i))*s.Rational(comb(m,j),comb(d[1],j)) for i in range(k+1) for j in range(m+1)) for k,m in product(*(range(j+1) for j in d))]
 return F(min(vals)),F(max(vals))
qlo=(1+1/bh)*tl/(1+tl);qhi=(1+1/bl)*th/(1+th)
def moments(q):
 w=[F(comb(2*j,j),4**j)**2 for j in range(100)]
 def sums(A):
  d=sum(a*q**j for j,a in enumerate(A));dp=sum(j*a*q**(j-1) for j,a in enumerate(A) if j)
  return d,dp
 D,Dp=sums(w);N,Np=sums([a*F(2*j+1,2*j+2) for j,a in enumerate(w)])
 E=q**100/(1-q);Ep=100*q**99/(1-q)+q**100/(1-q)**2
 return D,Dp,N,Np,E,Ep
D,Dp,N,Np,E,Ep=moments(qlo); DD,DDp,NN,NNp,EE,EEp=moments(qhi)
ml=N/(D+E); mh=(NN+EE)/DD
mP=(NNp+EEp-ml*Dp)/D
at,bt,B0=(bern(P) for P in (s.diff(A,t),s.diff(B,t),B));Ab,Bb=(bern(P) for P in (s.diff(A,b),s.diff(B,b)))
assert at[1]<F('4.45') and bt[1]<F('-9.2') and B0[0]>0 and B0[1]<F('1.16')
assert F('.60')<ml<mh<F('.61') and 0<mP<F('.40')
assert (1+1/bl)/(1+tl)**2<F('.57')
CT=F('4.45')-F('9.2')*F('.60')+F('1.16')*F('.40')*F('.57')
assert CT==F('-.80552')
print('directed m upper / derivative upper', (10**9*mh).__ceil__(),(10**9*mP).__ceil__(),'C_t upper',CT)

# Signed intervals; m' >=0 by covariance, with m′ <= mP.
qlt=(1+1/bh)/(1+th)**2; qht=(1+1/bl)/(1+tl)**2
qbh=th/(1+th)/bl**2
assert bt[1]<0 and Bb[0]>0
Ctt=(at[0]+bt[0]*mh, at[1]+bt[1]*ml+B0[1]*mP*qht)
Cbb=(Ab[0]+Bb[0]*ml-B0[1]*mP*qbh, Ab[1]+Bb[1]*mh)
assert Ctt[1]<0 and Cbb[1]<0
slo=-Ctt[0]/Cbb[1];shi=-Ctt[1]/Cbb[0]
print('directed C_t,C_b,b_Cprime, 1e6',*[(int((10**6*l).__floor__()),int((10**6*h).__ceil__())) for l,h in (Ctt,Cbb,(slo,shi))])
```
Expected directed intervals ×10^6: C_t (-1752119,-903623), C_b (-2230464,-1988121), b_C′ (-881294,-405128).
## Exact numerical envelope for inverse-square escape coefficient
Independent exact scalar arithmetic; no density atlas, source or center replay. For every t∈[.815,.81513], the earlier uniform C_t<0 and the new directed signs at the b faces give 1.18556<b_C(t)<1.18565. The coefficient in ξ_esc=−Λ(t)(b−b_C)^−2(1+O(b−b_C)) satisfies
0.002046968 ≤ Λ(t) ≤ 0.002070264.

At x=0 the pinned finite-engine numerator and denominator reduce algebraically to Z(0)=32 b⁴(b−1)(1−t)(1+t)² and den(0)=−96 b²(b−1)(1+t)². Reproduce only this symbolic substitution by executing the prefix before Cbar= of the pinned `finite_base.py` in the [0.80 certificate](FOUR_TERMINAL_DISCRIMINANT_EIGHT_TENTHS.md) (SHA f7686fd499667cdf9eae6ce928e9a6827640f5d1cf21c1986a636956e1010998), and factor Z.subs(x,0) and den.subs(x,0); no checker dispatch involved. Thus d=2Z(0)/(den(0)√L(0))=−2b²(1−t)/(3√L(0)). Let W(q)=Σ μ_j²q^j, then I0=πW(q)/√L(0). In κ=−(b+1)I0 C_b/[96(b−t)(b−1)], the same √L cancels from (d Γ(3/2)/κ)², yielding
Λ = [32 b² (b−1)(1−t)(b−t) / ((b+1) W(q) C_b)]² / π
evaluated at b=b_C(t). C_b here is the derivative of AC+BC·m(q), not that of D0.

The two selected b faces use monotonic t from the previous exact slope certificate; the directed left face is positive at the largest t, right face negative at smallest t. For the narrow correlated q range, Wallis100 controls W(q) and m(q), and termwise-positive derivative series with explicit geometric derivative errors control m_q. The last bound uses only rational product bounds; arctan Machin bounds are verified inside this checker. At those constants the Λ interval width is 0.000023296 (about 1.13% of its midpoint). Numerical values are exact rational outward enclosures, not measured uncertainty.

```python
import sympy as s
from fractions import Fraction as F
from math import comb
from itertools import product
b,t,u,v=s.symbols('b t u v')
bl,bh,tl,th=map(F,['1.18556','1.18565','.815','.81513'])
A=b*(b-1)*((b+5)*t*t+(10*b-2)*t-7*b-7)
B=-b**3*(1+t)**2+b*b*(-12*t*t+10*t+6)+b*(15*t*t-18*t+7)+10*t*t-14*t
def bern(P):
 l,h,a,c=map(s.Rational,(bl,bh,tl,th))
 Q=s.Poly(P.subs({b:l+(h-l)*u,t:a+(c-a)*v},simultaneous=True),u,v);d=Q.degree_list(); a=Q.as_dict()
 vals=[sum(a.get((i,j),0)*s.Rational(comb(k,i),comb(d[0],i))*s.Rational(comb(m,j),comb(d[1],j)) for i in range(k+1) for j in range(m+1)) for k,m in product(*(range(j+1) for j in d))]
 return F(min(vals)),F(max(vals))
def moments(q):
 w=[F(comb(2*j,j),4**j)**2 for j in range(100)]
 def sums(A):
  d=sum(a*q**j for j,a in enumerate(A));dp=sum(j*a*q**(j-1) for j,a in enumerate(A) if j)
  return d,dp
 D,Dp=sums(w);N,Np=sums([a*F(2*j+1,2*j+2) for j,a in enumerate(w)])
 E=q**100/(1-q);Ep=100*q**99/(1-q)+q**100/(1-q)**2
 return D,Dp,N,Np,E,Ep

q=lambda b,t:(1+1/b)*t/(1+t)
def cbfit(b,t):
 D,P,N,Q,E,Ep=moments(q(b,t))
 AA,BB=(F(p.subs({globals()['b']:s.Rational(b),globals()['t']:s.Rational(t)})) for p in (A,B))
 assert BB>0
 return AA+BB*N/(D+E),AA+BB*(N+E)/D
L=cbfit(bl,th)[0];H=cbfit(bh,tl)[1]
assert L>0>H
print('C edge floors and ceilings ×1e9',(10**9*L).__floor__(),(10**9*H).__ceil__())
D,Dp,N,Np,E,Ep=moments(q(bh,tl));DD,DDp,NN,NNp,EE,EEp=moments(q(bl,th))
ml=N/(D+E); mh=(NN+EE)/DD
pl=(Np-mh*(DDp+EEp))/(DD+EE)
ph=(NNp+EEp-ml*Dp)/D
assert 0<pl<ph and ml<mh
Ab,Bb,B0=(bern(P) for P in (s.diff(A,b),s.diff(B,b),B))
assert Bb[0]>0 and B0[0]>0
ql=tl/(1+tl)/bh**2;qh=th/(1+th)/bl**2
cblo=Ab[0]+Bb[0]*ml-B0[1]*ph*qh
cbhi=Ab[1]+Bb[1]*mh-B0[0]*pl*ql
assert cblo<cbhi<0
numerlo=32*bl**2*(bl-1)*(1-th)*(bl-th)
numerhi=32*bh**2*(bh-1)*(1-tl)*(bh-tl)
Wlo,Whi=D,DD+EE
# Verify 333/106 < pi < 355/113 by Machin plus alternating arctan.
def arc(x,n):
 return sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(n))
pilo=16*arc(F(1,5),12)-4*arc(F(1,239),13)
pihi=16*arc(F(1,5),13)-4*arc(F(1,239),12)
assert F(333,106)<pilo<pihi<F(355,113)
clo=(numerlo/((1+bh)*Whi*(-cblo)))**2/F(355,113)
chi=(numerhi/((1+bl)*Wlo*(-cbhi)))**2/F(333,106)
for l,h in ((Wlo,Whi),(pl,ph),(cblo,cbhi),(clo,chi)):
 print('endpoints ×1e9',(10**9*l).__floor__(),(10**9*h).__ceil__())
assert F('.002')<clo<chi<F('.004')
```
