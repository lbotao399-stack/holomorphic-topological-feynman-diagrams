# Both four-terminal real phase roots escape to positive infinity at equal ratio
Use the same original family and phase gauge as the [first-fold certificate](FOUR_TERMINAL_GLOBAL_FIRST_REAL_FOLD.md). Let δ=1−1/b→0+, k=t/(1+t), t∈[.815,.81513]. For all sufficiently small δ there are exactly two simple real roots by the earlier certified scaled strict concavity, true positive source and negative tails. Ordered roots satisfy uniformly in t
ξ_left=(√2−1)/δ + c_left(k) + O(δ),
ξ_right=3/δ + c_right(k) + O(δ),
where c_left(k)=[(19−11√2)k/14−9/14+13√2/28]/(k−1/2) and c_right(k)=[9/7−31k/14]/(k−1/2). The error convention is uniform existence, not an explicit δ width. This boundary differs from the [single negative-infinity root entering through b_C](FOUR_TERMINAL_ROOT_FROM_MINUS_INFINITY.md).

## Scaled limit in the actual pinned angular integral
Use z=1−δ, q=(1+z)k and the established representation H=Σ_j∫₀¹∫₀¹ U_j(x,z,k)(ξ s)^j e^(ξxs) ds dx/[π√(x(1−x))(1−qx)^(3/2)]. G=e^(−ξ)H. For ξ=ρ/δ with ρ in any fixed compact positive interval set x=1−δu, xs=1−δv. Domain is 0≤u≤v≤1/δ, with measure δ^(3/2)du dv/[π√u (1−δu)^(3/2)(1−q+qδu)^(3/2)]; exponential becomes exp(−ρv). Note s=(1−δv)/(1−δu), not xs. The exact jet identity gives U_j(1−δu,1−δ,k)=δ^j [L_j(k)+δ M_j(u,k)+O(δ² P(u))], with L_j=8(k−1)^2(2k−1)^3 times (3,−7,−1,1)_j. Since each U_j is polynomial, the remainder is bounded by a fixed polynomial in u uniformly in k and δ on the region of use. On x≥1/2 all other denominators are bounded away from zero uniformly and their first two δ derivatives are bounded by fixed polynomials in u. Taylor expanding s^j similarly on that half costs polynomial powers of u,v. The majorant is u^−1/2 exp(−ρ_min v) times a polynomial; this applies to derivatives in ρ as well. The region x<1/2 contributes exponentially small in 1/δ even after δ^−3/2 scaling, since xs≤1/2, original measure has finite integral and the original polynomial factors grow at most δ^−3. Extending the expanded integrals to the whole wedge gives only an exponentially small tail.

Integral of u^−1/2 exp(−ρv) on the wedge is √π ρ^−3/2. Thus δ^−3/2 G tends uniformly to L(ρ,k)/[√π(1−2k)^(3/2)ρ^(3/2)], where L=Σ ρ^j L_j=8(k−1)^2(2k−1)^3 (ρ−3)(ρ²+2ρ−1). Common k factor is negative. The positive simple roots √2−1 and 3 have sign sequence −,+,− around them, forcing one actual root in each arbitrarily small scaled neighborhood uniformly in t. These are the exhaustive two from the existing certified strict concavity, not extrapolation of a tail truncated at fixed b. As an independent consistency check, at z=1 all U1,2,3 vanish identically and U0=24x²(k−1)^2(2k−1)^2(2kx−1)<0 for x>0; hence no finite real phase root remains at the limiting boundary.

For the first correction, under the normalized wedge measure u has Gamma(1/2,ρ) law and v−u is independent Exp(ρ). At either root ρ_j of L, the common weight derivative contributes a multiple of L and drops out. The actual correction polynomial there is M=Σ ρ^j [E M_j(u,k) −j L_j/ρ], the last term from s^j, not (xs)^j. The nonzero exact derivative of L gives ρ=ρ_j−δ M(ρ_j,k)/L_ρ(ρ_j,k)+O(δ²) by Taylor, using uniform remainder and nonvanishing derivative. Divide by δ for the offsets above.


## Unique equal-ratio scaled peak of normalized real-phase amplitude
Scope uniform t∈[.815,.81513], δ=1−1/b→0+, k=t/(1+t). On each fixed b near 1, G=e^(−ξ)H is strictly concave and has negative tails at both ends, hence a unique global maximum. Its phase and height satisfy
ξ_max=δ^−1+(3k+1)/[7(2k−1)]+O(δ),
G(ξ_max)=δ^(3/2) [32(1−k)^2(1−2k)^(3/2)/√π] [1−δ(20k−9)/(4(2k−1))+O(δ²)].
This peak is for **G**, not H. Only their root phases agree.

For normalized G at ξ=ρ/δ the exact leading scaled function is L(ρ,k)/[√π(1−2k)^(3/2)ρ^(3/2)], as established above. The normalization is verified by the compiler: μ₀=1 corresponds to arcsine probability dx/[π√(x(1−x))], the other Schwinger parameter is uniform ds, and the polynomial term is (ξs)^j. Under x=1−δu,xs=1−δv, the positive denominator weight gives the prefactor (1−2k)^−3/2, while ∫_{0≤u≤v} u^−1/2 e^(−ρv) du dv=√πρ^−3/2. With 1/π from the normalized arcsine this leaves 1/√π.

Let K=(k−1)^2(2k−1)^3. Exact factorization ρ L′−3L/2=4K(ρ−1)(3ρ²+2ρ+9) shows the limiting peak is exactly ρ=1 with negative scaled second derivative; ρ derivative of the actual scaled integral has the corresponding opposite signs on arbitrarily close positive phase faces by the established uniform differentiated expansion. Exact strict concavity identifies this local maximum with the global one.

For the next term, the common weight perturbation is W_r(ρ) = 3/(4ρ)−3k(1+1/ρ)/[2(1−2k)]: expand x^−3/2 and (1−qx)^−3/2 under the normalized wedge law. If M is the exact first correction polynomial already used for the root offsets (after expanding the actual s^j), set S=M+W_r L. The shift in ρ satisfies ρ_max=1+δc+O(δ²), c=−[S′−3S/2](1)/[L″−3L′+15L/4](1). The peak's relative height correction is S(1)/L(1) since the leading derivative vanishes. The exact pinned replay below verifies both formulas. The earlier uniform remainder proof applies also to the first two ρ derivatives by exponential moments, so no extrema extrapolation is introduced.

## Universal equal-ratio half-height width

Divide the leading scaled profile by its positive peak height to obtain −(ρ−3)(ρ²+2ρ−1)/(4ρ^(3/2)). It increases until 1, decreases thereafter, and vanishes at √2−1 and 3. Hence each half-height crossing is simple, exactly one in each positive side of the peak. With y=√ρ their defining equation is p(y)=y^6−y^4+2y^3−7y²+3=0. Exact integer signs of p at y=.718393092,.718393093,1.486144414,1.486144415 are +,−,−,+, respectively: with d=10^9 and the corresponding integer y numerator n, check n^6−n^4 d²+2n³d³−7n²d⁴+3d⁶. Squaring the brackets gives ρ_l in (516088634633320464,516088636070106649)/10^18 and ρ_r in (2208625219263403396,2208625222235692225)/10^18; subtract outward for width. The right half-width is more than twice the left half-width in the scaled limit: ρ_r−1>2(1−ρ_l). The actual strict concavity and both negative tails give just two finite half-height crossings, and the O(δ) scaled amplitude expansion plus nonzero limiting slopes bounds each scaled half-height phase error by O(δ): no separate unit-width approximation needed.

As a local shape invariant, −G_ξξ(ξ_max)/(δ²G(ξ_max))→7/4 uniformly: the exact scaled second derivative divided by scaled height at ρ=1 is 56K/(−32K)=−7/4. The derivative estimates are inherited from the exact wedge expansion and the previously proved peak location.

## Portable replay

Regenerate `scaled_u.json` with the exact procedure in the [0.76 certificate](FOUR_TERMINAL_DISCRIMINANT_SEVENTY_SIX.md). The script checks the byte-level pin before computing. Run it with Python and SymPy, passing the path to `scaled_u.json`.

```python
import sympy as s,json,sys,hashlib
from pathlib import Path
x,z,k,d,u,r=s.symbols('x z k d u r')
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=='c181f3112f6b8b165727214f51c9a0273bb06851f09cc71fb8117cb155aeb413'
U=[sum(s.Rational(n,den)*x**i*z**j*k**l for ((i,j,l),n,den) in L) for L in json.loads(raw)]
T=[s.Poly(A.subs({x:1-u*d,z:1-d}),d) for A in U]
K=(k-1)**2*(2*k-1)**3
C=(3,-7,-1,1)
for j,A in enumerate(T):
 assert all(A.nth(i)==0 for i in range(j))
 assert s.factor(A.nth(j)-8*K*C[j])==0
 print('M',j,s.factor(A.nth(j+1)))
assert s.factor(U[0].subs(z,1)-24*x**2*(k-1)**2*(2*k-1)**2*(2*k*x-1))==0
assert all(A.subs(z,1).expand()==0 for A in U[1:])
L0=sum(r**j*A.nth(j) for j,A in enumerate(T))
assert s.factor(L0-8*K*(r-3)*(r*r+2*r-1))==0
M=0
for j,A in enumerate(T):
 B=s.Poly(A.nth(j+1),u)
 M+=r**j*(sum(coef*s.rf(s.Rational(1,2),i)/r**i for (i,),coef in B.terms())-j/r*A.nth(j))
for v in (s.sqrt(2)-1,s.Integer(3)):
 O=s.factor(s.radsimp(-M.subs(r,v)/s.diff(L0,r).subs(r,v)),extension=s.sqrt(2))
 print('offset at',v,O,'simplified numerator',s.expand(O*(k-s.Rational(1,2))).simplify())
Wr=s.Rational(3,4)/r-s.Rational(3,2)*k*(1+1/r)/(1-2*k)
V=s.factor((r*s.diff(L0,r)-s.Rational(3,2)*L0))
assert s.factor(V-4*K*(r-1)*(3*r*r+2*r+9))==0
C2=s.factor((s.diff(L0,r,2)-3*s.diff(L0,r)+s.Rational(15,4)*L0).subs(r,1))
S=M+Wr*L0
shift=s.factor(-(s.diff(S,r)-s.Rational(3,2)*S).subs(r,1)/C2)
ampcor=s.factor(S.subs(r,1)/L0.subs(r,1))
print('max C2, shift, amplitude relative correction',C2,shift,ampcor)

expected=[((19-11*s.sqrt(2))*k/14-s.Rational(9,14)+13*s.sqrt(2)/28)/(k-s.Rational(1,2)),(s.Rational(9,7)-31*k/14)/(k-s.Rational(1,2))]
for v,target in zip((s.sqrt(2)-1,s.Integer(3)),expected):
 assert s.simplify(-M.subs(r,v)/s.diff(L0,r).subs(r,v)-target)==0
assert s.factor(shift-(3*k+1)/(7*(2*k-1)))==0
assert s.factor(ampcor+(20*k-9)/(4*(2*k-1)))==0
assert s.factor(C2/L0.subs(r,1)+s.Rational(7,4))==0
D=10**9
def p(n):return n**6-n**4*D**2+2*n**3*D**3-7*n**2*D**4+3*D**6
a,b,c,d=718393092,718393093,1486144414,1486144415
assert p(a)>0>p(b) and p(c)<0<p(d)
assert s.Rational(1692536583,D)<s.Rational(c*c-b*b,D**2)<s.Rational(d*d-a*a,D**2)<s.Rational(1692536588,D)
assert c*c+2*a*a>3*D**2
print('ROOT_ESCAPE_PEAK_FWHM_EXACT_PASS')
```
