# Original signed source H: exact real-zero classification near pin collision

Fix the actual separated middle matched source and normalize lengths to a=1, b=b_original/a>1, t=b_original/c_original∈(0,1), with canonical ξ=(a+b_original)β/2. Let ε=1−t. In a neighborhood of collision t=1, the **original signed source profile H** has the following real-zero count (multiplication by any positive scalar independent of ξ is harmless):
- For fixed b<b_C, exactly one simple real zero persists to a finite real zero of the renormalized collision limit.
- For fixed b>b_C, there are no real zeros sufficiently close to collision.
- At b=b_C itself, there is exactly one simple real zero for sufficiently small ε>0. It escapes to negative infinite phase, with ε^(2/3)|ξ_zero|→(K2/κ)^(2/3)>0 defined below. The collision limit has no finite zero.
The two noncritical results are uniform on compact b sets within their respective strict inequalities. This is not a statement far from collision, about the directly coincident-pin h germ, or about inflections of H.

## Genuine ordinary signed measure at ε=0

Let U_j=ε V_j in the finite rectangular phase formula, and use the exact positive normalization
mathcalH(b,t,ξ)=E_arc ∫₀¹ e^(ξ x v) Σ_j U_j(x)√L (2ξv/(1+b))^j dv.
Here E_arc is the normalized arcsine expectation of x, and v is the source parameter. This strips an s-independent positive scalar from the earlier renormalized source, preserving real zeros. The generalized rectangle shows U_j are analytic through ε=0 and that at ε=0 all j≤2 have a factor (x−1), with U_j/x^j=O(x²) at x=0, while U_3=0. The source pushforward and j≤2 integrations by parts therefore produce an **ordinary integrable** density, with no boundary delta terms, by the same endpoint estimates as the earlier b=2 collision. Its derivative has the sign of Z divided by the negative denominator. At t=1 the last t-Bernstein sheet is S3=−2x(b−1)(b+1)(x−1)²((b+1)x−2b)³>0 for 0<x<1, so the density strictly decreases for every b>1. Near x=1 it is negatively divergent as (1−x)^(-1/2) by the nonzero j=2 coefficient below. Its initial value mathcalC=lim_(s→∞)s mathcalH(b,1,−s) has the sign of m((b+1)/(2b))−b/(b+1); this follows from the exact collision moment coefficients −b(b+1)/24 and (b+1)²/24 in the stripped finite-part formula, now with the positive 1/π factor from normalized arcsine measure. This comparison is positive exactly for b<b_C by strict monotonicity in b.

Consequently if b≥b_C the collision-limit transform is strictly negative for every real ξ. If b<b_C its density has one sign change at u*, positive then negative. The transform multiplied by e^(−u* ξ) has strictly negative derivative, since the resulting integrand has factor (u−u*)ρ(u)<0. With opposite tail signs (from the two exposed endpoint signs of the density), this proves exactly one collision-limit real zero and its simplicity. The analytic finite rectangle gives convergence of mathcalH and its ξ derivatives on every compact real ξ set.

## Uniform physical tails for ε>0

For positive phase s=ξ, the exact limiting endpoint slope is U_2=−(b−1)(b+1)³(1−x)/48+O((1−x)²) at ε=0. At all t the top U_3 is −ε x⁵(b−1)²(b+1)³/96. Because L(1)=1 and the phase derivative factor is 2/(1+b), the x=v=1 double Laplace corner gives
e^(-s) mathcalH(b,t,s)
= −(b−1)² ε s^(3/2)/(12√π) − (b²−1)s^(-1/2)/(24√π)
+ O(ε²s^(3/2)+ε s^(1/2)+s^(-3/2)).
All estimates are uniform on compact b intervals in (1,∞) and small ε≥0. This is obtained by endpoint Taylor expansion in the two independent variables, with u=s(1−x), w=s(1−v); other corners are exponentially suppressed. Relative to the two negative leading magnitudes the error is O(ε+1/s), so this entire positive tail is strictly negative even across the crossover.

For negative phase s=−ξ>0 define mathcalC(b,t)=lim s mathcalH, the same actual finite-part constant with its overall positive normalization. The signed rational weights (-2/(1+b))^j U_j/x^j take x=0 values (−b²ε/3,2b²ε/3,0,0) and first x derivatives zero, so the nominal s^-1/2 term in the incomplete-gamma/Watson expansion cancels exactly. In y=s^-1/2 this gives
s mathcalH(b,t,−s)=mathcalC(b,t)−ε K1(b,t)y−K2(b)y³+O(ε y³+y⁵).
Here K1=b²/[3√π√L(0)] = (2b²/3)√L(0)·[(b−t)/(2b(1+t))]/√π>0 comes from the next normalized x coefficient. At collision the x² coefficients of the three signed rational weights are (−(b²−1)/2,(b²−1)/2,−(b²−1)/12), whose gamma-weighted sum with weights (1/2,5/4,35/8) is (b²−1)/96. Thus
K2(b)=√[2b/(b−1)] (b²−1)/(96√π)>0.
The expansion holds with y derivative error O(ε y²+y⁴), by the same fixed endpoint split and one derivative of the Laplace integral used in the earlier b=2 escape proof. Explicitly after expanding the x-dependent prefactor near zero, each s derivative either inserts x under the integral or hits a power of s in the incomplete-gamma term; the corresponding error gains one inverse power. Analyticity of the renormalized exact weights on the fixed x interval gives uniform estimates. The constant term mathcalC is unaffected by that endpoint expansion, and its known sign is used separately.

If b is bounded away from b_C on a compact set, mathcalC has uniform nonzero sign near collision, so the negative tail has its sign. The positive tail has the uniform negative sign just certified. The finite real zeros on the compact region are thus exactly those persisted from the limit: a simple unique zero when b<b_C, none when b>b_C, by uniform compact convergence and derivative convergence.

At b=b_C, the earlier simple constant-channel onset at t=1 gives mathcalC=κ ε+O(ε²), κ=−∂_t mathcalC(b_C,1)>0. The limit is negative on every finite compact phase interval, and so is the positive tail. In the negative tail normalized Gneg(y)=s mathcalH has derivative −ε K1−3K2 y²+O(ε y²+y⁴), strictly negative for y>0 sufficiently small (uniformly in ε). At y=0 it has positive value mathcalC, while at a fixed small y>0 the collision-limit value is negative and stays so. There is exactly one simple real zero in that remote tail and none elsewhere. At the root y→0; the equation gives K2 y³ comparable to κ ε since ε y=o(ε) and the remainder y⁵=o(y³). Therefore y/ε^(1/3)→(κ/K2)^(1/3), or ε^(2/3)|ξ_zero|→(K2/κ)^(2/3). The result concerns this specific finite-pin approach to collision.
