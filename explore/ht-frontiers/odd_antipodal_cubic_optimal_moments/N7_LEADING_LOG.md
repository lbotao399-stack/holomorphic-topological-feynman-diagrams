# Exterior combined cubic range and a sharp distinct physical half-shape witness

Keep the actual odd antipodal d=1 finite cubic and the Gaussian-positive/Radau-negative moment-relaxed candidate B_*,T_*,S_* of [COMBINED DUAL](COMBINED_DUAL.md). Write S₀=max(A,2m) for the common lower bound of S_u on balance. This note replaces the earlier convenient fixed [−2,24] hypothesis with the exact support-dependent derivative conditions for that same-node proof, and gives a distinct physical half-integer witness where the relaxed minimum is attained at B_*>24. It does not claim the node rule remains optimal when these derivative conditions fail.

## Positive support and both sides of its derivative condition

Use positive ordinary support [L_+,H_+] (with nonnegative endpoints), retaining its first three moments and weight, and negative ordinary support [L_−,H_−] with floor and first two moments as before (H_− may be infinite). The proof still begins B≥B_* by the separate positive Gaussian/negative Radau kernel lower bounds. For the combined cubic difference use
BS+T−B_*S_*−T_* ≥ S₀(B−B_*)+(T−T_*)+B_*(S−S_*).
Thus it suffices that the combined positive kernel have nonnegative fourth derivative on its support and the combined negative kernel nonnegative third derivative on its support. The former numerator, divided by a positive factor 3/u(t)^7, is
10 S₀ t+8−2t²+B_*(4t²−1).
Define β_+(t)=(2t²−10S₀ t−8)/(4t²−1), t≠1/2. Its derivative has numerator 40 S₀ t²+60t+10S₀>0 over the squared denominator. Therefore the exact positive derivative conditions are:
* if H_+>1/2, require B_*≥β_+(H_+);
* if L_+<1/2, require B_*≤β_+(L_+).
At t=1/2 the numerator is strictly positive independently of B_*. Each inequality is omitted when its corresponding part of the support is empty. This includes bands straddling 1/2 and both signs of B_*, rather than imposing a single floor first. It is an exact condition for this derivative proof, not a necessary condition for an unconstrained extremum.

## Negative support: strictly convex scalar test

For w>0, the negative third-derivative requirement is exactly B_*≤β_−(w), where after simplifying with r=w/√(1+w²),
β_−(w)=2S₀/w + 6(1+w²)^(5/2)/w + 8+10w²+4w⁴.
At w=0 the third derivative is positive without restriction. The function β_− is strictly convex on w>0: for g(w)=(1+w²)^(5/2)/w,
g″(w)=√(1+w²)(12w⁴−w²+2)/w³>0,
and the remaining terms are convex. It diverges at both zero and infinity, so it has exactly one unconstrained minimizer w₀. Equivalently w₀ is the unique critical root of
−2S₀+6(1+w²)^(3/2)(4w²−1)+20w³+16w⁵=0.
Over the chosen support interval evaluate β_− at w₀ clamped to its endpoints (if the support is degenerate at zero no condition is needed). This is the exact negative derivative test. Without root isolation a simple support-independent sufficient bound is
B_*≤8+2√[15(2S₀+6)],
because (1+w²)^(5/2)≥1+(5/2)w² and AM–GM lower-bounds (2S₀+6)/w+15w. In physical examples this can be far above 24.

With these derivative conditions, the same Gaussian and Radau Hermite envelopes exactly minimize B S+T in the fixed moments and support relaxation, preserving both sign-group masses and the first-moment balance. With strict derivative inequalities, only their respective nodes can support an extremizer, except the trivial constant law. The actual half-shape geometry inherits the bound whether or not it can realize the quadrature weights.

## Fully distinct finite physical witness realizing the minimizing weights

Take N7,d=1 with exposed +i direct and −i subdivided. The four actual inactive slopes are +4,+8 (both subdivided, shape 1/2 each), and −2 (direct, shape 3/2), −6 (subdivided, shape 1/2). All pins at z(t)=(1+it)/√(1+t²) are distinct and have positive real part, giving the usual boundary-origin setup. Balance gives m=6, A=3, S₀=12. The ordinary positive law has mean 6, second moment 40 and third 288, so its quadratic is (t−4)(t−8) with weights 1/2 each. The negative ordinary law has mean 3, second moment 12 and floor 2, hence its Radau second node is 6 with weight 1/4. These are exactly the physical shapes after multiplying by group masses p=1,n=2. Both variances are nonzero. The relaxed minimizer is therefore the actual distinct physical configuration, not an auxiliary coincidence or weight approximation.

The exact candidate middle factor is
B_*=69−4√17−8√65+6√5+6√37,
which lies in (37,39) by elementary rational square-root brackets (diagnostic approximately 37.922499). Thus it lies outside the former fixed upper range 24. The positive support [4,8] requires only B_*≥β_+(8)=−56/17. The new crude negative bound already gives B_*<8+30√2 because S₀=12, and holds strictly. Therefore the same-node proof is exact at this physical witness. With
S_*=√17/2+√65/2+3√5/2+√37/2,
T_*=16√17+64√65+12√5+36√37−504,
the finite raw cubic is exactly B_* S_*+T_*>0 (independently replayed in the exact interval (797,798); see [checker](check_n7.py)). Both signs are strict by the same rational brackets. This N7,d=1 has k=3 and β=2. Exact K₁=0 eliminates the first odd jet, and K₃>0 places the next odd jet precisely at b=β+3/2=7/2=k+1/2. The [exact leading-log criterion](../ODD_ANTIPODAL_LEADING_LOG_MOMENT_CRITERION.md) therefore gives a nonzero leading logarithm (the √σ-normalized coefficient is −(15/8)B_rad κ₃ with B_rad>0 the radial density constant). The odd physical direct chord and ℓ are nonzero and preserve this log. Thus the same fully distinct witness both attains the combined relaxed optimum and gives an especially simple actual N7 leading-log geometry. This does not imply universal physical attainability or a general higher-loop log theorem.


## Exact leading-log prefactor and local cancellation check for the sharp N7 witness

The inactive shapes are (1/2,1/2,3/2,1/2) at slopes (4,8,−2,−6), so A=3. The negative active share weights are still fixed by the exposed +i direct and −i subdivided assignments, and the two angular signed endpoints are exactly as in the tree source coefficient. Balance is immediate from 4/2+8/2−3·2/2−6/2=0, so κ₁=0. For the radial angular fraction v=Re(Z)²/T with T=1−q, the beta law is Beta(3/2,1/2), hence E[v^(3/2)]=32/(15π). The exact normalized K₃=(B_*S_*+T_*)/(3·4·5), so κ₃=32(B_*S_*+T_*)/(900π)>0. The explicit radial density leading factor at the antipodal endpoint is
B_rad=2^−2 Beta(3/2,1/2) [Γ(1/2)^3 Γ(3/2)/Γ(3)] ∏(Re z_i)^−α_i
=π³(17·65·37·125)^(1/4)/32.
Thus the local density is B_rad[T+κ₂T²+κ₃T^(5/2)+O(T³)], with no T^(3/2) term.

For a direct check against residual power divergences, put ε=1+σ, D=ε+(1−ε)T. Each undifferentiated pth Wick term (p=0,…,3), excluding its fixed common branch phase, has analytic numerator times D^−7/2 after this change of variables. For the monomial T^r, r=1,2, its lower-end fractional term at ε^(−5/2+ν), ν≥r, has coefficient c_(3−p) times a polynomial in p of degree ≤ν−r. This follows directly from (D−ε)^r(1−ε)^(p−1−r) times the signed two numerator factors [(1−p/3)(1−D)^(p−1/2)+(p/3)(1−D)^(p−3/2)]: the unit-shift difference drops degree by one and pays for p, and the primitive only divides by a half-integer independent of p. The only divergent ν are 1 and 2. Exterior ε^p ∂_ε^p multiplies a lower coefficient by (−1)^p(5/2−ν)_p and c_(3−p)=c_3(−1)^p(−3)_p/[(1/2)_p p!]. At ν=1 only a constant polynomial occurs and its sum is (−1)_3/(1/2)_3=0 by Chu–Vandermonde. At ν=2 coefficients are affine; the weight simplifies to (−3)_p/p!, whose sums against 1 and p both vanish by (1−t)^3 and its first derivative at t=1. Thus the analytic density terms do not leave a preceding divergence, and the absent T^(3/2) term leaves no pole.

The T^(5/2) term is exactly resonant with D^−7/2. At σq→−1 the two Wick numerator pieces have combined coefficient c_(3−p) after the common square-root phase is removed. The scaled local integral ∫_0^δ T^(5/2) D^−7/2 dT has log term −log ε (rescale T=ε t/(1−ε); the large-t integrand has coefficient one on 1/t). Terms p≥1 are bounded after ε^p∂_ε^p because this operator turns the leading log into a constant, while p=0 retains the coefficient −c_3 B_rad κ₃, c_3=15/8. Higher density terms O(T³) and higher analytic numerator corrections remain bounded at this order under the same scaling and derivative bounds. The auxiliary √σ and physical ℓ are both analytic nonzero at σ=−1. Consequently the exact √σ-normalized signed cut contains
−[π²(17·65·37·125)^(1/4)(B_*S_*+T_*)/480] log(1+σ)+O(1),
with B_*S_*+T_*>0 given explicitly above. The physical cut has the same leading log up to its fixed nonzero orientation, chord, height and local sheet factors. This is an actual leading log, not a logarithm beneath a residual pole.
