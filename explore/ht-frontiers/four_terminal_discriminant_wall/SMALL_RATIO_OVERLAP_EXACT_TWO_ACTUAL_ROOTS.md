# Exactly two actual real roots in the whole overlap  b−1 ≪ 1−t

Let h=b−1→0⁺, δ=1−t>0, and assume h/δ→0 along ordered separated physical pins. The corrected normalized four-terminal source then has **exactly two actual real phase roots**, both simple and positive, with hξ→√2−1 and hξ→3. This upgrades the previous universal cubic overlap from existence of two roots to a global count on the whole real phase axis, even when δ→0 slower than h. No claim at comparable or smaller δ/h is made here, and complex phase is excluded.

Use z=1/b, k=t/(1+t), and corrected weights U_j with q=(1+z)k. It suffices to treat δ→0, as the compact-pin two-root theorem covers all t bounded away from 1. The proof works uniformly on the irregular phase ranges where a bounded-X argument alone cannot exclude roots.

## Exact algebraic order estimates

The simultaneous angular and radial factors are U_j=x^j(1−z)^j W_j, with W_j polynomial. Let V_j=U_j/(1−z)^j. The symbolic replay proves:
1. V_j vanishes to total order at least 3 at (x,z,k)=(1,1,1/2).
2. The parameter vanishing order of W_j at (z,k)=(1,1/2), uniformly as a polynomial in x, is at least d_j=(2,1,0,1).
3. The exact z=1 boundary weight is `U_0^0=−24x²(1−k)²(1−2k)²(1−2kx)`, and U_j^0=0 for j>0.
4. The x=1,z=1 weights V_j are `8 c_j(1−k)²(1−2k)³`, c=(-3,7,1,−1). In the negative-tail notation A_j=x^(−j)U_j(1−x)^(-1/2)(1−qx)^(-3/2), the exact leading moment cancellation is `∑(-1)^j Γ(j+1/2)A_j(0)=0`.

Write y=1−x and assume h≤δ/2. For x≥1/2, the boundary weight relative to its unshifted positive angular/tilt kernel is comparable in magnitude to δ²(δ+y), with fixed constants. Comparing polynomial monomials by their two stated orders gives, uniformly there,
`|U_0−U_0^0|≤C(h/δ)δ²(δ+y)`,
`|U_1|≤C hδ(δ+y)²,quad |U_2|≤C h²(δ+y)³,quad |U_3|≤C h³δ(δ+y)²`.
For example, an U_0 difference term has at least one h factor, parameter total order at least two, and full corner order at least three; hence its magnitude is ≤C(h/δ)δ²(δ+y). For x≤1/2 the corresponding bounded-polynomial estimates apply also after dividing by x^j and differentiating in x: relative to z=1, the zeroth weight and its x derivative change by O(hδ), and the other divided weights are O(hδ), using h≤δ. The change from q_0=2k to q reduces the tilt, with relative error O(h/δ) globally and O(h) on x≤1/2.

## Negative real phases, uniformly up to infinity

For s=−ξ≥1 use the elementary exact incomplete-exponential representation
`S(s)=sF_s(−s)=(1/π)∑(-1)^j j!∫₀¹ x^(−3/2) A_j(x)[1−e^(−sx)E_j(sx)]dx`,
where E_j is the j-th finite exponential sum. Subtract A_j(0) before bounding changes. The reference integral of the bracket is `2√s Γ(j+1/2)/j! − O(1)`: substituting u=sx and integrating by parts gives its infinite integral exactly, and the truncated upper remainder after multiplication by √s is at most 2. The √s terms cancel by the exact moment identity. The reference coefficients are O(hδ), as all vanish at z=1 and the divided-weight derivative bounds apply. On x≤1/2 the remaining changes after subtraction vanish linearly in x, giving a uniform O(hδ) bound. On x≥1/2 the bounds above show O(h/δ) relative to the boundary magnitude `δ² y^(−1/2)(δ+y)^(−1/2)`, with an O(hδ) cost from the already subtracted constants. The incompletely integrated brackets lie in [0,1]. Thus the absolute change in S from its z=1 value is ≤C(h/δ)δ²(1+|log δ|), independent of s≥1.

At z=1 only U_0^0 survives. On x≥1/2 the zeroth bracket 1−e^(−sx) is bounded below uniformly for s≥1, so S^0 is strictly negative with magnitude at least cδ²(1+|log δ|). Hence S stays strictly negative throughout s≥1. For 0≤s≤1 the same direct weight estimates in the original angular integral give the same relative error against the negative boundary value, since the angular exponential is bounded above and below. This proves negativity for the whole nonpositive phase axis.

## Bounded ξδ on the positive axis

For 0≤ξδ≤R with fixed R, compare the right half x≥1/2 to the same strictly negative U_0^0 boundary source. After positive weighting by e^(−ξ), its absolute density is comparable to
`δ² y^(−1/2)(δ+y)^(−1/2) e^(−ξ y)/(1+ξ)`.
Indeed the uniform angular integral for x≥1/2 supplies e^(−ξ y)/(1+ξ), up to fixed constants, and the higher angular weights v^j are no larger. The moment ratios of (ξ y)^j under this positive reference density are bounded independently of δ,ξ: the decreasing y-weight tilts the truncated exponential toward smaller y, so its increasing moments are no larger than the full exponential moments j! (at ξ=0 the claim is immediate). Therefore the ratios of the three nonzero-weight corrections after multiplying by ξ^j are bounded in integral by C_R(h/δ)^j: the pointwise polynomial ratios are bounded by C(h/δ)^j[ξ(δ+y)]^j, also for j=3 since the extra factor δ²/(δ+y)²≤1. The U_0 and tilt changes are O(h/δ) relative errors on this half.

On x≤1/2 the tilt is bounded, and the angular exponential after e^(−ξ) is at most e^(−ξ/2). Compare with the negative reference mass on x between 3/4 and 7/8, at least cδ²e^(−ξ/4)/(1+ξ). The parameter-order bounds give ratios at most C(h/δ)(1+ξ)^4e^(−ξ/4) after summing the four terms. This is uniformly small. Thus no real zero occurs for 0≤ξδ≤R.

## Large ξδ and complete sign exclusion

For ξδ≥R, rescale u=ξ(1−x), w=ξ(1−v) in the right endpoint angular integral. The same polynomial order three gives
`V_j(x,z,k)=V_j(1,1,k)+O[(h+y)(δ+h+y)^2]`
uniformly near the right endpoint, by bounded polynomial coefficients and one radial or x derivative. The tilt divided by δ/(1+t) is bounded below by 1 and differs from 1 by O(h/δ+u/(ξδ)). The combined exponential is e^(−u−w+uw/ξ) with error bounded by O(uw/ξ) times an integrable e^(−c(u+w)) on the scaled range. Thus the normalized endpoint integral obeys the uniform estimate, with X=hξ,
`| [(1+t)^(7/2)√π ξ^(3/2)/(8δ^(3/2))]G_s(ξ) − (3−X)(X²+2X−1)| ≤ C(1+X³)[h/δ+(ξδ)^(-1)]`.
Indeed on x≥1/2 the coefficient error relative to δ³ integrates to O(h/δ+(ξδ)^(-1)) using y=u/ξ and polynomial domination. The x<1/2 and omitted scaled tails are exponentially small: δ^(-1)≤ξ/R in this chart, so all inverse normalization factors are only polynomial in ξ and are absorbed. This argument is uniform for arbitrary X≥0 with ξδ≥R, not only compact X.

Choose R large and h/δ small. Away from two fixed arbitrarily small windows around X=√2−1 and X=3, the absolute cubic has positive lower bound proportional to 1+X³, so the exact profile has the same sign and no zero. In the two windows the established uniform C¹ overlap convergence gives exactly one simple actual root each. The earlier uniform sign comparisons account for the entire remainder of the real axis, proving the exact two-root statement.

Exact replay: `small_ratio_overlap_exact_two_actual_roots_algebra_replay`. Antecedents: elementary left incomplete-exponential transform from normalized pin-boundary properness, compact-pin small-ratio count, and the C¹ universal positive cubic overlap.

**Uniform sector formulation.** The estimates also imply existence of constants Λ<∞ and h₀>0 such that the exact two-root count holds whenever 0<h<h₀ and δ≥Λh. On compact X windows the same overlap calculation with one X derivative has error O(h/δ+h) after the stated overall normalization: rescale x=1−hu and v=1−hw, use the exact monomial decomposition and the lower bound on the tilt denominator, and dominate the resulting polynomial errors by a common exponential. Thus the two simple crossings persist uniformly for sufficiently small h/δ. All other phase regions use the proved uniform sign errors. The exact limiting locations √2−1 and 3 are asserted when h/δ→0; at fixed large δ/h the crossings are merely in their respective small uniform neighborhoods, or approach the corresponding fixed-λ Bessel roots.
