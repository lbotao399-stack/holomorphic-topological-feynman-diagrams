# Two actual universal positive roots when 1−t≫b−1

Let h=b−1→0⁺ and δ=1−t>0, with h/δ→0. This includes every fixed separated pin t∈(0,1), and also actual pins approaching collision more slowly than h. For the same corrected regularly normalized four-terminal gauge G_s=e^(−ξ)F_s and X>0, the positive-phase limit is
`(1+t)^(7/2) (hδ)^(−3/2) G_s(X/h;1+h,t) → 8[(3−X)(X²+2X−1)]/(√π X^(3/2))`
locally uniformly together with one X derivative. In particular there are two **distinct genuine simple positive real phase roots** for all sufficiently small h along any such path, with
`h ξ_− → √2−1`, `h ξ_+ → 3`.
The limit proves existence and localization, not a global upper bound on additional actual phase roots. The t=0 analytically extended coefficient obeys the same limiting formula, but is not a separated pin.

## Exact two small-parameter orders

Use z=1/b, k=t/(1+t), q=(1+z)k and the corrected polynomial weights U_j in the usual arcsine/uniform expression (common inverse-three-halves tilt). Write x=1−hu, z=1−hZ and χ=1/2−k=δ/[2(1+t)]. The standalone exact replay proves:
- when k is symbolic, the h expansion starts at order j and its first term is `8 c_j Z^j(1−k)^2(1−2k)^3 h^j`, where `(c_0,c_1,c_2,c_3)=(−3,7,1,−1)`;
- when χ is also counted as order h, the joint expansion starts at total order j+3.

Thus every term h^r χ^s after the radial coordinate substitution has r≥j and r+s≥j+3. Dividing its coefficient by h^jδ³ leaves a bounded multiple of `(h/δ)^(r−j) δ^(r+s−j−3)`, times a fixed polynomial in u and bounded Z. Terms r>j tend to zero on bounded u, while the r=j coefficient above is exactly `8c_j Z^j h^jδ³/(1+t)^5`, using `1−k=1/(1+t)`, `1−2k=δ/(1+t)`. On the actual path Z=1/(1+h)→1. This order argument permits δ→0 or t bounded away from collision, without exchanging the fixed-λ convergence with a λ→∞ limit.

## Uniform matched integral

In the phase expression set x=1−hu and angular v=1−hw. The product of Jacobians and the endpoint arcsine factor gives h^(3/2)u^(−1/2). The tilt obeys
`(1−qx)/(δ/(1+t)) → 1`
on fixed u along h/δ→0, uniformly for all t∈[0,1). It is also bounded below by 1 everywhere, since 1−q≥δ/(1+t). The phase exponent becomes −X(u+w−huw), bounded above by −X(u+w)/2. The radial order bounds give a uniform polynomial in u after extracting the displayed common factors. On x≥1/2, dominated convergence now gives the u gamma integral √π/√X and w integral 1/X. The x<1/2 contribution is uniformly exponentially small even with the integrable x^−1/2 factor and polynomial h^(−1) losses; δ≥h eventually. One X derivative introduces at most another polynomial factor in u,w and is also controlled. Multiplying all factors yields exactly the displayed normalized cubic.

The cubic has opposite signs on each side of both positive roots and simple derivatives there. Uniform C¹ convergence transfers each root to a simple physical one near the corresponding X. The cubic factors as (3−X)(X²+2X−1), giving the two exact universal constants.

## Matching to the finite-λ Bessel layer

This direct overlap theorem matches the finite-λ layer as λ→∞ without using it as a proof. Indeed for the layer set p=λ/(1+λ)→1 and y=Y/(1+λ)=X/2. Its tilted-Gamma mean r(Y)=Y(K_1/K_0−1)→1, by dominated convergence in the positive mean density. Therefore T_hat+S_hat r tends to −3/2+7y+2y²−4y³, whose two positive roots are exactly X=√2−1 and X=3 after the factor of two. Both have strict crossings. This is a matched positive-phase statement only, not a claim about total real root counts in the joint small-ratio family.

Exact standalone replay: `small_ratio_positive_overlap_universal_cubic_replay`. Antecedent for the consistency comparison only: the finite-λ positive-phase Bessel layer.
