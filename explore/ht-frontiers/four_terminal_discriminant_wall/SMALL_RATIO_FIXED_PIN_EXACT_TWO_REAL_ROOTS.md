# Exactly two actual real roots for b↓1 uniformly away from the collision pin

Fix any compact interval of physical t inside (0,1), or more generally 0≤t≤t_max<1 with t=0 interpreted as an analytic boundary only. For the corrected four-terminal source, there is h₀>0 such that every 0<h=b−1<h₀ has **exactly two real phase roots on the whole ξ axis**. Both are positive and simple, and uniformly satisfy
`h ξ_- → √2−1,qquad h ξ_+ → 3.`
No simultaneous t→1 statement or complex zero statement is asserted here. In particular this upgrades the previous overlap's existence to a total actual root count for all fixed separated pins and ratios sufficiently close to 1.

## Exact source factors and the nonpositive-phase axis

The corrected normalized polynomial weights have the global radial factors
`U_j(x,z,k)=(1−z)^j V_j(x,z,k)`, with V_j polynomial, not merely this order at x=1. The exact symbolic replay checks these divisibilities, the endpoints `V_j(1,1,k)=8c_j(1−k)^2(1−2k)^3` with c=(-3,7,1,-1), and the remaining unscaled boundary weight
`U_0(x,1,k)=−24x²(1−k)^2(1−2k)^2(1−2kx)`.
Thus the analytic z=1 boundary profile is strictly negative for every fixed finite real ξ and k<1/2: the angular kernel and tilt are positive and all j≥1 terms vanish. It is uniformly negative on any compact finite phase interval and t in the prescribed compact range. This proves corresponding negativity at sufficiently nearby physical b.

For the remaining far negative phases, set s=−ξ, S=sF_s(−s). The exact incomplete-exponential derivative formula and its first cancellation, already established for the regular physical normalization, are uniform here **including z=1** because the corrected normalized polynomials extend and q≤q_max<1. Thus S(s)=C+O(s^(−1/2)) uniformly on this chart. At z=1 the finite constant is the ordinary integral of x^(−3/2)(1−x)^(-1/2)(1−2kx)^(-3/2)U_0(x,1,k)/π, strictly negative; no finite-part subtraction remains because U_0=O(x²). The uniform tail expansion implies continuity of C including z=1 and hence a strictly negative uniform bound at all nearby physically separated ratios. Consequently the entire far-left ray is strictly negative as well. This argument uses no decreasing-density shape near b=1.

## Uniform positive-phase sign outside the two root windows

Put G_s=e^(−ξ)F_s. For ξ≥1, standard real endpoint estimates on the same arcsine/angular expression, applied **after factoring (1−z)^j**, give
`ξ^(3/2) G_s(ξ) = [1/(√π(1−q)^(3/2))] ∑_{j=0}^3 [(1−z) ξ]^j V_j(1,z,k) + O((1+[(1−z)ξ]^3)/ξ)`.
The constant in the error is uniform on the compact pin chart including z=1. For clarity, substitute y=xv in each j-th angular integral. After its positive weights are collected, the integral at the right endpoint has inner term 2V_j(1,z,k)(1−q)^(−3/2)√(1−y)+O((1−y)^(3/2)), uniformly, and Γ(3/2) supplies the leading outer factor. The left y-endpoint of the pushforward remains integrable (at worst y^(−1/2)), so its contribution is exponentially small. These statements do not rely on X=hξ being bounded.

Since z=1/(1+h), q=2k+O(h), the explicit endpoint weights give, with X=hξ≥0,
`ξ^(3/2) G_s(ξ) = B(t)(3−X)(X²+2X−1)+O((1+X³)(h+1/ξ))`,
where `B(t)=8(1−k)^2(1−2k)^(3/2)/√π` is uniformly positive on the t chart. Off arbitrarily small fixed disjoint windows around X=√2−1 and X=3, the absolute cubic is uniformly bounded below by a positive constant times 1+X³ (also at X=0 and X=∞). Choose ξ≥R large and then h small, uniformly, to enforce the cubic sign outside those windows. For the remaining finite ξ≤R use compact negativity at z=1 already proved. Within the two windows use the independent uniform C¹ radial overlap limit: each simple cubic crossing persists with a unique simple actual root. This excludes all extra real roots and gives the stated uniform limit.

Exact standalone replay: `small_ratio_fixed_pin_exact_two_real_roots_replay`. Antecedents: normalized incomplete-exponential left tail formula in `real_properness_through_both_pin_boundaries_proof`, and uniform local positive-root persistence in `small_ratio_positive_overlap_universal_cubic_proof`.
