# Very-far negative physical roots at the corrected density-tail threshold
Let ε=η−1/6→0+, δ_c(ε) be the exact physical D(0)=0 threshold already proved, and suppose
log(δ/δ_c)/(δ_c/ε)^(3/2) → Θ∈ℝ.
This tuning window is far narrower than the shift between δ_c and nominal L_c r_ε. With a=η+1/2, scale S=−ξ=(ε/δ)σ. Uniformly for σ in any compact subset of (0,∞), including one σ derivative, the physical density-gauge amplitude satisfies
S e^−S G_phys(−S)/(√a δ²/√ε) → F_Θ(σ)
= Θ/2 −[2Γ(3/2)/9]σ^−1/2 +[Γ(5/2)/3]σ^−3/2.
The density-gauge amplitude differs from the pinned gauge only by a strictly positive parameter-dependent factor, so all physical phase zeros coincide.

Results on this scale: for Θ<0 there is exactly one positive σ zero of F_Θ, simple, and one simple physical zero in its local window. At exact δ=δ_c (or Θ=0), the finite scaled zero is simple at σ=9/4 (ξ∼−(9/4)ε/δ). For 0<Θ<16Γ(3/2)/(81√3), the limiting profile and the physical compact windows have two separated simple zeros even above the density-tail threshold. Above that second value the profile is strictly positive and no root persists in fixed compact positive σ windows. At the limiting double value or other scales, no physical root-count claim. Just below means below within the stipulated scale, not any arbitrary δ deficit.

## Uniform left density jets
Use the pinned expression D′=Z/(den√p), p=x(1−x)L, L=L0(1−qx). The explicit derivative prefactor is R(x)=Z/[den√((1−x)L)] and
D(x)=D0+d√x+e₁ x^(3/2)+O(√δ x^(5/2)), 0≤x≤1/2,
d=2Z(0)/(den(0)√L0),
e₁=(2/3)[Z′(0)+(7+5q) Z(0)/2]/[den(0)√L0].
The exact logarithmic derivative of den√((1−x)L) at zero is −(7+5q)/2. The pinned algebra replay verifies Z at (b,t)=(1,1) is the zero polynomial and that Z(0)=32b⁴(b−1)(1−t)(1+t)², Z′(0)=(32−192η)δ+O(δ²)=−192 εδ+O(δ²). Since Z is polynomial, its x derivatives on [0,1/2] are O(δ). The denominator den is order δ there and √L order δ^−1/2 with smooth regular factors, so R″=O(√δ) uniformly, justifying the remainder above. As den(0)∼−384δ and L0∼1/(aδ), the coefficients satisfy
d/(√a δ^(3/2))→−2/9,
e₁/(√a ε√δ)→1/3.
The second sign is positive, unlike d; one cannot infer the intermediate far negative profile from D0 and the sqrt term alone.

## Tail amplitude, normalization and window
From D0=−(b+1) δ² M/[96(b−t)(b−1)√L0], M=Q/δ², the earlier uniform threshold derivative ∂_{logδ}M∼−48 a ε gives
D0/(√a δ²/√ε)→Θ/2
by integrating from the exact zero δ_c and using δ/δ_c→1.

Apply the exact same left Laplace cutoff as the earlier escape proof, e.g. cutoff x∈[0,1/2]. For Y(S)=G_phys(−S), J(S)=∫₀^(1/2) D(x)e^[S(1−x)] dx, (Y−J)″ is exactly the x≥1/2 tail of (1−x)^2 D(x). It is bounded by polynomial(δ^−1)e^(S/2). On x≥1/2, pinned A,B rational functions have only bounded-order parameter poles and the explicit integrable x→1 factor in (1−x)^2D is O((1−x)^−1/2): L≥1, A bounded by a δ-polynomial, and B=O(polynomial(δ^−1)(1−x)^−2) from the vv-jet derivative formula. Affine integration coefficients are likewise polynomially bounded. To confirm matching gauge, compare fixed-parameter ξ→+∞: the pinned U coefficient gives G_pin∼U3(1,z,k) ξ^(3/2)/[√π(1−q)^(3/2)], while the physical density argument gives G_phys∼−√π(1−t)(b−1)^2 ξ^(3/2)/12. The exact U3 endpoint identity (checked below) yields G_pin/G_phys=96(1−δ)^2 δ√(1−q)/[π(1+t)^3]>0. It is polynomial in the asymptotic sense (order δ^(3/2)); thus the pinned integral and its phase derivative at zero give polynomial bounds on the physical affine coefficients. The whole cutoff error after multiplying by S e^−S is negligible exponentially at S∼ε/δ, also after one log-S derivative.

In the kept integral, Watson expansion of the three displayed density jets yields S e^−S Y(S)=D0+dΓ(3/2)S^−1/2+e₁Γ(5/2)S^−3/2+O(√δ S^−5/2) plus exponentially small error. Multiplication by a log-S derivative preserves the remainder order by exponential moments. On the claimed scale relative error from this remainder is O(δ/ε²)→0. This gives the C¹ limit. With v=σ^−1/2, F becomes Θ/2−α v+β v³ where α=2Γ(3/2)/9 and β=Γ(5/2)/3=Γ(3/2)/2. For Θ≤0 there is exactly one strictly positive simple v root (at Θ=0, v=2/3); for Θ>0 the unique minimum at v=2/(3√3) is negative precisely when Θ<16Γ(3/2)/(81√3). Simple zeros transfer by uniform C¹ convergence and compact sign exclusions hold away from the limiting zeros. This is a controlled local scale theorem only.

## Exact pinned coefficient replay (no checker dispatch)
Uses the isolated symbolic density generator and the pinned angular input. Independent exact replay passed.
Run [the exact replay](check_watson.py) as described in [the audit index](README.md).
