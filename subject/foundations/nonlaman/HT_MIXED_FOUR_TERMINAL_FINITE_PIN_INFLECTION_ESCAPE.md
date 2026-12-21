# Unique simple source inflection and its offset from the escaping physical zero

Use G(ξ)=e^(−ξ) Hhat(τ,ξ) for the actual separated finite-pin profile with a=1,b=2, Hhat=(1−2τ)^(3/2)H, and the previous exact τc. For every τ∈(0,τc), G has exactly one real inflection and its G'' zero is simple. At/above τc it has none. As τ approaches τc from below, that inflection escapes to negative infinite phase at the same leading scale as the physical zero, with a distinct offset:
ξ_inflection−ξ_root = 2+7/(2|ξ_root|)+O(|ξ_root|^(-2)).
In particular the inflection lies to the right of the escaping physical root for τ close enough to τc. This is a statement about G, the explicitly reweighted profile, not the inflection of H itself.

## Global simple sign-changing inflection

The cold Bernstein proof gave a strictly decreasing interior normalized pushed density ρτ(u) and exact G''(ξ)=e^(−ξ)∫₀¹ e^(ξu)(1−u)^2 ρτ(u)du, with ordinary integrable integrand. If τ<τc, ρτ(0)=Ĉ(τ)>0 and the density diverges negatively at 1, so it crosses once at u*. Multiply G'' by e^((1−u*)ξ). Its derivative in ξ is the integral of (u−u*) (1−u)^2 ρτ(u) e^(ξ(u−u*)), strictly negative at every ξ. The limits of the transform at the two phase ends have opposite signs by positive and negative density on the corresponding exposed endpoint intervals. This proves global uniqueness and simplicity, with G'' sign positive on the left and negative on the right. If Ĉ≤0 the density is strictly negative throughout, so G'' is strictly negative with no inflections.

In the negative endpoint chart u↓0, the density has normalized form Ĉ(τ)−2K̂(τ)√u/√π+O(u^(3/2)), K̂=(1−2τ)^(3/2)K and K=4/[3√π√(1−4τ²)]. This is also checked by inserting the regular half-integer expansion of the rational formula for ρ' into the ordinary Laplace integral for G'': its constant and √u terms must give Ĉ/s and −K̂/s^(3/2), respectively (Γ(3/2)=√π/2), in agreement with the independent endpoint Watson expansion and derivative formula below. The factor (1−u)^2 is 1+O(u) and does not change those two terms. Thus the inflection has the leading scale (τc−τ)^2 |ξ_inflection|→(K_c/[−C'_c])² from the same endpoint balance, independently of the optimization tangent window.

## Sharp position relative to the physical zero

Set s=−ξ, J(s)=Hhat(τ,−s), and let s0>0 be the unique escaping physical-root branch already established. Exactly
e^(−s)G''(−s)=J(s)+2J_s(s)+J_ss(s).
The Watson expansion J=Ĉ/s−K̂/s^(3/2)+O(s^(-5/2)) holds with any fixed finite number of s derivatives, adding one inverse power per derivative. This extension follows from the same split Laplace tail proof: differentiation inserts x or differentiates s^m in each incomplete-gamma term, both with the expected one-power gain; the bounded coefficients and the fixed x≥1/2 region remain uniform near τc. At s0 the root equation gives Ĉ=K̂ s0^(-1/2)+O(s0^(-3/2)), hence
J_s(s0)=(K̂/2)s0^(-5/2)+O(s0^(-7/2)),
J_ss(s0)=−(7K̂/4)s0^(-7/2)+O(s0^(-9/2)),
J_sss(s0+h)=O(s0^(-9/2)) for bounded h.
Consequently the normalized G'' row at s=s0+h is
(h+2)J_s(s0)+(h²/2+2h+1)J_ss(s0)+O(s0^(-9/2)).
Evaluating at h=−2±η with any fixed η>0 gives opposite signs for large s0, so by the globally unique simple inflection its h tends to −2. At the zero the displayed equation then first gives h+2=O(s0^(-1)), and reinserting gives h+2=J_ss(s0)/J_s(s0)+O(s0^(-2))=−7/(2s0)+O(s0^(-2)). Changing sign from s to ξ yields the claimed offset. No statement about the number of real physical zeros away from the already certified τ intervals is needed.

The [global signed-density certificate](HT_MIXED_FOUR_TERMINAL_FINITE_PIN_REAL_ZERO_BIFURCATION.md) refers to the reweighted source profile; the [physical escaping zero](HT_MIXED_CUSP_ESCAPING_NEGATIVE_SOURCE_ZERO.md) refers to the unweighted source value. Their real zeros coincide, but only the former's inflection is classified here.
