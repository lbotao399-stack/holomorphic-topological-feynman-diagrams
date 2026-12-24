# Physical negative-phase zero escapes to infinity at the exceptional pin

Fix the same normalized actual source period H(τ,ξ) for a=1,b=2 and let τ_c be its unique finite-pin scalar order-drop point in (0,1/2). Write s=−ξ>0. For all τ in a small closed neighborhood of τ_c, the uniform negative-phase expansion is
H(τ,−s)=C(τ)/s − K(τ)/s^(3/2) + O(s^(-5/2)),
K(τ)=4/[3√π√(1−4τ²)].
In particular at τ_c the first nonzero tail term is strictly negative, with K(τ_c) certified in (2.913931145,2.913931146). This shows an actual phase zero disappears through the infinite negative tail as τ crosses upward, not through a finite singularity of the scalar ODE.

## Exact endpoint calculation and uniform control

Let u_j(τ,x)=(−2/3)^j V_j(1−x,τ)/x^j, so z_j=u_j √L/sqrt[(1−τ)(1−2τ)] in the existing physical rectangular chart, L=1+3τ(1−x)/(1−τ), x∈[0,1]. Extraction of the exact four rational V_j directly gives
(u_0,u_1,u_2,u_3)|_(x=0)=(−4/3,8/3,0,0),
∂x(u_0,u_1,u_2,u_3)|_(x=0)=(0,0,0,0).
The latter identity concerns the rational u_j, not their normalized z_j.

The exact incomplete-gamma representation for I=sH is
I−C = −π^−1 Σ_(j=0)^3 j! Σ_(m=0)^j s^m/m! Fp∫₀¹ e^−sx x^(m−3/2) f_j(τ,x) dx,
f_j=z_j/√(1−x),
where the finite part is in x at 0. This is the same fixed endpoint convention used to prove the exceptional pin, so the saturation term is precisely C. Expand f_j at x=0. Set W=√[L(0)/((1−τ)(1−2τ))]. Then the two lowest rows are f_j(τ,0)=W u_j(τ,0) and ∂x f_j(τ,0)=W μ u_j(τ,0), where μ=(1−τ)/(2(1+2τ)). Only j=0,1 contribute to these two orders. Their exponent x^(m−3/2) gives the leading gamma moment Γ(m−1/2) for the f_j(0) term. Since Γ(−1/2)=−2√π and Γ(1/2)=√π, the j=0,1 coefficient is proportional to (−2)(−4/3)+(−2+1)(8/3)=0. The next gamma moment Γ(m+1/2) produces
−π^−1 W μ √π [−4/3+(1+1/2)(8/3)] = −(8/3) W μ/√π = −K(τ)
multiplying s^−1/2 in I. The finite-part gamma moment at m=0 is the standard homogeneous finite part, directly obtained by subtracting the lower divergence or one integration by parts; no arbitrary additive constant enters.

For rigor, split the x-integrals at x=1/2. For x≤1/2 subtract the displayed Taylor polynomial of f_j; the remainder is bounded by a uniform constant times x² for τ near τ_c. On the other half the weights are uniformly bounded by a constant times (1−x)^−1/2, and the errors from extending the two monomial endpoint integrals to infinity are exponentially small. Thus the remainder in I is O(s^−3/2), with derivative in s O(s^−5/2): differentiation adds a factor x under the integral or differentiates s^m, each gaining one inverse power in the same bounds. This also proves the needed uniform derivative estimate as s→∞.

## One zero in the fixed remote tail and its rescaled limit

Set y=s^−1/2 and G(τ,y)=I(τ,s), extended at y=0 by C(τ). Uniformly near τ_c,
G(τ,y)=C(τ)−K(τ)y+O(y³),    ∂yG(τ,y)=−K(τ)+O(y²).
Choose a fixed y0>0 small enough that ∂yG<0 throughout 0<y≤y0 in that neighborhood. After shrinking the τ-neighborhood, G(τ,y0)<0 throughout. Because C crosses simply from positive to negative with increasing τ, there is exactly one zero y(τ)∈(0,y0] for τ<τ_c sufficiently near, and no finite zero there for τ≥τ_c. This only counts roots in the fixed remote negative-phase region ξ≤−y0^−2, not roots elsewhere. At the crossing itself y=0 is the endpoint of the rescaled zero branch, not a finite zero.

Let δ=τ_c−τ. Then y(τ)/δ→−C'(τ_c)/K(τ_c), and the escaping source zero satisfies
δ² s_zero(τ) → [K(τ_c)/(−C'(τ_c))]² ∈ (0.000113995414,0.000113995416).
Since ξ_zero=−s_zero, this is escape to negative infinite phase. For the original β, β_zero=(2/3)ξ_zero under this fixed a,b normalization. The enclosure combines the prior exact rational τ_c and C' brackets with Machin alternating-series bounds for π and elementary interval propagation. A sharp bound on a finite-s onset of this monotone tail is not claimed.

