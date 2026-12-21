# Actual one/two-root transition under the first logarithmic tuning of λ

Set h=b−1→0⁺, L=log(1/h), t=1−hλ_h and λ_h=1/3+η/L with fixed real η. The corrected physical four-terminal profile has the following complete total real-root count for sufficiently small h:
- if η<1/3, exactly one real root, simple and positive, on the outer critical Bessel scale;
- if η>1/3, exactly two real roots, simple and positive. One is on that same outer scale; the inner one obeys
`ξ_inner ∼ 6 exp(−γ−9/4) h^(−1+1/(3η))`.
The exact critical tuning η=1/3 is excluded. The theorem concerns this actual separated-pin path, not just a limiting positive layer. The small phase hξ of the inner root is governed by the previous exponential Bessel mechanism; the new phase matching here excludes all additional bounded, intermediate, and negative phases.

## Uniform matching near the critical moderate profile

Let `a_0(λ)=(1+λ)(1−3λ)/2`, write ε=λ−1/3, and use the same normalized physical source and the exact critical bulk/spike decomposition of the critical-ray proof. For λ near 1/3, the leading h² zeroth weight differs from its critical bulk polynomial by `a_0(λ)(1−x)+O(|ε|(1−x)^2)`. The higher bulk differences have coefficients O(|ε|) and the same endpoint orders at least (1−x)^(j+1) for j≥1. This follows directly from the exact homogeneous corner symbol and the fixed-x h² weights; the endpoint spike coefficient varies analytically and remains −4/9+O(ε). The tilt endpoint scale is α_h h with α_h=2/3+O(ε+h).

The exact critical moderate contribution already proved is the uniform density 2/(3π), including the −4/(3π) endpoint spike. The newly nonvanishing a_0(λ)(1−x) term contributes one logarithm. More explicitly, with J_0(ξ)=(1−e^(−ξ))/ξ extended at zero, G_s=e^(−ξ)F_s, and X=hξ≥0 with X in a fixed sufficiently small window,
`h^(−2)G_s(ξ)/J_0(ξ) = [2/3+a_0(λ) log(1/[h(1+ξ)])]/π + O(|ε|+X(1+|log X|)+h(1+L))`.
For X=0 interpret XlogX as zero. To see the logarithm with its exact coefficient before error, put y=1−x. On y≤1/2, the angular gauge divided by J_0 is `e^(−ξy)[1+O(y)]`, uniformly in ξ≥0. For the new linear weight the x-integrand is 1/y plus a uniformly integrable error after starting at y=h; the y<h contribution is bounded. Thus its integral is `∫_h^(1/2)e^(−ξy)dy/y+O(1)=log[1/(h(1+ξ))]+O(1)`. Multiplication by a_0=O(ε) turns the bounded correction into O(ε). All smooth bulk variations contribute O(ε) after the angular gauge, by the same endpoint order estimates as in the critical proof. The spike has total mass −4/3 before π, up to O(ε+h log(1/h)); its angular replacement by the x=1 value costs O(X(1+|log X|)), using the bound O(min(1,Xu)) in the integrable scaled spike u^-1/2(α+u)^(-3/2). The remaining errors are precisely the uniform estimates from the critical-ray proof.

On the whole negative ray, the corresponding expression for s≥1 is
`h^(−2) S(s) = [(2/3)+a_0(λ)L](1−e^(−s))/π + O(|ε|+h(1+L))`,
where S(s)=sF_s(−s), uniformly in s≥1. The exact zero-moment cancellation and critical spike proof apply unchanged; the extra endpoint logarithm above has bracket 1−e^(−s x), differing from 1−e^(−s) by O(1−x) uniformly there. The same estimate on bounded nonpositive phases holds for F normalized by its positive uniform angular integral, by ordinary dominated endpoint matching. Substitution ε=η/L gives 2/3+a_0 L→2/3−2η. Thus the entire nonpositive ray has the strict sign of 1/3−η.

## Count in all positive phases

On compact X>0 the exact Bessel layer tends in C¹ to its λ=1/3 profile, which has one simple positive root. This root persists alone in its compact window. The large-X phase is strictly negative by the uniform endpoint comparison around λ=1/3. The only remaining issue is X→0.

If η<1/3 the displayed matched coefficient is bounded below by a positive constant for all sufficiently small X and h: the logarithm lies between 0 and L, and its most negative possible contribution tends to −2 max(η,0). There is no additional positive root.

If η>1/3, any additional zero along X→0 must satisfy
`log[1/(h(1+ξ))]/L → 1/(3η)`.
Indeed the error divided by a_0 L is o(1). The exponent is strictly between zero and one, implying ξ→∞, X=h^(1/(3η)+o(1)), and then L X|log X|→0. Feeding this back into the error proves the sharper necessary condition `log(1/X)=L/(3η)+O(1)`. Thus any additional zero lies within bounded multiplicative factors of the inner Bessel zero X_in(λ_h), whose known asymptotic is `6 exp(−γ−9/4)e^(−1/(3ε))`.

Now h/[ε X_in]→0 because η>1/3. The previously proved quantitative layer comparison therefore gives an actual simple inner root and rules out every extra root in this multiplicative range: on any fixed relative bracket around X_in, the small-Y Bessel equation has signed leading variation `−A_0 log(X/X_in)` with uniform o(ε) error; the actual profile error after its positive Bessel prefactor is also o(ε). Hence any candidate root must have X/X_in→1, and the C¹ bound ensures strict monotonicity and unique simplicity in a small fixed relative window. Combined with the compact outer root and the negative/large-phase exclusions, the total count is two. Since ε=η/L exactly, the stated physical phase asymptotic follows.

Dependencies are the exact critical bulk/spike replay, the exact positive-phase Bessel layer and quantitative inner-root proof, and the already verified normalized left zero moment. No new high-degree interval tensors are used.
