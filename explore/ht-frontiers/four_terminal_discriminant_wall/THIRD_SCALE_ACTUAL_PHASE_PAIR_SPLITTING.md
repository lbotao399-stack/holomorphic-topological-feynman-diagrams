# Uniform square-root separation of the two actual phases at the small-ratio saddle

For the exact finite-h ordinary negative fold of the corrected source, let h=b−1, L=log(1/h), and let t_f(h), ξ_f(h) denote its actual pin and phase. Put v_f=−hLξ_f, with limiting v_*=9/8. Take any pin detuning Δt=t_f−t>0 with Δt=o(h^(5/2)/√L). The two actual negative roots at that pin, ordered ξ_left<ξ_right, satisfy

`ξ_right−ξ_left ∼ [4√2 π^(−1/4) v_*^(7/4)] h^(−9/4) L^(−3/4) √Δt.`

This is uniform along every such positive detuning, including detunings much smaller than the error on the leading approximation to the fold location. The subtraction must use the actual t_f(h), not its leading formula. The midpoint is ξ_f plus a term of smaller order than the gap. No complex roots or unscaled finite-ratio rail are claimed.

## Proof

Use the [exact C-coordinate saddle theorem](THIRD_SCALE_C_COORDINATE_FULL_SADDLE_CENSUS.md). Put c=C/(h^(7/2)√L), s=−ξ, v=hLs, and g_h(c,v)=sF_s(−s)/(h^(7/2)√L). Its validated derivatives on a fixed neighborhood of the exact fold give g_{h,c}→1, g_{h,vv}→g_{vv}, and both g_h and g_{h,v} vanish at the actual (c_f(h),v_f(h)). The limiting curvature there is

`a_* = g_{vv}(c_*,v_*) = 1/[2√π v_*^(7/2)] >0.`

Indeed the limiting profile is c−A v^(−1/2)+B v^(−3/2), with A=8/(9√π), B=1/(3√π), A v_*=3B, giving the expression directly. Let δ=c_f(h)−c>0. Integrating the c derivative and applying the second-order Taylor formula in v, both at the exact fold, yields uniformly

`g_h(c_f−δ,v_f+w) = (a_*/2+o(1))w²−(1+o(1))δ`

as h,δ,|w| decrease to zero. No relation between the sizes of δ and the convergence error is needed, because the expansion is centered at the literal finite-h double root and each uncertainty multiplies δ or w². The exact saddle census and the signs of this expansion at fixed multiples of √δ place the two nearby roots on opposite sides of v_f; their respective phase deviations in v are ±√(2δ/a_*)[1+o(1)]. The prior smooth exact coordinate proof gives ∂_t C∼(2/π)hL uniformly, so δ∼(2/π)Δt√L/h^(5/2). Dividing the v gap by hL proves the announced coefficient and powers.

Two corresponding normalized physical quantities at the actual saddle are

`F_{s,t} ∼ [2/(π v_*)] h² L²`,
`F_{s,ξξ} ∼ [1/(2√π v_*^(9/2))] h^(13/2) L^(7/2)`.

For the first, differentiate F_s=(h^(7/2)√L/s)g_h at fixed s, use g_{h,c}→1 and the exact t derivative of c. For the second, use ∂_ξ v=−hL at fixed pins: the s-prefactor differentiation terms vanish at the fold because g_h and g_{h,v} vanish. In particular the normalized source at fixed phase ξ_f and detuned pin is asymptotic to −[2/(π v_*)]h²L² Δt. These statements inherit the positive physical gauge of the cited saddle proof exactly.

## The opposite end of the two-negative-root window: joint far escape with subleading shift

For any positive normalized c=C/(h^(7/2)√L)→0 as h→0, the farthest negative root has s_far=−ξ_far and satisfies

`s_far = (2K_1/C)^2 + 2K_2/(3K_1) + o(|K_2|/K_1)`, hence
`hL [s_far−(2K_1/C)^2] → −3/4`.

Here K_1 and K_2 are the actual exact finite-parameter coefficients in the [prior exact left endpoint expansion](SECOND_LOG_TUNING_AND_EXACT_CONSTANT_CURVE_REAL_ROOTS.md), not their asymptotic replacements. This distinction is necessary because an O(h)-relative leading coefficient error can dominate the finite scaled subleading shift on sufficiently small c rays. The remaining negative root tends to v=hLs=3/8 by the bounded chart and uniqueness.

To obtain the far formula, the exact tail-census proof places the far root on the increasing large-v branch; it must have v→∞ as c→0, since the bounded limiting profile at c=0 has no zero beyond v=3/8. Set u=s_far^(−1/2), z=C/(2K_1), and β=−K_2/(3K_1)>0. At the root, the exact remainder gives u=z+βu³+O((h²/K_1)u⁵). Since βu²=O(1/v)→0 and (h²/K_1)u⁴=O(hL²/v²)→0, u/z→1. Moreover the fifth-order term divided by βu³ is O(h²u²/|K_2|)=O(hL²/v)→0. Therefore u/z=1+βz²[1+o(1)], and s_far=z^(−2)−2β[1+o(1)]. The actual K asymptotics are K_1∼4h³/(9√π) and K_2∼−h²/(2√π L), giving hL·2K_2/(3K_1)→−3/4. This joint expansion neither substitutes the limiting bulk formula at arbitrarily large phases nor asserts anything on c≤0, where the far root is absent.
