# Second logarithmic phase tuning and the exact C=0 curve

Use the corrected normalized physical four-terminal profile, h=b−1→0⁺, L=log(1/h), t=1−hλ, and regular signed left constant C. Define
`c₀=log 24−4; A_*=1/6−(2/3)c₀; ν_*=A_*/2; ν_O=ν_*+2/9.`

**Fixed second-tuning rays.** Along the precisely specified path `λ=1/3+1/(3L)+ν/L²`, with ν fixed, the actual entire real phase profile has one simple root if ν≤ν_* and two if ν>ν_*. The positive outer root is always on the critical positive Bessel scale. When ν>ν_* the other simple root tends to a finite value: negative for ν<ν_O, zero at ν=ν_O, and positive for ν>ν_O. These phase signs refer to the limiting finite root.

**Exact C=0 path.** The exact lower constant-zero curve has `λ_C=1/3+1/(3L)+ν_*/L²+o(L^(−2))`, but is not the same as the fixed ν=ν_* ray. On the exact C=0 curve there are exactly **two** actual real roots, both simple: the positive outer Bessel root and a negative escaping one satisfying
`h L ξ_- → −3/8`.
The two theorems distinguish a true constant-zero pin from an approximate tuning that agrees through the first two logarithmic shifts.

## Exact moderate density including the pin-endpoint mass

At fixed x, divide the leading h² U_j by x^j(1−x)^2; only j=0,1,2 survive. In j=0 remove its endpoint pole `a_0(λ)/(1−x)`, where `a_0=(1+λ)(1−3λ)/2`. Angular substitution and integration by parts give the regular bulk density
`πρ_reg(y)=6λ+2a_0(√y−1/√y)`.
The uncancelled h³ spike at x=1 has integrated mass `−3λ(1+λ)`, from the exact coefficient p_0(0,λ)=−3λ(1+λ)^2/4 times 2/α with α=(1+λ)/2.

For the logarithmic pole use its isolated endpoint reference:
`∫₀¹ y^(1/2)(αh+q y)^(−3/2)dy = L+log(4/α)−2+O(hL)`
uniformly near λ=1/3. The finite part of the original angular weight is the Laplace transform of
`2/√y−2+2log2+log[(1−√y)/(1+√y)]`.
Indeed the substitution y=xv places the subtracted angular integral into ordinary Fubini form: its source density is `∫_y^1 (x^(−3/2)−1)/(1−x)dx+log(1−y)`, and the x integral is elementary. Its 1/√y term cancels the corresponding regular bulk term. Therefore write
`g(y)=2√y+log[(1−√y)/(1+√y)]`,
`D_h=3λ(1−λ)+a_0[L+log(16/α)−4]`.
The matched density numerator is `D_h+a_0 g(y)`. Here g is strictly decreasing, g(0)=0, `−g(y)≥(2/3)y^(3/2)`, and ∫₀¹g(y)dy=−2/3.

Precisely, for the signed left primitive S=sF_s(−s), uniformly for s≥1,
`S(s)/h²=(1/π) s∫₀¹ e^(−sy)[D_h+a_0g(y)]dy+O(hL)`.
The formula also holds for bounded phase F_s/h² with the corresponding Laplace integral and value/first-derivative errors O(hL). In the positive phase comparison with J₀=(1−e^(−ξ))/ξ and G_s=e^(−ξ)F_s,
`G_s/(h²J₀)=(D_h+a_0 E_ξ[g])/π+O(hL+X(1+|log X|))`
uniformly in small X=hξ≥0, where E_ξ uses the positive density proportional to e^(ξ y) on [0,1].

For the uniform error, on x≤1/2 the actual h⁻² divided weights and their x derivatives differ from the limiting polynomials by O(h). In the negative-phase formula subtract x=0 constants and use the exact leading √s moment cancellation for both weights; the remaining reference error is uniformly bounded. On x≥1/2 the regular bulk quadratically vanishing endpoint weights differ by O(hL) after tilt replacement. The spike is matched by rescaling 1−x=hu; its angular replacement error is O(hL) for the negative incomplete-exponential bracket (uniformly Lipschitz on this half), and O(hL+X|log X|) for the positive angular gauge by integrating its min(1,Xu) difference. The logarithmic term has the same bounds: after subtracting the angular value at x=1, the kernel difference is bounded by C min(1/y,h/y²), while the normalized positive angular difference is bounded by C min(1,(1+ξ)y), and the negative-angle bracket difference is uniformly O(y). The remaining coefficient remainders keep the exact corner orders used in the critical-ray proof. These give the stated error bounds without a fixed-phase assumption in the negative ray.

## Fixed second tuning: signs on the entire real line

For λ=1/3+1/(3L)+ν/L²,
`D_h=(A_*−2ν)/L + B(ν)/L² + O(L^(−3))`,
`B(ν)=−1/6+(-2ν−1/6)c₀`, and `a_0∼−2/(3L)`.
The moderate numerator multiplied by L therefore tends to the strictly increasing density `A_*−2ν−(2/3)g(y)`. Its mean at ξ=0 is A_*−2ν+4/9. If ν<ν_*, it is positive everywhere; if ν>ν_*, it increases through a unique sign change, and its transform has exactly one simple real root by the centered positive-derivative argument. Its phase sign follows from the mean at zero. At ν=ν_* the limiting density is positive except at y=0, and the exact next boundary term
`B(ν_*)=−1/6−c₀/3+(2/3)c₀²>0`
enforces strict positivity of the actual far-left primitive as well. Positivity of this coefficient follows already from c₀<−1/2. The O(hL) error is negligible relative to L⁻².

To exclude any hidden intermediate roots, on the negative side use E_(−s)g→0 as s→∞ and the uniform S error. At exact ν=ν_* use D_h>0 and a_0g≥0 globally. On the positive side `E_ξ[−g]≥log(1+ξ)−O(1)` for large ξ, since −g(y)=−log(1−y)+O(1) and the upper endpoint Laplace measure concentrates on scale 1/ξ. Up to ξ=h^(-1/2) the error is o(1/L), so a sufficiently large fixed phase already makes the numerator positive there. For ξ≥h^(-1/2) and X sufficiently small, the logarithm gives a strictly positive order-one lower bound, dominating the X error. The compact positive X window contains exactly the one simple critical Bessel outer root, and the uniform rightmost endpoint estimate excludes further roots. This proves the full fixed-tuning count.

## Exact C=0 and its negative escaping root

The global lower-C crossing at each small h is unique. Taking s→∞ in the matched negative formula gives C/h²=D_h/π+O(hL). Bracketing by fixed ν around ν_* proves `λ_C=1/3+1/(3L)+ν_*/L²+o(L⁻²)`. At this exact curve C=0 gives D_h=O(hL), not the positive second term of the exact fixed ν_* ray.

For bounded phase and up to s≤A L with A fixed, the actual left profile is positive: the matched formula is controlled by `a_0 E_(−s)g>0`, whose lower bound is proportional to `L⁻¹(1+s)^(-3/2)` because −g(y)≥(2/3)y^(3/2). Its minimum in this range is much larger than O(hL). The same earlier positive-side estimates apply unchanged. For s≥A L use the true normalized endpoint asymptotic
`S′=K₁s^(-3/2)+K₂s^(-5/2)+O(h²s^(-7/2)),`
`K₁∼4h³/(9√π); K₂∼−h²/(2√π L)`.
The first coefficient is exact from the normalized collision endpoint formula; the second follows from the exact corner jet `K₂=h²[3a_0/(4√π)+O(h)]` checked by replay. The uniform remainder follows by Taylor at x=0 after using O(h²) bounds for the normalized weights there. At x≥1/2 the integrated weights are O(h²), since the only possible logarithmic enhancement is a_0 L=O(1) in this region, and the exponential is negligible. This controls both S′ and its integrated remainder.

As C=0, let a_h=2K₁>0, b_h=−2K₂/3>0. Then
`s^(3/2)S=b_h−a_h s+O(h²/s)`, with derivative `−a_h+O(h²/s²)`.
For A sufficiently large this is positive up to any fixed lower multiple of s₀=b_h/a_h and negative above any fixed upper multiple; in a neighborhood of s₀ it is strictly decreasing because h²/s₀²=o(a_h). This gives exactly one simple negative phase with s/s₀→1 and `hL s₀→3/8`. The outer Bessel root is the only positive phase root. No mere first-coefficient extrapolation from the fixed ν_* ray is used.

Exact replays: `second_log_tuning_moderate_density_replay` and `exact_constant_curve_negative_escape_K2_replay`. Antecedents: critical bulk/spike proof, first log-tuning matching, and all-λ positive Bessel layer. A still finer saddle in C near zero is not asserted here.
