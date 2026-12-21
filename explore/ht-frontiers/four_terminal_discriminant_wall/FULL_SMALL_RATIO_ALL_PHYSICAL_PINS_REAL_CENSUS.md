# Complete actual real-root phase diagram for every physical pin when b is sufficiently close to 1

For the corrected four-terminal physical source there is h₀>0 such that for every 0<h=b−1<h₀ the following counts hold on the **entire separated pin fiber 0<t<1**, with no restriction on how t depends on h. Let t_C(h) be the known unique lower zero of the actual normalized finite-part constant C, and let t_fold(h)>t_C(h) be the ordinary negative minimum fold from the exact-C third-scale theorem.
- For 0<t≤t_C: exactly two simple real roots. One positive outer root is always present; the other can be either sign, crossing phase zero at its ordinary origin threshold.
- For t_C<t<t_fold: exactly three simple real roots, two negative and one positive.
- At t=t_fold: one negative ordinary double plus one positive simple root.
- For t_fold<t<1: exactly one simple positive root.

In particular, near b=1 there is only this one physical finite-real fold pin for each ratio, even along arbitrary simultaneous paths through the logarithmic transition layers. This is a statement about the corrected physical separated family, not complex roots or directly coincident-pin graphs. The assertion is existential in h₀, not a new explicit bridge to the distant verified ratio regions.

## The only remaining parameter region is λ→1/3

Use λ=(1−t)/h. The exact previously proved uniform outer sector counts cover λ away from 1/3, including λ→0 and λ→∞. They agree with the sign of C because the exact lower C crossing has λ_C→1/3. In the remaining region the C¹ positive Bessel layer gives exactly one outer simple positive root in a compact positive X=hξ window. The positive tail beyond a large X fence is strictly negative; at a fixed sufficiently small positive X fence the critical layer is strictly positive, and the compact region between these fences has no additional zeros. Only positive phases with X→0 and the negative real axis require a uniform joint-parameter argument.

Let `a=(1+λ)(1−3λ)/2`, `g(y)=2√y+log[(1−√y)/(1+√y)]`, and `μ(ξ)=E_ξ[g(y)]` under the normalized positive density proportional to e^(ξ y) on [0,1]. Write the whole source in the positive normalized phase gauge
`H_h(ξ)=F_s(ξ)/[h² ∫₀¹ e^(ξ y)dy]`.
The exact moderate matched expansion is `πH_h(ξ)=D_h+a μ(ξ)+E_h(ξ)`, with D_h as defined in the second-log proof. For ξ≤0, the error and its ξ derivative are O(hL) uniformly. For ξ≥0, X sufficiently small, the error and `(1+ξ)∂_ξ E_h` are O(hL+X[1+|log X|]). These differentiated bounds follow by the same elementary endpoint estimates as the value bounds: in the negative incomplete-exponential transform, a phase derivative of each bracket supplies x e^(−s x)(s x)^j/j!, uniformly bounded, and its x derivatives are uniformly bounded near x=1. The exact x=0 constants are subtracted as before and the √s moment cancellation and its derivative remove the only unbounded reference term. In the positive angular gauge, differentiating with ξ∂_ξ introduces at most a uniformly bounded multiple of 1+ξ(1−x) in the exponentially weighted estimates. For the logarithmic finite-part and spike terms this derivative still vanishes at x=1, and is O(min(1,(1+ξ)(1−x))) after subtraction there. Hence their difference estimates remain O(hL+X[1+|log X|]); bounded ξ is handled by the same compact derivative integrals. No numerical sign estimates are used.

The elementary mean satisfies μ′(ξ)<0. As ξ→+∞, μ(ξ)=−log ξ+O(1) and ξ μ′(ξ)→−1: put r=ξ(1−y) and use the unit exponential mean, for which Cov(r,log r)=1 by integration by parts. As s→∞, `d_s μ(−s)` is positive of order s^(−5/2), by g(y)=−(2/3)y^(3/2)+O(y^(5/2)). On compact phase intervals the derivatives retain strict sign.

## The only inner positive crossing is oriented upward

At any additional positive root with X→0, the uniform moderate estimate forces
`a<0,qquad a log[1/(h(1+ξ))] → −2/3`.
In particular |a|≥c/L. If ξ remains bounded, the derivative error is o(|a|) directly. If ξ→∞, then log(1/X) is asymptotic to 2/(3|a|), so X(1+|log X|)=o(|a|), and hL=o(|a|) as well. The derivative estimate therefore gives H_h′>0 at every such root, uniformly in this sense. At least one fixed low-X fence is positive by the critical Bessel layer. Consequently there is exactly one inner positive root if the actual origin value is negative, none if it is positive, and a simple upward root at zero if it vanishes. This conclusion does not require knowing the origin threshold as a pin function.

## Whole negative ray and unique true saddle

Write ε_λ=λ−1/3. If ε_λ L stays away from 1/3, the negative-axis moderate formula has fixed strict sign of 1/3−ε_λ L: D_h=2/3−2 ε_λ L+o(1+|ε_λ|L) dominates a μ and the uniform error. This includes unbounded ε_λ L in either direction while λ→1/3. In the negative-sign case, the origin is also negative and there is exactly one inner positive root; in the positive-sign case there is none.

It remains to treat a fixed sufficiently small band around ε_λ L=1/3. Here a<0 and |a|≍1/L. Put s=−ξ. The derivative of H_h(−s) is strictly negative throughout 0≤s≤A L for any fixed A: its main derivative is a times the strictly positive `d_s μ(−s)≍(1+s)^(-5/2)`, whereas the uniform derivative error O(hL) is smaller. For s≥A L use the normalized endpoint expansion for S=sF_s(−s):
`S′=K₁s^(-3/2)+K₂s^(-5/2)+O(h²s^(-7/2))`,
with K₁≍h³ positive and K₂≍−h²/L uniformly on this band. It and its first s derivative follow from the exact published corner moments and uniform Taylor remainders: on x near zero the differentiated weights are O(h²); on x near one the integrated norm is O(h²) since |a|L is bounded and the exponential suppresses the endpoint. Dividing by 1−e^(−s) only introduces exponentially small derivative errors in H_h(−s), even when C has magnitude O(h²). Thus the derivative is strictly negative up to a fixed relative neighborhood of s_m≈−K₂/K₁, strictly positive after it, and strictly increasing through that neighborhood by its scaled second derivative. The normalized negative profile has a unique ordinary minimum and tends to C/h² at infinity.

Its height increases strictly with the **actual C coordinate** throughout the band. Indeed ∂_λ C∼−2h²L/π, while the corrections to ∂_λ S(s_m) from the K₁,K₂ channels and uniform remainders are o(h²L). At the critical stationary point there is no contribution from motion of its phase. The exact-C third-scale proof locates the unique zero of this minimum height and its ordinary phase curvature. The exact all-ratio constant-sign classification gives one C crossing here; away from the band it has the strict opposite signs already noted. Hence there is just one true negative fold in the entire physical pin fiber for h small.

Counting is now elementary. For C≤0 the minimum is strictly negative and there is exactly one inner root in the union of the negative axis, origin, and the low positive sector: it is negative if the origin is positive, and lies at or beyond the origin otherwise. For 0<C<C_fold the negative minimum is strictly negative and there are two such inner roots; the exact-C scale and moderate expansion give positive origin uniformly in this small-C sector, so both are negative. At equality they merge into one ordinary negative double; above it the whole negative side and origin are positive and there is no inner upward crossing. Adding the unique positive outer root gives the theorem. This also excludes escapes in the gaps between all the matched phase scales.

Dependencies: complete all-λ positive Bessel census; its uniform subcritical/supercritical physical sectors; exact moderate density, spike, log tuning, zero-moment and negative-tail expansions; exact-C coordinate saddle proof; and the established lower C crossing. No additional finite ratio box certificate or numerical phase cutoff enters this asymptotic all-pin proof.

## Supporting results and replays

- [Positive Bessel layer](JOINT_SMALL_RATIO_POSITIVE_PHASE_BESSEL_LAYER.md), [subcritical census](JOINT_POSITIVE_LAYER_ALL_SUBCRITICAL_UNIQUENESS.md) and [supercritical census](JOINT_POSITIVE_LAYER_ALL_SUPERCRITICAL_UNIQUENESS.md).
- The [fixed-ray full census](JOINT_SMALL_RATIO_FIXED_LAMBDA_FULL_ACTUAL_REAL_COUNT.md), [critical ray](CRITICAL_RAY_GLOBAL_ACTUAL_ONE_ROOT.md), and [uniform pin sectors](SMALL_RATIO_UNIFORM_PIN_SECTORS_OFF_CRITICAL.md) include the [large-parameter overlap](SMALL_RATIO_OVERLAP_EXACT_TWO_ACTUAL_ROOTS.md).
- [First logarithmic tuning](FIRST_LOG_TUNING_ACTUAL_ONE_OR_TWO_ROOTS.md), [second logarithmic tuning and exact constant zero](SECOND_LOG_TUNING_AND_EXACT_CONSTANT_CURVE_REAL_ROOTS.md), and [negative fold](THIRD_SCALE_C_COORDINATE_FULL_SADDLE_CENSUS.md).
- [Critical source normalization and endpoint mass replay](verify_critical_ray_moderate_plus_boundary_mass.py), [second-log exact density replay](verify_second_log_moderate_density.py), and [exact negative-tail coefficient replay](verify_exact_C_negative_escape_K2.py).
- [Existence and uniqueness of the lower constant crossing](../../../subject/foundations/nonlaman/mixed_four_terminal_all_ratio_constant_classification.md).
