# Actual positive Gaussian DN renormalized equality finite part: proof and replay closure

**Result.** For the fixed signed source a=−1 and original compensated physical DN Gaussian \(H(p)=e^{-p^2}\), in normalization \(\mathcal A=(96\sqrt\pi/5)xF_H\), the exact renormalized equality finite-part integral satisfies
\[
\boxed{J>0.0095.}
\]
This is the cutoff-convention \(J=\int[\partial_w f_w|_{w=1}+cH_1K_0\,\mathbf1_{b\ge1}/b]\,db\), with the fixed native b derivative taken *before* its radial integration. This is **not** the unrenormalized slope, is not the full finite constant after restoring the separately documented left/right plateau terms, gives **no** new finite-width sign, and does not prove observation-root uniqueness. The definitions and limit statements are separate in MIXED_EAR_DN_GAUSSIAN_MINUS_ONE_EXACT_RENORMALIZED_EQUALITY_SLOPE.md.

The three primary standalone replay scripts below are in this directory. The proof is an exact certificate, not a broad sweep. Preserve exact rounding and all lower endpoint guards in cold replay. Changing the reference subtraction to the cutoff b≥B changes this finite part by −cH₁K₀ log B; the positive sign stated here is for the unit subtraction convention.

## 1. Principal Mellin contribution >.138 (positive, correlated)

Read MIXED_EAR_DN_GAUSSIAN_J_EXACT_SHAPE_MELLIN_REDUCTION.md and MIXED_EAR_DN_GAUSSIAN_J_PRINCIPAL_AND_EXACT_CARRIER_REFINEMENT.md. The already derived *common* principal term is \(A_0=H_1K_0[-c(\gamma+6\log2-24/5)+\Gamma(3/2)(E_++E_-)]\). Here both \(E_\pm\) are the actual fair mixed tilted Mellin expectations of \((r-2u)/(r+u)^{5/2}\), with explicit product tilt and native U weight in MIXED_EAR_DN_OLD_SHAPE_UNITY_TILT_FACTORIZATION.md (no independent r/u substitution). Run MIXED_EAR_DN_GAUSSIAN_J_PRINCIPAL_TIGHTER_DYADIC_REPLAY.js. Plus directed endpoints 122880048345/1099511627776 and 259756070673/1099511627776; minus 12956038593335/281474976710656 and 55902079173139/281474976710656. Thus \(E_++E_->.157\). Using \(H_1K_0>.9\), \(c>.451\), Γ(3/2)>.88, γ<.6 and log2<.694 gives \(A_0>.9(.451\cdot.036+.88\cdot.157)>.138\).

## 2. Compact ordinary residual at [0,4] >−.119 (actual B,C covariance product)

Run MIXED_EAR_DN_GAUSSIAN_J_POSITIVE_COMPACT_LOWER_REPLAY.js. Expected output “compact lower PASS -0.118588174 0.420638083 0.460797319 810” (numerical displays only; the guard is exact Fraction/BigInt). Exact decomposition of R into physical common s=\sqrt L radial upper/lower profiles follows MIXED_EAR_DN_GAUSSIAN_J_FULL_RADIUS_COVARIANCE.md. In this lower replay keep two signed terms \(R=B U_0+C U_1\), apply outward lower radial bounds to each, and multiply by the **lower** actual band mass when its coefficient is nonnegative and by the **upper** actual mass when negative. Do not replace C by B/2 on these bands.

Details sufficient to audit the fused script:
* It embeds the earlier exact covariance-pin polynomial P_n(X), with both its nonnegative Bernstein coefficients and bare even active-minus-mixed moment checked on each retained n. The primitive of P_n computes exact positive μ_n masses on 32 X bins. Shape law is actual correlated \(B=\sum\gamma_{2n}[\Delta_n+\int\delta_1(bX)d\mu_n]\), \(C=\frac12\sum\gamma_{2n}[\Delta_n+\int\delta_3(bX)d\mu_n]\). The novel exact C law from the prior note is \(\delta_3=E_{\mathrm{BP}(3/2,3/2)}[1-e^{-zT}]\), while δ1 uses BP(3/2,1/2). The common weight \(\gamma_k=e^{-2b}(2b)^k/k!\); each b-bin γ integral uses the finite incomplete Gamma expression, with exponent bounds rounded outward.
* For each scalar deficit use 128 rational v cells on [0,1], splitting T=v² and T=v^−2. Densities without the common 1/π are \(4v²/(1+v²)^2,4/(1+v²)^2\) for δ1, and \(16v²/(1+v²)^3\) on both sides for δ3. Direct and reciprocal deficit endpoint directions are opposite; density numerator/denominator use (nonnegative) outward monotonic factor bounds. z=0 is exact. e^−x for x≥24 is bounded by [0,10^−9] (e>5/2 suffices). Remaining exponent/H errors are the earlier alternating-series guard with rational fixed-point rounding.
* Retain n=0,…,12. Remaining B and C contributions are nonnegative and bounded by the same elementary Poisson tail (times 2 and 1 respectively in the pointwise expansion); for 2b≤8 each first missing \(\gamma_{26}\) is maximized at 8 and following successive weights are ≤8/27 times the preceding. This bounds the whole omitted upper on each band. There is no sign-specific truncation of actual covariance.
* For the lower radial envelopes, on each s and reflected y box lower Z by subtracting the upper actual minus primitive from the lower smoothing; keep upper D_a,E_a and lower P_a. Use the common positive kernel \(k_b(s)\) with opposite endpoints for signed lower products, and bmin+smin² in the subtracted Gaussian denominator. At s>4 omit only known favorable pieces and enclose negative tails as detailed below. On the first b∈[0,1/128] use the previously proved uniform lower \(R≥-2.955B\), in MIXED_EAR_DN_GAUSSIAN_J_ABSOLUTE_RESIDUAL.md, rather than a zero denominator. All following fine lower b boxes have strictly positive lower endpoint.

## 3. Post-compact finite and analytic tails

Run MIXED_EAR_DN_GAUSSIAN_J_POSITIVE_MID_OUTER_REPLAY.js. The main independent guards are: [4,10] total adverse normalized residual expense <.009; both radial profile lowers positive across all covered [10,32] bands; \(-G_+(16)>.4358\), \(P(2)>.3554\), \(|S_-(\infty)|<.3324\); actual \(\int_{32}^\infty B<.171\). The B tail in this standalone is the exact analytic physical active/mixed envelope T justified in the .749 manifest and MIXED_EAR_DN_GAUSSIAN_J_ONE_TO_FOUR_EXACT_BUDGET.md. On 4–10 the C profile is already nonnegative, so no C magnitude charge; use the upper integrals of T times the signed U0 band exceptions. On 10–32, both shape coefficients nonnegative and B,C positive allow the full interval to be omitted for the lower. The plateau bounds use the same directed positive/negative s-profile kernel as the compact proof, not a sample fit.

Outer s cutoff for finite b: for s≥4, \(Q≥64/65> .98\), \(H_+≤.38\), and the minus phase is e^(-4s²)≤e^−64. This gives \(D_a<.576\), \(E_a<.87\), using angular caps \(121/40\), \(547/120\) (fair factor included in the inequalities). Therefore the two adverse Gaussian tails are at most those constants times \(\int_4^\infty k_b(s)s^{-2}ds\), bounded by monotone rational bin masses and final \((b/s²)^4\). The remaining adverse minus-primitive tail costs below \(10^{-9}\) by e^−64 and its elementary polynomial cap. Positive terms are only omitted favorably.

For actual passive b≥32, show \(P-D≥0\) from monotone \(P(b)≥P(2)>.3554\) and \(D≤1.31/\sqrt b\). Also \(-G_+(b)≥-G_+(16)>.4358\) by positive-kernel monotonicity, and \(S_-(b)>-.3324\) since its reflected density is negative and its nonnegative kernel increases to one. In the Gaussian product use phase-specific envelope
\[
D/2-\dot D<.422\,b^{-1/2}+.961/b .
\]
For plus, \(\sqrt Q e^{-Q}≤.43\), gap ≤\(1+V\), exact reflected angular average \(\int_0^1 W(1+V)dy=547/120\), and \(\int_0^\infty L^{-1/2}b^4/(b+L)^5dL=(35\pi/128)b^{-1/2}\); the fair/angular Jacobian factor in dL is 1/4. For minus, use \(\sqrt Q e^{-Qy²}≤1\), gap ≤1/2+V+y², \(\int W(1/2+V+y²)dy<4.331\), and rational kernel ≤1/b under exp(−4L), with the same 1/4. The coefficients are <.422 and <.961. Since √32>5.65, the outer expense is <.105. Hence \(R/B>.4358-.3324-.105>-.002\), and b≥32 contributes >−.002×.171=−.000342.

## Final directed sum and scope

\[
J=A_0+\int R > .138-.119-.009-.000342=.009658>.0095.
\]
The earlier upper \(J<.645\) stands independently. Relative to previous .749 release, use just the three new primary replay entry points (principal tighter dyadic, positive compact lower, positive mid/outer), plus the cited analytic definitions and signs. They may all be cold-run with nice -n 19 node; there is no input from an unvalidated exploratory sample. This certificate is for the renormalized native equality J as defined, with no statement of positivity of \(\mathcal A'(w)\), no shifted observation claim, and no count of roots.
Independent cold BigInt replay reproduced both directed rays, the full compact lower enclosure, the finite adverse expense and the three outer guards. Additional checked guards ensure the intermediate positive bracket and exponential interval orientation used in outward products.
