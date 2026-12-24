# Directed sign of the physical minus mixed Mellin ray

For the same actual correlated DN Gaussian mixed expectation, the minus fair-ray contribution, including its fair factor, is
\[
.028 < E_{\rm tilt}\left[U\frac{r_--2u}{(r_-+u)^{5/2}}\right]<.245.
\]
Together with the independent staged plus-ray bounds, the complete signed mixed Mellin scalar lies in (.0659,.557) and is strictly positive. As a result the exact principal-carrier contribution to J is positive (> .066 in the normalized convention). The individually integrable ear residual remains unevaluated, so this does not decide full J or any finite-width derivative.

Keep the exact inverse-conductance tilted physical law from MIXED_EAR_DN_GAUSSIAN_J_EXACT_SHAPE_MELLIN_REDUCTION.md. Thus \(r_-=4(1-YU)\), \(u=YA\), and the old weight 2U times the fair factor 1/2 is exactly U. With \(F(z)=(1-2z)/(1+z)^{5/2}\), the conditional test is \(U[8(1-YU)^{3/2}]^{-1}F(YA/[4(1-YU)])\). Preserve the joint A,U dependence, using the same multi-affine x,p,q,j box structure and exact tan-free transforms p=1−t², q=v² and j=s² as in the plus proof.

## Exact x-average and directed interior

For fixed Y and affine U on an x bin with range [a,b], put \(s_a=\sqrt{1-Ya},s_b=\sqrt{1-Yb}\). The exact mean of \(U(1-YU)^{-3/2}\) is
\[
\frac{2(a+b-Yab)}{s_as_b(1+s_as_b)(s_a+s_b)} .
\]
This follows by the elementary antiderivative after \(s=\sqrt{1-YU}\); the displayed form remains continuous for Y=0 and a=b. It is increasing separately in Y,a,b, because the original pointwise function is increasing in Y and U and the conditional average can be represented by linear interpolation in the two endpoints. Consequently push the whole endpoint vectors to their monotone common sides before evaluating the closed formula. This is not interval evaluation of an unguarded quotient at coincident endpoints.

Parametrize \(Y=1-z^2\) with exact density \((256/(5\pi))z^2(1-z^2)^{5/2}\). Retain z≥1/32. In each z bin bound the two positive density factors by their opposite extrema, and bound t=YA/[4(1-YU)] by monotonicity in A,Y,U (can be infinite only for the q=0 side). The same F extrema −.203 and F(∞)=0 from the plus proof then enclose its correlated x average by multiplying with the directed positive cache above.

Run adjacent MIXED_EAR_DN_GAUSSIAN_J_MELLIN_MINUS_RAY_REPLAY.js with a single Node process, e.g. nice −n 19 node. It uses 16 dyadic bins per p/q/j transform, 8 x-bins, 31 retained z-bins, exact 2^48 fixed-point arithmetic, and directed signed products and integer-square-root floors. U corner products and polynomial probability bin weights are exact dyadic values; ratios and square roots round outward. Where q=0, infinity is used solely as the F interval endpoint, while r_->0 on every retained z bin. The strict outer guard passed in the capped nice 19 process with returned integer enclosure 8122055719398 and 68832632502105 over 281474976710656.

## Endpoint control and consequence for principal J

The missing z<1/32 strip requires a uniform remainder, not a density sample. The whole x average is at most \(2/[Y(U_H-U_L)z]\): extend the positive U integral to [0,1] and bound U≤1. The native interval width \(U_H-U_L\ge p\), and \(E_{\rm tilt}[1/p]=2\), so after multiplying by the Y density and the outside 1/8 the corresponding positive mass is \(\le64/(5\pi\,32^2)\). Multiply this by .203 for the adverse lower, by 1 for the upper. The code includes these asymmetric endpoint expenses; no independence between physical rate and pin is used.

The exact principal J term is \(-H_1K_0[c(\gamma+6\log2-24/5)-\Gamma(3/2)(E_++E_-)]\). For a simple strict lower use γ<.6 (H_32−log 32<.6), log2<.694, c>.451, Γ(3/2)>.88, and H_1K_0>.9. Together with E_++E_->.0659 this yields \(>.9(.451\cdot.036+.88\cdot.0659)>.066\). The remaining ear residual in the exact reduction can offset this positive quantity and is not included in the sign statement.