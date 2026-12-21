# All ordinary residual channels contracted in a common physical radius

For the fixed reflected a=−1 Gaussian,
\[
\int_0^\infty R(b)\,db<.2545251,\qquad J<.749 .
\]
This improves the complete earlier upper .951 by more than .2. The principal Mellin term is kept separate and exact in form; neither the final sign nor any finite-width derivative is certified.

In the actual real residual \(R=B[(S_--G_+)-(D/2-\dot D)]+C(P-D)\), put \(\chi=C/B\in[0,1/2]\). Using the same positive radial coordinate \(s=\sqrt L\) and \(k_b(s)=(1+s²/b)^{-4}\), write
\[
R(b)/B(b)=\int k_b[Z(s)-E_a(s)/(b+s²)]ds
+\chi(b)\int k_b[P_a(s)-D_a(s)/(b+s²)]ds.
\]
Here Z is the shared signed primitive density from MIXED_EAR_DN_GAUSSIAN_J_SHARED_SIGNED_PRIMITIVE_PROFILE.md, and P_a is the positive physical minus plateau density, before multiplication by k_b. The Gaussian profiles are exact: with \(y=2\theta-1\) and \(Q=L/(L+d)\), \(W=2+3y²+y^4/8\), \(V=(4y²+y^4)/W\), set \(H_\pm=\sqrt Q\,e^{-Q\mu_\pm^2}\), \((\mu_+^2,\mu_-^2)=(1,y²)\). The D_a integrand is \(W[H_++e^{-4L}H_-]/2\). For E_a multiply each term by its actual gap \((1-Q)/2+QV+Q²\mu_\pm²\). The reflected angular and s radial Jacobians cancel, and the extra factor (b+s²)^−1 arises exactly from K_D/K_P. Thus no arbitrary profile alignment occurs.

For each whole b band, certify an upper U0 for the first common integral and U1 for the second. Use \(R/B≤U0+\max(0,U1)/2\) only **after** integration in s, since χ is fixed in s. At each s bin:
* Bound angular Z as in the earlier common signed profile (upper smoothing minus lower physical minus plateau on identical bins). Bound positive P_a above and D_a,E_a below; for the latter keep the exact coefficient-wise gap at the rectangle endpoints, all terms nonnegative.
* Subtract each Gaussian lower divided by the common upper b+s² before applying k_b. For a positive resulting upper use k_b at bmax,smin; for a negative upper use k_b at bmin,smax. If bmin=0 the latter lower is zero.
* For s>4 discard Gaussian negatives only favorably and add the same explicit positive P and smoothing tails from the two-channel proof. For the smoothing tail take the lesser of \(.018209\) and \(5b_{\max}^4/(16\cdot9\cdot4^9)\). No definite sign is inferred at a cutoff boundary.

Adjacent MIXED_EAR_DN_GAUSSIAN_J_FULL_RADIUS_COVARIANCE_REPLAY.js directed all angular and radial operations by fixed-point integers. One nice −n 19 Node process returned “19 band guards PASS 254525 748410.” Its certified coarse nondecreasing superseding upper steps on b in [0,1], [1,2], [2,4], [4,8], [8,16], [16,32], [32,64], [64,∞) are .020,.064,.169,.257,.327,.373,.409,.518. Last uses the exact joint \(S_--G_+\) cap .270 and P/2<.2475, then discards the two negative Gaussian terms. For the other steps use only equally or more favorable directed sub-band uppers; e.g. many separate [1/32,1] sub-bands have negative upper, which is not needed for the coarse layer-cake estimate.

For the total B mass use <.991 and \(\int_0^1B>.135\), so both tails from 1 and 2 are <.856. For thresholds 4,8,16,32,64 integrate the previously established physical shape cap \(T=.452 b^{-3/2}+.28 b^{-2}+.585 b^{-5/2}+.11b^{-7/2}\); outward bounds are .573,.373,.250,.171,.119. Multiplying monotone step increments by these actual tail bounds yields .254525. Add the preserved principal upper .49388487 to get <.749. The remaining bottleneck is signed shape weighting of the integrated residual, especially replacing the coarse χ∈[0,1/2] by its actual correlated C/B on b bands and distinguishing the true mixed spectral carrier from the relatively wide bound; the full sign cannot follow from inspecting the sign of any individual channel.