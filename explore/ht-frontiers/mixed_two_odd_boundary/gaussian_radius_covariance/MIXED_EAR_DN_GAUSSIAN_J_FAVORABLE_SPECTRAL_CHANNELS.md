# Directed favorable residual budget from the physical primitive and smoothing profiles

In the fixed reflected a=−1 normalized Gaussian equality residual, the sum of the two positive terms obeys
\[
\int_0^\infty\big[C(b)P(b)-B(b)G_+(b)\big]\,db<.692,
\qquad J<1.166 .
\]
Here \(C=B/2-B'\ge0\), as in the actual spectral product cone, \(P\ge0\) is the original signed minus primitive value, and \(-G_+\ge0\) is the positive-ray smoothing correction. Earlier bound on these favorable terms was 1.031. The new proof does not sign the full \(J\) or any finite-width derivative.

Both positive profiles use the common transform with \(K_P=(1+L/b)^{-4}\). At fixed spectral rate \(\sigma\), the b-transform of this weight against \(b^k e^{-\sigma b}\) is \(L^{k+1}\Gamma(5+k)U_{\mathrm{Tricomi}}(5+k,2+k,\sigma L)\). We bound its actual expected action without extra spectral boxes by transferring the monotone b profile through the positive shape C and B measures; the previously certified expected spectral masses and native interval masses are retained. Let \(y=2\theta-1\in[0,1]\), \(s=\sqrt L\), \(d=(1-y²)/4\), \(Q=L/(L+d)\), \(k_b=(1+L/b)^{-4}\). The signed original reflection gives
\[
P(b)=\int_0^\infty\!\int_0^1 2(3y+y^3/4)e^{-4s^2}h(y\sqrt Q)\,k_b\,dy\,ds,
\]
and the smoothing term is
\[
-G_+(b)=\int_0^\infty\!\int_0^1(2+3y^2/2)\,[h(1)-h(\sqrt Q)]k_b\,dy\,ds .
\]
Their integrands are nonnegative and increasing in b, with no unweighted smoothing assumption. In the primitive, replacing only k_b by 1 gives the true plateau upper; smoothing at b=1 and b=4 keeps k_b exact.

The adjacent MIXED_EAR_DN_GAUSSIAN_J_FAVORABLE_SPECTRAL_CHANNELS_REPLAY.js gives the explicit directed bounds \(P(\infty)<.495,\ -G_+(1)<.342,\ -G_+(4)<.411\). Single nice −n 19 exact fixed-point run returned 494950139, 341877891, 410486039 over 10^9. Use 512 dyadic s and y cells, no multidimensional spectral scan. On [0,2] or [0,4] respectively bound h with its alternating factorial series and next-term guards, square roots via integer floors/floor+1, and all positive endpoints outward. For P above s=2 use \(e^{-4s²}\le e^{-16}e^{-16(s-2)}\), h≤1, angular weight ≤13/2, giving absolute cost <10^−6. For smoothing above s=4 use \(h(1)-h(\sqrt Q)\le1-\sqrt Q\le d/(2L)\le1/(8s²)\) and \(k_b\le b^4/s^8\). The explicit upper is \(5b^4/(16\cdot9\cdot4^9)\); it is included in the totals. The global smoothing plateau obeys \(-G_h<.502\) directly from the exact formula \(19\pi e^{-1}\int_0^1 e^{q²}dq/64\), using π<3.14160, e^−1<.36788, and the positive Taylor bound \(\int_0^1e^{q²}dq<1.46266\) (sum n≤10 and tail ≤2/11!).

Use actual correlated masses \(\int C<.4679\), \(\int B<.991\), \(\int_0^1 B>.135\) and \(\int_1^4 B>.18\). The first channel is <.495×.4679, and for the second, its upper is
\[
.502(.991)-(.502-.342)(.135)-(.502-.411)(.18).
\]
The positive total is <.6911125<.692. Finally the exact principal positive term already satisfies <.49388487 and the adverse Gaussian product >.020; the adverse minus ray remains nonpositive. This proves the stated upper, with no additional numerical estimate assigned to the negative channels.