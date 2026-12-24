# An explicit convex endcap of the actual fixed Gaussian scaled amplitude

Same signed physical a=-1 and \(\mathcal A=(96\sqrt\pi/5)xF_H\), \(F_{\rm obs}=w^2\mathcal A\). New result: \(F_{\rm obs}''(w)>0\) on \(0<w\le1/32000\), by exact analytic error bounds from the original pinned source and angular ear. This is a true convexity statement for the unsubtracted response, not a grid inference or a middle-chart count. Use notations and first-derivative budgets in [ENDCAP_SMALL.md](ENDCAP_SMALL.md); fixed rescaled z width derivatives throughout. The separate negative shoulder receipt is [SHOULDER_09.md](SHOULDER_09.md).

For the genuine pin \(\Phi(p)=\mathbb E(1-e^{-pT})\), add \(H_2(p)=p^2\Phi''(p)=-\mathbb E[(pT)^2e^{-pT}]\). Its untempered BetaPrime tail gives \(-\sqrt p/\sqrt\pi\) and error ≤4p by the same density comparison as for \(\Phi,p\Phi'\): \(x^2e^{-x}\le x\). In the zero-mode second width derivative of \(R_0(w^2z)\), denominator \(w^2\) multiplies \(2Q_0+4H_{2,0}\); their pure square-root leading terms cancel exactly. The two pin errors contribute ≤24z, using moment \(\int X\rho_0\le1\), so after differentiating \(e^{-2wz}\) the whole zero-mode second derivative is bounded by \(24z+4\eta z^{3/2}+4w\eta z^{5/2}\).

For modes n=2j≥2, with \(\lambda=2wz\), the Poisson weight second derivative is \(\gamma_n[n(n-1)-2n\lambda+\lambda^2]/w^2\). By exact ordinary Poisson falling factorial moments, its absolute sum is ≤\((\lambda^2+2\lambda^3+\lambda^4/2)/w^2\). The weight–pin cross term is bounded by \((4\lambda^2+2\lambda^3)/w^2\) from \(|R_j'|\le2/w\). Pure pin term adds \(3\lambda^2/w^2\) because \(|2Q_j+4H_{2,j}|\le6\). Use \(w\le1/4\), \(\eta<1.2\), and angular pin masses ≤1. Collecting the zero and higher modes via \(z^{3/2}\le z+z^2\), \(z^{5/2}\le z^2+z^3\) yields
\[
 |B''|\le29z+38.2z^2+9.2z^3+.5z^4 .
\]

The angular D and P unattenuated second width derivatives are bounded respectively by \(36+48L+48L^2\) and \(36+80L+88L^2\): Gaussian second mean derivative ≤6, primitive second mean derivative ≤2, Gaussian ray coefficients include one half, true reflected damping \(e^{-4wL}\), and primitive linear coefficient at most \(1+w\le5/4\). These envelopes follow directly from the exact formulas with masses \(\int F^4/\sqrt d<6,\ \int F^3/\sqrt d<4.4\). Including the active \(e^{-(1-w)^2L}\), whose derivative factors have absolute bounds \(2L\) and \(2L+4L^2\), gives \(e^{-9L/16}(36+108L+120L^2)\) and \(e^{-9L/16}(36+170L+212L^2)\). Since \(Le^{-9L/16}<1,\ L^2 e^{-9L/16}<2\), exact radial masses \(1/4,z/3\) give \(|U''|\le96+210z\). Consequently, for the same passive exponential and \(W\) as before,
\[
 |W''|\le e^{-z/2}(96+249z+92z^2+12z^3).
\]
The differentiated physical integral is justified by these integrable bounds and the prior first moment bounds; no unjustified derivative of a remainder is used.

For \(w\le1/25000\), bound \(|B''W|+2|B'W'|+|BW''|\) by \(e^{-z/2}\) times the polynomial with ascending coefficients \((21.604608,120.32592,213.951568,142.840852,28.360496,1.50072)\). This follows by multiplying the current B″ bound by \(1.5+3z\), twice the prior \(B'\) upper \(1.2(1+z)+(13z+13z^2+z^3)/25000\) by \(9+23z+6z^2\), and prior B upper \([1.2(1+z)+.5z^2]/25000\) by the W″ envelope polynomial. The exact moment sum against \(e^{-z/2}\) is \(50966.850304<51000\). Therefore the previous \(\mathcal A'\ge c_L-13532.4w\), its integrated bound \(\mathcal A\ge c_Lw-6766.2w^2\), and \(\mathcal A''\ge-51000\) imply
\[
 F_{\rm obs}''=2\mathcal A+4w\mathcal A'+w^2\mathcal A''\ge w(6c_L-118662w)>0
 \quad (0<w\le1/32000),
\]
since \(c_L>.6355\) and \(118662/32000<3.813\). No numerical kernel computation, grid, or GitHub write.
