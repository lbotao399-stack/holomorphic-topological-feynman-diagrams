# Two correctly normalized finite slope constants and a controlled equality rate

Fix the original compensated DN physical Gaussian \(H=e^{-p^2}\), signed source \(a=-1\) (not tuned), and \(\mathcal A=(96\sqrt\pi/5)xF_H\). This is separate from the positive cutoff-convention J. Put \(\delta=w-1=\sigma s\), \(s>0\), \(\sigma=\pm1\), \(k=cH_1K_0=(5\sqrt\pi/16)h(1)>0\), and \(P_\infty=-U_0^-(1)>0\). The established limit constants in physical orientation are
\[
C_\sigma=J+\sigma\frac85 P_\infty+k\left(\gamma_{\rm Euler}+2\log2-\frac{37}{30}+2\right),\qquad
\mathcal A'(1+\sigma s)=-2k\log(1/s)+C_\sigma+O(s^{1/3}) .
\]
In particular \( .326<C_{-}<1.218\), \(1.687<C_{+}<2.579\), and \(C_+-C_-=(16/5)P_\infty\). To convert the expansion of the physical \(xF_H\) multiply the entire equation by \(5/(96\sqrt\pi)\); its negative logarithmic coefficient is then exactly \(-25h(1)/768\). These finite constants are not the finite part J.

## Independent normalization and opposite signs

On b≥1 use the same exact separated tail densities as MIXED_EAR_DN_GAUSSIAN_MINUS_ONE_UNIFORM_DERIVATIVE_TAIL_SUBTRACTION.md. Define \(\alpha=\delta^2/w\), \(\rho=\sqrt\alpha=s/\sqrt w\), so \(\rho'=\sigma w^{-1/2}-s/(2w^{3/2})\). The physical minus principal is \(c[U_0^-(w)/w]Q_1(\alpha,1)\). Direct differentiation of the known incomplete-Gamma formula gives \(Q_1=2-2\sqrt\pi\rho+O(\rho^2)\), \(dQ_1/dw=-2\sqrt\pi\rho'+O(s)\). The \([U_0^-/w]'\) contribution \(2c[U_0^-/w]'(1)\) is already present in J: at each fixed b the cutoff derivative is zero at equality and integration of \(b^{-3/2}\) from 1 gives 2. The genuinely nonuniform constant is \(-2\sigma\sqrt\pi c\,U_0^-(1)=+\sigma(8/5)P_\infty\).

The physical plus primitive changes sign and is \(-\sigma c[H_+(w)/w]Q_2(\alpha,1)\), not the same sign on the two sides. The scalar subtraction is \(Q_2=\rho K_0[-2\log\rho-\gamma-m]+O(\rho^3)\), with \(m=\psi(4)-\psi(7/2)=2\log2-37/30\) by the elementary Beta log moment. The separate differentiated bound in the tail note justifies \(\partial_\rho Q_2=K_0[-2\log\rho-\gamma-m-2]+O(\rho^2)\), not differentiation of an uncontrolled o(1). Multiplying \(-\sigma\rho'\) cancels the side sign and gives the same negative logarithm and positive \(k(\gamma+m+2)\) on both sides, with scalar error \(O(s\log(1/s))\). At fixed b the precise equality derivative of the plus principal density is \(-k/b\) (use its signed original primitive form), so removing it creates exactly the +k/b correction in J and no new finite term. If the artificial b cutoff 1 is moved to A, J changes by −k log A and the plus-tail finite constant changes by +k log A; the recombined \(C_\sigma\) are unchanged.

For the numerical intervals use independently verified \(0.0095<J<.645\), \(.3554<P_\infty<.495\), \(.409<k<.414\) and \(2.712<\gamma+2\log2-37/30+2<2.755\). The first P bound is from the directed P(2) lower and monotonicity in MIXED_EAR_DN_GAUSSIAN_J_ACTUAL_POSITIVITY_MANIFEST.md; the other is the true plateau upper in MIXED_EAR_DN_GAUSSIAN_J_FAVORABLE_SPECTRAL_CHANNELS.md.

## Fixed-b second derivative and uniform cube-root convergence

Let \(g_w=f_w-\mathbf1_{b\ge1} f_w^{\rm principal}\) subtract the two exact density terms above, not merely their asymptotics. For all \(|w-1|\le .1\) it obeys
\[
|\partial_w^2 g_w(b)|\le C b^{-1/2}\quad(0<b<1),\qquad
|\partial_w^2 g_w(b)|\le C\quad(b\ge1).
\]
To justify, at fixed b the actual shape and its first two width derivatives have size \(\le C b^{-3/2}\) for b≥1, since the active is static, the mixed fair CDF bound is \(O(b^{-2})\), and \(\Phi,z\Phi',z^2\Phi''\) are bounded. All three are uniformly bounded for b≤1. The exact ear (and the principal reference ear) satisfies for b≥1 \(U=O(1),U'=O(\sqrt b),U''=O(b^{3/2})\); for b≤1 all three are \(O(b^{-1/2})\). For the proof keep \(v=b/w\) in the original radial rational powers—both relative derivatives are bounded. Gaussian angular derivatives are bounded by \(C/\sqrt L\) through order two, and derivatives of the genuine minus phase keep an exponential times at most a quadratic polynomial in L. For the common attenuation use \(|\partial_w e^{-\delta^2L}|\le C\sqrt L\) and \(|\partial_w^2 e^{-\delta^2L}|\le C L\). Each resulting moment against \(K_D\) or \(K_P\) is finite; for the worst plus second derivative it is \(\int (1+L/v)^{-4}L^{1/2}dL=O(b^{3/2})\). For the first plus derivative the key explicit signed factor \(-\delta\) makes \(\delta^2L e^{-\delta^2 L}\) bounded, so the moment is only \(O(\sqrt b)\). The reference plus ear can be written at fixed b as that same signed integral with h(\mu_+) replacing the smoothed h, hence is twice differentiable across equality there. Reference minus is the smooth plateau.

Finally \(w^{-1}e^{-\alpha b}\) has first and second derivative bounded by \(C(1+\sqrt b)\) and \(C(1+b)\): \(\alpha'\) is O(s), \(\alpha''\) bounded, and use \(\alpha\ge(10/11)s^2\) on both sides. Combining with the shape and ear bounds gives the asserted second derivative envelopes. The earlier exact residual-tail estimate \(|\int_B^\infty \partial_w g_w\,db|\le C B^{-1/2}\) holds on both sides and at equality; its proof replaces \(\alpha\ge s^2\) on the left with the uniform \((10/11)s^2\), with no sign change. Thus the difference of residual derivatives integrated up to B is at most \(Cs(1+B)\), and the two remaining tails cost \(C B^{-1/2}\). Choose \(B=s^{-2/3}\), giving \(O(s^{1/3})\); the explicit scalar derivative error O(s log(1/s)) is smaller. This is an analytic rate, not an explicit practical onset: constants are not optimized or assigned numerical C here.

Consequently the **log-subtracted** actual normalized derivatives are positive in a sufficiently small punctured neighborhood on both sides, while the actual unremoved derivatives are negative there since the logarithm diverges negatively. This is local existence of two actual finite-width sign neighborhoods, not a new quantitative interval or root count. The older independent astronomically narrow explicit negative-slope collar remains the only numerical onset among these statements. Integrating the controlled derivative also gives
\[
\mathcal A(1+\sigma s)-\mathcal A(1)
=\sigma\{-2k s\log(1/s)+(C_\sigma-2k)s+O(s^{4/3})\},
\]
with the same signed physical orientation and no finite-width extrapolation.
The numerical finite constants use the [independently replayed (J) bounds](MIXED_EAR_DN_GAUSSIAN_J_ACTUAL_POSITIVITY_MANIFEST.md) and the actual primitive plateau certificate in this directory. The separate [exact principal-tail note](MIXED_EAR_DN_GAUSSIAN_MINUS_ONE_UNIFORM_DERIVATIVE_TAIL_SUBTRACTION.md) gives the native residual derivative estimate.
