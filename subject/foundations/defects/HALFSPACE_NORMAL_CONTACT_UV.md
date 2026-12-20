# The diagonal mixed derivative of the normal two-edge kernel

This strengthens the [normal Fourier path calculation](HALFSPACE_FOURIER_PATH_UV.md) at its excluded coincident normal endpoints, in the specific two-edge, one-real-dimensional geometry. It constructs a cutoff-limit **distribution of the differentiated reduced kernel**. It is not a statement about a physical boundary counterterm, a renormalized composite operator, or an endpoint corner.

Take a forward two-edge path in the half-line with real fixed endpoint heights \(A,B>0\), one integrated real vertex, and projected factor \(\cos(2\kappa u)\) with \(\kappa\in\mathbb R\). Use uniform image sign \(\eta\) and inward UV Schwinger faces as in the image theorem. Write \(C_\kappa(u)=\cos(2\kappa u)\). The two cutoff limits are locally uniform even at \(A=B\), and at fixed upper cutoff the UV limit is
\[
K_{\eta,L}(A,B)=\sqrt\pi\,[h_L(A-B)+\eta h_L(A+B)]\,[C_\kappa(A)-C_\kappa(B)],
\qquad
h_L(R)=\operatorname{sgn}R-\operatorname{erf}(R/\sqrt L).
\tag{1}
\]
At \(L=\infty\) replace \(h_L\) by \(\operatorname{sgn}\). The product in (1) is continuous at \(A=B\); its singular mixed derivative as a distribution is
\[
 4\kappa\sqrt\pi\,\sin(2\kappa A)\,\delta(A-B).
\tag{2}
\]
At finite \(L\) there is an additional smooth mixed derivative determined by the error-function and image terms of (1). At infinite \(L\), (2) is the **entire** mixed derivative on the open quadrant. The sign \(\eta\) does not enter the diagonal term.

## Uniform UV proof without a separated-endpoint majorant

The two real image displacements after unfolding and switching are \(R=A-B\) and \(R=A+B\). In either channel average the two source signs \(\pm\kappa\) after using the ordinary whole-line Gaussian. It is sufficient to treat one signed \(\kappa\). Use \(s=t_1+t_2,\ p=t_1/s\). The one-form is
\[
 e^{-R^2/s-\kappa^2 s p(1-p)+2i\kappa(A-Rp)}
       (R\,ds/s^{3/2}-i\kappa\sqrt{s}\,dp).
\]
The lower path runs from \(p\) near 1 to \(p\) near 0. On its two arms \(s=\varepsilon/\min(p,1-p)\). The angular term is uniformly \(O(|\kappa|\sqrt\varepsilon)\) by integrating the absolute bound \(|\kappa|\sqrt{\varepsilon/\min(p,1-p)}\). With \(s\in[2\varepsilon,L+\varepsilon]\), the remaining radial part is
\[
R\,e^{2i\kappa A}\int_{2\varepsilon}^{L+\varepsilon}
  e^{-R^2/s-\kappa^2\varepsilon(1-\varepsilon/s)}
  [e^{-2i\kappa R\varepsilon/s}-e^{-2i\kappa R(1-\varepsilon/s)}]\,
  \frac{ds}{s^{3/2}} .
\]
Replace the bracket by \(1-e^{-2i\kappa R}\) and the variance factor by one. The bracket error is bounded by \(4|\kappa R|\varepsilon/s\); multiplying by the prefactor and using \(R^2e^{-R^2/s}\le s/e\) proves \(O(|\kappa|\sqrt\varepsilon)\). The variance error is \(O(\kappa^2\varepsilon)\) since \(|R|\int_0^\infty e^{-R^2/s}s^{-3/2}ds=\sqrt\pi\) for \(R\ne0\). The omitted interval \(0<s<2\varepsilon\) contributes \(O(|\kappa|\sqrt\varepsilon)\), because \(|1-e^{-2i\kappa R}|\le2|\kappa R|\) and \(|R|\operatorname{erfc}(|R|/\sqrt{2\varepsilon})\) is uniformly \(O(\sqrt\varepsilon)\). The extra upper interval has error \(O(\varepsilon)\) on compact data for fixed \(L>0\). All bounds extend to \(R=0\). This proves locally uniform convergence at rate \(O(\sqrt\varepsilon)\). The limit integral equals
\(\sqrt\pi\,h_L(R)[e^{2i\kappa A}-e^{2i\kappa(A-R)}]\).
Average the source signs; \(A-R=B\) in the direct channel and \(A-R=-B\) in the reflected channel, giving (1). At \(R=0\) the radial part is exactly zero before the limit; away from the reflected corner the direct diagonal term alone has leading size \(-2\sqrt2\,\kappa\sin(2\kappa A)\sqrt\varepsilon\) after sign averaging, obtained by integrating the angular term divided by \(\sqrt\varepsilon\). The reflected channel on the diagonal is \(O(\varepsilon)\) on compact positive heights by the same formula, using its separation \(A+B>0\).

## Distributional mixed derivative

Since cutoff convergence is locally uniform, all derivatives of these scalar kernels converge in the sense of distributions. In the open quadrant the image term and the error-function term are smooth. For the remaining sign term,
\[
\partial_A\big((C_\kappa(A)-C_\kappa(B))\operatorname{sgn}(A-B)\big)
=C_\kappa'(A)\operatorname{sgn}(A-B)
\]
because the coefficient of the provisional delta vanishes. The derivative in \(B\) is \(-2C_\kappa'(A)\delta(A-B)\), giving (2). At \(L=\infty\), \(\operatorname{sgn}(A+B)=1\) throughout the open quadrant and the image term's mixed derivative is zero. No assertion about extensions to \(A=B=0\) or subtraction by explicit local counterterms is made.

## Replay

Run: python -B subject/foundations/defects/check_halfspace_normal_contact_uv.py

The test integrates the four literal image patterns and lower-time Gaussian cofactors, including exactly equal heights and a \(\sqrt\varepsilon\)-shrinking collar. It separately integrates the limiting scalar kernel against derivatives of compactly supported product tests, comparing both image choices to the diagonal delta coefficient.
