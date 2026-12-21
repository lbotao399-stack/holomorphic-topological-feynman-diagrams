# Actual anchor zero pinches: smooth same-sign cancellation and a genuine restricted opposite pinch

Canonical equal-disk imaginary hyperbolic continuation at \(\alpha_0=\pi/(2a)\), with actual anchor profiles and actual finite angular kernel. Results are local in center and relative orientations. The opposite-pinch result below concerns a specified comparable-radial-gap region of the actual integrand. It does not prove divergence of the unrestricted physical integral, whose complement could cancel.

## 1. Geometry classifies the common-sign condition

At a zero directional cosine \(c_i(x,v)=d\beta_i(v)=0\), move the center by \(X\) using parallel transport for \(v\). Then
\[
 d_x c_i[X]=\nabla^2\beta_i(X,v)=\langle X,v\rangle,
\]
since \(\nabla^2\beta_i=g-d\beta_i\otimes d\beta_i\).
The derivative in the independent site-angle coordinate is \(+1\) or \(-1\).
At a double zero the two anchor gradients are opposite and the angular derivatives are opposite. Such a center lies on the corresponding geodesic between the two ideal anchors. Different sides of the ideal triangle do not meet at a finite center, so if both sites have double zeros, they are for the same anchor pair. There is no three-anchor zero at a single finite-center orientation.

Consequently a common tangent vector in center plus both angle variables gives strictly positive derivatives of all zero cosines in precisely the following local situations: only single zeros; one double and possibly a single at the other site; or two double zeros with coincident site directions. Choose angle derivatives for singles independently, and a center component positive along any double's direction. The same vector works with uniform margin on a small neighborhood. At two opposing double zeros there is no such vector: summing the cosines within each pair gives opposite center derivatives, with each pair's angle derivative canceled. This is the exceptional opposite-pinch geometry.

## 2. Same-sign local distributional cancellation with genuine smooth tests

Suppose the vanishing factors are
\[
 \prod_{j=1}^k(A_j+iS_j c_j)^{-\beta_j},\qquad
 \beta_j>0,\quad A_j>0,\quad S_j\ge s_0>0 .
\]
The real radial parameters \(A_j,S_j\) depend on the radii and imaginary scale, but not on the center/angle variables used below. Use a smooth compact cutoff and absorb other nonzero factors and smooth geometric weights into a smooth test \(f\). If a smooth vector field \(L\) on its support satisfies \(L c_j\ge c_0>0\) for all \(j\), then the integral has a uniformly bounded limit as any or all \(A_j\downarrow0\), even jointly with arbitrary relative rates. More quantitatively it is continuous against every such smooth test and smooth from the nonnegative side in all the \(A_j\) whenever the tests have the corresponding sufficiently many derivatives. The theorem applies to the actual nonlinear cosine functions, not merely their linear models.

Indeed use the Laplace formula for each indicated branch:
\[
 (A_j+iS_j c_j)^{-\beta_j}
 =\Gamma(\beta_j)^{-1}\int_0^\infty
        \tau_j^{\beta_j-1} e^{-A_j\tau_j-iS_j\tau_j c_j}\,d\tau_j .
\]
For \(\Phi=\sum_j S_j\tau_j c_j\), \(L\Phi\ge s_0 c_0\sum_j\tau_j\). All differentiated phases grow at most linearly in that sum. Iterated integration by parts in \(L/(L\Phi)\) on the compact test support therefore bounds the inner phase integral by \(C_N(1+\sum_j\tau_j)^{-N}\), with constants using finitely many derivatives, independent of the \(A_j\). Choose \(N>\sum_j\beta_j\), or larger after radial-regulator differentiation, and use absolute domination in \(\tau\). The branch formula initially holds for positive \(A_j\), so this is an actual complex limit. This theorem requires the amplitude to be smooth on its support and does not silently apply at a simultaneous nonsmooth angular collision.

## 3. Exact opposite linear pinch and canonical exponents

For the same pair of anchors at two opposite near-zero site orientations the linear model has phases \(t\pm c\) and \(-t\pm d\), with transverse center \(t\). For \(\Re Z>0\), \(p,q>0\), \(p+q>1\), the exact beta convolution is
\[
 \int_{\mathbb R}(Z+ic)^{-p}(Z-ic)^{-q}\,dc
  =\frac{2\pi\,\Gamma(p+q-1)}
          {\Gamma(p)\Gamma(q)(2Z)^{p+q-1}} .
\]
Using the same Laplace representation, integrate \(c\) with a Gaussian regulator to obtain the Fourier delta limit, which is integrable at equal small Laplace parameters by \(p+q>1\). Equivalently evaluate for \(Z>0\) and continue holomorphically in its half-plane. After the two orientation integrals, the transverse model has two factors with opposite sign:
\[
 \int_{\mathbb R}(A+it)^{-P}(B-it)^{-Q}\,dt
  =\frac{2\pi\,\Gamma(P+Q-1)}
          {\Gamma(P)\Gamma(Q)(A+B)^{P+Q-1}} ,
\]
for \(P=p_y+q_y-1,\ Q=p_u+q_u-1,\ P+Q>1\). This is a genuine positive pinch, unlike the case with both \(+it\).

For canonical exponents the pairs \((A_0,A_3)\), \((A_3,A_5)\) have radial homogeneity \((A+B)^{-2}\), and \((A_0,A_5)\) has \((A+B)^{-1}\). In the \((A_0,A_3)\) case the separate orientation constants are \(\pi/\sqrt2,\ \pi/(2\sqrt2)\), with \(P=Q=3/2\), and the center constant is 8. Thus the complete linear model integral is
\[
       \frac{2\pi^2}{(A+B)^2}.
\]

## 4. Stability for the real actual opposing patch with comparable gaps

Here is a restricted actual logarithmic divergence, not merely a linear countermodel. Fix a compact nonempty segment of the geodesic joining \(A_0,A_3\), and the two labeled opposing orientation patches \(v_y\simeq N,\ v_u\simeq-N\), where \(N\) is normal to that geodesic. Take nonnegative compact cutoff equal to one close to the opposing zero locus over a nonempty subsegment. The third anchor cosine does not vanish there, since its unit Busemann gradient cannot be parallel to those of both opposite anchors at a finite point; shrink the compact patch to keep it separated. Put
\(A=\cos(\alpha r_y),B=\cos(\alpha r_u)>0\) for \(\alpha\uparrow\alpha_0\), \(E=A+B\), and restrict to the comparable region \(A/E\in[1/3,2/3]\).

Use \(\ell\) along the geodesic and the signed scalar \(s\) determining the two gradient components in a smooth frame \((N,e)\):
\[
 \nabla\beta_0=sN+\sqrt{1-s^2}\,e,\qquad
 \nabla\beta_3=sN-\sqrt{1-s^2}\,e .
\]
The exact geometry of unit gradients gives this orthogonal decomposition, and \(\partial_{\rm normal}s=1\) on the geodesic by the Hessian identity. It is therefore an admissible transverse coordinate, with center area Jacobian one at \(s=0\) if \(\ell\) is arclength. For angular displacements \(\eta,\zeta\) near \(+N,-N\), the exact site cosines are
\[
 s\cos\eta\ \pm\sqrt{1-s^2}\sin\eta,\qquad
 -s\cos\zeta\ \pm\sqrt{1-s^2}\sin\zeta .
\]
Rescaling \((s,\eta,\zeta)=E(t,c,d)\) gives precisely the linear pinch above. The sine prefactors \(S_y,S_u\) of the complex denominators tend to one. The remaining third-anchor factors are smooth on the patch, and the exact finite angular kernel is continuous at this incoming diametral corner with value
\[
           (2/\pi)\log\pi+i .
\]
This follows from the earlier joint corner expansion: \(D\to0\), the even log multiplier tends \(2/\pi\), the odd log tends zero, and \(\log T\to\log\pi+i\pi/2\). Its boundedness suffices here; no smooth jet of that angular kernel at coincidence is assumed.

For a full domination check, in the scaled \(y\) angle the two real phases have the form
\(t\cos(Ec)\pm\sqrt{1-s^2}\sin(Ec)/E\), and similarly with \(-t,d\) at \(u\). In a fixed sufficiently small original patch, each derivative in the scaled angle is bounded away from zero in modulus (the extra derivative term is bounded by \(|s\sin(Ec)|\)). Their sum in absolute scale is at least a fixed multiple of \(|t|\). With comparable real gaps each complex denominator's modulus is uniformly comparable to \(1+\) absolute phase. For \(|c|\lesssim |t|\), at least one phase is \(\gtrsim |t|\), and the other can be integrated using its bounded Jacobian. For \(|c|\gg |t|\) both phases are \(\gtrsim |c|\), so the large-angle tail is elementary. Thus the conditional absolute \(y\)-angle integral is \(O((1+|t|)^{-1}(1+\log(2+|t|)))\), and the \(u\)-angle integral is \(O((1+|t|)^{-1/2})\), from exponents \((3/2,1)\) and \((1/2,2)\) respectively. Their product is integrable over \(t\), uniformly under all comparable scaled gaps. With bounded \(t\), both angle tails are uniformly integrable by total exponent \(5/2>1\). This establishes tightness needed for dominated convergence in scaled charts, uniformly on the gap-ratio interval and compact center segment.

The limiting unscaled center-angle integral is therefore
\[
 \frac{2\pi^2}{E^2}\left[(2/\pi)\log\pi+i\right]{\cal M}
             +o(E^{-2}),
\]
uniformly in the comparable ratio, where \({\cal M}>0\) is the chosen nonzero compact geodesic integral of the positive diagonal real site weights, the cutoff, and the inverse square of the remaining anchor cosine. In fact the third-anchor exponents at \(y,u\) are both one, and their opposite imaginary factors multiply to this inverse square, with no phase. The other opposing orientation gives the same sign if included. The uniform limit holds also for \(E\) down to its admissible scale \(E\gtrsim\cos(\alpha a)\): as \(E\to0\), the admissible \(\alpha\) necessarily tends to \(\alpha_0\), and the local scaled proof holds uniformly.

For the unnormalized product of actual hyperbolic area elements, the radial change to \(A,B\) has exactly unit Jacobian at imaginary dilation: each \(\delta\sinh(\delta r)dr=-\alpha\sin(\alpha r)dr=dA\) with oriented radial variable, and the product has the usual positive measure on the increasing gap ranges. Now \(dA\,dB=E\,dE\,d(A/E)\), and the comparable wedge starts at \(E\asymp\cos(\alpha a)\) with a uniformly bounded factor. Thus its integrated contribution is
\[
 \frac{2\pi^2}{3}\left[(2/\pi)\log\pi+i\right]{\cal M}
             \log\frac1{\cos(\alpha a)}
       +o\!\left(\log\frac1{\cos(\alpha a)}\right)
\]
before the overall conventional physical factor \(128\sqrt\pi\), if that factor is included. The logarithm is a genuine restricted complex divergence, not merely an absolute divergence. The use of a radially comparable wedge is part of the conclusion; neither extreme gap-ratio sectors nor different center/angle patches have been shown not to cancel it. In particular this does not assert divergence or a unique continuation prescription for the full uncut physical integral.

