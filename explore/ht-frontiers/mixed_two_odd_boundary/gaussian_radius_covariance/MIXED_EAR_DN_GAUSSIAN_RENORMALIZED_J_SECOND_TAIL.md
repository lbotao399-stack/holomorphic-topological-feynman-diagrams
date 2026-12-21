# Second exact native tail term and an explicit error budget for Gaussian J

Use the fixed Gaussian \(a=-1\), normalized native density \(f_w(b)\), and renormalized finite-part integrand
\(j(b)=\left.\partial_wf_w(b)\right|_1+cH_1K_0\,\mathbf1_{b\ge1}/b\)
from MIXED_EAR_DN_GAUSSIAN_MINUS_ONE_EXACT_RENORMALIZED_EQUALITY_SLOPE.md. Here \(b\) is the passive shape coordinate, \(c=4/(5\sqrt\pi), H_1=(5/4)h(1), K_0=5\pi/16\). There is a second explicit power subtraction:
\[
j(b)= c Q_\infty b^{-3/2}+\text{controlled remainder},\qquad
Q_\infty=(U_0^-)'(1)-U_0^-(1)-G_h,
\qquad
G_h=-\frac{19\pi}{64 e}\int_0^1 e^{q^2}dq.
\]
The remaining two plateau scalars are genuine physical minus-ray integrals, given below. This is a scalar error-budget result for equality's renormalized slope, not a sign of the total derivative on a practical finite-width band.

## Better mixed passive tail from the exact independent tilt

Use the old native inverse-conductance tilt coordinates of MIXED_EAR_DN_OLD_SHAPE_UNITY_TILT_FACTORIZATION.md. Under the tilt \(Y,p,q,j\) are independent with laws \(\mathrm{Beta}(7/2,3/2),\mathrm{Beta}(3/2,1/2),\mathrm{Beta}(1/2,1),\mathrm{Beta}(3/2,1)\). Conditionally \(U\) is uniform on \([U_L,H]\), \(U_L=j(1-q)(1-p)\), \(H-U_L=p+jq(1-p)\ge p\), native reweighting is \(2U\), and \(V=YU\). The physical pin argument is still correlated with the rate; only its absolute multiplier \(|\Phi|\le1\) is used for this bound. After angle fairness the native low-rate mixed contribution is bounded by
\[
E\frac1{H-U_L}\int_{U_L}^H U e^{-4bYU}\,dU
\le b^{-2-\eta}\frac{\Gamma(2+\eta)}{4^{2+\eta}}\,
E[Y^{-2-\eta}]\,E[j^{-\eta}]\,E[(1-q)^{-\eta}]\,E[p^{-1}(1-p)^{-\eta}].
\]
This follows by \(t=bU\), then bounding the lower-threshold tail by \((bU_L)^{-\eta}\int_0^\infty t^{1+\eta}e^{-4Yt}dt\). For \(\eta=1/4\) the elementary factor bounds are respectively \(<.06,<6,=6/5,<1.3,<5\), hence the product is \(<3\). For example the \(p\)-factor is \(B(1/2,1/4)/B(3/2,1/2)\), bounded by splitting at \(1/2\); \(q\) uses Cauchy–Schwarz between \(B(1/2,1/2)\) and \(B(1/2,1)\); \(Y\) uses \(B(5/4,3/2)\le B(1,3/2)=2/3\); Gamma uses log-convexity between 2 and 3. No new moment table or fit is needed. The other fair ray is \(\le1.2 b^{-5/2}\) by the exact mixed endpoint CDF bound. At fixed shape coordinate \(b\), differentiating the physical Wick multiplier costs \(|x\Phi'(x)|/w\le.61/.9\); at equality use .61. The active shape differs from \(c b^{-3/2}\) by at most \(.425 b^{-5/2}\) for \(b\ge1\), from its Beta tangent lower and opposite endpoint upper. Consequently at equality
\[
|\mathcal B_1(b)-c b^{-3/2}|\le5 b^{-9/4},\qquad |\partial_w\mathcal B_1(b)|\le3 b^{-9/4}.
\]
This improves the renormalized derivative tail budget from an unknown \(b^{-3/2}\) mixed contamination to a separately controllable \(b^{-7/4}\) remainder.

## The exact ear constant

At equality use the true minus primitive after its ray phase, with \(F_\theta=1/2+\theta\), \(I_-(w,L)=\int F_\theta^3\bar h_L(1-\theta-w\theta)d\theta\). With the sign convention of the finite-part note,
\[
(U_0^-)'(1)-U_0^-(1)
=\int_0^\infty \frac{e^{-4L}}{\sqrt L}
  [(-1-8L)I_-(1,L)+2\,\partial_w I_-(1,L)]\,dL .
\]
Both terms are absolute and \(\partial_w I_-=-\int \theta F_\theta^3\bar H_L(1-2\theta)d\theta\). The positive-ray smoothing correction is
\[
G_h=\int_0^1F_\theta^3 \int_0^\infty
 \frac{h(\sqrt{L/(L+d)})-h(1)}{\sqrt L}\,dL\,d\theta .
\]
Scale \(L=dt\) and write the difference of primitives as minus the integral of \(e^{-p^2}\) between \(\sqrt{t/(1+t)}\) and 1. Fubini in its positive magnitude gives the radial scalar \(-2\int_0^1 p e^{-p^2}/\sqrt{1-p^2}\,dp=-2e^{-1}\int_0^1 e^{q^2}dq\). The exact Gaussian angular weight is \(\int F_\theta^3\sqrt{d}\,d\theta=19\pi/128\), giving the displayed scalar. Thus the second coefficient is not an unspecified matching constant.

## A concrete residual budget

Write \(Q(b)=\dot U_1(b)-U_1(b)+H_1K_0\sqrt b\), with dot always the fixed-native-\(b\) observation derivative. Direct positive ear/absolute estimates give
\[
|U_1|\le12,\qquad |Q_\infty|\le22,\qquad
|Q(b)-Q_\infty|\le44\,b^{-1/2}+15\,b^{-1}\quad (b\ge1).
\]
Here are checks of the scale and constants. At equality \(D_s\le (3/2)^4 L^{-1/2}<6L^{-1/2}\), so its weighted radial kernel has integral \(\le6 B(1/2,9/2)b^{-1/2}<5.2 b^{-1/2}\) (use actual \((3/2)^4\) or \(6\cdot35\pi/128<5.2\)). Its derivative at fixed \(b\) combines rational relative derivative of magnitude at most 4, Gaussian mean derivative of magnitude at most 2 per Gaussian, and the minus phase derivative \(4L e^{-4L}\le1\); no common attenuation derivative remains at fixed \(b\). Thus subtracting its value costs less than \(42 b^{-1/2}\) in total. For the minus Gaussian ear use \(|P_{-,s}|\le(27/4)e^{-4L}/\sqrt L\) and \(|\dot P_{-,s}|\le(27/8)(3+8L)e^{-4L}/\sqrt L\). The changes from the infinite-\(b\) scale weight are bounded by \(4L/b\) for both the value and the necessary differentiated rational weight. Integrating those \(L\)-weighted caps gives a total \(<15/b\). The same integrals without the \(L\) factors, with the smoothing scalar, give \(|Q_\infty|<22\) and \(|U_1|<12\). Finally the plus smoothing approach to \(G_h\) costs at most \((5/32)\int L^{-3/2}\min(1,4L/b)dL=(5/4)b^{-1/2}\), from \(|\bar h_L(1)-h(1)|\le d/(2L)\le1/(8L)\). These checks use the w=1 fixed-b derivative, not an asymptotic derivative.

Now the exact residual density is bounded by
\[
\left|j(b)-cQ_\infty b^{-3/2}\right|
\le 6.25\,b^{-7/4}+146\,b^{-9/4}+220\,b^{-11/4}+75\,b^{-13/4}
  +20\,b^{-2}+7\,b^{-5/2}.
\]
Indeed \(j=\partial_w\mathcal B_1\,U_1+\mathcal B_1 Q-H_1K_0\sqrt b(\mathcal B_1-c b^{-3/2})\). Use \(H_1K_0<1.25,\ c<.452\) and the explicit weight/envelope bounds above. The tail integral from \(B\) differs from \(2cQ_\infty/\sqrt B\) by at most the integrated six powers. In particular for \(B=1024\) this conservative absolute budget is below \(0.087\) in the normalized \(\mathcal A\) slope units (the exact expression is \(25/(3B^{3/4})+584/(5B^{5/4})+880/(7B^{7/4})+100/(3B^{9/4})+20/B+14/(3B^{3/2})\)). This is now an explicit feasible-error precondition for a future compact signed integral, not an evaluated finite slope or derivative sign. A practical finite-width proof additionally needs finite-\(w\) remainder control; no root uniqueness is implied.
