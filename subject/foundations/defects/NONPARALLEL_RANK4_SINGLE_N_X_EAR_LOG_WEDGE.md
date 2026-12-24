# A transverse-primitive benchmark: only the x ear is Neumann

Keep the original rank-four graph, orientation, positive anchor A, holomorphic divergences and inward-chain normalization. Set **both x-ear segments Neumann and every other edge Dirichlet**. This is not a uniform, opposite-block, e-only or c-only assignment. The compatible junction profiles are odd in u, even in w. With \(F(u)=\sin(pu), G(w)=\cos(qw)\), unsourced ears, \(P=Ap,Q=Aq\), and every fixed finite \(C>0\), the full period satisfies
\[
\boxed{\quad K(p,q)=-\frac{32\pi^2}{45}\,P\log(1/|P|)
+o_C\!\big(|P|\log(1/|P|)\big),\qquad |Q|\le C|P|,\quad P\to0 .\quad}
\]
In particular \(0<Q<CP\) and sufficiently small \(P>0\) give an open region of strictly negative genuine two-wave amplitudes. No explicit finite onset is claimed. This logarithm is derived from the earlier unsolved transverse u-segment integral, not extrapolated from the c-only assignment with w-segment mixing.

## Exact active corner groups

The labels in the classification table are \((b_0,c_0,e_0,X_0,Y_0,Z_0)=(-,-,-,+,-,-)\). Thus b/S1, e, the y pair, and the z pair vanish. The c singleton and x pair remain, and the sum of atomic terms is \(+2\pi^2 F(A)G(A)/9\). In the c singleton the mixed scalar density is \(V_{+,-,A}\); its tail is \(O(A^2/|u|^3)\) by scaling \(h=u^2 y\) and applying the mean value bound to the plus fold. In detail the rescaled plus fold is bounded by a constant times \((A/|u|)y/(1+y)^{3/2}\) for \(|u|\ge2A\), while the minus fold is bounded. The density is absolutely integrable near the fixed anchors by the prior Laplace estimate. Thus the c term is uniformly \(O(|P|)\) via \(|F(u)|\le |p u|\), as is the atom. No other group can supply a logarithm. Joint cutoff removal follows unchanged from the actual signed affine exhaustion with the stated projected profiles.

## Exact transverse pair tail and its Beta integrals

Write \(K_x=\int F(u)\mathcal E_{A,q}(u)\,du\) for the transverse x pair. The reduced signed formula and orientation were established in NONPARALLEL_RANK4_ALL_UNSOURCED_EAR_LABEL_CLASSIFICATION.md. In conductance order \((b,L,Y,c,e,Z)\), the survivor L is reflected **pointwise**. Its N label gives reflected weight +, hence prefactor \(+2A/\pi\). The remaining y,z,e labels give weights \(\sigma_y\sigma_z\sigma_e\). The real polynomial is
\[
z_Y z_Z[B_u z_e+\sigma_e(A_u-B_u)z_c],\qquad
A_u=2Q_{\rm cond}(Q_{\rm cond}+j)/\Delta^2,\quad
B_u=(-P_{\rm cond}Q_{\rm cond}+j(Q_{\rm cond}-P_{\rm cond}))/\Delta^2.
\]
There is also the denominator \(\Delta\); conductance shapes are \(3/2\) for b,L,c,e, \(1/2\) for Y,Z. As before the image weights are independent of the joint cutoff parameters.

For u positive, rescale \(w=uW\), all conductances by \(u^{-2}\), and set \(\delta=A/u,\ \tau=qu\). Pair density is exactly \(A/u^2\) times a scaled real Gaussian integral \(T(\delta,\tau)\) with extra factor \(\cos(\tau W)\). At \(\delta=0,\tau=0\), \(z_Yz_Z=\sigma_y\sigma_z W\), so their image weights cancel. Fuse b,L,Y (identical squared root residuals) into \(P_{\rm cond}\) with shape \(7/2\) and multiplier \(2\pi/15\); fuse c,Z into \(Q_{\rm cond}\) with shape two and multiplier \(\pi/2\). The e signs give equal integrals after W reflection and inclusion of their sign; y,z independently give two copies each. The net prefactor after the shape multipliers and image counts is \(16\pi/15\) after extracting \(A/u^2\).

Set \(S=Q_{\rm cond}+j,\ x=j/S,\ P_{\rm cond}=Sy,\ \beta=x(1-x)\). With positive e image, the W Gaussian has mean x, variance \(1/(2S)\), and prefactor \(\sqrt{\pi/S}e^{-S(y+\beta)}\). The polynomial moment in it is \(B_u\mathbb E[W]-A_u\mathbb E[W^2]\), equal to
\[
\frac{-x(y+\beta)-(1-x)/S}{S^2(y+\beta)^2}.
\]
The conductance measure in these variables is proportional to \(S^6 y^{5/2}x^{1/2}(1-x)\,dS\,dx\,dy\) before adding the Gaussian and denominator. The S integration gives \(\Gamma(5/2)\) and \(\Gamma(3/2)\) respectively. Both y integrals use \(\int y^{5/2}(y+\beta)^{-9/2}dy=\beta^{-1}\mathrm B(7/2,1)\); the residual x integrals are \(2/3\) and \(4/3\). Thus the signed scalar integral after clearing the common prefactor is
\[
-\sqrt\pi\,\mathrm B(7/2,1)[(2/3)\Gamma(5/2)+(4/3)\Gamma(3/2)]=-\pi/3.
\]
It follows that \(T(0,0)=-16\pi^2/45\). The exact symmetry reflecting u and exchanging b,L while flipping the y and e images makes the transverse pair odd in u, as required. This sign is opposite the preceding c-only w-pair tail.

## Uniformity at the singular conductance corner

We justify continuity of \(T(\delta,\tau)\) at \((0,0)\) and a uniform bound for \(\delta\le1/2\) and all real \(\tau\); this avoids assuming the complex Fourier/Bessel moments remain bounded termwise near the corner. Fuse Y into the rooted-u conductance side with its same sign, and for the rooted-w conductances c,Z put \(\lambda=(Q_+-Q_-)/Q_{\rm cond}\), \(v=1-\lambda^2\). In the direct z-image alternative \(\lambda=1\); otherwise its positive and negative relative fractions have Beta shapes \(3/2,1/2\). In \(S,x,y\) as above the W Gaussian center is \(m=x\sigma_e+(1-x)\delta\lambda\) and variance \(1/(2S)\). Its minimized energy is bounded below by
\[
c S[y+\beta+\delta^2(1-x)v].
\]
Indeed the rooted-u edges have squared residuals at least \((1-\delta)^2\), the inter-junction mean mismatch produces \(S\beta(\sigma_e-\delta\lambda)^2\), and the rooted-w variance produces the last term.

The independent z_Y is bounded. After writing \(W=m+N/\sqrt{2S}\) with normalized Gaussian N, the other linear factors have mean
\[
\bar z_Z=\delta(1-\sigma_z\lambda)+O(x),\qquad
\overline{B_u z_e+\sigma_e(A_u-B_u)z_c}
=\frac{(\sigma_e\delta-1)(y+\beta)+2\sigma_e\delta(1-x)^2(1-\lambda)}
 {S^2(y+\beta)^2}.
\]
Their centered slopes (after the shown denominator is cleared in the second) are bounded, and the second slope has the additional factor \(1-x\). Thus we can bound the exact Gaussian pair of linear factors in absolute value with the same moment expansion and \(|\cos(\tau W)|\le1\).

For \(0<x\le1/2,\ t=x+y\le1\), put \(x=tr\) and \(d=\delta^2v\). After S integration, a term with k centered factors among the two has a dominating kernel \(t(t+d)^{-(5-k)/2}\) times the remaining means, each bounded by \(Ct+C\delta L_i\), where \(L_1=1-\sigma_z\lambda\) and \(L_2=1-\lambda\). The pure t terms are integrable at d=0. For k=0 the only singular error is the product of both \(\delta\)'s: its t integral is bounded by \(C\delta^2L_1L_2/\sqrt d\), of order \(\delta\) uniformly since \(L_1L_2=v\) in the negative z-image and identically zero in the positive one. For k=1 the single \(\delta\) term is at worst \(C\delta(1+|\log d|)\) with integrable Beta average for the negative image; it vanishes identically for the positive image. For k=2 the bare kernel is integrable. This exhibits an integrable zero-\(\delta\) base mass plus errors whose absolute size tends to zero. At \(x\ge1/2\) near one use \(s=1-x\asymp\beta\); the \(y^{5/2}\) measure, the extra factor \(s\) for the centered second slope and its mean \(O(y+s)\) give an integrable uniform majorant. In detail the strongest y integral from k=0 is \(Cs^{-1}\), canceled by the weight s; with the second slope centered it is at worst \(Cs^{-3/2}\) with another s available. At large y all terms decay at least as \(y^{-3/2}\) after Gamma integration. These bounds give dominated convergence on the base mass and vanishing total variation for the errors, hence \(T(\delta,\tau)\to -16\pi^2/45\) jointly at \((0,0)\) and the asserted uniform bound. No uncontrolled interchange at \(\delta=0\) is used.

## Extraction of the full logarithm

Use oddness to integrate over u>0. After rescaling A to one, on \(M\le u\le\epsilon/|p|\) the scaled kernel differs from its exact constant by arbitrarily little if M is large and \(\epsilon\) small, uniformly over \(|q|\le C|p|\): there \(\delta\le1/M\), \(|\tau|\le C\epsilon\). Replacing sine by \(pu\) costs \(O(\epsilon^2|p|)\) on this band, and its integral gives the displayed log coefficient, twice the signed positive-u tail. The bounded-u piece is \(O_M(|p|)\) by the absolute original quotient bound, and the far tail is \(O(|p|/\epsilon)\) by the uniform scaled bound. Keeping M,\(\epsilon\) fixed while p tends to zero and then tightening the approximation gives the boxed uniform law. This is a normalized boundary-period result, not a physical counterterm statement.

## Optional compact quadrature form for the whole transverse primitive

The same exact Gaussian/scale-Bessel method used for the w pair applies before taking this asymptotic. In the u kernel a surviving reflected L is already mandatory. The remaining u ear Y always groups with b or L according to its image sign; the Beta multiplier is \(\mathrm B(3/2,1/2)=\pi/2\) and the joined shape is two. The w ear Z groups with c only in its direct image, supplying the same beta multiplier and shape two; otherwise kept separate, its shape is \(1/2\). Thus there are at most five effective conductances and at most four projective simplex dimensions. In each image channel the Gaussian moment is the three-residual cubic above; its finite reciprocal-scale polynomial has four coefficients, so the radial Bessel rule is identical. This is an exact compact primitive representation with the signed weights of the classification table. It is not being invoked for a numerical certification in the small-wave proof.
