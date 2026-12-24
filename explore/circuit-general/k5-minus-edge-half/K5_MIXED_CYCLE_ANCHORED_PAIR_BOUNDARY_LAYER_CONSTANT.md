# Explicit anchored-pair cutoff coefficient

For the full original mixed spherical norm \(S\) and the positive cube cutoff \(S_K\) at degree \(K\), the leading continuum remainder is
\[
 S-S_K=\frac{1}{384\pi K}+O(K^{-5/4}).
\]
Thus in physical \(P+Q=4\sqrt\pi(1+\pi^2/6)+256\pi^{3/2}S\) units the leading tail is \(2\sqrt\pi/(3K)\). This is not a finite-\(K\) enclosure because the error constant is not made small and numerical.

**Localization.** The only gap-two MST prefix component involving a selected moving edge is the pair of exponent-three sites \(x,y\) at anchor \(A_0\), whose mutual edge has exponent two. Every other selected edge has a gap at least three once its endpoints connect. The spanning-tree dyadic proof therefore gives weighted chord sublevel \(O(t^{5/2})\) for either other edge, leading to \(O(K^{-5/4})\) cutoff loss. For the exceptional edge outside a fixed cap where both sites approach \(A_0\), the same bound holds: the potentially critical rank-two component forces its second tree length to be at least half the cap radius, and hence its dyadic increment is bounded. All unbounded increments have the necessary strict spare gap. The geometric weight-two edge has exact relative tail \(z_{xy}^{K+1}=(1-|x-y|^2/4)^{K+1}\). Product telescoping limits the difference between the full loss and this edge-only loss by the other two edge losses.

**Exact matching mass.** Let \(A_3=-A_0\), \(A_5\perp A_0\). At \(x=y=A_0\), pair factors from anchors 3 and 5 give \(2^{-3}(\sqrt2)^{-4}=2^{-5}\). The third site has merged factors
\[
 \chi(u)=|u-A_0|^{-4}|u-A_3|^{-4}|u-A_5|^{-2}.
\]
Its normalized \(S^5\) mass is exactly \(\pi/32\). Send \(A_5\) to infinity by stereographic projection; \(A_0,A_3\) become opposite vectors of norm 1. The chord conformal factors cancel the stereographic weight, leaving \((2\pi^3)^{-1}\int_{\mathbb R^5}|v-y_0|^{-4}|v-y_3|^{-4}dv\). The Riesz convolution (positive Schwinger/Gamma integral) equals \(\pi^4/(2|y_0-y_3|^3)=\pi^4/16\).

**Exact pair mass.** Each tangent measure at \(A_0\) is \(\pi^{-3}d^5u\) to leading order. Scale both tangent positions by \(K^{-1/2}\). The volume and singular weights \(3+3+2\) give \(K^{-5}K^4=K^{-1}\), with limiting geometric tail \(e^{-|X-Y|^2/4}\). The local pair integral evaluates as
\[
 I=\int_{\mathbb R^{10}}\frac{e^{-|X-Y|^2/4}}{|X|^3|Y|^3|X-Y|^2}\,dX\,dY
 =\frac{64\pi^4}{3}.
\]
Indeed \(\int_{\mathbb R^5}|X|^{-3}|X-Q|^{-3}\,dX=4\pi^2/|Q|\) by the same Riesz identity; then the radial factor in \(Q\) is \(16\pi^2/3\). Multiplying the actual factors \(1/8\) (fixed anchors), \(2^{-5}\), \(\pi^{-6}\), \(\pi/32\), and \(I\), gives \(1/(384\pi)\).

**Error.** The third-site amplitude at a pair \((x,y)\) is locally Hölder \(1/2\) toward \((A_0,A_0)\). For \(\eta=\max(d(x,A_0),d(y,A_0))\), on the \(O(\eta)\) cap apply Hölder powers \(4,2,4\) to the three singular factors with exponents \(1,2,1\); the resulting chord-four ball integrals are \(O(\eta)\) uniformly in their centers. Off that cap the mean value perturbation is \(O(\eta|u-A_0|^{-5})\), integrating to \(O(\eta|\log\eta|)\); neighborhoods of the other anchors have integrable fixed factors and smooth pair perturbation. Thus the scaled amplitude error is bounded by \(K^{-1/4}\) times the pair integral with extra \(|X|^{1/2}+|Y|^{1/2}\), which remains finite (common-coordinate exponent at infinity \(6-1/2>5\)). Metric power ratios have the same bound. In tangent coordinates \(u,v\) the squared chord differs from \(|u-v|^2\) by at most \(C(|u|+|v|)^2 |u-v|^2\). Gaussian differences cost the same half-power weight and one finite Gaussian radial moment. Replacing the exact geometric cutoff by the Gaussian itself costs \(O(K^{-2})\) via \(K D^4e^{-K D^2/4}\) on a small cap. Extending the tangent integrals to all \(\mathbb R^{10}\) costs \(O(K^{-5/4})\) by the same half-power moment. Together with the strict exterior gap this gives the stated remainder order.

**Damping coefficient check.** The analogous normalized selected-edge chord sublevel is \((1/8)\int\mathcal K\,1_{\{D_{e_0}\le t\}}\sim t^2/(1536\pi)\), replacing the Gaussian radial integral by the unit ball (factor \(1/4\)). The geometric edge's positive damping loss differs by \(O(\varepsilon)\) from \(4\varepsilon/(D^2+4\varepsilon)\), uniformly, where \(\varepsilon=1-\zeta\). Stieltjes integration in \(D^2\) yields \(S-S_\zeta\sim\varepsilon\log(1/\varepsilon)/(384\pi)\); other edges are \(O(\varepsilon)\) since their weighted inverse squared chords are integrable.

This isolates the unique leading anchored-pair term and its exact matching mass. To subtract it in finite-cutoff certification, an explicit remainder constant on a specified cap/retained annulus is still required; adding this asymptotic term to old degree-ten lower would be unsupported. No numerical bracket is changed.
