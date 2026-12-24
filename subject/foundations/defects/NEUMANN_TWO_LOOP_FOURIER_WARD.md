# A nonzero Fourier Ward term in the complete coupled Neumann chain

Use the oriented K4-minus-edge half-space graph and the full Neumann fold specified in [the zero-momentum chain](NEUMANN_TWO_LOOP_CHAIN_COMPENSATION.md). Insert \(\cos(pu)\) on the real coordinate u of the junction vertex 2, with real \(p\), leaving the normal momenta at vertices 1 and 3 zero. Take no antiholomorphic source and no holomorphic current word. Use the same holomorphic divergence \((\lambda_1,\lambda_2,\lambda_3)\), real anchor height \(A>0\), zero holomorphic anchor position, normalized exterior sign, and the **complete inward lower-face chain**. This is a normalized Schwinger calculation, not a boundary counterterm.

Let \(v=|p|A\). The UV-then-IR limit exists and is determined by a single convergent real Fourier integral below. In particular
\[
\mathcal K_{0,\infty}(A,p)
=-\frac{32\pi}{105}\lambda_1\lambda_3\,v^2\log(1/v)+O(|\lambda_1\lambda_3|v^2),
\qquad v\downarrow0 .
\]
Thus the full chain, which vanished after IR removal at zero normal momentum, has a nonzero small-momentum contribution. At any fixed finite L it remains continuous through \(A=0\) after the UV limit, so the central-face collision does not force a collision of the complete chain.

## Real pushforward and the Fourier derivative

As before use \(X=t_{01}+t_{12}\), \(Y=t_{03}+t_{23}\), \(b=t_{02}\), \(D=XY+b(X+Y)\), and real signs \(\sigma,\tau\) on the two long paths in the representatives with the three anchor incident edges direct. The reversal factor in the Neumann fold is \(\tau\). In the old row orientation, first use the source \(e^{ipu}\) and later take its even average. For \(P_T(d)=e^{-d^2/T}\,d(d/\sqrt T)\), write \(\alpha=P_X(A-\sigma u)\wedge P_b(A-u)\wedge P_Y(A-\tau u)\). The normalized real two-form is
\[
R_{\sigma,\tau,p}=-\frac{4\tau}{\sqrt\pi}\int_{\mathbb R}e^{ipu}\,\iota_{\partial_u}\alpha\,du .
\]
Indeed the exterior convolution over an unsourced two-edge branch yields \(-\sqrt\pi P_{t_1+t_2}(a-b)\): extract the coefficient of the integrated \(dx\) and use the Gaussian means \((a-x)/t_1=(x-b)/t_2=(a-b)/(t_1+t_2)\) in its two time slots. The two branch convolutions, the reversal on the second branch, and the indicated ordered real row normalization give the displayed formula. Equivalently, completing the final Gaussian in u gives \(R=e^{-E-p^2/(4Q)+ip\bar u}\) times the normalized mean and covariance of the fixed-time formula, where
\[
Q=\frac1X+\frac1b+\frac1Y,\quad
\bar u=A\,\frac{\sigma/X+1/b+\tau/Y}{Q},\quad
E=a^TM^{-1}a,\quad
a=((1-\sigma)A,(1-\tau)A),\quad
M=\begin{pmatrix}X+b&-\sigma b\\-\sigma b&Y+b\end{pmatrix}.
\]
The current coordinates are \(\ell=M^{-1}(a+ipb(-\sigma,1)/2)\). The covariance is unchanged by the source. The derivative in b replaces the combination \(z=\ell_1-\sigma\ell_2\) in the mean db slots by \(z+ip\sigma/2\), as follows from differentiating this system. These expressions also fix the signs and the factor of two for the Fourier convention.

Write \(\alpha=du\wedge\beta+\gamma\), with \(\gamma\) a pure base three-form. Its closedness gives \(d_t\beta=\partial_u\gamma\). Consequently the Fourier derivative of the normalized real pushforward is \(4\tau ip/\sqrt\pi\int e^{ipu}\gamma\,du\). Introduce
\[
F_T(d)=d\,T^{-3/2}e^{-d^2/T}.
\]
In the ordered base \(dX\wedge dY\wedge db\), the real bulk derivative after the \(\tau\)-weighted Neumann fold and even momentum average has coefficient
\[
-\frac{p}{2\sqrt\pi}\int_{\mathbb R}\sin(pu)\,
[F_X(A-u)+F_X(A+u)]\,F_b(A-u)\,[F_Y(A-u)+F_Y(A+u)]\,du .
\tag{1}
\]
The sign arises because the ordered dT product in \(\gamma\) is \(dX\wedge db\wedge dY\), with a minus from the three time slots, and the projected \(ip e^{ipu}\) is \(-p\sin(pu)\). The holomorphic dr/ds coefficient is \(-\lambda_1\lambda_3 XY/D\) in the split coordinates. The full five-variable time Jacobian in coordinates (X,Y,b,r,s) is negative, so the oriented Schwinger bulk coefficient is \(+\lambda_1\lambda_3 XY/D\) times (1) and the product of the remaining split widths. The complete **inward lower** sum equals the **outward upper** sum minus this bulk integral, by finite-box Stokes applied before any cutoff limit.

## Convergence, collision, and upper-face removal

The bulk integral after summing the images is absolutely integrable even on all positive \(X,Y,b\). The holomorphic factor \(XY/D\) and both split widths are ≤1. The time integral of the absolute central factor is ≤\(\sqrt\pi\). For the two bracketed factors one has
\[
\int_0^\infty |F_T(A-u)+F_T(A+u)|\,dT\le C\min(1,A/|u|),
\]
with the right side interpreted as C at u=0. For \(|u|\le2A\) use the sum of two individual time integrals \(\sqrt\pi\); outside this interval apply the mean-value theorem to \(F_T\) on absolute distances between \(|u|-A\) and \(|u|+A\), with derivative bounded by \(CT^{-3/2}e^{-u^2/(8T)}\). Thus the two brackets give an integrable square and the full bulk absolute bound is \(C|\lambda_1\lambda_3||p|A\), uniform in both cutoffs. At fixed L, the upper-face estimates from [the zero-momentum chain](NEUMANN_TWO_LOOP_CHAIN_COMPENSATION.md) remain continuous in A after including the bounded Fourier current terms; explicitly the phase difference from A=0 is bounded by \(\min(1,E)+|p|A\). With the rescalings in the next paragraph, the mixed position/source terms are integrable and vanish with A at fixed L, and the pure source terms differ only by that phase. At A=0 the \(\tau\)-weighted Fourier representatives cancel even at positive cutoffs, since the current coordinates, variance, and phase at A=0 are independent of \(\tau\). The upper flux and bulk therefore both tend to zero as A↓0, uniformly in ε for fixed L.

For clarity, upper-face removal as L→∞ with fixed A and p≠0 is not inferred by differentiating a zero-momentum result. Rescale times by L and set \(w=2A/\sqrt L\), \(k=p\sqrt L\), so \(wk\) is fixed. In the formulas above use the scaled source \(k\) and scaled position voltages \(w\). The positive Gaussian factor includes \(e^{-k^2g/4}\), \(g=1/Q=XbY/D\). At the upper face \(b=1\) the holomorphic split factor \(XY/D\le (X+Y)/4\) remains. With \(h=X+Y\), the pure source mean term after this factor is bounded by \(C(k^2g)e^{-k^2g/4}h^{-1/2}\), because the imaginary current components are \(-ik\sigma bY/(2D)\) and \(ikbX/(2D)\). The mixed terms are bounded by \(C|wk|h^{-1/2}\), and the position/covariance terms by the prior integrable estimates. On an upper face of the X branch, where \(1\le X\le2\), put \(h=b+Y\); the pertinent source correction is \(z_p+ik\sigma/2=ik\sigma XY/(2D)\). The pure source terms in the two real slots that survive the holomorphic ds factor are bounded by \(C(k^2g)e^{-k^2g/4}h^{-3/2}\), and the mixed terms by \(C|wk|h^{-3/2}\). To see the source bound, products are proportional to \(k^2 bXY/D^2\) times one bounded base variable, with the additional \(D^{-1/2}\); use \(D\ge h\). For the mixed bound the potentially large position component is \(O(w/h)\), while the Fourier coordinate and its db modification are \(O(kb/h)\) or \(O(kY/h)\). The pure position terms are dominated as before, using \(E\ge w^2/h\) if the second voltage is nonzero. The Y-branch faces are symmetric. The scalar \((k^2g)e^{-k^2g/4}\) is uniformly bounded. At every strictly positive base point the Gaussian with \(k^2g\) forces the terms to zero as L→∞, even after the polynomial factors. Dominated convergence applies on the rescaled upper domains and is uniform in the lower cutoff, which only restricts those domains. At p=0 the earlier compensation theorem already removes the upper chain. Thus the full UV-then-IR value at p≠0 is minus the absolutely convergent Schwinger bulk.

## Single Fourier integral and its logarithm

After both cutoffs are removed all split widths become one. Define, for \(s>0\) and \(d_\pm=A\mp u\),
\[
m_s(u)=\frac{d_+}{\sqrt{d_+^2+s}}+\frac{d_-}{\sqrt{d_-^2+s}},\qquad
C_s(u)=\frac12\left[
\frac{d_+}{(d_+^2+s)^{3/2}}-\frac{d_-}{(d_-^2+s)^{3/2}}\right],\qquad
k_A(u)=\int_0^\infty m_s(u)^2 C_s(u)\,ds .
\]
Then
\[
\mathcal K_{0,\infty}(A,p)
=\lambda_1\lambda_3\,\frac{\pi p}{4}
\int_{\mathbb R}\sin(pu)\,k_A(u)\,du .
\tag{2}
\]
Indeed, invert the three times, \(g_T=1/T\), and represent \(XY/D=g_b/(g_X+g_b+g_Y)\) by a one-variable Laplace integral. Each bracketed branch in (1) then integrates to \(\sqrt\pi\, m_s(u)\); the b factor integrates to \(\Gamma(3/2)d_+/(d_+^2+s)^{3/2}\). Since \(m_s\) is even and the sine odd, replace this last rational factor by its odd part \(C_s\). The resulting constant, with the negative bulk sign reversed when reporting the lower chain, is \(\pi p/4\). The rearrangement is first made at fixed u, where each Laplace term is absolutely integrable for almost every u, and then integrated in u using the summed bound above. In particular \(k_A\) is odd, integrable and scales as \(k_A(u)=k_1(u/A)\) for A>0.

For \(u>2A\) set \(a=A/u\) and \(s=u^2y\). Taylor expansion uniformly for \(|a|\le1/2\) gives
\[
m_s(u)=\frac{2ay}{(1+y)^{3/2}}+O\!\left(\frac{a^3y}{(1+y)^{3/2}}\right),
\quad
u^2 C_s(u)=-\frac{1}{(1+y)^{3/2}}+O\!\left(\frac{a^2}{(1+y)^{3/2}}\right).
\]
The bounds follow by differentiating on \(|a\pm1|\in[1/2,3/2]\) and using the odd/even symmetry in a. Their products have integrable y majorants. Therefore
\[
k_A(u)=-4\frac{A^2}{u^2}\int_0^\infty\frac{y^2}{(1+y)^{9/2}}\,dy +O(A^4/u^4)
=-\frac{64}{105}\frac{A^2}{u^2}+O(A^4/u^4).
\]
The beta integral is \(16/105\). For \(\nu>0\), \(\int_2^\infty \sin(\nu x)x^{-2}dx=\nu\log(1/\nu)+O(\nu)\), by splitting at \(1/\nu\). Integrable compact parts and the \(O(x^{-4})\) tail error contribute \(O(\nu)\), using \(|\sin(\nu x)|\le\nu|x|\). Substituting this and the odd tail into (2) gives the stated negative log coefficient. The expression is even in p. This argument does not extend by replacing zero Fourier momenta at vertices 1 or 3 by arbitrary momenta, since their two-edge elimination is used essentially.

## Replay

The companion checks eight exact rational complex Gaussian derivatives against the explicit third moment in the bulk Ward integrand, including the orientation. Its numerical portion compares independently evaluated finite-box upper and lower fluxes to the triple-time Ward term for several cutoffs and momenta. These are numerical consistency checks of the identities; the nonzero logarithmic coefficient follows analytically from the beta tail.

Run `python -B subject/foundations/defects/check_neumann_two_loop_fourier_ward.py` to replay the controls.
