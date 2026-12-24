# Coherent nonzero image positions and an explicit coupled two-loop period

Call the fixed data of a single (possibly signed) incidence channel coherent when the fixed-position vector x extends to an integrated vector u₀ with \(G u_0+H x=0\), where (G,H) is the actual channel's incidence partition. For complex directions interpret this equation componentwise. Coherence is a statement about one channel in the unfolded image sum, not about all image assignments for the same physical heights. Examples include equal endpoint data in an ordinary connected direction and signed endpoint data obtained by switching a balanced signed graph. In a connected unbalanced signed graph a nonzero constant-magnitude coherent potential is impossible: following an odd-sign cycle would force its value to equal its negative.

With coherent data, translate the integrated positions by u₀. All edge heat residuals then reduce exactly to those with zero fixed positions. Edge differential forms, holomorphic current words, and the Schwinger cutoff are unchanged. The only effect is the constant factor obtained by evaluating the linear source exponential on u₀; with Fourier convention exp(i pᵀu), this is exp(i pᵀu₀). This translation is done after unfolding a half-space channel to a whole-line spatial integral; it is not an allowed free translation of the original half-line integration domain. Thus the normalized result after the known constant factor is removed is exactly the zero-fixed result at positive cutoffs, and the proof and finite-L rate of [the zero-fixed-position result](NORMAL_FOURIER_ZERO_FIXED_RATE.md) apply. Arbitrary integrated holomorphic sources and vanishing antiholomorphic sources suffice there. In particular the reduced UV coefficient is independent of the normal momenta. The **raw** coefficient need not be independent: constant phases may combine into cosines or sines when implementing the boundary projection. A channel that is not coherent cannot be treated by this translation.

## A nonzero coupled two-loop period

Take the connected graph with forward edges (01,02,03,12,23), vertex zero fixed, and vertices 1,2,3 integrated in both one holomorphic and one real direction. The integrated subgraph remains connected after deleting vertex zero, so the Gaussian does not decouple into branches that meet only at a fixed vertex. Use holomorphic divergence \((\lambda_1,\lambda_2,\lambda_3)\), no holomorphic current word, and first set the real momentum zero. In the unsigned real channel, choose the same ordered relative rows in both directions:
\[
C=\begin{pmatrix}1&-1&0&1&0\\0&1&-1&0&1\end{pmatrix}.
\]
Fix the overall normalized row convention to be \(d\ell_1\wedge d\ell_2\wedge\omega_R\), where \(\omega_R\) is the rank-two real normalized covariance in the displayed order. The fixed Gaussian row or image signs in other conventions multiply this answer by their usual constant factors.

Parameterize the positive Schwinger times by \(b>0\), \(x,y>0\), and \(0<r,s<1\):
\[
(t_{01},t_{02},t_{03},t_{12},t_{23})
=(bxr,b,bys,bx(1-r),by(1-s)),\qquad D=xy+x+y .
\]
Then \(M=CTC^T=b\begin{pmatrix}x+1&-1\\-1&y+1\end{pmatrix}\).
The formula in [the rank-two formula](RANK_TWO_HALFSPACE_UV.md) (with the explicit row orientation fixed above) gives
\[
\omega_R=-\frac{dx\wedge dy}{2D^{3/2}} .
\]
Indeed the projective entries in the rank-two formula are \(-1/(x+1)\) and \((y+1)/(x+1)\), whose pair Jacobian is \(1/(x+1)^3\). The holomorphic current is determined by choosing \(J^0=(-\lambda_1,-\lambda_2,-\lambda_3,0,0)\) and solving
\[
M\ell=b\binom{\lambda_1xr-\lambda_2}{\lambda_2-\lambda_3ys}.
\]
Thus the \(dr\wedge ds\) component of \(d\ell_1\wedge d\ell_2\) is \(-\lambda_1\lambda_3xy/D\). The product is a positive multiple \(\lambda_1\lambda_3xy/(2D^{5/2})\) of \(dx\wedge dy\wedge dr\wedge ds\). The Schwinger orientation has the opposite sign in this angular chart: the five-variable Jacobian in the displayed time order is \(-b^4xy\), and the radial Euler field points inward at every lower face. Every projective ray intersects the combined lower chain once except on ties of measure zero. Its intersection lies in the cutoff box iff the smallest divided by the largest of \(xr,1,ys,x(1-r),y(1-s)\) is ≥ ε/L.

Removing that projective restriction gives exactly
\[
K=-\frac{\lambda_1\lambda_3}{2}\int_0^\infty\!\int_0^\infty
\frac{xy}{(xy+x+y)^{5/2}}\,dy\,dx
=-\frac{\pi}{3}\lambda_1\lambda_3 .
\]
For the beta evaluation substitute \(y=xv/(1+x)\). The measure factors into \(x^{1/2}(1+x)^{-2}dx\) times \(v(1+v)^{-5/2}dv\), with integrals \(\pi/2\) and \(4/3\) respectively. This derivation fixes the orientation explicitly and does not infer the normalized period from a sampled form coefficient.

There are also balanced, nontrivially reflected channels on this graph, for example the switching labels \((+,-,+,-)\) at vertices (0,1,2,3), with image signs equal to the product of labels at the two ends of each edge. Fix the height A>0 at vertex zero. The coherent integrated values are \((-A,A,-A)\), and the constant real switches reduce the zero-fixed normalized Gaussian and cycle covariance to the all-direct case up to the channel's fixed exterior sign. At \(\lambda_1\lambda_3\ne0\) the UV magnitude therefore equals \(\pi|\lambda_1\lambda_3|/3\). A Fourier source on vertex 1 with \(p_1 A=\pi\) reverses the raw coefficient relative to p=0 in the exp(i p u) convention. With an even cosine projection on that source it also reverses the sign of this coherent channel. This is not an evaluation of the complete physical image sum: other channels can be incoherent and carry different kernels.

## A practical cutoff bound at zero normal momentum

Let \(\delta=\varepsilon/L\). At zero normal momentum a definite-sign density implies the absolute cutoff error divided by \(|K|\) is the probability of the omitted projective region under the normalized positive angular measure (if \(K=0\), the form is identically zero). The beta factorization above shows that x and \(v=y(1+x)/x\) are independent with respective densities \((2/\pi)x^{1/2}/(1+x)^2\) and \((3/4)v/(1+v)^{5/2}\). The split fractions r,s are independent uniforms. By symmetry y has the same marginal as x. In particular \(E[1/x]=1\), \(\Pr(x>h)\le4/(\pi\sqrt h)\), and \(\Pr(v>h)\le3/(2\sqrt h)\).

Cover the omitted region by the 20 directed events in which one of the five projective edge times is less than δ times another. Each of the four comparisons of a split edge to the central edge 1 is at most δ (integrate the uniform fraction and use \(E[1/x]=1\)); the four reverse comparisons are at most \(4\sqrt\delta/\pi\) each. The four same-branch comparisons are at most δ each. For a cross-branch comparison, e.g. \(xr<\delta ys\), use \(y/x=v/(1+x)\le v\), \(s\le1\), and \(E[r^{-1/2}]=2\) to get probability at most \(3\sqrt\delta\); the reverse comparisons obey the same bound by symmetry. Summing gives the explicit estimate
\[
|K_{\varepsilon,L}-K|
\le |K|\left[\left(24+\frac{16}{\pi}\right)\sqrt{\delta}+8\delta\right] .
\]
This log-free estimate is sharper for this example than the general sector bound and is still valid for each coherent zero-momentum channel after its constant exterior sign. The general finite-L theorem supplies the source-dependent cutoff error when nonzero normal momenta are retained. It does not infer a local physical counterterm or handle incoherent endpoints.

## Replay

Run `python -B subject/foundations/defects/check_coherent_image_two_loop_period.py`. The companion independently computes the dense Gaussian literal wedge at three rational projective points, checks its transformation and orientation, verifies balancing at nonzero height in a genuinely signed channel, and checks the separated beta constant by numerical integration on bounded intervals.
