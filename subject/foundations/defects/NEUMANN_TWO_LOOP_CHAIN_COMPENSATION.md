# Compensation of the central-face collision in the full Neumann chain

Use the graph, orientation, all four folded Neumann representatives, and source conventions of [the central-face calculation](NEUMANN_TWO_LOOP_CENTRAL_FACE.md). In particular real Fourier momenta are zero, and the source is purely holomorphic. Let \(\mathcal K_{\varepsilon,L}(A)\) denote the complete signed sum over **all five inward lower faces**. Write \(\Lambda=\sum_i|\lambda_i|\) and \(w=2A/\sqrt L\). There is a numerical constant C independent of the cutoffs, height and sources such that for all \(0<\varepsilon<L\),
\[
|\mathcal K_{\varepsilon,L}(A)|\le C\Lambda^2(w+w^2).
\]
In particular the real height and the individual-face collision limit commute after the five-face sum: at finite L the UV limit of the total tends to its A=0 value, zero, when A↓0. The complete sum also tends to zero for any fixed A as L→∞, uniformly in ε. The total UV kernel **is not identically zero at finite L**: as \(A/\sqrt L\to\infty\) after taking the UV limit at finite L, it approaches the coherent contribution \(-\pi\lambda_1\lambda_3/3\) in the stated orientation. This result concerns only the normalized zero-normal-momentum Schwinger kernel.

## Stokes on a finite box, no cutoff exchange

At positive times use the closed surrogate \(e^{-v_e^2}dv_e\), where \(v_e=(u_i-s_eu_j)/\sqrt{t_e}\). The surrogate has half the repository coefficient on the real time leg. The same spatial legs and exactly two real time slots survive the fixed-degree pushforward, so the repository normalized result is a constant factor of four times that closed-surrogate pushforward (with the already specified spatial normalization). The whole-line real Gaussian pushforward in each retained signed channel therefore gives a closed 2-form in t: on any compact positive-time box the Gaussian and all differentiated integrands decay in the integrated variables, so integration of the spatial total derivative gives zero. The holomorphic factor in this example is the closed wedge \(d\ell_1\wedge d\ell_2\), with no Gaussian phase for the prescribed holomorphic data. Their product and the finite image sum are closed. Stokes therefore identifies the full inward lower chain with the full **outward upper** chain at each \(\varepsilon,L\), including its sign (the outward lower orientation is opposite the inward one). The upper bounds below are needed to take limits; the argument does not assume those fluxes vanish at finite L.

After scaling all times by L, the outer time is one and the only real position parameter in a unit-cutoff formula is w; the Schwinger lower bound becomes \(\varepsilon/L\). Set \(X=t_{01}+t_{12}\), \(Y=t_{03}+t_{23}\), \(b=t_{02}\), \(D=XY+b(X+Y)\). In each representative put \(a=((1-\sigma)w/2,(1-\tau)w/2)\), \(M=\begin{pmatrix}X+b&-\sigma b\\-\sigma b&Y+b\end{pmatrix}\), \(\ell=M^{-1}a\), \(E=a^T M^{-1}a\), and \(z=\ell_1-\sigma\ell_2\). The real row orientation is that of the preceding notes, and reversing the two edges to the Neumann orientation gives weight \(\tau\) on these original-orientation formulas. Its three base coefficients on \(dX\wedge dY,dX\wedge db,dY\wedge db\), respectively, are
\[
 e^{-E}\left(\frac{\ell_1\ell_2}{\sqrt D}-\frac{\sigma b}{2D^{3/2}}\right),\quad
 e^{-E}\left(-\frac{\sigma\ell_1z}{\sqrt D}+\frac{\sigma Y}{2D^{3/2}}\right),\quad
 e^{-E}\left(-\frac{\ell_2z}{\sqrt D}-\frac{\sigma X}{2D^{3/2}}\right).
\]
These follow from differentiating \(M\ell=a\) for the mean wedge and from the rank-two covariance formula for the projective entries of M. At w=0 the \(\tau\)-weighted sum of these coefficients vanishes identically. Thus in bounding the full image sum one can always replace \(e^{-E}\) multiplying each covariance by \(e^{-E}-1\).

## Uniform upper-face bounds

On the central upper face \(b=1\), the holomorphic wedge supplies \(dr\wedge ds\) with magnitude \(|\lambda_1\lambda_3|XY/D\), for \(0<X,Y<2\). The two split integrations have lengths at most one. With \(h=X+Y\), one has \(D\ge h\) and \(XY/D\le h/4\); also \(|\ell_i|\le 4w/h\) and \(E\le 8w^2/h\). The real mean term and the covariance difference after multiplying the holomorphic factor are therefore bounded by a constant times \(\Lambda^2 w^2 h^{-3/2}\). Integrate over \(0<h<4\) with two-dimensional measure bounded by \(h\,dh\).

On either upper face of the X branch, \(1\le X\le2\), \(0<Y\le2\), and \(0<b\le1\). The free branch split is s, and the first component of the linear holomorphic right-hand side is \(\lambda_1 a_X-\lambda_2 b\), where \(a_X=1\) or \(X-1\) according to which branch edge is on top. Write \(j=d a_X/dX\), zero or one, and \(\ell^H\) for the holomorphic current coordinates in the fixed cycle basis. The holomorphic coefficient with one ds slot is the 1-form
\[
-\frac{\lambda_3Y}{D}
\big[(j\lambda_1-\ell^H_1)dX+(\ell^H_2-\ell^H_1-\lambda_2)db\big]\wedge ds .
\]
Other holomorphic components wedge to zero because the real form depends only on the three base variables X,Y,b. The coefficients are bounded by a constant times \(\Lambda^2\) since \(Y/D\le1\) and the unit-current bound gives \(|\ell_i^H|\le 2\Lambda\) (in fact each current coordinate is one actual cycle-pivot current). Only the real \(dY\wedge db\) and \(dX\wedge dY\) slots can contribute.

Put \(h=b+Y\). Then \(h\le D\le3h\), \(|\ell_1|\le2w\), \(|\ell_2|\le6w/h\), \(E\le12w^2/h\), and the relevant bare covariance coefficients are at most a constant times \(h^{-3/2}\). Thus the covariance difference is bounded by a constant times \(h^{-3/2}\min(1,12w^2/h)\), whose integral over b,Y is \(O(w)\). For the mean, if \(a_2=w\), the Gram variational inequality gives \(E\ge w^2/(Y+b)=w^2/h\), so its bound is a constant times \(w^2 h^{-5/2}e^{-w^2/h}\), with integral \(O(w)\). If \(a_2=0\), then both \(\ell_1,\ell_2\) are bounded by w, and the mean bound is integrable with \(O(w^2)\). These estimates use the two-dimensional radial comparison \(db\,dY\le h\,dh\) after integrating the other variable at fixed h. In particular \(\int_0^3 w^2h^{-3/2}e^{-w^2/h}\,dh\le \sqrt\pi\,w\), while the covariance-difference comparison follows splitting the analogous integral at \(12w^2\). The two Y-branch upper faces follow by exchanging X,Y and using the corresponding holomorphic dr slot. None of these bounds depends on the lower cutoff, which only reduces the domains of integration.

The same bounds, for fixed w, give absolute domination as \(\varepsilon\downarrow0\) on each upper face, so the full UV limit also follows directly from these upper formulas. For large w, each incoherent representative has some \(a_i=w\), and then \(E\ge w^2/M_{ii}\ge w^2/3\) on every rescaled upper face. Split off \(e^{-w^2/6}\) and apply the same integrability estimates to the remaining half Gaussian; the bare covariance integrals are finite and the mean bounds grow at most polynomially in w. Thus the large-height upper flux loses all incoherent representatives. The one coherent representative remains, and its exact full-chain UV value is \(-\pi\lambda_1\lambda_3/3\) by [the coherent period calculation](COHERENT_IMAGE_TWO_LOOP_PERIOD.md). This proves nonzero finite-L UV values for sufficiently large A when \(\lambda_1\lambda_3\ne0\), without assuming a sign for the whole kernel at every A.

## Replay

The companion symbolically checks the real Gaussian closedness with the phase for every signed representative and the upper split-coordinate factors. It then computes upper and lower fluxes directly via deterministic quadrature at three common positive cutoffs, using the same controlled orientations; these are independent numerical consistency checks, not error certificates. Further scans of A and L illustrate the finite-L nonzero result and both vanishing limits.

Run `python -B subject/foundations/defects/check_neumann_two_loop_chain_compensation.py` to reproduce the controls.
