# Zero-normal-momentum half-space path UV integrals

This is a separated-cutoff extension of the [fixed-Schwinger-time image formula](../boundary/BOUNDARY.md) and the [purely holomorphic path calculation](SEPARATED_PATH_UV.md). It concerns the UV **faces** of a Schwinger box and the repository's projected image convention, not the full time-volume integral. There is no claim about arbitrary graphs, nonzero real momentum, boundary contact distributions, or several boundary directions.

## Setup and image reduction

Take the forward path of \(N\ge 2\) edges with two fixed endpoints in \(\mathbb C^{N-2}\times\mathbb R_{\ge0}\). Write \(H=N-2,\ D=N-1\), order holomorphic directions first and the real normal direction last, and let the endpoint data be \((a,A),(b,B)\), with \(A,B\ge0\). Endpoint differentials are zero. Integrate all \(N-1\) interior vertices, in the half-line for the real direction. The only sources are the interior holomorphic \(\lambda_i\) as above. The same uniform real image sign \(\eta\in\{+1,-1\}\) is used on all forward edges. Each integrated vertex has one outgoing edge and \(\chi=-\eta^2=-1\), so its projected real factor is \(1\) at zero real momentum and unfolding is allowed.

In an image pattern \(\sigma_1,\ldots,\sigma_N\), let \(\zeta_0=1,\ \zeta_j=\prod_{e\le j}\sigma_e\). Substitute \(u_j=\zeta_j v_j\) in the unfolded real Gaussian, with \(v_0=A,\ v_N=\zeta_N B\). The signed edge difference is \(\zeta_{e-1}(v_{e-1}-v_e)\), so the edge forms contribute the sign \(\prod_{e=1}^N\zeta_{e-1}\). Extracting the coefficient in the original integrated \(du_j\)'s contributes the same sign \(\prod_{j=1}^{N-1}\zeta_j\), and these cancel. The scalar Jacobian has absolute value one. The image weight \(\eta^{\#\{e:\sigma_e=-1\}}\) is \(1\) or \(\eta\) according to the final sign. There are \(2^{N-1}\) patterns for each final sign, canceling \(2^{-(N-1)}\) from unfolding. Thus there are exactly two ordinary whole-line evaluations, with \(b_{\mathbb R}=B,-B\), weighted by \(1,\eta\). This argument uses that the graph is a path and both endpoint values are fixed.

## Real factor, finite box, and UV limit

Use the previous note's \(s,q_e,p_i,C,\nu_i,\Lambda\), now with \(D\) cumulative coordinates and \(H\) holomorphic rows. Set \(\ell_c=\sum_i\lambda_i^c dp_i\), \(m=\max_e q_e\), \(R=A-b_{\mathbb R}\), \(\rho=|a-b|^2+R^2\), and \(\varsigma=(-1)^{\binom D2(\binom N2+D)}\). Real Gaussian convolution gives scalar factor \(s^{-1/2}e^{-R^2/s}\), and the remaining real edge-current form is \(R\,ds/s\). Its centered Wick term is absent because the path has a one-dimensional relative-cycle space in each direction. The surviving holomorphic factors are purely angular after wedging with \(ds\). Specifically, moving \(ds\) past \(H\) factors cancels the \(H\) holomorphic minus signs. The resulting form of one channel is
\[
\Omega_R=\varsigma R\,e^{C-\nu\cdot p-\rho/s}\,s^{-3/2}ds
                       \wedge\ell_1\wedge\cdots\wedge\ell_H.
\tag{1}
\]
Any finite holomorphic current word multiplies (1) by \(\sum_{j=0}^{M}s^{-j}P_j(p)\), obtained from the original currents in the previous note. The channel is identically zero if \(R=0\).

Unweighted, (1) is closed: the angular derivative of the exponential is proportional to \(\sum_c(a-b)^c\ell_c\), and its radial derivative wedges with \(ds\). Thus Stokes exchanges the inward-oriented UV boundary and the outward upper boundary. On upper faces \(s=L/m\), \(s^{-3/2}ds=-L^{-1/2}m^{-1/2}dm\), and the exact finite \([\varepsilon,L]^N\) contribution of one channel is
\[
\varsigma(-1)^{D+1} R\,L^{-1/2}
\int_{\substack{q_e\ge(\varepsilon/L)m\\\sum q_e=1}}
     m^{-1/2}e^{C-\nu\cdot p-\rho m/L}\,
     dm\wedge\ell_1\wedge\cdots\wedge\ell_H .
\tag{2}
\]
The simplex is oriented positively in \(p\). Split according to the largest \(q_e\) when differentiating \(m\). The finitely many interfaces have measure zero. As \(\varepsilon\downarrow0\) the integration region becomes the full simplex by dominated convergence; \(m\ge 1/N\). The result at finite \(L\) need not vanish. Equation (2) is an exact angular integral, not a claim of a pure divided-difference sum as for the all-holomorphic finite box. The unweighted result is \(O(L^{-1/2})\) as \(L\to\infty\).

With a word, assume \(R\ne0\) so \(\rho>0\). The same exponential domination as in the previous note moves each lower face to \(t_e=0\) at fixed \(L\); the extra factor \(s^{-1/2}\) remains harmless. Perform the radial integral in (1) on each angular facet:
\[
\int_0^{L/m} e^{-\rho/s}s^{-j-3/2}ds
   =\rho^{-j-1/2}\Gamma(j+\tfrac12,\rho m/L).
\]
The exact UV-limit value of this channel is
\[
\varsigma(-1)^D R\int_{\partial\Delta_D}e^{C-\nu\cdot p}
   \left(\bigwedge_{c=1}^H\ell_c\right)
   \sum_{j=0}^{M}P_j(p)\rho^{-j-1/2}
                         \Gamma(j+\tfrac12,\rho m/L).
\tag{3}
\]
The angular facet orientations are their outward orientations in \(p\); the additional \((-1)^D\) is the inward orientation of the UV boundary in the ordered Schwinger box. Use (3) for each channel separately, dropping channels with \(R=0\) by (1). Each scale moment is elementary in an exponential and \(\operatorname{erfc}\) at a square root plus powers, by the half-integer recurrence.

After \(L\to\infty\), the result **vanishes for every word**. The incomplete gamma becomes a constant angular coefficient, and \(P_j(p)\) depends on \(p\) only through the \(H\) linear coordinates \(\zeta_c=(\Lambda p)_c\). Indeed each original current is \(\bar\Delta^c/s+\zeta_c-\sum_{i\ge e}\lambda_i^c\). The factor \(e^{-\nu\cdot p}\) also depends only on \(\zeta\). The angular integrand is thus the pullback of an entire holomorphic \(H\)-form on \(\mathbb C^H\), with \(d\zeta_c=\ell_c\). This form is closed, so its pullback integrates to zero over the oriented boundary of the simplex by Stokes, even when \(\Lambda\) has deficient rank. The zero-dimensional case \(H=0\) is the cancellation of the two oriented endpoints. This is an iterated UV-then-infrared limit. It does not assert zero for finite \(L\), for general nonzero normal momentum, or for a contact term.

## Replay

Run: OPENBLAS_NUM_THREADS=1 python -B subject/foundations/defects/check_halfspace_path_uv.py

The reference evaluation sums all eight signed incidence patterns for a three-edge path, with dense complex/real Gaussian elimination and the literal edge cofactors on lower faces, and retains the unfolding factor. It does not use the endpoint-image switching or the radial gamma formula. The second route uses (3) in this case, with two image endpoints and one-dimensional angular facet integrations. Both image signs, bare and nontrivial word cases, and both infrared-limit cancellations are tested.
