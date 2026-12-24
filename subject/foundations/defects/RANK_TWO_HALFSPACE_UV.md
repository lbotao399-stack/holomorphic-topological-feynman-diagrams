# Fixed/half-space UV existence with real relative rank at most two

This extends the existence mechanism in [GENERAL_HOLOMORPHIC_UV.md](GENERAL_HOLOMORPHIC_UV.md) to a finite-upper-cutoff mixed family. The hypotheses are graph-theoretic by direction and include arbitrary signed image patterns permitted by [BOUNDARY.md](../boundary/BOUNDARY.md), with parity-projected normal sources. This result does not use Stokes in the mixed theory and does not claim an upper-cutoff removal, a physical contact prescription, or all real ranks.

## Statement

Take a finite connected ordered graph, arbitrary allowed fixed vertices in each direction, fixed differentials zero, and holomorphic current words only. Use the normalized Gaussian image prescription of the repository. Each holomorphic direction is grounded, and real image patterns of deficient integrated incidence rank are omitted as in that formula (their maximal incidence wedge is zero). For every real direction and retained pattern assume its relative rank \(m_c=N-|I_c|\) is \(0,1,\) or \(2\), where \(I_c\) is its set of integrated vertices. The total degree over all directions is \(\sum_c m_c=N-1\). Allow arbitrary complex holomorphic and antiholomorphic linear source parameters in the holomorphic Gaussians, and arbitrary real normal Fourier momenta (with the boundary projection where relevant).

At any fixed finite upper \(L\), each Gaussian-pushed-forward upper face is absolutely integrable, and every individual lower face of \([\varepsilon,L]^N\) has a finite UV limit. The signed current-image branch description below gives the limit even when simply substituting the missing edge time by zero is not valid. No equality between the summed upper and lower faces is asserted.

## 1. Mean rows and the real rank-two covariance

For a retained Gaussian pattern let \(B=(B_b,B_f)\) be its actual signed incidence, \(C\) a basis of \(\ker B_b^T\), \(M=CtC^T\), and \(U=(\prod_e t_e)\det(B_b^T t^{-1}B_b)\). Use fixed physical position data and linear sources as in the repository. As in the pure holomorphic case, the mean current \(J=J^0+C^T\ell\) has fixed integrated divergence, and its row form \(\psi=-C\operatorname{diag}(J)\,dt=M d\ell\). Each holomorphic wedge therefore cancels its heat determinant. Antiholomorphic linear sources change the phase but not the barred-current mean or this row identity.

The real Gaussian factor is \(\epsilon U^{-1/2}\) with \(\epsilon^2\det M=U\). For \(m_c=0\) this gives only a fixed sign. For \(m_c=1\) its real row is \(\operatorname{sgn}(\epsilon)\sqrt M\,d\ell\). For \(m_c=2\) its mean wedge is \(\operatorname{sgn}(\epsilon)\sqrt{\det M}\,d\ell_1\wedge d\ell_2\). These mean prefactors are uniformly bounded on \(0<t_e\le L\) since \(C\) is fixed and \(L\) is finite.

The other term at \(m_c=2\) is the Wick covariance, \(-\epsilon U^{-1/2}(dM\,M^{-1}\wedge dM)_{12}/2\). Write
\[
M=\begin{pmatrix}a&b\\ b&c\end{pmatrix},\quad \det M=ac-b^2,\quad u=b/a,\quad v=c/a .
\]
Then, including the real determinant factor, this term is
\[
-\operatorname{sgn}(\epsilon)\,
 \frac{c\,da\wedge db-b\,da\wedge dc+a\,db\wedge dc}{2(ac-b^2)^{3/2}}
=-\operatorname{sgn}(\epsilon)\,\frac{du\wedge dv}{2(v-u^2)^{3/2}}.
\tag{1}
\]
In \((u,y)\) with \(y=\sqrt{v-u^2}>0\) the absolute density is \(du\,dy/y^2\), the hyperbolic area measure. The projective matrix \(M\) lies in the convex hull of the finitely many rank-one rays \(C_eC_e^T\), since \(M=\sum_et_e C_eC_e^T\). Their projective points are ideal vertices in the Klein disk: in the \((u,v)\) chart they lie on \(v=u^2\), or at the one ideal infinity when the first coordinate of \(C_e\) is zero. Straight projective lines between them are hyperbolic geodesics, as follows by substituting \(v=u^2+y^2\) into any affine line. A polygon with \(r\ge3\) distinct ideal vertices has area \((r-2)\pi\), by triangulating; the triangle \(0,1,\infty\) has area \(\int_0^1du/\sqrt{u(1-u)}=\pi\). If there are at most two distinct rays, the pullback has rank at most one and (1) vanishes. In either case this covariance contributes a finite-area rational output chart \((u,v)\), not a pointwise bounded time density.

## 2. Signed current bounds

For signed real incidence use the two-sheet cover: lift a signed edge \(e:u\to v\) to edges \((u,s)\to(v,s\sigma_e)\) for \(s=\pm1\), both with time \(t_e\). A physical potential is lifted antisymmetrically, with fixed boundary values \(s\,u_f\); its sources likewise lift as \(s\,\kappa\). The odd lift solves the ordinary resistor problem on the cover by uniqueness in the odd sector. If the cover is ungrounded and connected, the odd sources are zero in total and there is no position current. If it is ungrounded and disconnected, the corresponding signed integrated block has deficient rank and that pattern is already discarded. With fixed vertices, every relevant cover component is grounded or has no nonzero prescribed positions. The two lifts have opposite edge currents and total energy is twice the signed graph energy.

Apply the bottleneck construction of the pure holomorphic theorem on each grounded cover component. Edges below the first bottleneck joining inconsistent fixed values admit a bounded comparison potential constant on those components; its driven current is at most a constant times the inverse bottleneck. The correction is bounded termwise by ordinary unit dipole flows. The conflicting path lower-bounds the energy by the same inverse bottleneck times a positive constant. Thus the homogeneous position current magnitude is bounded by a constant times its Gaussian position energy, including when the signed pattern joins a fixed vertex to its negative lift. The mean Fourier current is uniformly bounded by decomposing the lifted odd sources into finite sums of sources to ground or unit dipoles; it does not undo the real exponential suppression. If a lifted component has only equal fixed values its position current vanishes.

Combining this with the analogous ordinary current estimates in the holomorphic directions gives exponential decay in the full mean-current list when fixed positions vary, and bounded mean currents otherwise. The real phase includes a nonpositive quadratic Fourier term and an imaginary linear phase. The extra complex antiholomorphic holomorphic-Gaussian source terms are uniformly bounded in real part for \(t_e\le L\): the harmonic extension is a convex average in each grounded holomorphic direction and \(A^{-1}\) is bounded since \(A\succeq L^{-1}B_b^TB_b\). Absorb any prescribed holomorphic current word polynomial in the exponential estimate or its compact support. This argument does not claim bounds uniform as unequal physical fixed data coalesce.

## 3. Area formula on product charts and the limits

Expand each real rank-two Wick block into its mean and covariance terms. For a mean row choose real or imaginary coordinates of the corresponding \(\ell\), as for holomorphic rows; for a covariance block choose the actual two **real** rational coordinates \((u,v)\) of (1). Each summand is the pullback under a real rational \(m\)-coordinate projection, \(m=N-1\), times:
* a coefficient from the bounded mean factors and Gaussian phase/current word;
* one copy of the positive hyperbolic density for each covariance chart.

The output domain of each covariance block lies in its finite-area ideal polygon and the other real coordinates have the same exponentially integrable or compact-support majorant as in the pure case. Thus their **product** bounds the absolute signed area-formula density; no pointwise upper bound in time on the covariance is used. Regular output fibers have a uniform finite count by denominator-cleared Bézout on the rational projection restricted to a time face. Rank-deficient contributions to that projection have zero Jacobian. This proves absolute integration of the upper faces and uniform area domination of the lower-face families.

For each fixed real projected output, the regular lower-face preimages form finitely many eventual semialgebraic branches in \(\varepsilon\), with constant Jacobian sign. Along a branch the mean currents have extended limits. A divergent mean current gives zero scalar factor by the energy bound. Otherwise all bounded mean factors have limits; the nonpositive Gaussian energies and Fourier damping have extended limits, and the finite-\(L\) source interaction terms and imaginary phases are bounded semialgebraic functions, hence have limits. A divergent energy gives zero. The covariance weights are evaluated at the fixed output \((u,v)\) and do not vary on those preimage branches. Dominated convergence in the product output measure now proves existence of every lower-face limit, with the same signed branch representation as in the pure theorem and the usual inward-face orientation. The finitely many source and image factors from the repository's unfolding formula cause no additional convergence issue.

## Replay

Run: python -B subject/foundations/defects/check_rank_two_halfspace_uv.py

The replay compares exact literal Gaussian Wick covariances and mean minors for all signed-image patterns of a five-edge rooted graph at two rational time points, checks signed determinant normalization, and independently verifies the hyperbolic ideal triangle integral. It does not substitute library quadrature for the area-based convergence proof.
