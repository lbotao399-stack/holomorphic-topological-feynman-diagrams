# Mixed two-site Ward kernels: exact homogeneous origin and no singular resonance term

Use the coupled rank-two graph and time order of [the two-site Ward theorem](TWO_SITE_PARALLEL_JUNCTION_WARD.md). The central edge is physically oriented from the junction u to the anchor, both length-two paths point forward to the junction, and x is the sourced branch interior. Give the two edges incident on x BC signs \(\eta_a,\eta_d\), the central edge sign \(\eta_b\), and give the two edges through the unsourced y interior the common sign \(\theta_Y\). A mismatched unsourced branch interior would project its zero-momentum source to zero, so is excluded. All signs are ±1 with the usual Neumann and Dirichlet conventions. Fix holomorphic anchor zero, real anchor height \(A\ge0\), integrated holomorphic divergence \((\lambda_0,\lambda_1,\lambda_2)\), and zero antiholomorphic source. At x and u take the repository Fourier projections of momenta q and p.

The full jointly removed kernel extends to a **continuous function of \((p,q)\), including the whole resonance locus and the origin**. Its origin value is exactly
\[
\mathcal K(A;0,0)=
\begin{cases}
-\dfrac{4\pi}{3}\lambda_1\lambda_2,&
\eta_a=\eta_d=\theta_Y=-1,\ \eta_b=+1,\\
0,&\text{all other compatible BC choices}.
\end{cases}
\]
The same value is approached along every momentum ray, including \(p=\pm q\) and the axes. In particular uniform Dirichlet has zero origin, while the one nonzero mixed case has a genuine continuous nonzero constant near the origin, including at nonzero points on either diagonal. This constant is an ordinary value, **not** a delta contribution at zero momentum. No extra distribution is supported on the resonant lines or at the origin in this normalized kernel.

## Parity and reduction

The two profile parities are
\[
r_x=\eta_a\eta_d,\qquad r_u=\eta_b\eta_d\theta_Y .
\]
A + parity means cosine; a − parity means \(i\sin\). They follow from the local outgoing-edge count one and the products of incident BCs. Switch so that a,b and the first y-edge are direct. The four representatives have remaining signs \(\sigma,\tau\) and weights \(\eta_d^{[\sigma=-1]}\theta_Y^{[\tau=-1]}\); each of the eight switches contributes equally after multiplication by the required profile parities. The choice to compute with the central edge forward again incurs no sign in the product of the two directions since it was made direct. Consequently the exact angular Ward formula of TWO_SITE_PARALLEL_JUNCTION_WARD.md is unchanged except that the four summands acquire these weights and the profiles have the chosen parities.

The complex exponential decomposition of the two projections leaves the same finite list of frequency vectors \((\pm p,\pm q)\), with altered constant signs only. The time majorants, Gaussian upper flux estimates, and cone arguments for generic and resonant removal in the two-site notes were all proved **per signed representative**, not by a Neumann cancellation. The exact Euler resonant identity uses only the holomorphic solve and the residual relation \(z_a+z_d=\sigma z_b+(1-\sigma)A\). It therefore applies verbatim to this mixed case. In particular the cutoff removal is locally uniform in frequency on compact sets away from the origin, across both diagonals and axes. If a projected source is odd, its zero-momentum axis is identically zero, not a separate distributional limit.

## Homogeneous value and continuity at the origin

When A=0, the homogeneous zero-fixed-position theorem makes each UV-face value at finite upper cutoff independent of the unprojected real momenta, in each signed channel. A projected odd source therefore kills the complete value. If both profiles are even, the BC conditions force \(\theta_X=\eta_a=\eta_d\) on the x branch and \(\eta_b=\theta_X\theta_Y\). One can turn both momenta off at that point. Then both long branches convolve as unsourced. If either \(\theta_X\) or \(\theta_Y\) is Neumann, its effective image sum at A=0 is \(P_T(-u)+P_T(u)=0\) in the real closed-surrogate calculation, so the value vanishes. The only remaining case is central Neumann and both long branches Dirichlet. The explicit homogeneous projective Gamma integral in [the mixed single-site calculation](MIXED_EDGE_PARALLEL_JUNCTION_WARD.md) gives \(B_2=-4\pi\lambda_1\lambda_2/3\) in the common time orientation. These statements hold at every finite upper scale after taking the UV limit, and hence in the jointly removed amplitude by the proved limit. At exactly zero momenta, odd profiles vanish outright; both-even profiles reduce to the zero-normal-momentum closed chain. Its A>0 IR value equals the A=0 coherent or compensated baseline by the same upper \(L^1\) comparison with zero oscillatory frequency and the scaling \(A/\sqrt L\to0\). This fixes the value at the literal frequency origin as well.

To pass to small but nonzero momenta, first prove continuity as \(A'\downarrow0\) uniformly on a fixed compact circle of nonzero frequency vectors. On a spatial radius-M core remove strips of width \(\delta\) around the finitely many zero-anchor residual lines. Their mass against the time majorant \(1/(|A'-x|+|A'-u|)\) is \(O(\delta[1+\log(M/\delta)])\), uniformly for \(A'\le\delta/2\), by annular comparison around the shifted coincidence. In the complement every residual has size at least \(\delta/2\) along the interpolation from 0 to \(A'\), so differentiation in the anchor costs at most \(C/\delta\) by the elementary heat derivative bound. The core difference there is at most \(C A'M/\delta\). The conic tails have locally uniform bound \(C(1+\log M)/M\), including resonances by the Euler decomposition. Choose \(M=(A')^{-1/3}\), \(\delta=(A')^{1/3}\) for sufficiently small A' to obtain
\[
\sup_{|p|+|q|=1}\left|\mathcal K(A';p,q)-\mathcal K(0;p,q)\right|
\le C(A')^{1/3}\bigl[1+\log(1/A')\bigr].
\]
This argument uses the absolute compact-spatial majorant and the actual oscillatory kernels, not a heuristic exchange of Fourier and UV limits. Under a spatial change of scale and the corresponding square time change, the angular two-site kernel has degree −1 in the two spatial differences, while the source derivative and two-dimensional spatial measure supply the opposite degree. Hence for small nonzero momenta at fixed A take \(A'=A(|p|+|q|)\) and normalize the frequency direction to \(|p|+|q|=1\). The displayed bound is a uniform modulus at the origin and proves the claimed direction-independent limit. It is not asserted to be the sharp next coefficient.

## No distribution supported only at a resonance or the origin

Away from the origin the finite-box Fourier kernels converge locally uniformly after removal, by their compact-space estimate and frequency-uniform conic tails. In particular no resonance-supported extra term can be recovered by testing across a diagonal or axis.

For an independent distributional check at the point origin, regard the subtracted-free fully removed position formula as the divergence of its two locally integrable Ward coefficients, with the appropriate image sum and parity projection. Each coefficient is bounded by \(C/(|A-x|+|A-u|)\) uniformly (the oscillatory phases are not part of these coefficients). This defines a tempered distribution. If \(\varphi\) is a smooth test function of compact Fourier support, testing its transform against \(\varphi(\xi/\delta)\) gains \(\delta^3\) from the dimension two Fourier scaling and one spatial derivative; the reciprocal position bound contributes at most \(\delta^{-1}\) after rescaling the Schwartz transform of \(\varphi\). Thus the pairing is \(O_\varphi(\delta^2)\). The continuous Fourier function already determined away from zero obeys the same estimate. Their difference is supported at the origin; the structure of a point-supported distribution (finite sum of derivatives of delta), together with the displayed bound for all test jets under scaling, forces it to vanish. This is a statement about the normalized Schwinger Fourier distribution. It neither names nor computes a physical counterterm.

## Replay

The checker verifies 512 exact switching/parity factors across all mixed BC choices, the three exact zero-anchor covariance cancellations and the surviving even-even mixed covariance, and four direct finite-box upper/lower/bulk Ward comparisons including nonzero equal momenta and all projected parity types. Coarse small-anchor quadratures are illustrative; the exact origin constant is obtained analytically from the homogeneous projective integral, not by numerical extrapolation.
