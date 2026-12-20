# A constructive cutoff rate in coupled homogeneous mixed graphs

Use the normalized forms and degree condition in [the mixed UV theorem](GENERAL_MIXED_UV.md), with every fixed position zero, zero real Fourier momenta, and zero integrated antiholomorphic sources. Retain arbitrary fixed holomorphic sources and a finite holomorphic current word. Treat one real signed-image pattern at a time before any finite signed sum. Then the general finite-L existence proof can be replaced by bounded integrands on ordinary cubes with an explicit cutoff-error rate. No endpoint collision-neighborhood claim follows: the data used here are exactly homogeneous.

## Ordered sectors

On one inward face t_e=ε, partition the other N−1 times by their order. In each sector write
\[
\varepsilon=t_{i_0}\le t_{i_1}\le\cdots\le t_{i_q}\le L,\qquad
r_j=\sqrt{t_{i_{j-1}}/t_{i_j}},\qquad q=N-1.
\]
This is a diffeomorphism off the sector ties, up to the constant orientation sign of its chart. Its exact positive integration domain is \(0<r_j<1,\ \prod_j r_j\ge\rho=\sqrt{\varepsilon/L}\). In a ratio chart every square root of a smaller time divided by a larger one is a monomial with each exponent zero or one.

For each direction order the columns of the relative-cycle matrix C by decreasing time and greedily pick the first independent column, then the first that enlarges their span, and so on. Normalize the selected columns to the ordered identity. Every nonpivot column uses only earlier pivot columns, hence its nonzero components i have \(t_a\le W_{ii}\), where \(W\) is the diagonal matrix of pivot times. Let
\[
\widetilde F=\sqrt{T}\,C^T W^{-1/2},\qquad \widetilde M=\widetilde F^T\widetilde F .
\]
The entries of \(\widetilde F\) are polynomial in r, and the pivot rows are the identity. Thus \(\widetilde M\succeq I\) everywhere on the closed cube. Its Cholesky factor \(\widetilde R\) with positive diagonal is smooth on a neighborhood of the cube. The original positive Cholesky factor of \(M=CTC^T\) is \(R=\sqrt W\widetilde R\). In particular the exact normalized frame
\[
Q=\widetilde F\,\widetilde R^{-T}
\]
is smooth through every angular cube face. The normalized real mean vanishes, since fixed positions and real sources vanish. The remaining covariance is \(2[(I-QQ^T)dQ]^T\wedge[(I-QQ^T)dQ]\), and the perpendicular derivative equals \((I-QQ^T)d\widetilde F\,\widetilde R^{-T}\). All covariance-only Wick terms therefore have bounded coefficients on the full ratio cube. If the real relative rank is odd the real Wick factor is zero. Empty blocks have their usual empty-wedge convention.

For a holomorphic direction choose the time-independent solution \(J^0\) of the integrated divergence equation to be supported on the complementary nonpivot edges. This is possible because the complementary G minor is invertible (by the same complementary-minor identity used in GENERAL_MIXED_UV.md). Then from \(CTJ=0\),
\[
X\ell=b,\qquad X=W^{-1}CTC^T,\qquad b=-W^{-1}CTJ^0 .
\]
Each summand in either matrix or vector is a constant times \(t_a/W_{ii}\) in row i, hence polynomial in r. In the interior X is similar to \(\widetilde M\), so det X≥1 there and by continuity on the full cube. The current coordinates \(\ell=X^{-1}b\), the current word in \(J^0+C^T\ell\), and the differentials of \(\ell\) therefore extend smoothly to the full cube with bounded coefficients. There is no residual Gaussian phase in these homogeneous data. All determinant prefactors left after the holomorphic wedge and real normalization are constant in times.

## Explicit tail estimate

For each sector \(\sigma\) determine any certified upper bound \(B_\sigma\) on the absolute coefficient of the normalized signed top form in r coordinates, including the channel weight. This can be done using polynomial coefficient norm bounds, det X≥1, and the above perpendicular derivative and \(\|\widetilde R^{-T}\|_{\mathrm{op}}\le1\). The cutoff integral differs from the corresponding full angular cube integral by at most
\[
 \left(\sum_\sigma B_\sigma\right)
 \rho\sum_{j=0}^{q-1}\frac{\log(1/\rho)^j}{j!}.
\]
Indeed, with \(v_j=-\log r_j\), the omitted volume is the survival tail of the sum of q unit exponential variables; repeated integration gives the stated finite polynomial. This bound includes each sign without relying on cancellations. It gives a simultaneous limit for this homogeneous subclass whenever ε/L→0. The conclusion does not say that simultaneous limits exist for nonzero fixed positions or real momenta.

## Exact genuinely coupled two-loop control

Take one holomorphic and one real direction on the five edges (01,02,03,12,23), fix vertex 0 in both at zero, and integrate the other three. This is K4 with one edge removed, connected with two loops, and cannot factor into graphs joined only at the fixed vertex: after deleting 0, edges 12 and 23 make the integrated-vertex subgraph connected. Use holomorphic divergence (1,−2,4), zero real momentum and no current word. Each relative rank is 2, so the top degree is 4. On the inward face of edge 01 at t=(1,3,5,7,11), a literal independent Gaussian calculation finds a nonzero 4-form coefficient in each of the five singly reflected image patterns. With the checker’s fixed relative-row conventions the coefficient magnitudes are \(1/(20000\sqrt{200})\), before the time-independent image/folding multipliers. This is a nonzero-density check, not a nonzero period claim for the summed kernel.

A coarse fully explicit rate bound is available without sampling. The replay checks over every invertible pivot minor and all 32 real signed patterns that the normalized cycle entries are bounded by 1, and that the holomorphic complementary source solution has entries bounded by 4. In each holomorphic sector, \(X\) has entries bounded by 4, \(\|X^{-1}\|_\infty\le8\), \(\|\partial_{r_j}X\|_\infty\le12\) and \(\|\partial_{r_j}b\|_\infty\le24\). The unit-current bound gives \(\|\ell\|_\infty\le |1|+|-2|+|4|=7\), because the pivot coordinates equal the corresponding currents. Differentiate \(X\ell=b\) to get \(\|\partial_{r_j}\ell\|_\infty\le864\). The real normalized covariance coefficient for each pair of different r slots is bounded by \(4\|\partial_a\widetilde F\|_F\|\partial_b\widetilde F\|_F\le24\), because only the three nonpivot rows vary and they have two entries each. The holomorphic 2-form coefficient is bounded by \(2(864)^2\). Complementary incidence-minor determinants are nonzero integers, so the remaining time-independent reciprocal determinant factors do not increase the bound. Six slot choices in the wedge thus give \(B_\sigma=214990848\) for a single normalized signed image sector before constant folding multipliers. One face has at most 24 sectors for that channel. For the entire image sum multiply each channel bound by its absolute constant weight and sum; no sign assumption is used. This deliberately loose number can be lowered by polynomial enclosure, but the cutoff dependence is explicit.

Run `python -B subject/foundations/defects/check_homogeneous_mixed_cutoff_rate.py`. The replay differentiates the sector polynomial solve without differentiating the original Gaussian, and compares all four resulting rational coordinate derivatives to a full dense Gaussian derivative and the chain rule. No wall contact subtraction, nonzero-displacement limit, or boundary field-theory amplitude is inferred.
