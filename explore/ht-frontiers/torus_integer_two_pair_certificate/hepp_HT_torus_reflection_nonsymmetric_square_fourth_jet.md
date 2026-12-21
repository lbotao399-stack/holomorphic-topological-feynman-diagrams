# The fourth jet revives the shortest action at a nonorthogonal reflection square

This is a fixed-shape result for the generalized reflection-odd paired scalar kernel. Use
\[
L=\begin{pmatrix}1&-2/5\\0&1/5\end{pmatrix},\quad Q=L^{\mathsf T}L,\quad
a=(6,5),\ b=(2,-5),\ d=(0,1).
\]
The orthonormal sources are (4,1),(4,−1), so they have equal norm but are **not orthogonal**. The transformed d is (0,5). The reciprocal integer eigen-coordinates have lattice \(Y\equiv2X\pmod5\) and norm \(X^2+Y^2\). Its two unique shortest pairs are the square axes represented by (1,2),(2,−1), with common length \(\lambda=\sqrt5\). Both are unmatched. The earlier exact classification gives S₂=S₃=0 for their total; it does not imply a true action gap.

**Result.** The signed sum of the next exact relative Watson coefficients is
\[
S_4=-619520 K^2/27,\qquad K=2\pi.
\]
Consequently the actual-minus-prescribed-real-Laplace correction obeys
\[
C(\rho;Q)=-\frac{154880\pi}{27\lambda^{5/2}}\,
\rho^{9/2}e^{-2\pi\lambda/\rho}(1+O(\rho)).
\]
This is a nonzero fixed-shape physical contrast at the geometric shortest action. It distinguishes this square tie from the exactly vanishing rotated kernel at the same lattice with orthogonal reflected sources.

## Independent cubic-residue expansion

In the frame of the chosen pair (X,Y), after setting its own reciprocal length to one, the source projections are \((4X+Y,-4Y+X)\), \((4X-Y,-4Y-X)\), \(d=(Y,X)\). The two exact mass-one triple groups use normalized simplex labels \((n,j,-j)\), \((j,n,-n)\), variance V and weighted center c. Put \(h=\rho/(2\pi\lambda)\), and use \(K=2\pi\) after source normalization. For \(a_y=\sqrt{1+y^2+K^2h^2 V}\), shift the x-contour to the cubic pole. Differentiating the analytic numerator and the other cubic denominator factor gives the normalized factor
\[
a_y^{-3}\left[H+2ihH_x+3hH/a_y-h^2H_{xx}
 +3ih^2H_x/a_y+3h^2H/a_y^2\right]e^{-(a_y-1)/h},
\]
with \(H,H_x,H_{xx}\) evaluated at \((-ia_y-Kh c_x,y-Kh c_y)\). This is the exact residue, with a pulled-out leading factor \((\pi/8)h^{-2} e^{-1/h}\) before integrating y. Set y=√h z and integrate against the real standard Gaussian. Expand the remaining analytic factors in the weighted variable \(r=\sqrt h\), retaining terms through r⁸; exact Gaussian moments are (2j−1)!!. The replay then integrates the remaining real phase-weighted simplex polynomials by the exact differentiated divided-difference rule at distinct integer nodes (zero trigonometric approximations). This recomputes lower jets too. For the m2 simple pole include its full finite-radius prefactor: relative to the cubic normalization the term starts at \(8h^2\), and its h² correction includes \(\rho^2=K^2h^2\) times the derivative of the complete finite-radius multiplier. The latter is required at this order. The remaining circle sectors and next reciprocal modes are at a strict action gap.

The exact per-mode results from this direct method are
\[
\begin{array}{c|rrl}
(X,Y)&S_2&S_3&S_4\\
(1,2)&-1664/27&-1040/9&-35(43904K^2+351)/243\\
(2,-1)&1664/27&1040/9&-5(807808K^2-2457)/243 .
\end{array}
\]
The S4 constants cancel, leaving the stated nonzero phase-scale dependence. The pole is uniformly isolated on the compact simplex/local transverse region, with analytic shifted multiplier. The ordinary even Gaussian Taylor remainder estimate can be taken to one more order; with the fixed transverse cutoff nonlocal remainder is strict exponential. The exact angular Abel center and source-phase massless subtraction already proved for the reflection family leave no competing miss at this scale. Multiply \(\pi/(4\sqrt\lambda)\) by \(S_4/(2\pi\lambda)^2\) to get the displayed physical coefficient.

## Executable exact replay

Standalone [exact replay](hepp_HT_torus_reflection_nonsymmetric_square_fourth_jet_replay.py).

## Exact criterion for the cyclic rotation mechanism (pointwise only)

The equal-norm reflection-odd rational link has a zero cyclic rotation average on a square precisely when its two distinct source lines are orthogonal, and on a hexagonal lattice precisely when they differ by 60° modulo 180°. If the lines are in different orbits under 90° or 60° rotations modulo inversion, each summand has a translated quadratic pole unique to that summand; these poles are irreducible and do not cancel in the numerator, as proved in the reflection classification. Thus the rational rotation average cannot be identically zero. If the lines are in the same orbit, square rotation changes the numerator quadrature's sign while preserving the denominator, or hex rotation gives the three-denominator sine-two/sine-four cancellation proved in the matched fixture. This is a pointwise criterion for that symmetry mechanism only, not in itself a proof of nonvanishing of an integrated Fourier shell. The actual fourth-jet result above supplies that stronger physical statement for the square example.
