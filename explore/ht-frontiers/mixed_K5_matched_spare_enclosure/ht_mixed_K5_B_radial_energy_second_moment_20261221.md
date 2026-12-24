# Two-sided intrinsic energy for the radial shifted B batch

Use the physical two-site density rho and exact
\(\|\nabla\rho\|_2^2=2\|\rho\|_2^2\) from the preceding
radial Dirichlet note. Let X be the invariant Liouville
generator, and U its geodesic translation. For f the lift
of rho to the unit tangent bundle, with normalized direction
measure, \(\|Xf\|^2=\|\rho\|_2^2\). Also
\[
 \|X^2 f\|^2=\big(\|\Delta\rho\|_2^2+
                     2\|\nabla^2\rho\|_2^2\big)/8
 \le(25/2)\|\rho\|_2^2.
\]
The equality averages the fourth tensor moments of a uniform
unit direction in dimension two. To verify the inequality,
write \(T=|\nabla\log\rho|^2\le16\);
\(\Delta\rho=(T-4)\rho\) and \(\int T\rho^2=2\int\rho^2\).
Therefore \(\|\Delta\rho\|_2^2=\int T^2\rho^2\le32\|\rho\|_2^2\).
The integrated Bochner identity with curvature −1 gives
\(\|\nabla^2\rho\|_2^2=\|\Delta\rho\|_2^2+\|\nabla\rho\|_2^2\).
It applies by smooth cutoffs: ideal log gradients have norm
one and log Hessians uniformly bounded (in the half plane check
for log y and use isometry); thus \(\rho,\nabla\rho,\nabla^2\rho,
\Delta\rho\) are L² and cutoff error terms tend to zero.
For example the integrated divergence form of Bochner uses only
first derivatives of the cutoff after one integration by parts,
bounded times the L²-exterior norms of these quantities.

There is the elementary dynamical lower
\(\|U_rf-f\|^2\ge r^2\|Xf\|^2-(r^4/12)\|X^2 f\|^2\).
Indeed expand \(U_rf-f=\int_0^r U_sXf\,ds\) in its squared norm;
the inner correlation is \(\|Xf\|^2-\|U_{s-t}Xf-Xf\|^2/2\),
and the difference is bounded by \(|s-t|\|X^2f\|\) by unitarity.
The existing upper omits the correction.
For \(u=H-1\) the true hyperbolic radius satisfies
\(2u-u^2/3\le r^2\le2u\). To see the lower square the inequality
\(\operatorname{asinh}x\ge x-x^3/6\) at \(x=\sqrt{u/2}\)
for \(u\le6\); for larger u the lower is vacuous.
Consequently the radial energy with positive kernel k lies in
\[
 2\pi\|\rho\|^2 M_1-\tfrac92\pi\|\rho\|^2 M_2
 \le E_k\le 2\pi\|\rho\|^2M_1,\quad
 M_j=\int_1^\infty (H-1)^j k(H)dH .
\]
Here \(\|\cdot\|\) on rho is L²; \(E_k\) means the half squared
difference energy, and the area radial factor is \(2\pi\,dH\).

For the exact third shift k, \(M_2\) reduces by the same finite
primitive cancellations to three finite, positive polynomial
weights \(u^2,\ -2u^2+6su-3s^2,\ (u-3s)^2\) on
[0,s],[s,2s],[2s,3s]. The upper interval cutoff cancellation
can be seen independently by using a common cutoff for all
four terms and Taylor expanding the excess primitive pieces
there: \((H-1)^2 f(H)\) grows linearly, but both first and
second binomial shift moments vanish, and its remaining
decaying tail is harmless. Therefore the two-sided k batch is
bounded below by \((15/512)(M_0-M_1)\) and above by
\((15/512)(M_0-M_1+(9/4)M_2)\), or the old upper if stronger.
Standalone Python stdlib replay
ht_mixed_K5_B_radial_shift_two_sided_energy_20261221.py
SHA 6773ca66c0179bae73d3f0f883b7564187d47ce6ae9e52ead937562ca8f9a253,
args 6 2048, EXIT0:
shift 1/64 k in [.000014917505446735,.000015396637779162].
This is a small additive refinement to a valid positive
partition, and does not itself certify any compact g value.
