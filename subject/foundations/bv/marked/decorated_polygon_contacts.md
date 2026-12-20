# No single lower-mark contact for holomorphically decorated mixed polygons

This strengthens the [undecorated mixed polygon theorem](worldline_walls.md)
at the same baseline a2a2f09724735498075b8050a9ec0b02d33f87c7.
For every \(H\ge1\), take the one-loop admissible polygon on
\(\mathbb C^H\times\mathbb R\), choose an arbitrary lower heat mark,
and apply any finite number of holomorphic edge derivatives, including to
that heat kernel. The resulting top degree form tends to zero as
a distribution on the full real relative configuration space,
as the selected lower time tends to zero. The convergence is
uniform in the lower times of all other edges. Finite positive upper
times are admissible on the unmarked propagators. This is a
distributional assertion with arbitrary compactly supported smooth
tests, not just the vanishing of an integrated local holomorphic
kernel. It does not cover real or antiholomorphic derivatives,
multiloop graphs, or arbitrary upper-mark contributions.

## Rotation and reflection remove all dangerous jets

Set \(d=2H+1\), \(D=H+1\), let \(x\) be the marked displacement,
and let \(p_1,\ldots,p_D\) be the signed unmarked path differences
whose sum is \(x\). The wedge after the marked \(d'\)-volume is
the determinant of \(v(p_i)=(\bar z_1,\ldots,\bar z_H,u/2)\),
times the radial factors and the marked Gaussian.
Write \(M\) for the total number of holomorphic derivative
insertions. In complex coordinates \(\partial_{z_j}\bar z_k=0\)
and \(\partial_{z_j}u=0\), so each derivative acts only on an
edge's scalar radial factor (or on its marked Gaussian). Such a
derivative adds one unit of negative weight under a simultaneous
rotation of all the complex coordinates, and leaves real reflection
parity unchanged. The determinant itself has \(H\) units of negative
weight and is odd under simultaneous real reflection.
Hence a Taylor monomial of test degree at most \(H+M\) could
contribute only with exactly \(H+M\) holomorphic variables, and
then has even real reflection parity. All these Taylor monomials
integrate to zero at positive cutoffs after multiplication by a
compact invariant bump equal to one near the full collision.
Subtract that truncated Taylor polynomial from the test.

## Uniform estimates despite differentiated short edges

For fixed derivative order \(l\) the scalar propagator obeys
\[
 |\partial_z^l R_{\tau}(|p|)|\le C_{H,l}|p|^{-d-l}
 \quad(p\ne0),
\]
uniformly in \(\tau>0\), and the same holds for
\(R_{\tau}-R_L\) with \(\tau<L\).
For example differentiate the heat representation of \(R_\tau\)
under its convergent integral. Each derivative multiplies \(e^{-|p|^2/(4t)}\)
by \(-\bar z_j/(4t)\); scaling the integral by \(|p|^2\) gives
the stated bound. A naive product bound using these estimates on
all the short edges would not be locally integrable. Instead
transfer their derivatives as follows.

Use a smooth dyadic partition in \(\max_i|p_i|\) with shell size
\(\rho\). On each shell refine by finitely many smooth cutoffs
supported where one chosen edge \(p_j\) has size at least
\(c_H\rho\). Such cutoffs can be constructed from homogeneous
degree-zero comparisons of \(|p_j|^2\) with \(\sum_i|p_i|^2\);
all derivatives of order \(k\) on this shell cost
\(O(\rho^{-k})\). Use \(x\) and the other \(H\) path positions
as independent coordinates, and eliminate \(p_j=x-\sum_{i\ne j}p_i\).
This change of variables has unit absolute determinant. At finite
heat times integrate by parts the derivatives on all independent
short edges, and also the derivatives on \(x\)'s marked
Gaussian. Each transferred derivative acts only on the smooth
maximal-edge factor, the test remainder, or the cutoff:
the determinant is annihilated by all the relevant holomorphic
coordinate derivatives, even after elimination of \(p_j\).
Other independent-edge factors do not depend on the integration
coordinate. This removes **all** differentiated short-edge
singularities, whatever their heat-time ratios.

On the shell one has \(|x|\le D\max_i|p_i|\lesssim\rho\).
If \(l\) derivatives land on the test remainder, their bound
is \(C\rho^{H+M+1-l}\). The other \(M-l\) derivatives
(including any that were already on \(p_j\)) cost
\(C\rho^{-(M-l)}\) by the maximal-edge and cutoff bounds.
The net extra multiplier is bounded by \(C\rho^{H+1}\),
independent of how the derivatives were allocated.
Since \(\sum_i v(p_i)=v(x)\), replacing a maximal column by
\(v(x)\) bounds the determinant by
\[
 C_H\min(1,|x|/\rho)\prod_i |p_i|.
\]
Integrating the independent short edges against their
undifferentiated majorants contributes \(O(\rho^H)\); the
maximal edge contributes \(O(\rho^{1-d})\).
Each shell therefore contributes
\(O(\rho\min(1,|x|/\rho))\) before the heat Gaussian in \(x\).
For fixed \(x\ne0\), the number of contributing shells with
\(\rho\lesssim |x|\) is bounded, and those with \(\rho\gtrsim|x|\)
give at most a logarithm on the compact support. The summed
estimate against the normalized Gaussian of lower time \(a\)
is \(O\big(\sqrt a(1+|\log a|)\big)\).
This justifies the dyadic summation after the integrations by
parts and proves the zero limit. The implicit constant may depend
on the derivative assignment and the fixed test, not on the lower
cutoffs of the other edges.

## Independent checks

Run `python subject/foundations/bv/marked/verify_decorated_polygon_contacts.py`.
The code checks the determinant rotation, reflection, and
holomorphic-derivative identities with each dependent path edge
substitution. It also independently evaluates a Wick moment for a
decorated \((1,1)\) triangle by direct Gaussian contraction:
with \(J=u_y\bar z_x-u_x\bar z_y\) and independent coordinate
planes of covariance \(C\),
\(\mathbb E[|z_e|^2|J|^2]=12\,C_{ee}\det C\) for
\(e=x,y,x-y\).
It uses this positive moment and the remaining Schwinger radial
integrations to test finite-cutoff pairings with
\(z_e\overline J\,e^{-|x|^2-|y|^2}\), a test of order three at the
origin. All three derivative placements give a nonzero
finite-cutoff pairing and tend to zero in the sampled small-time
range with equal and unequal profiles. This is a numerical
positive-and-decay control, not the distributional proof.
