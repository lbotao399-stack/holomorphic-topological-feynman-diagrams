# Review of the three-star periods and original kernels

The [all-level argument](../../explore/circuit-general/three-stars/periods.md)
gives the exact scalar span on \(K_{3,3}\) with one added edge, for positive
integer powers satisfying strict convergence. The
[three historical kernels](../../explore/circuit-general/three-stars/kernels.json)
use level seven. I checked the triangle recurrence and diagonal cancellation,
tested the finite-part reduction separately, and evaluated the original
sums in two coordinate systems. The [replay](verify_20261213_three_stars.py)
and [receipt](2026-12-13-three-stars.json) give the details.

## All-level proof

For a triangle with powers \(u,v,w\) at \(0,1,z\), the simplex integral
gives the dimension shift directly. Differentiating in the squared
distance between the first and third points multiplies the higher
triangle by \(-uw\) and raises those two powers. Differentiating in the
squared hub separation instead uses homogeneity of degree \(q-u-v-w\).
The equal-power seed follows by inversion about the third hub. The
normalized shifted Gaussian moment with numerator \(|p|^{2(q-3)}\)
gives the falling gamma ratio in the
[triangle calculation](../../explore/circuit-general/three-stars/triangles.md).
The unit length of the added edge removes its distance dependence but
leaves its \(\Gamma(q-\alpha_e)\) factor.

In the paper's notation the coefficient of \(F\) in a triangle has
denominator \((z-b)^{2q-3}\) and polynomial numerator of degree at most
\(2q-3-w\) in \(A,B\). The dependence on \(w\) is important. Inversion
about \(z\) adds \(q-1-w\) to the bound \(q-2\) from the triangle with
third power \(q-1\). In the other inversion the factor \(A^{q-2}\)
clears the denominators in \(P(1/A,B/A)\). A derivative in \(A\) or
\(B\) increases the degree bound by one. The hub derivative increases
it by two. Exact polynomial division verifies the claim on all 2,530
convergent triangles through level eleven.

The shift \(F\mapsto F+h\) commutes with differentiation at fixed \(b\).
Unshifted factors have regular diagonal expansions. Boundedness near
each real third hub in \((0,1)\) excludes a leading negative power.
Separate continuation about zero and one makes the two constant
logarithms algebraically independent over rational functions in \(b\)
in the sense needed here. The coefficient linear in \(h\) in the
complete integrand therefore has at least \(2q-2-(2q-3)=1\) power of
\(z-b\). A total derivative has zero Laurent residue at fixed \(b\).
After eliminating higher poles, only the terms linear in \(F\) at a
simple diagonal pole can contribute to that shifted residue. Their
coefficients cancel separately for every pair of logarithm powers.

For the cubic part the polynomial numerator survives division at
\(z=b\). Tangential differentiation of a polynomial primitive of the
coefficient removes the remaining simple diagonal pole. This leaves
no ordinary cubic simple-pole pair. The
[ordinary table](../../explore/circuit-general/three-stars/ordinary.md)
then supplies only rational combinations of
\(1,\zeta(3),\zeta(5),\zeta(3)^2\). The four level-three scalar
rows numbered \(0,1,2,4\) have determinant \(-5/24\). Multiplication by
\(U/U\) puts each convergent period in the span at the next level
because every summand is positive and bounded by the input integrand.
The conclusion requires no arithmetic independence of the four numbers.

## Circular cuts and whole-integrand inversion

The horizontal edges of the strip have opposite orientations and
endpoints even in the strip width. Their difference has odd Laurent
powers only. On each circle the angular cutoff has half-angle
\(\arcsin(\delta/\rho)\), odd in the strip width \(\delta\) for fixed
radius \(\rho\). Averaging the two contour deformations cancels the
simple-pole detours. Higher orders give zero or odd powers of the
half-angle, hence zero constant. This verifies the prescription in the
[boundary calculation](../../explore/circuit-general/three-stars/boundary.md).
On every quadruple \(i,j,k,l\in\{-3,-1,0,1\}\) and all twenty
allowed triples of transcendental powers, direct single-valued integration
agrees with the rational reductions and boundary terms. All 5,120
comparisons include every period channel.

For a separate check of the final integral, transform the **entire**
absolutely convergent sum by \(z=1/u\) before introducing any excisions.
For \(v=\bar u\), the Jacobian is \((uv)^{-2}\), the diagonal becomes
\(-(u-v)/(uv)\), and \(F,X,Y\) become \(-F,-X,Y-X\).
The code checks the involution on every term after exact collection.
Individual divergent terms do not need to be invariant under changing
the outer and inner cuts.

In these new coordinates a simple diagonal term with cubic power may
have coefficient \(b^k\) with \(k\le-2\). The replay integrates the
derivative along the real direction of
\(b^{k+1}F^3/((k+1)(z-b))\), evaluating the remaining two terms by
the direct ordinary primitive using

\[
\frac{(\partial_z+\partial_b)F}{z-b}
=\frac{Y}{zb}-\frac{X}{(z-1)(b-1)}.
\]

This extra reduction is only needed in the inverted calculation.
Both orientations give the same four rational coefficients.

| Graph | Original scalar terms | Plane terms | Inverted plane terms |
|---:|---:|---:|---:|
| 57 | 208,098 | 6,511 | 6,686 |
| 61 | 158,394 | 6,179 | 6,349 |
| 65 | 231,639 | 6,195 | 6,474 |

The two evaluations share the original numerator archives, triangle
assembler and Stokes routines. The inversion and the extra diagonal
reduction are independent checks of the final integration. The original
source reconstruction has its own checks for
[57 and 61](../../explore/circuit-general/three-stars/original_57_61.md)
and [65](../../explore/circuit-general/missing-core-scalar-20261209/README.md).

## Reproduction and assessment

From the repository root, use the reconstruction dependencies and
Python with python-flint. If the first two archives are already present,
the first command accepts the additional option <code>--verify-archives</code>.

~~~sh
python -B explore/circuit-general/three-stars/original_57_61.py --output /tmp
python -B notes/reviews/verify_20261213_three_stars.py | diff - notes/reviews/2026-12-13-three-stars.json
~~~

I recommend a single **\(1/8\) increment under A2** for the uniform
non-wheel scalar theorem with its current upper bound and the three
complete historical evaluations together. The previous low-level tables,
original numerator reconstructions and alternate integral evaluations
receive no additional credit. The eight other historical two-dimensional
kernels remain open. The lower bound concerns the scalar span and does
not establish sharpness for each prescribed current word.
