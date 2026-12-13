# Review of primary-vector sewing on the flat threefold

I checked the [all-order argument](../../explore/physics/anomalies/ks-exchange/transverse.md)
and evaluated 38 signed five-input boundary identities. The
[independent replay](2026-12-13-closed-stokes.py) gives 175 nonzero
face integrals, including 161 faces with two closed spokes. All 38
signed sums vanish exactly. The [receipt](2026-12-13-closed-stokes.json)
records each value, inner and outer loop numbers, closed spoke count
and the outer power of the coupling.

## Why the transverse restriction is stable

A closed spoke of covector $y$ contracts its two ends by the matrix
whose entries in the coordinate basis are $\det(e_i,e_j,y)$.
Multiplication by $y$ on either side gives zero, without any condition
on the other endpoint. At fixed outer currents the far endpoints of
several spokes can be coupled by a single outer tensor. Applying the
spoke matrices still places that tensor in the tensor product of
the individual annihilators of the spoke momenta. Expand it in
decomposable tensors there. Multilinear vanishing of the inner cochain
on transverse waves therefore suffices for the entire sewing. If the
momentum on a closed spoke is zero, the matrix itself is zero.

This also makes the result independent of the chosen polynomial
extension of the corrected sphere away from transverse vectors.
For the two internal slots of a sphere on a cycle, let $u$ be its
external vector, $p$ its momentum and $a,b$ the internal test
vectors. Let $y_-,y_+$ be the incoming and outgoing currents.
The two ordered extensions of the correction are
$$
 -u(y_-)\,a(y_+)\,b(p),\qquad
 u(y_+)\,b(y_-)\,a(p).
$$
They agree on transverse inputs because $p+y_--y_+=0$.
The replay exchanges the two polynomials at each individual corrected
vertex and compares the entire contraction on each face, giving
400 exact identities before integration.

The assumed internal closed pairing in this sector propagates only
primary vectors. The linear descendant operation multiplies the
divergence by the descendant variable, and vanishes on each transverse
plane wave. No external descendant is used in the induction. This
is a consistency proof for the stated local vertices, propagators
and external inputs. It does not give obstruction identities with
nontransverse primary waves or external descendants.

## Which terms survive at the first possible order

For an outer rooted graph with $h$ cycles, remove the root. If a
remaining component has $V$ vertices and $E$ edges after its root
spokes are restored, its cycle count is $E-V$. The rank condition
gives $E\le(3V-1)/2$ and the tree case satisfies the same inequality.
Summing over components with $2h+1$ vertices and $3h+1$ edges leaves
room for just one component. Thus at most $h+1$ edges are spokes.

If $s$ spokes are closed, $j$ exterior vectors remain outside, and
$d,v,t$ count outside disks, spheres and corrected spheres, the
added exponent is
$$
 h+(d+v+j-s)/2+t .
$$
For $h>1$ the bound on $s$ makes this positive. At $h=1$ the only
borderline case has $s=2$, which requires a closed incident vertex.
At $h=0$ the two possibilities at zero exponent are a gauge bracket
and a disk with a closed spoke and two gauge inputs. The latter
produces the vector acting on $z$ by $\det(q-p,z,p+q)$ times a
nonzero scalar when the colours have nonzero pairing. Varying the
difference at fixed nonzero sum spans its entire transverse plane.
There is no rank claim when the sum vanishes. Polynomiality extends
vanishing there by continuity from nonzero sums. One can perturb a
zero momentum in its vector's annihilator and adjust a nonzero
momentum for conservation, varying its vector continuously to stay
transverse. If all momenta vanish, positive degree already suffices.

I also checked the induction by external species. Automorphism
invariance leaves only the bracket tensor on three gauge inputs,
and its momentum symmetry kills the one-vector sector. The
three-vector sector has one gauge input and hence vanishes. In the
zero-vector sector the ten powers of minors are independent from
degree two by the mixed monomials, then the pure powers and constants
in the displayed three-variable frame. For two vectors, additivity
in a gauge momentum forces a linear polynomial. The determinant
power at string order four or higher excludes it. With four vectors,
the response plane above is spanned by the sole pair of gauge labels
in the five-input test. These arguments retain the stated simple
gauge algebra, nonzero quartic factorization and lower-order
calibrations. The explicit low-order seeds are essential.

## Independent face calculation

For a shrinking induced edge set $A$ put $B$ equal to the remaining
edges. Start from the original incidence matrix $D$ with vertex rows
and the final vertex removed. Choose an integral cycle matrix $C$
whose first $b$ rows are supported inside $A$ and whose other rows
restrict to a quotient cycle basis. For row $i$ use the active
edge set $E_i=A$ inside and $E_i=B$ outside. This is obtained by
dividing only the inner voltage equations by the shrinking length
scale and setting the scale to zero. Solve for currents using the
generally nonsymmetric matrix
$$
 G_{ij}=\sum_{e\in E_i} C_{ie}t_e C_{je}.
$$
The matrix is block triangular. In particular the outside currents
do not depend on the inner times. The replay checks every limiting
voltage equation and every original vertex balance.

In cycle-major order the derivative matrix before multiplication
by $-G^{-1}$ on each of three directions has entries
$C_{ie}y_{e,a}$ on $E_i$ and zero elsewhere. Omit the final
column of each active block for its time section. The three copies
of $\det(-G^{-1})$ cancel the explicit geometric sign $(-1)^L$
and leave the inverse third power of $\det G$. The remaining sign
is that of the stacked incidence and cycle rows times the outward
Jacobian. The latter determinant is computed with columns in order
radial, negative shrinking derivative, inner section and outer
section. Independently, the inner trivalent word is contracted
to its four residual symbols and placed after the outside ordinary
triples. Forward tail-head removals with the two separate incidence
signs give the same common minus sign on every contributing face.
The scalar integrations use the
[original-time simplex method](2026-12-13-closed.md). Common
couplings, fixed gauge factors and the global word sign can be
omitted in each fixed graph's zero sum.

| Five-input graph | Patterns | Nonzero faces |
|---|---:|---:|
| Vector pentagon, every subset of corrected spheres | 32 | 160 |
| Square with a bridge ending in a primary or corrected sphere | 2 | 4 |
| Square with an open or closed leading spoke | 2 | 4 |
| Two-loop theta with simultaneous closed spokes | 1 | 5 |
| Two-loop theta with a closed bridge | 1 | 2 |

For example the two-spoke theta has the exact signed boundary sum
$$
 \frac{41}{25}+\frac{3428}{2025}+\frac{17}{75}
   +\frac{136}{2025}-\frac{272}{75}=0 .
$$
The last face has one cycle in each factor and closed spokes at
both boundaries of the inner square.

## Assessment

I support a further $1/16$ on B5 for the restricted all-order
consistency argument and primary-vector sectors together. This
excludes the already reviewed order-three gauge computation. The
scope is the flat translation-invariant model on the specified
propagating fields. Neither the global theory nor the complete
descendant equation is established.

Run from the repository root with the
[order-three reviewer](2026-12-13-closed.py) and its dependencies.

~~~sh
python -B notes/reviews/2026-12-13-closed-stokes.py
~~~
