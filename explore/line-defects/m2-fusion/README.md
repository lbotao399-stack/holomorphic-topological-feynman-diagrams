# M2 line fusion in five-dimensional holomorphic Chern–Simons theory

Take finitely many parallel Wilson lines at $z=0$ and distinct $w_i$.
For a pair at $0,\tilde w$ use $\tilde w$ as the relative position.
Use $dz\wedge dw$, the defining trace of rank $K$, and later
times on the left. For the bulk loop parameter $\hbar$, Moyal
parameter $e$ and traceless cubic coefficient $\alpha$, matching
to [Gaiotto–Rapčák–Zhou](https://arxiv.org/abs/2309.16929v3)
gives
$$
 \epsilon_1=\frac{\hbar}{4\pi^2},\qquad
 \epsilon_2+\epsilon_3=-K\epsilon_1,\qquad
 \alpha=\frac{\epsilon_2-\epsilon_3}{4},\qquad
 e^2=-\epsilon_2\epsilon_3 .
$$
In particular the one-loop ghost jump and the first Wilson
fusion coefficient give the same $\epsilon_1$. The linear and
scalar commutators then recover the two-loop bulk equation
$\alpha^2-e^2/4=K^2\hbar^2/(256\pi^4)$ for $K\ge3$. In rank two
the traceless symmetric tensor vanishes.

The [separated heat calculation](separated.md) gives the complete
fusion map on polynomial jets at every rank. The [two-input faces](separated_faces.md)
derive the homomorphism identity. The translated longitudinal modes and the
inverse-square interaction of the scalar quadratic mode then fix all
transverse modes, including their regular parts.

## Direct integrals

* [Wilson graphs](kernels.md) give the complete mixed response
  to $z,z^2$, with arbitrary line jets, and the single vertex
  at every determinant power. Each of the two time orders of
  a repeated line contributes half of the symmetrized result.
* [Three distinct lines](three_lines.md) give a simplex average for the
  full second transverse mode with arbitrary polynomial profiles and
  longitudinal jets. The unbarred answer follows by Jacobi and an
  explicit divergence on the simplex.
* [Colour and coproduct](coproduct.md) derive the same answer
  from the first commutator. The identity matrix couples to
  $e\,t_{m,n}$. The [profile calculation](profiles.md)
  extends the agreement to $zh(w),z^2h(w)$ for every polynomial
  $h$, including regular terms in $\tilde w$.
* [Ordered jump](jump.md) gives the full binary tensor on
  arbitrary ghost polynomials and separates the two orientation
  and normalization issues in earlier formulas.
* [Scalar cubic](projection.md) determines the third-order
  coefficient from two independent expansions of the fourth-order
  equation. In the projected basis it is $-e\hbar^2/(1280\pi^4)$.

## All orders

The [matrix two-ghost calculation](ordered.md) proves the ordered
Wilson relation on holomorphic jets at every rank and every order.
The [oscillator calculation](colours.md) reconstructs the bulk cubic
one determinant power at a time. The triangle, three square placements
and six ordered trees give the full quadratic coefficient and both
scalar channels of the cubic at symbolic rank.

The [bulk interaction](bulk.md) and [regular algebra](regular.md)
are polynomial in each homogeneous degree on the same surface.
At either $e=0$ specialization the scalar modes form a free
central polynomial factor. Setting $e=0$ directly in the larger
algebra would lose those observables.

## Symmetries at the two commutative ends

The [first scalar response](scalar-response.md) is exactly the
Moyal bracket at $\epsilon_1$ for every $K$. For $K\ge2$ it gives
[all derivations modulo inner ones](derivations.md) of the
traceless line algebra. Classically every polynomial vector field
acts. The [one-loop test](anomaly.md) at a point $p$ gives
$-K(\partial_zP+\partial_wQ)(p)C_2$ for the field
$P\partial_z+Q\partial_w$ and constant colour Casimir $C_2$.
Every field of zero divergence lifts to all orders. The same
test identifies the full loop-parameter torsion in degree-two
Hochschild cohomology.

There is [no filtered Lie lift](no-lift.md) of the outer symmetry.
The [ordered triangle](outer-action.md) separates two exchanged
colour channels by a factor $-6\epsilon_1$ on the indicated block.
A [six-loop test](line-response.md) on a defining or dual line
isolates $-2835(K^6-1)\epsilon_1^6 T_{0,0}(X)$ on the linear
current $T_{1,0}(X)$. No lower-loop term enters this test.

On two defining lines the [cubic and quintic singlets](pair-spectrum.md)
generate all rotation and colour invariant polynomial Dunkl operators.
The [full Weyl expansion](singlet-symbol.md) has strictly opposite
interaction signs in the two exchange channels for $\epsilon_1>0$.

## Rank one and the supported model

At rank one the [normalized bulk cubic](../../sugra-11d-qme/curvature-coupling/fourth-order/planar-bracket/triality.md)
is invariant under all permutations of $\epsilon_1,\epsilon_2,\epsilon_3$.
The same cubic solves the planar restriction of the eleven-dimensional
master equation. The [ribbon calculation](../../sugra-11d-qme/curvature-coupling/fourth-order/planar-bracket/triality.log)
checks the terms at two loops through determinant power nineteen.
The [point-split interval](../../sugra-11d-qme/curvature-coupling/fourth-order/planar-bracket/endpoint.md)
reproduces these coefficients from the affine Yangian and the two
endpoint integrals under the stated local prescription.
The [two-ghost relation](../../sugra-11d-qme/curvature-coupling/fourth-order/planar-bracket/interval_all.md)
holds at every order with arbitrary time-independent holomorphic
jets, before projecting to a fixed word length.

For [three M2 orientations on a fused M5 pair](../../sugra-11d-qme/curvature-coupling/fourth-order/planar-bracket/m2-tripled.md), the mixed inverse-square potential agrees with the separated heat integral. The full current product is a determinant. Its lowest nonzero level detects an [integer-ratio selection rule](../../sugra-11d-qme/curvature-coupling/fourth-order/planar-bracket/m2-screening.md).

For [two parallel M2 endpoints](../../sugra-11d-qme/curvature-coupling/fourth-order/planar-bracket/m2-endpoint.md), the Wilson terms cancel the commutator at each bulk zero. Four coefficients of the regular part after stripping the endpoint power already detect a nonzero commutator for $\epsilon_1\epsilon_2\epsilon_3\ne0$ at every nonzero area of the two axial modes. The [collision zeros](../../sugra-11d-qme/curvature-coupling/fourth-order/planar-bracket/m2-zeros.md) measure the choice of M5 orientation.

For the [supported formal-disc model](formal.md), the
[filtration](filtered.md) and [rotation argument](rigidity.md)
determine the restricted line algebra from the first-order
calculation. The hypotheses on the supported observable model
are explicit. The algebraic fusion homomorphism is determined
by the low modes over the torsion-free family. The separated calculation uses the
heat prescription after spatial moments. Extending across coincident
lines or to arbitrary supported observables is a separate problem.

## Line representations

At nonzero $\hbar$ no finite state space carries nonzero
[traceless colour](modules.md). With arbitrary multiplicity,
the [isotypic classification](highest.md) covers complex highest
weights, including singular ones. Symmetric and exterior powers
require opposite signs of the [transverse commutator](oscillators.md).
Rank two admits a central square-zero extension at the double root.

The [collision calculation](collision/) realizes these powers
by restricting a polynomial extension of defining lines.
It gives the full signed image for arbitrarily many remaining
sites, the two opposite pole choices of the matrix-model
pairing, and the physical invariant subspaces and excitation
threshold at the determinant specialization.

## Replay

Run with Python 3, python-flint and SymPy in this directory from a checkout
including `deepen/moyal`, `deepen/deform/code` and `deepen/o3/code`.

```bash
set -eo pipefail
for t in separated separated_limits three_lines kernels coproduct heat moments sites projection chain modules colours scalar_response no-lift pair_spectrum singlet_symbol
do
  python3 -B "$t.py" | cmp - "$t.log"
done
```

| Check | Recorded output |
|---|---|
| Separated current determinants, both component choices and boundary permutations | [separated](separated.log) |
| Three-line divergence, trace words and 1,512 jets | [three lines](three_lines.log) |
| Short and long limits and integrated coefficients | [separated limits](separated_limits.log) |
| Exterior products, beta moments and determinant derivatives | [kernels](kernels.log) |
| Cyclic words, both orders, scalar shifts | [coproduct](coproduct.log) |
| Heat normalization, Wick signs, colour units through rank four | [heat](heat.log) |
| Ordered triangle and Laurent coefficients | [moments](moments.log) |
| Independent site representation and triple coefficients | [sites](sites.log) |
| Two theta topologies before trace reduction | [projection](projection.log) |
| Ordered interval moments and symbolic trace contractions | [colours](colours.log) |
| Exterior assignments, differential, cubical signs | [chain](chain.log) |
| Highest weights, matrix units, all-jet relations and rank two | [modules](modules.log) |
| Scalar response, translations and single-line oscillator | [scalar response](scalar_response.log) |
| All rotation shifts at ranks two through eight | [filtered obstruction](no-lift.log) |
| Both exchange channels at symbolic rank | [pair spectrum](pair_spectrum.log) |
| Arbitrary-degree Weyl formula and signs | [singlets](singlet_symbol.log) |

Independent AI checks supplied the time-order, matrix-unit and
site tests, the separate fourth-order contraction and the
interval comparison. An independent representation check extended
the finite-colour argument to complex highest weights.
Independent checks of the rotation shifts, the symmetry
classification, the one-loop test and the two-line Weyl calculation
were supplied by `six_recheck` and `ten_check`.
Each executable check above was replayed after integration.
