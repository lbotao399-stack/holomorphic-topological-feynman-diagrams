# Transporting the three pairings to one ordered contact

Use the principal-part map $\mathcal P$ and the
[negative Laurent polynomial at infinity](source-poles.md#moving-the-pole-at-infinity).
On the ordered pairs $(12),(34)$ take the affine residues after
this change. Apply the two transposes and pair exchange, including
the jets, and use the full Dirac trace in $G_{\rm pair}$.
Write $G$ on ordinary diagrams for the sum of Hessian placements
with scalar trace $128$ on closed spin components.

On an ordinary four-spinor term suppose one of its two original
paths has exterior degree $d$ and within-pair momentum order $u$
satisfying
$$
                              d+2u\le5 .                          \tag{1}
$$
Here the order is measured at fixed **original** pair sums.
Every coefficient can be decomposed in those two orders.
The ordered contraction after moving the pole is then $G$
modulo $m-l\ge7$ on the remaining pair, with $2m$ exterior
degree and $l$ its relative order. There is no upper bound on
the other path. The assertion includes metric links between
the paths.

## The four finite crossing roots

Separate alternation of the slots from the projection by the
even sign flips. For a fixed permutation choose any signed lift
of determinant one. Averaging its coset over the flips implements
the simultaneous extension from positive chirality by reflection
and zero mixed blocks, by the [quarter-turn test](saturation.md#alternation).
The projection is independent of the lift. On a crossing, all
these poles are finite. Indeed an isotropic plane of this pairing
splits as two null lines in its two coordinate planes. Neither
line has a nonzero vector in either one of the original coordinate
planes. Such a split cannot be the plane at infinity for the
original pairing. The four crossing roots are the two choices
for each of the other two partitions.

The affine residue on a crossing is exactly the
[inverse Clifford trace tensor](paired-wheel.md#crossed-pairings-of-an-arbitrary-coefficient),
with the indicated orientations and signs. We prove this also
in the formal diagrams, where evaluation in dimension sixteen
would not by itself suffice.

Allow the orthogonal dimension $N$ to run through multiples of
sixteen. Replace the vacuum weight $-16$ by $-N$ and the Dirac
dimension by $2^{N/2}$. At each such dimension the principal-part
formula evaluates the ordered pair at its root, since $a!$ times
the coefficient of order $a$ of the empty-bridge exponential is
exactly its $a$th power. Rotating the evaluation is the ordinary
rotation of the spinor tensor. The parity and quarter-turn
calculation holds in these dimensions by the same graded
exchange and trace, with $\cos(\pi/4)^N=2^{-N/2}$. Thus the
crossing is the inverse tensor of the even Clifford trace form
in that dimension. Equivalently, testing on the first pair
by an even operator gives the open path through that operator
on the second pair.

Fix the exterior degrees on both output pairs and all original
labelled metric contractions. In the affine chart each rotation
acting on a principal part has a lower triangular frame factor
holomorphic at the pole. Its coefficients through any fixed
Taylor order involve the vacuum character raised to power $N$
times polynomials in $N$. Indeed the nilpotent part is the mixed
contraction on the bounded number of nonempty ends, the torus
on those ends has fixed weights, and only the vacuum multiplier
has variable exponent. The canonical differential and change
of coordinate are independent of $N$. The exponential in the
affine residue is finite at these two exterior degrees. Each
closed orthogonal label loop contributes $N$. This argument
also allows a pole of order $a+1$ for $a$ empty mixed bridges.
On the inverse-trace side the same statement follows directly
from the alternating metric tensor and $2^{-N/2}$.

For large $N$ the metric diagrams at these fixed degrees are
independent after the exterior projections. A difference of
coefficients is a finite sum of powers of nonzero constants
times polynomials in $N$, zero for all sufficiently large
multiples of sixteen. On this progression each summand is
annihilated by a power of the forward shift minus a nonzero
constant. The product recurrence has nonzero constant term
and propagates zero backwards to $N=16$. This proves the
formal crossing assertion, including output degrees above
sixteen. No basis of a degenerate trace form is inverted.
Contraction now gives the ordinary open Clifford word, with
no factor of $1/2$.

## The two parallel roots

For a parallel permutation four of the eight even flips
preserve the chosen null plane. They flip both axes in each
chosen pair or neither. Their action on the affine residue is
the identity, since the two exterior degrees are even. This
can also be checked on each metric diagram by the same
large-dimension argument. The contribution at zero is one
half of the original ordered tensor. The full Dirac trace
therefore gives precisely the prescribed $128$ on the closed
component.

The other four flips send zero to infinity. They interchange
creation and annihilation inside both original pairs. The Weyl
frame at infinity also exchanges the two species. In this
frame the flipped creation spaces are therefore the two
opposite creation species, with the original pairing order
interchanged. More explicitly, the flip of one axis on each
plane takes each creator to its own annihilator up to sign.
The inverse Weyl element sends this annihilator to the other
creator, up to sign. The exchange of isotropic complements
is exact, so no lowering is needed in this change of basis.
The coordinate changes by a constant times inversion.

Let $a$ be the number of empty mixed bridges in a homogeneous
term at the original pairing. In the opposite frame the
nonempty ends corresponding to the path in (1) number $d-a$.
The pole has order $a+1$. Consequently its negative Laurent
polynomial has [local grade](ten-grade.md#two-orders-at-infinity)
on the corresponding momentum pair
$$
                      (d-a)+(a+1)+2u=d+1+2u\le6 .
$$
Here a meromorphic term is graded by the same formula as a
regular one, with signed parameter order. The inequality
persists under $d_S$ by the local action formulas.

When moving this pole, the new finite residue from that
Laurent polynomial has $17-(d-a)-(a+1)=16-d$ ends on the
specified pair by the [transition formula](ten-grade.md#local-primitive-and-the-paired-residue).
The residue theorem is used coefficientwise in exterior
degree. This pair cannot be traced against five actions. If
left external it has order at most $u$ and is discarded by
the same formula and negative transpose. Together with the
finite crossings and the original alternation this proves
the assertion. It gives separately the low local grade for
the pole moved from infinity.

## Arbitrary tenth bracket and the old metric replacements

The new pair of $\beta J_2$ is the bracket $Q=[\Psi,\Psi]/2$.
It has $d=2,u=0$ even with arbitrary derivatives on the whole
bracket. In the [rational Jacobi insertion](ten-principal.md#the-rational-jacobi-insertion)
the basic four-spinor tensor has no ordinary matrix labels.
Each pairing of the metric Jacobi tensor uses two plane actions
with both indices tied across the pairs. Its principal parts
thus have pole order at most three at infinity, and the rational
primitive has the same bound. It has zero nonempty ends.

Inserting any old even Clifford operator on a fourth slot keeps
the grade on the pair **avoiding that slot** at most three.
In the opposite frame each extra creator counted in this grade
costs one power of the local parameter, by the two-order
calculation. This applies successively to the plane actions,
including their lowerings. The other three momenta occur through
their sum, so the avoiding pair has no transverse order.
Thus both the moved bracket pole and its rational Jacobi term
are low for the same local quotient. This works on the full
$J_2$ of the [all-grade equation](high-ten.md).

In the ordinary six-to-four hexagon on three original bracket
or metric pairs, two cut flags leave at least one whole pair.
For a metric the two momenta enter as
$r\wedge r'=(r+r')\wedge r'$, so $d=0,u\le1$. For a bracket the
preceding count applies. The simplex currents of the cut flags
use only the five additional inputs. These statements prove
(1) for the [three metric replacements](ten-principal.md#restoring-the-metric-terms)
and for the right side of their equation. Their subsequent
contraction vanishes by [exchange](six-contact.md#the-source-before-evaluation).
They also apply to any tree leaving or inserting such a pair.
