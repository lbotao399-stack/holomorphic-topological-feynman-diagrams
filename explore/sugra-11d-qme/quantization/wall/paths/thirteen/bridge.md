# An exterior-power lift of the extra skew cut

For the two [eighteen-label tests](dvol.md#the-extra-cut) there
are lifts of the **two-spinor** answers with
$$
               B\Delta_{3,1}=B\Delta_{2,1}=0                     \tag{1}
$$
on formal traces. Both lifts use the original powers, heat
coefficients and cuts. Their evaluation on the spinors agrees
before applying the pure hexagon $B$. There is no change of a
pure lower input. The argument uses the heat identity on a
metric cubic with an extra representation. No solution of the
quantum equation for that cubic is assumed.

## Which line to change

Let $m=4$ for the order-three input $C_6$ and $m=3$ for the
order-two input from the mixed tangent at ten. Take the
independent test of the extra skew cut. Label its insertion
by $0$. It has one dynamical skew flag and $2m-4$ spin flags.
At four the two spin pairs each carry one skew action, with
derivatives only on the whole pair. At three the one pair
can carry a general Clifford word and any derivatives.
Keep all other labels and coefficients passive until the
calculation is over.

In the [possible volume terms](dvol.md#which-traces-can-differ)
one open spin path and one closed spin path remain in the
inner answer. There is a distinguished skew line between them,
allowing arbitrary bivalent skew sites on it.

* At $m=3$ the closed path runs on two theta arms from $0$ to
  an ordinary cubic. On the third arm, starting from $0$,
  the two external spinors change skew to spin and back.
  The distinguished line runs from the last change to the
  ordinary cubic.
* At $m=4$ the closed path runs from $0$ through both ordinary
  cubics and back to $0$. Indeed a single-endpoint return has
  at most six actions. The two arms joining the mark to one
  cubic are spin and skew, and those joining it to the other
  start as two spin arms. One of the latter changes into
  a skew arm at the further external spinor. Its skew portion
  is the distinguished line. The other external spinor is at
  $0$. A closed path through both cubics here uses the whole
  old pair. A crossing through the uncut spinor is open.

Use the skew triple vertex on the intervening ordinary sites,
or equivalently transport by the adjoint representation.
In dimension sixteen this representation identifies with the
fourteenth exterior power of the orthogonal vector space $V$.
Use the identification sending a plane with spin action $T$
to the fourteen-form with Clifford action $\Gamma T$, where
$\Gamma$ is the oriented Clifford volume element with
$\Gamma^2=1$ and positive eigenvalue on $S^+$. In the
orthonormal frame of the [plane calculation](../four-spin/jacobi.md#contraction-with-the-jacobi-tensor),
$T$ is half a product of two generators, so $\Gamma T$
is half a signed product of the complementary fourteen.
The identification intertwines the two actions because
$\Gamma$ commutes with every skew action. It preserves the
plane metric when the coordinate fourteen-forms have the same
squared length as the coordinate rotation planes.

Replace just the distinguished line by the exterior representation,
including its inverse metric, the two endpoint actions and
all intervening transport. Use ordinary Clifford multiplication
on the open path and scalar trace with dimension $128$ on the
closed path. This defines the lift of $\Delta_{m-1,1}$ in (1).
Indeed in dimension sixteen the closed trace has gained one
$\Gamma$, so is precisely the missing half-difference of
chiral traces. The open path has gained the other $\Gamma$,
which acts by $+1$ on the positive spinors. Both endpoint
matrices are skew under transpose, including the fourteen-fold
products. Thus reversal and the two assignments of the old
pairs have the original signs. This prescription is polynomial
in the metric contractions of the ordinary external labels.
It includes the full open Clifford word before imposing the
output cutoff. The old uncontracted skew and vector jets
stay positive. A constant insertion on a new bivalent skew
site acts by a fixed matrix on its representation, so the
[adjacent heat composition](../../heat.md#relative-tests-in-the-wall-operation)
kills that site also on the changed line. Thus no new zero
jet is required on the skew arguments. The argument commutes
with projecting the two spin slots by negative transpose.

## A coefficient of the heat identity

Take the orthogonal dimension $N$ sufficiently large and divisible
by eight. In the [all-open heat identity](../../heat.md#the-two-identities)
keep only the wall gauge fields. Write $\mathfrak h$ for the skew
algebra and $W=\Lambda^{14}V$. Use $\mathfrak h$, $W$ and two
Dirac spin representations as orthogonal summands. Keep the
ordinary skew and spin metrics. Multiply the plane-matched metric
of $W$ by $z^{-1}$ for an auxiliary parameter $z$. Use these
alternating cubics, specified by their metric actions:

1. The skew bracket and the skew actions on all three other
   summands, using the indicated metrics.
2. A $W$ flag and two spin flags of the same species, with
   action one half the antisymmetric fourteen-generator product
   on a coordinate fourteen-form. Choose a sign for this cubic
   separately on each species.

At $0$ sum each old spin bilinear over the species independently.
All matrix and derivative placements are unchanged. Take the
difference of the sign choices $(+,+)$ and $(+,-)$. Differentiate
$\mathcal F'\mathcal F=0$ by the insertion, keeping **both**
terms as in the [left-parameter rule](../four-spin/second-spin.md#the-signed-correction).
Take the coefficient linear in $z$, at $m$ total loops, with
only ordinary skew fields external. Subtract the same identity
with the dynamical skew field of the probe replaced by a passive
test and then restored.

This last difference selects exactly the cuts of that flag.
For graphs in which it stays external the passive field and the
dynamical field give the same derivative polynomial. If the flag
is replaced by the skew bracket with both new fields external,
there are two orders of the tree and the other contact.
They cancel by the odd product rule. Equivalently, on an
integrated product with that external factor, the external
tree differential anticommutes with the odd contact acting on
the other flags. This holds before distributing any derivatives
of the product. All other terms have an internal continuation of
the skew flag or use a cubic with its two other flags internal.

A $W$ propagator contributes $z$, and a cubic with two $W$ flags
contributes $z^{-1}$. Since no $W$ flag is external, the power
of $z$ is half the number of cubics with **one** $W$ flag.
Thus there are two of these, labelled $1,2$, each with two
spin flags. Joining the spin flags along their propagators and
the prescribed old pairs partitions them into circuits. Each
circuit has one species. The sign difference is zero if $1,2$
belong to the same circuit. On distinct circuits it gives
$4$ times the usual factor of two for each further circuit.
This count uses independent species sums on bilinears, so
there is no projection requiring a prescribed species on either
old pair.

## Both orders of contraction and the Hessians

Expand the two contacts back to the original cubics. Suppress
bivalent sites with one ordinary skew argument. First suppose
there is no vertex of internal valence one. The total excess
of the internal valences above two is $2m-2$. Vertex $0$
has valence $2m-3$, and vertices $1,2$ are trivalent.
Exactly one further trivalent vertex $3$ remains. The skew line
from $0$ ends at $3$. The possibilities at $3$ are two spin
flags, two exterior flags or two further skew flags. The latter
two skew flags must join each other. In the exterior case allow
also a separate exterior loop at $3$. These cases include all
possible additional closed exterior circuits, since an entirely
bivalent one would be disconnected. An internal leaf is possible
only at the zero-loop bracket with two external skew arguments
on one cubic. Its only effect, apart from the cancellation
above, is to replace a skew argument by a bracket. This is a
single skew action at the bivalent site on which it acts.

For a positive-loop contact the core is connected and has
neither a bridge nor an articulation by the
[time-row test](../four-spin/third-contact.md#topology).
In particular a single returning arm at one vertex must be the
whole contact. A positive-loop inner contact therefore takes
whole arms only. A proper selection must itself pass this
test and the remaining arms must pass it after the selected
vertices have been identified. The inner contact contains $0$
for a composition of derivatives and omits it for a Hessian.
A tree between core vertices contracts one edge, with the
same test on the remaining arms. A tree on a subdivision site
leaves the same core in one positive-loop operation, possibly
with a fixed skew action at a prescribed position. If a tree
joins two ordinary cubics with an external skew argument,
the sum over pairings vanishes by equivariance of the other
cubic under the skew action. This is the Jacobi tensor with
at least one skew entry, including when the other entries
are exterior and spin flags. In particular a tree merging
two subdivision sites supplies no two-action exception. These rules
also allow a tree on a bivalent site adjacent to the marked
vertex. Thus a tree between two ordinary vertices is included
even if their Jacobi tensor is nonzero.

Here is the vanishing test on this finite list. Take a circuit
through $1$ or $2$ with just two vertices and two parallel spin
arms, **both arms in the same operation**. Exclude the circuit
through $0$ at $m=3$ from this test. The other endpoint is an
ordinary skew action or one whole bracket at $0$. The
[parallel-arm calculation](../four-spin/four-arms.md#the-relative-action)
allows at most four additional Lie actions after summing
assignments on these arms. An isolated one-loop operation with
both endpoints has just four further sites. A tree on a fixed
subdivision gives at most one more action, since one may split
the ordered exponential at that position and conjugate the
inserted action separately. A skew bracket replacing a bivalent
action remains one action. Thus there are at most six actions
against the fourteen-form. The scalar trace vanishes, since
at least seven are needed. For a single-vertex circuit through
$1$ or $2$ there are at most five further hexagon sites, also
insufficient.

The parallel test still works when the two arms are in the
outer operation and one endpoint was part of the contraction.
The inner polynomial depends on their momenta at that endpoint
only through their sum. The original vertex there was
undifferentiated or carried the whole bilinear derivative.
The inner Kirchhoff sources use the sum at the original
vertex as well. Redistributing ordinary sites between the
two arms at fixed fractions leaves this sum unchanged by the
equal-voltage formula, and leaves the currents off those arms
unchanged. If the arms are in the inner operation the same
argument works at arbitrary fixed outer sources. The marked
end of a circuit through $0$ at $m=3$ need not have this
property, which is why that circuit was excluded. The
estimate requires no common scale between the two operations.

The [enumeration](bridge.py) pairs the spin flags, retains
distinct circuits at $1,2$, and tests every subset of arms.
The table records the surviving spin circuits up to exchange of
$1,2$. A list of vertices denotes a circuit in cyclic order.
The last column gives the sole outer arm.

| $m$ | Closed inside | Split between operations | Outer arm |
|---:|---|---|---|
| 3 | $(0,1)$ | $(2,3)$ | $2$ to $3$ |
| 4 | $(0,1,3)$ | $(0,2)$ | $0$ to $2$ |

In particular neither the zero-loop Jacobi Hessian nor any
positive-loop Hessian survives. For each row the split circuit
has two choices of the outer arm. They are just the labelled
placements of the remaining spin flags. The inner operation
contains the marked vertex, and the outer one is a spin hexagon.
The line from $1$ to $2$ is exactly the distinguished line above.

## Specialization

All contractions in this calculation use only metric pairings
and exterior projections. Use the
[large-dimension argument](../spin-contact.md#why-the-identity-is-formal)
with the full Dirac trace dimension $2^{N/2}$. The two scalar
parameters for closed vector and spin loops are independent in
the resulting polynomial identities. The surviving diagrams
have two spin circuits, so one may equally divide by their common
trace-dimension square before specializing. Set the vector
dimension to sixteen and the scalar trace per circuit to $128$.
Each surviving term is a composition of two derivatives with
positive sign. The species difference gives the same factor
four on all of them. Removing the distinguished-line decoration
is one-to-one on labelled contractions with their original cut
assignments. Labels $1,2$ in the enumeration name the two ends,
without an extra ordering in the Wick expansion. Thus the
coefficient of the differentiated identity is
$$
                         4 B\Delta_{m-1,1}=0 .
$$
This proves (1). The ordinary simplex and higher-loop times
were never replaced by scalar estimates.

Specialize the independent tests to the old skew slots with all
their product derivatives. The resulting terms are lifts of the
physical contractions, with vanishing further hexagon on formal
traces. With the [contact subtraction](channels.md#the-pole-correction-on-a-common-mark)
the thirteen-current projection of the [sixth equation](dvol.md)
therefore retains only $BO-\mathcal J(F)$ on its right. This
does not impose an equation on the ordered coefficient
$F$ itself. The [odd-input calculation](odd-input.md) gives
a compatible lift with $BO=0$.

~~~sh
python3 -IB bridge.py | cmp - bridge.log
~~~
