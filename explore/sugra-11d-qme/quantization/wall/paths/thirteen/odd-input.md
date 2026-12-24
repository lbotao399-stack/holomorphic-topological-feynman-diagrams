# The reflection-odd eleventh input

In [the twelfth spinor residual](source.md#lift-of-the-spinor-source)
let $O$ lift the two-spinor first derivative on the odd pure
eleventh coefficient $K^{[0],-}$. There is a choice satisfying
$$
                         BO=0
$$
on formal traces. This works for every old vector count and
all distributions of the two hexagons' transport sites. No
closure equation for $K^{[0],-}$ is needed.

## Lifting the coefficient

By [the order-one list](../../inserted.md#three-operations)
the only tree giving two spinors uses the spin metric in one
of its current replacements. Its momenta $r,r'$ enter by
$r+r'$ and $r\wedge r'=(r+r')\wedge r'$. The odd coefficient
converts the metric to the top Clifford degree sixteen, with
relative order at most one. Take the lift of this part in that
degree alone. It is beyond the output cutoff and is killed
by the scalar trace of $B$.

In a hexagon on the pure input cut two skew flags, with all
old derivatives. The two external spinors are the two changes
between skew and spin lines on the five remaining sites.
Keep the other old skew and vector labels passive. Polarize
the cut flags, labelling one for the moment. On this flag use
the [exterior representation](bridge.md#which-line-to-change)
$W=\Lambda^{14}V$ instead of the adjoint. Convert the coefficient
on this flag by the inverse of the indicated Hodge identification
from planes to fourteen-forms. The two sign characters, from
the old coefficient and the conversion, cancel. There is an
orthogonal lift by metric contractions with one exterior
fourteen-form argument and one ordinary skew argument. Choose
such a lift before taking the first hexagon. This can be done
on independent old jet coefficients, with skew symmetry and
jet projections restored by linearity.

Use the exterior action and inverse metric on the whole
portion of the hexagon from that flag to its nearest spin
transition. Use the fourteen-generator endpoint at this
transition. At sixteen the identification recovers the
original coefficient and the sole added volume element on the
open spin path is $+1$ on the positive spinors. Thus this is
an actual lift. One may average the two choices of the flag
before restoring the original Euler Hessian, keeping the
original symmetry factors. There is a separate identity
for each labelled choice. Newly inserted skew and vector
arguments carry their simplex momenta, so remain positive.
The old passive jets have their original orders.

## The two-loop identity

Use the [exterior cubic](bridge.md#a-coefficient-of-the-heat-identity)
with just **one** spin species and positive sign. Include
transport as the prescribed skew-adjoint first-order action
of a divergence-free external vector on each of the three
summands. Here the vector is a spectator with no propagator.
This is still the [all-open heat identity](../../heat.md#the-two-identities).
Indeed the Wick exponential differentiates only the open
fields. The linear differential on an external field acts
by the product rule throughout and the integration of the
tangential differential still vanishes. Thus arbitrary
transport occurrences are included by differentiating
the same identity. No bulk vertex is used.

As there, multiply the exterior metric by $z^{-1}$ but do
not scale the old test with one exterior and one skew flag.
Take the coefficient of $z$ in the differentiated identity at
two total loops and pure external skew fields and vectors.
Subtract the passive test on the ordinary skew flag. The same
odd product cancellation includes the external variation by
transport. If there are $k$ ordinary vertices with one
exterior and two spin flags the total power is $(k+1)/2$
because the marked vertex supplies one exterior endpoint.
Thus $k=1$. Name the marked vertex $0$ and the exterior-spin
cubic $1$.

There must be one further trivalent vertex $2$ after
suppressing bivalent sites, by the two units of excess
valence. If the spin line returns to $1$ without passing
another vertex, its scalar trace against the fourteen-form
vanishes by the five-site bound. Otherwise $2$ has a skew and
two spin flags. The core consists of an exterior arm $01$,
a skew arm $02$ and two parallel spin arms $12$.

When the spin arms are in the same operation the ordinary
skew endpoint and the [four relative actions](../four-spin/four-arms.md#the-relative-action)
give at most five actions opposite the fourteen-form. The
same holds with arbitrary transport sites by the connected-set
argument there. For a proper inner operation using just
the two spin arms the bound follows already from the four
further sites. Trees between core vertices can only contract
$01$ or $02$ by the articulation test. At the resulting
endpoint the old derivatives use just the other fixed arm
and the sum of the spin momenta. Thus the relative estimate
is unchanged.

For clarity, tree placements on subdivisions do not require
a bound proportional to the number of transport sites.

* An external bracket replacing a skew letter supplies a
  single action, including a transport applied to that
  external letter. A tree on the arm through $0$ has its
  current fixed in the redistribution on the two spin arms.
* A fixed skew insertion on a parallel arm costs at most
  one further action by conjugation of the partial product.
  A fixed first-order momentum instead separates at most
  one connected set, also costing at most one. A tree
  joining two ordinary vertices with an external transport
  and gauge action on the spin path gives a product of a
  skew action and a momentum in a single placement. Sum
  the tree placements first. Transport is a derivation of
  each constant metric cubic, so this mixed term cancels
  by integration of a divergence. This also holds at a
  three-line junction. If both vertices are transports the
  two orders give their commutator, a first-order transport.
  Explicitly for divergence-free vectors $X,Y$ the
  commutator sends a field $f$ to
  $(X^a\partial_a Y^b-Y^a\partial_a X^b)\partial_b f$,
  with $a,b$ abstract tangent slots. Its coefficient is
  divergence-free. A tree with two ordinary skew insertions
  at a bivalent site can alternatively be summed by their
  representation identity. The marked vertex itself has
  no spin flag.

Thus even an extra first-order or skew insertion keeps the
bound below seven. In particular every unmarked inner
contact contributing to the Hessian vanishes after the
remaining scalar trace. The [core test](bridge.py) permits
only the two choices of **one** outer spin arm when the
parallel arms are split. The other spin arm and $01,02$
then form the marked inner hexagon. The outer hexagon is
exactly $B$ on the two external spinors of this inner
answer. This includes the original currents on the two
flags and all derivatives of the test in the outer insertion.

Specialize the resulting polynomial identity at vector
dimension sixteen and scalar spin trace $128$ as in the
[exterior calculation](bridge.md#specialization). There
is one circuit and one spin species. The composition of
derivatives has its original positive sign. This proves
the asserted formal identity, also after restoring all old
labels and the purely scalar spectators. It specifies the
further hexagon on $O$, leaving its own spinor differential
to the coupled calculation.
