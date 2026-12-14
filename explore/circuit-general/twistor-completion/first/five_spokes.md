# All five-spoke first currents and the six-edge theorem

Among the [555 original inputs](../kernels.json), 120 reduce to a
five-spoke wheel. The angular density vanishes on 487, 535 and 553.
On every other such input we integrate all 16 original edges in
each of the three source coordinates. The resulting 5,616 responses
use formal columns in the order $1,\zeta(3),\zeta(5),\zeta(7)$.

| Level | Original graphs with nonzero density | Responses | Signed arrays |
|---|---:|---:|---|
| R1 | 3 | 144 | [536, 547, 551](wheels.json) |
| R2 | 53 | 2,544 | [Complete table](wheel_r25.json) |
| R3 | 61 | 2,928 | [435](wheels.json), [442, 454, 484](prior.json), [last 57](wheel_r35.json) |

For each array the [wheel algorithm](wheels.md) accepts the graph
indices in the array. It integrates the prefix variables, recovers
integer polynomials by a coefficient bound and contracts them
against 121 tree terms. Independent contractions using the original
grounded equations cover [the first four](../../../../notes/reviews/2026-12-13-twistor-wheels.md),
[the next three](../../../../notes/reviews/2026-12-13-twistor-r35.md),
[all of R2](../../../../notes/reviews/2026-12-13-twistor-r25.md)
and [the rest of R3](../../../../notes/reviews/2026-12-13-twistor-r35-rest.md).

## Reading the channels in a common direction

Use one subset of the **original zero-based labels** for every graph.
At level R$d$ keep the first $d+1$ formal columns. For a nonzero
charge in the three source coordinates, contract each chosen edge
response against that charge. Ask for the resulting rows to span
the $d+1$ columns without supplying a bare row. This does not
require any conjecture about independence of zeta values.

**Theorem.** The five labels $3,4,7,14,15$ work for every rational
charge. Over the reals the minimum size is six. The set
$$
                     \{3,4,6,7,14,15\}
$$
works over every field of characteristic zero and is the unique
six-set working over the algebraic closure.

**Proof of sufficiency.** For a matrix of $m=d+1$ columns, take
$m+2$ of the selected rows and evaluate their maximal minors on
$(1,a,b)$, $a,b\ge0$ integers with $a+b\le m$. There are
$\binom{m+2}{2}$ minors and as many evaluation points. Every
[record](five_spokes.json) gives the chosen subset and a nonzero
determinant modulo 2147483647. Hence the minors span the homogeneous
forms of degree $m$ and have no common projective zero.

For the five-set we use the same test wherever possible. Otherwise
the record gives $m+1$ rows and a prime. Take the primitive integer
forms of the maximal minors by [exact interpolation](wheel_rank.md#rank-test-and-sharpness).
They have no common zero in the projective plane over that prime
field. Any rational bad direction could be represented by a primitive
integer triple and would give a common zero there, a contradiction.

**Uniqueness.** By conservation, removing the bare line from the
channel space leaves columns in the cycle space. The full columns
belong to the space of flows with divergence in the span of the
three sources. Restrict both spaces to the selected edges. Their
dimensions must be at least $d+2$ and $d+3$ respectively over the
algebraic closure. Indeed a loss of rank is equivalent to a common
zero of bilinear forms on the charge and channel functional.
With $m$ columns the corresponding product of projective spaces
has dimension $2+(m-1)$. At most $m+1$ linear conditions on its
Segre embedding always have a common zero. Apply this once with
$m=d$ and once with $m=d+1$. The [enumeration](five_spokes.py)
forms both spaces as kernels of the reduced incidence matrix,
in the second case augmented by the sources. Exactly the displayed
choice survives among all $\binom{16}{6}=8008$.

**Smaller rational choices.** Among four-sets, 1,812 out of 1,820
already fail over the rationals. On some R3 graph their restricted
cycle rows admit a dependence. The same combination of the first
rows is then just the bare row times a rational linear form in
the charge. Any nonzero rational charge in its kernel gives rank
at most three.

The receipt lists the eight sets left by this test. On seven of
these the indicated R2 graph has restricted cycle rank three.
Again impose the one linear condition and retain three rows.
Their cubic determinant on a rational plane has a nontrivial
zero over some extension of degree at most three. Indeed take
any irreducible factor of the resulting binary cubic, treating
the identically zero case separately by taking any rational point.
This leaves only $2,3,4,14$ as a candidate for four fixed labels
that work over **all** number fields of degree at most three.
Minimality of five over the rationals remains open.

**Real obstruction.** On R3 the restricted cycle space must have
dimension at least four. If it has dimension three, the three
columns modulo the bare line have a homogeneous cubic determinant
in any fixed basis. This determinant vanishes somewhere on a real
unit circle by oddness. Smaller dimensions already preclude rank
three. Applying this to every R3 graph leaves 542 of the 4,368
five-sets.

For each survivor the replay finds an R3 graph where one
nonzero dependence among the five restricted cycle rows leaves
only a multiple of the bare row. Its scalar is linear in the charge.
Restrict the charge to the kernel of this linear form and omit
a row with nonzero coefficient in the dependence. The remaining
four rows have a quartic determinant. The receipt gives the graph,
the five labels, the retained four and two independent integral
charges in this kernel with opposite determinant signs. On the
segment between them the omitted row stays dependent and the
charge never vanishes. Thus rank drops somewhere on the segment.
This rules out every five-set and hence every smaller set.

The [independent real check](../../../../notes/reviews/2026-12-13-w5-real.md)
recovers the same dependence from the endpoint rows alone.
The [historical check](../../../../notes/reviews/2026-12-13-w5-support.md)
also treats positive-length words by constant padding.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B five_spokes.py | cmp - five_spokes.json
~~~
