# Independent physical tests for the simultaneous Cartan subtraction

The [calculation](2026-12-13-cartan-shift.py) tests the
[trivalent formula](../../explore/five-d-cs-costello/order-six/cartan/shift.md)
using all previously integrated source polynomials. It computes
the full signed contribution of those 188 bare six-loop graphs
on **arbitrary** colors and waves, before taking either derivative.
They already span the entire 23-dimensional tensor space over
the reals. This supplies a lower bound after integration on the
six-loop side alone, independent of the four-loop rank result.

## The 188 graphs and the other 4,232

Use the [23 coordinates](../../explore/five-d-cs-costello/order-six/cartan/resolve.md#rank-after-integration)
in increasing order of rank powers $0,2,3,4,5,6$, with columns
$D,B,C,S$ at each power except $S$ at power zero. The [table](2026-12-13-cartan-shift.json)
uses the period order
$$
 1,\quad\pi^2,\quad\pi^4,\quad\zeta(3),\quad\pi^2\log2,\quad
 K=4\beta(4)+\frac{\pi^2}{6}\beta(2),\qquad
 \beta(s)=\sum_{j\ge0}\frac{(-1)^j}{(2j+1)^s}.
$$
The common normalization is $(\epsilon\pi\nu)^3$. The field
`coefficients` gives the computed 188-graph sum.
`residual` gives all the other 4,232 contributions together, with
the unknown coefficient $c_d$ removed from $D$ at each
$d=2,4,6$. Restore these three numbers once when using this array.
In either array the $\pi^2\log2$ column is $-2/21$ times the
$\zeta(3)$ column. Thus the last three columns encode two
constants, $Z=\zeta(3)-2\pi^2\log2/21$ and $K$.
The tensors have nonzero mixed coefficients even though both
derivatives of the sum in those channels are zero.

Take the
[archived 179 polynomials](../../explore/five-d-cs-costello/order-six/paired/contacts.py)
and the three triples computed in the
[bipartite](../../explore/five-d-cs-costello/order-six/bipartite/README.md),
[unaligned](../../explore/five-d-cs-costello/order-six/unaligned/README.md)
and [aligned](../../explore/five-d-cs-costello/order-six/aligned/README.md)
calculations. Keep the trace words in the original slots. For
each of the 24 permutations assign matrix units and momenta to
the slots together. A trace contributes one if the head of every
matrix unit equals the tail of the following one, cyclically.
Otherwise it contributes zero. Multiply the resulting rank
polynomials by the parity from permutation cycle lengths and by
the geometric polynomial in its archived source order, then
divide by the graph automorphism order.

First use the
[23 tests at sizes three through five](../../explore/five-d-cs-costello/order-six/cartan/resolve.md#the-smallest-simultaneous-reconstruction).
Evaluate the rank powers at the corresponding sizes before solving.
Direct inversion of this common integer matrix reconstructs every
graph separately from a total of 4,324 scalar probes. As a check,
use the same trace-word procedure with two independent matrix lists
$12,23,34,41$ and $12,21,34,43$ where $ij$ denotes $E_{ij}$.
For these lists keep the size formal. For the first take $v=(1,0)$
and for the second $v=(0,-1)$, and assign incoming momenta
$$
 (t v,(1,0),(0,1),(-1,-1)-t v).
$$
For each graph, assignment and detector use opposite evaluations
at $t=\pm1,\pm2,\pm3$. Weight the differences by
$(-45,9,-1)/60$. This gives minus the derivative at zero since
the geometry has degree at most six in $t$. All brackets are
affine in $t$ as the two varying momenta have opposite velocities.

These 54,144 samples reproduce, graph by graph, the two derivatives
from the sizes-three-through-five reconstruction. They also agree
in total with the direct product rule in
[the shift receipt](../../explore/five-d-cs-costello/order-six/cartan/shift.json).
To recover the finite parts independently, apply $(6,-12,-12,0)$
to the residual tensor row at each rank power, take the three
specified linear combinations of rank powers and divide by $-6$.

## Sharp rank of the integrated graph family

The 182 graphs without the mixed columns have coefficients in the
rational span of $1,\pi^2,\pi^4$. For the real rank, evaluating
the 23-column matrix formally at $\pi^2=0$ gives a square minor
$627088192$ modulo $1000000007$. All denominators are invertible.
Its determinant is a nonzero rational polynomial in $\pi^2$, so
it is nonzero at the physical value by transcendence.

For the rational rank of these same graphs use the 23 rational
parts, then the 23 coefficients of $\pi^2$, then the 23 of
$\pi^4$. On the first 67 columns a square minor is $370157707$
modulo the same prime. Both row lists are given in the table.
There are only $3\cdot19=57$ coordinates below rank power six.
Only the ten graphs
$$
 0,\ 4,\ 25,\ 35,\ 41,\ 383,\ 2261,\ 2270,\ 4084,\ 4316
$$
have a nonzero power-six row. Hence 67 is sharp. The subspace
with power-six row zero realizes all 57 lower coefficients freely.

The remaining six graphs carry no power-six term. Write $A,B$
for their two rational matrices of coefficients of $Z,K$, each
with six rows and 23 columns. Then $[A\ B]$ has rank six.
This proves **formal** rank $67+6=73$ when all five period
coefficients are retained.

There is an exact alternative for the rational rank of the actual
numbers. Take the two cosets of $Z,K$ modulo the rational span of
$1,\pi^2,\pi^4$. Their span has dimension zero, one or two.

* In dimension zero the rank stays 67.
* In dimension two the rank is 73.
* In dimension one it is 72, except when the coset of $K$ equals
  $t$ times the coset of $Z$ with
  $t=175243264/41170555$ or $t=5257822208/1301505545$.
  In these two cases the rank is 71.

Indeed all lower pure coefficients may be subtracted. When the
coset of $Z$ is zero and that of $K$ is nonzero, $B$ has rank
five. Otherwise in dimension one the gain is the rank of $A+tB$.
The stacked matrix with $A$ above $B$ has rank six, already
attained on zero-based columns $0,3,6,10,11,12$. Every other
column is a fixed combination of these six for the entire pencil.
On those columns the determinant vanishes at $t=0,\ldots,6$,
so it vanishes identically. Interpolating the 36 minors of size
five at $t=0,\ldots,5$ gives 18 nonzero polynomials whose greatest
common divisor has degree two and the two rational roots above.
Both specializations have exact rank four. This does not assume
or establish any new transcendence statement.

## Second elimination of the admissible shifts

Use the same rational matrices of independent trivalent densities
as in [the optimality argument](../../explore/five-d-cs-costello/order-six/cartan/shift.md#proof-of-optimality).
A nonzero shift on the sixth power increases the rank by one on
235 graphs with five free lower columns and zero sixth power. It
can help only on the 38 graphs with nonzero sixth power and can
save at most one there. Thus any minimizer leaves this column fixed.

For each graph admitting a nonzero sixth column choose the first
row $s$ with $s_6\ne0$. Replace each row $r$ by $s_6r-r_6s$.
These vectors span the row space restricted to sixth entry zero.
Use exact integer row reduction in column order $0,3,5,2,4$.
The two shifts on powers two and four contribute a saving of one
for vanishing determinant of every pair of restricted rows and
another one if all shifted entries vanish. Expand the determinants
as affine equations in the two shifts and their three minors,
initially free. Every intersection in this check is recomputed by
row reduction of the concatenated systems.

After omitting automatic and inconsistent conditions, the two
groups distinguished by absence or presence of the fifth power
have 130 and 89 distinct affine conditions, respectively. Combine
coincident conditions by adding weights. In a branch with current
affine system, discard conditions incompatible with it, count
the forced ones and intersect each remaining condition with it.
Branch on each possible first further condition taken, deleting
earlier choices. Stop when adding all available weights cannot
reach the threshold. This covers every point by consistently
selecting the first condition containing it. No exclusion of
later intersection points is needed for the upper bound.

The second group's one-equation conditions cannot reach weight
27 and its higher-rank conditions cannot reach 12. Including
seven automatic conditions gives at most 44. To save 134 units
the first group must then reach 90. Its 177 recorded intersections
reduce to one upon testing the second group with the required
remaining threshold. Its weight is 117. It fixes
$(x_0,x_3,y_0,y_3,p_{03})=(-29/18,-1,-1/36,0,-1/36)$.
The two remaining minor equations now read
$$
 36p_{05}+58y_5-x_5=0,\qquad p_{35}+y_5=0 .
$$
With these equations exactly one point can save the required
17 further units, attaining 17. Direct substitution on all 1,293
matrices gives 127 ranks one, 1,135 ranks two and 31 ranks three,
hence 2,490. This sharp count concerns constant shifts among the
specified detectors. It does not evaluate the remaining integrals.

From the repository root run

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B notes/reviews/2026-12-13-cartan-shift.py | cmp - notes/reviews/2026-12-13-cartan-shift.json
~~~
