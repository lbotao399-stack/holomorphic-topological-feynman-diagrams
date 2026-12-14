# Failure pairs for independently chosen first currents

[Exact test](pair_orbits.py) · [Receipt](pair_orbits.json) ·
[Individual degree-ten orbits](unit_148.md)

Use the original labels on the fifteen graphs
$76,90,95,96,127,130,135,144,146,148,149,151,156,157,182$.
Assign one nonzero balanced charge to **each graph independently**.
Values at vertices $8,9,10$ determine the value at $11$ by conservation.
Readings are rows of formal coefficients on
$1,\zeta(3),\zeta(5),\zeta(3)^2,\zeta(7)$.
On any pair of different graphs require the chosen readings
together to span all five coordinates.

## Sharp common labels

Use the labels in order $0,1,3,7,11,5$, numbered from zero.
The following counts are per graph and concern the same labels
on both.

| Bare values supplied | Field of charges | Minimum | Use |
|---|---|---:|---|
| Both | Any number field of degree indivisible by nine | 3 | $0,1,3$ |
| Both | Reals or algebraic closure | 4 | $0,1,3,7$ |
| One, either graph | Algebraic closure | 4 | $0,1,3,7$ |
| Neither | Algebraic closure | 5 | $0,1,3,7,11$ |

The upper bounds over the algebraic closure work over every
characteristic-zero field. The lower bounds allow arbitrary fixed
linear combinations of edges. There are also exactly **23** sets
of eight labels supporting every pair with a pointwise constant
available by conservation on each graph. No smaller set has this
last property. These sets therefore give five coefficients for
any two nonempty ordered lists of nonzero charges, without supplied
bare values. Insert a pointwise one in all unused positions.

For three labels with both bare values supplied the exceptional
pairs admit a simultaneous description. There are nine choices of
the pair of projective charges causing failure on each of the
$105$ pairs. All $945$ choices have degree nine over the rationals,
and $543$ are real. For one assignment of charges to all fifteen
graphs, **the failed pairs form a matching**, meaning no two share
a graph. Conversely every matching occurs over the reals. A
matching of size $r$ requires a number field of degree divisible
by $9^r$ and is attainable in degree exactly $9^r$. The individual
charge from any such pair can never be one of its graph's
degree-ten exceptional charges.

## A dual matrix for the charge

An unsuccessful pair has a common nonzero functional $h$ killing
the selected first readings and all supplied bare values. Each
graph has an independent choice of charge. Applying $h$ to the
responses on its $k$ labels gives $k$ linear forms in the three
independent charges. The resulting $k$-by-three matrix has entries
linear in $h$. A nonzero charge is possible exactly at rank at
most two. Thus the maximal minors on each side must vanish together.
When both bare rows are supplied, they can be eliminated using
their first two columns, which are invertible on every pair.
For one bare row the first coordinate is enough.

For three labels and both bare values, two homogeneous ternary
cubics must vanish. Over the reals they have a common projective
point. Indeed a common odd-degree real factor has a real zero by
restriction to a line and continuity. Remove any common even-degree
factor. The remaining relatively prime odd forms intersect in odd
total multiplicity by Bézout, so at least one point is real.
A zero polynomial gives the same conclusion by continuity.
With at most two labels on each side any functional killing both
bare rows permits a nonzero charge on each graph, over every field.

## The nonic and the matching

Take labels $0,1,3$ and supply both bare rows. In the three remaining
coordinates of $h$ set the middle one to one, writing $(x,1,z)$.
Each cubic has a nonzero constant coefficient at $z^3$. Compute
the resultant in $z$ by evaluating at $x=0,1,\ldots,9$ and
interpolating in the falling factorial basis. Indeed substituting
$z=xu$ bounds the degree by nine and gives the binary resultant
at infinity as the coefficient of $x^9$. Each resultant is of
degree nine and squarefree. Each root gives an intersection and
there is no point at infinity. Bézout's total degree nine gives
a unique point above each root, with multiplicity one.

Both matrices have rank two at each intersection, since lower rank
would kill every derivative of a determinant. Their kernel lines
give the two charges. At a failing pair of charges the joint span
has codimension exactly one. Otherwise a line of common functionals
would lie in the finite intersection. Thus the charges determine
the functional and conversely. The second coordinate $z$ and both
kernel lines are defined over the field of the root $x$ by uniqueness.

For each nonic the receipt gives squarefree reductions of full
degree with factor patterns $(9)$, $(1,8)$ and one even factor of
degree two with all other degrees odd. The first forces
transitivity. The second makes a point stabilizer transitive
on the other eight points. An odd power of the third permutation
is a transposition. Hence the group is $S_9$. By Sturm division
the numbers of pairs with $1,3,5,7,9$ real roots are respectively
$7,32,26,25,15$.

Take the discriminants of the fifteen individual first-rank
eliminants followed by the 105 nonics in lexicographic pair order.
The signs of their quadratic characters at the 120 listed primes
give binary rank 120, assigning one to a nonsquare.
As in the [degree-ten argument](unit_148.md), the joint
splitting group is therefore
$$
                    S_{10}^{15}\times S_9^{105}.
$$
Indeed any nontrivial intersection of one splitting field with
the preceding compositum would contain its unique quadratic
subfield, and every quadratic character of the preceding product
is a product of signs.

Either charge of a failing pair already has degree nine. Its
field is intermediate between the rationals and the root field,
whose stabilizer $S_8$ is maximal in $S_9$. A rational charge
would be the same on all nine conjugate points. The three linear
forms in $h$ obtained by fixing that charge would vanish at all
nine points. No line contains all nine, since both cubics would
then contain the line. Thus those forms would vanish identically,
contradicting the nonzero determinant polynomial. This proves
the degree assertion. Two failure pairs sharing a graph would
place the shared charge in two independent splitting fields,
which is impossible. For disjoint pairs their root fields have
joint degree $9^r$ by the product group. Choose one real root
for each prescribed failure and rational charges elsewhere.
The matching condition and the degree-nine requirement exclude
all other failures. A charge of degree nine cannot have degree ten.

More generally, prescribe $s$ single-graph rank drops and $r$
pair failures. Their supports must be disjoint. This condition is
sufficient and the least possible degree is exactly
$10^s9^r$, dividing every degree of realization. Indeed each
prescribed event chooses one root in its own factor of the product
group. Choose rational charges at unused vertices of the matching
that have no prescribed single-graph rank drop. Neither the
degree-ten charges nor these rational choices can create a further
pair failure.

## Unequal numbers of readings

Over the algebraic closure the following table is sharp.
With one bare value take it on the first graph. A budget succeeds
exactly when it dominates a listed pair coordinatewise, using the
corresponding initial segment of the same label list on each side.

| Bare values | Minimal budgets | Verification degrees and ranks |
|---|---|---|
| Neither | $(6,3),(5,4),(4,5),(3,6)$ | Degree 5, rank 126 |
| First | $(0,6)$ | Degree 3, rank 20 |
| First | $(3,5),(4,4),(5,3)$ | Degree 5, rank 56 |
| Both | $(5,0),(0,5)$ | Degree 3, rank 10 |
| Both | $(4,3),(3,4)$ | Degree 5, rank 21 |

For necessity, if $s$ bare values are supplied, the space of
functionals has dimension $5-s$. The rank-at-most-two condition
has codimension at most $\max(k-2,0)$ in that space. This follows
from the [determinantal dimension argument](v7_spokes.md). For
$k\ge 2$ in the full matrix space rank two has dimension $2(k+1)$,
by choosing two independent rows and expressing each remaining
row as their linear combination. Intersect its closure with the
linear image of the functional space and take inverse images.
All cones contain the origin. If the sum of the two bounds is
below $5-s$, their intersection has positive dimension. With
no supplied bare values a single graph cannot suffice for all
charges, even using every edge, owing to its ten individual
rank drops. The same holds for a graph with only its own bare
value supplied. In either case at most two readings from the
other graph add no restriction to the functional criterion.
These bounds give precisely the stated necessary budgets.

For sufficiency take all three-row minors for each graph and
multiply by every monomial of the required complementary degree.
The receipt checks that the coefficient matrix spans **every**
monomial at the indicated degree modulo $1000000007$. All entries
are integral at that prime, so the same ranks hold in characteristic
zero. A common nonzero functional would annihilate a nonzero pure
power of one of its coordinates. This proves the budget table,
including both orientations of each assignment.

Finally delete the selected edges and test that the four injection
sites are in distinct connected components on each graph. This is
the [pointwise conservation criterion](directions181.md#ordered-insertions).
Enumeration gives zero qualifying seven-sets and 23 eight-sets.
For each eight-set and pair the same minor test with both bare
values gives all 15 monomials of degree four. Conservation supplies
both values and permits the padding claimed above.

~~~sh
python3 -B pair_orbits.py | cmp - pair_orbits.json
~~~
