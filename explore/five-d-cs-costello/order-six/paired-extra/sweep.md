# A joint area inequality for paired electrical flows

For the coefficients of the [paired detector](../paired/README.md),
$$
 -6081043/1000<c_2<6081041/1000,\qquad
 -714959/1000<c_4<714958/1000.
$$
The [receipt](sweep.json) improves the [bipolar bounds](bipolar.md)
on **all 9,716 assignments**. These intervals still include zero.

## Area inequality

Take unit paired sources, orienting both coordinates as in the
[bipolar count](bipolar.md#counting-current-cells). For any common
positive resistances, regard the two flows together as one vector
on each edge. At a marked vertex add an external flag cancelling
the source, so every vertex has three balanced flags. Write $D_v$
for the absolute determinant of any two outward flows there.
Conservation makes all three choices agree.

**Claim.** Outside a null set in joint chord coordinates,
$$
                 \sum_v D_v\le 2.
$$
It suffices to consider flows with nonzero first coordinate on
every internal edge. Each excluded equality is a proper affine
hyperplane because every edge is on a cycle.

**Proof.** Put the vertices in the plane at the negatives of their
two electrical potentials. Draw straight edges and extend the two
horizontal flags to horizontal rays. Orient the drawing from left
to right. On each edge its displacement equals its vector flow
times its resistance. Thus the first flow component is positive
and the slope is the second component divided by the first.
The remaining two marks change the second component by one in
absolute value. Both preserve the first component. Every regular
vertical slice therefore has total first component one.

On a slice, sum the determinants of all pairs of active flows,
putting the lower one first. Call this sum $H$. A tie along
overlapping edges contributes zero. Far to either side $H=0$.
The sum changes only at vertices or crossings. At one event
point, the edges arriving at the point have weakly decreasing
slopes from bottom to top just before the event. Hence **every**
incoming pair there has nonpositive determinant. Just after the
event the outgoing pairs have nonnegative determinant. At a split
or merge this accounts for an increase of $D_v$, including the
horizontal marks. A transverse crossing of two segments adds twice
their absolute determinant.

For completeness, at a fixed event abscissa group all strands by
their limiting height. Include a strand passing through unchanged
as both arriving and leaving. Within each group, the pair terms just
described are distinct for each split and merge, and all other pair
contributions to the jump are nonnegative. This covers coincident
vertices and collinear overlaps. No segment can join two events on
this line because every segment has strictly increasing horizontal
coordinate.

Between different height groups use bilinearity. Each group's
first component is unchanged. Its change in second component is
the sum of the vertical charges in that group. Each such charge
contributes to the jump its sign times the difference of the
total first components strictly below and strictly above. If the
through flow at that mark has first component $a$, the absolute
difference is at most $1-a$. The determinant there is $D_v=a$.
Thus the charge contributes at least $D_v-1$, also when several
events have the same abscissa. Summing the jumps gives
$0\ge\sum_v D_v-2$ as required.

## Simplex decomposition

Use the same two bipolar orientations and discard incompatible
path signs by reciprocity. Within either orientation, keep both
uncharged marks as pass-through vertices. Process vertices in
topological order starting with a single strand of mass one. At a
merge concatenate incoming lists in increasing edge order. At a
split, fill the first outgoing edge from the beginning of the list
and the second from the rest, cutting one strand into two. Exclude
the equalities when a split is exactly between strands. Each is
null since the split allocation is a free coordinate with the
earlier allocations fixed.

Every sequence of choices of strands to cut produces seven paths
from source to sink, since there are six splits. Their positive
masses summing to one parametrize the whole resulting cell.
Indeed, assigning arbitrary such masses recovers all earlier
strand masses by addition, and the greedy procedure then cuts
each prescribed strand in its interior. Conversely the cuts are
determined by subtraction from edge currents. Thus on that cell
both directions between six independent masses and the six chord
coordinates are integral affine. The volume is $1/720$. The
[enumeration](sweep.cpp) checks the simplex count for each
orientation against [reverse polynomial integration](bipolar.py).

## Removing a certified fraction from each product

In a product cell let $x,y$ be the two lists of seven masses.
At each vertex take the determinant on the first two incident
internal edges in increasing edge order. It is bilinear in $x,y$.
Choose its sign to make the sum of its 49 coefficients nonnegative.
For a tie, choose the sign making the first edge's absolute path
indicator in the first flow times the second edge's indicator in
the second flow enter positively, before cancellation. Each entry
is $0$ or $\pm1$, since two paths traversing both edges must be
parallel or antiparallel there. Subtract two from every entry
of the sum of these signed matrices to get $C$. The area
inequality implies
$$
                  Z=x^{\mathsf T} C y\le 0
$$
on attainable pairs, since the signed sum is bounded above by
the sum of the absolute determinants. Signs are constant per
simplex pair. They need not agree with the pointwise signs.

Let $s$ denote the sum of the entries of $C$ and $r$ the sum
of the squares of all row sums, all column sums and all individual
entries. If $s\le 0$ keep the entire cell. When $s>0$ and all
entries are nonnegative the whole interior is impossible. Otherwise
for $s>0$ use independent uniform masses on the two simplices.
Their first moments are $1/7$ and
$\mathbb E[x_i x_j]=(1+\delta_{ij})/56$ by simplex integration.
Hence
$$
  \mathbb E Z=s/49,\qquad
  \mathbb E Z^2=(s^2+r)/56^2,\qquad
  \Pr(Z>0)\ \ge\ \frac{64s^2}{49(s^2+r)} .
$$
The last step follows by Cauchy–Schwarz on $Z\,\mathbf1_{Z>0}$,
whose expectation is at least $\mathbb E Z$. Round the final
lower bound down to millionths using integer division.

| Product cells | Count |
|---|---:|
| Before reciprocity | 190793805 |
| Removed by reciprocity | 6499433 |
| Nonpositive $s$ | 5153985 |
| Removed in full by the area test | 8059589 |
| Positive $s$, moment test | 171080798 |

The moment test alone removes at least $110883581449333/10^6$
cells by volume. Each cell weighs $1/720^2$. The
[Gaussian count](../logarithmic/count.md#counting-positive-roots)
bounds $|K|/\pi^3$ by the remaining volume assignment by assignment.
The count only uses regular positive solutions at common
resistances, so the joint area restriction applies directly.

## Rank intervals

In the [four-constraint calculation](bipolar.md#a-sharp-interval-calculation)
replace each assignment width by this new volume. The
[exact replay](sweep.py) uses the same constants, including the
strict planar interval for $c_6$. The new rational witnesses are

| Power | Shifts in order $0,3,5,6$ | Radius |
|---|---|---:|
| $2$ | $(-9/10,1/5,-38/35,-1756/35)$ | $736819329076369957/121166640000000$ |
| $4$ | $(-31/1008,1/84,113/1176,-8581/588)$ | $10478645393329771290527/14656316774400000000$ |

The receipt gives the exact centers and the active columns for
the closed boxes. With the same pivot correction for the four
constant terms the slack on these columns is at least $21/1000$
and $8/1000$ respectively at both endpoints. This checks optimality
for the resulting closed relaxation. The nonzero sixth-power shifts
give strict inequalities for the actual coefficients.

~~~sh
c++ -std=c++17 -O3 -march=native sweep.cpp -o /tmp/paired-sweep
OPENBLAS_NUM_THREADS=1 python3 -B sweep.py /tmp/paired-sweep | cmp - sweep.json
~~~
