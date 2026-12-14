# Removing every velocity jump before the position integrations

All 1,143 six-loop placements in the [folded equations](fold.md)
admit **27 position evaluations** on three distinct marked edges,
and **21** on the ordered pairs. The two rules use the same
quadratic field. They apply to all three powers of matrix size.

At the sixth power only 31 of the 1,143 placements have a nonzero
velocity. The [new list](velocity.json) compresses each of those
velocity arrays to one two-vector per contributing core edge.
There are 63 vectors on unmarked edges and 46 on singly marked
edges in total. None are needed on doubly marked edges. All signs
and denominators are retained.

## The velocity class

In the [three-position convention](core.md#the-scalar-densities)
let $c_e$ be the column of the core cycle matrix on an edge of
total length $T_e$. On a subdivided edge number its consecutive
segments from zero. Let $F_j$ be the particular routing on those
segments and $p_j=F_j-F_{j-1}$ the jump at mark $j$ on this
edge. Write $x_j$ for the fraction of the length downstream from
that mark. The average particular routing on the edge is
$$
       \bar F_e=F_0+\sum_j x_j p_j .
$$
Use the two-component row $W_j$ of the velocity at the same
segment, for any one of the three rank powers. The direct integer
test on all 3,429 rows gives
$$
            [p_j,W_j-W_{j-1}]=0                                \tag{1}
$$
at every mark, where the bracket is the two by two determinant.
The jumps $p_j$ are nonzero and for two marks on one edge form
a unimodular pair. The test uses the physical rows from the
folded stream before any integral.

Multiply both blocks of the holomorphic differential by the
negative cycle metric $-G$. This common invertible row operation
gives the position columns $T_e c_e\otimes p_j$. They are
compulsory since the curvature has no position differentials.
The insertion is
$$
      \sum_e T_e c_e\otimes
         \left(W_0+\sum_j x_j (W_j-W_{j-1})\right).
$$
By (1) the entire variable part is a combination of compulsory
columns. It gives zero in the exterior product, pointwise.
One can therefore take just the class of $W_0$ modulo the
span of the jumps on each edge. For a single jump $(a,b)$
replace $(u,v)$ by $(0,v-bu/a)$ if $a\ne0$ and by $(u,0)$
otherwise. For a pair replace the vector by zero. Give each
segment on the same edge this identical new value.

The leading list is keyed by the original placement number.
Each value gives the core, the signed formula's denominator
and the nonzero triples of edge index and two integer entries.
Core edges are indexed from zero. Use the same exterior signs,
division by the denominator, marked length factors, projective
measure and common $1/(6\pi^3)$ as before. In particular this
replacement is independent of any choice of a radial section.

## Short position rules

After the replacement just eight ordinary columns depend on the
positions. Each is affine. Vary all the fractions on one marked
edge along an arbitrary line with direction $(a_j)_j$. Each
variable part is a six-vector times $\sum_j a_j p_j$ because
the only change in the averaged particular routing has that
direction, and solving for the current respects both components.
If the direction is zero the polynomial is constant along the
line. Otherwise the space of all such columns has dimension six
and already contains the compulsory combination
$T_e c_e\otimes\sum_j a_j p_j$. Hence six variable parts in
any determinant give zero. This proves degree at most five on
every line, or equivalently total degree at most five in the
fractions on each single edge. In particular on a doubly marked
edge the two fractions **together** have degree at most five.
The total degree over all three fractions is at most eight.

For a singly marked edge take the three-point rule on $[0,1]$
with centre $1/2$ of weight $4/9$ and two other nodes
$(5\pm\sqrt{15})/10$ of weight $5/18$. For an ordered pair use
$0<y<x<1$ with barycentric coordinates $(1-x,x-y,y)$.
Give the centre weight $9/80$ and, for each sign, take the
three permutations of
$$
 (1-2a,a,a),\qquad
       a=(6\pm\sqrt{15})/21,\qquad
       \text{weight per point } (155\pm\sqrt{15})/2400.
$$
The [replay](velocity.py) expands in the quadratic field and
checks the line moments $1/(k+1)$ through degree five and all
triangle moments
$$
      \int_0^1 dx\int_0^x dy\, x^i y^j
       =\frac1{(j+1)(i+j+2)},\qquad i+j\le5 .
$$
Tensor products now have $3^3$ or $7\cdot3$ points. The
conjugate nodes have conjugate weights so each rational position
integral is recovered exactly.

## Comparison on the physical rows

The [script](velocity.py) also compares the original velocities
and the original 123-point and 190-point rules against the new
classes and the short rules. It uses the same three length
settings per graph and three ranks, over $\mathbb F_{1000000009}$
where 263655498 squares to 15. The prime is changed in a temporary
translation unit only. All 10,287 residues agree **before summing**
any two placements. The [receipt](velocity.json) gives the
stream hash, each of the fourteen resulting ranks and all the
sixth-power controls. The comparison checks implementation.
The equalities of the position integrals over the rationals follow
from (1) and the degree proof.

Run from this directory with [the folded stream](fold.md#replay-and-rank-scope).

~~~sh
python3 -B velocity.py /tmp/fold.jsonl | cmp - velocity.json
~~~
