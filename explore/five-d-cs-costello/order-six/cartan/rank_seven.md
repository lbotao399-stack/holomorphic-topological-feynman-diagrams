# Negative seventh-order cubic at finite ranks

In the [cubic convention](README.md), divide by
$a(\epsilon\pi\nu)^3$, the seventh power of the momentum determinant,
and the anticommutator trace. The remaining polynomial is $k_7(N)$.
After all tree, two-, four- and six-loop contributions,
$$
 \boxed{\begin{gathered}
 k_7(N)=-1/5040+d_2 N^2+d_4 N^4+d_6 N^6,\\
 |d_2|\le3303945,\qquad |d_4|\le344103,\\
 k_7^{(j)}(N)<0\qquad (0\le j\le6,\ N\ge115887).
 \end{gathered}}
$$
The threshold is sufficient. The
[polynomial degree](../tensor/even.md#rank-bookkeeping),
[constant](../zero-rank/README.md#5-why-the-cancellation-persists-at-all-orders)
and [negative leading term](mesh_bounds.md) are used below. We bound
the two remaining coefficients directly in the original contact
equation. This does not identify either of their individual signs.

## A unit-mass detector

Keep the [cyclic test](../../order-five/README.md)
$E_{12},E_{23},E_{34},E_{41}$. For $0<t<1$ use momenta
$$
              (1,0),\quad(-1,t),\quad(0,1-t),\quad(0,-1).
$$
Writing $[ij]$ for momentum brackets, the absolute value of the
differential on these inputs is
$$
 |-[23]^7+[12]^7+[30]^7-[01]^7|=1-(1-t)^7-t^7>0 .
$$
Indeed the only nonzero products of matrix units with contracted
commutator inputs come from the four consecutive pairs in this
cyclic order. The complementary pair gives the displayed determinant
power with the alternating sign. Both current components have
total positive source one. Thus each undecorated absolute geometric
kernel divided by $\pi^{h/2}$ has integral at most one by the
[Gaussian section count](../logarithmic/count.md) at loop number $h$.

For the actual electrical currents put $A_v$ equal to the absolute
bracket at vertex $v$, including external slots. We have
$$
                         \sum_v A_v\le 2-t.                   \tag{1}
$$
Here is a version of the [area argument](../paired-extra/sweep.md)
allowing transverse current at a horizontal source or sink. Draw
the edges with displacements equal to their vector current times
positive length. Extend the two nonvertical exterior flags to rays.
Orient every nonvertical edge from left to right, so each regular
slice sees first components summing to one. For the integral it
suffices that all internal horizontal components be nonzero. The
exceptions lie in affine hyperplanes in chord space, since every
edge lies on a cycle. They contribute zero in the Gaussian count.

Sum brackets on a slice over pairs of strands with the lower strand
first. The value vanishes at both ends, where only one ray occurs.
At a split or merge this sum increases by $A_v$, since outgoing
slopes are ordered increasingly and incoming slopes decreasingly.
Crossings give nonnegative increases. At a vertical external flag
of strength $y$, the through-strand of horizontal mass $x$ changes
its second component by $\pm y$. Its bracket contribution with
the other strands can decrease by at most $|y|(1-x)$ and
$A_v=x|y|$. This gives an increase of at least $A_v-|y|$.
For simultaneous events the same accounting applies in each
coincident block. Pairs between distinct incoming groups through
one point have nonpositive total there and outgoing pairs have
nonnegative total. The changes with strands outside that block
are bounded by each vertical strength times the outside mass.
Coincident collinear strands have zero mutual bracket. Summing
gives (1) since the two vertical strengths are $1-t$ and $1$.

## Original trace weights

Use the two theta shapes $(1,3,3),(2,2,3)$ with symmetry orders four,
and the [50 and 4,420 tight graphs](../census/README.md). The
geometric loop numbers $h=2,4,6$ have $2h+2$ vertices and $3h+1$
internal edges. For nonnegative orders $j_v$ summing to $m=7-h$,
write $S=\{v:j_v\text{ odd}\}$ and $k=|S|$. The scalar multiplier
after division by $a(\epsilon\pi\nu)^3$ and removal of the
geometric normalization is
$$
                 (-1/4)^{(k-1)/2}N^{k-1}\prod_v k_{j_v}(N),
$$
times the individual signed momentum brackets to the powers
$j_v$. This uses $a^2/(\epsilon\pi\nu)=-N^2/4$.

The [word calculation](rank_seven.cpp) expands both cyclic orders
at every vertex. Reversal costs a minus sign precisely outside
$S$. In the inverse trace pairing an edge may use its scalar
subtraction only when both ends belong to $S$, because an identity
kills a commutator. Sum over every subset of these eligible
edges. For each subtraction leave the two half-edges fixed
instead of paired, charging $-1/N$. Following the edge permutation
and then the cyclic vertex permutation reads the trace words.
Retain exactly one nonempty word with all four letters, since
all other words vanish on these inputs. Count a factor of $N$ per
empty cycle. With $b$ subtractions and $f$ empty cycles put
$r=f-b+k-1$. Add the signed count to the entry of the word and
$N^r$. The calculation verifies $r\in\{0,2,4,6\}$ on every
retained term. The word sums use at most $2^{14}$ signs at six
loops, $2^{10+3}$ at four loops and $2^{6+7}$ at two loops.
Signs common to the whole graph are immaterial for these bounds.

For each graph and word, multiply this signed polynomial by
$2^{1-k}\prod_v k_{j_v}(N)$, taking absolute coefficients in
each factor before convolution. The [driver](rank_seven.py)
bounds the known lower cubic coefficients at orders zero to
five by the larger endpoint magnitude at $\pi^2=9,10$. These
coefficients are at most linear in $\pi^2$. For each rank power,
divide the result by $m!/\prod_v j_v!$ and maximize over order
assignments. Denote the maximum by $M$. Its integral bound is
$M(2-t)^m$, by expanding $(\sum_v A_v)^m$ and using (1).
At six loops this is just the largest absolute signed word count
over the fourteen choices of one odd vertex.

Each of the six cyclic words matches exactly four of the 24
permutations of the exterior matrices. The geometric and area
bounds apply to all their momentum assignments. Summing the
maxima with factor four divided by the graph automorphism order
gives the following table.

| Loop number | Constant | Quadratic | Quartic | Sextic |
|---:|---:|---:|---:|---:|
| 2 | 0 | $11/30$ | $67/1200$ | $20878763/3483648000$ |
| 4 | 0 | $4163/3$ | $7547/30$ | $22/15$ |
| 6 | 0 | $2330076$ | $242470$ | $408$ |

## Assembly

The lower trees use $(i,7-i)$ for $1\le i\le3$. Their scalar
subtractions vanish at the commutator end. Only the two cyclic
adjacent partitions survive the trace. Each partition admits
two assignments of the two vertex orders. The $(01)(23)$ terms
vanish by $[23]=0$, leaving the bound
$$
    \big((1-t)^i+(1-t)^{7-i}\big)
        \left|k_i\right|_{\rm abs}\left|k_{7-i}\right|_{\rm abs},
$$
where the subscript takes absolute values coefficient by coefficient.
At order six use [the area bounds](../paired-extra/sweep.md) and
[the leading interval](mesh_bounds.md), as in the
[finite-rank estimate](cotree_cap.md). Add all three rows of
the table with their factors $(2-t)^{7-h}$ and divide by the
differential. The [receipt](rank_seven.json) selects
$t=171/250$ from the interior thousandths by the smallest
rounded quartic bound. The divisor is
$226962366093603/244140625000000$.

For the leading power use $10^{20}d_6<-2562237312673289$
from the planar calculation, including the difference of the
two top powers. Substituting the displayed bounds at $N=115887$
proves strict negativity. Dividing by $N^6$ makes the positive
upper terms decrease. The same reasoning applies to all six
derivatives after multiplication by $N^j(6-j)!/6!$. No sharpness
of the bounds or nonvanishing at smaller ranks is assumed.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B rank_seven.py | cmp - rank_seven.json
~~~
