# The first nonzero word can require one current per loop

The [general bound](../../../notes/reviews/2026-12-13-spatial-cores.md#a-smaller-determinant-insertion)
by the number of distinct cycle outer products minus one is sharp
at arbitrarily high loop order. In the following family at $n\ge2$
loops and holomorphic dimension $H\ge2(n-1)$, **every integrated word
of length below $n$ vanishes**, even though the density has full
rank on an open set. The first tensor distinguishes all $n!$ ways
to order the $n$ active coordinates. In fact the following decides
all prescribed directions.

Give each slot a nonzero real linear functional on the current space
$\mathbb R^H$. A choice of original edges giving a nonzero integrated
word exists if and only if the first $n$ coordinate indices can be
matched to **distinct slots** with nonzero coefficients in those
coordinates. Repeated edges are allowed. In particular, a single
direction repeated any number of times works exactly when the length
is at least $n$ and every one of its first $n$ entries is nonzero.

## A fixed integer source

Join two vertices by a direct edge and $n$ paths of $H$ edges with
disjoint interiors, all oriented from the first vertex to the second.
Order the direct edge first and the paths next, in order $1,\ldots,n$.
Ground the second vertex, ordering the first vertex before all internal
vertices, which are in path order. This simple graph has $nH+1$
edges. Each cycle uses two complete branches. A subgraph with cycles
contains $s\ge2$ complete branches and has cycle rank $s-1$, with at
least $H(s-1)+1$ edges. Thus every signed integral below converges
absolutely. Take each path minus the direct edge for the cycle rows.
There are exactly $n+1$ distinct outer products of cycle columns.

The source is the divergence of the following fixed routing. Put zero
on the direct edge. On path $j$ form $n-1$ pairs of vectors, one
pair for each $i\ne j$ among $1,\ldots,n$, in increasing order.
In the first $n$ coordinates these pairs are $+e_i,-e_i$ for the
coordinate vector $e_i$. Append $H-2(n-1)$ singletons with first
$n$ entries zero. Among the resulting $H-n+1$ groups give each
group except the last its own indicator coordinate in the final
$H-n$ directions. Both members of a pair have the same indicator.
Write $F_{j,a}$ for the vector on edge $a$ of path $j$. Exchange
the first two vectors if needed so that
$$
 \det[F_{j,1}-F_{j,H},\ldots,F_{j,H-1}-F_{j,H},e_j]=2^{n-1}.
$$
Indeed differences within pairs give $2e_i$ and the other group
differences give an identity matrix in the indicator coordinates.
This also proves that the internal charges on path $j$ span the
hyperplane missing coordinate $j$.

## The signed measure

Use direct resistance one, path totals $R_j$, and fractions $x_{j,a}$
summing to one along each path. Normalize the list $1,1/R_1,\ldots,1/R_n$
to a point $(u_0,\ldots,u_n)$ of the simplex. Write
$\mu_j=\sum_a x_{j,a}F_{j,a}$ for a path mean and $X=\sum_j\mu_j$.
Conservation and equality of the total voltage drops give currents
$$
 Y_0=u_0X,\qquad Y_{j,a}=F_{j,a}-\mu_j+u_j X .
$$
The measure in the product of ordinary simplices, omitting one
coordinate from each and using unnormalized Lebesgue measure, is
$$
 \boxed{\displaystyle
 (-1)^{\binom n2\binom H2}\,2^{n(n-1)}\,u_0^{H-1}
                  \prod_{i=1}^n X_i .}
 \tag{1}
$$
For the sign, the incidence rows followed by the chosen cycles have
determinant sign $(-1)^{(n+\binom n2)(H-1)}$. Bringing the last
edge of each path to the cotree costs $\binom n2(H-1)$ exchanges.
The grounded tree determinant contributes $(-1)^{n(H-1)}$ from the
internal vertices, and the cycle block on the cotree is the identity.
The sign correction raised to $H$ equals one.

Omitting the direct edge, grouping the volume rows by path instead of
coordinate costs $\binom n2\binom H2$ exchanges. Each path determinant
is $2^{n-1}u_j X_j$ by subtracting its last column from each of the
others and then replacing the last by the weighted mean. The cycle
determinant is $U=\prod_j R_j/u_0$ by the rank-one determinant formula.
Changing the resistances to fractions contributes $\prod_j R_j^{H-1}$,
and changing $R_j=u_0/u_j$ to $u_j$ contributes
$\prod_j(R_j/u_j)/u_0$. Dividing by $U^H$ proves (1).

## Entire first tensor

For each $i\le n$ exchange the two fractions in every pair labelled $i$,
leaving all other fractions in place. Only the $i$-coordinate of each
mean changes sign, so (1) is odd under every one of these exchanges.
In the expansion of a directional insertion only one of the $n$
odd parts can be used per slot. This proves the matching condition
is necessary.

At length $n$ first assign the active coordinates to the slots by
a permutation $\pi$. Let $b_l$ be the branch used at slot $l$,
with $b_l=0$ for the direct edge. The choice of edge along each path
drops out at this length. Write $f_l$ for a path in $1,\ldots,n$
and $s_j$ for the number of entries equal to $j$ in $f$. The
ordered coefficient for $\pi$ in the integrated word is
$$
 (-1)^{\binom n2\binom H2}2^{n^2}
 \sum_{f_1,\ldots,f_n=1}^n
 \frac{\prod_l (1-\delta_{f_l,\pi(l)})}
      {\prod_{j=1}^n(H-1+2s_j)!}
 \int_{\Delta_n}u_0^{H-1}
      \prod_l(u_{b_l}-\delta_{b_l,f_l})\,du .
 \tag{2}
$$
Here $\delta$ is equality of indices and $\Delta_n$ is the reciprocal
simplex above. Multiply the result by the product of the assigned
direction entries and sum over $\pi$.

Indeed the odd part in coordinate $i=\pi(l)$ of the chosen current is
$\sum_j(u_{b_l}-\delta_{b_l,j})\mu_{j,i}$. A nonzero term requires
$f_l\ne i$. In the corresponding factor $X_i$ of (1) only the same
path survives the separate exchange of its two fractions. For $s$
assigned pairs on one path the integral of the product of squared
differences is $2^s/(H-1+2s)!$, by expanding each square and applying
the simplex factorial rule. This proves (2).

For sufficiency restrict to the $n$ long branches. Start with an
array indexed by all $n$-tuples of coordinates, supported on permutations
and equal there to the products of the assigned direction entries.
The numerator in (2) applies the tensor power of the matrix with
zero diagonal and ones elsewhere, invertible since the eigenvalues
are $n-1,-1$. The factorials then divide each resulting entry by a
positive integer. Up to $(-1)^n$ the last map is the integral of
$$
    (I-u{\bf 1}^{\mathsf T})^{\otimes n}
$$
with weight $u_0^{H-1}$, where $u$ lists the long-branch fractions
$u_1,\ldots,u_n$ and $\mathbf 1$ is the all-ones column. In a fixed
basis starting with a basis of the sum-zero subspace, each factor is
triangular with diagonal $1,\ldots,1,u_0$. Every integrated diagonal
entry is strictly positive. Thus this last map too is invertible.
The $n!$ permutation columns are independent and a single nonzero
matching suffices. For any extra slot choose an internal charge on
which its direction is nonzero. Such a charge exists by the span
calculation on the paths. Replace this constant by its signed sum
of incident currents and expand. At least one choice still has
nonzero integral, proving sufficiency at every length.

The [permutation determinant calculation](../../../notes/reviews/2026-12-13-distinct.md)
shows that using each path just once suffices at every allowed
integer dimension through twenty loops. At arbitrary loop order
a [change of pair magnitudes](../../../notes/reviews/2026-12-13-distinct-bound.md)
by a factor $\lceil 2\sqrt n\rceil$ gives the distinct-path
conclusion at every allowed dimension.

## Direct-edge numbers

For the word using each active coordinate once on the direct edge
the final simplex integral in (2) is $(H+n-1)!/(H+2n-1)!$.
The sum reduces to functions $f$ with $f_i\ne i$ and hence has
strict sign after multiplication by the common sign. The first
values at $H=2n-2$ are

| Loops | Signed value |
|---:|---:|
| 2 | $-1/45$ |
| 3 | $17/5953500$ |
| 4 | $28879/111507334438500000$ |
| 5 | $417569/112741725697627471885440000000$ |

The [independent path calculation](../../../notes/reviews/2026-12-13-minimal-words.md)
checks twelve signed values and ranks using each long path once.
The [replay](minimal.py) computes the direct words through twelve
loops. To count with given occupancies $s_j$, mark a subset of
$t$ required fixed points for inclusion and exclusion. The remaining
slots admit $(n-t)!/\prod_j(s_j-\delta_j)!$ assignments where
$\delta_j$ is one for marked $j$ and zero otherwise. Negative
occupancies give zero. The recurrence records total occupancy and
number marked. [Exact results](minimal.json) include checks against
enumeration through six loops, fifteen signed electrical determinants
and all first tensor ranks through four loops.

~~~sh
python3 -B minimal.py | cmp - minimal.json
~~~
