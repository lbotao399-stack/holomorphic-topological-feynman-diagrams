# Readings shared by all nine triangle graphs

[Independent checks](2026-12-13-z5-nonincident.py) ·
[Coefficient tests and exact counts](2026-12-13-z5-nonincident.json) ·
[Individual graph theorem](../../explore/circuit-general/bulk3-angular/v7_triangles.md)

Take any subfamily of at least two of
$69,70,71,73,74,75,178,179,180$. Use a nonzero charge
$(a,b,c,-a-b-c)$ on sites $8,9,10,11$ of each graph. The charge
may be common or chosen separately. Read the same set of original
edge labels on each graph. Supply all bare rows. Require the joint
coefficient span to equal that using all edges, **for every subfamily
and every choice of the charges**. The columns are the formal
$1,\zeta(3),\zeta(5),\zeta(3)^2,\zeta(7)$ coefficients.

| Charges | Require constants by cuts | Minimum | Number | One example |
|---|---|---:|---:|---|
| Common | No | 3 | 237 | 0,1,10 |
| Separate | No | 4 | 655 | 0,1,3,10 |
| Common | Yes | 7 | 3 | 4,6,9,10,12,13,15 |
| Separate | Yes | 7 | 2 | 4,6,9,10,12,13,15 |

These four counts work over every field of characteristic zero.
With at least three graphs required, and no cut condition, label 15
alone always works, even with separate charges. It is the only
single label that works for all such subfamilies with separate
charges.

## Original transfers

For each of the 42 integrated slots of the last three graphs the
[grounded inverse test](2026-12-13-z5-general.md#original-integrals)
checks two resistance points using uncompressed simplex and parallel
integrals. There are 2,600 solves per graph. Check every scalar tuple
against all 40 cut inequalities. The two fixed-product angular checks
use the [differentiated Mellin sums](2026-12-13-current195.py).
In the real Euler functional every coefficient at orders $-5$
through $-1$ vanishes and the finite part equals the reported
channels. The final checks use original incidence equations, the
direct reading on edge 15 and independent sign intervals.

| Graph | Scalar terms | Plane rows | Euler coefficients checked | Positive, negative |
|---:|---:|---:|---:|---|
| 178 | 1,203,123 | 145,315 | 3,132 | 15, 33 |
| 179 | 1,107,369 | 198,118 | 4,724 | 29, 19 |
| 180 | 1,345,015 | 191,468 | 4,769 | 20, 28 |

For the individual measurement matrix on the nine graphs,
enumerating complements gives 95 eight-sets that are forests
with one marked site per component on every graph. Multiply the
given common matrix on the first such set directly into the
original tensors. Remove the last, high, coordinate from all
but the fourth row by that row. The first three rows on the
remaining three columns have a determinant cubic. After clearing
denominators and common content it has no projective root at the
indicated prime, checked directly at 34,245 points in all. Adding
the next two rows gives ten three-row determinants spanning all
ternary cubics, here checked over the rationals. The first five
rows have rank five modulo bare before choosing the charge.
The lift argument in the individual theorem applies since the
fourth and third rows in the reduced diagonal basis at the
displayed point are independent. Thus the two specified minors
suffice locally to force all maximal minors to vanish.

## Joint rank

Any three bare rows span the first three coordinates, called low.
Every remaining pair of coordinates, called high, in graph $i$ has form
$$
            r_{ie}\alpha_i(z)(1,t_i),\qquad z=(a,b,c).
$$
Here $e$ is the label, $r_{ie}$ a rational scalar, and
$\alpha_i(z)=a$ except that $\alpha_{178}(z)=a+b+c$.
The first six slopes $t_i$ are distinct and nonzero. The last
three are zero. Call a graph active when its form is nonzero.
The joint rank with all labels is three plus the number of distinct
active slopes capped at two. The individual graph theorem supplies
all low coordinates even for a single graph. For at least three
graphs the only remaining test is whether restricting the labels to
those read keeps the rank of the active slopes. This proves the
single-label assertion by intersecting the supports of $r_i$
over all nine graphs. With separate charges any one graph can be
the sole active graph.

For two graphs $i,j$ remove the first two low coordinates using
their bare rows. Write $L_i z$ for the remaining low column over
the chosen labels and use $r_i$ for the selected column of high
multipliers. Do the same for $j$. The script uses the row space
of the coefficient matrices to test every subset. Adding one label
adjoins its rows to the previous space, so the update depends only
on that space.

### Separate charges

Both $r_i,r_j$ must be nonzero by the sole-active test. The low
column must be independent of the high columns. Define
$$
       T_i=\{u:\operatorname{rank}(L_i-u r_i\alpha_i)<3\}.
$$
In this expression $\alpha_i$ denotes its row of coefficients.
The three-row determinants are affine linear in $u$, since
$r_i\alpha_i$ has rank one. Thus $T_i$ is empty, a rational
singleton or the whole field. When the slopes differ, the
two high columns can be changed independently to the two graph
blocks. Failure is equivalent to $T_i$ and $T_j$ both nonempty,
choosing the two charges in the corresponding kernels. When
the slopes agree, failure is equivalent to
$T_i\cap T_j\ne\varnothing$. This includes inactive charges,
where the low column on that graph must vanish to permit failure.
The criteria are field independent. Successful sets for every
pair already meet every high support, hence work on all larger
subfamilies.

### Common charge

For distinct slopes, stack the low columns into $Lz$ and embed
$r_i,r_j$ into disjoint row blocks. For each of the four activation
patterns solve
$$
         Lz=\sum_{k\ {\rm active}} u_k r_k
$$
with $\alpha_k(z)=0$ for inactive graphs. The active multipliers
must be independent for every pattern, and the kernel test seeks
a nonzero charge avoiding all active hyperplanes. This is possible
exactly when the kernel is nontrivial and no active hyperplane
contains it. Indeed a finite union of proper subspaces does not
cover a vector space over an infinite field.

For equal slopes put $Hz=(r_i\alpha_i(z),r_j\alpha_j(z))$ in
the stacked row space. First check that $\ker H$ is exactly
the simultaneous zero set of both forms. Failure of the low
column now means some $L-uH$ has rank below three. Its maximal
minors have degree at most two. Their greatest common divisor
therefore gives the rational, real and algebraically closed tests
by the discriminant alone. For each of the pairs $(178,179)$ and
$(178,180)$ there are 40 successful rational two-sets and only 36
over the reals or the algebraic closure. This distinction disappears
upon intersecting requirements over all pairs. The receipt verifies
the larger-family test separately on the four realizable activation
patterns. For families already in the
[earlier six](2026-12-13-z5-binary.md) the pair masks coincide
exactly with that calculation.

## Ordered words

For the cut requirement the complement must separate all four
marked sites on each graph. A cut around a nonzero injection gives
a linear combination equal to one pointwise. Thus the seven-sets
supply the bare rows and any first readings using only products
of the prescribed positive length. The two separate-charge
seven-sets even allow choosing a different position in each
graph. The resulting lower bound is three plus the number of
distinct slopes ever active, capped at two additional channels.

Use the parent of the three original archive directories named
htf178, htf179 and htf180.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B 2026-12-13-z5-nonincident.py "$archive" \
  | cmp - 2026-12-13-z5-nonincident.json
~~~
