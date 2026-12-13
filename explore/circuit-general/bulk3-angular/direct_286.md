# Full currents on cube graph 286 and sharpness for all nonsingular sources

The [complete result](direct_286.json) gives the exact bare entry and
all 48 first-current coefficients on original edges in the
[unit frame](README.md). For arbitrary balanced sources supported on
8, 9, 10 and 11, multiply every
entry by the fifth power of the determinant of the first three source
vectors. Contract the three columns of each current with the same
three vectors. The answers are positive current moments, hence each
first displacement derivative has the opposite sign. Singular source
frames give zero throughout.

## Independent integrations

The [calculation](direct_286.py) replays the [bare result](bare_286.json)
before computing the four independent inserted integrals in the table.
The original chains $3,8,9,6$ and $5,10,11,7$ are integrated with
all affine flow terms included. Centers 0 and 4 give the sole parallel
pair between vertices 1 and 2. After merging that pair use the
[complementary V7_2 map](routes.json), both three-link paths and the
plane integral as in [graph 307](direct_307.md).

| Coefficient | Original current and unit direction | Level | Terminal scalar terms | Plane terms |
|---|---|---:|---:|---:|
| $K$ | Bare | 8 | 1,278 | 15,671 |
| $A$ | $2\to4$, source 10 | 9 | 14,963 | 23,097 |
| $B$ | $6\to7$, source 9 | 9 | 32,588 | 22,610 |
| $C$ | $6\to7$, source 10 | 9 | 10,474 | 22,175 |
| $D$ | $10\to11$, source 9 | 9 | 39,250 | 22,680 |

The 148 affine source and signed graph-symmetry equations have rank
43 with $K$ fixed. The remaining free slot, source 10 on $10\to11$,
equals $3K/8$ by the [dipole identity](../six-loop-source-polynomials/dipole.md#rescaling-a-single-conductance).
The injection in that direction is $+1$ at 10 and $-1$ at 11.
This supplies all five free entries, and substitution verifies every
original equation. The receipt supplies rational interval signs for
all entries by the [Euler series bounds](direct_307.md#exact-signs).
All 48 first-current coefficients are nonzero in this frame.

## A sharp span in every nonsingular rational frame

For every positive length, every prescribed ordered list of holomorphic
indices and every fixed nonsingular rational source frame, the moments
on the four graphs 236, 286, 288 and 307 together span exactly
$$
 \mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(5)
  +\mathbb Q\zeta(3)^2+\mathbb Q\zeta(7).
$$
The edges may vary freely, including repetitions. This strengthens
the [unit-frame calculation](direct_rank.md) without introducing
an independence conjecture. The same statement then holds for the
full list of 180 graphs by the [upper bound](README.md).

**Direction dependence.** Fix a direction, and let $(x,y,z)$ be its
entries at 8, 9 and 10 in this order. Write
$$
 r=x+y,\qquad s=y+z,\qquad t=y-x.
$$
These three coordinates are invertible over the rationals.
Divide out the nonzero common source determinant power.
The moment span for one direction includes the bare value on each
graph, by summing signed currents around a source with nonzero
injection in the given direction and dividing by that injection.

On graph 286 the five edges with indices $5,7,11,14,15$ are the
complement of a spanning tree. The remaining edge values follow by
conservation from these and $K$. Put $H=B-C$. After subtracting the
indicated multiples of $K$, the five currents in direction $(x,y,z)$
are exactly

| Edge index | Multiple of $K$ subtracted | Remaining combination |
|---|---:|---|
| 5 | $r/2$ | $sA-rH$ |
| 7 | $0$ | $rH-sC$ |
| 11 | $0$ | $rH+sC$ |
| 14 | $3(x+z)/8$ | $(t-2s)D$ |
| 15 | $3(x+z)/8$ | $tD$ |

Taking sums and differences shows that, beyond $K$, these generate
$rH,sA,sC,sD,tD$. For graph 307 let $L$ denote its bare row and $F$
the current on $10\to11$ in the direction of source 9. Its rows 14
and 15 have the same formulas with $D,K$ replaced by $F,L$. Thus
$sF,tF$ are both available. All graph 307 entries are combinations
of $L,F$, and at $s=t=0$ every row is a multiple of $L$.

Let $P,Q$ be the bare rows of 236 and 288. In the column order of the
displayed period space, the [coefficient check](sharp_286.json) gives
$$
\begin{aligned}
 \det(P,K,Q,L,F)
 &=-\frac{706166458271248690868877346547}
 {9257286061550724433628310511747596288000000000000000},\\
 \det(P,K,Q,L,H)
 &=\frac{273216433216976248144450350753067}
 {595111246813975142161819961469488332800000000000000000}.
\end{aligned}
$$
If $s$ or $t$ is nonzero the first determinant suffices. Otherwise
$r\ne0$ and the second suffices. This covers every nonzero direction.

To lift this result to a prescribed list, realize a first moment in
one slot and multiply by the signed current conservation identities
at nonzero injections for each other slot. The same argument realizes
every bare row. Consequently one can use each generator whose
coordinate $r,s,t$ is nonzero in at least one prescribed direction.

## When two graphs suffice

The same row operations give the following ranks for the two cube
graphs alone. Each generator is included only once. A coordinate is
called present when it is nonzero. For several directions use the
union of their present coordinates, which gives the combined
first-moment rows inside the longer word span.

| Present coordinates | Generators | Rational coefficient rank |
|---|---|---:|
| $r,s$, with or without $t$ | $K,A,B,C,D,L,F$ | 5 |
| $s$ without $r$, with or without $t$ | $K,A,C,D,L,F$ | 5 |
| $r,t$ without $s$ | $K,H,D,L,F$ | 5 |
| $r$ alone | $K,H,L$ | 3 |
| $t$ alone | $K,D,L,F$ | 4 |

The only exceptions to full rank for a single direction are the
two lines generated by $(1,1,-1)$ and $(1,-1,1)$. Indeed these are
exactly the $r$ and $t$ axes in the transformed coordinates.
Thus the two cubes already suffice at every length whenever the
list uses two distinct indices in a nonsingular source frame.
Two independent columns cannot both lie on just one exceptional line.
A list using just one index suffices as well if the indicated column
lies on neither line. The exceptional ranks here describe the
first-moment rows. Higher moments could recover further generators.

On 286 alone the bare and first-current entries have coefficient
rank four. The $\zeta(3)^2$ channel is absent. Hence the first
currents on this graph, varying the edge and direction, span
$1,\zeta(3),\zeta(5),\zeta(7)$ over the rationals. This assertion
uses the rank and the recovery of the bare entry by conservation.
The stronger two-cube and four-graph conclusions use
$\zeta(3)^2$ from graph 307.

The [independent review](../../../notes/reviews/2026-12-13-cube-currents.md)
also treats repeated insertions with a fixed marked edge.

## Reproduction

With NetworkX and python-flint run

~~~sh
SV_WMAX=9 python -B direct_286.py | cmp - direct_286.json
python -B sharp_286.py | cmp - sharp_286.json
~~~

The optional `--export` argument to [direct_286.py](direct_286.py)
writes the scalar and plane intermediates in a supplied directory.
The [separate rank check](sharp_286.py) verifies the complementary
tree, every displayed chord formula and the exceptional direction on
graph 307. It uses rational row elimination and permutation determinants.
