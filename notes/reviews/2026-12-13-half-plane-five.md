# The odd-order boundary reduction and an exact cancellation criterion

The [fifth-order calculation](../../explore/circuit-general/topological/boundary-four/fifth/README.md)
passes an independent check using only the cycles of the **physical**
graph, keeping its two ground vertices distinct. Before assigning the
heights and image signs, the signed face coefficients obey the following
stronger rule at every odd order.

Partition the edges occurring in cycles into blocks by joining the
supports of any two simple cycles with a common edge, taking transitive
closure. Write $r_j$ for the dimension of the circulation space in
block $j$, and $b$ for the number of blocks. Use the same pulling
order by physical edge supports in all chambers. In the table indexed by
unoriented simplices of the phase-zero boundary, the absolute integer
coefficient at every occurring entry is
$$
 \begin{cases}
 0 &\text{some }r_j\text{ is odd},\\
 2^{b+1} &\text{every }r_j\text{ is even}.
 \end{cases}
$$
The extra factor two includes folding the opposite phases together.
An odd block therefore kills the integral. In the other direction,
nonzero entries at this intermediate stage can still cancel in
the final integral.

## Proof

Take an odd number $n$ of insertions. Work after the standard
connectedness, ground and bridge reductions. For a conserved
horizontal frequency $k$ on the original $2n$ edges, in their
original orientations and with either sign, use
$\beta(k)=-\sum_{e\to 1}k_e$. Here 1 denotes the right ground.
The added positive edge from ground 0 to ground 1 has frequency
$\beta(k)$ by conservation at ground 1. This gives exactly the
half-space $\beta\ge0$ and has determinant one when eliminating the
added frequency. The opposite half contributes equally to the
odd imaginary part. The plane $\beta=0$ is the ordinary circulation
space on the graph with both grounds distinct.

In the notation of the [fourth-order audit](2026-12-13-half-plane.md)
let $T$ be the tree after identifying the grounds, $W$ its ordered
chord complement, and $B$ the grounded incidence. Each full simplex
of the half-space has ordered **signed** cycles $v_1,\ldots,v_n$
in physical coordinates. Its orientation factor after folding is
$$
 2\operatorname{sgn}(T,W)\det B_T\,
   \operatorname{sgn}\det\big[(v_i)_W\big]_{i=1}^n .
$$
Indeed the tree row signs cancel against their copies in the full
frequency sign, leaving precisely the signs on $W$. The remaining
height and lower-endpoint sign is independent of these orientations.
The angular gap rows are computed from absolute cycle vectors.

The cofactor identity introducing a first row of ones is the
alternating boundary of each simplex. Clearing denominators proves
the identity even for singular row matrices. The common projective
cutoff scales the row of ones by a constant and therefore preserves
it. On a shared facet pulling restricts to pulling with the induced
ordering. This follows by successively coning from the first ray,
retaining cones containing the face when that ray is on the face,
and otherwise using the facets omitting that ray. Equivalently,
intersect a pulling triangulation of the unit cross-section with
a supporting hyperplane. Its restriction is the pulling triangulation
of that face. On intersecting two orthants the differing signs occur
only on zero coordinates. Consequently common facets carry the same
ordered absolute rows, in opposite orientations. Only the physical
circulation fan remains. On one of its $(n-1)$-simplices the
determinant above uses **any** first row $p$ with $\beta(p)=1$,
followed by the ordered signed physical rays. Changing $p$ adds
a linear combination of the other rows.

Every cycle block can be reversed independently. This preserves
the boundary fan and all absolute supports. It changes orientation
by $(-1)^{r_j}$. Conversely, take two signed lifts of the same
ordered absolute simplex. Each simple cycle has only two possible
orientations. Since all rays in a chamber agree on shared edges,
the lifts differ by a simultaneous reversal on each connected
overlap block of the **basis** cycles. These basis blocks are exactly
the blocks of the full graph. Indeed any simple cycle can be
expanded in the simplex basis. If it met two disjoint basis blocks,
the partial sums for the blocks would give nonzero circulations
supported on proper subsets of a simple cycle. This is impossible.
Bridges occur in no basis vector and give no further choices.
Every simplex therefore has precisely $2^b$ lifts. Summing their
orientations gives the stated rule.

## Fifth-order verification

The [replay](2026-12-13-half-plane-five.py) starts with a tree on
seven vertices, takes all sixteen binary sums of the four fundamental
cycles, and extracts the minimal nonempty supports. It independently
orients each simple cycle and enumerates compatible signs on the
active edges. For any face the directed simple cycles span the full
cycle lattice on their union. Indeed their sum is strictly positive
there, so adding enough copies to an integral circulation makes it
nonnegative. One can then subtract directed simple cycles until no
flow remains. Hence binary rank suffices for these face tests.
For determinants the first row is the signed tree path from 1 to
0. Each resulting integer face coefficient is compared with the
alternating boundary of the production five-dimensional cones.

The [receipt](2026-12-13-half-plane-five.json) covers 2,185 direct
graphs, 156,902 signed simplices, 281 odd-block cancellations and
72,173 surviving unsigned entries. The fixed-point integers are
inputs. The four-child integration in the code uses the same
regular derivative and logarithmic reconstruction as in the
[volume proof](../../explore/circuit-general/topological/boundary-four/volumes.md).
The positive-power reconstruction of a child integrates downward
from logarithmic degree three. Degree zero at the parent has initial
value zero at infinity. Delaying the sum over at most 25 signed
minor occurrences preserves the exact expression and multiplying
the established size-five error by 25 covers the separate divisions.

The base-sixteen packing is safe since the five aerial vertices
have at most two incident cycle edges each. Every gap digit is even
by incidence and at most ten, so the halved digits fit in three bits.
The four packed rows fit in sixty bits. The odd Fourier factor and
the imaginary constant give $-1/(64\,2^m\pi^4)$ with $m$ aerial heads.
[Banks, Panzer and Pym, Theorem 1.2 and Table 1](https://arxiv.org/pdf/1812.11649#page=5)
give the real lattice denominator $11520$ on $C_{5,2}$ after doubling
each aerial-head form. Thus the required integer is $-180/\pi^4$
times the signed logarithmic sum. The independent enclosure uses
$\pi/4=\arctan(1/2)+\arctan(1/3)$ and checks every coordinate within
$1/100$ of a unique integer. Reconstructing all sorted labels and
their pair reversals gives 8,644,192 nonzero weights out of 24,300,000.
In each of the five aerial cycle counts the integers obtained by
multiplying the direct weights by 46,080 have greatest common divisor
one. This proves all five sharp additive-group statements.

~~~sh
cd notes/reviews
OPENBLAS_NUM_THREADS=1 python -B 2026-12-13-half-plane-five.py | cmp - 2026-12-13-half-plane-five.json
~~~
