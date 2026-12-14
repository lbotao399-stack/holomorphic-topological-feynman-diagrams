# Independent calculation of the three-ghost four-loop matrix

The three signs, all eighteen candidate values and the determinant in
[the fivefold calculation](../../explore/taxonomy/10d-order-four/lower/three/README.md)
agree. The [replay](2026-12-13-three-ghost.py) reads only the final
witness data and the existing [ordinary prism table](../../explore/circuit-general/assembly/tables/prism_q9.json).
It does not call the lifted numerator or the production period routines.

## Ribbon and degree tests

Disjoint external matrix-unit circuits force three distinct occupied
faces. For traceless matrices the identity part of the singleton wave
decouples at the cubic commutator, before the ribbon expansion.
An interaction leaf with one spoke brackets two disjoint circuits and
vanishes. A leaf with two spokes is excluded by parallel edges, one
with no spoke by its bridge. Hence the two vertices above internal
degree two both have degree three. The Euler characteristic of the
capped oriented ribbon gives three faces and genus zero. A dumbbell
would force the spoke face to use both lobes to avoid a bridge. Its
singleton lobe could then have at most five vertices including the
branch. This violates the one-cycle inequality.

In a theta graph the faces label the three paths and orient them
by the cyclic order of one branch. No ribbon automorphism remains.
The replay counts weak compositions of the twelve wave positions
and checks the cycle inequalities on **induced vertex subsets** of
the six-vertex skeleton. A full chain has at most five edges. Indeed
its deletion leaves at least three cycles, so at least sixteen other
edges are required. Completing any connected skeleton edge set to
its induced subgraph can only decrease the surplus of its length over
five times its cycle rank. Checking connected induced sets therefore
suffices, since surplus adds on disconnected components. Partial
chains add no cycles. This gives 53 and 39 possibilities and 3,036
labelled terms. In each wave coordinate the column differences
must be independent in the cycle matrix. Applying this test directly
leaves six terms per wave row before the three input rotations.

The check treats flags as half-edges. Crossing a paired edge and
taking the next flag recovers the three prescribed oriented traces.
Removing heads before tails, then removing inputs and ordering
outputs, gives the exterior sign. The eighteen internal reversals are
even in total. Passing the three differentiated inputs across the
twelve outputs is also even. The three spoke minuses cancel the three
left-derivative transpositions. Each of the three rotations agrees.
There is no further four-loop geometric sign.

## A bordered determinant

Use the last spanning tree in descending edge order, ground the
insertion and take an integral cycle matrix $C$ with
$\det[B^{\mathsf T}; C]>0$ in the tail-positive incidence convention.
Write $Y^0$ for tree currents and $v_e$ for the column with the four
cycle entries $C_e$ followed by the five tree currents at edge $e$.
Order the rows in four blocks of nine. The following square matrix has
36 columns, in the indicated order.

* For $(i,j)$ in lexicographic order from zero through three, omitting
  $(3,3)$, place $\sum_e C_{je}t_e v_e$ in block $i$ and zero
  elsewhere.
* For all 21 edge labels place $C_{ie}v_e$ simultaneously in each
  block $i$.

Its determinant is precisely the signed numerator at denominator
power nine. To verify this, shear the last five entries in each block
by the first four, replacing tree currents by voltage currents $Y$.
Then the first fifteen columns have zeros in the current positions.
Move the cycle positions first, then order current positions by
coordinate first. Both permutations are even. On each cycle block
multiply by $M^{-1}$, where $M=C\operatorname{diag}(t) C^{\mathsf T}$,
paying $(\det M)^4$ in the original determinant. The first fifteen
columns now give identity pivots. The remaining 21 rows are
$$
 b_e=C_{3e}(M^{-1}C)_{3e},\qquad
        C_{ie}Y_e^a \quad (a\text{ first},i\text{ second}).
$$
Since $\sum_e b_e t_e=1$, this is exactly the positive radial
cofactor multiplied by the required fourth determinant power.

The calculation instead eliminates the **constant** 21 columns
first, with a complementary pivot set built from the last row up.
It computes the remaining determinant by fraction-free elimination.
The two saturated coordinates eliminate all dependence on relative
splits across their eight wave marks by subtracting adjacent columns.
For an independent specialization, split times within each of the
thirteen remaining groups in ratio $1:2:\cdots$ and remove the
resulting powers of the sums of these weights. Two grounded solves per
term at other positive time choices test the determinant and the split
rule. The replay checks all 36 identities and obtains fifteen nonzero
polynomials.

For one group with $m$ times, its total raised to the power $j$
multiplies the normalized chain moment by
$(m+j-1)!/(m-1)!$. Divide at the end by each ordinary chain
factorial, its final power minus one factorial. The replay orders
each surviving prism by taking the least power tuple over all twelve
graph isomorphisms to the table graph. This uses 1,277 distinct
prism orbits across the three rows. Summing with the exterior sign
and threefold rotation gives determinant
$$
  -\frac{23333772641}{1725266865358747177379168256000000000}.
$$
The fifth coordinate (zero-based 4) occurs once in each row, so
taking its total derivative on the inputs preserves the result at
every higher derivative count. This verifies the span on these
three inputs for the stated ranks, without assuming independence
of zeta values.

[Exact receipt](2026-12-13-three-ghost.json)

~~~sh
python3 -B 2026-12-13-three-ghost.py | cmp - 2026-12-13-three-ghost.json
~~~
