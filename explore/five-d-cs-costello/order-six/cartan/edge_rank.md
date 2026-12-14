# Exact kernels of the edge insertions

Take any of the 1,143 six-loop placements in the [folded stream](fold.md).
Assign an arbitrary constant real two-vector to each of its fifteen
core edges, identical on all segments of an edge. Consider the map
from these thirty real entries to the signed scalar density
[(1) after integrating all three positions](edge_poles.md).
Its kernel is generated entirely by the compulsory position columns
and the [minimum cut restriction](soft.md#a-minimum-cut-restriction).

This gives the following exact ranks. The last column is the sum
of the individual ranks, keeping the placements separate.

| Region away from the root | Placements | Rank on each | Sum |
|---|---:|---:|---:|
| None | 585 | 27 | 15,795 |
| One loop | 389 | 6 | 2,334 |
| Three loops | 13 | 18 | 234 |
| Five loops | 156 | 14 | 2,184 |
| Total | 1,143 | | 20,547 |

On the **31 placements contributing to the sixth power** there
is a stronger result. Give all placements on the same core exactly
the same fifteen length variables with the same numbering and
sum the densities. The kernel remains precisely the direct sum of
the individual kernels. Thus no further constant-coefficient
relation appears, even for this common domain.

| Core | Placements | Joint rank for arbitrary velocities | Rank of the physical sixth-power edge terms | Length settings |
|---|---:|---:|---:|---:|
| 51 | 8 | 139 | 27 | 216 |
| 53 | 7 | 150 | 28 | 189 |
| 56 | 7 | 113 | 26 | 189 |
| 59 | 6 | 86 | 20 | 162 |
| 64 | 3 | 39 | 8 | 81 |
| Sum | 31 | 527 | 109 | |

In particular each of the [109 listed terms](velocity.json)
is needed if only their constant coefficients may change. These
ranks concern functions before integration in the core lengths.
Changes of variables, including relabellings in the integral,
may give further relations.

## Upper bounds

On each edge subtract the span of its routing jumps, as in the
[velocity calculation](velocity.md#the-velocity-class). With
$m_i$ marks this leaves $2-m_i$ possible dimensions, since two
jumps on one edge are independent. When there is a critical region,
set the bound to zero unless at least one segment is internal to
the region. With an external mark in the region, also bound each
remaining dimension by one, taking only the bracket against the
momentum of that mark. Both restrictions hold pointwise by the
minimum cut theorem, hence also after position integration.
The [enumeration](edge_rank.py) checks all region and edge counts.
For the one- and three-loop regions there are respectively three
and nine unmarked internal edges. Each five-loop region has one
interior mark. Counting the fifteen internal segments on their
fourteen edges leaves one transverse entry per edge.

## Lower bounds

Evaluate the density multiplied by the square root of the core
determinant, omitting the constant $1/(6\pi^3)$. This common
nonvanishing multiplier leaves the ranks unchanged. The functions
have rational coefficients by the [short rules](velocity.md#short-position-rules).
On core $g$ take settings $p=1,2,\ldots$ with lengths
$$
 T_k=1+\left((17g+15485863p+491k+83k^2)
              (129+193k+13kg+77p)\bmod 50003\right),
 \qquad 0\le k<15 .
$$
Use the number of settings in the second table for the specified
31 placements and exactly the rank bound in the first table for
each other placement. Work modulo the prime $1000000009$, using
$263655498$ for the square root of fifteen. All divisions are checked.

The [driver](edge_poles_main.cpp) uses the
[original determinant](../color-spans/values.cpp), replacing the
first holomorphic column by successive coordinate vectors in
dimension twelve and giving that column zero metric differential.
At each position node the result is linear in that column. Sum with
the short rule weights. On edge $e$, multiply by its length and
contract the appropriate six entries against the common cycle
column of its segments. This gives both velocity coefficients.
Include the factor $\prod_i T_i^{m_i}/D$ from the marked positions
and the signed denominator. No signs are discarded in this step.

For each placement, the matrix with thirty rows and one column per
setting has rank equal to the upper bound. For each core of the
second table, stacking those matrices also attains the sum of the
bounds. The nonzero minors in the prime field lift to nonzero
rational determinants at positive lengths. They prove the same
lower bounds for the real functions, completing both claims.

## Rank powers

For each placement one can now compute the exact dimension spanned
by its three physical densities for the second, fourth and sixth
powers of the matrix size. Reduce the velocity rows as above, then
take the rational rank of the three rows of remaining entries.
This gives dimension one on 80 placements, two on 1,033 and three
on 30. The nonzero counts are

| Power | Edges counted within placements | Placements |
|---:|---:|---:|
| 2 | 11,918 | 1,143 |
| 4 | 11,902 | 1,143 |
| 6 | 109 | 31 |

Keeping each placement-edge pair separate, the corresponding
three-row ranks are zero on 5,221 pairs, one on 6,591 and two on
5,333. The [receipt](edge_rank.json) also checks the physical
placement ranks and nonzero counts directly on the sampled values.
Summing the first three evaluations recovers all fourteen core
ranks and all sixth-power controls of [the earlier test](velocity.json).

Generate the folded stream as in [fold](fold.md#replay-and-rank-scope).
The optional cache stores the two sample streams. Reuse checks their
full hashes against the receipt. Omit the option for a fresh calculation.

~~~sh
python3 -B edge_rank.py /tmp/fold.jsonl --cache /tmp/edge-check | cmp - edge_rank.json
~~~
