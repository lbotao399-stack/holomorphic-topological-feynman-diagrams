# Twelve subdivisions with a doubled triangle side

[Calculation](arms.py) · [Edge sets and certificates](arms.json)

Suppress the four bivalent sources in the
[410 historical bulk-three graphs](../fiveloop/enum_d3.json),
retaining the number of sources on each suppressed edge.
Take core `V8_1`. All 136 such records have two disjoint
triangles with a unique edge between them. Require

* two sources on one triangle side incident with the edge
  joining the triangles,
* one source on a different triangle side, in either triangle,
* one source on an edge from a triangle to a vertex outside
  both triangles.

This uses exactly four sources. The rule involves no current
values. The calculation enumerates both triangles and their
joining edge on each of the 136 records, tests every marked
edge against the three conditions and requires each condition
exactly once. The exhaustive list of first tensors is

[78](../bulk3-star/graph_078.json), [81](current_81.json),
[87](current_87.json), [90](current_90.json),
[132](../bulk3-star/graph_132.json), [135](current_135.json),
[151](current_151.json), [152](current_152.json),
[153](../bulk3-star/graph_153.json), [154](current_154.json),
[157](current_157.json), [169](current_169.json).

The [nine double-spoke graphs](v7_spokes.md) are disjoint
from this list because the doubly marked edge lies outside
the triangles there.

## Common labels with independent charges

Use the original oriented labels numbered from zero. Assign
a nonzero balanced charge on vertices 8 to 11 independently
in each graph. A reading is the signed integral of one edge
current with that charge. We pool the readings on the same
set of labels across graphs. No bare integral is supplied.
Rank refers to the five formal coefficients in order
$1,\zeta(3),\zeta(5),\zeta(3)^2,\zeta(7)$. The three
injection rows at each edge use vertices 8 to 10 against
11. The check verifies conservation coefficient by coefficient
at all twelve vertices, using all 576 injection rows.

**Three labels are minimal. Exactly 554 of the 560 triples
give rank five for every assignment over the real numbers
or the complex numbers. All 554 work over every field of
characteristic zero.**

To prove this, fix a candidate nonzero linear functional on
the five coefficients. A graph admits a nonzero charge killing
the functional on every reading precisely when the matrix of
its selected rows after applying the functional has rank below
three. Each row has three entries, one per injection. Two
labels therefore always fail. On three labels there is just one
homogeneous cubic determinant per graph. A single functional
must kill the readings in every graph, so we seek a common
projective zero of the twelve cubics.

For 553 triples, the cubics times all degree-two monomials span
all 126 homogeneous quintics in the five functional coordinates.
For labels $(5,11,12)$ the degree-three multiples span all 210
sextics. The ranks hold modulo the prime $1000000007$ with every
denominator invertible, hence also over the rationals. In either
case the pure powers exclude every projective zero.

In the six remaining triples, flatten each edge's three
injection vectors to one row of length fifteen. If the three
rows are dependent then the cubic vanishes identically.

| Triple | Graphs with independent flattened rows |
|---|---:|
|0, 1, 2|0|
|0, 3, 4|0|
|1, 5, 6|0|
|2, 7, 8|1|
|3, 7, 9|4|
|5, 10, 11|4|

At most four real cubics in five variables have a common
nonzero real zero. Here is a parity proof also used below.
For as many homogeneous cubics as the projective dimension,
start with products of three real linear forms each in general
position. Choosing one form per product gives a simple point
for every choice, so the count is a power of three and hence odd. Deform along a line of systems to
the desired equations, adjoining zero equations when needed.
The locus of parameters with a nontransverse complex projective
zero is closed by projective elimination and excludes the
starting parameter. Away from those finitely many parameters
the complex count is constant by compactness and local
continuation. Conjugation therefore gives a real zero for
nearby real parameters. Compactness of real projective space
gives a zero at the target as well.

## Ordered products by conservation

Use a graph if its unselected edges separate the four source
vertices into distinct connected components. On this graph,
sum conservation over the component of each source. Each such
cut uses only selected labels, and the signed sum of its
currents is the charge there. For any nonzero charge at least
one sum gives a nonzero constant. Conversely, if two sources
share a component then a dipole between them makes all these
cut sums vanish. This is precisely the criterion for padding
by conservation for every charge.

**Six common labels are minimal in this construction. Among
six-sets exactly 62 work over the real or complex numbers,
precisely those with at least three usable graphs. Each works
over every field of characteristic zero for any prescribed
nonempty ordered charge list in each usable graph.**

| Labels | 0 usable | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|5|4347|14|6|0|1|0|0|0|0|
|6|7645|200|101|31|22|6|1|1|1|

At length one a failing functional must annihilate the bare
coefficient row of every usable graph by the cut identity.
For such a functional the selected rows obey at least three
independent linear relations per graph. Indeed the three cuts
at vertices 8, 9, 10 yield the three independent injection
coordinates before integration, so their edge combinations are
independent. With five labels one can annihilate all at most
four bare rows and at most two charge equations remain per
graph. This gives a failure even over the rationals. Fewer
labels can only decrease the available readings and usable
graphs.

With six labels and at most two usable graphs the annihilator
of the bare rows has dimension at least three. After the cut
relations each graph contributes at most one cubic on this
space. Restricting to three dimensions gives a real failure
by the same parity argument.

For the 62 successful six-sets the bare rows have rank equal
to the smaller of five and the usable count. Thus nine sets
already have five independent bare rows. For 22 sets the
remaining annihilator is a line and a three-row determinant
is nonzero there. For the other 31 sets it has dimension
two. On that space all three-row determinants taken within
individual graphs, multiplied by all degree-two monomials,
span the six binary quintics. The same prime certifies these
ranks. Finally, keep the first slot and insert the constant
one by normalized cut sums in each subsequent slot using
that slot's prescribed charge. Expanding these identities
realizes every first reading by linear combinations of
integrated ordered products, with repeated labels allowed.

Reproduce from this directory with
`python3 -B arms.py | cmp - arms.json`.
