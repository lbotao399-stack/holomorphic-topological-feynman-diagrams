# Five fixed current readings generate all share polynomials

[Exact determinants and exclusions](slots.json) · [Replay](slots.py) ·
[Current convention](../README.md#current-and-orientation-conventions) ·
[Share dimensions](../share-hilbert/README.md)

## The same five on all 410 graphs

Use the original zero-based edge order and direction indices $0,1,2$.
An ordered pair below denotes one component of one original current,
with the sign from its original edge orientation. Use the supported
unit source frame. For every graph and generic positive total
resistances $R_e$, the following five readings form a basis of
the affine polynomials in the four [shares](../share_space.md).
$$
 (0,0),\quad (0,1),\quad (0,2),\quad (1,1),\quad (15,0).
$$
Thus exactly $r$ factors chosen from this list with repetitions span
all share polynomials of degree at most $r$ at those fixed resistances.
In fact the $\binom{r+4}{4}$ unordered words form a basis. Homogenizing
with the fifth variable $w$ takes the five readings to a basis of
linear forms, whose degree-$r$ monomials give the result. This includes
the constant polynomial for every $r$.

Five readings are minimal since the affine space has dimension five.
Three edges are minimal among choices of five literal unit-frame
components fixed for all graphs. The exclusion proof below treats
every choice on two edges. If one changes directions by a single
rotation, two edges suffice for all 410 graphs. With
$$
 \frac13\begin{pmatrix}
 2&2&1\\
 -1&2&-2\\
 -2&1&2
 \end{pmatrix}
$$
acting on the three current coordinates, use all three coordinates
on edge 0 and the first two on edge 15. The matrix is rational
orthogonal of determinant one.

In particular the six original components on edges 0 and 15 span the
affine space at generic fixed lengths in **every nonsingular rational
source frame**. Indeed the six components on the two edges transform
by two copies of an invertible matrix. One edge alone supplies at
most three independent readings. Also no five fixed scalar readings
on two edges work uniformly over all nonsingular frames, even allowing
arbitrary fixed directions. For rank five the readings must split
three and two, with the three directions independent and the pair
independent. An invertible source change sends the two directions to
coordinate directions. The other three can be replaced by all three
coordinates on their edge without changing the span. The unit-frame
exclusion then applies.

### Exact positive test

For each graph give original edge $e$ resistance $t_e=e+1$. Keep
the twelve chain totals at the resulting values. Alongside this base
point take four evaluations. For each mark separately transfer half
the resistance of the following segment to the preceding one, in the
chain orientation from the smaller core endpoint to the larger.
This preserves all totals and varies just one cumulative share
by a strictly positive amount, even on a chain with two marks.

The [replay](slots.py) solves the [original current equations](../../../../notes/reviews/verify_20261213_bulk3_angular.py)
over the rationals at these five points. Each of the two five-column
evaluation matrices has nonzero determinant on all 410 graphs. The
[table](slots.json) gives both signed determinants in graph order.
The currents depend rationally on lengths and affinely on shares.
It follows that the two tests work on a dense open set of total
resistances for each graph.

Multiplying by the signed bare density and varying the positive
rational lengths therefore gives exactly the
[spaces for unrestricted words](../share-hilbert/README.md#the-count)
at every order. Restricting the lengths to this open set preserves
the span, since any rational linear functional vanishing there gives
a rational identity. The minimality statements here concern affine
reconstruction at a fixed generic shape. Inverses from these tests
can have poles at exceptional shapes. For a test working at **all**
positive lengths use the [four-row inverses](../share_space.md#optimal-integration-over-the-four-shares).
These statements leave integration in the lengths separate.

## Excluding five unit-frame components on two edges

For a fixed pair of edges take the two readings of direction $i$
as a column of height two. Orient both segments in chain direction,
as reversing either sign has no effect on the test. In the unit
frame these readings have the form
$$
 A_i + B_i s_i + T s_3,\qquad i=0,1,2 .
$$
Here $A_i$ is the constant term, $B_i$ the response to moving source
$i$ and $T$ the response to the common sink. Any five components use
both edges in two directions $i,j$ and only one edge in the remaining
direction. Write $[u,v]$ for the determinant of the two columns.
Expanding the five-by-five coefficient determinant first on the
remaining direction's share and then on the columns for $s_i,s_j$
leaves, up to a sign and that one derivative, the factor
$$
 [B_i,A_i][B_j,T]-[B_i,T][B_j,A_j].                    \tag{1}
$$
There are $\binom{16}{2}\binom{3}{2}=360$ choices. The same
vanishing test covers either position of the single reading.

### Tree coefficients for each bracket

For clarity the brackets in (1) are **minors of the current response
itself**. Multiplying separate sums of tree means would introduce
extra powers of the common denominator. Instead use the seven
independent divergence equations together with the five loop
equations for the last-segment currents $L$. The lower block of this
twelve-by-twelve system is $C\operatorname{diag}(R)$ and its determinant
together with the divergence block is $\pm U$, where
$U=\det(C\operatorname{diag}(R) C^{\mathsf T})$.
Indeed one may first solve the divergence block on a reference tree
of incidence determinant $\pm1$. The remaining free variables are
chord currents, and their cycle equations have matrix
$C\operatorname{diag}(R)C^{\mathsf T}$ in that basis.

The right side for a constant coefficient gives unit flow from the
initial endpoint of mark $i$'s chain to that of mark 3, with zero
lower right side. For the $s_i$ derivative it is zero above and
$R_{e_i}C_{e_i}$ below. For the sink derivative it is zero above
and $-R_{e_3}C_{e_3}$ below. To observe an earlier segment rather
than the last one, subtract one from the constant response before
mark $i$ on its chain and add one before mark 3 on its chain.

Write $M$ for the twelve equations, $H$ for the two right-hand
sides of a bracket, $P$ for the two rows selecting observed chains
and $E$ for the constant offset matrix just described. The determinant
$$
 \det\begin{pmatrix} M&H\\-P&E\end{pmatrix}
 = \det M\,\det(E+PM^{-1}H)
$$
is homogeneous of degree five in the resistances. Each resistance
enters via one rank-one matrix supported on the five cycle rows,
so the polynomial is multiaffine. Its coefficient for a five-edge
set $B$ is computed by keeping only those five resistances and
setting them all to one. A dependent set of columns $C_e$ for
$e\in B$ gives zero. Independent sets are the complements of trees,
since the columns are dependent exactly when some nonzero cycle
is supported outside $B$. For each independent set the same
specialization gives $U=1$ by unimodularity.

On this specialization the constant response is the unique flow
on the complementary tree followed by the stated offsets. A
share response is zero if the marked chain is in the tree. Otherwise
it is the corresponding fundamental cycle with the appropriate
source or sink sign. These rules follow by solving the five voltage
rows first for the five chord currents. Thus $U$ times each bracket
has as coefficients the individual **tree brackets**.

For each of graphs 0, 1 and 2 the replay computes all 168
complementary sets. It also checks the tree means against every
original current component at the five positive tests above.
To evaluate the coefficient identity $U^2$ times (1), encode
a five-edge set as $\sum_{e\in B}3^e$. Adding two encodings retains
the full multiplicity vector because each entry is at most two.
The two signed products are accumulated in integers at each encoding.
Graph 0 annihilates 321 choices identically. Graph 1 eliminates
34 of the others and graph 2 eliminates the last five. The table's
witness list follows lexicographic order of the edge pair and then
of the doubled directions.

## Independent electrical proof

The [grounded elimination](../../../../notes/reviews/2026-12-13-share-slots.md)
checks all 820 determinants. It also excludes every two-edge choice
in the unit frame by current conservation and parallel division alone.

## Replay

Use Python with python-flint and NetworkX in this directory.

~~~sh
python3 -B slots.py | cmp - slots.json
~~~
