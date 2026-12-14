# Four-share bounds from harmonic potentials on connected subgraphs

[Replay](2026-12-13-share-faces.py) · [410 bounds](2026-12-13-share-faces.json) ·
[Independent lower ranks](2026-12-13-share-ranks.md)

Among the [410 bulk3 graphs](../../explore/circuit-general/fiveloop/enum_d3.json),
233 have two marks on the same chain or on parallel chains. Their
four-share dimensions are all determined by the bounds below together
with the [exact cut calculation](2026-12-13-current-cuts.md).
Across the whole list this argument, the cut calculation and the
[two square identities](2026-12-13-current-squares.md) give **299 exact
dimensions**, with sums of lower and upper bounds 48,752 and 49,649.
These are ranks at the level of the current density before integration.

## Columns and repeated endpoints

Suppress the marks, preserving twelve labelled chains with lengths
equal to the sums of segment lengths. Use cumulative shares along
each chain. The [compressed determinant](2026-12-13-share-ranks.md)
has columns, up to nonzero factors independent of all four shares,
$$
 c_e\otimes Y_e \quad\text{for eleven chain lengths}, \qquad
 c_{e_j}\otimes\lambda_j \quad\text{for four marks }j.
$$
Here $c_e$ is the five-entry cycle column, $e_j$ the chain of mark
$j$, $\lambda_j$ its three-entry source vector and $Y_e$ the
three-direction mean current. Each source on $u\to v$ at share $s$
contributes $(1-s)\lambda_j$ at $u$ and $s\lambda_j$ at $v$.
The total degree is at most eleven and each share has degree at
most four.

Suppose chains $e,f$ are parallel between the same two vertices,
each with one mark. Orient them alike and keep a different length
fixed. One cycle traverses these chains in opposite directions
with no other edges. Choose the remaining cycles to avoid $f$.
The two length columns have proportional current factors, being
voltage drops across the same endpoints divided by lengths.
In the three rows of the parallel cycle only these length columns
and the two mark columns occur. Both marks must use those rows
in every nonzero Laplace term because the two length restrictions
have rank at most one. Moving the mark of $f$ to chain $e$ at
unchanged share leaves all mean currents unchanged and flips its
restriction in these three rows. Thus the determinants differ
only by a sign. The census contains 30 graphs with such a pair.

For two marks on the same chain at shares $s,t$, choose a test
direction evaluating the two source vectors at $1,-1$ and the
others at zero. At $s=t$ its effective injections are zero, so
five cycle rows have zero length entries and the two share
columns there are opposite. At least four powers of $s-t$ divide
the determinant. The individual degree bounds show that the
remaining polynomial is independent of both shares. We can
therefore set $s=0,t=1$ after extracting this factor, with no
loss of rank. This also applies when the pair arose by the
parallel transfer. Share ordering imposes an open set, so
polynomial identities extend to the full coordinate space.

## Orders at ordinary faces

Fix some remaining shares at endpoints. For a connected induced
subgraph on vertices $S$ write $h$ for its number of independent
cycles, with parallel edges counted. Write $B$ for the vertices
in $S$ adjacent to a vertex outside $S$. Choose a subset $J$ of
the four marks including any of the endpoint marks obtained above.
For a mark at an endpoint take just that vertex as its support.
For a free share take both endpoints. Let $I$ be the union of
these supports inside $S$ for marks in $J$.

Test directions on the source vectors can be specified by their
four evaluations summing to zero. The space supported on $J$ has
dimension $|J|-1$. In those directions the potential on $S$ is
harmonic away from $B\cup I$. The potentials on $B\cup I$
determine all internal drops, and a common constant drops out.
This follows by uniqueness of the Dirichlet problem for the positive
lengths, also when $B$ is empty and $I$ provides the prescribed
values. Thus at least
$$
 d=|J|-|B\cup I|
$$
independent directions give zero internal currents whenever $d>0$.
Choose these directions and extend $h$ internal cycles to a basis
of the whole cycle space. In their $hd$ rows the length columns
vanish on the face. Only marks of $J$ on internal edges can use
these rows. If $m_e$ chosen marks lie on the same internal edge,
their restrictions there span at most $\min(d,m_e)$ dimensions
because the cycle column is common. Hence the polynomial vanishes
on the face to order at least
$$
 hd-\sum_{e\text{ internal to }S}\min(d,m_e).                          \tag{1}
$$
Indeed after elementary operations on the determinant at the face,
a rank deficit of $k$ requires at least $k$ factors from entries
vanishing there. The bound holds pointwise for every value of the
free shares, hence on the whole face by polynomial identity.
We take the maximum over choices of $S,J$. For $S$ the full graph
this recovers the ordinary collision bound and improves it when
marks share a cycle column.

For example graph 69 has a mark on $1\!-\!2$, one on $5\!-\!7$
and two on $6\!-\!7$. Put the last two at the endpoints, and
the first at 2. Take $S$ to omit only vertex 5 and take all four
marks. Then $B=\{2,6,7\}$ contains $I$, $h=3$, $d=1$, and
only two internal chains contribute share directions. This gives
one power of the distance to the first face. For 73 the single
mark on $5\!-\!6$ and double on $5\!-\!7$ instead leave only one
internal mark direction, giving two powers. In both graphs the
other free mark meeting the double endpoint gives a third power
by (1) on the full graph. With total degree at most seven after
removing the repeated pair, these orders give dimensions at most
seven and five respectively. Both are attained.

## Faces at infinity

Let up to three free shares tend to infinity and replace each by
$1/w_j$. The polynomial of interest there is the determinant
multiplied by $\prod_j w_j^4$. For a regular matrix realizing this
polynomial, choose a source basis containing the selected vectors
and omit one of the finite marks. Multiply the five rows for each
selected source axis by $w_j$ and divide its own share column by
$w_j$. The resulting matrix has polynomial entries. At $w_j=0$
the current in that direction comes from the endpoint dipole
$(-1,1)$ along its chain. Its own share column remains unchanged.
All finite share columns have zero components on these axes at the
face. In the other directions only finite marks contribute and their
test coefficients sum to zero.

Use (1) on this matrix. Infinite marks always have support at
both endpoints. For a chosen set $J$ containing finite marks the test
dimension is again $|J|-1$. If all chosen marks are infinite it
is $|J|$, and one must use
$$
 d=|J|+1-|B\cup I|.
$$
A single selected finite mark has zero test coefficient, so it
can be omitted. When all four shares are taken to infinity the
replay uses only the separate total degree bound.

## Loaded cycles and exact row ranks

The only cycles of singly marked chains are three triangles
on graphs 72, 181 and 278, and two squares on graphs 289 and 334.
Orient a cycle of length $l$ consistently and write $s_i$ for
its shares with these orientations. The assignment of injection
weights to its vertices has determinant
$$
 H=\prod_i(1-s_i)+(-1)^{l-1}\prod_i s_i .
$$
On $H=0$ a nonzero linear relation among the $l$ assignments
automatically has coefficients summing to zero. It is a test
direction supported on the cycle marks. It kills the five length
rows in that direction, and at most $l$ share columns contribute.
This gives a factor $H^{5-l}$. To justify multiplicity algebraically,
$H$ is linear in the final variable with coprime coefficients,
hence irreducible. Over the fraction field of the other variables
the rank deficit at its root gives the stated multiplicity by
ordinary one-variable expansion. Coprimality removes all denominators.

The individual degrees decrease by $5-l$ on the cycle, the total
degree by $(l-1)(5-l)$ since the top terms cancel. At a mixed
face count the cycle shares set to zero and to one after orienting.
The order of $H$ is the smaller count, except that it is one
if all cycle shares are at infinity. Indeed after homogenizing
the two products have leading monomials on disjoint endpoint sets.
When neither endpoint occurs, a free variable prevents cancellation,
and at all infinity the constant cancels with a nonzero linear part
remaining. Deduct the extracted order before imposing (1) on the
quotient.

For each remaining variable of degree bound $a$ use the basis
$s^b(1-s)^{a-b}$. Its orders at 0 and 1 are $b$ and $a-b$.
On an ordinary face, the basis elements with total transverse
order below the required bound must have zero coefficients,
by triangularity at the fixed endpoints. For a mixed face group
the remaining coefficients by all finite basis indices. For
each such group deduct its finite endpoint orders. On each
infinite axis the coefficient of $w^m$ after multiplying by
$w^a$ is
$$
 (-1)^{a-b+m}\binom{a-b}{m}.
$$
The tensor products of these rows of total degree below the
remaining required order must vanish. This test is exact by
the same triangularity on the finite axes. For total cap $c$
take all axes infinite and require order $\sum a-c$.
The program subtracts the rational row rank from the number of
surviving coefficients.

| Constraints | Total upper bound | Matches to modular lower bound |
|---|---:|---:|
| Ordinary faces, divisors and total cap | 50,339 | 243 |
| Also mixed faces at infinity | 50,066 | 243 |
| Also exact cuts and square identities | 49,649 | 299 |

The mixed tests improve 33 upper bounds. The receipt stores each
upper bound after those tests and before the separate cut and
square arguments. The bounds on the three triangles in index order
are 57, 75 and 57. The remaining gap to the lower sum is 897 after
combining all three lines of the table. These estimates do not
assume the upper bounds are sharp. Run from this directory.

~~~sh
python3 -B 2026-12-13-share-faces.py | cmp - 2026-12-13-share-faces.json
~~~
