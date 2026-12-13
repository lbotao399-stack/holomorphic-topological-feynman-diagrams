# Original-label review of the 22 bulk3 first-current tensors

The [checker](verify_20261213_bulk3_currents.py) compares the [star-route
archives](../../explore/circuit-general/bulk3-star/README.md) with the
[original census](../../explore/circuit-general/fiveloop/enum_d3.json).
The [receipt](2026-12-13-bulk3-currents.jsonl) contains one row per graph.
Every graph passed the full tensor checks and a separate direct integral
of one reconstructed entry.

| Quantity | Result |
|---|---:|
| Original grounded density checks | 44 |
| Vertex and symmetry equations, distinct within each graph | 1,243 |
| Independent current coordinates after fixing the bare integral | 253 |
| Entries fixed by those coordinates and the equations | 1,056 |
| Positive, negative, zero entries | 487, 543, 26 |
| Positive, negative, zero bare coefficients | 9, 10, 3 |
| Reconstructed entries integrated directly | 22 |

The direct controls reuse the bare minor routine and scalar periods.
They test the current insertion, chain integration, star transformations,
terminal edge maps and agreement with reconstruction. The remaining entries
are checked by exact equations, rank and signs. The review does not
independently recompute the 253 input integrals or the period tables.

## Orientation and reconstruction

Take the original incidence matrix $B$ with a row per edge, positive at
the tail, negative at the head, omitting the column for vertex 11. For a
cycle matrix $C$, use the nullspace of $B^t$ with free edges in reverse
order and choose the last row sign so that $\det[B^t\,;\,C]>0$,
where the blocks are stacked vertically. The diagonal matrix $D$ holds
the resistances $t_e$. The three columns of $\Lambda$ are unit sources
at vertices $8,9,10$ with sink 11. At each archived rational point
the checker evaluates

$$
U=\det(CDC^t),\qquad
Y=D^{-1}B(B^tD^{-1}B)^{-1}\Lambda,\qquad
\Psi_{(a,r),e}=C_{re}Y_{ea}.
$$

With source index $a$ first and cycle row $r$ second, the signed bare
numerator agrees with

$$
\frac{U^5}{\sum_e t_e}
\det\begin{pmatrix}1&\cdots&1\\ &\Psi&\end{pmatrix}.
$$

For each graph automorphism the checker builds the signed edge map $T$
and solves $CT=AC$ on the five cycle rows. An edge reversal acts twice
in a density column. The resulting sign is the unsigned edge permutation
sign times $\det(A)^3$. A change of the three balanced source vectors
contributes the fifth power of its determinant. For each inserted current
there is one further edge direction sign and one linear source change.
This gives symmetry equations directly in the census order.

For every vertex and source, the sum of outgoing currents minus incoming
currents equals the prescribed injection times the bare integral.
The checker tests these and the symmetry equations in every rational
channel. Each system has 49 columns, with the bare integral last.
Appending the bare value and each archived integral as coordinate rows
gives rank 49. Each current coordinate adds one pivot, proving uniqueness
for the stated input values. A slot is three times the zero-based edge
index plus the zero-based source position.

## Direct current controls

For each selected edge, enumerate all spanning trees containing it by
choosing five omitted edges. In a tree, current from vertex $8+a$ to
vertex 11 is the signed indicator of the oriented path between them.
The resistance form of the spanning-tree current formula gives
$U Y_{ea}$ by summing this indicator times the product of omitted
resistances. Thus multiplying the bare numerator by this sum raises the
denominator power from 8 to 9.

A tree omits at most one edge per bivalent chain. Write each resistance
as its chain total times its fraction and replace the first fraction by
one minus the others. The checker verifies that all products of two or
more fractions cancel in the collected tree expression. For a bare
monomial with exponents $p_j$ on chain $c$, let
$\alpha_c=\sum_{j\in c}(p_j+1)$. Its simplex factor and the additional
factor for a fraction at $j$ are respectively

$$
\frac{\prod_{j\in c}p_j!}{(\alpha_c-1)!},
\qquad \frac{p_j+1}{\alpha_c}.
$$

Each omitted chain also adds one to its total resistance power.
The controls reverse the star order, placing each triangle side in the
position of the opposite arm. For three arm powers summing to $n$, an
arm of power $a$ gives the opposite side power $n-a$. The whole
homogeneous group with fixed exterior powers receives the perimeter
factor $(x+y+z)^{9-n}$. Every required polynomial division has zero
remainder. Parallel edges are integrated together by the Dirichlet
integral with parameters $9-a_j$. Each terminal monomial has the
required projective degree, powers strictly between 0 and 9, and sum
of powers strictly greater than nine times the cycle rank on every
proper connected induced subgraph with cycles. Omitting an edge
decreases that sum by less than nine when it removes one cycle.
Disconnected subsets follow by separating components.

| Terminal used for the controls | Graphs | Direct slots in the same order |
|---|---|---|
| Five-spoke wheel | 78, 83, 99, 104, 110, 119, 125, 132, 137 | 2, 14, 2, 14, 13, 14, 25, 2, 11 |
| Five-spoke wheel in place of four spokes | 114, 128, 147 | 2, 2, 14 |
| Dual prism | 85, 94, 145, 153 | 14, 2, 14, 14 |
| Complete graph on five vertices | 218, 242, 243, 317, 318, 319 | 2, 14, 14, 11, 2, 29 |

Wheel contractions use the [second residue implementation](../../explore/circuit-general/cores/wheel.py).
On 114, 128 and 147 the calculation stops after centers 6 and 0, and
the weight-seven coefficient cancels exactly. The prism calculation
constructs dual edges from a planar embedding, complements each power
to $9-a$ and uses all 12 isomorphisms into the table graph. For the
complete graph it uses all 120 vertex maps.

In the receipt, `trees` counts nonzero signed path contributions,
`terms` starts after chain integration and continues after each star
and its parallel merges, and `groups` counts terminal residue or orbit
keys before dropping zero totals. Across all 22 samples there are
1,479 nonzero path contributions, 8,045,662 terms after chain integration
and 1,607,643 terminal terms. The 104 control has successive term counts
2,076,090, 654,994 and 200,230.

The controls on all three bare zeros, 125, 242 and 243, are nonzero.
For instance on graph 243, slot 14 is the current on $1\to8$ for
injection at 10 and sink at 11. The 52 signed tree terms give exactly

$$
\frac{245283866497}{677898392371200000}
+\frac{36226079}{36212520960000}\zeta(3)
-\frac{37577}{24908083200}\zeta(5).
$$

## Exact sign test

For $s=3,5,7$ integrate on $0<x<1$ against
$(-\log x)^{s-1}dx/(s-1)!$. The moment of $x^j$ is $(j+1)^{-s}$
and the integral of $1/(1+x)$ is $(1-2^{1-s})\zeta(s)$. The identity

$$
\frac1{1+x}
=\frac23\sum_{m=0}^{71}\left(\frac{1-2x}{3}\right)^m
+\frac1{1+x}\left(\frac{1-2x}{3}\right)^{72}
$$

bounds the integrated remainder strictly between 0 and $3^{-72}$.
Rational interval addition with each coefficient's sign separates
every nonzero entry from zero. The other 26 current entries vanish
coefficient by coefficient. This test assumes no arithmetic independence
of the zeta values.

## Reproduction

From the repository root install the [pinned dependencies](../../explore/circuit-general/bulk3-star/requirements.txt).
The fast check compares counts, ranks, signs, slots and saved channels.
Only the full replay regenerates the direct integrals and term counts.

```sh
python -B notes/reviews/verify_20261213_bulk3_currents.py --check-receipt

for i in 78 83 85 94 99 104 110 114 119 125 128 132 137 145 147 153 218 242 243 317 318 319
do
    python -B notes/reviews/verify_20261213_bulk3_currents.py "$i" --sample || exit 1
done | diff -u notes/reviews/2026-12-13-bulk3-currents.jsonl -
```
