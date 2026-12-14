# Common labels for two and three independent charge directions

Use the original 16 oriented readings of the 424 nonzero R1, R2 and R3
tensors. The graph is fixed during a test. Its R level $r$ means
$r+1$ formal coefficient channels, including the bare channel.
Take $k$ linearly independent directions in the three-dimensional
space of charges at the original historical source matrix. Measure
the first readings at the same selected labels separately in all
$k$ directions. Require their union, plus the bare row when supplied,
to realize all $r+1$ coefficients on **each** graph for **every**
such choice of directions. The labels are fixed across the 424 graphs.

| $k$ | Bare supplied | Field | Least labels | Number at this size |
|---:|---|---|---:|---:|
| 3 | yes | any | 1 | 16 |
| 3 | no | any | 2 | 120 |
| 2 | yes | rational | 2 | 15 |
| 2 | yes | real or algebraically closed | 3 | 49 |
| 2 | no | rational | 3 | 430 |
| 2 | no | real or algebraically closed | 3 | 44 |

All fields have characteristic zero. The rational counts hold also
over every abelian extension of the rationals and over every number
field of degree prime to three. The [receipt](paired_directions.json)
gives the actual pair and triple lists, including 456 triples
over the rationals with bare row supplied.

## A test on the channel variables

At label $j$ let $B_j$ be the $3$ by $(r+1)$ integer matrix
formed by clearing denominators in the three responses, one per
coordinate direction. When supplying the bare row, subtract its
multiples to cancel one fixed nonzero coordinate and delete that
coordinate. Call the resulting matrix $A_j$ after clearing
denominators. Use the same multiplier on all labels of a graph.
For either choice $M_j=B_j$ or $A_j$ the criterion for two
directions is
$$
     \operatorname{rank}(M_j v : j\text{ selected})\ge2
     \qquad\text{for every nonzero channel vector }v.       \tag{1}
$$
Indeed, failure means the vectors $M_jv$ all lie on one line or
vanish. Two independent directions perpendicular to that line give
rank failure, and the same argument works backwards. Perpendicular
means annihilation under the coordinate pairing. For three independent
directions the requirement is just rank at least one.
[Exact ranks](paired_directions.py) show that each $A_j$ has full
column rank and any two different $B_j$ stacked have full column
rank. One $B_j$ fails already by dimension at R3.

For (1) take the two-row minors of the matrix of vectors as
quadratic forms in $v$. When their multiples by all monomials
of the complementary degree span every form of one checked degree,
they have no nonzero common zero even over the algebraic closure,
since all the pure powers lie in the span. The tests at degrees
two, three or four use maximal rank modulo $1000000007$,
which exhibits nonzero integer minors.

### Supplied bare row

A single label always fails (1). For two labels whose matrices are
proportional there is the same obstruction. For every independent
pair on R1 or R2, the quadratic test passes except for 11 pairs
on 289 and 11 on 305. At each exception the three binary quadratics
have a common rational root, given in the receipt. They are exactly
the independent pairs spanning the same space of matrices as labels
0 and 1. Thus a triple with no successful pair on those levels
either spans one matrix or lies in that same exceptional space.
In the latter case the common root still applies.

On R3 a pair of independent matrices gives an invertible first matrix.
The vectors $M_i v,M_j v$ can be proportional at nonzero $v$ exactly
when
$$
                       \det(M_i+tM_j)=0                      \tag{2}
$$
has a root. All these cubics are irreducible over the rationals
with nonsquare discriminant. They all have a real root.
A triple spanning two matrices has exactly the same criterion
as any basis pair. For a triple spanning three matrices the quadratic
test always passes.

### No bare row supplied

Two labels cannot suffice on R3. Take a nonzero $v$ in the kernel
of the first $3$ by $4$ matrix, leaving at most one vector in (1).
For triples first exclude rational failures of the test with bare
row supplied. A failure with that row remains a failure without it.

* On R3, if the raw matrices span only two dimensions apply the
  two-label obstruction to a basis. On R2, if they span only two,
  apply (2) to a basis. A vanishing endpoint determinant already
  gives a rational witness. The remaining rational failures have
  a rational linear factor, and the other cases have irreducible
  cubics with nonsquare discriminant.
* On R3 suppose the raw matrices are independent but the $A_j$
  span two dimensions. Take the unique relation among the $A_j$ up
  to scaling. The same combination of the $B_j$ has the form
  $wK$ with a nonzero column $w$ and the original bare row $K$.
  A witness in (1) satisfying $Kv=0$ is exactly the obstruction
  already tested with the bare row. For any remaining witness all
  the vectors $B_jv$ must lie on the line of $w$, since their
  prescribed combination is a nonzero multiple of $w$.
  It is therefore enough to stack the measurements for a rational
  basis of the plane annihilating $w$ and check column rank.
* In all other retained cases the quadratic test passes.

This exhausts all triples on each graph. Intersect their successful
lists to obtain the common labels.

## Cubic fields

Within a graph identify determinant tests on the same span of two
matrices. This is an exact reduction since changing the basis changes
the root coordinate by a rational fractional linear transformation.
For each remaining cubic the calculation tests irreducibility and
the discriminant directly. Thus the Galois group is $S_3$, and the
degree-three root field is nonnormal. It cannot lie in an abelian
extension or in a field of degree prime to three.

The 2868 cubic splitting fields have joint group
$S_3^{2868}$. For each absolute discriminant repeatedly divide
out the greatest common divisor with the product of all the others.
The remaining positive integer is nonsquare in every case.
This gives a private prime of odd valuation per discriminant, hence
independence of their square classes. Adjoin fields successively.
Any nontrivial normal intersection with a new $S_3$ field contains
its discriminant field. Every quadratic subfield of a product of
earlier $S_3$ fields comes from a product of sign characters,
contradicting independence. This proves the product assertion.

Run from this directory with

    OPENBLAS_NUM_THREADS=1 python3 -B paired_directions.py | cmp - paired_directions.json
