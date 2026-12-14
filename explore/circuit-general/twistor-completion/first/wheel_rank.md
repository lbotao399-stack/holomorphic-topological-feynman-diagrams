# Uniform directional rank of original wheel currents

Use the [ordered first tensors](wheels.json) and
[exact witnesses](wheel_rank.json), together with the
[three additional level-three tensors](prior.json) and their
[witnesses](wheel_rank_prior.json). The statement is about the
coefficients in the channel order $1,\zeta(3),\zeta(5),\zeta(7)$,
truncated to the first $r+1$ terms for a graph with classification
R$r$ in the [transfer theorem](../transfer.md). All higher channel
entries in these first tensors vanish. The conclusions require no
independence conjecture about the real zeta values.

The table uses zero-based original edge indices. At first order
the second column suffices in **every nonzero rational direction**.
Adjoin the next edge for the same statement over the algebraic
closure. With the final column included, every positive length and
every sequence of nonzero directions span the full coefficient
space by using words in this fixed set of edges. Repetitions are
allowed. Directions in successive slots may differ.

| Graph | Rational first set | Add for algebraic directions | Add for all lengths |
|---:|---|---:|---|
| 244 | 0,1,3,4 | 7 | 9,13 |
| 250 | 0,1,4 | 7 | 12,13 |
| 259 | 0,1,6 | 10 | 11,13 |
| 263 | 0,1,4 | 7 | 12,13 |
| 435 | 0,1,3,4,7 | 10 | 6,9 |
| 442 | 0,1,3,4,6 | 9 | 7,10 |
| 454 | 0,1,3,4,6 | 9 | 7,12 |
| 484 | 0,1,3,4,6 | 8 | 10,12 |
| 536 | 0,1,3 | 9 | 11,15 |
| 547 | 0,3,6 | 9 | 11,12 |
| 551 | 0,3,6 | 10 | 11,12 |

There is also a different test, allowing the direction to vary
while keeping the edge fixed. On all 176 individual edges the
three component rows have rank $\min(3,r+1)$. Thus **any** edge
suffices at levels one and two. At level three **any two distinct
edges** suffice. The [calculation](wheel_rank.py) checks all 120
pairs per graph and lists any rank deficiencies.

## Rank test and sharpness

For a fixed direction $w$ in three scalar coordinates, let $M(w)$
have one row per original edge with its $r+1$ channel coefficients.
These are linear forms in $w$. Denominators are cleared by one
common positive integer. For $m$ columns and $m+2$ selected rows
there are $\binom{m+2}2$ maximal minors of degree $m$. Form the
square matrix evaluating these minors on
$$
        (1,a,b), \qquad a,b\ge0\text{ integral},\qquad a+b\le m.
$$
A nonzero determinant modulo one prime certifies linear independence
over the rationals, hence over any field extension of characteristic
zero. Indeed a rational relation of the polynomials would give a
rational row relation on their evaluations. The independent minors
therefore span all degree-$m$ forms. They cannot vanish simultaneously
away from zero. The receipt's first determinant uses $m=r+1$.

For the smaller rational set, first recover each minor as a primitive
integer form by inverting the evaluation matrix of monomials, clearing
denominators and cancelling content. Invertibility follows also by
using the bivariate falling factorials at the displayed triangular
grid. The indicated second prime excludes common zeros on the full
projective plane over its prime field. A rational defect would have
a primitive integer representative and hence give just such a
nonzero solution. The same exclusion works over any number field
admitting a place over that prime with residue degree one, by local
scaling of the three coordinates.

For the lower bound over an algebraically closed field, a failure
of column rank amounts to the vanishing of the selected bilinear
forms in $w$ and a nonzero channel functional. The rank-one
products of these vectors form the Segre variety of dimension
$2+(m-1)=m+1$ in projective space. Any $m+1$ hyperplanes or fewer
meet it by the projective dimension theorem. Thus $r+3$ is minimal
for first-order uniformity over the algebraic closure. No minimality
over the rationals at levels two and three is required.

## Constant padding

On the set of $r+5$ edges take the rows of the transposed cycle
matrix $C^{\mathsf T}$ and append the three columns of the original
tree routing. Their ranks before and after appending are $r+2$
and $r+5$. Thus three independent combinations of these edges
annihilate the loop correction and give a basis of constant current
vectors. At least one such combination pairs nontrivially with any
prescribed nonzero direction. Expand the product of these constant
combinations in all slots after the first, as in the
[tetrahedral proof](README.md#why-three-four-and-six-edges-suffice).
The first set is contained in the padding set, which proves the
claim at all lengths. Over rational directions the same argument
also gives the full span of the evaluated real periods over the
rationals by the all-word upper bound.

The $r+5$ bound is optimal over the algebraic closure for the
combination of uniform first-order rank and pointwise constant
padding in arbitrary directions. Indeed let $b$ be the nonzero bare
row and choose any $j$ with $b_j\ne0$. Form the $r$ columns
$$
                b_j M_k(w)-b_k M_j(w),\qquad k\ne j .
$$
They must have rank $r$ at every nonzero direction. They factor
through the restricted cycle columns since the fixed-routing
contribution is a multiple of $b$. The dimension bound with
$m=r$ now forces cycle rank at least $r+2$. The receipt checks
the rank directly on $r+2$ independent cycle columns by the same
minor determinant test. There must be at least three further
rows for constant padding. A pointwise constant combination
must annihilate the cycle variation, because the chord-current
Jacobian has a nonempty nonsingular chart when the bare density
is nonzero. This concerns the stated padding method. It gives no
lower bound for longer words using other identities.

~~~sh
python3 -B wheel_rank.py wheels.json | cmp - wheel_rank.json
python3 -B wheel_rank.py prior.json | cmp - wheel_rank_prior.json
~~~
