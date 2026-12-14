# One ordered matrix for all 533 nonzero historical kernels

The [matrix and local certificates](universal_norm.json) give eight
fixed integer linear combinations of ten original edge currents.
Their coefficients are identical for every graph, with no dependence
on the direction of the charge. Number the original edges from zero
and take columns in the order
$$
              0,1,3,4,6,7,10,12,13,15 .
$$
The hexadecimal strings in the matrix are exact nonnegative integers.
Use the first rows in the order shown. At each position the three
coordinates of the charge refer to the [historical
sources](../kernels.json) of the corresponding graph.

Let $d=0$ on SP and B, and $d=1,2,3$ on R1, R2, R3 respectively.
Use the $d+1$ formal channels beginning with 1 and continuing with
$\zeta(3),\zeta(5),\zeta(7)$ as far as applicable. The following
prefixes span every first-order channel **for every nonzero direction**
over the field specified. Each count is minimal, allowing any fixed
linear combinations of all sixteen currents.

| Level | Graphs | Rational | Rational with bare | Algebraic closure | Algebraic closure with bare |
|---|---:|---:|---:|---:|---:|
| 0 | 109 | 3 | 0 | 3 | 0 |
| 1 | 196 | 3 | 3 | 4 | 3 |
| 2 | 167 | 3 | 3 | 5 | 4 |
| 3 | 61 | 4 | 3 | 6 | 5 |

The remaining 22 [zero-density charts](../../fiveloop/source_rank/README.md)
already vanish for every finite insertion. No independence assumption
on the numerical zeta values is involved.

The eight measurements together reconstruct every original current
at every point of every nonzero chart. Thus arbitrary products in
this same fixed list, allowing repetition, span the full formal
space at every positive length with independently prescribed
nonzero directions. At rational directions the actual values span
the period space of the [transfer theorem](../transfer.md).
Eight is minimal for the pointwise recovery assertion, and ten
original labels are necessary as the support of the mixtures. This
last threshold does not assert minimality among all possible methods
for evaluating higher moments.

## The local field product

Start with a graph and a prime $p$ at which the rational data are
integral and the rational coordinate $K_0$ of the bare vector $K$
is a unit. On each first row $M$ make the invertible change
$$
 M\longmapsto (M_0,K_0M_1-K_1M_0,\ldots,K_0M_d-K_dM_0).
$$
It makes the last $d$ columns the quotient by the bare channel.
For each positive level use one prime with $k=3$. At level three
use a second one with $k=4$.

In a degree-$k$ field $L$ over $\mathbb F_p$, choose three linearly
independent elements $s_1,s_2,s_3$, and $d+1$ elements
$v_0,\ldots,v_d$. For $k>d$ the latter list is independent.
For $k=d=3$ put $v_0=0$ and require independence on the last
three elements. Solve for $k$ combinations on the ten original
labels such that, at direction $w$, column $j$ of the resulting
matrix is the coordinate vector in the power basis of
$$
                 (s_1 w_1+s_2 w_2+s_3 w_3) v_j .
$$
The replay checks the $3(d+1)$ products directly in each finite
field, as well as irreducibility of the modulus and both ranks.
A nonzero direction gives multiplication by a nonzero field element,
so these columns have full required rank. In the three-by-three or
four-by-four cases the determinant is a nonzero constant times the
field norm of the first factor. A nonzero rational direction can be
scaled to a primitive integer vector, remaining nonzero modulo the
chosen prime. The rank assertion therefore lifts to the rationals.
See the [independent operator check](../../../../notes/reviews/2026-12-13-norm.md)
for the arithmetic consequences.

### Finding the products

Work first in the quotient by the bare line. Regard its ten rows as
three-by-$d$ matrices with the charge index first. A rank-one tensor
$s v^{\mathsf T}$ belongs to their span over $L$ exactly if
$$
                s^{\mathsf T} C v=0
$$
for every matrix $C$ in the annihilator under entrywise pairing.
Here $v$ temporarily consists of the last $d$ entries only.

At level one take $s=(1,t,t^2)$ and $v=1$ with $t$ a cubic generator.
At level two with one annihilator, take the same $s$ and the rotated
pair of entries of $s^{\mathsf T}C$ for $v$. With two annihilators,
take $v=(1,t)$ and the cross product of their two vectors $Cv$ for
$s$. At level three there are four annihilators. Stack their rows
$s^{\mathsf T}C$ to form a four-by-three linear pencil. The four
maximal minors are ternary cubics. In the chart $s=(1,t,u)$ solve
the leading degree-three block for the four degree-three monomials,
leaving $1,t,u,t^2,tu,u^2$. Compute multiplication by $t$ on this
list. If its powers acting on one are a basis, express $u$ in these
powers and try an irreducible factor of degree $k$ of the characteristic
polynomial. Two independent rows of the pencil give a candidate
null vector by cross product. The final products are checked directly,
so an unsuccessful choice of chart or prime can be skipped.

When needed, adjoin $v_0$ from the power basis to extend the independent
list. The product columns determine target rows on the original
channel matrix. Ordinary row reduction over the prime field now
gives the local mixtures. Only the existence of such rows at the
recorded primes enters the rank proof.

## Simultaneous congruences and the algebraic test

Use distinct primes across all local tests. Independently fix the
residues of the eight rows modulo 2147483647 by the deterministic
array in [the replay](universal_norm.py). At this prime take $m=d+1$
columns, and also $m=d$ quotient columns when $d>0$. On the first
$m+2$ mixtures the $\binom{m+2}2$ maximal minors are homogeneous
ternary forms of degree $m$. Their evaluation determinant on the
points $(1,a,b)$ with $a,b\ge0$ and $a+b\le m$ is nonzero. Thus
these minors span every form of that degree over the rationals,
so they cannot vanish simultaneously at a nonzero point over any
characteristic-zero field.

To verify pointwise recovery, let $D$ be the grounded incidence
matrix with eleven rows, $S$ the corresponding source matrix,
and $T$ the eight rows extended by zero outside the ten labels.
The same prime gives a nonzero determinant of the nineteen by
nineteen matrix
$$
             \begin{pmatrix}D&-S\\T&0\end{pmatrix}.
$$
The original currents $y$ and the direction $w$ solve
$Dy=Sw$. Hence the eight readings $Ty$ determine both, by a
constant linear inverse. In any subsequent slot choose a linear
functional on the recovered $w$ giving one there. Expansion by
multilinearity gives the all-length consequence.

The Chinese remainder theorem imposes these conditions simultaneously
on the integer matrix. The replay checks every final residue entrywise.
In particular no change of measurement between the two tests on a
level-three graph is made.

## Minimality and replay

With $m>0$ required channels, fewer than $m$ readings fail by dimension,
and fewer than three fail by the rational kernel of any fixed nonzero
channel functional on the three directions. Over the algebraic closure,
uniform rank means that the bilinear forms from the readings have no
common point on $\mathbb P^2\times\mathbb P^{m-1}$. This variety has
dimension $m+1$, so at least $m+2$ hyperplane sections in its Segre
embedding are necessary. The same arguments apply to the quotient
when the bare vector is supplied.

For pointwise recovery allowing the direction to vary, the three
directions and five chord currents fill an open set by the
[Jacobian argument](recovery.md#necessity). A linear map with fewer
than eight outputs cannot separate such a set. Since the original
labels behind any mixtures already contain all the information
in those mixtures, the [support enumeration](recovery.md#exact-enumeration)
also gives the lower bound ten.

Use the [series-parallel](../../five-loop-twistor-sp/kernels.json),
[polynomial](../../five-loop-twistor-polynomial/README.md),
[tetrahedral](first.json) and [wheel](wheels.md) tensors. From
this directory run

~~~sh
python3 -B universal_norm.py | cmp - universal_norm.json
~~~
