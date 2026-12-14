# Two symmetric five-loop graphs with two unsourced stars

The original [bulk3 census](../fiveloop/enum_d3.json) has two
members at **129** and **150** with edge reversal symmetry on the
source sites and a common zigzag terminal. The
[first](current_129.json) and [second](current_150.json)
records contain the bare coefficient and **all 48 first currents**
in each case, in the [original signs and frame](README.md#current-and-orientation-conventions).
No coefficient in these two tensors uses $\zeta(3)^2$. Use the four
ordered coefficient channels
$$
               1,\qquad \zeta(3),\qquad\zeta(5),\qquad\zeta(7).
$$
Ranks below are exact ranks of coefficient arrays and need no
independence of period values.

The [reflection on graph 111](z5_111.md) also yields a simultaneous
rank test on 111, 129 and 150. The [direct square on 112](z5_112.md)
supplies further channels beyond the first readings.

## Computation from original edges

The [calculation](z5_first.py) starts from the original incidence
matrices with the spanning trees in the [bare table](path_bare.json).
The linear minors have respectively 343 and 1,669 terms. Each inserted
current at a specified edge and component is obtained by the
[cycle adjugate and full series transfer](../five-loop-completion/chain_currents.py).
In particular internal source injections are kept when computing a
current on a subdivided edge. One can solve for the currents on a tree
first, subtracting the cycle response from the inverse of the resistance
form on cycles. Its determinant is the tree-complement polynomial.
Thus one insertion increases the denominator power from eight to nine.
At fixed chain totals integrate every resistance share in this numerator
by the simplex monomial rule.

On the remaining vertices take the stars centered at $0$ and $4$.
Each star contributes the [perimeter power](README.md#the-smaller-level-and-exact-perimeter-division)
$9-a-b-c$ for its three exponents $a,b,c$. All negative powers
are divided out exactly at each fixed exterior monomial before the
parallel integrations. The same calculation without insertion at
power eight checks the archived bare scalar hash. The common terminal
in the original vertex labels has edges
$$
        12,\ 13,\ 17,\ 23,\ 25,\ 36,\ 37,\ 56,\ 57,\ 67.
$$
Use the [zigzag angular integral](../zigzag-angular/README.md),
testing all strict cuts and retaining every simple pole and boundary.
All fourteen diagonal remainders vanish. The plane rows below count
terms after collecting the angular product but before integrating it.

| Graph | Original slots in order | Scalar terms in that order | Plane rows in that order |
|---:|---|---|---|
| 129 | 39,40,41,42,43,44,46 | 5887,5198,5199,8968,8110,8110,9877 | 9277,9277,9275,9301,9317,9317,9297 |
| 150 | 31,32,36,37,38,45,46 | 17598,10461,18384,18442,11334,26731,26733 | 9441,9381,10021,10021,9909,9914,9914 |

Write $F_j$ for the first current in original zero-based edge-major
slot $j$, and $K$ for the respective bare integral. On both graphs
the nontrivial automorphism sends $v$ to $7-v$ for $v<8$ and
$19-v$ otherwise. It preserves the bare sign. Together with vertex
conservation the distinct equations at fixed $K$ number 77 and 78,
respectively, both of rank 40. One final equation is supplied by
the [dipole law](../six-loop-source-polynomials/dipole.md#rescaling-a-single-conductance)
on edge 15, oriented $9\to10$ at 129 and $10\to11$ at 150.
It gives $F_{46}-F_{47}=3K/8$ at 129 and $F_{47}=3K/8$ at 150.
The script solves and tests every original equation. At the unit
frame [Euler bounds](direct_307.md#exact-signs) give 25 positive
and 23 negative entries at 129, 29 positive and 19 negative at 150.

## Exactly four exceptional directions over the algebraic closure

Write the balanced charges on $8,9,10,11$ uniquely as
$$
       s(1,-1,-1,1)+(x,y,-y,-x).
$$
For each graph take all original edge responses in this direction.
Their span includes $K$ by incidence at any nonzero source.
For nonzero directions their rank is four except at the following
projective points, where it is three.

* The symmetric line $[s:x:y]=[1:0:0]$.
* On the antisymmetric plane $s=0$, the three roots of the
  graph's binary cubic below, with coefficients ordered
  $x^3,x^2y,xy^2,y^3$.

| Graph | Primitive coefficients |
|---:|---|
| 129 | 5987131574969524, −15905083532683915, 11519331690678375, 0 |
| 150 | 114616327250639281032, −543319156755182160224, 1371306698693202259031, −453343826373524077338 |

At 129 only $x=0$ is real among the three roots by the negative
quadratic discriminant. At 150 exactly one root is real and none
rational. The cubic discriminant is negative and reduction modulo
19 has no projective root.

Here is an exact proof and a way to select edge sets uniformly.
Work modulo $K$ by sending a row $v$ to the three coordinates
$K_0v_j-K_jv_0$ for $1\le j\le3$. The rational component $K_0$
is nonzero. Write each projected response as a row of nine
coefficients in order $s,x,y$, divided by a common nonzero
rational factor per edge to make it primitive integral.
Take the two $s$ rows on edges $0,1$ as the matrix $A$,
and the $x$ and $y$ rows on edges $0,1,3$ as $B,C$.
The [rank replay](z5_rank.py) verifies by direct multiplication
that the full sixteen rows are, up to fixed nonzero factors,
$$
                   U\begin{pmatrix} sA\\ xB+yC\end{pmatrix},       \tag{1}
$$
where $U$ is a constant matrix of rank five. Explicitly, let
$T$ have rows $(A,0,0)$ and $(0,B,C)$ in these blocks and $E$
be the sixteen primitive nine-entry rows. Take
$U=ET^\mathsf{T}(TT^\mathsf{T})^{-1}$ and clear each row's
denominators and common divisor. The [receipt](z5_rank.json)
stores $A,B,C$ and the exact tests.

The rank of $A$ is two. For a generator $\ell$ of its right
kernel, $B\ell,C\ell$ are independent, proving full rank at
all mixed directions. At $s=0$ the determinant of $xB+yC$
gives the cubic shown above up to a nonzero factor. Since its
roots are simple the matrix has rank exactly two there, as
every first derivative of a determinant vanishes at corank
at least two. Restoring $K$ proves the assertion.

## Fewest fixed original edges with the bare value given

An edge set succeeds over a field if, in every nonzero direction
over that field, its responses together with $K$ span all the
original responses. The following counts are of **all minimum
sets**. Parentheses give examples by original edge index.

| Graph | Four edges over the rationals | Four edges over the reals | Five edges over the algebraic closure |
|---:|---|---|---|
| 129 | 170 (0,1,7,10) | 22 (0,3,8,10) | 1122 (0,1,3,7,10) |
| 150 | 528 (0,1,3,7) | 30 (0,1,7,10) | 1204 (0,1,3,7,10) |

Take four selected rows of $U$ as a matrix $D$. Require its
first two columns to have rank two, and its last three to have
rank three. These tests are necessary at the symmetric and a
generic antisymmetric direction, and together suffice on those
two subspaces. Suppose also $\operatorname{rank}D=4$ and take
its signed maximal minors as a kernel vector $(u,v)$ in blocks
of length two and three. Neither block is zero.

In a mixed direction normalize $s=1$. The rank drops exactly
when there exists a column $h$ satisfying
$$
             Ah=u,\qquad xBh+yCh=v.
$$
In fact the right block matrix of (1) is injective on columns
there, so a drop means that its image contains the kernel line
of $D$. Put $h=h_0+t\ell$ with
$h_0=A^\mathsf{T}(AA^\mathsf{T})^{-1}u$. The test is quadratic
$$
          v\cdot\big((Bh_0+tB\ell)\times(Ch_0+tC\ell)\big)=0.    \tag{2}
$$
The replay rescales the two pairs of vectors independently,
which only rescales the variable and the polynomial. For every
remaining four-set, this is of degree exactly two with distinct
roots. The three cross-product coordinates and (2) have constant
greatest common divisor. Thus at each root the second equation
for $h$ gives a unique nonzero pair $x,y$, in the same field.
Conversely a failed direction in the field gives $h$ and hence
a root there by injectivity. This proves the rational square
and real sign tests on the discriminant.

| Graph | First block fails | Second fails next | Dependent next | Rational pair | Irrational real pair | Nonreal pair |
|---:|---:|---:|---:|---:|---:|---:|
| 129 | 293 | 99 | 440 | 818 | 148 | 22 |
| 150 | 226 | 266 | 352 | 448 | 498 | 30 |

For the lower bound, every triple included in a four-set
failing one block test or having a rational pair also fails
over the rationals. This covers all triples at 129 and leaves
32 at 150. For each remaining triple take its determinant
in (1) and write it
$s^2 L(x,y)+s Q(x,y)+H(x,y)$ in degrees one, two and three.
At $(x,y)=(L(0,1),-L(1,0))$ both $Q$ and $H$ are nonzero,
as checked on all 32. Set $s=-H/Q$ there to obtain a rational
mixed direction of failure. Thus even a dependent four-set
cannot work, as its rows are spanned by three or fewer.
Similarly a five-set succeeds over the algebraic closure
exactly when its rows of $U$ have rank five.

### A distinction for fixed linear combinations

Four rational linear combinations of the edge readings suffice
even over the algebraic closure. Choose $u=(1,0)^\mathsf T$,
and write the cross product in (2) as $a+bt+ct^2$.
Take $v=b\times c$. On both graphs the replay verifies
$a\cdot v\ne0$. Thus (2) never vanishes. The four-row
matrix can be any rational basis of the annihilator of $(u,v)$,
available by full column rank of $U$ after undoing the row
scalings. Both block rank tests hold. Three combinations cannot
suffice over the algebraic closure since their determinant
would be a homogeneous cubic vanishing only at finitely many
projective points, impossible even by intersecting a line
avoiding those points. This distinction explains why restricting
the probes to actual edges costs an additional reading.

## Prescribed lists of directions

Require also that vertex conservation using the **same edges**
can insert the constant one in every nonzero direction. This
holds precisely when the complement separates the four source
vertices into distinct components. Indeed the available cut
sums come from potentials constant on each complement component.
If two sources remain together, the dipole between them defeats
every such sum. If all are separate, the sum for any component
with nonzero injection suffices.

The minimum with this additional requirement is **eight edges**
on either graph, even over the rationals. The replay tests all
seven-sets, of which 714 and 411 separate the sources, respectively.
None preserves every rank. Of the eight-sets 1,387 and 1,111
meet both conditions, respectively, and all work over the
algebraic closure. Examples are
$(0,1,3,5,7,10,11,15)$ and $(0,1,3,5,7,10,14,15)$.
In these tests a larger set of rank below five in $U$ can
only succeed if it contains a successful four-set spanning
its rows. This follows from the triple obstruction.

Consequently for every positive length and every prescribed
list of nonzero rational directions, words on that fixed set
span at least the first responses of **every position** on
the list. Apply the indicated cut identity at every other
position. In particular any nonexceptional direction on the
list supplies all four displayed channels. This is a lower
bound for longer words. The [general upper bound](README.md)
allows $\zeta(3)^2$ as well.

## Replay

Use the same archive paths on restart to retain completed steps.
The [independent review](../../../notes/reviews/2026-12-13-z5-first.md)
checks both angular integrations and ranks.

~~~sh
archive=$(mktemp -d)
for j in 129 150
do
  python3 -B z5_first.py "$j" --archive "$archive/$j" | cmp - "current_$j.json"
done
python3 -B z5_rank.py | cmp - z5_rank.json
~~~
