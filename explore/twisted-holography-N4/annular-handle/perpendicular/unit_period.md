# Sharp degree for determinant-one polynomial tags at every size

Use the [ordered transfer](all_tags.md) and its assumptions on the
mixed trees, local terms and frozen auxiliary fields. As in the
[two-color formula](secant_period.md), write $P(z)=m(-z)^{\mathsf T}$
for the $k\times k$ polynomial matrix and take $\det P=1$.
The test is whether the integrated D3 class can differ from the
unit. It uses the [Wick coordinates](ghost_period.md) on the
relative row of minimum derivative order, with independence also
in absolute cohomology.

| Color and auxiliary sizes | Least possible total degree |
|---|---:|
| $N=1$ or $k=1$ | none |
| $N\ge2$, $k=2$ | 3 |
| $N\ge2$, $k=3$ | 2 |
| $N\ge2$, $k\ge4$ | 1 |

For every example attaining the bound, the local character test
excludes any additional loop terms. The test here concerns a
fixed one-way tag. All changes of class below already occur for
the prescribed ordered determinant. The last two rows admit
examples giving every power of $\hbar$ from zero through $N-1$
in the Wick coordinates, which is the maximum possible for a
source independent of $\hbar$ before evaluation.

## Lower bounds

With one auxiliary copy the hypothesis forces the unit tag.
For one color the ordinary determinant is one, and the
[ghost bound](finite_tags.md#a-loop-bound-without-a-degree-restriction)
rules out any additional local interaction. Constant tags have
the unit answer at all sizes. For size two the
[quadratic classification and cubic example](secant_period.md)
give the stated sharp degree.

For size three it remains to rule out affine tags. Normalize
the constant term to the identity by a constant left multiplication
of determinant one. Write $P=I+L$. Then the linear space of
values of $L$ consists of nilpotent matrices, by
$\det(I+tL)=1$ for every $t$. If its dimension is at most two,
the tag depends on at most two linear forms and ordinary diagonal
evaluation gives one, by the [normal covariance](mass_period.md#component-size-and-covariance).
We show that in dimension three these matrices are simultaneously
strictly upper triangular, which gives the same conclusion.

If all the matrices square to zero they anticommute by polarization.
A product of four is zero by expansion on the three generators.
The descending spaces spanned by images of products of length
at least $j$, for $0\le j\le4$, form a filtration lowered by
every matrix. An adapted basis gives the claim.
Otherwise a matrix with a single Jordan block can be conjugated
to $X=E_{12}+E_{23}$, where $E_{ij}$ denotes a matrix unit.
The vanishing of the traces of $Y,XY,X^2Y$ for every other
matrix $Y$ follows by polarizing the first three powers. Thus
$$
 Y=\begin{pmatrix}a&b&c\\d&e&f\\0&-d&-a-e\end{pmatrix},
 \qquad
             0=\operatorname{Tr}(XY^2)=d(2a+e).
$$
All entries are linear forms on this three-dimensional space.
If $d$ is zero identically the assertion follows by nilpotence.
Otherwise $e=-2a$. On the kernel of $d$, triangularity gives
$a=0$, so $a$ is a scalar multiple of $d$. Then
$\operatorname{Tr}(Y^2)/2=3a^2+d(b-f)=0$ forces $b-f$ also to
be a multiple of $d$. The two-dimensional kernel of $d$ must
therefore be the span of $X,E_{13}$. But the coefficient of
$t$ in $\det(Y+t E_{13})$ is $-d^2$, a contradiction.

## Two matrices with maximal surviving order

Use
$$
 P_3=\begin{pmatrix}
  1&z_3&0\\ z_1 z_2&1&z_1\\ z_2&0&1
 \end{pmatrix},\qquad
 P_4=\begin{pmatrix}
 1&z_1&z_2&0\\0&1&0&z_2\\0&0&1&-z_1\\z_3&0&0&1
 \end{pmatrix}.
$$
Both determinants are one on commuting inputs. Append identity
blocks to $P_4$ for larger sizes. For scalar matrices $A,B,C$
representing the three coordinates, the ordered determinants are
$$
              \det(I+t C[A,B]),\qquad
              t=1/2\text{ for }P_3,\quad t=1\text{ for }P_4.  \tag{1}
$$
For $P_3$ the lower identity block leaves
$(AB+BA)/2-AB=-[A,B]/2$ at position $21$.
For $P_4$ eliminate the middle two identity blocks to leave
$-AB+BA$ at the upper right. The remaining two by two block
determinants give (1).

Let $x_i,y_i$ be the two odd ghost variables at color $i$. Put
$$
 M_{ij}=(x_i-x_j)(y_i-y_j),\qquad
 \Omega=\sum_i x_i y_i-\frac{1}{N}\left(\sum_i x_i\right)\left(\sum_i y_i\right).
$$
**Exact class.** In Wick coordinates (1) is
$$
             \sum_{r=0}^{N-1}\frac{2N}{2N-r}
                    \binom{2N-r}{r}(2t\hbar\Omega)^r.          \tag{2}
$$

To prove it expand in principal minors and apply the Cauchy–Binet
formula. For $r$ slots the products of minors are
$\det C_{I,J}\det[A,B]_{J,I}$ with $|I|=|J|=r$.
At diagonal $A$ with entries $\lambda_i$, the second minor has
only off-diagonal entries $(\lambda_j-\lambda_i) B_{ji}$.
The first permutation therefore has to be the inverse of the
second. Their signs multiply to one. Pairing $C_{ij}$ with this
commutator entry gives $2\hbar M_{ij}$. The surviving oriented
edges have distinct heads and distinct tails and cannot form
cycles, by exterior multiplication of the differences. They form
disjoint directed paths, counting isolated vertices too. On a set
of $s$ labels a path has $s!$ possible orderings, all giving
the same product of $M_{ij}$ by the tree identity.

Strip off $(2t\hbar)^r$ and take the coefficient on a prescribed
product of $r$ distinct ghost pairs. Each path must have exactly
one unused label. Regard it as root and use a star at that root
to see the coefficient is one. If a root receives $l$ paired
labels its path has $(l+1)!$ orders. Distributing the paired
labels among the $N-r$ fixed roots thus gives coefficient
$$
 r! [z^r]\left(\sum_{l\ge0}(l+1) z^l\right)^{N-r}
                    =r!\binom{2N-r-1}{r}.
$$
By [the shift and permutation argument](mass_period.md#summing-the-nonsingleton-blocks)
this coefficient fixes the whole polynomial at this order.
Dividing by $r!(1-r/N)$ for $\Omega^r$ gives (2). Every coefficient
is nonzero, including $r=1$ whenever $N\ge2$. This finishes the
degree classification.

## What can already be prescribed with affine matrices?

When the auxiliary size can grow, the first-order coefficient
of a determinant-one affine tag takes **exactly** the forms
$$
                     \sum_{i<j} M_{ij}\,R(a_i,a_j)              \tag{3}
$$
with $R$ any symmetric polynomial in two scalar triples.
Here $a_i$ denotes the three diagonal scalar variables at color
$i$. The same tag realizes (3) at every $N$. Necessity is the
[secant law](secant_period.md#two-colors-and-arbitrary-tag-size).
The coefficient refers to the first power of $\hbar$ in the class.

For sufficiency we can realize
$\det(I+T(A,B,C))$ for any linear combination $T$ of words of
length at least two vanishing on commuting inputs. Use a distinguished
diagonal block $I$ and, for each word $L_1\cdots L_d$ with
coefficient $u$, add $d-1$ auxiliary positions. On these positions
use a unit upper triangular matrix with superdiagonal
$-L_2,\ldots,-L_{d-1}$. From the distinguished position to the
first use $-u L_1$, and from the last back to the distinguished
one use $L_d$. Eliminate the added positions by the Schur
complement. The corresponding inverse corner is $L_2\cdots L_{d-1}$,
so the words add as required. Every entry of the resulting
**input** tag is affine. Its scalar determinant is one.

In particular take
$$
                 T=u F(A,B)[A,B]G(A,B)C .
$$
Here $F,G$ are powers of linear forms in the first two variables,
including constants. To first order only the trace contributes,
because every occurrence of the commutator needs a covariance.
All other letters in $F,G$ must then be diagonal. The contribution
of an ordered pair is $2u M_{ij}F(a_i)G(a_j)$. Any two linear
forms on three variables can be put in the first two variables
by a linear substitution. The determinant factor of the substitution
in first order is nonzero and can be absorbed into $u$. Powers of
linear forms span each homogeneous degree. Use direct sums of the
affine matrices to add first-order coefficients, since the Wick
map is multiplicative on invariants and the constant value is one.
This gives (3).

There is also no fixed finite order at which all such classes must
first change as the sizes grow. For each $r\ge1$ take
$T=[A,B]^r C^r$. The first possible order of any nonconstant
determinant term is $r$, since each commutator must pair. At this
order only the trace remains. The commutator entries form an
ordered path of $r$ steps without repeated vertices and the $C$'s
must retrace it. Each pair contributes $2\hbar M_{ij}$.
Thus the coefficient of $\hbar^r$ is
$$
             2^r(r+1)!\sum_{|S|=r+1}\prod_{j\in S\setminus\{i\}}M_{ij},
             \qquad i\in S\text{ any center}.
$$
This is nonzero for $N\ge r+1$ by using the other $r$ labels as
the prescribed paired ones. These affine examples concern the
freedom to choose a different tag, with the insertion prescription
fixed throughout.

## Replay

The [program](unit_period.py) checks the polynomial identities in
the triangularity proof, evaluates the full $3N$ and $4N$ ordered
determinants for $1\le N\le4$, and checks the path coefficients
in all 3,240 cases through $N=80$. It uses the
[orientation interpolation](mass_period.md#exact-checks) on the
original matrices. At diagonal $A$ at most $3N$ rows have dependence
on off-diagonal $B,C$, each affine. The complete exterior results
agree with (2). Compare the [record](unit_period.json) locally.

~~~sh
python3 -B unit_period.py | cmp - unit_period.json
~~~
