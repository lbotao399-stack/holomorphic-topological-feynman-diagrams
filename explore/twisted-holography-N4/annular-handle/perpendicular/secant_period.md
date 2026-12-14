# When a determinant-one tag changes the integrated class

Use the [polynomial insertion](all_tags.md) with frozen auxiliary
fields. As in the [quadratic computation](mass_period.md) let
$P(z)=m(-z)^{\mathsf T}$ for the given tag and let $f=\det P$.
All classes below are evaluated by the
[minimum derivative row](ghost_period.md) in full matrix colors.
Their independence holds also in absolute cohomology.

**Sharp degree at auxiliary size two.** Among $2\times 2$ polynomial
matrices with $\det P=1$, the lowest degree at which the prescribed
integrated source can differ in cohomology from the unit is
**three at every color size $N\ge2$**. We give examples for which
the prior character test excludes all local loop additions. At
$N=1$ the determinant on a single eigenline is always one.

In particular consider the following factorization of the polynomial
in fixed auxiliary bases.
$$
 P=
 \begin{pmatrix}1&0\\ z_2+p(z_3)&1\end{pmatrix}
 \begin{pmatrix}1&z_1\\0&1\end{pmatrix}
 =
 \begin{pmatrix}
 1&z_1\\ z_2+p(z_3)&1+z_1(z_2+p(z_3))
 \end{pmatrix}.                                             \tag{1}
$$
Either factor as a separate tag gives the unit, by triangularity.
For $p(z)=z^2$ the integrated class for (1) is the **sum over
matchings**, including the empty matching, of the products of
$$
 -\frac{\hbar}{3}(\lambda_i-\lambda_j)(c_i-c_j)
                 (x_i-x_j)(y_i-y_j)                          \tag{2}
$$
on matched pairs. Here $a_i=(\lambda_i,b_i,c_i)$ are the scalar
eigenvalue variables and $x_i,y_i$ are the two odd ghost jets on
color $i$. Thus polynomial multiplication in these bases can give
a different answer from multiplying the classes of two separate
sources. We compare three individual one-way backgrounds. There is
no composition law assumed for two arrows from the odd to the even
block, nor a conclusion about equivalences when the auxiliary self
fields are dynamical.

## Two colors and arbitrary tag size

First we compute the coefficient at order one in $\hbar$ for the
ordered determinant of **any** matrix polynomial. This is already
the whole correction in the Wick coordinates at $N=2$. Let the
auxiliary size be $k$, and define the $k\times k$ matrices
$$
 P_i=P(a_i),\qquad
 J_s=\int_0^1 \partial_s P(a_j+t(a_i-a_j))\,dt \quad (1\le s\le3).
$$
The dependence of $J_s$ on the unordered pair is implicit. With
$M_{ij}=(x_i-x_j)(y_i-y_j)$, the order-one term including the
loop parameter is
$$
 \hbar\sum_{i<j} M_{ij}\,\rho_{ij}\prod_{u\ne i,j}f(a_u),
 \quad
 \rho_{ij}=\frac{-2}{\lambda_i-\lambda_j}
 \operatorname{Tr}\left(
 \operatorname{adj}(P_i)J_2\operatorname{adj}(P_j)J_3
 -\operatorname{adj}(P_i)J_3\operatorname{adj}(P_j)J_2
 \right).                                                  \tag{3}
$$
The adjugate here includes the one-by-one convention $\operatorname{adj}([x])=[1]$.
The expression is polynomial, with the quotient extended at equal
first coordinates.

Indeed a single covariance internal to a symmetrized entry vanishes.
On powers of a linear form the two off-diagonal entries pair with
opposite coefficients, and powers span each homogeneous degree.
A single off-diagonal step in the entry from $i$ to $j$ gives
$J_2 B_{ij}+J_3 C_{ij}$ at diagonal $A$, where $A,B,C$ are the
three scalar matrices. For a power $\ell^d$ this follows from the
sum of the $d$ terms
$\ell(a_i)^u\ell(a_j)^{d-1-u}\ell$ with $0\le u<d$, the integral
of the derivative on the segment. Thus at this order the two
colors use exactly the affine matrix
$$
                    P_j+\sum_s J_s(z_s-(a_j)_s).
$$
It has the correct value at both ends by integrating the derivative.
The cross term for the two opposite off-diagonal blocks $U,V$ of a
determinant is
$-\operatorname{Tr}(\operatorname{adj}(P_i)U\operatorname{adj}(P_j)V)$.
This follows by the Schur complement at invertible diagonal blocks,
then by polynomial continuation. The two signs of the covariance
give (3). Polynomiality follows from the invariant Wick theorem on
two colors, or by noting that replacing either $J$ in the alternating
expression by $P_i-P_j$ gives zero. At $\lambda_i=\lambda_j$ this
difference is a linear combination of $J_2,J_3$.

For $k=2$ the [affine formula](mass_period.md#affine-matrix) now gives
$$
                    \rho_{ij}=-2\det(P_j,J_1,J_2,J_3),
$$
with the four matrices flattened as rows in the order $11,12,21,22$.
No higher Wick order is possible at two colors by the forest bound.
The [relative correction theorem](ghost_period.md#consequences-for-the-integrated-source)
shows that at $N=2$ no relative local addition can change this
integrated class for any $k$. In fact such additions cannot change
(3) at any $N$, because each carries at least three powers of
$\hbar$, and the Wick map preserves nonnegative powers.

There are secant effects invisible to any equal-point test.
For example, take $g=z_1+z_1z_2+z_1^2z_3$ and
$$
               P=\begin{pmatrix}1&g\\g^2&1+g^3\end{pmatrix}.
$$
The three derivatives at a point are dependent. On the segment
from zero to $(1,0,0)$ the last three columns of the derivative
rows are
$$
 \begin{pmatrix}
 1&1&1\\ 1/2&2/3&3/4\\ 1/3&1/2&3/5
 \end{pmatrix}.
$$
Their determinant is $1/360$, giving $\rho_{ij}=-1/180$.
For (1) with $p(z)=z^2$ on the segment from zero to $(1,0,1)$
the corresponding rows are $(1,0,1/3),(0,1,1/2),(0,1,2/3)$.
This gives $-1/3$ in agreement with (2).

## Why degree two cannot suffice

We prove a useful polynomial fact. A $2\times2$ polynomial matrix
$P$ with $\det P=1$ and degree at most two can, after constant
invertible transformations, be made upper triangular or made
dependent only on two linear forms. The argument is over the
complex numbers.

Normalize the constant term to the identity and write $P=I+L+Q$
with terms of degrees one and two. The determinant equations are
$$
 \operatorname{Tr}L=0,\qquad
 \operatorname{Tr}Q=-\det L=:F,\qquad
 \operatorname{Tr}(LQ)=\det Q=0.
$$
If $Q=0$ the span of the values of $L$ is at most one-dimensional.
It is totally isotropic for the nondegenerate quadratic determinant
on the three-dimensional space of traceless matrices. Otherwise
$Q=u v^{\mathsf T}$ with homogeneous polynomial columns. To obtain
this factorization, remove the greatest common divisor from a nonzero
column. The primitive column thus obtained divides every column
in the sense that each is its polynomial multiple, by coprimality
and the zero determinant.

If either column factor has constant direction, transpose if
necessary and conjugate to write
$$
 Q=\begin{pmatrix}F&G\\0&0\end{pmatrix},\qquad
 L=\begin{pmatrix}x&y\\z&-x\end{pmatrix}
$$
where $x,y,z$ denote linear forms in this argument.
Then $x(x^2+yz)+zG=0$. For $z=0$ the matrix is triangular.
Otherwise $z$ divides $x^3$, so $x$ is a multiple of $z$ and
$G$ is a polynomial in $y,z$. This proves the assertion in this
case.

In the remaining case $u,v$ are linear with independent components
in each column. If $F=0$, orthogonality gives $v$ a constant multiple
of $(u_2,-u_1)^{\mathsf T}$ by coprimality. A nonzero $L$ would
take values in a nilpotent line as before. Conjugating that line
to the upper off-diagonal one gives $v_1u_2=0$, impossible. Thus
$P$ uses only the two components of $u$.

Suppose $F\ne0$. From $v^{\mathsf T}Lu=0$ there is a nonzero
linear form $c$ with $Lu=c(v_2,-v_1)^{\mathsf T}$.
Since $L^2=FI$, multiplying by $L$ gives $c\mid F$ by coprimality
of the two entries of $u$. Therefore the linear map $L$ has rank
at most two. At rank three $F$ would be a nondegenerate ternary
quadratic and could not factor. Both linear factors of $F$ vanish
on the kernel of $L$, since the product is constant along any
direction in that kernel.

For $a\in\ker L$, differentiation along $a$ yields
$L u(a)=c(v_2(a),-v_1(a))^{\mathsf T}$. Thus if either value
$u(a),v(a)$ is nonzero both are, and they are orthogonal by
$F(a)=0$. By conjugation put $u(a)=(1,0)^{\mathsf T}$ and
$v(a)=(0,b)^{\mathsf T}$ with $b\ne0$, absorbing any change in
the normalization of $c$. The last identity gives $z=0$ and
$x=bc$ in the displayed form of $L$. Differentiating
$v^{\mathsf T}u=F$ along $a$ gives $v_1=-b u_2$, whereas the
second entry of $Lu$ gives $v_1=b u_2$. This contradiction proves
that both columns vanish on $\ker L$ and hence factor through $L$.

For a triangular tag the diagonal entries are constant units and
the ordered determinant is one. For a tag depending on only two
linear forms the Wick calculation gives ordinary diagonal evaluation.
Indeed choose the first scalar direction to contain one of these
forms, leaving at most one other scalar matrix. No covariance can
occur, and the change of coordinates is allowed by
[normal covariance](mass_period.md#component-size-and-covariance).
The value is again one. All constant normalizations above preserve
the determinant answer, including the optional transpose in the
constant-direction argument, since the conclusion on triangularity
or the number of variables passes back to the original matrix.
The local-character theorem excludes any extra interactions for
these quadratic tags.

## All powers for the elementary factors

Now use (1) with $p(z)=\sum_n p_n z^n$ of degree $m$.
The [strict weight condition](all_tags.md#local-loop-terms-and-convex-separation)
holds with weights $(1,m+1,1)$. The largest degree among $z_1 z_2$
and the monomials of $z_1p(z_3)$ is at most $m+2$, whereas the
sum of weights is $m+3$. This also covers the separate factors,
and the zero polynomial can be treated with $m=0$. Thus the
prescribed interaction has no additional loop terms.
Taking the Schur complement of the upper identity block of
the ordered mass gives exactly
$$
 \det\left(I+\frac{[A,B]}2+
  \sum_{n\ge0} p_n
   \left(\frac{1}{n+1}\sum_{a=0}^n C^a A C^{n-a}-C^n A\right)\right).
                                                               \tag{4}
$$

**Formula.** Sum over set partitions of the $N$ labels, multiplying
the following values on blocks. A singleton gives one. For a block
$S$ of size $s=r+1\ge2$, let $M_S$ be the product of $M_{ij}$
on any tree of $S$. This is independent of the tree since integer
changes of basis of the differences contribute their determinant
twice, as in the [tree identity](../../../../notes/reviews/2026-12-13-ghost-period.md#maximum-order-and-an-all-rank-coefficient).
The block gives
$$
 (-\hbar)^r r! M_S
 \sum_{n>r}\frac{p_n}{n+1}
 \sum_{\substack{t_i\ge0\\ \sum_{i\in S}t_i=n-r}}
 \left(\prod_{i\in S} c_i^{t_i}\right)
 \sum_{i<j\text{ in }S}(t_i-t_j)(\lambda_i-\lambda_j).         \tag{5}
$$

Indeed the [partition argument](mass_period.md#component-size-and-covariance)
applies again, as each nonzero contraction graph is a forest.
A connected term on $S$ uses exactly $r$ copies of $B$ in (4),
all off diagonal, one per covariance. Their entries have distinct
tails and distinct heads by the determinant. They form a tree
after forgetting orientations and hence give a directed path
through all $s$ labels. The one remaining entry must return from
the end of this path to its start. The off-diagonal $C$ steps
of this entry must exactly retrace the path, with optional
diagonal stays. The permutation has sign $(-1)^r$. The factor
$(\lambda_i-\lambda_j)/2$ of a $B_{ij}$ entry times its covariance
with $C_{ji}$ gives $\hbar M_{ij}$.

If the return entry uses $C^n$, write $t_i$ for the number of
diagonal stays at label $i$, summing to $n-r$. For a prescribed
ordered path these fix the whole entry. Inserting $A$ into
$C^n$ has $t_i+1$ positions giving $\lambda_i$. Thus for a
path starting at $u$ the scalar factor beyond the stays is
$$
           \frac{1}{n+1}\sum_i(t_i+1)\lambda_i-\lambda_u.
$$
Each start occurs in $r!$ paths. Adding over the starts gives
$$
 \frac{s\sum_i t_i\lambda_i-(n-r)\sum_i\lambda_i}{n+1}
 =\frac{\sum_{i<j}(t_i-t_j)(\lambda_i-\lambda_j)}{n+1}.
$$
The case $n=r$ vanishes. This proves (5), and at $p(z)=z^2$
it gives just the pairs (2), proving the sharp degree assertion.

For $m\ge2$ the class has exactly the orders
$$
                   0\le r\le N-\lceil N/m\rceil .
$$
Each block has size at most $m$, and order $r$ requires $N-r$
blocks. Conversely distribute $r$ labels among the other $N-r$
labels, at most $m-1$ each, then use the latter as roots. In (5)
the coefficient on the product of ghost pairs away from the
root is one in $M_S$. For $\lambda_i,c_i$ both strictly increasing
and positive, the coefficient in (5) for $n=m$ after removing
$(-\hbar)^r p_m$ and $M_S$ is positive on every permitted block.
For each pair $i,j$ sum the contributions of $t_i,t_j$ and
$t_j,t_i$. The larger power on the larger $c$ then gives a positive
difference whenever the two exponents differ, possible since $m>r$
on that block. Scaling the $c_i$ together, keep the highest power.
It comes precisely from using $n=m$ on every nonsingleton block
and taking the largest possible number of such blocks. Their common
number fixes the power of $p_m$, so the indicated ghost coefficient
cannot cancel. For $m\le1$ the class is one. Already the first
order at two colors distinguishes $p$ modulo affine polynomials.
With $c_j=0$ the scalar factor at $p_n$ in that order for $n\ge2$
is $-(n-1)(\lambda_i-\lambda_j)c_i^{n-1}/(n+1)$.
See the [independent generating function](../../../../notes/reviews/2026-12-13-mass-period.md#shears-and-their-sharp-highest-order)
for a second expression.

## Exact checks

The [replay](secant_period.py) uses the full two-color determinant
from ordered powers for the two examples and for four auxiliary
sizes in (3). It then evaluates 6,884 full mass determinants for
(1) through four colors and polynomial degrees two through five,
using the [orientation and interpolation test](mass_period.md#exact-checks).
Only the lower $N$ rows contain off-diagonal $B,C$ entries, each
entry of degree at most $m$ in these matrices, so interpolation in
the square of the common variable uses degree at most $\lfloor Nm/2\rfloor$.
All exterior coefficients agree with (5). Reproduce the
[record](secant_period.json) in this directory.

~~~sh
python3 -B secant_period.py | cmp - secant_period.json
~~~
