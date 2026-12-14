# Connected blocks of the scalar and matrix sources

This verifies the [two quadratic presentations](../../explore/twisted-holography-N4/annular-handle/perpendicular/mass_period.md)
and the [secant calculation](../../explore/twisted-holography-N4/annular-handle/perpendicular/secant_period.md).
Use the same displaced, transposed polynomial matrix $P$ and
[Wick coordinates](2026-12-13-ghost-period.md). A connected block
on $s$ colors contributes at order $s-1$, because the nonzero
off-diagonal pairs form a forest. Setting all entries between
components to zero makes the determinant block diagonal by like
row and column permutations. Thus the connected values obtained
by subtraction over proper set partitions are polynomial. With
initial scalar degree at most two per color, their remaining
degree is at most $2s-3(s-1)=3-s$. This proves the size cutoff.

## Independent pair and triple calculation

For a monomial of degree $d$ in an entry of the matrix, polarize
the scalar factors. A single specified off-diagonal entry in its
symmetrization sees two constant diagonal colors before and
after the change. Equivalently the derivative integrated on
the straight segment gives the same weight per placement, by
$d\binom{d-1}j\int_0^1 t^j(1-t)^{d-1-j}dt=1$ for $j$ preceding
diagonal slots on a symmetric coefficient. A Wick pair within the
same entry vanishes by exchanging the species of the two slots,
since the scalar tensor is symmetric and the covariance changes
sign. These facts imply the claimed secant reduction. If $L,R$
are the adjugates at the two endpoints and $J_2,J_3$ the integrated
derivatives, the mixed determinant coefficient at the pair is
$$
 w_{ij}\operatorname{Tr}(L J_2 R J_3-L J_3 R J_2).
$$
This follows by the second-order Schur expansion, including its
negative sign. The two assignments use opposite Wick signs, and
the expression extends to singular endpoint values polynomially
by the invariant trace theorem.

For the canonical affine pencil with diagonal blocks
$p_i=d+\lambda_i$, $q_i=d-\lambda_i$ and off-diagonal blocks
$B,C$, set $b_i=c_i=0$. Schur elimination and Cauchy–Binet give
$$
 \sum_{|I|=|J|}
 (-1)^{|I|}\prod_{i\notin I}q_i\prod_{j\notin J}p_j
 \det C_{I,J}\det B_{J,I}.
$$
An orientation in the first minor forces its inverse in the second,
so the determinant signs square to one. At two colors this gives
$(q_i p_j-q_j p_i)w_{ij}=4d\hbar M_{ij}$. At three colors each
connected orientation is a path $i\to k\to j$. The two reversals
give $2(d^2-\lambda_i\lambda_j) w_{ik}w_{kj}$. The sum over $k$
is $8\hbar^2 M_{ik}M_{jk}$, since the second divided difference
of $\lambda_i\lambda_j-d^2$ as a polynomial in the omitted
$\lambda_k$ is one. The triple is independent of scalar values
by degree, and the general pair follows by the secant formula
or by noting that a traceless pencil is conjugate to the negative
of its transpose. Hence its four-linear-factor part has no odd
Wick orders. The change-of-basis factors for the canonical
calculation are $(\det U\det V)^s$ under $P\mapsto UPV$ and
$(\det R)^{s-1}$ under the variable substitution by $R$.
The latter follows also by the alternating correction in the trace
recursion. Reduction of a generic triple spanning a hyperplane
with invertible trace normal, followed by polynomial continuation,
therefore gives $-2D,32G$ in the notation of the mass formula.

For $A^2+B^2+C^2$ the pair vanishes by transposition. At three
colors the quadratic expansion of the determinant in $B^2+C^2$
retains only the negative product of opposite entries, since
using a diagonal quadratic would repeat a Wick edge. The sum is
$-2\sum_k\lambda_k^2w_{ik}w_{kj}=8\hbar^2 M_{ik}M_{jk}$,
where $i,j$ are the other colors. Congruence of the quadratic form
gives $8G$. Thus equal singleton data give equal presentations
at rank two exactly for $D=0$, and from rank three exactly for
$D=G=0$ as detected on a common scalar value with $f\ne0$.
If $f$ vanishes identically these two invariants vanish already.

## The partition sum and exact orders

For $p$ pairs and $t$ triples put $r=p+2t$, $s=2p+3t>0$.
On a prescribed product of $r$ distinct $x_i y_i$, exactly one
unused color is the root of each block. The coefficient after
removing constants is $\binom{p+t}{t}r!/2^t$. If instead the
$y$-index of one pair changes to an unused color, that color
must root its block. By symmetry its fraction among the
assignments is $1/(s-r)$, with a minus sign from one endpoint
difference in the star rooted there. Terms with two or more
mismatches vanish by interchanging two unmatched labels.
These are precisely the ratios of the minors of the matrix
with entries $\delta_{ij}-1/s$ in the expansion of
$\Omega_S^r$. Its principal minors of size $r$ are $1-r/s$.
This gives the multiplier $s(p+t-1)!/(p!t!2^t)$ claimed in (2).

In particular for $f\ne0$ the exact set of orders of the class is
$$
 \{p+2t: p,t\ge0,\ 2p+3t\le N,\ \alpha^p\beta^t\ne0\}.
$$
Indeed if either block constant is nonzero then $f$ is nonconstant.
At a common scalar value, fixing the order and varying $t$ gives
distinct powers $f^{N-2p-3t}$. The coefficient with $r$ prescribed
paired labels is a positive multiplicity times the block constants
at each such power, so cancellation is impossible.

## Shears and their sharp highest order

For the determinant-one matrix with rows $(1,z_1)$ and
$(z_2+p(z_3),1+z_1(z_2+p(z_3)))$, use $p(z)=\sum_n p_n z^n$.
The Schur determinant has $[A,B]/2$ and the differences
$\operatorname{Sym}(A C^n)-C^n A$ weighted by $p_n$ in addition
to the identity. With $A$ diagonal, a connected summand on $s=r+1$
colors has $r$ commutator entries, one for each required $B$ arc.
They have distinct heads and tails by the determinant and are
acyclic by the Wick test. Consequently they form a Hamilton path.
The one remaining row must return by the reverse path of $C$'s,
with diagonal stays. The permutation has sign $(-1)^r$, and each
$B$ arc contributes $\hbar M_{ij}$ after pairing. For $t_i$
diagonal stays at $i$ the symmetrization gives
$\sum_i (t_i+1)\lambda_i/(n+1)$, from which we subtract the
starting eigenvalue of the $B$ path. This proves the path formula,
including the vanishing for $n=r$ and the pair
$-(\lambda_i-\lambda_j)(c_i-c_j)\hbar M_{ij}/3$ when $p(z)=z^2$.

There is a shorter expression exhibiting all surviving orders.
Use $h_d$ for the complete homogeneous polynomial of degree $d$,
and $M_S$ for the product of $M_{ij}$ on any tree of $S$. The
connected coefficient on $S$, $|S|=r+1\ge2$, equals
$$
 (-\hbar)^r r! M_S
 \sum_{n>r}\frac{p_n}{n+1}\sum_{i<j\text{ in }S}
 (\lambda_i-\lambda_j)(c_i-c_j)
 h_{n-r-1}(c_S,c_i,c_j).
$$
The last list repeats $c_i,c_j$. Indeed, with $d=n-r$,
summing the path expression over all orderings and stays gives
the operator $s\sum_i\lambda_i c_i\partial_i-d\sum_i\lambda_i$
on $h_d(c_S)$ after removing the common factorial and $1/(n+1)$.
Writing it as the sum of
$(\lambda_i-\lambda_j)(c_i\partial_i-c_j\partial_j)$ and using
$\prod_{i\in S}(1-c_i z)^{-1}$ proves the formula.

Let $m=\deg p\ge2$. At arbitrary rank $N$ the exact orders are
**all integers from zero to $N-\lceil N/m\rceil$**. Indeed each
block has size at most $m$. For a target order $r$ there must be
$N-r$ blocks, possible precisely in this range. Choose the
maximum possible number $b=\min(r,N-r)$ of nonsingleton blocks.
Take $\lambda_i$ and $c_i$ strictly positive increasing. Scale all
$c_i$ by a common parameter. The highest power $bm-r$ comes only
from those partitions with $b$ nonsingleton blocks and the leading
coefficient in every such block. Each contributes the same sign
after removing $(-1)^r p_m^b$ on a prescribed product of $r$
different ghost pairs, whenever there is one unused root per
block. Such partitions exist by distributing those $r$ labels
among the roots with at most $m-1$ per root. The displayed
difference formula makes every remaining coefficient positive.
This proves sharpness also over complex coefficients.
For an affine $p$ only order zero remains.

Already at two colors the order-one coefficient distinguishes
$p$ modulo affine polynomials. Put $c_j=0$, so each monomial
of degree $n\ge2$ contributes a distinct power $c_i^{n-1}$
with multiplier $-(n-1)(\lambda_i-\lambda_j)/(n+1)$.
The weighted degree exclusion applies to this whole shear
family, since weights $(1,m+1,1)$ give every tag monomial
strictly less than the sum of the three weights.

## Degree minimality at auxiliary size two

I checked the final secant argument, including the case of a
quadratic rank-one correction with neither factor of constant
direction. Here are the critical algebraic tests. Normalize the
constant matrix to $I$, put $P=I+L+Q$ by degree and write
$F=-\det L=\operatorname{Tr}Q$. The determinant gives $L^2=FI$,
$\det Q=0$ and $\operatorname{Tr}(LQ)=0$. For a constant column
direction of $Q$, the equation in triangular coordinates is
$x^3+z(xy+G)=0$. Thus either $z=0$ or $x$ is proportional to $z$,
leaving at most two independent forms. Transposition interchanges
row and column directions at the level of this polynomial test.

Otherwise write $Q=uv^{\mathsf T}$ with the two linear entries
in either vector coprime. At $F=0$ the traceless image of $L$ is
totally isotropic and at most one-dimensional. If $L=\ell T$
is nonzero, $v$ is perpendicular to $u$ and
$v^{\mathsf T}Tu=0$ identically, forcing $Tu$ parallel to every
$u$ in a two-dimensional space. This would make the nonzero
traceless $T$ scalar, a contradiction.

At $F\ne0$ the relation $Lu=c(v_2,-v_1)^{\mathsf T}$ implies
$c\mid F$ by $L^2=FI$ and coprimality. Thus $L$ has rank at most
two. In each direction $a$ of its kernel both factors of the
quadratic $F$ are constant by addition of polynomial degrees.
Consequently $L u(a)=c(v_2(a),-v_1(a))^{\mathsf T}$, so either
both values vanish or neither vanishes, by generic invertibility.
In the latter case use the basis with $u(a)=(1,0)^{\mathsf T}$
and $v(a)=(0,b)^{\mathsf T}$. The first column of $L$ is then
$(bc,0)^{\mathsf T}$. Tracelessness gives $v_1=b u_2$, whereas
the directional derivative of $F=v^{\mathsf T}u$ gives the
opposite sign. Thus both factors descend through $L$.
Triangularity or dependence on two forms suffices as claimed,
by the determinant of the diagonal blocks or the alternating
three-scalar trace recursion. For the two secant examples the
flattened minors are $1/360$ and $1/6$, giving $-1/180$ and
$-1/3$. This verifies sharpness at every $N\ge2$ and the
restriction to the fixed one-way tags.

## Larger auxiliary sizes

For the size-three elementary product
$(I+z_3 E_{12}+z_1 E_{23})(I+z_2 E_{31})$, eliminating the last
block of the ordered matrix leaves diagonal blocks $I,I$ and
off-diagonal entries $C,-[A,B]/2$. For the size-four pencil
$I+z_1(E_{12}-E_{34})+z_2(E_{13}+E_{24})+z_3E_{41}$, eliminating
indices two and three leaves $-[A,B],C$. Thus both have ordered
determinant $\det(I+t C[A,B])$ with $t=1/2,1$ respectively.
The constant term lies on the identity and the commutative
determinant is one. Extra identity blocks preserve this calculation.

In Cauchy–Binet the two minor permutations must be inverse on
paired entries, so their signs cancel. Each directed step gives
$t(\lambda_j-\lambda_i)w_{ij}=2t\hbar M_{ij}$. The arcs form
a union of paths and isolated vertices. Fix $r$ paired labels
and hence $N-r$ other labels, one root for each component. A path
on $j$ paired labels can place its root in $j+1$ positions. Thus
the paired coefficient after stripping $(2t\hbar)^r$ is
$$
 r! [z^r] (1-z)^{-2(N-r)}=r!\binom{2N-r-1}{r}.
$$
The same changed-label argument as for the quadratic partition
formula gives the full result in powers of $2t\hbar\Omega$ after
dividing by $r!(1-r/N)$. This yields the coefficient
$2N\binom{2N-r}{r}/(2N-r)$ for $0\le r<N$.

For minimality at size three, an affine pencil with identity
constant has nilpotent direction space. Fewer than three
independent directions have trivial Wick correction. If every
direction squares to zero, polarization makes them pairwise
anticommute, so all products of four directions vanish. The
filtration by images of successive products gives simultaneous
strict triangularity. Otherwise take the regular nilpotent
$X=E_{12}+E_{23}$ in that space. The mixed trace conditions
$\operatorname{Tr}XY=\operatorname{Tr}X^2Y=0$ give
$$
 Y=\begin{pmatrix}a&b&c\\ d&e&f\\0&-d&-a-e\end{pmatrix}.
$$
The additional equation $\operatorname{Tr}(XY^2)=d(2a+e)=0$
forces either triangularity or $e=-2a$ throughout the linear
space. In the latter case $a$ vanishes along $d=0$ by triangular
nilpotence, and $3a^2+d(b-f)=0$ implies $b-f$ is a multiple of
$d$. Hence a three-dimensional space has the two-dimensional
kernel of $d$ spanned by $X,E_{13}$. But the coefficient of $u$
in $\det(Y+uE_{13})$ is $-d^2$, impossible. This proves the
degree-two minimum at size three, with degree one sufficient from
size four onwards, for $N\ge2$ in this calculation.

## Exact higher order support of affine word determinants

For the [unit tags](../../explore/twisted-holography-N4/annular-handle/perpendicular/unit_period.md),
the affine linearization with one chain of internal identity
blocks per word produces the desired word with positive sign in
the Schur complement. In the first-order construction the sole
$B$ slot of the commutator must pair, since $A$ is diagonal.
Thus the first-order terms are as claimed, including both
orientations after symmetrizing the kernel. Any two linear
forms lie in a common two-dimensional space. Completing to a
basis, the normal determinant factor is invertible, so this tests
arbitrary pairs of powers of linear forms and hence all symmetric
polynomials on pairs of colors.

For the higher-order affine example there is an exact stronger
statement. For every $r\ge1$ and every nonzero scalar $t$, the
Wick value of
$$
                   \det(I+t[A,B]^r C^r)
$$
has **exactly** the orders $rk$ with $k\ge0$ and $rk\le N-1$.
In the principal-minor expansion the coefficient of $t^k$ sums
$\det([A,B]^r)_{I,J}\det(C^r)_{J,I}$ over size-$k$ subsets.
Every one of the $rk$ factors in the first minor is off diagonal
and needs a partner in the second. Therefore even diagonal entries
of $C$ cannot occur. A surviving monomial uses an oriented forest
of $rk$ edges without repetition.

For an indeterminate matrix $Z$, let $a$ be the integer coefficient
of that forest in $\det(Z^r)_{I,J}$. Its reversed monomial has
coefficient $a$ in $\det(Z^r)_{J,I}$ by transposition. Hence
the contribution after Wick evaluation is
$$
                   a^2 (2\hbar)^{rk}\prod_{e\in F} M_e .
$$
Each component rooted at any one unused label has coefficient
one on its remaining paired labels. Thus no cancellation can
remove a term with $a\ne0$. Take a path on $rk+1$ distinct colors,
directed consecutively, and split it into $k$ successive segments
of $r$ edges. Let $I$ contain the starting labels and $J$ the
ending labels of these segments. This monomial has a unique
decomposition into length-$r$ walks from the indicated starts,
so $a=\pm1$. This proves nonvanishing throughout the claimed
range. The forest bound excludes every further order.
