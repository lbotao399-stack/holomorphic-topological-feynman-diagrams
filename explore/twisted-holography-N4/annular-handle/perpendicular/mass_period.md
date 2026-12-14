# Two presentations of a quadratic determinant source

The [prescribed open-line transfer](all_tags.md) gives the ordered
tree determinant and excludes every local loop correction at tag
degree at most two. Its cohomology class can still contain positive
powers of the loop parameter in the [Wick coordinates](ghost_period.md).
We compute the entire class in two cases at arbitrary color dimension
$N$. We keep the full D3 matrix algebra. All comparisons hold also
in absolute cohomology by the independence theorem there.

Take either a scalar polynomial of degree at most two or a
$2\times 2$ matrix of affine polynomials. In both cases first take
the transpose with the sign of the displacement included. Thus
$P(z)=m(-z)^{\mathsf T}$ for the original tag $m$, and we set
$$
 f(z)=\det P(z).
$$
The scalar case uses the one by one determinant. Let $Q$ be the
symmetric matrix of the homogeneous quadratic part $z^{\mathsf T}Qz$
of $f$, and set $G=\det Q$. In the matrix case write
$P=P_0+z_1P_1+z_2P_2+z_3P_3$. Let $D$ be the determinant with
rows $P_0,P_1,P_2,P_3$ flattened in the order $11,12,21,22$.
The transpose and the three minus signs cancel in $D$.

## Formula and test of equality

Use diagonal scalar triples $a_i=(\lambda_i,b_i,c_i)$ and
$M_{ij}=(x_i-x_j)(y_i-y_j)$ with the two sets of odd ghost variables
of the Wick calculation. Define coefficients by
$$
\begin{array}{c|rr}
 &\alpha & \beta\\ \hline
 P=f & 0 & 8G\\
 P\text{ affine of size two} & -2D & 32G .
\end{array}
$$
**Theorem.** The integrated class is the sum over all set partitions
of the $N$ colors into blocks of size at most three of the product
of the following block values.
$$
 \{i\}\mapsto f(a_i),\qquad
 \{i,j\}\mapsto \alpha\hbar M_{ij},\qquad
 \{i,j,k\}\mapsto \beta\hbar^2 M_{ij}M_{ik}.                 \tag{1}
$$
The value on a triple does not depend on the choice of center.
The products represent ordinary multiplication of the diagonal
coordinates in the relative row of minimum derivative number.

For a matrix tag and its scalar determinant as a second tag the
classical diagonal values agree. At $N=1$ the classes always agree.
At $N=2$ they agree exactly when $D=0$. At $N\ge3$ they agree
exactly when **both** $D=0$ and $G=0$. Indeed the order-one difference
is the sum of single pairs with the remaining singleton factors.
For $D\ne0$ the polynomial $f$ is nonzero, since the four matrices
span the full matrix space. Set all $a_i$ to a common point where
$f$ is nonzero. The coefficient of $x_1y_1$ is then
$-2D(N-1)f(a_1)^{N-2}$ in that difference. With $D=0$, if $G\ne0$
the order-two difference has coefficient
$24G(N-2)f(a_1)^{N-3}$ on $x_1y_1 x_2y_2$ by the same test.
The coefficients have no poles even at coincident scalar values.

For instance take
$$
 P(z)=
 \begin{pmatrix}
 d+z_1&z_2\\
 z_3&d-z_1
 \end{pmatrix},
 \qquad f(z)=d^2-z_1^2-z_2z_3.
$$
Then $D=-2d$, $G=1/4$. A matrix tag with this $P$ has
$(\alpha,\beta)=(4d,8)$, and the scalar presentation has $(0,2)$.
At $d=0$ the two already differ at three colors despite having no
order-one term. These coefficients measure the specified
determinants in quantum cohomology. They introduce no new interaction
at the intersection.

## Component size and covariance

Write $A,B,C$ for the three scalar matrices and evaluate each
entry of $P$ by the completely symmetrized matrix word. In particular
a mixed quadratic $z_i z_j$ gives half the sum of both orderings.
Take the ordinary determinant on the color and auxiliary tensor
product. In the [Wick formula](ghost_period.md#an-exact-linear-functional)
the only off-diagonal pair is
$$
               \langle C_{ij}B_{ji}\rangle
                =w_{ij}=\frac{-2\hbar M_{ij}}{\lambda_i-\lambda_j}.
$$
Each pair gives an unoriented edge. The edges of a nonzero term
form a forest by the exterior difference argument, including
exclusion of repeated edges. For color blocks with no edges between
them we may set all entries connecting different blocks to zero,
since every off-diagonal entry must be paired. The determinant
then factors into the smaller determinants, with the same sign
since row and column permutations are identical.

Consequently the Wick value on any label set is the sum over its
partitions of products of connected values. Here a connected value
uses a single tree on that label set, summed over all trees and
entries. It is a polynomial, by induction subtracting all proper
partitions from the total polynomial given by the
[relative product theorem](ghost_period.md#products-on-this-row).
On $s$ labels the tree uses $s-1$ pairs. Scaling the scalar
coordinates together shows that its remaining scalar degree is
at most
$$
                         2s-3(s-1)=3-s.
$$
Indeed there were at most $2s$ scalar letters in the determinant,
and every pair removes two and introduces one inverse scalar
difference. Thus $s\ge4$ gives zero. A triple uses only highest
degree inputs and has no scalar dependence. A singleton gives
ordinary diagonal evaluation.

We record the covariance used to evaluate the two remaining sizes.
For a linear substitution $z\mapsto Rz$ in the input, the Wick value
is the old one with $a_i\mapsto R a_i$ and
$\hbar\mapsto(\det R)\hbar$. To check this without privileging the
first coordinate, use the
[trace recursion](../../../../notes/reviews/2026-12-13-ghost-period.md#a-recursion-without-denominators).
In a swap of two scalar letters followed by removal of a third,
the coefficient in the three species is alternating, equal to
$+1$ on the cyclic lists $B,C,A$ and their rotations. Transformation
therefore gives a determinant per correction. The purely graded
swaps and the terminal symmetrized traces commute with linear
substitutions. This proves covariance by induction on scalar number.
It holds separately on each connected value by the partition
identity. Translations of all three scalar matrices by constants
simply translate $a_i$ since no difference changes.

## Scalar quadratic

Transposing the color matrices transposes a symmetrized scalar
word. Hence the determinant is unchanged. In the Wick formula this
transposition reverses the sign of every covariance, so every odd
order vanishes. The triple depends only on $Q$ and has weight
$(\det R)^2$ by covariance. Every invertible symmetric matrix over
the complex numbers is congruent to the identity. It thus suffices
to use $A^2+B^2+C^2$, then multiply the result by $G$ and continue
polynomially to singular $Q$.

Set $b_i=c_i=0$. For three labels the coefficient sought uses four
off-diagonal entries and two diagonal $A$'s. The diagonal entries
of $B^2+C^2$ would require a repeated Wick edge, since each uses
a pair of opposite entries of the same species. The surviving
permutation switches labels $i,j$ and fixes $k$, and gives
$$
 -\lambda_k^2
 \left\langle(B_{ik}B_{kj}+C_{ik}C_{kj})
             (B_{jk}B_{ki}+C_{jk}C_{ki})\right\rangle
   =2\lambda_k^2 w_{ik}w_{jk}.
$$
Sum over the three choices of $k$. The exterior product $M_{ik}M_{jk}$
is independent of $k$, and the sum of
$\lambda_k^2/((\lambda_k-\lambda_i)(\lambda_k-\lambda_j))$ is one
by quadratic interpolation. This gives $8\hbar^2 M_{ik}M_{jk}$.

## Affine matrix

Multiplying all $P_j$ on the left and right by fixed invertibles
$U,V$ multiplies the connected value on $s$ labels by
$(\det U\det V)^s$. This agrees with the weights of $D$ and $G$
at sizes two and three, respectively. Indeed the linear map
$H\mapsto UHV$ on four entries has determinant
$(\det U\det V)^2$, and $f$ acquires the factor $\det U\det V$.
Changes of the three normal coordinates multiply $D$ by $\det R$
and $G$ by $(\det R)^2$. Translation changes neither.

For a dense open set of triples $P_1,P_2,P_3$ their span is the
kernel of a trace functional $H\mapsto\operatorname{Tr}(UH)$ with
$U$ invertible. This condition is open by the maximal minors and
holds for a basis of traceless matrices. Left multiplication by
$U$ and a linear substitution reduce the three directions to
$\operatorname{diag}(1,-1),E_{12},E_{21}$. A translation removes
the traceless part of $P_0$. By the transformation laws and
polynomial continuation it suffices to use the example with
constant $d$ above.

For the pair we can use $b_i=c_i=0$ for the calculation provided
we first exclude the linear dependence on $a_i$. That dependence
can arise only when all four entries use the degree-one part of
the tag. At $d=0$ the three coefficient matrices are traceless.
Conjugating their transposes by the two by two alternating matrix
gives the negative of each original matrix. Thus transposing just
the color matrices leaves the determinant unchanged, by taking
a total transpose, the auxiliary conjugation and an overall sign
on an even size. Odd Wick order again vanishes. It follows that
the pair is independent of the $a_i$. The triple was already
constant by the size bound.

Put $p_i=d+\lambda_i$ and $q_i=d-\lambda_i$. In the chosen
specialization the two diagonal blocks of the pencil are diagonal,
with entries $p_i,q_i$, and the remaining blocks are $B,C$.
The only permutations on two labels with one Wick pair exchange
one position from each block. Summing both choices gives
$$
                  (q_i p_j-p_i q_j)w_{ij}=4d\hbar M_{ij}.
$$
For a connected triple with center $k$ the two leaves are each
visited once, with the same auxiliary index for incoming and
outgoing entries because all other slots are diagonal. Each leaf
then uses one transposition with the center in the opposite
auxiliary index. Both center slots must be used. Adding these two
assignments gives
$$
               -(p_iq_j+p_jq_i)w_{ki}w_{kj}
               =2(\lambda_i\lambda_j-d^2)w_{ki}w_{kj}.
$$
As a function of $\lambda_k$ on the three points, the numerator
$\lambda_i\lambda_j-d^2$ agrees with a monic quadratic since
$\lambda_i\lambda_j$ is the sum of pairwise products minus
$\lambda_k$ times the sum of the three variables plus $\lambda_k^2$.
The same interpolation as before gives $8\hbar^2 M_{ik}M_{jk}$.
With $D=-2d$ and $G=1/4$ this proves (1).

## Summing the nonsingleton blocks

There is also an expression with no sum over partitions. Choose
a nonempty subset $S$ of $s$ labels and set
$$
 \Omega_S=\frac{1}{s}\sum_{i<j\text{ in }S} M_{ij}
       =\sum_{i\in S}x_i y_i
        -\frac1s\left(\sum_{i\in S} x_i\right)\left(\sum_{i\in S}y_i\right).
$$
Add to $\prod_i f(a_i)$ the following contribution from each $S$,
where $p,t$ are nonnegative integers.
$$
 \left(\prod_{i\notin S} f(a_i)\right)
 \sum_{2p+3t=s}
   \frac{s(p+t-1)!}{p!\,t!\,2^t}
    \alpha^p\beta^t\,(\hbar\Omega_S)^{p+2t}.                 \tag{2}
$$

To see this, strip off the block constants for $p$ pairs and $t$
triples on $S$. The result has degree $r=p+2t$ in either set of
odd variables. It is invariant under color permutations and
common shifts of each ghost, and $r<s$. Such a polynomial is
determined by its coefficient on a fixed product of $r$ distinct
pairs $x_i y_i$. Indeed two labels carrying only $x$ would change
sign under transposition. The remaining terms other than fully
paired ones have $r-1$ pairs and two distinct labels carrying
$x,y$ separately. Their coefficients are equal when those factors
are placed in that order after the pairs. If all fully paired
coefficients vanish, shift every $x$ by the same new odd variable
and consider its coefficient with the $r-1$ fixed pairs and
the remaining $y$. This is $s-r$ copies of the unpaired coefficient
up to a common sign, forcing zero.

The paired coefficient in $\Omega_S^r$ is $r!(1-r/s)$, by the
displayed difference of two terms and square zero of the second.
In a partition contributing to this coefficient, each block must
use exactly one of the $s-r$ unused labels, taken as its star
center. The paired product then has coefficient one. Choose the
$t$ triple centers among these labels and allocate the $r$ paired
labels, giving $\binom{p+t}{t}r!/2^t$. Dividing by the coefficient
in $\Omega_S^r$ gives precisely (2).

## Exact checks

The [program](mass_period.py) tests the two formulas against the
ordinary determinants on noncommuting matrices. It includes the
canonical pencil, a dense integral pencil, and cases with $D=0$
or $G=0$, for all $1\le N\le5$.
For a forest with $e$ edges, choose on each edge either $C_{ij},B_{ji}$
or $B_{ij},C_{ji}$ and set those entries to a common variable.
Sum with the signs of the choices. An unused edge cancels between
its two choices. A used edge must be crossed equally in both
directions by diagonal conjugation invariance and the forest cut.
Thus the coefficient in degree $2e$ uses each chosen entry exactly
once, as required for Wick contraction. The determinant is even
in the common variable by changing signs on one side of a bipartition
of the forest. The program interpolates in its square, multiplies
the resulting coefficients by the exact covariances and compares
every exterior coefficient. This tests 78,252 pairs of determinant
evaluations. Replay the [record](mass_period.json) in this directory.

~~~sh
python3 -B mass_period.py | cmp - mass_period.json
~~~
