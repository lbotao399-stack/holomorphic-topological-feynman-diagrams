# Independent check of Wilson power dependence and color rank

[Degree theorem](../../explore/line-defects/4d-cs-crossing/chambers/degree.md) ·
[Color rank](../../explore/line-defects/4d-cs-crossing/chambers/color-rank.md) ·
[Independent computation](2026-12-13-Wilson-degrees.py) ·
[Receipt](2026-12-13-Wilson-degrees.json)

Both proofs pass. At order $2k$ the signed-power connection has $k^2$
remaining polynomial coefficients after the leading term. The
alternating matrix colors of the $(2k+1)$-vertex path span all
$k^2+1$ allowed directions before integration. This result leaves open
independence of the individual scalar integrals, a finite scalar basis
outside the established families and extension to other defects.

## Degree and sample determinant

Use $n=N$ on the symmetric power and $n=-N$ on the exterior power,
$A=m^2+(m-1)n$. With $d$ occupied slots, the matrix-element test
costs degree $d-1$ in $m$ after division by its bracket. Closing the
two tests gives $h_0+3-d-2g$ index circles at undeformed order $h_0$
and genus $g$. At least two are fixed by distinct test labels.
The total degree is at most $h_0-2g$, compatible with multiplication
by every lower insertion. On polynomial functions the Weyl
automorphism exchanges $x_i,\partial_i$ with $\partial_i,-x_i$,
so the Euler degree becomes $-N-m$. The induced negative transpose
preserves brackets and pairings. For the exterior calculation a
tensor permutation with $c$ cycles gives circle parity $c$ on both
the closed numerator and the bracket normalization. Thus replacing
$N$ by $-N$ gives exactly the exterior signs after division.

At formal rank zero the two-label involution leaves one diagonal
Wilson attachment per vertex and forces a path. The same reduction
follows using the invariant supertrace on one even and one odd index.
The only nonzero cubic tensors have one diagonal generator $E_{11}$
and two opposite off-diagonal generators in the basis
$I,E_{11},E_{12},E_{21}$. The inverse form pairs $E_{11}$ only
with $I$, which cannot enter another bracket. The fixed even tensor
therefore receives $m$ at each Wilson slot. To check the two test
orders, attach odd scalars $\xi,\eta$ to the odd matrices. The
nonzero test traces are both $-\xi\eta$, since the products are
$-E_{11}\xi\eta$ and $E_{22}\xi\eta$. This same factor cancels in
the bracket normalization. The [path integral](../../explore/line-defects/4d-cs-crossing/chambers/path-ward.md)
on the split $(1,2k-1)$ independently gives the leading coefficient
$1/(2^{2k}(2k+1)!)$, in agreement with the midpoint shifts in the
crossing calculation.

Here is a product formula for the absolute sampling determinant.
For $1\le r\le k$ set $N=2r$ in its factor and put
$\Delta_r=\prod_{s=r+1}^k(N^2-4s^2)$ and
$u_i^\pm=(i-1)(i+1\pm N)$. The answer is
$$
 \prod_{r=1}^k\left|
 N^2(2N^3)^{r-1}\Delta_r^{2r-1}
 \prod_{\pm}\prod_{1\le i<j\le r}(u_j^\pm-u_i^\pm)
 \right|.
$$
Indeed take the new columns
$n^2(A-1)^j\prod_{s>r}(n^2-4s^2)$ for $0\le j<r$ and
$n(A-1)^j\prod_{s>r}(n^2-4s^2)$ for $1\le j<r$.
The basis change has determinant of absolute value one by
triangularity. Ordering ranks downward gives triangular blocks.
Subtract the $m=1$ row at that rank from its other rows and
separate the two signs for each positive power of $A-1$.
Each separation costs $2N^3$ and the remaining determinants are
Vandermonde determinants with first node zero. The formula agrees
with all six exact sample determinants through order twelve.

## Independent natural-order computation

Let $b_v$ be the alternating scalar of the natural order. For
$U=\operatorname{Sym}^m\mathbb C^N$ take the split Casimir
$T=\sum_{ij}\operatorname{ad}(E_{ij})\otimes\rho(E_{ji})$ on
$\operatorname{End}(\mathbb C^N)\otimes U$. Then
$$
 b_v=\frac{\operatorname{Tr} T^{v+1}}{\operatorname{Tr}T^2}.
$$
Indeed the path matrix contraction is minus the pairing of $X$
with the successive adjoint operators applied to $Y$ in word order.
Close the tests against one represented bracket. The antisymmetric
trace pairing of its adjoint operator supplies the same minus sign
in numerator and denominator. The closing operator also kills the
symmetric part in the two tests.

For a matrix $F$ of degree-$m$ polynomials write
$$
 (PF)_{ij}=\partial_i\sum_s x_s F_{sj},\qquad
 (QF)_{ij}=x_j\sum_s\partial_s F_{is}.
$$
Then $T=P-Q-1$, $P^2=(m+1)P$, $Q^2=(N+m-1)Q$.
The span of $I f$ and $(x_j\partial_i f)_{ij}$ for $f\in U$
is invariant, of dimension $2\dim U$. The two summands intersect
trivially by their off-diagonal entries. On it the eigenvalues of
$T$ are $0,-N$, each with multiplicity $\dim U$. Both mixed
products $PQ,QP$ land in that span by the product rule.
The full ranks of $P,Q$ are $N d_{m+1},N d_{m-1}$, respectively,
where $d_j=\binom{N+j-1}{j}$, by the gradient and multiplication
maps. Each rank on the invariant span is $d_m$. Thus on the quotient
the eigenvalues $m,-N-m,-1$ have multiplicities
$$
 N d_{m+1}-d_m,\qquad N d_{m-1}-d_m,\qquad
 N^2 d_m-N(d_{m+1}+d_{m-1}).
$$
This yields $\operatorname{Tr}T^2/d_m=2(N-1)m(N+m)$ and, by
continuation for $v\ge2$,
$$
 b_v(N,0)=\frac{(-1)^{v+1}
 [N^{v+1}-(v+1)(N-1)N^{v-1}+N(N-2)]}{2(N-1)^2},
 \qquad b_v(0,m)=\frac{1+(-1)^{v+1}}2m^{v-1}.
$$
The first specialization sets $m=0$. For $v\ge4$ replacing
$A=-N$ there by $A=0$ leaves the linear coefficient unchanged
because the second specialization has no term linear in $A$.

Swapping the first two slots forms a commutator on the line.
Jacobi replaces the two adjoint factors by half their commutator.
The dual sum of the two commutators is
$2I\otimes I-2N\sum E_{ij}\otimes E_{ji}$, so the difference is
$-N b_{v-1}$. At odd $v\ge5$ the natural scalar has linear
coefficient $-1$ at $A=0$, and this difference starts at $-N^2$.
These recover exactly the two directions missed by the products
with $A$ and $N^2$. In the product step the inserted path occupies
consecutive Wilson slots. Alternating its two inputs gives a
represented bracket, so replacing the original vertex preserves
operator order and realizes the product in the path span.

The script enumerates nested matrix-unit commutators directly,
identifies free labels by their order of first appearance and acts
on actual monomials with $x_i\partial_j$. The resulting polynomial
checks give 486 trace comparisons and independent ranks $2,5,10$
on the explicit three-, five- and seven-vertex words in the receipt.

~~~sh
python3 -B 2026-12-13-Wilson-degrees.py | cmp - 2026-12-13-Wilson-degrees.json
~~~
