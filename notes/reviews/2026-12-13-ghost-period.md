# Trace multiplication and the sharp contraction order

This checks the [integrated endpoint calculation](../../explore/twisted-holography-N4/annular-handle/perpendicular/ghost_period.md)
and strengthens its excess-zero result. Use the relative full matrix
algebra there. At excess zero its boundaries are an **ideal** in
the invariant polynomial algebra. The quotient, with its ordinary
product, is the algebra of simultaneous permutation invariants on
$N$ copies of three even and two odd coordinates over the formal
coefficient ring. The proof only uses multiplication within this row.

## Wick graph on the colors

Write $W$ for the functional of that calculation and $W(U)$ for
its value on $\operatorname{Tr}U$ when $U$ is a word. Each nonzero
pairing of off-diagonal entries $C_{ij}, B_{ji}$ carries a factor
$$
 w_{ij}=-2\hbar M_{ij}/(\lambda_i-\lambda_j),\qquad
 M_{ij}=(x_i-x_j)(y_i-y_j).
$$
Draw one unoriented edge per pair between colors $i,j$. The graph
is a forest. Indeed around a cycle the signed differences
$x_i-x_j$ sum to zero, killing their exterior product. This also
rules out parallel edges.

For a fixed color summand of a product of traces, each trace
is a closed walk. Removing an edge in a forest separates its
endpoints, so every trace crosses that cut equally often in each
direction. There are exactly two traversals of this edge, one in
each direction. Both must be in the **same trace**. Thus no
surviving pairing connects two traces. Since paired letters are
even, the Wick value of the product equals the ordered product of
the values, with no additional sign. The argument works also if the
diagonal starting color of each trace is fixed separately.

Products of traces span the invariant algebra, including odd
entries by polarized contraction. The checked module theorem below
identifies the kernel of $W$ there with relative boundaries. Thus the
kernel is an ideal. For a canonical lift of an ordinary diagonal
power sum take the completely graded-symmetrized trace with those
letters. To check this, form one even matrix
$$
 Z=aA+bB+cC+uX+vY
$$
with commuting scalar labels $a,b,c$ and two auxiliary odd labels
$u,v$. Off the diagonal the covariance of $Z_{ij}$ with $Z_{ji}$
is $bc(w_{ij}+w_{ji})=0$. Hence every positive-order term in
$W(Z^m)$ vanishes. Extract coefficients with the same ordering
and multinomial normalization as on the diagonal. The lifts
therefore give all diagonal power sums without corrections.
By the trace product argument all their products have the desired
values too. Since these span the permutation invariants, and the
classical reduction lifts by decreasing scalar count, the image is
exactly the polynomial invariant algebra with formal coefficients.
In particular all apparent poles in $\lambda$ cancel on invariants.

## A recursion without denominators

For $[B,C]=BC-CB$ and a scalar and ghost word $T$ there is an
exact identity
$$
\begin{aligned}
 W([B,C]T)=2\hbar\sum_{T=UAV}\big(&
 W(XYU)W(V)+W(U)W(XYV) \\
 &+(-1)^{|U|}[W(YU)W(XV)-W(XU)W(YV)]\big),                    \tag{1}
\end{aligned}
$$
where $|U|$ counts odd letters modulo two. Indeed in the boundary
of $\operatorname{Tr}(\beta_1 T)$ the matching derivative at $A_{ji}$
gives $U_{jj}V_{ii}$. The sum of $M_{ij} U_{jj}V_{ii}$ gives exactly
the four products by multiplicativity with fixed starting colors.
Use the same rule on cyclic rotations of the three scalar species.
Commuting a ghost through any other letter uses the usual graded
sign since those relations are purely classical. Thus the value
of a trace differs from the value of its graded symmetrization by
successive swaps. Each correction in (1) has three fewer scalars,
and the graded symmetrization evaluates on the diagonal. This gives
a finite calculation on arbitrary products, including repeated odd
letters, where the graded symmetrization is zero.

## Maximum order and an all-rank coefficient

For an invariant with $l$ scalar slots independent of $\hbar$, the
degree in $\hbar$ is at most $\min(N-1,\lfloor l/3\rfloor)$.
The forest gives the first bound and the recursion the second.
Both are attained simultaneously. For $1\le r<N$ and $p\ge0$,
$$
 [\hbar^r]W(A^p B^r C^r)
 =2^r\sum_{|S|=r+1} h_{p-r}(\lambda_S)
                     \prod_{j\in S\setminus\{i\}}M_{ij},
 \qquad i\in S\text{ arbitrary}.                            \tag{2}
$$
Here $h_d(\lambda_S)$ is the sum of all monomials of total degree
$d$ in the indicated variables with coefficient one, zero if
$d<0$. The product on the right is the same along any spanning tree
on $S$. After collecting all $x$ factors and all $y$ factors the
two changes from one tree basis of differences to another have
the same determinant $\pm1$. A tree gives an integral basis by
telescoping along its unique paths.

To see (2), every $B$ and $C$ must be paired. The walk of $B$'s
is a path with no repeated edge and hence no repeated vertex. The
$C$'s must retrace it in reverse order. A path $i_0,\ldots,i_r$
gives the coefficient
$$
 2^r\lambda_{i_0}^{p}
 \prod_{j=1}^r\frac{M_{i_{j-1}i_j}}
                         {\lambda_{i_{j-1}}-\lambda_{i_j}} .
$$
At fixed root $i$ sum the denominator reciprocals over all orderings
of the remaining elements of $S$. This gives
$1/\prod_{j\in S\setminus\{i\}}(\lambda_i-\lambda_j)$ by induction,
expanding $1/\prod_{j\ne i}(z-\lambda_j)$ into simple fractions
at the possible second vertices and evaluating at $z=\lambda_i$.
The sum over roots weighted by $\lambda_i^p$ is $h_{p-r}$ by taking
the coefficient of $z^{-p-1}$ in $1/\prod_{j\in S}(z-\lambda_j)$.
For $p=r$, any fixed product of $r$ distinct $x_j y_j$ has coefficient
$2^r(N-r)$, by choosing the remaining color as the star center.
This proves nonvanishing, in particular at $r=N-1$.

## Independent boundary and absolute checks

On raw Taylor coefficients the complement derivative signs on $23,1$
are $-1,+1$. Combining the two orders and the two opposite first jet
moments $1/2,-1/2$ with the trace
$\operatorname{Tr}([E_{ij},[E_{ji},X]]Y)=M_{ij}$
gives $-2M_{ij}$ in the
[jet convention](../../explore/twisted-holography-N4/finiteN_k2/threshold-quantum/qn.py).
The two commutators involving diagonal $A$ then cancel directly
against this contact. Here is a separate verification of the third.
Let $D_{ji}$ act by simultaneous infinitesimal conjugation with
$E_{ji}$ on $B,C$ only. For any scalar entry polynomial $f$,
$$
\begin{aligned}
 \langle[B,C]_{ij} f\rangle
 &= w_{ij}\langle D_{ji} f\rangle &&(i\ne j),\\
 \langle[B,C]_{ii} f\rangle
 &=-2\sum_k w_{ik}\langle f\rangle .
\end{aligned}
$$
For distinct $i,j,k$ the paired term in the first line has the
operator $\partial_{B_{ki}}\partial_{C_{jk}}-
\partial_{C_{ki}}\partial_{B_{jk}}$. Its two prefactors agree by
$w_{ik}w_{kj}=w_{ij}(w_{ik}+w_{kj})$, following from the tree
identity on three colors and a common denominator. At $k=i,j$
the diagonal differences multiply the respective single derivatives,
and all second derivatives have the vanishing factor $w_{ij}^2$.
On the diagonal the only surviving pairing is internal, giving
the second line. Applying this to $f=F_{ji}$ for an equivariant
matrix $F$, conjugation of $F$ contributes
$w_{ij}(F_{ii}-F_{jj})$, cancelling the second line after summation.
The ghost variations vanish by exterior repetition. The remaining
term $-w_{ij}(\lambda_i-\lambda_j)\partial_{A_{ji}}F_{ji}$
cancels the contact. Thus $W$ annihilates every relative boundary.
The trace antisymmetrizer on $N+1$ colors reduces the classical
quotient to ordered products of at most $N$ nonempty traces. Their
distinct-label terms give the signed orbit sums with nonzero
multiplicity after removing repeated odd factors. This verifies
the required independence by highest scalar degree and spanning
by descent in that degree.

For the absolute test one may first average a putative primitive
under simultaneous unitary conjugation **including** the constant
ghost $c$. On these invariants $c^a L_a=-2(c^2)^a\partial_{c^a}$,
so the classical gauge differential acts only on ghost factors as
$-(c^2)^a\partial_{c^a}$. Split that finite exterior complex
equivariantly into cohomology representatives, boundaries and
a complementary subspace mapping isomorphically onto boundaries.
Choose the inverse on boundaries and zero elsewhere as homotopy.
It squares to zero and anticommutes with $q$, which acts only on
the other factors. Cohomology representatives can be chosen
invariant, since the infinitesimal action on the exterior complex
is the anticommutator of differential and insertion up to sign.
The perturbation series of the endpoint calculation is then finite
by ghost count. All terms for ghost-free output beyond $q$ are
positive invariant polynomials in the commuting $F^a$ operators.
Only the one-loop factors on undifferentiated top letters have
excess-zero output. Each trace in those factors gives a cycle of
$M_{ij}$ and vanishes. This proves the absolute independence as
well, without asserting an absolute product theorem.

At the exceptional endpoint $N=3,k=1$, the three tags must each
have degree at least three by the determinant character. At degree
at most four the only row degrees with at most one zero are
$(0,1,1)$ and $(1,1,1)$ up to permutation. In the first case the
bilinear coefficient is constant on equal or distinct pairs of
columns separately and hence symmetric. In the second the
determinant changes sign under a column swap. This verifies the
exclusions, and $4\cdot5\cdot4\cdot (3!)^2=2880$ verifies the
degree-five witness. At $k\ge2$, $3(-6-18)3!=-432$ verifies
the corresponding cubic witness. These tests concern the permitted
relative contacts.

## Exact generating functions for the exceptional tag counts

At $N=3,k=1$ the maximum allowed tag degree is denoted by $P$.
Set $D=P-3$. After the determinant cube the polarized polynomial
has one row for each linear form evaluated on three colors. Column
permutations act simultaneously. Interchanging two input slots
changes the determinant cube sign. Thus the remaining factor is
a permutation-invariant alternating tensor on the space of
three-variable monomials of degree at most $D$. If only homogeneous
tags of degree $P$ are used, take degree exactly $D$. Conversely
the determinant cube restores slot symmetry. Every column-invariant
polynomial is a sum of products of polarized power sums by
subtracting repeated-label terms. The trace lifts above applied
to the scalar linear forms give invariant coefficients. The
saturated endpoint and ghost factors multiply the diagonal
test by $(3!)^2$, with no room for a Wick contraction. This
verifies sufficiency and faithfulness using independent scalar
diagonals and then polarizing each pure power.

Let $a,b,c$ count monomials fixed under the identity, a
transposition, and a three-cycle of columns. They equal
$$
\begin{array}{c|ccc}
 &a&b&c\\\hline
\text{at most }D&
 \binom{D+3}3 &(\lfloor D/2\rfloor+1)(\lceil D/2\rceil+1)&
 \lfloor D/3\rfloor+1\\
\text{exactly }D&
 \binom{D+2}2 &\lfloor D/2\rfloor+1&\mathbf1_{3\mid D}
\end{array}
$$
by equating exponents along column cycles. Taking the third
elementary symmetric function of the eigenvalues and averaging
over the six permutations gives the count
$$
 \frac{a(a-1)(a-2)+3b(b^2-3a+2)+2(c^3-3c^2+2a)}{36}.
$$
For degree bounds $3$ through $8$ this gives
$0,0,17,181,1078,4604$, or $0,0,2,17,69,211$ for homogeneous
tags. Both sequences in $D$ have exact quasiperiod six.

In fact the ordinary generating functions in $z^D$ have reduced
denominators
$(1-z)^{10}(1+z)^5(1+z+z^2)^3$ and
$(1-z)^7(1+z)^3(1+z+z^2)$ respectively. The numerator coefficient
lists in increasing order start with two zeros, followed by
$$
\begin{aligned}
 &(17,147,648,1843,3832,6079,7622,7599,6062,3792,1839,656,163,20,1),\\
 &(2,11,18,18,7,3,1).
\end{aligned}
$$
Indeed the polynomial terms of the count have degrees at most
nine and six. The coefficient of $(-1)^D$ in $b$ is constant,
so that frequency has degree at most four and two in the full
count. Each nonconstant frequency of period three from $c$
has degree at most two and zero. Summing polynomial times
geometric sequences proves the claimed denominator bounds
with numerator degree strictly lower than denominator degree.
Multiplying out those initial coefficients gives the displayed
lists. None vanish at $1,-1$ or a primitive cube root, proving
minimality.

## Exact computations

The [replay](2026-12-13-ghost-period.py) enumerates matrix-entry
walks and all Wick pairings directly, including pairs between traces.
It sets $\lambda_i=i+1$, $b_i=2i^2+1$, $c_i=2-i^3$ for labels
starting at zero and $\hbar=3$, keeping the full exterior algebra.
Across ranks three and four it checks 10,762 words, 4,456 products,
380 symmetrizations and 40 instances of (2). The
[receipt](2026-12-13-ghost-period.json) replays in this directory.

~~~sh
python3 -B 2026-12-13-ghost-period.py | cmp - 2026-12-13-ghost-period.json
~~~
