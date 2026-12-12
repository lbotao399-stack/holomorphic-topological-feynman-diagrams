# Every fourth-order eight-dimensional rooted kernel

This calculation uses the original ordered edges, sources, currents and
normalization of [the kernel conventions](../../../code/htk/CONVENTIONS.md).
The original holomorphic index is retained. The entries in the files specify
integer and rational coefficients of the source vectors; they do not select a
holomorphic subspace.

The sector is the cubic $\mathbb C^{4\vert1}$ supercharge. The existing
[odd-diagonal contraction](../8d-order-three/README.md) removes internal
interaction cycles, leaving the rooted interaction trees considered here.

## 1. The complete graph set

A fourth-order rooted graph on C⁴ has thirteen bulk vertices, seventeen
original edges, four independent cycles and five root spokes. Exactly ten
bulk vertices have degree two and three have degree three. Removing the
root leaves a tree. Suppressing the ten bivalent vertices produces the
following seven chains:

* two chains from the first trivalent vertex to the root;
* two chains from the last trivalent vertex to the root;
* one chain from the middle trivalent vertex to the root;
* the two chains along the path of the three trivalent bulk vertices.

Parallel reduction of the two pairs, series reduction along the two outer
bulk vertices, and parallel reduction of the resulting three chains reduce
every graph to one edge. Thus every graph has a global positive
series–parallel ratio chart. The complete connected-subset sparsity
enumeration in
[the all-order sign check](../8d-order-three/all-orders-sign/verify.py)
gives **63 rooted isomorphism classes**. Their ordered edges and rooted
automorphism orders are explicitly included in both charts.json.gz and
kernels.json; the entry numbers refer to that enumerator, not to a different
catalogue ordering.

The native reduction finds 36 tight plans and 27 other plans. The latter
have five, fifteen, twenty-five or seventy-five terms in their generalized
Laplace expansions. No class is discarded because its chosen source value
is zero.

## 2. Original currents on the complete charts

The ratio variables and source transfers are those of conventions §5.
For a move merging chains from $p$ to $q$, the original resistance and
current formulas are

$$
R_i=\sum_jt_{i,j},\qquad x_{i,j}=\frac{t_{i,j}}{R_i},
\qquad w_i=\frac{t^{\rm red}}{R_i},
\qquad \sum_jx_{i,j}=\sum_iw_i=1,
$$

$$
\widehat m_i=\sum_k\left(\sum_{j>k}x_{i,j}\right)\lambda_{i,k},
\qquad Q_{i,j}=\sum_{k<j}\lambda_{i,k},
$$

$$
\lambda_p^{\rm red}=\lambda_p+\sum_i\widehat m_i,
\qquad
\lambda_q^{\rm red}=\lambda_q+
\sum_{i,k}\left(1-\sum_{j>k}x_{i,j}\right)\lambda_{i,k},
$$

$$
y_{i,j}^{a}=w_i y^{{\rm red},a}-\widehat m_i^{a}+Q_{i,j}^{a}.
\tag{1}
$$

The last line is in the direction $p\to q$; an original edge with the
opposite direction receives its original minus sign. At the last remaining
edge, $t=1$ and $y^a=\lambda_p^{{\rm red},a}$. Forward source transfer
followed by backward use of (1) gives every original $y_e^a$.

In each simplex the first barycentric coordinate is

$$
b_0=1-\sum_{j=1}^{\dim\Delta}b_j.
$$

All seventeen currents are therefore polynomials in the sixteen independent
ratios $\xi$, linear in the thirteen original source vectors. The root
source is exactly $\lambda_{\rm root}=-\sum_{v<\rm root}\lambda_v$.
The coefficient polynomials are multiaffine in the ratios. A ratio enters
only at its own move, while the source transfer and current reconstruction
are linear in every transferred source. Every coefficient is archived in
charts.json.gz: **13,923 polynomials containing 185,377 nonzero monomials**.
Their largest total degree is eight; the exponent of each individual ratio
is at most one.

These statements are checked before assigning holomorphic source components.
With the original incidence matrix and any fundamental cycle matrix, the
archived coefficients obey identically

$$
B^{\mathsf T}y^a=\lambda^a,
\qquad C\,t\,y^a=0.
\tag{2}
$$

The voltage identities are checked after multiplication by the exact common
positive ratio denominator, using the original seventeen resistance
monomials. For positive ratios, the grounded matrix

$$
B^{\mathsf T}t^{-1}B
$$

is invertible. Hence (2) proves that the archived polynomials are the original
Kirchhoff currents for arbitrary sources, not only at the census sources.
There are **11,466 conservation** and **3,276 voltage** polynomial identities.

## 3. Full determinant, with a polynomial sign certificate

Let $c_1,\ldots,c_4$ be the original cotree edges, ordered as in the native
graph. Conventions §2.3 give, in four holomorphic directions,

$$
(-1)^{4\cdot4+\binom42\binom42}=1,
\qquad \sigma_T^4=1.
$$

Consequently the full sixteen-dimensional ratio density is

$$
g(\xi,\lambda)=
\operatorname{orientation}\,
\det\left[
\frac{\partial y_{c_r}^{a}}{\partial\xi_j}
\right]_{(r,a),j},
\qquad r,a=1,2,3,4,\quad j=1,\ldots,16.
\tag{3}
$$

The rows are cycle first, holomorphic index second. The sign

$$
\operatorname{orientation}
=\operatorname{sgn}\det[t;\partial_{\xi_1}t;\ldots;
\partial_{\xi_{16}}t]
$$

is included in every archived chart. It is constant in the positive chart:
each local series and parallel transformation has a nonzero Jacobian of
fixed sign, and their composition gives the displayed determinant.

For computation, choose one original edge on every nonreference chain in
each move. These four edges are a cotree of the original graph, as checked
for every chart. Their oriented currents are the loop variables
$\ell_i^a$ used in the existing block reduction. Immediately after a
move, delete the loop-variable edges of later moves. The remaining graph
is a tree. On the side of $p$ cut off by deleting the newly merged edge,
conservation expresses $y^{{\rm red},a}$ as the sum of the transferred
sources on that side plus a constant signed sum of later loop currents.

Thus the original differential of a selected chain current has the exact
form

$$
d\ell_i^a=
y^{{\rm red},a}\,dw_i+w_i\,dT^{(m),a}
-d\widehat m_i^a+dQ_{i,j}^a
+w_i\sum_{\text{later }\ell}
(\text{oriented cut coefficient})\,d\ell^a.
\tag{4}
$$

Here $T^{(m),a}$, as in the existing block-reduction convention, is the
sum of the transferred sources on the indicated side. Each cut coefficient
is $0$, $1$ or $-1$, determined by the original oriented edge crossing
the cut. Subtract the last term in (4) from the current row. This is a unit
triangular row operation in reverse move order. The determinant stays
unchanged. The remaining rows are exactly the rational rows in
rational_block.py.

The old cotree and the selected cotree are related by an integral
unimodular cycle transformation. Its determinant occurs to the fourth power,
so it contributes $+1$. Reversing a selected current or changing the order
of the four-row cycle blocks also contributes $+1$. Therefore the block
determinant multiplier is **exactly the archived orientation**. No
source-dependent sign fitting is needed for this assertion.

algebra.py verifies every coefficient of (4): all thirteen original
source vectors, every independent ratio differential, and every selected
loop. These are **52,416 polynomial identities**, with the holomorphic
index kept arbitrary. They certify the determinant relation for every
source, including the nongeneric zero-density census assignments.

For a tight move, later differentials have already been removed and its
diagonal block is the local matrix of conventions §5. When the selected
reference chain differs from chain zero, the omitted row is minus the sum
of the other chain rows. This is another unimodular cycle-row change; its
fourth power is $+1$. All **8,424** diagonal-block coefficient identities
with the native local matrices are checked.

## 4. Exact integration of every finite original-current word

For nonnegative exponents in the independent coordinates of one simplex,

$$
\int_{\Delta^m}\prod_{j=1}^{m}\xi_j^{\alpha_j}
\,d\xi_1\cdots d\xi_m
=\frac{\prod_{j=1}^{m}\alpha_j!}
{\left(m+\sum_{j=1}^{m}\alpha_j\right)!}.
\tag{5}
$$

Iterating the elementary beta integral proves (5). It includes the
eliminated barycentric coordinate exactly through
$b_0=1-\sum_j\xi_j$.

For any finite sequence of original edges and original holomorphic indices,
the complete answer is

$$
\begin{aligned}
&\left.
\left(-\frac{\partial}{\partial z_{e_1}^{a_1}}\right)
\cdots
\left(-\frac{\partial}{\partial z_{e_s}^{a_s}}\right)
K_\Gamma(\lambda;z)\right|_{z=0}
\\[2mm]
&=\operatorname{orientation}
\sum_{\alpha_1=0}^{15+s}\cdots\sum_{\alpha_{16}=0}^{15+s}
[\xi_1^{\alpha_1}\cdots\xi_{16}^{\alpha_{16}}]
\left(
\det\left[\frac{\partial y_{c_r}^{a}}{\partial\xi_j}\right]
\prod_{k=1}^{s}y_{e_k}^{a_k}
\right)
\prod_{\text{simplex blocks }b}
\frac{\prod_{j\in b}\alpha_j!}
{\left(|b|+\sum_{j\in b}\alpha_j\right)!}.
\end{aligned}
\tag{6}
$$

The square brackets in (6) mean the indicated polynomial coefficient.
Every polynomial entering them is given completely in charts.json.gz.
There is no remaining Schwinger or scalar-period integral. The displayed
bounds are valid because every current is multiaffine: the $j$-th
Jacobian column has no $\xi_j$, and the other fifteen columns have degree
at most one in $\xi_j$. The inserted word adds at most $s$.

The right-hand side is a polynomial of source degree $16+s$, with rational
coefficients. This proves the formula for arbitrary complex balanced
sources and every finite word. The chart is a product of compact simplex
closures, and its integrand is a polynomial. Absolute convergence therefore
holds before coefficient cancellation, for every such source and word.

The evaluator integrates (6) over the rationals. Tight local factors or
the complete signed Laplace expansion avoid forming the entire determinant.
Each integration cache retains every exponent of the requested word, even
if the bare marginal cancels. The code never replaces an original current
by an unmarked reduced current.

At order four the established native convention is

$$
I_\Gamma=(-1)^{4\cdot5/2}K_\Gamma=K_\Gamma,
\qquad
\kappa_\Gamma=\frac{1}{|\operatorname{Aut}(\Gamma,r)|}.
$$

Thus (6), the archived full graph list and the inherited rooted Wick
operator specify all 63 fourth-order terms with every finite input jet.
The sign is inherited from the separate all-order sign calculation; it is
not additional sign evidence or additional score credit here.

## 5. What has been directly computed

kernels.json contains one complete rational source assignment per graph,
all 63 bare values and all 4,284 original first-current components. All
3,528 integrated vertex conservation equations hold exactly.

direct.py forms the full original cotree-current Jacobian and expands its
determinant, without local chain determinants, block row reduction or the
generalized Laplace expansion. It then integrates the expanded polynomial
by exact successive simplex marginals. Every requested current exponent
is retained. The graph-1 and graph-13 densities have respectively **882,440**
and **178,426** monomials. Their bare values and all 136 first-current
components agree with the factorized calculation. The original census
source of graph 63 gives the zero polynomial in this separate determinant.

The zero values of census entries 41 and 63 arise from their particular
source assignments; they are not identities of the graph kernels.
controls.py uses explicitly archived alternative sources to integrate
both graphs again. It compares their nonzero bare values, all original
first currents, a mixed second current and a repeated third current with
the separate expanded-Jacobian calculation.

These are complete graph-kernel and insertion calculations. They do not
compute a new direct physical-color fourth-order square or identify the
ten-dimensional anomaly as a cohomology class. The broader all-order Ward
consequence continues to have the analytic status recorded in the earlier
all-order sign report.
