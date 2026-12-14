# Finite integration for all two-terminal series-parallel graphs

Consider the [constant pole sector](all-graphs.md) on two
points in $\mathbb C^3$. Start with a directed edge. The two
allowed operations are joining the end of one network to
the start of a second and joining both pairs of corresponding
terminals. Internal vertices of the pieces are disjoint.
There is no bound on the number of operations, endpoint jets,
holomorphic polynomial test degree, or number of holomorphic
derivatives on any propagator.

**Result.** For this family the full uncut unmarked kernels
and the two constant pole contributions have finite evaluations
by integer arithmetic and rational division, after stripping
the Gaussian and edge constants. Moreover every graph
passing the recursion attains the [pole bound](all-graphs.md)
for **each fixed distribution of tangent derivatives**.
In particular in dimension three, for a square with incoming
and outgoing tails and $k$ derivatives on the first edge of
one square branch, an ordered normalized value is
$$
                 \frac{(-1)^{k+1}(k+1)!}
                      {2(k+2)(k+3)\,h^{k+2}} .                 \tag{1}
$$
With only the incoming tail and the unit parabola the
corresponding curvature pole is
$$
                 \frac{(-1)^{k+1}(k+1)!}
                      {(k+3)\,h^{k+3}} .                       \tag{2}
$$
The orders and tests are specified in Section 4.

## 1. What is propagated

Use also the [dimension extension](support.md#5-other-holomorphic-dimensions)
with $H\ge2$ holomorphic coordinates. Orient every edge from
start to end and concatenate the two lists in the order of the
join. Concatenate the internal vertex lists in the same order
and at a series join append the new vertex last. Other orders
are obtained by the usual exterior signs. For the unmarked
network put
$$
 p=(H-1)E-Hn,\qquad q=E-n,\qquad
 \Delta=B-A,\qquad\delta=\bar B-\bar A,\qquad\rho=|\Delta|^2 .
$$
Here $E$ counts edges and $n$ internal vertices. The output
degree at the endpoints is $p$. A piece with $p<0$ or $p>H-1$
gives zero, including inside a larger graph. In the first case
it cannot fill the internal differentials. In the second,
the edge forms on all its vertices depend only on differences
and annihilate their common dilation. The same argument applies
with propagator derivatives, which multiply the forms by scalars.

For $p=0$ we recover the common motion with one tangent mark
by evaluating the mark alone on that motion. Indeed shifting
out the common endpoint differential removes it from every
edge. For $p=1$ the relative motion is obtained by evaluating
the output on the difference of endpoint tangents. These
are exactly the two constant sectors. We first carry out
the calculation for all unmarked pieces, with no curve imposed.

The effective conductance is $c=1/\mathcal R$ in the
[grounded Laplacian notation](all-graphs.md#1-evaluation-before-taking-the-pole).
After integrating the internal variables and all heat ratios
each piece will give
$$
     e^{-c\rho}\,c^{p-1}\,\Lambda(c\delta,d\delta;A,B)\,dc .    \tag{3}
$$
Here $d\delta=d\bar B-d\bar A$ denotes the exterior variables,
and $\Lambda(z,d\delta;A,B)$ is a $p$-form polynomial in the
vector $z$ with holomorphic polynomial coefficients in $A,B$.
It kills insertion of $z$ in the exterior slots. Its nonzero
homogeneous pieces $\Lambda_m$ in $z$ satisfy
$$
                           1\le m\le q+k,
$$
with $k$ the sum of all derivative orders on the propagators
of the piece. Any polynomial test is a finite sum of products
of one polynomial per vertex. Apply the rules term by term.
For a single edge the heat variable is $1/c$. Formula (3)
then uses
$$
 \Lambda(z,d\delta)=
 \left(\prod_{\nu=1}^{k}(-w_\nu\cdot z)\right)
                \iota_z(d\delta^0\wedge\cdots\wedge d\delta^{H-1})
$$
for holomorphic derivative directions $w_\nu$ on the oriented
difference. In particular the measure before inserting the
edge vector is $c^{H-2}dc$ in (3).

## 2. The two integration rules

Use subscripts 1 and 2 for the pieces, and include the sign
$$
                         (-1)^{p_1 H n_2}                       \tag{4}
$$
at either join. This moves the second internal forms before
the first output exterior factors. Use
$\mathrm B(r,s)=(r-1)!(s-1)!/(r+s-1)!$ for positive integers.

**Parallel.** Set $p=p_1+p_2$. Multiply the forms in order,
using the same endpoint symbols for both. For the homogeneous
pieces $m_1,m_2$ include the factor
$$
                  \mathrm B(p_1+m_1,p_2+m_2).                  \tag{5}
$$
Indeed $c_1=c u,c_2=c(1-u)$ have Jacobian $c$ for
$0<u<1$. The conductances add because the two Dirichlet
energies add. The contraction identity is preserved by the
exterior product and $q=q_1+q_2$.

**Series.** Set $p=p_1+p_2-H$ and denote the new internal
vertex by $X$. Use $c_1=c/u,\ c_2=c/(1-u)$ for $0<u<1$.
The two factors in order are now
$$
 \Lambda_1(z+(1-u)\nabla_X,d\bar X;A,X),\qquad
 \Lambda_2(z-u\nabla_X,d\delta-d\bar X;X,B).                    \tag{6}
$$
Take the coefficient of the full ordered $d^H\bar X$ on the
left. Apply all displayed derivatives to the product of
**all** holomorphic coefficients, including the polynomial
at $X$. Evaluate at $X=A+u\Delta$. Finally integrate with
weight
$$
                 u^{H-1-p_1}(1-u)^{H-1-p_2}\,du .               \tag{7}
$$
All powers are nonnegative integers, so this uses just
factorial moments. To see the factors, the new conductance
is $c_1c_2/(c_1+c_2)$ by completing the square. The absolute
Jacobian is $c/[u^2(1-u)^2]$ and the normalized Gaussian
factor is $(u(1-u)/c)^H$. Together these give the power of $c$
in (3) and the measure (7). The centered barred variable
contracts with the holomorphic test by $(c_1+c_2)^{-1}\nabla_X$.
Multiplication by the two incident conductances, with opposing
signs, gives (6). The antiholomorphic variables at the join
are differences relative to the first endpoint, a triangular
change with determinant one.

For the contraction assertion temporarily replace $\nabla_X$
by a free vector $g$. Put $z_1=z+(1-u)g,\ z_2=z-u g$.
Then $u z_1+(1-u)z_2=z$. Moving the internal vertex by
$u z_1$ and the end by $z$ gives the two variations $u z_1$
and $(1-u)z_2$, both annihilated. Taking the top internal
coefficient gives the contraction assertion at the output.
At $z=0$, moving the internal vertex by $g$ alone kills
both factors. At $g=0$ the same holds for motion by $z$.
Thus every nonzero term has at least one power of $z$
and at least one of $g$. In particular the degree in $z$
is at most $m_1+m_2-1$, the required bound since
$q=q_1+q_2-1$.

These manipulations may all be made before any outer heat
integration. At fixed positive heat variables the internal
Gaussians are nondegenerate and integrals of polynomial
sources converge. Change variables on the heat domain by
the binary tree of joins, keeping the exterior sign (4)
separate from the absolute Jacobians. At each stage every
coefficient is a polynomial in the previous ratios multiplied
by nonnegative powers of these ratios and their complements.
For a parallel join this uses $m_i\ge1$ even if $p_i=0$.
The contraction and degree proofs hold before integrating
the ratios. Thus after the Gaussian the integrations are
absolutely convergent for separated endpoints. The final
integral in $c$ gives exactly
$$
              \sum_{m=1}^{q+k}
                  \frac{(p+m-1)!}{\rho^{p+m}}
                             \Lambda_m(\delta,d\delta;A,B).   \tag{8}
$$
Holomorphic endpoint differentiation of this expression is
allowed on any compact set of separated positions. Alternatively
one can include the extra propagator derivatives at the leaves.
This proves finite evaluation, including for endpoints not
yet constrained to a curve.


## 3. Sharpness for each admissible shape

Assume every node in the chosen construction has
$0\le p\le H-1$. Use only tangent derivatives along the
first axis, with arbitrary counts $k_e$. At every internal
vertex choose a signed linear test in a single normal
coordinate. These choices can realize, for the top piece at
$z=e_0$, **any coordinate $p$-form in the normal axes**
times a nonzero signed scalar. The absolute scalar before
the final scale integral is the product of (5) at all parallel
joins evaluated at $m_i=q_i+k_i$, and
$$
                        \mathrm B(H-p_1,H-p_2)
$$
at all series joins.

We give the induction including the equality of magnitudes.
The leaf assertion is immediate. In parallel, partition
the desired axes into disjoint sets of sizes $p_1,p_2$.
For a series join choose a normal axis $s$ outside the $p$
desired ones, possible since $p\le H-2$. Give the two input
forms respective axis sets $I,J$ with
$$
 I\cap J=\{s\}\cup\{\text{desired axes}\},\qquad
 I\cup J=\{1,\ldots,H-1\}.
$$
This is possible since $p_i\ge p+1$, $p_1+p_2=H+p$.
Use $X^s$ at the join. Each piece has exhausted all its
own linear tests. Hence its coefficients are constant
in its endpoints and (6) contributes just the part linear
in $g$ at $g=e_s$. Equivalently the only possible degree
uses one derivative at every series join, and is the top
degree $q+k$.

To fill the internal slots one of the forms must supply
axis zero. By differentiating the identity of contraction
with $z$, the corresponding part of the derivative of a
form $\alpha$ at $e_0$ in direction $e_s$ is
$-d\delta^0\wedge\iota_{e_s}\alpha(e_0)$.
Thus the two choices replace $s$ by zero with coefficients
$-(1-u)$ and $u$, respectively. In either case the other
occurrence of $s$ and all axes in $J\setminus I$ supply
internal slots as needed. More precisely, when zero comes
from the first form, $s$ is internal in the second. When
zero comes from the second form, $s$ is internal in the
first. Exactly the desired axes in the second form remain
external. The two permutations on the internal slots differ
by interchanging $s$ and zero. The number $H-p_1$ of
internal minus signs from the second form is unchanged.
The two magnitudes therefore add to one before integration
in (7). This proves the induction.

Consequently a nonzero unmarked kernel is possible precisely
when every node passes the slot test. At $p=0,1$ choose
respectively the scalar or the form on normal axis one.
Evaluate on the symmetric straight line or unit parabola
as in the [support proof](support.md#4-an-integrated-sum-of-squares).
The exact pole order is $p+q+k$, with the additional magnitude
factor $(p+q+k-1)!$ from (8). In particular every admissible
shape in this family attains the general upper bound.
One may also differentiate with respect to the first
holomorphic coordinate at the first endpoint. Every test
in the construction is exhausted, and only $\rho$ then
varies. Each such derivative raises the order by one and
multiplies the magnitude by the previous order.

## 4. Signed examples in dimension three

Write $[U,V,W]=\det(U,V,W)$ for three columns and
$\omega(z)=\iota_z(d\delta^0\wedge d\delta^1\wedge d\delta^2)$.
For a two-edge path with a linear internal test of gradient
$g$, (6) gives $[g,z,d\delta]$. If there are $k$ first-axis
derivatives on its first edge and the gradient is normal, the
answer acquires $(-z^0)^k$. Take two such paths in parallel,
in order with gradients $e_1,e_2$, and put all $k$ derivatives
on the first path. Their output by (4) and (5) is
$$
          -\frac{(-z^0)^k z^0}{(k+2)(k+3)}\,\omega(z).         \tag{9}
$$
Indeed the two one-forms wedge to $z^0\omega(z)$ and the
first one crosses the internal three-form of the second.
This crossing is responsible for the initial minus sign.
At $k=0$ this equals $1/6$ times the first-coordinate
holomorphic derivative of the corresponding bare
propagator in the oriented endpoint difference.

Add a single incoming edge before the parallel pair at a new
vertex. For (2) choose gradient $e_2$ there. This series
join gives $[e_2,z,d\delta]$ times the scalar of (9). Its
evaluation on the relative variation of the parabola supplies
$[e_2,e_0,e_1]=1$ after removing the two barred powers.
The remaining factor from (8) is $(k+2)!$.
For (1) instead choose gradient $e_1$ there, then add the
outgoing edge at a second vertex with gradient $e_2$.
The resulting three-edge calculation multiplies the scalar
of (9) by $[z,e_1,e_2]/2$, the factor $1/2$ coming from
(7) at the last join. Use a mark along axis zero at the
incoming vertex, and evaluate the common motion on the
unit straight line. The scale factor is $(k+1)!$.
This proves both formulas in the stated orientation.


## 5. Checks

There is a short exhaustive test of the node rule. Each ordered
binary bracketing of $E$ leaves admits precisely one choice
of joins passing $0\le p\le H-1$. Indeed parallel uses
$p=p_1+p_2$ if this sum is below $H$, and series uses
$p=p_1+p_2-H$ otherwise. Starting from the leaves this gives
$p=(-E\bmod H)$, with residue between zero and $H-1$.
Thus the number of valid ordered constructions before identifying
graph isomorphisms is $\binom{2E-2}{E-1}/E$ by the binary tree
recursion.

The [check](series.py) visits all bracketings with two to six
leaves, each with two derivative choices, in each dimension
two through five. At nonconstant rational heat ratios it compares
the predicted signed density, including the Jacobians, to the
full exterior determinant using the inverse internal Laplacian.
It extracts the product of the linear tests by inclusion and
exclusion on their supports. This suffices because the total
normal degree is the number of these tests. All 512 comparisons
are exact. It also checks the signed square examples (1) and
(2) through $k=16$ in the [record](series.json).

~~~sh
python3 -B series.py | cmp - series.json
~~~
