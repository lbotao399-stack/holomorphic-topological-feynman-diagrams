# Exact rank of the pole response to arbitrary derivative directions

Fix a graph and, on each edge $e$, a number $k_e$ of holomorphic
derivatives of its oriented argument. Use the angular kernel, marked
common motion $d=0$ or relative curvature $d=1$, and constant in
the upper resistance of [the support theorem](../../explore/line-defects/curve-chain/support.md).
In dimension $H\ge2$, write $q=\ell+1$ for one plus the loop
number, $E=Hq-d$ for the number of edges and $n=(H-1)q-d$ for
the number of integrated vertices.

Allow arbitrary linear combinations of the **coordinate choices**
of these derivatives. Map a combination to all its integrated pole
coefficients as linear functionals of polynomial tests. Use the line
or parabola in the support theorem at midpoint zero. To use a different
direction, transform that entire experiment by a real orthogonal
rotation, rotating the test coordinates as well. The derivative
combination itself is kept in the original frame.

Define $b(k)=\binom{k+H-1}{H-1}$ for $k\ge0$, zero for $k<0$.
The following ranks are over the reals or the complex numbers.

* If the support inequalities fail, the rank is zero.
* For common motion on a line satisfying those inequalities, the
  rank is $\prod_e b(k_e)$.
* For relative motion on parabolas satisfying those inequalities,
  let $K$ be the unique inclusion-minimal connected edge set through
  both endpoints saturating the stronger inequality. Take $s\ge1$
  distinct unoriented tangent lines, with any orthogonal unit normal
  chosen at each. The rank is exactly
  $$
      \boxed{\displaystyle\prod_e b(k_e)
       -\prod_{e\notin K} b(k_e)\prod_{e\in K} b(k_e-s)}.
  $$

Thus $1+\min_{e\in K}k_e$ tangent lines are necessary and sufficient
for complete recovery in the relative case. Already one suffices when
a single edge of $K$ has no derivatives. This rank concerns a fixed
list $(k_e)$. Different lists have different scalar powers of the
resistances in the integral.

## Reduction to an elementary polynomial kernel

Write a choice of derivatives as a polynomial $P$ in $H$ variables per
edge, homogeneous of degree $k_e$ in that block. For the incidence $D$
use the head-positive convention and place the endpoint vectors at
$\mp e_0/2$ on the first axis. Let $N(x)$ be the unsigned determinant
of [the support proof](../../explore/line-defects/curve-chain/support.md#1-the-test)
without extra derivatives. It is nonzero under the support inequalities.
I claim the integrated data vanish precisely when
$$
                         P(-Dx)=0
$$
as a polynomial in the unrestricted internal coordinates. Necessity
here means that vanishing of all tested poles forces this polynomial
identity.

Indeed the factor before Gaussian integration is $N(x)P(-Dx)$ on
barred positions, divided by $\prod t_e^{1+k_e}$ after the common
Gaussian normalization. Subtract the common normal offset of the
two endpoints from **all** barred positions first. Thus actual
barred endpoints differ by $\bar h e_0$. Vanishing on the slice of
unit separation suffices by homogeneity. If a support inequality
fails, the exterior product is identically zero independently of $P$.

Conversely suppose $P(-Dx)$ is nonzero on that slice and decompose
by the total number of normal factors. Take its least nonvanishing
part of normal degree $r$. Multiply it by $N$ and call the product
$M$. Its normal degree is $n+r$. Use as holomorphic test this same
polynomial with conjugated coefficients, compensating in even
dimensions for the ordering sign $(-1)^{(H-1)E(E-1)/2}$. Higher
normal degrees of the operator kill the test. All the normal factors
of $M$ are differentiated, so the holomorphic test is independent
of the common normal translation in this calculation.

Let $k=\sum k_e$. The internal tangent degree $j$ in the test is
at most $q+k-r-1$. The last unit saved comes from the dilation
identity for the determinant, which vanishes when both endpoint
vectors are set to zero. In a term with $m$ occurrences of the
endpoint difference, the operator takes $q+k-r-m$ tangent
derivatives and $n+r$ normal ones. The radial integration contributes
$\bar h^{m+d}/|h|^{2(m+d)}$, giving precisely
$$
                           h^{j-q-k+r-d}
$$
after evaluating the remaining tangent polynomial. Every exponent
is negative. The support proof of convergence applies to every such
term after collecting the determinant. Each extra edge derivative
introduces a component of the same bounded current or grounded
response, with the same common inverse scale on an endpoint factor.
At every proper saturated face the undifferentiated exterior
determinant still vanishes by contracted dilation.

At $h=1$ the sum over these finitely many coefficients is therefore
the integral in equation (4) of the support theorem with $U^{-H}$
and with the Hermitian version of its derivative pairing applied to
$M$. It is strictly positive. At any fixed positive times the
Gaussian covariance is positive definite, and the finite Taylor
expansion of a nonzero polynomial at the mean cannot vanish at
every order. This proves the claim.

## The only equation on edge directions

For nonzero differences consider the lines $[(Dx)_e]$ through the
origin that they determine. The map from internal positions to the
product of these projective spaces has differential given by
$D_I\otimes 1_H$ modulo the separate edge lines. Here $I$ denotes
the internal columns. Its generic rank is $Hn$ by the nonzero
determinant $N$. In common motion this equals $(H-1)E$, so
the image contains an open set and the kernel just found is zero.

For relative motion the dimension is one less than $(H-1)E$.
Over the complex numbers, allow in addition independent nonzero
scalings of all the differences and take the closure in affine
edge coordinates $Y$. This gives an irreducible hypersurface.
Indeed the domain is irreducible, the differential has rank
$Hn+E=HE-1$ and this is the dimension of the domain. Its ideal
is generated by a single irreducible polynomial $f$, by unique
factorization. These arguments also apply to the original real
tests since a polynomial identity on all real configurations is an
identity on the complexification.

On any connected set $S$ through both endpoints with $v$ incident
vertices and
$$
                      (H-1)|S|=H(v-2)+1
$$
form the determinant
$$
  R_S(Y;u)=\det\left[
      \operatorname{diag}_{e\in S}(Y_e),\
      D_{S,I(S)}\otimes 1_H,\
      D_{S,B}\otimes u\right],
$$
where the first block has one column vector on the $H$ rows of each
edge and $I(S)$ denotes the internal vertices of $S$.
This is linear in the endpoint direction $u$ and separately linear
in each $Y_e$. At a genuine configuration of direction $u$ the
columns are dependent by the incidence relation. It is a nonzero
polynomial for each nonzero $u$. Indeed $S$ itself meets the support
conditions. Its nonzero determinant with last direction $e_1$ and
arbitrary first block remains nonzero after rotating all vector slots
to carry $e_1$ to $u$ and scaling if necessary. This argument for
nonzero real directions also works over the complex numbers by an
invertible linear transformation. For $u=e_0$, the polynomial $f$
therefore divides every $R_S$ and uses only their common edges.

To see the converse, the direction map on a subset containing
**no** such saturated set is dominant. Use $H-1$ copies of the
space of coordinate differences on each retained edge and $H-1$
copies for an auxiliary endpoint edge. In each connected component
the available dimension $H(v-1)$ exceeds every nonempty sublist size.
For an endpoint path this uses $(H-1)|S|\le H(v-2)$, and for
an auxiliary edge joining different components the added dimension
is $H$. The [linear selection argument](../../explore/line-defects/curve-chain/support.md#2-why-the-determinant-is-nonzero)
therefore supplies independent rows annihilated by a configuration
with all retained differences and the endpoint difference nonzero.
Normalize the endpoints by translation and an invertible linear
change. Restricting the real-edge rows to internal variations keeps
them independent. Indeed a combination supported on the two
endpoints must be a functional of their difference, and must kill
that difference. It is therefore in the span of the auxiliary
rows. This proves the claimed full differential rank.

It follows that the edges used by $f$ contain a saturated set,
while they belong to every saturated set. This proves the asserted
uniqueness of $K$. Since $R_K$ is separately linear and $f$ uses
every edge there, $R_K$ itself generates the ideal. The same argument
in any rotated frame gives $R_K(Y;u)$ as generator. Distinct tangent
lines give nonassociate irreducibles since the map from $u$ to this
polynomial is linear with zero kernel. Joint vanishing is precisely
divisibility by their product. Counting the remaining multihomogeneous
monomials proves the rank formula.

## Independent checks of the original support and limits

The two-edge path in dimension three with relative motion provides
an integrated test of the rank at positive orders. Set
$t_1=uT,t_2=(1-u)T$. The two vectors inserted by Gaussian
integration are
$$
     \bar h e_0/T+(1-u)\nabla,\qquad
     \bar h e_0/T-u\nabla .
$$
The exterior product on the moving parabola supplies
$\bar h^2\partial_2/T$ and the remaining measure is
$T^{-2}e^{-|h|^2/T}dT\,du$. Thus the bare test $X^2$,
meaning the second normal coordinate, gives exactly $h^{-2}$.
This checks the sign of the first curvature pole. It also agrees
with the normalization of the sharp parallel families, since
each additional unmarked length-three path has one unit tangent
factor, a two-simplex of volume $1/2$, and radial factor $1/h$.
An extra tangent mark evaluated on the common motion contributes
one. Differentiating the resulting negative powers of the separation
at the first endpoint gives the rising factors in the general
graph calculation.

For the [replay](2026-12-14-curve-chain.py) take any two derivative
multiindices on that two-edge path. Each normal derivative
acts on the test together with the additional $\partial_2$.
If $a,b$ count tangent derivatives and $i,j$ are the numbers taken
on the polynomial from the respective edges, the radial multiplier
is $(1+a+b-i-j)!$ at $h=1$. The remaining moment is the ordinary
integral of $(1-u)^A u^B (u-1/2)^C$, where $A,B$ count all
derivatives hitting the test on the respective edges, excluding the
single additional derivative. The remaining internal tangent degree
is $C$. The code takes all test powers through $a+b$ where needed
and clears the common denominators. The rank of the resulting
integer matrix is computed for the 25 ordered edge profiles
through order four on each edge. Rational rotations use the
half-angle parameters $0,1,\ldots,s-1$. For profile $(4,4)$ the
ranks on one through five lines are $125,189,216,224,225$.

Separately, the code counts induced vertex subsets on connected
simple graphs in the graph atlas through seven vertices in
dimensions two through six, marking every pair of endpoints.
For fixed incident vertices the induced subgraph gives the
strongest count. For disconnected induced subgraphs the
component inequalities imply the same bound by summation.
There are 2,741 passing marked presentations, counting each
endpoint choice, with 1,603 proper minimal saturated sets.
In each, the direct modular differential ranks pass, including
18,892 tests deleting one edge in relative motion. Deletion of
an edge of $K$ must leave a dominant map, while any other deletion
retains one equation. In the [output](2026-12-14-curve-chain.json)
the census columns are dimension, motion type, internal vertices,
edges, size of $K$ (zero for common motion), and multiplicity.

~~~sh
python3 -B 2026-12-14-curve-chain.py | cmp - 2026-12-14-curve-chain.json
~~~
