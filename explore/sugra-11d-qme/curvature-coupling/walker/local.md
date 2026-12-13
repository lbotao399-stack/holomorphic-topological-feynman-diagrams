# A flat transfer criterion using local Euler derivatives

One need not construct a map **on a compact manifold** for the
[three-metric argument](boundaries.md). The compact spaces can be
used purely as tests of flat jet identities. This also fixes the
linear metric conversion and its nonlinear extension on the test
fields.

## Theorem

Use a local map from the flat twisted fields to the minimal physical
Batalin–Vilkovisky fields and antifields at tree level. The following
are sufficient conditions.

* The map intertwines the classical differentials, sends the origin
  to flat space with the parallel pure spinor ghost, and respects the
  [combined mass and diagonal rotation](../even-weights/engineering.md).
  It is translation invariant and $SU(5)$ equivariant. Use differential
  polynomials at each arity, without extra charged or dimensionful
  constants. A field-dependent change of spin frame acts also on the
  spinor variables. Use the minimal metric coordinates as in the
  [cubic test](cubic.md). In particular the gravitino equation for the
  symmetry at zero fermion, zero flux and zero antifields is the
  covariant derivative of the supersymmetry ghost. See
  [Haupt, Lukas and Stelle, (2.5)–(2.8)](https://arxiv.org/pdf/0810.2685#page=7)
  and [Michishita, (2.7)–(2.9), (3.18), (5.1)](https://arxiv.org/pdf/1606.08171).
* The algebraic linear part on symmetric metric inputs is nonzero
  in the physical metric. On the elliptic three-form polarization
  $dz^5\wedge dy_5\wedge dt$ it leaves the metric fixed and the
  physical three-form is $a$ times this polarization, $a\ne0$.
  These are assumptions on two flat linear maps, without a prescribed
  metric scale.
* The physical first correction is a classical local cocycle of mass
  eight after stripping $\beta$. Its bosonic part has the explicit
  Chern–Simons term and the covariant completion of the
  [metric theorem](README.md). Its Euler derivative in the gravitino
  antifield at zero flux, potential, fermions and antifields and a
  parallel spinor ghost is a **natural tensor** of this background.
  In particular it may involve derivatives of curvature. No assumption
  is made on its numerical coefficients.
* Compare by substitution of the local tree map, optionally including
  a first-order change of that map. In the latter case assume the
  changed action coefficient is a cocycle in the same flat component
  problem. The order-$\beta$ map coefficient has the same symmetries
  and six additional units of mass. Use the same top-form convention
  on both sides.

Then the coefficient of the unit fourth Chern class in the resulting
flat component cohomology, after stripping the common physical action
factor $1/(2\kappa_{11}^2)$, is
$$
                         a\beta/24.
$$
Together with the [primitive cubic comparison](cubic.md) this suffices
for the [phase ratio](calibration.md) if the actions also agree at the
tested classical cubic. All hypotheses refer to flat maps or to
the structure of the physical correction. We do not prove existence
of such an interacting map or a supersymmetric completion here.

## 1. Restricting the tree map

Use $z,y,t$ as in the [compact proof](compact.md), first just as
independent jet variables. Take the only vector component to be
$X^{ij}dy_j$ with $X^{ij}=X^{ji}$, zero fifth row and column, no
dependence on the fifth or real coordinates, and
$\partial_{z^i}X^{ij}=0$. Take the only potential to be
$c\,dz^5\wedge dy_5\wedge dt$. The amplitude $c$ will be
used through first order. It is a scalar function of all the
coordinates. Both fields have mass zero, with charges four and
zero respectively. Write $V$ for the holomorphic tangent. The
elliptic polarization is a rank-one endomorphism onto the last
summand of $V$. Its product with the symmetric matrix on either
index vanishes.

Every physical output of mass zero is algebraic on these inputs.
The metric has maximum charge four. A term linear in the symmetric
field can only occupy its two antiholomorphic indices. At order
$cX$ the only extra nonzero operation is multiplication by the
trace of the elliptic endomorphism. The other operations contract
this endomorphism into the symmetric matrix. These lists follow
by pairing upper and lower indices, since the net counts agree.
A physical three-form has maximum charge six. Its charge-four
part consists of two antiholomorphic and one real leg. Antisymmetry
kills the same list of candidates. Thus the three-form is exactly
$a c\,dz^5\wedge dy_5\wedge dt$ to the order in use.

Consequently for a scalar $b(c)$ affine in $c$ the metric is
$$
 2 dz^i dy_i - 2 b(c) X^{ij}dy_i dy_j+dt^2\pmod{c^2},
 \qquad b(0)\ne 0.
$$
Use the spin frame with null coframe $dz^i-b(c)X^{ij}dy_j,dy_i$.
In this frame the ghost has charge $2j$ on $\Lambda^j V$.
It is a scalar multiple of the exterior vacuum. Indeed the only
positive degrees possible are two and four. The totally
antisymmetric output kills a symmetric pair, also after inserting
the elliptic endomorphism, which either traces or kills the term.
At $X=0$ even the linear term in $c$ has degree zero.

The other ghosts have negative mass. The gravitino has half-integral
mass, as do the ordinary bosonic antifields. For all ghost antifields
of integer mass $m$ the maximum charge is strictly below $-2m$
by the [charge table](compact.md#why-no-minimal-antifields-contribute).
They are absent even with arbitrary derivatives of $c$.
The remaining gravitino antifield has mass one and maximum charge
two. At this maximum its tensor type is $V$ times a determinant
line. A term with one symmetric field thus needs a holomorphic
derivative. A derivative on that field forces a divergence, an
elliptic index on the field, or a derivative in the elliptic direction.
All vanish identically. With two or more fields the minimum charge
is six. With no such fields and constant $c$ there is no derivative.

In particular this antifield vanishes on the **whole** zero-amplitude
background, as do all its derivatives. Its first variation in a
general amplitude can only be
$$
                      A(dc)+A_1(X,dc)
$$
with constant equivariant coefficients and the fixed elliptic
polarization implicit. The second term is linear in the symmetric
field. This retains all the allowed mixing of the
[linear test](../../../../notes/reviews/2026-12-13-walker.md#what-the-bosonic-comparison-fixes).

## 2. Integrability fixes the metric coefficient

Take constant $c$ and impose commutation of the source horizontal
fields $\partial_{y_j}+X^{ij}\partial_{z^i}$. All source equations
then hold as in the [compact calculation](compact.md#from-kähler-coordinates-to-an-integrable-walker-field).
A tree morphism takes this solution to a physical solution.
At zero flux the gravitino equation says that the nonzero vacuum
spinor with its scalar multiplier is parallel. Its Clifford
annihilator is therefore a parallel distribution. In the above
null coframe the annihilator consists of the span of
$$
             \partial_{y_j}+b(c)X^{ij}\partial_{z^i}.
$$
This uses precisely the convention that antiholomorphic vectors
annihilate the scalar spinor. Torsion freedom implies involutivity.
The commutators have no horizontal components, so they vanish.
All of this holds to first order in a constant amplitude.

To force the coefficient use two independent formal parameters $u,v$
and just the entries
$$
              X^{11}=u,\qquad X^{22}=v(z^1-u y_1).
$$
Divergence is zero. The derivative $-uv$ and the bracket $uv$
cancel. After scaling the two entries, the commutator coefficient
is $uv(b(c)^2-b(c))$. Thus $b(0)=1$ and $b'(0)=0$.
The linear metric conversion and its possible trace mixing are
fixed without assuming a compact lift. Since this output is algebraic
the same conclusion holds for variable $c$.

## 3. Computing the first correction at chart centers

The substituted physical cocycle is closed by the tree morphism.
Use [the component classification](../even-weights/engineering.md)
and take the Euler derivative at $c=0$ against an arbitrary
compactly supported variation of $c$. Evaluate its coefficient
at a point in a [normal product chart](boundaries.md#normal-charts).
There $X$ and all its first derivatives vanish. These are local
operations on jets. Formal dependence on undifferentiated fields
causes no convergence problem. At the center only factors with
at least two holomorphic derivatives survive, and the total derivative
budget in the scalar coefficient is eight.

At zero antifields and fermions the physical correction does not
depend on the positive ghosts, by the original physical ghost
number. The metric does not vary. Thus the bosonic contribution
to this Euler coefficient is exactly the unit current multiplied
by $a\beta/24$, by the [covariant response](README.md).
For the remaining variation first take the physical Euler derivative
in the gravitino antifield. This includes terms with differentiated
antifields. Denote it, on the background and with the volume stripped,
by $L$. All terms containing at least two antifield factors give zero.
By integration by parts in the amplitude, the only additional scalar
at the center is
$$
                    -\operatorname{div}(A^{\mathsf T}L).
$$
Indeed $A_1$ and its first jet vanish there. The differential of the
chosen null frame vanishes there as well. Consequently ordinary
derivatives equal covariant derivatives at this point.

There is an intrinsic interpretation of the displayed divergence
on each compact test. At a normal center the constant tensor $A$ uses
the flat $SU(5)$ structure, the real leg and the fixed elliptic
polarization. These data are parallel on the product. They define a
parallel tensor with the indicated values at all centers. The
physical background in these frames is exactly the Ricci-flat
product with its parallel vacuum spinor. The assumed naturality of
$L$ makes the resulting vector a single globally defined vector,
even though the original substituted expression need not be global
away from the centers. Its divergence integrates to zero. In
particular we have used no discarded chart-dependent primitive
for the physical correction.

## 4. Changes of the comparison at the first correction order

Write $T_0$ for the tree map, $T_1$ for its first change and
$Q$ for the source differential. The extra first-order term is the
derivative of the physical tree action at $T_0$ in direction $T_1$.
Using its Batalin–Vilkovisky pairing $\omega$, the tree morphism
identity writes this as
$$
                     \omega(DT_0 Q,T_1)
$$
up to the common action convention. Here the derivative $DT_0$
is a local differential operator and the pairing includes integration.
On the zero-amplitude solution $Q=0$. Varying leaves only
$\omega(DT_0\,\delta Q,T_1)$, even for a field-dependent pairing.
The [linearized strict equations](boundaries.md#linearizing-the-tree-boundary)
give just $H_j c$ in the indicated potential component. Moving all
derivatives in $DT_0$ off this component leaves a sum of
$P^j H_j c$, where $P^j$ has mass seven. This follows also by
subtracting the one derivative in $H_j c$ from the mass-eight
integrand. No exactness assumption on the change of map is required.

The [normal-coordinate calculation](boundaries.md#why-mixed-products-vanish)
therefore applies both to this variation and to any component boundary
on the classified side. At the center only pure surface terms with
scale powers $r^8,r^{-8}$ remain. Pair the local scalar equality with
the product volume and use the three scales $1,2,1/2$ with coefficients
$65537/65025,-256/65025,-256/65025$. All such terms cancel pointwise
in this combination. Only the intrinsic divergence and the unit
current are left. The former integrates to zero, and the latter
has [nonzero integral](compact.md#from-kähler-coordinates-to-an-integrable-walker-field).
This proves the claimed coefficient. The argument requires neither
a global $T_0$ nor global definitions of $P^j$ or $T_1$.

[Exact replay](local.py) · [Receipt](local.json)

~~~sh
python -B local.py | cmp - local.json
~~~
