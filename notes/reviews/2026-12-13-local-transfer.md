# Audit of the local tree comparison

For the [local transfer test](../../explore/sugra-11d-qme/curvature-coupling/walker/local.md)
I use the minimal metric and spinor content and gradings of the
[compact](2026-12-13-compact-boundary.md) and
[cubic](2026-12-13-compact-cubic.md) reviews. The source input
is the four complex surface directions of a Walker solution,
with zero fifth row and column, together with the scalar multiple
$c$ of the elliptic potential. The following checks are local.
The metric is expanded in the spin frame of the flat null splitting.

## Algebraic outputs and the metric

The metric letter has charge four and the elliptic letter charge
zero, both of mass zero. Thus the mass-zero outputs of the tree map
are algebraic in these two letters. The coefficient of the symmetric
surface tensor in the metric is scalar. On the first four directions
the elliptic matrix can enter through traces, or can contract into
a fifth direction, which annihilates the surface tensor.
At charge four the alternating two-index output in a three-form
with real leg is impossible by symmetry. At charge zero the
tested flat conversion fixes the mixed three-form and metric
response.

The constant part of the spinor ghost has exterior degree zero.
Terms linear and quadratic in the symmetric letter would have
to land in exterior degrees two and four. The first would require
antisymmetrizing a symmetric pair. For the second, the two possible
Schur shapes are $(4)$ and $(2,2)$, neither of which gives the
four-index alternation. Equivalently on the surface four-space
there is no invariant quadratic polynomial in a symmetric
contravariant two-tensor for the special linear group. The
elliptic endomorphism cannot change this conclusion. Thus the
ghost remains a nonzero multiple of the vacuum near $c=0$.

The theorem assumes a nonzero algebraic linear metric conversion.
Alternatively a nonzero conversion of the holomorphic diffeomorphism
ghost forces this. In the linear metric equation on two antiholomorphic indices
the supersymmetry term vanishes by Clifford annihilation of
the vacuum. The symmetrized derivative of the nonzero
diffeomorphism ghost conversion consequently gives a nonzero
metric coefficient. A divergence-free test with a single
off-diagonal antiholomorphic derivative already suffices.

Write the horizontal annihilator fields as
$\partial_{y_j}+bX^{ij}\partial_{z^i}$ for constant $c$.
When the four-form and antifields are zero, the spinor equation
gives parallelism. The null annihilator is then involutive by
torsion freedom. The horizontal bracket, after using source
integrability, is $(b^2-b)[X_i,X_j]$ with
$X_j=X^{ij}\partial_{z^i}$. One can check the noncommuting
case on a flat Kähler metric alone. Compose the volume-preserving
coordinate shears
$$
 W^1=w^1+(w^2)^2/2,\qquad W^2=w^2+(W^1)^2/2
$$
and take the flat potential $W(w)\cdot\overline W(y)$. In formal
Taylor coefficients at $y=0$ the two fields become
$z^2\partial_{z^1}$ and $z^1\partial_{z^2}$. Their commutator is
$z^2\partial_{z^2}-z^1\partial_{z^1}$. Thus the nonzero branch is
$b=1$, also as a formal series in $c$ since $b(0)$ is a unit.
The radial commuting example by itself would not force this.

## Antifields in the first variation

A derivative on a zero-mass letter costs one. The half-integral
antifield masses therefore give no outputs. At integral mass at
least two, the charge demanded by a ghost antifield is strictly
below the lower bound minus twice its mass available from derivatives.
This leaves the gravitino antifield at mass one. Its largest
charge is two. Any term involving a surface letter must therefore
have exactly one such letter and one holomorphic derivative.
At that charge the only output is the vector times the top exterior
spinor. If the derivative acts on the surface tensor this is the
divergence, or a contraction into the absent fifth direction. It
vanishes. In particular at constant $c$ there are no antifields.

For a varied $c$, integrate the physical correction by parts in
the varied antifield **before** substituting its lift. The only
new terms have a single derivative on $c$. At a normal center
the coefficient of that derivative and its first derivative
receive no contributions involving $X$, because both $X$ and
its first derivatives vanish. Thus its first jet agrees with
the one obtained by parallel transport of the flat equivariant
coefficient. On the product, the metric, elliptic splitting,
spinor and orientation are parallel. The flat coefficient is
equivariant for the product frame group fixing them. The
physical Euler derivative in the antifield must itself be a
global tensor density there. With this hypothesis the local
Euler expression of this term is the divergence of a global
vector density. It integrates to zero without a global transfer
map. Terms differentiating only the spinor ghost have no
antifield left and vanish by physical ghost number.

## Changes of variables at the next order

There is a useful check if an order-one change of fields
$T_1$ is included in addition to the tree morphism $T_0$.
Let $S_0$ be the undeformed physical action and $\omega$ its
Batalin–Vilkovisky form. At a solution, differentiating the
tree morphism identity gives
$$
 DQ_{\rm phys}\,DT_0=DT_0\,DQ_{\rm tw}.
$$
Both differentials here are linearizations of the full equations,
including the antifields. Consequently the variation of
$DS_0(T_0)[T_1]$ in the elliptic input reduces, up to ordering
sign, to
$$
 \omega\bigl(T_1, DT_0\,DQ_{\rm tw}[\delta\gamma]\bigr).
$$
Terms differentiating the pairing or $T_1$ itself have an
undeformed equation as a factor. On this particular variation
the only nonzero twisted equation is the potential variation
$H_j c$ from the [component test](../../explore/sugra-11d-qme/curvature-coupling/walker/boundaries.md).
Move all derivatives in $DT_0$ off this equation. The result
is of the form $\int P^j H_j c$ there, with coefficient of mass
seven for a homogeneous correction. The same two-surface argument
removes it. The differentiated morphism identity on arbitrary variations
is essential here. Stationarity along the constant-amplitude family
alone would not establish it.

I find the coefficient $a\beta/24$ justified under these hypotheses.
The elliptic normalization, equivariant tree morphism and tensorial
nature of the physical antifield Euler derivative are inputs.
The argument establishes the consequence of that local comparison
on the specified flat cohomology class.
