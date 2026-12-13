# Fixing the curvature coefficient by a compact solution

A compact test can eliminate the antifield ambiguity of the two
[flat wave tests](README.md). The key is to put the *undeformed*
theories on shell before differentiating their comparison. The test
uses arbitrary local variations of the potential in the comparison of
Euler derivatives. Only the final integrated test uses a parallel
potential.

## Comparison theorem and hypotheses

Use the minimal field content of eleven-dimensional supergravity in
metric notation, with the commuting supersymmetry ghost set to the
parallel pure spinor. Use the [mass and charge conventions](../even-weights/engineering.md)
and the [field components in (23)](https://arxiv.org/pdf/2111.03049#page=13).
Work over complex coefficients with a fixed orientation. As in the
[physical action](https://arxiv.org/pdf/0810.2685#page=7), strip the
common factor $1/(2\kappa_{11}^2)$, but retain the eight-derivative
parameter $\beta$. Use the covariant bosonic completion specified
in the [metric theorem](README.md). Consider an identification of actions
through first order in this parameter with the following properties.

1. The undeformed identification on the compact solutions below is
   local and natural in the Ricci-flat Kähler metric, parallel
   tensors, supersymmetry ghost and parallel three-form. More precisely
   its tensor expressions are polynomial in curvature and its covariant
   derivatives, with parallel tensors as coefficients. They preserve
   both gradings and contain no other dimensionful constants. The identification uses the metric as given, with
   the chosen spinor and three-form conversion $C=a\gamma$ on the
   elliptic direction, $a\ne0$. These are tree-level conventions.
2. For arbitrary potential variations supported inside one adapted
   chart, the pulled-back action is represented through first order
   by the same translation-invariant holomorphic full-wedge local
   cocycle on all charts, up to local total derivatives. Equivalently
   it suffices to have this comparison of Euler derivatives on the
   strict four-vector sector, including the absence of extra terms
   in that current on the chart solutions. The full-wedge version
   only needs the flat degree-five invariant problem at nonzero
   cubic coupling. The identification is differentiable on a
   neighborhood of the tested configurations and the physical first
   variation pulls back as a global density on the compact solution,
   up to globally exact terms. All maps used on the family are defined
   there, or have finite polynomial restrictions there.

Then the coefficient of the [unit vertex](../README.md#the-flat-fourth-chern-form)
in this comparison is
$$
 \boxed{a\beta/24}.
$$
The calculation requires no coefficients of the fermionic or
antifield terms of the eight-derivative action, and no knowledge of
the change of fields at order $\beta$. These are sufficient conditions
on a comparison. The theorem does not construct that comparison.
In particular the arbitrary-component classification alone would
not imply hypothesis 2. A boundary discarded in putting a cocycle
in full-wedge form would have to be controlled.

The [three-metric test](boundaries.md) removes the full-wedge
requirement when the chart comparison is available for the same
component cocycle under reciprocal metric rescalings.
[Independent curvature and holonomy calculation](../../../../notes/reviews/2026-12-13-compact-calibration.md)

## From Kähler coordinates to an integrable Walker field

Take the [two K3 surfaces and elliptic curve](../README.md#the-charge-of-the-surviving-three-form)
with product Ricci-flat Kähler metric and add a flat circle with
periodic spin structure. Use the K3 metrics in their Kähler classes
by the [Calabi conjecture theorem](https://doi.org/10.1002/cpa.3160310304).
Choose product holomorphic coordinates $w$ with constant holomorphic
volume and put $y=\bar w$. For a Kähler potential $\phi$, rescale the
volume so that $\det(\phi_{w y})=1$. All coordinate calculations
can be made in the complexified tangent and cotangent frames. Only
the complex Jacobian must be invertible. The integration is on
the original compact real manifold.

Put $z^i=\partial_{y_i}\phi$ and $X^{ij}=\partial_{y_i}\partial_{y_j}\phi$
in the original coordinates. Thus
$$
 dz^i=\phi_{w^k y_i}dw^k+X^{ij}dy_j,\qquad
 2\phi_{w^k y_i}dw^k dy_i=2dz^i dy_i-2X^{ij}dy_i dy_j.
$$
Here the products for the metric are symmetric. The Walker variable
is $h=-X$, and the horizontal lifts at fixed $w$ are
$H_j=\partial_{y_j}|_z+X^{ij}\partial_{z^i}$. They commute and
$$
 \partial_{z^i}X^{ij}=\partial_{y_j}|_w\log\det(\phi_{w y})=0.
$$
These are precisely integrability and the strict divergence condition
for $X^i=X^{ij}dy_j$ in the convention
$\bar\partial X+X\partial X=0$. See also
[the source integrability equation (22)](https://arxiv.org/pdf/2111.03049#page=12).
On overlaps $y$ changes by an antiholomorphic coordinate change, and
$z$ by its inverse transpose and a translation depending only on $y$.
This follows by taking the $y$ derivative of the change of Kähler
potential by a holomorphic function and its conjugate. The linear
part has determinant one. Thus the inhomogeneous part of $X$ is at
most affine in $z$.

Choose the last coordinate on the flat elliptic factor. Take
$\gamma=dz^5\wedge dy_5\wedge dt$ in the component dictionary,
with arbitrary scalar amplitude, other potentials and density
fluctuation zero. Use the flat Kähler potential on this factor, so
$z^5=w^5$ and the last row and column of $X$ vanish. The holomorphic
derivative of $\gamma$ is zero, as are its horizontal covariant
derivative and contraction with $X$. Hence the field-strength
quadratic term and all strict potential and scalar equations vanish.
The divergence equation takes care of the density. These are
classical solutions along the entire amplitude line.

The connection on the holomorphic tangent bundle in the $z$ frame
has matrix $A^i{}_j=-\partial_{z^j}X^{ib}dy_b$ by the metric
calculation. Its curvature has no two-horizontal component since
$[H_i,H_j]=0$ and the action on vertical vectors is by the
commutator with horizontal lifts. The mixed component is the
[Walker matrix of two-forms](README.md#parallel-null-bundle).
Replacing $dz^i$ by $dz^i-X^{ij}dy_j$ makes no difference after
wedging with the parallel potential and taking the fourth elementary
symmetric polynomial. Thus the unit current paired with the elliptic
potential gives the global characteristic integral
$$
 \int\gamma\wedge e_4(B)
 =(2\pi)^4\left(\int_{E\times S^1}\gamma\right)
 \int_{S_1\times S_2} c_4
 =576(2\pi)^4\int_{E\times S^1}\gamma .
$$
Indeed the vertical frame spans the holomorphic tangent bundle,
the Kähler connection is its Chern connection, and $\mathrm i^4=1$.
Whitney multiplication gives $24^2$. The elliptic integral is
nonzero for a nonzero amplitude. Its complex phase occurs on
both sides.

## Why no minimal antifields contribute

In a parallel frame the only curvature has type $(1,1)$ as a
two-form with values in endomorphisms of the holomorphic tangent
bundle and its dual. Its residual scalar charge is zero. Parallel
background tensors used here are neutral under the diagonal action,
including the ghost with its ghost-number shift. Charged output
components cannot be supplied by inserting a **bare** holomorphic
volume as a charged spurion. This is the rotation condition in
hypothesis 1.

For a coordinate of combined mass $m$, its antifield has mass
$3/2-m$ since the paired engineering masses add to two and the
ghost numbers add to $-1$. The metric and three-form antifields
have mass $3/2$, and the gravitino antifield has mass one.
There is no positive half-integral mass or mass one among the
available tensors. In particular the [flat allowed mixing](../../../../notes/reviews/2026-12-13-walker.md#what-the-bosonic-comparison-fixes)
vanishes here.

For the ghosts the relevant bounds are as follows. The last column
is the largest tensor weight of the antifield plus five times its
ghost number.

| Partner | Antifield mass | Maximum charge |
|---|---:|---:|
| Diffeomorphism ghost | 2 | $2-10=-8$ |
| Supersymmetry ghost | $3/2$ | $5-10=-5$ |
| Two-form gauge parameter | 2 | $4-10=-6$ |
| One-form reducibility parameter | $5/2$ | $2-15=-13$ |
| Scalar reducibility parameter | 3 | $-20$ |

Mass two only allows one curvature of charge zero. Mass three
only allows one covariant derivative of curvature, of charge
$2$ or $-2$ since the circle is flat. Thus every antifield vanishes
on the line. The negative-mass ghosts also vanish by homogeneity.
The gravitino has excluded mass $1/2$.

The resulting physical configuration is a solution of the
undeformed minimal equations. The metric is Ricci flat and the
four-form vanishes. The supersymmetry variation of the gravitino
is zero by parallelism and zero flux, using
[(2.5)–(2.8)](https://arxiv.org/pdf/0810.2685#page=7).
The translation and two-form gauge parameters from the square of
the supersymmetry ghost vanish. Indeed Clifford products of length
one or two on the scalar spinor have exterior degree at most two,
whereas the invariant spin pairing with the scalar requires degree
five. A gauge term contracted with the translation is also zero.
Higher reducibility parameters have no source here. In particular
a scalar quartic in the same pure spinor vanishes by scalar spin
weight, and terms involving absent lower ghosts vanish. This uses
the minimal tensorial description, without extra background
ghosts. Derivatives of the undeformed action therefore vanish
along the family, including its antifield derivatives.

## Passing from the compact test to the flat coefficient

By the chain rule the variation of the undeformed action against
the order-$\beta$ change of variables vanishes **at every amplitude**.
It therefore contributes zero also to the derivative along this line.
Take this derivative at zero amplitude. In the physical correction all terms involving antifields or fermions
vanish on the whole line. Gauge-invariant terms involving the flux
give zero since the flux stays zero. The metric is held fixed.
Only the explicit three-form term remains. Its coefficient against
the preceding characteristic integral is $a\beta/24$ by
[the two tangent blocks](README.md#parallel-null-bundle).

On the twisted side [rigidity](../rigidity/README.md) gives a multiple
of the unit class. On strict fields its one-potential current at mass
eight is fixed even before passing to cohomology. A boundary there
would require a primitive with three vectors and one potential at
seven derivatives. The four conserving momenta span at most three
directions and the potential supplies just one more covector. The
required five-covector determinant vanishes. A scalar primitive
cannot enter since the strict scalar count cannot decrease on this
one-potential diagonal. Density and divergence terms restrict to zero.
This also follows from the strict differential in the
[degree-five calculation](../README.md#closing-the-vertex-under-the-cubic-differential).

There is an important order of operations. First take the Euler
derivative in the marked potential with **arbitrary compactly
supported variations in each chart**, with the other fields fixed.
This kills local total derivatives and equates the local currents.
Pair this equality with the global elliptic direction using a
partition of unity on the variation. The sum of the localized
first variations is the derivative on the line, by linearity even
for variations entering with derivatives. The four-vector current
has the global expression computed above. This argument never
integrates a local Chern–Simons primitive across patch boundaries.
Division by the common nonzero characteristic integral proves the
coefficient. A comparison only at constant potential in a single
chart would not suffice.

## Local nonzero on-shell test and replay

For a surface chart put $s=w^i y_i$ and take a radial potential with
$\phi'(s)=\sqrt{1+a/s^2}$, with $a>0$ here a local metric parameter.
The mixed Hessian has determinant $\phi'(\phi'+s\phi'')=1$.
With $r=z^i y_i$ one obtains $X^{ij}=-a z^i z^j/r^3$. The
[exact differentiation](compact.py) gives
$$
 e_2(B)=\frac{12a^2}{r^6} dz^1\wedge dy_1\wedge dz^2\wedge dy_2 .
$$
Two such blocks give coefficient $144$ times the two scalar
factors in the product orientation. The script checks the horizontal
commutator, divergence, horizontal curvature, the 132 ordered
Clifford products and the grading exclusions. It also tests the
elementary gauge condition on a mixed potential. An equivariant
algebraic map of its matrix is a multiple of that matrix plus
a trace times the identity. On a word $p\otimes v$ the output
must still be killed by wedging with $p$ for a pure holomorphic
gauge shift. This rules out the trace term. It does not compare
the two different real-leg sectors in the [phase test](calibration.md).

~~~sh
python -B compact.py | cmp - compact.json
~~~
