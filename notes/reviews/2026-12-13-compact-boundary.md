# Compact curvature calibration and arbitrary component boundaries

The [product calibration](../../explore/sugra-11d-qme/curvature-coupling/walker/compact.md)
and its [component extension](../../explore/sugra-11d-qme/curvature-coupling/walker/boundaries.md)
pass under their comparison hypotheses. I reproduced both receipts.
Here are checks on the physical assumptions, tensor argument and
normalization.

## The on-shell test

In volume coordinates the complex Jacobian from $(w,y)$ to $(z,y)$
is block triangular with determinant $\det\phi_{wy}=1$. It is the
change of complexified frame on the **same** real integration cycle.
The inverse mixed Hessian in $\partial_z$ converts the divergence
of $\phi_{yy}$ into $\partial_y\log\det\phi_{wy}$ at fixed $w$.
The horizontal lifts are those same derivatives at fixed $w$, so
their bracket vanishes. A change of Kähler gauge adds a $y$-dependent
translation. On a volume-coordinate overlap the other part of
the change in $z$ is linear of determinant one and depends only on
$y$. Thus the two vertical derivatives remove the inhomogeneous
affine part of the connection expression. Replacing each vertical
covector by its horizontal-annihilating version changes the product
with the elliptic potential by terms with at least six $dy$ factors.
These vanish.

As a local sign check, in the radial example evaluate at
$y=(1,0)$, $z=(r,0)$. In units of $a/r^3$, where $a$ is the radial
parameter, the mixed curvature coefficients of
$dz^i\wedge dy_j$ are respectively
$$
 B_{11}=\operatorname{diag}(2,-2),\qquad
 B_{22}=-B_{11},\qquad B_{12}=-2E_{12},\qquad B_{21}=-2E_{21}.
$$
Here $E_{ij}$ is the elementary matrix. In the alternating product
orientation this gives
$-\operatorname{tr}(B_{11}B_{22}-B_{12}B_{21})=8+4=12$.
Globally the two surface Chern integrals give $24^2$ with
$(2\pi)^4$ restored, and the elliptic and circle period occurs
on both sides with the same orientation. The tangent and dual
tangent contributions in the [metric formula](../../explore/sugra-11d-qme/curvature-coupling/walker/README.md)
then give the coefficient $a\beta/24$ in the stripped action,
now with $a$ the three-form conversion.

Polynomial naturality at tree level is material. With neutral
parallel tensors and no dimensionful constants, the first positive
mass available is two. At mass two the only possible nonparallel
factor is a curvature with zero rotation charge. At mass three
it is a first derivative of curvature with charge $2$ or $-2$.
The negative-ghost-number antifields of these two masses require
charges at most $-6$ and $-20$ respectively, and the remaining
antifield masses are excluded before using rotation. This argument
would need revisiting with inverse curvature powers, charged fixed
tensors, other minimal variables or a different grading.

The translation and two-form bilinears of the supersymmetry ghost
vanish since the exterior Clifford vacuum pairs in degree five and
one or two generators cannot reach that degree. Zero flux and
parallelism kill the gravitino variation. The absent lower gauge
ghosts and the pure-spinor scalar weight leave no reducibility
source. Thus the undeformed Euler derivatives including antifield
ones vanish along the tested line. In particular differentiating
the order-one change of fields along the line cannot change the
answer. At zero amplitude all nonlinear potential powers in the
response vanish as well.

## Removing the boundary

Normal holomorphic coordinates exist to the needed order. The
first derivative of the transformed potential in $Y$ at $Y=0$
is the new coordinate by its definition and the identity linear
part of the conjugate coordinate change. Conjugation gives the
other first derivative. Removing pure terms leaves the first
possible correction in bidegree $(2,2)$. Passage to $z$ preserves
the two holomorphic factors in $X$. The determinant correction
to the truncated coordinate change begins above the tested jet
order.

In the scalar-shifted variables the varied potential has
$\delta\beta'=0$ since the background vector has no fifth
component. All nonzero entries of $\delta F$ require that index.
The vector, density and scalar equations have zero linear response
in this variation. The remaining term in the component boundary is
a horizontal derivative of the test function. Integration by parts
has no coefficient-divergence term by the strict equation. At the
center it adds one antiholomorphic derivative to a coefficient of
mass seven. Eight derivatives with at least one antiholomorphic
leave at most three factors, each requiring two holomorphic
derivatives. Higher field powers of a formal primitive cannot
enter this local test.

A mixed term must therefore contain a single jet on one surface.
The compensated $U(2)$ rotation forces its derivative counts to
satisfy $j=k+2$ for holomorphic count $j$ and antiholomorphic
count $k$. Every invariant pairing of the $j$ lower with the
$k+2$ upper indices then includes a trace of a holomorphic
derivative against an index of $X$. The two indices of $X$ are
symmetric, and either trace is zero. This proves pointwise
vanishing of mixed terms without requiring independence of jets.
The two remaining weights under reciprocal metric rescaling are
$r^8$ and $r^{-8}$. The combination in the proof works because
$$
 65537-256(2^8+2^{-8})=0,\qquad 65537-512=65025 .
$$
The curvature pairing is constant under these changes.

The first variation must agree on **arbitrary supported variations**
in the normal charts, including the same component cocycle and
conversion on the whole family. This permits a partition of unity
on the variation after Euler differentiation. No global primitive
is needed, and a local test with a constant potential alone would
not prove the assertion. The resulting conditional coefficient
does not construct the interacting comparison or determine the
relative phase of other potential components.
