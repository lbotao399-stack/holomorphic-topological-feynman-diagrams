# The first physical curvature correction in the twist

Take the minimal eleven-dimensional action including ghosts and
antifields. Fix the three-form term and the volume as in
[the physical comparison](../walker/calibration.md). Use formal local
densities, to first order in the physical correction parameter
$\beta$, and to **all orders in the fields**. Here $\beta$ as a
parameter is distinct from the scalar superfield of the twisted model.

**Result.** There is a supersymmetric local completion of the prescribed
$C\wedge X_8$ term in the classical Batalin–Vilkovisky complex. Its
twist is the [completed fourth Chern class](../README.md) with
coefficient
$$
 \lambda=\frac{\beta}{24}
$$
when the mixed three-form conversion is one and
$\hbar=2\kappa_{11}^2/\sigma$. Here the physical exponential is
$\exp(\sigma S_{11})$ and the twisted one is $\exp(I/\hbar)$.
In this normalization the potential cubic has $g=-1$.
For any nonzero conversion $a$ in the same pairing convention,
$$
 g=-a^3,\qquad \lambda=\frac{a\beta}{24},\qquad
 \frac{\lambda^3}{g\hbar^2}
       =-\frac{\sigma^2}{1024\cdot24^3\pi^{10}} .
$$
The result applies to every completion satisfying the covariance
conditions in the [local comparison](../walker/local.md#theorem).
It does not assert uniqueness of the physical action. The
normalization of the original three-form term is physical input.

## Construction

1. The [polynomial spinor calculation](invariant.md) supplies the
   exactness needed in [Souères and Tsimpis (4.18)–(4.23)](https://arxiv.org/pdf/1612.02021#page=17).
   It treats the affine ideal at the origin as well as the dense
   spinor orbit. The curvature test is a polynomial identity in
   every component of the flux.
2. The [stationary descent](body.md) realizes the argument in
   the component gauge algebra. It gives a local density invariant
   up to the Euler equations and divergences. Its only term with
   undifferentiated three-form is the one stipulated, after
   transgressing the connection. The other bosonic terms are
   covariant, including the possible terms linear in flux.
3. The [resolution argument](lift.md) constructs the remaining
   antifield terms successively and proves that substitution of
   the constant ghost is defined. The first antifield term
   satisfies precisely the naturality condition needed at
   zero flux. Thus the result is a cocycle for the full physical
   classical differential. Inserting it as a first-order deformation
   solves the classical master equation modulo $\beta^2$.
4. The [classical twist theorem](../linear/trees.md) supplies a
   local symplectic inclusion with free contractible complement.
   Pull back the physical correction along that inclusion. The
   part containing the contractible variables represents zero
   by the same contraction as in the splitting proof. In fact
   the free complementary contraction commutes with the full
   differential on the other variables. The [metric homotopy](../walker/gauge.md)
   leaves the resulting class unchanged. The [flat calculation](../walker/local.md)
   and [component classification](../even-weights/engineering.md)
   now identify its entire class with the displayed coefficient.
   In particular this first correction is nontrivial, since the
   twisted class is nonzero.

Each construction uses finite-dimensional linear operations on every
fixed collection of input slots and jets. Equivariant choices of
primitives can be obtained by solving the linear image equation
together with the intertwining equations of the Lie algebra on
these finite tensor spaces. The classification and the metric
evaluation remove dependence on these choices in the coefficient.

## Fixing the pure spinor scale

We justify the choice $a=1$ explicitly. The initial pure spinor
may be rescaled by an arbitrary $r\in\mathbb C^\times$. On physical
coordinates, including antifields, multiply a coordinate of ghost
number $j$ by $r^j$ **before** translating the ghost origin.
The full action is invariant and the physical pairing acquires a
factor $r^{-1}$.

On the source multiply each component by $r^{-j}$ where $j$ is
given in the following table. The integer $k$ counts the total
antiholomorphic and real form degree of that component.

| Component | $j$ |
|---|---:|
| $\mu$ | $1-k$ |
| $\nu$ | $-k$ |
| $\gamma$ | $4-k$ |
| $\beta$ (field) | $5-k$ |

Each pair of complementary components has sum $-1$, so this
change contributes a factor $r$ to the pairing. The free equations
raise the indicated coordinate grading by one. For instance
the exterior differential uses the preceding component, the
density equation uses the vector and the potential equation uses
the scalar. The kinetic and mixed actions have grading zero because
their wedge takes total degree six, with an additional exterior
derivative in the kinetic exterior terms. Each density insertion
in $(1-\nu)^{-1}$ adds zero bottom grading. The potential cubic
has grading $12-6=6$.

Consequently precomposing the map by the source rescaling and
postcomposing by the physical one again matches the pairings.
The pulled-back action has cubic coefficient $r^{-6}g$, and
the linear conversion of $\gamma^{1;1}$ into $C$ becomes $r^{-2}a$.
The same change applies after the metric homotopy, by conjugating
that homotopy. Choose $r^2=a$ to obtain the stated normalization.
No length scale or change of integration volume is involved.
When a representative of the pure spinor line is already fixed,
the formulas with $a$ give the same invariant ratio.

## The tested two-loop coefficient

For $\sigma=\mathrm i$ the [two-loop test](../third-order/README.md)
therefore gives
$$
 3\,483\,648\,\lambda^3-\frac{63g\hbar^2}{256\pi^{10}}
 =\frac{g\hbar^2}{\pi^{10}}
  \left(\frac{3\,483\,648}{1024\cdot24^3}-\frac{63}{256}\right)
 =0 .
$$
The cancellation is on the specified cycle. The
[degree-fifteen bound](../third-order/uniqueness/README.md)
does not show that the cycle detects the full obstruction.
The square and higher powers of the physical correction, the
quantum measure and global existence on general backgrounds
are outside the first-order construction.

## Independent checks

The [affine spinor check](../../../../notes/reviews/2026-12-13-spinor-orbit.md)
uses a different Hilbert-series proof of primeness. The
[component check](../../../../notes/reviews/2026-12-13-stationary-body.md)
includes the full ghost ladder. The [lift check](../../../../notes/reviews/2026-12-13-stationary-lift.md)
also gives uniform bounds of eight derivatives, resolution degree
32 and ten constant spinor insertions in metric variables. The
[final comparison](../../../../notes/reviews/2026-12-13-first-curvature.md)
checks the scale change and the measured cancellation.

## Reproduction

Run the three independent steps of the calculation from this directory.

~~~sh
python -B invariant.py | cmp - invariant.json
python -B body.py | cmp - body.json
python -B lift.py | cmp - lift.json
~~~
