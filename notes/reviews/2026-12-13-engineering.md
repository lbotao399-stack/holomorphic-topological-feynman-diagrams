# Review of the mass-eight comparison on twisted components

I checked the [two-grading theorem](../../explore/sugra-11d-qme/curvature-coupling/even-weights/engineering.md)
by direct enumeration and by evaluating the ordinary
Chevalley–Eilenberg differential on polynomial vector fields.
The flat local classification holds with the specified gradings.
Application to an untwisted supersymmetric correction requires a
compatible transfer.

## Components and translations

The dimensions follow independently from the two variations in
the [physical normalization](https://arxiv.org/pdf/0810.2685#page=7).
With the metric dimensionless and the gravitino of dimension
one-half, the product of supersymmetry parameter and gravitino
must have dimension zero, while a derivative of that parameter
has dimension one-half. Adding half a unit per ghost number
makes the constant supersymmetry ghost dimensionless. Starting
from the surviving bosonic components with dimension zero,
the metric has one real or antiholomorphic component index, and
the $\gamma,\beta$ parts of the three-form have two and three
respectively. The free differential increases combined mass by
one-half, so each component index contributes one-half.
This gives the claimed bottom values. The residual rotation
weights include the separate holomorphic tensor indices and
agree with the [spinor computation](../../explore/sugra-11d-qme/curvature-coupling/even-weights/physical.md).

The total-derivative resolution can be taken before eliminating
any field. Every positive arity is free over total momenta before
taking graded permutation invariants. A total derivative has mass
one and charge $-2,2,0$ in the holomorphic, conjugate, real
directions respectively. Its exterior generator must therefore
have mass one-half and charge $-7,-3,-5$. These are also the shifts
on inserting a constant holomorphic vector or extracting the next
component field in the other directions. Consequently the Cartan
conjugations act within the two gradings. The comparison on
absolute cochains reduces to the Koszul contractions in the six
nonholomorphic directions slot by slot, followed by linear density
and divergence elimination. Completion suffices for the nonlinear
comparison, since all remaining terms raise arity. Constants cannot
enter this range even with eleven exterior generators.

The linear $\mathfrak{sl}_5$ action on absolute cohomology is inner.
The exterior tensor factors for the first two groups of translations
are mutually dual at equal degrees. For unequal degrees a scalar
occurs only at opposite endpoints of the range zero through five.
For respective exterior counts $l,r,t$ and bottom multiplicities
$x,y,z$ of $X,\gamma,\beta'$, a term with $h$ derivatives needs
$$
 2h-x-2y-3z+l+r+t=16,\qquad
 7x+8y+15z-2h-7l-3r-5t=0.
$$
Adding gives $6(x+y+2z)=16+6l+2r+4t\le60$, hence the search
through ordinary degree ten is exhaustive. The first equation
then bounds $h$ by 18. Direct enumeration gives 50 count profiles
across five exterior types. Outside $(5,5,1)$ the three positive
potential profiles surviving five constant vector insertions have
$(x,y,z,h,k)$ equal to $(5,1,0,9,1),(5,1,1,9,1),(6,2,0,9,1)$.
The common momentum kernels after the marked-slot Koszul
calculation have dimension at least $5,4,3$ respectively. Scaling
those directions requires pole orders $10,8,6$, exceeding the
available $1,1,2$. At zero potential count four vector momenta
cannot fill a determinant. This leaves the degree-eight vector test.

## An independent transgression evaluation

At zero determinant exponent, a horizontal invariant has as many
translations as higher jets. Indeed the derivative excess gives at
least as many translations, and the symmetry of each derivative
block permits at most one. Thus the horizontal matrices are
$A=X(0)\partial^2 X(0)$ with the indicated translation contraction.
Their traces generate the horizontal invariants. With
$\theta=-\partial X(0)$ one has
$Q\theta=A-\theta^2$ and $QA=A\theta-\theta A$.
The leading product of the two linear trace classes is obstructed
by $\operatorname{tr}A^2\operatorname{tr}\theta^5$.
There is no earlier differential into this group since no
horizontal tensor exists in degrees one to three.
The two degree-eight horizontal candidates are exact by
transgression.

For a separate arithmetic check I evaluate a differential by
inserting each actual polynomial vector commutator first with
sign $(-1)^{i+j}$ for slots $i<j$ numbered from zero. There is
no differentiation of formal cyclic words in this replay.
Use translations $\partial_i$ followed by
$z_i^2\partial_{\sigma(i)}$ without factorials. For cycles of
length two and three the trace of the corresponding power of $A$
is $-8,-24$. At length four a four-cycle and a pair of transpositions
give
$$
 \begin{pmatrix}
 \operatorname{tr}A^4 &(\operatorname{tr}A^2)^2
 \end{pmatrix}_{\rm tests}
 =
 \begin{pmatrix}64&0\\0&128\end{pmatrix}.
$$
For the product of transgressions use the two-cycle and five
linear vector fields as in the [script](2026-12-13-engineering.py).
The fifth alternating trace gives $-15$, and the differential of
$(3T_2)(10T_3)$ evaluates to $360=3(-8)(-15)$. This tests the
nonzero obstruction on a different linear frame. Adding traceless
linear terms to the cyclic tests checks every summand of the
three primitives. With denominators cleared their differential
values sum to
$$
 -12-12=-24,\quad
 -480-160+400=-240,\quad
 2240+2240-1792-1792+1344=2240 .
$$
These are $3(-8),10(-24),35(64)$ as required.

The remaining exterior type uses every translation generator.
Undoing the component contractions on a holomorphic density gives
its full exterior product. Injectivity follows from keeping the
six complementary generators in the conjugated absolute complex.
The existing rank-one result thus determines the line even when
the starting counterterm has arbitrary component contractions.
The argument determines neither the normalization nor nonvanishing
of the physical image.

[Integer receipt](2026-12-13-engineering.json)

~~~sh
python -B 2026-12-13-engineering.py | cmp - 2026-12-13-engineering.json
~~~
