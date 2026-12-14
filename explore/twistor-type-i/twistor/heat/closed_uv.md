# Sphere loops from three vertices upwards

Use the [global heat kernels](README.md#both-edges-and-their-homotopy).
Consider a cycle of $m\ge3$ leading sphere vertices, open fields
absent, with ordinary tree inputs at its vertices. Scalar labels
are arbitrary. We prove the following statements.

* The unmarked loop extends continuously to independent heat
  intervals with endpoints anywhere in $[0,\infty]$. If any
  interval collapses, the result tends to zero.
* With one heat edge $H_L$ and the other homotopies on $[0,L]$,
  retaining the holomorphic derivative of **every** closed line,
  the limit at $L\downarrow0$ exists. It vanishes for $m>4$.
  The triangle is a local tensor with five holomorphic derivatives
  and combined antiholomorphic exterior degree two on the
  insertions. We give a finite prescription for the tensor.
  The box is the covariant form of the flat symbol, computed
  below for unrestricted vectors.
* The bounds are uniform on bounded smooth inputs and apply
  to families converging smoothly. Thus on shrinking intervals
  a tree attached to a marked cycle produces zero in the limit.

These statements concern the leading sphere on internal vertices.
They do not assert cancellation by any corrected sphere or include
a two-vertex loop.

## Moving the holomorphic derivative

At an insertion write $U=G V$ where $\iota_V\Omega=\eta$ and
$G=(1-\lambda F^2\phi)^{-1}$. On cutting the circle at the
covector supplied by a sphere the operators between consecutive
slots are the ordinary open-ended operators
$$
     H_L,\qquad h\int_A^B H_t\,dt
$$
on $\Omega^1\otimes\Lambda^{0,\bullet}$, **without** a line
bundle twist. At each sphere the remaining local operation
on a one-form $\beta$ is, up to the constant sign and coupling,
$$
          \iota_U\partial\beta
            = U^a(\partial_a\beta_j-\partial_j\beta_a)\,dz^j.             \tag{1}
$$
We write holomorphic bundle factors separately from the
antiholomorphic exterior factors. This expression follows by
contracting the incoming two-form $\partial\beta$ into the
alternating sphere with the other vector fixed. It removes
the volume and its inverse in pairs, also in the regular
frames at $F=0$. The closed coefficient $\rho$ cancels the
$1/\rho$ of the leading sphere per edge, leaving $\lambda$ per
vertex. In particular these are smooth one-derivative
multipliers depending just on the weighted vector.
Equivalently use the tensor order on the
[closed edge](../../../physics/anomalies/ks-exchange/README.md)
throughout. The holomorphic slot is an ordinary finite matrix
factor. The circulating trace is alternating in the
antiholomorphic degree, by the same shifted-slot argument as
for the [open loops](polygons_uv.md#reduction-to-ordered-loops).
No derivative of the insertion itself is required in (1).

## Parametrix bounds

We record the changes to the [open estimates](edges_uv.md).
In particular an ordinary closed line need not have the same
two radial scalar functions as a regular open line.
On $\Omega^1\otimes\Lambda^{0,q}$ the Laplacian is the
metric connection Laplacian plus the endomorphism
$$
           4+2q-2\sum_{ij}\varepsilon_i\iota_j C_{ij} .                  \tag{2}
$$
Here $\varepsilon_i,\iota_j$ act in the antiholomorphic factors
and $C_{ij}$ are the elementary matrices on the holomorphic
one-form in a unitary frame. This is the vertical Casimir in
[the spectrum computation](spectrum.md#casimir-calculation-with-the-regular-bundles).
In particular (2) contains at most **one** exterior multiplication
and contraction in addition to its scalar part. Use
$q=\sum_i\varepsilon_i\iota_i$ on the exterior algebra.

With respect to real metric volume the local heat expansion
inside a normal ball is
$$
 (2\pi t)^{-3}e^{-d_g(z,w)^2/(2t)}
       \sum_{\ell=0}^k t^\ell T_\ell(z,w)
$$
up to a smooth error of arbitrarily high order in any prescribed
finite derivative norm for sufficiently large $k$.
Use the recurrence and proof of (3) in
[the marked calculation](marked_uv.md#the-heat-mark-near-a-point)
with potential (2). In particular $T_0$ is inverse square
root of the normal-coordinate volume ratio times parallel
transport. Its first correction to the identity in coordinates
centred at a point of the cluster is quadratic since the
connection vanishes there. That quadratic term is the sum
of a degree-independent matrix on the holomorphic factor and
terms with one $\varepsilon_i\iota_j$ by linearizing exterior
transport. At coincidence $T_1$ has that same algebraic form by
(2) and the trace-free contracted derivative of the radial
connection in the transport proof. These statements use
affine bases of forms and the connection of the metric.

For the integrated homotopy write $d=|w-z|$ in an affine
chart centred at a cluster point and $r$ for the cluster size.
For small $r$ split off the line
$$
 -\frac{\iota_{\bar w-\bar z}}{(2\pi)^3}
       \int_{[A,B]\cap[0,1]}t^{-4} e^{-d^2/(2t)}dt                       \tag{3}
$$
on the exterior factor, with identity on the one-form.
The bound on (3) is $C d^{-5}$ and that on the difference
is $C r^2 d^{-5}$. The same two bounds hold at cost $C_j r^{-j}$
after $j$ derivatives translating both endpoints together,
or arbitrary derivatives on an edge with $d$ bounded below by
a fixed positive multiple of $r$.

For details, $d_g^2-d^2$ is $O(r^2 d^2)$, by smoothness,
the diagonal quadratic term of squared distance and vanishing
first derivatives of the metric at the centre. Equivalently
factor two differences from squared distance and expand the
remaining smooth matrix to first order at the centre.
The derivative at one end of this error is $O(r^2 d)$.
Each simultaneous derivative preserves the powers of $d$ and
can spend at most one power of $r$. Thus replacing the Gaussian
in the leading expression costs $C r^2$ with a slightly wider
Gaussian, using the bound on $(d^2/t)e^{-c d^2/t}$.
In $h=-2g^{i\bar j}\iota_j\nabla_i$, the inverse metric differs
from the constant one by $O(r^2)$. Differentiating the Gaussian
in the leading term gives (3) with the indicated error. Terms
from the connection and first derivatives of $T_0$ have size
$O(r)$ times $t^{-3}$ before Gaussian decay, integrating to
$O(r d^{-4})$. Higher heat coefficients cost at least one
power of $t$, so their differentiated Gaussian contributes
at most $C d^{-3}$ after time integration. Smooth errors and
long-time pieces cost only a bounded amount. The harmonic
kernel is annihilated by $h$. These estimates persist upon the
specified differentiation by the same smooth factorizations.
For a short interval $[0,L]$ they include a factor
$e^{-c d^2/L}$ with a possibly smaller $c>0$, up to remainders
of arbitrary smooth order in $L$.

## Extension across coincidences

For the unmarked case perform the shell argument in
[the open proof](polygons_uv.md#scales-and-rotations).
Each derivative in (1) is a holomorphic derivative on the line
at its output. In a common affine chart, rotations of all points
about the fixed first point give phase $e^{-i\theta}$ on each
homotopy as the holomorphic bundle types at the two ends are
the same and the antiholomorphic degree drops by one.
The additional derivative has another $e^{-i\theta}$. Hence
the angular average of the coefficient of the smooth inputs
vanishes through order $2m-1$. For $m=3$ the term with (3)
on all lines vanishes by the dependent sum of the three affine
differences. Pure holomorphic derivatives of (3) leave those
contraction directions unchanged. In all remaining triangle
terms one gains $r^2$. Choose a largest-scale edge and integrate
by parts toward it on the two arms as in
[the derivative transfer](polygons_uv.md#proper-subclusters-and-the-summable-estimate).
The preceding estimates on simultaneous derivatives are exactly
the hypotheses of that proof. In particular proper subclusters
use only the integrable powers $d^{-5}$ on a forest.
After the $m$ derivative costs the shell bound is
$C r^{2m-6+2\mathbf1_{m=3}}$. This is summable. The same
argument on separated clusters and passage to the limit prove
the first assertion.

For the marked case put $\epsilon=\sqrt L$, hold the first
point fixed, and scale the remaining coordinates by $\epsilon$.
As in [the several-derivative transfer](all_disks.md#several-derivative-inserts)
the $m$ derivatives in (1) are compensated exactly by an
additional $m$ orders of Taylor vanishing from angular averaging.
The required total order is $2m-1$ since there are $m-1$
ordinary lines. The resulting bound before exterior cancellation
is $C\epsilon^{2m-8}$. Only the pure holomorphic term of order
$2m-1$ in the averaged test can attain this bound.
In the triangle the term using all leading flat factors
vanishes by the alternating trace on the unused third exterior
direction. Thus there are two further powers of $\epsilon$.

More explicitly, after scaling take the heat expansion through
relative order two, using $T_0$ through its quadratic Taylor
term, $T_1$ at coincidence and the squared distance through its
degree-four term. Include the first connection term in $h$
and its quadratic inverse metric term. Apply the line and
vertex derivatives before extracting coefficients.
The leading scaled kernels use (3) and the Euclidean heat
mark. Their relative corrections have no terms of order one.
The preceding estimates and Taylor's formula dominate the
scaled differences divided by $\epsilon^2$ by polynomials
in the scaled points times path factors
$|y_i-y_{i+1}|^{-5}e^{-c|y_i-y_{i+1}|^2}$ after transfer.
Here the path consists of the ordinary edges and these are
independent differences with one point fixed. In fact every
power of the squared-distance correction in a differentiated
Gaussian leaves at most a polynomial in distance over square
root of time, absorbed in the Gaussian. For simultaneous
derivatives on ordinary edges this uses the two difference
factors in the squared-distance error. The scaled heat mark
allows all required derivatives. Terms outside the chart are
of arbitrary order by separation on the ordinary path.
Consequently the leading and relative order-two limits are
computed by dominated convergence after transfer, also with
an auxiliary lower cutoff on scaled ordinary times decreasing
to zero. This proves the stated continuity and the vanishing
for $m>4$.

## Triangle coefficient and exterior structure

Only one of the relative order-two corrections just described
can enter the triangle. In the exterior algebra the leading
homotopies have two interior multiplications altogether, and
the insertions have two exterior covectors altogether. A
nonzero trace needs one extra multiplication and contraction.
By (2) and the structure of $T_0,T_1$, at most one such pair
occurs. This includes the connection in $h$, since the
connection on exterior powers is a sum of single generators.
The action (1) is on coefficient derivatives and the holomorphic
slot only. No exterior pairing can therefore be used in
commuting the multiplications and contractions past one another,
as it would leave fewer than three of each, with zero
supertrace. The two input covectors consequently enter only by
their combined wedge. This works for every distribution of their
degrees among the three total odd slots.

For clarity an exact coefficient prescription independent of
any singular integral is the following.

1. In a centred affine chart replace points by $\epsilon y_i$,
   with $y_1=0$, and times by $\epsilon^2 t_i$, with the
   marked $t_i=1$. Keep ordinary times in $[\delta,1]$ first.
   Use $g_{i\bar j}=\partial_i\partial_{\bar j}\log(1+|z|^2)$
   and $d_g^2=(\arccos\sqrt x)^2$ for the overlap $x$.
2. Expand by the rule above to relative order two, retaining
   only terms with one extra exterior generator pair. In particular
   any scalar volume corrections, including the normal Jacobian,
   drop out. Quadratic parallel transport is obtained by integrating
   the linear connection on the straight segment. In $T_1$ only
   the nonscalar exterior part of minus (2) is needed.
   Take the Taylor term of order five in the inserts. Use the
   prescribed trace signs, or contract directly with the
   alternating closed vertex tensors and oriented pairs.
3. Integrate the two Gaussian differences by their joint
   covariance $2(\operatorname{diag}(t)-t t^{\mathsf T}/\sum t)$
   on the two ordinary increments and the usual mass
   $(2\pi\sum t)^{-3}$. Integrate the resulting rational functions
   on $[\delta,1]^2$ and take the constant term at $\delta=0$.
   These integrals involve powers of the two times and their
   sum with one. Successive partial fractions give rational
   terms, logarithms and integrals of logarithms against
   linear denominators. The limit exists by the transfer
   argument, so the constant term is the ordinary limit.
   One may also integrate after the transfer itself.

This construction defines a local invariant tensor of five
holomorphic derivatives of the weighted vector inputs, without
requiring a choice of a value on a partial diagonal. The
derivatives in the unitary centre are covariant derivatives
because the pure holomorphic connection jets vanish there.
The wedge assertion, degree and invariance are the features
needed for [the local primitive](cubic_primitive.md).

## Unrestricted four-vector coefficient

For the marked box only (3) and the scalar flat heat factor
remain. In a cyclic order write $k_i$ for the holomorphic
momentum at each slot, with zero total by parts, and
$$
        s_i=\sum_{j\le i} k_j,\qquad
        y_i=s_i-\sum_j x_j s_j ,
$$
where $x_i$ is the time divided by total time. The line
derivative inserts $-y_i$ at its output by the conditioned
Gaussian computation of [the disk box](all_disks.md#the-mixed-box-and-the-general-four-slot-formula).
Thus (1) gives the matrix $y_i U_i^{\mathsf T}-U_i(y_i) I$
on one-forms. This also agrees directly with contracting the
alternating sphere tensor against its outgoing determinant
pair. An overall sign of that single matrix would cancel in
a product of four. The closed and open shifted component signs
are the same, since at fixed holomorphic index every paired
coefficient carries the same Dolbeault shift. This leaves the
same Gaussian determinant and even marked divisor as in
the [box check](../../../../notes/reviews/2026-12-14-box-heat.md).

For a cycle type $\mu$ of permutations on four labels let
$$
       T_\mu=\sum_{\sigma\text{ of type }\mu}
                \prod_{i=1}^4 U_i(k_{\sigma(i)}).
$$
The exterior coefficients are always retained in reference
order. Let $O=T_{22}/144+T_4/720$ denote the
[four-disk average](all_disks.md#the-mixed-box-and-the-general-four-slot-formula),
with colour removed. The closed average over six cyclic orders
and uniform simplex times is exactly
$$
 \boxed{\displaystyle
     C=2O-\frac5{24}T_{1111}+\frac18 T_{211}-\frac1{12}T_{31}.}             \tag{4}
$$
Thus the polarized sum of unshifted marked traces before
the common couplings and symmetry factor is
$-\det(k_2,k_3,k_4)C/\pi^3$ in $d\mu$, with the top
antiholomorphic coefficient understood. In the ordered
$d^3z\,d^3\bar z=8d^6z_E$ convention after restoring those
factors this is
$$
       \frac{N\lambda^4}{2}\det(k_1,k_2,k_3)\,C,\qquad
                          N=\frac1{8\pi^3}.
$$
The corresponding open sum uses $28O$ in place of $C$.
These formulas are on the full weighted inserts $U_i=G V_i$,
so that every scalar polarization enters at its own site.

For a finite proof of (4), eliminate $k_4$ by the zero sum.
Each matrix entry is affine on the three-simplex, expressed
by its four corner values. In the product select the subset of
rank-one factors instead of scalar factors. Each selected
vector contracts with the next selected covector in cyclic
order, and each omitted vector with its own covector. The
weight is $(-1)^{\#\text{omitted}}$ with an extra factor
three when the subset is empty. For a product of four affine
factors the ordered list of chosen corners with multiplicities
$n_i$ gives weight $\prod n_i!/840$ by the simplex moment.
The [script](closed_uv.py) compares all $3^4=81$ coefficients
of the products $U_i(k_{a_i})$ after this elimination.
Thus the test is a polynomial identity on a spanning list,
without restricting to transverse inputs. In particular
$C=2O$ on transverse inputs, agreeing with
[the primary formula](../../../physics/anomalies/ks-exchange/transverse.md).
The difference is explicit in the four divergences.

~~~sh
python3 -B closed_uv.py | cmp - closed_uv.json
~~~
