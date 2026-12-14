# Measuring all single gravitons by the cyclic cubic

The [scalar linking calculation](bulk-cycle.md) has a graded
extension. We compute an unmarked cyclic three-slot functional
on the entire normalizable single-graviton Laurent sector,
including tangent jets. The test family separates every one
of its modes. With the generating boundary field it gives the
full coefficients of $\operatorname{Tr}(dC)^p$. For coincident
odd and tangent parameters the determinant identities after
exponentiation give exactly the finite-rank moment algebra.

We use a regular bulk input and an explicit compact test. We
specify both, including the orientation of the odd parameters.
The compact test reads a coefficient and need not itself be a
physical closed state. The construction uses neither a cut in
a color word nor a distinguished edge, and it makes no assertion
about a nonprotected input or two arbitrary products at different
parameters.

## The three slots

Write $x=(x_1,x_2)$ and $w=(w_1,w_2,w_3)$ for tangent and normal
coordinates. Denote the corresponding odd vectors by $v_a$ and
$\theta_i$ and put $P_{\rm tan}=v_1v_2$. In this calculation
$\theta$ also denotes the odd coordinates of the
[D3 generating form](../../../../sources/LLC_main.tex#L4119).
Use $U$ and the normalized linking integral of the
[scalar case](bulk-cycle.md#normalization-and-pairing).
Recall the [linear Laurent correspondence](../../NOTE.md#2-bulk-single-particle-states-drv-chk-at-t0).
On the angular row, take holomorphic tangent coefficients and
the basis $\partial_w^\alpha U$ in the normal Dolbeault factor.
The map $J$ to forms has rules
$$
 \partial_w^\alpha U\longmapsto y^\alpha,\qquad
 y_i=d\theta_i,\qquad
 (v_1v_2,v_2,v_1,1)\longmapsto(1,dx_1,-dx_2,-dx_1dx_2).
                                                               \tag{1}
$$
Here $y$ commute and $dx$ anticommute. Keep the $\theta_i$
and all coefficients in their given order, using the graded
sign when moving them. The tangent map is even. In particular
$J\partial_{v_a}=dx_a J$ and $J\Delta=dJ$ for
$d=\sum_i y_i\partial_{\theta_i}+\sum_a dx_a\partial_{x_a}$.

Let $F$ be an angular mode with $J F=\Psi(x,\theta;y,dx)$
homogeneous of form degree $p\ge2$ in $y,dx$, with $d\Psi=0$.
It is closed for the full fixed-flux linearized differential:
the divergence vanishes by (1), and products with the background
have four barred normal differentials in three directions.
The rank-five term is absent. Indeed it would require a term
of $\theta$-degree three with no $dx$, killed by
$\sum_i y_i\partial_{\theta_i}$ separately, which forces that
term to be zero. This checks the minimal primary rank bound.

Introduce commuting parameters $u_i$ and independent odd parameters
$\rho_i,\kappa_{ia}$, and write $h_a=\sum_i u_i\kappa_{ia}$.
For the regular input take
$$
             R=\exp\left(-\sum_i u_i w_i+\sum_a h_a v_a\right)
                                                               \tag{2}
$$
as a formal series. It is a regular closed bulk input.
It has no normal vectors and no tangent dependence. Its
divergence is zero and neither side of a flux bracket can
differentiate the other. The last slot is
$$
              T_\rho=\prod_{i=1}^3(\theta_i-\rho_i)\,
                           \eta_{x_0}\wedge\bar\partial\chi ,
                                                               \tag{3}
$$
in increasing order. Here $\eta_{x_0}$ is a radial compact
tangent $(0,2)$ form of integral one against $dx_1 dx_2$,
centered at $x_0$. Holomorphic coefficients are thus evaluated
at $x_0$ by rotation invariance. Formal jets can be treated
by testing tangent monomials and extracting each Taylor
coefficient. The cutoff is any of the linking cutoffs above.

## Exact measurement

In the same units as the scalar case, the connected cyclic
three-slot answer is
$$
              \boxed{\displaystyle
                   \Psi(x_0,\rho;u,h).}                        \tag{4}
$$
First consider the ordinary polarized wedge trace. Pairing
$e^{-u\cdot w}$ with $\partial_w^\alpha U$ gives $u^\alpha$
by the derivative residue. The coefficient of $v_1v_2$ after
multiplying the four entries on the left of (1) by
$e^{h_1 v_1+h_2 v_2}$ gives
$$
                  1,\qquad h_1,\qquad -h_2,\qquad -h_1h_2.
$$
In particular the last sign comes from moving $h_2$ past $v_1$.
The factor $\prod(\theta_i-\rho_i)$ enforces evaluation at
$\rho$, because multiplication by any further
$\theta_i-\rho_i$ gives zero. Its top coefficient is one.
With the ordered top tangent and normal vectors this gives
(4). For odd external coefficients the same rule follows by
putting them on the right, or polarizing with an auxiliary
odd coefficient to obtain even inputs.

The family (4) separates all these modes. On $u_1\ne0$ one can
realize any two independent odd arguments $h_a$ by setting
$\kappa_{1a}=h_a/u_1$ and the other four entries to zero.
Since the dependence on $u$ is polynomial, this chart suffices.
Varying $x_0$ reads the tangent jets, and $\rho$ reads every
odd coefficient. No choice of harmonic representative beyond
the Laurent class is required. In fact a change by a Dolbeault
boundary drops out by compact support and the linking identity.
At primary level a flux bracket from a regular primitive gives
at most one $y$ or one $dx$: it differentiates the angular form
once or removes one tangent vector. Simultaneous occurrence
of the two is impossible in a single bracket. Terms with
tangent vectors in the primitive either repeat one of the
tangent vectors of $P_{\rm tan}$ or remove one first and
replace it. The primitive is holomorphic on the regular row
by the equation in barred degree one and extends across the
normal origin. Thus the homogeneous degree $p\ge2$ measurement
also descends on the angular classes in the full complex.
One should not apply this argument to identify a missing
degree-one module at fixed flux.

### Why the higher connected terms vanish

Use the [homogeneous unmarked amplitudes](README.md#degree-and-symmetry-hypotheses)
with the ordinary primary heat lines. In a contribution with
genus $g$ and $b$ explicit flux flags the physical slots have
total degree at most $10-2(2g+b)$. They already contain five
barred forms in (2), (3) and $F$ together. The three simultaneous
normal contractions require each normal odd generator somewhere
in these slots, hence total polyvector rank at least three.
If one is absent, insert it in the regular slot, whose rank
is at most two, and apply the simultaneous identity on all
slots. Only the inserted term survives. These two tests exclude
every contribution with $2g+b\ge2$ even with descendant
levels on internal flags.

At $b=1,g=0$ the four primary external slots require two
classical cubic vertices. A single quartic would need a
descendant. The ordinary primary propagator has total barred
degree four. The four inputs have seven barred degrees, since
the flux supplies two more, exceeding the remaining six at
the two vertices. For this last exclusion one uses the actual
primary propagation or an extension with the same barred
degree. The homogeneous total-degree condition alone would
not suffice. At $b=g=0$ only the one cubic remains.

The angular family by itself also solves the homogeneous
primary field equations. For $m\ge1$ angular inputs and
one test, a nonvanishing term needs at least $2m+2$ barred
forms since both tangent barred generators must occur in
the test by simultaneous contraction. It also needs the
three normal odd generators, by the same insertion argument
using a slot with spare rank. If all primary slots are full,
the rank bound of three is automatic. The total degree is
therefore at least $2m+5$, while the allowed degree is
$2m+6-2(2g+b)$. This excludes $2g+b\ge1$. In a classical
tree rooted at the test two terminal angular inputs wedge to
zero by normal form degree. This leaves just the linear closure.
The claim concerns the angular family alone. A regular slot
and a general angular slot can have a nonzero classical bracket.

## Reading the D3 coefficients

Take the odd universal D3 field $C(x,\theta)$ with $Q_0 C=C^2$.
Use the scalar-displacement units in which (1) and the normal
[translation](translations.md#odd-translations) are written.
Let the angular field have generating form
$$
                         J F_C=\operatorname{Tr}_N e^{dC}.
                                                               \tag{5}
$$
The degree-$p$ coefficient is $\operatorname{Tr}_N(dC)^p/p!$.
It is $d$-closed since $d^2=0$. Its angular representative is
also obtained by applying the ordered exponential of
$$
            \sum_i(\partial_{\theta_i} C)\partial_{w_i}
                       -\sum_a(\partial_{x_a}C)\partial_{v_a}
$$
to $U P_{\rm tan}$ and tracing on colors. The derivatives
displayed on the right never act on the matrix coefficients.
Equation (1) turns each application into left multiplication
by $dC$, including the minus sign from moving an odd tangent
coefficient across $dx_a$. Thus this is the formal extension
of the [line deformation](../../annular-ward/backreaction.md#4-genuine-bulk-translations-of-the-backreaction)
to all orders in its generator. A line generator scaled by
$1/(2\pi\mathrm i)$ scales degree $p$ by $(2\pi\mathrm i)^{-p}$.
Here (5) specifies the single-trace normalization. It is
also forced from the ordinary abelian exponential by symmetric
color polarization: for a fixed coefficient of $dC$, the
entries of the even matrix $dC$ commute in the coefficient
algebra. An invariant polynomial on a single such matrix is
fixed by its values on diagonal matrices by polynomial density.
Polarizing that polynomial gives the asserted trace after
substituting the even entries. This uses a single-matrix
character, without a bracket of arbitrary matrix-valued
polyvectors.

For a polynomial $f$ in three commuting variables use the
regular probe $f(-w+\kappa v)$ where
$(\kappa v)_i=\sum_a\kappa_{ia}v_a$.
Extracting exponential coefficients in (2) and (4) gives
$$
 \begin{aligned}
       \Lambda(f)&=\operatorname{Tr}_N\operatorname{Sym} f(B),\\
       B_i&=\partial_{\theta_i}C(x_0,\rho)
                         +\sum_a\kappa_{ia}\partial_{x_a}C(x_0,\rho).
 \end{aligned}                                                  \tag{6}
$$
The derivative in the second line acts before odd evaluation.
In particular for $f(z)=(u\cdot z)^p$ the result is all of
$\operatorname{Tr}_N(dC)^p$ evaluated as in (4). This proves
surjectivity onto all component readings by the separating
argument. The same normalized mixed disk inputs give (6)
from the [ultraviolet mixed cycle](mixed-cycle.md#the-two-limits).
Indeed replace its universal background by
$$
       C\left(x+x_0+\left(\sum_i\theta_i\kappa_{ia}\right)_{a=1,2},
                        \theta+\rho\right).
$$
It is still independent of $w$, has no exterior multiplication
generators and obeys the classical superfield identity.
The single-contraction coefficient at the tangent origin is
exactly $B_i$. The full heat calculation applies with these
three even matrices, including the cancellation of the
auxiliary self components. Here the mixed calculation uses the
regular function $f$ of the *displaced* arguments, accounting
for the minus in the regular bulk probe.

## Finite rank for common parameters

Keep all of $x_0,\rho,\kappa$ common to the connected components.
At $x_0=\rho=0$ the three $B_i$ are the scalars plus odd
parameters times the two first ghost jets. These matrices
belong to the [minimum row](../perpendicular/ghost_period.md).
The Wick map takes (6) to
$$
            \sum_{j=1}^N f\left(
                 a_j+(\kappa_{i1}X_j+\kappa_{i2}Y_j)_{i=1}^3\right),
                                                               \tag{7}
$$
where $a_j$ are the scalar triples and $X_j,Y_j$ the odd
diagonal ghost entries. For a power of a linear form the
off-diagonal scalar covariances in the same letter cancel
and the ghost jets are already diagonal. Polarization gives
(7). Wick evaluation is multiplicative on this row. Its
ordinary product agrees with the marked quantum product here
by the absence of partner letters.

Odd translation and common holomorphic tangent translation
carry this result to (6) at arbitrary $\rho,x_0$. They
commute with the full supercharge and the marked product.
Indeed the odd-coordinate differences in the inverse pairings
and the even-space differences in the kernels are unchanged,
and the integrations are translation invariant. The formal
tangent translation is read coefficientwise. The odd
[translation signs](translations.md#odd-translations) give
exactly the indicated $\partial_{\theta_i}C(x_0,\rho)$.
Consequently the common-parameter products are quantum cycles,
and literal multiplication still gives the marked product
on them.

For instance for every polynomial matrix $P$ of size $k$
the class
$$
                      \exp\Lambda(\log\det(I+tP))
$$
is polynomial of degree at most $kN$. At the parameter origin
this follows by applying (7) to the connected logarithm and
multiplying the ordinary determinants over the $N$ triples.
The translated assertion follows by the preceding covariance.
More precisely the algebra generated by (6) over the formal
parameter ring has exactly the
[polarized finite-rank relations](bulk-moments.md#the-exact-ring-including-nilpotent-tests).
Those relations hold by (7) and translation. For injectivity
use a basis of the multisymmetric algebra. If a linear
combination of its images were zero, take a smallest total
parameter degree with a nonzero coefficient. At that degree
the only classes tested are the pure scalar values of the
basis, independent by the minimum-row result, also absolutely.
This argument includes the exterior parameters, with distinct
ordered monomials kept separate, and works over the formal
loop ring. It gives no assertion about relations among
individual coefficient extractions with different parameters.

For the intrinsic fixed-flux sector use the centered superfield
$C-I\operatorname{Tr}_N C/N$. It obeys the same classical
identity since the trace of $C^2$ is zero and the removed
term is an odd scalar matrix. Equation (5) has prescribed
constant $N$ and vanishing degree one. The centered version
of (7) subtracts the corresponding means, and the same proof
gives the centered moment algebra. With the full matrix
superfield, all the higher coefficients of (5) still give
the stated single-graviton measurements. Using the complete
determinant formula then requires the degree-one data as
separate center variables, as in the
[scalar comparison](bulk-cycle.md#the-cohomological-range-of-the-measurement).

## Exact checks

The [program](bulk-gravitons.py) computes all 32 exterior
coefficient readings of the regular and compact tests. It then
uses four matrix-valued superfields with independent odd
coefficients and both first tangent derivatives. On the angular
side it iterates the ordered Hamiltonian above (6) on the bare
tangent bivector. The normal derivatives use the exponential
residue $u$. It multiplies by the two test inputs in the exterior
algebra and extracts the oriented five-vector. Independently the
coefficient of a new odd $\epsilon$, moved to the left, in
$C(\epsilon h,\rho+\epsilon u)$ gives the boundary matrix.
Every entry of the first eight powers agrees before taking the
color trace, and none of the angular expansions has a rank-five
term. The code also counts all 400 three-slot combinations
containing the required normal generators and checks the angular
equation bound on primary tuples through six inputs, grouped
by degree and union of normal indices.

Reproduce the [record](bulk-gravitons.json) from this directory.

~~~sh
python3 -B bulk-gravitons.py | cmp - bulk-gravitons.json
~~~
