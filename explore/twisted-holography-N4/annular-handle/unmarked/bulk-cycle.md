# A scalar determinant probe on the punctured fivefold

There is a closed-channel calculation of the
[ultraviolet mixed-cycle class](mixed-cycle.md#removing-the-reference-in-cohomology)
which needs no choice of heat profile. It uses the ordinary
unmarked cyclic cubic and its canonical compact linking
measurement. We will separate three questions.

* **Given** the finite-rank scalar moments and the two-term
  auxiliary differential in determinant frames, the answer is
  intrinsic. It agrees with the mixed calculation, to every
  order in the external family. No handle term contributes to
  this measurement.
* In the normalizable primary sector the bulk calculation sees
  the fixed flux and the centered moments of degree at least
  two. The center of mass of unrestricted matrix colors is a
  separate datum.
* The bulk field equations alone permit far more multipoles.
  The [moment criterion](bulk-moments.md) identifies the precise
  additional finite-rank restriction for this scalar comparison.
  Nor does the action alone designate an auxiliary differential
  to probe. Thus the construction does not identify the general
  interacting source without extra data.

## Normalization and pairing

Use tangent coordinates $x_1,x_2$, normals $w_1,w_2,w_3$ and the
[ordered angular normalization](../../annular-ward/backreaction.md#1-the-bulk-boundary-condition).
For the holomorphic vector generators $\xi$ put
$$
 P_{\rm tan}=\xi_{x_1}\xi_{x_2},\qquad
 \Xi=\xi_{w_1}\xi_{w_2}\xi_{w_3},\qquad
 U=-2|w|^{-6}\iota_{\sum_i\bar w_i\partial_{\bar w_i}}d^3\bar w .
$$
Thus $U$ represents $1/(w_1w_2w_3)$ with the residue sign fixed
by
$$
      (2\pi\mathrm i)^{-3}\int
                    \bar\partial\chi\wedge U\wedge d^3w=1
$$
for a radial cutoff $\chi$ zero near the origin and one outside
a ball. Use a compact tangent $(0,2)$ form $\eta$ of integral
one against $dx_1 dx_2$. It can be taken to be a radial
coefficient times $d^2\bar x$. The compact test is
$T=\Xi\,\eta\wedge\bar\partial\chi$. It is the normal
connecting form of the constant one and the tangent integration
class. Take the polarized cubic with ordered arguments
$F=H P_{\rm tan}$, a regular scalar $f(w)$ and $T$.
In units of its value on $U P_{\rm tan},1,T$ this is
$$
        \Lambda_F(f)=(2\pi\mathrm i)^{-3}
                \int \bar\partial\chi\wedge H f\wedge d^3 w.   \tag{1}
$$
Indeed $P_{\rm tan}\Xi$ is the ordered top vector, and the
two tangent form degrees cross an even number of factors.
The six polarizations cancel the cubic factorial. The units
remove just the common trace normalization. This is the
[three-slot sharpness test](README.md#the-exterior-degree-obstruction)
with a regular scalar argument. No distinguished propagator,
two-sided color insertion or choice of ordering at a cut enters.

Take the angular multipoles
$$
 F=\sum_{\alpha\in\mathbb Z_{\ge0}^3}
      \frac{(-1)^{|\alpha|}}{\alpha!}
      M_\alpha\,\partial_w^\alpha U P_{\rm tan},
                      \qquad M_0=N.                            \tag{2}
$$
All infinite formulas are understood degree by degree. For
polynomial $f=\sum f_\alpha w^\alpha$ this gives
$$
                       \Lambda_F(f)=\sum_\alpha f_\alpha M_\alpha.
                                                               \tag{3}
$$
In fact the Laurent coefficient of
$\partial_w^\alpha U$ is
$(-1)^{|\alpha|}\alpha!\prod_i w_i^{-1-\alpha_i}$.
Equivalently commute each holomorphic derivative through the
residue by integration by parts. Terms from differentiating
$\bar\partial\chi$ are $\bar\partial$ of compactly supported
forms and integrate to zero. The difference of two cutoffs
is compactly supported away from zero and drops out by the
same argument. Only the integral of $\eta$ matters. This
also gives a definition of (1) entirely in Laurent coefficients.

### The cohomological range of the measurement

Use the punctured differential
$\bar\partial+v\Delta+N\{U P_{\rm tan},-\}$, with $v$ the
descendant variable. The regular scalar and (2) are closed.
There is no tangent dependence, no normal vector to contract,
and a flux bracket has either a tangent derivative on the scalar
or repeated tangent directions. A regular scalar at level zero
cannot be changed by a boundary in this complex. For the angular
sector work first at level zero. A boundary can add a
Dolbeault-exact term or a flux bracket with a regular vector.
The vector is holomorphic since the degree-one barred component
of the boundary must vanish, and it extends over the removed
normal origin. As in the
[linear state calculation](protected.md#normal-laurent-modes-and-their-coefficient-pairing),
a flux bracket can raise the pole order by at most one.
Thus the coefficients of (2) with $|\alpha|\ge2$ are intrinsic
to the class, also before reducing modulo $v$. The flux is
specified separately. Equivalently pair the varying part
against functions vanishing to order two. Formula (1) on this
sector is unaffected by adding the indicated boundaries.

In contrast a constant normal translation $V=\partial_{w_i}$
has differential $-N(\partial_{w_i} U)P_{\rm tan}$. One cannot
recover an unrestricted dipole from that class when $N\ne0$.
For the intrinsic centered answer take $M_{e_i}=0$, with $e_i$
the three unit multi-indices. A linear part of $f$ then makes
no contribution. One may use (1) on specified representatives
with a nonzero dipole if a displacement of the center is given.
The compact test in this derivation measures a coefficient
on the stated sector. We do not assert that $T$ by itself is
a state of the full flux-twisted complex.

## Exclusion of higher connected interactions

The inputs in this argument are independent of the tangents.
Use translation-invariant kernels there, and the
[homogeneous unmarked graphs](README.md#why-the-graph-amplitudes-obey-these-conditions)
with tangent rotation weights retained. More precisely an
unshifted genus-$h$ vertex requires total weight $2h-2$ in
each tangent coordinate, a closed edge consumes weight $-2$
and external flux flags have weight $-1$. For the classical
wedge trace the top tangent polyvector and the top tangent
barred differential each supply $-1$. In the
[flat positive-genus vertices](../../../iib-bcov/README.md#all-genus-primary-vertex-from-the-worldsheet)
the $2h$ period differentials for each target coordinate add
$2h$ holomorphic derivatives per coordinate. The same counting
works on descendant slots with the wedge trace. These conditions
are sufficient for the comparison, independently of the
coefficients of those vertices. Use ordinary primary internal
lines with one holomorphic divergence and an equivariant
Dolbeault homotopy. For additional regularized contacts one
needs the same identities.

A connected genus-$g$ diagram with $b$ explicit flux flags
therefore requires total weight $2g-2+b$ in **each** tangent
direction, by the connected Euler identity. For $F,f,T$
the input weight is $-2$, using the radial $\eta$. Hence
$g=b=0$. A tree with three slots and valence at least three
is exactly the one cubic. This proves that (1) receives no
higher connected contribution in this prescription. There is
no product of singular distributions on the removed locus
in the remaining calculation since $T$ has annular support.

There is a complementary check on the field equations. Take
any number of tangent-independent angular inputs and regular
scalars, all primary. At positive genus their homogeneous cyclic
operation with one additional test is zero. In fact the
simultaneous barred tangent contractions force both barred
tangent generators to be present in the test. If one were
absent, insert it in the test and apply that contraction,
as in the linked exterior argument. Translation invariance
means that the dependence on a compact tangent test coefficient
is a multiple of its integral. Indeed the resulting distribution
has both real derivatives in each tangent coordinate zero,
hence is constant there. A radial coefficient of the same
integral therefore suffices. Its test weight is at most $-1$
in each direction, and the other inputs have nonpositive
weights. This contradicts the required nonnegative weight at
positive genus.

At genus zero expand any background fluxes as ordinary angular
leaves. With only primary external slots and primary internal
lines every vertex is cubic. Root the tree at the test.
At any terminal vertex the product of two ordinary inputs
is annihilated by the holomorphic divergence. Two angular
inputs already wedge to zero. The product of two scalars has
no vector, and an angular input times a scalar has only tangent
vectors with tangent-independent coefficients. This proves
vanishing after applying the divergence on the outgoing line,
or on the Euler derivative in the one-vertex Hamiltonian. It
also applies if the divergence acts after a componentwise
homotopy preserving tangent translations and tangent vector
labels. The primary pairing with all compact tests of ranks
zero through four detects every positive-rank Euler derivative.
Rank zero is already killed by divergence. Together with
linear closure this proves the claimed vanishing of the
nonlinear Hamiltonian on these primary backgrounds. It does
not give vanishing of the cyclic cubic (1) before applying
the outgoing divergence. The calculation takes place on the
punctured fivefold. It imposes no equation on independent
defect vertices at the omitted locus.

## The two-term determinant and the centered comparison

For the two auxiliary bundles in fixed determinant frames the
differential $I+t m(w)$ has determinant-line map given by its
top exterior power. In the formal neighborhood of the identity
this gives the regular scalar
$$
                     f_t(w)=\log\det(I+t m(w)).                \tag{4}
$$
This logarithm is coefficientwise polynomial and has zero
constant term in $t$. Taking the plus sign uses the odd
integrating pair for a unit spatial column, so a single
constant line contributes $1+t m$ in rank one. Reversing
the determinant-line orientation would reverse the sign.
One can also characterize (4) by evaluation on the fibers. An additive scalar on products of invertible matrices,
vanishing on determinant-one matrices and equal to the
formal logarithm on a line with unit spectators, is (4).
Factor off the diagonal matrix with first entry the determinant
to verify this directly. This construction specifies which
regular scalar to insert from the auxiliary data. The
source-free closed action does not specify such data.

Let $a_i$ be the three scalar values for color $i$, in the
[Wick coordinates](../perpendicular/ghost_period.md). For
centered data $\sum_i a_i=0$ use
$$
            M_\alpha=\sum_{i=1}^N(-a_i)^\alpha.
$$
These are the flux moments of unit sources displaced to
$w=-a_i$. In the formal displacement expansion the sum of
translated angular forms is
$\sum_i\exp(a_i\cdot\partial_w)U P_{\rm tan}$.
The sign follows from the [moving Koszul zero](../perpendicular/tachyon.md).
This is a sum of equal charges, fixed by the integral of
the unit linking class on each line. It is also the ordinary
trace character of multiplication on a length-$N$ normal
module with those joint eigenvalues. Commuting matrices over
the complex numbers can be put in simultaneous triangular
form by repeatedly taking a common eigenline and passing to
the quotient, so nilpotent extensions do not change that
character.

For a matrix-valued D3 scalar triple $\gamma$ use the cycle
$M_\alpha=(-1)^{|\alpha|}
\operatorname{Tr}_N(\operatorname{Sym}\gamma^\alpha)$.
The relative Wick map takes it to the displayed moments.
Centering means imposing $\operatorname{Tr}\gamma^i=0$ on
these scalar values, or subtracting the mean from every
scalar before evaluation. Equations (1)–(4) now give
$$
 \begin{aligned}
  \Lambda_F(f_t)
    &=\operatorname{Tr}_N\operatorname{Sym}
            \big(\log\det(I+t m(-\gamma)^{\mathsf T})\big),\\
  W\exp\Lambda_F(f_t)&=\prod_i \det(I+t m(-a_i)),\\
  [t^{kN}]W\exp\Lambda_F(f_t)&=\prod_i \det m(-a_i).
 \end{aligned}                                                  \tag{5}
$$
On the first line the determinant is taken on commuting
arguments before symmetrization. The exponential uses the
ordinary product of scalar cycles, equal here to the physical
marked product because there are no partner letters. It
assembles disconnected copies of the connected measurement.
The first line agrees already as a chosen cochain with the
[unreduced mixed trace](mixed-cycle.md#the-two-limits).
The last line is the frame-invariant class. The same formulas
apply to uncentered scalar data as measurements of the specified
displaced representative, subject to the dipole limitation above.

The finite-rank character, including the multiplicity of each
unit of charge and the determinant-line convention, is a
specific input. In particular the absence of loop terms in
the closed measurement does not select an ultraviolet or
infrared prescription for a different open integral. The
[sharp cutoff test](mixed-cycle.md#a-sharp-cutoff-test)
distinguishes them in the absolute cohomology of the same
target.
