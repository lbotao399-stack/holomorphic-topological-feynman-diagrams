# Two-loop cancellation on flat eleven-dimensional jets

Use the [unrooted heat coefficient](../../collaboration/current_complex/README.md#nonzero-integrated-order-g-obstruction-on-the-three-plus-six-cycle)
$\mathcal O_g$ of $\hbar^2$ on $\mathbb C^5\times\mathbb R$, with
cubic coupling $g$. Use the [unit curvature vertex](../README.md)
$J$, its coefficient $\lambda$, and the [local seven-input
primitive](constant-forms/ward.md) $K$ with
$Q_g K=-\{J,J\}/2$. Here $Q_g$ is the classical differential
and braces denote the local BV bracket.

For the consistent graph sum, the **whole local obstruction**
has the following class in translation-invariant full-wedge
functionals, modulo holomorphic total derivatives:
$$
 \boxed{\ [\mathcal O_g]=
 -\frac{g}{1024\cdot24^3\pi^{10}}\,[\{J,K\}]\ .\ }             \tag{1}
$$
Consequently $\hbar^2\mathcal O_g+\lambda^3\{J,K\}$ admits a
local primitive if and only if
$$
 \boxed{\lambda^3=\frac{g\hbar^2}{14\,155\,776\pi^{10}}.}    \tag{2}
$$
This is the [oscillatory calibration](../walker/calibration.md).
It uses the specified lower-order vertices and the zero
one-loop branch. No further twist or localized background is
needed. The [strict symbols can differ](constant-forms/planar-nine/README.md)
even when (2) holds.

## Why one cycle suffices

First put $g=1$. The strict fields are the divergence-free vector
$X$ and closed two-form $F=\partial\gamma$ in the source volume.
Both terms are closed ten-input cochains of principal weight 25.
For the bracket use $Q_gJ=0$, the equation for $K$ and Jacobi.
For the graph use [BV consistency](../../collaboration/current_complex/README.md#translation-descent-for-the-field-strength-cochain)
on the stated branch. More explicitly, in the [local graph
equation](../../../../subject/foundations/bv/marked/README.md#the-signed-identity-before-imposing-the-equation),
at order two the two-stage identity on integrated interactions
gives $Q_g\mathcal O_g=0$. The tree equation and the one-loop
bracket vanish. Equivalently, the order-two square on local
operators is the Hamiltonian derivation of this curvature, up
to the common sign. Commuting that square with $Q_g$ and using
nondegeneracy gives the same closure modulo total derivatives.
There is no field-independent term in these degrees.

The [ten interior momentum columns](../../VERIFY.md) differentiate
every vector and, after [extracting each field strength](../../collaboration/gamma_ward.md),
every form. For the bracket use the [Euler derivative
calculation](constant-forms/ward.md#2-why-these-equations-imply-the-full-primitive-equation).
Thus inserting either a constant vector or a constant form gives
zero. Commuting constant-form insertion with $Q_g$ gives the
linear action $D_f$ for that constant form $f$. Both cochains
therefore satisfy all ten equations $D_f C=0$.

Let $B'$ be the integrated complex imposing the ten equations
and vanishing on constant vectors. At arity ten the
[translation comparison](constant-forms/tower/translation.md)
and the [two bracket minors](uniqueness/brackets/) give
$$
 H^{10}(B')_{25}\cong H^{15}(E(5|10))_{15},\qquad
 \dim H^{10}(B')_{25}=1055-355-699=1.
$$
This map uses the subcomplex with constant-vector insertion zero.
It needs no vanishing assertion on $H^{12}(E(5|10))_{20}$.

On the conserving three-plus-six cycle the [five contributions](../../collaboration/current_complex/README.md#nonzero-integrated-order-g-obstruction-on-the-three-plus-six-cycle)
and the [two current insertions](README.md#both-cycles) give
$$
\begin{aligned}
 \langle\mathcal O_g\rangle
 &= -\frac{g}{4096\pi^{10}}
 \left(
 \frac{3568529267}{12168702}
 +\frac{390374345071}{1338557220}
 +\frac{130687286941}{514829700}
 +\frac{1673839750871}{20078358300}
 +\frac{344930551643}{4015671660}
 \right)\\
 &=-\frac{1008g}{4096\pi^{10}},\\
 \langle\{J,K\}\rangle
 &=60480\,\frac{-66560+96512}{520}=252\cdot24^3.
\end{aligned}
$$
The cycle kills boundaries even in potentials. Its restriction to
this one-dimensional group has zero kernel. The ratio proves
(1) on strict fields at $g=1$ and proves necessity of (2) for
all couplings. [Arithmetic replay](uniqueness/brackets/comparison.py)

## Polynomial dependence on the coupling

Write $w$ for form count. The $g$-independent part of $Q_g$
preserves $w$, and its coefficient of $g$ raises $w$ by two.
The graph with $s+1$ cubic form vertices contains $2s+1$ forms.
The mixed bracket has that same count at order $g^s$, since
sewing removes one potential. In particular the coefficient
of $g^0$ of the graph is absent by the [edge count](../../collaboration/constant_nu.md).

Choose an even primitive $B$ at $g=1$ for the sum of the two
terms moved to the left of (1). It has nine inputs. Project it
to odd $w$ and multiply its component at $w=1+2s$ by $g^{s+1}$.
Then, with $B$ now denoting this polynomial primitive,
$$
 Q_g B=\mathcal O_g+
 \frac{g}{1024\cdot24^3\pi^{10}}\{J,K\}.                       \tag{3}
$$
Indeed the contribution from $w-2$ acquires the extra factor
$g$ from the differential. In $D_f B$ the terms reducing and
increasing the count by one likewise have respective factors
$1$ and $g$. This proves all ten Ward equations on the strict
primitive, as well as vanishing on a constant vector.
It does not impose insertion zero for a constant form on $B$.

Count derivatives on the potentials, including the one in each
$F$. At arity $n$ and derivative order $d$ the weight is
$2d-2n-w$. The five orders in (3) are
$$
\begin{array}{c|rrrrr}
 w&1&3&5&7&9\\ \hline
 \text{power of }g&1&2&3&4&5\\
 d\text{ in }B&22&23&24&25&26\\
 d\text{ in }Q_gB&23&24&25&26&27 .
\end{array}
$$
In particular there is no division by $g$. This proves a
polynomial identity of classes, including specialization at zero.
The one-dimensional group calculation itself uses nonzero coupling.

## Restoring the density without a scalar potential

Use the [source variables](../density.md) $\rho=1-\nu$ and
$X^a=\mu^a/\rho$ with $a$ a vector slot. Keep $F$ closed.
In these variables, with $D_a$ the total derivative,
$$
 Q_g\rho=-D_a(\rho X^a),\qquad
 Q_g X^a=-X^b D_bX^a+\frac{g}{2\rho}(F\wedge F)^{\sharp a},
 \qquad Q_g F=-\mathcal L_XF .
$$
Here $\sharp$ is the source inverse volume. We can retain $F$
as a field strength, with no scalar $\beta$ and at least one
derivative on every $X$ in an integrated representative.
Indeed, undifferentiated $X$ in the variation of such a density
appears only in the common transport. Integration by parts
replaces this transport by multiplication by $D_aX^a$.

We give the lifting argument since the momentum of a form slot
cannot simply be eliminated while keeping its closed-form module.
Filter by total number of fields, **including** $\nu$. The
leading differential sends $\nu$ to $D_aX^a$ and kills the
other generators. Before integration the two-term complex for
one density or vector slot is injective on densities and has
cokernel the positive-order transverse vector module. Indeed at
momentum $p_a$ it is multiplication by $p_a$ from the polynomial
ring to vector coefficients vanishing at $p=0$. Its cokernel is
that submodule modulo the momentum line. Tensor over independent
momenta, including the unchanged closed-form coefficient modules.
The projection onto the strict quotient is a quasi-isomorphism.

This remains true modulo total derivatives for at least five
polarized slots. In each term both before and after taking the
slot cohomology the modules are locally free off their individual
origins and have depth at least one at the respective origins. For
the transverse module use its embedding in the exterior square
by wedging with $p$. The positive-order restriction is a
submodule. For the form module use its embedding into potential
coefficients. Thus after tensoring the five total momenta are
regular by the [momentum lemma](../../collaboration/current_complex/README.md#translation-descent-for-the-field-strength-cochain).
Taking the total momentum Koszul complex in either order proves
the assertion. Graded polarization and special-linear invariants
are exact. Hence the kernel of strict restriction is acyclic
for this leading differential on the integrated symbols.

For clarity, the inputs to this lifting argument can all be
taken in the stated modules.

* In a graph $\beta$ is excluded by the two-letter vertex test.
  A surviving $\mu$ occurs at an interior vertex as
  $\mu/\rho=X$ and is differentiated by its momentum column.
  The other vertices may carry arbitrary density momenta.
  The exterior derivative on an external $\gamma$ at a
  $\mu\mu\partial\gamma$ vertex is explicit. At a cubic form
  vertex use the [local Ward identity](../../collaboration/gamma_ward.md).
* Start $J$ with its five-field polynomials. For its Euler
  derivatives the [independent-momentum argument](constant-forms/ward.md#2-why-these-equations-imply-the-full-primitive-equation)
  puts the remaining potentials in field strengths and the
  remaining vectors in differentiated jets. Its potential
  derivative is divergence-free. In varying $\gamma$ drop
  the gradient against this derivative, so only $-\iota_X F$
  remains. This gives the field-strength expression for the
  error. Inserting a constant vector in the error gives a total
  translation of the five inputs, hence zero. This can be
  checked in potentials because the other five slots ensure
  injectivity of the balanced field-strength embedding.
  The two conditions hold in a common representative by the
  [translation kernel argument](constant-forms/translation.md#the-translation-condition-and-the-complexes).
  At six slots at least one is a form, of depth at least two
  from the exact sequence into the free potential module with
  quotient the momentum ideal. Thus the balanced depth is at
  least $5+2-5=2$, enough to extend sections through the origin.
  This applies with unrestricted vector directions before
  imposing the divergence condition. The extra term from
  $1/\rho-1$ in $Q_g X$ multiplies only the vector Euler
  derivative.
* Use the seven-input solution for $K$. The corrections for
  both $J$ and $K$ may be taken in the kernel just proved
  acyclic. In the canonical bracket of scalar-free functionals
  the vector derivative is $\rho^{-1}$ times the $X$ derivative.
  Euler derivatives on the other slots preserve their minimum
  derivative orders. This also treats the mixed bracket in (3).
  On strict restriction a vector derivative of a kernel
  correction is a gradient and drops out against the
  divergence-free potential derivative.

Extend the strict representative of $B$ arbitrarily within these
modules. At the least remaining field number the error in (3)
belongs to the restriction kernel and is closed for the leading
differential. Solve there and subtract its primitive. Each step
raises the least error order, giving (3) in the formal field
completion. The same recursion justifies the two earlier lifts,
whose first errors have at least six and eight slots respectively.
An inverse to the leading differential on boundaries replaces
one vector by a density and lowers derivative order by one.
It preserves $w$. The nonlinear insertions add one derivative at
$g^0$ and two at $g^1$. Thus the table remains valid when $n$
counts only $X,F$ and all derivatives of $\nu$ are included in
$d$. In particular the completion is local with bounded derivative
order even at arbitrary density multiplicity.

## Which orders of the master equation vanish

Give $\lambda$ degree two and $\hbar$ degree three, with $g$ of
degree zero, and impose (2). The corrected interaction is
$$
 I+\lambda J+\lambda^2 K-\hbar^2 B .
$$
At zero topological momentum every one-loop operation vanishes,
including the one with one insertion of $J$. Indeed reflection
of the relative real coordinates supplies one minus sign per
edge and one per integrated non-root vertex, hence total sign
$(-1)^{|I_{\rm edges}|-|V|+1}=-1$ at one loop. Holomorphic
derivatives and the full-wedge vertices respect the reflection.
This is the [odd-loop heat identity](../../../../subject/foundations/bv/heat/README.md).
Through degree six the possibly nontrivial corrections to the
master equation therefore reduce to
$$
\begin{aligned}
 &\lambda Q_gJ=0,\\
 &\lambda^2\left(Q_gK+\tfrac12\{J,J\}\right)=0,\\
 &\hbar^2(\mathcal O_g-Q_g B)+\lambda^3\{J,K\}=0 .
\end{aligned}
$$
The last line follows from (2) and (3). The relative sign of the
two physical terms depends on the phase in the exponential.
With the real phase of the [same tests](../walker/calibration.md)
the two contributions add and the residual pairing is
$-63g\hbar^2/(128\pi^{10})$.

This proves existence in the flat local theory at the specified
orders. The rank certificates do not tabulate the nine-input
coefficients of $B$. Identifying an entire untwisted quantum
effective action, or solving the next order of the mixed
deformation, requires additional input.

[Independent dimension bound](../../../../subject/verification/v12sugra/README.md)
and [coefficient and phase checks](../../../../subject/verification/v12sugra/coefficient.md)
use the stored large determinant residues and the individual Wick integrals.
