# Local mixed action with any number of closed inputs

Use the [compactified heat complex](README.md), defining trace
of $\mathfrak{so}(8)$ and the [degree in $\tau$](forward.md).
A mixed coefficient here is one with at least one open slot.
We include any number of closed two-forms and moving scalars,
with **no** transversality requirement. The coefficients without
a closed input are also included.

**Theorem.** There is a positive-length solution on the full
complex with the following local initial conditions.

* At degree $-2$ take the leading sphere.
* At degree $-1$ take the leading gauge cubic and disk and
  **also the corrected sphere** in (1) of the
  [affine representative](../auxiliary/representative.md).
* At degree zero, on all mixed coefficients take (1) of the
  [one two-form solution](one_eta.md) plus the holomorphic
  disk below.

In particular all mixed initial coefficients at degree zero
with at least two external two-forms vanish. The extra sphere
is essential to the construction. We assign it degree $-1$
because joining it by a closed line to the ordinary disk
must contribute at degree zero. This changes the pure closed
data at degree $-1$ relative to the earlier construction.
We also use the freedom to add a Dolbeault-closed disk in
the one-two-form sector. The theorem makes no locality claim
at degree zero for pure closed inputs or at positive degrees.

## The additional disk

Use $N=1/(8\pi^3)$, $F=Z_0 Z_1$ and $G=(1-\lambda F^2\phi)^{-1}$.
Write $U=G V$, $\iota_V\Omega=\eta$ with $\Omega$ the meromorphic
volume, $A=\sqrt G\,FX$, $B=\sqrt G\,FY$ for the two weighted
gauge labels, and $t=\partial\log G$. In the first chart put
$q=dz/z$ and $f_U=q(U)$. In the following polarized disk formula
the order is vector, first gauge, second gauge, with the metric
pairing between the last two understood. Use the same integrated
top coefficient as for the [flat moving disk](../../../physics/anomalies/ks-exchange/first_scalar.md).
The disk to add is
$$
 \boxed{\displaystyle
        \frac{\lambda N}{4}\int B\,\beta_U\wedge\partial A,\qquad
        \beta_U=-\tfrac12\gamma_U-\tfrac12(t+q)\wedge\partial f_U .} \tag{1}
$$
Here
$$
 \gamma_U=\partial(t_i+2q_i)\wedge\partial U^i+
       \tfrac12(q\wedge\partial(t(U))-t\wedge\partial f_U).
$$
The index $i$ runs over the three local holomorphic coordinates.
Both $\gamma_U$ and $\beta_U$ are $\partial$-closed by the
formula, so the ordered gauge slots alternate by parts.
At zero scalars $\beta_U=q\wedge\partial f_U/2$.

**Gluing.** The [affine formula](../auxiliary/representative.md#derivation)
gives the inversion shift of $\gamma_U$ as $2t\wedge\partial f_U$.
Both $q$ and $f_U$ reverse sign, so (1) is invariant. Since
$U$ is divisible by $z^2$, $f_U$ is divisible by $z$ and
$q\wedge\partial f_U$ is regular even before using either
gauge zero. The other terms are regular by the same local
calculation as for the affine representative. This proves
regularity at both divisors using their two charts.
The disk and the corrected sphere are holomorphic tensors of
finite jets in each scalar coefficient. They extend across
the missing codimension-two set by the same Hartogs argument
as in the [compactified prescription](README.md#a-finite-scale-solution-and-what-it-fixes).
In particular the differential identities below, tested by
moving derivatives off one slot, extend over the full space.

## The degree minus one identity

Write $S$ for the leading sphere, $B_{\rm lead}$ for the leading
open data, and $R$ for the added sphere. The identity for $R$
is
$$
                      Q R+\{S,R\}^c_0=0 .                          \tag{2}
$$
In fact the Dolbeault part is a total derivative by holomorphy.
The scalar substitution and the one closed edge are precisely
the four-vector calculation for the first correction. In a
flat chart this follows by the [trace calculation](../../../physics/anomalies/ks-exchange/first_scalar.md#four-vectors):
after the variations of the weighted vectors cancel, the
Jacobian satisfies
$$
 M_{[U,H]}=U(M_H)-H(M_U)-[M_U,M_H].
$$
In the alternating sum on four slots the derivative terms cancel
by Leibniz and the remainder is zero by the trace and Jacobi.
The background substitution and inversion preserve this
tree identity, so their average, linear here in the corrected
sphere, satisfies (2). The other negative-degree identities
are those of the [forward solution](forward.md), since $R$
has no open flags.

For precision in transporting the enlarged data, if a connected
graph has $b$ open components with total open loop number $i$,
and $j$ loops after shrinking each open component, the degree is
$$
                         b-2+i+2j+r+v_0 ,
$$
where $r$ counts corrected sphere vertices and $v_0$ the
degree-zero mixed insertions. This follows just as in the
[gauge count](gauge_ward.md#the-diagrams-needed), charging one
additional unit per corrected sphere. For pure closed graphs on
the two sphere types the count is $2j-2+r$. Thus at degree
$-1$ the additional terms are just trees on one $R$ and leading
spheres. All have at least three closed two-form slots, with
arbitrary scalar spectators. They have the rooted estimates
and composition of the other leading trees. At degree zero
with an open component, the only new graphs involving $R$
are trees with one open component and one $R$, hence have
at least two external two-forms. In particular they introduce
no new unmarked loop limit.

## The mixed heat equation

Take the forward degree-zero graphs with open slots, including
the indicated insertions. At positive length write $C_L$ for
this sum, $S_L$ for the leading sphere trees, $B_L$ for the
leading open trees and $R_L$ for the additional sphere trees.
The degree-zero defect on these slots is
$$
 Q C_L+\{B_L,C_L\}^o_L+\{S_L,C_L\}^c_L
 +\tfrac12\{B_L,B_L\}^c_L+\{R_L,B_L\}^c_L
 +\Delta^o_L B_L .                                                  \tag{3}
$$
There is no term from a degree-zero pure closed cochain.
Its bracket with $S_L$ is pure closed, it has no open flags
and its closed bracket with $B_L$ costs positive degree.
These facts apply to transport as well. Thus (3) transports
by trees alone, since the lower defects vanish.

By the [unmarked bounds](polygons_uv.md) all the tree and
unmarked loop sums have the stated limits, and every joining
line in the brackets acts on a smooth rooted tree at one or
both ends. Hence their limits are the local substitutions.
For the last term use the [gauge](marked_uv.md),
[one-disk](marked_disk.md) and [general disk](all_disks.md)
estimates. A nonempty branch outside the heat-marked cycle
gives zero in the limit. On a pure open cycle the two-vertex
term with two disks has no open inputs, while a single gauge
multiplier gives zero by its colour trace. At three vertices
two disks again leave just one gauge multiplier. At four
vertices the only remaining case beyond the zero- and
one-two-form identities is the two-disk box. All larger
cycles have zero limit. In particular no open coefficient
with three or more two-forms needs a further term.

The one-two-form identity survives addition of (1). The
free Dolbeault differential of (1) is zero. In the open
bracket against the gauge cubic, its vector with respect to
$\Omega$ has two-form $G\beta_U$. Since $\partial\beta_U=0$,
the divergence of this vector equals its derivative of
$\log G$. Acting on the three gauge slots and integrating
by parts therefore gives zero as in the [one-vector
calculation](../../../physics/anomalies/ks-exchange/first_scalar.md#which-equations-enter).
The scalar substitution in (1) raises the two-form count.
This leaves only two open and two closed two-form inputs.

## The two-vector cancellation

Work in the first chart. Put $p=\partial\log\sigma$, with
$\sigma=1+|y|^2$ in affine coordinates $y$, and
$\alpha=q-2p$. For the second weighted vector write $H=G W$.
In this section $d$ denotes holomorphic exterior differentiation,
and $D_U=\partial_i U^i$, $\delta U=D_U-2 f_U$. For a covector
$a$ put $a_U=a(U)$, and let $\operatorname{Alt}$ subtract
the expression with $U,H$ interchanged. Divide the mixed
contact by $\lambda^2 N/4$, suppressing the common integral
against $B$ and $dA$. Thus we compare ordinary two-forms.

**1. Curved box.** Write
$\mathcal B_0=-\operatorname{Tr}(dM_U\wedge dM_H)$ with
$M_U{}^i{}_j=\partial_j U^i$. For any $a$ write
$$
 \mathcal B(a)=\mathcal B_0+
    \operatorname{Alt}(dD_U\wedge d a_H)-4d a_U\wedge d a_H .
$$
The [heat mark](all_disks.md#the-mixed-box-and-the-general-four-slot-formula)
gives $\mathcal B(p)$. Indeed a projective change to unitary
centred coordinates has denominator proportional to
$1+\overline y_{\rm centre}\cdot y$. The holomorphic jets of its
logarithmic derivative at the centre agree with those of $p$.
The [Jacobian identity](../auxiliary/README.md#exact-transition)
therefore replaces $dM_U$ by
$$
                dM_U-I\,d p_U-dy\otimes\nabla p_U .
$$
Here $\nabla p_U$ denotes the row of partials of the scalar
$p_U$. A rank-one subtraction pairs to zero with an original
matrix differential by symmetry of second derivatives.
The two subtractions against one another give
$3+1+1-1=4$ in the trace. This proves the formula at each
point. Passing derivatives off the last gauge slot uses the
metric connection and volume. The holomorphic derivatives
commute, the contracted tensors are parallel and the resulting
covariant expression has just the displayed ordinary form in
the centred chart.

**2. The holomorphic disk and sphere.** If the second summand
of $\beta_U$ in (1) is omitted, their contributions give
$-\mathcal B_0$, exactly the mixed equation of the
[affine representative](../auxiliary/representative.md).
In particular these are the active tree terms in (3) involving
the corrected sphere and disk, including scalar replacements.
The following calculation gives the incremental terms.

For an additional two-form $E_H$ linear in the weighted vector
and depending also on $T=\log G$, use the disk with $E_H$ in
place of $\beta_H$. Its contribution is
$$
 \operatorname{Alt}\big(\mathcal L_U E_H+
                \delta_T(b_U)E_H\big)-E_{[U,H]},
       \qquad b_U=\delta U-U(T).                                   \tag{4}
$$
Here $\delta_T(b_U)$ means variation of the scalar $T$ along
$b_U$ keeping the weighted vector fixed. As in the
[ordered tree calculation](../auxiliary/generating.md#two-trees-and-the-scalar-variation),
the open edge contributes the Lie derivative and $-b_U E_H$.
The closed sphere inserts $-[U,H]+b_H U-b_U H$.
The scalar variation supplies $b_U E_H+\delta_T(b_U)E_H+
E_{b_U H}$ before alternation. These terms give (4), including
when $E$ differentiates its vector argument. For a smooth
background covector the Lie derivative acts on that covector
too, by the same integration by parts with holomorphic
derivatives. In particular for any $d$-closed one-form $a$,
$\mathcal L_U a=d a_U$. Also $a_{[U,H]}=U(a_H)-H(a_U)$.

Apply (4) to $E_H=-(t+q)\wedge d f_H/2$.
Because $\mathcal L_U t+d b_U=d\delta U$ and $dq=0$, this gives
$$
 -\tfrac12\operatorname{Alt}\big(d(\delta U+f_U)\wedge d f_H\big)
                   =\mathcal B_0-\mathcal B(q/2).                    \tag{5}
$$

**3. The nonholomorphic primitive.** There is one further
contribution, from the second term of (1) of the
[one two-form calculation](one_eta.md#formula-and-conventions).
The first term there has no vector slot and produces at most
one vector. In the ordered convention used here the second
term has two-form
$$
          E_H=\tfrac12\alpha\wedge d h_H,\qquad
                           h_H=\delta H+\alpha_H .                  \tag{6}
$$
For the conversion, give $H,A,B$ single odd antiholomorphic
factors in that order. In the two polarizations of the gauge
trace the two holomorphic exterior derivatives give a minus
on moving the first odd gauge factor past the second derivative.
The trace multiplier is $2\cdot6$. Moving the three
antiholomorphic factors past the holomorphic volume contributes
another minus. Ordinary integration gives $-i$ times the
ordered top convention, cancelling the $i$ in that primitive.
The resulting coefficient is $\lambda N/8$ on
$h_H\alpha\wedge dA\wedge dB$. Moving the derivative off $B$
gives (6). This checks the polarized disk coefficient. The full
total-degree convention follows by moving the auxiliary
coefficients through the same exterior product, as in the
[defect conversion](../../../../notes/reviews/2026-12-14-box-heat.md#coefficient-defect-and-the-convention-with-auxiliary-factors-on-the-left).

Now $d\alpha=0$ and $h_{[U,H]}=U(h_H)-H(h_U)$ by the
divergence identity. Formula (4) gives exactly
$$
 \begin{aligned}
 \tfrac12\operatorname{Alt}(d\alpha_U\wedge d h_H)
   &=\tfrac12\operatorname{Alt}(d\delta U\wedge d\alpha_H)
                                  +d\alpha_U\wedge d\alpha_H\\
   &=\mathcal B(q/2)-\mathcal B(p).
 \end{aligned}                                                       \tag{7}
$$
The symbol $\mathcal B(q/2)$ is only an algebraic intermediate
expression. No coordinates with that logarithmic derivative
are required. Adding the heat box, the affine contribution,
(5) and (7) gives zero identically for unrestricted fields.
In particular the nonholomorphic primitive required by the
one-disk triangle also supplies exactly the nonholomorphic
part of the two-disk correction.

## Transport and completion

The limit of (3) is now zero on every mixed coefficient.
Transport from a decreasing positive endpoint by the rooted
tree estimates proves (3) identically, also at infinity. There
the mixed degree-zero datum is free-closed. The restriction to
positive open arity is preserved by the free differential,
including its scalar substitution. Thus one may set all pure
closed degree-zero data and all higher data at infinity to
zero and use the [inverse pair transport](forward.md#one-positive-length-solution-with-both-initial-values).
The negative datum now includes $R_\infty$, which is free-closed
by (2) at infinity. For a graph in this inverse transport the
only possibly quadratic vertices have degree zero and positive
open arity. The preceding degree count bounds their number and
the loop number, and the remaining vertices have valence at
least three. Hence the construction is finite in fixed degree
and arity. Transport of the negative and mixed terms is
invertible without knowing the pure closed degree-zero terms
by the same counting as for (3). This yields the specified
initial values in one action.

## A version adapted to a single affine chart

There is also a useful choice without averaging the two
charts. Use the first chart throughout the calculation
and make these two changes together.

* Replace $R$ by
  $-\lambda^2\int G^{-1}S_0(U,H,GL)\,\Omega/2$, with
  $L$ the third unweighted vector and $S_0$ the unshifted
  Jacobian commutator of the affine representative.
* Replace $\gamma_U$ in (1) by
  $\partial(t_i+2q_i)\wedge\partial U^i$.

On the other chart use the **pullback** of these formulas.
In (2) the first-chart choice already solves the identity.
In the two-vector calculation its disk and sphere still give
$-\mathcal B_0$ before adding (5) and (7), by the moving
background substitution in the flat formula. The latter two
calculations have not changed. This proves the same result
once regularity is checked. On the other chart the transformed
Jacobian differs from its ordinary Jacobian by an identity
matrix times a scalar and a rank-one term $-U\otimes q$.
All have at least one zero at the divisor, so the three-vector
product absorbs the volume pole. The transformed two-form
differs from the ordinary second-chart formula by
$q\wedge d(t(U))+t\wedge d f_U$, by the
[explicit covector calculation](../auxiliary/representative.md#derivation).
This is regular since $U$ vanishes twice. The remaining
$(t+q)\wedge d f_U$ transforms by the two sign reversals, and
both resulting terms are regular separately. Extension across
the missing set follows as before. This gives a single
globally defined action without requiring exchange symmetry
of the divisors.

## Exact jet calculation

The [calculation](mixed_ward.py) varies the second gauge slot
out and keeps the independent two-jets of $U,H,T$, the first
derivative of the weighted gauge function $A$ and the three
components of $p$ at $z=1$. These give 76 independent symbols.
The two-jets suffice for the Lie derivative of the second disk
by taking the input functions to be their quadratic Taylor
polynomials. The third derivatives in the differentiated
divergence cancel by the divergence cocycle proved above.
The change to centred coordinates is expanded directly.
Before cancellation the flat and curved boxes have respectively
54 and 432 nonzero monomials. In twice the two-form normalization
of (4), the holomorphic incremental disk gives 144, 176 and
104 terms from scalar variation, Lie derivatives and bracket
insertion, respectively. The nonholomorphic term has 742 and
494 in the last two groups. Their net 378 coefficients cancel
twice the box change one by one.
[Coefficient counts and hashes](mixed_ward.json) can be replayed by

~~~sh
python3 -B mixed_ward.py | cmp - mixed_ward.json
~~~
