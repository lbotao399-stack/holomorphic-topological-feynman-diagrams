# A normalized local primitive for the three-vector heat defect

This continues the [joint quadratic primitive](closed_pair.md)
in the **pure closed** sector of topology degree zero. Use
the [mixed solution](mixed_ward.md) on positive open arity and
its negative degrees. Take the same reference $Z_0$ as in the
quadratic primitive. Write $V$ for the physical vector given
by $\iota_V\Omega=\eta$ and put
$U=G V$ with $G=(1-\lambda F^2\phi)^{-1}$.
We allow arbitrary moving scalar labels and unrestricted
two-forms, working on cochains in the total-degree convention
of [one closed input](one_eta.md).

**Theorem.** There is an explicit regular local initial value
on three pure closed slots, in addition to the quadratic one,
making the master equation through this many pure closed inputs
hold at every length in degree zero. In any affine projective
chart put
$$
 p=\partial\log(1+|z|^2),\qquad
 p_0=\partial\log Z_0,\qquad
 \psi_i=\bar\partial p_i
             =\sum_j g_{i\bar j}\,d\bar z_j ,
$$
where $Z_0$ in the middle expression is the coefficient in
the affine homogeneous frame. Thus $p_0=0$ in the first
chart. Below we denote its components by $(p_0)_i$.
The primitive has **zero evaluation at $p=p_0$**, including
all pure holomorphic derivatives. One may add a separate
holomorphic cubic term. The theorem identifies the part
needed for the three-slot equation and does not set the
four-slot holomorphic initial condition.

## The source to be integrated

Work first **without** any pure cubic initial insertion of
degree zero. Use (10) of the quadratic calculation, whose
local summand is $\lambda^2 J(U,U)/4$. In total odd variables
it has the following ordinary exterior expression with
auxiliary coefficients on the left.
$$
 C_2(U)=-\frac{\lambda^2\kappa_*}{4}
 \int U^i\wedge dz_l\wedge\Theta_0\wedge H^\circ_{il}(U),
 \qquad \kappa_*=-\frac{i}{4\pi^3}.                                     \tag{1}
$$
All quantities are those of (6)–(7) of the
[pair primitive](closed_pair.md#a-joint-local-primitive).
In exterior degrees $(1,1)$ the prefactor minus in (1)
is the first factor of (7). In degrees $(0,2)$ the two
shifted inputs are odd and moving the second auxiliary
coefficient to the left across the first input adds the
minus. Thus the same formula gives all polarizations.

Use the following three trilinear local functionals to form a
single **ordered sum in the master equation**, called $D_3$.

1. Take the cubic part of the differential on (1) by the odd
   left derivation $U\mapsto-\lambda U^j\partial_j U$.
2. Add the open three-disk marked triangle of
   [(6) of the disk calculation](all_disks.md#the-three-disk-open-triangle).
   The traced identity has dimension 28. Use the coupling
   $-\lambda$ per disk and the odd marked trace divisor $-1/2$
   on equal inputs. When using a sum over all six assignments,
   divide by $3!$ on returning to equal inputs.
3. Add the marked sphere triangle from the
   [local heat prescription](closed_uv.md#triangle-coefficient-and-exterior-structure).
   Use the original sphere Hessians and closed pair tensors
   with their signs. More intrinsically one can define this
   third summand by taking the three-site cycle in
   $\Delta^c_L S_L$ and applying the explicit coefficient
   extraction there. Here $S_L$ is the leading sphere tree sum.
   Thus the sign and multiplicity are fixed before taking
   the local limit. The construction below works directly
   on that tensor and does not require a choice of a basis
   of cubic invariants.

For the first step, the pure leading differential on $U$ is
$\bar\partial U-\lambda U^j\partial_j U$. This includes both
the variation of the scalar and the leading sphere bracket.
For example use the derivation given by the free differential,
the leading sphere closed bracket and the leading open bracket.
It squares to zero by the two negative-degree identities
of the [forward solution](forward.md#the-two-leading-orders)
and the graded Jacobi identity. Its action on the weighted
gauge field $A$ is
$\bar\partial A+A^2-\lambda U^j\partial_j A$.
Substitution into its square leaves
$-\lambda(dU-\bar\partial U+\lambda U^j\partial_j U)\cdot\partial A$,
where $d$ denotes that derivation. The second derivatives on
$A$ cancel by oddness. Arbitrary gauge jets off the divisors
prove the claim and smoothness extends it. This also shows
why no independent scalar derivative coefficients occur in
the list. At each fixed degree in the scalar, expanding the
full $U$ in the result is sufficient.

## Why the source is Dolbeault closed

Construct the forward degree-zero pure closed graphs through
three external two-forms, with initial value (1) only. At
zero open arity the defect formula is
$$
 Q C_L+\{S_L,C_L\}^c_L
       +\tfrac12\{R_L,R_L\}^c_L
       +\Delta^o_L B_L+\Delta^c_L S_L ,                                \tag{2}
$$
where $B_L$ is the leading open tree sum, $R_L$ the
degree-minus-one corrected sphere trees and $C_L$ here the
pure closed degree-zero graphs. Every open tree has at least
two open flags, and every mixed insertion of the
[mixed construction](mixed_ward.md) has at least two.
A bracket by one open edge cannot consume all of them.
The bracket of two corrected spheres in (2) needs at least
four external two-forms.

The degree-zero pure graphs through this order consist of
leading closed loops, open disk loops with sphere trees, and
trees on (1) and leading spheres. Indeed a single open component
of degree zero with no remaining open flag must have one cycle
of disks. A gauge cubic would supply excess open flags there.
Two open tree components cannot have zero remaining open flags.
On only sphere vertices the degree is twice the loop number
minus two plus the number of corrected spheres, with the
additional charge two for a degree-zero pure insertion in
place of a leading sphere. This gives the stated list since
two corrected spheres in a tree need four inputs. Scalar
labels do not count as propagating flags.

The [closed pair](closed_pair.md), [longer sphere loops](closed_uv.md)
and [open polygon estimates](polygons_uv.md) give the endpoint
limits of all the unmarked graphs. The bracket with $S_L$
has a smooth rooted source. For the two marked terms the
estimates at one and two sites and the uniform bounds from
three sites on show that every nonempty attached branch gives
zero in the local limit. The remaining local terms in (2) at
three inputs are exactly the list defining $D_3$.

As in the [mixed transport argument](mixed_ward.md#the-mixed-heat-equation),
the defect is transported at this degree only by leading tree
attachments because the negative defects are zero. At zero open
arity the only possible attachments are leading spheres, which
increase the two-form count. The components with fewer than
three two-form inputs vanish by the joint quadratic identity.
Thus the three-slot defect is independent of positive length
and equals $D_3$ by the preceding limit. At infinity it is
the three-slot part of $Q C_\infty$ since both heat pairs
vanish. The identity $Q^2=0$ now implies
$$
                         Q_{\bar\partial}D_3=0 .                       \tag{3}
$$
Indeed the extra free differential replaces one scalar by a
two-form derivative, so any such term in (3) would act on
a lower defect. This argument works at each scalar degree.
Equivalently take zero scalar fields first, since $D_3$ with
scalar fields is that same tensor evaluated on $U$.

## A polynomial differential on the coefficients

For clarity first use $U$ as an independent vector input on
the complement of the divisors. Polarize $D_3$ on three
labelled slots. Move all holomorphic derivatives off the
first by ordinary integration by parts. Retain the exterior
order of the three total odd vectors and put **all fixed
forms to the left** of their product. Each term is of the form
$$
 \int \left(\sum_a T_a(z,p)\psi_a\right)\wedge d^3 z\wedge
 U_1^i\wedge\partial^I U_2^j\wedge\partial^J U_3^k.                       \tag{4}
$$
Indices and multi-indices specify separate coefficient lists,
and identical derivative terms are added. The powers in
$\partial^I$ denote holomorphic **coefficient** derivatives.
The wedge in (4) uses antiholomorphic forms for $U$ and
their derivatives. The leading coefficient is a single
antiholomorphic one-form. The $T_a$ are holomorphic in $z$
off $Z_0=0$ and polynomial in the three $p_i$.
Counting each holomorphic derivative and each factor of
$p$ or $p_0$ with weight one, their weight including
$|I|+|J|$ is at most five. The $\psi_a$ have weight zero.

Here is a verification of these facts, which are needed for
the primitive.

* The two marked triangles use only the combined antiholomorphic
  wedge of their inserts. Each has five holomorphic derivatives,
  paired at a unitary centre with three vector directions and
  the remaining two antiholomorphic indices. Invariant contractions
  are combinations of the pairings of these five indices.
  For example the commuting endomorphisms on a tensor power
  are spanned by permutations by Schur–Weyl duality, since
  commuting with all unitary matrices implies commuting with
  their complexified group. Passing to the exterior square
  simply antisymmetrizes those two indices. In an arbitrary
  frame the two inverse metrics against the antisymmetric
  indices are multiplied by $\det g$. This is a two-row
  cofactor identity and leaves exactly one $g_{a\bar b}$,
  hence one $\psi_a$ in (4). The pure holomorphic covariant
  derivatives contain only the connection coefficients
  $-\delta^k_i p_j-\delta^k_j p_i$ and holomorphic
  derivatives thereof.
* Formula (1) already has one factor of $\omega$, hence one
  $\psi_a$, and one factor of $p_0-p$. The operator $H^\circ$
  has weight three, and the cubic variation adds one more.
  No operation differentiates the antiholomorphic exterior
  basis in a holomorphic direction.
* Integration by parts preserves the weight bound and the
  single $\psi$ factor, by
  $$
    \partial_j p_i=-p_i p_j,\qquad
    \partial_j (p_0)_i=-(p_0)_i(p_0)_j,\qquad
    \partial_j\psi_i=-p_j\psi_i-p_i\psi_j.                              \tag{5}
  $$
  These are identities of coefficient derivatives in the
  affine homogeneous frames, with $Z_0$ represented by a
  linear function. The last identity follows by differentiating
  the first in the antiholomorphic directions.

Importantly, after fixing the undifferentiated slot,
(3) implies **coefficientwise** closure
$$
               \frac{\partial T_a}{\partial p_b}
                       =\frac{\partial T_b}{\partial p_a}.              \tag{6}
$$
In fact the free Dolbeault differential of an expression
with its fixed coefficient forms first is minus the integral
with $\bar\partial$ on those forms, by subtracting the total
derivative. The output with the undifferentiated slot is
therefore zero pointwise by varying that test slot, and the
remaining pure jets are independent. One can test the
resulting two-form against any antiholomorphic covector on
the first slot with the other slots of exterior degree zero
and independent auxiliary parameters. Since the $\psi_a$
form a basis, this gives (6) at the actual values of $p$.
It gives a polynomial identity in $p$ as well. Indeed the
coefficients are rational in $z,\bar z$ with holomorphic
poles only at the designated hyperplane apart from powers
of $1+|z|^2$. Complexify the identity by clearing denominators.
At fixed $z$ the auxiliary variable $\bar z$ then ranges
independently and $p=\bar z/(1+z\cdot\bar z)$ ranges over
an open set. This reasoning would not follow from treating
$z,\bar z$ as independent just at a single real point.

## The primitive

Replace the leading one-form in each (4) by the scalar
$$
 \boxed{\displaystyle
       R_T(z,p)=\int_0^1\sum_a\big(p_a-(p_0)_a\big)
           T_a\big(z,p_0+s(p-p_0)\big)\,ds .}                          \tag{7}
$$
The integral uses only polynomial arithmetic. A term of
degree $j$ in $p-p_0$ of $T_a$ costs the divisor $j+1$,
so the only possible divisors are $1,2,3,4,5,6$.
Use the same polarization normalization as the source and,
if desired, average the result over choices of the fixed
slot with the original graded permutations.

Differentiating with respect to $p_b$ and using (6) gives
the integral of
$\frac{d}{ds}\{s T_b(z,p_0+s(p-p_0))\}$.
Thus $\bar\partial R_T=\sum T_a\psi_a$.
The sign in (4) implies that adding this replacement as
a local cubic action cancels $D_3$ exactly. In particular
there is no extra minus in (7). The remaining scalar
variation and the leading sphere bracket on the primitive
increase the vector count. Consequently the defect through
three pure slots is zero at positive lengths by the same
tree transport.

The rule is intrinsic with the chosen reference hyperplane.
After integration by parts the coefficient of the fixed first
slot is a genuine differential operator in the remaining jets,
since testing the first slot fixes it uniquely. Its change
of frames uses holomorphic jet transformations only, in
addition to the density and antiholomorphic exterior
transformation. Both $p$ and $p_0$ transform by the same
affine connection law. Their difference is a covector and
the $\psi_a$ transform by the corresponding linear law on
the holomorphic index, as antiholomorphic one-forms.
The substitution along the segment in (7) therefore commutes
with frame changes, by the polynomial identity argument above.
It is not necessary that taking such a segment commute with
a holomorphic coordinate derivative. The derivatives were
all taken before (7).

Finally (7) has weight at most six. Each physical $U$ contains
$F^2$ and remains regular after multiplication by any scalar
coefficient of $G$. In a frame near $Z_0=0$ an input with
$j$ holomorphic derivatives has vanishing order at least $2-j$
there, as a lower bound even if $j>2$. Thus the product
cancels all poles allowed by the weight, since the only
singular factors in (7) come from $p_0$. This argument also
holds on $Z_0=Z_1=0$. Differentiations used to establish
the free identity can now be performed on smooth extended
coefficients of the regular jets. Their equalities off the
divisors extend by continuity, so no divisor term occurs.

## Effect on the next equation

Each term of the chosen primitive contains $p-p_0$.
Equation (5) shows that the ideal generated by these three
differences is stable under all pure holomorphic derivatives.
Thus evaluating at the reference connection annihilates
the primitive, its Euler derivatives and all contributions
from the extra scalar substitution and the leading sphere
bracket. This is a formal evaluation of the polynomial
**coefficient** after separating off the fixed exterior
density. No degeneration of the metric is taken in a heat
kernel.

In particular suppose the four-vector source, after the
lower equations have been solved, has been put in the
analogue of (4) with combined wedge of the inputs and no
$\psi$ factor. Closure then says directly that each coefficient
has zero derivatives in $p$, by the same fixed-slot test.
It suffices to evaluate those coefficients at $p_0$, where
the geometric cubic just constructed contributes zero.
The additional holomorphic terms at that order have to
be treated separately.
