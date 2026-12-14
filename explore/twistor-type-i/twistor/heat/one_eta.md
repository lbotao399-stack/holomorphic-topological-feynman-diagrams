# A local initial value with one external closed two-form

Use the couplings, topology grading and regular bundles of the
[gauge and scalar calculation](gauge_ward.md). Its local initial
condition at degree zero extends to **one external two-form**
$\eta$, with arbitrary smooth gauge and scalar inputs. The result
is an identity on cochains. In particular $\partial\eta$ need
not vanish. As there, the resulting positive-length solution
satisfies the full master and transport equations. Locality of
the new initial value is asserted through degree zero with at
most one external two-form.

## Formula and conventions

In intrinsic coordinates put
$$
 \Phi=F^2\phi,\quad G=(1-\lambda\Phi)^{-1},\quad
 A=\sqrt G\,FX,\quad \iota_V\Omega=\eta,\quad U=GV,\quad
 \delta U=\operatorname{div}_{\Omega}U .
$$
Here $F=Z_0Z_1$, $\Omega$ is the meromorphic volume with
$F^2\Omega=1$ in dual frames, and $X,\phi$ are the regular
gauge and scalar fields. The scalar has total degree zero.
The other fields $A,V,U$ have total degree one, counting
antiholomorphic degree and the auxiliary coefficients on
the left. We use ordinary exterior forms, with all exterior
generators odd. In particular $\partial$ anticommutes with
$\bar\partial$. The holomorphic derivatives on coefficients,
written $\partial_j$, are even. Write
$$
 \alpha=\partial\log\|F\|^2,\quad
 \Theta=\frac{i}{4}\alpha\wedge\omega,\quad
 D U=\operatorname{div}_{\omega^3}U,\quad
 M=\operatorname{ad} A,\quad
 W=\operatorname{Tr}_{\rm ad}(\partial M\wedge\partial M).
$$
In $D U$ the divergence uses the holomorphic directions and the
metric density. We integrate ordinary forms as in the
[quadratic identity](ward_pair.md), so at a unitary origin
$\omega^3/6=(i/8)d^3z\wedge d^3\bar z$ is real volume.
For example $\omega\wedge dz_1\wedge dz_2\wedge d\bar z_1\wedge d\bar z_2$
is four times that volume.

The prescribed initial value on these sectors is
$$
 \boxed{\displaystyle
 C_0=\frac{i}{48\pi^3}\int\Theta\wedge
                \operatorname{Tr}_{\rm ad}(M\wedge\partial M)
       +\frac{i\lambda}{768\pi^3}\int
          \big(\delta U+\alpha(U)\big)\alpha\wedge W .}             \tag{1}
$$
The first summand includes all its scalar coefficients and the
quadratic divisor four. In $\alpha(U)$ and in contraction
$\iota_U$ the vector coefficients act from the left.
This expression is globally smooth in regular fields. In a chart
with $F$ represented by $f$ we have $U=f^2 u$ for smooth $u$ and
$\delta U=f^2\operatorname{div}_{\rm coord}u$.
The only pole in $\alpha$ is $\partial f/f$. Thus even the two
factors in $\alpha(U)\alpha$ are harmless at the intersection of
the two divisors. The same argument applies to all integrated
total derivatives below, including those with $\Theta$ by the
quadratic calculation.

## The leading variations

We use the [auxiliary-left defect](gauge_ward.md#from-a-marked-supertrace-to-an-action-coefficient)
throughout, with the common sign on the differential and both
types of heat marks. Fix the odd left derivation convention of the
[ordered leading vertices](../auxiliary/generating.md#inventory-and-intrinsic-leading-vertices)
and the [free scalar substitution](../../../physics/anomalies/ks-exchange/minimal.md).
A free variation on the superfield is $\bar\partial$ of the field,
with the additional substitution $\Phi\mapsto\delta V$.
For the open bracket the disk Hamiltonian on a physical field
$Y=FX$ is
$$
     -\lambda j_U Y=-\lambda\big(U(Y)+\tfrac12(\delta U)Y\big).
$$
Indeed the ordered disk coefficient is one half of the difference
of the two gauge momenta applied to $U$. With the output momentum
minus the input momentum minus that of $U$ this gives the negative
input derivative and the negative half divergence. The edge supplies
$\lambda$. Equivalently the same integration by parts uses $\Omega$
on the complement of the divisors. After dividing by $F$ the
operator is precisely $-\lambda(U^j\partial_j+
\operatorname{div}_{\rm coord}U/2)$ on the regular half-canonical
bundle, since $\delta U=\operatorname{div}_{\rm coord}U-2U(\log f)$.
In particular the disk around an open cycle is an intrinsic
first-order operator depending only on $U$.

The gauge cubic gives $\sqrt G\,Y^2$ on the physical field.
Use $\delta U=G\delta V+U(\log G)$ and the extra free variation
$\lambda G^{3/2}\delta V/2$ of $\sqrt G$. The total free and open
variations at the local initial values therefore give
$$
                 A\longmapsto \bar\partial A+A^2-\lambda U(A)
                                                                 \tag{2}
$$
through one external two-form. The leading sphere has at least
three two-form slots. Its closed bracket with an insertion already
containing one such slot has at least two, so it cannot contribute
here. For the scalar in $U$ only its Dolbeault variation is needed
at this order.

## Which terms remain

Construct the forward degree-zero cochain as in the
[gauge proof](gauge_ward.md#the-diagrams-needed), including the
new insertion (1). Count closed flags with one external two-form.
A connected open contribution at degree zero has either one open
cycle, two open tree components joined by a closed tree, or one
inserted vertex with tree attachments. On an open cycle the disk
and sphere counts obey $v_d+v_s=1$ since the number of closed lines
equals $v_s$. A closed connection to a sphere requires a disk,
so this means a single disk, possibly on an attached tree.
In the two-component case $v_d+v_s=3$, with both components
carrying a closed flag. All these diagrams are trees.
An insertion without $\eta$ may receive a tree carrying a disk,
and an insertion already containing $\eta$ receives ordinary
gauge trees. The same counting in degree minus one gives a single
disk on a leading tree with one external two-form.

Here are the cases with fewer than two external open slots.

* A pure sphere loop with one external closed slot has just one
  sphere vertex. Both $\partial hH_t$ and $\partial H_t$ vanish
  at coincidence as closed kernels. The first increases holomorphic
  degree by one and decreases antiholomorphic degree by one.
  The second increases holomorphic degree by one. Neither change
  has weight zero under the central phase of the unitary isotropy.
  This also treats the closed self-pair in the master equation.
* An open tadpole of a disk has zero unmarked value by the
  [affine contraction](edges_uv.md), including its holomorphic
  derivatives. With a heat mark only the divergence multiplier
  could remain. The pure holomorphic kernel derivative vanishes
  in a centred normal frame by the same phase. Its undifferentiated
  alternating diagonal trace is a constant by homogeneity, with
  integral zero by the absence of open harmonic states and
  cancellation of opposite Dolbeault parities at positive eigenvalue.
  These arguments act on the heat kernel before testing its scalar
  spectators.
* With a single open slot the colour factor is zero by invariance.
  In particular the trace of one adjoint action is zero.

The [unmarked estimates](polygons_uv.md) allow a first derivative
in an insertion. Thus the forward values are continuous to both
ends, with the indicated local zero-length limit. Their defect at
positive heat length is
$$
 Q C_L+\{B_L,C_L\}^o_L+
 \tfrac12\{B_L,B_L\}^c_L+\Delta^o_L B_L,
                                                                 \tag{3}
$$
the additional possible closed self-pair having been dealt with
above. Degree-zero transport of the defect uses only tree
attachments. No omitted sector with two or more external
two-forms can enter. Consuming a closed leg in such an insertion
by a leading sphere adds at least two new closed legs, and joining
it to a leading open tree by a closed line costs positive degree.
The free scalar substitution also only increases two-form count.

At two open slots and one two-form the defect is independent of
positive length. Any extra attached gauge tree would raise the
open count. A disk tree preserving that count would start from a
defect with no two-form, which vanishes by the gauge theorem.
At infinity the defect is the free variation of the forward value,
so its restriction is free-closed. This last assertion also holds
before including the new term of (1). At zero scalar multiplicity
the resulting one-two-form defect is Dolbeault closed because
all lower-two-form defects, including those with a scalar, vanish.

At small positive length $a$, take the direct limits of the free
variation and both cross brackets as in the gauge proof. The
closed bracket would require two leading disks or a larger
tree. The former uses no external two-form, while every extra
tree line tends to zero. The open contraction of the first term
of (1) gives exactly the nonlinear part of (2). In the marked
term $\Delta^o_a B_a$ each nonempty attached tree contains a
line of length $[0,a]$, making the supplied input tend to zero
in all smooth norms. A marked bubble containing a disk has zero
trace of its single adjoint matrix. An ordinary marked bubble
with the disk in a tree is bounded on those smooth inputs by
the [two-vertex calculation](marked_uv.md#two-vertices-by-exact-transport).
The same boundedness applies to every longer cycle as explained
next. Thus it suffices to treat the bare marked cycles.

## The local mixed symbol

The [direct marked-disk calculation](marked_disk.md) verifies the
transfer and limits used here and evaluates the coefficient by
an independent Gaussian moment calculation. One disk in the marked
estimates inserts a scalar first-order
operator on regular coefficients. With $m$ vertices there are
$m-1$ ordinary propagators, which form a path when the mark is
removed. A derivative on an ordinary line can be moved along
this path to the smooth mark, retaining simultaneous derivatives
and derivatives of smooth factors. For this step take positive
lower cutoffs, use the integration by parts of the
[path estimate](polygons_uv.md#proper-subclusters-and-the-summable-estimate)
rooted at one end of the path, then let the lower cutoffs go to
zero. If a derivative starts at the fixed point use the
simultaneous derivative minus the derivative at the other end.
A simultaneous derivative retains the quadratic vanishing of
$1-x$ in the edge difference. Thus near coincidence every
ordinary line still has an integrable fifth-order singularity
in real dimension six.

For details of the power count put $\epsilon=\sqrt a$. At a fixed
centre the derivative of a scalar heat Gaussian on the mark costs
at most $\epsilon^{-1}$ times a polynomial in the scaled variables,
with a slightly relaxed Gaussian constant. The same bound holds
for a simultaneous derivative on any ordinary line, by the
[edge expansion](edges_uv.md#the-two-scalar-heat-equations).
For a line derivative the averaged external coefficient now
has phase $m$ instead of $m-1$, hence gains the extra $\epsilon$.
If it falls on an external coefficient, that derivative is
already counted and the average needs only phase $m-1$.
The smooth volume derivatives are harmless and vanish at the
centre. For $m=3$ the scalar part still has zero trace. The first
non-scalar corrections in [the triangle proof](marked_uv.md#the-triangle)
are quadratic in the coordinates or of size $\epsilon^2$.
Differentiating their smooth factors can spend one of these
two orders, already charged by $\epsilon^{-1}$. Differentiating
the ordinary-line difference contraction costs nothing because
that derivative is zero. All these estimates use the same
integrable Gaussian bounds after transfer, uniformly on bounded
smooth tests.

Consequently cycles with $m>4$ vanish. The box at $m=4$ has
only a flat term. All its antiholomorphic inputs enter by their
combined wedge, by the top exterior trace. The four holomorphic
derivatives and one vector therefore give a determinant of
three momenta times evaluation of the vector on one momentum.
On moving derivatives off the vector slot by parts, take the
three other momenta to be $k_1,k_2,k_3$. The colour trace is
alternating on the three gauge slots. Since these slots are
total odd, only the **symmetric** momentum polynomial can
contribute. Symmetrizing $\det(k_1,k_2,k_3)\,U(k_i)$ gives
zero by exchanging the other two momenta. No term of lower
order can remain by the central unitary phase.

At $m=3$ the limit uses total antiholomorphic degree two
and precisely three holomorphic derivatives. The angular
average and the non-scalar correction just described leave
only pure holomorphic Taylor terms at that order. Derivatives
on the disk and changes of normal frame preserve the common
wedge of the two antiholomorphic covectors. Indeed in the
supertrace the first nonzero term needs both contractions
and one further exterior generator and contraction. Any
pairing would leave fewer than three exterior generators.
The scalar part of the divergence insertion does not change
this count. The total odd slot convention allows the auxiliary
coefficients to be placed to the left in this argument.

To identify the top symbol first take no scalar labels. The
ordinary scalar-bundle multipliers $A$ and the vector $U$ can
be arbitrary off the two divisors. The operators in the cycle
extend to arbitrary smooth such fields, with the disk acting
by the coordinate half-density formula. The coefficient tensors
are thus unitary invariants. For two gauge momenta $k,l$ and
vector momentum $-k-l$, two derivatives must pair by $k\wedge l$
against the combined antiholomorphic indices, and the third
derivative contracts with the vector. This follows by independent
coordinate phases and permutations, or by contracting the
three covariant slots with the three contravariant ones in all
orders. Since the colour pairing is symmetric, the total odd
gauge slots require an alternating momentum polynomial. The
only possibility is $U(k+l)\,k\wedge l$ up to a constant. In
ordinary form notation the marked local triangle must therefore
have the form
$$
                     c\,\lambda a_1\int (D U)\,\omega\wedge W ,
                  \qquad c=\frac{i}{48\pi^3}.                    \tag{4}
$$
Indeed this has the prescribed top symbol. Eliminate derivatives
of the vector by integration by parts. Any lower-order remainder
is invariant and would have to pair the vector and the two
antiholomorphic indices against fewer than three holomorphic
covectors, forbidden by the central phase. Holomorphic
differentiation of the gauge components in overlapping frames
does not differentiate the antiholomorphic exterior basis.
This reasoning also works subsequentially using bounded Taylor
coefficients, since the limit in (3) is unique. The same formula
on $A,U$ gives every moving-scalar coefficient by substitution.

## Determining the constant and cancelling the defect

For the first term of (1) the variation from the vector part of
(2), including the scalar substitution, is
$$
 2c\lambda\int\Theta\wedge
       \operatorname{Tr}_{\rm ad}(U(M)\partial M)
             =-c\lambda\int (\iota_U\Theta)\wedge W .             \tag{5}
$$
The first equality in this computation uses the odd left
derivation rule and $\partial\Theta=0$ to put both terms
on the same slot. For the second use the **even** contraction
$\iota_U=U^j\iota_j$ on the identically vanishing
$\Theta\wedge W$, of holomorphic degree four.

Temporarily omit the second term of (1). The sum of (4) and
(5) is Dolbeault closed by the positive-length argument above.
For a vector-linear density written as $U^j\beta_j\wedge W$
with coefficients on the right of $U^j$, the Dolbeault cochain
differential integrated by parts puts $\bar\partial$ on
$\beta_j$ with positive sign. This follows by subtracting the
total derivative of $U^j\beta_j\wedge W$. The same rule applies
to $\partial_i U^j$, with the commuting coefficient derivative.
The coefficient identities may therefore be checked on
ordinary holomorphic vector germs $u$. They are
$$
 \bar\partial\alpha=-4i\omega,\quad
 D u=\delta u+2\alpha(u),\quad
 \bar\partial D u=8i\,\iota_u\omega,\quad
 \bar\partial(\iota_u\Theta)=-2(\iota_u\omega)\wedge\omega .
$$
The first two follow from the metric and
$\det g=(1+|z|^2)^{-4}$ on an affine chart. The last two use
$\bar\partial\iota_u=-\iota_u\bar\partial$ on these germs.
Closure forces $8i a_1+2=0$, since
$\int(\iota_U\omega)\wedge\omega\wedge W$ is not identically
zero. One can prescribe two gauge jets giving a nonzero wedge
with the remaining vector direction in a small ball off the
divisors, then test there with an arbitrary smooth vector
coefficient. Hence $a_1=i/4$. In particular the marked
triangle including its divisor has coefficient
$-\lambda/(192\pi^3)$ in ordinary forms. This agrees with the
independent ordered value $-1/(96\pi^3)$ multiplied by the
disk factor $-\lambda$ and the shifted marked-cycle factor $-1/2$.

Finally
$$
 \bar\partial\left(
     \frac{(\delta u+\alpha(u))\alpha}{16}\right)
       =-\frac i4(Du)\,\omega+\iota_u\Theta .                    \tag{6}
$$
This proves that the second term of (1) cancels (4) and (5).
The remaining gauge variation of that term is zero because
$\partial(M^2)=(\partial M)M-M(\partial M)$, so the variation
of $W$ is the trace of a commutator. The vector variation here
has at least two vector inputs. Thus all defects in the stated
sectors tend to zero, and by tree transport vanish identically
at positive length.

## Full solution and scope

The two-form filtration makes these restrictions compatible:
only the free scalar substitution raises the count in passing
from the gauge and scalar defect to its free differential.
At infinity the forward degree-zero cochain is free-closed
modulo at least two two-form inputs. Every nonzero term there
has an open slot, by the tadpole checks. Use the
[open contracting homotopy](gauge_ward.md#the-four-slots-and-the-full-action)
on this quotient. It commutes in the graded sense with the
other input differentials, including the scalar substitution,
so gives a primitive modulo at least two two-form inputs.
Apply the full free differential to the extension of this
primitive obtained by setting its higher coefficients to zero.
This is a free-closed unrestricted datum at infinity agreeing
on the required sectors. The inverse heat transport with
$S_\infty,B_\infty$ and zero higher data then gives the full
positive-length solution. In degree zero no discarded datum
can change the prescribed sectors by the same counting of
closed legs. There is no claim here that the higher
two-form sectors have local initial values.

[Exact checks](one_eta.py) and [output](one_eta.json) verify
the form identities on four rational coordinate charts, including
independent holomorphic and antiholomorphic data, with 36 choices of
vector jet. They test 972 ordered exterior contractions for (5),
the mixed scalar signs through 32 spectators, and the symmetric and
alternating momentum rules at three and four slots.

~~~sh
python3 -B one_eta.py | cmp - one_eta.json
~~~
