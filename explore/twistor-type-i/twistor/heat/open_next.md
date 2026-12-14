# A single corrected open insertion and the unary equation

Use the leading vertices, open and closed heat lines and
[degree count](mixed_ward.md) on the regular compactification.
At topology degree one a single open cycle can contain a
quadratic open insertion from degree zero. We reduce that
cycle exactly to the existing disk and gauge calculation.
We also prove that with no external gauge slots the local
initial value at degree one can be taken zero through
**one** closed two-form, with arbitrary moving scalar labels.

## The operator at the distinguished site

On an affine chart write $dy$ for the holomorphic coordinate
volume, $G=(1-\lambda F^2\phi)^{-1}$ and $e^T=F^2G$ in the
induced local frame. The ordinary gauge insert on the cycle
is the adjoint multiplication by $A=F\sqrt G\,X$, and
a leading disk is $-\lambda j_U$, where
$$
 j_U=U^i\partial_i+\tfrac12\partial_i U^i,\qquad
                  U=GV,\qquad\iota_V\Omega=\eta .
$$
Use $N=1/(8\pi^3)$. Write any two-form in the holomorphic
indices as
$$
             B=\sum_l (\iota_{\partial_l}dy)\wedge B^l ,
$$
with every antiholomorphic factor in $B^l$ on the right.
Take
$$
 \alpha=\partial\log\|F\|^2,\qquad
 \Theta=\tfrac{\mathrm i}{4}\alpha\wedge\omega,\qquad
 h_U=\operatorname{div}_{\Omega}U+\alpha(U).
$$
Write $\beta_U$ for the ordered holomorphic correction of
the [mixed solution](mixed_ward.md#the-additional-disk)
or the [affine disk choice](closed_next.md#affine-disk-choice).
The **complete** vector correction in these units is
$$
              B_U=\beta_U+\tfrac12\alpha\wedge\partial h_U .
$$
The second term is exactly the
[converted geometric operator](mixed_ward.md#the-two-vector-cancellation).
On degree-one total fields, keep each equation in the
prescribed exterior order. In particular ordinary
polarizations put the vector first.

The two extra open operators, on the regular
half-canonical bundle, are $j_{P_0}$ and $j_{P_1}$, with
$$
 \boxed{\displaystyle
      P_0^l=-2\lambda N e^T\Theta^l,\qquad
      P_1^l=\frac{\lambda^2 N}{4} e^T B_U^l .}                        \tag{1}
$$
They act as the identity in colour times the indicated
differential operators. They are smooth, total odd vector
multipliers, $P_0$ having one fixed antiholomorphic degree.
Equation (1) uses the sign of the linearized field variation
including the open edge factor. It applies also to the
choice of disk in the symmetric degree-zero solution.

For a derivation, use the local ordered top convention of
the mixed solution. The quadratic trace in
[the one-vector formula](one_eta.md#formula-and-conventions)
has coefficient $\mathrm i N$ after
$\operatorname{Tr}_{\rm ad}(\operatorname{ad} X\operatorname{ad} Y)
=6\kappa(X,Y)$. The real top conversion contributes
$-\mathrm i$. On two degree-one gauge covectors the
holomorphic derivative crosses the first gauge covector
and the antiholomorphic covector of $\Theta$, giving sign
plus. Polarizing gives $N\Theta^l(q_l-p_l)$ in first
and second gauge momenta $p,q$. For the vector correction
the ordered coefficient is $\lambda N B_U^l p_l/4$
modulo integration by parts. Since $\partial B_U=0$, one
can replace $p_l$ in this contraction by $(p_l-q_l)/2$.
In both cases the exterior order is the odd multiplier
followed by the two gauges. Thus these statements also
hold with auxiliary coefficients in arbitrary degrees.

Each of the two gauge slots is multiplied by $F\sqrt G$.
In the antisymmetric derivative the terms differentiating
these equal factors cancel. Relative to the leading half
difference of momenta, the two extra vector fields are
therefore $2N e^T\Theta^l$ and $-\lambda N e^T B_U^l/4$.
Integrating the derivative off the test gauge flag gives
the same coordinate half divergence as for the leading disk.
Multiplying by $-\lambda$ gives (1). This argument is local
on the complement of the divisors. Both coefficients extend
by the regularity of the lower action, or directly by the
zeros of $e^T$ and $U$ in the displayed tensors.
The two-form duality with $dy$ cancels the frame change
of $e^T$.

## One-loop limits

For the equal-input action use the
[ordered unshifted trace sign](gauge_ward.md#from-a-marked-supertrace-to-an-action-coefficient)
$(-1)^m/2$ on $m$ sites with the heat mark last, and sum
over the choice of the distinguished insert. This is the
linear coefficient on adding a formal multiple of the
degree-zero quadratic open interaction. For the actual
multipliers use (1) with its signs, $-\lambda j_U$ at
each ordinary disk and the ordinary adjoint gauge action.
Polarize the resulting expression. No extra orientation or
multiplicity factor is needed at two sites.

The [ordinary polygon theorem](polygons_uv.md) applies to
these smooth coefficients, including the collapse of any
independent interval. For a mark one can use the following
finite list, counting the new operator as a disk.

* A single site is zero. A differentiated heat kernel at
  coincidence has nonzero central phase, and the
  undifferentiated supertrace at coincidence vanishes by
  Serre duality pairing degrees $q,3-q$. The scalar
  half-divergence term is thus harmless too.
* At two sites a remaining adjoint gauge insert has trace
  zero. Otherwise use the [two-disk identity](all_disks.md#the-two-disk-mark).
* At three sites use the
  [one-disk calculation](marked_disk.md) with two gauge
  inserts or the [three-disk rule](all_disks.md#the-three-disk-open-triangle)
  with none. A single gauge insert again has trace zero.
* At four sites use the
  [one-disk box](marked_disk.md#the-four-site-derivative),
  which vanishes, the mixed box or the
  [four-disk formula](all_disks.md#the-mixed-box-and-the-general-four-slot-formula).
  The case of just one gauge insert has trace zero.
* All larger marked cycles have zero local limit by the
  [derivative transfer](all_disks.md#several-derivative-inserts).

In particular the marked limits use only pure holomorphic
coefficient derivatives. The antiholomorphic factors of
the complete multipliers enter through their combined
wedge of degree $m-1$. At a $P_0$ site this includes
the fixed degree one. These assertions hold with arbitrary
smooth tree inputs, since the estimates apply to bounded
smooth seminorms, and a collapsing attached branch of
ordinary lines kills the limit. The same holds for an
insertion on a tree attached to a leading cycle by rooting
that tree first. Rooted bounds in any finite number of
derivatives at a cycle site follow by the unitary frame
argument of the [two-cycle proof](theta_uv.md#graph-and-exterior-conventions).

## Extra cancellation with zero or one two-form

Use the [pure degree-one inventory](closed_next.md#the-pure-equation-at-degree-one).
Take zero initial values on these two rows. At zero vectors
the ordinary two-loop graph has three parallel edges on
two sites and is zero by the transverse exterior dimension
in [the theta calculation](theta_uv.md#how-many-powers-are-gained).
The ordinary single-site open homotopy vanishes at
coincidence even after holomorphic differentiation. All
other diagrams require a vector. The marked two-loop term
at zero vectors has excess exterior degree, and the marked
one-site term was treated above.

At one vector the one-site closed trace with a corrected
sphere is zero since its incoming closed edge includes
a holomorphic derivative, by the
[corrected sphere analysis](closed_next.md#one-corrected-sphere-on-a-cycle).
The one-site $P_1$ trace is zero as well. In the two-site
open graph with $P_0$ and a leading disk the only possible
moving exterior degree is zero. Denote the metric holomorphic
divergence by $D$. Omitting the constant and moving the
derivative off $P_0$, the marked sum is
$$
 \int g^{i\bar j}(\partial_i D U)(D P_0)_{\bar j}\,d\nu
 =-\int g^{i\bar j}(\nabla_l\partial_i D U)
                           (P_0)^l_{\bar j}\,d\nu =0 .                 \tag{2}
$$
Indeed $\nabla_l\partial_i D U$ is symmetric, whereas
$$
          g^{i\bar j}\Theta^l_{\bar j}
                       =-\tfrac18\sum_k\epsilon_{lki}\alpha_k
$$
is skew. This latter identity is in the affine volume frame,
using $\omega=(\mathrm i/2)\sum_j dy_j\wedge\psi_j$
and $\psi_j=\sum_b g_{j\bar b}\,d\bar y_b$.
The entire factor $e^T$ in $P_0$ stays inside the integration
by parts in (2). Its scalar dependence imposes no constancy
assumption.

The remaining theta graph has two gauge cubics and one
disk. By [the local extraction rule](theta_uv.md#marked-limit-and-a-finite-extraction-rule),
it has no antiholomorphic degree on the input coefficients.
Its three fields are two copies of the section $F\sqrt G$
of the inverse half-canonical bundle and one vector $U$.
There are four pure holomorphic derivatives. Indeed the
three ordinary lines supply three by the rotation weight
and the first-order disk supplies one, whether on a line
or on the vector. At a unitary centre the coefficient is
an invariant tensor. The covariant derivatives agree there
with the pure affine ones, since all pure holomorphic jets
of the connection vanish at the centre. Thus the coefficient
is a linear combination of contractions pairing one of
the four derivative slots with the vector direction and the
remaining three with an alternating determinant, integrated
in metric volume. To see this, the two inverse half-canonical
factors give one inverse canonical factor. Expand it as
three alternating vector indices, then use the permutation
contractions on a balanced fourth tensor power, by
complexifying the unitary invariance. All these contractions
are parallel.

Transfer all derivatives off $U$ by covariant integration by
parts. On both remaining slots every pure derivative jet
is symmetric, since the curvatures are of type $(1,1)$.
Each determinant now pairs two of its three entries with
derivatives on the same slot and vanishes. Thus the
three-site marked term integrates to zero, including with
distinct polarized scalar factors. In fact this argument
applies for each fixed mark. No choice of the unweighted
divergence of $U$ was used.

The defect at zero and one vector is transported by leading
trees only. At zero gauge arity such attachments can only
increase the vector count. The initial tests above therefore
give vanishing of these two defect coefficients for every
length. This removes the need for any unary primitive in
the [next pure construction](closed_next.md#the-local-homotopy).
The unmarked one-vector amplitude at positive length is a
separate quantity.
