# Closed mixed transition with moving scalar labels

Use the [affine transition](transport.md#moving-a-partial-solution)
and the one normalization test in [its mixed sector](transport.md#mixed-equations-with-arbitrarily-many-spectators).
Keep the defining-trace $\mathfrak{so}(8)$ heat convention,
$N=1/(8\pi^3)$, and write the paired gauge labels in intrinsic
coordinates $A=zX$, $B=zY$. Write $V=z^2u$ for the vector,
$\Phi_i=z^2\phi_i$ for the scalar labels, $\ell=dz/z$ and
$f_V=\ell(V)$. Keep $\partial$ for holomorphic exterior
differentiation and $d$ for the scalar differential.

**Theorem.** The translation of every corrected disk with $s\ge1$
scalar labels at order $\lambda^{s+1}$ is
$$
 \boxed{\displaystyle
 I'_{s+1,s,1}-I_{s+1,s,1}=
 -\frac{N(s+1)!}{8}
 \int B\,\partial\left(\prod_{i=1}^s\Phi_i\right)
           \wedge\partial f_V\wedge\partial A .}                         \tag{1}
$$
The indices here are string order, scalar count and vector count.
Each corrected sphere at $\lambda^{s+2}$ is unchanged. Thus for
a tower gluing by this transition the inversion-odd part of the disk
is the right side of (1) multiplied by $-1/2$. Both parts are calculated in the [explicit representative](representative.md). At fixed lower choices in a given equation any other
primitive can differ by the cycle $Z_{s+1}$ of the affine theorem.
Changing an earlier normalization can affect later tree terms.

## Inventory and intrinsic leading vertices

Write $\Omega=z^{-2}dy$ for the original holomorphic volume and
$\delta V=\operatorname{div}_\Omega V=\operatorname{div}V-2f_V$.
Thus $d\Phi=\delta V$. Use equal scalar labels temporarily and
write
$$
 G=(1-\lambda\Phi)^{-1},\qquad T=\log G,\qquad U=GV,\quad H=GW ,
$$
where $W$ is the second vector. All coefficients will be polarized.
The three leading vertices are the [moving background](../README.md#the-moving-background-and-the-pole-bound)
specializations of the [flat leading series](../../../physics/anomalies/ks-exchange/minimal.md#explicit-leading-interactions-for-every-scalar-multiplicity).
In intrinsic variables they are
$$
 \lambda^{-1}\int\Omega\,\sqrt G\,\kappa(A,[B,C]),\qquad
 \frac12\int\Omega\,G\big(A V(B)-B V(A)\big),\qquad
 \frac{\lambda}{\rho}\int\Omega\,G\,\Omega(V,W,L).
$$
In the first vertex $C$ is the third gauge label, and in the third
$L$ is the third vector and $\rho=N/2$. We suppress the constant
metric in the disk. Substitution of $1-z^{-2}$ for the background
in the leading series gives these formulas directly. The disk is
the only one with a derivative and the common weight of the two
gauge slots differentiates out by alternation. These leading
families have no freedom at positive scalar count. By positive-scalar
exactness any difference at the first such count is a differential
from two odd slots. For the leading gauge and sphere the required
derivative degree is negative. For the disk it is zero and alternation
of two metric-paired gauge labels kills the tensor. These are natural
vertices with zero affine shift.

For the four-vector equation with $r$ scalar spectators and order
$\lambda^{r+3}$, let $b$ count disk and sphere vertices together,
$l$ count loops and $j$ count orders above leading on all vertices.
The flat order rule is $l+b/2+j=2$. At tree level only two spheres
can contribute. A one-loop term with $b=2$ would need two further
gauge vertices and a connected box. Two spheres would disconnect
the gauge vertices, while a sphere and disk would use all their
vector slots externally and leave the sphere isolated. Higher loop
counts allow no external vectors. Thus the only terms are natural
trees linear in corrected spheres. Starting at fixed scalar-free
representative, the affine recursion gives zero sphere shift by
induction. Indeed the two contact expressions agree once lower
sphere coefficients have zero shift.

For the mixed two-vector, two-gauge equation with $r$ scalar
spectators and order $\lambda^{r+2}$ one again has $l+b/2+j=2$.
The [mixed inventory](../../../physics/anomalies/ks-exchange/mixed-check.md#inventory)
leaves exactly the open two-disk tree, the closed sphere-disk
tree, and the gauge box with two disks. Trees contain one correction
each. Only the box can change under coordinate transformation at
fixed inputs. In particular a shifted disk in a tree is paired
with a leading vertex. Corrections to the gauge cubic do not enter.

## Box to be cancelled

At the box sites the external labels are
$U,H,\sqrt G A,\sqrt G B$. This includes all derivatives of the
couplings. For instance a scalar assigned to a disk adds its
momentum to the vertex source in the unrestricted simplex formula.
Consequently the [box difference](README.md#exact-transition),
after removing $N\lambda^2/4$, is
$$
 \int B\,G\big(\partial\delta U\wedge\partial f_H
             -\partial\delta H\wedge\partial f_U\big)
             \wedge\big(\partial A+\tfrac12 A\,\partial T\big).          \tag{2}
$$
This identity uses unrestricted external vectors.

For any vector $R$ put
$j_R A=R(A)+\tfrac12(\delta R)A$. It is skew under the
$\Omega$ pairing by parts. For a two-form $\beta=\iota_R\Omega$
one has
$$
       \Omega j_R A=\beta\wedge\partial A+\tfrac12 A\,\partial\beta .
$$
Thus (2) is the operator $j_R$ for the two-form in its first
parentheses multiplied by $G$. This explains the second term
in the last parentheses even when the scalar labels move.

## Two trees and the scalar variation

Consider the positive candidate
$$
 \frac{N\lambda}{4}\int B\,G\partial T\wedge\partial f_U\wedge\partial A
 =\frac{N\lambda^2}{4}\int B\,G^3\partial\Phi
                   \wedge\partial f_V\wedge\partial A.                   \tag{3}
$$
Its negative will be the shift. Set
$\iota_{P_U}\Omega=G\partial T\wedge\partial f_U$ and
$b_U=\delta U-U(T)=G\delta V$. In particular $\delta P_U=0$.
The candidate stripped of $N\lambda/4$ is the operator $P_U$
and the leading disk is $-j_U$. The following calculations
on the mixed equation remove the common $N\lambda^2/4$.
Write $\operatorname{Alt}$ for the value on $V,W$ minus the
value on $W,V$, without a factor of two.

**Open edge.** The [ordered signs](../../../physics/anomalies/ks-exchange/mixed-check.md#ordered-trees)
are minus for the pair $VA,WB$ and plus for $VB,WA$. Applying
both placements of the correction and moving derivatives off
$B$ gives $\operatorname{Alt} [j_U,P_H]$. Indeed the first
pair contributes $-P_H j_U-j_H P_U$ and the second gives
$j_U P_H+P_U j_H$. Since $\delta P_H=0$ this commutator is
$j_{[U,P_H]}$. Its two-form is obtained by the Lie derivative
along $U$ minus multiplication by $\delta U$. The result is
$$
 \operatorname{Alt}\,G\left(
 -b_U\partial T\wedge\partial f_H
 +\partial(U(T))\wedge\partial f_H
 +\partial T\wedge\partial(U(f_H))\right).                              \tag{4}
$$

**Closed edge.** The sphere-to-disk orientation is positive with
the current pointing from sphere to disk. The vector supplied
to the disk after removing $\lambda$ is
$$
 L^i=\Omega_y^{-1}\partial_j
      \big(\Omega_y G(V^i W^j-W^i V^j)\big),\qquad
 GL=-[U,H]+b_H U-b_U H,                                                 \tag{5}
$$
where $\Omega=\Omega_y\,dy$ and the repeated derivative index
is summed. Indeed the regular sphere source is
$z^2 G(u^iv^j-v^iu^j)$ with $v=z^{-2}W$ and the closed current
contracts the second index, cancelling the $\rho$ denominator.
Converting the resulting regular vector to the intrinsic one
gives (5). This contributes the two-form
$G\partial T\wedge\partial(-f_{[U,H]}+b_H f_U-b_U f_H)$.

**Scalar variation.** In the placement varying the scalar in
the $W$ disk, $dT=\lambda b_U$ and $dH=\lambda b_U H$ with
the newly inserted odd vector first. The full two-form is
$$
 \operatorname{Alt}\,G\left(
 b_U\partial T\wedge\partial f_H+\partial b_U\wedge\partial f_H
 +\partial T\wedge\partial(b_U f_H)\right).                             \tag{6}
$$
Equations (4) and (6) cancel the first terms and combine the
second to give $\operatorname{Alt}\,G\partial\delta U\wedge\partial f_H$.
The third terms cancel the entire closed contribution by
$U(f_H)-H(f_U)=f_{[U,H]}$, since $\partial\ell=0$.
We obtain exactly (2), including the half-divergence part of
the operator. Therefore subtracting (3) cancels the new box.

The order $\lambda^2$ starts with $Q$. Successive coefficients of
(3) are odd under inversion and vanish in the normalization test
with all scalar labels constant. At each next order the previous
disk shifts are the only nonzero shifts used inside these trees.
Consequently the affine rule selects precisely minus (3) by induction.
Since
$G^3\partial\Phi=\sum_{s\ge1}\lambda^{s-1}\binom{s+1}{2}
 \Phi^{s-1}\partial\Phi$,
polarizing multiplies the coefficient by $(s-1)!$ and differentiates
the full product of the $s$ labels. This gives (1). Its differential
is nonzero in every order. Taking all remaining scalar spectators
constant one recovers the nonzero two-vector witness at order two
with the indicated factorial multiplier.


## Direct unrestricted test

The [replay](generating.py) keeps the 80 independent second-jet
coefficients of $V,W,G,A$ at $(1,0,0)$, with $B$ varied out.
Use $\partial G=\lambda G^2\partial\Phi$ to strip the correction
to $G\partial G\wedge\partial f_V\wedge\partial A$ in units
$N\lambda/4$. The scalar variation now uses $dG=\lambda G^2\delta V$.
The script uses the two ordinary gauge derivatives separately on
each open sewing and uses the first equality in (5) for the closed
current. The transformed box is calculated from the jets of
$$
 (1-\xi_0)\big(U-\xi U^0\big)\big((1,0,0)+\xi/(1-\xi_0)\big)
$$
and likewise for $H$, where the final argument applies to $U$
and its zeroth component. This is the target vector at displacement
$\xi$ from $(-1,0,0)$. Thus the check does not assume the box
difference formula. Two derivatives suffice throughout. Derivative
jets in the script retain the value and first derivatives, and only
those entries are used after the first differentiation.

In units $N\lambda^2/8$ the scalar, closed and open terms have
respectively 110, 184 and 322 nonzero monomials. Their sum equals
the 416-term box difference coefficient by coefficient. Each is
trilinear in $V,W,A$ and cubic in the jets of $G$. The
[receipt](generating.json) records absolute coefficient sums and
hashes of the complete integer polynomials. The formal substitution
for $G$ and polarization recover arbitrary moving scalar labels.

~~~sh
python3 -B generating.py | cmp - generating.json
~~~
