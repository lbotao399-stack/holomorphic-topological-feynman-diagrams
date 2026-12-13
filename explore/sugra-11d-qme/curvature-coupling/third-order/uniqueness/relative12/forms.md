# Pure two-form injectivity at weight fifteen

In the [integrated description](../README.md#relative-classes-as-integrated-symbols)
let $n$ be the number of slots after removing the five translation
letters. For every $n\ge6$ with **all** these slots closed two-forms
the form-count-preserving differential $Q_0$ is injective.
In particular at $n=7$ this supplies rank 235 by the
[integer multiplicity calculation](../six.md#counting-the-actual-six--and-seven-wave-spaces).
The proof does not require enumerating a basis of invariants.

## The Euler derivative is natural

Write a representative as a translation-invariant polynomial density
$P(F)$ homogeneous of field arity $n$, with finite jet order, and
use the fixed volume $\Omega$. The two-form $F$ is closed. We may
choose the density $SL_5$-invariant before passing to the quotient
by total derivatives, by complete reducibility in this fixed degree.
Suppose $Q_0$ of its integrated symbol is zero. The only action here
is by the Lie derivative of every form input. Thus for every
divergence-free vector field $X$,
$$
 \int DP(F)[\mathcal L_XF]\,\Omega=0 .
$$
The integral denotes the translation-invariant quotient. Indeed
the linear vector terms omitted from the relative differential
cancel by linear invariance. The undifferentiated vector terms
give transport of the density, a total derivative since
$\operatorname{div}X=0$. A vanishing relation in the truncated
jet quotient remains valid on allowing all vector orders.

Write $F=d\alpha$ for an unrestricted one-form. After moving
derivatives off a variation $\eta$ the first variation is
$$
 \int DP(F)[d\eta]\,\Omega=\int \eta(J(F))\,\Omega .
$$
This defines a vector $J$ depending polynomially on the jets of
$F$ alone. Because the variation entered through $d\eta$, every
term carries at least one total derivative acting on these jets,
and $J$ vanishes on constant two-forms.

Now differentiate the invariance identity in $\alpha$. The
variation of the argument $\mathcal L_X\alpha$ contributes
$\mathcal L_X\eta$, while the Hessian is symmetric. Integrating
the Lie derivative off $\eta$ gives
$$
 \int\eta\bigl(DJ(F)[\mathcal L_X F]-\mathcal L_X J(F)\bigr)\,\Omega=0 .
$$
There are no derivatives on $\eta$. Its independent momentum can
be eliminated by conservation, leaving the other momenta free.
Thus the vector in parentheses vanishes as a jet identity.
This is equivariance under infinitesimal volume-preserving changes
of coordinates. It gives equivariance under formal
volume-preserving changes fixing the origin. The linear part already
acts by $SL_5$. For the identity-linear part remove successive
homogeneous terms of degree at least two by flows. At each step
the leading term is divergence-free by the determinant condition.
Only finitely many steps affect any given jet, and along each flow
the infinitesimal identity gives the finite one by differentiation.

## Flattening at rank four

At a point where $F(0)$ has rank four define the vector $v$ by
$\iota_v\Omega=F\wedge F/2$. Then $v(0)\ne0$ and
$\iota_v F=0$, by the elementary kernel identity for a skew form
in five dimensions. Hence $\mathcal L_v F=0$. Straighten $v$ by
its formal flow starting from a transverse linear four-plane.
Choose the initial frame with last vector $v(0)$ and determinant
one. In the resulting coordinates $v=\partial_t$, and $F$ is a
closed nondegenerate two-form on the four transverse coordinates
independent of $t$. Also
$$
 \Omega=dt\wedge F\wedge F/2
$$
since contraction by $\partial_t$ determines a top form.

For completeness, flatten the transverse form by changes tangent
to the identity. If its first deviation from the constant form
$F(0)$ is the homogeneous closed term $B_j$ of coefficient order
$j\ge1$, a primitive is $\iota_R B_j/(j+2)$, where $R$ is the
transverse radial vector field. Use the flow of the unique
transverse vector $Y$ satisfying
$$
 \iota_Y F(0)=-\iota_R B_j/(j+2).
$$
This removes $B_j$ without changing lower orders. The limit is
formal, and the final coordinates make both $F$ and $\Omega$
constant by the preceding top-form identity. The composed
coordinate change therefore preserves the original volume.
Equivariance and the constant-field calculation now give
$J(F)(0)=0$. Rank four at the origin is dense among all closed
jets, since the constant skew coefficients are independent.
Polynomiality proves the identity everywhere.

## Returning to the two-form quotient

By homogeneity the first variation along $\eta=\alpha$ is $n$
times the functional. Thus $J=0$ makes the symbol zero in the
free potential quotient. The passage from closed two-forms to
free potentials is injective on the original total-momentum
quotient in this range. Indeed replace each factor
$C=\ker(P^5\to P)$ by $P^5$ in turn, as in the
[momentum lemma](../README.md#a-momentum-vanishing-lemma).
The other $n-1$ slots already have total-momentum Koszul
vanishing below five, and the quotient of the replaced module
is the momentum ideal. Its fourth Koszul group with the other
slots is therefore zero. The long exact sequence gives the
required injection at each step. This proves the assertion on
the original symbols.
