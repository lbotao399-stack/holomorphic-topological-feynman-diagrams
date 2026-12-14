# The obstruction to strict scalar gluing in the two flat heat prescriptions

Fix the [regular type-I vertices](../README.md#the-fields-at-a-divisor),
the defining trace of $\mathfrak{so}(8)$, and the same flat
[contact equation](../../../physics/anomalies/ks-exchange/minimal.md)
separately in each chart. Extend the coordinate change to the
scalar by $\phi'=z^4\phi$, so its differential is the divergence
of the transformed regular vector. The scalar is a spectator
in all contractions. Strict gluing means equality of integrated
local interactions, up to total derivatives, on these fields
with **arbitrary** vectors and scalar. All calculations below take
place on the overlap, so this condition already tests any proposed
regular extension through the divisors.

**Theorem.** No choice of the higher vertices gives a strictly
glued solution with these transition laws and the two fixed flat
contact operations. The obstruction occurs at order $\lambda^2$
with two vector and two gauge labels and no external scalar.
Its representative is exact for the scalar differential. There
is an explicit regular affine transition for the interaction
at this component. On divergence-free inputs the discrepancy is
zero, in agreement with the [primary theorem](../README.md#gluing-on-the-propagating-fields).

The [all-order transition](transport.md) transports the solution
spaces of the two recursions. The [closed mixed formula](generating.md)
determines the disk translation with every number of moving scalar labels.

## The part independent of the choice of primitives

Take coordinates $y=(z,v_1,v_2)$, transition
$P(y)=(-1/z,v_1/z,v_2/z)$ and Jacobian $J=DP$. Use $u,v$
for the two regular vector labels and $X,Y$ for the gauge labels.
Write the actual vector fields and scalar gauge components as
$$
 V=z^2u,\qquad W=z^2v,\qquad A=zX,\qquad B=zY .
$$
Suppress the constant gauge pairing on these components, which
can be chosen to be one. In the other chart $V'=JV$ and
$W'=JW$, while $A'=A$ and $B'=B$. Write $M_V=\partial V$
for the Jacobian with vector index on the left. Use $\partial$
also for holomorphic exterior differentiation of each matrix
entry. Let $N=1/(8\pi^3)$.

At this order the equation consists of the scalar differential
on a disk with one scalar, trees, and exactly one loop type.
See the [mixed inventory](../../../physics/anomalies/ks-exchange/mixed-check.md#inventory).
The scalar differential, denoted by $d$ below, is natural since
$\operatorname{div}'u'=z^4\operatorname{div}u$ by the
two-form transformation rule. The trees are natural on all
inputs. Indeed they pair variational derivatives of the
integrated vertices. The open line pairs two half-densities
by the metric, with the two chart signs cancelling. A derivative
with respect to a regular two-form is a one-form under the
integral pairing. Its closed edge pairing with a second one-form
$\beta$ is the integral of the first wedged with $\rho\,\partial\beta$
in the edge order. This is the intrinsic operation with the
prescribed edge momentum and is independent of charts.
It follows that if the vertices glue, the remaining box must
itself glue as an integrated functional.

Include the full source at each site in each derivative. With $B$
undifferentiated the sum of boxes is the integral of
$$
 \mathcal B=-\frac N4 B
       \operatorname{Tr}(\partial M_V\wedge\partial M_W)
                   \wedge\partial A .                                    \tag{1}
$$
In fact on momenta $k,l,p$ at $V,W,A$ the matrix product gives
$V(l)W(k)$ and the exterior product gives $\det(k,l,p)$.
The [unrestricted simplex calculation](../../../physics/anomalies/ks-exchange/minimal.py)
multiplies these by $-NH^2 C_A/6=-N/4$, with $H=1/2$ and
$C_A=6$. The derivative momenta include the factors $z^2,z^2,z,z$
by the product rule. Thus (1) applies away from the divergence
constraint and keeps all derivatives of the couplings. Exchanging
$A,B$ reverses the integrated expression by parts.

## Exact transition

Write $\ell=dz/z$, $f_V=\ell(V)$, and let $\nabla f_V$ denote
the row of its three first derivatives. Put
$$
 \delta_V=\operatorname{div} V-2f_V=z^2\operatorname{div}u .
$$
Use the same notation for $W$. The function $f_V$ changes sign
under the chart transition and $\delta_V$ is invariant. For
$d y$ in the following matrix identities use the column
$\partial y$ of coordinate differentials. Direct differentiation gives
$$
 J^{-1}\partial J=-\ell I-\partial y\otimes\ell,\qquad
 J^{-1}M'_{V'}J=M_V-f_V I-V\otimes\ell ,
$$
where the right factor of a tensor product is a row of components.
Differentiating the second formula and adding the commutator with
$J^{-1}\partial J$ cancels both the term containing
$\partial V\otimes\ell$ and the derivative of the row of $\ell$.
Thus, with the pullback of forms understood,
$$
 J^{-1}\partial M'_{V'} J=
       \partial M_V-I\,\partial f_V-\partial y\otimes\nabla f_V.         \tag{2}
$$
In the trace wedge, the last term pairs to zero with an unshifted
matrix differential by symmetry of second derivatives. The four
products of the two subtractions have coefficients $3,1,1,-1$
against $\partial f_V\wedge\partial f_W$. The other two terms
differentiate the traces of the original matrices. Substitution
of $\operatorname{div}V=\delta_V+2f_V$ cancels the entire
quadratic term. Consequently
$$
 \boxed{\displaystyle
 P^*\mathcal B-\mathcal B
 =\frac N4 B\left(
     \partial f_V\wedge\partial\delta_W+
     \partial\delta_V\wedge\partial f_W
                 \right)\wedge\partial A .}                              \tag{3}
$$

This difference survives integration by parts. At $(1,0,0)$
take the local jets of
$$
 V=e^{s(z-1)}\partial_z,\qquad W=e^{s v_1}\partial_{v_1},
 \qquad A=e^{s v_2}.
$$
Here $\partial f_V=(s-1)dz$, $f_W=0$ and
$\partial\delta_W=s^2dv_1$ at the point. The coefficient of
$B\,dz\wedge dv_1\wedge dv_2$ is $N(s^4-s^3)/4$, for example
$2N$ at $s=2$. This is the variational derivative with respect to
the free undifferentiated $B$. A total derivative would have
zero variational derivative identically. Equivalently one may
localize the jets by smooth cutoffs equal to one near this point
and test against arbitrary compactly supported $B$, supplying
the common Dolbeault volume. This proves the obstruction,
independently of all choices of local primitives.

## What can be glued

At this particular component there is a precise alternative
transition. Write $\Phi=z^2\phi$, an invariant scalar. Use the
mixed action tensor
$$
 Q(\phi,u,X,Y)=\frac N4\int B\,
       \partial\Phi\wedge\partial f_V\wedge\partial A .
$$
This tensor is alternating in the gauge labels after integration
by parts. It is polynomial through $z=0$ since $f_V=zu^z$.
The same holds in the other chart. Moreover $P^*Q=-Q$.
In the convention with the newly inserted odd label first,
$$
 (dQ)(u,v,X,Y)
   =Q(\operatorname{div}u,v,X,Y)-Q(\operatorname{div}v,u,X,Y)
   =\int(P^*\mathcal B-\mathcal B).
$$
Thus this failure of strict covariance is exact even with the
regularity condition at both poles.

For clarity, take a local solution of the given recursion and
retain the three unknown tensors entering this mixed equation.
They are the scalar-free corrected disk and corrected sphere
and the disk with one scalar at order $\lambda^2$. Write $L$
for the tree terms linear in these corrections together with
the scalar differential on the last tensor. The fixed leading
disk and sphere glue on arbitrary inputs by their explicit
formulas. The inventory above shows that there is no product
of two corrections in this component, so the equation reads
$L(I)=-\int\mathcal B$. The scalar tensor $Q$ enters only through
$dQ$. Use a fibre-invariant solution as in the chart construction,
so $P^{*2}I=I$. Its pullback is regular through both poles.
Indeed each of the three odd fields and each field scalar supplies
at least two and four powers of $z$, respectively. A transformed
derivative raises order by at least one. With $s$ scalars the
[chart bound](../README.md#a-single-regular-density) becomes
$$
 -4-(2R+3-m-d)+6+4s+3(R+1)-3s-2m-d
 =R+2-m+s\ge0,
$$
where $R$ is string exponent, $m$ is vector count and $d$ here
counts derivatives on the background.

Put $\bar I=(I+P^*I)/2$. Naturality gives
$$
 L(\bar I)=-\int\mathcal B-\tfrac12 dQ,\qquad
 I_{\rm loc}=\bar I+\tfrac12 Q,\qquad
 P^*I_{\rm loc}-I_{\rm loc}=-Q .
$$
The second formula adds $Q/2$ only to the disk with one scalar.
It solves the unchanged mixed equation in each chart with
the stated affine transition. Alternatively the symmetric
interaction solves this component with the box replaced by its
average. The unchanged operations and strict equality cannot both
be imposed. This calculation concerns one mixed equation, and
makes no all-order construction with changed transition laws or
claim about nonzero-length propagation.

[Symbolic replay](overlap.py) · [Receipt](overlap.json) ·
[Independent simplex and inverse-coordinate test](../../../../notes/reviews/2026-12-13-auxiliary.md)

The program tests (2) and (3) at an arbitrary point with two
independent polynomial vector fields of degree at most two.
Each spans all thirty second-jet entries by translation of the
monomial basis. The coefficients against the three gauge derivatives
therefore check $30^2\cdot3=2700$ bilinear entries. The exponential
witness uses its exact jets through degree two.

~~~sh
python3 -B overlap.py | cmp - overlap.json
~~~
