# Signs of a bent defining line and the two return products

This internal check concerns local signs and the algebra **after**
localization to isolated transverse crossings. It uses
[the relative orientations](../../explore/line-defects/4d-cs-crossing/fourth/variation/signs.md)
and [the quantum jet operation](../../explore/line-defects/4d-cs-crossing/fourth/variation/higher.md).
It does not assume a determinant intertwiner or use an external referee
assessment.

## Both components of the moving tangent

Let $C(s,t)$ be a regular family in the horizontal plane, parametrized
locally by increasing arclength $s$, with deformation parameter $t$.
Write $\phi(s,t)$ for a real lift of the oriented tangent angle.
Take $dt$ first in the family orientation. Put
$\kappa=N\hbar/(2\pi)$ and let
$$
 E_\phi=E\exp(-\kappa\phi\partial_z),
$$
where $E$ is the zero-translation quantum coupling. At fixed holomorphic
input the exterior derivative of this operator is
$$
 dE_\phi=-\kappa\,d\phi\wedge E_\phi\partial_z,\qquad
 d\phi=\phi_t\,dt+\phi_s\,ds .
$$
The wedge means that this one-form is put before the remaining form
coefficients. At every fixed order it is the derivative of a finite
polynomial in $\phi$. There is no reordering of matrices.

To check the other occurrence of $d\phi$, expand at a common slot
$S$ in a group of radius $R$. For a relative arclength $a$ the first
two position terms are
$$
 C(S+Ra,t)=C(S,t)+R\,a\,(\cos\phi,\sin\phi)+R^2 U ,
$$
where $U$ is smooth in the bounded relative coordinates. Use horizontal
bulk differences in the same moving frame. In logarithmic radius and
shape differentials the last term is still of order at least two.
Its extra power is horizontal and carries no spectral character. Thus
it cannot contribute to the critical coefficient in the
[collision estimate](../../explore/line-defects/4d-cs-crossing/fourth/variation/limits.md#2-the-estimate-at-a-finite-collision).
Likewise the shift at a slot of that group can be frozen at its value
at $S$ for this coefficient. The common translation $C(S,t)$ cancels
from all internal edges. The relative frame gives the same angular
one-form as for a rotating straight line, now pulled back by
$\phi=\phi(S,t)$. The one-input term puts this differential **after**
the inner shape. Extracting the radius and shape gives the sign
$(-1)^v$ for $v$ internal bulk vertices, already included in the
operation $D$. This extraction does not move $d\phi$ past any
exterior slots. The constant translation result for that operation
then gives
$$
 +d\phi\wedge D(E_\phi)=+\kappa\,d\phi\wedge E_\phi\partial_z .
$$
The positive sign here is the increasing-radius contribution to the
upper endpoint minus the lower endpoint. In the regulated Stokes
identity it comes from differentiating the radial weight. The
explicit coefficient derivative comes from differentiating the
product in that same identity. Their sum is zero.

In particular the along-line term must be retained. If the relevant
exterior differential is $\mu\,ds+\nu\,dt$ at a slot, then
$$
 d\phi\wedge(\mu\,ds+\nu\,dt)
 =(\phi_t\mu-\phi_s\nu)\,dt\wedge ds .
$$
In an ordered product with $L$ preceding parameters, the second
coefficient gets the sign from moving $ds$ across $L+1$ positions
and $dt$ across $L$, again minus. This works also if the base
one-form arises from a general endpoint component of the full
propagator. By linearity one can use any basis monomial for the
other slots. Terms already containing both $ds$ and $dt$ vanish on
wedging with $d\phi$.

For a direct control the replay uses the two legs of the rotating
vertex at relative positions zero and one. With $x,y$ the relative
horizontal coordinates, the pulled-back differentials of leg $j$
are $dx-y\,d\phi,dy+(x-j)d\phi,d\bar z$. Their two propagator
numerators, wedged with $dz$ and then with $\mu\,ds+\nu\,dt$, give
the coefficient $2\bar z(\phi_t\mu-\phi_s\nu)$ in the order
$dt,ds,dx,dy,d\bar z,dz$. Thus treating the curve as if only
$\phi_t$ were present would leave a generally nonzero term.

## Lifts of the crossing angle

Let the two oriented angles be $\alpha,\beta$, let $z=z_A-z_B$,
and write $R(z)$ for the angle-independent straight answer after
removing its angular spectral shift. At an isolated crossing set
$\delta=\beta-\alpha=2\pi m\pm\theta$ with $0<\theta<\pi$.
The two translated slots give separation $z+\kappa\delta$.
For a positive crossing the straight answer at angle $\theta$ is
evaluated with an additional shift $-\kappa\theta$.
For a negative crossing reflect in the tangent of the first line.
Every full edge and every bulk integration reverses sign. Since the
total derivative order in $E$ is even, a term of order $j$ in the
untranslated answer gets $(-1)^j$, implemented by negating the
separation. The two arguments are therefore
$$
 \begin{array}{c|c}
 \delta&\text{argument of }R\\ \hline
 2\pi m+\theta& z+\kappa\delta-\kappa\theta=z+2\pi m\kappa\\
 2\pi m-\theta&-z-\kappa\delta-\kappa\theta=-z-2\pi m\kappa .
 \end{array}
$$
The reflection does not reverse the parameters used in either
line word.

In the [rounded bend](../../explore/line-defects/4d-cs-crossing/bending/README.md), take the first strand horizontal pointing right.
Take the second strand on a graph whose height has first a falling,
then a rising zero in increasing horizontal coordinate. Choose the
slopes there to be $-\tan\theta,\tan\theta$ with
$0<\theta<\pi/2$. Use the following orders.

* With the graph pointing right the angle lift is $\arctan f'$.
  Both line words visit the crossings in increasing horizontal
  order. The arguments are $-z,z$ and the return product is
  $R(-z)R(z)$.
* With the graph pointing left take the continuous lift
  $\pi+\arctan f'$. In the order of the first strand the first
  crossing now has angle $\pi-\theta$ and the second has
  $\pi+\theta=2\pi-(\pi-\theta)$. The arguments are $z,-z-N\hbar$.
  The second strand visits these in the reverse order.

For the second product write $A_1\otimes B_1,A_2\otimes B_2$ for
two simple tensor terms in first-strand order. The line words give
$A_1A_2\otimes B_2B_1$. Transposing only the second factor gives
the ordinary product of their second-factor transposes. This identity
is linear in both inputs and applies to the two matrices before
contraction. Consequently, when the bend deformation removes the
two crossings, the two equations in this convention are
$$
 R(-z)R(z)=I,\qquad
 R(z)^{t_2}R(-z-N\hbar)^{t_2}=I .
$$

## The scalar and the ratio follow from these two equations

Write $R(z)=A(z)(I+u(z)P)$ with $P$ the exchange on the two defining
factors. The initial terms are $A=1$ in degree zero and
$u=\hbar/z$ in degree one, with zero constant term in $u$.
The matrix $Q=P^{t_2}=\sum_{i,j}E_{ij}\otimes E_{ij}$ has
$Q^2=NQ$, whereas $P^2=I$. For ranks $N\ge2$ the two return
equations give
$$
 \begin{aligned}
 u(-z)&=-u(z),&
 A(z)A(-z)(1-u(z)^2)&=1,\\
 u(z)+u(-z-N\hbar)+N u(z)u(-z-N\hbar)&=0,&
 A(z)A(-z-N\hbar)&=1.
 \end{aligned}
$$
In particular $1/u(z+N\hbar)=1/u(z)+N$. Set $w=z/\hbar$.
The difference $1/u-w$ is a periodic Laurent series at infinity.
A first nonconstant term $c w^{-j}$ with $j>0$ would give
$-jNc$ at degree $-j-1$ in its forward difference. A constant is
excluded by oddness. Hence $u=1/w$. Replacing the required
argument $-w-N$ by $-w+N$ would instead leave the uncanceled
coefficient $-2N/[w(w-N)]$ in the $Q$ term.

Write $\log A=\sum_{j\ge1}\ell_j w^{-j}$ in this variable.
Eliminating the negative arguments gives
$\log A(w)-\log A(w-N)=-\log(1-w^{-2})$, so
$$
 \ell_j=-\frac1{jN}\left(
 \frac{2\,{\bf1}_{j\ {\rm odd}}}{j+1}
 +\sum_{i=1}^{j-1}\binom{j}{i-1}N^{j+1-i}\ell_i\right).
$$
The [replay](2026-12-13-bend-signs.py) exponentiates this recursion
and multiplies both original scalar equations through order twelve,
checks the two word products in matrix units at ranks two to four,
and tests the varying-slot derivative through order fourteen.
It keeps the bend-localization assumption separate from these checks.

~~~sh
python -B 2026-12-13-bend-signs.py | cmp - 2026-12-13-bend-signs.json
~~~

[Exact receipt](2026-12-13-bend-signs.json)
