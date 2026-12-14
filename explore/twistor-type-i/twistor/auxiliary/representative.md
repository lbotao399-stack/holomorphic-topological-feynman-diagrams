# Both parts of the first corrected interaction

The [flat moving-scalar formulas](../../../physics/anomalies/ks-exchange/first_scalar.md)
and the [mixed transition](generating.md) give a local representative
at the first order above the three leading vertices. This includes
the even part of the disk. Keep $A=zX$, $B=zY$, $\Phi=z^2\phi$,
$V=z^2u$ and the volume $\Omega=z^{-2}dy$ of the [chart construction](../README.md).
Write $\ell=dz/z$,
$$
 G=(1-\lambda\Phi)^{-1},\qquad t=\partial\log G,\qquad
 U=GV,\quad H=GW,\quad R=GL,\qquad f_U=\ell(U).
$$
Define $S_j(U,H,R)$ by taking the coefficient of $x^j$ in
$$
 \tfrac12\operatorname{Tr}
 \left((M_U+xU\otimes\ell)
       [M_R+xR\otimes\ell,M_H+xH\otimes\ell]\right),
$$
where $M_U$ is the Jacobian with vector index first. There is no cubic
term since a product of the three rank-one factors has symmetric
trace. Define the two-form
$$
 \gamma_U=\partial(t_i+2\ell_i)\wedge\partial U^i
       +\tfrac12\big(\ell\wedge\partial(t(U))-t\wedge\partial f_U\big).
$$
The first term uses the contraction of the differentiated covector
and vector entries in the flat chart.

**Formula.** At the first correction order take zero for the gauge
vertex, and take
$$
 \boxed{\begin{aligned}
 I_{\rm disk}^{(1)} &=
 -\frac{\lambda N}{8}\int G B\,\gamma_U
                   \wedge(\partial A+A t/2),\\
 I_{\rm sphere}^{(1)} &=
 -\frac{\lambda^2}{2}\int G^{-1}
       (S_0-S_1/2+S_2/2)\,\Omega .
 \end{aligned}}                                                        \tag{1}
$$
All fields in these expressions are unrestricted. Use the defining
trace of $\mathfrak{so}(8)$ and extract arbitrary polarized scalar
labels as in the flat formula. The sphere is invariant under inversion,
while the disk has exactly the [prescribed translation](generating.md#closed-mixed-transition-with-moving-scalar-labels).
At $\Phi=0$ these give the [primary symmetric representative](../README.md#the-first-moving-mixed-correction)
on unrestricted inputs. In particular the disk becomes
$\lambda N\int B\ell\wedge\partial f_V\wedge\partial A/4$.
For the sphere use $M_V=z^2(M_u+2u\otimes\ell)$. The three
coefficients after collecting in $M_u,u\otimes\ell$ are
$1,\ 2-1/2=3/2,\ 4-2+1/2=5/2$.

## Derivation

First perform the moving-background substitution in the flat formula.
There $G$ becomes $z^2G$, the logarithmic differential becomes
$t+2\ell$ and the weighted vectors become $U,H,R$. In the last
factor of the disk,
$\partial X+X(t+2\ell)/2=(\partial A+At/2)/z$.
This gives a chart solution with $S_0$ alone and
$\beta_U=\partial(t_i+2\ell_i)\wedge\partial U^i$ in place of
$\gamma_U$. The leading vertices are intrinsic. The table in
the [flat calculation](../../../physics/anomalies/ks-exchange/first_scalar.md#which-equations-enter)
shows that all equations at this order are affine in the three
corrections, with the leading vertices held fixed.

Write $C=P^*$ for chart inversion. The pullback of the transformed
Jacobian is conjugate to $M_U-f_U I-U\otimes\ell$. Identity terms
drop from the trace commutator, so averaging the two sphere
expressions gives the second line of (1). The transformation of the
disk follows from $C\ell=-\ell$ and
$\Gamma=J^{-1}\partial J=-\ell I-\partial y\otimes\ell$.
For the row $h=t-2\ell$ the differentiated target covector
and vector contract to
$$
 C\beta_U=(\partial h-h\Gamma)\wedge(\partial U+\Gamma U)
         =\partial h_i\wedge\partial U^i
              +\ell\wedge\partial(h(U))+h\wedge\partial f_U.
$$
Here $\partial h_i\wedge dy^i=0$ and
$\partial\ell_i=-\ell_i\ell$. Expanding the last line gives
$$
 C\beta_U-\beta_U=\ell\wedge\partial(t(U))+t\wedge\partial f_U,\qquad
 \gamma_U=\tfrac12(\beta_U+C\beta_U)-t\wedge\partial f_U .
$$
Thus $C\gamma_U-\gamma_U=2t\wedge\partial f_U$.
In (1) this gives the translation
$-N\lambda^2\int G^3B\,\partial\Phi\wedge\partial f_V\wedge\partial A/4$.

To check the local equation, write $D$ for the positive candidate
(3) of the [mixed transition proof](generating.md#two-trees-and-the-scalar-variation).
The pullback of the chart solution solves the equation with the
pulled-back box. By that proof adding $D$ to its disk gives a
solution for the original box. In the one-vector equation the box
vanishes and $D$ contributes zero. Indeed its gauge operator has
two-form $G t\wedge\partial f_U$ relative to $\Omega$. Its vector
has zero divergence and annihilates $t$, so the three placements
against $\sqrt G$ times the gauge cubic sum to zero by parts.
The four-vector equation contains only sphere trees and the
scalar differential. The gauge equation at this order uses
only leading disks in the two-disk tree. It follows that averaging
the original chart solution with this adjusted pullback solves
all rows. This average gives precisely (1).

## Regularity and continuation

Each component of $U,H,R$ is divisible by $z^2$, each Jacobian
by $z$, and the same holds for the rank-one replacements. Their
triple products cancel the denominator of $\Omega$. The differential
$t$ is divisible by $z$. The potentially singular contraction
$\partial\ell_i\wedge\partial U^i$ equals
$-\ell\wedge\partial f_U$ where $f_U=zGu^z$.
The derivative of the leading $z$ disappears in this wedge.
Also $t(U)$ is divisible by $z^3$. Thus every coefficient is
polynomial through the divisor, and the same formula works at
the other pole.

These representatives can be continued by the
[triangular recursion](transport.md#moving-a-partial-solution).
Indeed the scalar-free disk and sphere agree with the primary
class. Their higher scalar coefficients at this correction order
already solve the required equations and their pullbacks realize
the mixed and sphere transitions. Hence the corresponding cycle
coordinates are invariant and can be retained at those steps.
All higher correction orders remain subject to their own contact
equations.


## Coordinate check

The [script](representative.py) evaluates the coordinate change
at an unrestricted point $(z,x,y)$ with $z\ne0$, with independent
first jet of $U$ and symmetric second jet of $T=\log G$.
It uses $JU$ and $J^{-\mathsf T}t$ directly in the transformed
formula and differentiates with respect to source coordinates.
It checks the full disk difference as two-forms, both Jacobian
formulas for the sphere and all coefficients of the transformed
trace commutator. After expanding and collecting, $2\gamma_U$
has 36 terms in the three independent entries and
$2(S_0-S_1/2+S_2/2)$ has 108.
The [receipt](representative.json) uses SymPy.

~~~sh
python3 -B representative.py | cmp - representative.json
~~~
