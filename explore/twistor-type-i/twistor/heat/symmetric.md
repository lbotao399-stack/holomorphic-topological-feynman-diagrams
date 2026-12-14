# Restoring inversion symmetry at topology degree zero

Use the two affine charts of the [global prescription](README.md)
and let $C$ denote pullback by their unitary interchange. The
leading sphere $S$, leading open data $B$ and both heat lines
are invariant. Suppose the [single-chart choice](mixed_ward.md#a-version-adapted-to-a-single-affine-chart)
of the corrected sphere $R$ has been used, and $W$ is the full
degree-zero local initial value, including its pure closed part.
The action in the other chart is obtained by applying $C$ to
the **whole** solution, using the same metric. We give the
nonlinear correction needed to average them. It is a regular
local pure cubic in closed two-form slots with scalar coefficients.
It is essential even on jets supported off the divisors.

Write $\{\, ,\,\}_0^c$ for the odd closed bracket on local
functionals, with the [ordered current](README.md#both-edges-and-their-homotopy).
For an odd first argument use the usual extension
$\{X,Y\}=-(-1)^{(|X|+1)(|Y|+1)}\{Y,X\}$.
All signs below use the [total-field convention](gauge_ward.md#from-a-marked-supertrace-to-an-action-coefficient).
Put
$$
 \delta=Q+\{S,\cdot\}_0^c,\qquad D=CR-R .
$$
On pure closed inputs, $\delta^2=0$ and $\delta D=0$ by the
two negative-degree equations. For $0\le s\le 1$ use
$$
 \begin{aligned}
 R_s&=R+sD,\\
 W_s&=(1-s)W+sCW+\frac{s(1-s)}{2}\{J,D\}_0^c,                         \tag{1}
 \end{aligned}
$$
where the local **bilinear** generator $J$ is given below.
These data solve the degree-zero equations. At $s=1/2$ the
action is invariant under $C$, including at positive lengths.
The corrected sphere is exactly the averaged one from the
[affine construction](../auxiliary/representative.md).

## Explicit local generator

Use the first chart and its coordinate $z=Z_1/Z_0$.
Keep $G=(1-\lambda F^2\phi)^{-1}$ and $U=GV$ as in the
[three-vector construction](cubic_primitive.md). On the
complement of the divisors set
$$
 \ell=\partial\log z,\qquad f=\ell(U),\qquad
 M^i{}_j=\partial_j U^i,\qquad A=U\otimes\ell.
$$
Products of odd entries keep their written order. Use
$\langle H\rangle$ for the integral of the top antiholomorphic
coefficient of $G^{-1}H$ with the volume $\Omega$.
Auxiliary factors sit on the left and the volume is a fixed
density for this coefficient operation. In particular the
free derivation differentiates inside this notation with
the usual left signs including its action on $G^{-1}$.
The two functionals are
$$
 \boxed{\displaystyle
 R=\frac{\lambda^2}{12}\langle\operatorname{Tr} M^3\rangle,\qquad
 J=-\frac{\lambda}{4}\langle\operatorname{Tr}(M A)\rangle .}             \tag{2}
$$
Indeed the fully alternating polarization of $\operatorname{Tr}M^3$
is three times $\operatorname{Tr}(M_U[M_H,M_L])$ on the three
vector labels, so the first expression has precisely the
[corrected sphere normalization](../../../physics/anomalies/ks-exchange/first_scalar.md).
The second has odd parity since two odd vectors are integrated
in antiholomorphic degree three.

Under $C$ the transformed Jacobian is conjugate to
$M-f I-A$, by the [Jacobian rule](../auxiliary/representative.md#derivation).
The rank-one matrix transforms by the same conjugation on
$-A$. The identity term contributes zero to the cube trace
since $f^2=0$ and the trace of the square of an odd matrix
vanishes. The product trace in $J$ changes sign since
$\operatorname{Tr}A^2=f^2=0$. Thus $CJ=-J$ and
$$
 D=-\frac{\lambda^2}{4}
       \left\langle\operatorname{Tr}(M^2 A-M A^2)\right\rangle .         \tag{3}
$$
Here the three cyclic orders give the same sign and
$\operatorname{Tr}A^3=0$. Also $CD=-D$. In fact the square of
the interchange changes both fibre coordinates by a common
minus sign. This preserves the chosen reference chart,
all the local formulas and the heat prescription.

The key identity is
$$
                              \delta J=D .                             \tag{4}
$$
The Dolbeault part integrates to zero. For the rest let $d$
denote the variation with that part removed. The weighted
vector and scalar rules yield
$$
 dU=-\lambda U\cdot\partial U,\qquad
 dG=\lambda G b,\qquad
 b=\operatorname{div}_{\Omega} U-U(\log G).
$$
Thus integration against $G^{-1}\Omega$ turns
$(d/\lambda-b)$ on an integrand into the odd derivation
$\mathcal D=d/\lambda+U\cdot\partial$ under the integral.
The identity follows from the integral of the divergence
of $G^{-1}U$ times the integrand, with $U$ **on the left**.
Direct differentiation gives
$$
 \mathcal D U=0,\qquad \mathcal D M=M^2,\qquad
 \mathcal D\ell=-f\ell,\qquad \mathcal D A=A^2 .
$$
For the second identity the derivative on the first $U$ in
$-U^j\partial_j U^i$ produces
$-(\partial_k U^j)\partial_j U^i=(M^2)^i{}_k$.
For the last two use $\partial_j\ell_k=-\ell_j\ell_k$
and $U f\otimes\ell=A^2$. Applying this rule to $M A$
gives exactly (3).

All uses of regularity here hold at the missing line as
well. In a regular projective frame, $U$ has a double zero
on each divisor. Its first derivative and the two rank-one
products with logarithmic derivatives of $Z_0$ and $Z_1$
retain at least one zero on each. The transported $M$ is
the ordinary derivative plus terms of this last type and
identity multiples of the same vanishing order. This follows
by the same projective Jacobian calculation, with denominator
the linear coefficient of $Z_0$ in that frame. Both factors
in the product trace in (2) therefore absorb the complete
volume pole. The divergence used in the integration by
parts has the extra vector $U$ as well. All functionals and
their Euler derivatives are regular upon extension, including
the one-derivative sewing in (1). The calculations can
equivalently be made on compact tests off the divisors and
extended by the pointwise identities of their smooth Euler
derivatives.

## Equations and propagation

At zero, the degree-zero mixed equation is
[linear in $R,W$](mixed_ward.md#the-mixed-heat-equation)
with the leading vertices fixed. The additional pure term
in (1) has no open slots. It cannot contribute to that
equation, and $R_s$ satisfies the linear degree-minus-one
identity. In the pure sector the only nonlinear dependence
on $R,W$ is $\{R,R\}_0^c/2$.
Substituting the straight average of both data into the
equation therefore leaves
$-s(1-s)\{D,D\}_0^c/2$. The odd Jacobi rule and (4) give
$$
                   \delta\{J,D\}_0^c=\{D,D\}_0^c .
$$
This proves the claim at the local limit. The insertion is
pure of arity three since the closed edge removes one
two-form from each factor, and the scalar never contracts.

For clarity, there is an exact positive-length formula.
Write $\mathcal T_L(X)$ for the sum of closed trees with one
$X$ and arbitrary leading spheres on $P_{0,L}^c$, and
$\mathcal T_L(X,Y)$ for the analogous sum with two distinct
insertions. These are the first and second variations of
the connected tree sum. The corrected degree-minus-one trees
interpolate linearly, with difference $D_L=\mathcal T_L(D)$.
For degree zero the positive-length answer is the linear
interpolation of the two positive-length solutions plus
$$
 \frac{s(1-s)}{2}
  \left(\mathcal T_L(\{J,D\}_0^c)-\mathcal T_L(D,D)\right).             \tag{5}
$$
Indeed only trees on two corrected spheres depend
quadratically on the interpolation. Their second derivative
uses two labelled insertions. All terms in (5) are ordinary
trees with regular sources and have the [rooted bounds](forward.md#proof).
In particular no new short-length loop product is introduced.

Let $\delta_L=Q+\{S_L,\cdot\}_L^c$. The tree transport of
an initial closed defect gives
$$
 \begin{aligned}
 \delta_L\mathcal T_L(\{J,D\}_0^c)&=\mathcal T_L(\{D,D\}_0^c),\\
 \delta_L\mathcal T_L(D,D)+\{D_L,D_L\}_L^c
                         &=\mathcal T_L(\{D,D\}_0^c).
 \end{aligned}
$$
For the first line vary the initial sphere by the displayed
single insertion. For the second vary it by a formal multiple
of $D$ and take the second derivative. Lower initial defects
are zero by $\delta D=0$ and the leading identity, so no
other marked insertion occurs. This is the tree part of
the [pair transport identity](forward.md#transport), valid
by taking the lower endpoint to zero on trees. Hence the
variation of (5) cancels the finite-length interpolation
defect exactly. Formula (5) is compatible with composition
by construction. Both its terms are invariant, and $C$ takes
the interpolation parameter to $1-s$.

## A nonzero test of the averaging defect

Use affine derivative symbols at $z=1$, no scalar and
$\ell=e^0$ in the zero-based coordinate frame. Discard only
a common nonzero coefficient for each sewn tensor. The
highest holomorphic derivative orders in $J$ and $D$ are
one and two. The corresponding polarized symbols are
$$
 \operatorname{Alt}_{12}\ell(U_1)k_1(U_2),\qquad
 \operatorname{Alt}_{123}\ell(U_1)k_1(U_2)k_2(U_3),
$$
where $\operatorname{Alt}$ is the full signed sum.
These follow by expanding (2) and (3). The $M A^2$
term is of lower order. Vary the last slot with momentum
the negative of the sum of the preceding momenta. This gives
one covector per end. Take their determinant with the
outgoing current from the first end. Each derivative on a
fixed coefficient instead of an external label would
reduce the total order.

For two copies of $D$, take external momenta
$e^1,e^2,e^0,-e^0-e^1-e^2$ and respective vector directions
$e_0,e_2,e_0,e_0$. The three pairings, with label one joined
in order to labels two, three and four and the complementary
pair in cyclic order, give
$$
                             0,\quad 0,\quad 1 .
$$
In particular even the principal symbol of the defect of
naive averaging is nonzero **on conserved momenta**. For
$J,D$ take $e^1,e^2,-e^1-e^2$ and directions $e_0,e_2,e_1$.
The three cyclic choices of singleton on the first end
give $0,1,1$. Exterior slots can be tested by assigning
three independent antiholomorphic generators and, in the
four-slot case, one ordinary degree-zero input with its
odd auxiliary coefficient. These nonzero symbols detect
the local functionals modulo total derivatives by testing
with smooth compactly supported amplitudes times the
corresponding plane waves and taking the top frequency
coefficient on a small regular patch.

The [integer check](symmetric.py) expands the trace change in
the exterior algebra on the three vector and nine Jacobian
entries. It uses $\ell=e^0$, sufficient by change of basis
and polynomiality. There are ten nonzero cubic terms in
the difference of the cube traces. The [record](symmetric.json)
also evaluates both principal symbols on every coordinate
choice of vector directions at the stated momenta. Five of
the 27 and fifteen of the 81 respective sums are nonzero.

~~~sh
python3 -B symmetric.py | cmp - symmetric.json
~~~
