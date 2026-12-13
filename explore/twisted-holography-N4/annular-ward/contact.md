# Local sewing of the annulus index

Here is a check that the tangent character and the normal trace in
[the residue calculation](README.md) use the correct local contact.
There are two issues. Index formulas for integrated classes alone do
not fix the local ghost density, and a heat-kernel composition uses
graded signs that must be compared with the ordered Wick operation.
We treat both explicitly, without using the known value of $Q_1$.

## Tangent diagonal with two gauge variations

Put $A=\mathrm i g c$, $B=\operatorname{ad}_A$ acting on matrices.
The ghost is odd. Use arbitrary first jets $B_a=\partial B/\partial z_a$
at the insertion and initially put $B(z)=z_1B_1+z_2B_2$. We use the
[flat heat normalization](../../../sources/LLC_main.tex#L1578).
The variables $\bar z_a=x^-_{\dot a}$ satisfy
$d\bar z_1d\bar z_2=dx^{-\dot+}dx^{-\dot-}$. In particular
$$
 \Omega\,d\bar z_1d\bar z_2=-8\,d^4x_E,\qquad
 \Omega=2dz_1dz_2 .
$$
In the complex orientation the first product would be positive
$8\,d^2z_1d^2z_2$, so the orientation conversion is negative.
Writing $\iota_a$ for contraction against $d\bar z_a$, take
$$
 D=-2\sum_a\iota_a\partial_a,\quad
 K_T=\exp(-T\{\bar\partial,D\}),\quad
 J=DB+BD=-2\sum_a\iota_a B_a.
$$
Here $\partial_a=\partial/\partial z_a$. Both $D,B$ are odd,
$D^2=0$, $J$ is constant and $DJ=JD$. The curvature insertion in
the heat diagonal of the twisted tangent complex
$\bar\partial+B$ is $J$. Its quadratic term is
$$
 \int_{\substack{t_i\ge0\\t_1+t_2+t_3=T}} K_{t_1}J K_{t_2}J K_{t_3}
                 \,dt_1dt_2
 =\frac{T^2}{2} J^2 K_T .
$$
Only the displayed bilinear Taylor coefficient of the heat operator
is used, so no flatness condition on $B$ at higher orders is needed.

The kernel of $K_T$ at the origin, with holomorphic volume removed,
is $-d\bar z_1d\bar z_2/(32\pi^2T^2)$. Moving one odd $B_b$ through
one contraction in $J^2$ gives a minus. Also
$\iota_1\iota_2(d\bar z_1d\bar z_2)=-1$. Hence
$$
 \operatorname{Tr}\big(J^2K_T\big)(0,0)
   =-\frac{\operatorname{Tr}(B_1B_2)}{4\pi^2T^2},
 \qquad
 \frac{T^2}{2}\operatorname{Tr}\big(J^2K_T\big)(0,0)
   =-\frac{\operatorname{Tr}(B_1B_2)}{8\pi^2}.
$$
The trace here is on the matrix space. We evaluate a kernel at the
mark after the two contractions have removed its two relative
antiholomorphic differentials. An ordinary operator supertrace on
the tangent Dolbeault complex of a degree-lowering endomorphism
would vanish. In the second identity
the right side equals $-\operatorname{ch}_2(\operatorname{End}E)/\Omega$,
including the orientation reversal. This gives a direct local
representative for the two characteristic insertions. The normal
operators commute with the tangent heat kernel and the tangent
action, so each of the closed diagonal traces carries exactly
this factor.

## Why the local cut is the same integral

Expand both $J$ in the integrand. The term containing $D K_{t_2} D$
vanishes. The remaining three operators, writing $K_i=K_{t_i}$, are
$$
 K_1 B D K_2 B D K_3,\qquad
 D K_1 B K_2 B D K_3,\qquad
 D K_1 B D K_2 B K_3.
$$
At the origin their values are respectively $t_jJ^2K_T/T$ for
$j=1,2,3$. For example the last operator is $J D K_{t_1+t_2} B K_3$.
The heat bridge between $x$ on the left and zero on the right has
mean $t_3x/T$ at the indicated multiplication. Acting by $D$ on
the left gives $t_3 J K_T/T$ at zero. For the first operator use
$BD=J-DB$ on the left and the same mean. The middle follows by
subtraction. This calculation keeps both differentiated placements.

For the ultraviolet face $t_j=\varepsilon$ and $t_k,t_l\ge\varepsilon$
put $r_i=t_i/T$. The Jacobian is
$$
 dt_kdt_l=\frac{\varepsilon^2}{r_j^3}dr_kdr_l,\qquad
 \frac{t_j}{T^3}dt_kdt_l=dr_kdr_l .
$$
Each region is exactly $r_j=\min_i r_i$ with that index fixed.
The three regions fill the unit simplex once except for measure-zero
ties. Their total area is $1/2$. A finite upper time bound tends
to the same result as $\varepsilon$ tends to zero by domination
by this constant simplex density. Thus replacing the constant-time
diagonal by the cut prescription has no free finite subtraction
on this tensor. In fact each face with both remaining times at
most $L$ integrates to
$1/6-\varepsilon/(2\varepsilon+L)+\varepsilon/(2(\varepsilon+2L))$.
To pass from this operator order $O$--$x$, $x$--$y$, $y$--$O$
to the edge labels below, interchange the first two times.
Their simplex and cutoff bounds are permutation invariant.

## Wick orientation and local source

We check the conversion to the
[ordered fibre convention](../../../sources/LLC_main.tex#L1799)
directly. The three ordered edges are
$(12,1O,2O)$, with $O$ at zero and the first two vertices at $x,y$.
For the two-ghost output, the interactions at both points must
be $(B\gamma)\beta$. Indeed a $\gamma^3$ vertex has no ghost and
a $bc^2$ vertex cannot attach to the marked matter. A loop at one
point vanishes on the pulled-back positive form degree, and two
parallel lines have zero exterior product since their relative
antiholomorphic span has dimension two and their two one-forms
are parallel. Thus the triangle exhausts this contact.

On a line of displacement $h$ the coefficients before integration
in heat time $t$ are
$$
 K(t,h)=\frac{-e^{-|h|^2/(2t)}}{32\pi^2t^2}d\bar h_1d\bar h_2,\qquad
 DK(t,h)=\frac{-e^{-|h|^2/(2t)}}{32\pi^2t^3}
       (\bar h_1d\bar h_2-\bar h_2d\bar h_1).
$$
Remove the three scalar factors and include the cut sign
$(-1)^{j-1}$. The three wedge products, in the specified edge
order, each give
$$
 (\bar x_1\bar y_2-\bar x_2\bar y_1)
 d\bar x_1d\bar x_2d\bar y_1d\bar y_2.
$$
For the middle cut setting $d\bar x=0$ in the one-forms gives
the extra minus canceled by its cut sign. For the first cut use
$d\bar x=d\bar y$ there, and for the last use $d\bar y=0$.

In the word $B(x)\gamma_x\beta_x B(y)\gamma_y\beta_y\gamma_0\beta_0$
the fibre derivatives act from the rightmost edge to the leftmost.
In the two directed cycles they remove the odd letters in orders
$(\beta_0,\beta_x,\beta_y)$ and $(\beta_y,\beta_0,\beta_x)$.
The signs of the three left derivatives are $(+,-,+)$ and
$(-,-,-)$ respectively. The three inverse-pair signs multiply to
$-1$, so each orientation gives $+\tau\operatorname{Tr}(B(x)B(y))$.
The permutations of the ordinary vertices cancel their factorial.
Equivalently, relative to the single unordered self-contraction
$-\tau$ of the normal mark this ordered pair of propagators has an
extra minus. The graded composition of two kernels containing
an odd one-form and an odd fibre operation crosses one such pair.
The ordered Wick operation places the entire spatial factor on
the left before the fibre differentiations.

For a check of every scalar, the $2$ by $2$ precision matrix for
each complex coordinate of $(x,y)$ has determinant
$D_0=T/(t_1t_2t_3)$. The scalar Gaussian volume is
$(2\pi)^4/D_0^2$. Contracting the displayed antiholomorphic determinant
against $\operatorname{Tr}(B(x)B(y))$ gives
$8\operatorname{Tr}(B_1B_2)/D_0$ in the normalized Gaussian. Indeed
each covariance contributes twice the inverse precision, and the
two terms of the determinant give opposite ordered products of odd
coefficients. This also proves directly that only the first jets
enter. Simultaneous phase rotation forces total holomorphic degree
two. A constant and a second jet give zero since their two
covariance columns coincide. No restriction to waves of a special
momentum has entered.

The resulting coefficient of $\tau\operatorname{Tr}(B_1B_2)$ in a
single cut, including the two volumes, is
$$
 -\frac{64}{(32\pi^2)^3}
   \frac{t_j}{(t_1t_2t_3)^3}
   \frac{(2\pi)^4}{D_0^2}\frac{8}{D_0}
 =-\frac1{4\pi^2}\frac{t_j}{T^3}.
$$
This is the same diagonal and the same cut density found above.
Its integral is $-1/(8\pi^2)$. The calculation fixes the sign
between the character and the particular ordered cochain, with
the two external gauge variations kept odd throughout. The
[closed-channel calculation](README.md) determines the two color
traces, the rank dependence and the marked normal multiplicity
before this identification.
