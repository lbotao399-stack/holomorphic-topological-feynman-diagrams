# The last fixed sign on class 647

For the [one-corner density](disk_map.md), $T[1009]<0$ pointwise.
This completes that class with the [two endpoint signs](offset.md)
and three [changes of sign](../planar/triangle/moving_sign.md).

Use the coordinates of [the displaced corner](offset.md) with
$(P,P_1,P_2,Q,J,L,A,C,B)=(0,4,7,5,3,6,2,8,1)$.
Here $B$ moves away from $P$. In particular the ordinary chain
uses the two interior poles $L,J$, so its stresses can be kept
fixed. Compensate the $BJ$ motion by exchanging weight with
$PJ$. The grounded matrix sees only the sum of the weights on
these two chords, so this gives zero. We will show that the
$BC$ and $BQ$ contributions are both strictly negative.

## A cubic on three coordinates

Temporarily restrict vectors to $C,Q,L$ in that order.
Use the three coordinates of $\xi$ in this order and define
$$
 [ij]_X=X_i\xi_j-X_j\xi_i
$$
and likewise with $Y,Z$. Write
$$
 \begin{aligned}
 P_C(\xi)&=-\xi_C[CL]_Z\det(X,Y,\xi),\\
 P_Q(\xi)&=[CL]_Y[LQ]_Z[CQ]_X
                         -[CL]_Z[CQ]_Y[LQ]_X .
 \end{aligned}                                                     \tag{1}
$$
Use $w=(-a,-b,1)^t$ and the same restriction $D_3$ of $D=M^{-1}$.
For any cubic $P$ let
$$
 \mathcal T(P)=6P(w)+(\Phi+2E)\,\tfrac12
                \sum_{i,j}(D_3)_{ij}\partial_i\partial_j P(w),
$$
with the positive factors $\Phi,E$ of [the quartic formula](offset.md#positive-gaussian-factors).
The signed density on 1009 is
$$
        -\frac{\rho^2\rho' m^2}{8\pi^3 U^{5/2}X_*}
                  \big(z_C\mathcal T(P_C)+z_Q\mathcal T(P_Q)\big).
                                                                    \tag{2}
$$

To check the reduction, use the $J$-row variation from the
earlier calculation. It supplies the factor $(n')^t\xi$ in the
terminal determinant, leaving three rows. The $Q$-row variation
can be taken as $r=X\times Y=\rho_R R$ on these three coordinates
by the signed complementary minors. This accounts for the absent
$\rho_R$ in (2). Take a column $\ell$ with
$\ell^t X=0,\ \ell^tY=-z_Q$. The apex motion has
$\dot Y=Z,\ \dot Z=-Z$, so this is the required $Q$ row.
For a row variation $s$ define the column
$$
      V(s)=\left(s_C[CQ]_Y/Y_C,\ s^t\xi,\ s_L[LQ]_Z/Z_L\right)^t .
$$
The three columns left in the determinant are
$$
  \left(-[CL]_Y/Y_C,0,[CL]_Z/Z_L\right)^t,\quad
       V(r),\quad V(\ell)-(z_C/Y_C)\xi_C e_C .
$$
Indeed the $C$ and $L$ entries in $V$ enforce the missing $CP,LB$
conditions. Expanding and using the defining scalar products
of $\ell$ gives, up to common sign,
$(z_C P_C+z_Q P_Q)/(Y_C Z_L)$. The Gaussian pairing with
$(n')^t\xi$ gives exactly $\mathcal T$ by the same argument as
in the [six-argument formula](quartic.md#six-gaussian-arguments),
since $D n'$ and $D n$ agree on $C,Q,L$. This proves (2)
up to orientation.

## Positive integer expansions

Eliminate $J$ from $M$. Write $x,y,z$ for the new weights on
$CQ,CL,QL$, respectively. In order $C,Q,L$ the reduced matrix
has these off-diagonal weights with minus signs. Its three
boundary weight columns are of the form
$$
             (I,0,aI)^t,\qquad(0,m_1,n_1)^t,\qquad
                           (i_1,j_1+k_1,l_1)^t ,
$$
with all parameters positive. Here $j_1=z_Q$ and $k_1$ is the
additional $QB$ weight through $J$. The diagonal is given by
the row sums of all incident weights. Denote this matrix by
$S$, so $D_3=S^{-1}$. Its $C$ row is unchanged since $CJ$ is
absent. In particular $b=(a S_{CC}+y)/x$.

The [integer expansion](shift_apex.py) computes the two cubic
values and the two half-Hessian contractions independently.
Use $\operatorname{adj}(S)$ in place of $D_3$, including in the
three harmonic columns, and replace $I$ by one in the first
boundary column only. Also replace $w$ by $xw$. These changes
multiply both cubics by the common positive factor
$(\det S)^3/I$, with further factors $x^3$ on their values and
$x\det S$ on their contractions. The full support sizes are

| Polynomial | Cubic value | Half-Hessian contraction |
|---|---:|---:|
| $P_C$ | 21354 | 68056 |
| $P_Q$ | 34630 | 56871 |

Every nonzero coefficient is a positive integer. This verifies
strict positivity in (2), including the subtraction in (1).
The magnitude extends by continuity and never vanishes.
At unit weights the [direct check](shift_apex.json) gives
$8\pi^3 U^{15/2}$ times the density as
$-41410027980-19983358500=-61393386480$.

~~~sh
python3 -B shift_apex.py | cmp - shift_apex.json
~~~
