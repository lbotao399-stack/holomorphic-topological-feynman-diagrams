# Two motions at the start of the chain

For [class 1905](offset.md),
$$
               \boxed{T[581]>0,\qquad T[551]<0}
$$
pointwise. Thus four individual densities have fixed signs,
and the remaining two [change sign](../planar/triangle/moving_sign.md).
The argument includes the effects of the two intermediate
chain vertices when the pole moves.

## The two terminal insertions

Use [the offset coordinates](offset.md#graphs-and-transfers),
including the matrices $M,D$ in order $C,Q,J,L$ and the two
vectors $n,n'$ with $w=w(\theta_E)$ and $w'=w(\theta_B)$.
Write $[ij]_X=X_i\xi_j-X_j\xi_i$ on the four terminal Gaussian
coordinates $\xi$, and likewise for $Y,Z$. Put
$D_{ijk}=\det(X,Y,\xi)_{ijk}$ with rows taken in the indicated
order. Define the two quartics
$$
 \begin{aligned}
 P_L={}&\rho'(n')^t\xi\ [CL]_Y D_{CQL}\xi_L,\\
 P_J={}&-[QJ]_X [CL]_Y[LJ]_Z D_{CQL}\\
       &+[JL]_X\big([CL]_Y[LQ]_Z D_{CQJ}
                          +[CL]_Z[CQ]_Y D_{QLJ}\big).
 \end{aligned}                                                       \tag{1}
$$
For a product of four linear functions let $H_1$ be the sum over
the six ways to pair two by $D$ and evaluate the other two at $w$.
Let $H_2$ sum the three complete pairings by $D$.
Extend linearly and write
$$
                  \mathcal F(P)=2H_1(P)+\Phi H_2(P).
$$
This is the [conditional Gaussian moment](quartic.md#six-gaussian-arguments)
for any quartic by separating the two $n$ arguments.

For disk 581 the signed density, in units of
$\rho^2 m^2/(8\pi^3 U^{5/2} X_*)$, is
$$
          t_{PL}\mathcal F(P_L)+t_{PJ}\mathcal F(P_J),             \tag{2}
$$
where $t_{ij}$ denotes the original edge weight. To see this,
use the chart $B=(0,0),P=(1,0),J=(0,1)$ in the chain calculation,
with $P_i=(r_i,s_i)$ and $z_i=1-r_i-s_i$.
Write $K$ for the remaining terminal block after subtracting
the ordinary stresses. Before grounding the $J,B$ entry from
the chain stresses is
$$
       \tau=\sum_{\ell=0}^2 \tau_\ell,\qquad
       \tau_\ell=x_\ell E_\ell F_\ell/(r_\ell r_{\ell+1}),
$$
in the notation of [the common calculation](quartic.md#why-the-two-null-columns-enter).
Thus $(KZ)_J=\tau$. For motion of $P$ away from $B$ the
harmonic columns satisfy $\dot Y=-Y$, $\dot Z=Y$, $\dot X=0$.
Subtract $x_0$ times the first fibre derivative. The grounded
ordinary stresses are now unchanged and $\dot\tau=x_0s_1$ by
differentiating the first link. As $(KY)_J=t_{PJ}+x_0s_1$,
the terminal derivative must have $J$ row pairing to $-t_{PJ}$
with $Z$. Likewise the $L$ row must pair to $-t_{PL}$ with
$Z$. All other missing-edge conditions are unchanged.

For clarity, use $r=X\times Y$ on $C,Q,L$ and
$s=X\times Z$ on $Q,J,L$, extended by the missing zero entries.
They equal $\rho_R R$ and $\rho'n'$ respectively.
As before the $CL$ variation has only $C,L$ entries
$-[CL]_Y/Y_C,[CL]_Z/Z_L$. The next variation has $Q$ row $r$
and zero $J$ row. For a variation with $J$ row $b$ and
$b_C=0$, $b^t X=0$, choose the $Q$ row to be $b_Q h$,
where $h_J=1$, $h^t X=h^tY=0$. With no $CL$ change the column
is
$$
 \left(
 b_Q h_C [CQ]_Y/Y_C,\quad b_Q h^t\xi,\quad b^t\xi,\quad
 (b_Q h_L[LQ]_Z+b_L[LJ]_Z)/Z_L
 \right)^t.
$$
Take $b=s$ for the third fibre direction. Then take a fourth
column with $b^t Z=-1$ for the $J$ insertion, or the single
entry $-\xi_L/Z_L$ for the $L$ insertion. Expansion gives (1)
divided by $Y_C Z_L$, up to common sign. For instance
$b_Ls-s_L b$ paired with $\xi$ gives $[QJ]_X$ and
$b_Qs-s_Q b$ gives $[JL]_X$. Likewise
$(h_Lr-r_L h)^t\xi=-D_{CQJ}$ and
$(r_C h-h_C r)^t\xi=D_{QLJ}$.
The two minor factors in $r,s$ and $Y_C Z_L$ remove these
same factors from [the normalization](offset.md#the-four-densities).

## Strict positivity of the quartic moments

On $P_L$ all the contractions are positive by the first row of
the [positive factor table](offset.md#positive-gaussian-factors).
In particular $[CL]_Y$ has positive pairing with $w$, and
$D_{CQL}=\rho_R R^t\xi$. For $P_J$ use an exact integer
coefficient test. Use the thirteen positive arguments
$$
        a,z_C,c,e,f,g,z_Q,i,y_J,k,m,u,y_L
$$
in $M$, with off-diagonal entries the negatives of the five
interior weights and diagonal given by the incident sums.
The [replay](last_pole.py) verifies the following positivity.

| Cleared polynomial | Terms | Coefficients |
|---|---:|---|
| $\Delta^3(ck)^2 H_1(P_J)/i^2$ | 111605 | strictly positive |
| $\Delta^3 H_2(P_J)/i^2$ | 1471 | strictly positive |

In detail replace $(X,Y,Z)$ by $(\Delta X/i,\Delta Y,\Delta Z)$
and divide each $D_{ijk}$ by $\Delta$ after this replacement.
This multiplies (1) for $J$ by $\Delta^4/i^2$. Replace $w$ by
$ckw$, pair using $\operatorname{adj}(M)/\Delta$ and divide
the two sums once more by $\Delta$. Each indicated division
is performed exactly over the integer polynomial ring. This
proves (2) has positive magnitude.

## The chain correction on 551

Disk 551 moves $B$ away from $P$. Use the positive cubics and
the functional of [the apex calculation](shift_apex.md) on
$C,Q,L$ with the present effective matrix. In the units of (2)
the signed density is
$$
 -\rho'\big(t_{CB}\mathcal T(P_C)+t_{QB}\mathcal T(P_Q)\big)
                          -t_{P_2 B}\mathcal I .                    \tag{3}
$$
The first group comes from the two indicated original spokes.
Indeed a displacement acting on just these edges leaves the
chain equations unchanged and uses exactly the two transverse
columns of that calculation. Its coefficient test applies to
the same positive Schur matrix. The motion on $P_1B$ alone can
be cancelled by exchanging weight with $P_1P$, hence gives zero.

To compute $\mathcal I$ eliminate $P_1$ alone. Denote the weights
from $P_2$ to $P,Q,J,B$ by $e_0,f_0,v_0,u_0$, their sum by $S_0$,
and the resulting $JB$ weight by $g_0$. Put $C_2=f_0/S_0$.
The correction is
$$
 \mathcal I=\frac{g_0}{e_0}\mathcal F(P_J)
       +\frac{n_Q^2}{m^2}\left(r_2 g_0+
                    \frac{m s_2 z_2}{C_2}\right)H_2(P_J).         \tag{4}
$$
Here is a derivation. For a terminal variation let $T_+$ realize
a unit **positive** derivative in $(KZ)_J$ at fixed positions,
the opposite of the insertion for $P_J$.
For the unit motion on $P_2 B$ the frozen derivative is
$$
              -r_2\chi\chi^t-\frac{s_2 z_2}{r_2}T_+,\qquad
              \chi=R_0+R_1=(-e_{P_2}+s_2 e_J)/r_2 .
$$
The first term changes the $P_2$ diagonal by $-1/r_2$ and its
entry against $J$ by $s_2/r_2$, as required by the linearized
equations. Its $J$ row pairs to zero with $X$ and to
$s_2 z_2/r_2$ with $Z$, explaining the second term.

Write $X_\ell=x_\ell r_\ell r_{\ell+1}$ as in the ordinary
chain argument. The contraction on $\chi\chi^t$ divided by
that on $T_+$ is
$$
       -(\tau_0+\tau_1)
           \left(X_0^{-1}+X_1^{-1}
                 +\frac{n_Q^2}{m^2}
                     \frac{H_2(P_J)}{\mathcal F(P_J)}\right).
$$
Indeed fix the last edge as section. Each of the two ordinary
derivatives in $X_\ell$ has terminal part
$(\tau_\ell/X_\ell)T_+$. A diagonal insertion therefore has
ratio $-\tau_\ell/X_\ell$. For the two cross terms use the
conditional Gaussian formula. The ratio of the weighted
moments of $f_j^2$ and $f_i f_j$ for $\{i,j\}=\{0,1\}$ is
$X_i/X_j+X_i(n_Q/m)^2 H_2(P_J)/\mathcal F(P_J)$, since the
repeated coordinate adds variance $1/X_j$.
Finally use the two-link identities
$$
 X_0^{-1}+X_1^{-1}=\frac{C_2}{m r_2},\qquad
 \tau_0+\tau_1=g_0+\frac{m s_2 z_2}{r_2 C_2}
$$
from the chain cofactor and Schur complement on $P_1$. Substitution
gives (4) with the sign in (3).

For positivity put $N_0=-n_Q>0$, $\theta=\theta_E$. In the
chosen chart write $Q=pP+qJ+zB$. Then
$$
 p=n^tY/n_Q,\quad q=n_J/N_0,\quad z=-n^t Z/N_0,\quad
 m=e_0 f_0/S_0,\qquad g=g_0+u_0v_0/S_0.
$$
Since $u\ge f_0v_0/S_0$, we have $N_0>u\theta$ and
$$
 N_0 S_0 z_2=u_0N_0+f_0(a z_C+b z_Q-g\theta)
                  >-f_0 g_0\theta .
$$
The coefficient on $H_2(P_J)$ in (4), multiplied by $m$, is
$$
 C_2 g_0\, w^t M w+N_0^2 g_0/f_0+N_0^2 s_2 z_2/C_2 .
$$
Use $w^t M w=bN_0+\theta n_J$ and
$N_0 S_0s_2=v_0N_0+f_0 n_J$. The last display strictly exceeds
$$
       g_0 N_0\left(\frac{bf_0-\theta v_0}{S_0}+\frac{N_0}{f_0}\right)>0
$$
by the same lower bound on $N_0$. Thus $\mathcal I>0$.

The two magnitudes extend by positivity and continuity. At unit
weights the [original Pfaffian controls](last_pole.json), multiplied
by $8\pi^3 U^{15/2}$, give $23696760750+8584176750=32280937500$
on 581 and $-99411630000-13364572500=-112776202500$ on 551.
These orient the two signs. The replay checks two further settings.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B last_pole.py | cmp - last_pole.json
~~~
