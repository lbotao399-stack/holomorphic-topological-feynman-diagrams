# Four pointwise signs in class 1095

For the [original disk motions](disk_map.md),
$$
           \boxed{T[1017]>0,\quad T[1709]<0,\quad
                         T[596]>0,\quad T[542]<0 .}
$$
The inequalities hold at every positive setting of the eighteen
lengths. Together with the [sign changes](../planar/triangle/moving_sign.md)
on 1333 and 1783 this classifies the six individual densities in
this class. The argument reduces the contraction to a cubic in
the three terminal coordinates.

## Explicit positive factors

Keep the [fan convention](fan.md#a-common-network)
$B=(0,0), A=(1,0), C=(0,1)$. Take a chain $P_0=A,\ldots,P_4=Q$
with edge weights $x_0,\ldots,x_3$. Every chain vertex meets
$H$ and all except $A$ meet $B$. The edge $AH$ has weight $v_0$.
The remaining edges are $QW,WH,WA,QC,WC$. The last two meet the
boundary vertex $C$. Write the harmonic positions at $Q,W,H$ as
$(p,q),(r,s),(h,k)$ and their third barycentric coordinates
as $z=1-p-q$, $y=1-r-s$, $l=1-h-k$. Write $t,\sigma,w$ for the
weights of $QW,WH,WA$ and $ku,kv$ for those of $QC,WC$.
Use the ratios
$$
 A_0=h/p,\quad R=r/p,\quad B_0=l/y,\quad S=z/y,\quad
 c=q/k,\quad e=s/k.
$$

Let $U$ be the original grounded determinant, $N$ the minor on
the three intermediate chain vertices, $X=\prod x_i$ and
$m=X/\det N$. Eliminate these three vertices. The remaining
grounded matrix $M$ in order $Q,W,H$ has determinant $\Delta$.
Its weights towards $A,B,C$ are the respective columns
$$
        (m,w,h_0)^t,\qquad(b_Q,0,b_H)^t,\qquad(ku,kv,0)^t.
$$
The first entry $m$ follows from the chain cofactor. Write
$d_0=-M_{13}$ (one-based), $\phi=M_{22}$, $H_0=M_{33}$.
Define the following positive quantities,
$$
\begin{aligned}
 D&=\phi u+t v,&
 \Pi&=(\sigma u w+D h_0)/m,& K_*&=\Pi+cD,\\
 G&=(h_0+cm)/p,&
 J&=d_0\Pi+H_0D-\sigma^2u,& Z&=\sigma v(v+S u),\\
 F_Q&=Z(2Z+3 b_H K_*/y),\\
 F_W&=\sigma u(u+Rv)(3Z+2b_H K_*/y)+JGv(v+Su),\\
 F_d&=mK_*(4Z+b_H K_*/y)/p.
\end{aligned}                                                       \tag{1}
$$
In particular $\phi,H_0>\sigma$ gives $J>0$. The densities in
units of
$$
             \frac{3pk^4 y^2 X^2}{8\pi^3 U^{11/2}}
$$
are as follows. The last multiplier $I$ is evaluated below.

| Disk | Motion | Multiplier |
|---:|---|---|
|1017|$C$ away from $B$|$kv F_W/y$|
|1709|$C$ away from $A$|$-ku F_Q/p$|
|596|$A$ away from $B$|$(w F_W+v_0 F_d)/y$|
|542|$B$ away from $A$|$-I F_d/y$|

## A three-vertex calculation

Write $P_i=(r_i,s_i)$, $z_i=1-r_i-s_i$. As in
[the fan proof](fan.md#the-fixed-position-metric) write
$d_i=[P_i,H]$, $E_i=[P_i,P_{i+1}]$, $F_i=d_i-d_{i+1}-E_i$
using planar determinants, and define
$$
 X_i=\frac{x_i d_i d_{i+1}}{(hk)^2},\quad
 Y_i=\frac{x_i E_i F_i}{l d_i d_{i+1}},\quad
 R_i=-hk\,\frac{d_{i+1}e_{P_i}-d_i e_{P_{i+1}}+E_i e_H}
                  {d_i d_{i+1}}.
$$
The unit columns are grounded, so $e_A=0$.
Use generic positions for now. Put $\delta=p-hc=d_4/k$,
$a=B_0 c-S$, $b=B_0 e-1$.
At fixed positions take the four $x_i$ and $t,\sigma$ as free
weights. The equations at $P_1,P_2,P_3$ solve for their spokes.
At $W$ solve for $WA,WC$ with determinant of magnitude $y$.
At $Q,H$ solve for $QB,QC,QH,HA$. The first two give determinant
of magnitude $p$ in the equation at $Q$, and the last two in the
hub equation give $|kz-lq|=ky|a|$. Thus the change from twelve
dependent weights to the positions has absolute Jacobian
$$
                    p k y^2|a d_1d_2d_3|/U^2.                    \tag{2}
$$

Subtract the ordinary stresses $\sum X_i R_i R_i^t$ from the
grounded Laplacian. All remaining entries lie on $Q,W,H$, where
the remaining matrix is
$$
 K=\begin{pmatrix}
 A_0 d+R t &-t&-d\\
 -t&B_0\sigma+S t&-\sigma\\
 -d&-\sigma&c d+e\sigma
 \end{pmatrix},
 \qquad T=a d+b\sigma=B_0\sum_i Y_i.                              \tag{3}
$$
Indeed the first three chain rows are exact by the same
four-point stresses as in the fan. They contribute nothing
to the $Q,A$ and $H,C$ entries before grounding and contribute
$l\sum_iY_i$ to $H,B$. Thus, with vectors written as columns,
$$
\begin{aligned}
 K(1,R,A_0)^t&=(0,w,G)^t,\\
 K(S,1,B_0)^t&=(*,0,T)^t,\\
 K(c,e,1)^t&=(u,v,0)^t.
\end{aligned}
$$
The three zeros encode the missing edges $QA,WB,HC$.
To see the value $G$ and check the reduction directly, put
$n=(1,0,-c)^t$. The ordinary stresses after eliminating the
intervening chain have rank one by the four-point affine
dependence on $A,Q,H,B$. Their $A,Q$ entry is $-m$, which gives
$$
                  M=K+\frac m\delta nn^t .
$$
This proves the first displayed row using the actual $A$ column.

Put $\Lambda=\delta\Delta/m$. The adjugate identity
$$
 \operatorname{adj}(K)n=\operatorname{adj}(M)n
       =(\sigma v,-\sigma u,-D)^t                                \tag{4}
$$
follows by the rank-one update and the last row relation in
(3). Taking products with the three boundary columns and using
the determinant lemma gives
$$
 \begin{aligned}
 \Lambda&=\sigma v-\Pi,&
 \delta \det K/m&=-K_*,\\
 (z-lc)\Delta&=\sigma v b_Q-D b_H,&
 \Lambda T&=Z-b_H K_*/y,\qquad \Lambda d=-J.
 \end{aligned}                                                     \tag{5}
$$
For the last two use $T=b_H/y+(cm/\delta)(S-B_0c)$,
$uS+v=(cb_Q+b_H)/y$ and $d=d_0-cm/\delta$.

## Cubic Gaussian moments

Take the basis of four $R_i$ followed by $e_Q,e_W$.
The sum of the four columns telescopes to
$(h/\delta)(e_Q-c e_H)$, so the absolute basis determinant
is $|hc/\delta|\,(hk)^3/|d_1d_2d_3|$. Use ordinary Gaussian
coordinates $f_i$ in this basis and write $g$ for the three
terminal evaluations, i.e. the pairings of the Gaussian column
with the transformed $e_Q,e_W,e_H$. Its quadratic form is
$$
        \sum_i X_i f_i^2+g^t K g,\qquad
               \sum_i f_i=(h/\delta)n^t g .
$$
This follows by congruence. Put $\gamma=h/\delta$ and
$$
 \lambda^{-1}=\sum_i X_i^{-1}+\gamma^2 n^tK^{-1}n
              =\gamma^2\Lambda/\det K .
$$
Indeed the chain Wronskian gives
$\sum X_i^{-1}=(hk)^2/(k m d_4)=h^2/(m\delta)$.
Inverting the diagonal and terminal blocks subject to the
displayed constraint gives the covariance
$$
 \operatorname{diag}(X_i^{-1})\oplus K^{-1}-\lambda vv^t,
 \qquad v=(X_0^{-1},\ldots,X_3^{-1},-\gamma n^t K^{-1})^t          \tag{6}
$$
where the final three entries mean $-\gamma K^{-1}n$.
Here $v$ in (6) denotes only the covariance correction vector.
The formula is ordinary matrix inversion on the constrained
space, valid also for indefinite separate blocks since their
restriction is positive.

For a transverse derivative $D'$ supported on the terminal
block use the polynomial
$$
 P(g)=\det\big(K_t g,\,(a K_\sigma-b K_d)g,\,D'g\big).
$$
Subscripts denote partial derivatives treating $d,t,\sigma$ as
independent. By (3) the actual second column is divided by $a$.
Fix $x_0$ as radial section. In the Gaussian determinant the
three other ordinary fibre columns can drop their terminal parts
against the last three columns. Thus only
$\mathbb E[f_1 f_2 f_3 P(g)]$ is required. Let $P_0$ be the
value of $P$ at $\operatorname{adj}(K)n$, and $P_1$ its Hessian
contracted there against $\operatorname{adj}(K)/2$.
The pairing rule gives, up to a common sign,
$$
 \mathbb E[f_1 f_2 f_3P(g)]
   =\frac{3(5P_0-\Lambda P_1)}
            {(\gamma\Lambda)^3 X_1X_2X_3}.                         \tag{7}
$$
In fact all fifteen pairings can use the rank-one term of (6).
The nine choices using one $K^{-1}$ pair give the Hessian term.
The other entries of the diagonal covariance cannot pair distinct
ordinary indices.

To normalize, include (2), the basis determinant, the ordinary
derivatives $\prod_{i=1}^3 X_i/x_i$, radial division by $x_0$ and
the additional factor $|\delta/(a h c)|$ for the terminal
columns. The latter comes from the $1/a$ above and the coefficient
of $R_0$ in the transformed $e_H$. The Pfaffian and metric supply
$1/(8\pi^3\sqrt U)$. Since $\gamma\Lambda=hU/X$ the multiplier
in the stated units is $5P_0-\Lambda P_1$ up to orientation.

For $D'$ equal to the diagonal unit at $Q$, the diagonal unit
at $W$, or $K_d$, respectively, the expansions are as follows.
Set $J_0=\sigma u(u+Rv)$ and $J_1=(A_0 c-1)a\det K$.

| $D'$ | $P_0$ | $P_1$ | $5P_0-\Lambda P_1$ |
|---|---:|---:|---:|
|$e_Q e_Q^t$|$-Z^2$|$-3TZ$|$-F_Q$|
|$e_W e_W^t$|$J_0 Z$|$dGv(v+Su)+2J_0 T$|$F_W$|
|$K_d$|$J_1 Z$|$J_1 T$|$a F_d$|

The first two columns follow by [symbolic expansion](terminal.py).
For instance if $g=(x_1,x_2,x_3)^t$, the first polynomial is
$-x_1(x_1-S x_2)(b x_1-a x_2+(c-eS)x_3)$.
The last column uses (5).

## Moving the two endpoints

Use fixed positions and the transverse derivative of
[the fan argument](fan.md#contraction-in-one-transverse-direction).
Throughout, derivatives differing by fibre derivatives give the
same contraction. The radial combination gives the full metric,
whose Gaussian contraction vanishes by antisymmetry.

For $C$ moving away from $B$, the coordinates $q,s,k$ decrease
at relative rate one. Keep $x_i,t,\sigma$ fixed. The ratios
$c,e$ stay constant while $a,b$ and $B_0\sum Y_i$ have the same
relative derivative $-s/y$ (here $s$ is the second coordinate
at $W$). Thus $d$ is fixed. Only the $W$ diagonal changes, by
$-kv/y$ from (3). For $C$ moving away from $A$, one has
$\dot p=q,\dot r=s,\dot h=k$, $\dot q=-q,\dot s=-s,\dot k=-k$.
Now $a,b,d$ and the $W,H$ block stay fixed. Only the $Q$
diagonal changes, by $-ku/p$. These are the first two magnitudes
in the table.

For $A$ moving away from $B$, subtract $x_0$ times the first
fibre derivative. This cancels the ordinary first stress change,
as in [the fan endpoint proof](fan.md#the-two-endpoint-motions).
The ratios $A_0,R,c,e$ do not change, while
$\dot l=h,\dot z=p,\dot y=r$. Equation (3) now gives
$$
 y a \dot d= x_0 E_0/k -h(c d+e\sigma)+p d+r\sigma=-v_0 .
$$
Indeed the ordinary stresses give the $HA$ entry
$x_0 E_0/k$ before grounding, and $pG=h(c d+e\sigma)-pd-r\sigma$.
The remaining diagonal change at $W$ is $-w/y$.
Thus the two terms of the multiplier on 596 have the same sign.

## Motion of the apex

Write $P_i=A_i A+C_i Q+G_i H+B_i B$ in harmonic measures
on the chain with $Q,H$ temporarily grounded at their given
positions. At $i=4$ take $C_i=1$ and the other coefficients zero.
Write $f_i$ for the transfer between $B,H$ through the chain
vertices strictly before $i$, $u_i$ for the weight of $P_i B$.
Define
$$
 \begin{aligned}
 \zeta&=\frac{2Z+b_H K_*/y}{3(4Z+b_H K_*/y)},&
 \theta_i&=(i-1)\zeta,\\
 I_i^{(0)}&=C_i f_i/m,\\
 I_i^{(1)}&=\frac1{mK_*}
 \left[\left(C_i(\sigma v+cD)+A_i\Delta/m\right)f_i+
 (c C_i+G_i)\left(\Delta B_i/C_i+\sigma v b_Q-D b_H\right)\right],\\
 I&=\sum_{i=1}^4 u_i\big((1-\theta_i)I_i^{(0)}
                                      +\theta_i I_i^{(1)}\big).
 \end{aligned}                                                      \tag{8}
$$

First derive the interpolation. Use the indicator $\chi$ of
ordinary indices $0,\ldots,i-1$ in the frozen basis. Per unit of
$u_i$ the transverse derivative for motion away from $A$ is
$$
 -\frac{d_i}{h^2 k}\chi\chi^t+
 \frac{s_i(s_i-kz_i/l)}{k d_i}\frac{B_0 K_d}{a} .                  \tag{9}
$$
For a direct check, temporarily allow an edge $HC$. The ordinary
apex calculation gives the first term plus the second with
$e_H e_H^t$ in place of $B_0 K_d/a$. Indeed the spoke derivatives
give diagonal changes $-k/d_i$ at $P_i$ and $-s_i z_i/(d_i l)$
at $H$, with $P_i,H$ entry $s_i/d_i$. The absent $HC$ requires
the terminal correction. The difference $B_0 K_d/a-e_H e_H^t$
has zero contribution to the $QA$ and $HB$ equations and
contributes $-k$ to the hub equation in the second coordinate.
This cancels the residual $s_i(s_i-kz_i/l)/d_i$ exactly, including
at $P_i=Q$.

Divide contractions by the value on $B_0 K_d/a$, which has
multiplier $B_0 F_d$. The ratio on $\chi\chi^t$ is
$$
 \left(\sum_{j<i}Y_j\right)
       \left(\frac{\theta_i}{\lambda}
                      -\sum_{j<i} X_j^{-1}\right).
$$
Indeed the ordinary fibre derivatives have terminal part
$(Y_j/X_j)B_0 K_d/a$ by (3). The diagonal ratio is
$-Y_j/X_j$. For two distinct ordinary indices $j,m'$ choose
a different ordinary section and pair the repeated argument as
in [the earlier two-site calculation](patch_end.md#disk-575-moving-b-away-from-c).
The symmetric off-diagonal ratio is
$(Y_j+Y_{m'})\zeta/\lambda-Y_j/X_{m'}-Y_{m'}/X_j$.
Here the repeated-argument pairing replaces the factor
$5P_0-\Lambda P_1$ by $(3P_0-\Lambda P_1)/3$ for $K_d$, giving
precisely $\zeta$ from (5) and (7).

Multiply the ratio on (9) by $l$ and substitute
$$
 \sum_{j<i}X_j^{-1}=\frac{h^2k C_i}{m d_i},\qquad
 l\sum_{j<i}Y_j=f_i+\frac{m s_i(kz_i-ls_i)}{k d_i C_i}.
$$
These follow from the chain Wronskian and the four-point stress
on $A,P_i,H,B$ as in [the two partial-chain identities](fan.md#motion-of-the-apex).
The first identity uses $d_i=k A_i+k\delta C_i$. At $\theta_i=0$
one gets $I_i^{(0)}$. At $\theta_i=1$ the extra term is
$$
 \frac{\Delta}{k m^2 K_*}
     \left(d_i f_i+\frac{m s_i(k z_i-ls_i)}{k C_i}\right)
$$
by $\lambda^{-1}=-h^2\Delta/(m^2 K_*)$.
Using $z_i=B_i+z C_i+lG_i$, $s_i=q C_i+kG_i$ and (5) gives
$I_i^{(1)}$. This proves (8) and its normalization.

For strict positivity note $0<3\zeta<1$. Also
$$
 \Delta=(d_0+\sigma t/\phi)D+(M_{11}-t^2/\phi)\sigma v
          >d_0 D
$$
by the $Q$ component of (4) applied to $M$, or by eliminating
$W$. For $i<4$ let $w_R,f_R$ be transfers from $Q,B$ respectively
to $H$ through the chain nodes strictly after $i$.
Eliminating all intermediate vertices except $i$ gives diagonal
$\nu=m/(A_i C_i)$ at $i$, hence
$$
 d_0\ge w_R+\nu C_i G_i,\qquad b_H=f_i+f_R+\nu B_i G_i.
$$
The [tridiagonal comparison](fan.md#motion-of-the-apex) gives
$w_R B_i/C_i\ge f_R$ (both vanish for $i=3$).
It follows that
$$
 A_i\Delta/m>D G_i,\qquad
 \Delta B_i/C_i>D(b_H-f_i).
$$
In (8) these absorb all negative contributions to $I_i^{(1)}$.
At $i=4$, $b_H=f_4$ and the numerator reduces to
$\sigma v(b_H+c b_Q)>0$. Thus $I_i^{(1)}>0$ throughout,
$I_i^{(0)}>0$ for $i>1$, and $I>0$.

## Orientation checks

All final denominators are strictly positive. The formulas for
magnitudes therefore extend by continuity from generic positions.
At unit weights the [original Pfaffian](fan.py) gives the signed
densities times $8\pi^3 U^{15/2}$ in table order as
$$
       10250387640,\quad -8638891800,\quad
       16409802480,\quad -58137881244 .
$$
This fixes the four signs on the connected positive domain.
The [receipt](terminal.json) includes two further settings in
each case and checks the generic denominators.

~~~sh
python3 -B terminal.py | cmp - terminal.json
~~~
