# A two-vertex replacement of a rim edge

Six more [one-corner disks](disk_map.md) have a fixed strict sign
on the entire positive orthant. The other columns specify the
position of the replaced edge, counted from zero.

| Motion | $j=1$ | $j=2$ | $j=3$ |
|---|---:|---:|---:|
| $A$ away from $B$ | $T[1022]>0$ | $T[1101]>0$ | $T[1139]>0$ |
| $A$ away from $C$ | $T[2185]<0$ | $T[2065]<0$ | $T[1543]<0$ |

The first two columns belong to class 648, the last to 1903.
These are individual disk signs. The missing edge need not even
give a positive oriented area on the hub side in the argument.

## Reduction to four rim edges

Use [the fan coordinates](fan.md#a-common-network) with $B=(0,0)$,
$A=(1,0)$, $C=(0,1)$ and $H=(h,k)$, writing $l=1-h-k$. Here the
path runs from $P_0=A$ to $P_4=C$. There are spokes from $H$ to
every path vertex and from $B$ to its three interior vertices.
Replace the edge from $P=P_j$ to $Q=P_{j+1}$ by vertices $Z,W$,
each joined to both $P,Q$. Also include edges $ZB,WH,ZW$ of
weights $u,v,-d$, respectively. The [replay](patch.py) identifies
all eighteen edges in each of the six disks.

Let $M$ be the grounded six-vertex Laplacian and $U=\det M$.
Take the Schur complement of its $Z,W$ block
$$
 K_2=\begin{pmatrix}a&d\\d&b\end{pmatrix},
 \qquad \psi=ab-d^2.
$$
Equivalently perform this elimination before grounding. The
result is an ordinary four-edge fan with positive weights and
an additional $BH$ edge of weight $\beta=-duv/\psi>0$.
Discard boundary-to-boundary edges, which have no effect on
the interior equations. Write $x_i$ for its four rim weights,
$x=x_j$, $X=\prod x_i$, and $u_i,v_i$ for its effective spokes
towards $B,H$ respectively. Write $N$ for the three-vertex
rim minor of the reduced Laplacian. As in the fan calculation
put
$$
 m=X/\det N,\quad S=U/(\psi\det N),\quad r=m+hk S,
 \qquad q=l v_0+x_0(1-r_1-s_1),
$$
where $P_i=(r_i,s_i)$. Thus $r,q$ are transfers from $A$ to $C,B$.
Use $a_*=x_0^2(N^{-1})_{11}$ and let $f'$ be $\beta$ plus the
transfer between $H,B$ through rim vertices 2 and 3 alone.

In ordinary planar determinant notation set
$$
 d_i=[P_i,H],\quad E_i=[P_i,P_{i+1}],\quad
 F_i=d_i-d_{i+1}-E_i,\quad E=E_j,\quad F=F_j .
$$
Define three scalars
$$
 J=\frac{\beta mr}{xS},\qquad L=xEF+\beta d_jd_{j+1},
 \qquad z=\frac{L+3J}{3(L+5J)} .
$$
In the original [radial volume](../planar/triangle/README.md#disk-formula),
the signed density multiplied by $8\pi^3$ is
$$
 \boxed{\displaystyle
 \frac{3m^2r(L+5J)}{U^{5/2}\psi S^2X}
 \begin{cases}
 v_0 & (A\text{ away from }B),\\
 -\big((1-z)v_0q/r+z a_* f'/m\big)&(A\text{ away from }C).
 \end{cases}}                                                     \tag{1}
$$

## Positivity despite the missing edge

We show $L>-2J$, which makes $0<z<1$. Ground the hub temporarily
and write $P_i=A_i A+C_i C+G_i H+B_i B$ in harmonic measures
summing to one, with the obvious endpoint values. The ordinary
tridiagonal inverse gives
$$
 (N^{-1})_{in}=\frac{\min(A_i C_n,C_i A_n)}m,\qquad
 A_j C_{j+1}-A_{j+1} C_j=m/x .
$$
Indeed the second equation is the constant Wronskian along the
chain, as in (11) of [the fan proof](fan.md#motion-of-the-apex).
Thus $C_i/A_i$ increases, allowing infinity at $C$. The first
equation then follows by applying $N$ to the two pieces and
using this Wronskian at their join.

For rim weights $w_1,w_2,w_3$ put
$D(w)=h\sum_{i\le j} C_i w_i+k\sum_{i>j} A_i w_i$ over those
three vertices. Substitute $G=N^{-1}v$, $B_{\rm rim}=N^{-1}u$
using the spoke vectors on the rim. Expansion gives
$$
 xE=m+D(v),\qquad xF=D(u)-lm.
$$
Extend the first and last sums defining $D(v)$ to include the
endpoint spokes. Neither contributes. Since
$\sum_{0\le i\le4}A_i v_i=hS$ and $\sum_{0\le i\le4}C_i v_i=kS$,
the monotone ratio implies
$h\sum_{i\le j} C_i v_i\le k\sum_{i\le j} A_i v_i$.
Hence $0<xE\le r$. Similarly
$$
 SD(u)\ \ge\ \sum_{n=0}^4\sum_{i=1}^3
        \min(A_n C_i,C_n A_i)v_n u_i=m(lS-\beta).
$$
The inequality is strict from $n=0,i=1$. Thus
$xFS>-\beta m$, giving $xEF>-J$.
Also $d_i=kA_i-hC_i$. If $d_j d_{j+1}<0$, the first factor
is positive by the monotone ratio, so
$$
 d_jd_{j+1}+hk m/x=kA_{j+1}d_j-hC_jd_{j+1}\ge0 .
$$
In all cases $\beta d_jd_{j+1}\ge-\beta hk m/x>-J$, as required.

## Three coupled stress directions

Work first where $F$ and all $d_i$ are nonzero. At fixed positions
use the three ordinary rim lengths and $a,b,d$ as free coordinates.
The equations at $Z,W$, including the two diagonal definitions,
solve for their six other incident lengths with determinant of
absolute value $|EF|$, by affine coordinates on $B,P,Q$ and
$H,P,Q$. The rim equations and hub equations then solve for the
remaining spokes as in [the fan Jacobian](fan.md#the-fixed-position-metric).
The change from these twelve dependent weights to positions
has absolute Jacobian
$$
              l|EF d_1 d_2 d_3|/U^2.                            \tag{2}
$$

For the three ordinary links use the same stress columns as
in the fan proof. Before grounding they are
$$
 -\frac{hk}{d_i d_{i+1}}
   (d_{i+1}e_{P_i}-d_i e_{P_{i+1}}+E_i e_H+F_i e_B),
$$
where $e_V$ is the coordinate column at vertex $V$. For the
replacement use three more columns, beginning with
$$
 c=e_H+(d_{j+1}e_P-d_j e_Q)/E+g e_B,\qquad g=F/E.
$$
The next two are $e_Z$ minus the affine interpolant on $B,P,Q$
and $e_W$ minus the affine interpolant on $H,P,Q$. Denote their
coefficients at $B$ and $H$ by $-gn$ and $-p$ respectively.
Let $R$ consist of the six grounded columns. Put
$\ell=-hk E/(d_jd_{j+1})$, $\eta=(1,1,1,\ell,0,0)^t$.
The telescoping fan calculation with four rim links gives
$$
 R\eta=e_H,\qquad |\det R|=(hk)^3/|\ell d_1d_2d_3|.
$$

In this basis $R^{-1}M R^{-t}=D+X_*\eta\eta^t$, with
$$
 \begin{aligned}
 D &=\operatorname{diag}_{i\ne j}(X_i)\oplus K,\qquad
 X_i=x_i d_i d_{i+1}/(hk)^2,\qquad Y_i=x_i E_i F_i/(l d_i d_{i+1}),\\
 K&=\begin{pmatrix}k_0&pd&nd\\pd&a&d\\nd&d&b\end{pmatrix},\qquad
 Y_K=g(k_0-dpn)/l,\qquad X_*=\sum_{i\ne j}Y_i+Y_K=r/(hk).
 \end{aligned}                                                    \tag{3}
$$
Indeed complete $e_H$ to $e_H-h e_A-k e_C-l e_B$. In the
ungrounded outer products the missing edges $ZH,WB$ force the
entries $pd,nd$. The missing edge $PQ$ forces $k_0$ to be a
linear form in $a,b,d$, since its coefficient is
$-d_jd_{j+1}/E^2$. The $H,B$ entry contributed by the block is
$g(k_0-dpn)$, which explains $Y_K$. The remaining interior
entries agree by the unique spoke solution. Reading off $ZB,WH$
and eliminating $Z,W$ gives
$$
 \begin{aligned}
 u&=g(an-dp),\quad v=bp-dn,\qquad
 \kappa=\det K/\psi=xE^2/(d_jd_{j+1}),\\
 g(k_0-dpn)&=g\kappa+\beta .
 \end{aligned}
$$
This recovers the ordinary fan decomposition with the extra
$BH$ term. The $A,H$ entry still gives
$v_0=h X_* - x_0E_0/k$, so $r=hkX_*$. Write
$b_*=D^{-1}\eta$ and $\lambda^{-1}=1/X_*+\eta^t b_*$.
By the same Wronskian, $\eta^t b_*=\sum_{i=0}^3 (hk)^2/(x_i d_i d_{i+1})
=-hk/m$, including $\ell^2/\kappa$ from the replaced link.
Thus $\lambda^{-1}=-(hk)^2 S/(mr)$.

## A cubic determinant and its contraction

Freeze the basis $R$. Take a centered Gaussian column with covariance
$$
        (D+X_*\eta\eta^t)^{-1}=D^{-1}-\lambda b_* b_*^t .
$$
Write its ordinary entries as $t_0,t_i,t_s$ (the remaining two
ordinary edges are $i,s$), its last three as $y$, and its scalar
product with $\eta$ as $\xi$. Put $Q_*=K^{-1}$, let $w$ be the last
three entries of $b_*$, and let $e$ be the first unit vector of
the block. Thus $w=\ell Q_* e$. Use the determinant and quadratic
polynomials
$$
 \begin{aligned}
 C(y)&=(K_a y,K_b y,K_d y),\qquad P(y)=\det C(y),\\
 W(y)&=\ell(\nabla Y_K)^t\operatorname{adj}(C(y))e .
 \end{aligned}
$$
Here the subscripts and gradient use $a,b,d$ as coordinates.
For the two contractions write
$$
 P_0=P(w),\qquad P_1=\tfrac16
         \sum_{\mu,\nu}(Q_*)_{\mu\nu}\partial_\mu\partial_\nu P(w).
$$
Expansion gives the following four polynomial checks after
clearing determinants. The [symbolic replay](patch.py) treats
the three coefficients of $k_0$ as arbitrary.
$$
 \begin{aligned}
 P_0&=\ell^3 d(an-dp)(bp-dn)/(\det K)^2,\qquad
 P_1=-\ell(k_0-dpn)/(3\det K),\\
 W(w)&=Y_K P_0,\qquad
 \tfrac12\sum_{\mu,\nu}(Q_*)_{\mu\nu}\partial_\mu\partial_\nu W
       =3Y_K P_1 .
 \end{aligned}
$$
In particular
$$
 \lambda P_0=\frac{\ell J}{\psi xEF},\qquad
 -3P_1=\frac{\ell L}{\psi xEF}.                                   \tag{4}
$$

As in the [fan Pfaffian](fan.md#contraction-in-one-transverse-direction),
use the mean determinant of the six differentiated metric columns
applied to the Gaussian. Fix $x_0$ as section and use derivatives
in $X_i,X_s,a,b,d$ for the five fibre columns. Denote the result
with transverse derivative $T$ by $\mathcal D(T)$, ordering the
transverse column first. For $T=\eta\eta^t$ all derivatives of
$X_*$ in the other columns drop out. Gaussian pairing gives
$$
 \mathcal D(\eta\eta^t)=\mathbb E[\xi t_i t_s P(y)]
   =\frac{15\lambda^3 P_0-9\lambda^2 P_1}{X_* X_i X_s}.
                                                                    \tag{5}
$$
Indeed, the covariance of $\xi$ with the full Gaussian column is
$\lambda b_*/X_*$. One can pair using just the rank-one term in
every other covariance (fifteen pairings), or use $Q_*$ on a pair
of block entries (nine choices). No positivity of $Q_*$ is required.

For the other transverse derivative let $e_0$ be the ordinary
first unit column and $T=e_0\eta^t+\eta e_0^t$. Then
$$
 \frac{\mathcal D(T)}{\mathcal D(\eta\eta^t)}
 =\frac{Y_0}{X_*}-\frac{X_*}{X_0}
                  +(X_*-Y_0)\frac{z}{\lambda}.                    \tag{6}
$$
Here are the details. The $\eta t_0$ part gives the ratio
$-X_*/X_0$ by the same pairings. The $e_0\xi$ part first gives
one, then the five possible insertions of a derivative of $X_*$
in the other columns. Their sum is
$$
 \mathbb E\left[\xi^2\left(
   (Y_i t_s/X_i+Y_s t_i/X_s)P(y)+t_i t_s W(y)\right)\right].
$$
Writing $V$ for the polynomial in parentheses, Gaussian integration
by parts replaces $\xi^2 V$ in expectation by
$((X_*-\lambda)V+\lambda^2(b_*\cdot\nabla)^2 V)/X_*^2$.
Using the four contractions above,
$$
 \begin{aligned}
 \mathbb E V&=\frac{X_*-Y_0}{X_i X_s}(-3\lambda P_1+3\lambda^2P_0),\\
 \mathbb E(b_*\cdot\nabla)^2 V&=
             \frac{X_*-Y_0}{X_i X_s}(6P_1-12\lambda P_0).
 \end{aligned}
$$
Dividing by (5) and using (4) gives (6).

## Normalization and endpoint motions

For the unit transverse matrix $\eta\eta^t$, insert (2), the
Pfaffian congruence factor $|\det R|$, the change from $X_i,X_s$
to $x_i,x_s$, and radial division by $x_0$. Including the original
$U^{-1/2}$ and leaving out $1/(8\pi^3)$ gives the magnitude
$$
 \frac{l|EF d_1d_2d_3\det R|}{U^{5/2}x_0}
 \left|\frac{X_iX_s}{x_ix_s}\mathcal D(\eta\eta^t)\right|
       =\frac{3l m^2 r(L+5J)}{U^{5/2}\psi S^2 X}.
$$

The replaced edge misses $A$. Thus under either endpoint motion
the entire block $K$ remains fixed and only the ordinary first
link and hub term vary. Modulo the first fibre derivative the
two transverse matrices are exactly those of
[the fan endpoints](fan.md#the-two-endpoint-motions), with
$\eta$ in place of the column of ones. This reduction is allowed
because the combination of the six fibre derivatives along scale
is the metric itself and vanishes under the Pfaffian contraction.
For motion away from $B$ the result is $-(v_0/l)\eta\eta^t$.
For motion away from $C$ the result is
$$
       \frac{x_0(F_0-l E_0)}{k^2l}\eta\eta^t-\frac{hX_0}{k}T.
$$
By (6), multiplying its ratio to the unit contraction by $l$ gives
$$
 \frac{x_0(F_0-l E_0)}{k^2}
 -\frac{lhX_0}{k}\left(\frac{Y_0}{X_*}-\frac{X_*}{X_0}
                                      +(X_*-Y_0)z/\lambda\right)
 =(1-z)v_0 q/r+z a_* f'/m .
$$
Indeed the constant term is $v_0q/r$ using $v_0=hX_*-x_0s_1/k$.
The coefficient of $z$ is $x_0 S(l r_1r-hs_1q)/(mr)$.
To see the last simplification let $p_B,w_H$ be the rim transfers
from $A$ to $B,H$ and $f$ the rim transfer from $H$ to $B$ plus
$\beta$. Then $hS=v_0+w_H$, $lS=f$, $q=p_B+hf$,
$x_0r_1=a_*+hw_H$ and $x_0s_1=m+kw_H$. Substitution reduces this
coefficient to $(a_* f-p_B w_H)/m-v_0q/r$. Deleting the first
rim node in the inverse by Schur complement gives
$a_* f-p_B w_H=a_*f'$.

This proves the magnitudes in (1). They are strictly positive and
continuous throughout the positive orthant, including the removed
hypersurfaces. A single orientation test therefore suffices.
At unit weights the original signed density times $8\pi^3 U^{15/2}$
is as follows, using the original sorted chords.

| Motion | $j=1$ | $j=2$ | $j=3$ |
|---|---:|---:|---:|
| Away from $B$ | 1721080320 | 1721080320 | 13057235520 |
| Away from $C$ | −13662105696 | −16429659120 | −111131567136 |

The [direct replay](patch.json) also uses increasing and uneven
integer weights and verifies genericity at some setting in each disk.

~~~sh
python3 -B patch.py | cmp - patch.json
~~~
