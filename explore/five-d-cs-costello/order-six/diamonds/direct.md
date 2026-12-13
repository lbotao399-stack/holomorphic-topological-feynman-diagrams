# A product of squares in the original nineteen times

Use the chains of [graph 418](../census/graphs_10.json) in their
listed order and number the individual positive segment lengths
$t_0,\ldots,t_{18}$. Let $p_0,p_1,p_2,p_3$ be the balanced two-component
sources at vertices 10 to 13. Write $[p,q]$ for their determinant and
$U$ for the spanning-tree complement polynomial of the original graph.
The [signed density](../k4/original.md) before integration, with its
metric square root included, is
$$
 \boxed{\displaystyle
 \frac{15[p_0,p_1]^3[p_2,p_3]^3}{8 U^{11/2}}\,
 \Big(t_1t_3t_{13}
       (t_5t_{11}-t_6t_9)(t_{15}t_{18}-t_{16}t_{17})\Big)^2.}
$$
The sign of the geometric integral at every real nondegenerate source
is therefore the sign of $[p_0,p_1][p_2,p_3]$.

[Root-free replay](direct.py) · [Signed calibration](direct.json) ·
[Integrated coefficients](scalar.json)

## Fixed currents

The left diamond has central path $8\to0\to9\to1$, with two parallel
choices between 0 and 9. The right one has central path
$4\to12\to13\to5$. In each diamond denote the central endpoints
by $a,b$ in that order. Denote the two remaining vertices by $c,d$,
respectively $2,3$ on the left and $7,6$ on the right. The cut edges
go from left to right at $c,d$.

Let $P=p_0+p_1$, with cut currents $Y,P-Y$ at $c,d$. The local
quantities $(P_s,Y_s)$ on sides $s=L,R$ are $(P,Y)$ and $(-P,-Y)$.
Write $W_s$ for the current entering the central path, $r_s$ for
the one on $a\to c$ and $D$ for the current on $0\to9$. The four
outer lengths $l_1,l_2,l_3,l_4$ on each side run in the order
$ac,ad,bc,bd$. Their currents are
$$
 r_s,\quad -W_s-r_s,\quad Y_s-r_s,\quad W_s+P_s-Y_s+r_s .
$$
Thus $(l_1,l_2,l_3,l_4)$ is $(t_9,t_{11},t_5,t_6)$ on the left
and $(t_{16},t_{15},t_{18},t_{17})$ on the right.

Use cycle coordinates $D,W_L,r_L,W_R,r_R,Y$. They give a unimodular
basis since they are signed original segment currents and all others
follow by integer incidence equations. Write $C$ for the six cycle
rows in this basis and $M=C\operatorname{diag}(t)C^{\mathsf T}$.
For each of the two current components $y^i$, let
$H^i=C\operatorname{diag}(y^i)\,dt$. Stack the two blocks into $H$.
In the presence of the twelve holomorphic one-forms, the Pfaffian
may be restricted to the seven-dimensional space $K=\ker H$.
Indeed for fixed currents, $K$ is precisely the linear space of length
vectors obeying their voltage equations. It contains the given radial
vector. All occurrences of the currents in the changes of frame
below are held constant while differentiating on $K$.

## Two rank-one directions from each outer square

On a side omit subscripts and set
$$
 R=\sum_i l_i,\quad F=l_2+l_4,\quad G=l_3+l_4,\quad
 \alpha_s=[W_s,P_s],\qquad \beta=[Y,P].
$$
The $r_s$ cycle equation is
$$
 Rr_s+FW_s-GY_s+l_4P_s=0.
$$
For $R=1,G=z$ this fixes
$$
 F=f(z)=\frac{[zY_s-r_s,P_s]}{\alpha_s},\qquad
 l_4=q(z)=\frac{[W_s,zY_s-r_s]}{\alpha_s}.
$$
Take the two roots $z_{s1},z_{s2}$ of $z f(z)-q(z)=0$
and put $\Delta_s=z_{s2}-z_{s1}$. These roots can be taken over an
algebraic extension. Each associated outer length matrix with columns $(l_1,l_2)$ and
$(l_3,l_4)$ is the
rank-one array $(1-f,f)^{\mathsf T}(1-z,z)$. Let $x_{s1},x_{s2}$ be
the coefficients in this pair of directions. Then
$$
 R=x_{s1}+x_{s2},\quad G=\sum_j z_{sj}x_{sj},\qquad
 l_1l_4-l_2l_3=\frac{\beta}{\alpha_s}\Delta_s^2 x_{s1}x_{s2}.
$$

Write $E_Z$ for the coordinate column of a cycle named $Z$.
For the moment take the two marked middle lengths $t_3,t_{13}$ and
the direct and parallel totals on the left to be zero.
An outer direction at $z$ then contributes to $M$ exactly
the square $v v^{\mathsf T}$ of
$$
 v=f(z)E_{W_s}+E_{r_s}-\sigma_s z E_Y,\qquad
 \sigma_L=1,\quad \sigma_R=-1 .
$$
Indeed the four outer edges give this square off the $W_s,W_s$
and $Y,Y$ diagonal entries and have diagonal values $f,z$ there.
The remaining central and cut lengths change just these entries.
Taking determinants of the $W_s$ and $Y$ equations with $P_s$ or
$P$ forces the completed entries to be $f^2,z^2$ because
$r_s+fW_s-zY_s+fzP_s=0$. The longitudinal parts of those equations
fix the division between the two central leads and between the two
cut edges. This procedure is linear, so the cut corrections from
the two sides add.

## Three remaining directions

Put $\delta=[p_0,p_1]$, $\epsilon=[p_2,p_3]$,
$k=[D,P]/\alpha_L$, and $L=t_2+t_3+t_4$. With outer lengths zero,
the $D$ equation and its sum with the $W_L$ equation read
$$
 (t_1+L)D-LW_L-t_3p_0-t_4P=0,\qquad
 (t_0+t_7)W_L+t_1D+t_7P=0 .
$$
Hence $t_0+t_7=-kt_1$. In the $(D,W_L)$ block the metric has
entries $t_1+L,-L,L-kt_1$ in upper triangular order. Its two
rank-one terms have columns and coefficients
$$
\begin{array}{c|c}
 v_0=E_D-E_{W_L} & x_0=L-kt_1/(1-k)=-\delta t_3/(\alpha_L(1-k))\\
 v_1=E_D-kE_{W_L} & x_1=t_1/(1-k).
\end{array}
$$
On the right the central equation is
$(t_{12}+t_{13}+t_{14})W_R+t_{13}p_2+t_{14}P_R=0$.
Its column is $v_2=E_{W_R}$ with $x_2=-\epsilon t_{13}/\alpha_R$.

Collect the columns in the order $0,1,2,L1,L2,R1,R2$ into $V$.
Thus on $K$,
$$
 M=V\operatorname{diag}(x)V^{\mathsf T}.
$$
For all determinant calculations up to the last sign calibration,
an equality up to sign means equality after squaring in the field
of rational functions with the roots adjoined. First append
$dt_1,dL,dt_{13},dR_L,dG_L,dR_R,dG_R$ to $H$. The determinant up
to sign is $\alpha_L^2\alpha_R^2\beta\delta$. Indeed on each outer
square solving for $F,l_4$ costs $\alpha_s$ in the determinant.
The left central equations solve for $t_3,t_4$ and $t_0,t_7$, giving
$\delta\alpha_L$. The right central one solves for $t_{12},t_{14}$
giving $\alpha_R$, and the cut equation contributes $\beta$.
These are successive diagonal blocks. Changing the seven appended
rows to $dx$ therefore gives
$$
 J=\det[H;dx]=\pm
 \frac{\alpha_L^2\alpha_R\,\beta\delta\epsilon}
 {(1-k)\Delta_L\Delta_R}.
$$
Here $dx$ can be extended off $K$ arbitrarily since changing these
extensions adds holomorphic rows.

## The Pfaffian

Let $\eta_i=(-1)^i\det V_{\widehat i}$ in zero-based column order.
The relations $V\eta=0$ and the minor at $L1$ give
$$
\begin{aligned}
 \eta_0&=-\eta_1=-\beta\Delta_L\Delta_R/\alpha_L,&
 \eta_2&=\beta(1-k)\Delta_L\Delta_R/\alpha_R,\\
 \eta_{L1}&=-\eta_{L2}=(1-k)\Delta_R,&
 \eta_{R1}&=-\eta_{R2}=(1-k)\Delta_L .
\end{aligned}
$$
Cauchy–Binet gives $U=(\prod_i x_i)\sum_i\eta_i^2/x_i$.
For $i\ne j$ one has
$$
 v_i^{\mathsf T}M^{-1}v_j
 =-\frac{\prod_l x_l}{U}\frac{\eta_i\eta_j}{x_i x_j}.
$$
Indeed adding the diagonal entries $1/x_i$ to the same outer
product gives the unique matrix killing $\eta$ and acting on
$\operatorname{diag}(x)V^{\mathsf T}$ by sending it to
$V^{\mathsf T}$. In the six-form Pfaffian the diagonal entries
drop out. The determinant of six chosen columns and the six
differentials acquire identical permutation signs. All fifteen
pairings therefore agree. In the coefficient omitting $dx_i$ the
determinant contributes $(-1)^i\eta_i$, and the other factors give
$\prod_{j\ne i}(\eta_j/x_j)$. Including the three factors $-1/2$
leaves
$$
 \operatorname{Pf}(-dM\,M^{-1}\wedge dM/2)\big|_K
 =\frac{15}{8 U^3}\left(\prod_i x_i\right)^2
    \left(\prod_i\eta_i\right)\iota_x(dx_0\wedge\cdots\wedge dx_6).
$$
Multiplying by $J$ converts the radial form to the original lengths.
Here both the holomorphic block and the restricted form have even degree.
From the outer determinants and the three central lengths,
$$
 (\prod_i x_i)^2=
 \frac{\delta^2\epsilon^2
 [t_1t_3t_{13}(t_5t_{11}-t_6t_9)(t_{15}t_{18}-t_{16}t_{17})]^2}
 {\beta^4(1-k)^4(\Delta_L\Delta_R)^4}.
$$
All auxiliary factors cancel in $J(\prod_i x_i)^2\prod_i\eta_i$.
The remaining density multiplier is $U^{-2-1/2}$.

## Sign and exceptional points

The [replay](direct.py) checks the two quadratic discriminants and all
denominators at one nonsingular rational point. It also verifies the
seven directions there directly by inverting the 19 by 19 augmented
matrix, reducing each outer square identity modulo its quadratic.
This proves the open locus used in the calculation is nonempty.
Both the original density times $\sqrt U$ and the claimed formula
times $\sqrt U$ are rational in the lengths and the independent
sources. Their squared difference in the sense $A^2-B^2$ vanishes
identically. The rational function field is an integral domain, so
a single sign holds everywhere, independent of roots and chambers.

At the first point in [the receipt](direct.json), $U=506241579$,
$\delta\epsilon=2$ and the signed product of lengths and minors is
$293832$. The positive-incidence [direct minor expansion](../../../../notes/reviews/2026-12-13-single-arm.md)
gives $U^5\sqrt U$ times the original density equal to $15(293832)^2$.
This fixes the plus sign. Clearing denominators extends the identity
to every positive length vector and every balanced source, including
all degenerate frames. Two other nonsingular checks use different
facets. The two final checks have respectively vanishing outer minors
and vanishing source divisor.

~~~sh
python3 -B direct.py > /tmp/diamond-direct.json
cmp /tmp/diamond-direct.json direct.json
~~~
