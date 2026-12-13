# A determinant power at every even loop order from six

Use the [ordered graph and currents](README.md). The argument is the
[rank-one calculation for 418](../direct.md) with both ends of each
internal square completed by link lengths. The first nine times in
this graph use the chain order in the README.

## Currents and metric

Let $Y_i$ be the current on the first edge of link pair $i$. The second
has current $P-Y_i$. Write $P_i=P$ for $i<s$ and $P_s=-P$.
Define incoming variables $W_1=W$, $W_s=V$ and
$W_i=-Y_{i-1}$ for $1<i<s$. Write $Z_i=Y_i$ for $i<s$,
$Z_s=-Y_{s-1}$. With $r_i$ the current on $a_i c_i$, the four square
currents are
$$
 r_i,\quad -W_i-r_i,\quad Z_i-r_i,\quad W_i+P_i-Z_i+r_i .
$$
Together with the [central list](README.md) these satisfy every
incidence equation. Use cycle variables in order
$$
 D,W,V,r_1,\ldots,r_s,Y_1,\ldots,Y_{s-1}.
$$
They are actual edge currents and all others are integral combinations
up to constant shifts. Their coefficients give an integral cycle basis
$C$ with these $n=2s+2$ rows. Write $t$ for the full length vector,
$M=C\operatorname{diag}(t)C^{\mathsf T}$ and $U=\det M$.
Stack $C\operatorname{diag}(y^a)dt$ over the two current components
$a$ to get $2n$ holomorphic rows $H$. Their kernel at fixed currents
consists exactly of the length vectors satisfying all voltage equations.

Write $E_D,E_W,\ldots$ for the coordinate columns in this cycle basis,
using linearity also for $E_{W_i},E_{Z_i}$. Set
$$
 \alpha_i=[W_i,P_i],\qquad \beta_i=[Z_i,P_i],\qquad
 k=[D,P]/\alpha_1,\qquad b=t_2+t_3+t_4.
$$
Thus $\alpha_i=-\beta_{i-1}$ on the internal squares and
$\beta_s=\beta_{s-1}$. We first work where the displayed divisors are
nonzero and each quadratic below has distinct roots.

## A basis of metric directions on the kernel

Use $n+1$ columns with their coordinates $x$, starting with
$$
\begin{array}{c|c}
 v_0=E_D-E_W & x_0=b-kt_1/(1-k)=-\delta t_3/(\alpha_1(1-k))\\
 v_1=E_D-kE_W & x_1=t_1/(1-k)\\
 v_2=E_V & x_2=-\epsilon t_7/\alpha_s .
\end{array}
$$
For each square suppress $i$ in the local equations. Put
$R=\sum l_j$, $F=l_2+l_4$, $G=l_3+l_4$. Its $r$ voltage is
$Rr+FW-GZ+l_4P=0$, where $P,W$ here are local.
At $R=1,G=z$ define
$$
 f(z)=\frac{[zZ-r,P]}{\alpha},\qquad
 g(z)=\frac{[W,zZ-r]}{\alpha}.
$$
Take the two roots of $zf(z)-g(z)=0$, denoted $z_{i1},z_{i2}$
and ordered arbitrarily. At a root the length matrix with columns
$(l_1,l_2)$ and $(l_3,l_4)$ is
$(1-f,f)^{\mathsf T}(1-z,z)$. Put $\Delta_i=z_{i2}-z_{i1}$.
Append the following two columns per square in order,
$$
 v_{ij}=f(z_{ij})E_{W_i}+E_{r_i}-z_{ij}E_{Z_i},
 \qquad R_i=\sum_j x_{ij},\quad G_i=\sum_j z_{ij}x_{ij}.
$$
Taking determinants gives
$$
 L_i=(\beta_i/\alpha_i)\Delta_i^2 x_{i1}x_{i2}.
$$

On the kernel the metric equals $\mathcal V\operatorname{diag}(x)
\mathcal V^{\mathsf T}$ with these columns. To see this, first set
the square lengths to zero. The left voltage equations in rows
$D,D+W$ then give
$$
 (t_1+b)D-bW-t_3p_0-t_4P=0,\qquad
 (t_0+t_5)W+t_1 D+t_5P=0.
$$
They give the first two squares $x_jv_jv_j^{\mathsf T}$ by
$t_0+t_5=-kt_1$. The right equation
$(t_6+t_7+t_8)V+t_7p_2-t_8P=0$ supplies the third.
For a single outer root take $t_1=b=t_7=0$ and the other outer
lengths zero. The outer lengths already give $v_{ij}v_{ij}^{\mathsf T}$
except on the two diagonal entries for $W_i,Z_i$. They give $f,z$
there. Since $r+fW-zZ+fzP=0$, taking each remaining voltage equation
against $P$ in the determinant forces these entries to $f^2,z^2$.
Indeed the off-diagonal contributions are $fr-fzZ$ and $-zr-fzW$.
The two corresponding pairs of lengths are independent. Each is a
pair of links or a pair of end leads, adding only to one diagonal,
with the longitudinal voltage fixing its division. A link shared by
two squares receives the sum of both corrections by linearity.

## The signed length determinant

Let $\Delta=\prod_i\Delta_i$, $\beta=\beta_{s-1}$.
Write $J_*=\det[H;dx]$, extending $dx$ off the kernel arbitrarily.
With the $H$ rows interleaved by cycle the reordering contributes
$(-1)^{\binom n2}=(-1)^{s+1}$. First append $dt_1,db,dt_7$
and each $dR_i,dG_i$. In the left block take $D,D+W$ in that
order. Its six-row determinant including $dt_1,db$ is
$\delta\alpha_1$. The right block including $dt_7$ has determinant
$-\alpha_s$. Each four-row square block with $dR_i,dG_i$ contributes
$-\alpha_i$, and each link pair contributes $-\beta_i$ since its
columns are $Y_i,Y_i-P$. These are block determinants by expansion
first in the square rows and last in the link columns. Moving the
appended rows through holomorphic pairs costs no sign. Their changes
to $dx$ contribute $-1/(1-k),-\epsilon/\alpha_s,1/\Delta$.
Hence
$$
 J_*=
 \frac{(-1)^{s+1}\delta\epsilon\,\alpha_1
             \prod_{i=1}^s\alpha_i\prod_{i=1}^{s-1}\beta_i}
      {(1-k)\Delta}
 =
 -\frac{\delta\epsilon\,\alpha_1^2\alpha_s\beta
             \prod_{i=1}^{s-2}\beta_i^2}{(1-k)\Delta}.
$$
The length identities also give
$$
 \prod x=
 \frac{(-1)^{s-2}\delta\epsilon\,t_1 t_3 t_7\prod_i L_i}
      {(1-k)^2\beta^2\Delta^2}.
$$

## Pfaffian and orientation

Define signed cofactors $\eta_j=(-1)^j\det\mathcal V_{\widehat j}$
in zero-based column order. Write $\eta_{i1},\eta_{i2}$ for a
square pair. The cofactor deleting column 2 is
$$
 \eta_2=(-1)^{s+\binom s2}(1-k)\Delta\,\beta/\alpha_s.
$$
Indeed the $D,W$ determinant is $1-k$. Subtract the first column
of each square from its second. Put rows $r_i$ before $V$ and the
first of every pair before all second columns. This gives the displayed
sign. The first columns now pivot on the $r_i$ rows. In the difference
columns the $V$ row has only the last entry
$\Delta_s\beta/\alpha_s$. Expanding there leaves diagonal entries
$-\Delta_i$ for $i<s$, cancelling the expansion sign.
The relation $\mathcal V\eta=0$ gives
$$
 \eta_0=-\eta_1,\quad \eta_{i1}=-\eta_{i2},\qquad
 \eta_0^2=\frac{\beta^2\Delta^2}{\alpha_1^2},\qquad
 \eta_{i1}^2=\frac{(1-k)^2\beta^2\Delta^2}{\beta_i^2\Delta_i^2}.
$$
In fact the $V$ equation starts the recurrence at $s$, each link
equates adjacent $\eta_{i1}\Delta_i\beta_i$ up to sign, and
$W$ gives the first column.

On the kernel use the rank-one metric identity and the
[cofactor inverse](../direct.md#the-pfaffian),
$$
 v_i^{\mathsf T}M^{-1}v_j
 =-\frac{\prod x}{U}\frac{\eta_i\eta_j}{x_i x_j}
 \quad(i\ne j).
$$
All $(2s+1)!!$ pairings contribute equally because reordering the
columns and the differentials gives the same sign. Omitting $dx_i$
leaves the determinant $(-1)^i\eta_i$ and the factor
$\prod_{j\ne i}\eta_j/x_j$. The extra $x_i$ is precisely the radial
contraction. Thus the coefficient of the radial form in the original
times, before positive cycle orientation, is
$$
 \frac{(2s+1)!!}{2^{s+1} U^{s+7/2}}
 J_*\,(\prod x)^s\prod\eta .
$$
The signs $-1/2$ in the Pfaffian pair with those of the off-diagonal
inverse. Substitution cancels every auxiliary factor and gives
$$
 J_*\,(\prod x)^s\prod\eta
 =(-1)^{\binom{s+1}2}(\delta\epsilon)^{s+1}
  \big(t_1t_3t_7\prod_i L_i\big)^s.
$$

For positive cycle orientation, move the chord edges to the end in
the stated cycle order. Their zero-based slots are $1,0,6$, then
$9+4j$ for $0\le j<s$, then $9+4s+2j$ for $0\le j<s-1$.
This permutation has sign $(-1)^s$ by counting crossings.
Root the remaining tree at $X_3$. Its edge rows in original order
have children in order
$$
 L,X_0,X_1,R,X_2,b_s,\quad
 (a_i,c_i,b_i)_{i<s},\quad a_s,c_s,d_s,\quad
 d_1,\ldots,d_{s-1}.
$$
This list has parity $(-1)^{s+3\binom s2}$ relative to vertex order.
The edges directed away from the root are $X_3 b_s$, each $b_i c_i$
and $b_s d_s$. Thus the grounded tree determinant has the additional
factor $(-1)^s$. Combining both signs gives cycle orientation
$(-1)^{\binom{s+1}2}$, cancelling the preceding sign.

## Exceptional currents

The algebraic calculation is nonempty for every $s$. Take $P=(0,1)$,
$p_0=(1,0)$, $p_2=(-1,0)$, $W=V=Y_i=(1,0)$, $D=(2,0)$.
Set $r_i=-(\beta_i/\alpha_i)P_i$. Then each quadratic has roots
$-1,1$, with no vanishing divisors. The displayed length determinant
is nonzero. Choose all $x$ equal to one and solve the linear kernel
equations. The metric is positive definite by the nonzero cofactor.
The resulting lengths need not be positive at this algebraic test:
the current solution is rational in lengths and sources wherever
$U\ne0$, by the cycle equations. Having proved an identity on a
nonempty open locus, multiply both sides by $\sqrt U$ and clear
denominators. The identity therefore holds at every positive length
and every balanced source, independently of all choices of roots.
