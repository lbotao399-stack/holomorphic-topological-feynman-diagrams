# Four bulk vertices on a cycle

The [fourth-order census](census.md) leaves three ordered cycles. All three have strictly negative scalar coefficients at every transverse angle in the vertex orientation below. Here are the complete perpendicular values after extracting $\hbar^4/z^4$, with $z=z_A-z_B$ as in the [straight crossing](../README.md).

| Attachment orders on the two lines | Scalar | Full color |
|---|---:|---|
| $(0,1),(2,3)$ | $-5\pi^2/256+9/128+9/(8\pi^2)$ | $(N^3-2N)P+(3N^2-2)I$ |
| $(0,1),(3,2)$ | $-5\pi^2/256+9/128+9/(8\pi^2)$ | $-2NP+(4N^2-2)I$ |
| $(0,2),(1,3)$ | $5\pi^2/512-15/256-39/(64\pi^2)+21\zeta(3)/(128\pi^2)$ | $(2N^2-2)I$ |

The vertex order at each point is Wilson attachment, incoming edge, outgoing edge along $0\to1\to2\to3\to0$. The two channels use the exchange $P$ and identity $I$ on the two defining representations. The [colors](four_census.json) include no ordering multiplicities.

## All transverse angles

Set $s=\sin\theta>0,\ c=\cos\theta$. For positive integer $k$ write $U_k,W_k,V_k$ for the sums of the inverse second, third and fourth powers respectively along $k,k+2,k+4,\ldots$. They are elementary finite subtractions from $\zeta(j)/2^j$ at even $k$ and $(1-2^{-j})\zeta(j)$ at odd $k$, for $j=2,3,4$. With $U,W,V$ at index $k$, put
$$
\begin{aligned}
S_A(k)&=32(U^2+V)+56U-\frac{32U+28}{k}-\frac{48U+20}{k^2},\\
S_B(k)&=-16(U^2+V)-28U+\frac{16U+14}{k}+\frac{32U+12}{k^2}-8W .
\end{aligned}
$$
Start $f_0=1,\ f_1=2/\pi$ and take $f_m=(m-1)f_{m-2}/m$ for $m\ge2$. In the exact order of the three rows above, their scalar coefficients are
$$
\boxed{
-\frac{3s}{128\pi^2}
\sum_{m\ge0}(m+1)^2 f_m c^m
\left((-1)^m S_A(m+1),\
 S_A(m+1),\
 \frac{1+(-1)^m}{2}S_B(m+1)\right).
}
$$
The absolute error of starting the omitted tail at $m=M$ is bounded in each entry by
$$
\frac{3s}{128\pi^2}\frac{43\,|c|^M}{(M+1)(1-|c|)}.
$$
At $c=0$ only $m=0$ contributes. The two sums at $k=1$ are $5\pi^4/6-3\pi^2-48$ and $-5\pi^4/12-7\zeta(3)+5\pi^2/2+26$. These formulas use only the original propagators, with both ghost orientations included.

## Exterior numerator and its sign

Use the tangents $(1,0),(c,s)$ and counterclockwise normals $n_A=(0,1), n_B=(-s,c)$. For bulk point $v$ write $p_v,q_v$ for the two normal coordinates and $b_v$ for the barred spectral coordinate. Temporarily set the two barred line positions to $0,1$. For the actual numerator translate by $\bar z_A$, replace $b_v$ by $(\bar z_v-\bar z_A)/(-\bar z)$ and restore a factor $\bar z^4$ by homogeneity. All powers of barred coordinates below are polynomial.

The internal edge numerator in differences $(p,q,b)$ is
$$
p\,dq\wedge db+q\,db\wedge dp+2b\,dp\wedge dq.
$$
Its factor $1/s$ from the normal coordinates cancels against the top-form Jacobian $dp_v\wedge dq_v=s\,dx_v\wedge dy_v$ at each of the four vertices. Thus use ordinary Cartesian real measures after the exterior computation. The two kinds of attached one-forms are
$$
w_{Av}=2b_v\,dp_v-p_v\,db_v,\qquad
w_{Bv}=2(b_v-1)dq_v-q_v\,db_v.
$$

Let $D_{ijkl}$ be the determinant with rows $(1,p_v,q_v,b_v)$ in order $i,j,k,l$. On the nine relative coordinates obtained by subtracting point zero, let $\Omega$ be the ordered volume with $p,q,b$ interleaved by vertex, and let $E$ multiply each relative coordinate by its weight $1,1,2$ infinitesimally. The exterior product of all four cycle numerators is
$$
-2D_{0123}\,\iota_E\Omega.
$$
For a direct expansion, use the three differences from point zero as independent points. The nine coefficients, indexed by the omitted differential in $\Omega$, are $-2D_{0123}$ times its weighted relative coordinate times $(-1)^j$ for zero-based omitted index $j$. The [symbolic replay](ring.py) verifies every coefficient.

Restrict the four external forms to the three translations and the weighted Euler vector. Using the absolute Euler vector adds only a translation. A row is
$$
(2b_v,0,-p_v,0)\quad\text{or}\quad(0,2(b_v-1),-q_v,-2q_v).
$$
Any three rows from the same line force determinant zero. For $i,j$ on $A$ and $k,l$ on $B$, the four-row determinant in that order is $8L_A L_B$, where
$$
L_A=b_jp_i-b_ip_j,\qquad
L_B=(1-b_l)q_k-(1-b_k)q_l.
$$
Reordering the forms from vertex order to $i,j,k,l$ transfers the permutation sign to the determinant $D_{ijkl}$. Thus the raw product with external forms in vertex order is $-16D_{ijkl}L_A L_B$.

For the sign in the specified color orientation, read the mixed component with endpoint differentials ordered from source to target. It is minus the component propagator with entries $\epsilon_{cab}(p,q,2b)^c$. The four minus signs cancel. In vertex order (attachment, incoming, outgoing) the half-edge list of the product of the four cycle forms followed by the attachments is
$$
(2,4,5,7,8,10,11,1,0,3,6,9).
$$
Its parity is odd. Hence the physical numerator, with both oriented ghost cycles assigned their relative signs by the [full propagator](../individual-bulk/remaining_topologies.md), is
$$
16\bar z^4 D_{ijkl}L_A L_B.
$$
As a sign control the same rule on the two-vertex graph gives $-8\bar z F_1F_2$ before the scalar normalizations of the [cubic trace](../cubic-trace.md). The replay also compares the mixed cycle at integer positions with the direct trace of four component propagators contracted against the four vertex tensors.

## Heat parameters and the Gaussian contraction

Use conductances $k_v$ on the cycle edge from $v$ and $d_v$ on the corresponding attachment. Each propagator has radial measure $t\,dt/(2\pi)$ and exponential of minus $t$ times its squared length. The four complex vertex measures contribute $\pi^{-4}$ in real coordinates. Initially impose compact positive cutoffs on all eight conductances.

Write $D=\operatorname{diag}(d_v)$ and let $M$ be $D$ plus the weighted cycle Laplacian. Define
$$
 T=\det M,\qquad H=M^{-1}D,\qquad K=D-DH,\qquad
 h=H1_B,\qquad g=-1_A^{\mathsf T}K1_B ,
$$
where $1_A,1_B$ are the indicator columns of the two pairs. The complex Gaussian gives $\pi^4 e^{-g|z|^2}/T$ and replaces all normalized barred coordinates by $h$, since their centered pair contractions are zero. For fixed tangent parameters $x_i,x_j$ and $y_k,y_l$, the real Gaussian gives mass
$$
\frac{\pi^4}T\exp\left[-x^{\mathsf T}K_{AA}x-y^{\mathsf T}K_{BB}y
 -2c x^{\mathsf T}K_{AB}y\right].
$$
Set
$$
a=\det K_{AA}/g,\quad b=\det K_{BB}/g,\quad f=\det K_{AB}/g,\qquad
X=-s(x_i-x_j),\quad Y=s(y_k-y_l).
$$
Here $b$ without a vertex index is a real scalar.

For the Wick calculation only, write $P'=H^{-1}p$, $Q'=H^{-1}q$ and use subscripts $A,B$ for differences in the listed pair orders. Since $H1=1$, the determinant becomes
$$
D_{ijkl}=-\det(H)\,(P'_A Q'_B-P'_B Q'_A).
$$
The means of $P'_A,Q'_B,P'_B,Q'_A$ are $0,0,Y,X$. The covariance matrices of $p,q$ are both $M^{-1}/2$, and the cross covariance is $cM^{-1}/2$. Put $A_0=g/(2d_i d_j)$ and $B_0=g/(2d_k d_l)$. Direct multiplication gives
$$
\begin{aligned}
\mathbb E L_A&=2 A_0 fY,&\mathbb E L_B&=2 B_0 fX,&
\operatorname{cov}(L_A,L_B)&=2c A_0B_0 f,\\
\operatorname{cov}((P'_A,P'_B),L_A)&=(A_0,0),&
\operatorname{cov}((Q'_A,Q'_B),L_B)&=(0,B_0).
\end{aligned}
$$
Changing $P'$ to $Q'$ or conversely in the last row multiplies that row by $c$. In particular $H^{-1}M^{-1}=D^{-1}$, and $d_i h_i+d_j h_j=d_k(1-h_k)+d_l(1-h_l)=g$. The two terms involving the covariance between opposite differences cancel by symmetry of $D^{-1}MD^{-1}$. Using $\det(H)A_0B_0=g^2/(4T)$ yields the expectation
$$
\mathbb E[D_{ijkl}L_A L_B]=
-\frac{g^2}{4T}\big[s^2-6cfXY-4f^2 X^2Y^2\big].
$$
The replay checks this polynomial in $c$ directly from the original determinant by pairing each quartic monomial at two rational heat assignments and all 24 placements.

To integrate common line coordinates use
$$
x=x_0(1,1)^{\mathsf T}+(x_i-x_j)(d_jh_j,-d_ih_i)^{\mathsf T}/g
$$
and the corresponding formula with $B,1-h$ for $y$. These unit-Jacobian coordinates make the common quadratic form $g(x_0^2+y_0^2-2cx_0y_0)$, with no cross terms against the differences. Their integral gives $\pi/(gs)$, and the remaining measure is
$$
\frac{dX\,dY}{s^2}\exp[-(aX^2+bY^2+2cfXY)/s^2].
$$

## Wilson chambers and resistance variables

Take either the unrestricted difference integral or the one weighted by $\operatorname{sgn}((x_i-x_j)(y_k-y_l))=-\operatorname{sgn}(XY)$. With $r=f/\sqrt{ab}$ the two masses before the $1/s^2$ Jacobian are $\pi s^2 F(cr)/\sqrt{ab}$ for
$$
F_e(u)=\frac1{\sqrt{1-u^2}},\qquad
F_o(u)=\frac{2\arcsin u}{\pi\sqrt{1-u^2}}.
$$
The second expression follows by whitening the centered bivariate Gaussian and measuring the two sign sectors. Inserting the Wick bracket acts by $s^2(1+3c\partial_c-s^2\partial_c^2)$ with $s$ held fixed through differentiation. For either mass, $(1-u^2)F''(u)-3uF'(u)-F(u)=0$, so after using $s^2=1-c^2$ this gives $s^2(1-r^2)F''(cr)$. Simultaneous reversal of both endpoints makes the same and opposite ordered chambers one quarter of the sum and difference of these integrals. Both $F_e''\pm F_o''$ are strictly positive for $|u|<1$ by twice differentiating the two quadrant masses under their integrals, which inserts a positive constant times $X^2Y^2$. All chambers thus have one sign after Gaussian integration.

The scalar before the chamber factor $1/4$ and before the radial measure $\prod_v k_vd_v\,dk_v\,dd_v$ is now
$$
-\frac{16s\bar z^4}{1024\pi^2}
\frac{g\,e^{-g|z|^2}}{T^3\sqrt{ab}}(1-r^2)F''(cr).
$$
Indeed the vertex and propagator normalization is $1/[\pi^4(2\pi)^8]$, the real and complex masses supply $\pi^8/T^2$, and the remaining factors are $-16\bar z^4g^2/(4T)$, $\pi/(gs)$ and $\pi s^2(1-r^2)F''(cr)/\sqrt{ab}$.

Use reciprocal resistances $k_v=\tau/t_v,\ d_v=\tau/\ell_v$ with $\sum_v t_v=1$ and all entries positive. Below, quantities depending on conductances are evaluated at $\tau=1$. The measure is $\tau^{15} d\tau\,dt\,d^4\ell/\prod_v(t_v\ell_v)^3$, with $dt=dt_0dt_1dt_2$ on the simplex. Since $g,a,b,f$ have degree one and $T$ degree four, the remaining radial integral is
$$
\int_0^\infty \tau^3 e^{-\tau g |z|^2}d\tau=\frac6{g^4|z|^8}.
$$
The inverse difference form is the resistance matrix
$$
\begin{pmatrix}a&-f\\-f&b\end{pmatrix}^{-1}
=\begin{pmatrix}R_A&H_{AB}\\H_{AB}&R_B\end{pmatrix},\quad
R_A=A+\ell_i+\ell_j,\qquad R_B=B+\ell_k+\ell_l .
$$
Here $A=x(1-x)$ and $B=y(1-y)$, with $x,y$ now the lengths of the forward arcs $i\to j,k\to l$ along the unit cycle. The off-diagonal entry $H_{AB}$ equals the length of the intersection of the two arcs minus $xy$. Indeed, for unit current between two terminals the cycle current is the arc indicator minus its length, by zero total weighted voltage around the cycle. Their squared norms and inner product give these three entries. The terminal resistances add only to the diagonal. This is the inverse of the displayed quadratic form because a current between the two endpoints of each pair is dual to its voltage difference, with common voltages eliminated.

Let $\Delta=R_A R_B-H_{AB}^2$. The cofactor of $K$ is $g(ab-f^2)$ by the same unit-Jacobian coordinates with parallel tangents, grounding one common coordinate. Equivalently the tree determinant of the eight-node network equals $T$ times that cofactor by a Schur complement. Every spanning tree contains all four terminal edges and omits one ring edge. This proves
$$
Tg\prod_v(t_v\ell_v)=\Delta,\qquad r=\frac{H_{AB}}{\sqrt{R_A R_B}}.
$$
The scalar for either ordered chamber, with the corresponding choice $F=F_e\pm F_o$, becomes
$$
-\frac{3s}{128\pi^2 z^4}
\int dt\int_{\mathbb R_+^4}
\frac{F''(cr)\,d^4\ell}{(R_A R_B)^{5/2}(1-r^2)}.
$$
For the alternating case the two chamber values agree by reflection. Finiteness follows below, and constant phase for each ordered integral justifies monotone exhaustion of the original compact heat cutoffs after the Gaussian contractions.

## Exact moments and convergence

The coefficients of $u^m$ in $F_e,F_o$ are $f_m$ on the respective parities, zero on the other. Two derivatives give $(m+1)^2 f_m$. Expand $1/(1-r^2)$ geometrically and put $n=m+2j$, $j\ge0$. Combining the two external resistances of the first pair gives
$$
\int_0^\infty \lambda(A+\lambda)^{-(n+5)/2}d\lambda
=\frac{4 A^{-(n+1)/2}}{(n+1)(n+3)}.
$$
The second pair gives the same factor with $B$. It remains to integrate $(H_{AB}/\sqrt{AB})^n\,dt/\sqrt{AB}$.

For adjacent attachments $x=t_0,\ y=t_2$, hence $H_{AB}=-xy$ and the remaining two lengths give density $1-x-y$ on the triangle $x,y>0,\ x+y<1$. Put
$$
\rho=\sqrt{\frac{xy}{(1-x)(1-y)}} .
$$
The moment is $(-1)^n A_n$. To compute its magnitude $A_n$, change variables to the odds $p=x/(1-x),\ q=y/(1-y)$ and then to $p,\rho$ with $pq=\rho^2$. The density in $\rho$ is
$$
2(1-\rho^2)\int_0^\infty \frac{p\,dp}{(1+p)^2(p+\rho^2)^2}
=4\frac{d}{d\rho}\frac{\rho\log(1/\rho)}{1-\rho^2}.
$$
Integrating by parts, evaluating the endpoint at one by continuity and expanding the geometric series gives
$$
A_n=2-4nU_{n+1}.
$$

For alternating attachments $x=t_0+t_1,\ y=t_1+t_2,\ w=t_1$ have unit Jacobian with $0<x,y<1$ and $\max(0,x+y-1)<w<\min(x,y)$. Then $H_{AB}=w-xy$. Reflecting $y\mapsto1-y,\ w\mapsto x-w$ kills the odd moments. For even $n$, the elementary primitive in $w$ gives four equal triangular integrals, namely
$$
 B_n=\frac4{n+1}\int_{x+y<1}\rho^{n+1}dx\,dy
 =\frac4{n+1}\sum_{j\ge1} A_{n+2j}.
$$
For the last equality use $\rho\sqrt{AB}=xy=(1-x-y)\rho^2/(1-\rho^2)$. Set $G_n=(n-1)^2U_{n+1}-n/2+1$. The parity-tail recurrence gives $A_n=G_n-G_{n+2}$. To see $G_n\to0$, apply the midpoint rule on intervals of length two centered at $n+1,n+3,\ldots$ to $x^{-2}$. The sum of the errors is bounded by a constant times $n^{-3}$, from the second derivative $6x^{-4}$. Thus $U_{n+1}=1/(2n)+O(n^{-3})$. It follows that
$$
B_n=4(n+1)U_{n+1}-2-\frac2{n+1}.
$$

For each parity, multiplication by the two external moments gives the tail
$$
\sum_{i=k,k+2,\ldots}\frac{16 A_{i-1}}{i^2(i+2)^2}= S_A(k)
$$
and the same identity with $B$ for odd $k$. Subtract the expressions at $k+2$ from those at $k$ using $U_{k+2}=U_k-k^{-2}$ and the corresponding third and fourth power identities. The differences are exactly the first summands, and the displayed closed tails vanish at infinity.

Both absolute ring moments are bounded by their zeroth moments $2$ and $\pi^2/2-4<2$ since the arc correlation has absolute value at most one. In particular both sums are bounded by $32\sum_{i\ge k}i^{-4}\le 128/(3k^3)$. Together with $f_m\le1$ this proves absolute summability for $|c|<1$, all exchanges of the moment sums with the integrations, and the error bound in the first section. The alternating odd terms are absolutely summable before their cancellation by the same zeroth-moment estimate.

[Exact replay](ring.py) · [Certificate](ring.json) · [Ordered census](census.md)
