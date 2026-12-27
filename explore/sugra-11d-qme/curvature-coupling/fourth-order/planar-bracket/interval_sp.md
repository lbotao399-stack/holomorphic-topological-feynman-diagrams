# Two integrated four-loop Wilson graphs

Among the [44 pair integrals](interval_four.md#two-probes-at-four-loops), two have series-parallel cores. Their shifts at $\eta^4 z^{13}$ from the symmetric line projection to the bulk multiplier are
$$
 \frac{53539651723}{31540309905910715823513600000}
 +\frac{283691034129211}{1283933230939073139523338240000000}
 =\frac{1392224658064841}{725701391400345687556669440000000}.
$$
This gives $1392224658064841/307592345937239620444687500$ in $s^6 V^2$ units.

## Chart and currents

Use the [two-arm resistance chart](soft_core.md#three-complete-integrals) with only one mark in the second arm. The three conductance fractions are $a,b,c=1-a-b$. In arm one the resistances of the left and right leads are $(1-x-s)/a,s/a$, with $x,s>0$, $x+s<1$. The two parallel paths have lengths $x/(au)$ and $x/(a(1-u))$. In arm two use $b,y,t,v$ in place of $a,x,s,u$. The direct arm has resistance $1/c$. All path shares and tails are between zero and one.

Use $p=(1,0)$, $q=(0,1)$, $H=p+q$. On shape $i=0$ put $p,q$ in this order on the second path of arm one at resistance tails $m>n$. On shape $i=1$ put $p,q$ on the first and second paths respectively at independent tails $m,n$. In arm two put the root $-H$ on the second path at tail $r$. The automorphism orders allowing probe exchanges are $1,2$ respectively. After adding the auxiliary length in the [period reduction](interval_four.md#two-probes-at-four-loops) the graphs have indices 0 and 1.

Put $P=mp+nq$, $\beta=t+yr$, $Z=x P+(s-\beta)H$. In both arms take currents directed from left to right. The left lead currents $f,g$ and first-path initial currents $J,K$ are
$$
 f=aZ-xP-sH,\qquad g=bZ+\beta H,\qquad
 J=u(f+P)-i m p,\qquad K=v(g-rH).
$$
The remaining currents follow by conservation. Write $D_1,D_2,D_3,D_4$ for
$$
 [f,J],\quad [f+H,J+i p],\quad
 \begin{cases}[f-J,p]&i=0,\\ [J,p]&i=1,\end{cases}\quad
 \begin{cases}[f-J+p,q]&i=0,\\ [f-J,q]&i=1.\end{cases}
$$
The other five areas are
$$
 [f,g],\quad[f+H,g-H],\quad[g,K],\quad[g-H,K],\quad[g-K,-H] .
$$

## The real determinant

Here $P_3$ of the [pair formula](interval_four.md#two-probes-at-four-loops) vanishes. Indeed the paired rows restrict the curvature $dM M^{-1}\wedge dM$ to variations fixing all currents. In the [three-cut decomposition](soft_support.md#simultaneous-splitting-at-all-three-edge-cuts), completing the marks to a new trivalent vertex gives a triangle consisting of the second fork and its root. Contracting it gives the triangle with the two outer vertices. The remaining piece has cycle index two and either stays whole or splits into two index-one pieces. Hence all fixed-current matrices commute in a common orthonormal frame, giving zero curvature.

For $D_3$ let $j$ be the unit current between the probes, with three independent internal cycle coordinates. In the notation of the [pair reduction](interval_four.md#two-probes-at-four-loops), its edge currents are $v_e/S$ up to common sign. The effective resistance between probes is $U/S$. On differentiating zero voltage around internal cycles, the three rows $C_0\operatorname{diag}(v_e/U)\,dt$ become $-(S/U) C_0\operatorname{diag}(t)C_0^{\mathsf T}dj$ up to that sign. The corresponding holomorphic identity for each current coordinate gives the factor $U^2$ in the [path change of variables](path-heat.md#measure-and-order-sum). Thus, apart from $(4\pi)^{-2}$, the three-mean term has measure
$$
 \sqrt U\,(S/U)^2\,d^3j\,d^2 f\,d^2 g\,d^2 J\,d^2 K.
$$

Put $w=v+(1-b)y(1-v)$. Series and parallel reduction gives
$$
 U=\frac{xy}{a^2 b^2 c u(1-u)v(1-v)},\qquad
 S/U=\frac{b(1-v)w}{y},\qquad
 j=\left(\frac{ay}{w},\frac{cy}{w},\frac{uay}{w}\right).
$$
The three entries are the fractions through the first arm, direct arm and first path of the first arm in the return circuit. They and $f,g,J,K$ use unimodular cycle coordinates, since currents on all the other edges are recovered by integer conservation with the sources fixed.

With the displayed area orders the signed Jacobian in $a,b,u,v,x,y,s,t,m,n,r$ is
$$
 \frac{ab c^2 x^2 y^2 v^2 u(u-i)(m-n)^3}{w^4}.
$$
For a direct calculation change $a,v$ to $z=a/(1-b)$ and $R=(1-b)y/w$. Then $j=(zR,(1-z)R,uzR)$ and its absolute determinant in $z,R,u$ is $zR^2$. At fixed $j$, subtract $u\,df$ from $dJ$ to isolate $u(u-i)\,dm\wedge dn$. Subtract $v\,dg$ from $dK$ to isolate $-v[g,H]\,dv\wedge dr$, with $[g,H]=b x(m-n)$. Use $\beta$ in place of $t$. At fixed $z,R$, $v=(1-b)y(1-R)/(R(1-(1-b)y))$. The absolute Jacobian of $(f,g)$ in $b,x,s,\beta$ at fixed $m,n,z$ is $xc^2(m-n)^2/(1-b)$. Multiplication gives the displayed factors. The constant orientation is fixed on each shape by comparison with the ordered determinant at [two exact points](interval_sp.log). All determinants are rational in the chart, so the same signed formula holds across $m=n$ as well.

## Moments

Multiplying the nine areas and measure gives, before the factor $(4\pi)^{-2}/(1+i)$, the density
$$
 \frac{c^{7/2} x^{15/2} y^{1/2} b^5 v^{7/2}(1-v)^{5/2}}{w^2\sqrt{u(1-u)}}\,
 (m-n)^8 u(u-i) r(1-r) \beta(\beta-1) D_1 D_2 D_3 D_4 .
$$
The final product is polynomial and independent of $v,b$. The normalized $u$ moments are $\binom{2j}j/4^j$. Set $\kappa=(1-b)y$. The $v$ integral is
$$
 \int_0^1\frac{v^{7/2}(1-v)^{5/2}}{\pi(v+\kappa(1-v))^2}\,dv
 =\frac{7\kappa^{3/2}+49\kappa+21\sqrt\kappa+3}{256(1+\sqrt\kappa)^7}.
$$
Indeed let $I_j$ integrate $v^j/(v+\kappa(1-v))$ in the normalized arcsine measure. The substitution $v=x^2/(1+x^2)$ gives $I_0=1/\sqrt\kappa$ and $(1-\kappa)I_{j+1}=\binom{2j}j/4^j-\kappa I_j$. Apply $-\partial_\kappa$ to $I_4-2I_5+I_6$.

Use ordinary beta moments in $a,x,s,m,n,r,t$. The expanded polynomial already includes $r(1-r)$. A monomial $r^j$ in this expansion integrates to $1/(j+1)$. Equivalently, before expanding the weight, integrate $r^j$ against $r(1-r)$ to obtain $1/((j+2)(j+3))$. The [single-insertion calculation](line7.md#two-series-parallel-pairs) checks the latter route independently at zero insertion. A power $a^d$ leaves $(1-b)^{d+9/2}$. Every power $y^j$ beyond the initial square root satisfies $j\le d+3$, since every $\beta$ in the four $D$ factors carries $a$, the explicit $\beta(\beta-1)$ adds degree two, and integration in $t$ adds one. Changing to $\kappa$ leaves
$$
 \int_\kappa^1 X^{3+d-j}(1-X)^5 dX,\qquad X=1-b.
$$
Expand the fifth power. The remaining moments with $z=\sqrt\kappa$ are
$$
 \frac1{128}\int_0^1\frac{z^{2l+2}(7z^3+49z^2+21z+3)}{(1+z)^7}\,dz
 \qquad(l\ge0).
$$
Expansion in $1+z$ leaves rational numbers and $\log 2$. The [replay](interval_sp.py) checks the logarithm coefficient vanishes in each graph separately. The two factors of $\pi$ removed by the angular measures cancel those in $(4\pi)^2$.
