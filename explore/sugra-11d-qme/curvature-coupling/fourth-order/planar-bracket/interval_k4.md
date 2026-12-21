# Seven tetrahedral pair integrals

At $\sigma_2=0$ the seven tetrahedral graphs in the [two-probe interval](interval_four.md#two-probes-at-four-loops) shift the coefficient of $s^6V^2$ by
$$
 \frac{20246468697650387513360623583}{380529081017378493873751313235000000}
 -\frac{531887250684360697153}{99654124329349462307635200000}\,\pi^2 .
$$
This includes the factor $1536^2$ converting $\eta^4$ to $s^6V^2$. The [individual values](interval_k4.log) are in $\eta^4$ units. Together with the [series-parallel graphs](interval_sp.md) this accounts for nine of the 44 pair integrals.

## The two placements of the Wilson root

Use the [tetrahedral chart](soft_k4.md#resistance-chart). For the six core resistances $T_e$ ordered as $01,02,05,12,15,25$ write $G$ for the three-cycle matrix of the quadratic form and $U=\det G$ for its **core** determinant. Let $c_e$ be the cycle column on edge $e$ in chord order $12,15,25$. Edge $1$ contains the parallel pair. The incoming and outgoing leads have lengths $T_1(1-x-\ell),T_1\ell$, the parallel resistances $T_1x/u,T_1x/(1-u)$, for $x,\ell>0$, $x+\ell<1$, $0<u<1$. Put $h=T_1 x/(u(1-u))$, the sum of those two resistances. The folded determinant is $hU$.

Use $p=(1,0)$, $q=(0,1)$ and root momentum $r=-p-q$. The two placements are distinguished by the edge carrying $r$. The first column uses the graph number after the [auxiliary series extension](interval_four.md#two-probes-at-four-loops). The weight includes both label assignments up to isomorphism and the inverse automorphism orders with $p,q$ fixed.

| Graph | Root | Locations of $p,q$ | Weight |
|---:|---|---|---:|
| 3 | inner second path | $0,3$ | 1 |
| 5 | inner second path | $0,4$ | 2 |
| 7 | inner second path | $0,5$ | 1 |
| 9 | inner second path | $4,4$ | $1/2$ |
| 9 | outer edge 4 | inner second path, in order | $1/2$ |
| 10 | outer edge 4 | separate inner paths | $1/4$ |

For the inner root let $m$ be its resistance tail on its path, $H=\ell+xm$, and $a,b$ the tails of $p,q$ on the outer edges. For the outer root let $a$ be its tail and $m,n$ the inner tails of $p,q$, with $H=\ell+xm$, $K=\ell+xn$. Tails are uniform in $(0,1)$ with decreasing order on a common path. The three effective tails $s$ are $(H,a,b)$ or $(H,K,a)$. The offsets $O_e$ in the [mean currents](soft_k4.md#resistance-chart) are the source times its effective tail, added on common edges. Write $Y_e$ for the starting current, $\bar y_e=Y_e+O_e$, and use the six current rows
$$
 \Psi^\mu=\sum_{\mathrm{core\ edges}\ e} c_e(\bar y_e^\mu dT_e+T_e dO_e^\mu),\qquad \mu=1,2.
$$
Write $\Psi$ for their wedge in coordinate-major order. Let angular brackets take the coefficient of $dT_0\cdots dT_4\,ds_1\,ds_2\,ds_3$ divided by $T_5$. For $d=1$ or $4$ according to the root position put
$$
 R=dG\,G^{-1}c_d,\qquad \Omega=dG\,G^{-1}\wedge dG,\qquad
 \begin{aligned}
 D&=U^3\sum_{(i,j,k)\ \mathrm{cyclic}}(c_d)_i\langle R_j\wedge R_k\wedge\Psi\rangle,\\
 P&=U^3\sum_{(i,j,k)\ \mathrm{cyclic}}(c_d)_i\langle\Omega_{jk}\wedge\Psi\rangle .
 \end{aligned}
$$
Cycle positions are numbered $0,1,2$. Equivalently, in the two-forms the coefficient at $dT_e\wedge dT_f$ for $e<f$ is $\det(c_d,c_e,c_f)$ times
$$
 (c_e^{\mathsf T}G^{-1}c_d)(c_f^{\mathsf T}G^{-1}c_d)
 \quad\text{or}\quad c_e^{\mathsf T}G^{-1}c_f
$$
respectively. Clearing $U$ on each of three time columns and on each inverse leaves exact polynomial division by $T_5U^2$ or $T_5U$ in the replay.

## Real and holomorphic rows

Write $M$ for the full period matrix, $S$ for its internal determinant, $g=hU/S$. In a cycle frame with last direction the probe difference, let $\alpha$ be the three internal components of $dM\,M^{-1}$ applied to that last coordinate vector, and $\Omega_0$ the internal block of $dM\,M^{-1}\wedge dM$. In the [pair formula](interval_four.md#two-probes-at-four-loops), trading the eight holomorphic rows for current differentials $d^8 I$ gives the two factors
$$
 \frac{d^8 I}{\sqrt{hU}}\left(
  g^2\alpha_1\wedge\alpha_2\wedge\alpha_3
  -\frac{g}{2}\sum_{(i,j,k)\ \mathrm{cyclic}}\alpha_i\wedge(\Omega_0)_{jk}
 \right).
$$
The three internal rows here are numbered $1,2,3$. Multiply by the nine areas and $(4\pi)^{-2}$ with the graph orientation. In the completed-square frame for the layer, transforming the differential as a tensor, one has
$$
 M'=\operatorname{diag}(h,G),\qquad
 dM'=\begin{pmatrix}dh&\pm h\,du\,c_1^{\mathsf T}\\
                    \pm h\,du\,c_1&dG\end{pmatrix}.
$$
The common off-diagonal sign depends on the choice of layer circulation. Six current differentials give $\Psi/U^2$. The first-path current at the fork supplies the remaining two.

### Inner root

Here that current is $u(Y_1+mr)$. Modulo core current rows its two differentials wedge to $u[Y_1,r]du\wedge dm$. Thus $du=dm=0$ in the remaining rows. The root cycle column in the displayed frame can be chosen as $(-1,(1-u)c_1)$. Internal cycles have the form $((1-u)c_1^{\mathsf T}z,z)$ for arbitrary three-component $z$. Consequently
$$
 S=\frac Uu \left(u+(1-u)xB\right),\quad
 B=\frac{T_1\partial_{T_1}U}{U},\qquad
 \alpha=(1-u)(R-c_1\,d\log h),\quad \Omega_0=\Omega.
$$
Keeping $H$ fixed, $dx$ can only come from $d\log h$. Selecting it gives the two core expressions $D,P$.

Let $Z$ be $(U[Y_1,r])^4$ times the six outer areas each multiplied by $U$. The first four powers come from the two fork areas, root and the first-path current Jacobian. Specifically, the three area factors there use $um,u(m-1),1-u$ times $[Y_1,r]$, up to orientation. For the outer areas take $-[y,p]$ or $-[y,q]$ at a mark with incoming current $y$. Writing $E_e$ for the final current, the four other areas are
$$
 [Y_0,Y_1],\quad[E_0,-Y_3],\quad[E_3,E_1],\quad[E_2,E_4].
$$
Put $w=u+(1-u)xB$. Before the weight and $(4\pi)^{-2}$ the density with positive projective measure in $T$ and ordinary shape measures is
$$
 \frac{\sqrt{T_1}\, Z\,m(m-1)}{\sqrt x\,U^{31/2}}
 \frac{u^{7/2}(1-u)^{3/2}}{w}
 \left(-\frac P2+\frac{T_1 x(1-u)}{w}D\right).               \tag{1}
$$
The replay compares **each** term against the original twelve-edge formula at two points for every representative. It multiplies by the exact shape Jacobian $T_1^4 x^2 T_j T_k/(u^2(1-u)^3)$ where $j,k$ are the two outer edges. This fixes the constant orientation from the cycle basis, flag order and chart.

### Outer root

Write $i=0,1$ for graphs 9 and 10 respectively. The first-path current is $u(Y_1+mp+nq)-imp$. One internal row is the layer component of $\alpha$, equal up to sign to $h\,du\,c_1^{\mathsf T}G^{-1}c_4$. The remaining rows select the two components of $R$ complementary to $c_4$. The paired real term vanishes by the [fixed-current block decomposition](soft_support.md#simultaneous-splitting-at-all-three-edge-cuts). On completing the three marks, the cut through both leads and the edge from the root mark to the completion vertex splits the graph into pieces of index two before any further splitting. Thus the curvature on variations fixing all currents is zero. Modulo $du$ and the six core rows, the two layer current differentials give $u(u-i)dm\wedge dn$. With these fixed, $dH\wedge dK=(m-n)dx\wedge d\ell$.

Let $Z$ now be the product of the nine areas each multiplied by $U$. Use the same four corner orders and one outer mark, with the [four fork areas](soft_k4.md#the-ten-areas-and-the-soft-extraction). Write $Q=c_1^{\mathsf T}\operatorname{adj}(G)c_4$ and $B=T_4\partial_{T_4}U/U$. Then $S=h\partial_{T_4}U$, $g=T_4/B$. The density before the weight and $(4\pi)^{-2}$ is
$$
 -\frac{\sqrt{T_1 x}\, Z\,(m-n)u(u-i)}{\sqrt{u(1-u)}\,U^{31/2}}
      \frac{T_4^2 QD}{B^2}.                                     \tag{2}
$$
Here the two-point sign check uses $T_1^3 x T_4/(u(1-u))^2$ times the two marked path lengths, counted twice if they agree.

## Conditioning one edge

For an edge $e$ with $B=T_e\partial_{T_e}U/U$, an integral with weight $T_e^{\alpha-1}/U^{31/2}$ induces a normalized beta law with parameters $\alpha,31/2-\alpha$ on $B$ at fixed remaining positive times. This follows by substituting $T_e=B U|_{T_e=0}/((1-B)\partial_{T_e}U)$ before the other integrations, choosing a different pivot. Thus a factor depending on $B$ alone may be replaced by its expectation without changing the scalar period.

For (2), if the power of $T_4$ including the explicit square is $k$, this gives
$$
 \mathbb E[B^{-2}]=\frac{29\cdot27}{4k(k-1)}.
$$
Integrate $u$ by arcsine moments and $m,n,a,x,\ell$ by [ordinary polynomial moments](soft_k4.md#moments-and-periods) with weight $x^{1/2}$. Substituting a point evaluation for the joint moment operation reproduces the unsplit polynomial at the recorded test shape.

For (1) integrate the outer tails first. Use $j=0,1$ for the terms containing $P,D$ respectively. The $u$ integral divided by $\pi$ of $u^{7/2}(1-u)^{3/2+j}/w^{1+j}$ is, at $z=\sqrt{xB}$,
$$
 f_0(z)=\frac{7z^4+42z^3+42z^2+18z+3}{256(1+z)^6},\qquad
 f_1(z)=\frac{7z^3+49z^2+21z+3}{256(1+z)^7}.
$$
These follow from the [arcsine recursion](interval_sp.md#moments) and $f_1=-\partial_{z^2} f_0$. For a monomial $T_1^k H^d$ of $Z P$ or $Z T_1 D$ the replay checks $d+1+j\le k$. The inner integral of $m(m-1)H^d$ in $m,\ell$ equals
$$
 -\sum_{\substack{0\le l\le d+1\\\mathrm{binomial\ powers}}}
 \frac{(-1)^l\binom{d+1}l-\mathbf 1_{l=d+1}}
 {(d+1)(l+2)(l+3)} x^l .
$$
Put $s=l+j$. The beta parameters for edge one are $k+3/2,14-k$. Setting $\xi=xB$ gives the moment of $x^{s-1/2} f_j(\sqrt{xB})$ as
$$
 \frac{\displaystyle
 \int_0^1 d\xi\, \xi^{s-1/2} f_j(\sqrt\xi)
    \int_\xi^1 B^{k-s}(1-B)^{13-k}\,dB}
 {\mathrm B(k+3/2,14-k)} .
$$
The inner integral is polynomial. The [replay](interval_k4.py) expands either factor, computes the last integral in $1+\sqrt\xi$ and its reciprocal, and verifies equality and zero logarithm coefficient in all 73 moments used for the ranges in (1).

In both cases a monomial with powers $k_e$ after removing $\sqrt{T_1}$ gives tetrahedral indices $k_1+3/2$ on edge one and $k_e+1$ elsewhere. Their sum is $93/2$. The replay checks all edge and triangle inequalities, then uses [the tetrahedron recursion](../../../../five-d-cs-costello/order-six/k4/period.md) on 24,896 distinct indices. Its $\pi,\pi^3$ multiply the $\pi$ from the share integral. Dividing by $(4\pi)^2$ gives the two recorded channels.

~~~sh
python3 -IB interval_k4.py | cmp - interval_k4.log
~~~
