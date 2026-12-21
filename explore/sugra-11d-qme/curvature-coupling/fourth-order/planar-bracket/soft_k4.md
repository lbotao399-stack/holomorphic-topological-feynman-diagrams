# The eight tetrahedral terms of the cubic soft coefficient

Use the [soft momentum family and normalization](soft_core.md) before $(384Vs^3/\pi)^2$. Graphs 3–10 of the [four-loop census](../../../../../deepen/o3/higher_orders/four-loop-graphs.json), with their automorphism factors, contribute
$$
 -\frac{8124787185105274104943}{467964612978957874642262400000000}\pi^2
 +\frac{5478441360177767}{3284284445253169053696000000}\pi^4.
$$
Adding graphs 0–2 gives
$$
 -\frac{477892413178422802559}{27527330175232816155427200000000}\pi^2
 +\frac{5478441360177767}{3284284445253169053696000000}\pi^4<0 .
$$
The sign follows by replacing $\pi^2$ by $10$ after division by $\pi^2$. The [individual values](soft_k4.log) use 34,501 distinct scalar periods. Graphs 9 and 10 each contribute in both channels although their bare four-point kernels vanish. Graphs 11–49 remain outside this subtotal.

## Resistance chart

Use the tetrahedron in edge order $01,02,05,12,15,25$, numbered from zero, with times $T_0,\ldots,T_5$. The path $0\to4\to3\to2$ replaces $02$. Write $x,\ell,1-x-\ell$ for the fractions of $T_1$ on the effective parallel pair, the outgoing lead and the incoming lead, all positive. For $0<u<1$ the two parallel resistances are $T_1x/u,T_1x/(1-u)$. Write $p,q$ for the inputs in that layer, with tail fractions $m,n$ measured toward vertex 3. The inputs $r,s$ have tail fractions $a,b$ on the outer edges below. The first column uses the original graph numbers.

| Graphs | Outer edges | Automorphisms |
|---|---|---|
| 3, 4 | $0,3$ | $2,4$ |
| 5, 6 | $0,4$ | $1,2$ |
| 7, 8 | $0,5$ | $2,4$ |
| 9, 10 | $4,4$ | $4,8$ |

On the odd graphs both inner sources lie on the second path with $1>m>n>0$. On the even graphs the sources lie on separate paths. Only graphs 9 and 10 require $1>a>b>0$. Unordered tail fractions range independently from zero to one.

Define $H=\ell+xm$, $K=\ell+xn$. For an edge $e$ let $O_e$ be the offset in the time-weighted mean current. Its contributions are $Hp+Kq$ on $02$ and $ar,bs$ on the two indicated edges, added if they coincide. Write $c_e$ for the row of fundamental cycle coefficients in chord order $12,15,25$, and $C$ for the matrix of those rows. With the tree $01,02,05$ put
$$
 G=C^{\mathsf T}\operatorname{diag}(T)C,\qquad U=\det G .
$$
If $y^0$ is the particular starting flow with zero chord currents, the [weighted Kirchhoff solution](../../../../../deepen/o3/higher_orders/four_loop_reduction/) gives
$$
 \bar y=(1-CG^{-1}C^{\mathsf T}\operatorname{diag}(T))(y^0+O),
 \qquad y=\bar y-O.
$$
Here $y$ gives the starting currents and $\bar y$ the means.

## Bare coefficient

The remaining nine coordinates after taking the inner pair are $T_0,\ldots,T_4,H,K,a,b$, with $T_5$ the projective pivot. In these coordinates put
$$
 \begin{aligned}
 \Omega &= dG\,G^{-1}\wedge dG,\\
 \rho &=(H-K)(c_1\,dT_1-T_1c_1G^{-1}dG)+T_1c_1(dH-dK),\\
 \Psi^\mu&=\sum_{\substack{0\le e\le5\\\mathrm{edges}}}
 c_e\big(\bar y_e^\mu\,dT_e+T_e\,dO_e^\mu\big),
 \qquad \mu=1,2 .
 \end{aligned}
$$
The superscript selects a planar coordinate. Write $\Psi^\mu_0,\Psi^\mu_1,\Psi^\mu_2$ in chord order and let $\Psi$ be the exterior product of the six entries in coordinate-major order. With the brackets below taking the coefficient of the ordered nine-form, set
$$
 A=\frac{U^3}{T_5}
 [dT_0\cdots dT_4\,dH\,dK\,da\,db]
 \left(\sum_{\substack{(i,j,k)=(0,1,2)\\\mathrm{and\ cyclic}}}
 \rho_i\wedge\Omega_{jk}\wedge\Psi\right) .
$$

Indeed the [one-layer shear](../../../../five-d-cs-costello/order-six/k4/local.md) separates the metric into $h=T_1x/(u(1-u))$ and $G$. The Pfaffian pairs the layer with one chord, leaving $\Omega$ on the other two. Its mixed entry after extracting $h$ is
$$
 du\wedge\left(c_1\,d\log(T_1x)-c_1G^{-1}dG\right).
$$
The two layer rows give $[p,q]\,dm\wedge dn$ times $u^2$ or $-u(1-u)$, respectively, where $[p,q]$ is the planar determinant. With $m,n$ fixed, $H-K=x(m-n)$ and $dH\wedge dK=(m-n)dx\wedge d\ell$. Thus the factor $h(m-n)$ times the mixed bracket is $\rho/(u(1-u))$. This polynomial identity also covers $m=n$ after taking the coefficient. The six core current differentials supply $U^{-2}$, the Pfaffian and Gaussian normalization give $1/(4\sqrt{hU})$ before the extracted $h$, and the projective pivot supplies $1/T_5$.

The edge ordering contributes an additional minus sign on even graphs. The only undetermined sign after the change of frame is constant on the positive chart. [Direct comparison](soft_k4.py) fixes it on each graph at the nonzero test point below. Hence, with positive projective volume in $T$ and ordinary measure on the seven shape coordinates, the bare density is
$$
 \frac{[p,q] A}{4U^{11/2}\sqrt{T_1 x u(1-u)}}
 \begin{cases}
 u^2 &\text{odd graph},\\
 u(1-u)&\text{even graph}.
 \end{cases} \tag{1}
$$
The replay clears $U$ in the five time columns and once in each of $\rho,\Omega$. It checks exact division of the resulting polynomial by $T_5 U^4$ to obtain $A$.

## The ten areas and the soft extraction

Order the flags at every vertex by edge number with the external flag last. In the [planar sign convention](reduction.md) the shuffle sign is $-1$ on all eight graphs. The order of the input slots at vertices $6,7,8,9$ is $(r,s,q,p)$ on odd graphs and $(r,s,p,q)$ on even graphs. Thus the shuffle times the permutation from $(p,q,r,s)$ is $+1$ on odd graphs and $-1$ on even graphs.

For the current $Y=y_1$ entering the pair, the current on the first path starts at $u(Y+mp+nq)$ on odd graphs and $u(Y+mp+nq)-mp$ on even graphs, by equal voltage drops. The other path carries the difference from $Y$. Put
$$
 X=U[Y,p],\qquad V=U[Y,q],\qquad B=U[p,q].
$$
In order $4,3,8,9$, the four areas multiplied by $U$ are
$$
 \begin{array}{c|l|l}
 &\text{odd}&\text{even}\\ \hline
 4&-u(mX+nV)&(1-u)mX-unV\\
 3&u((1-m)X+(1-n)V+(m-n)B)
 &-(1-u)(1-m)X+u(1-n)V\\
 &&\quad +(1-(1-u)m-un)B\\
 8&(1-u)V+(1-um)B&u(X-nB)\\
 9&(1-u)X+unB&(1-u)(V+mB).
 \end{array}
$$
At either outer mark with incoming current $y$ and source $r$ the area is $-[y,r]$, and the next current is $y+r$. Take the determinant of the first two incoming flags at each remaining vertex. The ten areas together raise the pole in (1) to $31/2$.

For a fixed soft slot $j=0,1,2,3$ in $(p,q,r,s)$ place $3dQ$ there and put $(1,0),(0,1),(-1,-1)$ in order in the remaining slots, subtracting $dQ$ from each. Denote the product of the numerator of (1), including its share polynomial, and the ten scaled areas by $F_j(d,Q)$. The alternating cubic numerator, before the graph sign and the divisor $4|\operatorname{Aut}\Gamma|$, is
$$
 \frac{2}{27}\sum_{\substack{0\le j\le3\\\mathrm{soft\ slots}}}
 (-1)^j\sum_{\substack{Q\in\{(-2,-1),(1,-1),(1,2)\}\\
 \mathrm{cyclic\ hard\ orders}}}[d^3]F_j(d,Q).
$$
To see this, center the three hard momenta by adding one third of the soft momentum. The linear map taking the standard triple to this centered triple is the identity at $\tau=0$. Its determinant occurs to power fourteen. The six hard orders then act on the pulled-back soft velocity by the symmetries of the standard triple. Their even orbit is the displayed set, the odd orbit its negative. For every velocity the alternating quadratic vanishes since the symmetric square of the two-dimensional permutation representation on the centered plane has no sign summand. Indeed a quadratic alternating under all three transpositions vanishes on the three reflection lines. Lower powers vanish by the soft split column and soft area. Thus the derivative of the centering map cannot enter the cubic coefficient, and $d=\tau/3$ gives the divisor 27.

For an outer soft slot the replay checks $[d^0]A=[d]A=0$ as polynomials at each required velocity, so only $[d^2]A$ and the linear soft area enter. For an inner soft slot exchange $p,q$ together with $H,K$ to move the soft input to slot zero. In $A$ the sign of $\rho$ cancels the column transposition. The bracket sign cancels the soft-slot sign. The remaining exchange acts on the inner weight by $(X,V,B,H,K)\mapsto(V,X,-B,K,H)$.

In slot zero write $Q=(Q^1,Q^2)$ in the displayed planar coordinates. The factor $[p,q]=-3dQ^2$ leaves a quadratic in $Q$ after extracting the cubic. For every such homogeneous quadratic $f$,
$$
 \sum_{\substack{Q\in\{(-2,-1),(1,-1),(1,2)\}\\
 \mathrm{cyclic\ hard\ orders}}}
 (-3Q^2) f(Q)
 =9 f(1,-1)-27 f(0,1).
$$
The replay uses this identity before multiplying the final vertex factors.

## Moments and periods

Integrate $u^j$ against $du/(\pi\sqrt{u(1-u)})$ by $\binom{2j}{j}/4^j$. For $H^iK^j$ expand $(\ell+xm)^i(\ell+xn)^j$. The remaining moments of $x^h\ell^k$ and $m^h n^k$ are
$$
 \int_{\substack{x,\ell>0\\x+\ell<1}}
 x^{h-1/2}\ell^k\,dx\,d\ell
 =\frac{\Gamma(h+1/2)\Gamma(k+1)}{\Gamma(h+k+5/2)},
 \qquad
 \int m^hn^k\,dm\,dn=
 \begin{cases}
 1/((k+1)(h+k+2))&m>n,\\
 1/((k+1)(h+1))&\text{independent}.
 \end{cases}
$$
Use the same ordered or independent moments for $a,b$. At fixed $a,b,T$ the quantity $X$ is affine in $K$ alone and $V$ is affine in $H$ with the opposite slope. This follows immediately from the weighted Kirchhoff solution, since the offset $Hp+Kq$ enters $Y$ through one scalar multiplier. It allows the moment integrals before expanding all ten area products.

The numerator after these integrations has degree $11+10\cdot3=41$ in $T$. Each monomial with powers $k_0,\ldots,k_5$ has indices $k_e+1$ except for $k_1+1/2$ on $02$. They sum to $93/2$. The replay tests all six indices strictly between zero and $31/2$ and every triangle sum strictly above $31/2$ before applying the [tetrahedron recursion](../../../../five-d-cs-costello/order-six/k4/period.md). Its two outputs multiply $\pi,\pi^3$. The share integral restores the other $\pi$.

## Independent checks

At $T=(14,21,35,49,77,91)$ and $(x,\ell,u,m,n,a,b)=(1/4,1/6,2/5,7/9,1/4,4/7,2/7)$ the replay compares the bare density and all ten individual areas with the thirteen-edge currents. It also replaces every integration functional by evaluation at that point and compares the full optimized cubic numerator with [all 24 assignments on the original graph](soft_core.py). Dropping all vertex factors and returning the pole to $11/2$ reproduces every [integrated bare kernel](../../../../../deepen/o3/higher_orders/four_loop_reduction/four_point.py) in this family at $(p,q,r,s)=((2,1),(1,4),(-2,3),(-1,-8))$.

~~~sh
python3 -IB soft_k4.py | cmp - soft_k4.log
~~~
