# A single cubic Moyal insertion on graphs 0–10

Use the [soft family](soft_core.md) and the [first variation](projections.md) before the factor $(384/\pi)^2$. The 44 choices of graph and soft slot from [graphs 0–10](../../../../../deepen/o3/higher_orders/four-loop-graphs.json) contribute
$$
 \begin{aligned}
 {}[\tau^3]D\mathcal O_4(x)[x^3]\big|_{\mathrm{graphs}\ 0,\ldots,10}
 &=A\pi^2+B\pi^4<0,\\
 A&=\frac{96273152817844617564422304113}{111567744073575219928282785028828800000000},\\
 B&=-\frac{124594946916134752729813}{1204076936456824639299740762112000000}.
 \end{aligned}
$$
All graph automorphisms are included. Graphs 0–2 give
$$
 \frac{163698366721135297}{745480362206445308124842160000000}\pi^2 .
$$
The [series-parallel](marked_sp.log) and [tetrahedral](marked_k4.log) receipts separate the individual graphs. In graph order $0,\ldots,10$, the integrated marked coefficients have signs
$$
 (+,+,-,-,-,+,+,-,-,+,-).
$$
These agree term by term with the [unmarked first three](soft_sp.log) and [unmarked next eight](soft_k4.log), although the $\pi^4$ coefficient of the subtotal changes from positive to negative. In the [soft equation](projections.md#the-remaining-two-coordinates) this contributes $384^2(A+B\pi^2)$ to $[\tau^3]K_7$. Graphs 11–49 are outside this subtotal.

## Soft power and marked sites

At the ten original vertices let $z_v$ be the incoming area, $U$ the cycle determinant and $Z_v=Uz_v$. The marked product is
$$
 \left(\prod_{v\in\Gamma_i}z_v\right)
 \sum_{\substack{v\in\Gamma_i\\\mathrm{vertex\ sites}}} z_v^2
 =U^{-12}\left(\prod_{v\in\Gamma_i}Z_v\right)
 \sum_{\substack{v\in\Gamma_i\\\mathrm{vertex\ sites}}} Z_v^2 .
$$
Marking the soft vertex contributes zero through cubic order. Its own area then supplies three soft powers and the bare density supplies at least one. In the [two-arm chart](soft_core.md#three-complete-integrals) the bare density already supplies two. At soft slot $j$ the only change to the unmarked cubic integrand is multiplication by
$$
 \sum_{\substack{v\in\Gamma_i,\ v\ne6+j\\\mathrm{vertex\ sites}}}z_v(0)^2 .
$$
The determinant power under a permutation of the three hard labels increases from fourteen to sixteen. The signed velocity sum stays $(6,12)$.

## Tetrahedral graphs

Use $A,X,V,B,H,K,d$ locally as in the [tetrahedral chart](soft_k4.md#the-ten-areas-and-the-soft-extraction), with $Z_v$ now scaled by that chart's reduced determinant. Split the sum of squares between the four inner sites $4,3,8,9$ and the six outer sites. The inner factor, including the insertion when it lies there, has degree $N=6$ in $X,V,B$ for the first choice and $N=4$ for the second. The accompanying outer polynomial $E$ is $A$ times the six scaled outer areas, with the sum of their squares included for $N=4$. Thus $E_j=[d^j]E$ uses the product rule also on the insertion.

For an outer soft input $[d^0]A=[d]A=0$. Take $[d^2]A$, the linear soft area and all other factors at zero. For inner soft input $p=3dQ$, the bracket $[p,q]=-3dQ^2$ leaves a quadratic coefficient. Here $Q^2$ is the second component of the soft velocity. Write $X=dX_1$, $V=V_0+dV_1$, $B=dB_1$. The inner polynomial has no $V^N$ term. For monomial powers $x,z\ge0$ with $1\le x+z\le N$,
$$
 [d^2]\big(E X^xV^{N-x-z}B^z\big)
 =V_0^{N-2}X_1^xB_1^z
 \begin{cases}
 E_1V_0+(N-1)E_0V_1 & x+z=1,\\
 E_0 & x+z=2,\\
 0 & x+z>2 .
 \end{cases}
$$
For the other inner slot exchange $X,V$ and $H,K$, and negate $B$. For the remaining quadratic $f$ the cyclic velocity sum is
$$
 \sum_{\substack{Q\in\{(-2,-1),(1,-1),(1,2)\}\\\mathrm{cyclic\ hard\ orders}}}
 (-3Q^2) f(Q)=9 f(1,-1)-27 f(0,1).
$$
Keep the overall $2/(27\cdot4|\operatorname{Aut}\Gamma_i|)$ with positive sign for odd graphs and negative for even graphs. An outer slot $j=2,3$ in $(p,q,r,s)$ also has sign $(-1)^j$.

Integrate the [seven shape coordinates](soft_k4.md#moments-and-periods) with the same moments. The new pole is $11/2+12=35/2$. The numerator degree in the six core times is $11+12\cdot3=47$. The indices $\alpha_e$ sum to $47+11/2=105/2$. The replay checks $0<\alpha_e<35/2$ and the strict lower bound $35/2$ on each triangle sum before integration. After edge relabeling, 72,430 index tuples remain. The [tetrahedral recursion](../../../../five-d-cs-costello/order-six/k4/period.md) gives the coefficients of $\pi,\pi^3$. The share integral restores a further $\pi$.

## Checks

At the rational points in the two charts, the [thirteen-edge determinant](soft_core.py) gives a bare polynomial of degree at most four in $\tau$. Each of the twelve area factors is affine. Interpolating the full products at $\tau=-8,\ldots,8$ checks the optimized cubic coefficient separately in all 44 slots, using all 24 labelings and ten marked sites per graph. The original time degrees are $9+10\cdot4=49$ without the insertion and $9+12\cdot4=57$ with it.

The [two-arm](marked_sp.py) and [tetrahedral](marked_k4.py) tail integrations are checked against explicit monomial moments. For each half-integral index $5/2,7/2,\ldots,33/2$ occurring on the tetrahedron the replay also checks one period by the independent [three-point position integral](../../../../circuit-general/cores/odd_three_point.py). For the signs use $16\arctan(1/5)-4\arctan(1/239)=\pi$. The alternating series give the lower bound with 24 and 11 terms respectively and the upper bound with 25 and 10 terms.

~~~sh
python3 -IB marked_sp.py | cmp - marked_sp.log
python3 -IB marked_k4.py | cmp - marked_k4.log
~~~
