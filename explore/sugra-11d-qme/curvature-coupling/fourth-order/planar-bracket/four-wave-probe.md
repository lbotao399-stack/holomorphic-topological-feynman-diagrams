# A six-loop sign from four real momentum configurations

In the [normalized rank-one five-dimensional interaction](triality.md), the signed combination below has zero two- and four-loop response at large area. The first nonzero coefficient is negative for real five-dimensional parameters. It would be positive with all lower insertions kept and only the bare six-loop soft term omitted. The test uses the binary Jacobiator, which can be evaluated from the cubic alone.

## Four balanced waves

Use the [scalar bracket](all-orders.md#the-scalar-equation) $F$, with $s=\lambda g$, $d=-\operatorname{tr}M^2/2$, $V=(\operatorname{tr}M^3)^2$ and $a=\sqrt{6sd}>0$. Let $X,Y,Z>0$ be the gaps in $(y,z,x,0)=(X+Y+Z,Y+Z,Z,0)$. At area scale $R>0$ take the momenta
$$
 \sqrt R(1,0),\qquad \sqrt R(0,x),\qquad
 \sqrt R(-y/x,-z),\qquad \sqrt R(y/x-1,z-x).
$$
The first three pair determinants in cyclic order are $Rx,Ry,Rz$. Put
$$
 L=X+2Y+Z,\qquad p=Y(X+Y+Z),\qquad q=(X+Y)(Y+Z),\qquad q-p=XZ .
$$
Use the [profile variable](packet-probe.md) $v$ at fixed $\sigma_2=24sd$,
$$
 v=\frac{sVR^2}{6d^2}=-\frac{\sigma_3^2 R^2}{16\sigma_2^2},
 \qquad \sigma_3^2=-1536s^3V .
$$
Write $\mathcal J$ for the cyclic left-nested bracket multiplier. Its normalized value on these waves is
$$
 \begin{aligned}
 \frac{4a^2 e^{-aRL}}{XZ}\mathcal J
 =\frac{4a^2 e^{-aRL}}{XZ}\big[&
 F(RX) F(RZ)+F(R(X+Y+Z)) F(RY)\\
 &-F(R(X+Y))F(R(Y+Z))\big].
 \end{aligned}                                                  \tag{1}
$$
For each fixed shape denote the large-$R$ limit of (1) by $H_{X,Y,Z}(v)$. This is a ratio to a positive kinematic factor and has a well-defined sign on real data.

Take the [planar matrix profile](planar-rank.md) $A$ with
$$
 A(2u)=1-L_1u^2+L_2u^4-L_3u^6\pmod {u^8},
 \qquad L_1=\frac1{10},\qquad
 L_2=\frac{383723}{1701000}-\frac{130727\pi^2}{5806080}.
$$
For $u^2=v$ the [analytic limit](complex-profile.md) gives
$$
 H_{X,Y,Z}(v)=
 \frac{ A(2u(X+Y+Z))A(2uY)
       -A(2u(X+Y))A(2u(Y+Z))}{XZ}.                             \tag{2}
$$
Indeed the first product in (1) loses $2Y$ in the sum of areas. Each factor in the other two products has its positive exponential cancelled. Convergence is locally uniform in complex $v$, including the derivatives, since all factors are even in $u$.

## The sign and the lower-loop subtraction

Multiplication in (2) gives
$$
 \begin{aligned}
 [v]H&=-2L_1,\\
 [v^2]H&=4L_2L^2-(2L_2+L_1^2)(p+q),\\
 [v^3]H&=-L_3\big(6L^4-9L^2(p+q)+2(p^2+pq+q^2)\big)\\
 &\quad+L_1L_2\big(L^2(p+q)-2(p^2+pq+q^2)\big).
 \end{aligned}                                                   \tag{3}
$$
For example two numbers with sum $L$ and product $p$ have sum of sixth powers $L^6-6L^4p+9L^2p^2-2p^3$. Their mixed fourth and second powers sum to $p^2(L^2-2p)$. Subtract the same expressions with $q$ and divide by $q-p$.

| Gaps $(X,Y,Z)$ | Sign | $XZ$ | $L^2$ | $p+q$ | Factor of $-L_3$ | Factor of $L_1L_2$ |
|---|---:|---:|---:|---:|---:|---:|
| $(1,3,1)$ | $+$ | 1 | 64 | 31 | 8162 | 542 |
| $(2,1,3)$ | $+$ | 6 | 49 | 18 | 6972 | 378 |
| $(1,2,2)$ | $-$ | 2 | 49 | 22 | 5432 | 350 |
| $(1,2,3)$ | $-$ | 3 | 64 | 27 | 10122 | 630 |
| Signed sum | | | 0 | 0 | $-420$ | $-60$ |

Thus the exact first term is
$$
 \boxed{\displaystyle
 H_{1,3,1}+H_{2,1,3}-H_{1,2,2}-H_{1,2,3}
 =60(7L_3-L_1L_2)v^3\pmod{v^4}.}                              \tag{4}
$$
At degree two the cancellation works separately on the two- and four-loop graphs by the [saturated theta calculation](ray-theta.md). No value of $L_2$ is needed to set the weights.

In the [soft equation](edge-six.md#which-terms-enter) let $K$ include all lower-loop insertions at six loops. With $E_{2r}$ the [soft moments](edge-four.md#the-bulk-soft-integral), $S_j$ the sum of the $j$th powers of the nonsoft areas and $S_{22}$ the sum of products of squares over distinct unordered pairs,
$$
 3K=L_2 E_2(S_4)+L_1^2 E_2(S_{22})-4L_1 E_4(S_2),\qquad
 L_3=K+\frac{16}{3}E_6(1).
$$
The [six-loop bounds](edge-six.md) and the [exact calculation](four_wave_probe.log) yield
$$
 \begin{aligned}
 -1700280591975&<10^{15}\,60(7K-L_1L_2)<-1700280591974,\\
 135819404045&<10^{15}\,60(7L_3-L_1L_2)<14389953299483.
 \end{aligned}                                                  \tag{5}
$$
The bare six-loop shift in (4) is **$2240 E_6(1)$**. This isolates a sign that cannot be obtained with corrected lower-loop vertices alone. The decomposition uses the bare soft contact that determines the cubic. It does not identify the full four-wave six-loop contact with its soft value.

For the real five-dimensional family take $\sigma_3^2=\sigma_2^2 t^2/R^2$ at fixed $\sigma_2>0$. The [real parameters](triality.md) exist for large $R$ since $0\le \sigma_3^2/\sigma_2^3<4/27$. Indeed the squared ratio of $\epsilon_1$ to $\sqrt{\sigma_2}$ can be chosen between zero and $1/3$ by solving $(\epsilon_1^2/\sigma_2)(1-\epsilon_1^2/\sigma_2)^2=\sigma_3^2/\sigma_2^3$. Then $e^2=\sigma_2-\epsilon_1^2$. Now $v=-t^2/16$, and the coefficient of $t^6$ multiplied by $10^{15}$ is in
$$
 (-3513172193,-33159034)
 \qquad\text{instead of}\qquad (415107566,415107567)
 \quad\text{with }E_6(1)\text{ omitted}.
$$
The same limiting coefficient occurs at fixed real $e\ne0$ and $\epsilon_1=t/R$, since the change in $aR$ tends to zero. On the real normal family $s,d>0$ with $\det M=t/R$ one has $v=3st^2/(2d^2)$, so the full sixth coefficient is positive.

## Exact cancellation at large finite area

The integer signs in (4) concern the limit. At finite $R$ take three rows on the four configurations. Use $[v]$ and $[v^2]$ of (1), and $[v^2]$ of the two-loop term with the same prefactor. The rows converge to the evaluations of
$$
 -2L_1,\quad 4L_2L^2-(2L_2+L_1^2)(p+q),\quad
 -\frac{19}{2268}L^2+\frac{169}{12600}(p+q).
$$
The first three columns of the evaluation matrix of $1,L^2,p+q$ have determinant $-60$. The determinant of the last two linear forms on $L^2,p+q$ is
$$
 \frac{169}{12600}4L_2-\frac{19}{2268}(2L_2+L_1^2)>0 .
$$
Thus for every sufficiently large finite $R$ there is a unique null vector with fourth entry $-1$. It converges to $(1,1,-1,-1)$. At that $R$ use its entries as weights on (1). The first two degrees cancel **exactly**, including each geometric term at degree two by the master equation. The remaining degree-three coefficient has the sign of (5) for all sufficiently large $R$. The weights only use responses through four loops. By compact convergence after division by $v^3$, the same sign holds for the weighted observable divided by $v^3$ throughout a fixed real neighborhood of zero once $R$ is sufficiently large.

## A change of sign with momentum scale

Equation (3) gives $[v^2]H\ge(3L_2-L_1^2/2)L^2>0$ at every strict shape. The [dressed two-loop term](ray-theta.md) and the bare four-loop term are both strictly negative in this limit. At small $R$ the largest to middle squared pair-sum ratio of the [real shape test](real-channels.md#all-real-shapes) is $L^2/(X+Z)^2$, and the smallest to middle ratio is $(X-Z)^2/(X+Z)^2$. Here $\Delta>0$. For example $(X,Y,Z)=(1,2,1)$ gives ratios $9,0$. At small $R$ the $v^2$ tree coefficient is strictly negative and the two-loop one strictly positive. Each therefore has a zero at a finite positive scale by continuity. This does not assert uniqueness or coincidence of the two scales.

One may measure this sign change without taking Taylor derivatives. At fixed $\sigma_2>0$ take each normalized response at $2\sigma_3^2$ minus twice its value at $\sigma_3^2$ plus the value at zero. At two fixed scales of opposite coefficient signs this difference has those same signs for all sufficiently small positive $\sigma_3^2$. Thus the exact finite difference also has a positive-scale zero for real five-dimensional parameters.

## Replay

The [script](four_wave_probe.py) multiplies the two products on generic gaps and evaluates the integer shape moments. For the bounds it uses the alternating series for $16\arctan(1/5)-4\arctan(1/239)$ with $(32,13)$ and $(33,12)$ terms and the two endpoints of the rational enclosure of $L_3$.

~~~sh
python3 -IB four_wave_probe.py | cmp - four_wave_probe.log
python3 -IB ray_theta.py | cmp - ray_theta.log
~~~
