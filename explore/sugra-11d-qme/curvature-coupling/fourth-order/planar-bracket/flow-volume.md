# Split currents and the analytic scaling limit

For the [reduced cubic](all-orders.md) put $C=177\cdot 2^{15}$. Then
$$
 \boxed{\displaystyle
 \left|[d^{k-3j}V^j]c_k\right|
 \le \frac{6^k C^j}{(2k+1-2j)!}\qquad(0\le 3j\le k).}          \tag{1}
$$
The estimate allows absolute values in the soft recursion, including inside the graph sums and length integrals. On the normal families of the [planar profile](planar-rank.md), the limits are locally uniform in the stated complex disks,
$$
\begin{aligned}
 \lim_{k\to\infty}\frac{c_k(1,9t^2/k^2)}{c_k(1,0)}
 &=A(2t),& 36C|t|^2&<1,\\
 \lim_{x\to+\infty}
 \frac{F(x)\big|_{V=9t^2/x^2}}{\sinh(ax)/a}
 &=A(\sqrt{6s}\,t/d),&9C|t|^2&<|d|^3,\qquad a=\sqrt{6sd}>0.
\end{aligned}                                                \tag{2}
$$
The disks here are the first estimate. The [sum over directed trees](chord-count.md) and [positive majorant](analytic-profile.md) extend both limits to every compact set of complex $t$, and the [oscillatory estimate](complex-profile.md) includes nonreal $x$.

The second formula assumes real $s,d$ with $sd>0$. The profile is even so the square-root choice in its argument is immaterial.

## A joint volume estimate

At $L=2r>0$ loops let $D(\tau)$ be the [bare projective density](convergence.md#number-of-graphs-and-size-of-the-heat-kernel) on the four waves
$$
 (-2\tau,-\tau),\quad(1,0),\quad(0,1),\quad(2\tau-1,\tau-1)
 \qquad(0<\tau<1/2).
$$
For every graph we have
$$
 \boxed{\displaystyle
 \int |D(\tau)|\le\pi^r\,\frac{2\cdot576^r}{(2r)!}.}          \tag{3}
$$
Indeed the [Gaussian section argument](../../../../five-d-cs-costello/order-six/logarithmic/count.md#a-signed-determinant-as-a-zero-count) bounds the integral by $\pi^r$ times the volume of the joint image in the two sets of fundamental chord coordinates. A bridge gives zero density. Otherwise a zero first-coordinate current on any specified edge cuts out an affine hyperplane of chord space, since that edge belongs to a cycle. Their union has zero **joint chord volume**. The regular-root count in the Gaussian bound integrates over that volume, so we may omit it even if some exceptional lengths have zero flow on an edge.

Orient every edge by its positive first-coordinate flow. The electrical potential strictly decreases, so this is an acyclic orientation. There is one source at slot $1$. There are one or two terminal vertices, precisely the sinks with no outgoing edges, among slots $0,3$. A vertex at a demand slot with one outgoing edge passes on its incoming flow minus the prescribed demand. Slot $2$ has zero first-coordinate source, and its two internal edges carry one incoming and one outgoing current. A split has two outgoing edges and either one incoming edge or the external source. Every other nonterminal vertex has one outgoing edge. With $p$ terminals, summing outdegrees gives $L+p-1$ splits.

For each split pick one outgoing edge. In topological order its current can be specified freely, determining the other by conservation. With one terminal the final conservation equation is automatic. With two terminals omit one split as follows. Take the last vertex from which both terminals are reachable. It must split, with each outgoing branch reaching a different single terminal. After this split every vertex reaches just one terminal. Summing conservation on the later vertices reaching the first terminal determines one outgoing flow of the omitted split with coefficient $1$. All other currents entering this sum come from earlier vertices and the prescribed sources. This argument applies to both scalar coordinates, including the signed second flow.

The $L$ remaining outgoing-edge choices are thus affine coordinates on the conserved flows in each component. Their Jacobian relative to fundamental chord coordinates has absolute value one. Both linear changes preserve integral circulations, by the unit-coefficient construction and the fundamental cycle basis.

At a free split write $(X,Y)$ for the incoming current and $(u,v)$ for the selected outgoing current. At the source take $(X,Y)=(1,0)$. We have $X>0$. Use the two coordinates
$$
 \frac{u}{X}\in(0,1),\qquad Xv-Yu .
$$
The second is the vertex area up to sign. In topological order the diagonal Jacobian blocks are
$$
 \begin{pmatrix}1/X&0\\-Y&X\end{pmatrix}.
$$
Each determinant is one, and the map is injective by successive recovery of the currents. This cancels even arbitrarily small incoming flows.

Write $z_i$ for all the vertex areas. In the [joint spanning-tree average](edge-support.md#three-currents-and-one-tree-vertex) each tree contributes only at its two branching vertices. Their areas up to signs are exterior pair determinants for one of the partitions $01|23$, $02|13$, $03|12$. The sums of their absolute values are $1-\tau,1+\tau,1+\tau$. Thus
$$
 \sum_{\mathrm{vertices}\ i}|z_i|\le 1+\tau\le3/2 .
$$
For each orientation the image lies in the product of a unit cube and a ball $\sum |z_i|\le3/2$ on the $L$ free splits. Its volume is at most $3^L/L!$. There are at most $2^{3L+1}$ orientations, proving (3). By the [polynomial interpolation and Markov estimates](convergence.md#number-of-graphs-and-size-of-the-heat-kernel), (3) times $32^r$ bounds the absolute integral of each of $[\tau]D$ and $[\tau^2]D$.

## The shifted factorial

At $\tau=0$ write $b_i=|z_i(0)|$ on the nonsoft vertices, and use a prime for the soft derivative. The same tree calculation gives
$$
 \sum_{\mathrm{nonsoft}\ i} b_i\le1,\qquad
 \sum_{\mathrm{vertices}\ i}|z'_i|\le3,\qquad
 |z'_{\rm soft}|\le2,\qquad
 |z'_{\rm soft}|\sum_{\mathrm{nonsoft}\ i}|z'_i|\le9/4 .
$$
For the last inequality use $u(3-u)\le9/4$.

In [the recursion](all-orders.md#recursion) let $m=2k+1-2j$. Use induction on $k$, with the exact Moyal term at $j=0$. The loop pair count $r$ ranges from $1$ to $j$. The soft vertex contributes only its linear term. On the $4r+1$ remaining vertices use curvature orders $k_i$ and powers $j_i$ of $V$, and write $n_i=k_i-j_i$. Then
$$
 \sum_{\mathrm{nonsoft}\ i}j_i=j-r,\qquad
 \sum_{\mathrm{nonsoft}\ i}n_i=k-j-2r,\qquad n_i\ge2j_i .
$$
After taking out $6^{k-3r}C^{j-r}$ the induction bound on an undifferentiated vertex is
$$
 b_i^{2j_i}\frac{b_i^{2n_i+1}}{(2n_i+1)!}.
$$
Differentiation replaces the fraction by at most
$$
 |z'_i|\frac{2k_i+1}{2n_i+1}\frac{b_i^{2n_i}}{(2n_i)!}
 \le \frac32 |z'_i|\frac{b_i^{2n_i}}{(2n_i)!}.
$$
Now enlarge the two allocations independently by dropping $n_i\ge2j_i$. The sum of the products of $b_i^{2j_i}$ is at most $(\sum b_i^2)^{j-r}\le1$. The remaining factorial products sum to at most $1/m!$ by the multinomial theorem, since the total exponent is $m$. With a specified derivative the bound is $1/(m-1)!$ before $3|z'_i|/2$.

The [graph count](convergence.md#number-of-graphs-and-size-of-the-heat-kernel) is at most $59^r(2r)!$ with automorphism divisors. It cancels the factorial in (3). Put
$$
 B=\frac{384\cdot 59\cdot32\cdot576}{6^3}=59\cdot 2^{15}.
$$
Multiplying the recursion by $m!/6^k$ bounds $2k(2k+1)m!|[d^{k-3j}V^j]c_k|/6^k$ by
$$
 m(m-1)C^j+
 2\left(2+\frac{27m}{8}\right)
 \sum_{\substack{1\le r\le j\\\mathrm{loop\ pairs}}}B^r C^{j-r}.
$$
Since $C=3B$, the sum is at most $C^j/2$. For $j\ge1$,
$$
 2+\frac{27m}{8}\le4m+2\le 2j(2m+2j-1)
 =2k(2k+1)-m(m-1).
$$
This proves (1). In particular $m\ge4k/3$, so $(2k+1-2j)!\ge(k!)^{4/3}$ by log convexity of the gamma function.

## Passing to the profile

For $k\ge3j>0$, the absolute order-$j$ term in the first ratio in (2) is bounded by
$$
 (9C|t|^2)^j\,\frac{(2k+1)!}{(2k+1-2j)!\,k^{2j}}
 \le \frac76(36C|t|^2)^j .
$$
Only the first factor of the falling factorial exceeds $2k$.

For the second ratio, multiply (1) by $|s|^k|d|^{k-3j} (9|t|^2)^j x^{2k+1-2j}$ and sum over $k\ge3j$. Shifting to $k-j$ bounds that slice before division by
$$
 \left(\frac{9C|t|^2}{|d|^3}\right)^j
 \frac{\sinh(ax)}{a}.
$$
Both geometric majorants are locally summable in the disks in (2). The [coefficientwise limits](planar-rank.md) identify the two holomorphic limits, including every fixed derivative in $t$.

## Replay

The [exact chart test](flow_volume.py) orients each of the two currents at $\tau=2/7$ on all 50 four-loop and 4,420 six-loop archived graphs. It checks the search order, weighted cut bound, determinant of the complementary incidence minor, and the areas and derivatives. The [log](flow_volume.log) distinguishes one and two terminals. It also checks the integer inequalities of the [area-moment induction](area-concentration.md) through 100 orders. These finite tests supplement the proof.

~~~sh
python3 -IB flow_volume.py | cmp - flow_volume.log
~~~
