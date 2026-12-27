# The large-area response of the bulk and the M2 line

Use the [five-dimensional parameters](triality.md) $e^2=-\epsilon_2\epsilon_3$ and $\epsilon_1=\delta/(4\pi^2)$, with $\sigma_2=e^2+\epsilon_1^2$ and $\sigma_3=-e^2\epsilon_1$. For determinant $z=[p,q]$ the classical multiplier of the normalized cubic $J(z)/e$ is $m_e(z)=2\sinh(ez/2)/e$. Extract the coefficient of $\epsilon_1^2$ at fixed $e$ and take real $e,z$. Then
$$
 \boxed{\begin{aligned}
 \lim_{e\to0}\lim_{z\to+\infty}
 \frac{[\epsilon_1^2]\,J(z)/e}{z^2 m_e(z)}&=\frac1{160},\\
 \lim_{z\to+\infty}\lim_{e\to0}
 \frac{[\epsilon_1^2]\,J(z)/e}{z^2 m_e(z)}&=\frac1{24}.
 \end{aligned}}                                                 \tag{1}
$$
The first value contains $1/288$ from the symmetric length-one M2 commutator and $1/360$ from the ordered Wilson correction. Thus omitting the ordered intervals loses **four ninths** of the leading response. The second limit is taken after polynomial cancellation of $e$ in the normalized family. The unnormalized scalar interaction vanishes at $e=0$.

## Two-loop heat kernel

Let $a_k$ be $4^k(2k+1)!$ times the coefficient of $\sigma_2^{k-3}\sigma_3^2 z^{2k+1}$ in $J(z)/e$, zero for $k<3$. By the [normal dictionary](triality.md) and [theta integral](theta.md),
$$
 a_k=-\frac{9(2k+1)!}{6^k}\,b_k,\qquad
 a_k-a_{k-1}=
 \int\sum_{\substack{\epsilon_1=1,\ \epsilon_2,\ldots,\epsilon_5=\pm1\\\mathrm{vertex\ signs}}}
 \left(\prod_{i=1}^5\epsilon_i\right)
 L\left(D_2 Z^{2k-1}+(2k-1)D_1 Z^{2k-2}Z'\right).             \tag{2}
$$
In the sum only, the five signs label the five nonsoft vertices. Here $Z,Z'$ are the signed area sum and its soft variation, $L$ the soft area derivative and $D_1,D_2$ the first two determinant coefficients. The integral includes all hard permutations and soft slots, with the shape $(1,3,3)$ minus $(2,2,3)$ in the theta convention. The prefactor is $9\cdot384/(16\cdot6^3)=1$.

By the [tree inequality](edge-support.md), $|Z|\le1$ and saturation at positive times implies a constant phase. The moments of the constant phases per slot in (2), **before** the shape subtraction, are

| Shape | Soft slots | Signed $LD_2 Z$ | Signed $LD_1 Z'$ |
|---|---:|---:|---:|
| $(1,3,3)$ | 4 | $-1/280$ | $1/40$ |
| $(2,2,3)$, short path | 2 | $-1/140$ | $0$ |
| $(2,2,3)$, long path | 2 | $0$ | $0$ |

For example, in the first slot let $a,b,1-a-b$ be the conductance fractions and $u,v,w,z'$ the four tails in path order. The saturated sign list is $(1,-1,1,1,-1)$. Write
$$
 f=-v^2+v(w+z')+(w^2+z'^2)/2-2wz',
 \qquad g=2v^2-v(w+z')-v+z'.
$$
Summing the six hard permutations gives $12(b^2 f+b g+v-v^2)$ in the last column for the first shape and $12((a^2+2ab)f+a g)$ for the second. Both $f,g$ average to zero. Use $\mathbb E(v-v^2)=1/6$ in the first shape and the overall factors $1/80,1/120$. The constant terms cancel between shapes. Dominated convergence on dividing (2) by $2k-1$, followed by summation, gives
$$
 \lim_{k\to\infty}\frac{a_k-a_{k-1}}{2k-1}
 =\lim_{k\to\infty}\frac{a_k}{k^2}=\frac1{10}.              \tag{3}
$$

## Two and three probes

In the [ordered endpoint formula](endpoint.md) the coefficient before scaling is $B_{k-3}+R_{2,k-3}-R_{3,k-3}$. Each endpoint integral uses five Moyal factors. Opening the sines and choosing the first sign positive gives the signed powers $Z^{2k-1}$ times $1/(16\cdot4^{k-3}(2k-1)!)$. Thus $4^k(2k+1)!/k^2$ leaves a factor tending to $16$. The unit-area phases again obey (3) of the [tree argument](edge-support.md#three-currents-and-one-tree-vertex). Resolve the folded probe root by the trivalent tree of the nested commutator with zero internal lengths, taking the limit from positive lengths. Alternatively the [direct check](large_degree.py) verifies every phase at all corners of its affine domains.

| Shape | Assignments | Saturated moment per assignment |
|---|---:|---:|
| Square $(1,3,2)$ | 2 | $1/480$ |
| Square $(2,2,2)$ | 1 | $0$ |
| Tree $(2,2,1)$, long middle | 4 | $-1/960$ |
| Tree $(2,2,1)$, short middle | 2 | $1/360$ |

The first square uses $\mathrm B(5/2,1/2)\mathrm B(2,3/2)/(48\pi)$, with $\mathrm B$ the beta integral. The other square has a sign-changing vertex area. In the notation of [the tree integral](endpoint.md#the-tree), integrating $c(\pi/2-\phi_i)/(2\pi)$ over the conductance simplex gives $1/30$ for path three, $1/40$ for either other path. The two unit-interval tails and the nested projection give $-1/24$. One sign product survives for a long middle path, two with the opposite sign for the short one. Consequently
$$
 \lim_{k\to\infty}\frac{4^k(2k+1)!}{k^2}
 (B_{k-3},R_{2,k-3},R_{3,k-3})
 =\left(\frac1{18},\frac1{15},\frac1{45}\right).
$$
Indeed $1/10-1/15+1/45=1/18$. The [two-triangle line calculation](line-moments.md) obtains $1/18$ independently of the heat prescription.

## From coefficients to real area

For $X=ez/2$ the ratio in (1) equals
$$
 \frac{1}{4X^2\sinh X}
 \sum_{\substack{k\ge0\\\mathrm{area\ orders}}}
 (k+a_k)\frac{X^{2k+1}}{(2k+1)!}.
$$
The term $k$ differentiates $\sigma_2^k$ at fixed $e$. At $X=0$ only $k=1$ survives in the ratio. Twice applying $(X\partial_X-1)/2$ gives
$$
 \sum_{\substack{k\ge0\\\mathrm{area\ orders}}}
 k^2\frac{X^{2k+1}}{(2k+1)!}
 =\frac{(X^2+1)\sinh X-X\cosh X}{4}.
$$
For $X>0$ these terms are positive. Any finite initial segment divided by $X^2\sinh X$ tends to zero, and (3) bounds the tail between arbitrarily close multiples of the displayed sum. Evenness gives the negative real limit. This proves (1) and both line fractions. The limits concern a fixed perturbative coefficient, with no exchange of a sum over quantum orders and the large-area limit.

The [replay](large_degree.py) reads the original heat and interval kernels. The [log](large_degree.log) lists every surviving phase and both limits.

~~~sh
python3 -IB large_degree.py | cmp - large_degree.log
~~~
