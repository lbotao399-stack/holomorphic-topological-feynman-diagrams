# Absolute convergence of the reduced master equation

In the [scalar reduction](all-orders.md), $x=[p,q]$ is the area of two wave covectors, $s=\lambda g$, $d=-\operatorname{tr}M^2/2$ and $V=(\operatorname{tr}M^3)^2$ are the normal-background parameters. With $R=\max(2|d|,100|V|^{1/3})$ one has
$$
 \boxed{\displaystyle
 \sum_{\substack{0\le j\le k/3\\\mathrm{loop\ orders}}}
 \left|[d^{k-3j}V^j]c_k\right|\,|d|^{k-3j}|V|^j
 \le\frac{R^k}{(k!)^{2/3}}.}                                 \tag{1}
$$
The sum on the left uses the coefficients of the polynomial before substitution. The same bound holds if absolute values are taken before summing the graphs in the soft recursion. The scalar multiplier
$$
 F(x)=\sum_{\substack{k\ge0\\\mathrm{curvature\ orders}}}
          s^k c_k(d,V)x^{2k+1}
$$
is entire in all four variables. Its four-wave master equation converges absolutely and locally uniformly, including the sum over geometric loops and the projective length integrals. In particular the formal equation is an identity of analytic functions. This applies also to the [normalized rank-one 5D cubic](triality.md) $J/e$ after polynomial cancellation.

These estimates concern the reduced symbols on finite momenta. The [crossing estimate](crossing-volume.md) and [four-input bound](wave-packets.md) also give absolute convergence for a class of packets of unbounded momentum support. The unrestricted eleven-dimensional Ward equations are a separate problem.

## Number of graphs and size of the heat kernel

At $2r>0$ loops the [contact](reduction.md) has four labelled bivalent marks and $4r-2$ ordinary cubic vertices. Distinguish those vertices and all internal flags and pair the $12r+2$ flags. Including all pairings bounds the sum of inverse automorphism orders by
$$
 \frac{(12r+1)!!}{16\cdot6^{4r-2}(4r-2)!}
 \ \le\ 59^r(2r)! .
$$
The double factorial counts pairings. Divide the left side by $(2r)!$. Its first value is $15015/256$. In the ratio at $r+1$ to that at $r$, pair the six new odd factors in increasing order with $4r-1,4r,4r+1,4r+2,2r+1,2r+2$. The first four ratios are at most five and the last two at most eight. The extra factor $6^{-4}$ puts the ratio below $31$.

Write $D(\tau)$ for the projective density before the heat prefactor, on the [soft family](all-orders.md#recursion)
$$
 (-2\tau,-\tau),\quad(1,0),\quad(0,1),\quad(2\tau-1,\tau-1).
$$
For $0\le\tau\le1/2$ the total positive charge is one in each coordinate. The [Gaussian section bound](../../../../five-d-cs-costello/order-six/logarithmic/count.md) gives $\int|D(\tau)|\le\pi^r$. A bridge has a zero cycle column and zero density. At zero soft momentum the two segments at the soft vertex have equal flow and identical cycle columns up to orientation, so $D(0)=0$. The shear $(w,z)\mapsto(w-2z,z)$ leaves only one block of $2r$ rows varying. Thus the $\tau$ degree is at most $2r$.

Let $D_i=[\tau^i]D(\tau)$. Integrate the polynomial against the sign of $D_i$ in the length variables. Its supremum on $[0,1/2]$ is at most $\pi^r$ and its $i$th coefficient is the integral of $|D_i|$. The integral is well-defined coefficientwise by interpolation at $2r+1$ points. Markov's polynomial derivative bounds on $[-1,1]$ for degree $n$ are $n^2$ and $n^2(n^2-1)/3$ at the first two orders. Rescaling by four and including $1/2!$ gives
$$
 \int |D_1|\le 16r^2\pi^r,\qquad
 \int |D_2|\le\frac{8(2r)^2((2r)^2-1)}{3}\pi^r.
$$
Both bounds are at most $32^r\pi^r$. The second factor starts at $32$ and has successive ratio at most $20$.

## Area factors dominate the graph count

At zero soft momentum let $b_i$ be the absolute areas of the $4r+1$ nonsoft vertices. The [joint spanning-tree identity](edge-support.md#three-currents-and-one-tree-vertex) gives
$$
 \sum_{\mathrm{nonsoft}\ i} b_i\le1 .
$$
For any $\tau$, a spanning tree with four external leaves has two branching vertices. At either one the incident branches contain $1,1,2$ leaves. The local determinant is a signed exterior pair area. Thus every vertex area is affine in $\tau$ and its derivative has absolute value at most two. This includes the soft vertex.

At curvature order $k\ge3r$ put $N=k-3r$ and distribute $N$ among the nonsoft vertices as $k_i$. The soft vertex must be its linear term because the kernel already vanishes at $\tau=0$. There is one derivative left, acting either on the kernel or on one other vertex. In either case the product of powers of $b_i$ retains all factors $b_i^{2k_i}$. At most one additional linear factor is lost. Outside one maximizing index with $b_i=m=\max b_i$ there remain at least $4r-1$ other linear factors. Since $b_i\le1$, their product is bounded by $((1-m)/(4r-1))^{4r-1}$.

Assume (1) at the smaller orders. The multinomial coefficient raised to $2/3$ is bounded by itself. Consequently
$$
\begin{aligned}
 \sum_{\substack{\sum_{\mathrm{nonsoft}\ i} k_i=N\\\mathrm{vertex\ orders}}}
 \prod_i \frac{b_i^{2k_i}}{(k_i!)^{2/3}}
 &\le\frac{(\sum_{\mathrm{nonsoft}\ i} b_i^2)^N}{(N!)^{2/3}}
 \le\frac{m^N}{(N!)^{2/3}},\\
 m^N\left(\frac{1-m}{4r-1}\right)^{4r-1}
 &\le\frac1{(N+4r-1)^{4r-1}}
 \le k^{-4r+1}.
\end{aligned}                                                    \tag{2}
$$
For the second line maximize at $m=N/(N+4r-1)$, including $N=0$ by continuity. The undivided maximum has numerator $(N/(N+4r-1))^N\le1$ after extracting the displayed power of the denominator.

The differentiated powers contribute at most $2N+4r+1=2k-2r+1\le2k-1$. Including the soft derivative, the two kernel estimates and the inverse tree coefficient costs the common factor
$$
 \frac{2+4(2k-1)}{2k(2k+1)}\le\frac2k .
$$
Use $(2r)!\le((2r+1)/2)^{2r}\le(k/2)^{2r}$ by the arithmetic-geometric mean, and $(k!/N!)^{2/3}\le k^{2r}$. After (2), the absolute contribution at $2r$ loops divided by the target $R^k/(k!)^{2/3}$ is at most
$$
 \frac2k\left(\frac{384\cdot32\cdot59\,|V|}{R^3}\right)^r
 (2r)!\left(\frac{k!}{N!}\right)^{2/3} k^{-4r+1}
 \le 2\left(\frac{2832}{15625}\right)^r .
$$
The $6d\,c_{k-1}$ term of the [recursion](all-orders.md#recursion) costs at most $|d|/R\le1/2$ after the tree division. Summing the bounds gives $1/2+5664/12793=24121/25586<1$. This closes induction from $c_0=1$, $c_1=d$. When $R=0$ only $c_0$ survives.

## Growth and the full four-wave identity

For $u=|s|R|x|^2$ use Hölder's inequality on
$2^{-k/3}((\sqrt2\,u^{3/2})^k/k!)^{2/3}$. It gives
$$
 |F(x)|\le 2^{1/3}|x|\,
 \exp\!\left(\frac{2\sqrt2}{3}(|s|R)^{3/2}|x|^3\right).          \tag{3}
$$
This first estimate gives order at most $3/2$ for $F(x)/x$ in $x^2$, with the value one at zero. The [joint chord estimate](flow-volume.md) and [area concentration](area-concentration.md) improve that order to at most $3/5$, so the product over opposite pairs of zeros has genus zero. The [crossing argument](crossing-volume.md) improves the bound further to $1/2$ in $x^2$.

Now take arbitrary complex balanced external waves $p_i$ on a compact set. The tree argument before (2) gives
$$
 \sum_{\mathrm{vertices}\ v}|\omega_v|\le2\max_{i<j}|[p_i,p_j]| ,
$$
where $\omega_v$ are the actual vertex determinants. This uses the same positive tree weights for all vertices and complex bilinearity of the determinants. By (3) the absolute expansion of $F(\omega_v)$ is bounded by a common constant times $|\omega_v|$. The entire product is bounded by
$$
 \left(\frac{C}{4r+2}\right)^{4r+2}
$$
for a constant $C$ depending only on the compact set of waves and parameters.

The integral of the supremum of the bare density on the compact set is bounded by another constant to the power $r$. Indeed on the real unit cube of six independent momentum coordinates the two positive charges are at most three. Expand the kernel in tensor products of Chebyshev polynomials on that cube. There are at most $(4r+1)^6$ products since the total degree is $4r$. Each coefficient has integral of its absolute value at most $2^6\pi^r 3^{4r}$ by the cosine coefficient formula and the Gaussian bound. On complex compact sets the three-term recurrence bounds each product exponentially in its total degree. These factors, including the polynomial count, are at most exponential in $r$.

After including the heat factors and graph count the resulting majorant is a constant to power $r$ times $(2r)!/(4r+2)^{4r+2}$. This is summable on every compact set. All Taylor coefficients of the four-wave equation vanish by the [local recursion](all-orders.md), hence its analytic sum vanishes identically.

The [exact checks](convergence.py) verify the combinatorics, derivative constants, majorants and known coefficient rows. See the [log](convergence.log). The [large-area profile](../../../../five-d-cs-costello/order-six/planar/triangle/entire.md) admits a separate exponential-type estimate. The [joint estimate](complex-profile.md) justifies the exchange of limits at bounded $Vx^2$.

~~~sh
python3 -IB convergence.py | cmp - convergence.log
~~~
