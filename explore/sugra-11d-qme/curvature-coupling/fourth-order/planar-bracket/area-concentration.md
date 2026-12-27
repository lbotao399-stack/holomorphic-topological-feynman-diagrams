# Concentration of the split areas and growth of the cubic

Write $\Lambda_j=1+\log(2j)$ for $j\ge1$ and $\Lambda_0=1$. There is an absolute constant $T$ such that
$$
 \boxed{\displaystyle
 |Q_{k,j}|\le \frac{T^j\Lambda_j^{2j}}{j!},
 \qquad Q_{k,j}=\frac{(2k+1-2j)!}{6^k}[d^{k-3j}V^j]c_k.}        \tag{1}
$$
This gives an entire summable majorant for [both scaling limits](analytic-profile.md). As a function of the area $x$, the full reduced multiplier has order at most $6/5$ by this estimate. The [crossing argument](crossing-volume.md) sharpens this to order at most one.

## Restricting the length integral

In this estimate only, let $M$ be the largest absolute area $b_v=|z_v(0)|$ among the nonsoft vertices at fixed lengths. For a nonnegative weight $W$ of the lengths and kernel order $i=1,2$ put
$$
 I_{r,i}(W)=\left(\frac{384}{6^3\pi}\right)^r
 \sum_{\mathrm{graphs}\ \Gamma}\frac{1}{|\operatorname{Aut}\Gamma|}
       \int W\,|[\tau^i]D_\Gamma|.
$$
For $0<\epsilon\le1$ we claim
$$
 I_{r,i}(\mathbf1_{M\ge1-\epsilon})
 \le \frac{K^r\Lambda_r^{2r}}{r!}\,
               \epsilon^{r-\min(i,r)}                             \tag{2}
$$
with an absolute constant $K$.

Take a maximizing vertex $v$ and choose a sign matching $z_v(0)$, either sign if it vanishes. The [tree estimates](flow-volume.md#the-shifted-factorial) give, for $0\le\tau\le\epsilon/2$,
$$
 |z_v(\tau)\mp1|+\sum_{\substack{w\ne v\\\mathrm{vertices}}}|z_w(\tau)|
 \le2\epsilon+3\tau\le7\epsilon/2 .
$$
At $L=2r$ loops the [split-area coordinates](flow-volume.md#a-joint-volume-estimate) thus lie in one of $2L+1$ balls for the sum of absolute values, centered at zero or a signed unit vector. Each ball has volume $(7\epsilon)^L/L!$. This holds on the image of the restricted length set, so the Gaussian section proof on that set uses the new volume bound with the same multiplicity.

Take the geometric mean with the product of scalar volumes and sum over graphs as in [the chord count](chord-count.md#a-summable-bare-kernel). The bound acquires $\epsilon^{L/2}=\epsilon^r$, with all numerical factors at most exponential in $r$. Apply the same signed-integral Markov argument on $[0,\epsilon/2]$. The restricting set depends only on the zero-soft areas and hence is fixed throughout this interpolation. Rescaling costs an extra $\epsilon^{-i}$. Since $\sqrt{(2r)!}\ge r!$, this proves (2) for $r\ge i$. For $r<i$ use the unrestricted bound.

For $j\ge r$ put $h=\min(i,r)$. Integrating (2) against $(j-r)(1-\epsilon)^{j-r-1}d\epsilon$ for $j>r$, or taking $\epsilon=1$ for $j=r$, gives
$$
 I_{r,i}(M^{j-r})\le \frac{K^r\Lambda_r^{2r}}{r!}
                   \binom{j-h}{r-h}^{-1}.                         \tag{3}
$$

## Induction with the area moment

Use $T=2K$ with $K\ge1$ and the [shifted factorial induction](flow-volume.md#the-shifted-factorial). The tree term at $j=0$ is exact. For the other terms, after the derivative estimate and independent enlargement of the two allocations, the sum over orders $j_v$ gains
$$
 \sum_{\substack{\sum_v j_v=j-r\\\mathrm{nonsoft\ orders}}}
 \prod_v\frac{T^{j_v}\Lambda_{j_v}^{2j_v} b_v^{2j_v}}{j_v!}
 \le\frac{T^{j-r}\Lambda_j^{2(j-r)}}{(j-r)!}
       \left(\sum_{\mathrm{nonsoft}\ v} b_v^2\right)^{j-r}
 \le\frac{T^{j-r}\Lambda_j^{2(j-r)}}{(j-r)!} M^{j-r}.
$$
Use (3) and divide by the target in (1). Since $\Lambda_r\le\Lambda_j$, the remaining order factor for kernel derivative $i$ is bounded by
$$
 2^{-r}\binom jr\binom{j-h}{r-h}^{-1}
 = 2^{-r}\frac{\binom jh}{\binom rh}
 \le 2^{-r}j^i .
$$
With $m=2k+1-2j\ge4j+1$ the order-$k$ bound for $2k(2k+1)|Q_{k,j}|$ divided by the target is therefore at most
$$
 m(m-1)+
 \sum_{\substack{1\le r\le j\\\mathrm{loop\ pairs}}}
 2^{-r}\left(2j^2+\frac{27}{8}mj\right)
 \le m(m-1)+4mj\le2k(2k+1).
$$
This closes the induction.

Finally $m+j=2k+1-j\ge5k/3$, so
$$
 m!j!\ge 2^{-2k-1}(m+j)!\ge2^{-2k-1}(k!)^{5/3}
$$
by log convexity. Uniformly on compact parameter sets, for a constant $K_1$ depending on that set,
$$
 \sum_{\substack{0\le3j\le k\\\mathrm{loop\ orders}}}
 |[d^{k-3j}V^j]c_k|\,|d|^{k-3j}|V|^j
 \le\frac{K_1^k\Lambda_k^{2k/3}}{(k!)^{5/3}}.
$$
The coefficient formula for the order of an entire function gives the stated bound for $F(x)=\sum_k s^kc_kx^{2k+1}$.
