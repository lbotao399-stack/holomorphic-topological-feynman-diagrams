# The large-area profile on the oscillatory axis

Let $s,d$ be nonzero complex numbers and $a^2=6sd$. For the [reduced cubic](all-orders.md) let $F'$ differentiate its area argument at fixed couplings and background, before the indicated substitution. In every complex direction, locally uniformly for $t\in\mathbb C$,
$$
 \boxed{\displaystyle
 \lim_{|x|\to\infty}e^{-|\operatorname{Re}(ax)|}
 \left[
  \left.\binom{aF(x)}{F'(x)}\right|_{V=9t^2/x^2}
  - A(\sqrt{6s}\,t/d)\binom{\sinh(ax)}{\cosh(ax)}
 \right]=0 .}                                                \tag{1}
$$
Both square-root choices are immaterial. In particular for $6sd=-\beta^2$ with $\beta>0$ and $x$ real, the absolute errors tend to zero against $\sin(\beta x)/\beta$ and $\cos(\beta x)$ multiplied by the same profile. This includes the zeros of either comparison function. Wherever $|\operatorname{Re}(ax)|$ tends to infinity, division by the corresponding hyperbolic factor recovers the ratio limit.

## Uniform bounds in the area plane

Write $F_j(w)=[V^j]F(w)$. With $D_r$ the [summed absolute kernels](chord-count.md#a-summable-bare-kernel), define the positive coefficients $h_j$ by
$$
 H(u)=\sum_{\substack{j\ge0\\\mathrm{series}}}h_j u^j
 =\exp\left(\frac{17}{8}\sum_{\substack{r\ge1\\\mathrm{loop\ pairs}}}
 \frac{D_r}{r}\left(\frac{6|s|}{|d|^2}u\right)^r\right).
$$
The series is entire. We claim for every complex $w$,
$$
 \max\big(|aF_j(w)|,|F'_j(w)|\big)
 \le h_j |w|^{2j} e^{|\operatorname{Re}(aw)|}.                 \tag{2}
$$
This holds for $F_0(w)=\sinh(aw)/a$. At $j>0$ write $R_j=F_j''-a^2F_j$. The [soft source](edge-support.md#soft-recursion-and-the-leading-term) at loop pair count $r$ contains the two terms
$$
\begin{aligned}
 &[\tau^2]D_\Gamma\ z'_{\rm soft}\, w^{2r-2}
       \prod_v F_{j_v}(w z_v),\\
 &[\tau]D_\Gamma\ z'_{\rm soft}\, w^{2r-1}
       \sum_{\mathrm{nonsoft}\ v} z'_v F'_{j_v}(w z_v)
              \prod_{q\ne v}F_{j_q}(w z_q).
\end{aligned}
$$
All products are over the nonsoft vertices. The areas $z_v$ and their soft derivatives $z'_v$ are evaluated at $\tau=0$, and $\sum j_v=j-r$. The common absolute prefactor is $(384|s|^3/\pi)^r$ before the symmetry divisor.

In the first term reserve any one vertex and use
$$
 |F_l(y)|\le h_l |y|^{2l+1}e^{|\operatorname{Re}(ay)|},
$$
by integrating the lower-order derivative along the segment from zero. In the second term reserve the differentiated vertex. Each term then costs $|a|^{-4r}$ from the other $4r$ vertices. Both powers of $w$ become $2j-1$. The [tree estimates](flow-volume.md#the-shifted-factorial) give $\sum |z_v|\le1$, $|z'_{\rm soft}|\le2$ and $|z'_{\rm soft}|\sum |z'_v|\le9/4$. The exponentials therefore cost at most $e^{|\operatorname{Re}(aw)|}$ and the allocations at most $h_{j-r}$, since $\prod_v H(|z_v|^2u)\le H(u)$ coefficientwise.

As $6^3|s|^3/|a|^4=6|s|/|d|^2$, the summed estimate is
$$
 |R_j(w)|\le |w|^{2j-1}e^{|\operatorname{Re}(aw)|}
 \frac{17}{4}
 \sum_{\substack{1\le r\le j\\\mathrm{loop\ pairs}}}
 D_r\left(\frac{6|s|}{|d|^2}\right)^r h_{j-r}
 =2j h_j |w|^{2j-1}e^{|\operatorname{Re}(aw)|}.
$$
Both initial data vanish. The identity
$$
 \binom{aF_j(w)}{F'_j(w)}
 =w\int_0^1\binom{\sinh(a(1-v)w)}{\cosh(a(1-v)w)}
                  R_j(vw)\,dv
$$
now proves (2) by integrating $2jv^{2j-1}$.

## The interior of the momentum interval

The [fixed-order measures](edge-support.md) in front of the powers $w^l$, $0\le l\le2j$, can be chosen as endpoint atoms plus integrable densities on $(-1,1)$. Indeed the final Green integration sends each source phase $p\in[-1,1]$ to
$$
 v p+(1-v)\eta,\qquad \eta\in\{-1,1\},\qquad 0<v<1 .
$$
For fixed $p\ne\eta$ this is a nonsingular affine map of $v$, so the polynomially weighted $dv$ pushes forward to an integrable density. Its total variation is bounded by the original absolute integral, uniformly even near $p=\eta$. Equality $p=\eta$ gives the endpoint atom. Fubini with the fixed-order finite measures preserves this decomposition. Differentiation only lowers a polynomial power or multiplies the measure by $au$ at phase $u$.

For $f\in L^1(-1,1)$,
$$
 \lim_{|\xi|\to\infty}
 e^{-|\operatorname{Re}\xi|}\int_{-1}^1e^{\xi u} f(u)\,du=0 .
$$
For unbounded $|\operatorname{Re}\xi|$ the uniform tail follows by domination with $e^{-|\operatorname{Re}\xi|(1-|u|)}|f(u)|$. On each fixed vertical strip apply the Riemann–Lebesgue lemma uniformly to the compact family $e^{bu}f(u)$ in $L^1$ for bounded real $b$.

Consequently after division by $w^{2j}$ and exponential normalization only the top endpoint atoms survive, uniformly in direction. Oddness permits opposite weights on those two atoms by antisymmetrization. Their difference gives the coefficient of $\sinh(aw)$ in $aF_j$, and differentiating the exponentials gives the same coefficient of $\cosh(aw)$ in $F'_j$. The [positive real limit](planar-rank.md#real-area-response) fixes this coefficient to $(2s/(3d^2))^j A_{2j}$. For complex parameters the same identification follows from the exact homogeneity
$$
 F_j(w;s,d)=a^{-1}d^{-3j} F_j(aw;1/6,1).
$$
Finally (2) bounds the normalized series at $V=9t^2/x^2$ by $H(9|t|^2)$. The endpoint series sums to $A(\sqrt{6s}\,t/d)$, proving (1) with locally uniform convergence and all fixed $t$ derivatives.

## A power bound at each fixed order

For $j>0$ and $|\operatorname{Re}(aw)|\le B$ the fixed-order statement has the following rate for some $\alpha_j>0$,
$$
 \frac{1}{w^{2j}}\binom{aF_j(w)}{F'_j(w)}
 -\left(\frac{2s}{3d^2}\right)^j A_{2j}\binom{\sinh(aw)}{\cosh(aw)}
 = O_{j,B,s,d}(|w|^{-\alpha_j}).                              \tag{3}
$$
No rate uniform in $j$ is required.

Unfold the finitely many Green integrals at this order. In the [ordered square-root sectors, §2.2](../../../../../subject/foundations/bv/BV.md) the kernel densities are smooth on compact cubes and all electrical currents are rational with denominators bounded above and separated from zero. These assertions also hold for the soft coefficients by finite polynomial interpolation. Multiplication, substitution at local areas and the earlier Green integrations leave the phases rational in the sector and interval variables. Keep all these variables unintegrated. Powers below $2j$ cost $O_{j,B,s,d}(|w|^{-1})$ after division.

For each top power the last integration in $v$ has phase $\eta+v(p-\eta)$ and polynomial weight in $v$ with bounded coefficients. If $p=\eta$ identically, retain that atom exactly. Otherwise one integration by parts bounds this integral by a constant times
$$
 \min\left(1,\frac1{|aw|\,|p-\eta|}\right).
$$
For a nonzero polynomial numerator $P$ of $p-\eta$, the integral of $|P|^{-\alpha}$ on a compact cube is finite when $0<\alpha<1/\deg P$ for positive degree. In fact slice along a direction where the top homogeneous part is nonzero. The one-variable polynomial then has fixed nonzero leading coefficient. Factor it over the complex numbers and apply Hölder with exponent $\deg P$ to the root factors. On intervals of bounded length the integral of $|u-b|^{-\alpha\deg P}$ is bounded uniformly for complex $b$, by comparison with its real part. A constant numerator needs no restriction. Using the same $\alpha<1$ for the finite set of terms proves (3). This argument also applies to the derivative by using the last $\cosh$ kernel.
