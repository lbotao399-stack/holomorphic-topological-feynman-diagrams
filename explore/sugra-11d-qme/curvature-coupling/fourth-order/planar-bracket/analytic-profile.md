# The analytic scaling limits

The limits of the [large-area profile](planar-rank.md) hold locally uniformly for $t$ in the entire complex plane, including every fixed $t$ derivative. For the [normal family](line_six.md#real-normal-backgrounds) and real $s,d$ with $sd>0$, put $a=\sqrt{6sd}$. Then
$$
 \boxed{\begin{aligned}
 \lim_{k\to\infty}\frac{c_k(1,9t^2/k^2)}{c_k(1,0)}&=A(2t),\\
 \lim_{x\to+\infty}
 \frac{F(x)|_{V=9t^2/x^2}}{\sinh(ax)/a}
 &=A(\sqrt{6s}\,t/d).
 \end{aligned}}                                                \tag{1}
$$
For the [rank-one 5D theory](triality.md), take $e$ real and nonzero, with $m_e(x)=2\sinh(ex/2)/e$. The two limits are
$$
 \boxed{\begin{aligned}
 \lim_{k\to\infty}
 \frac{\left.[x^{2k+1}]\big(J(x)/e\big)\right|_{\epsilon_1=e t/k}}
      {[x^{2k+1}]m_e(x)}
 &=A(2it),\\
 \lim_{x\to+\infty}
 \frac{(J(x)/e)|_{\epsilon_1=t/x}}{m_e(x)}
 &=A(it/2).
 \end{aligned}}                                                \tag{2}
$$

The [concentration bound](area-concentration.md) also gives both limits and bounds the order in $x$ by $6/5$. The following shorter majorant is useful for the [complex directions](complex-profile.md).

## A positive entire majorant

With the [absolute kernels $D_r$](chord-count.md#a-summable-bare-kernel), define
$$
 H(u)=\exp\left(\sum_{\substack{r\ge1\\\mathrm{loop\ pairs}}}
             \frac{D_r}{r}u^r\right)
 =\sum_{\substack{j\ge0\\\mathrm{series}}} a_j u^j .
$$
It is entire by the chord estimate, $a_0=1$, and $j a_j=\sum_{\substack{1\le r\le j\\\mathrm{loop\ pairs}}}D_r a_{j-r}$. We claim
$$
 \left|Q_{k,j}\right|\le a_j,\qquad
 Q_{k,j}=\frac{(2k+1-2j)!}{6^k}[d^{k-3j}V^j]c_k
 \qquad(0\le 3j\le k).                                        \tag{3}
$$

Indeed repeat the [shifted factorial induction](flow-volume.md#the-shifted-factorial) with $a_j$ in place of $C^j$. For the absolute nonsoft areas $b_i$, one has $\sum_i b_i^{2r}\le1$ for every $r\ge1$, so
$$
 \prod_{\mathrm{nonsoft}\ i} H(b_i^2u)\ \le\ H(u)
$$
coefficient by coefficient, by comparing the exponents first. Thus the sum of the products $a_{j_i}b_i^{2j_i}$ over orders with total $j-r$ costs at most $a_{j-r}$. The factorial allocation and the sole derivative are unchanged. With $m=2k+1-2j$ the [recursion](all-orders.md#recursion) gives
$$
 2k(2k+1)|Q_{k,j}|
 \le m(m-1)a_j+
 \left(2+\frac{27m}{8}\right)
 \sum_{\substack{1\le r\le j\\\mathrm{loop\ pairs}}}D_r a_{j-r}
 \le 2k(2k+1)a_j .
$$
The last step uses $2+27m/8\le4m+2\le2(2m+2j-1)$ for $j\ge1$. The case $j=0$ is the Moyal coefficient.

## Taking the limits

For $j>0$ the absolute $t^{2j}$ term of the first ratio in (1) is at most
$$
 a_j(9|t|^2)^j\frac{(2k+1)!}{(2k+1-2j)!\,k^{2j}}
 \le \frac76\,a_j(36|t|^2)^j .
$$
Entire summability and the [fixed-order limit](planar-rank.md#the-endpoint-mass) prove the first line. At each fixed $j$ the same limit gives
$$
 \lim_{k\to\infty}9^jQ_{k,j}=A_{2j}.
$$

In the full area series shift $k$ to $l=k-j$. At $d\ne0$ one obtains
$$
 F(x)=\sum_{\substack{l\ge0\\\mathrm{shifted\ orders}}}
 \frac{(6sd)^l x^{2l+1}}{(2l+1)!}
 \sum_{\substack{0\le 2j\le l\\\mathrm{loop\ orders}}}
 Q_{l+j,j}\left(\frac{6sVx^2}{d^2}\right)^j .                  \tag{4}
$$
After setting $V=9t^2/x^2$, the inner sums converge locally uniformly to $A(\sqrt{6s}\,t/d)$ by (3). The outer weights divided by $\sinh(ax)/a$ are positive, sum to one and tend to zero on every fixed finite set of indices. This proves the second line of (1).

For the first line of (2) use $s=1$, $d=(e^2+\epsilon_1^2)/24$ and $V=-e^4\epsilon_1^2/1536$. At $\epsilon_1=e t/k$ the ratio is exactly
$$
 (1+t^2/k^2)^k\,
 \frac{c_k\big(1,-9t^2/(k^2(1+t^2/k^2)^3)\big)}{c_k(1,0)}
$$
after polynomial cancellation. The prefactor tends to one locally uniformly, so the first limit in (1) gives $A(2it)$.

At $\epsilon_1=t/x$ the argument of the inner sum in (4) is
$$
 \frac{6sVx^2}{d^2}=-\frac{9e^4t^2}{4(e^2+t^2/x^2)^2}
 \ \longrightarrow\ -\frac94t^2 .
$$
The inner polynomials converge locally uniformly as functions of that argument. The outer weights now use $a_x=\sqrt{e^2+t^2/x^2}/2$, on the branch tending to $|e|/2$. On compact sets of $t$, $x\left|a_x-\frac{|e|}{2}\right|\to0$. Dividing the outer weights by $m_e(x)$, their sum $\sinh(a_x x)/(a_x m_e(x))$ and the sum of their absolute values $\sinh(|a_x|x)/(|a_x|m_e(x))$ both tend uniformly to one. Each fixed finite initial segment tends to zero. This proves the second limit in (2). Cauchy's formula gives all the derivative limits.

## The crossover at zero Moyal parameter

For $x>0$ and $ex=u,\ \epsilon_1x=t$, homogeneity in the [triality dictionary](triality.md#the-two-parameters-from-diagrams) gives
$$
 \left.\frac{J(x)/e}{m_e(x)}\right|_{e=u/x,\,\epsilon_1=t/x}
 =
 \left.\frac{J(1)/e}{m_e(1)}\right|_{e=u,\,\epsilon_1=t}.
$$
As $|u|\to\infty$ along the real line the right side tends to $A(it/2)$ by (2), using evenness in $u$. At $u=0$ after polynomial cancellation it equals $2\sinh(t/2)/t$, continued by one at zero. The quadratic coefficients are respectively $1/160$ and $1/24$. Thus the two orders of limits differ as analytic functions.
