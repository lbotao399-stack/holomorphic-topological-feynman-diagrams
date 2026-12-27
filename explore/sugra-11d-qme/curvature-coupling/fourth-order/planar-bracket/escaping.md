# Commuting waves from large momentum

Use $a^2=6sd\ne0$, $w=ax$, $r=-V/(9d^3)$ and $\Phi_r(w)=aF(w/a)$ from the [inverse moment calculation](zero-sums.md). For $r=-t^2<0$, $t>0$, set $z=tw$. This sign is realized at fixed $d>0$ by the [real normal family](line_six.md#real-normal-backgrounds) with $t=|\det M|/d^{3/2}$. When $s>0$ too, the scaled area is $z=\sqrt{6s}\,|\det M|[p,q]/d$ for $a>0$.

For all sufficiently small $t>0$ the following set is nonempty and
$$
 \boxed{\displaystyle
 \frac13 < t\,\min_{\substack{\Phi_{-t^2}(w)=0\\ \operatorname{Re}w\ne0}}
                 |w| <29 .}                                  \tag{1}
$$
There is a zero with $t|w|<29$ and $\operatorname{Re}w>|w|/4$. At such a zero take $p=(1,0)$ and $q=(0,w/a)$. The [reduced binary action](README.md) vanishes on these waves while the Moyal action at the same $\sigma_2=4a^2$ is nonzero. The area diverges as the determinant tends to zero. These are complex holomorphic momenta. The result does not require, or establish, a real zero of the planar matrix function.

## Profile zeros and a zero-free disk

For the [matrix profile](planar-rank.md) $A$ use $A(2u)=1-u^2/10+L_2u^4-L_3u^6$ through degree six. Count one representative $\zeta$ of each opposite pair of zeros with its multiplicity. From [the six-loop calculation](edge-six.md),
$$
 \sum_{\substack{\zeta\\\mathrm{profile\ zero\ pairs}}}\zeta^{-6}
 =-3[z^6]\log A(z)
 =\frac3{64}\left(L_3-\frac{L_2}{10}+\frac1{3000}\right)
 >\frac{21}{10^7}.
$$
By [the exponential bound](../../../../five-d-cs-costello/order-six/planar/triangle/entire.md) and Jensen's formula,
$$
 \sum_{\substack{\zeta\\\mathrm{profile\ zero\ pairs}}}
             \log_+(R/|\zeta|)\le \frac{59}{4}R ,
$$
where $\log_+ u=\max(0,\log u)$. Write $\mathrm e=\exp(1)$. For $x\ge1$ one has
$$
 x^{-6}\le (1-7\mathrm e^{-6})\log_+(\mathrm e/x)
       +36\int_{\mathrm e}^{\infty}\log_+(u/x)u^{-7}\,du .
$$
The right side agrees with $x^{-6}$ for $x\ge\mathrm e$. Between $1$ and $\mathrm e$ it is the chord of the convex function $\exp(-6\log x)$ in $\log x$. Sum at $x=|\zeta|/R$, using nonnegativity to include the other zeros in the upper bound. At $R=29$ the result is
$$
 \sum_{\substack{|\zeta|\ge R\\\mathrm{profile\ zero\ pairs}}}|\zeta|^{-6}
 \le \frac{59}{4R^5}\left(\mathrm e+\frac1{5\mathrm e^5}\right)
 <\frac{21}{10^7}.
$$
There must be a pair with $|\zeta|<29$ and $\operatorname{Re}(\zeta^{-6})>0$. For the sign with positive real part, $\cos(6\arg\zeta)>0$ implies $\operatorname{Re}\zeta/|\zeta|>\sin(\pi/12)>1/4$.

To bound the other end use the [joined cubic](../../../../five-d-cs-costello/order-six/planar/triangle/join.md) $U(z)=\exp(-iz/2)A(z)$, with the sign chosen by reflection. In the [triangulation count](../../../../five-d-cs-costello/order-six/planar/triangle/entire.md#counting-embeddings), $N_2\le2$. Indeed five points with triangular hull have nine edges in a triangulation. Among the ten possible edges there is a crossing pair by nonplanarity of the complete graph on five vertices. The one omitted edge must be a member of that pair. Starting the deletion recurrence at $h=2$ therefore gives
$$
 |[z^h]U(z)|\le\frac{20}{59^2}
               \frac{(59/2)^h}{h!\binom{h+3}{3}}\qquad(h\ge2).
$$
On $|z|\le1/3$ the absolute nonconstant terms through degree seven sum to less than $1/5$ by the displayed coefficients of $A$. The remaining tail is bounded by
$$
 \frac{120}{59^2}\frac{(59/6)^8}{11!}\frac1{1-59/72}
 =\frac{42180533641}{100877736960}<\frac12 .
$$
Hence $A$ has no zero on this closed disk, or in some slightly larger disk. All numerical inequalities above are checked with [rational bounds](zero_sums.py).

## Transferring the zeros

The [full complex limit](complex-profile.md) implies
$$
 e^{-|\operatorname{Re}w|}
 \left(\Phi_{-t^2}(w)-A(tw)\sinh w\right)\longrightarrow 0
 \quad (|w|\to\infty,\ tw\ \text{in a compact set}).
                                                               \tag{2}
$$
Around any profile zero away from the imaginary axis, $\Phi_{-t^2}(z/t)/\sinh(z/t)$ converges locally uniformly to $A(z)$. It therefore has exactly the multiplicity of that zero in a sufficiently small disk for all small $t$. This proves the upper bound in (1), taking a disk inside $\operatorname{Re}z>|z|/4$, $|z|<29$. It also gives an observable at finite curvature order. For a zero of multiplicity $m$, the polynomial $c_k(1,9z^2/(4k^2))$ has exactly $m$ zeros nearby for all large $k$ by the [first analytic limit](analytic-profile.md).

Outside radius-one disks about the points $i\pi n$, $n\in\mathbb Z$, $|\sinh w|$ has a uniform positive lower bound times $\exp(|\operatorname{Re}w|)$. On $|tw|\le1/3$ the profile stays separated from zero, also on the boundaries of every radius-one disk meeting this region when $t$ is small. For large $|w|$ use (2) and for bounded $|w|$ use compact convergence to $\sinh w$. There are no zeros away from these disks, and Rouché's theorem gives one simple zero in every such disk. Each stays on the imaginary axis by $w\mapsto-\overline w$. This proves the lower bound in (1).

## The count and inverse moments at a moving cutoff

Let $R_N=\pi(N+1/2)$ and take $t\to0^+$ with $tR_N\to L>0$ and no profile zero on $|z|=L$. On $|w|=R_N$ the quotient
$$
 \frac{\Phi_{-t^2}(w)}{A(tw)\sinh w}
$$
converges uniformly to one by (2). It has zero winding there. Thus for all sufficiently small $t$,
$$
 \boxed{\displaystyle
 \#\{\text{nonzero opposite pairs of }\Phi_{-t^2}\text{ in } |w|<R_N\}
 =N+\#\{\text{opposite pairs of }A\text{ in } |z|<L\}.}          \tag{3}
$$
This counts multiplicities even for profile zeros on the imaginary axis. It compares the two spectra without having to label individual zeros at high harmonics.

For $l\ge1$ let $S_l(r;R)$ be the sum of $w^{-2l}$ over nonzero opposite zero pairs of $\Phi_r$ with $|w|<R$. The weighted form of (3) is
$$
 \begin{aligned}
 \lim_{t\to0^+}t^{-2l}\Big(
 S_l(-t^2;R_N)-S_l(0;R_N)
 +l[w^{2l}]\log\frac{\Phi_{-t^2}(w)}{\sinh w}\Big)
 &=
 \sum_{\substack{|\zeta|<L\\\mathrm{profile\ zero\ pairs}}}\zeta^{-2l}
       +l[z^{2l}]\log A(z)\\
 &=-\sum_{\substack{|\zeta|>L\\\mathrm{profile\ zero\ pairs}}}\zeta^{-2l}.
 \end{aligned}                                                   \tag{4}
$$
Integrate $w^{-2l}\,d\log(\Phi_{-t^2}/\sinh)$ divided by $4\pi i$ around the circle. The Taylor term is the residue at zero with the pair factor. Replace the ratio by $A(tw)$ there. Integration by parts on the single small logarithm of their quotient bounds the error by $o(R_N^{-2l})$. The change of variable $z=tw$ and the genus-zero product give (4).

For $l=1$ the Taylor term vanishes. At any $0<L\le1/3$ the inside change divided by $t^2$ tends to $-1/40$, while the complete change is zero. At $L\to\infty$ after the scaling limit the inside change tends to zero. This is the compensating contribution of the large-area zeros to the [tracked two-loop shifts](zero-sums.md#which-zeros-supply-the-loop-correction).
