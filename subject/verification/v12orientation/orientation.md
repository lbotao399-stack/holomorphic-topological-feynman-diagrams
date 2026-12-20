# Exterior signs, currents and faces

Line numbers refer to the [versioned sources](README.md). Wang is the case $d'=0$ of the edge calculation. Both papers order the edge difference as head minus tail. The [canon](../../foundations/text/sections/s02_definitions.tex) takes $B$ in the opposite order, so the grounded incidence in the papers is $\rho=-B$.

## Heat and delta

Wang–Williams 8, `holtop.tex` 338–366, 696–778. Write $a=d+d'/2>0$, $R=2|z|^2+|x|^2$ for the difference variables, $\mu=d^d\bar z\wedge d^{d'}x$, $Q=\bar\partial+d_{\rm dR}$ and $V=2\bar z\cdot\partial_{\bar z}+x\cdot\partial_x$. The printed adjoints give

$$
\begin{aligned}
H_t&=2^{-d-d'}(\pi t)^{-a}e^{-R/(4t)}\mu,
&
Q^*H_t&=\frac{2^{-d-d'}}{2t(\pi t)^a}e^{-R/(4t)}\iota_V\mu,\\
\int_0^\infty t^{-a-1}e^{-R/(4t)}dt&=4^a R^{-a}\Gamma(a),\\
\int_0^\infty Q^*H_t\,dt
&=\frac{2^{d-1}\Gamma(a)}{\pi^aR^a}\iota_V\mu
=\frac12\widetilde P_{\text{Def. 3.3}} .
\end{aligned}
$$

The kernel has locally integrable degree $1-2a$ in real dimension $2a$. The scalar Gaussian has Lebesgue mass one. With $\delta_{\rm Leb}$ the scalar point mass,

$$
Q\int_\varepsilon^L Q^*H_t\,dt=H_\varepsilon-H_L
\ \longrightarrow\ \delta_{\rm Leb}\mu,\qquad
Q\widetilde P_{\text{Def. 3.3}}=2\delta_{\rm Leb}\mu.
$$

After (34) the extracted delta is ordered as $\delta(z,x)\,d^dz$. With $d{\rm Leb}$ oriented by $\Re z_1,\Im z_1,\ldots,\Re z_d,\Im z_d,x_1,\ldots,x_{d'}$,

$$
\mu\wedge d^dz=(-1)^{dd'+\binom d2}(2\mathrm i)^d\,d{\rm Leb},
\qquad
\delta(z,x)=\frac{\delta_{\rm Leb}\mu}{(-1)^{dd'+\binom d2}(2\mathrm i)^d}.
$$

For $(d,d')=(0,1)$ the printed kernel is $\operatorname{sgn}x$ and its derivative is $2\delta_{\rm Leb}\,dx$. This example fixes the factor without any complex volume convention.

For $d'=1$, pull the [canon heat edge](../../foundations/text/sections/s09_marked.tex) back by $t_{\rm canon}=t/2,\ \tau=x/\sqrt2$. Its scalar prefactor becomes $1/[v_d\,2^{d+1}(\pi t)^a]$ including the real differential, with $v_d=(-1)^{d+\binom d2}(-2\mathrm i)^d$. The real factor precedes the complex factors. Thus Wang–Williams' Schwinger form divided by this pullback is $(-1)^d v_d$ for identical differences and $-v_d$ with $\rho=-B$. At $d=2$ these are $4$ and $-4$. This conversion concerns the heat edge, independently of Def. 3.3.

## Edge and vertex order

Wang–Williams 10, `holtop.tex` 147–155, 805–840, 865–950, 1011–1039, 1102–1118. Wang, `main.tex` 158–166, 356–378, 459–566, 651–675. Take $m=|\Gamma_1|$, $D=d+d'$, spatial product $X=(\mathbb R^{d'}\times\mathbb C^d)^{|\Gamma_0|}$ of real dimension $p=(2d+d')|\Gamma_0|$, time cube $T=[\varepsilon,L]^m$, $0<\varepsilon<L$. The integration rule in both papers is

$$
\int_{M\times N}\alpha\wedge\beta=\int_M\int_N\alpha\wedge\beta
=(-1)^{(\dim N)\deg\alpha}\int_M\alpha\int_N\beta,
\quad \alpha\in\Omega(M),\quad\beta\in\Omega(N).
$$

The inner integral removes its differentials on the left. Let $F$ be the ordered product of the decorated Schwinger edges $P_t=H_t-dt\wedge Q^*H_t$. In the component containing all times, each $-dt_e$ passes the preceding $D-1$ forms per edge. This gives exactly the sign of (38), (40),

$$
\int_{X\times T}F\wedge\Phi=
(-1)^{m+(D-1)\binom m2}\int_X
\bigwedge_{e\in\Gamma_1}\partial_{z^{h(e)}}^{n(e)}
\left(\int_\varepsilon^L Q^*H_{t_e}\,dt_e\right)\wedge\Phi .
$$

This is an identity at positive cutoff. Formula (38) alone asserts no absolute convergence at zero. In (50) moving the last root past the other vertices gives $(-1)^{(2d+d')^2(|\Gamma_0|-1)}=(-1)^{{d'}^2(|\Gamma_0|-1)}$. With $u=\bar z/(2t)$, $v=x/(2\sqrt t)$, one edge contributes

$$
\partial_{z^{h(e)}}^{n(e)}P_{t_e}=
\pi^{-a} e^{-z\cdot u-v\cdot v}
\prod_{i=1}^d(-u_i)^{n_{i,e}}\,d^du\wedge d^{d'}v .
$$

Thus $\pi^{-am}$ agrees. Both (50) and Wang (2.2) omit $(-1)^{\sum_{\substack{e,i\\\mathrm{edge\ and\ direction}}}n_{i,e}}$. On one complex edge, $d=1$, $d'=0$, take one derivative and a test $z^2\chi(z)$ times Lebesgue volume and a unit root density. Take $\chi$ smooth, nonnegative, nonzero and supported in $1<|z|<2$. The actual top-time coefficient is positive,

$$
z^2\partial_z\left[-\frac{\bar z}{2\pi t^2}e^{-|z|^2/(2t)}\right]
=\frac{|z|^4}{4\pi t^3}e^{-|z|^2/(2t)} .
$$

The printed positive power of $u$ gives its negative.

## Differential transfer

Wang 21, `main.tex` 1585–1654, 2107–2128. Wang–Williams 10, `holtop.tex` 1474–1509. For a connected graph without self-loops and $\Phi\in\Omega_c^*(X)$, put $I(\Phi)=\int_X F\wedge\Phi$. The Schwinger degree is $Dm$, including all $dt$ factors. Compact spatial support and $(d_t+Q)F=0$ give

$$
\begin{aligned}
(d_t+Q)(F\wedge\Phi)&=(-1)^{Dm}F\wedge Q\Phi,\\
\int_X d_t(F\wedge\Phi)&=(-1)^p d_t I(\Phi),&
I(Q\Phi)&=(-1)^{Dm+p}d_t I(\Phi),\\
W(\Phi)&=\int_{X\times T}F\wedge\Phi=(-1)^{pm}\int_T I(\Phi).
\end{aligned}
$$

Use the papers' own definition in their proofs at lines 1637 and 1501. For the compactified time cube, with $t_e=\tilde t_e^2$ in the mixed case, the [smooth extension](extension.md) gives

$$
(QW_0^L)(\Phi)=(-1)^{Dm+d'|\Gamma_0|}W_0^L(Q\Phi)
=(-1)^{pm}\int_{\partial\widetilde T} I(\Phi).
$$

Here $\widetilde T$ uses $[0,L]^m$ in Wang and $[0,\sqrt L]^m$ with the square pullback in Wang–Williams. The printed sign is $(-1)^m$. If one chooses the ordinary degree-$(D-1)m$ current differential instead, the resulting coefficient is $(-1)^{(p+1)(m+1)}$. The following one-edge check is unchanged.

For $d=1$, $d'=0$, take $w=z_h-z_t$, $Z=z_t$ and $\Phi=f(w)dw\wedge g(Z)dZ\wedge d\bar Z$, with $g$ smooth compactly supported and $\int g\,dZ\wedge d\bar Z=1$. Choose $0\le f\le1$ smooth, supported in $|w|<1$ and equal to one near zero. With $dA$ planar area,

$$
\begin{aligned}
I_t(\Phi)&=2\mathrm i\int\frac{e^{-|w|^2/(2t)}}{2\pi t}f(w)\,dA(w),&
I_0&=2\mathrm i,\quad 0<I_L/(2\mathrm i)<1,\quad I_\infty=0,\\
W_0^L&=-\int_0^L Q^*H_t\,dt,&
(QW_0^L)(\Phi)&=I_L-I_0 .
\end{aligned}
$$

The printed (4.2) and (69) yield $I_0-I_L$. Wang Lemma 6 gives $+d_t I$ in place of $-d_t I$. At $t=1$ the scalar Gaussian derivative is the Gaussian times $|w|^2/2-1<0$ throughout the support. This tests the transfer before any boundary integration.

## Cube and projective faces

Wang 29–30, `main.tex` 1660–1687, 1770–1804, 2036–2096, 2116–2188. Collapse a nonempty ordered subset $A$ with $r$ edges. Its ordered complement $B$ has $s=m-r$ edges. In this subsection $B$ denotes this edge set. Wang's $(-1)^\sigma$ sends $(B,A)$ to the given edge order. The canon's $\varepsilon_A$ sends $(A,B)$ to that order,

$$
\varepsilon_A=(-1)^{\sigma+rs}.
$$

The papers specify positive time volume $dt_1\wedge\cdots\wedge dt_m$. Use the canon's projective form $\omega_A=\iota_E\bigwedge_{e\in A}dt_e$ with $E$ the Euler vector. On the unit simplex this is $d\alpha_2\cdots d\alpha_r$. The full-collapse term in Wang's positive lower boundary fixes this choice. Wang's Definition 17 ends at “we define” with no additional orientation specified. For the cube set $t_A=u\alpha$, $\sum_{\substack{i\in A\\\mathrm{edges}}}\alpha_i=1$. For the projective space take $s>0$, $t_A=Ru\alpha,\ t_B=R\beta$ with both simplex totals one. Direct exterior products give

$$
\begin{aligned}
\bigwedge_e dt_e&=\varepsilon_A u^{r-1}du\wedge\omega_A\wedge\bigwedge_{e\in B}dt_e
&&\text{(cube)},\\
\bigwedge_e dt_e&=\varepsilon_A(-1)^r R^{m-1}u^{r-1}dR\wedge du\wedge\omega_A\wedge\omega_B
&&\text{(projective)} .
\end{aligned}
$$

Write $P_A$ for the compactified positive projective simplex and $T_B$ for the remaining compactified cube. The conversion from ordinary exterior order to the paper's product integral contributes a Koszul factor.

| Face | Ordinary order | Paper's ordered integral |
|---|---|---|
| Positive lower cube face, inward | $\varepsilon_A$ | $\varepsilon_A(-1)^{(r-1)s}=(-1)^{\sigma+s}$ on $P_A\times T_B$ |
| Projective face, outward | $\varepsilon_A(-1)^{r+1}$ | $\varepsilon_A(-1)^{r+1+(r-1)(s-1)}=(-1)^{\sigma+s}$ on $P_A\times P_B$ |

For the upper cube face $t_j=L$ the ordinary sign is $(-1)^j$ with zero-based $j$. For Wang's pure holomorphic integral the large-$L$ upper faces vanish. Indeed the omitted edge contributes a differentiated $H_L$ tending to zero in every compact-support test seminorm after multiplication by $\Phi$. The remaining graph distributions are equicontinuous on that support by the large-$L$ distributional limit. One can obtain the limit by splitting each time interval at one. Above one each ordinary propagator integrand and all fixed spatial derivatives on compact sets are bounded by $C t^{-d-1}$, and below one the [finite-time pushforward](extension.md) applies componentwise.

Consequently the corrected Cor. 6 with Wang's current convention is

$$
(\bar\partial W_0^\infty)(\Phi)=
-\lim_{L\to\infty}
\sum_{\substack{A\in\operatorname{Laman}(\Gamma)\\\mathrm{lower\ faces}}}
(-1)^{\sigma+s}\int_{P_A\times T_B} I(\Phi).
$$

An edge set carries its incident vertices. The sparsity test must exclude one-vertex subgraphs, as in Wang–Williams lines 2340–2349. Including those literally in Wang's definition forces $d\ge d+1$. Only connected tight collapses survive by the degree argument below. At one edge the displayed answer is $-2\mathrm i$ and Wang's is $+2\mathrm i$.

For the separate cutoff test use the ordered two-edge path with differences $w,v$ in complex dimension one. Take $\Phi=f(w)dw\,v\theta(v)dA(v)$ times a unit root density, with $f$ as above and $\theta\ge0$ smooth, nonzero, supported in $1<|v|<2$. Only $w=0$ contributes. Its unsigned product integral is

$$
\frac{2\mathrm i}{\pi}\int\theta(v)e^{-|v|^2/(2L)}\,dA(v).
$$

Its imaginary part is strictly increasing in $L$. The printed right side leaves $L$ free.

## Composition

Write $O_\Gamma(\Phi)=\int_{P_{\Gamma_1}}I(\Phi)$ on the full front, as in Wang lines 1782–1787. Let $C_A$ denote exactly Wang's composition at lines 2170–2179. Its prefactor is $(-1)^{(r-1)s}$ and its order is outer projective integral, outer spatial integral, inner projective integral, inner spatial integral, with $F_AF_B\Phi$ in that order. Here $F_B$ still uses all original vertices. At positive complementary times it is smooth, so the inner front acts on $F_B\Phi$ by the same compact-test calculation. The Leibniz rule produces finitely many derivatives of the remaining edges and test. Their smooth pushforwards extend this equality to the outer front. All spatial dimensions are even. On the projective boundary the inner times are removed first. Their ordinary wedge order is $\omega_A\omega_B$. Reordering the original $F$ to $F_AF_B$ contributes $\varepsilon_A^d$, whereas lines 2042 and 2155 use $(-1)^{d\sigma}$.

$$
\begin{aligned}
\int_{\text{outward face }A}I(\Phi)
&=\varepsilon_A^{d+1}(-1)^{r+1+(r-1)s} C_A
=(-1)^{(d+1)\sigma+drs+m+1} C_A,\\
O_\Gamma(\bar\partial\Phi)
&=(-1)^{dm}\int_{\partial P_{\Gamma_1}} I(\Phi),\\
(-1)^{(d-1)m}O_\Gamma(\bar\partial\Phi)
&=-\sum_{\substack{A\in\operatorname{Laman}(\Gamma),\,s>0\\\mathrm{projective\ faces}}}
(-1)^{(d+1)\sigma+drs} C_A .
\end{aligned}
$$

In (4.6) the raw multiplier is printed as $(-1)^m$. The total integral vanishes, so the two integrated sides there are zero. A global sign is immaterial for that zero. The relative factor $(-1)^{drs}$ in (4.7) can vary with the face. [Two direct nonzero tests](composition.md) detect the difference without assuming Stokes. The whole set $A=\Gamma_1$ has no complementary projective simplex and is excluded. Reorienting every $j$-edge simplex by $(-1)^{d\binom j2}$ would absorb this relative sign since $\binom m2-\binom r2-\binom s2=rs$. That convention conflicts with the positive full-collapse cube face when $d\binom j2$ is odd.

## Comparison with the canon

Restore $B$ as the grounded incidence matrix. For a connected piece with $h=|\Gamma_0|-1$ nonroot vertices let $k=dh$ and $n=m-h$ be its loop number. Denote the paper's holomorphic edge coordinates by $y_{\rm W}=t^{-1}\rho\bar w/2$, where $t$ is diagonal. Set $\xi=\rho^{\mathsf T}y_{\rm W}=\Lambda\bar w/2$, $\Lambda=B^{\mathsf T}t^{-1}B$. Thus $y_{\rm W}=-y(\xi)$ and a head derivative gives $-y_{\rm W}=y(\xi)$. The source order of the holomorphic test differentials is vertex then direction.

On the full front only the component with all $k$ relative antiholomorphic differentials in the edge product remains. Indeed $d\bar w=2d(\Lambda^{-1}\xi)$ in the exterior expansion. Both $\Lambda^{-1}$ and its tangential derivatives vanish at the common zero scale, while the normalized Gaussian and all polynomial moments in $\xi$ have smooth limits by [the extension calculation](extension.md). The remaining time degree must be $dm-k=dn=m-1$. A connected subgraph with $d\ell(S)\ge |S|$ has at most $d(|V(S)|-1)+|S|-1<d|S|$ independent differentials by common rescaling of its times and relative conjugate coordinates. Disconnected pieces supply an independent rescaling per component. Hence only the connected Laman pieces contribute. The surviving spatial derivatives are holomorphic. On $\bar\partial\Phi$ the sole possible antiholomorphic derivative is a root derivative, whose compact integral vanishes.

Choose the [canon cycle basis](../../foundations/text/sections/s02_definitions.tex) $C$ and a left inverse $R$ of $B$ supported on a tree. The canon uses $\chi_\Gamma=1$ at positive loop order and $\chi_\Gamma=\operatorname{sgn}\det B^{\mathsf T}$ for a tree. Subtract tree rows from cycle rows to obtain a complementary unimodular minor, hence $|\det\binom RC|=1$. Also $\det\binom RC=\chi_\Gamma$ because its product with $(B,C^{\mathsf T})$ has determinant $\det(CC^{\mathsf T})>0$. With $y(\xi)=R^{\mathsf T}\xi+C^{\mathsf T}J$, the change of variables to $y_{\rm W}$ has sign $(-1)^{dm}\chi_\Gamma^d$. Switching $dJ$ from cycle-first to direction-first contributes $(-1)^{\binom n2\binom d2}$, and at fixed $\xi$ the cycle equation $Cty=0$ gives $dJ=-(CtC^{\mathsf T})^{-1}C\,dt\,y$, hence $\bigwedge_{i,r}dJ_r^i=(-1)^{dn}\Omega_\Gamma$. The combined sign is $(-1)^{k+\binom n2\binom d2}\chi_\Gamma^d$.

For $\Phi=f(w)d^kw$ times a compact unit root density, moving $d^kw$ past $dn$ times costs $(-1)^{kdn}$. Also $d^k\bar w\wedge d^kw=(-1)^{\binom k2}(2\mathrm i)^k d{\rm Leb}$. The Gaussian integral cancels the Jacobian $\det(\Lambda/2)^d$ and contributes $\pi^k$. Integration by parts replaces $\xi$ by $\partial_w$ on $f$. With the [canon ordered kernel](../../foundations/text/sections/s09_quantization.tex) and the original decorations,

$$
O_\Gamma(\Phi)=
(-1)^{k+kdn+\binom k2}(2\mathrm i)^k\pi^{-dn}
\widehat{\mathcal K}_\Gamma(\partial_w) f(0).
$$

For two tight factors of loop orders $a,b$ let $n=a+b$, $r=da+1,\ s=db+1$, $k_A=d(r-a),\ k_B=d(s-b),\ k=k_A+k_B$. In $C_A$ multiply the two preceding scalar factors by $\pi_V^d(-1)^{(r-1)s+k_A ds}$. Here $\pi_V$ is the canon's vertex permutation. The exponent includes moving the $k_A$ holomorphic differentials past $ds$ edge differentials. Hitting the outer Gaussian shifts the inner vertex source to

$$
\lambda_v^A=\lambda_v-
\sum_{\substack{f\notin A\\\mathrm{edges}}}B_{fv}y_f^{G/A}.
$$

Since $k_A\equiv k_B\equiv d\pmod 2$, the corrected summand $(-1)^{(d+1)\sigma+drs}C_A$, divided by the common scalar
$(-1)^{1+dn+\binom k2+\binom d2\binom n2}(2\mathrm i)^k\pi^{-dn}$,
is precisely

$$
\varepsilon_A^{d+1}\pi_V^d(\chi_A\chi_{G/A})^d
(-1)^{\binom d2 ab}\,
\mathcal K_{G/A}[\mathcal K_A]\bigl(\partial_w\bigr) f(0).
$$

This is the $T=0$ graph identity with the canon's ordered composition. It does not determine field-dependent Wick factors.
