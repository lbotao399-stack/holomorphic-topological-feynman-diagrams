# Boundary cycles and physical coefficients

## Half-line convolution

Use the [wall forms of §4](../../foundations/text/sections/s04_representation.tex) in a directed cycle of length $m\ge2$ at zero normal momentum. At vertex $v$, the projected source is $(1+\eta_{v-1}\eta_v)/2$. A change of sign kills the projected integrand.

For constant $\eta$, all $m$ real rows must supply $du$. The closed heat form with $du-u\,dt/(2t)$ and the reduced one with $du-u\,dt/t$ give the same coefficient. Of the two permutations contributing to this real determinant the diagonal contributes $1$ and the cyclic shift contributes $-\prod_e\sigma_e$. Only odd numbers of reflected edges contribute, with weight $2\eta$.

Write $K_t(x)=e^{-x^2/t}/\sqrt{\pi t}$ and $K_t^\pm(u,v)=K_t(u-v)\pm K_t(u+v)$. The odd-image sum is the difference of products. Integrating in all vertices except the first gives, with $U$ the sum of the edge times,

$$
\begin{aligned}
\int_0^\infty K_t^\pm(u,v)K_s^\pm(v,w)\,dv&=K_{t+s}^\pm(u,w),\\
R&=\eta\int_0^\infty\big(K_U^+(u,u)-K_U^-(u,u)\big)\,du
=2\eta\int_0^\infty K_U(2u)\,du=\frac{\eta}{2}.
\end{aligned}
$$

The first equality follows by reflecting the second half of the full-line convolution. The subtraction precedes the last integral. The two individual traces on the half-line diverge.

**Control for 10.3.** Remove the projection on $C_2$, with times $(3,1)$ and signs $(1,-1)$. The two positive determinants send the first quadrant to sectors bounded by the columns of the signed difference matrix scaled by the inverse square roots of the times. The cosines are $-1/2,1/2$, so the literal value is

$$
\frac{2\pi/3-\pi/3}{2\pi}=\frac16,\qquad R_{\rm projected}=0.
$$

**Control for 10.8.** For the line at height $h$ and the ray, put $r=|z|>0$. Integration over the line uses $\int_{\mathbb R}(s^2+r^2)^{-2}ds=\pi/(2r^3)$. The ray then gives

$$
\begin{aligned}
\frac{\bar z}{2}\left(\int_{-h}^{\infty}-\eta\int_h^\infty\right)
\frac{du}{(u^2+r^2)^{3/2}}
&=\frac{(1-\eta)+(1+\eta)h/\sqrt{h^2+r^2}}{2z}.
\end{aligned}
$$

For $\eta=+1$ and $h>0$ this is nonzero. The zero in the odd channel belongs to the projected source at zero momentum.

## Ordered wheel

For $T=1$ take $m=H+1$. In the edge-major wedge the new normal row crosses $H$ earlier rows per pair of edges. Moving its integrated block past $H^2$ holomorphic fibre columns costs an even $mH^2$ crossings. Thus

$$
s_H=(-1)^{H\binom{H+1}{2}},\qquad
\omega_\partial^{(H,1)}=s_H\frac{\eta}{2}\omega^{(H,0)} .
$$

For $T\ge2$, a remaining real direction with its common root fixed at zero has a single real time coefficient. Its centered first moment vanishes on both sides.

Use the [physical holomorphic convention U](../../physics/NORMALIZATION.md), edges $0,\ldots,H$ in cyclic order, root $H$, external momenta $\lambda_v$ in balance, $\Delta=\det(\lambda_0,\ldots,\lambda_{H-1})$. For exponent $-|z|^2/(4t)$ the mean of $\bar z_e/t_e$ is $4y_e$. There are no connected moments between two barred variables. The currents obey

$$
y_e-y_{e-1}=\lambda_e,\qquad
\sum_{\substack{e=0,\ldots,H\\\mathrm{edges}}}t_e y_e=0 .
$$

On the facet omitting $dt_j$, add the earlier blocks of $H$ rows to the last block, annihilating its vertex columns. The remaining vertex determinant is one. The time block has determinant

$$
(-4)^H\det(y_0,\ldots,\widehat y_j,\ldots,y_H)
=(-1)^j4^H\frac{t_j}{U}\Delta .
$$

Indeed the uncentered successive partial sums with closing value zero give determinant $\Delta$ after omitting the last column. Centering is a rank-one update with determinant $t_H/U$. The other maximal minors follow from the weighted relation.

The time component is $-dt\wedge P$. Moving the $H$ times to the end and using the heat insertion sign $(-1)^{(H-1)j}$ multiplies the determinant by $(-1)^{H^2+(H-1)\binom H2+j}$. Interleaving the vertex volumes gives $(-1)^{H^2\binom H2}$. The Gaussian contributes $U^{-H}/(\sigma_H(4\pi)^H)$ with $\sigma_H=(-1)^{\binom H2}(-2i)^H$. The signed facet and the ordered heat coefficient are therefore

$$
\begin{aligned}
&\frac{\Delta}{(2\pi i)^H}\frac{t_j}{U^{H+1}}\prod_{e\ne j}dt_e,
\qquad
\int_{[\varepsilon,\infty)^H}\frac{\varepsilon}{U^{H+1}}\prod_{e\ne j}dt_e
=\frac1{(H+1)!}\quad(t_j=\varepsilon),\\
&\frac{F_H}{\Delta}=\frac1{H!(2\pi i)^H},\qquad
s_H\frac{\eta}{2}\frac{\mathcal S_H F_H}{\Delta}
=s_H\frac{\eta}{2}\frac{\mathcal S_H}{H!(2\pi i)^H}.
\end{aligned}
$$

The integral follows by $H$ successive antiderivatives. Here $\mathcal S_H$ is the colour supertrace polynomial. The last expression is the ordered coefficient in [10.6](../../foundations/text/sections/s10_worked.tex). [wall.py](wall.py) checks all 27 heat facets and 1,536 full wall determinants with $1\le H\le6$, including every image pattern.

## Inverse Dolbeault determinant

Take the [sign convention](../../physics/sign/SIGN.md) $O_1=\delta_c\log Z$, $Z=\operatorname{Ber}(\bar\partial+\rho(A))^{-1}$. It suffices to polarize the diagonal commuting background to determine the symmetric polynomial. For real Fourier momentum $K$ use the complex components $\kappa_j=K_{x_j}-iK_{y_j}$. The Dolbeault propagator is $-2i\,\iota_\kappa/|K|^2$, where $\iota$ contracts an exterior form. Write $\epsilon_{\bar q}$ for exterior multiplication by the source one-form of components $\bar q$.

In the cyclic trace of $m=H+1$ propagators label the mean complex momenta $p_1,\ldots,p_m$ after completing the square. The positive Schwinger fractions $x_j$ sum to one. The outgoing differences $q_j=p_j-p_{j+1}$ obey $p_{m+1}=p_1$. The ghost occupies slot $m$ and gives the additional factor $i/2$ from $\bar\partial c$. Define the Gaussian shift and momentum determinant at this step by

$$
\sum_{\substack{j=1,\ldots,m\\\mathrm{propagators}}}x_jp_j=0,\qquad
\mathcal F=\sum_{\substack{j=1,\ldots,m\\\mathrm{propagators}}}x_j|p_j|^2,\qquad
\Delta=\det(q_1,\ldots,q_H).
$$

Connected contractions of two complex loop momenta vanish. In the supertrace on the exterior algebra only terms with exactly one contraction between a multiplication in slot $j$ and a later interior in slot $k$ survive. With none there are $H+1$ interiors. With more than one, an unused exterior direction gives zero supertrace. The two cofactors are

$$
\det(p_1,\ldots,\widehat p_k,\ldots,p_m)=(-1)^{m-k}x_k\Delta,\qquad
\det(q_1,\ldots,\widehat q_j,\ldots,q_m)=(-1)^{m-j}\Delta .
$$

The signs of the remaining normal ordering and the top exterior trace are $(-1)^{\binom H2+1+j-k}$ and $(-1)^{\binom H2}$. Including the two minors gives a minus sign. The contracted components use the Euclidean Hermitian metric. Thus

$$
\begin{aligned}
\operatorname{str}_{\Lambda}\prod_{j=1}^m
(\iota_{p_j}\epsilon_{\bar q_j})
&=-|\Delta|^2\sum_{\substack{1\le j<k\le m\\\mathrm{ordered\ contractions}}}x_k\,p_k\cdot\bar q_j\\
&=-|\Delta|^2\sum_{\substack{k=1,\ldots,m\\\mathrm{propagators}}}x_k\,p_k\cdot(\bar p_1-\bar p_k)
=|\Delta|^2\mathcal F .
\end{aligned}
$$

The Gaussian and $m$ Schwinger parameters leave radial measure $R^{m-1-H}dR=dR$. For generic waves the integral of $\mathcal F e^{-R\mathcal F}$ is one. The simplex volume is $1/H!$ and the $H!$ source permutations agree. On the target functional $\int c(\partial A)^H$ the same polarization gives $H!|\Delta|^2$ after removing the common momentum delta function, since $(-1)^{\binom H2}(i/2)^H\sigma_H=1$. Differentiating $-\operatorname{Str}\log(1+PA)$ cancels the cyclic divisor. Per unit trace,

$$
\kappa_H^{\rm tw}
=\frac{(-1)^m(-2i)^m(i/2)\pi^H}{(2\pi)^{2H}H!}
=-\frac{(i/2\pi)^H}{H!}
=\frac{(-1)^{H+1}}{H!(2\pi i)^H}.
$$

For the ordered pure-ghost polynomial $\omega_1$ and the symmetric transgression polynomial $P^{\rm tw}_{H+1}$, polarization and the $H+1$ placements of the ghost give

$$
\omega_1=H!\mathcal S_H F_H
=(-1)^{H+1}(H+1)!\Delta P^{\rm tw}_{H+1},
\qquad
(H+1)P^{\rm tw}_{H+1}=\mathcal S_H\kappa_H^{\rm tw}.
$$

In particular $H=2$ gives $F_2/\Delta=-1/(8\pi^2)$ and $\kappa_2^{\rm tw}=+1/(8\pi^2)$.

**Additional product-complex assumption.** If the half-line theory is the tensor product with the absolute ($\eta=-1$) or relative ($\eta=+1$) de Rham complex, take tangential sources independent of the normal coordinate. Normal contractions strictly lower normal form degree and vanish in a cyclic supertrace. The surviving tangential factors are even. Normal heat on degree zero has scalar image sign $-\eta$, and degree one has sign $\eta$. Their integrated diagonal difference is $-\eta/2$, by the convolution above. The coefficient in this determinant is $-\eta\kappa_H^{\rm tw}/2$. Assigning it to a general wall theory would require its field and measure conventions. The ordered coefficient in 10.6 alone supplies the wedge sign.

[determinant.py](determinant.py) expands all exterior operators over Gaussian integers represented by real block matrices. It tests 306 ordered supertraces, with ten additional tests of the normal grading.

## Four-dimensional spokes

For [10.17](../../foundations/text/sections/s10_worked.tex) the even functional derivative has kernel $\delta^B_A\prod_{I=1}^3(\theta_I-\theta'_I)$. Extracting the $\theta'$ monomial on the left gives the components

$$
x_1\longmapsto-\theta_2\theta_3,\qquad
x_{23}\longmapsto\theta_1 .
$$

The two assignments give $-2$ and the one-loop fan volume is $1/2$. A spoke contracts a lower index of $c_{ADR}$ with a derivative carrying a lower colour index. It requires $g^{AB}\delta/\delta C^B$, with $g^{AB}$ inverse to $g_{AB}=-2\operatorname{tr}_{\mathbf2}(e_A e_B)$ in the basis $e,h,f$. Then

$$
\begin{aligned}
-g^{AB}c_{ADR}g^{RR'}c_{BR'E}
&=-\operatorname{tr}_{\rm ad}(\operatorname{ad}_D\operatorname{ad}_E)=2g_{DE},\\
\tilde Q_1(g_{AB}x_1^A x_{23}^B)
&=2g_{DE}\,\partial x_\emptyset^D\cdot\partial x_\emptyset^E .
\end{aligned}
$$

The dot contracts the spinor derivatives with the antisymmetric tensor of 10.17. With $x_{23}=-\beta_1$, $x_\emptyset=igc$ the scalar in $Q_1(\gamma^1\cdot\beta_1)$ is

$$
\frac i2\frac{-i}{32\pi^2}\,2\,(-1)(ig)^2=\frac{g^2}{32\pi^2}.
$$

[Konishi replay](konishi.py) gives $(ef,hh)=(-4,-8)$ after raising the spokes. Literal component multiplication without the two inverse metrics in the original display gives $(-40,-32)$.
