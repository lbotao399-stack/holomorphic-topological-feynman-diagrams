# Nonresonant unwindowed two-site momentum removal

This extends the genuine two-site Ward identity of [the two-site Ward formula](TWO_SITE_PARALLEL_JUNCTION_WARD.md) from localized Schwartz sources to independent plane-wave momenta. Use the same rank-two graph, order, holomorphic divergence, Neumann fold, and real anchor height \(A\ge0\). On the branch interior x use \(\cos(qx)\) and at the junction u use \(\cos(pu)\). Assume
\[
p\ne0,\qquad q\ne0,\qquad p+q\ne0,\qquad p-q\ne0 .
\]
These exclusions concern the proof of oscillatory tail removal, not a claim of divergence on the resonant sets.

At fixed \(A,p,q\) under these conditions the full lower-chain amplitude has a jointly removed limit. It is the same spatial and angular kernel (1)–(2) of the two-site note with the two cosine profiles, interpreted as a **smooth-cutoff oscillatory integral in the two spatial variables**. The orientation and the factor \(-\lambda_2/(2\pi)\) in that formula are unchanged. It is not an absolutely convergent spatial integral in this setting. The proof never assigns a Fourier value to an unbounded real-time box before controlling its spatial tails.

## Directional bulk estimates

Expand the profiles into the four exponential modes, with frequency vector \(\xi=(q',p')=(\pm q,\pm p)\) in coordinates \(z=(x,u)\). The derivative of either source only inserts a scalar \(iq'\) or \(ip'\), so consider one time-integrated scalar Ward coefficient \(K_{\varepsilon,L}(x,u)\) independent of the source frequencies (including the holomorphic coefficient and finite split widths). The heat residuals are \(A-x\), \(A-u\), \(x-\sigma u\), \(A-\tau u\). The absolute time estimate of the Schwartz proof gives \(C/(|A-x|+|A-u|)\) for every such coefficient, uniformly in cutoffs, since the holomorphic \(ds\) slot forces the single spatial heat slot to lie among a,b,d.

Outside a ball of radius depending on A, choose a finite smooth angular partition near the three lines \(x=0\), \(u=0\), \(x-\sigma u=0\), and on the complement. Neighborhoods of their angular directions can be chosen disjoint and thin. In each line cone the corresponding heat residual(s) may be small, but all others are bounded below by \(c|z|\). For \(x=0\), take the tangent derivative \(\partial_u\) preserving the residual \(A-x\); for \(u=0\) use \(\partial_x\), preserving both residuals involving only u; for \(x-\sigma u=0\) use \(\partial_u+\sigma\partial_x\), preserving that residual. On the complement all residuals are large and any of these derivatives with nonzero phase suffices. The frequency pairings are, respectively, \(p'\), \(q'\), and \(p'+\sigma q'\), all nonzero by hypothesis.

For \(j\le2\), when a heat residual is differentiated in one of these cones, the j-th derivative of either \(D_T(v)=T^{-1/2}e^{-v^2/T}\) or \(F_T(v)=vT^{-3/2}e^{-v^2/T}\) is bounded in absolute value by \(C_j|v|^{-j}\) times the corresponding absolute undifferentiated heat factor with a weakened Gaussian \(e^{-v^2/(cT)}\). This follows by the product rule, absorbing the bounded-polynomial factors in \(v/\sqrt T\); it is used only for \(|v|\gtrsim |z|\). The preserved residual is not differentiated even where it vanishes. The same Laplace time integral bounds apply to the weakened Gaussian. Thus for the chosen direction V,
\[
 |V^j K_{\varepsilon,L}(z)|\le C_j |z|^{-1-j},\qquad j=0,1,2
\]
on the corresponding cone; differentiated angular cutoffs obey the same extra inverse-radius factors. These are bounds on the actual finite-cutoff coefficients and do not require first proving global smoothness of the removed kernel across a line.

For a smooth tail cutoff supported on \(|z|\ge M\), with derivatives of order j bounded by \(C_j |z|^{-j}\), integrate twice along V. The two-dimensional tail error is at most
\[
 \frac{C}{|\xi\cdot V|^2}\int_{|z|\ge M}|z|^{-3}d^2 z
 \le \frac{C}{|\xi\cdot V|^2 M},
\]
uniformly in both Schwinger cutoffs. For each positive finite box the coefficients have a spatial Gaussian cutoff at infinity, so there is no far boundary term. If defining the removed kernel by smooth spatial truncations, the same estimate proves independence of the chosen family of smooth radial cutoffs. We do not require sharp-disk convergence.

On every fixed compact spatial set, the absolute time bounds of the two-profile proof remove the two cutoffs and justify the exact common-time scale integral \(\mathcal E^{-2}\). The uniform far estimate just proved then identifies the oscillatory Fourier limit of the entire bulk. More quantitatively, with an arbitrary exponent \(0<\alpha<1/2\), the time error on \(|z|\le 2M\) is bounded by
\[
 C\left[\varepsilon^\alpha(1+M)^{1-2\alpha}
       +L^{-\alpha}(1+M)^{1+2\alpha}\right].
\]
Indeed the small-time bound is the integral of \(C\varepsilon^\alpha |v|^{-2\alpha}/R\), \(R=|A-x|+|A-u|\), and the large-time bound has the respective factors \(R^{-1+2\alpha}\) or \(|v|^{2\alpha}/R\). On each large dyadic annulus the linear distance singularity contributes the factor \(M^{-2\alpha}\) after scaling; it is integrable transverse to the distance line because \(2\alpha<1\). Near the joint coincidence the same condition gives local integrability. Choose \(M\) comparable to the smaller of \(\varepsilon^{-\alpha/(2-2\alpha)}\) and \(L^{\alpha/(2+2\alpha)}\) when the cutoffs are sufficiently removed. The resulting bulk error is \(O(\varepsilon^{\alpha/(2-2\alpha)}+L^{-\alpha/(2+2\alpha)})\) with constants depending on the fixed frequency pair and anchor.

## Upper flux rate

Rescale the upper time to one. Then the spatial frequency is \(\sqrt L\,\xi\), the anchor is \(A'=A/\sqrt L\), and all base times are bounded by two. For positive cutoffs the time-integrated scalar upper kernels satisfy
\[
 |U(x,u)|\le C e^{-c[(x-A')^2+(u-A')^2]}
 \left(1+\frac1{|x-A'|+|u-A'|}\right).
\]
This is the upper time-majorant proof in the two-profile note with half of each heat Gaussian retained. The two anchor-adjacent residuals \(A'-x,A'-u\) give the joint spatial Gaussian. On the upper Y charts the same short-time Laplace bound gives the reciprocal or logarithmic factor; on the other charts the reciprocal bound is unnecessary but also valid. The constants are uniform in the lower cutoff and bounded scaled anchor. Outside the four strips \(|v|\le\delta\) corresponding to heat residuals, the derivative along the phase direction costs at most \(C/\delta\) times this same integrable envelope (use the one-derivative heat estimate above). Removing the strips by smooth cutoffs also costs \(C/\delta\) in the derivative bound. Their total mass against the envelope is \(O(\delta[1+\log(1/\delta)])\): on the ball of radius O(δ) about the possible reciprocal singularity it is O(δ); through successive annuli up to radius one, a strip has area O(δr) and the reciprocal factor is O(1/r). Gaussian tails handle the rest. One integration by parts outside the strips costs \(C/(\delta\sqrt L|\xi|)\). Choosing \(\delta=(\sqrt L|\xi|)^{-1/2}\) yields a uniform outward upper bound \(O(L^{-1/4}(1+\log L))\) at fixed nonzero \(\xi\). Thus the upper chain vanishes and the lower chain converges jointly to the oscillatory Ward formula above.

The finite-box sign and source factors are already checked in TWO_SITE_PARALLEL_JUNCTION_WARD.md: 48 exact complex-Gaussian differential identities and four independent lower/upper/bulk quadratures, including truly independent \(p,q\) and the one-site overlap. The new analytic bounds prove removal for nonresonant unwindowed inputs; they do not extrapolate that proof to \(p=\pm q\), where the tangent differentiation along a small-residual cone loses its oscillatory phase.

The [resonant completion](TWO_SITE_RESONANT_FOURIER.md) proves convergence on the excluded lines and continuity everywhere for this same graph.
