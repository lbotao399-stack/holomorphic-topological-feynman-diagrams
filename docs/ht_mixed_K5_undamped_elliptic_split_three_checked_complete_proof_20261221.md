# Directed actual undamped upper for the canonical mixed K5 period

This certificate bounds the complete undamped positive physical \(P+Q\) with no retained cutoff, no strip extrapolation, and no asymptotic correction. It keeps a strictly stronger angular inequality than setting the elliptic factor to one. The resulting comparison integral reduces to two hyperbolic sites and uses exact modular circle correlation of outward-quantized angular masses.

## Exact inequality before quadrature

After the full transverse/beta integration, the conditional kernel is \(4\mathcal E/(H_{xy}H_{xu})\) with \(\mathcal E=(4/\pi)\sqrt{2/H_{yu}}\,J(m,n)\), \(n=e^{-h_{xy}-h_{xu}-h_{yu}}\), and \(0\le n\le\sqrt m\). The triangle inequality gives \(n\le e^{-2h_{xy}}\). Dropping only the factor \(\sqrt{1-mv^2}\le1\) in \(J\), and using its independent pointwise cap one, gives
\[
 J(m,n)\le \min\left(1,\int_0^1\frac{\sqrt{1-v^2}}{1-nv^2}dv\right)
 =\min\left(1,\frac{\pi}{2(1+\sqrt{1-n})}\right).
\]
The right hand side is increasing in n (ordinary beta/Stieltjes identity). Therefore after the previously proved directed Busemann transfers \(u\to x\) at \(A_3\), and \(y\to u\) at \(A_0\), the physical *variable* integral is bounded by
\[
 32\pi^{3/2}\int_{H^2\times H^2} w_x(w)w_y(w')
 \,z\,\min\!\left(1,\frac{\pi}{2(1+\sqrt{1-z^2})}\right)
 \,dA_H(w)dA_H(w'),\quad z=e^{-d_H(w,w')}.
\]
Indeed the transferred u site is a Y-profile, with total \(\pi/4\). Transfers leave x weights \((3/2,3/2,1)\) and y weights \((1,1,1)\) over the boundaries \((A_0,A_3,A_5)\); this is the canonical mixed-cycle target from the label audit. The physical full value adds \(4\sqrt\pi(1+\pi^2/6)\).

## Radial–azimuth enclosure, including the entire rim

Use hyperbolic center radius \(\rho\), hemisphere height \(R=\operatorname{sech}\rho\) and planar radius \(b=\tanh\rho\). The local site factors per unit hyperbolic area are
\[
 w_y=\frac{R^3}{4\pi (1-b^2\cos^2\theta)(1-b\sin\theta)},\qquad
 w_x=w_y\,\frac{R}{2\sqrt{1-b^2\cos^2\theta}} .
\]
Set \(c=47/48\), \(\rho_i=-i\log c,\ i=0,\ldots,220\). In each annulus take the central radius \((\rho_i+\rho_{i+1})/2\), represented exactly via the appropriate power of c and a square root. Their two density log-Lipschitz constants are \(4,3\) by Busemann transfer, so replacing both radii by their centers in the density costs overall at most \(c^{-7/2}\). The full radial mass factor is \(\cosh\rho_{i+1}-\cosh\rho_i\), with no Jacobian approximation. Split azimuth into 512 equal bins; bound each site factor from above by its separate two denominator minima over that angle bin at the central radius. The extrema of sine and absolute cosine occur at endpoints, since their coordinate-axis critical points are aligned to bin boundaries. Directed cosines and sines at every bin boundary are replayed by a positive half-angle construction and interval rotation.

For pair cells of radial indices i,j and circular angular index separation k, a lower hyperbolic cosh is
\[
 \cosh\big(\max(0,|i-j|-1)(-\log c)\big)
 +\sinh\rho_i\sinh\rho_j\,[1-\cos(\max(0,\min(k,512-k)-1)2\pi/512)].
\]
This follows immediately from the hyperbolic law of cosines written with the radial difference. Both kernel factors are increasing in z as z ranges from zero to one, so this cosh yields a directed upper for their product. No bound on a derivative of the coincident kernel is needed.

For the exterior annuli put \(\varepsilon=2c^{220}/(1+c^{440})\). Drop \(J\le1\) and use \(e^{-h}\le\min(R/R',R'/R)\). The y height marginal is exactly \(dR/(1+R^2)\), while the x marginal is at most \(dR/[2(1+R^2)]\). Integrating the union where one height is below \(\varepsilon\) against the ratio, using both directions and the larger height density upper, gives exterior physical upper
\[
 16\pi^{3/2}\,\varepsilon^2(1+\log(1/\varepsilon)).
\]
The replay only uses \(\log(1/\varepsilon)\le 220/47\). Thus no true physical angular or height endpoint is dropped.

## Exact circular correlation and numerical error model

At each central-radius annulus, round both directed positive azimuthal cell masses upward to integers after multiplying by \(10^8\). For each pair of annuli, calculate their circular correlation by two length-512 number-theoretic FFTs over prime fields \(998244353\) and \(1004535809\). Both moduli accept a primitive 512th root from generator 3. Fourier-space multiplication uses the reflected index for the second site. The complementary CRT uniquely recovers every nonnegative integer output because \(P_1P_2\) strictly exceeds the product of the two maximum integer mass row sums, checked on every replay. Consequently no numerically delicate signed Fourier cancellation is assigned an error. Multiply each exact correlation by its positive angular-radial kernel upper, add all terms with directed arithmetic, divide by \(10^{16}\) and multiply by the normalization and radial Lipschitz multiplier. All other operations use binary64 interval bounds wider than four ulps (also verified by comparing angular endpoint coincidences at exact axes); standard IEEE square root, no decimal transcendental functions, and no fast-math reassociation. The interval for pi can be certified by the ordinary rational Machin series, as in the previous angular checks.

Replay the accompanying C++ with g++ -O3 -std=c++17 -fno-fast-math. The output reports the compact and rim variable contributions and the final upper after adding the analytic constant.


## Sharpened replay: integrate annular Lipschitz variation and the elliptic factor

The final replay replaces a global \(c^{-7/2}\) radial density penalty by exact annular averaging separately for Lipschitz constants \(L=4,3\). If \(d=-\frac12\log c\) is a half-width and \(\bar\rho\) is any annular center, the ratio of the \(e^{L|\rho-\bar\rho|}\)-weighted annular mass to the ordinary annular mass equals
\[
 A_L=\frac{\int_0^d e^{Lt}\cosh t\,dt}{\sinh d}
 =\frac{1}{2\sinh d}\left[
   \frac{e^{(L+1)d}-1}{L+1}+\frac{e^{(L-1)d}-1}{L-1}\right].
\]
This follows by exact symmetry under \(\rho=\bar\rho\pm t\); all exponentials are integer powers of \(c^{-1/2}\) and evaluated by directed arithmetic. Replace the old radial factor by \(A_4A_3\).

Furthermore \(J(m,n)\le j(n):=J(n^2,n)\) because \(m\ge n^2\); \(j(n)\) is increasing since
\[
 \partial_n\log \frac{\sqrt{1-n^2v^2}}{1-nv^2}
 =\frac{v^2(1-n)}{(1-n^2v^2)(1-nv^2)}\ge0 .
\]
The v-integrand is nonincreasing for all \(0\le n\le1\) by the usual elliptic endpoint monotonicity (log-derivative compares \(2n/(1-nv^2)\) with \(1/(1-v^2)+n^2/(1-n^2v^2)\), and \(2n\le1+n^2\)). Thus at each of 1025 rational n values take a directed upper left Riemann sum with 128 bins including \(n=1\) separately as one. In each pair angle cell, round its upper \(e^{-2h_{xy}}\) up to the table. Take the minimum of this sharper tabulated upper and the earlier elementary Stieltjes bound. Both parameters and all grid endpoints are rationally certified; no signed elliptic expression, numerical derivative, or asymptotic is used.


## Final balanced Busemann transfer

In the unbalanced reduction above, x,y are not the same profile. A positive redistribution along the same two directed hyperbolic inequalities is strictly stronger numerically. Write \(P_A=e^{-\beta_A}\). Replace them by
\[
 e^{-h_{xu}}\le (P_{A_3}(x)/P_{A_3}(u))^{5/8}
                  (P_{A_0}(u)/P_{A_0}(x))^{3/8},
\quad
 e^{-h_{yu}/2}\le(P_{A_3}(y)/P_{A_3}(u))^{1/8}
                  (P_{A_0}(u)/P_{A_0}(y))^{3/8}.
\]
Each factor is admissible by the same unit-Lipschitz Busemann bound, with exponents summing to the kernel's available power. The original site exponent triples over \(A_0,A_3,A_5\) are
\((3/2,1/2,1),(3/2,1,1),(1/2,2,1)\) for x,y,u. Therefore the kept x,y profiles are the same \((9/8,9/8,1)\), and the integrated u profile is \((5/4,5/4,1)\). Gaussian/elliptic pair kernels are unchanged.

For a symmetric profile \((d,d,1)\), the total site mass over H² is
\[
 I(d)=2^{-2d}\sqrt\pi\,\Gamma(d-1/2)/\Gamma(d)
      =2^{-2d} B(d-1/2,1/2).
\]
This follows by writing upper-half-plane profiles as \(z^{2d+1}/(2^{2d}(x^2+z^2)^d((x-1)^2+z^2))\), multiplying \( (2/\pi)z^{-2}\) from the measure, and applying the beta identity for the two fixed anchors. For \(d=5/4\), substitute \(t=1-q^2\) to get \(2^{-3/2}\int_0^1(1-q^2)^{-1/4}dq\). The replay uses monotone right sums on the first 8191 of 8192 q intervals, and the upper \(\int_{1-1/8192}^1(1-q)^{-1/4}dq=(4/3)(1/8192)^{3/4}\) on the last. All numbers are certified by successive square roots, not numerical Gamma evaluation. The physical prefactor becomes \(128\sqrt\pi\,I(5/4)\).

The two balanced site factors equal the original Y profile multiplied by \([R/(2\sqrt A)]^{1/4}\), with \(A=1-b^2\cos^2\theta\), so the same atomized circle correlation certifies their angular projection; both annular Lipschitz constants are \(13/4\), and the exact annular averaging ratio applies with square-root-generated quarter powers. Globally this correction to Y is at most \(2^{-1/4}\), so the physical rim is bounded by the new prefactor times \(2^{-1/2}\varepsilon^2(1+\log(1/\varepsilon))\). All remaining ingredients are as in the preceding replay.

Directed cold replay (220 annuli by 512 angles, CRT row maxima 588504,588504): compact variable upper 5.16479722103026, complete rim upper 0.14648320769917, exact analytic base upper 18.7520942887055, **physical actual undamped \(P+Q<24.063374717436\)**. The old canonical lower \(19.664971354448916\) remains unchanged. This actual upper is independent of all finite-K estimates and asymptotics.


# Retaining longitudinal transfer slack sharpens the actual undamped upper

This is an addendum to the balanced two-site undamped upper. It leaves the exact angular NTT/CRT grid, elliptic upper and full rim estimates unchanged, but improves the uniform constant multiplying both by retaining part of the exact two discarded moving-edge exponents. No finite spectral cutoff or asymptotic estimate enters.

In upper half-plane coordinates with boundary anchors \(A_0=0,A_3=\infty,A_5=1\), set \(x=e^s\sin\varphi,\ z=e^s\cos\varphi\), \(|\varphi|<\pi/2\), and \(l=\log\cos\varphi\). The two opposite boundary Poisson logarithms are \(s+l-\log2\) and \(-s+l-\log2\). For any pair their unit-Lipschitz property implies
\[
 h_{ij}\ge\max(|\Delta s+\Delta l|,|-\Delta s+\Delta l|)
          =|\Delta s|+|\Delta l|.
\]
At the balanced transfer coefficients \(5/8,3/8\) on xu and \(1/8,3/8\) on yu, the signed Poisson ratio exponents are \(\Delta s+\Delta l/4\) and \(\Delta s/2-\Delta l/4\), respectively. Dividing the exact \(e^{-h_{xu}-h_{yu}/2}\) by these transferred weights therefore leaves a factor at most
\[
 e^{-2(s_x-s_u)_+-(s_y-s_u)_+}.
\]
Both transverse corrections are bounded by one: the discarded exponent parts are \(-|\Delta l|-\Delta l/4\) and \(-|\Delta l|/2+\Delta l/4\). This strengthens the earlier replacement of the longitudinal factor by one.

After bounding the elliptic J from above as a function of \(h_{xy}\), the remaining pair factor, hyperbolic measure, and all three transferred profiles are invariant under the common reflection \(s\mapsto-s\); the opposite anchors are exchanged and the third is fixed. Average the remaining positive factor with its reflection. If their negative exponents are \(a,b\ge0\), then \(e^{-a}+e^{-b}\le1+e^{-a-b}\). Here \(a+b=2|s_x-s_u|+|s_y-s_u|\). Write \(\mu(s)ds\) for the u profile's longitudinal marginal. It is even and nonincreasing in \(|s|\) (see below). Layer cake bounds
\[
 \int \mu(s)e^{-2|s_x-s|}e^{-|s_y-s|}\,ds
 \le \int \mu(s)e^{-3|s|}\,ds=:I_{u,3},
\]
because every three-superlevel-set intersection is an intersection of intervals, with length maximal when their centers all agree. Consequently the exact uniform spare-site multiplier in the upper can be improved from \(I_u\) to \((I_u+I_{u,3})/2\). Uniformity in x,y lets this multiplier be used unchanged for the compact NTT part and bilateral radial rim.

## Positive 2D calculation of the spare-site moment

For the transferred u powers \((5/4,5/4,1)\), rely on exact polar area \(ds\,d\varphi/\cos^2\varphi\) and \(P_{A_5}=\cos\varphi/[2(\cosh s-\sin\varphi)]\). Setting \(t=\sin\varphi\) gives
\[
 \mu(s)=\frac2{\pi}\,2^{-7/2}\int_{-1}^1
          \frac{(1-t^2)^{1/4}}{\cosh s-t}\,dt
 =\frac1{\pi}\int_0^1 (1-v^4)^{1/4}
          \frac{2v^4}{\cosh s-1+2v^4}\,dv ,
\]
where the last equality uses \(t=1-2v^4\) and explicitly removes the angular endpoint singularity. This proves the asserted monotonicity of the marginal and also, independently, \(\mu(0)\le1/\pi\). On changing \(p=e^{-s}\), the damped moment is the exact positive compact integral
\[
 I_{u,3}=\frac2\pi\int_0^1p^2dp\int_0^1 (1-v^4)^{1/4}
       \frac{4pv^4}{(1-p)^2+4pv^4}\,dv .
\]
The ratio increases separately in p,v; the remaining v weight decreases. Directed upper sums keep exact p² mass on each of 512 intervals and take the opposite monotone v endpoints on 512 intervals, capped by the exact ratio maximum one. No remainder or divergent boundary contribution is discarded. The full \(I_u\) upper remains the independent balanced beta formula from the base proof.


# Retain both components of the transfer slack

This additive refinement of the longitudinal undamped upper uses no new pair grid. It bounds the spare site's attenuation uniformly, but conditions its \(s\) distribution on the exact transverse coordinate before evaluating that attenuation. Each bound is global over the physical rim.

In notation \(l=\log\cos\varphi\), put \(d_x=l_x-l_u,\ d_y=l_y-l_u\). The exact leftover transverse majorant in the two Busemann comparisons is
\[
 e^{-|d_x|-d_x/4-|d_y|/2+d_y/4}.
\]
The reflection in \(s\) does not change any l. After symmetrizing, the longitudinal factor is bounded by \(\tfrac12[1+e^{-2|s_x-s_u|-|s_y-s_u|}]\). For either of the two positive terms, apply Hölder weights \(2/3,1/3\) to the two factors with respective site centers \((s_x,l_x),(s_y,l_y)\). For the first term there is no s kernel. For the second, the normalized s kernel in both factors is \(e^{-3|s-s_j|}\). The two normalized l kernels have signed-distance exponents
\[
 K_x(d)=\exp[-\tfrac32(|d|+d/4)],\qquad
 K_y(d)=\exp[-\tfrac32(|d|-d/2)].
\]
Their rates on \(d>0\) are \(15/8,3/4\), and on \(d<0\) are \(9/8,9/4\) respectively. For any fixed transverse l, the conditional longitudinal density is even decreasing in \(|s|\); the convolution with \(e^{-3|s-s_j|}\) is therefore maximized at \(s_j=0\) by ordinary interval layer cake, independently of the transverse center.

## Explicit transverse marginal and tilted marginal

Set \(t=\sin\varphi\), and pair its signs since l is unchanged. Using the exact polar expression in the longitudinal proof, integrate
\[
 \int_{\mathbb R}\left[\frac1{\cosh s-t}+\frac1{\cosh s+t}\right]ds
 = \frac{2\pi}{\sqrt{1-t^2}}.
\]
For instance their sum \(2\cosh s/(\cosh^2s-t^2)\) admits the substitution \(\sinh s\). Thus with \(\theta=|\varphi|\in[0,\pi/2]\), \(R=\cos\theta\), the ordinary marginal is simply
\[
 dM(\theta)=\frac{\sqrt{\cos\theta}}{2\sqrt2}\,d\theta .
\]
For the \(e^{-3|s|}\)-weighted marginal, the same substitution with \(v=\sinh|s|/R\) gives the half-Cauchy conditional law \((2/\pi)dv/(1+v^2)\). Since \(v=\tan\psi\) for \(\psi\) uniform on \([0,\pi/2]\), the tilted marginal \(dM_3\) is \(dM\) times the exact s-conditional mean
\[
 \mathbb E_\psi\big[\sqrt{1+R^2\tan^2\psi}+R\tan\psi\big]^{-3}.
\]
This positive function is decreasing both in \(R\) and in \(\psi\). No angular corner exception remains, even as \(R\to0\).

Let \(M_x,M_y\) be the respective suprema over arbitrary transverse centers \(c\le0\) of \(\int K_x(c-l)\,dM\) and \(\int K_y(c-l)\,dM\); let \(M_{3,x},M_{3,y}\) use \(dM_3\). The spare upper is
\[
 \frac12\left[
 \min\left(I_u,\frac{2M_x+M_y}{3}\right)
 +
 \min\left(I_{u,3},\frac{2M_{3,x}+M_{3,y}}{3}\right)
 \right].
\]
Indeed Hölder first gives each geometric weighted product, bounded by its arithmetic weighted mean. The arithmetic replay also retains the alternative symmetric \(e^{-|d|}\) comparison before taking the minimum, justified by the weaker rates \(3/4,1/4\) from each separate slack and their corresponding Hölder weights.

## Directed 1D marginal maximizations

Use 512 equal angular cells and 1024 bins in \(R_c=e^c\in[0,1]\). In each fixed angular cell, integrate the normalized marginal by the upper height square root at the left endpoint; all cosine endpoints are computed by directed rotations with exact axes. For the tilted marginal, independently bound its positive conditional attenuation using the lower height on that angular cell and 512 left rectangular \(\psi\) means (only the endpoint bound is used, not a sampled expectation). In disjoint height and center bins, the maximum of the ratio \(\min(R/R_c,R_c/R)\) uses the nearest directed endpoints and the appropriate one of the four positive dyadic rates. If they overlap, use one. For all weighted powers use successive square roots; the worst center-bin sum is then a rigorous upper supremum. No kernel dependence on the x,y azimuth remains after these inequalities, so the original exact modular pair convolution proves the final undamped upper using this smaller spare multiplier.


# Full conditional one-sided slack: a single modular contraction

This uses the same balanced Busemann transfer and exact pair NTT as the earlier undamped upper. Unlike the reflected conditional-transverse bound, it no longer discards the sign of the longitudinal slack even inside the compact grid, and requires only one modular angular convolution.

Before any reflection or scalar upper, the spare factor is at most
\[
 \int d\mu_u\, e^{-2(s_x-s_u)_+-(s_y-s_u)_+}
          e^{-|d_x|-d_x/4-|d_y|/2+d_y/4},
 \qquad d_j=l_j-l_u .
\]
Apply Hölder \(2/3,1/3\) directly. Define
\[
 F_j(s_j,l_j)=\int d\mu_u\ e^{-3(s_j-s_u)_+}K_j(l_j-l_u),
\]
with the previously audited asymmetric kernels \(K_x,K_y\) (rates \(15/8,9/8\), and \(3/4,9/4\)). The compact factor is bounded by \(F_x^{2/3}F_y^{1/3}\), separable in the two retained site locations. No symmetrization or uniform maximum over their locations is used in this factor. The previously proved uniform asymmetric reflected bound is still used only on the complete discarded radial rim.

Condition on the spare \(\theta\in[0,\pi/2]\) in its exact transverse marginal \(dM=\sqrt{\cos\theta}\,d\theta/(2\sqrt2)\). Given \(R=\cos\theta\), the magnitude of \(\sinh s_u\) has the representation \(R\tan\psi\) with \(\psi\) uniform on \([0,\pi/2]\), and its two signs equiprobable. Put \(P=\sqrt{1+(R\tan\psi)^2}+R\tan\psi\). Then the exact conditional average of the one-sided factor is
\[
 \mathbb E_\psi\tfrac12[
      \min(1,(P/p_j)^3)+\min(1,(1/(Pp_j))^3)],\qquad p_j=e^{s_j}.
\]
Thus evaluate it by directed monotone positive rectangle sums: for the first term use the upper height in the spare θ bin and the right ψ endpoint; for the second use the lower height and left ψ endpoint. At the right ψ endpoint \(\pi/2\) use 1 for the first term. The condition \(p_j\) enters monotonically decreasing in both terms, hence it suffices to compute at the lower edge of a longitudinal p-bin. The asymmetric l kernel is bounded separately by the exact positive center-bin ratio from the preceding proof. No signed conditional Fourier reconstruction occurs in the spare integral.

The deterministic lookup uses 160 geometric longitudinal thresholds on powers of \(15/16\) and their reciprocals, 256 transverse-center bins, 192 spare θ bins and 128 spare ψ bins. Each spare trigonometric endpoint is enclosed via the adjacent cells of a finer 512-level directed cosine table, so even 192 counts require no nonalgebraic trigonometric evaluator. Site weights retain the exact closed center arguments
\[
 e^{l}=\frac{R}{\sqrt{1-b^2\cos^2\theta}},\qquad
 e^{s}=\sqrt{\frac{1+b\cos\theta}{1-b\cos\theta}}.
\]
Unfavorable whole-cell intervals determine all transverse center bins to be included and the smallest admissible longitudinal argument; monotonicity in p then needs only one lookup row. Multiply the previous directed positive site mass upper by its center-dependent Hölder factor. The same single exact modular convolution and the same complete-rim budget then give the resulting full undamped upper. No transfer parameter or asymptotic formula has been fitted to an approximate period.


Directed replay: one exact modular contraction, CRT row maxima 177226,325919; compact variable upper 1.85913745264169, full rim .0645259343828277, analytic additive constant18.7520942887055. Thus **actual undamped P+Q <20.675757675731** (4.544s, EXIT0).

# A normalized two-site enclosure lemma for general positive transferred triangle powers

This is a reusable inequality for hyperbolic H² integrals of the shape that occurs after the mixed K5 transverse-angular reduction. It applies only once the original graph is rigorously represented or majorized by the stipulated positive triangle integrand; it does not assert such a representation for arbitrary HT diagrams.

Use the upper half-plane with two ideal anchors 0 and infinity, and their opposite normalized Poisson factors \(P_0,P_\infty\). Put \(x=e^s\sin\varphi,z=e^s\cos\varphi\), \(\ell=\log\cos\varphi\). Then \(\log P_\infty=s+\ell-\log2\), \(\log P_0=-s+\ell-\log2\) and geodesic distance satisfies \(h(i,j)\ge|\Delta s|+|\Delta\ell|\). Let a positive triangle integrand be \(K(x,y) w_x(x)w_y(y)w_u(u)e^{-a h(x,u)-b h(y,u)}\) times hyperbolic measures, with \(K\ge0\), \(a,b>0\). For each \(j\in\{x,y\}\) take \(a_x=a,a_y=b\) and a real \(\eta_j\) with \(|\eta_j|\le a_j\). Make the Busemann transfers
\[
 T_j=\left(\frac{P_\infty(j)}{P_\infty(u)}\right)^{(a_j+\eta_j)/2}
     \left(\frac{P_0(u)}{P_0(j)}\right)^{(a_j-\eta_j)/2}.
\]
Absorb them into the three weights \(w_j^\star\); suppose the transferred spare \(d\mu=w_u^\star dA_H\) is finite. Then writing \(A=a+b\),
\[
 \int w_u(u)\, e^{-a h(x,u)-b h(y,u)}\,dA_H(u)
 \ \le\ 
 \text{(transferred kept factors)}\,
 F_x(s_x,\ell_x)^{a/A}F_y(s_y,\ell_y)^{b/A},
\]
where
\[
 F_j(s_j,\ell_j)=\int
 \exp\!\left[-2A(s_j-s_u)_+-A|\ell_j-\ell_u|
       -\frac{A\eta_j}{a_j}(\ell_j-\ell_u)\right]\,d\mu(u).
\]
In particular the final two-site integral still separates all profile refinements. Proof: the ratio \(e^{-a_j h}/T_j\) is bounded by \(\exp[-2a_j(s_j-s_u)_+-a_j|\ell_j-\ell_u|-\eta_j(\ell_j-\ell_u)]\); apply positive Hölder with weights \(a/A,b/A\). All residual powers are nonnegative attenuations by the bound on \(\eta_j\). Conditioning simultaneously on both coordinates, as opposed to taking a supremum of \(F\), is possible without any sign cancellation. If the remaining pair is isotropic around a fixed hyperbolic center, a positive circular transform can be used on two **new one-site** masses; no three-site angular grid is required.

For the exactly normalized spare profile \(d\mu=(2/\pi)P_0^dP_\infty^dP_1\,dA_H\), \(d>1/2\), its total mass is \(2^{-2d}\sqrt\pi\Gamma(d-1/2)/\Gamma(d)\). The folded transverse marginal is
\[
 2^{1-2d}\cos^{\,2d-2}\theta\,d\theta,\quad
 \ell=\log\cos\theta,\quad0\le\theta\le\pi/2,
\]
and given \(R=\cos\theta\), \(s_u\) has equiprobable signs and \(\sinh|s_u|/R\) is half-Cauchy (\(\tan\psi\), \(\psi\) uniform on \([0,\pi/2]\)). To derive, write the joint density proportional to \(\cos^{2d-1}\varphi/(\cosh s-\sin\varphi)\); pair ±φ, then substitute \(\sinh s/R\). This turns all kernels \(e^{-2A(s_j-s_u)_+}\) into elementary monotone functions of a compact angular \(\psi\) coordinate, with directed endpoint sums available even when \(\cos\theta\to0\). For a third-anchor exponent c other than one, monotonicity in \(s_j\) and the positive two-site lemma still hold, but this particular Cauchy conditional identity is not claimed.

In the mixed K5 application the two attenuation exponents are \(a=1,b=1/2\), \(\eta_x=1/4,\eta_y=-1/4\), and \(d=5/4\). The actual bound 20.675757675731 follows by the directed one-contraction replay and its complete rim bound. The lemma concerns a positive upper only; it does not constitute classification or arithmetic evaluation of any elliptic master.

# Exact triangular bin integration improves the conditional undamped bound

This supplement concerns the actual undamped positive mixed K5 period. It does not alter the conditional slack inequality, physical normalization, canonical graph, full-rim proof, or NTT/CRT arithmetic. It reduces a distinct compact-domain loss from using an angular pointwise maximum after already replacing each of the two site profiles by a constant angle-cell upper.

For two uniform angle cells of width \(\Delta=2\pi/M\), the difference of their internal offsets is \(\Delta v\), where \(v\in[-1,1]\) has density \(1-|v|\). This is just the exact slice length of the product of two intervals. The site density ceilings, radial cell bounds, and upper constants from the longitudinal/transverse lookup are all independent of \(v\), so this angular difference law can be integrated in the **kernel**, without invalidating a positive ceiling. The remaining scalar kernel bound decreases in the wrapped absolute angle difference: \(\cosh h\) is increasing with that distance, \(e^{-h}\) decreases, and the positive retained elliptic upper increases in \(e^{-h}\). Partition the triangular difference law on \([-1,-1/2],[-1/2,0],[0,1/2],[1/2,1]\); the exact masses are \(1/8,3/8,3/8,1/8\). Use the kernel value at the closest wrapped angle within each subinterval. This is an exact finite upper sum without assuming any regularity at coincidence.

For angular cell offset \(k\) reduced to \(0\le k\le M/2\), tabulate directed kernel upper values \(L_j\) at half-angle lattice distances \(j\Delta/2\), \(0\le j\le M\). For interior offsets the bound is
\[
 [L_{2k-2}+3L_{2k-1}+3L_{2k}+L_{2k+1}]/8 .
\]
At \(k=0\) it is \((3L_0+L_1)/4\); at \(k=M/2\) it is \((L_{M-2}+3L_{M-1})/4\), handling the exact wrapped endpoints. The resulting matrix remains circular, so the existing **single** exact NTT/CRT contraction computes the positive integer site-cell correlations without change. The new half-angle table needs only a single additional positive square root for its rotation seed, with exact axes restored.

The new replay uses 352 radial annuli with \(c=63/64\) and 1024 equal azimuth cells. Each annulus retains its analytic symmetric Lipschitz ratio \(A_{13/4}^2\). Site weights are quantized upward with scale \(10^9\), before the exact modular correlation. The complete radial complement uses the existing all-height positive rim bound, now at the exact height \(2c^{352}/(1+c^{704})\); \(\log(1/\varepsilon)\le352/63\). The compact conditional spare lookup also refines to 368 longitudinal geometric bins at ratio \(31/32\), 384 transverse center bins, 256 spare θ bins and 192 spare ψ bins. All polar angular table endpoints remain enclosed by their adjacent dyadic angle entries. These refinements change the sizes of intervals, not the underlying analytic slack inequalities. The output includes the exact mass-limit check for CRT and the independently bounded compact, complete rim and analytic additive contributions. It does not rely on any previous cutoff numerics or assumed asymptotic error constant.


## Monotone threshold interpolation and final replay

For a fixed transverse center, a one-sided spare factor \(F(p)\) depends on its positive longitudinal center \(p=e^{s_j}\) only through \(\min(1,(p_u/p)^3)\). Thus for \(p\ge p_-\) and \(p_+\ge p_-\) it has the two simultaneous bounds
\[
 F(p)\le F(p_-),\qquad
 F(p)\le \max(1,p_+/p)^3 F(p_+).
\]
The second is pointwise under the integral (check the capped ratio in the two ranges \(p_u\le p_+\) and \(p_u>p_+\)). The final implementation compares both directed bounds for each transverse center-bin before taking a maximum over its allowable bins. Here \(p\) is replaced in the multiplier by its certified lower site-cell endpoint and all threshold coordinate powers are rounded outward. This uses a rigorous conditional envelope, not polynomial interpolation or an assumed slope with unspecified error.

Final replay has 384 radial annuli, 2048 azimuth cells, 400 geometric longitudinal thresholds of ratio \(31/32\), 512 transverse-center bins, 320 spare \(\theta\) and 256 spare \(\psi\) bins. The positive monotone elliptic envelope uses 4097 parameter endpoints and 512 angular intervals. These choices only tighten interval enclosures. The triangular angular difference law and all physical tails remain exactly the same analytic inequalities as above.
# Sign-conditioned Fermi slack for an exact undamped mixed K5 upper

This supplement retains the sign of the Fermi transverse displacement in the one-sided conditional Hölder factor while leaving the prior full rim budget intact. It is an actual undamped upper, not a finite angular tail estimate. The exact reduced pair calculation still requires one positive circular modular contraction.

In upper half-plane coordinates \(x=e^s\sin\varphi,\ z=e^s\cos\varphi\), write the signed Fermi coordinate \(v\) by \(\tanh v=\sin\varphi\), so \(\cosh v=1/\cos\varphi\) and \(l=\log\cos\varphi=-\log\cosh v\). The standard hyperboloid distance formula (or the upper-half-plane distance substituted directly) is
\[
 \cosh h_{ij}=\cosh v_i\cosh v_j\cosh(s_i-s_j)-\sinh v_i\sinh v_j .
\]
For opposite transverse sides, the second term is nonnegative. With \(A=\cosh v_i\cosh v_j\ge1\) and \(d=|s_i-s_j|\), \(A\cosh d\ge \cosh(d+\log A)\). Thus opposite sides obey the sharper \(h\ge d-l_i-l_j=d+|l_i-l_j|+2\min(-l_i,-l_j)\). For same side the ordinary Busemann bound \(h\ge d+|l_i-l_j|\) is retained. In the normalized Hölder factors, both spare distance exponents are \(3/2\). Consequently the extra opposite-side factor is \(e^{-3\min(-l_i,-l_u)}=\max(R_i^{F},R_u^{F})^3\), where \(R^F=e^l=\cos\varphi\) is the Fermi transverse height, not the previous center height. On the same side there is no extra factor.

The exact conditional spare measure remains elementary. At fixed \(\theta=|\varphi_u|\), its two signs have probabilities conditional on \(|s_u|\)
\[
 p_\pm=\tfrac12(1\pm\sin\theta/\cosh|s_u|),
\]
because their unnormalized factors are \(1/(\cosh s_u\mp\sin\theta)\). The sign of \(s_u\) is still exactly equiprobable given \(|s_u|,\theta,\operatorname{sgn}\varphi_u\). The folded \(\theta\) law and \( |\sinh s_u|/R_u^F=\tan\psi\) (uniform arctan angle) are the same as before. For each rectangle in \(\theta,\psi\), retain separate positive upper masses \(W_+,W_-\). The normalized one-sided factor uses the exact original positive upper of its two signs in \(s_u\). The upper of \(p_+\) is at higher \(\theta\) and lower \(\psi\); the upper of \(p_-\) is at lower \(\theta\) and upper \(\psi\). This follows from monotonicity of \(\sin\theta/\sqrt{1+\cos^2\theta\tan^2\psi}\); at the infinite right tangent endpoint the lower of that quotient is conservatively zero. In the site lookup multiply the same-side mass by 1 and the opposite-side mass by the directed \(\max(R_{i,\mathrm{hi}}^F,R_{u,\mathrm{hi}}^F)^3\). Keep these masses separate so no cancellation or numerical subtraction occurs. The retained site side is determined by the sign of its planar sine coordinate toward the third ideal anchor. The angular grid is aligned at both sign changes; endpoints themselves are measure zero.

Everything else uses the full conditional proof: exact asymmetric transverse Hölder factors, directed p-bin interpolation, positive triangular averaging of azimuth differences, modular circular correlation, and the entire radial-rim budget. The replay uses the original conservative uniform rim estimate; there is no assumption that the sharper side gain applies to uncomputed rim sites.


Signed-Fermi replay parameters 352×1024 (not the larger original interpolated grid), 368 pc bins, 384 transverse centers, 256 spare theta /192 psi bins, 2049 J levels /256 angular bins. Directed cold output compact 1.62173788126969, full rim .0120845251044126, analytic base18.7520942887055, **actual undamped P+Q <20.385916695080**, row masses 1223209 and 2330385, 26.539s, EXIT0.

# Exact Fermi-distance lookup for the spare-site Hölder factor

Use the canonical mixed positive triangle and the accepted signed-side proof for a default upper. This optional conditional comparison never replaces the accepted bound by a weaker value. In the notation of full conditional slack its exact normalized Hölder spare kernel before the distance inequality is
\[
 \mathcal F_j=\int d\mu_u\,
 e^{-3h(j,u)/2}(p_u/p_j)^{3/2}
 (R_u^F/R_j^F)^{\gamma_j\,3/2},\qquad
 (\gamma_x,\gamma_y)=(1/4,-1/2).
\]
Here \(p=e^s\), \(R^F=e^l=\cos\varphi\), \(e^v=(1+\sin\varphi)/R^F\). This follows directly from the transferred Poisson ratios before replacing h by any directional inequality. The integrand of \(\mathcal F_j\) is pointwise at most one: expand each transfer into its two Busemann comparisons of powers summing to the original edge exponent and then normalize Hölder. The new conditional table bounds this exact kernel with positive interval arithmetic on coarse but true two-dimensional Fermi cells of the retained site, comparing to the stronger of whichever of the two available upper bounds is lower.

For a retained rectangle in \(p_j,|\varphi_j|\) and its specified transverse sign, and a spare cell in its folded \((|\varphi_u|,\psi)\) variables with both signs assigned, get the exact coordinate intervals from \(p_u=\sqrt{1+X^2}\pm X\) (the negative sign is evaluated as a reciprocal), \(X=R^F_u\tan\psi\), and \(e^{v_j},e^{v_u}\) through the identity above. The spare mass is bounded positively by the exact folded transverse marginal, uniform arctan variable and the bounded sign posterior \([1\pm\sin|\varphi|/\cosh|s|]/2\) from the signed-side proof. Longitudinal signs each have mass one-half.

The exact Fermi distance gives a positive formula with no subtractive cancellation:
\[
 \cosh h(j,u)-1=
 \cosh(v_j-v_u)-1+
 \cosh v_j\cosh v_u[\cosh(s_j-s_u)-1].
\]
Each difference term is bounded from below by taking the closest ratio between the positive coordinate intervals (\(e^v\) or \(p=e^s\)) and evaluating \((q-1)^2/(2q)\) at the resulting \(q\ge1\). The factor \(\cosh v_j\cosh v_u\) has lower \(1/(R^F_{j,\mathrm{hi}}R^F_{u,\mathrm{hi}})\). This gives a rigorous upper of \(e^{-h}\) through \((\cosh h+\sqrt{\cosh^2h-1})^{-1}\). Separately upper the Poisson ratio powers at adverse endpoints, using nested square roots and positive integer powers; the final product is capped at the exact global maximum one. Thus the interval still holds on nearby or coincident sites. Sum against all positive directed spare-cell mass bounds.

The spare last \(\theta\) cell and last \(\psi\) cell are fully charged using the global kernel bound one: their mass union is at most \(\delta_\theta^{3/2}/(3\sqrt2)+ I_u/N_\psi\) from the exact folded transverse marginal and uniform arctan law. The retained outermost transverse bin that meets \(R^F=0\), or bins outside the needed p-range, simply use the accepted signed-side upper. For a cell of the original exact modular pair grid, take the worst upper across each fully overlapping retained Fermi rectangle and the minimum with its already-certified signed-side bound. No two upper bounds are illegitimately added or subtracted. The pair kernel and all uncomputed physical rim are exactly as in the accepted proof.

The new positive spare evaluation in the checker uses 88 p bins, 40 folded transverse retained bins and both signs, with 48 spare transverse and 64 spare arctan bins. It is entirely independent of the finite angular cutoff expansion. Upper calculations may be checked without reference to hypothetical numerical values of the exact multi-dimensional period.


# Exact coupled longitudinal optimization inside each Fermi rectangle

This strengthens the direct exact-distance spare lookup without shrinking any cell. Its first version bounded the geodesic decay and the directed longitudinal Poisson multiplier separately on a cell. They substantially cancel at large favorable separations. The following closed positive optimizer keeps that cancellation and uses no estimate at a numerical optimum.

For any retained and spare Fermi boxes, let \(q=p_u/p_j>0\) stay in its directed interval. The Fermi distance provides the exact lower model
\[
 \cosh h \ge H_-(d)=B+A(\cosh d-1)=A\cosh d-G,
 \quad d=|\log q|,\quad
 A\ge1,\quad B\ge1,\quad G=A-B .
\]
Here \(A\) is a directed lower of the product of the two transverse coshes and \(B\) is a directed lower of \(\cosh(v_u-v_j)\). Choose them as fixed floating-point inputs after their directed rounding. The normalized Hölder factor depends on the combination \(q e^{-h}\) to the power \(3/2\), and on the separate directed transverse multiplier. Thus optimize \(q e^{-h_-(|\log q|)}\) on the exact q interval.

For \(q\le1\) both q and \(e^{-h_-}\) increase with q, so use the right endpoint or split at 1. For \(q\ge1\) and \(G\le0\), \(h'_-(d)\le1\), so again use the right endpoint. If \(G>0\), the sign of \(h'_-(d)-1\) is exactly the sign of
\[
 2AG\cosh d-(A^2+G^2-1).
\]
Its right-hand side is increasing; possible degeneracy \(B=1,d=0\) is obtained by continuity. Hence the logarithmic derivative of \(q e^{-h_-}\) changes sign at most once (positive then negative). If the q interval lies wholly to either side (verified by directed cosh comparison), take the corresponding endpoint. Otherwise the exact global optimum has
\[
 \cosh d_*=(A^2+G^2-1)/(2AG),\qquad
 q_*=\cosh d_*+\sqrt{\cosh^2d_*-1},\qquad
 q_* e^{-h_-(d_*)}=(A-G/q_*)^{-1}.
\]
For the last formula use \(\sinh h_-=A\sinh d_*\) at the stationary point, so \(e^{h_-}=Aq_*-G\). Directed lower enclosure of q_* and then of the positive denominator gives the upper. If the interval enclosure of G straddles 0, use the previous independent multiplier bound rather than divide uncertainly. All branches can also use the universal factor upper one, since \(h_-(d)\ge d\). This reduction is exact for the chosen distance model, regardless of the Fermi boxes' widths or their signs.

The spare-site angular/longitudinal quadrature, conditional height lookup, exact compact modular convolution, and conservative complete radial rim are unchanged. This improves the positive one-site supplier functions without a large new two-site grid and does not assert an equality after the original directed coordinate relaxations.


Coupled replay numerical certificate: 352 by 1024, CRT row sums 1183485 and 2302587, compact upper 1.54851933896663, prior conservative complete rim .0120845251044126, base18.7520942887055. EXIT0 in 34.075s. The independent sharper rim proof below applies unchanged to this grid by setting N=352. Its separate EXIT0 directed verification uses the outward padded compact ceiling 1.54851933896664, conservative rim ceiling .0120845251044127, base ceiling 18.75209428870560. It gives epsilonUpper .00782610933485347, CauchyMomentUpper .860656068482953, rim gain upper .570932796008103, new complete rim upper .00689945170629246, and **P+Q <20.307513079379**. The older numerical examples embedded in the previous proof are certifying supersets of the new result, not mixed with it.

## Sharper complete rim bound from the exact transferred angular profile

This final step is a global analytic rim correction, not an angular refinement. In the balanced kept profiles \(d=9/8\), each unnormalized Y profile is weighted by \(2^{-1/4}(R/\sqrt A)^{1/4}\), with \(A=1-b^2\cos^2\theta\) and \(b=\sqrt{1-R^2}\). The earlier rim proof used the trivial factor \(2^{-1/4}\) uniformly. On a removed-site height \(R\le\varepsilon\) a strictly better controlled angular average follows by separating the two positive components of the normalized Y azimuth density
\[
 g_R(\theta)=\frac{R}{4\pi}\left[
   \frac1{1-b\sin\theta}+\frac{1+b\sin\theta}{A}\right].
\]
Each component has exact mass \(1/2\), by the ordinary circle Poisson integral and reflection of \(\sin\theta\).

For the opposite-anchor second component, the odd-in-\(\sin\theta\) part integrates to zero against \((R/\sqrt A)^{1/4}\). Fold at the two opposite extrema and set \(\tan\theta=R\tan\alpha\). Then \(R\,d\theta/A=d\alpha\), and
\[
 E_{\rm opp}\!\left[(R/\sqrt A)^{1/4}\right]
 =\frac2\pi\int_0^{\pi/2}(\cos^2\alpha+R^2\sin^2\alpha)^{1/8}d\alpha
 \le L_0(\varepsilon).
\]
Here \(L_0\) is the same expression with \(R=\varepsilon\). It is bounded by a directed 512-bin left Riemann sum because the integrand is decreasing in \(\alpha\). This is an exact standard Cauchy change of variables, not a guessed boundary exponent.

For the A5 Poisson component write \(\theta=\pi/2+\delta\). On \(|\delta|\le\pi/6\), \(A\ge3/4\), so the factor is at most \((2R/\sqrt3)^{1/4}\). Outside this arc, use the factor's trivial upper one, and upper-bound the unnormalized half-component mass by
\[
 \frac{R}{2\pi}\left[\int_{\pi/6}^{\pi/2}\frac{d\delta}{1-\cos\delta}
                         +\int_{\pi/2}^{\pi}1\,d\delta\right]
 =\frac{R}{2\pi}(1+\sqrt3+\pi/2).
\]
The first denominator comparison uses positive cosine, while the second uses its negative sign. Hence a low site's normalized extra-factor average is bounded by
\[
 \tfrac12 L_0(\varepsilon)
 +\tfrac12 (2R/\sqrt3)^{1/4}+R(1+\sqrt3+\pi/2)/(2\pi).
\]
For either removed-site half of the radial union, retain the spare xy edge bound in the original argument: integrating the other height gives \(R(\frac12+\log(1/R))\). The relative integral gain for an added \(R^\alpha\) against this positive density on \(0<R<\varepsilon\) is bounded by \(\varepsilon^\alpha\,2/(2+\alpha)\), by integrating \(R^{1+\alpha}\) and its logarithmic moment exactly. Thus the old full rim upper is multiplied by
\[
 L_{\rm rim}=\tfrac12 L_0(\varepsilon)
 +\tfrac12(2\varepsilon/\sqrt3)^{1/4}\frac89
 +\frac{\varepsilon(1+\sqrt3+\pi/2)}{2\pi}\frac23 .
\]
There is no double counting problem: the two removed-site directions are only summed as an upper, and each has its own tested small site. This angular improvement applies only to the rim; the previous directed compact quadrature and normalization are unchanged. More generally the opposite-anchor expectation for a profile exponent \(d>1\) replaces the exponent \(1/8\) by \(d-1\), with the same Cauchy substitution.

The refined main replay (384×2048, 56.53 seconds, EXIT0) gives compact upper \(1.74495564835228\) and analytic base upper \(18.7520942887055\) (printed to 15 significant digits). Its earlier complete rim upper was \(0.00475088251092464\). The separate directed rim replay uses padded ceilings \(1.74495564835230,\ 18.75209428870560,\ 0.00475088251092470\) to cover formatting and binary conversions. It yields \(\varepsilon\le0.00472812063573505,\ L_0\le0.860428963266694,\ L_{\rm rim}\le0.553184221511931\), hence new complete rim \(<0.002628113243301\), proving
\[
 \boxed{P+Q <20.499678050302}
\]
for the actual undamped mixed K5 period. No extrapolated asymptotic, finite cutoff, omitted angular sector, or unverified empirical integration enters.

# Stratified Hölder: a monotone normalized spare-site enclosure

Let \((U,\mu)\) be the finite positive spare-site measure after the exact Busemann transfers. Let \(F_x(u),F_y(u)\in[0,1]\) denote the exact normalized Hölder residuals of the two retained-site edges; the Hölder weights are \(p=2/3,\ 1-p=1/3\) in the mixed K5 application. For any finite measurable partition \(\mathcal P\) of U define
\[
 H_{\mathcal P}(x,y)=\sum_{C\in\mathcal P}\left(\int_C F_x\,d\mu\right)^p
                                  \left(\int_C F_y\,d\mu\right)^{1-p}.
\]
Then \(\int F_x^pF_y^{1-p}d\mu\le H_{\mathcal P}\). This holds stratum-by-stratum by Hölder; if \(\mathcal Q\) refines \(\mathcal P\), then \(H_{\mathcal Q}\le H_{\mathcal P}\) by the finite-sequence Hölder inequality inside each original cell. If nested stratifications generate the spare variables' measurable sets, \(\mathbb E[F_j\mid\mathcal P]\to F_j\) almost everywhere (bounded conditional expectations). Expressing \(H_{\mathcal P}=\int \mathbb E[F_x|\mathcal P]^p\mathbb E[F_y|\mathcal P]^{1-p}d\mu\), dominated convergence gives the exact conditional spare inner integral in the limit. This removes the **global Hölder relaxation** at the cost of multiple nonnegative separable contracts. It does not remove any other majorant, e.g. the separate elliptic \(J\) cap or interval geometry, unless those are refined independently.

In the simple first numeric realization partition by the sign of \(s_u\), retaining the two longitudinal signs separately instead of averaging their positive fold before Hölder. In the signed-side one-sided conditional table, take the positive or negative longitudinal arctan branch alone and include its exact weight \(1/2\) before the two site kernels are raised to fractional powers. In the independent exact coupled Fermi table simply route each spare box to its known sign. Its spare outside-tail budget is exactly halved in each sign table, since both the final transverse strip and the final \(\psi\) strip are individually symmetric in \(s_u\). Likewise the fallback bound at the outermost retained transverse bin is \(I_u/2\). Both alternatives remain certified within each stratum, so their pointwise minimum is valid there. Finally add two exact modular pair contractions with the same kernel and same physical normalization, retaining the already-certified complete radial-rim estimate. No independence of the spare's transverse and longitudinal signs is asserted, and the exact positive posterior of the transverse sign is unchanged. The result tests monotone stratification without changing any accepted replay.


## Explicit quadratic convergence in a bounded spare-cell diameter

This also gives a two-sided geometric error for the **exact compact spare residual product**, before any separate elliptic majorants or quadrature ceilings. For nonzero functions \(F_x,F_y\) on a stratum, let \(R_C=\operatorname{osc}_C\log(F_x/F_y)\). Then
\[
 1\le
 \frac{(\int_C F_x)^p(\int_C F_y)^{1-p}}{\int_C F_x^pF_y^{1-p}}
 \le \exp\{p(1-p)R_C^2/8\}.
\]
Normalize by \(F_y d\mu/\int_C F_y\) and set \(X=\log(F_x/F_y)\). If \(\Phi(t)=\log {\mathbb E}e^{tX}\), the log ratio on the left is \(p\Phi(1)-\Phi(p)\). Since \(\Phi''\) is the tilted variance of X and \(X\) lies in an interval of length \(R_C\), \(\Phi''\le R_C^2/4\) for every \(t\in[0,1]\). Subtract the quadratic \(R_C^2t^2/8\) and use concavity to get the upper. This proof is independent of the unknown true period.

For the exact balanced K5 normalized factors \(F_j=e^{-3h(j,u)/2}(p_u/p_j)^{3/2}(R_u^F/R_j^F)^{3\gamma_j/2}\), \(\gamma_x=1/4,\gamma_y=-1/2\), the common longitudinal \(p_u\) cancels in the log ratio. The difference of the two geodesic distances is 2-Lipschitz in the spare site and \(l=\log R^F=-\log\cosh v\) is 1-Lipschitz in the Fermi metric. Thus \(\log(F_x/F_y)\) is \(33/8\)-Lipschitz, uniformly for all retained sites. For spare stratum of hyperbolic diameter \(\delta\), the exact stratified factor therefore bounds the actual compact spare product within a factor \(\exp(121\delta^2/256)\), in both calibrated directions. This controls only Hölder's gap; any relaxations of the distances, positive cell integration or elliptic J are separate and must still be accounted for.


## Adaptive three-stratum cold replay

The accepted two-sign proof is not changed. Split only the dominant positive longitudinal sign at spare arctan \(\psi=\pi/4\); keep all negative longitudinal spare sites in the third stratum. The normalized spare measure has probability \((1/4,1/4,1/2)\) for this partition, because its arctan parameter is conditionally uniform and the two longitudinal signs equiprobable at each folded transverse height. Exact signed-side and exact coupled Fermi spare values are separately bounded in each stratum and combined by the minimum of their directed certified uppers. The 192-level and 64-level spare arctan grids both align to the half cutoff without a crossing interval. The spare arctan endpoint tail belongs only to the positive-high and negative sectors (half each), while the independent final transverse span carries masses \(1/4,1/4,1/2\) as above. Original pair grid and full physical rim remain unchanged.

Three modular contractions with exact row sums (554486,1558543), (648399,1705488), and (444059,1327319) gave compact actual upper 1.47377110292052 in 78.415s, EXIT0. The original conservative complete rim bound is .0120845251044126. Compatible independent sharp rim replay gave complete rim .00689945170629246; adding exact-base ceiling 18.75209428870560 and compact outward ceiling 1.47377110292054 gives **actual undamped P+Q <20.232764843333**. This further improvement is due to strictly finer spare Hölder stratification with no pair-grid refinement, not an asymptotic estimate.

# Isolate the spare-site elliptic relaxation by a positive two-term split

For the actual canonical mixed-cycle upper, the transferred spherical kernel contains \(J(m,n)\) with \(m=e^{-2h_{yu}}\), \(n=e^{-h_{xy}-h_{xu}-h_{yu}}\). The previous directed upper used only the kept distance \(h_{xy}\), enclosing \(J\) by \(j(e^{-2h_{xy}})\), \(j(v)=J(v^2,v)\). The following alternative preserves a true part of the original spare dependence, and gives an exact diagnostic of how much that single relaxation can affect the **upper** on a fixed grid.

Set \(a=\pi/4\), \(N=e^{-2h_{xy}}\), and \(c(N)=a/[1+\sqrt{1-N}]^2\). The exact decomposition
\[
 J(m,n)=\int_0^1 \sqrt{(1-v^2)(1-mv^2)}\,dv
       +n\int_0^1 \frac{v^2\sqrt{(1-v^2)(1-mv^2)}}{1-nv^2}\,dv
\]
is positive. The first integral is at most \(a(1-m/8)\), by \(\sqrt{1-mv^2}\le1-mv^2/2\) and the exact beta moment \(\int_0^1v^2\sqrt{1-v^2}dv=\pi/16\). For the second use \(n\le N\), drop \(\sqrt{1-mv^2}\le1\) and evaluate
\[
 \int_0^1\frac{v^2\sqrt{1-v^2}}{1-Nv^2}\,dv
 =\frac{1}{N}\left[\frac{\pi}{2(1+\sqrt{1-N})}-a\right]
 =c(N).
\]
Endpoint \(N=0\) is the continuous value \(\pi/16\). Thus \(J(m,n)\le a(1-m/8)+n c(N)\).

Use the accepted exact coupled Fermi distance supplier upper as follows. Let \(F_x,F_y\) denote the normalized spare integrands carrying Hölder powers \(2/3,1/3\). In the main term retain \((1-m/8)^3\) in \(F_y\) and \(F_x\) unchanged. In the correction retain \(e^{-3h_{xu}/2}\) in \(F_x\) and \(e^{-3h_{yu}}\) in \(F_y\), so their Hölder powers reconstitute the exact spare part of \(n\). The kept-pair kernels are now \(a e^{-h_{xy}}\) and \(e^{-2h_{xy}}c(N)\), respectively, both monotone in kept-pair \(e^{-h}\) and integrated by the same exact positive triangular angular difference law. For the main penalty in each exact Fermi rectangle use a lower bound on \(e^{-2h_{yu}}\) from upper \(\cosh h_{yu}\), computed using the farthest endpoint ratios for both Fermi coordinates. For the correction use the lower \(\cosh h\) to get upper extra decays. All new factors are between zero and one, so the accepted signed-side supplier and entire spare/radial tail bounds are valid fallbacks. No previous grid, normalization, or compact/rim argument changes.

As a diagnostic, compare the sum of these two independent positive compact quadratures, on the identical original pair grid, against a replay setting J to its previous pair-only majorant using the same two longitudinal strata. A nonimprovement means merely that this particular separated split lost more than it recovered; it does not prove the physical elliptic relaxation has zero effect. Likewise a reduction measures a gain for these directed upper formulas, not a decomposition of the unknown exact error.


# Elliptic split supplier totality correction and two/three-stratum comparison

A fallback bug was detected in an earlier unaccepted two-stratum elliptic split. At an outermost retained Fermi-height cell with lower height \(R_{\rm lo}=0\), the main arrays got the full admissible mass, but the two correction arrays kept zero-initialized entries. A query contained solely in that cell would fall back on the accepted no-distance supplier, but an interval overlapping that and a valid finite cell could falsely take the finite-cell maximum alone. That pre-audit replay is preserved as historical evidence only and its numerical upper is invalid and must not be cited.

**Static invariant checked before every compact contraction.** Each of the four arrays \(\mathrm{FER}_x,\mathrm{FER}_y,\mathrm{FER}_{x,\mathrm{corr}},\mathrm{FER}_{y,\mathrm{corr}}\) has exactly the declared number of retained longitudinal-bin × retained transverse-bin × side/stratum entries. Every entry is finite and strictly positive. If \(R_{\rm lo}\le0\), all four entries are explicitly initialized to the full spare stratum mass ceiling. The correction weight is \(\le1\) in this fallback, so the same ceiling applies. Outside the longitudinal/retained transverse lookup, no min with this table is applied. A lookup covering multiple bins takes their maximum before the outer min with the independent accepted signed-side ceiling; thus all geometrically overlapping bins are represented. For each finite Fermi rectangle all four sum accumulators start with a positive complete spare endpoint-tail upper for that stratum, then add only directed positive physical contributions. There is no unsampled head or tail silently set to zero.

- **Two strata:** full mass ceiling \(I_u/2\) each by longitudinal sign symmetry. Spare \(\theta\)-tail and uniform conditional \(\psi\)-tail together enter at half their union upper per sign. Corrected main1.39796140328091 and correction .0476370009944812, compact1.44559840427539. Relative to the prior uncorrected correction the outward change was \(2.063714\times10^{-7}\). Cold checked main replay EXIT0 at100.232s and separate corrected complete rim replay EXIT0, giving actual **\(P+Q<20.204592144688\)**. This improves the previous same-grid **same-two-strata** pair-only compact upper1.49038242783643 by .04478402356.
- **Three strata:** split positive longitudinal sign at conditional \(\psi=\pi/4\); keep the negative sign. Exact full mass ceilings \(I_u/4,I_u/4,I_u/2\). The entire excluded spare \(\theta\) strip is charged in fractions \((1/4,1/4,1/2)\); the last \(\psi\) interval is absent only from the positive-low sector, hence additionally charge \(\psi\)-tail \((0,1/2,1/2)\). Both the signed-side and exact Fermi suppliers use these same sector identities, and the folds' even longitudinal distribution makes the sign assignments exact. This is the accepted three-strata partition, not a new empirical sector cut.

On both variants the same positive triangular azimuth cell averages, exact modular integer correlations, directed convex kernel upper, and complete sharp radial-rim proof remain unchanged. No primary factor or further correction can be credited on an omitted cell. The pair-only baseline remains independently accepted. The factor and geometric-defect diagnostics separately concern the exact elliptic \(J\) replacement, not numerical subtraction of unrelated directed upper errors.


## Checked result for the combined three-stratum elliptic split

Cold directed replay EXIT0 (140.587s): main compact lower-envelope upper 1.3828364691589 and positive correction upper .0469298508317913, total compact upper1.4297663199907. Main CRT row mass pairs (554486,1534306), (648399,1694191), (444059,1314869); separate correction pairs (283152,836694), (213638,811504), (293555,961241). The old full rim .0120845251044126 alone would give 20.1939451338007. In the isolated complete-rim replay, the outward padded compact ceiling is 1.42976631999072, compatible sharpened rim .00689945170629246, and analytic base ceiling18.75209428870560, giving numerical upper 20.1887600604027 and certified **actual undamped \(P+Q <20.188760060403\)**. Every defined supplier array entry passed the finite-positive totality guard. The interval uses the independently verified lower 19.7809533505263. This is a same-grid comparison: the repaired two-stratum elliptic split gives20.204592144688, so the single additional Hölder stratum buys another .015832084285. Former uncorrected elliptic split numbers are superseded.

# Decomposition of pair-only elliptic slack into two geometric defects

Use \(m=e^{-2h_{yu}}\), \(n=e^{-(h_{xy}+h_{xu}+h_{yu})}\), \(k=e^{-2h_{xy}}\), and \(j(k)=J(k^2,k)\). Define the triangle detour \(\delta=h_{xu}+h_{yu}-h_{xy}\ge0\), so \(n=k e^{-\delta}\). The difference made by discarding spare geometry in the pair-only elliptic factor is **exactly** a sum of nonnegative terms:
\[
 j(k)-J(m,n)=\underbrace{j(k)-j(n)}_{\text{triangle detour}}+
            \underbrace{J(n^2,n)-J(m,n)}_{\text{modulus mismatch}} .
\]
Neither term requires comparing two separately divergent physical integrals. Existing complete measure estimates can apply to these positive envelopes on any region.

The detour has elementary two-sided bounds
\[
 \frac{\pi}{16}\Big(k-n-\tfrac12(k^2-n^2)\Big)
 \le j(k)-j(n)\le \tfrac12(k-n)=\tfrac k2(1-e^{-\delta}).
\]
For \(0\le u<1\), direct differentiation of the positive elliptic integral gives
\[
 j'(u)=(1-u)\int_0^1
       \frac{v^2\sqrt{1-v^2}}{(1-u v^2)^2\sqrt{1-u^2 v^2}}\,dv .
\]
The bound from below is \((1-u)\pi/16\), since both denominator factors are at most one. The bound from above drops the ratio of the square roots (at most one); the elementary integral is
\[
 (1-u)\int_0^1\frac{v^2}{(1-u v^2)^2}\,dv
 =\frac{1}{2u}-
   \frac{(1-u)\operatorname{atanh}\sqrt u}{2u^{3/2}}
 \le\frac12
\]
using \(\operatorname{atanh}\sqrt u\ge\sqrt u\); the limiting case \(u=0\) gives \(1/3\). Integration from n to k proves the claim and extends to k=1 by a positive limit.

For modulus mismatch write \(D=m-n^2\ge0\). Rationalizing the square-root difference before integrating shows
\[
 \tfrac{\pi}{32}D \le J(n^2,n)-J(m,n)
 \le \frac{D}{2}\Phi(n),\qquad
 \Phi(n)=\int_0^1\frac{v^2}{1-n v^2}\,dv
        =\frac{\operatorname{atanh}\sqrt n-\sqrt n}{n^{3/2}},
\]
with \(\Phi(0)=1/3\). For the lower use \(1-nv^2\le1\) and the sum of the two square roots at most 2; for the upper both roots at least \(\sqrt{1-v^2}\). As \(n\uparrow1\), the quantity \(D\Phi(n)\) still vanishes because \(0\le D\le1-n^2\); take that limit on the completely colliding boundary.

These inequalities expose distinct mechanisms: detour attenuation is controlled by \(k(1-e^{-\delta})\) and vanishes for a geodesically intermediate spare site, while the second also requires small mismatch \(m-n^2\). The detour need not dominate: for a spare on the kept geodesic segment it is exactly zero but the modulus term generally survives. Conversely in the far spare regime both defect estimates can be bounded using the absolutely convergent original measure, and the independent sharp total factor remains valid. These facts do not by themselves rank the integrated defect sizes.


# Reusable positive spare-dependent elliptic tail envelope

For the same \(J(m,n)\) beta/elliptic factor let \(\mu_\ell=\int_0^1 v^{2\ell}\sqrt{1-v^2}\,dv\). These elementary moments obey \(\mu_0=\pi/4\), \(\mu_{\ell+1}/\mu_\ell=(2\ell+1)/(2\ell+4)\), strictly increasing. For \(0\le n\le N\le1\) and any finite \(L\ge0\), the positive finite decomposition and tangent inequality imply
\[
 \begin{split}
 J(m,n)&\le
 \sum_{\ell=0}^L n^\ell\left(\mu_\ell-\tfrac m2\mu_{\ell+1}\right)
 +n^{L+1}\left(1-\tfrac m2\frac{\mu_{L+2}}{\mu_{L+1}}\right) C_L(N),\\
 C_L(N)&=\sum_{k\ge0}\mu_{L+1+k}N^k
       =\int_0^1\frac{v^{2L+2}\sqrt{1-v^2}}{1-Nv^2}\,dv.
 \end{split}
\]
At N=1 the positive integral is still finite; at zero it is \(\mu_{L+1}\). For interior N the elementary semicircle integral \(S(N)=\pi/[2(1+\sqrt{1-N})]\) gives \(C_L(N)=[S(N)-\sum_{\ell=0}^L\mu_\ell N^\ell]/N^{L+1}\); use the positive representation where subtraction is ill-conditioned. Proof: expand the nonnegative geometric series and use \(\sqrt{1-mv^2}\le1-mv^2/2\) in each term. In the tail the moment ratio is bounded below by the first tail ratio, allowing the displayed retained positive modulus factor. No cancellation, no sign assumptions on approximations, and no formal exchange of a divergent geometric Taylor series occur.

For \(L=0\) this sharpens the tested split to
\[
 J(m,n) \le (\pi/4)(1-m/8) + n(1-m/4)\,c(N),
 \qquad c(N)=(\pi/4)/(1+\sqrt{1-N})^2 .
\]
Keeping the extra \((1-m/4)\) is free at the structural level: multiply the correction y-Hölder factor by its cube, same as the main term's \((1-m/8)^3\). This optional refinement has not been assigned a new directed numerical claim. The normalized family for any L remains a finite sum of pairwise positive contractions with spare powers; the exact gamma/beta shape estimate on the complete rim may be used unchanged by bounding the original J there.
