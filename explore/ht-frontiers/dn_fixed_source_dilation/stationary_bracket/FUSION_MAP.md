# Exact derivative mapping for left stationary certification, frozen no-run

Keep actual fixed reflected Gaussian a=-1, \(\mathcal A=(96\sqrt\pi/5)xF_H\), and \(F_{\rm obs}=w^2\mathcal A\). The genuinely verified endcaps are \(F'>0\) on \(0<w\le13/250\) from [ENDCAP_052.md](ENDCAP_052.md) and \(F'<0\) on [.9,1) from [SHOULDER_09.md](SHOULDER_09.md). This note is an exact next verifier design, with a proved radial omission allowance, **not a sign census in the gap** or an executed interval checker.

## Compact chart without parameter differences

In native small-width coordinates \(b=wz,L\), write \(\mathcal A\) as the integral of the actual folded Poisson-pin shape \(B=\sum \gamma_n(\lambda)R_j(p)\), \(n=2j,\lambda=2wz,p=w^2z\), exterior \(e^{-(1-w)^2z}\), and angular active integrand. Differentiate at fixed z,L, not fixed old b. Change radial coordinates \(T=z+L,\ v=L/T\), so that \(z=T(1-v),L=Tv\), and exactly
\[
K_D\,dz\,dL=(1-v)^4\,dT\,dv,\qquad K_P\,dz\,dL=T(1-v)^4\,dT\,dv .
\]
Each angular half uses \(\theta=u^2/(1+u^2)\) or its reflection, \(r=u/(1+u^2)\). The former \(d\theta/\sqrt{L+d}\) factor becomes \([2/(1+u^2)]r/\sqrt{L+r^2}\,du\). This ratio is bounded in [0,2] at the single joint zero, and is independent of w, so no derivative endpoint singularity is introduced.

For each positive shape density \(\rho_j\), use \(Q_j=\int\rho_j\,\mathbb E s e^{-s}\) and \(H_j=-\int\rho_j\,\mathbb E s^2e^{-s}\), with \(s=pX T_{\rm pin}\), \(T_{\rm pin}\sim{\rm BetaPrime}(3/2,1/2)\). The exact width-score jets of each native summand are
\[
\begin{split}
 w(\gamma_n R_j)'&=\gamma_n[(n-\lambda)R_j+2Q_j],\\
 w^2(\gamma_n R_j)''&=\gamma_n[((n-\lambda)^2-n)R_j+(4(n-\lambda)+2)Q_j+4H_j].
\end{split}
\]
The second line includes the w derivative of the Euler prefactor; missing it is not an allowed simplification. Keep the exact positive native Bernstein masses in X. For the scalar pin integration use \(T_{\rm pin}=t^2\) and \(t^{-2}\) over t∈[0,1], rational positive densities; all normalized score functions are bounded and can be interval-evaluated at endpoints and critical points 0,1,2 (as appropriate). The n-dependent gamma box uses its endpoint extrema and the possible mode maximum \(\lambda=n\). For omitted ordinary Poisson n≥N, each polynomial bound in n can be reduced to falling factorials, and
\[
 \sum_{n\ge N}n^{\underline{k}}\gamma_n(\lambda)
 =\lambda^k\Pr(\mathrm{Pois}(\lambda)\ge N-k).
\]
Then \(R_j,|Q_j|,|H_j|\le1\), and geometric tails above N-k (where the term ratio is <1) give directed omission budgets for all three jets, never replacing a signed derivative by a positive omitted mass. Keeping only even n is safely bounded by the full tail.

For active jets retain both phase factors \(e^{-(1-w)^2L}\), \(e^{-(1+w)^2L}\), means \(1-\theta\pm w\theta\), true coefficients \(1\mp w\), and \(\int_0^\mu e^{-Qs^2}ds\), \(Q=L/(L+d)\). Its mean derivatives are \(e^{-Q\mu^2}\) and \(-2Q\mu e^{-Q\mu^2}\); these make exact first/second w jets by product rule without subtracting nearby widths. Optional correlation before differentiation: the paired Gaussian is proportional to
\[
 e^{-(1+w^2)L-Q[(1-\theta)^2+w^2\theta^2]}
 \cosh(2w L^2/(L+d)).
\]
This follows by the exact cancellation \(L-Qd=L^2/(L+d)\). For large arguments evaluate the original two damped rays, not separate large hyperbolics. At the final product level use actual \(F' = 2w\mathcal A+w^2\mathcal A'\), \(F''=2\mathcal A+4w\mathcal A'+w^2\mathcal A''\); combining the instantaneous jet terms before interval multiplication preserves their common factors.

## Exact physical radial cutoff on entire gap

For \(13/250\le w\le.9\), \(1/w<20\), \(R_j,|Q_j|,|H_j|\le1\), and the ordinary Poisson factorial moments give \(|B'|\le4z+40\), \(|B''|\le16z^2+320z+2400\). After the exterior \(e^{-(1-w)^2z}\), each jet through order 2 has absolute envelope \(2500(1+z)^2e^{-z/100}\). Indeed the derivative of the exterior has prefactor ≤2z, the second ≤2z+4z², so the second polynomial envelope may be taken as \(36z^2+482z+2400\). For each angular integrated active jet (D and P) use \(400(1+L)^2e^{-L/100}\): \(|\mu|\le1\), \(\int F^4/\sqrt d<6,\int F^3/\sqrt d<4.4\), and prior gaussian/primitive derivative envelopes. For clarity, the active D second numerator is bounded by \(36+108L+120L^2\); the P bound allowing \(w=.9\) is \(36+193L+306L^2\), from unattenuated numerator \(36+103L+134L^2\) and damping derivatives ≤2L,2L+4L². The lower jets fit the same envelope. Hence each of F′,F″ has absolute total chart envelope
\[
 2\cdot10^7(1+T)^4(1+T)(1-v)^4e^{-T/100}\,dT\,dv .
\]
Indeed product-rule coefficient sum for F″ is ≤14 after factoring the two bounds \(2500\cdot400\); F′ uses a smaller sum. For T≥20000 split damping into \(e^{-T/200} e^{-T/200}\), bounding one by \(e^{-100}\). Integrate the other exactly with \(\int_0^1(1-v)^4=1/5\) and integer Gamma moments. The resulting prefactor is exactly \(30873984640800800000000\), and multiplication by \((1000/2718)^{100}\) gives <10^-20 by integer cross-products. The exact guard is:
```
let t=0n,f=1n; const C=[1n,4n,6n,4n,1n];
for(let q=0;q<=4;q++){ if(q) f*=BigInt(q);
 t+=C[q]*f*(200n**BigInt(q+1)+BigInt(q+1)*200n**BigInt(q+2)); }
const pref=20000000n*t/5n;
if(pref!==30873984640800800000000n || !(pref*10n**20n*1000n**100n<2718n**100n)) throw Error("radial tail");
```
On a width panel ending at w_max, the same method can use \(\alpha=(1-w_{\max})^2\) instead of 1/100 and \(T_{\max}\ge200/\alpha\), substantially reducing the upper Poisson range for moderate w. This bound is a tail prerequisite, not a practical complexity estimate for a full panel.

## What constitutes a count

Partition the width gap with directed complete interval boxes. Accept a region where F′ has strict sign, or a connected candidate band where F″ has strict sign and the signed F′ values at its two endpoints order the crossing. Every integration cut and every omitted mode contributes to the directed interval, never a point-location heuristic. One connected decreasing band, together with positive and negative side covers, would indeed certify exactly one stationary point. No such interior sign cover is currently established. Higher-order even stationary zeros would evade the F″ gate and require a further exact jet or may conservatively remain unresolved. No broad execution, root census, or GitHub write.
