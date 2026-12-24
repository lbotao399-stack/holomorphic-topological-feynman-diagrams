# Joint cutoff removal for two literal junction waves on the nonparallel rank-four graph

Use exactly the nonparallel graph, all-D BCs, orientations, source divergences and integrated order of TOTAL_COLLAPSE_AND_NONPARALLEL_RANK4_PERIOD.md: root r and junctions u,w, central triangle b,c,e, two D/D degree-two paths on r-u and one on r-w, \((\lambda_u,\lambda_w,\lambda_x,\lambda_y,\lambda_z)=(0,-3/2,1,1,1)\). **Keep the fixed real anchor at zero.** The three ear interiors are still unsourced. At the two junctions take arbitrary fixed compatible unwindowed planes \(\cos(pu),\cos(qw)\), including either or both nonzero. Then the full combined inward lower chain has the joint limit
\[
\lim_{\varepsilon\downarrow0,L\uparrow\infty} K_{\varepsilon,L}(p,q)
=-16\pi^2/9 .
\]
At finite \(0<\varepsilon\le L\) one has
\[
\left|K_{\varepsilon,L}(p,q)+16\pi^2/9\right|
\ \le\ C\bigg[
\sqrt{\varepsilon/L}\sum_{j=0}^{7}\frac{(\frac12\log(L/\varepsilon))^j}{j!}
+\varepsilon^{1/4}(p^2+q^2)^{1/4}
\bigg].
\]
The constant is fixed for this graph and specified holomorphic source. This is a nonzero-frequency extension **at zero anchor** with its own uniform joint limit, not an inference from the finite-L UV independence theorem. No assertion is made for a nonzero fixed height A, or ear-interior waves.

## Exact finite-cutoff projected density

Choose the same oriented projective section \(t_e=1\) and write \(\tau\) for its nine positive original times, \(e=1\), with all six ear segments retained in their split coordinates. The combined inward lower chain meets each ray exactly at \(t=\rho\tau\), where
\[
\rho=\varepsilon/\min_e\tau_e,\qquad \mathcal D_{\varepsilon,L}=\{\max\tau/\min\tau\le L/\varepsilon\}.
\]
Ties between minima are null sets. Radial E points inward on each lower facet, giving the same oriented projective map as in the zero-mode proof. Simultaneously scale all integrated real coordinates \(z=\sqrt\rho\,z'\). Since the fixed anchor is zero, every signed real residual is homogeneous of degree one; the closed-surrogate heat variables \(z_e/\sqrt{T_e}\) and their full differentials pull back **exactly** to the projective expressions, including on a chart where \(\rho\) varies with the times. The holomorphic solved currents have degree zero in times, so their differential wedge pulls back exactly as well. This change of spatial variables is orientation preserving and leaves no other Jacobian after extracting the forms. The only change from the zero-mode calculation is that the phase product becomes \(\cos(p\sqrt\rho\,u)\cos(q\sqrt\rho\,w)\) in projective coordinates.

This phase is independent of each ear's spatial variable. Hence the three exact Gaussian path convolutions still apply at positive cutoffs. Although \(\rho\) depends on the split fractions, it, the ratio condition, and the two-junction phase are invariant under each \(s_i\leftrightarrow1-s_i\). The residual hol row is affine in the splits, so midpoint averaging against this entire phase/indicator weight remains exact. In particular the same \(h_b=Q/(bD)>0,\ h_c=P/(cD)>0\) arise, not an approximation using a spatially averaged phase.

In the signed e image sum the real spatial/time slot algebra is unchanged. The real density from \(h_b\) is proportional to
\[
u^2w^2[e^{-Pu^2-Qw^2-(u-w)^2}+e^{-Pu^2-Qw^2-(u+w)^2}]\ge0,
\]
and that from \(h_c\) is proportional to
\[
u^3w[e^{-Pu^2-Qw^2-(u-w)^2}-e^{-Pu^2-Qw^2-(u+w)^2}]\ge0 .
\]
The last inequality holds pointwise because the bracket has sign \(uw\), and \(u^3w\) has the same sign. All multiplicative time coefficients agree in sign under the same orientation as the checked homogeneous projective period. The cosine factors are even under the switches and are common to these image sums. Thus, with a single positive measure \(\mu\) on \((\tau,u,w)\) including the split coordinates and the old normalization, whose total mass is \(16\pi^2/9\), the finite-box equality is
\[
K_{\varepsilon,L}(p,q)=-\int_{\mathcal D_{\varepsilon,L}}
 \cos(p\sqrt{\varepsilon/\min\tau}\,u)\cos(q\sqrt{\varepsilon/\min\tau}\,w)\,d\mu .
\]
Here \(\mu\) uses the midpoint coefficients and has uniform split measure before restriction to \(\mathcal D_{\varepsilon,L}\). The phase need not be positive; its absolute value never exceeds one. The displayed integral is already on the **full summed lower chain**, not a statement that each individual upper/lower sign sector is nonnegative.

For every fixed projective point, along any \(\varepsilon\downarrow0,L\uparrow\infty\) the ratio indicator tends to one and the two cosines tend to one. The positive zero-mode measure is integrable by the exact beta evaluation. Dominated convergence thus proves the limit independently of any exchange between taking the real Fourier frequencies to zero and removing cutoffs.

## Uniform control of phase and discarded ratios

The part outside the projective ratio domain is the zero-mode angular tail, because the measure is positive and has the same time marginal as the zero-mode calculation. In the bounded ordered square-root ratio charts its complement has \(\prod_{i=1}^8 r_i<\sqrt{\varepsilon/L}\). Its volume is the displayed Gamma-tail expression. For the other error use, for \(0<\alpha\le1\),
\[
|1-\cos v\cos w|\le C_\alpha(v^2+w^2)^\alpha.
\]
We check at \(\alpha=1/4\) that
\[
\int (\min\tau)^{-\alpha}(u^2+w^2)^\alpha\,d\mu<\infty .
\]

For the \(h_b\) Gaussian use the positive \(u^2w^2\) sum measure. For \(h_c\) use the positive \(u^3w\) difference measure. In one absolute image Gaussian with action \(Pu^2+Qw^2+(u-\sigma w)^2\), write \(U=(Q+1)/(2D)\), \(W=(P+1)/(2D)\), \(H=1/(2D)\) for variance/covariance magnitudes, \(D=P+Q+PQ\). For the \(h_b\) measure the first moment of \(u^2+w^2\), divided by its mass, is at most \(15(U+W)\): the relevant Wick ratios use \(\mathbb E[u^4w^2]=3U^2W+12UH^2\), its swap and \(H^2\le UW\). For \(h_c\) the difference picks the odd-in-H terms, and the ratio is again at most \(5(U+W)\) by \(\mathbb E[u^5w]=15U^2H\), \(\mathbb E[u^3w^3]=9UWH+6H^3\), divided by \(\mathbb E[u^3w]=3UH\). The common Gaussian determinant cancels. Jensen in each nonnegative mass gives the \(\alpha\) power bound \(C[(P+Q+2)/D]^\alpha\).

Next \((\min\tau)^{-\alpha}\le\sum_e \tau_e^{-\alpha}\). A segment time term \((sX)^{-\alpha}\) or \(((1-s)X)^{-\alpha}\) in the full split cube costs only \(X^{-\alpha}/(1-\alpha)\). The central b,c terms are \(b^{-\alpha},c^{-\alpha}\), and e=1 is constant. Every conductance is at most \(P+Q\). Thus after splits the additional factor relative to the period density is bounded by
\[
C(1+(P+Q)^\alpha)[(P+Q+2)/D]^\alpha
\le C[1+(P+Q)^\alpha+(P+Q)^{-\alpha}],
\]
using \(D\ge P+Q\). This is integrable in the exact two-dimensional conductance density of the period. Indeed the five numerator monomials \(P^iQ^j\) have pairs \((i,j)=(1,2),(1,1),(0,2),(0,1),(1,0)\). For a P-shift \(P^\beta\) the two Beta parameters margins are \(i+j+\beta>0,\ 2-i-\beta>0\). For a Q-shift \(Q^\beta\) the first beta additionally requires \(2+j+\beta<9/2\), and the second has \(i+j+\beta>0,\ 2-i>0\). All these conditions hold for \(\beta=\alpha\) and for \(\beta=-\alpha\) in the P case. Apply \((P+Q)^\alpha\le P^\alpha+Q^\alpha,\ (P+Q)^{-\alpha}\le P^{-\alpha}\). This proves the weighted moment and gives the stated phase error.

In particular, the same value is reached for varying junction momenta if \(\varepsilon(p^2+q^2)\to0\) and \(\varepsilon/L\to0\). At the actual cutoff scale \(p=p_0/\sqrt{\varepsilon}, q=q_0/\sqrt{\varepsilon}\), the same formula instead has a well-defined, generally weighted projective limit with factors \(\cos(p_0u/\sqrt{\min\tau})\cos(q_0w/\sqrt{\min\tau})\) and no discarded ratio restriction. This does not contradict fixed-frequency independence; it identifies exactly where that domination argument changes its limiting test. At nonzero anchor, the same radial pullback rescales the fixed height to \(A/\sqrt\rho\), so it no longer gives the positive fixed homogeneous density. That case is not covered here.


For example, with \(q_0=0\) and \(p_0\ne0\), the cutoff-scale weighted limit is strictly greater than \(-16\pi^2/9\): for each positive-measure time shape, the u variable has a nonzero absolutely continuous positive conditional density, so \(1-\cos(p_0u/\sqrt{\min\tau})\) has strictly positive integral. In this one-frequency cutoff-scale family the value tends to zero as \(|p_0|\to\infty\), by the ordinary one-dimensional Riemann–Lebesgue lemma on each shape followed by the same positive total-mass domination. These assertions are about the exact rescaled cutoff limit, not about taking fixed p large after the fixed-frequency UV limit.
