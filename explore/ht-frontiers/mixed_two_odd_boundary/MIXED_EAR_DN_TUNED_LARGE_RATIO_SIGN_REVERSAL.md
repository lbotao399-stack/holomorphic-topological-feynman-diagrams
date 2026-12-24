# Actual large-ratio sign reversal at the unique physical cusp tuner

For the same two named competing equal-chord DN physical labels, original exterior, two odd marks, exact compensated source, ungated graph and common oriented folded normalization, fix \(x=|x_0|>0\) and any positive finite \(\Delta=B/x\). Let \(\gamma_*(\Delta)\in(-2,0)\) be its unique physical cusp tuner. The **actual** pointwise oriented folded density has
\[
\lim_{w\to\infty} w^2\,x F_{\rm DN,\gamma_*}(w;x)=\mathscr A(\Delta)>0,\qquad w=|x_1|/x.
\]
By the previously proved strictly negative finite interval near \(w=0^+\) and the continuity through the equality point \(w=1\) proved below, there is at least one finite positive ratio zero and the physical signed response reverses sign between sufficiently small and sufficiently large ratios at each finite marker scale. This is not a claim of uniqueness of the zero, its order, or a certified moderate numerical location. Orientation reversal reverses both signs.

## Exact large-ratio collapse

Recall the exact active and mixed four-ray formulas used in MIXED_EAR_DN_TUNED_FINITE_RATIO_INTERVAL.md, in common positive normalization \(8/189\). Use \(t=\kappa v\) with unit-scale Gamma shape \(1/2\), \(R=r/\kappa\) with Beta shape \((1/2,5)\), and uniform ear split \(\theta\). These three independent variables have the same distribution in both charts; the active chart still has the conditional \(q\)-shape and the mixed chart has old shape law \(W/M\). Each ray has signs \(\eta,\tau\), exponent \(e^{-t(1+w^2-2kw)}\) before the \(e^{-t}\) is put into the Gamma law, and \(|k|\le1\). The mixed corrected Wick factor is \(\Phi(w^2v/z)\) with \(\Phi(u)=(1-2u)e^{-u}\); no such factor is in the active chart. The physical marker factor is exactly
\[
F_\gamma^4\overline H(1-\theta+\tau\theta w)
+2\gamma t F_\gamma^3(1-\tau w)\overline h_d(1-\theta+\tau\theta w),
\quad h_d(u)=\Delta\tanh(u/\Delta),\ H=h_d',
\]
with the Gaussian displacement scale \(\sqrt{\theta(1-\theta)/(t R)}\) and density \(e^{-Y^2}/\sqrt\pi\) for normalized \(Y\). This is the finite, not a truncated small-ratio, ray formula.

Set \(\lambda=w^2t\). The Gamma radial density becomes \(w^{-1}\lambda^{-1/2}e^{-\lambda/w^2}\,d\lambda/\sqrt\pi\); the regular ray factor then tends to \(e^{-\lambda}\). The passive argument divided by \(w\) has Gaussian mean \(\tau\theta+(1-\theta)/w\) and scale \(\sigma_0=\sqrt{\theta(1-\theta)/(\lambda R)}\). The scaled derivative term is an elementary approximate identity of mass \(2\Delta\):
\[
w\,\overline H\longrightarrow\frac{2\Delta}{\sqrt\pi\sigma_0}
e^{-\theta^2/\sigma_0^2},\qquad
\overline h_d\longrightarrow \tau\Delta\,\operatorname{erf}(\theta/\sigma_0).
\]
At the same time \(w t(1-\tau w)=\lambda(w^{-1}-\tau)\), so the limiting scaled marker factor is independent of both ray signs:
\[
Q_\infty=\Delta\left[
\frac{2F_\gamma^4}{\sqrt\pi\sigma_0}e^{-\theta^2/\sigma_0^2}
-2\gamma\lambda F_\gamma^3\operatorname{erf}(\theta/\sigma_0)\right].
\]
For the physical negative source \(\gamma\), both terms are nonnegative and the first is strictly positive in the interior.

The mixed argument remains exactly \(\lambda(1-R)/z\); this follows from \(1/\kappa=1-R\) in that chart. After the rescaling, both charts have the same normalized Gamma law of \(\lambda\) and the same \(R,\theta\) law. Since their remaining covariance shape has disappeared from \(Q_\infty\) and the limiting regular exponent, the exact large-ratio difference is
\[
\mathscr A(\Delta)=\frac8{189}\,
\mathbb E_{\lambda,R,\theta,W/M}\left[
\left(1-\Phi\!\left(\frac{\lambda(1-R)}z\right)\right)Q_\infty\right]>0 .
\]
For physical \(u>0\), \(1-\Phi(u)>0\). All interior laws are nonzero and positive. This proves strictness without needing a numerical integration of either individual amplitude.

For domination, at \(w\ge4\) the total exponent is bounded by \(e^{-\lambda/2}\); \(|\Phi|\le1\). The approximate identity bound is \(w|\overline H|\le2\Delta/(\sqrt\pi\sigma_0)\). The scaled primitive contribution is bounded by a constant times \(\Delta\lambda\) for the whole physical source interval. Since \(\sigma_0^{-1}\le\sqrt\lambda/\sqrt{\theta(1-\theta)}\), the radial/split integral of the bound is finite. This proves the exact limit, with no interchange of an unbounded tanh approximation and the native shape integral.

An optional explicit check on the leading coefficient is \(\mathscr A(\Delta)>2^{-27}\Delta\) on the selected tuner. Use the proven source bound \(-\gamma<.9\), so \(F_\gamma>1/2\); restrict \(\lambda\in[1/2,1],\,R\in[1/20,1/10],\,\theta\in[1/4,1/2],\,z\le1/30\). The normalized masses of these four independent restrictions exceed \(1/12,3/40,1/4,1/50\): the first two are immediate Gamma/Beta density lower bounds; the fourth follows from \(W_\chi(z)\ge W_{0,\chi}z^{-1/2}/2\) on this range by the earlier \(|\Psi_\chi-1|\le15z\), \(m_0>1/120,\ M<3/50\). On the box, \(1-\Phi>1/2,\ 1/\sigma_0>1/4,\ e^{-\theta^2/\sigma_0^2}>3/4\). The limiting contribution with the derivative marker alone is therefore greater than \((8/189)(1/2)(3/256)(1/12)(3/40)(1/4)(1/50)\Delta>2^{-27}\Delta\). This is an exact finite limit margin but does not itself bound a numerical large-ratio onset.

## Uniform integrable continuity through \(w=1\)

For compact \(w\)-ranges avoiding 1, \((1+w^2-2kw)\ge(w-1)^2\) gives immediate continuity. Near \(w=1\) that estimate alone loses the radial damping, so retain the two ear signs. Put \(w\in[1/2,2]\). For \(\tau=+1\), the potentially troublesome primitive factor is \(t|1-w|\); the estimate \(|1-w|e^{-t(w-1)^2}\le t^{-1/2}\) absorbs it into a radial moment of order \(1/2\) rather than 1. The bounded derivative-marker contribution needs only moment order zero. For \(\tau=-1\), the negative ear phase has additional positive damping \(R\); retain it.

In the active chart let \(Q=q/\kappa,\ S=1/\kappa\), so \((Q,R,S)\) has Dirichlet shapes \((3/2,1/2,7/2)\). For \(\tau=+\), \(1-k\ge2\min(Q,S)\), giving an integrable inverse-power-1 bound after the absorbed \(t\) integral. For \(\tau=-\), \(1-k\ge2(R+\min(Q,S))\) gives inverse-power \(3/2\); \(Q+R\) has leading shape 2 and \(S+R\) shape 4, so the bound is finite. These estimates use \(2w\ge1\) in the exponent.

In the mixed chart use \(c=1-2V,\ V=P/\tau_{\rm tree}\) from the exact native Beta calculation and put \(d=1-|c|=2\min(V,1-V)\) (this \(\tau_{\rm tree}\) is distinct from the ray sign). Under \(W/M\) one has \(\mathbb E V^{-1}=16/5\): substitute \(k=-1,s=0\) into the same positive Beta chain for \(\mathcal I_k(s)\), which removes the power of \(P\) and leaves four ordinary convergent Beta integrals. Also \(1-V\ge bK/\tau_{\rm tree}\), since \(\tau_0-P\ge0\) in that chart, and \(bK/\tau_{\rm tree}\) conditional on the other edges has Beta law \((3/2,7/2)\) by the positive \(b\) integration. Hence \(\mathbb E(1-V)^{-1}\le8\) and \(\mathbb E d^{-1}\le28/5\). For \(\tau=+\), \(1-k\ge(1-R)d\); the separate factor \((1-R)^{-1}\) is integrable. For \(\tau=-\), \(1-k\ge2R+(1-R)d\ge R+d\). After integrating the radial \(t\) moment, the adverse \(R\) factor is bounded, apart from its harmless constant, by
\[
\int_0^\infty R^{-1/2}(R+d)^{-3/2}\,dR=2/d.
\]
The physical \(|\Phi|\le1\) is enough here. All ray bounds dominate uniformly near \(w=1\). This supplies continuity of the actual amplitude through that point, and the finite zero follows by the intermediate value theorem.

The large-limit calculation itself also applies at any fixed negative compensated source in its physical interval. For a fixed positive compact old0 band, large \(|x_1|\) is therefore positive in the common orientation even at its common negative tuner, by the same uniform-on-compact domination. This yields an integrated sign reversal when that same common tuner has an independently certified negative small-ratio interval (for example the near-unity band theorem); no negative small-ratio claim is made here for arbitrary band weights.
