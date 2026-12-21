# Explicit finite positive ratio interval for every finite marker scale

For the two actual competing DN labels, common orientation, physical finite tanh and selected analytic cusp branch of MIXED_EAR_DN_TUNED_QUADRATIC_ALL_FINITE_MARKER_SCALES.md, put \(s=\min(B/x,1)\). The exact dimensionless physical density \(xF_{\rm DN}(w;x)\) is strictly negative on the whole explicit interval
\[
0<w=|x_1/x|\le2^{-27}s^3,\qquad 0<B/x<\infty .
\]
This is not an all-ratio statement. The selected tuner need not be the only tuner outside its proven source bracket. The result is pointwise in \(x\); the stronger near-unity finite-ratio theorem \(w\le2^{-18}\) and its common integrated-band corollary are separate.

The native scalar estimates of MIXED_EAR_DN_TUNED_FINITE_RATIO_INTERVAL.md are independent of the marker scale. In that notation:
\[
M>1/18,\quad L(b)<(13/25)\sqrt b,\quad
|L(b)-4\sqrt\pi\,m_0\sqrt b-3Jb|<2 b^{3/2}.
\]
The one new step is a uniform folded regular-ray bound controlled by inverse powers of \(s\), not by \(B/x\) itself.

Use normalized \(t\sim\mathrm{Gamma}(1/2,1)\), \(v\le t\), \(|\gamma|\le2\) on all selected source pieces, and the exact four-ray master. Thus \(|F_\gamma|\le2\). The real Gaussian-averaged normalized primitive at pin is at most 1 in absolute value: \(h_d(u)=(B/x)\tanh(u/(B/x))\) is odd and 1-Lipschitz, so its Gaussian average is odd and 1-Lipschitz too, and the pin mean has magnitude at most 1. The marker derivative bounds are \(|H|\le1,\ |H'|\le2/s,\ |H''|\le2/s^2\). The marker factor coefficients at pin are therefore bounded by
\[
16+32t,\qquad (32+64t)/s,\qquad (16+64t)/s^2
\]
at degrees 0, 1, 2 respectively. The exact even ray factor \(f=f_0+w^2f_2+\cdots\) has
\[
|f_0|\le16+32t,\qquad
|f_2|\le(16+144t+192t^2+64t^3)/s^2
\]
by the same \(|k|\le1\) ray exponent estimate as in the near-unity proof.

The even complex Cauchy radius can be taken to be \(s/4\). Then every normalized tanh argument has imaginary part at most \(1/4\), implying \(|H|\le2\) on the Gaussian contour. The primitive is bounded by \(1+2|w|\le3/2\) on that disk by starting from its real pin Gaussian average and integrating the shifted derivative. Consequently
\[
\sup_{|w|\le s/4}|f(w)|\le e^{9t/16}(32+60t),\qquad
|f-f_0-w^2f_2|\le342 e^{9t/16}(32+60t)\frac{w^4}{s^4}
\]
for real \(|w|\le s/8\). As before the mixed Wick factor is bounded by 1 on its physical real argument.

In the cubic error decomposition, the scalar pin error uses \(\mathbb E[t^{3/2}(16+32t)]<48\); the cross pin-loss error uses \(\mathbb E[\sqrt t(16+144t+192t^2+64t^3)]<557\) divided by \(s^2\). The regular Cauchy error uses \(\mathbb E[e^{9t/16}(32+60t)]<184\). Inserting the common physical normalization \(8/189\) and the native pin bounds yields
\[
|xF_{\rm DN}-Cw-Dw^2|
<294\,\frac{|w|^3}{s^2}+5328\,\frac{w^4}{s^4}
<295\,\frac{|w|^3}{s^2}
\]
on \(0<w\le2^{-27}s^3\). Indeed the first cubic constant follows from \((8/189)[2\cdot18\cdot48+(13/25)\cdot18\cdot557]<294\), after enlarging \(1\le s^{-2}\), and the quartic constant from \((8/189)2\cdot342\cdot184<5328\).

At the exact selected cusp tuner \(C=0\), while \(D<-s/(96000\pi)\) by the all-marker-scale proof. The positive remainder coefficient is at most \((295/2^{27})s<s/(96000\pi)\), by \(\pi<22/7\). This establishes the stated finite interval with no ratio extrapolation and includes both tails in marker scale.
