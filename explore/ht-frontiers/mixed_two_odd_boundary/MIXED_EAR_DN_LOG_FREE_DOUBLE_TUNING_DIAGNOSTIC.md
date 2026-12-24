# Exact diagnostic for double tuning with no logarithm at equality

To remove the equality \(w=1\) logarithmic cusp while keeping the physical derivative nonnegative, one must place its positive-ray support in \([1,\infty)\): the exact logarithmic factor is a nonzero positive source constant times \(h(1)=\int_0^1 H(p)dp\). The construction below uses a genuinely near band, \(1\le p<P\), not the previously certified centered-plus-remote mixture. The following exact single-threshold diagnostic tests that possibility without taking a large-\(p\) or small-\(w\) numerical limit.

For fixed source \(a\in(0,2)\), threshold \(p>0\), write \(m=1-\theta,\ d=m(1-m),\ F=1+a(m-1/2)\). Use the exact passive kernel \(K_a(p)\) in [the translated-marker theorem](MIXED_EAR_DN_TRANSLATED_ODD_MARKER_TUNER_AND_PURE_EQUALITY_CUSP.md), so the physical threshold linear coefficient is \(C_a(p)=K_a(p)/40\). Its actual quadratic coefficient is the explicit kernel
\[
Q_a(p)=\frac8{189\pi}E_{R,m}\!\left[\sqrt{\frac R d}
\sum_{n=1}^{2}q_n(1-R)^n n!\left\{
F^4\sum_{\epsilon=\pm1}(1+R(p+\epsilon m)^2/d)^{-n-1}
-2a(n+1)F^3\!\int_{p-m}^{p+m}(1+Rs^2/d)^{-n-2}ds
\right\}\right],
\quad(q_1,q_2)=(-21/25,13/50),
\]
where \(m\) is uniform and \(R\sim{\rm Beta}(1/2,5)\) independent. Derivation: for a single shell the derivative Gaussian kernel pairs the two thresholds, and the odd step primitive is the Gaussian density integrated between the paired thresholds. Gaussian factor \(\sqrt{tR/(\pi d)}\) cancels the Gamma \(t^{-1/2}/\sqrt\pi\) radial power exactly. The derivative/primitive have powers \(t^n,t^{n+1}\) respectively, yielding the two exact elementary integrals over \(t\) above, with the primitive coefficient \(2a\) in the physical orientation. Absolute convergence follows from bounded shell insertions after Gaussian averaging; for a threshold bounded away from kink \(p=m\) the same argument is uniformly dominated, and at \(p=m\) the relevant \(d^{-1/2}\) bound is still integrable. Thus \(Q_a(p)\) is continuous for \(p\ge1\), by the displayed kernels. The inner \(s\) integral is an elementary rational/arctangent primitive. This is a simultaneous native angular test, not an assertion of any remaining sign.

For nonnegative even \(H\) supported beyond 1, \((C,Q)=\int H(p)(C_a(p),Q_a(p))dp\). One sufficient obstruction would be a strictly separating functional \(sC_a(p)+tQ_a(p)>0\) for every shell in that cone, or a corresponding nonnegative functional with only measure-zero zero set. Conversely, a robust existence certificate is three finite shell directions with the origin **strictly inside** their triangle. Replace each shell with a smooth nonnegative compact bump supported above 1: continuity preserves the strict interior; the barycentric weights then yield a smooth positive marker canceling both coefficients exactly. This construction automatically keeps \(A_{\log}=0\) and \(A_{\rm even}>0\) because the primitive is odd, monotone and nonzero. It leaves the cubic sign open. A concrete two-band solution is established in [the physical log-free double-tuning proof](MIXED_EAR_DN_LOG_FREE_DOUBLE_TUNING.md); the diagnostic does not require a general cone classification.
