# Actual reflected Gaussian positivity on a substantial below-equality interval

For the same fixed Gaussian physical derivative \(H(p)=e^{-p^2}\) and compensated DN labels, the full actual response satisfies
\[
xF_H(w;-b)>0\qquad(0<w\le47/100,\quad 0\le b\le57/100).
\]
In particular the interval covers every reflected source up to the exact \(b_\infty<.567\) of the far theorem. This is a pointwise primitive sign result before radial integration; it does not rely on a numerical observation scan, equality interpolation, or a large-\(w\) approximation. Nothing is asserted for the remaining gap \(47/100<w<1\).

Use the established native shape positivity and original physical \(P_w=a[(1-w)I_++(1+w)e^{-4wL}I_-]\) with \(a=-b\), \(I_\pm=\int_0^1 F_\theta^3\bar h_L(1-\theta\pm w\theta)d\theta\), \(F_\theta=1+b(\theta-1/2)\). Fix any \(L>0\) and let \(Q_0=\sqrt{L/(L+1/4)}\). For \(d=\theta(1-\theta)\) the exact Gaussian primitive is \(\bar h_L(\mu)=\sqrt{L/(L+d)}\int_0^\mu e^{-Ls^2/(L+d)}ds\). If \(0\le\mu\le1\), its lower bound is \(Q_0 f(\mu)\), \(f(\mu)=\mu-\mu^3/3+\mu^5/10-\mu^7/42\). Apply the alternating Taylor bound to \(e^{-s^2}\); \(f\) is increasing on \([0,1]\). On positive sectors bound the source weight from below by \(F_e(\theta)^3=(1+\frac{57}{100}(\theta-\frac12))^3\) on \(\theta\le1/2\) and by one on the other half. The resulting exact polynomial integrals are \(P_+(w)=\int_0^1 F_e^3 f(1-(1-w)\theta)d\theta\), and \(P_-(w)=\int_0^{1/(1+w)} F_e^3 f(1-(1+w)\theta)d\theta\), respectively increasing and decreasing with \(w\) as indicated by their means and positive domains.

The only negative primitive part is the negative minus-ray mean at \(m=1-\theta<p=w/(1+w)\). On that cap the source weight is at most \((F_*-b_*m)^3\), \(b_*=57/100,\ F_*=1+b_*/2\), because \(m<1/2\). The normalized primitive magnitude is at most \((w-(1+w)m)/(2\sqrt{m(1-m)})\), using \(\sqrt{L/(L+d)}/Q_0\le1/(2\sqrt d)\). The cap integral \(N(w)\) with these bounds is increasing in \(w\) by its nonnegative integrand and increasing size. Use the convex chord \( (1-m)^{-1/2}\le1+(\sqrt{1+w}-1)m/p\) on \(0\le m\le p\). Define
\[
I_k=\frac12\int_0^1 \tau^{k-1/2}(1-\tau)(F_*-b_*p\tau)^3 d\tau\quad(k=0,1).
\]
After \(m=p\tau\), the cap is bounded by \(w^{3/2}[I_1+(I_0-I_1)/\sqrt{1+w}]\). These are exact rational moments of a short polynomial; \(I_0>I_1\) so a rational lower bound on \(\sqrt{1+w}\) is in the correct direction. A rational upper bound on \(\sqrt w\) completes the upper estimate \(N_{\rm up}\).

For each of five closed observation bands \([l,u]\subset[0,.47]\), division of the physical bracket by \((1+w)Q_0\) gives the lower bound
\[
\frac{1-u}{1+u} P_+(l)+\min(0,P_-(u)-N_{\rm up}(u)).
\]
This uses the retained minus attenuation \(0<e^{-4wL}\le1\): when the certified minus contribution is negative its entire unattenuated lower value is safe, and otherwise zero is safe. The exact rational short replay checks the bands \([0,.35],[.35,.4],[.4,.45],[.45,.46],[.46,.47]\), using explicit squared rational radical guards. The smallest strict lower is greater than \(2.58\cdot10^{-4}\). Hence \(P_w(L)\le0\) at every scale on the claimed physical source interval (strict for \(b>0\)), and the full derivative insertion and original folded shape are strictly positive. The actual signed radial integral is therefore strictly positive. The estimates do not replace the correlated physical pin law; they only control the Gaussian ear before it.

Run `node MIXED_EAR_DN_GAUSSIAN_REFLECTED_BELOW_EQUALITY_REPLAY.js`; no floating arithmetic enters the assertions and no old covariance moments are recomputed. The physical folded-shape positivity is the prior exact consequence of the active/mixed moment ordering.
