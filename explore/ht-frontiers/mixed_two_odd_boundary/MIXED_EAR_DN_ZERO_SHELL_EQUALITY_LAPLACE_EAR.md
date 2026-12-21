# One exact Laplace-scale crossing for the zero-shell equality ear

For the original physical compensated DN labels, the positive-width Gaussian unit-threshold convention at \(p=0\) makes the **equality ear** particularly simple. The signed full value still requires the actual native shape, and no full sign is claimed. This is an equality integral at positive observation ratio, so it makes no singular atom Taylor assumption at \(w=0\).

At \(w=1\) and \(m=1-\theta,\ d=m(1-m)\), the two derivative means are 1 and \(2m-1\). For the zero threshold the fair phase in the minus Gaussian cancels exactly because \(4+(2m-1)^2/d=1/d\). Thus
\[
D(L)=\frac{2\sqrt L}{\sqrt\pi}\int_0^1 F^4 d^{-1/2}e^{-L/d}\,dm .
\]
The plus primitive vanishes exactly. Pair the minus primitive over \(m\leftrightarrow1-m\); the exact phase-weighted expression is
\[
P(L)=\frac{4a\sqrt L}{\sqrt\pi}\int_{1/2}^1
(F(m)^3-F(1-m)^3)d^{-1/2}\int_0^{2m-1}e^{-(4+s^2/d)L}ds\,dm .
\]
Both integrals are nonnegative and strictly positive for \(a>0\) (the derivative also for \(a=0\)). Use the separated physical measure \(5/(96\sqrt\pi)\int \mathcal B_1(b)b^4 [D(L)/(b+L)^5-P(L)/(b+L)^4]/\sqrt L\, db\,dL\) of [the separated kernel](MIXED_EAR_DN_FINITE_RATIO_SEPARATED_KERNEL.md). Introduce Laplace variable \(t>0\) for the two inverse powers of \(b+L\) and integrate \(L\) exactly. Define
\[
A_D(t)=\frac2{\sqrt\pi}\int_0^1 \frac{F^4/\sqrt d}{t+1/d}\,dm,\quad
A_P(t)=\frac{4a}{\sqrt\pi}\int_{1/2}^1 (F(m)^3-F(1-m)^3)d^{-1/2}
\int_0^{2m-1}\frac{ds}{t+4+s^2/d}\,dm .
\]
The actual zero-shell equality value becomes
\[
\frac5{2304\sqrt\pi}\int_0^\infty t^3 [t A_D(t)-4 A_P(t)]
           \left(\int_0^\infty b^4 e^{-tb}\mathcal B_1(b)\,db\right)dt.
\]
All rearrangements are absolute because each smoothed derivative piece has the explicit \(e^{-4L}\) factor times \(\sqrt L/\sqrt d\), the primitive expression has the same envelope, and the exact old shape behaves as \(O(\sqrt b)\) near zero and \(O(b^{-3/2})\) at infinity. For example the original positive radial enveloping derivative/primitive kernels are integrable by splitting \(b\) at 1 and using \(1/b\) (derivative), 1 (primitive) times the displayed \(L\) envelope. The Laplace inner scalar is finite for each \(t>0\), including original shape sign; it can also integrate \(b\) conditionally as fifth/sixth reciprocal powers of the exact physical fair rates with its correlated Wick factor. This keeps the active/mixed channels, no phase-only replacement.

The ear contrast \(tA_D(t)-4A_P(t)\) has exactly one simple zero on \((0,\infty)\) for every \(a>0\). Its derivative is strictly positive because \(t/(t+1/d)\) increases strictly and each primitive reciprocal decreases. Its value at zero is strictly negative, while at infinity \(tA_D(t)\) approaches a positive angular integral and \(A_P\to0\). At \(a=0\) the contrast is strictly positive on \((0,\infty)\). This supplies an exact single-sign-change splitting before the remaining native shape is applied; the zero-shell actual equality sign still depends on how the signed shape Laplace scalar weighs those two sectors. It cannot be read off the crossing alone.


## The same single ear crossing at every fixed \(0<w\le1\)

The derivative identity has a finite-ratio version at zero threshold: in the separated ear the plus derivative Gaussian and the damped minus derivative Gaussian coincide exactly because
\[
(m-w\theta)^2/d+4w=(m+w\theta)^2/d .
\]
Set \(\delta=1-w,\ \alpha=\delta^2/w,\ t_\lambda=\lambda+\alpha,\ u=w/z\). With \(\mu_\pm=m\pm w\theta\), the normalized (multiplied by \(\sqrt\pi\)) angular transforms now read
\[
\widehat A_D(\lambda,w)=2\int_0^1 \frac{F^4/\sqrt d}
{w\lambda+\delta^2+\mu_+^2/d}\,dm,
\]
\[
\widehat A_P(\lambda,w)=2a\int_0^1\frac{F^3}{\sqrt d}\left[
(1-w)\int_0^{\mu_+}\frac{ds}{w\lambda+\delta^2+s^2/d}
+(1+w)\int_0^{\mu_-}\frac{ds}{w\lambda+\delta^2+4w+s^2/d}
\right]dm .
\]
The negative mean in the second term is represented by its signed integral (or the odd arctangent). The physical value is \(5/(96\pi)\) times
\[
\int_0^\infty \lambda^3
 \big[\lambda\widehat A_D(\lambda,w)-4\widehat A_P(\lambda,w)/w\big]
 \big[A_5(t_\lambda)-M_5(t_\lambda;u)\big]d\lambda
\]
with the exact active/mixed resolvents as in the equality proof and the physical \(u=w/z\). For \(w<1\), \(\alpha>0\) regulates every \(b\) tail without removing physical damping. This formula follows by the same exact L integration after exponentiating \(b+wL\); the primitive extra factor is \((b+wL)/w\), explaining \(4/w\).

The original physical primitive ear is positive for \(0<w\le1,a>0\) by pairing the angular reflection (the plus mean dominates the magnitude of the minus mean whenever needed). Therefore \(\widehat A_P\), its positive L-Laplace integral, is strictly decreasing, not just the integrand of its signed arctangent form. The derivative transform multiplied by \(\lambda\) is increasing pointwise. The normalized contrast starts negative and ends positive, so it again has exactly one simple **Laplace-scale** crossing for each such fixed observation ratio. This is not a crossing count or sign theorem in the actual observation ratio \(w\).
