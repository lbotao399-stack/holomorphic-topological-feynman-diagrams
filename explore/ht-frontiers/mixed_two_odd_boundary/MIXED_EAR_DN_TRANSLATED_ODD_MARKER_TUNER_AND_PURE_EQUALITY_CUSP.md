# Translated physical odd markers: a tuner approaching the source endpoint and a pure equality cusp

This constructs a distinct smooth finite physical marker family for the same original compensated DN labels and orientation. It does not change the graph, exterior, odd insertion convention or conductance integration. It gives an asymptotically exact tuner and a nonanalytic equality shape; it does not assert a sign for the full equality value with this new marker.

Fix an even \(C^\infty\) bump \(\psi\ge0\) supported on \([-1,1]\), normalized by \(\int\psi=1\). For \(P>2\), define an even derivative on the normalized passive coordinate by \(H_P(p)=\psi(p-P)\) for \(p\ge0\) and reflect evenly, and define the bounded smooth odd primitive \(h_P(u)=\int_0^u H_P(p)dp\). Thus \(h_P=0\) on \(|u|\le P-1\), equals \(\pm1\) sufficiently far out, and \(h_P(1)=0\) exactly. At a fixed physical old0 \(x>0\), this is realized by the original physical marker \(h_{\rm phys}(z)=x h_P(z/x)\). It is an allowed smooth marker with two positive derivative bands, not the centered tanh marker.

For all sufficiently large \(P\), there is exactly one physical negative-source cusp tuner \(\gamma_P=-a_P\) in the source interval \(-2<\gamma<2\), and
\[
a_P=2-\frac{30}{7P}+O(P^{-2}).
\]
At this fixed tuned source the actual equality expansion has no \((w-1)\log|w-1|\) term, but has strictly positive even cusp coefficient. With \(\delta=w-1\) and a finite real linear coefficient \(B(P)\),
\[
xF_{\rm DN,P}(1+\delta)-xF_{\rm DN,P}(1)
 =B(P)\delta+A_{\rm even}(P)|\delta|+o(|\delta|),
\quad
A_{\rm even}(P)=\frac{7}{96P^2}+O(P^{-3})>0 .
\]
The second difference detects \(A_{\rm even}\) and the one-sided slopes differ by \(2A_{\rm even}\). No local minimum or equality amplitude sign is inferred, since \(B(P)\) and the equality value are not computed here.

## Passive tester: sign reversal near the source endpoint

For arbitrary even bounded integrable derivative \(H\) of the odd marker, the exact normalized cusp from MIXED_EAR_DN_TANH_TUNER_NONMONOTONE_SCALE.md reads
\[
40C_H(a)=\int_0^\infty H(p)K_a(p)dp,\quad
K_a(p)=\int_{\theta,r}\!\big[F^4(f_0(p-m)+f_0(p+m))
  -2aF^3\!\int_{p-m}^{p+m}f_1(s)\,ds\big].
\]
This formula is not specific to tanh; its derivation pairs the derivative rays and writes the primitive as the integral of its own derivative. Here \(m=1-\theta,\ d=m(1-m),\ F=1+a(m-1/2),\ r\sim{\rm Beta}(1/2,11/2)\), and \(f_0=(2\sigma)^{-1}(1+s^2/\sigma^2)^{-3/2}\), \(f_1=3(4\sigma)^{-1}(1+s^2/\sigma^2)^{-5/2}\), \(\sigma^2=d/r\).

The new uniform two-term passive tail is
\[
K_a(p)=\lambda(a)p^{-2}-\kappa(a)p^{-3}+O(p^{-4}),\quad
\lambda(a)=\frac{64}{63}(1-a/2)(1+3a^2/16),\quad
\kappa(a)=10\int_0^1 m(1-m)F^4\,dm .
\]
The same error order holds for source derivatives on compact a intervals since all source dependence is finite polynomial. For a direct derivation, write \(\mathcal B={\rm B}(1/2,11/2)\), \(\nu=9/2\), \(A=s^2/d\). Integrating \(r\) in \(f_0\) cancels \(r^{-1/2}\) against \(\sqrt r\) and produces
\[
\frac1{2\sqrt d\,\mathcal B}\int_0^1(1-r)^\nu(1+Ar)^{-3/2}dr
=\frac1{\sqrt d\,\mathcal B A}
 \left[1-\nu\int_0^1(1-r)^{\nu-1}(1+Ar)^{-1/2}dr\right].
\]
The remaining integral is \(A^{-1/2}{\rm B}(1/2,\nu)+O(A^{-1})\): the absolute difference is at most \(A^{-1/2}\int_0^1[r^{-1/2}-(r+A^{-1})^{-1/2}]dr\le2/A\). Since \(\nu{\rm B}(1/2,\nu)/\mathcal B=5\), this gives \(\sqrt d/(\mathcal B s^2)-5d/|s|^3+O(d^{3/2}/s^4)\). For \(f_1\), compare \((1-r)^\nu\) to 1 with \(0\le1-(1-r)^\nu\le\nu r\); extend the leading pure-power integral to infinity. This gives \(\sqrt d/(2\mathcal B s^2)+O(d^{3/2}/s^4)\), **no** \(|s|^{-3}\) term. Errors are uniform for \(d\le1/4\) and \(|s|\ge1\). Symmetric shifts \(p\pm m\) and the centered primitive interval cancel the odd shift correction from \(p^{-2}\); the two \(f_0\) subleading terms give the precise \(-\kappa p^{-3}\).

Consequently \(40 C_{H_P}(a)=\lambda(a)P^{-2}-\kappa(a)P^{-3}+O(P^{-4})\), uniformly on \(0\le a\le2\), by the fixed bounded translated support (and evenness of \(\psi\)). The formal endpoint \(a=2\) has negative cusp at large \(P\) since \(\lambda(2)=0,\ \kappa(2)=80/21>0\). At \(a=0\) the cusp is positive. Uniform positivity away from any collar of \(a=2\) follows from \(\lambda>0\), while inside a fixed sufficiently short collar the cusp derivative is strictly negative for all large \(P\) since \(\lambda'(2)=-8/9\). This proves existence and uniqueness in \(0<a<2\). Positive physical source, i.e. \(a<0\), has strictly positive derivative and primitive terms in the original normalized cusp master, because \(F>0\), \(H_P\ge0\), and its symmetric convolution has positive odd-primitive value for positive mean. It gives no other physical root. At the unique root, \(\lambda(a_P)=O(P^{-1})\) forces \(2-a_P=O(P^{-1})\); expanding \(\lambda,\kappa\) at 2 gives \(2-a_P=(80/21)/(8/9)P^{-1}+O(P^{-2})=30/(7P)+O(P^{-2})\).

## Physical equality cusp with exact leading coefficient

The equality nonanalytic proof for the tanh case uses only the old shape endpoint bounds, bounded odd \(h\), bounded \(H,H'\), and the Lipschitz property of \(h\); every fixed smooth compact derivative profile above obeys these. Thus its logarithmic coefficient is \((5a/192)h(1)(1+a^2/4)\), and its even coefficient is the exact positive Gaussian integral
\[
A_{\rm even}(a,h)=\frac{a}{6\sqrt\pi}\int_0^\infty e^{-4L}L^{-1/2}
 \int_0^{1/2}(F_\theta^3-F_{1-\theta}^3)\bar h_L(1-2\theta)\,d\theta\,dL .
\]
In the previous proof the \(h(1)\) factor comes from the plus primitive radial \(t^{-1}\) coefficient; if it vanishes, that entire logarithmic leading term vanishes and the regular linear term and minus-primitive even cusp remain. Positivity of the even coefficient holds because bounded monotone nontrivial odd \(h_P\) becomes strictly increasing after Gaussian smoothing at every interior split. No source derivative or marker-scale derivative is taken when varying the physical ratio.

There is an exact elementary reduction of the remaining Gaussian integral in this translated family. For \(p=1-2\theta\ge0,d=\theta(1-\theta)>0\), pairing the two thresholds of the odd primitive gives
\[
\int_0^\infty e^{-4L}L^{-1/2}\bar h_{P,L}(p)dL
 =\frac1{\sqrt{\pi d}}\int_{P-1}^{P+1}\psi(s-P)
       \int_{s-p}^{s+p}\frac{dv}{4+v^2/d}\,ds .
\]
Indeed the smoothed primitive is the positive integral of the paired Gaussian tail difference, which is the integral of the Gaussian density on \([s-p,s+p]\) at each \\(L\). Tonelli integrates the radial weight exactly. Uniformly in the split, this is \(2p\sqrt d/(\sqrt\pi P^2)+O(p\sqrt d P^{-3})\). Evaluate at \(a_P=2+O(P^{-1})\), where \(F_\theta^3-F_{1-\theta}^3=(1+p)^3-(1-p)^3\) at \(a=2\). The remaining integral is
\[
\int_0^{1/2}(F_\theta^3-F_{1-\theta}^3)p\sqrt d\,d\theta
 =\tfrac14\int_0^1(6p^2+2p^4)\sqrt{1-p^2}\,dp=7\pi/64 .
\]
Hence \(P^2 A_{\rm even}\to[2/(3\pi)](7\pi/64)=7/96\), with the stated \(O(P^{-1})\) in the scaled value. This is a physical demonstration that the centered tanh logarithmic cusp is not universal for all parity-compatible odd profiles: the even cusp survives and its coefficient is explicitly controlled in an original translated marker family.


## Equality-cusp transfer beyond tanh (proof dependencies)

See [Exact nonanalytic expansion at the physical equal ratio](MIXED_EAR_DN_EQUAL_RATIO_NONANALYTIC_PHYSICAL_CUSP.md), especially “Source of the logarithm,” “Other ray terms and the even cusp,” and the final differentiated audit, and [Exact radial master](MIXED_EAR_DN_EQUAL_RATIO_EXACT_RADIAL_MASTER_AND_SIGN_OBSTRUCTION.md), its `L=tR` equality-tail derivation. Here is the explicit marker audit; no analyticity of the translated profile or tanh identity is used. At the exact native Gaussian law the argument is \(m_\pm=(1-\theta)\pm\theta w+\sqrt{\theta(1-\theta)/(tR)}Y\), with \(Y\) of density \(e^{-Y^2}/\sqrt\pi\). The ear uses only \(h(m_\pm)\) and \(H(m_\pm)\). The derivative in (w) puts \(\pm\theta H(m_\pm)\) and \(\pm\theta H'(m_\pm)\) in their places. For \(h\in C_b^2\), these are uniformly bounded and dominated differentiation is valid; bounded Lipschitz \(h\) gives \(\left|E h(m_+)-h(1+\delta\theta)\right|\le\min(2\|h\|_\infty,\|h\|_{\rm Lip} E|Y|/(2\sqrt{tR}))\le C(tR)^{-1/4}\). This is exactly the marker estimate in the logarithm section; the Beta expectations with \(R^{-1/4}(1-R)^{-3/2}\) and \((1-R)^{-7/4}\) are both finite. The old-shape bounds contain no marker dependence.

For the negative ray at equality, oddness gives the paired \\(I(L)\) of the radial-master proof. Its absolute value is uniformly bounded by \(\|h\|_\infty\int_0^{1/2}|F_\theta^3-F_{1-\theta}^3|d\theta\), so precisely the same \(e^{-4L}L^{-1/2}\) domination applies on \(L\le t/2\); \(L>t/2\) is exponentially negligible. This proves \(t^{3/2}G_-(1,t)\to-K\) with the same exact \(K\). Away from equality all differentiated domination uses the bounded insertion and its first \(w\)-derivative above, with no monotonicity requirement. Therefore both expansions hold for any bounded odd \(C_b^2\) marker (one can weaken the smoothness, but it is unnecessary here). For the translated bump only, strict positivity of (I(L)\) follows because the Gaussian density is positive everywhere, so convolution of its nonnegative nonzero derivative is strictly positive at each finite positive (L\) and interior split, even though the unsmoothed marker has a plateau. The tanh conclusion of monotonicity across equality **does not transfer** when the logarithmic coefficient vanishes.



The passive Beta moment, the source-endpoint slope, and the angular coefficient were independently checked symbolically: κ(2)=80/21, λ′(2)=−8/9, and the final angular integral is 7π/64.
