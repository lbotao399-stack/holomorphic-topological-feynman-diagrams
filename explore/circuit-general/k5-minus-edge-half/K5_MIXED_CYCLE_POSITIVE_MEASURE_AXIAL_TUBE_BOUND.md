# From a certified axial line to an actual positive-measure K5 shape tube

Use the positive physical \(P+Q\) four-shape density of K5_MIXED_CYCLE_PRIMITIVE_SUM_RADIAL_STRUCTURE.md and the certified axial line value \(S_1\) of K5_MIXED_CYCLE_SYMMETRIC_AXIAL_SLICE_CERTIFICATE.md. This note bounds a tube in the actual four-variable shape measure. It neither evaluates the complementary shapes nor claims arithmetic for the full period.

Use the mean/contrast coordinates \(m=(a+b)/2,\ t=a-b,\ R=(\rho+\sigma)/2,\ \eta=\rho-\sigma\). Their Jacobian to the original four shape variables is one. For \(0<\varepsilon\le1/100\) take
\[
 \mathcal T_\varepsilon=\{\,|t|\le1,\ |m-1/2|\le\varepsilon,\ |R-1|\le\varepsilon,\ |\eta|\le\varepsilon\,\}.
\]
Its four-coordinate volume is \(2(2\varepsilon)^3\); transverse to the line it is \((2\varepsilon)^3\). Let \(T(\varepsilon)\) be its contribution with the entire original relative-angle integration.

Fix the angular parameter by \(u_{\rm rel}=1-2\sin^2\theta\) with \(0\le\theta\le\pi/2\), so
\[
 r^2=t^2+\eta^2+4\rho\sigma\sin^2\theta,\qquad
 r_{\rm line}^2=t^2+4\sin^2\theta .
\]
Let \(d_{x0},d_{x1},d_{z0},d_{z1}\) be the four individual anchor distances, and \(s_\alpha=d_{x\alpha}+d_{z\alpha}\). The positive density in the parent four-coordinate domain, including \(d\theta\), is exactly
\[
 \frac{64}{\sqrt\pi}
 \frac{(\rho\sigma)^3\,\sin^2\theta\cos^2\theta}
      {d_{x0}^2d_{x1}^2 d_{z0}^2 d_{z1}^4}
 \left[\frac{1}{r(r+s_0)}+\frac{1}{r(r+s_1)}\right]d\theta .
\]
This follows by parametrizing the same quartic angle integral with \(r^2=A^2+4\rho\sigma\sin^2\theta\), giving the factor \(16(\rho\sigma)^2\sin^2\theta\cos^2\theta/r\) from \(Y\,dr\). On the exact line, integrating this density over t and θ gives \(S_1\) without changing the line measure by a factor of two.

The movements of x and z from the line at the same t and same transverse unit directions each have norm at most \(\varepsilon\sqrt{1+(3/2)^2}<2\varepsilon\). Every line anchor distance is at least one. Hence each tube anchor distance and each \(s_\alpha\) is between \(1-2\varepsilon\) and \(1+2\varepsilon\) times its line counterpart. Also
\[
 1-2\varepsilon \le \rho\sigma=R^2-\eta^2/4 \le1+3\varepsilon,\qquad
 1-3\varepsilon/2\le\rho,\sigma\le1+3\varepsilon/2 .
\]
The exact r² identity yields \(r\ge(1-2\varepsilon)r_{\rm line}\) globally. On \(\sin\theta\ge\sqrt\varepsilon\), \(r_{\rm line}^2\ge4\varepsilon\), so \(r^2/r_{\rm line}^2\le1+3\varepsilon+\varepsilon/4\) and \(r\le(1+2\varepsilon)r_{\rm line}\). All inequalities may ignore the measure-zero corner with zero relative chord. Pointwise comparison of the positive densities gives an upper factor \(k_+=(1+3\varepsilon/2)^6/(1-2\varepsilon)^{12}\) everywhere, and a lower factor \(k_-=(1-3\varepsilon/2)^6/(1+2\varepsilon)^{12}\) on the high-angle set. The exponent 12 is ten anchor powers plus the two factors in \(r(r+s_\alpha)\).

The omitted low-angle line mass is explicit. On the line \(r_{\rm line}\ge2\sin\theta\) and \(s_{\alpha,\rm line}\ge2\), while the anchor product is at least one. Integrating over the full t interval gives a low-angle contribution at most
\[
 \frac{64}{\sqrt\pi}\int_0^{\arcsin\sqrt\varepsilon}
        \sin\theta\cos^2\theta\,d\theta
 =\frac{64}{3\sqrt\pi}\big[1-(1-\varepsilon)^{3/2}\big]
 \le\frac{32\varepsilon}{\sqrt\pi}.
\]
Consequently the following two-sided comparison is rigorous and uniform:
\[
 k_-\left(S_1-\frac{32\varepsilon}{\sqrt\pi}\right)
 \le \frac{T(\varepsilon)}{(2\varepsilon)^3}
 \le k_+ S_1 .
\]
In particular the normalized average tends to its actual certified line value with \(O(\varepsilon)\) error; it is not merely an existence-of-continuity argument.

For \(\varepsilon=1/100\), exact integer comparisons give \(k_->7/10\) and \(k_+<7/5\), using respectively \((197/200)^6/(51/50)^{12}\) and \((203/200)^6/(49/50)^{12}\). The certified line interval gives \(33/20<S_1<5/3\); using \(\sqrt\pi>7/4\) yields the explicit positive-measure tube enclosure
\[
 \boxed{\frac{1027}{125000000}<T(1/100)<\frac7{375000}.}
\]
The transverse volume used here is \(1/125000\), and the genuine four-shape tube volume is \(1/62500\). No cubature or pointwise claim at the degenerate relative-angle corner is required.
