# Exact transverse-min majorant: full positive P+Q below π^(9/2)/4

This is a new full-domain **upper bound**, not a numerical or arithmetic evaluation of the full mixed scalar. It retains the pointwise transverse minimum in the two-anchor quartic majorant rather than replacing it by separated monomials before integration. The previous independent lower \(P+Q>19\) in K5_MIXED_CYCLE_SECOND_ELIMINATION_AND_GLOBAL_BRACKET.md remains in force.

Work in the common fixed-terminal frame for both terms of P+Q, with two movable points having axial coordinates a,b and transverse radii ρ,σ. Put \(Y(r)=\sqrt{(r^2-A^2)(B^2-r^2)}\) on their angle radius interval, and \(F_s=\int_A^B Y(r)/(s+r)\,dr\). Here \(s=s_0\) or \(s_1\) is the corresponding anchor perimeter without r, and \(B\le s\) for either triangle. An elementary AM–GM bound gives
\[
 \int_A^B Y(r)\,dr
 \le \frac{\pi}{8}(B-A)^2(A+B):
\]
write \(r=A+(B-A)y\), then \(Y=(B-A)\sqrt{y(1-y)}\sqrt{(r+A)(r+B)}\), bound the last factor by \(r+(A+B)/2\), and use the mass π/8 and midpoint mean of the symmetric Beta weight. Consequently
\[
 F_s\le\frac{\pi}{8}(B-A)^2\frac{A+B}{s+A}
       \le\frac{\pi}{2}\min(\rho^2,\sigma^2).
\]
In the last step \(B-A\le2\min(\rho,\sigma)\) follows from the axial chord formulas. The same majorant applies to each of the two terms, with strict inequality almost everywhere from the positive r variation on a nondegenerate angle interval. No separate parity decomposition is used.

## Exact integration of the majorant

In the common-cylinder density, the normalized prefactor is \(4/\sqrt\pi\), with transverse factors \(\rho\sigma\), and anchor denominators
\[
 [(a^2+\rho^2)((a-1)^2+\rho^2)]
 [(b^2+\sigma^2)((b-1)^2+\sigma^2)^2].
\]
The two axial factors integrate exactly:
\[
 \begin{aligned}
 C(\rho)&=\int_\mathbb R\frac{da}{(a^2+\rho^2)((a-1)^2+\rho^2)}
     =\frac{2\pi}{\rho(1+4\rho^2)},\\
 D(\sigma)&=\int_\mathbb R
     \frac{db}{(b^2+\sigma^2)((b-1)^2+\sigma^2)^2}
     =-\frac12\partial_{\sigma^2}C(\sigma)
     =\frac{\pi}{2\sigma^3(1+4\sigma^2)}
       +\frac{4\pi}{\sigma(1+4\sigma^2)^2}.
 \end{aligned}
\]
The first is the Cauchy convolution (or the elementary Fourier transform of a Lorentzian); the derivative equality follows because the two differentiated terms are equal under \(b\mapsto1-b\). Differentiation under the integral is justified locally at every positive σ by an integrable rational majorant. Positivity allows all subsequent orders of integration by Tonelli.

Adding the two perimeter bounds gives \(P+Q<4\sqrt\pi\int_0^\infty\int_0^\infty \rho\sigma C(\rho)D(\sigma)\min(\rho^2,\sigma^2)\,d\rho\,d\sigma\). The remaining inner integral after using \(\rho C=2\pi/(1+4\rho^2)\) is
\[
 \int_0^\infty\frac{\min(\rho^2,\sigma^2)}{1+4\rho^2}d\rho
 =\frac{\sigma}{4}-\frac{\arctan(2\sigma)}8
      +\sigma^2\left[\frac\pi4-\frac{\arctan(2\sigma)}2\right].
\]
With \(x=2\sigma=\tan\theta\), the entire positive majorant becomes
\[
 \pi^{5/2}\int_0^{\pi/2}
 (\cot^2\theta+2\cos^2\theta)
 [\,\tan\theta-\theta+\tan^2\theta(\pi/2-\theta)\,]\,d\theta .
\]
The four terms obtained by distributing the two brackets have values
\[
 \frac{\pi^2}{8}-1,\qquad
 \frac32-\frac{\pi^2}{8},\qquad
 \frac{\pi^2}{8},\qquad
 \frac{\pi^2}{8}-\frac12,
\]
in the order cot² then cos² against the first square-bracket pair, followed by those against the last tan² term. For example the first primitive is \(\theta\cot\theta+\theta^2/2\), and the last follows by reflecting \(\theta\mapsto\pi/2-\theta\). All four are finite; their sum is \(\pi^2/4\).

Thus
\[
 \boxed{19<P+Q<\pi^{9/2}/4<43.164 .}
\]
The decimal upper follows rigorously from \(\pi<355/113\) and \(\sqrt\pi<177246/100000\) by rational cross multiplication. This improves the previous certified full width of 66 to below 24.164. The exactly integrated object is the positive upper majorant, not the full scalar itself. No tail is discarded and no further cubature or arithmetic extrapolation is used.
