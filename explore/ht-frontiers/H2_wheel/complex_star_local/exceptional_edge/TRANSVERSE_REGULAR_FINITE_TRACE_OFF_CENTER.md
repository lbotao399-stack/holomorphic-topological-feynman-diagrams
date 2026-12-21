# Exact off-centre finite tangent trace on the transverse surface

On \(a=i+u,\ T=-i\epsilon(1+u^2)\), use the physical regular order-nine source after the common angular \(\pi\) factor. The ordinary endpoint background \(F_{\rm end}(a)\) is **not** included in the calculation below. Here \(B(a)\) denotes only the finite regular tangent trace with positive absolute normal Jacobian and independent principal star phases.

For the exact off-centre point \(u=1/10\), the first-principles exact evaluation gives
\[
 \frac{B(1/10+i)}{\pi^2}
 = \frac{40954957996009}{10044257146560000}
   + i\,\frac{2946652272157}{1004425714656000}.
\]
The same code independently recovers \(B(i)=\pi^2(109+181i)/40320\).

## Exact calculation at the two shapes

At a fixed test value of \(a\), let \(\alpha=a/(1+a)\), \(\beta=-a\), and \(w=\alpha\xi+\beta\eta\) in real transverse coordinates. Set \(w=T(\zeta-s)\), \(v=\bar\zeta\). The true relation \(\bar T/T=-1\) on this surface gives
\[
 \xi/T=\frac{\bar\beta(\zeta-s)+\beta(v-s)}{\alpha\bar\beta-\bar\alpha\beta},
 \qquad
 \eta/T=\frac{-\bar\alpha(\zeta-s)-\alpha(v-s)}{\alpha\bar\beta-\bar\alpha\beta}.
\]
The absolute normal Jacobian is \(|1+a|^2/(|a|^2\Im a)\). In particular it is 2 at \(i\) and \(221/101\) at \(1/10+i\). The two principal-cut traces at fixed negative phase span \(v=-\zeta\) to \(v=2-\zeta\). An affine-in-\(v\) insertion integrates exactly by twice its midpoint value, \(v=1-\zeta\), and then the Gaussian Gamma moments of the holomorphic powers are applied.

The checker starts from the entire signed compact Rows cache and groups by both retained star powers and longitudinal source exponents. In the physical regular branch only rows of joint order eight and nine can contribute. At these two shapes the grouped degree-eight bases vanish exactly; thus the terms where one star factor is differentiated in a degree-eight base cancel within the same group, before the normal trace. The remaining first-order precursor derivatives and Euler regular angular coefficient are retained, so this is not a selected term or a midpoint approximation to a nonlinear \(v\)-insertion. The exact unphased regular trace divided by its angular \(\pi\) is
\[
 -\left[
 \frac{2621117311744576}{1502404258753125}
   +i\,\frac{377171490836096}{300480851750625}
 \right]s^9(1-s)^9
\]
at \(a=1/10+i\). This factorization is verified by polynomial division with zero remainder, independently of the direct contraction of each row with its longitudinal beta coefficient. The two integrations agree exactly. The final multiplication uses the star factor \([s(1-s)]^{-11/2}\), the phase \(e^{-2i\theta}=-1\), the positive normal Jacobian, and \(B(9/2,9/2)=35\pi/32768\).

## Adversarial sign test

The detuning-only **oriented weighted** coefficient has positive real part at \(u=0\), but at \(u=1/10\) the quantity \(L_0(u) B(a)/\pi^2\), after removal of the positive factor \(1/[\sqrt{2}(101/100)^{7/2}]\), is exactly
\[
 -\frac{418491519838046659}{3924572506361095680000}
 - i\,\frac{512230737886093627}{1308190835453698560000}.
\]
In particular its real part is negative there. This tests and limits the small-support sign statement; it says nothing about \(L_0(F_{\rm end}+B)\), as no endpoint background was evaluated. The tangent calculation at an off-centre shape is independent of whether a complete surface theorem has been stitched for a \(u\) interval reaching that shape.

Replay: supply the existing validated compact Rows pickle. The script reconstructs both exact traces, checks their factorizations and independent longitudinal Beta contractions, and verifies the weighted sign without numerical fitting. The universal \(T=0\) prerequisite in the public release is \`explore/ht-frontiers/H2_wheel/complex_star_local/ht-contact-H2-wheel-T0-angular-limit-universal-transverse-order-ten-2026-12-21-replay.py\` (verified branch blob \`0f4b12f972c0959c15060fcd3ee163cfbd6ae0cc\`).

Independent cold replay reproduced the two exact factorizations and Beta integrals at the benchmark and the off-center point. The sign comparison is only for the real part of the endpoint-subtracted coefficient.
