# Useful whole-cube finite bound at K=100 by retaining the azimuth

The all-span site transfer and the integrated high-kappa proof are retained. This enclosure composes them with a small deterministic low-kappa height quadrature and analytic conditional azimuth upper. Directed physical whole-cube loss is below **4.629967626 at K=100**, 3.716921944 at K=128, 1.995022292 at K=256, 1.073661590 at K=512, 0.753572014 at K=768, and 0.599617269 at K=1000. These are certified finite-K bounds, do not assert evaluation of the original period, and use no large-K asymptotic. Default certificate uses 192 uniform height bins, 512 beta half-angle bins, 128 bins for the lower Bethe argument, and a small set of six rational threshold choices. Hosted V8 time about 13 seconds for the whole table.

## Exact angular density of the transferred sites

Every site has the prior hyperbolic anchored profile after the two Busemann transfers. Write \(r=R\) for height and \(b=\sqrt{1-r^2}\). The x profile with powers \((3/2,3/2,1)\) is at most one half the symmetric profile \(Y\) with powers \((1,1,1)\) **pointwise**, since their ratio is \(r/[2\sqrt{1-b^2\cos^2\theta}]\le1/2\). In profile \(Y\) the height density is \((1+r^2)^{-1}\), and its conditional azimuth density is
\[
 g_r(\theta)=\frac{r(1+r^2)}
  {4\pi(1-b^2\cos^2\theta)(1-b\sin\theta)}.
\]
Let \(t=b\sin\theta\). The exact polynomial identity
\[
 (r^2+t^2)(1-t)-(1-b)
   =(b-t)[t^2+(b-1)t+1-b]\ge0
\]
holds because the quadratic has negative discriminant for \(0\le b<1\) and \(t\le b\). Thus \(\sup_\theta g_r(\theta)=(1+r^2)(1+b)/(4\pi r)\). This peak decreases with height, so condition on the azimuth of the smaller-height site and bound that of the larger by this peak.

For two heights \(r,s\), put \(X=N b_r b_s\). The geometric tail factor is bounded by \(e^{-N(r-s)^2/4}e^{-(X/2)(1-\cos\phi)}\), where \(\phi\) is the azimuth difference; the omitted squared projected-radius difference is nonnegative. The exact angular integral of the second factor is at most \(\pi\) times the minimum of
\[
 \frac{\sqrt\pi}{\sqrt X},\quad
 \frac{2\sqrt\pi}{3\sqrt X}+\frac43 e^{-X/4},\quad
 \frac{\sqrt\pi}{\sqrt{2X}}+e^{-X/2}.
\]
For the first extend the Gaussian bound \(1-\cos\phi\ge2\phi^2/\pi^2\) to the full real line. For the second use \(1-\cos\phi\ge 9\phi^2/(2\pi^2)\) on \(|\phi|\le\pi/3\), and \(1-\cos\phi\ge1/2\) on the remaining length \(4\pi/3\). For the third similarly use cut \(\pi/2\), core coefficient \(4/\pi^2\), and complement length \(\pi\) with deficit at least one. The core estimates all follow from the decreasing sinc function. Multiply the best integral by the above conditional peak and cap at one; if \(X=0\) or height zero use one. This is a positive bound even on arbitrarily thin exact physical rim cells.

## Remaining weights and directed quadrature

Use the exact high-kappa attenuated budget separately. For \(\kappa\le k\), upper the decreasing beta moment at \(\xi=r s\) and \(\kappa=k\) by monotone Riemann sums in \(q=\sqrt{Y}\), where \(Y\sim\mathrm{Beta}(1/2,3/2)\): the integrand is
\[
 \frac{4(1-k)}{\pi}
  \frac{\sqrt{1-q^2}(1-\xi q^2)^N}{(1-k)^2+4kq^2};
\]
each numerator factor decreases and the denominator increases. In a height cell use the round-down cached \(\xi\), the minimum height difference, and minimum projected-radius product in the exponential and angular widths. Multiply each height cell mass upper \(\Delta r/(1+r_{\rm lo}^2)\) separately. For xy retain spare-edge height ratio \(\min(r/s,s/r)\); its upper on ordered cells is \(s_{\rm hi}/r_{\rm lo}\) capped at one. For xu and yu, integrating the spare height against that ratio gives the exact positive function
\[
 g(r)=\frac{\log(1+r^2)}{2r}
       +r[-\log r+\tfrac12\log((1+r^2)/2)] .
\]
An elementary expression rounded at cell extrema bounds it above; additionally \(g(r)\le r(1/2+\log(1/r))\le e^{-1/2}\). The checker certifies its decimal upper via a positive rational exponential Taylor partial sum. Multipliers of the two double height sums are \(16\pi^{3/2}\) (xy; spare profile integrates to \(\pi/4\)) and \(128\sqrt\pi\) (sum of ux and uy after each factor one-half for x). Adding three high-kappa physical bounds then gives the whole positive cube loss, since all single-edge tails upper their positive union.

Arithmetic uses the preceding exact BigInt high-kappa integration plus IEEE binary64 intervals widened over four ulps for the positive height/angle arithmetic. All exponential bounds use the rational majorant \(e^{-x}\le(1+x/128)^{-128}\), directed repeated squaring; all needed logarithm intervals are rational atanh series, with conversion widened. No empirical quadrature or exact beta endpoint heuristics are used.


[Directed finite cutoff replay](k5_mixed_cycle_finite_K100_azimuth_height_certificate.cjs).
