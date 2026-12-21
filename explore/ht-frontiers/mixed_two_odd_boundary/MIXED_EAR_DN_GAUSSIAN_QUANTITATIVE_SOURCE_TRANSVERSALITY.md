# Uniform quantitative Gaussian reflected-source transversality

For the fixed actual Gaussian \(H(p)=e^{-p^2}\), write \(a=-b\) and keep the normalization \(xF_H\) of the physical DN calculation. For every \(w\ge1\) and \(0<b\le57/100\) one has
\[
-\partial_b\left[\frac{w^2 xF_H(w;-b)}b\right]>\frac{C_0}{b^2},\qquad
C_0=\frac5{192}\frac8{25}\left(\frac7{10}\right)^4\frac3{1750000}>0.
\]
This is a bound on the **source** derivative; it does not bound the observation derivative or count observation zeros. It holds also at observation equality, where the observation slope may be singular.

Use the source-transversality proof in MIXED_EAR_DN_GAUSSIAN_BOUNDED_SOURCE_TRANSVERSALITY.md. In the paired derivative ear put \(x=|\theta-1/2|\). Its logarithmic source derivative is bounded above by the equal-weight ratio
\[
\frac{12bx^2+4b^3x^4}{1+6b^2x^2+b^4x^4}.
\]
The shortfall from \(1/b\), after multiplying by \(b\), is
\[
\frac{1-6b^2x^2-3b^4x^4}{1+6b^2x^2+b^4x^4}>\frac8{25}
\quad(0\le x\le1/2,\ 0<b\le57/100).
\]
Indeed the numerator is positive and decreases with \(b^2x^2\), while the denominator increases. The claimed rational inequality holds at the largest endpoint \(b^2x^2=3249/40000\). Integrating the resulting strict pairwise shortfall gives
\(-\partial_b(D_w/b)>(8/25)D_w/b^2\). The physical primitive satisfies \(\partial_b(P_w/b)\ge0\) pointwise in radial scale, so its contribution to this signed inequality is helpful. All native radial weights are positive and independent of \(b\).

Finally, \(F_\theta\ge1-b/2>7/10\), so the physical derivative ear at this source is at least \((7/10)^4\) times its value at signed source 0. The stronger radial boxes in MIXED_EAR_DN_ZERO_SOURCE_AND_GAUSSIAN_UNIFORM_SOURCE_INTERVAL.md give the dimensionless zero-source lower coefficient \(3/1750000\) when \(1\le w\le2\), and \(3/(200000w^2)\) for \(w>2\), after removing \(5/(96\sqrt\pi)\). Thus \(w^2 xF_H(w;0)>(5/192)(3/1750000)\) everywhere on \(w\ge1\), proving the uniform inequality.

At any actual source zero \(b_*\) in this domain, \(-\partial_b(w^2xF_H)(w;-b_*)>C_0/b_*\). In particular throughout the certified collar \([.5647,.5649]\) this strict slope exceeds \(C_0/(57/100)\); this works uniformly on the bounded bracket and at any other actual root in the same width and source ranges. More generally for \(0<b_1<b_2\le57/100\), the quotient decreases by more than \(C_0(1/b_1-1/b_2)\). Consequently any candidate \(\tilde b\) in the same collar with normalized physical residual \(|w^2xF_H(w;-\tilde b)|\le\varepsilon\) at a width having an actual collar zero \(b_*\) satisfies
\[
|\tilde b-b_*|< \frac{b_*\,\varepsilon}{C_0}\le\frac{57\,\varepsilon}{100 C_0}
\quad\text{unless }\tilde b=b_* .
\]
This is a deterministic source conditioning bound, not a statistical error bar or a bound on how the width of an observation root responds to parameter errors. The latter requires a separate strict observation slope.

The constant simplifies exactly to \(C_0=343/10^{11}\). The strict angular rational inequality above, evaluated at \(x_0=3249/40000\) and cleared by \(16\cdot40000^2\), has integer margin \(9468350672>0\) after multiplying the two sides by 25 and 8, respectively.
