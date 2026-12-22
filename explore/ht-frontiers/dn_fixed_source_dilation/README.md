# Fixed-source Gaussian dilation crossovers

Hold the actual signed Gaussian source \(a=-1\) fixed, keep the original amplitude normalization, and write \(F(w)=w^2\mathcal A(w)\). A dilation crossover solves \(r^2\mathcal A(rw)=\mathcal A(w)\), equivalently \(F(rw)=F(w)\).

There are at least two distinct crossover widths for each \(r>1\). The contrast is positive near \(w=0,\infty\) and strictly negative between \(w_*/r\) and \(w_*\), where \(w_*\) is the unique physical amplitude zero. The endpoint signs use the [positive small-width coefficient](../DN_GAUSSIAN_MINUS_ONE_SMALL_WIDTH_COEFFICIENT.md) and the negative \(1/w\) coefficient of \(F\), with \(r\) held fixed.

- As \(r\downarrow1\), the centered finite comparison gives a [one-for-one correspondence with odd-order stationary points](NEAR_ONE.md), including degenerate odd order. A [direct angular-layer derivative limit](FAR_DERIVATIVE.md) excludes escape to infinity without differentiating a value-only asymptotic remainder; the small-width derivative and equality collar exclude the other ends. The number of stationary points is not calculated here.
- For large \(r\), the [left branch is uniquely simple](LARGE_R.md) and has an explicit \(r^{-4}\) shift from \(w_*/r\). The right branches can only approach levels \(F(v)=c_R\), with a local expansion at a simple level. The [directed equality exclusion](EQUALITY_EXCLUSION.md) puts all these right limiting levels beyond \(1.00013\). This is not a classification of all right roots or of any other signed source.

The comparisons involve the actual unsubtracted amplitude \(\mathcal A\), not the separate cutoff-dependent renormalized finite part \(J\).
