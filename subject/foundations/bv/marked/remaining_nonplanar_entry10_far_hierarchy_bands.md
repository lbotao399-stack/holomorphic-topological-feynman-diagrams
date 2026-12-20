# Far hierarchy atlas on the full retained prolate band

For either retained vertex allow \(2\le \xi\le4,\ -1\le\eta\le1\); the other, active vertex has radius at least 64 and unrestricted direction. These two entire far hierarchy bands are disjoint. They contain (rather than add to) the earlier certification boxes with \(|\eta|\le1/2\).

| Active vertex | Certified normalized coefficient |
| --- | --- |
| \(v\) | \([8.7464536,9.4644066]\,10^{-6}\) |
| \(u\) | \([-6.8930656,-5.7297106]\,10^{-7}\) |
| Disjoint union | \([8.0571470,8.8914356]\,10^{-6}\) |

The exact same projected Taylor formulas and normalization apply from the respective earlier full-slice notes. The even numerator is evaluated on \(0\le\eta\le1\), with transformed coordinates \(\xi=2+2g,\eta=h\) on the unit square. The numerator box mass now has factor 4 (the Jacobian factor 2 and the even reflection factor 2), rather than 2 for the narrower boxes. The rational denominator is positive throughout: \(a,b\ge1/2\) on the band. Carry the v-active prefix through degree 10 and the u-active prefix through degree 12 (its degree 0 vanishes before radial integration as previously). Two-dimensional coefficient generation still has only 128, respectively 146, nonzero aggregated numerator terms.

For v-active all global Bernstein coefficients of the even numerator are still positive. For u-active the coefficients are mixed: the range is approximately \([-15.285,30.517]\). The replay does not approximate local signs or discard cells. In the exact tensor Bernstein expansion, split coefficients into positive and negative parts, obtaining polynomials \(P_+,P_-\) with nonnegative values on the entire unit square and \(P=P_+-P_-\). Integrate both exact polynomial masses \(m_+,m_-\) per dyadic box using cached evaluations of their two-variable primitives. If the denominator is in \([d_0,d_1]\) on the box, bracket its contribution by
\[
 [m_+/d_1-m_-/d_0,\quad m_+/d_0-m_-/d_1].
\]
This rule does not require a constant sign of the original numerator inside the box. Round quotient conversion from Fraction and all additions outward. At \(128^2\) boxes the two prefix enclosures are \([8.7794936056,9.4313665959]\,10^{-6}\) and \([-6.8379087728,-5.7848674452]\,10^{-7}\) (display precision here is informational; table endpoints above round outward after adding tails). Cold replays take approximately 11 and 18 seconds respectively. Signed splitting is reusable for other rational coefficient charts; subdivision of the Bernstein expansion can reduce cancellation widths but was not needed here.

For completeness, here are the enlarged-band uniform Cauchy constants rather than the narrower-domain bounds. On the band \(|v_{\rm ret}|\le5/2\), both focal distances at least \(1/2\), perimeter at least 3, and three-distance product times perimeter at least \(3/4\). For either retained star the component bounds are 94 for the unweighted star and 562 for the weighted. The first uses \((15+2\cdot15(1+(5/2)/3))/(3/4)<94\). The second uses
\[
(5/2)\cdot94 + \{2\cdot15(5/2)^2/3 + 5\cdot5(5/2)+8\cdot3\cdot5\}/(3/4)<562.
\]
Consequently \(|v_{\rm ret}||U|\le264140\) and \(|V|\le6744\), and the retained volume is at most \(16\pi\). On the complex inverse active-radius disk \(|t|\le1/4\), the mixed normal analytic continuation has modulus at most \(13/3\), and the rescaled holomorphic source at most \(13/8\). Thus the density bounds are \(12675|u||U|\) in the v-dominant hierarchy and \(359125 |V|\) in the u-dominant. They give the following normalized omitted-series bounds after integrating radially and over the retained band:
\[
\frac{4226240(12675)}{128(64)}
 \frac{16^{-11}}{12(1-1/16)}<3.3040\cdot10^{-8},
\qquad
\frac{107904(359125)}{128}
 \frac{16^{-13}}{13(1-1/16)}<5.516\cdot10^{-9}.
\]
The first uses measure \(dt\); the second uses \(dt/t\) only after exact full-sphere cancellation of degree 0. The scripts take 10 and 12 respectively. Outside these bands, the middle chart, comparable outer sector, and unretained hierarchy strips remain unresolved numerical contributions. No full graph sign is inferred.

[V-active replay](remaining_nonplanar_entry10_far_band_v.py) with degree `10` and [U-active replay](remaining_nonplanar_entry10_far_band_u.py) with degree `12`. Both outward intervals have been repeated from empty caches. The earlier narrower V band is a subset, not a separate positive contribution.
