# The unique physical tanh cusp tuner has exactly one turning point globally

For the same two named physical competing DN labels, compensated source, and established common pointwise folded normalization, let \(a(\Delta)=-\gamma_*(\Delta)\) be the unique cusp tuner, \(\Delta=B/x>0\). Then \(a\) has **exactly one** critical point in the whole positive finite marker-scale axis. It is a simple strict global minimum, lies in \((3/40,19/100)\), and \(a'\) is strictly negative before it and strictly positive afterward. The compensating physical source \(\gamma_*\) therefore has exactly one simple strict global maximum. This theorem is pointwise in \(x\). It neither asserts an all-ratio density sign nor transfers the scale-shape conclusion to a common old0-band tuner with varying scales.

The earlier local-minimum note proves uniqueness and the bracket on \(0<\Delta\le1/5\). The extra argument here uses a single **passive** sign crossing to control the physical marker scale on all remaining intervals. It also avoids any unresolved numerical comparison of two approximate source roots.

## Single crossing of the passive kernel above the narrow limiting source

Use \(K_a(p)\), \(m=1-\theta\), \(d=m(1-m)\), \(F=1+a(m-1/2)\), and \(\mathcal B=\mathrm B(1/2,11/2)\) from MIXED_EAR_DN_TANH_TUNER_NONMONOTONE_SCALE.md. The directed core tables, with full source intervals rather than sampled sources, give
\[
K_a''(p)>7/25\quad(0<p\le11/20),\qquad
K_a'(p)>2/25\quad(11/20\le p<1),\qquad
p^2K_a(p)>1/50\quad(1\le p\le16)
\]
uniformly for \(47/100\le a\le9/10\). The first two use the exact signed derivative tables of the local-minimum method. Their passive coverings use 168 and 138 directed boxes in the passive/source parameter pair, with compact Student quadratures within each box. The last uses 167 directed passive panels and the quartic Bernstein source enclosures below.

For clarity, the passive positivity certificate on \([1,16]\) makes the changes \(r=y^2\), \(m=z^2/[z^2+(1-z)^2]\), and \(y=\xi t/[1-(1-\xi)t]\) with \(\xi=1/p\). The last change preserves the small-\(r\) mass uniformly in \(p\). Write \(Y=p y\), \(c=\sqrt d\), \(n_\pm=(1\pm m/p)Y\), \(s_\pm=\sqrt{c^2+n_\pm^2}\), and \(v_\pm=n_\pm/s_\pm\). In the normalized primitive interval the cancellation is bounded using
\[
p(v_+-v_-)=\frac{4c^2 mY^2}{s_+s_-(n_+s_-+n_-s_+)},\quad
S(v_+)-S(v_-)=\tfrac12 (v_+-v_-)(3-v_+^2-v_+v_--v_-^2).
\]
At a vanishing rationalization denominator use the finite Student mean-value majorant instead. The density factors \(1-v_\pm^2\) use their direct monotone \(c^2/(c^2+n_\pm^2)\) enclosure. For the source variable put \(a=(1-\tau)a_L+\tau a_R\) and \(F=(1-\tau)F_L+\tau F_R\). The exact degree-four Bernstein coefficients of the two signed kernel factors \(F^4 U-2a F^3 L\) are
\[
F_L^{4-j}F_R^j U
-2 L\left[\frac{4-j}{4}a_L F_L^{3-j}F_R^j+
          \frac{j}{4}a_R F_L^{4-j}F_R^{j-1}\right].
\]
Terms with zero prefactor are omitted. The normalized passive integrations of all five Bernstein coefficients are positive in every panel. This avoids taking independent loose ranges of the two source factors.

For \(p\ge16\), use the explicit analytical beta tail bounds of MIXED_EAR_DN_TANH_TUNER_EXPLICIT_CRITICAL_SCALE_LOCALIZATION.md instead. For \(s=p\pm m\), \(|s|\ge15\), so the \(f_0\) deficit factor is at most \(11\sqrt d/(2s)\le11/60\). The sum of the two density tails thus has lower bound
\[
p^2\mathbb E_r[f_0(p-m)+f_0(p+m)]\ge u\,\sqrt d/\mathcal B,\qquad
u=(49/60)(1+(16/17)^2).
\]
The exact upper bound \(s^2\mathbb E_r f_1(s)\le\sqrt d/(2\mathcal B)\) similarly gives \(p^2\mathbb E_r L(p)\le (16/15)^2 m \sqrt d/\mathcal B\). The resulting bracket \(u F-2a(16/15)^2 m\) is strictly positive for \(0\le a\le.9,\ 0\le m\le1\): its minimum is \(u(29/20)-(9/5)(16/15)^2>0\). This closes the passive axis without extrapolating the interval tables.

Let \(a_0\in(.47,.51)\) be the unique narrow limiting source, the zero of \(K_a(0)\). The narrow projective sign proof gives \(K_a(0)\le0\) for all \(a\ge a_0\) in the stated source interval. Also \(K'_a(0+)=-(1-a/2)^4/3<0\). Strict convexity up to \(11/20\), strict increase from there to 1, and positivity from 1 onward imply one exact passive sign crossing \(p_*(a)\in(0,1)\) for each \(a\in[a_0,.9]\): negative below it (apart from the possible zero exactly at passive origin) and positive above it.

## Consequences for the scale derivative at a tuned root

The broad limit \(\mathcal C(.9,\infty)=1-.9-.9^3/4-.9^4/80\) is strictly negative. Single passive crossing and the strictly decreasing marker \(H(p/\Delta)\) give
\[
\mathcal C(.9,\Delta)
=\int H(p/\Delta)K_{.9}(p)\,dp
\le H(p_*(.9)/\Delta)\int K_{.9}(p)\,dp<0.
\]
Thus the unique finite tuner always has \(a<.9\). At any tuned root with \(a\ge a_0\), use \(\mathcal C=0\) to subtract the scale score at the unique passive crossing:
\[
\partial_\Delta\mathcal C
=\int H(p/\Delta)K_a(p)
\left[\frac{2p}{\Delta^2}\tanh(p/\Delta)
-\frac{2p_*}{\Delta^2}\tanh(p_*/\Delta)\right]dp>0.
\]
The score is strictly increasing for positive \(p\), so both sign regions contribute positively. The implicit source derivative is strictly negative; therefore \(a'(\Delta)>0\) whenever \(a(\Delta)\ge a_0\).

## Finite bridge below the narrow limiting source

The bridge postprocessor certifies \(\partial_\Delta G>6/1000\), \(G=\mathcal C/\Delta\), for the entire strip
\[
19/100\le\Delta\le1/2,\qquad .455\le a\le.52 .
\]
It uses \(\partial_\Delta G=\int_0^\infty zH(z)K'_a(\Delta z)\,dz\). For passive \(p\le.9\) integrate the certified piecewise rational lower table for \(K''\) from \(K'(0+)=-F_0^4/3\), using \(-3/25\) as a valid strip slope lower bound. For \(.9\le p\le3\), use the sorted directed \(K'\) table, including 30 new compact tail rows over \([1.5,3]\); for \(p\ge3\) use the proven \(-11\) lower bound. Logistic \(H\)-masses are exact directed tanh differences on a dyadic grid. Each scale window is itself enclosed by \(p\in[\Delta_{\mathrm{lo}}z_{\mathrm{lo}},\Delta_{\mathrm{hi}}z_{\mathrm{hi}}]\), not sampled. The worst strict lower is approximately \(0.007071263\).

The remaining endpoint comparison is taken **at the exact narrow limiting root**, not at an approximation to it. Since \(K_{a_0}(0)=0\), Fubini in the logistic law gives
\[
G(a_0,1/2)=\tfrac12\int_0^\infty [1-\tanh z]K'_{a_0}(z/2)\,dz .
\]
The same passive lower table applies, now using the sharper exact initial lower slope \(- (153/200)^4/3\) because \(a_0>.47\). The directed lower bound is \(>3/1000\) (approximately \(0.003774800\)). Therefore \(a(1/2)>a_0\) by exact source uniqueness and sign.

The actual tuner at \(\Delta=.19\) belongs to \((.455,.52)\) by the local-minimum certificate. On \([.19,.5]\) it cannot cross \(.455\) downward, because at that source boundary the bridge derivative is strictly positive. Whenever its source is below \(a_0\) it is therefore in the bridge strip, and its derivative is positive; whenever it is at or above \(a_0\), the passive-crossing comparison proves positivity instead. After \(\Delta=.5\) it cannot cross \(a_0\) downward, since the derivative is strictly positive at every such crossing. The derivative thus stays positive globally after the local minimum. Combining with the unique local critical point completes the theorem.

## Reproducibility

The companion files ending \`_CORE_K2_REPLAY.js\`, \`_CORE_K1_REPLAY.js\`, and \`_PASSIVE_POSITIVE_REPLAY.js\) verify the three passive intervals. The two core scripts assert exact passive/source rectangular coverage; the Bernstein script checks contiguous \([1,16]\) coverage and all five source coefficient signs. \`_BRIDGE_K1_REPLAY.js\` verifies the new \([1.5,3]\) derivative tail table. \`_BRIDGE_POST_REPLAY.js\` uses the local-minimum and these extension rational tables; it checks sorted true passive interval coverage before asserting both final bounds. The local-minimum postprocessing likewise checks integer passive row ordering and the true \(p_0=.9\) anchor. A companion script run without arguments verifies all its rows; optional 1-based arguments select subsets. The exact β normalization and Gaussian elimination are the same as in the earlier companion notes.
