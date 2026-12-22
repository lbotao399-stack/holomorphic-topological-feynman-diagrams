# Large-dilation limits of the fixed-source Gaussian crossover widths

Use unchanged physical source a=-1 and normalized actual amplitude \(\mathcal A=(96\sqrt\pi/5)xF_H\). Let \(w_*>0\) be its unique simple downward zero, \(d=-\mathcal A'(w_*)>0\), \(F(w)=w^2\mathcal A(w)\), and compare \(r^2\mathcal A(rw)=\mathcal A(w)\) for real \(r>1\). Known actual endpoints: \(\mathcal A(w)=c_Lw+o(w)\), \(\mathcal A'(w)\to c_L>0\) at zero; \(F(w)=c_R+c_1/w+o(w^{-1})\), \(w^3\mathcal A'(w)\to-2c_R\) at infinity, with \(c_R,c_1<0\). Relevant prior near-equality expansions give \(F'(1+s)=2k\log|s|+O(1)\), \(k>0\), on each punctured side. No new replay.

## Left crossover

Write \(y=rw\). The equation becomes \(G_r(y)=\mathcal A(y)-r^{-2}\mathcal A(y/r)=0\). For any small fixed \(\epsilon>0\), \(\inf_{0<y\le w_*-\epsilon}\mathcal A(y)/y>0\) by positivity, continuity and the left endpoint limit. The subtracted term divided by y is \(O(r^{-3})\) uniformly in this region. On \([w_*-\epsilon,w_*]\), choose the collar where \(\mathcal A'\) is strictly negative; \(G_r'(y)=\mathcal A'(y)-r^{-3}\mathcal A'(y/r)<0\) for sufficiently large r using the endpoint derivative. At \(w_*\), \(G_r<0\). Therefore the left root is unique, simple, approaches \(w_*\) in y, and (Taylor at \(w_*\) with the exact right side at that root)
\[
 w_L=\frac{w_*}{r}-\frac{c_Lw_*}{d\,r^4}+o(r^{-4}).
\]
This defines left as \(0<w<w_*/r\), not the entire physical contrast.

## Right crossover

The equation is \(F(w)=F(rw)\). At infinity \(F(rw)-F(w)=c_1(1/r-1)/w+o(w^{-1})>0\) uniformly for \(r\ge2\), by \(\sup_{u\ge w}|u(F(u)-c_R)-c_1|\to0\). Around \(w_*\) (on the right), continuity and \(F(w_*)=0>c_R\), together with uniform convergence \(F(rw)\to c_R\) there, give strictly negative contrast for large r. Thus all right roots stay in a fixed compact subinterval of \((w_*,\infty)\), and every accumulation point solves \(F(v)=c_R\). This level set is nonempty and finite: the endpoints exclude roots, and F is real analytic and not constant on each branch away from 1 (use F(w*)=0 and c1 nonzero). In a collar of 1 strict decrease follows from the displayed derivative and continuity, so no accumulation occurs there. Uniform convergence excludes roots outside any fixed union of small neighborhoods of this level set.

At each simple analytic level v, \(rF'(rw)=o(1)\) uniformly in any fixed compact positive interval: \(uF'(u)=2F(u)+u^3\mathcal A'(u)\to0\). Thus on a fixed simple-crossing collar \(F(w)-F(rw)\) is strictly monotone for large r, has opposite endpoint signs by uniform convergence, and its unique root satisfies
\[
 w_R=v+\frac{c_1}{r\,vF'(v)}+o(r^{-1}).
\]

If a limiting analytical crossing instead has order \(m>1\) and first nonzero Taylor coefficient \(\alpha\), every actual root near v satisfies \([r^{1/m}(w_R-v)]^m\to c_1/(v\alpha)\). Odd m guarantees at least one root by endpoint signs in the local scaled coordinate; even m yields no root for \(\alpha>0\) since \(F(rw)<c_R\) eventually, and at least one on each side for \(\alpha<0\) by the scaled signs. Uniqueness at multiple roots is not inferred.

If \(F(1)=c_R\), the equality-collar derivative dominates the uniformly small \(rF'(rw)\) and gives one local root; at 1 the contrast \(F(1)-F(r)\) is positive eventually, so the root lies to the right. The equality expansion \(F(1+s)-F(1)=2k s\log s+O(s)\) for s>0 gives
\[
 w_R-1 \sim -\frac{c_1}{2k\,r\log r}.
\]
Explicitly, \(s\log(1/s)\sim -c_1/(2kr)\) implies \(\log(1/s)\sim\log r\) by taking logarithms; this yields the stated inversion. The [directed equality exclusion](EQUALITY_EXCLUSION.md) rules out this conditional branch for the source here. No claim that any specific simple analytic level exists, or that the right branch has exactly one root. 
