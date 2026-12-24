# Global uniqueness and simplicity of the finite physical tanh cusp tuner

For the two specified competing equal-chord DN labels, established common folded orientation, same original exterior and ungated compensated ordinary hol ear source, every positive finite marker scale \(\Delta=B/x\) has **exactly one** cusp zero on the full admissible source interval \(|\gamma|<2\). It lies in \(-2<\gamma<0\), is simple, and equals the previously selected analytic branch. The result also holds for the common tuner of a compact positive old0 band with its natural positive cusp weight, without assuming the same scale or the same pointwise tuner throughout that band. This proves uniqueness of tuning, not all-ratio negativity.

Let \(a=-\gamma\), \(m=1-\theta\), \(A(\theta)=\mathbb E_{t,r}\overline H>0\), and \(P(\theta)=\mathbb E_{t,r}(t\overline h/x)\) in the normalized finite cusp law. The exact Gaussian monotonicity lemma of MIXED_EAR_DN_FINITE_TANH_ALL_SCALE_CUSP_EXISTENCE.md gives \(P\ge m A\). Namely, the odd primitive has Gaussian-averaged derivative even and decreasing on positive means, so \(\overline h\ge x m\overline H\); also \(\overline h\) increases with \(t\) by its negative mean-positive Gaussian-smoothed second derivative and inverse-\(t\) variance. The exponential radial covariance inequality then gives \(\mathbb E(t\overline h)\ge\mathbb E\overline h\). Both are finite strict physical averages, not limiting profiles.

Set \(B_*(\theta)=2P(\theta)-mA(\theta)\ge m A(\theta)\), distinguished from the marker scale \(B\). The normalized cusp apart from its known overall positive normalization is
\[
C_{\rm norm}(a)=\int_0^1 F^3[FA-2aP]\,d\theta,\qquad F=1+a(m-1/2).
\]
For \(0<a<2\) make the positive projective substitution
\[
\eta=\frac{a}{1-a/2},\qquad F=(1-a/2)(1+\eta m).
\]
Then \(C_{\rm norm}(a)=(1-a/2)^4 Q(\eta)\), where
\[
Q(\eta)=\int_0^1(1+\eta m)^3(A-\eta B_*)\,d\theta
=c_0+c_1\eta+c_2\eta^2+c_3\eta^3+c_4\eta^4.
\]
In particular
\[
\begin{array}{ll}
c_0=\int A>0,&c_1=\int(3mA-B_*),\\
c_2=3\int m(mA-B_*)\le0,&c_3=\int(m^3A-3m^2B_*)\le-2\int m^3A<0,\\
c_4=-\int m^3B_*\le-\int m^4A<0.&
\end{array}
\]
The sign of \(c_1\) is immaterial: \(Q(\eta)/\eta\) strictly decreases from positive to negative infinity because
\[
\frac{d}{d\eta}\left(\frac{Q(\eta)}{\eta}\right)
=-\frac{c_0}{\eta^2}+c_2+2c_3\eta+3c_4\eta^2<0 .
\]
Thus there is exactly one positive \(\eta\) root, and it is simple. The original normalized cusp derivative with respect to \(a\) at the root is strictly negative; directly it is \((1-a/2)^2\eta (Q/\eta)'(\eta)\), even bounded above by \(-c_0(1-a/2)^3/a\). For \(\gamma\ge0\) there is no root because the original positive derivative marker term is strictly positive and its primitive companion is nonnegative. The formula uses the actual compensated source polynomial, previously extended to the physical \(|\gamma|<2\) range; it does not make a claim beyond that range.

For a common integrated tuner, insert the positive outer cusp weight and integrate the same polynomial coefficients over old0. Their strict and weak signs are unchanged by this integration. Thus the same projective argument gives exactly one simple common root, even for any positive compact old0 band with varying marker scale. This does not assert negativity of the integrated quadratic outside separately certified bands, because its weight differs from the cusp weight.

The earlier all-scale quadratic and finite-ratio theorems therefore hold at the **unique** physical pointwise cusp tuner, not merely at one selected analytic branch. The earlier near-unity and narrow integrated results also hold at their unique physical common tuner. No numerical integration, coefficient fitting, or additional finite-width assumptions enter the uniqueness proof.
