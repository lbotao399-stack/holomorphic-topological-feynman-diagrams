# Low finite-scale bridge and all positive finite marker scales

For the same physical competing DN labels, oriented folded density, and normalizations as the exact Beta and finite continuation notes, the selected cusp-zero branch has strictly negative quadratic on every positive finite marker scale \(B/x\). Here the lower bridge certifies \(0<B/x\le0.101\); it joins the directed \([0.1,10]\) and upper bridge \([9.98,32.05]\), which in turn joins the analytic broad theorem. The branch is real analytic throughout \(0<B/x<\infty\) by the same holomorphic coefficient argument used for the middle panels and the nonzero source derivative at every selected tuner. This is not uniqueness of all possible tuners outside the selected source brackets, an arbitrary integrated-scale assertion, or a sign theorem for finite ratio \(w\) away from zero.

## Logistic smoothing rather than resolving the narrow tanh layer

Use \(\Delta=B/x>0\), \(a=-\gamma\), \(F=1+a(1/2-\theta)\), \(w_r=1-r\), and dimensionless physical passive argument \(p\). Let \(Z\) have the fixed probability density \(\tfrac12\mathrm{sech}^2z\). Then exactly
\[
\tanh(p/\Delta)=\mathbb E_Z\operatorname{sgn}(p-\Delta Z),\qquad
\int \mathrm{sech}^2(p/\Delta) P(p)\,dp\,/\,\Delta
=2\mathbb E_Z P(\Delta Z).
\]
The first is the tanh cumulative distribution, and the second is change of variables in the elementary density. This avoids a shrinking marker cusp layer by using the \(Z\)-law as a fixed coordinate, with only its passive evaluation point shifted by \(\Delta Z\).

In the finite conditional Gaussian representation, integrate the radial \(t\) exactly as in the intermediate theorem. With \(t\) of Gamma shape \(\alpha\), \(u=Y/\sqrt t\) and radial moment \(j\), the weighted \(u\)-density is
\[
\frac{\Gamma(\alpha+1/2+j)}{\sqrt{\pi}\Gamma(\alpha)}(1+u^2)^{-\alpha-1/2-j}.
\]
The physical passive location is \(p=m_0+\sigma u\), \(m_0=1-\theta\), \(\sigma=\sqrt{\theta(1-\theta)/r}\). Pair the symmetric signs of \(Z\ge0\). At a shifted evaluation point set \(v=u_0/\sqrt{1+u_0^2}\), \(u_0=(m_0\pm\Delta Z)/\sigma\), and \(R=1-v^2\). The normalized cusp \(\alpha=1\) derivative kernel is \(R^{3/2}/\sigma\), and its primitive with the required \(t\) moment is \(S(v)=(3v-v^3)/2\). In the quadratic \(\alpha=1/2\), the order-\(j\) derivative kernel is \(2j!R^{j+1}/(\pi\sigma)\); the normalized primitive is \(2j!I_{j+1}(v)/\pi\), where
\[
I_n(v)=\int_0^v(1-s^2)^{n-3/2}\,ds.
\]
These are finite marker expressions after logistic integration, not a narrow truncation.

Use the geometrical substitutions \(r=y^2\) and \(\theta=z^2/J\), \(J=z^2+(1-z)^2\). Then \(d\theta/\sigma=2y\,dz/J\); this cancels the possible derivative-density endpoint factor before enclosure. For the fixed positive logistic variable, use \(Z=\operatorname{atanh}\tau\) with uniform \(\tau\in[0,1]\). The only infinite endpoint is enclosed at its limiting image \(v=\pm1\), with no numerical tail deletion.

## Exact signed combined response

Denote by \(\widetilde C,\widetilde D\) the auxiliary coefficients used in the finite continuation, dropping the same positive overall constants. For \(\kappa=7/30\), the integral for \((\widetilde D+\kappa\widetilde C)/\Delta\), prior to the \(\theta\)-change, is the average of the two sign contributions with integrand
\[
w_r^{9/2} F^3
\left[
\frac{F}{\sigma} A(v,w_r)+ a\,P(v,w_r)
\right],
\]
where
\[
A=R^{3/2}\left[\kappa+\sqrt{w_rR}\left(\tfrac{13}{25}w_rR-\tfrac{21}{25}\right)\right],
\quad
P=\sqrt{w_r}\left(\tfrac{84}{25}I_3(v)-\tfrac{78}{25}w_r I_4(v)\right)-2\kappa S(v).
\]
The helpful signed correlation is
\[
\partial_v P=R\left[\sqrt{w_rR}\left(\tfrac{84}{25}-\tfrac{78}{25}w_rR\right)-3\kappa\right].
\]
The replay bounds this last cubic over each interval before using the mean-value enclosure around a passive-box midpoint, rather than separately overestimating two large primitives and the cusp term. The density polynomial likewise uses its exact single critical point on the physical interval. At an exact pointwise cusp zero the combined integral equals \(\widetilde D/\Delta\), so its sign transfers directly to the physical quadratic.

## Directed finite-scale results

Four \(128^3\) exact directed geometric interval panels suffice. Each panel uses source subintervals of length at most \(7/100\).

| marker interval \(\Delta\) | certified \(a=-\gamma\) bracket | normalized auxiliary combined upper rounded up |
|---|---|---|
| [0,.020] | (.40,.60) | \(-.01553\) |
| [.018,.040] | (.39,.61) | \(-.01523\) |
| [.038,.067] | (.38,.64) | \(-.01515\) |
| [.065,.101] | (.37,.66) | \(-.01445\) |

Here \(\Delta=0\) is used only as the continuous endpoint of the normalized integrals; no zero-width physical amplitude or nonzero density there is asserted. The uniform positive lower endpoint cusp bound exceeds \(1/100\), the upper endpoint cusp bound is below \(-1/50\), and the source derivative upper bound is below \(-33/100\), all after dividing by \(\Delta\) and dropping the same positive normalization. The combined upper is below \(-7/500\) in the directed replay. Consequently the physical pointwise selected quadratic obeys \(D< -7\Delta/(2400\pi)\) on the entire physical low bridge. In particular it is strictly negative even though its size tends to zero with \(B/x\).

The first panel overlaps the independently certified narrow-limit/finite-onset branch within \((.47,.51)\). The last overlaps the [0.100,0.115] continuation panel, whose source bracket (.34,.68) intersects (.37,.66). Since both derivatives are strictly negative over their source brackets, the two selected roots coincide wherever the panels overlap. The same argument glues all panels and then the global selected branch. Positivity of \(\Delta\) is preserved when transferring cusp and derivative signs of the normalized integrals to the true physical cusp.

The companion standalone Node replay uses interval binary64 rounding, BigInt square checks when needed, and directed scalar tables for \(I_3,I_4\) from lower and upper rectangles of their monotone derivatives for \(v\ge0\) (odd reflection handles \(v<0\)). The finite \(\operatorname{atanh}\) nodes use integer power-of-two reduction and a positive convergent series bounded by its geometric tail. No special-function numerical accuracy is assumed. Run without arguments for all four rows, or pass 1-based integers to replay chosen rows. Integer overlap checks and explicit rational margin assertions are included.
