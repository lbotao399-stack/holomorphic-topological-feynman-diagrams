# Entire transverse complex-power regularization and its exact Ward jump

This is an exact local theorem for the transverse chart \(w=U\) at the independently verified physical wheel star pole, where the power is \(p=11/2\). It applies abstractly to the fixed cut \(-\pi<\arg w<\pi\). It does not supply a global wheel contour, and a change of cut is not assumed to preserve the local distribution.

## Entire family, despite the apparent radial Mellin poles

For \(\Re p<2\), let \(D_p\) be the locally integrable density \(w^{-p}d^2w\) on the fixed principal branch, acting on compactly supported smooth plane tests. For a degree \(N\) Taylor expansion near zero, the contribution of a test monomial \(w^m\bar w^n\), at a fixed disk radius \(\rho\), is
\[
 J_{mn}(p)\frac{\rho^{m+n+2-p}}{m+n+2-p},\qquad
 J_{mn}(p)=\frac{2\sin(\pi(m-n-p))}{m-n-p}.
\]
The frequency-zero value of \(J_{mn}\) is its regular limit. The test remainder is absolutely integrable on any compact part of \(\Re p<N+3\). The only possible added Mellin pole is at \(p=m+n+2\); there the angular frequency is \(-2n-2\), a nonzero even integer, so \(J_{mn}\) has a zero and cancels the simple radial pole. Increasing \(N\) proves that \(D_p\) is an **entire distribution-valued family** in \(p\). This is different from the real radial power \(r^{-p}\), whose angular factor does not generally cancel.

At \(p=11/2\) no Taylor radial denominator can vanish, so the analytic continuation agrees with the direct four-counterterm radial finite part on the chart. For positive dilations it is homogeneous, \(D_p(\varphi(\lambda\cdot))=\lambda^{p-2}D_p(\varphi)\), by the integrable-range relation and analytic continuation. At \(p=11/2\) it is also the unique homogeneous extension of its prescribed off-origin branch. Two such extensions differ by a distribution supported at zero, hence a finite sum of delta derivatives; their test dilation powers are nonnegative integers, not \(p-2=7/2\). This is the additional normalization under which there is no freely adjustable finite local counterterm at this star. It is consistent with the earlier finite-shift example: that cutoff convention shift is not transverse homogeneous.

There is a useful integer warning. For \(p=N_0\ge2\), the finite local term from the removable angular–radial pole is generally nonzero. If \(f_{mn}\) are the transverse Taylor coefficients of the test, then
\[
 D_{N_0}(\varphi)=\mathrm{Fp}_{\rm rad}(w^{-N_0})(\varphi)
                 -\pi\sum_{m+n=N_0-2}\frac{f_{mn}}{n+1}.
\]
Here \(\mathrm{Fp}_{\rm rad}\) means the fixed-branch radial cutoff with all its power poles subtracted. At \(p=N_0\) the resonant angular factor itself vanishes in the radial cutoff, but the analytic-family limit of the product is \(-J'_{mn}(N_0)=-\pi/(n+1)\), which yields the stated local difference. No difference appears for \(N_0=1\).

## Ward derivative: a cut-line distribution, not solely an origin derivative

Let \(\partial_{\bar w}=(\partial_x+i\partial_y)/2\), and define the negative-ray distribution \(S_p=(-x)^{-p}\mathbf1_{x<0}\delta(y)\) first for \(\Re p<1\). The upper/lower branch traces on \(x<0\) are \(e^{-i\pi p}(-x)^{-p}\) and \(e^{i\pi p}(-x)^{-p}\); the ordinary branch jump gives
\[
 \boxed{\quad \partial_{\bar w}D_p=\sin(\pi p)\,S_p. \quad}
\]
In the initial range \(\Re p<1\), the small-circle flux vanishes and the sign follows directly from multiplying the upper-minus-lower jump by \(i/2\). The one-dimensional \(S_p\) continues meromorphically; on a test, substitute \(r=-x\) and expand its negative-ray trace at \(r=0\). Its simple pole at \(p=N_0\ge1\) has residue \(-\,\delta_x^{(N_0-1)}\delta(y)/(N_0-1)!\). Multiplication by \(\sin(\pi p)\) cancels these poles, so the derivative formula extends to the entire family. In particular
\[
 \partial_{\bar w}D_{11/2}=-\,\mathrm{Fp}\bigl((-x)^{-11/2}\mathbf1_{x<0}\bigr)\delta(y).
\]
This term is supported on the branch-cut ray in the transverse plane, not just at the codimension-two star point. A smooth physical source factor obeys the ordinary distributional Leibniz rule and adds its own \(\bar\partial\) leakage. At integers the same exact prescription gives the local limit
\[
 \partial_{\bar w}D_{N_0}
 =\frac{\pi(-1)^{N_0+1}}{(N_0-1)!}\,\delta_x^{(N_0-1)}\delta(y).
\]
The real \(x\)-derivative, rather than only a holomorphic derivative, is consistent with the branch-defined finite local differences displayed above. The result does not assert a regulator-independent full exterior Ward sum across all graph charts.
