# Positive physical DN bridge \(107/100\le w\le23/20\) at \(B/x=1\)

For the same two actual original compensated equal-chord DN labels, with the same physical tanh marker and orientation, take \(B/x=1\) and \(a=-\gamma\in[.57,.62]\). On every \(w\in[1.07,1.15]\),
\[
xF_{\rm DN}(w)>4/10^4 .
\]
The exact same-scale cusp tuner lies in this source bracket by the established equality bracket. Joined with MIXED_EAR_DN_POSITIVE_FINITE_RATIO_115_TO_TWO.md and the already verified ratio-two theorem, this proves strict positivity for all \(w\ge1.07\), with the explicit \(4/10^4\) margin limited to the new compact interval. This does not fill \(1<w<1.07\).

Use the exact finite-ratio separated kernel and the same directed compact machinery as the previously verified \(1.15\)–2 packet: 558 actual shape \(b\)-panels from .02 to 8, exact covariance-polynomial Bernstein guards and monotone erfcx endpoint enclosures, and 186 q-panels enclosing every split and physical Gaussian marker by the validated Gauss remainder. Analytic low-\(b\) and low-/high-q envelopes are unchanged. The new replay improves the uncut \(b\ge8\) tail, where merely multiplying the primitive mass by the entire active endpoint integral was too weak.

## Active adverse tail and tighter mixed shells

In \(8\le b\le64\) use 560 contiguous b-panels of width .1, with the same q-table evaluating the full scalar \(J_w(b)\), not just its primitive part. Keep the positive derivative term when bounding the negative part of \(J_w\). For the active density integral use the exact-power upper \(K_0b^{-3/2}-C_a b^{-5/2}+C_2b^{-7/2}\) from the equality total packet. Beyond \(b=64\), bound by the primitive mass and retain \(e^{-64(w_\ell-1)^2/w_\ell}\) throughout the panel. This bounds all active adverse contributions.

For the mixed term split the majorant into \(b\in[8,16]\), \([16,32]\), and \([32,\infty)\). On the two finite shells bound \(|J_w|\) directly using the same ear table (supremum across their b-panels). For its positive derivative far-q piece, a useful exact absolute upper is
\[
\int_{16}^\infty L^{-1/2}D_w(L)\frac{b^4}{(b+wL)^5}\,dL
 \le\frac{D_{\max}}{16w_\ell}\left(\frac{b}{b+16w_\ell}\right)^4 .
\]
This follows by retaining \(b\) in the denominator and integrating \((b+w_\ell L)^{-5}\) with \(L^{-1/2}\le1/4\). The primitive far pieces keep their preceding directly bounded signs. On the unbounded shell use the global absolute angular kernel upper with its remaining \(e^{-32(w_\ell-1)^2/w_\ell}\).

The same true correlated mixed absolute-mass bound
\[
 \int_B^\infty\left|e^{-2b}E_P[\Phi(wb/z)\cosh(2bc)]\right|db
 \le S(B):=\tfrac18 E[e^{-4BV}/V+e^{-4B(1-V)}/(1-V)]
\]
applies for every \(w\) in these panels. Its separate standalone replay extends the exact rational Poisson-tail evaluation through \(B=32\), giving \(S(8)<.019,\ S(16)<.0083,\ S(32)<.0077\). Only upper bounds are used here (the broad lower interval at larger B is intentionally irrelevant). Use these three respective tail ceilings even on the finite shells, which is conservative. This never uses a sign of the actual mixed covariance factor or a numerical far interpolation.

The two guarded finite ratio panels give raw lower totals .01400434553 and .02612718532 before multiplication by \(5/(96\sqrt\pi)\). The replay requires each raw lower to exceed .014, which implies the physical margin stated above. The two companion scripts are standalone Node.js; the density replay uses the rigorously replayed mixed-mass guards as rational constants. In common with the previous moderate-positive theorem, no equality amplitude sign is used as an input.

[Standalone full signed density checker](MIXED_EAR_DN_POSITIVE_FINITE_RATIO_107_TO_115_REPLAY.js) and [independent mixed tail checker](MIXED_EAR_DN_POSITIVE_FINITE_RATIO_107_TO_115_MIXED_TAIL_REPLAY.js).
