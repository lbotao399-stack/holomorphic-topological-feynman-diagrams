# Explicit actual large-ratio positivity without tuning

For the original compensated equal-chord DN labels, let the even derivative \(H\ge0\) be nonzero integrable and supported in \(|p|\ge2\), with its physical odd primitive. Then the **whole actual** common-oriented response is positive for every \(w\ge900\) at every source \(0\le a\le2\) in the convention \(F_\theta=1+a(1/2-\theta)\) (the physical interior is \(a<2\)). No linear-cusp tuning, distant onset, or upper support edge is needed for this large-ratio patch. Constants are deliberately loose. This strengthens the far endpoint of [the remote all-ratio comparison](MIXED_EAR_DN_REMOTE_LIMIT_ALL_LARGE_RATIOS_POSITIVE.md); it does not assert the same broader profile class over other ratios.

It suffices by the linearity of the marker to prove the exact sign for one positive threshold shell \(p\ge2\). Its smoothed derivative is the sum of Gaussian densities at the two thresholds, and its smoothed odd primitive the paired threshold integral, in the original native law of [the separated kernel](MIXED_EAR_DN_FINITE_RATIO_SEPARATED_KERNEL.md). Unit shell notation is only a Gaussian-integral representation; smooth positive mixtures follow by Fubini.

## Positive physical core

Put \(N=p+w,\ \rho=w/N,\ b=\beta/w,\ L=z_0/N^2,\ t=(\beta+\rho^2z_0)/w^2\). After multiplying by \(N^2\), the exact physical integral is
\[
\frac5{96\sqrt\pi}\int
\frac{\beta^4}{\sqrt{z_0}(\beta+\rho^2z_0)^5}
\,S_w(\beta/w)\,e^{-(1-1/w)^2(\beta+\rho^2z_0)}
\,N[D_w(L)-tP_w(L)]\,d\beta\,dz_0.
\]
The physical Wick argument in \(S_w\) is exactly \(\beta/z\), where \(z\) now denotes its native pin shape, not \(z_0\).

First \(S_w(b)>0\) for \(0<b\le1/100,\ w\ge2\). The bare active-minus-mixed scaled phase difference is bounded in absolute value by \(\cosh(2b)-1\le3b^2\). The mixed Wick deficit is nonnegative; its coefficient in the paired rate is at least \(e^{-4b}\ge24/25\). By the exact pin law it is \(1-E e^{-\beta X T}\), \(0<X<1\), \(E\sqrt X=256/525\), \(T\sim{\rm BetaPrime}(3/2,1/2)\) in this scalar marginal. For \(0<\beta\le1\), the \(T\)-density on \(T\ge1\) is at least \(t^{-3/2}/(2\pi)\); restricting to \(T\ge1/(\beta X)\) gives deficit at least \((1-e^{-1})E\sqrt X\,\sqrt\beta/\pi >\sqrt\beta/20\). Monotonicity covers \(\beta\ge1\). Since \(\beta=wb\ge2b\), these estimates yield \(S_w(b)\ge(1/25)\min(\sqrt\beta,1)\) on the stated positive strip.

For the ear, if \(\theta\ge1/(1+w)\), the minus mean is nonpositive, so the physical primitive \(P_w\le0\) and the ear is positive. Otherwise its positive part satisfies
\[
P_w\le 2aF_\theta^3 \bar h_L(\mu_+)\le 8aF_\theta^3\bar H_L(\mu_+)\le16F_\theta^3\bar H_L(\mu_+).
\]
Indeed \(0\le\mu_-\le\mu_+\le2\), and on \([0,\mu_+]\) each threshold Gaussian density is at most the density at distance \(p-\mu_+\), since \(p\ge2\); integrating the pair gives \(\bar h_L(\mu_+)\le2\mu_+\bar H_L(\mu_+)\). Also \(F_\theta\ge1\) on this small angular interval. The derivative ear contains \(F_\theta^4\bar H_L(\mu_+)/2\), so the full ear is nonnegative whenever \(t\le1/32\). These statements are pointwise in the angular integral; no signed Wick term is suppressed.

For the adverse analysis extend the positive shape strip to \(0<b\le1/10\) when \(w\ge200\). If \(b\le1/100\) use the earlier bound. Otherwise \(\beta=wb\ge2\); the Wick deficit is at least \(1/20\), its folded phase at least \(e^{-4b}\ge e^{-2/5}>3/5\), while the bare difference is bounded by \(\cosh(2b)-1\le(21/10)b^2\le21/1000<3/100\). The less sharp \(1/25\) lower is only needed on the small-box strip where \(b\le1/100\).

On the box \(1\le\beta\le2,\ 1/4\le z_0\le1/2\), \(w\ge200\), the preceding strips apply. Restrict just the ear's positive lower to \(1/3\le\theta\le2/3\): there the primitive helps, \(F_\theta\ge2/3\), \(d\ge2/9\), \(|p-\mu_+|\le N\), and \(N\bar H_L(\mu_+)\ge e^{-9/4}/2\) by one Gaussian. The remaining angle is already nonnegative. Thus \(N[D_w-tP_w]\ge(4/243)e^{-9/4}\). The radial ratio is at least \(1/100\), \(S_w\ge1/30\), damping at least \(e^{-5/2}\), and prefactor \(>1/40\). The normalized positive-box contribution is therefore larger than \(10^{-10}\), using box volume \(1/4\) and \(e<3\).

## Complete adverse tail

Every negative contribution is in \(b>1/10\) or \(t>1/32\) for \(w\ge200\). The full absolute integrand has the following simple uniform bound after angular integration:
\[
1000(1+\beta^{-1/2})e^{-(\beta+z_0)/64}.
\]
For the shape, \(|S_w|\le2\) globally and \(|S_w|/\beta\le6/\sqrt\beta\): at \(\beta\le1\) the bare phases differ by at most \(4b\le2\beta\), and the Wick deficit at most \(4\sqrt\beta\) by its positive BetaPrime Laplace density bound \((2/\pi)t^{-3/2}\). For the ear, \(N|\bar H|\le2\sqrt{z_0/d}\) and \(N|\bar h|\le2w\sqrt{z_0/d}\) directly from the paired Gaussian expressions and \(|\mu_\pm|\le w\). They yield absolute bounds \(32\sqrt{z_0/d}\) for \(ND_w\) and \(64(\beta+\rho^2 z_0)\sqrt{z_0/d}\) for \(NtP_w\). Use the derivative radial ratio \(\le1/\beta\) and primitive ratio after its factor \(\beta+\rho^2z_0\) at most 1; the factor \(\sqrt{z_0}\) cancels and \(\int d^{-1/2}d\theta=\pi<4\). If \(\rho\ge1/4\), the original ear damping gives \(e^{-z_0/64}\). If \(\rho\le1/4\), the threshold gap \((p-|\mu_\pm|)/N\ge1-2\rho\ge1/2\) gives stronger Gaussian \(e^{-z_0/(4d)}\), also for the entire primitive threshold interval. In both cases the original \(\beta\)-damping gives \(e^{-\beta/4}\). This proves the displayed absolute bound without imposing a ratio relationship between \(p\) and \(w\).

The physical radial rate \((1-1/w)^2\) exceeds \(3/4\) for \(w\ge200\). In the tail \(b>1/10\), extract \(\beta/2\) from the physical exponent, gaining \(e^{-w/20}\) and still leaving the displayed uniform rate. In the tail \(t>1/32\), extract \((\beta+\rho^2 z_0)/2\) from the physical exponent, gaining \(e^{-w^2/64}\), again leaving that uniform rate (the small-\(\rho\) Gaussian safeguard is untouched). Elementary integration of \(1+\beta^{-1/2}\) against \(e^{-(\beta+z_0)/64}\) now bounds the aggregate adverse contribution by \(10^7(e^{-w/20}+e^{-w^2/64})\). For \(w\ge900\) this is less than \(10^{-10}\), for example from \(e>5/2\) and \(2\cdot10^7(2/5)^{45}<10^{-10}\). Hence it is dominated by the strict positive core. Hence the actual full response is positive. The bound is independent of \(p\) after normalization by \((p+w)^2\), giving absolute integrability for all allowed positive mixtures and preserving the same sign.


Optional independent rational constant replay: `node MIXED_EAR_DN_EXPLICIT_ACTUAL_LARGE_RATIO_POSITIVE_REMOTE_CHANNEL_REPLAY.js`. It checks the final positive-core versus adverse-tail inequalities exactly; the Gaussian, covariance and regulator bounds themselves are analytic as above. Since \(\mu_+\le w\), the core's normalized threshold distance \(|p-\mu_+|/N\le1\) is uniform both as \(p/w\to0\) and as \(p/w\to\infty\). No use of \(F_\theta^{-1}\) is made: \(F\ge1\) is used only on the adverse small-angle sector, \(F\ge2/3\) only on the positive box, and \(0\le F\le2\) elsewhere. The proof therefore covers \(a=0\) (primitive identically zero) and the formal limiting \(a=2\) (possible \(F=0\) only at an angular endpoint), with the same bounds.


## Further extension to arbitrary nonnegative even derivatives

If the support condition is entirely dropped, the same actual far positivity holds for all \(w\ge10^7\) and all \(0\le a\le2\). For each unit threshold \(p\ge2\), the stronger \(w\ge900\) theorem above already applies. For the previously uncovered \(0\le p<2\), \(\rho=w/(p+w)\ge1/2\) and \(N\le2w\). Retain the positive core contribution only from \(1/3\le\theta\le2/3\), where \(P_w\le0\), thus the same lower \(10^{-10}\) for the normalized actual amplitude; no sign assumption about the remaining angles is made. On the positive-shape strip a negative ear can only come from \(\theta<1/(1+w)\). Monotonicity and the unit primitive bound give \(P_w^+\le2aF_\theta^3\le32\), without the threshold-gap estimate. Therefore its total adverse angular contribution has \(NtP_w^+\) integrated over that angular sector at most \(64t\). Since \(t=(\beta+\rho^2z_0)/w^2\), this cancels the extra radial denominator power and the full excess negative integral is bounded by
\[
\frac{128}{w^2}\int_0^\infty\!\!\int_0^\infty e^{-\beta/4-z_0/16}z_0^{-1/2}d\beta\,dz_0
\ <\ 4096/w^2.
\]
Here \(|S|\le2\) and the physical damping were retained. The shape-negative strip costs less than \(10^7e^{-w/20}\) by the same adverse estimate without using any support restriction. For \(w\ge10^7\) those two negative costs together are less than \(10^{-10}\); hence positivity holds uniformly also on \(0\le p<2\). The same absolute Gaussian/radial envelope allows arbitrary nonzero integrable nonnegative even \(H\) by Fubini, including profiles with support reaching the origin. This explicit broader large-ratio theorem does not imply the small-ratio sign or tuned all-ratio result for those profiles.
