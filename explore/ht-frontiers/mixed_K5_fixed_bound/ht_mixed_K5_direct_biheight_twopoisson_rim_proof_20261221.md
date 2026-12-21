# Direct positive two-height rim upper for the fixed mixed K5 period

Canonical Schwinger input 2244343341 and fixed real physical P+Q.
The result replaces only the complete exterior rim of the
352-annulus compact estimate. No deformed-tube result enters.

After the accepted Busemann transfers and uniform spare bound the
two retained site profiles are identical, with powers (9/8,9/8,1).
Relative to the normalized Y-site height/azimuth profile, each
has factor \(2^{-1/4}(R/\sqrt{A})^{1/4}\),
\(A=1-(1-R^2)\cos^2\theta\). The baseline Y height marginal is
\(dR/(1+R^2)\). Keep the constant \(2^{-1/2}\) outside as in the
accepted old rim. Denote by \(M(R)\) the angular average correction
factor \((R/\sqrt A)^{1/4}\) times \(1/(1+R^2)\).
Let \(\varepsilon=2(63/64)^{352}/(1+(63/64)^{704})\).
For the exterior pair union assign \(R\) to the smaller height
and \(S\) to the larger. This covers the two symmetric ordered
halves exactly once (ties have zero measure), with
\(0<R<\varepsilon,\ R<S<1\). Since
\(e^{-h_{xy}}\le R/S\) and the true angular bound obeys
\[
 J(m,n)\le j(R/S),\qquad
 j(v)=\min\left(1,\frac{\pi}{2(1+\sqrt{1-v^2})}\right),
\]
by the old monotone bound \(n\le e^{-2h_{xy}}\), the rim is bounded by
\[
 2F\int_0^\varepsilon dR\int_R^1dS\,
    M(R)M(S)\,(R/S)j(R/S),
\]
where \(F\) is the existing common spare-plus-normalization prefactor
including \(2^{-1/2}\). The angle-independent kernel permits both
angular factors to be averaged separately, without any independence
assumption on the discarded distance factor. For directed recovery
of F use the accepted old rim ceiling 0.012084525104413 divided
by \(\varepsilon^2(1+352/63)\), using an outward lower denominator.
That old rim was precisely computed as \(F\) times this stated
conservative, positive radial factor.

## Two exact positive Poisson averages

The normalized azimuth law splits into two positive halves
as in the previous sharp rim. For the opposite-anchor half, the
\(\sin\theta\)-odd part vanishes, giving exactly
\[
 L_{\rm opp}(R)=\frac2\pi\int_0^{\pi/2}
       (\cos^2\alpha+R^2\sin^2\alpha)^{1/8}d\alpha.
\]
Its integrand decreases with angle and increases with R, so left
angle endpoints and the upper height endpoint give an upper.

For the third-anchor half, write \(\theta=\pi/2+\delta\). Its
normalized density is \(R/[2\pi(1-b\cos\delta)]\), \(b=\sqrt{1-R^2}\).
Put \(\tan(\delta/2)=\kappa\tan\alpha,\ \kappa=R/(1+b)\).
The tangent-half-angle Jacobian shows the pushed-forward \(\alpha\)
is uniform on \((-\pi/2,\pi/2)\); after reflection use
\([0,\pi/2)\). On a directed height/angle product cell enclose
\(t=\kappa\tan\alpha\), then upper-bound \(2t/(1+t^2)\)
by its nearest endpoint or one if it straddles t=1. This is an
upper for \(\sin\delta\). Consequently
\(A\ge1-(1-R_{\rm lo}^2)\sin^2_{\rm up}\), and
\(\min(1,(R_{\rm hi}/\sqrt{A_{\rm lo}})^{1/4})\)
is a full cell upper (use one if the denominator enclosure
contains zero). The last infinite tangent interval is included
by its monotone extremum on [t_lo,infinity). Average these 512
upper endpoints with exact equal masses. Take the minimum with
the old proven third-anchor angular envelope, and divide by
\(1+R_{\rm lo}^2\) for the full height marginal. Every cap is
an upper of a nonnegative factor.

## Height quadrature and receipt

Use the intervals with adjacent geometric ratio 63/64:
1,332 finite bins in total, including 1,024 below epsilon and
a final upper endpoint 1. Multiply two directed mass upper
endpoints by the positive monotone pair kernel at its ratio
ceiling. Diagonal cells contribute only their exact triangular
half before restoring the overall factor two. The omitted tiny
height range \(R<R_0=\varepsilon(63/64)^{1024}\) is wholly
charged using the trivial marginal caps and j<=1:
\[
 2\int_0^{R_0}R\log(1/R)\,dR
   = R_0^2(\log(1/R_0)+1/2).
\]
Use \(\log(1/R_0)\le(352+1024)/63\); the replay charges
1.34604084285926e-17 before multiplying F. No rim height,
angular endpoint, or both-small region is missing.

Exact standalone replay source
ht_mixed_K5_direct_biheight_twopoisson_rim_replay_20261221.cpp,
SHA-256 9fa9dcb4b6b1c8f988b0fc85a88be9195e021616e619207c9205ec3861013a80.
Compile with g++ -O3 -std=c++17 -fno-fast-math; no arguments or
external data files. Viable in about one second. Directed output:
epsilon <= .00782610933485347, F <= 29.952302910128,
off-diagonal <= .000100743529737972, diagonal <= 1.5331920591842e-7,
rim <= .00302209298224525. Use outward decimal rim .00302209298225.
The independent one-Poisson-envelope first variant also yields
.00330558244583593, a useful regression control.

Combine the existing quartic compact ceiling 1.42615599209277,
analytic base ceiling 18.75209428870560, and updated entire rim
ceiling .00302209298225. Their exact sum is 20.18127237378062.
With unchanged directed lower, the new fixed-period bracket is
\[
 19.78095335052637 < P+Q < 20.181272373781 .
\]
This is an actual positive omitted-domain improvement, not a
numerical evaluation of the entire period. The rim contribution
in the upper drops by more than half; the larger remaining interval
is dominated by compact restrictions and not this rim.
