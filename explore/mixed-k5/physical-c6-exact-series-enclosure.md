# Elementary reduction and exact two-sided enclosure of the finite physical collision C6

This is the coefficient of the finite \(\delta^6\) term of the centered equal-disk physical collision defect, normalized by removing the known positive factor \(128\sqrt\pi I_0\). In particular it is not the value of the complete \(K_5\) period.

## Exact cancellation of the rational residual master

For \(0<a\le1\) put \(a=\lambda\), \(R=\sqrt{1-a}\), \(l=\log2\), \(L=\log a\), and \(H=\operatorname{atanh}(R)/R\) with its continuous value at \(R=0\). In the accepted finite-part formula, \(B_a=-a^3/4\) times the rational integral of \(q(q+3)/[(q+1)^3(q^2+a-1)]\) from \(1\) to infinity. Its exact partial fractions after multiplying by \(a^3\) are
\[
 -\frac{2a^2}{(q+1)^3}
 +\frac{a(a-4)}{(q+1)^2}
 +(a^2+4a-8)\left[\frac1{q+1}-\frac{q}{q^2+a-1}\right]
 -\frac{8(1-a)}{q^2+a-1}.
\]
The rational integral of these terms is
\[
 a^2/4-2a+(a^2+4a-8)(-l+L/2)-8(1-a)H .
\]
Inserting this in \(G=c(3l/2-5/4)+(a^2/16)(5/2-3l)-3B_a/4\), and using
\[
 F=(2-a)l-1+a/4-(2-a)L/4-(1-a)H,\qquad
 F'=-l+\tfrac12+L/4+H/2 ,
\]
the accepted physical finite-branch function simplifies exactly to
\[
 \Phi(a)=\frac12-\frac a4
       +a^2\left(\frac1{64}-\frac{\log2}{8}+\frac{\log a}{32}\right).
\]
This follows by collecting the rational, \(l,L,H\) coefficients in
\(c/4+G-(3/2-a/4)F+a(1-a)F'/2\); the \(H\) coefficient is exactly zero. Extend continuously at \(a=0\); no separate singular logarithms remain in \(\Phi\).

## Reduction to a single positive two-disk moment

For \(A,B\) in the Euclidean unit disk \(\mathbb D\), put \(T=|A|+|B|\), \(d=|A-B|\), \(E=T+d\). Substituting \(a=2d/E\) in the exact finite coefficient integrand gives
\[
 E^2\Phi(2d/E)+(d^2/8)\log E
 =\frac{(T+d)T}{2}
    +d^2\left(\frac1{16}-\frac{3\log2}{8}+\frac18\log d\right).
\]
In particular the logarithm of the perimeter also cancels. The disk moments
\(\int T^2=17\pi^2/9\), \(\int d^2=\pi^2\) follow from radial moments and symmetry. Also
\(\int d^2\log d=\pi^2/6\) exactly. One derivation: for \(k\) near 2, disk-overlap convolution and integration by parts give
\[
 M(k)=\int_{\mathbb D^2}d^k\,dA\,dB
 =\frac{2\pi}{k+2}\int_0^2 r^{k+2}\sqrt{4-r^2}\,dr
 =\frac{2^{k+4}\pi}{k+2}B((k+3)/2,3/2).
\]
Differentiating at \(k=2\) gives \(M'(2)/M(2)=1/6\), since the beta-derivative difference is
\(\psi(5/2)-\psi(4)=5/6-2\log2\).
Thus the exact complete local coefficient is
\[
 C_6^{\rm phys}=\pi^2\left(\frac{37}{36}-\frac38\log2\right)
       +\frac12\int_{\mathbb D^2}T d\,dA\,dB.
\]

## Positive series and entirely rational error certificate

Split the two disk radial variables by which is larger, with larger radius \(r\) and ratio \(\sigma\in[0,1]\). The angular mean of
\(d/r=|1-\sigma e^{i\theta}|\) equals
\(\sum_{n\ge0}c_n\sigma^{2n}\), \(c_n=\binom{1/2}{n}^2\): multiply the two conjugate square-root power series and retain the diagonal. This is uniform on compact \(\sigma<1\); positivity and continuity allow integration up to 1. Thus integrating the exact radial factor and the ratio moments gives
\[
 C_6^{\rm phys}
 =\pi^2\left[\frac{37}{36}-\frac38\log2
 +\frac23\sum_{n\ge0}c_n\left(\frac1{2n+2}+\frac1{2n+3}\right)\right].
\]
For truncation after \(N\ge1\), the tail \(R_N\) of the sum in brackets before its \(2/3\) factor obeys the rational bounds
\[
 \frac{c_N}{3}\left(\frac{2N-1}{2N+5}\right)^3
 \le R_N\le \frac{c_N}{3}.
\]
Indeed
\[
 \left(\frac{n-1/2}{n+1/2}\right)^3
 \le \frac{c_{n+1}}{c_n}
      =\left(\frac{n-1/2}{n+1}\right)^2
 \le \left(\frac{n}{n+1}\right)^3 \qquad (n\ge1).
\]
Both comparisons reduce to multiplication of positive polynomials. Telescope them to bound \(c_n\) by \(c_N((N-1/2)/(n-1/2))^3\) and \(c_N(N/n)^3\) respectively, and bound the denominator sum below by \(1/(n+3/2)\) and above by \(1/n\). Integral comparisons for \(x^{-4}\) give the two stated tail endpoints.

The companion pure Python replay uses exact rational arithmetic, \(N=256\), an alternating Machin bound for \(\pi\) and the positive atanh series at \(1/3\) for \(\log2\). It yields the rigorously outward decimal enclosure
\[
 \boxed{13.843264928661 < C_6^{\rm phys} < 13.843264929022.}
\]
Replay filename: ht_mixed_K5_physical_C6_exact_series_two_sided_replay_20261221.py.
SHA-256: fa7d72797184e491cfcfebd7c9c308601b6ea527046a1438f6a94c1b04a626e6.
No numerical quadrature, fitted identification or complete-period extrapolation enters these endpoints.

