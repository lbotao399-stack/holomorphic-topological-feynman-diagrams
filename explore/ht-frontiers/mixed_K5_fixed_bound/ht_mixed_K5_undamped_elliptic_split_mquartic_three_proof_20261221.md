# Degree-four elliptic modulus factors for the fixed undamped mixed K5 bound

Canonical Schwinger input 2244343341, physical P+Q normalization.
This concerns the fixed real positive integral, not the deformed tube.

Keep the prior certified full-domain construction and independently
directed radial rim. For the compact surrogate use
\[
 \sqrt{1-x}\le 1-x/2-x^2/8-x^3/16-5x^4/128,\qquad 0\le x\le1,
\]
from the positive omitted coefficients of \(1-\sqrt{1-x}\).
Let \(\mu_j=\int_0^1 v^{2j}\sqrt{1-v^2}\,dv\), \(a=\pi/4\).
The ratios \(\mu_{j+1}/\mu_j=(2j+1)/(2j+4)\) increase. Expand the
positive resolvent in the true angular J and isolate j=0 as
previously. At j=0 take its exact first four moments relative to
\(\mu_0\); for j>=1 use
\(\mu_{j+k}/\mu_j\ge\mu_{1+k}/\mu_1\), k=1,2,3,4. Thus
\[
 J(m,n)\le a P_0(m)+n\,c(N)P_1(m),\quad
 c(N)=a/(1+\sqrt{1-N})^2,\quad N=e^{-2h_{xy}},
\]
where
\[
 P_0(m)=1-m/8-m^2/64-5m^3/1024-35m^4/16384,\qquad
 P_1(m)=1-m/4-5m^2/128-7m^3/512-105m^4/16384.
\]
Both polynomials are positive and decreasing on [0,1], checked by
their coefficient signs and value at 1. The replacement n<=N
is unchanged: after factoring n out, the positive resolvent sum
is increasing. The endpoint follows by monotone convergence.
This improves both old linear upper factors pointwise, without
any tightening of the rim or fallback.

Only the two compact y/spare supplier factors are changed, to
\(P_j(m_{\rm lo})^3\) rounded up, with \(m_{\rm lo}\) the directed
nonnegative lower of \(e^{-2h_{yu}}\). All fallback semantics,
stratum weights, masks, caps, and exact CRT convolution are
unchanged. No improved number is used under a table miss.
Polynomials use existing I interval arithmetic and exact binary
rational coefficients, then upward cubing of the endpoint as
before. Previous archive files remain unchanged.

Companion source:
ht_mixed_K5_undamped_elliptic_split_mquartic_three_replay_20261221.cpp
SHA-256 e07f2434813f7492423d52171a88e5754f5a30647a359c4a0609fdbcd30053c0.
Compile with g++ -O3 -std=c++17 -fno-fast-math.

An independently checked exact rational enclosure for the base
\(4\sqrt\pi(1+\pi^2/6)\) is
[18.752094288705306006701217, 18.752094288705306006701218].
It follows from alternating Machin series using 30 terms for
arctan(1/5), 12 for arctan(1/239), and exact integer square
roots at decimal scale \(10^{34}\). The prior outward
18.75209428870560 remains valid and is used to combine certificates.
