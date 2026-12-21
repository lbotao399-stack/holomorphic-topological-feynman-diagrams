# Strict positive equality VALUE for the distant tuned physical markers

For the actual compensated equal-chord DN labels and the remote translated physical odd marker at its unique cusp tuner, the entire equality value (not its derivative or cusp coefficient) satisfies
\[
\lim_{P\to\infty}P^2 xF_P(1)> \frac{35}{20480}>0.
\]
Hence it is positive for every sufficiently distant finite translated band. No assertion about a centered tanh or log-free double-tuned mixed marker is made.

The exact coarea proof already reduced the physical equality value in [the translated equality-value note](MIXED_EAR_DN_TRANSLATED_ODD_MARKER_EQUALITY_VALUE_SCALE.md) to \(A G\), \(A=35/1024\), with
\[
G=E\left[\log s+\frac{4/3+2u}{s}-\frac{8u}{3s^2}\right]-\frac{41}{20},
\quad u=1/z,\quad s=u+4V\text{ or }u+4(1-V)\text{ fairly}.
\]
The independent shape variables of the optional tilt method are not needed for the certificate. Retain \(V,z\) covariance exactly using the rational signed auxiliary densities of [the native covariance-pin law](MIXED_EAR_DN_EXACT_COVARIANCE_WEIGHTED_PIN_LAPLACE.md).

## Fair-ray expansion and complete analytic lower tail

Write \(S=2+u,\ c=1-2V,\ y=4/S^2,\ X_{\rm ray}=yc^2\). The two rates are \(S\pm 2c\); average the two exact log/reciprocal Taylor series. The order-zero term is
\[
\log S+2-\frac{16}{3S}+\frac{16}{3S^2}.
\]
The order-\(n\) term for \(n\ge1\) is \(X_{\rm ray}^n\) times
\[
-\frac1{2n}+\frac{4/3+2u}{S}-\frac{8u(2n+1)}{3S^2}
=2-\frac1{2n}-\frac{8(2n+2)}{3S}+\frac{16(2n+1)}{3S^2}.
\]
The lower error from discarding orders past \(N\) is bounded above in magnitude by
\[
\left(\frac23+\frac1{2N+2}\right)
\left(E\frac1{1-c^2}-\sum_{n=0}^N E[c^{2n}]\right).
\]
Indeed the reciprocal term with \(4/3+2u\) is nonnegative and may be thrown away in the lower tail. The log term is individually bounded by \(c^{2n}/(2n)\). For the negative square term \(u/S^2=(\sqrt y-y)/2\le(1-y)/4\), and \((1-y)y^n\le1/[2(n+1)]\) for \(n\ge1\), by maximizing on \([0,1]\) and using \((1+1/n)^n\ge2\). It is therefore bounded by \(2c^{2n}/3\). Absolute exchange of the three averaged series is justified by \(E(1-c^2)^{-1}<\infty\), since the positive reciprocal coefficients are uniformly bounded as well.

For the latter exact upper use
\[
E(1-c^2)^{-1}=\tfrac14(EV^{-1}+E(1-V)^{-1})\le\frac{55241274313}{39360921600}.
\]
As in [the equality drift note](MIXED_EAR_DN_REMOTE_EQUALITY_CUSP_LINEAR_DRIFT.md), \(E V^{-1}=16/5\), derived from exact \(E U^{-1}=2\) and independence \(V=YU\). To bound the other inverse, keep the exact powers of \(V\) through 12; its positive tail is bounded by \(E[U^{12}]E[Y^{13}/(1-Y)]\) with \(E[Y^{13}/(1-Y)]=8(7/2)_{13}/(4)_{13}\). The replay includes the independent exact native-Beta moment computation and matches this rational inverse bound. No outside radial or conductance tail is neglected.

## Each retained term integrates exactly without a multidimensional grid

For any \(n\), the signed auxiliary density for \(c^{2n}\) at auxiliary \(X\in(0,1)\) is
\[
D_n(X)=\sum_{j=0}^{2n}\binom{2n}{j}(-2)^j p_j(X).
\]
The conditional scalar has \(u=X T\) with \(T\sim{\rm BetaPrime}(1/2,1/2)\); this is an auxiliary representation of the exactly weighted native expectation, not independence of physical \(V,z\). Set \(r=\sqrt{X/2}\). Let \(R_k(r)=E[(1+r^2T)^{-k}]\). Then \(R_1=1/(1+r)\) and \(R_{k+1}=R_k+rR'_k/(2k)\); the latter follows by differentiating \(E[(\lambda+u)^{-k}]=\lambda^{-k}R_k(\sqrt{X/\lambda})\). Bounds \(0\le R_k\le1\) and ordinary dominated differentiation hold on each compact positive \(\lambda\) interval. The basic log scalar is \(E\log(2+X T)=\log2+2\log(1+r)\), from the elementary Cauchy integral (differentiate in \(\lambda\) to obtain \(R_1/\lambda\) and fix the integration constant at \(\lambda\to\infty\)).

Thus order zero integrates
\[
\log2+2+\int_0^1p_0(X)\left[2\log(1+r)-\tfrac83R_1(r)+\tfrac43R_2(r)\right]dX .
\]
For \(n\ge1\), the retained expectation integrates \(D_n(X)\) times
\[
(2-1/(2n))R_{2n}
-\tfrac43(2n+2)R_{2n+1}+\tfrac43(2n+1)R_{2n+2}.
\]
With \(X=2r^2\), \(dX=4r\,dr\), every term is polynomial over a power of \(1+r\), except the displayed elementary log integral. Shift to \(v=1+r\); each exact antiderivative is a finite combination of integer powers and \(\log v\) (for the base log use integration by parts). Evaluating at \(v=1\) and \(v=1+1/\sqrt2\) gives an exact \(\mathbb Q(\sqrt2)\) expression plus the two elementary logs. The replay evaluates algebraic parts in the quadratic field **before** any rounding, important because individual covariance partial fractions may be large. It encloses \(\sqrt2\) by integer square root at scale \(10^{100}\); both log constants use the positive \(2\,\mathrm{atanh}\) series at rational endpoints, arguments \(1/3\) and \((2\sqrt2-1)/7<1/3\), with directed integer rounding and strict geometric tail. No special-function precision assumption is used.

Run `node MIXED_EAR_DN_REMOTE_EQUALITY_VALUE_POSITIVE_REPLAY.js` (approximately one second). At \(N=6\), the lower for the retained sum after subtracting \(41/20\) is greater than .12621693, the bounded negative tail less than .07078095, and the exact rational difference is greater than \(1/20\). The replay asserts the exact margin; decimals are for orientation only.

The exact rational checker was independently cold-replayed: retained lower .12621693419537014, complete negative tail .070780947698111, and exact remainder margin exceeding 1/20. The decimal values are display only.
