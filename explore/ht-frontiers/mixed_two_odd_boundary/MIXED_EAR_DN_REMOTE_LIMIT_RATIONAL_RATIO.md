# Covariance-preserving exact certificates at rational finite ratios

The exact elementary-series route for [the equality VALUE](MIXED_EAR_DN_REMOTE_EQUALITY_VALUE_POSITIVE.md) extends to any fixed positive rational \(w\). It provides a lower certificate, not automatically a positive sign if the output interval is too wide. The following distant-marker limiting values have positive exact margins in units \(A=35/1024\):
\[
\begin{array}{c|c|c}
w&\text{retained series order}&\text{strict lower bound for } G(w)/A\\
1/4&8&0.00293\\
1/2&8&0.01111\\
3/4&16&0.03331\\
2&8&1.48643\\
4&8&1.69299
\end{array}
\]
Consequently at each fixed listed ratio the **actual finite** uniquely tuned profile has positive amplitude for sufficiently large distance. The thresholds in distance are not quantified. For large ratios there is also [an analytic continuum lower](MIXED_EAR_DN_REMOTE_LIMIT_ALL_LARGE_RATIOS_POSITIVE.md), and the small interval has a separate uniform polynomial proof.

Put \(\alpha=(w-1)^2/w,\ \lambda=2+\alpha=w+1/w,\ k=2/w-2w/3,\ u=w/z>0,\ S=\lambda+u\). The physical formula from Frullani is
\[
G(w)/A=E_M\left[\log(\alpha+v+u)+\frac{k+2u}{\alpha+v+u}
-\frac{2ku}{(\alpha+v+u)^2}\right]
-E_A\left[\log(\alpha+r)+\frac{k}{\alpha+r}\right],
\]
where \(v\) and \(r\) are the original mixed/active fair rays. For \(w\ne1\) all rates are bounded below by \(\alpha>0\), and log moments are finite as in the equality proof. Retain physical \(u=w/z\), not \(w^2/z\) after the \(b\) change.

With fair mixed \(c=1-2V\), write \(y=4/S^2\). The mixed order-zero term is \(\log S+2-(2\lambda+k)/S+2k\lambda/S^2\); order \(n\ge1\) is \((yc^2)^n\) times
\[
2-\frac1{2n}-\frac{2\lambda+(4n+1)k}{S}+\frac{2k\lambda(2n+1)}{S^2}.
\]
The elementary integration is exactly the equality replay construction with \(r_0=\sqrt{wX/\lambda}\), and the covariance polynomials \(D_n(X)\) unchanged. Field arithmetic is now in \(\mathbb Q(r_{\max})\) with \(r_{\max}^2=w/\lambda\) rational. The basis intentionally permits \(r_{\max}\) rational too; storing the formal pair is still valid, and evaluating gives a sound interval. The active fair Beta expression is elementary: \(h=|w-1/w|,\ q=\min(w,1/w)\); log \(=\log[(\lambda+h)/2]+2q^2/5+q^4/20\), inverse \(=(1-4q^2/5-q^4/5)/h\). These follow from the degree-four arcsine polynomial weight and its even Fourier coefficients \(-4/5,-1/5\). At \(w=1\) use the direct active means \(9/20,6/5\).

For the conservative complete negative tail, put \(y_0=4/\lambda^2\le1\), \(m=\lfloor(N+1)/2\rfloor\). The log tail costs at most \(y_0^{N+1}/(2N+2)\) times \(\sum_{n>N}E c^{2n}\). If \(k\ge0\), the reciprocal linear term \(k+2u\) is nonnegative; the square term is bounded per \(c^{2n}\) by
\[
k(2n+1)(1-y)y^n/2 \le \min(k/2,k y_0^m),
\]
using \(u/S^2\le(1-y)/4\) and \((1-y)y^a\le1/[2(a+1)]\) at \(a=n,n-m\). If \(k<0\), the square term is nonnegative and the possibly adverse reciprocal linear term costs at most \((-k/\lambda)y_0^{N+1}\) per \(c^{2n}\). Exact inverse moments bound the remaining moment sum. A second bound, used when \(y_0<(N+1)/(N+2)\), uses monotonicity of \((1-y)y^n\) on \([0,y_0]\) for all discarded \(n\), plus \(E c^{2n}\le E c^{2N}\). In this regime the square tail for \(k\ge0\) is bounded by
\[
\frac{k}{2} E c^{2N}\, y_0^{N+1}\left(2N+3+\frac{2y_0}{1-y_0}\right).
\]
The companion log and \(k<0\) bounds are the immediate geometric series. The replay takes the smaller of the two valid total lower corrections and asserts positive exact margin.

Standalone check:
`node MIXED_EAR_DN_REMOTE_LIMIT_RATIONAL_RATIO_REPLAY.js N numerator denominator`.
The displayed examples have cold independent command EXIT0 with exact rational field/log bounds, no numerical quadrature, no cutoff or tail replacement, and no independence assumption about physical \(V,z\).
