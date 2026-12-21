# Exact tangent-disk integration of the even angular log multiplier

Canonical mixed \(K_5\), only the even part of the actual moved angular single-log multiplier. The collision geometry used here is explicitly the normalized equal Euclidean tangent disks, not the hyperbolic geometry power series. This is also not the finite angular part, or the integrated complete physical period.

The previously derived true moved even-log multiplier is
\[
 C_{\rm e}(d)=\frac2\pi Q(-\sinh^2(d/2)),\qquad
 Q(z)={\bf E}(z)-(1-z){\bf K}(z).
\]
It depends only on the cross distance \(d\), not on the other center lengths. For tangent unit disks \(\mathbb D\), define
\[
 {\cal L}(\delta)=\int_{\mathbb D^2} C_{\rm e}(\delta |A-B|)\,dA\,dB .
\]
Here \(\delta\) is an auxiliary common tangent dilation. No geometric volume or site correction is included.

## Exact coefficient reduction

If \(C_{\rm e}(d)=\sum_{j\ge1}c_{2j}d^{2j}\), then
\[
 [\delta^{2j}]{\cal L}=
 c_{2j}\,\pi^2\frac{\binom{2j+2}{j}}{(j+1)^2}.
\]
For sufficiently small \(|\delta|\) the series can be integrated uniformly since \(|A-B|\le2\). The disk-distance moment is exact: write the two tangent vectors as complex numbers, expand \(|A-B|^{2j}\), and pair the independent angular modes. The surviving terms are
\(\pi^2\sum_{k=0}^j\binom jk^2/[(k+1)(j-k+1)]\) by the disk radial moments. Convert the two factors to adjacent binomial coefficients and apply Vandermonde. Thus every even coefficient reduces to a rational binomial moment, not a separate shape quadrature.

## Sharp radius and the asymptotic effect of integrating the shape

The bare angular \(C_{\rm e}(d)\) is analytic for \(|d|<\pi\), and continues on a slit neighborhood beyond its nearest endpoints \(\pm i\pi\). This follows from the same elliptic ODE continuation for \(Q\): the only finite degeneracies of \(Q\) are 0 and 1, and the analytic branch at 0 is regular when \(d=0\). At \(d_0=i\pi\), put \(s=1-d/d_0\). Then \(1+\sinh^2(d/2)=\sin^2(\pi s/2)\) exactly. The previously derived connection formula
\(Q(1-z)=\text{holomorphic}+Q(z)\log z/\pi\) gives
\[
 C_{\rm e}(d)=\text{holomorphic}+\frac{\pi}{4}s^2\log s+O(s^4\log s)
\]
in a slit chart, with conjugate endpoint counterpart. In particular there is no \(s^3\log s\) term. The exact coefficient of \((1-z)^2\log(1-z)\) is \(-2/[n(n-1)(n-2)]\) for \(n\ge3\). Transfer of the two nearest endpoint germs therefore yields
\[
 c_{2j}=(-1)^{j+1}\pi\,\pi^{-n}n^{-3}
       \big[1+3/n+O(n^{-2})\big],\qquad n=2j .
\]
The next log jump is \(O(s^4)\) and contributes only at relative \(O(n^{-2})\), while an outer contour in the slit chart is exponentially smaller.

An independent exact moment form, from unit-disk overlap, is
\[
 \int_{\mathbb D^2}|A-B|^n\,dA\,dB
   =\frac{2^{n+4}\pi}{n+2}\,
         {\rm B}\!\left(\frac{n+3}{2},\frac32\right).
\]
Indeed the overlap at distance \(r\) is \(U(r)\) with \(U(2)=0\), \(U'(r)=-\sqrt{4-r^2}\); integrate \(2\pi\int_0^2r^{n+1}U(r)dr\) by parts and then use the beta substitution. The gamma ratio gives
\[
 2^{n+9/2}\pi^{3/2} n^{-5/2}
          [1-29/(4n)+O(n^{-2})] .
\]
Consequently
\[
 \boxed{[\delta^n]{\cal L}
       =(-1)^{j+1}2^{9/2}\pi^{5/2}(2/\pi)^n n^{-11/2}
           [1-17/(4n)+O(n^{-2})],\qquad n=2j .}
\]
Odd terms vanish. This nonzero asymptotic proves the exact integrated angular radius \(\pi/2\), not merely an upper bound from the maximum tangent distance. The coefficient gains the factor \(n^{-5/2}\) from the rarity of nearly diameter-separated disk pairs; there is no claim that the geometry-integrated finite part has this same radius.

### Direct real approach at the imaginary integrated endpoint

The softened singular exponent can also be read directly without an inference based only on coefficient growth. Put \(\delta=(i\pi/2)(1-z)\), \(z\downarrow0\), and \(r=2(1-y)\) in the overlap integral. Then \(s=1-\delta r/(i\pi)=z+(1-z)y\).
The endpoint density \(2\pi r U(r)|dr|\) is
\(2^{13/2}\pi\,y^{3/2}(1+O(y))dy/3\).
The leading local log \((\pi/4)s^2\log s\), differentiated five times with respect to \(z\), gives
\(4(\pi/4)(1-y)^5/s^3\). Rescaling \(y=zv\), its leading integral is proportional to
\(z^{-1/2}\int_0^\infty v^{3/2}(1+v)^{-3}dv
=(3\pi/8)z^{-1/2}\).
The difference from freezing the smooth density, replacing \(s\) by \(z+y\), and extending the rescaled endpoint interval to infinity is \(O(1)\) in this fifth derivative, using exactly the one-extra-\(y\) weight or the integrable tail. Higher angular log terms and the regular pieces also have bounded fifth derivative after integration. Integrating this estimate five times gives, on the incoming real \(z>0\) approach, an ordinary degree-four Taylor polynomial plus the nonzero term
\[
 \frac{2^{17/2}\pi^3}{945}\,z^{9/2}+O(z^5).
\]
This explicitly identifies the integrated \(9/2\) cusp rather than the original quadratic logarithm. All statements here are for the tangent even angular log multiplier alone.

