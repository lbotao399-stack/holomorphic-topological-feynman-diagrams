# Elementary stable collision finite-part function and two-sided analytic bound

This supplements the exact compact formula for the finite coefficient \(C_{\mathrm{disk}}\) of the full equal-disk true elliptic collision tube. It does not evaluate the total mixed \(K_5\) physical period.

For \(0<\lambda\le1\), the rational-integral finite-part function is
\[
 F(\lambda)=(1-\lambda/2)(\log2-1)
    +\frac{\lambda^2}{2}\int_1^\infty
       \frac{q\,dq}{(q+1)^2(q^2+\lambda-1)} .
\]
Partial fractions, with \(r=\sqrt{1-\lambda}\), give
\[
 \frac{\lambda^2 q}{(q+1)^2(q^2-r^2)}
 =-\frac{\lambda}{(q+1)^2}+\frac{\lambda-2}{q+1}
  -\frac{(\lambda-2)q+2r^2}{q^2-r^2}.
\]
The pole-free integration from 1 to infinity yields the elementary form, written to avoid separately divergent logarithms at \(\lambda=0\),
\[
 \boxed{ F(\lambda)=(1+r^2)\log2-\frac{3+r^2}{4}
              - r\log(1+r)-\frac{(1-r)^2}{4}\log(1-r^2). }
\]
The vanishing factor multiplying the last logarithm extends continuously at \(r=1\); the other endpoint \(r=0\) is ordinary. This reproduces \(F(0)=\log2-1\) and \(F(1)=\log2-3/4\).

### Tangent/chord bounds and exact geometric moments

The alternate representation \(F(\lambda)=(1-\lambda/2)(\log2-1)+\frac12\int g_\lambda(x)/x^2\,dx\) proves convexity, because
\(g_\lambda=(1+\lambda x/2-\sqrt{1+\lambda x})/(1+x)\) is convex. Its right derivative contribution to \(F\) at zero vanishes by dominated convergence, using the derivative bound \(\min(x^2/4,x/2)/(1+x)\). Thus the tangent at zero and chord through 1 give
\[
 \log2-1+\frac{1-\log2}{2}\lambda
 \le F(\lambda)\le
 \log2-1+\lambda/4.
\]
For the two-dimensional unit disk \({\cal D}\), write
\(T=|A|+|B|,\ w=|A-B|,\ E=T+w\). Since \(\lambda=2w/E\), multiplication by \(E\) gives
\[
 (\log2-1)T\le E F(2w/E)
 \le (\log2-1)T+(\log2-1/2)w .
\]
The two moments are
\[
 \int_{{\cal D}^2}T\,d^2A\,d^2B=4\pi^2/3,\qquad
 \int_{{\cal D}^2}w\,d^2A\,d^2B=128\pi/45 .
\]
For the latter, the disk overlap at separation \(r\in[0,2]\) has area
\(U(r)=2\arccos(r/2)-(r/2)\sqrt{4-r^2}\) and derivative \(-\sqrt{4-r^2}\).
Convolution and one integration by parts give
\(2\pi\int_0^2r^2U(r)dr=(2\pi/3)\int_0^2r^3\sqrt{4-r^2}\,dr=128\pi/45\).

For the remaining logarithmic term in
\(C_{\mathrm{disk}}=\int_{{\cal D}^2}[E F(2w/E)-(T/2)\log E]\),
write \(E=r e\) with \(r=\max(|A|,|B|)\). Then \(2\le e\le4\), and the exact radial mean of \(\log r\) with the \(T\)-weighted measure \(r^4 dr\) is \(-1/5\). Thus the logarithmic moment is trapped between \((\log2-1/5)\int T\) and \((\log4-1/5)\int T\). Combining the bounds gives the two-sided analytic enclosure
\[
 \boxed{-\frac{6\pi^2}{5}< C_{\mathrm{disk}} <
 \left(\tfrac12\log 2-\tfrac9{10}\right)\frac{4\pi^2}{3}
 +\left(\log2-\tfrac12\right)\frac{128\pi}{45}.}
\]
Both ends are strict because the boundary-valued \(e\) sets do not saturate the logarithmic bounds almost everywhere. This finite coefficient is confined to an exact elementary interval strictly stronger than the previous negative-only comparison. There is no numerical quadrature dependency in the proof.

