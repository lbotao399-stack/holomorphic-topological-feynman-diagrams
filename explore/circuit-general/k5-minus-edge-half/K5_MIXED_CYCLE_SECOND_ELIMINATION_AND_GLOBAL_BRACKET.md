# Second analytic elimination and a certified global bracket for the positive primitive sum

This uses the elementary scale elimination in K5_MIXED_CYCLE_FULL_POSITIVE_TAIL_AND_SCALE_ELIMINATION.md, and the established exact relation of the original mixed scalar to P+Q. It does not evaluate the resulting full period.

## Exact relative-angle elimination after the scale

In the scale-eliminated four-variable formula, only the factor
\[
 \int_{-1}^1 \frac{\sqrt{1-\ell^2}}{\mathcal R(1+\mathcal R)}\,d\ell
\]
depends on the relative direction cosine \(\ell\). Here let \(y=1-x\), \(\mathcal R^2=x^2+y^2-2xy[uv+k(u)k(v)\ell]\), and let A,B be its minimum and maximum positive radii. Put \(\Delta=B^2-A^2=4xy k(u)k(v)\). Direct substitution r=\(\mathcal R\) yields
\[
  \frac8{\Delta^2}\int_A^B\frac{\sqrt{(r^2-A^2)(B^2-r^2)}}{1+r}\,dr.
\]
Triangle geometry ensures \(B\le1\). For \(0<A<B<1\), use \(m=1-A^2/B^2\), \(n=-(B^2-A^2)/(1-B^2)\), and convention
\[
 K(m)=\int_0^{\pi/2}\!\frac{d\phi}{\sqrt{1-m\sin^2\phi}},\quad
 E(m)=\int_0^{\pi/2}\!\sqrt{1-m\sin^2\phi}\,d\phi,\quad
 \Pi(n,m)=\int_0^{\pi/2}\!\frac{d\phi}{(1-n\sin^2\phi)\sqrt{1-m\sin^2\phi}} .
\]
The quartic integral is exactly the difference of the following two functions:
\[
 \begin{aligned}
 F_{\rm even}&=B[E(m)-K(m)]+\frac{1-A^2}{B}[K(m)-\Pi(n,m)],\\
 F_{\rm odd}&=\frac\pi2\left[1-\frac{A^2+B^2}{2}
                        -\sqrt{(1-A^2)(1-B^2)}\right].
 \end{aligned}
\]
Indeed split \(1/(1+r)=1/(1-r^2)-r/(1-r^2)\). The odd integral is the elementary semicircle Stieltjes integral. For the even one put \(r=B\sqrt{1-m\sin^2\phi}\); apart from \(B^3 m^2/(1-B^2)\), the numerator becomes \(T(1-T)\) over \(1-nT\), \(T=\sin^2\phi\). The identity \(T(1-T)/(1-nT)=T/n+(1-n)(1-(1-nT)^{-1})/n^2\) yields the displayed combination. The result eliminates the entire \(\ell\) integration after the earlier elementary λ scale, leaving only x,u,v.

At A=B>0 use the original kernel limit \(\pi/[2A(1+A)]\). At A=0<B the original angular integral is finite: its endpoint weight cancels \(1/\mathcal R\); at B=1 the combined positive expression is likewise finite at fixed nondegenerate remaining shape. Directly use the positive angle representation there rather than subtracting divergent K/Π limits termwise. No new claim about elliptic arithmetic of the integrated three-variable function follows. For example at (A,B)=(1/5,4/5), the direct even fiber and K/E/Π expression agree independently to \(7\times10^{-15}\) under a small deterministic angular quadrature, as a check only.

## Sharper upper by separated effective-dimension Riesz factors

Return to the two anchor polar charts of the previous full-domain note. Let \(F_s=\int_A^B Y(r)/(s+r)\,dr\) be the positive unscaled angular kernel. Set \(r=A+(B-A)y\). Then \(Y=(B-A)\sqrt{y(1-y)(r+A)(B+r)}\), and AM–GM bounds the last square-root pair by \(r+(A+B)/2\). The symmetric Beta(3/2,3/2) weight has mean \(r=(A+B)/2\), so
\[
 F_s\le \frac{\pi(B-A)^2(A+B)}{8(s+A)}
       \le \frac\pi2\min(\rho^2,\sigma^2)
       \le\frac\pi2\rho^\nu\sigma^{2-\nu}\quad(0\le\nu<1).
\]
Here \(B\le s\) and \(B-A\le2\min(\rho,\sigma)\). In either anchor chart, inserting the last bound into the positive shape density gives the same product of two radial-polar Riesz integrals, times \(2\sqrt\pi\). The first has effective dimension \(3+\nu\), inverse squared-distance exponents 1 and 1; the second has dimension \(5-\nu\), exponents 1 and 2 (or 2 and 1 for the strong anchor). These real dimensions refer to scalar Beta weights, not dimensional continuation of a physical amplitude.

Precisely, for
\[
 R(D;p,q)=\int_0^\infty a^{D-1-2p}da
  \int_{-1}^1\frac{(1-u^2)^{(D-3)/2}\,du}{(1+a^2-2au)^q},
\]
the direct positive Schwinger/Gamma formula is
\[
 R(D;p,q)=\frac{\sqrt\pi\,\Gamma((D-1)/2)}2
 \frac{\Gamma(D/2-p)\Gamma(D/2-q)\Gamma(p+q-D/2)}
      {\Gamma(p)\Gamma(q)\Gamma(D-p-q)}.
\]
To verify without dimensional interpolation, insert two positive Schwinger variables b,c and integrate \(e^{-(b+c)a^2+2cau}\) against radial-polar weight. The even Taylor terms of the exponential use ordinary angular Beta moments and the radial Gamma integral; their sum is \(\sqrt\pi\Gamma((D-1)/2)(b+c)^{-D/2}e^{c^2/(b+c)}/2\). The remaining common scale and ratio integrals are Gamma/Beta. All strict convergence conditions hold for the displayed choices and \(0\le\nu<1\). With \(z=\nu/2\), Gamma duplication and reflection give
\[
 R(3+\nu;1,1)\,R(5-\nu;1,2)=\frac{\pi^4}{8}(1-z)\sec^2(\pi z).
\]
Thus the two original positive anchor charts together obey
\[
 P+Q\le\frac{\pi^{9/2}}2(1-z)\sec^2(\pi z).
\]
Taking \(z=1/20\) gives the exact upper \((\pi^{9/2}/2)(19/20)\sec^2(\pi/20)\), about 84.06751. It is below 85 by the elementary rational estimates \(\pi<22/7,\sqrt\pi<89/50,\cos(\pi/20)>9679/9800\).

## A certified nontrivial full bracket

From the independently proved spherical bound for the original mixed scalar and its exact position identity,
\[
 P+Q=4\sqrt\pi(1+\zeta(2))+256\pi^{3/2}S
 \ge4\sqrt\pi(1+\pi^2/6)+
    \frac{256\pi^{3/2}}{72\sqrt2}e^{5\pi/4-1209/160}.
\]
The right side is about 19.12359 and is strictly greater than 19. For a simple entirely rational check use \(\pi>157/50,\sqrt\pi>177/100,\sqrt2<10/7\), and \(e^{581/160}<350/9\), the last from the sum of the first 21 exponential terms plus the geometric tail starting at term 21 with ratio at most \((581/160)/22\). It gives \(S>1/4000\) and the claimed rational threshold. We therefore obtain the certified bracket \(19<P+Q<85\) without central-domain cubature. This is a full positive-sum bound together with two exact variable eliminations, not a full value or arithmetic-channel assertion.
