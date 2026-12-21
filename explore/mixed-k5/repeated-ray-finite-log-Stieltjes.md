# Exact finite kernel, sharp radius and signed integrated remainder on the d=0 ray

This is one physical repeated-site ray of canonical mixed \(K_5\) (\(d=h_{yu}=0\), \(T=h_{xy}+h_{xu}>0\)). It also gives a separate explicit comparison for true angular kernels near that ray. No full-period or unrestricted integrated tube conclusion is made.

## Exact ray value and sharp analytic domain

The physical moved angular deficit is \(D(T,d)=e^{-T-d/2}(1-J)\). When \(d=0\), \(m=1,n=e^{-T}\), and direct integration of the elementary angular factor gives
\[
 J(1,n)=\frac1n-\frac{1-n}{n^{3/2}}\operatorname{atanh}\sqrt n.
\]
Therefore
\[
 D(T,0)=-(1-e^{-T})+\sinh(T/2)\log\coth(T/4).
\]
Its exact multiplier of \(\log(1/T)\) is \(\sinh(T/2)\). The analytic finite part
\[
 D_{\rm fin}(T,0)=-(1-e^{-T})+\sinh(T/2)\log[T\coth(T/4)]
\]
uses the branch real at \(T=0\) with logarithm value \(\log4\). Its Taylor series at zero has radius exactly \(2\pi\). Indeed \(T\coth(T/4)\) is holomorphic and nonzero on \(|T|<2\pi\), has simple zeros at \(T=\pm2\pi i\), and has no closer poles or zeros. Multiplication by \(\sinh(T/2)\) does not remove their logarithmic singularities: its simple zero there turns the singular local term into a nonzero multiple of \((T-T_0)\log(T-T_0)\). This is a sharp obstruction for the actual ray finite part, not merely a convergence estimate for an auxiliary chart.

## Positive Stieltjes kernel and explicit signed remainder

Put \(w=(T/(2\pi))^2\) and let
\[
 E_*=\bigcup_{k\ge1}\big[(2k)^{-2},(2k-1)^{-2}\big]\subset[0,1].
\]
Euler products for the normalized hyperbolic sine and the hyperbolic cosine give
\[
 Q(w):=\log[T\coth(T/4)/4]
  =\sum_{k\ge1}\left[\log\!\left(1+\frac{w}{(2k-1)^2}\right)
                    -\log\!\left(1+\frac{w}{(2k)^2}\right)\right]
  =\int_{E_*}\frac{w}{1+ws}\,ds .
\]
For real \(w\ge0\) the second identity follows term by term from positivity and integration in \(s\); the series is absolutely convergent there and on the local complex disc. Thus \(Q(w)/w\) is explicitly a positive Stieltjes transform. In particular for every integer \(N\ge0\) and every \(w\ge0\),
\[
 Q(w)=\sum_{j=1}^{N}(-1)^{j-1}\frac{\eta(2j)}j w^j
        +(-1)^N w^{N+1}\int_{E_*}\frac{s^N}{1+ws}\,ds ,
\]
where \(\eta(2j)=\sum_{k\ge1}(-1)^{k-1}k^{-2j}\). This identity is a finite geometric expansion of the positive integrand, so its signed error is valid even outside the Taylor disc. Its magnitude is bounded by the next absolute term, \(\eta(2N+2)w^{N+1}/(N+1)\).

For any integrable nonnegative radial test \(q(T)\) supported on \((0,\delta)\), its application to the exact finite ray factor gives an integral remainder with the same known sign and absolute bound
\[
 \frac{\eta(2N+2)\cosh(\delta/2)}{2(N+1)(2\pi)^{2N+2}}
     \int_0^\delta q(T)\,T^{2N+3}\,dT .
\]
Here the approximant keeps the elementary terms \(-(1-e^{-T})+\sinh(T/2)\log4\) exact and replaces only \(Q\) by the displayed polynomial; use \(\sinh(T/2)\le T\cosh(\delta/2)/2\). This is a controlled integrated ray remainder, not an estimate of the full relative four-dimensional tube based on its measure-zero ray.

As a check on the nature of the nearest singularities, put \(z=T/(2\pi)\). The large odd Taylor coefficient of \(\sinh(\pi z)Q(z^2)\) is
\[
 [z^{2j+1}]\sinh(\pi z)Q(z^2)
   =(-1)^j\frac{\pi}{2j^2}+O(j^{-3}).
\]
Indeed expand the product with the factorial coefficients of \(\sinh\), set the angular index to \(j-\ell\), and expand \(1/(j-\ell)=1/j+\ell/j^2+O(\ell^2/j^3)\) on \(\ell\le j/2\). The exponentially small difference \(\eta(2j-2\ell)-1\) and the factorial tail \(\ell>j/2\) are negligible. The two alternating \(\sinh\) sums are respectively \(\sin\pi=0\) and
\((\pi\cos\pi-\sin\pi)/2=-\pi/2\). This cancellation is the coefficient-level manifestation of the simple prefactor zero at the finite-part branch points.

## Optional comparison back to genuine nearby two-distance shapes

At fixed \(T\) on the physical cone \(0\le d\le T\), the exact derivative identity gives
\[
 \partial_d(1-J)=(n-m)\int_0^1
    \frac{y(1+y)}{\sqrt{1+(1-m)y}(1+(1-n)y)^2}\,dv,
 \qquad y=v^2/(1-v^2).
\]
The integral is at most \(1/[2(1-n)]\); \(m\ge n\) and \(m-n\le1-n\) imply \(-1/2\le\partial_d(1-J)\le0\), now for all real physical distances. Also \(0\le1-J\le1\). Keeping the true moving exponential gives the exact comparison
\[
 0\le D(T,0)-D(T,d)\le d\,e^{-T}.
\]
Thus on any measurable physical shape subdomain, including a positive-width sector \(d\le\eta T\), replacing the actual moved angular deficit by this repeated-site ray deficit incurs a positive error bounded by the integral of \(d e^{-T}\) against any common nonnegative weight. This bound is distinct from the smaller signed polynomial remainder on the ray and must be charged before any off-ray use. No unrestricted full-period or curved-propagator inference is asserted.

