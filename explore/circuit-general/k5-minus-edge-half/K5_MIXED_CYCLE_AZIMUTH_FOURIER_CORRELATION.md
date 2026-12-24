# Exact azimuthal cross-correlation tightens the mixed K5 finite-cutoff loss

This is a drop-in improvement to the all-span azimuth-height certificate. The directed physical whole-cube loss now obeys
\[
\begin{array}{c|rrrrrr}
 K&100&128&256&512&768&1000\\
 L_K<&2.790028290&2.210721798&1.152978602&
       .604733198& .419773383&.332776793
\end{array}
\]
with the same 192 height bins, 512 monotone beta bins and six threshold choices. The former proof compared the conditional angular integral to the maximum density of only one site. We can instead use the exact cross-correlation maximum of both transferred Y-site densities. All other cuts, including the full rim and integrated high-kappa tail, are unchanged. No large-K asymptotic or cube summation is used.

## Exact Fourier law of a transferred Y-site

Write \(r=R\), \(b=\sqrt{1-r^2}\), \(v=b/(1+r)\), and \(t=b\sin\theta\). In a fixed hemisphere azimuth frame the conditional density obeys the exact partial fractions
\[
 g_r(\theta)=\frac{r}{4\pi}
  \left[\frac1{1-t}+\frac{1+t}{1-b^2\cos^2\theta}\right].
\]
This follows from \((r^2+t^2)+(1+t)(1-t)=1+r^2\). The first term is an ordinary shifted circle Poisson kernel with coefficients \(v^n\cos(n(\theta-\pi/2))\). The denominator of the second satisfies
\[
 \frac{r}{1-b^2\cos^2\theta}
 =\frac r2\left[\frac1{1-b\cos\theta}+\frac1{1+b\cos\theta}\right]
 =1+2\sum_{n\ge1}v^{2n}\cos(2n\theta).
\]
Multiplying this by \(t\) adds an odd sine Fourier series: for odd \(m\) its coefficient is \(b(v^{m-1}-v^{m+1})=2rv^m\). Consequently
\[
 g_r(\theta)=\frac1{2\pi}\!\left[
 1+\sum_{n\equiv0\ (4),\, n>0}2v^n\cos(n\theta)
 +\sum_{n\ {\rm odd}} v^n\big[r+(-1)^{(n-1)/2}\big]\sin(n\theta)
 \right].
\]
This treats the three differently oriented anchor factors together, not as independently aligned peaks.

For two transferred heights \(r,s\), put \(q=v(r)v(s)\). Their normalized angular difference density has Fourier cosine coefficients equal to one-half the corresponding scalar products of the site coefficients. These are nonnegative even for the odd negative terms, since both sites have the same fixed-sign pattern. Thus the exact density attains its maximum at zero and equals there \(W(r,s)/(2\pi)\), with
\[
 W(r,s)=
 \frac{1+q^4+\tfrac12(1+r)(1+s)q+\tfrac12(1-r)(1-s)q^3}
      {1-q^4}.
\]
The rational expression is just the sum of the geometric progressions \(n=0,1,3\bmod4\). No independence of the three true angular edges is asserted: use this only after transferring the anchored profiles and bounding the remaining xy interaction by its radial mismatch, as in the prior finite proof. The x-site profile is bounded pointwise by one-half Y, so this upper applies to every selected-edge azimuth. For any height rectangle, use lower heights for the q upper and the \((1-r)(1-s)\) term, upper heights for \((1+r)(1+s)\), and a directed positive lower denominator. If a rim cell allows \(q=1\), fall back to the prior one-site peak (or trivial angular bound 1). Use the minimum of both peaks and the previous three Gaussian angular width bounds. This is a full positive cell envelope; high-kappa radial mass and all other factors are unchanged.


[Directed replay](k5_mixed_cycle_azimuth_fourier_correlation.cjs).
