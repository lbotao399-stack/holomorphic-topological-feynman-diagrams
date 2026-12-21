# Certified continuous middle-ratio positivity of the actual remote-marker limit

For the original compensated equal-chord DN boundary labels and uniquely tuned distant-marker profile, \(A=35/1024\), the exact limiting response satisfies
\[
G(w)/A>3/500 \qquad(1/2\le w\le7/4).
\]
This is a complete continuous ratio interval. It supplies the entire missing middle between [the uniformly actual half-ratio theorem](MIXED_EAR_DN_REMOTE_LIMIT_HALF_RATIO_CONTINUUM.md) and [the uniformly actual large-ratio theorem](MIXED_EAR_DN_REMOTE_LIMIT_ALL_LARGE_RATIOS_POSITIVE.md), since \(\sqrt3<7/4\). In particular, one sufficiently distant **finite** nonzero nonnegative derivative profile, at its one exact physical source tuner, has strictly positive actual response at **every** \(w>0\). That final simultaneous theorem applies to the whole sufficiently remote-support cone, with an unoptimized qualitative lower support threshold. It is not a result for arbitrary parity-compatible profiles, centered tanh markers, or the separate double-tuned mixtures.

## Exact positive kernels behind the continuous interval calculation

Use [the finite-ratio scalar expansion](MIXED_EAR_DN_REMOTE_LIMIT_RATIONAL_RATIO.md). Put \(\lambda=w+1/w\), \(k=2/w-2w/3\), \(\eta=k/\lambda\), \(y_0=4/\lambda^2\), \(q=\min(w,1/w)\). For the exact auxiliary pin variable \(X\) put \(r=\sqrt{wX/\lambda}\), and \(R_m(r)=E[(1+r^2T)^{-m}]\), \(T\sim{\rm BetaPrime}(1/2,1/2)\). The algebraic identity
\[
L_m(r)=R_m(r)+rR_m'(r)=2E\!\left[\frac{T}{1+T}(1+r^2T)^{-m}\right]
\]
uses integration by parts in the scalar pin law (vanishing endpoint terms follow by the explicit BetaPrime density). In particular \(0<L_m\le1\) and it decreases with \(r\). It is a rational function with positive polynomial numerator of degree at most \(m-1\) over \((1+r)^{m+1}\): starting \(L_1=(1+r)^{-2}\), use \(L_{m+1}=L_m+rL'_m/(2m)\). If the numerator is \(P_m\), the next numerator is
\[
P_{m+1}=P_m+\frac{m-1}{2m}rP_m+\frac{r(1+r)}{2m}P'_m,
\]
so positivity is coefficientwise. As a bound for floating point endpoint validation, \(\lvert rL'_m(r)\rvert\le2m L_m(r)\) follows from the positive defining expectation.

The exact normalized limiting series, before the last tail estimate, becomes
\[
\begin{split}
G(w)/A=&\ 2+\log(1+q^2)-\tfrac25q^2-\tfrac1{20}q^4
       -kq(1+q^2/5)\\
&+\int_0^1 p_0(X)
      [2\log(1+r)-2/(1+r)+\eta L_1(r)]\,dX\\
&+\sum_{n\ge1} y_0^n \int_0^1 D_n(X)
      [\eta L_{2n+1}(r)-L_{2n}(r)/(2n)]\,dX .
\end{split}
\]
Here \(D_n\) are the exact native covariance-weighted auxiliary polynomials, not a product approximation. For instance the active inverse expression simplifies exactly to \(q(1+q^2/5)\), including at equality; no division by a vanishing \(|w-1/w|\) is used. For \(n\le22\), every exact Bernstein coefficient of \(D_n\) on \([0,1]\) is nonnegative, as the replay verifies with rational arithmetic. Only these finite-degree positivity results are needed; do not extrapolate them to all \(n\). The integration weight for each retained \(L_m\) is thus a positive measure, including at rational bin endpoints.

## Continuous panels, complete tail, and rounding guard

Use 384 bins in \(t=\sqrt X\), with exact rational integrated masses for each \(D_n(t^2)\,2t\,dt\). At each of the 2000 panel endpoints of width \(1/1600\) between \(1/2\) and \(7/4\), enclose each retained expectation by the endpoint values of \(L_m\) on those positive-measure bins. The elementary base function \(2\log(1+r)-2/(1+r)\) is increasing, and the \(L_m\) are decreasing. Since \(w/\sqrt{1+w^2}\) increases, the same endpoint ordering encloses the whole ratio panel, not merely the endpoint samples. The remaining \(\eta,k,y_0,q\) use independent outward intervals; the extremum of \(q\) at \(w=1\) is explicitly included.

The lower tail is the [rational-ratio theorem](MIXED_EAR_DN_REMOTE_LIMIT_RATIONAL_RATIO.md) tail for \(N=22\), evaluated on each entire panel. The inverse-ray upper is the exact rational checked there, independently recomputed by the replay's native-Beta moments through order 12. The more efficient constant \(.38\) instead of \(.5\) in the universal positive-\(k\) square-tail bound is valid for the discarded \(n\ge23\): \((1+1/n)^n\) is at least its first five binomial terms, whose minimum for \(n\ge23\) is \(>50/19=1/.38\), verified exactly. The implementation takes the minimum of the universal bound and the geometric bound when its hypothesis is satisfied, and conservatively includes both signs if a \(k\)-interval crosses zero.

The replay uses exact integers/rationals for polynomial densities, their Bernstein positivity, their bin masses, and the inverse-ray moment bound. To speed the density generation, every surviving term in the Mellin polynomial is evaluated with doubled integer factors and common denominator \((k+2)!2^{2k+2}\): the remaining numerator has \(k+1\) factors after canceling the \(m\) denominator factors, and the denominator \(k+2+l-i+h\) divides \((k+2)!\). This is exactly the existing Mellin formula, not an interpolation of covariance density counts. For the real interval sweep:

- Each exact bin mass is first truncated at scale \(10^{18}\), then converted with a guard of \(10^{-13}\) relative plus \(2\cdot10^{-18}\) absolute; integrated masses are bounded by one. The exact covariance sums used in the tail carry explicit \(10^{-11}\) allowance.
- Positive polynomial and denominator Horner computations of \(L_m\) have no cancellation. Their generation/evaluation use fewer than 600 elementary rounded operations per scalar; standard positive-product rounding error with unit roundoff \(2^{-53}\) is much less than \(10^{-12}\) relative. The square root in \(w/\sqrt{1+w^2}\) is bracket-checked by squaring; the relative argument error is below \(10^{-14}\), and the logarithmic derivative bound for \(L_m\) then gives absolute error below \(10^{-12}\) here. The implemented endpoint allowance \(10^{-11}\) exceeds these bounds. Negative terms only enter after enclosing the positive quantities.
- The \(\log(1+x)\) arguments have \(0\le x\le1\). The \(2\,\mathrm{atanh}(x/(2+x))\) series through 24 steps has argument at most \(1/3\), absolute tail well below \(10^{-20}\), and elementary-operation error below \(10^{-13}\). The code's interval allowance \(2\cdot10^{-13}\max(1,|x|)\) per basic operation encloses binary roundoff, including the rational constants represented initially as floats.
- Each weighted endpoint sum has at most 384 terms with total absolute weighted mass below 3; the \(2\cdot10^{-11}\) outer allowance dominates accumulation. Tail powers are computed as repeated products with an explicit upward allowance, and the final \(10^{-9}\) guard dominates residual scalar tail arithmetic. All guards and the physical margin are many orders larger than individual floating operations.

Run `node MIXED_EAR_DN_REMOTE_LIMIT_MIDDLE_CONTINUUM_REPLAY.js` from the packet directory with no arguments. It checks all 2000 closed panels; the observed lower minimum is above .006447 at the first panel, and asserts lower \(>.006\) for every panel. No sampled-point extrapolation or assumed sign of an unbounded tail is involved.

## One actual finite profile, one source, all ratios

For every sufficiently remote nonnegative derivative profile, its unique physical cusp tuner \(a_H\) is fixed independently of \(w\), and approaches 2 uniformly as the lower support edge increases. The half-ratio theorem subtracts the *exact* common \(wC\) before scaling, proving positive actual response uniformly through \(w\downarrow0\). The compact middle theorem transfers via the jointly dominated shell coarea limit in the same common-source collar, with the uniform limiting margin above; it does not retune at any panel. The large-ratio theorem independently handles the unbounded \(w\to\infty\) regimes, so it supplies a single finite-distance cutoff for **all** large \(w\) rather than a fixed-\(w\) asymptotic. Taking the largest of these three (qualitative) support edges yields a single finite physical profile and its one common tuner with strictly positive full response throughout \(w>0\). The partition has exact overlap at \(1/2\) and beyond \(\sqrt3\). No positive threshold for the magnitude uniform over the unbounded ratio axis is asserted, only its strict sign.
