# Strict concavity and complete first-lobe root classification for the unmatched-z graph

Use the unmatched z assignment (only d3 Neumann) with all the original orientations and normalized joint cutoff limit. For fixed compatible bounded continuous junction profiles, the exact generic branch is \(K(R)=C\sin R-D I(R)\) with \(C=\mathcal A_3[F,G]-(4\pi^2/9)F(A)G(A)\) and \(D=(2\pi^2/3)F(A)G(A)\), as in the [generic unmatched branch](NONPARALLEL_RANK4_UNMATCHED_Z_GENERIC_A3_BRANCH.md). This note concerns **only** \(0<R<\pi\). It uses no absolute magnitude bound on the a3 kernel and no continuation of the \(n\ge1\) derivative check.

## Stronger exact shape than monotonicity

Set \(f(R)=I(R)/\sin R\). The original split representation gives
\[
f(R)=-\frac12\int_0^1 x e^{-R\sqrt{1-x^2}}\frac{\sin(Rx)}{\sin R}\,dx,\qquad0<R<\pi.
\]
This is equivalent to the positive Laplace representation of the same scalar, but handles the cancellation at R=0 without subtracting positive Laplace moments. For each \(x\in(0,1)\), the integrand without its minus sign is positive and strictly log-convex. Indeed the logarithmic second derivative is
\[
\csc^2 R-x^2\csc^2(Rx)>0,
\]
because \(\sin(Rx)>x\sin R\) by the strict concavity of sine between 0 and \(R<\pi\). The exponential factor contributes a linear log and therefore no second derivative. This actually gives strict positivity of the integrand's ordinary second derivative (its normalized second derivative is the positive displayed expression plus the squared logarithmic first derivative). On each compact interior R interval differentiation under the x integral is dominated: the denominator \(\sin R\) has a positive lower bound there and the original sine/cosine derivatives are bounded including x=0, for which the apparent cotangent pole in the log expression is avoidable. Thus \(f''(R)<0\) on the entire first lobe.

The exact endpoint expansion at zero comes directly from a uniform expansion of the bounded split integrand:
\[
f(R)=-\frac16+\frac{\pi}{32}R-\frac{2}{45}R^2+O(R^3).
\]
Use \(\sin(Rx)/\sin R=x[1+(1-x^2)R^2/6+O(R^4)]\), and multiply by the exponential; \(\int_0^1x^2\sqrt{1-x^2}\,dx=\pi/16\). At the right endpoint,
\[
f(R)=\frac{I(\pi)}{\pi-R}-I'(\pi)+O(\pi-R),\qquad I(\pi)<0.
\]
Thus \(f\) starts with strictly positive derivative and ends at \(-\infty\); strict concavity gives precisely one interior maximum \(R_m\), not global monotonicity. The derivative is positive before \(R_m\) and negative after. Write \(M=f(R_m)\); in particular \(-1/6<M<0\).

## Certified finite localization of the maximum

The independent interval checker check_unmatched_z_first_lobe_maximum_interval.py encloses the integral and its derivative directly. For numerical certification set \(x=1-y^2\), so \(\sqrt{1-x^2}=y\sqrt{2-y^2}\) and the square-root endpoint in x disappears. The exact expressions integrated over y from zero to one are the original f integrand with factor \(-yx\) multiplying the heat exponential and sine ratio, and its differentiated numerator
\[
-\frac{yx\,e^{-R\sqrt{1-x^2}}}{\sin^2R}
\left[x\cos(Rx)\sin R-\sin(Rx)\cos R-\sqrt{1-x^2}\sin(Rx)\sin R\right].
\]
Each mesh cell uses outward fixed-point interval operations at scale \(2^{56}\), an exact integer square root, rational Taylor polynomials for sine, cosine and the nonpositive exponential, and a unit Lipschitz enlargement around the argument midpoint. Both the trig and exponential polynomial error bounds are verified by rational factorial estimates on arguments less than \(5/2\). It is a directed enclosure at 8192 cells, not a sampled derivative sign chart.

At \(R=223/100\) the derivative is in \((0.0004720,0.0005439)\); at \(R=56/25\) it is in \((-0.0001013,-0.0000280)\). The two signs and concavity prove
\[
2.23<R_m<2.24,\qquad -0.0733594982<M<-0.0731735004 .
\]
The lower M bound is a function enclosure at \(R=56/25\); the upper bound is the certified tangent value at \(223/100\) plus its upper derivative times the bracket width \(1/100\). This is not fitting the maximum from the sample values.

## All first-lobe root counts and realizability by actual real sources

If \(D\ne0\), set \(c=C/D\). The oriented roots in the open interval are exactly the level set \(f(R)=c\). Therefore:

| level c | first-lobe roots |
|---|---|
| \(c\le-1/6\) | one simple root, on the strictly decreasing interval; the limiting R=0 endpoint is not counted |
| \(-1/6<c<M\) | two simple roots, one on each side of \(R_m\) |
| \(c=M\) | one exactly double root at \(R_m\) |
| \(c>M\) | none |

At \(c=M\), \(K''(R_m)=-D\sin(R_m)f''(R_m)\ne0\), proving the multiplicity rather than assuming a generic tangency. At \(c=-1/6\) the special endpoint behavior is \(K(R)=-D\pi R^2/32+O(R^3)\) near zero but the one positive root is still simple. If \(D=0\), \(K=C\sin R\) gives no first-lobe roots unless also C=0, in which case this branch vanishes identically. Small positive comparable junction waves from the previous junction-tail theorem have \(c\to-\infty\) and fall in the one-root class. No unverified classification of c for any other fixed pure-wave pair is used.

The levels are not just abstract choices of coefficients. For \(F\equiv1\), the a3 w density proved in the generic branch has strictly negative positive-w tail. Take a compactly supported odd \(G_1\) positive on a sufficiently far positive support and zero at A. Then \(\mathcal A_3[1,G_1]\ne0\) while \(G_1(A)=0\). Fix any bounded continuous odd \(G_0\) with \(G_0(A)=1\), and take \(G=(G_0+tG_1)/N_t\) with a finite positive normalization \(N_t\) chosen to bound the profile if desired. Both C and D scale by \(1/N_t\), and \(C/D\) is an affine nonconstant function of t ranging over all real levels. Thus each of the four cases, including the double crossing, can in fact occur for admissible real sources on the actual unmatched graph. This construction does not claim all levels are attainable with a single pure junction sine at fixed u profile.

This first-lobe argument is based on the exact jointly removed signed period and is independent of the \(R\ge\pi\) Laplace-monotonicity validation. There is no inference about physical local contact renormalization.


[Directed integer interval replay for the unique maximum](check_unmatched_z_first_lobe_maximum_interval.py).
