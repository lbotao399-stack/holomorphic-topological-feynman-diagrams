# Critical Gaussian-width curve and a verified finite-width zero in the two-sided rank-six graph

Use the two-sided rank-six graph with two u ears, three w ears, all D, and the hol midpoint terminal sources (1,1) of [the two-sided sign-reversal construction](RANK6_TWO_SIDED_BROAD_GAUSSIAN_SIGN_REVERSAL.md). Only one ear on each side is broad and given an ordinary centered Gaussian \(G_i(v)=e^{-\beta_i(v/A)^2}\); the five other sites use the previous double-peak narrowing profile with \(\eta=\epsilon/A>0\). \(\beta_i\ge0\) is the inverse squared-width parameter. The normalization and the actual joint lower-cutoff limit are exactly those in that proof, not a new orientation convention.

Define
\[
g(\beta)=e^{-\beta},\quad
r(\beta)=\frac{\mathcal W(\beta)}{g(\beta)}
=\frac12\int_0^\infty \min(1,x^{-2})e^{\beta(1-x^2)}dx,\quad T=\frac97.
\]
The formerly proved narrow limit is
\[
K_0(\beta_x,\beta_z)=\frac{\pi^3}{45}e^{-\beta_x-\beta_z}[T-r(\beta_x)r(\beta_z)].
\]
This is not globally monotone in either width. Below is the complete limiting critical curve, plus a genuinely finite-width nondegenerate crossing.

## Full limiting curve, its folds and transversality

For \(\beta>0\) the positive integral is smooth, and \((\log r)''\) is the **strictly positive** variance of \(1-x^2\) under its own probability weight. Near zero an exact expansion is
\[
r(\beta)=1-\frac{\sqrt\pi}{2}\sqrt\beta+\frac43\beta+O(\beta^{3/2}).
\]
For example it follows directly from
\[
r(\beta)=\frac12+e^\beta\left[(\beta+\tfrac12)\int_0^1e^{-\beta x^2}dx-\frac{\sqrt{\pi\beta}}2\right].
\]
In particular \(r'(0+)=-\infty\). As \(\beta\to\infty\), \(r(\beta)\sim e^\beta\sqrt\pi/(4\sqrt\beta)\), directly by scaling the part \(0<x<1\) and bounding the remainder \(x>1\). Thus there is a unique minimum at \(\beta_m>0\), with \(a=r(\beta_m)<1\); \(r\) is strictly decreasing before it and increasing after it. Write \(\beta_1,\beta_d,\beta_T,\beta_f\) for the unique **increasing branch** preimages of \(1,\sqrt T,T,T/a\), respectively. Their order is \(\beta_m<\beta_1<\beta_d<\beta_T<\beta_f\).

The critical curve is exactly \(r(\beta_x)r(\beta_z)=T\). Fix x and put \(t=T/r(\beta_x)\). Its sections are completely classified:

| condition on \(r(\beta_x)\) | zeros as function of \(\beta_z\ge0\) |
|---|---|
| \(r_x<T\) | one simple upper zero, with \(\beta_z>\beta_1\) |
| \(r_x=T\) | boundary zero at 0 and upper simple zero at \(\beta_1\) |
| \(T<r_x<T/a\) | two simple positive zeros, straddling \(\beta_m\) |
| \(r_x=T/a\) | one double zero in the vertical section at \(\beta_m\) |
| \(r_x>T/a\) | no zeros |

The sign of K0 is positive on the sublevel of the product and negative on its superlevel. The table also identifies all signs in each vertical section. No both-below-minimum branch can reach level T. At every critical point with both betas positive, \(\nabla[\log r_x+\log r_z]\ne0\): vanishing would put both at the minimum, whose product is \(a^2<T\). Multiplication by the strictly positive prefactor in K0 therefore gives a nondegenerate transverse zero in the normal direction. The Hessian of the logarithmic product is diagonal and positive definite on the open quadrant, so the corresponding sublevel is strictly convex and the interior smooth critical curve has strictly positive curvature. Where the slope is finite it is \(-(\log r)'(\beta_x)/(\log r)'(\beta_z)\); on the upper/upper sector it is negative and on opposite sides of their minima positive. The vertical fold at \((\beta_f,\beta_m)\) is nondegenerate: viewing x as function of z, its first derivative vanishes and its second derivative is \(-(\log r)''(\beta_m)/(\log r)'(\beta_f)<0\). The exchanged fold is analogous. The curve meets the coordinate boundaries at \((0,\beta_T)\) and \((\beta_T,0)\) with square-root behavior in the original beta coordinate; for example
\[
\beta_z=\beta_T+\frac{\sqrt\pi}{2(\log r)'(\beta_T)}\sqrt{\beta_x}+O(\beta_x).
\]
The positive square-root parameter regularizes this endpoint. These statements classify the **limit curve**, not the entire finite-width curve arbitrarily close to its boundaries or at unbounded widths.

## Explicit rigorous finite-width critical segment and diagonal zero

Take \(\eta=10^{-276}\), at any fixed A>0, in the previously established rank-six envelopes. They give \(\|K_\eta-K_0\|_\infty<4\cdot10^{-7}\). On the box \([.98,1.02]\times[.9,1.1]\), each single-beta derivative differs by less than \(8\cdot10^{-7}\). To justify this derivative estimate, differentiate the broad Gaussian in the original absolutely convergent signed-chart representation. Its new factor is \(- (v/A)^2e^{-\beta(v/A)^2}\), bounded by \(1/(\mathrm e\beta)<2\) in this box. The quantitative narrowing error proof used only the supremum norm of the broad profiles and is linear in each, so the same error bound applies to the derivative, multiplied by this bound. Dominated differentiation also applies to the positive-height limit expression. This is a local **C1** comparison, not merely using continuity of a finite-width profile.

A useful direct lower bound for \(\beta\ge.9\) is
\[
r'(\beta)\ge\frac13+\frac{4\beta}{15}-\frac{1}{4\beta^2}.
\]
For the positive interval \(0<x<1\), use \(e^y\ge1+y\); for the negative derivative contribution \(x>1\), use \(x^{-2}\le1\) and the substitution \(t=x^2-1\), with \(dx\le dt/2\). The derivative lower bound is increasing. The rational checker encloses the defining \(r(\beta)\) using a Taylor alternating bracket for \(\int_0^1e^{-\beta x^2}dx\), positive Taylor plus a geometric tail for \(e^\beta\), and an exact rational pi/square-root enclosure. On the rectangle of interest it gives
\[
1.122<r(.98),\quad r(1.02)<1.151,\qquad
1.070<r(.9)<1.071,\quad 1.208<r(1.1)<1.209 .
\]
These and the derivative lower bound imply that **both** partial derivatives of \(K_0\) are negative on the whole box with magnitudes at least \(1/250\): for instance
\[
\partial_{\beta_z}K_0=\frac{\pi^3 e^{-\beta_x-\beta_z}}{45}\,[r_xr_z-T-r_x r'_z],
\]
and the other derivative is analogous. They also give a uniform strictly positive sign on \(\beta_z=.9\) and a negative one on \(\beta_z=1.1\) throughout \(.98\le\beta_x\le1.02\), each with margin more than \(10^{-3}\). All comparisons use rational endpoints and the simple bounds \(\pi>3,\mathrm e<3\).

The finite-width perturbation is smaller than these margins in value **and** derivative. Thus for this fixed finite \(\eta\), the actual jointly removed finite-width period has a unique transverse zero in \(\beta_z\in(.9,1.1)\) for each \(.98\le\beta_x\le1.02\), forming a strictly decreasing \(C^1\) graph. Both broad profiles are independent, and no narrowing limit is taken in this conclusion. This is only a certified local segment of the actual finite-width critical curve, not a global identification with the limiting folds.

On the diagonal an especially narrow rigorous finite bracket is
\[
\boxed{0.995<\beta_x=\beta_z<0.997\quad\text{at the unique local diagonal zero.}}
\]
The rational evaluator encloses \(r(.995)\in(1.13266,1.13267)\) and \(r(.997)\in(1.13403,1.13405)\). Using \(\pi^3e^{-2\beta}/45>1/45\) on this interval yields value margins larger than \(4\cdot10^{-7}\) at both endpoints; the derivative control proves simplicity. These endpoint enclosures do not use a quadrature or a decimal approximation to the unknown root. All signs concern the normalized boundary Schwinger chain with actual joint lower cutoff removal, not physical local counterterms.

[Outward rational interval replay](check_rank6_broad_gaussian_critical_curve.py).
