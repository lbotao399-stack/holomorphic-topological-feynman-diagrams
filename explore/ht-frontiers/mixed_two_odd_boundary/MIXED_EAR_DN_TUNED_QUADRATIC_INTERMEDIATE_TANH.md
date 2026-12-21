# Certified intermediate marker scale near \(B/x=1\)

For the same two physical competing DN labels, compensated source, and oriented ungated folded density as MIXED_EAR_DN_TUNED_QUADRATIC_EXACT_BETA.md, the entire finite marker-scale interval \(99/100\le B/x\le101/100\) has a unique cusp tuner on \(|\gamma|<2\); it lies in \(-68/100<\gamma<-1/2\). At that exact tuner the physical quadratic is strictly negative. The marker is the actual finite \(h_B(z)=B\tanh(z/B)\), not a limiting replacement. This gives local small-positive-ratio negativity by the established exact pin cancellation and quadratic expansion. It does not fill the remaining marker-scale gaps to the broad or narrow results. It gives no finite ratio onset or all-ratio sign.

If a positive compact old0 band is wholly covered by the same marker-scale interval, the same statements hold for a common integrated-band tuner. The endpoint cusp signs and the monotonicity bound are uniform in \(B/x\); the quadratic is negative throughout the whole tuner bracket, so its integral is negative despite the different first- and second-coefficient old0 weights.

## Exact three-dimensional integral

Use \(\Delta=B/x\), \(a=-\gamma\), \(F=1+a(1/2-\theta)\), \(w=1-r\). Let \(t\) have Gamma unit scale and shape \(\alpha\) and \(Y\) have normalized density \(e^{-Y^2}/\sqrt\pi\), independently. In both masters set \(u=Y/\sqrt t\). Its density is \(\Gamma(\alpha+1/2)/[\sqrt\pi\Gamma(\alpha)](1+u^2)^{-\alpha-1/2}\), and
\[
\mathbb E[t^j\mid u]=(\alpha+1/2)_j(1+u^2)^{-j}.
\]
This follows by the one-variable Gamma integral after the Jacobian \(dY=\sqrt t\,du\). The cusp has \(\alpha=1\), \(r\sim\mathrm{Beta}(1/2,11/2)\); the quadratic has \(\alpha=1/2\), \(r\sim\mathrm{Beta}(1/2,5)\). By parity pair the two signs of \(u\). Use the compact uniform variables \(\theta,y,s\), where \(y=\sqrt r\in[0,1]\) and \(u=s/(1-s)\ge0\). Define \(J=(1-s)^2+s^2\), \(q=(1-s)^2/J\),
\[
m=(1-\theta)/\Delta,\qquad b=\sqrt{\theta(1-\theta)}\,u/(y\Delta),\qquad A=\tanh(m),\quad Z=\tanh^2 b.
\]
The physical primitive divided by \(x\), after the sign pairing, is
\[
h=\Delta\,A(1-Z)/(1-A^2Z).
\]
The derivative average is \(H=(\mathrm{sech}^2(m+b)+\mathrm{sech}^2(m-b))/2\). Both are evaluated at the physical finite profile. Their signs were not discarded.

In these variables \(40C_\gamma\) is the integral of
\[
\frac{2}{\mathrm B(1/2,11/2)}
 w^{9/2}\frac{1-s}{J^{3/2}} F^3(FH-3a q h).
\]
The raw quadratic \((189/8)D_\gamma\) is the integral of
\[
\frac{4}{\pi\,\mathrm B(1/2,5)}
 \frac{w^5}{J}F^3q
 \left[a q h(84/25-(78/25)wq)-F H(21/25-(13/25)wq)\right].
\]
The second formula uses the physical signed two-scalar master and its exact Beta constants, then the conditional Gamma moments \(\mathbb E t=q,\ \mathbb E t^2=2q^2,\ \mathbb E t^3=6q^3\). The first uses \(\mathbb E t=(3/2)q\). The displayed prefactors are strictly positive and are the only factors omitted by the executable certificate.

## Directed certificate and scope

For the cusp sign endpoints \(a=1/2,68/100\), and the quadratic on the three closed intervals covering \([1/2,68/100]\) of length \(6/100\), the companion replay uses \(256^3\) rectangular interval boxes. The theoretical compact-square corner singularities in \(b\) are enclosed with a possibly infinite upper endpoint and the finite monotonic tanh limit. \(H\) uses the two individual sech squares; \(h\) is increasing in \(A\) and decreasing in \(Z\), so their rectangle endpoints suffice. The sign-known covariance polynomial is grouped as shown, without treating cancellations as separate unreliable central estimates. Direct outward interval sums, with their dropped positive prefactors, enclose the endpoint cusp with lower \(>0.008\) and upper \(<-0.006\), respectively, and the quadratic with upper \(<-0.005\) on all three subintervals. These are rational sign assertions in the replay.

For global uniqueness the derivative of the bracketed cusp integrand is \(4(1/2-\theta)F^3 H-3[F^3+3a(1/2-\theta)F^2]q h\), before its common positive weight. The same enclosure on \(96^3\) boxes for each of ten length-\(1/5\) closed intervals covering \(0\le a\le2\) certifies a strictly negative upper bound. Positive \(\gamma\) cannot give a root because both terms of the original physical cusp master are nonnegative and the derivative term strictly positive. The physical cusp is continuous, giving the unique finite tuner and the certified quadratic. Polynomial source dependence justifies extending the original formula through the interior \(|\gamma|<2\); the certified root itself lies within the original \([-1,1]\) source bound.

## Arithmetic

The replay is standalone Node.js. Basic finite IEEE binary64 operations are enclosed with outward padding \(2^{-48}(1+|z|)\) applied to the rounded endpoint \(z\). This exceeds the worst nearest-rounding error of a single elementary operation by a factor of at least 32 before the two extra padding arithmetic roundings, and still strictly exceeds it afterward; absolute padding also covers subnormal underflow. All calculations use finite ordinary numbers except an explicit sentinel for an infinite argument upper endpoint. Even the physical square-root enclosures are checked by exact BigInt comparisons of squared dyadic endpoints against their squared targets. Tanh enclosures use a lookup generated by enclosing \(e^{-2/1024}\) with its alternating exponential Taylor series, multiplying that interval repeatedly, and rounding the argument outward to adjacent cells. Beyond the table the upper tanh endpoint is 1 and the lower one uses monotonicity. No special-function accuracy from the JavaScript runtime is assumed in the asserted enclosures. The command modes \`sign\` and \`global\` permit independent replay of the two runs; running without arguments runs both. Compilation and external packages are unnecessary.
