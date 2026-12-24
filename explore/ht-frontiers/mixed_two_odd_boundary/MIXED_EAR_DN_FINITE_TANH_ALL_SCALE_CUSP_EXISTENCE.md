# An exact all-scale finite-marker cusp tuner and a monotone source interval

For the same physical competing equal-chord DN labels and compensated source, every finite \(B/x>0\) has at least one actual cusp-zero tuner with \(-2<\gamma<0\). The cusp is strictly decreasing in \(a=-\gamma\) on \(0\le a\le1/2\) for every such scale. Hence any root there is unique in that interval. This makes no assertion about full-range uniqueness or the quadratic without a separate sign certificate. It also holds with the fixed positive outer weights of a compact old0 band.

Let \(m=x(1-\theta)>0\). For fixed \((t,r,\theta)\) let \(\overline h,\overline H\) be Gaussian averages at mean \(m\) and variance scale \(\sigma^2=x^2\theta(1-\theta)/(tr)\), using density \(e^{-y^2}/\sqrt\pi\) for the unit-scale variable. Here \(h=h_B=B\tanh(\cdot/B)\), \(H=h'\). The function \(H\) is even, decreasing on the positive half-line, and \(H'\) is odd and negative there. Pairing that last derivative against a Gaussian of positive mean shows that the Gaussian-shifted average of \(H\) decreases strictly in its mean, for every fixed variance. Since \(\overline h\) is odd in its mean, integration from 0 to \(m\) yields \(\overline h\ge m\overline H\).

Also, \(\overline h\) increases as \(t\) increases: differentiation in the Gaussian variance gives a positive constant times the average of \(h''=H'\), which is strictly negative at positive mean by the same pairing. At fixed \(\theta,r\), under the cusp's unit exponential \(t\)-law, Chebyshev's covariance inequality thus gives \(\mathbb E[t\,\overline h]\ge \mathbb E[\overline h]\). Set \(A(\theta)=\mathbb E_{t,r}\overline H>0\) and \(P(\theta)=\mathbb E_{t,r}[t\,\overline h/x]\); we obtain \(P(\theta)\ge(1-\theta)A(\theta)\) exactly.

The normalized physical cusp is \(\int_0^1 F^3(FA-2aP)\,d\theta\), where \(U=1/2-\theta\), \(F=1+aU\). At \(a=0\) it is strictly positive; at \(a=2\), \(F=2(1-\theta)\) and \(FA-4P\le-2(1-\theta)A\), so it is strictly negative. Continuity gives the all-scale assertion. The derivative is
\[
\int F^2[4UF A-2(1+4aU)P]\,d\theta.
\]
For \(0\le a\le1/2\), on \(\theta\ge1/2\) both terms are nonpositive. On \(\theta\le1/2\), divide the upper bound using \(P\ge(1-\theta)A\) by \(F^2 A>0\): the result is \(-2\theta+4aU[U-2(1-\theta)]<0\) in the interior. Thus the derivative is strictly negative. For \(\gamma\ge0\) both original cusp terms are nonnegative, with a strictly positive derivative-marker term, so no root exists on that positive source half-interval.

All arguments concern the exact finite Gaussian averaging in the physical cusp and apply before old0 integration; positivity of the relevant outer weight preserves the conclusions. No numerical integration is used.
