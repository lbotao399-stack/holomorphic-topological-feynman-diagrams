# Extend early upper gauge concavity using an interior root eliminant

At each physical r=1,2,3 and throughout the shared exterior box,
the upper raw source is strictly concave over the additional
reciprocal-gauge strip \(3\le y=1/g\le4\). Together with the
earlier result on y≤3 this now gives strict concavity at every
finite \(g\ge1/4\) for these counts. There are also verified
interior negative-curvature bands: \([4.95,5.05]\) for all
three counts, \([7.95,8.05]\) for r=1, and \([5.95,6.05]\)
for r=2 and r=3. Throughout the *new* bands the exact scaled
curvature obeys
\[
 -5.51 < \frac{\xi_{gg}}{2r y^3} < -0.42 .
\]
The intervening strips outside the certified bands, including
the remaining gap to the one-sided onset neighborhoods, are
not claimed.

## Off-diagonal root-conditioned calculation

Let \(N=F_h,\ L=F_u/t,\ M=F_{uu}/t^2\), with \(u=y^2\),
\(h=y+\xi/r\), \(t=1/r\). At fixed count, the scaled gauge
curvature on the root is \(-\mathcal C/N^3\), where
\[
 \mathcal C=N^3+3ty L N^2+2t^2y^3(MN^2-2L_h L N+F_{hh} L^2).
\]
In the actual interior the root relation is \(F(t,h,y)=0\),
not \(F(t,y,y)=0\). Specialize t to the physical count first.
Let \(G(h,y)\) be the coefficient of the common high variable
\(A_7+\delta_{7,0}\) in \(F\). Its monomial coefficients are
positive at each fixed t here, and \(h>y>0\). For each polynomial
quantity \(Q\) in the cubic, replace it on the root by
\[
 Q=\{GQ-Q_\alpha F\}/G .
\]
The checker constructs the polynomial numerator exactly and
checks both copies of the shared highest variable cancel. The
common G cancels from the cubic ratio. This is the same type of
elimination as at the axis but now in both h,y variables.

The checker revalidates the actual upper axis bracket at each
count and verifies that every tested y band lies strictly below
that axis and above y=0. Signed h-tube endpoints and negative
\(F_h\) give a unique root in each chart, with \(h>y\). These
bands are above the lower-axis y value, so this is the actual
upper physical root by the prior exact phase classification.
The first added band abuts the prior y=3 certificate. The
strictly nonzero F tests prune h subcells only when there is
no root; other cells use one centered signed affine cubic
and a positive denominator \((-N)^3\) scaled by \(G^3\).
All sign decisions use exact rational controls.

Replay: python early_upper_interior_gauge_curvature.py axis_exterior_portable.json
with finite_gauge_portable.py, axis_exterior_portable.py and
second_entry_onset_portable.py siblings. Standard library,
no numerical integration or original source grid.
