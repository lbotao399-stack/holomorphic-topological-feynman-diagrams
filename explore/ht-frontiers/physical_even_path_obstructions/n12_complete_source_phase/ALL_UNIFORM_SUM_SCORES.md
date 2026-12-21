# All-order strict translate and scale scores for sums of unit uniforms

Let f_m be the density of a sum of m independent unit uniforms. For every m≥2, its ordinary log score is strictly decreasing wherever finite on its support, with one-sided interpretation at nonsmooth knots. Its scale score S_m(u)=u(log f_m)'(u) equals m−1 throughout 0<u<1 and is strictly decreasing throughout 1<u<m (same one-sided convention). In particular the negative translate and scale scores used in the HT root comparison have the requisite strictness for every path count, without a finite spline grid. This is a statement about the averaging kernel only; it does not certify any graph-specific coefficient or phase.

## Translate

For m≥2 the Brunn–Minkowski argument on parallel cube sections gives concavity of f_m^(1/(m−1)); the section volume differs from f_m by a fixed positive factor. Strict increase up to the center and strict decrease after follow by induction from the triangular m=2 density and f_m′(u)=f_(m−1)(u)−f_(m−1)(u−1). When both terms lie in the support on the left half, u is strictly closer to the previous center (m−1)/2 than u−1, so the first value is larger by symmetry and induction. The outside-support cases are immediate. This derivative is continuous for m≥3. The logarithm of a positive concave function is strictly concave unless the concave function is constant on a subinterval: unequal values give the strict scalar log inequality, and equal values could give equality only on a constant segment. Strict unimodality excludes such segments. Thus the ordinary score is strictly decreasing. If strict pointwise log curvature is desired for m≥4, f_m is C²; differentiating the power concavity gives strict log curvature wherever f_m′≠0, and at the center f_m″<0 by subtracting the two derivatives of f_(m−1) on opposite sides.

## Scale: a one-line inductive comparison

Let p=m−1. In addition to the derivative identity there is the cardinal recurrence
  p f_m(u)=u f_(m−1)(u)+(m−u)f_(m−1)(u−1).
It follows immediately from the truncated-power density expansion: the coefficient multiplying (u−j)_+^(m−2) is
  (−1)^j[u binom(m−1,j)−(m−u)binom(m−1,j−1)]
  =(−1)^j binom(m,j)(u−j).
Alternatively use the standard cardinal spline recurrence.

The triangular density m=2 starts the scale induction; its first cell is constant S₂=1, its second strictly decreases (with a downward jump across the cusp). For m≥3 and 1<u<m−1 let q=f_(m−1)(u)/f_(m−1)(u−1)>0 and L=log f_(m−1). Then
  S_m(u)=p[1−m/(m+u(q−1))].
It suffices to show u(q−1) strictly decreases. Wherever the previous spline is differentiable, its scale-score inequality yields
  u q′/q = u[L′(u)−L′(u−1)] ≤ −L′(u−1).
Ordinary log concavity independently gives L′(u−1) ≥ L(u)−L(u−1)=log q. Consequently
  [u(q−1)]′ ≤ q−1−q log q < 0     (q≠1).
The last strict inequality is the elementary convexity of q log q−q+1. At q=1, strict ordinary score implies q′<0, so strictness follows directly wherever differentiable. The exceptional knots do not interfere: q is continuous and piecewise smooth on the interior, and strict decrease holds across its neighboring pieces. On 0<u<1 the density is u^p/p!, so S_m=p there. On m−1<u<m it is (m−u)^p/p!, so S_m=−pu/(m−u) is strictly decreasing. At the joins S_m is continuous for m≥3, completing the induction.

For scale-family density ρ(z)=f_m((z−w)/y)/y, the y score is −[1+S_m((z−w)/y)]/y. It is therefore constant on the first support cell and strictly increasing beyond it. The translate score is −(log f_m)'((z−w)/y)/y and is strictly increasing throughout the support. Normalizing the sum or shifting w only rescales the support coordinates. This justifies the score-order part of the HT positive-root proof for every m≥2, while separate signed-polynomial gates remain necessary.
