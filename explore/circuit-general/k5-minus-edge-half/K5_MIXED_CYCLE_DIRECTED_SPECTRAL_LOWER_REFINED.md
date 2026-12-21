# Sharper directed lower for the actual undamped mixed K5 value

This is an actual lower bound on the whole positive original spherical norm and \(P+Q\). It is not a finite cube lower, and no upper error or known asymptotic is added. The finite-angle Jensen optimization below replaces the old beta left endpoint sampling; tighter directed two-dimensional site moment integrals and one more positive transverse mode make a material gain.

## Exact beta conditional means

For fixed planar site mean arguments \(A,B\), write \(H(t)=1-tA+\sqrt{(1-tA)^2-t^2B^2}\) as in the exact \(S^3\) angular contraction. The n-th positive transverse contribution uses \(t^n H(t)^{-n-1}\) for the half-power edge. On the physical Lorentz cone \(A\ge B\ge0,\ A+B\le1\), \(H(t)\) is positive (inside), concave and decreasing in \(t\); the square-root Lorentz norm is concave and its derivative in this affine direction nonpositive. Thus \(H^{-n-1}\) is nonnegative increasing convex. Its product with \(t^n\) is convex and increasing for each integer \(n\ge0\): differentiate twice in the interior, where all three product-rule terms are nonnegative, then extend by continuity at regular endpoints.

The arcsine beta coordinate is \(t=\sin^2\theta\), \(\theta\) uniform on \([0,\pi/2]\). In each of 48 equal-width angular intervals \([j d,(j+1)d]\), \(d=\pi/96\), Jensen lower-bounds the beta average by evaluation at the exact conditional mean
\[
 \bar t_j=\frac12-\frac12\cos((2j+1)d)\frac{\sin d}{d}.
\]
The replay evaluates \(\cos((2j+1)d)=1-2\sin^2((j+\tfrac12)d)\) so all sine Taylor arguments are within \([0,\pi/2]\). The beta-evaluation argument is rounded downward, justified by monotonicity, rather than using an uncontrolled midpoint. This improvement acts inside the positive angular modes, after the original site-cell Jensen on \(\prod_e H_e^{-n-1}\). The old left-endpoint rule was valid but strictly weaker.

## Full site-cell certificate and scope

Use the exact planar \(t,v\in[-1,1]^2\) chart and directed tensor midpoint error from the original transverse-angle lower note. The three site power pairs remain \((3,1),(3,2),(1,4)\) and the half edge is exactly between site indices (1,2). Inside each site outer cell, use separate positive \(R^{2n}\)-tilted mass and three planar height/vector moments for \(n=0,1,2\). Direct interval ranges give all local moment estimates; when the cell excludes the exceptional apparent corner denominator, they are intersected with the directed one-variable pure-Hessian midpoint enclosure applied sequentially in both axes. At the corner use the elementary bounded quotient from the original chart rather than differentiate a singular denominator. Divide directed moment intervals by their own positive mass interval. Two-site independence within each conditional triple means products of these first moments exactly replace averages of bilinear planar arguments. Concavity of Lorentz H and monotone inverse powers yields the lower at the certified mean arguments. The modulated three-site coefficients are accumulated with positive directed arithmetic. All uncomputed modes are nonnegative and are removed only from a lower; no physical sector or radial rim is removed from an upper.

The accompanying Node source is independently runnable. Pass outer bins per axis, micro subdivisions per outer bin axis, and positive modes. It contains the earlier original interval arithmetic and the new exact beta conditional means. Use the reported lower rounded downward in statements about the actual period.


Certified cloud replay: (14,10,3) lower 19.723270087708226 in 5.59s; (18,10,3) 19.747954967181970 in 8.93s; (20,12,3) 19.758649906843857 in 13.38s; (22,12,3) 19.764348385195497 in 17.51s; (24,11,3) **19.767949354444450** in 22.46s, with sphere-mode lower pieces 0.0007037997049675862, 0.000008214089888312127, and 0.0000006209229268643733. The last is preferred if comparing bounds. Previous actual lower was 19.664971354448916.


[Directed replay](k5_mixed_cycle_directed_spectral_lower_refined.cjs) with arguments `24 11 3` reproduces the preferred lower bound, so the undamped physical value is strictly above 19.76794935.
