# Four exact two-parameter negative complete fibres of the projected H=2 wheel

For the fixed phase-stripped physical Q/8 wheel with the third surviving outer conductance set to one, the **complete** signed split integral \(F(a,b)\) is strictly negative on the following closed rectangles. Both rate coordinates vary independently by ±10%; all split coordinates and both orientations are integrated.

| Center | Outer rectangle | Split refinements |
|---|---|---:|
| \((2,7/2)\) | \([9/5,11/5]\times[63/20,77/20]\) | 106 |
| \((2/3,5/6)\) | \([3/5,11/15]\times[3/4,11/12]\) | 129 |
| \((1/3,2)\) | \([3/10,11/30]\times[9/5,11/5]\) | 102 |
| \((1/2,7)\) | \([9/20,11/20]\times[63/10,77/10]\) | 60 |

The standalone offline Python/SymPy checker `ht-contact-H2-wheel-four-ten-percent-boxes-and-analytic-source-minimal-cold-2026-12-21-replay.py` independently completed all four hard sign assertions, reconstructing the Wick source once. It builds the oriented incidences for the labeled edges \((12),(23),(34),(01),(02),(03),(04),(14)\); forms the exact exterior numerator and its adjugate/Gaussian contractions; checks the exact polynomial quotient multiplications and complement-symmetrized source (16810 signed terms, coefficient \(L^1=1290912\)); and constructs the 115265 nonzero compact angular-labeled monomials after the two star divisions. The unit-rate tree/covariance diagnostics and the exact source polytope margin checks are printed in the replay. The proof binds this physical source, not a chosen kernel sign or a truncated list of Feynman numerators.

## Uniform outer box envelopes

Write \(T=a+b+ab\), \(B=1+b,C=1+a\), and let \(\beta_k=B_{\rm Euler}(3/2+k,6-k)\). The exact angular polynomial \(P_{kl}+Q_{kl}\sqrt T\arctan(1/\sqrt T)\) for a compact monomial is
\[
 2\beta_k T^5 B^{l-k+5} C^5
 \int_0^1 u^{2l+2}(1-u^2)^{5-l}(T+u^2)^{-(6-k)}du .
\]
This is the finite angular recurrence written before integrating the positive \(u\)-resolvent: the inner binomial sums to \([(1+u^2/T)-1]^{l+1+h}\) and the outer binomial to \((1-u^2)^{5-l}\). The physical angular factor differs by the common positive \(\sqrt T(BC)^{7/2}\).

Divide out positive common factors in each shape, including \(T^5B^5C^5\) and discretionary integer monomial powers \(a^r b^s\), normalized at the outer center. For a term with original shape powers \(a^i b^j\), let \(n=6-k\), \(v=b_0/(1+b_0)\), \(\alpha=(a_0+b_0+2a_0b_0)/T_0\), \(\gamma=a_0b_0/T_0\). Define \(P_d(z)=(1+z)^d\) for integer \(d\ge0\) and \(P_d(z)=(1-z)^d\) for \(d<0\). The absolute coefficients by total degree in the two centered relative perturbations, divided by their positive center normalization, are bounded by the nonnegative coefficients of
\[
 P_{i-r}(z)P_{j-s}(z)P_{l-k}(vz)(1-\alpha z-\gamma z^2)^{-n}.
\]
Indeed the relative absolute \(j\)-th Taylor coefficient of the positive resolvent in \(T-T_0\) is at most \(\binom{n+j-1}{j}T_0^{-j}\). Thus the sum of its higher-degree coefficient bounds at \(\epsilon=1/10\) is the exact rational generating function value minus its initial polynomial. Keep total degree 8 for the first two rectangles and 10 for the other two. Signed retained jets are combined exactly in each split Bernstein coefficient using directed rational brackets of the center angle; the individual rounding bounds and positive-coefficient tails are carried separately. The mixed cases also maximize the retained quadratic jointly on the outer square (corners, admissible stationary edge points, and admissible interior stationary point), rather than by independent maxima. A singular stationary quadratic is constant along a null line reaching the boundary. The resulting signed envelopes hold simultaneously for *all* points in each outer rectangle.

## Directed split integration

Normalize the two stars by \(T\), with projective coefficients \(w=(ab,a,b)/T\). On regular split cells their product is separately concave in each split variable. Its decreasing convex reciprocal power therefore has the trilinear corner interpolant upper bound, integrated against each positive Bernstein term by exact beta moments. On singular cells one star stays strictly positive. Use either the two-coordinate collar order, or the order of all three small split coordinates at a corner, to bound the other by a positive monomial. The resulting beta upper integrals are complete and the exponents needed for them are hard-checked.

For negative Bernstein terms take their normalized nonnegative mass measure. Jensen gives a **lower** bound on the inverse-star moment from the exact upper bound on its averaged star product; multiplied by the negative mass this provides an upper contribution. The averaging uses the true second beta moment whenever the two star edges share a split coordinate. The first two examples use safe separate lower/upper bounds on the normalized projective weights. The mixed examples instead use both tighter simultaneous extrema: at any fixed split corner the minimum star product equals its minimum over the four outer corners, since each normalized star is affine in the same fractional rate coordinate and their positive product is either monotone or concave. For the negative mean, the normalized rate image is the convex quadrilateral \(a_-w_3\le w_1\le a_+w_3,\ b_-w_2\le w_1\le b_+w_2,\ \sum w=1\). The averaged product is a quadratic in \(w\) with exact rational coefficients (the nine beta moments); check its vertices and admissible stationary edge/interior points to get the actual maximum. This is followed by the directed inverse-power bound. Exact volume accounting checks that the split-cell partition retains the whole cube.

A strictly negative resulting upper proves the stated uniform full-fibre sign in the four finite boxes, not between those boxes, not the sign of the entire outer-rate period, and not the absence of positive complete fibres elsewhere. The independent analytic finite-line localization and the connected moderate tiling are separate results with their own overlap budgets.
