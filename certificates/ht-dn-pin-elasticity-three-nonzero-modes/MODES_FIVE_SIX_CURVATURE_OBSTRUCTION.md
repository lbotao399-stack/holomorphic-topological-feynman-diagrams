# First failure of the density curvature strategy: actual pin modes j=5,6

The previous exact log-density-curvature proof applies through the actual j=4 mode. It fails mathematically at j=5, not just because a Bernstein subdivision is too coarse. The actual native covariance polynomials from the same exact recurrence are positive (their residual Bernstein coefficients are positive), but their logarithms have strictly POSITIVE curvature in log X on a nonempty interval.

For j=5, rho_5=(1−X)^7 g_5/366080, where the ascending coefficients of g_5 are (24300,172206,−392802,324394,−132360,27087,−2233). The first derivative rho_5'(0)=81/14080>0. For j=6, rho_6=(1−X)^8 g_6/332800 with ascending g_6=(16772,142066,−363078,355260,−184320,54177,−8579,572), and rho_6'(0)=789/33280>0. Accordingly the exact curvature numerator rho rho'+X rho rho''−X(rho')² is positive at X=0 and remains positive on 0<X<=1/4096 for j=5 and 0<X<=1/1024 for j=6. The replay factors its negative by (1−X)^(2j+2), finds the residual constant respectively −19683/51544064 and −3308277/2768896000, and certifies negativity on those intervals by a rational absolute coefficient sum. Therefore no valid subdivision can establish the required global negative log-coordinate curvature for these modes. It is the actual condition that fails, not an arithmetic limit.

The j=5 and j=6 positive deficits are 16897/366080 and 177647/4659200. The independently valid scalar pin estimate still gives full elasticity caps 4553/42900 and 80141/870870, with sharp late coefficients 162/143 and 67088/62205 over p from rho(0)/active mass. These facts do not prove a unique maximum or multiple maxima. Gaussian smoothing can in principle restore the needed concavity of the modal convolution despite the input density obstruction. We stop the factor/Bernstein monotonicity route at j=5; no inference of nonunimodality is made for either mode.

Exact native rational replay EXIT0 below one second, no angle/radial quadrature.

Run `node modes_five_six_replay.js` for the independent exact rational endpoint check. This is a limitation of the log-curvature proof used for the earlier modes, not a counterexample to smoothed unimodality.
