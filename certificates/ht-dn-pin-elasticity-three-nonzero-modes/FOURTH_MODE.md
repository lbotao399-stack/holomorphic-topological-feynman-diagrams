# Actual j=4 pin mode has one ordinary maximum

For native even Poisson mode j=4 (order eight), exact BigInt replay of the covariance gives rho_4(X)=(1−X)^6(974+5591X−11061X²+7288X³−2093X⁴+225X⁵)/10560. The polynomial factor has all positive Bernstein coefficients. The replay factors rho rho'+X rho rho''−X(rho')² as −(1−X)^10 times a degree-ten polynomial divided by 10137600, also with all positive Bernstein coefficients (reported in the replay). Therefore the log-coordinate pin density is strictly log-concave, exactly the structural hypothesis of [the first-three-mode proof](README.md). Mode active, covariance and deficit masses are 49/640, 2029/105600 and 757/13200.

The same elementary likelihood and score-covariance argument proves the deficit-free elasticity strictly decreases, while the full elasticity starts at zero, strictly increases to one nondegenerate maximum, then strictly decreases to zero. Its uniform cap is Xi_4<2029/16170, and its late coefficient is Xi_4~(1948/1617)/p (rho_4(0)/active mass). Native exact symbolic replay EXIT0 in under a second; no angle/radial quadrature or conclusion for all j>=5.

Run `node fourth_mode_elasticity_replay.js` for the independent exact native polynomial and mass check. This certificate concerns the separate fourth mode, not the combined compact sign test.
