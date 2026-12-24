# Actual Gaussian modes j=9 through 20 each have one ordinary elasticity peak

For each physical Poisson mode separately, retain the native exact covariance polynomial rho(X) and its true positive deficit. The regional-sign method of MODES_SEVEN_EIGHT_VARIATION_DIMINISHING.md extends to all twelve modes using the common cutoff X0=1/64. No quadrature, extrapolation in j, or mixture claim is involved.

The standalone replay computes rho from the exact native rational covariance recurrence. It verifies exact divisibility of rho by (1-X)^(j+2), giving g, and exact divisibility of the negative log curvature numerator by (1-X)^(2j+2), giving h. Every Bernstein coefficient of each of these three polynomials is strictly positive after the indicated interval pullback:
1. g on [0,1];
2. h on [1/64,1];
3. (1-X)(g+X g')-(j+2)Xg on [0,1/64].
It further verifies the positive true deficit c_A-c_M and that h(0)<0 for all twelve modes. In particular a globally log-concave raw-density argument fails.

With y=-log X and m(y)=X rho(X), these signs give strictly negative log curvature before the cutoff and strictly negative m' after it. The previously established integrating factor for m/(deficit+F) and confluent strictly TP3 log-Gamma kernel therefore yield a single ordinary maximum and strict opposite derivative signs on either side after the physical Gaussian smoothing. This invocation is on each mode independently and requires no positive linear mixture to be unimodal.

Run: node ht-dn-modes-nine-twenty-replay.js
