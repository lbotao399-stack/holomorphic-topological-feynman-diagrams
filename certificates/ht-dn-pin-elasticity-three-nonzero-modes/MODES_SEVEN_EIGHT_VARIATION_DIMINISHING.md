# Actual Gaussian modes j=7,8 each have one ordinary elasticity peak

The exact regional-sign and strictly TP3 scalar pin proof established in PIN_J5_J6_VARIATION_DIMINISHING applies separately to the actual two new even Poisson modes j=7 and j=8, at the SAME rational cutoff X0=1/256. Both full modal elasticities strictly increase, reach exactly one ordinary (nondegenerate) maximum, then strictly decrease. This concerns the original Gaussian and its positive native covariance deficits. No assertion is made for j>=9 or for the combined Poisson mixture.

## Explicit checked algebra

The native rational covariance recurrence gives rho_j(X)=(1−X)^(j+2)g(X)/d with ascending numerator coefficients:
* j=7, d=3481600: (138466,1368781,−3844947,4305925,−2677175,1009251,−231189,29793,−1665).
* j=8, d=26460160: (855106,9685569,−29495907,36936596,−26528865,12069276,−3566801,668328,−72519,3485).

The standalone BigInt replay computes rho from the recurrence, then exactly divides each required factor and checks all Bernstein coefficients strictly positive for:
1. g on [0,1];
2. the signed log-curvature factor h=−[rho rho'+X rho rho''−X(rho')²]/(1−X)^(2j+2), restricted to X∈[1/256,1];
3. the derivative factor (1−X)(g+Xg')−(j+2)Xg on [0,1/256].
Each had zero failed coefficients, with no subdivision necessary. The global log-curvature sign still genuinely fails near X=0: h(0)=−499239163/356515840000 for j=7 and −25529617183/18424738611200 for j=8. Thus the regional proof, not a global log-concavity assumption, is needed.

With y=−log X and m(y)=Xrho(X), the guards put strictly negative log curvature in the early y region and strictly negative m' in the late region. For its true positive deficit delta, the input ratio m/(delta+F) has one peak by the integrating-factor argument. Applying the previously proved confluent TP3 kernel and the negative,positive,negative determinant contradiction to every level of the smoothed ratio proves one ordinary maximum and strictly signed slopes on either side. No new assumption on pin smoothing or its normalization is added.

Exact deficits, uniform elasticity caps, and leading late coefficients Xi~c/p are respectively:
* j=7: 895773/27852800; 173867/2139280; 138466/133705.
* j=8: 219023/7938048; 746519/10253958; 1710212/1708993.
Frozen native rational replay EXIT0 in under one second. No quadrature or peak location computation.

Run `node modes_seven_eight_replay.js` for the independent exact regional guards. The smoothed conclusion follows from [the same strictly confluent TP3 argument](MODES_FIVE_SIX_VARIATION_DIMINISHING.md).