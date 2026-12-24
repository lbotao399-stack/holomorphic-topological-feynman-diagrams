# Actual Gaussian pin mode j=21 has precisely one ordinary elasticity peak

For the native mode j=21 the full Gaussian-smoothed pin elasticity strictly increases to one nondegenerate maximum and strictly decreases thereafter. This is a single-mode result for the original normalized pin law, not an assertion about mixtures or higher modes.

## Native residues and exact regional guards

The full ascending coefficients of the native covariance density rho are in j21-low.json (a0 through a22) and j21-high.json (a23 through a45, preceded by 23 explicit zero placeholders). The checker divides out (1-X)^23 exactly, producing the degree-22 quotient g, and independently checks the degree-22 Bernstein coefficients via the tilted low-residue transform. Both sources use the same native normalization. The active mass, mixed mass and deficit are, respectively:
- 4733690793/549755813888;
- 20957500665823/39005174995353600;
- 314897861097527/39005174995353600.

At X0=1/64 all 23 density coefficients of g on [0,1], all 45 negative log-coordinate curvature coefficients on [X0,1], and all 24 radial derivative coefficients on [0,X0] are strictly positive in their pulled-back Bernstein bases. Their exact minima are 159562611/68719476736, 585585217070158383/4722366482869645213696, and 6144208812527/886481249894400. The receipt is ht-dn-j21-regional-fence.log.

Let y=-log X, m(y)=X rho(X), and F(y)=integral_0^y m(s) ds for y>=0, with both extended by zero below zero. Put delta=c_A-c_M>0. The signs give strict log-concavity of m up to y=log 64 and strictly negative m' after that. Thus m/(delta+F) increases and then decreases: it satisfies Q'=Q(h-Q) with h=(log m)'; the integrating factor for (h-Q) preserves the strictly negative sign of h' in the first region, while h-Q<0 in the second. Initially h diverges positively since m vanishes to order 23. This establishes the exact negative-positive-negative sign pattern of m-q(delta+F) for every positive level q below the unsmoothed maximum; above it the input is nonpositive.

## Transfer to the actual Gaussian smoothing

Write u=log p. The derivative K of the scalar pin deficit in this coordinate is the convolution of log-Gamma densities with shapes 1, 3/2 (reflected), and 1/2. This follows from the physical pin variable T=U/V with independent unit-rate gamma variables U,V of shapes 3/2 and 1/2, and the exponential scalar pin. K is strictly totally positive through order three, including confluent rows up to a triple row. Indeed a log-Gamma translation kernel reduces by positive row/column factors to exp(A(x)B(y)) with A and B strictly increasing. Ordinary order-three determinants reduce to strict convexity of a power, and confluent determinants reduce to strict exponential convexity or a Vandermonde. Reflection is transpose, and continuous Cauchy-Binet propagates the strict property through convolution; the needed densities and derivatives are integrable.

The numerator and denominator of the full modal elasticity are K*m and K*(delta+F). For a level q below the unsmoothed maximum, a three-row kernel determinant evaluated at the two input switch locations and a variable y has exactly the opposite sign pattern to the input. Thus integration against the input is strictly negative; if the output had three zero conditions, counting derivative conditions up to multiplicity, the integral would instead vanish by the determinant's linearity. The same argument covers two distinct maxima or a vanishing second derivative at a unique maximum. The smoothed ratio is positive and tends to zero at both ends, so its unique maximum is ordinary and both slopes are strict outside it. Positive levels above the unsmoothed maximum cannot occur in the convolution. This is the same scalar kernel/integrating-factor transfer used for previous native modes.

## Distinction from the reverse Newton failure

The separate exact native Bernstein-adjacent-minor verifier gives signword '+-+++++++++++++++++--' for the consecutive reversed Newton differences, although every ordinary adjacent minor is positive. Neither this signword failure nor its disjoint compensation certificate is used in the regional proof. The one-peak conclusion comes from independent physical density/curvature/derivative signs and the true positive deficit.

## Replay

Use the frozen authentic slices directly:
    python ht-dn-j21-regional-fence.py j21-low.json j21-high.json

Regenerate both slices in the native recurrence, sequentially:
    node ht-dn-j21-native-residue-low.js 21 21 > regenerated-low.json
    node ht-dn-j21-native-residue-high.js 21 21 > regenerated-high.json
    cmp j21-low.json regenerated-low.json
    cmp j21-high.json regenerated-high.json
    python ht-dn-j21-regional-fence.py regenerated-low.json regenerated-high.json

Optional separate Newton signword check:
    python ht-dn-j21-sign-switch-verify.py j21-low.json j21-high.json
