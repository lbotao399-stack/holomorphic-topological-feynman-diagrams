# Actual Gaussian pin mode j=24 has precisely one ordinary elasticity peak

For the native mode j=24 the full Gaussian-smoothed pin elasticity strictly increases to one nondegenerate maximum and strictly decreases thereafter. This is for the original normalized single-mode pin law, not a result for mixtures or higher modes.

## Native residues and exact regional signs

The full ascending coefficients of the native covariance density rho are in j24-low.json (a0 through a25) and j24-high.json (a26 through a51 preceded by 26 explicit zero placeholders). The checker divides rho by (1-X)^26 exactly, checks the quotient g has degree 25, and cross-checks every degree-25 Bernstein coefficient using the tilted low-residue transform. The active mass, mixed mass and true deficit respectively are:
- 2505390747687/351843720888320;
- 2880005670833507/7327145487499264000;
- 12323689162437067/1831786371874816000.

At the fixed cutoff X0=1/64, every Bernstein coefficient of the density quotient on [0,1], the negative logarithmic curvature factor on [X0,1], and the radial derivative factor on [0,X0] is strictly positive. The coefficient counts are 26, 51 and 27. Their exact minima are 74417546961/43980465111040, 71993626844004324361773/967140655691703339764940800, and 409360027035551/73271454874992640. See physical-fence.log for the exact successful receipt.

Let y=-log X, m(y)=X rho(X), and F(y)=integral_0^y m(s) ds for y>=0, with both extended by zero below zero. Put delta=c_A-c_M>0. The signs give strict log-concavity of m up to y=log 64 and strictly negative m' after that. Thus m/(delta+F) increases and then decreases: it satisfies Q'=Q(h-Q) with h=(log m)'; the integrating factor for (h-Q) preserves the strictly negative sign of h' in the first region, while h-Q<0 in the second. Initially h diverges positively since m vanishes to order 26. This establishes the exact negative-positive-negative sign pattern of m-q(delta+F) for every positive level q below the unsmoothed maximum; above it the input is nonpositive.

## Transfer to the actual Gaussian smoothing

Write u=log p. The derivative K of the scalar pin deficit in this coordinate is the convolution of log-Gamma densities with shapes 1, 3/2 (reflected), and 1/2. This follows from the physical pin variable T=U/V with independent unit-rate gamma variables U,V of shapes 3/2 and 1/2, and the exponential scalar pin. K is strictly totally positive through order three, including confluent rows up to a triple row. Indeed a log-Gamma translation kernel reduces by positive row/column factors to exp(A(x)B(y)) with A and B strictly increasing. Ordinary order-three determinants reduce to strict convexity of a power, and confluent determinants reduce to strict exponential convexity or a Vandermonde. Reflection is transpose, and continuous Cauchy-Binet propagates the strict property through convolution; the needed densities and derivatives are integrable.

The numerator and denominator of the full modal elasticity are K*m and K*(delta+F). For a level q below the unsmoothed maximum, a three-row kernel determinant evaluated at the two input switch locations and a variable y has exactly the opposite sign pattern to the input. Thus integration against the input is strictly negative; if the output had three zero conditions, counting derivative conditions up to multiplicity, the integral would instead vanish by the determinant's linearity. The same argument covers two distinct maxima or a vanishing second derivative at a unique maximum. The smoothed ratio is positive and tends to zero at both ends, so its unique maximum is ordinary and both slopes are strict outside it. Positive levels above the unsmoothed maximum cannot occur in the convolution. No reversed-Newton sign assumption enters this physical proof.

## Exact accelerated native compiler

The shared module preserves the legacy multi-index rational weights and denominator. It replaces explicit shifted products by three exact integer segment tables. Both the cropped even and cropped odd lists belong to the -2s product, while the independent length-l odd list belongs to the +2s product. The P(0,1) terms (1,-2,1,6) over a common denominator 8 give an independent exact anchor. In addition, the parity-only check requires eight exact matches to the untouched routine, including high-order k=44 comparisons. Its authentic receipt, from the byte-identical shared kernel used at j=22, is parity.log. Native slices were run sequentially and matched the exact density/tilted-transform and strict physical-fence checks.

## Replay

Use the frozen authentic slices directly:
    python ht-dn-j24-regional-fence.py j24-low.json j24-high.json

Or independently reproduce parity and both native slices before checking the fences:
    timeout 5s node parity-only.js > independent-parity.log
    mkdir -p regenerated
    bash run-after-parity.sh independent-parity.log regenerated
    cmp j24-low.json regenerated/j24-low.json
    cmp j24-high.json regenerated/j24-high.json

The runner enforces one five-second ceiling per slice and one for the fence checker. A parity or runtime failure does not constitute a physical sign result.
