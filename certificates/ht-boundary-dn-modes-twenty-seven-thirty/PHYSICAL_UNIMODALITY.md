# Every actual Gaussian pin mode j=27,28,29,30 has one ordinary elasticity peak

For each listed native mode individually, the physical Gaussian-smoothed pin elasticity is strictly increasing up to one nondegenerate maximum and strictly decreasing after it. The exact common fence cutoff is X0=1/64. This is not a result for mixed modes or for any j>30.

## Authentic data and strict exact signs

Every mode directory j27/ through j30/ contains both signed exact native residue slices and the original per-mode receipt. The low slice contains a0 through a(j+1), the high slice contains a(j+2) through a(2j+3) after j+2 exact zero placeholders. The checker independently compares the customary degree-(j+1) Bernstein coefficients after exact division rho/(1-X)^(j+2) with the tilted low-residue transform. It separately integrates the native mixed mass and computes the native active mass by normalized Beta moments.

At X0=1/64 all exact Bernstein coefficients in the density quotient on [0,1], negative logarithmic curvature factor on [X0,1], and radial derivative factor on [0,X0] are strictly positive. The respective counts and true positive deficits are:
- j=27: 29, 57, 30; 1883826545778206257/329438312742151782400.
- j=28: 30, 59, 31; 497484735116542461/91504700178867159040.
- j=29: 31, 61, 32; 16783844403109646377/3241691011781283020800.
- j=30: 32, 63, 33; 565226891635412752979/114459164673606250659840.

The per-mode receipts give the exact minimum of every Bernstein row, exact active/mixed masses, SHA-256 for both residue slices, and strict PASS. All four appeared in the authentic authorized-block.log in sequential order. The byte-identical three-table compiler is algebraically equivalent to the original exact recurrence term by term; cropping and segment endpoints are proved in the preserved prefreeze README. The witnessed eight-point parity check and explicit P(0,1)=3/4 anchor are in parity.log. Each mode's runner independently authenticates that receipt and the exact shared module before generating residues.

Let y=-log X, m(y)=X rho(X), and F(y)=integral_0^y m(s) ds for y>=0, with both extended by zero below zero. Put delta=c_A-c_M>0. The signs give strict log-concavity of m up to y=log 64 and strictly negative m' after that. Thus m/(delta+F) increases and then decreases: it satisfies Q'=Q(h-Q) with h=(log m)'; the integrating factor for (h-Q) preserves the strictly negative sign of h' in the first region, while h-Q<0 in the second. Initially h diverges positively since m vanishes to order j+2. This establishes the exact negative-positive-negative sign pattern of m-q(delta+F) for every positive level q below the unsmoothed maximum; above it the input is nonpositive.

## Transfer to the actual Gaussian smoothing

Write u=log p. The derivative K of the scalar pin deficit in this coordinate is the convolution of log-Gamma densities with shapes 1, 3/2 (reflected), and 1/2. This follows from the physical pin variable T=U/V with independent unit-rate gamma variables U,V of shapes 3/2 and 1/2, and the exponential scalar pin. K is strictly totally positive through order three, including confluent rows up to a triple row. Indeed a log-Gamma translation kernel reduces by positive row/column factors to exp(A(x)B(y)) with A and B strictly increasing. Ordinary order-three determinants reduce to strict convexity of a power, and confluent determinants reduce to strict exponential convexity or a Vandermonde. Reflection is transpose, and continuous Cauchy-Binet propagates the strict property through convolution; the needed densities and derivatives are integrable.

The numerator and denominator of the full modal elasticity are K*m and K*(delta+F). For a level q below the unsmoothed maximum, a three-row kernel determinant evaluated at the two input switch locations and a variable y has exactly the opposite sign pattern to the input. Thus integration against the input is strictly negative; if the output had three zero conditions, counting derivative conditions up to multiplicity, the integral would instead vanish by the determinant's linearity. The same argument covers two distinct maxima or a vanishing second derivative at a unique maximum. The smoothed ratio is positive and tends to zero at both ends, so its unique maximum is ordinary and both slopes are strict outside it. Positive levels above the unsmoothed maximum cannot occur in the convolution. No reversed-Newton sign assumption enters this physical proof.

## Independent replay

One can check all four modes directly on the bundled authentic residues:
    for j in 27 28 29 30; do
        python "ht-dn-j${j}-regional-fence.py" "j${j}/j${j}-low.json" "j${j}/j${j}-high.json"
    done

Or regenerate both native slices for all four modes in one sequential block and compare exact bytes:
    mkdir replay-output
    bash run-block-once.sh replay-output
    for j in 27 28 29 30; do
        cmp "j${j}/j${j}-low.json" "replay-output/j${j}/j${j}-low.json"
        cmp "j${j}/j${j}-high.json" "replay-output/j${j}/j${j}-high.json"
    done

The preserved SHA256SUMS is the original immutable prefreeze input manifest and serves as runner preflight. PORTABLE-SHA256SUMS additionally authenticates the successful receipts, theorem, and exact signed native residue data. The exact parity-only script can optionally compare the common compiler to the original legacy routine independently: `timeout 5s node parity-only.js`.
