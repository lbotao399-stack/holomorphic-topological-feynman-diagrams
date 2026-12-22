# All finite right-source no-go through r=.531

The exact direct finite aperture proof extends through r=.531: every finite placement is strictly negative in the added interval [.528,.531]. Combining with the prior full no-positive .528 theorem yields finite positivity infimum in [.531,.531572831) using the separately verified positive witness and strict continuity at its fixed placement. No boost scan, no claim of uniqueness or monotonicity of the radial onset, no Haar computation. The new result uses the existing strict generic quadratic at r≤.531 but requires independent exact finite score derivatives and boundary guards.

This checklist replaces the scalar bounds in the published .528 finite proof; geometry and score polynomial definitions are identical. The direct strip argument actually runs for [.52,.531], with T_max=.8285, k∈(.9495,.953), lower residual t=Tz>.681, and s-boundary guards below.

## Improved core |λ|≤3, and exact marked-weight boundary split

For q≥0 in the tip-ratio expression D(p)−16D(q), p−16q≤1 gives immediate strict negativity at T≤.8285,z≤5/6. For q<0 write x=−q≥0, and use p≤2−√3 x by p+√3 x≤2√(p²+x²)=2. Then completing the square in x bounds the difference by
    −15+16T²+4Tz + z²[(16−1.732)²/17−15T²].
This increases in T and z on the entire stated core (1.732²<3 and the bracket is positive at T_max). Upper evaluation at T_max,5/6 is strictly negative. Apex comparisons and universal 2:1 lemma apply unchanged. Ties and wrong median order excluded by existing exact cone lemmas; away lowest weight >.67, toward lowest >.392, thus sum>1.062 and still supports that cone. For larger shear t>.681 gives p<.28 in the away-far/toward-median chamber and g<.5. Normalize W_apex=1.

The low-gap s≤.39 score upper uses W_M>.392 and W_F<1.0. The latter follows at fixed σ<.424 by taking maximum A at t=.681; x<.13 at that endpoint as in the old local comparison. For s≥.595 in the same chamber, σ≥.595 forces x>.095 even at T_max by the exact monotone corner. Write u=1/√(1+x²), so u>.96, and note D(−u) decreases in z (derivative 2T(Tz−u)<0). Thus W_M≥k√(1−T/√(1+x²))>.396, a stronger bound in this high-gap subcase despite larger T. The previous local far weight <1.0144 up to s=.605 and global <1.058, or lower >.8 when far score is negative, retain the exact upper boundary sign. All boundary polynomials are explicitly rechecked in the driver. The residual chamber remains .39<s<.595 and .39<σ<.65.

## Aperture interior, comparative exact guards

Use fixed-σ slope chart and β-free notation from earlier proof, and y=b². Group the bounds by σ:
- .39–.48: y<.18, rho<2.55, same low score and geometry derivative guards.
- .48–.52: y<.174, rho<2.52, central adjusted loss derivative >.012 a_m, negative numerator derivative.
- .52–.55: y<.172, rho<2.53; updated score guard gives N_y<−.038, F_y<.229, M_y>.158, D_y>−.03 a_m with positive D. Therefore actual normalized score derivative N_y−kD_y<0 as k a_m<1, not an inference from generic sign.
- .55–.65: y<.169, rho<2.54, x>.088 still gives mu>1.03; updated loss derivative >.02 a_m and negative numerator derivative. Marker score envelope includes possible negative far score as b→0.
For the other three strips the independently certified N_y<0 and D_y>0 likewise give strict negative derivative of the actual score normalization N−kD. Fixed σ continuation to y=0 keeps the required enlarged score ranges. The generic right Δ>0 theorem through .531 means the exact normalized limit at b=0 is strictly negative; this is the only use made of the generic bound. Core, order restriction, bounds and monotonicity together prove finite negativity at every placement in the new radius strip.

## Replay

Run `python 20-standalone-0531-guards.py`, followed by `node 18-generic-comparator.cjs`. The former checks all changed rational bounds, including the finite-aperture derivative comparison; the latter is the inherited exact zero-aperture comparator. Use the analytic foundations and common coefficient Bernstein bounds of the [base certificate](README.md). The new direct strip is strictly negative throughout `[.528,.531]`; the cumulative no-positive result for smaller radii uses the existing proof. A separate [finite positive placement](../k5_positive_placement_negative_haar/README.md) bounds the infimum above. The interval is not a claim that positivity is monotone in radius.
