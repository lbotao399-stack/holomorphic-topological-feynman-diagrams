# An all-finite-scale two-parameter physical N7 leading-log family

Use N7,k=3 in the odd antipodal boundary-origin one-height tree: exposed +i is direct and exposed −i is subdivided. The moving height pin remains at holomorphic zero. For parameters x>0 and 2≤R≤4, put the four inactive pins at z(t)=(1+it)/√(1+t²) with actual slopes
−x (direct, shape 3/2), −Rx (subdivided, shape 1/2),
2x and (R+1)x (both subdivided, shape 1/2).
All are distinct at every finite x>0, their real parts are positive, the origin lies on the hull boundary, and the direct chord from +i to z(−x) is nonzero. This family contains the sharper dual-optimal isolated point x=2,R=3 from [exact sharp witness](N7_LEADING_LOG.md), but its proof below is an all-scale angular bound, not an assertion that every point is a quadrature optimizer. It is different from the former nearby-slope-displacement η family (whose four inactive slopes had a different sign/shape allocation).

## Exact balance and strict cubic margin at all x

The common weighted first magnitude is m=(R+3)x/2, and the negative total shape is n=2, so K₁=0 exactly. Write N=m/n=(R+3)x/4 for the negative mean magnitude. Relative to N, the two positive slopes are 2(1−z) and 2(1+z), where z=(R−1)/(R+3)∈[1/5,3/7]. Put s=z². Their positive moment ratios of [finite moment lower bound](FINITE_MOMENT_LOWER.md) are exactly
r=S_(2,+)/(mN)=2(1+s),   q=S_(3,+)/(mN²)=4(1+3s).
Thus its signed finite cubic comparison uses
Λ = r+1−2(√q−1) = 5+2s−4√(1+3s),
5−q+2nΛ = 21−4s−16√(1+3s).
Both are decreasing on 0≤s≤9/49. Using √19<22/5 at the upper endpoint gives the exact uniform lower margins
Λ>83/245,     5−q+2nΛ>37/245.
Consequently the actual finite raw cubic obeys
(3)_3 K₃ ≥ 5 S_u + m N²(5−q+4Λ) > 15,
using S_u≥3 (total inactive shape A=3). In particular K₃>1/4 for every x,R in the stated family, without Taylor expansion in either x or the separation parameter. κ₃ has the same sign because its normalization differs by a positive beta moment.

## Exact leading coefficient and physical factors

Here β=(A+1)/2=2 and the first odd radial coefficient κ₁ vanishes by balance. The analytic density contributions' divergent half-powers cancel, as in the explicit N7 lower-primitive/Vandermonde argument of ht_odd_antipodal_exterior_same_node_range_physical_sharp.md (it depends only on the degree in the Wick index, not the particular pin positions). The strictly positive κ₃ next enters the exact logarithmic resonance b=β+3/2=7/2=k+1/2. As in that argument, ε^p∂_ε^p sends every differentiated channel's leading log to bounded terms, while the p=0 channel retains −(15/8)B_rad κ₃; there is no remaining preceding pole.

The radial density coefficient for this actual family is explicitly
B_rad=π³/32 · [(1+4x²)(1+(R+1)²x²)(1+x²)^3(1+R²x²)]^(1/4)>0.
The normalized κ₃ is K₃ E[v^(3/2)] with v∼Beta(3/2,1/2), E[v^(3/2)]=32/(15π). Thus on the chosen real normalization after removing the nonzero local auxiliary square-root phase,
√σ C₇(σ) = −(4/π) B_rad K₃ log(1+σ)+O(1).
The coefficient is strictly less than −B_rad/π at every member. This fixes the sign of the entire real scalar multiplying the fixed orientation and chord factor, rather than just one diagram or the top raw moment. In the unstripped complex channel the direct chord is −1/√(1+x²)−i(1+x/√(1+x²)) in the stated conjugate-order convention (hence a fixed quadrant), and the physical ℓ=−σ and auxiliary sheet factor are nonzero at σ=−1. No literal real sign is assigned to the complex amplitude before specifying those factors. For every distinct finite member the restored physical cut retains a leading logarithm. Neither the x→0 nor x→∞ degenerate endpoint is asserted to be an additional physical member, and no priority or differential-rank claim is made.
