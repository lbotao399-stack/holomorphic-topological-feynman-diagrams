# A two-incomplete-master density certificate down to b=7/5 on 2/5≤t≤3/5

For the same genuine corrected finite rectangular pushed curvature density, on 7/5≤b≤36/25 and 2/5≤t≤3/5 the density has exactly one sign change. This uses the separately exact C>0 theorem on that physical box. This statement is only about the pushed curvature distribution, not an actual full-phase root count. Together with the independent high-pin Z≥0 packet, it proves the one-change condition on the whole b slab for 2/5≤t<1. The lower 0<t<2/5 strip is separate.

## Exact cohomological reduction of the incomplete density integral

For actual pushforward A,B,L and P=x(1−x)L, write Y=√P on the positive interval. Thus rho(u)=∫_u^1 A(x)/Y(x) dx + B(u)/Y(u). An independent rational reduction gives

`A(x)=W_0+W_1x+P(x) U′(x)+P′(x) U(x)/2.`

The only denominator factors of U in x are at x=0 or the zero of L strictly to the right of 1. The replay eliminates them using the rational principal parts of 1/(x−a), then reduces higher polynomial powers by the leading term of the same De Rham operator. It verifies the final identity exactly from the original contact jet. Since (Y U)′=(P U′+P′U/2)/Y and Y(1)U(1)=0, the exact incomplete density becomes

`rho(u)=W_0 I_0(u,c)+W_1 I_1(u,c)+[B(u)−P(u)U(u)]/Y(u),`
`I_j(u,c)=∫_u^1 x^j dx/√[x(1−x)(1+c(1−x))],   c=(b+1)t/(b−t).`

This is not a substitution of the complete-period endpoint C for the incomplete physical density.

## Rational interval masters and signed local maxima

Under x=1−(1−u)v², the I_j integral has prefactor 2√(1−u), smooth numerator (1−(1−u)v²)^(j−1/2), and factor (1+c(1−u)v²)^(−1/2). Put W=1−u and center the second binomial at 1+cW/2. Its relative argument is q(v²−1/2), q=cW/(1+cW/2), with absolute size at most r=q/2<1. The first binomial has argument Wv², of magnitude at most W<1. The exact rational truncations through degree 64 in both binomial arguments have respective uniform remainder bounds e_1=W^65/(1−W), e_2=r^65/(1−r). Their product error is at most e_1/(1−r)+e_2/(1−W), also after multiplying by the exact [0,1] factor 1−Wv² for j=1. Coefficient integration uses exact ∫₀¹v^(2k)dv=1/(2k+1), and the common square-root scale is enclosed by outward integer square roots.

In each rational b,t tile, bound W_0,W_1 from above by common-degree Bernstein ratios, so the incomplete integrand is bounded by an affine numerator f(x) divided by Y. Split once at its exact affine root, if any. On its positive segment the integral is bounded above by the smallest allowed c; on its negative segment use the largest allowed c. This retains the affine cancellation instead of separately maximizing both master terms. The resulting signed-integral upper bound as a function of u is monotone on each side of the affine root; thus a maximum over a candidate u interval occurs only at an interval endpoint or at that root. Add a direct rational Bernstein/square-root bound for (B−P U)/Y.

For exact shape, use the independent derivation that rho′ has the opposite sign to Z. When Z is pointwise nonnegative in x, its nonidentity gives strict decrease. On other tiles select fixed U,V with Z>0 outside [U,V]. Exact Bernstein sign enclosures exclude stationary points within all subintervals of [U,V] whose Z range avoids zero. It then suffices to bound rho at U,V and on the remaining stationary-point candidate subintervals: a continuous differentiable function can attain any nonnegative maximum only at a boundary or a stationary point. Every tested maximum upper bound is strictly negative. The density is strictly decreasing before U, starts positive at C, and remains negative after U; hence exactly one sign change.

## Explicit checked range and replay

The four b intervals of width .01 and eight t intervals of width .025 cover [1.40,1.44]×[.40,.60] exactly. Twenty-one boxes have direct Z≥0; the eleven remaining boxes use the fixed rational anchor table in the replay and the weighted incomplete-master test. Among the latter the smallest absolute certified negative margin exceeds .00279662. The complete 32-box exact run exited 0. This transfer is corrective and reproducible: no floating-point sign or approximate extremum is a proof input in the fixed-table replay. A coarser signed-rise estimator was inconclusive on portions of this strip; the incomplete master and stationary candidate localization close them without a many-box refinement.

Standalone: `ht_mixed_four_terminal_density_bridge_b140_incomplete_master_middle_replay.md`. Prior exact high-pin predecessor: `ht_mixed_four_terminal_density_bridge_b140_high_pin_replay.md`. Below t=2/5 await separate author-verified exact coverage before asserting all pins.
