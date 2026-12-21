# An explicit away-from-collision finite-pin sector with no real H zeros

In the actual separated middle matched source with b=b_original/a and t=b_original/c_original, for **every b≥10,000 and 8999/10,000≤t≤9001/10,000**, the original signed source profile H(ξ) is strictly negative for every real ξ. This is a finite-pin, all-real-phase statement away from collision; it is not inferred from a numerical b→∞ limit. No larger t or smaller b sector is asserted.

Since b exceeds the sharp density threshold, the pushed density is strictly decreasing. The same exact box certificate verifies B<0 and A+(61/100)B>0 after multiplying each by b^-3, where A,B are the known polynomials in the finite-part constant. Since m<61/100 throughout b≥3/2, A+B m>0, and C<0. Therefore the regularized identity G''(ξ)=e^(-ξ)∫₀¹ e^(ξu)(1−u)²ρ(u)du gives strict G''<0, with G=e^(-ξ)H; the only endpoint singularity was removed by the squared factor and was separately audited. It suffices to prove that this strictly concave source reweighting has a negative maximum.

For a positive source-independent multiple F of the actual H normalization, the replay certifies simultaneously throughout the finite two-parameter box
F'(0)−F(0) > 23/10000,
F'(2)−F(2) < −15/1000,
F(0)+2[F'(0)−F(0)] < −2/1000.
Indeed F is the existing phase-integral normalization after additionally dividing by b² and √L(0)>0. For G_F=e^(-ξ)F the first two inequalities put its unique stationary maximum in (0,2), by strict concavity. The third inequality bounds that maximum from above by the tangent from 0, whose largest value on [0,2] is its value at 2. Thus G_F and F are strictly negative everywhere, which proves the assertion for H.

## Exact finite box rather than a numerical limiting model

Use z=1/b∈[0,1/10000] and q=(1+z)t/(1+t). After extracting √L(0), the actual normalized amplitudes under the arcsine x integral have the form
∑_(j=0)^3 Q_j(x;z,t)(1−qx)^(1/2−p_j) ξ^j ∫₀¹ v^j e^(ξxv)dv,
with p=(2,2,1,0). The replay builds the polynomial Q_j in x exactly from the finite rectangular V_j and includes (1−t)b^-2 [2/(1+b)]^j; the coefficients are rational in the **finite parameters** z,t, regular across the box. It encloses all of them by nested rational interval Horner arithmetic. Thus the proof remains valid not only at z=0 but on the entire indicated interval.

To evaluate the source and its first derivative at ξ=0,2, expand the fractional power through degree 80 by its binomial recurrence. Since q<3/4, later successive coefficient magnitudes have ratio <4/5, giving a bound of five times the first omitted coefficient. Expand the exponential through degree 37; with ξ≤2 its geometric tail times the uniform bound ≤8 on the binomial factor is bounded by 16 times the first omitted exponential term. The exact x and v moments are binom(2n,n)/4^n and 1/(n+1), respectively. Multiplication by x and v for the derivative obeys the same tail bounds. All arithmetic rounds outward on a fixed rational grid; no decimal quadrature or continued finite-pin extrapolation is used. The three certified intervals are approximately [0.0023933,0.0069206], [−0.0434148,−0.0150770], [−0.0135351,−0.0020049] respectively, with exact comparisons to the displayed rational thresholds.
