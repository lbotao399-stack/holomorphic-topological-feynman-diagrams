# Two genuine real zeros of H in a separated low-ratio open sector

There exists a pin neighborhood with b/a close to 6/5 and t=b/c>0 sufficiently small, in which the original signed matched source H has **exactly two simple real zeros**. This is an actual finite separated pin sector (t=0 is used only as an analytic limit for rigorous strict signs), and is distinct from the single/zero-root upper-ratio examples. No global two-root claim is made for low ratios.

## Strictly negative pushed density, despite nonmonotone derivative

Take first the analytic t=0 cusp at b=6/5. In the same stripped positive normalization as the general pushed-density notes, Y²=x(1−x), and
ρ(u)=∫_u^1 (a0/x+d x)dx/Y+B(u)/Y,
a0=b²/3, d=(b+1)²(5b−7)/[32(b−1)]<0.
The polynomial B comes from the actual j≤3 rectangular weight and density primitive, not an ansatz. The exact elementary first integral is 2√[(1−u)/u]. The other integral is arccos√u+√[u(1−u)], so multiplying it by Y bounds it below by 2u(1−u), using arcsin√(1−u)≥√(1−u) and √u≥u. Because d<0 this gives an upper bound:
ρ(u) Y ≤ 2 a0(1−u)+B(u)+2d u(1−u).
After multiplying this right-hand side by (1−u)²/u, its exact polynomial at b=6/5 is
(3630u³−10210u²+9544u−2967)/1200.
On sixteen consecutive equal subintervals of [0,1], the largest of all its rational Bernstein coefficients is −157/204800. Thus ρ<0 over the full open interval even though the density derivative is not required to be negative.

This strict sign persists uniformly for b near 6/5 and 0<t sufficiently small. At u=0 the finite endpoint value is C=πd/2<0 at the cusp, and remains negative by continuity of the finite part (equivalently integrate the exact derivative from an interior point, using its uniform integrable O(u^-1/2) bound near zero). Near u=1 the leading density is negative of order (1−u)^(-5/2), from the nonzero negative third-mark weight at t=0 and nearby parameters; its coefficient remains bounded away from zero locally and the remaining terms are lower order uniformly. On the compact interval between the two endpoint neighborhoods, continuity of the exact density formula transfers strict negativity. This proves all-phase strict concavity of G=e^(-ξ)H for the actual finite pins: G'' is the transform of the ordinary strictly negative weighted density (1−u)^2ρ, with the tested endpoint distribution identity.

## Positive H value and two crossings

In the normalized arcsine source units with U_j=(1−t)V_j, at b=6/5,t=0 the exact certificate gives H(8)>190 (its evaluated value is about 197.107). Here L=1 and all four marked weights multiplied by [2/(1+b)]^j are rational polynomials in x. Expand exp(8xv) through degree 80, then integrate exact arcsine x moments and v moments 1/(n+j+1); the omitted exponential tail in each summand is at most twice the first omitted term times the absolute coefficient, since 8/82<1/2. The complete rational error bound is below 1.2×10^(-46) in these units. Therefore the strictly positive H value persists for the same sufficiently small finite pin neighborhood (shrink it if necessary).

The negative phase tail is C/s<0 since C<0, and the positive phase tail is negative by the exact finite top j=3 corner (1−t>0). Thus G is negative at both tails and positive at ξ=8. Strict G''<0 implies exactly two real roots, distinct and simple: one on either side of its positive maximum, with opposite nonzero derivatives. This is a finite-pin persistence proof; no numerical bounds on the neighborhood radius are claimed.

## Independent broad bound, above the monotonicity threshold

For every b≥b_sh (the previously exact sharp all-separated monotonicity threshold) and finite t with C≤0, the pushed density is strictly negative since it starts at C and strictly decreases. Therefore G''<0 globally, and H has at most two real zeros **counting multiplicity**: Rolle's theorem with multiplicities excludes three, and a stationary zero can only have exactly double multiplicity since G''<0 there. In fact this applies to the entire upper C≤0 range b>b_C,t≥t_*(b). For C>0 in the monotone-density range the single simple G'' crossing instead gives at most three total multiplicities, not a two-root cap. The low-ratio two-root construction above requires its separate sign proof rather than extrapolation of the monotonicity threshold.
