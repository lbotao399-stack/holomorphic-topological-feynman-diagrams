# The opposite large-ratio source sector: actual real roots below t∞

For the named separated middle matched source set b=b_original/a, t=b_original/c_original, and use the canonical real phase ξ. The original signed H has **at least one real zero** for every b≥7/5 and 0<t<t∞, where t∞ is the certified large-b limit of the upper constant crossing, t∞≈0.810301585824. Moreover, in the explicit finite box
b≥10,000,    15999/20000 ≤ t ≤ 16001/20000
(approximately 0.79995 to 0.80005), the original H has **exactly one simple real zero**. This complements the already certified zero-free finite sector near t=0.9. Neither statement assumes uniform Taylor approximations in large phase or classifies H globally in all t.

## Physical tail existence below the constant-crossing limit

The all-ratio constant classification proves C>0 on the stated range: for b from 7/5 through b_C this holds at every finite pin, and for b>b_C the upper crossing t_*(b) strictly decreases to t∞, so t<t∞ lies strictly on its positive side. For each fixed finite (b,t) the exact incomplete-gamma/Watson source expansion gives H(−s)∼C/s as s→+∞, in a positive normalization. This leading term follows from the complete-gamma saturation and cancellation of the nominal s^(-1/2) term since the first two signed endpoint weights have ratio (1,−2). Its first s derivative is asymptotic to −C/s² by the same differentiated endpoint expansion (used below for the reweighted derivative). For large positive s the exact top mark U3=−(1−t)x⁵(b−1)²(b+1)³/96 is the dominant nonvanishing corner weight, giving, in normalized arcsine units,
H(s) ∼ −(1−t)(b−1)² e^s s^(3/2)/(12√π).
Thus the opposite actual tail signs prove existence by continuity. These are fixed-pin endpoint asymptotics, so no joint Taylor series in b,s or t,s is invoked.

## Exact single root on the explicit finite box

Here b exceeds the sharp decreasing-density threshold, while t<t∞ ensures C>0. The exact interior pushed density decreases from positive C to its negative endpoint divergence and has exactly one sign change u*. After multiplication of the distribution by (1−u)² the density is ordinary integrable. For G=e^(−ξ)H the transform identity for G'' implies that e^((1−u*)ξ)G'' has strictly negative derivative: its derivative integral has factor (u−u*)ρ(u)<0. Opposite sign regions exposed at opposite phase tails force exactly one simple + to − inflection of G. Consequently G' first strictly increases and then strictly decreases. The negative-phase tail above implies G begins at +∞ as ξ→−∞, and G' is strictly negative there since G'=e^(-ξ)(H'−H) and H' is one inverse power smaller than H.

Use the same exact finite rectangle evaluator as the opposite t=0.9 case, with z=1/b∈[0,10^(-4)] and the present t box. For F a positive ξ-independent normalization of H (the prior normalization divided by b²√L(0)), the rational certificate gives
F'(0)−F(0)>0.0015,
F'(2)−F(2)<−0.069,
F(2)−2[F'(2)−F(2)]<−0.0055.
Hence G_F has exactly one local minimum followed by one local maximum, the latter at ξ_m∈(0,2). The interval [ξ_m,2] lies in the concave portion after the unique inflection, so the right tangent at 2 is an upper bound there. Its greatest value on [0,2] is e^-2{F(2)−2[F'(2)−F(2)]}<0. Thus the maximum is negative. Starting at +∞ and decreasing to its (also negative) minimum, G_F crosses exactly once and strictly before the minimum. There can be no further zero, since the subsequent maximum is negative and the remaining branch decreases. The root is simple.

The three finite-box bounds, approximately [0.0015552,0.0037216], [−0.0843238,−0.0699979], [−0.0414740,−0.0055237], come from exact rational interval evaluation of the actual rectangle, not a large-b model: binomial expansion through degree 80 at q<3/4, exponential expansion through degree 37 at ξ≤2, both with outward tail bounds, and exact arcsine and t moments. Only this stated narrow box below t∞ is certified for uniqueness.
