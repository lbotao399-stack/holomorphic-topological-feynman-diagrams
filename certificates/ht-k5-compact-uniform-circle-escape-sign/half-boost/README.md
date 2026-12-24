# Strict negative interior half-boost angular mean

At the same exact fixed true shape and k=1 as in the [two-angle reduction](../KAK_DOUBLE_PARSEVAL.md) and [axial certificate](../AXIAL_COEFFICIENT_RESULT.md), the actual signed angular mean is strictly negative at tau=1/2. The exact 96-bit directed interval, with the common positive folded constants omitted, is
`[-1594091094172257245298485, -1405886762984145733371203] / 2^96`
before the true phase, and
`[-239862348681409058, -211543306516359465] / 2^96`
including the fixed positive true phase. See the [directed receipt](MAIN.log) and [analytic alias bound](EXACT_ALIAS_DESIGN.md). The beta intervals are inherited from the exact earlier replay; their true-side phase is separately recomputed. The GMP backend uses integer truncating division corrected to mathematical floor and integer floor square root, so all interval steps remain outward.

Replay with `g++ -O2 -std=c++17 fixed_half_boost_k1.cpp -lgmpxx -lgmp -o check`, then `./check --smoke` and `./check`. The smoke is a geometry/alias/phase guard, not a sign test.

## Explicit interior radial window

For tau in [49/100,51/100] the placed disk radius is less than .92. Normalized anchor Poisson factors satisfy P_i < 12 and P_i P_j <= 1/2 for distinct anchors, from the chord identity under the disk automorphism. If the largest factor at a site is M>1, a row product there is at most 2^(-(d-p)) M^(2p-d), with total exponent d and exponent p at M. For the mark d=3 and p<=3/2, this is at most one. At an unmarked site d=7/2 and p<=2, it is at most sqrt(3/2)<5/4. The same or better bounds hold if M<=1. An absolute row product is therefore <=25/16.

The hyperbolic gradient of log P has norm one. Along the boost its absolute tau derivative is bounded by 2(1+.751^2)/[(1-.51^2)(1-.751^2)]<10. Every row has total exponent ten, and the absolute signed weights sum to six before multiplying betas of magnitude less than one. Thus the prephase mean has absolute derivative at most 1875/2 on this band. The exact midpoint upper bound is less than -17/10^6, so throughout |tau-1/2|<=9/500000000 it stays below -1/8000000. The true phase leaves the sign unchanged.

This gives a strictly negative genuine radial band at this fixed shape, separate from both endpoint neighborhoods. No use is made of an interpolation across the intervening regions, and the full Haar placement or K5 sign is not certified.
