# An exact positive patch against the known negative wheel patch

Use the actual six-coordinate fused wheel specified in ht-contact-H2-wheel-parallel-rate-fusion-and-six-shape-algebraic-reduction-2026-12-21.md. Pin the effective short (1,4) rate to 1. Set fused bare rate (1,2) to 64 and all other retained rates to 1. The middle bare rate r=(2,3) is integrated exactly. The deleted Laplacian has determinant T=840, middle resistance a=239/280. The independent polynomial replay ht-contact-H2-wheel-positive-shape-patch-replay-2026-12-21.py rebuilds the physical orientation and gives middle numerator signs (-,-,-,-,+,+,+) in increasing degree. After the exact one-dimensional beta integration the stripped scalar is

    J_plus=308710615550291 sqrt(16730)/49551694943969676492314280
          > 8*10^(-10),

where sqrt(16730)>129 suffices. This expression omits only the positive fused-rate factor and the positive base Gaussian determinant and chart weights. It is opposite in sign to the exact beta-integrated density at the all-one shape. In particular, an all-positive or all-negative unsigned chart integrand is impossible for the explicit Wick/Beta representation, and the middle-rate integration itself can reverse the sign of the low-middle-rate sector.

## Explicit positive box

Let the six free rates vary by at most delta=10^(-55) from the positive center above, using absolute (not relative) units. We certify positivity of the same stripped scalar J(λ), without any unknown derivative estimate:

1. Since the four spoke rates are >=1−delta, the reduced S_0 remains >=(1−delta)I. Each edge vector has squared norm <=2, so by the inverse difference formula ||G−G_+|| <= 28 delta, with ||G|| <=2 and ||G_+|| <=1. Thus |a−a_+| <=56 delta. Throughout this cube a>1/2.
2. The coefficient matrices of the affine covariance numerator are G and B=aG−Gvv^T G. Their norms are bounded by 2 and 16, and their variations by 28 delta and 336 delta: apply the product difference formula, using ||v||²<=2. Any numerator Wick pair uses two retained positions or the prescribed incidences p,q, each of norm <=sqrt(2); dropping the harmless factor 1/2 for top slots, its coefficient l1 norm is <=64 and its coefficient l1 variation <=1344 delta. This also bounds the terms with the mandatory middle incidence and hence the exact polynomial of degree at most 6.
3. The original cofactor coefficient l1 norm is <10^9 by the primitive counting from the negative-cube proof; the cubic source contributes one monomial and the two angular factors use the fixed differences as linear Wick slots. There are fewer than 14! pairing choices. Multiplying seven pair bounds, and telescoping their variation, gives ||W||_1<10^34 and ||W−W_+||_1<10^37 delta.
4. The beta coefficients are B(m+5/2,7−m)<=1 for m=0,...,6. The other multiplier a^(−m−5/2) is bounded by 2^9=512, and its variation from the center by (17/2)2^(19/2)·56 delta <10^6 delta. Consequently |J(λ)−J_plus| <= 512·10^37 delta + 10^6·10^34 delta <10^41 delta=10^(−14). Restoring the positive mass, fusion and chart factors preserves this sign.

The entire explicit cube therefore contributes strictly positively in this chart. This and the all-one negative shape (whose middle-rate ray has strict same-sign coefficients) prove the complete reduced six-dimensional density is genuinely signed. They do not decide its signed total; an exact change of variables or pairing still could turn the summed period into an unsigned integral. These results concern only the fixed exterior source and scalar attachments, not arbitrary marks or all wheel tensors.
