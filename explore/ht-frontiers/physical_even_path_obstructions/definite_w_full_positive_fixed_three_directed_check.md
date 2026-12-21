# Rigorous all-positive W value at original X=Y=Z=1

This is not the compact W interval [0.9,1.1]. It varies W over (0,∞), and the five additional/return widths already over their whole independent positive ranges; it holds the other three original raw active widths at 1. The identical common nonzero phase/geometric factor is stripped. It is also not the three-old-axis-integrated moving-W primitive.

Exact directed result, interval numerator divided by 2^260:

- Lower: -115241585666998215158196880228512928764623024390676692379899542544
- Upper: -115241585666998215158196880228512928764623024390676692379899542530
- Approximate center only: -6.220285989853454e-14

The direct original signed sampler produces integer multiples of P* at W=0,…,13, then exact finite-difference interpolation yields the 14 monomial coefficients; W=14 independent check. The positive J_n series is integrated with 40 terms retained (k=0,…,39); the first omitted term uses coefficient ratio upper by (46/40)λ, subsequent ratios bounded by (47/41)λ. All arithmetic including sqrt(a0) and denominator is outward at exact binary scale 2^260; rational prefactors are first formed as exact integer ratios to avoid artificial underflow. This validates actual finite-signed normalization, not merely a Gaussian fixture.

Original Gram anchor (a0,a1,d0,d1,h)=(24220606600200017,20212644718299039,96465639277031,80442701388069,38140137026994); raw polynomial scaled by 167088454670229700608000. Runs as standalone Node JavaScript (BigInt only), expected ~3–5 seconds.


Run `node definite_w_full_positive_fixed_three_directed_check.cjs` for the complete directed signed-source replay. An independent run returned both exact endpoints, and the same source normalization was independently checked against the literal cycle Gram.
