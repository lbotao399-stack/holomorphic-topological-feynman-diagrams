# Whole positive ray at unit surviving shape: exact full-fibre negativity

For the same unfiltered signed Q/8 physical exterior wheel, F(1,b)<0 for every b>0, and by exchange F(a,1)<0 for every a>0. This is a whole shape ray, not pointwise negativity of the unresolved split density and not a full plane or full period sign.

The verified coverage is:
- 0<b≤1/380: finite weak-endpoint guard F(1,b)<−9/1000.
- 21/8171≤b≤1/127: new 27 exact dyadic shape bands, 5169 split refinements. 21/8171<1/380 supplies overlap.
- 1/127≤b≤1/63: 16 exact bands, 1520 refinements, standalone source-cold EXIT0.
- 1/63≤b≤1/31: prior 17 bands, 982 refinements.
- 1/31≤b≤1/3: prior 26 bands, 865 refinements.
- 1/3≤b≤15: prior 17 exact bands, 503 refinements.
- 15≤b≤127: new independent upper bridge, eight exact dyadic shape bands and 650 refinements.
- b≥100: the [already public all-survivor strong half-plane](ht-contact-H2-wheel-complete-split-all-survivors-strong-halfplane-100-2026-12-21.md), overlapping the preceding endpoint.

All finite bands and the weak guard are independently cold-replayed from the signed source; the seven standalone files are listed below. The new upper bridge eliminates any dependence on the older b≥12 belt. It applies the identical directed Bernstein method, passing t=j/128 for j=120 through 125 and both depth-8 children of t∈[126/128,127/128]. Exact Q-cache exit zero; the independent standalone regenerates Q and hard asserts exact coverage, all signs, and 650 refinements.

## Weak endpoint

By exchange use survivor b=1 while weak a decreases to zero. The source has 188 leading bulk and 290 oriented leading layers, with all other unsigned terms carrying at least sqrt(a). The exact leading coefficient at b=1 has a directed upper strictly less than −239/1000. Each angular ratio to the zero-a value lies between (1+a)^(−13/2) and (1+2a)^k(1+a)^l, directly from the positive Euler integrals. For bulk errors, on inverse powers use the shift inequality min(1,U a/y)+min(1,U a/z); each residual integral is bounded by splitting at the shift and using the worst y or z exponent −1/2. Positive powers are bounded in the upward direction by the Hölder inequality at exponent 1/2 and the usual first-derivative bound for powers ≥1. For a leading corner put y=axY, z=axZ. Its scaled kernel (Y+Z+YZ)^(−13/2) has exact beta moments. The omitted tails Y,Z≥1/(2ax) and retained first companion errors are bounded using the explicit Y^(−3/2) or Z^(−3/2) coordinate tails. For negative layers keep only losses relative to the exact negative constant; for positive layers keep upward differences and add the other three quadrants to the absolute upper. All other positive source rows are bounded by shifted Beta sectors with powers ≥1/2. The one-sided source-exact error at a=1/380 is <23/100; all directed replacement bounds carry over to every smaller positive a. The endpoint replay includes the rational arithmetic and independent Machin bound for pi.

## Lower-band bridge method

Set t=b/(1+b); the normalized star is S_t=t y(x+z)+(1−t)xz. In each singular corner cube, partition into six coordinate orders. In a given order X_i≥X_j≥X_k use the actual pair coefficient times X_i X_j as the lower bound for the star: the coefficient is 1−t_high for the x,z pair and t_low otherwise. Retaining it inside the permutation sum improves the global worst coefficient bound. The complementary star is bounded below at the adverse corner. The ordered powers integrate to exact Beta rationals whose denominator positivity is hard asserted. The existing two-zero-edge improvement uses the two coefficients incident to the sole nonzero coordinate. Regular boxes use the previous positive Bernstein/convexity and negative Jensen bounds. The two scales are the 11 depth-13 bands t=j/8192 for j=21 through 31 and the 16 depth-12 bands t=j/4096 for j=16 through 31. All 27 signs pass and the union maps to [21/8171,1/127]. Exact Q-cached replay exited zero on each segment; the standalone rebuilds the physical quotient and hard asserts margin signs, band coverage, counts and overlap.


## Portable exact replays

All seven scripts reconstruct the signed fundamental input and use rational or otherwise explicitly directed arithmetic. Run each using Python 3 with SymPy; they take no external cache.

- [ht-contact-H2-wheel-complete-split-unit-survivor-full-positive-ray-2026-12-21-endpoint-replay.py](ht-contact-H2-wheel-complete-split-unit-survivor-full-positive-ray-2026-12-21-endpoint-replay.py)
- [ht-contact-H2-wheel-complete-split-unit-survivor-full-positive-ray-2026-12-21-new-bridge-replay.py](ht-contact-H2-wheel-complete-split-unit-survivor-full-positive-ray-2026-12-21-new-bridge-replay.py)
- [ht-contact-H2-wheel-complete-split-unit-survivor-full-positive-ray-2026-12-21-upper-bridge-replay.py](ht-contact-H2-wheel-complete-split-unit-survivor-full-positive-ray-2026-12-21-upper-bridge-replay.py)
- [ht-contact-H2-wheel-complete-split-connected-ray-a1-2026-12-21-1over127-extension-replay.py](ht-contact-H2-wheel-complete-split-connected-ray-a1-2026-12-21-1over127-extension-replay.py)
- [ht-contact-H2-wheel-complete-split-connected-ray-a1-2026-12-21-1over63-extension-replay.py](ht-contact-H2-wheel-complete-split-connected-ray-a1-2026-12-21-1over63-extension-replay.py)
- [ht-contact-H2-wheel-complete-split-connected-ray-a1-2026-12-21-1over31-extension-replay.py](ht-contact-H2-wheel-complete-split-connected-ray-a1-2026-12-21-1over31-extension-replay.py)
- [ht-contact-H2-wheel-complete-split-connected-ray-a1-2026-12-21-combined-replay.py](ht-contact-H2-wheel-complete-split-connected-ray-a1-2026-12-21-combined-replay.py)
