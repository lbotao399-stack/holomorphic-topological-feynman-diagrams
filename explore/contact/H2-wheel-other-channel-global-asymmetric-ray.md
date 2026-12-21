# Strict negativity on the entire asymmetric c=2t rate ray

Same S_+⊗A_− physically admissible projected H2 wheel, fused rates p=q=1, split-spoke total 2, short rim pinned 1. The outer rates satisfy c=2t with t>0. The kernel under discussion has its middle bare rate and inner split integrated and positive chart factors suppressed. **It is strictly negative for all t>0, with no sign transition along this ray.** This is not an assertion on rates away from this ray or about the complete graph period.

## Pointwise comparison after reflecting the split, then a finite exact sign test

In y=2x−1 the rational determinants are
    T(t,y)=8t²+18t+5+t y−(2t²+6t+3)y²,
    U(t)=8t²+21t+6.
They are strictly positive for t>0 and |y|≤1 by their positive tree representation. Let A_m(t,y), 0≤m≤6, be the raw middle-rate coefficients of the **full projected** Wick source difference (including its reflected-shape partner). They are built by the exact adjugate wedge replay, not fitted from samples. Write β_m=B(m+5/2,7−m)>0. Factor out positive U^(−5/2); after exact middle-rate beta integration the unintegrated split scalar is
    H(t,y)=sum_m β_m A_m(t,y) / [U^m T(t,y)^(7−m)].

The split measure is even. Therefore replace H by its even average without changing the split integral. Multiply H(t,y)+H(t,−y) by the strictly positive denominator U^6 T(t,y)^7 T(t,−y)^7. The resulting actual numerator is the even polynomial
    J(t,y)=T(t,−y)^7 sum_m β_m A_m(t,y) T(t,y)^m U^(6−m)
          +T(t,y)^7 sum_m β_m A_m(t,−y) T(t,−y)^m U^(6−m).
This step is not an assertion that H itself is sign-definite before the reflection average.

The exact sparse-polynomial replay constructs J in Q[t,y], verifies evenness and the bidegree (36,13) in (t,z), z=y². Convert only z to the Bernstein basis of degree 13 on [0,1]. If J=sum_j a_j(t) z^j, the kth Bernstein coefficient is exactly
    b_k(t)=sum_(j<=k) [C(k,j)/C(13,j)] a_j(t),  k=0,...,13.
For **every** k the replay finds all 37 coefficients of t^i, i=0,...,36, strictly negative, with no gaps or positive entries. Consequently b_k(t)<0 for all t≥0. Bernstein basis functions are nonnegative on [0,1] and sum to 1, so J(t,y)<0 throughout t>0, |y|≤1. The strictly positive denominator preserves that sign, and integrating against the positive split measure gives the claimed strict K(t)<0 for all t>0.

This proof is stronger than endpoint asymptotics or any finite atlas. It also covers the oppositely reflected ray t=2c under the corresponding rate relabeling. It does not use an extrapolation from the symmetric line, an intermediate-value argument, or an inferred sign of the absolute projective sum outside these rays.

Exact replay: ht-contact-H2-wheel-other-channel-global-asymmetric-ray-sign-replay-2026-12-21.py. The earlier exact negative small/large coefficients and finite interval bound are independent checks, but are not inputs to the global Bernstein proof.
