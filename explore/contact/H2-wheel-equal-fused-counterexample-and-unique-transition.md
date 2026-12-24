# Actual counterexample and one simple transition for equal fused wheel rates

Use the same projected H2 wheel S_+⊗A_−, pinned short rim rate 1 and split total 2. On the positive one-parameter shape family
    fused rates p=q=b, outer spokes t=1 and c=b,
the fully middle- and split-integrated kernel has exactly one simple transition, at a b in (24,26): negative below, positive above. Thus the earlier negative region for equal fused rates cannot extend to all b>0 and all outer rates. This is not a statement about sign of the full multivariate period.

## Raw split certificate and endpoint sides

With y=2x−1, the explicit determinant polynomials are
    T=b³(3+y)+b²(10−2y²−y)+b(7−5y²)+(1−y²),
    U=b³+9b²+12b+2.
They are strictly positive on b>0, |y|≤1, including y=±1. The exact 658-term projected raw Wick numerator on this family gives the post-middle-Beta scalar H(b,y) as before. Evenize the split and write
    H(b,y)+H(b,−y)=J(b,y)/D(b,y),
    D=U^6 T(y)^7 T(−y)^7>0.
The common positive U^−5/2 is omitted, as in previous sign work. J has bidegree (54,13) in (b,u=y²). Convert u to degree-13 Bernstein. Each of its 14 coefficients is a polynomial in b with exactly **one** Descartes variation, negative at b=16 and positive at b=32 by exact rational replay. Thus each has one simple positive root between 16 and 32 and no others, so J is strictly negative for 0<b≤16 and strictly positive for b≥32 throughout u∈[0,1]. In particular both actual split-integrated signs are settled, not merely the sign in a single y subregion. The exact leading b^54 coefficient of J is
    3(9−u)^4(93+4u−u²)/286>0.
This is also an independent positive large-b asymptotic; in the evenized scalar J/D the power is b^−6.

## Strict monotonicity of the normalized kernel through the transition

To prevent merely inferring an odd number of zeros in (16,32), differentiate the **positive normalization** b^6 J/D. Its derivative equals b^5/D² times the exact polynomial
    W=(b J_b+6J)D − b J D_b.
W is also even in y, bidegree (113,27) in (b,u). Convert u to degree-27 Bernstein and shift b=16+B. For each of the 28 resulting Bernstein polynomials, *every* power coefficient in B is nonnegative, with its constant strictly positive. Thus W>0 for every b≥16 and |y|≤1. This gives strict pointwise monotonicity of the reflected split integrand b^6 J/D on the whole b≥16 ray. Compact split integration preserves a positive derivative because all denominators remain strictly positive locally uniformly in y. Therefore the normalized integrated kernel has exactly one simple root on [16,32]; by the endpoint-side sign bounds it is the only positive root overall. This derivative concerns the stripped positive-normalized scalar, not the original unnormalized amplitude; multiplication by those positive factors does not affect the zero, simplicity or sign.

An independent rational split enclosure (15-point exact raw coefficient reconstruction, finite binomial truncation with certified tails) verifies the actual integrated signs K(24)<0 and K(26)>0. Thus the unique transition lies in (24,26). The stronger Bernstein derivative sign is an exact algebraic calculation, not inferred from these two values.

Exact replays:
* ht-contact-H2-wheel-equal-fused-counterexample-unique-transition-replay-2026-12-21.py
* ht-contact-H2-wheel-equal-fused-transition-bracket-independent-replay-2026-12-21.py

See also the separate all-outer negativity for 0<b≤2 and the all-b negative unit-outer line t=c=1, which are consistent: this counterexample changes c together with b.
