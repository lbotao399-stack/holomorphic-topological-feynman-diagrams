# Analytic angular-chord contraction of the positive K5 mode suppliers

This is a replacement of positive whole-mode envelopes in the original physical A-E direction of the regular contrast, not a claim of a negative sign. It starts from the strict interval (-0.123211, 0.008961) in the published EXACT_STAR_NORM.md (repository blob 47bf5777ec264736894bac066e6591f5e25f24ae). Leave k=0,1,2 and all negative-side entries unchanged. Replace only the post-star, post-score-shape positive envelopes for k=3,...,255. The previously booked positive far k>=256 envelope is also unchanged.

The accepted positive pointwise bound retained cosh X-1 via its exact positive radial mixture, and used cosh Y<=exp(D). Instead use

    cosh Y <= cosh D = exp(D) (1+exp(-2D))/2.

The old derivation has a fixed normal-tangent angular direction with d=D_tan/L_tan=(1-z^2)/2. The root distances P,Q are identical in actual and tangent coordinates, and D>=D_tan. Hence D/L=D/(P+Q+D)>=d. The additional factor is bounded above by (1+exp(-q L))/2 where q=2d=1-z^2.

Use the original already-booked angular weight proportional to

    F(z) = [(1+z^2)/2]^2 (1+5z^2-5z^4-z^6),   0<=z<=1.

There is no further orientation average over the placement profiles: they remain bounded by the existing uniform Haar estimate. In each of four equal subintervals [a,b] of z, let q_l=1-b^2, q_h=1-a^2. Convexity of exp(-q L) as a function of q gives its secant between q_l and q_h as an upper. Its coefficients are affine functions of q and nonnegative in this subinterval. Integrating them against the normalized F is therefore an exact polynomial-moment calculation. At each q endpoint the whole old radial mixture is evaluated with b_radial=k-1/2 shifted by q, and the two Jacobian ratios are evaluated at that shifted rate. This is a finite analytic exponential majorant of the entire continuous angular domain, not numerical integration or a grid of sampled shape values.

In detail, if J is the normalized F mass of the interval and Q is its normalized integral of q, its two secant masses are (q_h J-Q)/(q_h-q_l) and (Q-q_l J)/(q_h-q_l). Summing them over the four intervals gives unit total. If B_k(s) is the currently booked N=8 radial score-shape mixture with an additional common rate shift s, including the final Haar .8053, then the new positive bound is

    [ B_k(0) + sum_{endpoint q} weight(q) B_k(q) ] / 2.

The weights 76/165 and .8053, mode coefficients, and the previous score-shape mixture are already included exactly once in B_k. The strict positive gains at k=3,4,5,6 and at k=7,...,255 are read off by the exact Fraction replay. Their sum exceeds 0.00096447, yielding the strict whole interval (-0.123211, 0.007997) with no new low-mode cell runs or spatial debit.
