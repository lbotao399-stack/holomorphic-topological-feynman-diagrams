# Strict negative signed K5 angular mean at three-quarter boost

At the same exact pinned true shape and mode one, the verified directed angular mean at tau=3/4 lies in `[-350830308294534832689776,-350829866736889792973711]/2^96` before the true fixed phase, and in `[-52789318028180771,-52789251587151017]/2^96` including that phase. Common positive folded constants are omitted. The [signed run](result.log) exited cleanly after all exact guards.

At this boost the real placed disk radius is less than 6004/6253, so each Poisson factor is less than 25. The boundary pair-product inequality bounds each marked site product by one and each unmarked site product by at most 5/sqrt(8). The verified absolute row coefficients with their betas sum to less than 15/8. Thus the real absolute row envelope is at most 375/64. Outer annulus 36/37<=|z|<=37/36 gives relative affine-denominator change at most 6004/8964, and inner annulus 4/5<=|w|<=5/4 gives at most 751/996. Separate alias bounds with grid 2048×256 combine to
`(375/32)[(2241/740)^20/((37/36)^2048−1)+(996/245)^20/((5/4)^256−1)]`.
This exact bound is below 2×10^-8 and is added outward. A separate historical 1536-node alias estimate was too wide and produced no signed samples; the grid here is justified directly by its checked exact alias. The marked weights and true phase are unchanged.

Across tau in [.74,.76], the placed radius is <.962, so P<26. The same pair estimate gives real absolute weight sum at most (26/8)(15/8)=390/64. The absolute logarithmic tau derivative of each Poisson factor is at most 2(1+.751²)/[(1-.76²)(1-.751²)]<18. Since every row has total exponent ten, the prephase mean derivative has magnitude less than 1200. Its exact central upper is below −4.4×10^-6. Thus the sign holds also throughout |tau−.75|<=1/500000000, with prephase upper <−2×10^-6 and the identical sign after the fixed true phase.

Replay with `g++ -std=c++17 -O2 point.cpp -lgmpxx -lgmp -o check`, then `./check --smoke` and `./check`. The result supplies another isolated negative radial neighborhood, not the full radial placement integral or the full K5 sign.
