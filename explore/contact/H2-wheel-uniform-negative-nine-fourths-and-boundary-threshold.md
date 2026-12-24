# Uniform negativity exceeds b=2; a unique exact extreme-asymmetry threshold

Use the projected H2 source/channel S_+⊗A_−, with common fused rate b>0, split-spoke total 2 and pinned short rim rate 1. Let K(b,t,c) denote the exact middle- and split-integrated sign scalar with the same positive chart factors and U^(−5/2) omitted. Two scopes are separated below.

## Uniform negative region is not maximal at b=2

Reuse the 5544 cleared outer-rate coefficient polynomials (after Bernstein in y²) from the previous equal-fused certificate. On the extra b interval [2,9/4], exact Bernstein conversion of the 774 mixed rows produces no positive coefficient and gives strict witnesses for all 14 y-Bernstein indices. The 4770 all-negative monomial rows are unchanged. Thus K<0 for **every t,c>0 and every common fused rate 0<b≤9/4**. This definitively answers that b=2 was not maximal. Exact replay: ht-contact-H2-wheel-uniform-negativity-extension-nine-fourths-replay-2026-12-21.py. The same simple grouping is not a proof for [2,19/8]: two rows then fail, which is not a kernel counterexample.

## Exact algebraic threshold of the extreme-asymmetry limit

Let u=y² and take t→0^+ and c→∞, with b fixed positive. Use the paired evenized J/D kernel with D=U^6 T(y)^7 T(−y)^7. The full symbolic four-variable numerator has degree 19 in c, and D degree 20. Thus c K is analytic locally in (t,v=1/c) at (0,0) for b in compact positive intervals, and its joint boundary limit L(b) is given by the leading c-polynomial ratio integrated over the positive split measure. No order-of-limits assumption is used. Indeed at the boundary write
    U0=b²+4b+2,
    A=(b+1)²−u,    C=(2b+1)²−(b+1)²u.
The product of the leading T factors is AC, strictly positive on 0≤u≤1. Then D_20=U0^6 A^7 C^7, and the replay factors the actual leading numerator as J_19=−U0² A^5 C^4 P4(b,u)/24024, where P4 is a concrete degree-4-in-u, degree-13-in-b polynomial, reconstructed exactly from the 2426-term raw Wick computation. Hence the boundary functional is explicitly
    L(b)=− integral_0^1 sqrt(x(1−x)) P4(b,(2x−1)²)
          /[48048 pi U0^4 A² C³] dx .
Here 48048 absorbs the evenized-split factor of one-half. Evaluating by partial fractions in u gives the exact radical function
    R(b) + Q1(b) sqrt[b(b+2)] + Q2(b) sqrt[b(3b+2)],
where the rational functions are defined constructively by the replay: the pole locations are (b+1)^2 and (2b+1)^2/(b+1)^2, of orders two and three. Each inverse moment is the corresponding derivative of [1−sqrt(1−1/a)]/4. Thus the zero is algebraic (equivalently select the actual positive-radical branch of the four-conjugate polynomial norm).

To prove uniqueness and simplicity without numerical root selection, put J_19 into degree-13 Bernstein form in u. Every one of its 14 coefficient polynomials in b has one Descartes variation and opposite signs at b=9/4 and b=3, so L<0 below 9/4 and L>0 above 3. On b∈[2,3], the derivative numerator J_19' D_20−J_19 D_20' has all strictly positive coefficients in the exact mixed Bernstein bases (28 u-Bernstein rows). Restoring positive denominators and integrating therefore gives L'(b)>0 on [2,3]. The single boundary zero b_infty is simple. Direct rational square-root enclosures of the exact radical formula prove the tighter isolator
    22461/8192 < b_infty < 89845/32768
with negative left and positive right value. This is an exact characterization of the limiting critical number, not a least-squares fit or raw numerator-root criterion.

## Transfer to finite rates, and limits of the claim

By local analytic implicit function in (t,v=1/c) and L'(b_infty)>0, finite positive rate shapes near this limiting corner have a simple local sign transition converging to b_infty. For each fixed b>b_infty, sufficiently small positive t and sufficiently large finite c give K>0. Thus if b_uniform is the supremum of all cutoffs B such that all 0<b≤B and every t,c>0 have negative K, then
    9/4 <= b_uniform <= b_infty.
Neither equality is proved: the limiting threshold could be higher than an intermediate finite-shape threshold. No statement about the overall shape integral or its sign is made.

Exact boundary replay: ht-contact-H2-wheel-exact-asymptotic-common-fused-critical-value-replay-2026-12-21.py.

A separate finite-rate exact witness realizes positivity already at b=11/4: t=1/10^8, c=10^8. A 73-term rational split enclosure with exact geometric binomial tails gives a positive lower bound, using all projected Wick terms directly and no boundary extrapolation. Thus for this fixed finite outer pair the sign changes at least once between b=9/4 and b=11/4. Replay: ht-contact-H2-wheel-finite-positive-eleven-fourths-replay-2026-12-21.py. The tighter universal upper bound b_infty follows from the analytic corner argument, not from this one finite witness.