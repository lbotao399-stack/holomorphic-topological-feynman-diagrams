# Explicit finite two-real-root box for the actual original source

In the scaled separated middle matched family b=b_original/a and t=b_original/c_original, every pin in
11999999/10^7 ≤ b ≤ 12000001/10^7,    0<t≤10^(-6)
has **exactly two simple real zeros of the original H(ξ)**. In particular this includes a closed box of strictly finite separated pins by also imposing t≥10^(-7). Neither global b,t extrapolation nor any transition outside this box is claimed. The bounds below are exact rational interval/Bernstein calculations rather than a continuity-only claim.

## Uniform negative density, split to handle both endpoints

In the same stripped normalization as the previous two-root cusp proof, write
ρ(u)=∫_u^1 A(x) dx/[sqrt{x(1−x)}√L]+ B(u)/[sqrt{u(1−u)}√L(u)].
Here A,B are extracted from the actual finite rectangular pushforward and L=[b+bt−(b+1)tx]/(b−t). Set Y0(u)=√[u(1−u)] and Bbar=(1−x)²B, cancelling the right endpoint pole before bounding. Let A0,Bbar0 denote the exact values at (b,t)=(6/5,0). The earlier cusp certificate states
ρ0(u)Y0(u)(1−u)² ≤ −(157/204800)u
for 0<u<1, from integration of A0 and the exact 16-panel Bernstein bound.

The first new replay proves on the full b,t box:
- C<0 via B_poly>0 and A_poly+B_poly/2>0 in the finite-part formula, with m≥1/2 and the known negative prefactor.
- On 0≤x≤1/10, the derivative-sign numerator Z is strictly positive by exact tensor Bernstein. Thus ρ starts negative at C and decreases on this whole left interval, avoiding reliance on a cancellation in a singular upper bound.
- On x∈[1/10,1], both |A−A0| and |Bbar−Bbar0| are less than 10^(-5). For each difference write its exact rational numerator N and denominator D after cancellation; the replay proves D>0 and 10^(-5)D±N>0 by tensor Bernstein over the full b,t,x box.

Here 0≤L−1≤2t and |1/√L−1|≤t. The elementary cusp bounds |A0|<6 for x≥.1 and |Bbar0|<8 (sum of polynomial coefficient magnitudes) give
|A/√L−A0|<16×10^(-6),  |Bbar/√L−Bbar0|<18×10^(-6).
Therefore for .1≤u<1 the perturbation in the weighted density ρ(u)Y0(u)(1−u)² is bounded by (π/2)16×10^(-6)+18×10^(-6), using Y0≤1/2 and the full arcsine integral π. With π<22/7 this is <43.2×10^(-6), strictly below the cusp bound (157/204800)·.1>76.6×10^(-6). This captures the right endpoint with a stable ratio rather than estimating an unbounded density directly. Together with the left split, ρ<0 at every interior exposure point. All finite pins in this box consequently have G''<0 for G=e^(-ξ)H by the prior exact regularized Laplace identity.

## Actual finite-phase sign and exact two-root count

The second replay evaluates the finite rectangular source directly at ξ=8 in a positive normalized scaling, not just at the limiting cusp. It certifies 197.09 < H_scaled(8) < 197.12 uniformly on the same b,t box. Rational coefficients are enclosed by nested interval Horner arithmetic; the factor (1−qx)^(1/2−p) is expanded through degree 12 (q tiny on this box), and exp(8xv) through degree 80. A geometric majorant bounds each omitted tail; arcsine and v moments are exact. There is no needed continuity estimate between t=0 and a selected test pin.

The actual tails at each finite pin are negative at both phase ends: negative phase by the strictly negative C, positive phase by the nonzero negative third-mark corner (since t<1). Thus G is strictly concave throughout, negative at both ends, and positive at 8. There are exactly two simple real roots, one on either side of the positive maximum. Beyond this explicit box the earlier open-sector theorem still has its stated qualitative scope; no farther transition follows from these inequalities.
